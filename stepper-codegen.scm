;;;; stepper-codegen.scm
;;;;
;;;; Problems written in CRUNCH, for the embedded compiler of the crunch
;;;; egg (see ode-crunch), and explicit Runge-Kutta steppers generated
;;;; for them from tableaus.
;;;;
;;;; A CRUNCH problem (make-crunch-problem) is an ode-problem whose
;;;; right-hand side is a kernel of a CRUNCH unit.  Its description names
;;;; the roles of the kernel's arguments: the time (a one-element
;;;; f64vector, since a scalar float would cross the CRUNCH boundary in
;;;; single precision), the state and the output.  Every other argument is
;;;; a context argument (a model's parameters, for instance): a vector the
;;;; problem holds and passes to every call.
;;;;
;;;; CRUNCH has no procedure values, so a stepper calls the right-hand side
;;;; by name, and is generated for one method and one problem
;;;; (method->crunch).  crunch-link puts the problems' units and the
;;;; steppers generated for given (method . problem) pairs into one
;;;; module, compiles and loads it (ode-crunch), and records the compiled
;;;; kernels in the problems.  A problem then gives a stepper for each
;;;; method it was linked with (problem-stepper, used by method-stepper and
;;;; so by make-ode-solver), and its right-hand side as a Scheme procedure
;;;; over the compiled kernel (problem-rhs!).  A solver made for a problem
;;;; and a method it was not linked with links them first.
;;;;
;;;; The generated arithmetic is that of one of ode-erk's kernels,
;;;; operation by operation, so that the compiled stepper computes the
;;;; same values bit for bit:
;;;;
;;;;   'float  make-erk-stepper: each stage value, the new solution and the
;;;;           error estimate are y + h sum_j a_ij k_j accumulated from 0.0
;;;;           over the nonzero coefficients.
;;;;   'rcl    make-rcl-stepper: rational coefficient lists (sums from the
;;;;           first nonzero numerator, scaled by h/d at the end), its dense
;;;;           output and its error scaling.
;;;;
;;;; Both reuse the first stage on a retry and the last stage of a
;;;; first-same-as-last method after an accepted step (mode below).
;;;;
;;;; Kernels of a stepper (all arguments are f64vectors; the context
;;;; arguments follow):
;;;;
;;;;   step        (sc y ynew err k_1 ... k_s ytmp tvs . context)
;;;;               sc = (t h mode want-err).  mode 0 evaluates k_1 = f(t, y),
;;;;               1 reuses k_1, 2 first copies k_s into k_1 (FSAL); the
;;;;               error estimate is written when want-err is nonzero.
;;;;   dense       (sc y0 y1 out k_1 ... k_s fend . context)
;;;;               sc = (t0 h theta); fend is f at the end of the step, used
;;;;               by the cubic Hermite fallback of a tableau without a
;;;;               continuous extension.
;;;;   scale-error (sc err k_s); sc = (abstol reltol).
;;;;
;;;; Every loop runs over the length of y, so one stepper serves any
;;;; dimension.

(module ode-codegen

  (make-crunch-problem crunch-problem? crunch-problem-set-context! crunch-problem-set-discrete!
   crunch-problem-context-types crunch-problem-has-kernel? crunch-problem-stepper-args
   crunch-problem-link-options kernel-fsal?
   crunch-problem-call crunch-problem-kernel crunch-problem-procedure
   method->crunch crunch-link make-crunch-stepper)

  (import (scheme base) (scheme cxr) (chicken base) (chicken flonum) (chicken fixnum)
          (chicken keyword)
          srfi-1 srfi-4 yasos
          ode-tableau ode-vspace ode-erk ode-crunch ode-problem ode-method)

  ;;;; ------------------------------------------------------------
  ;;;; Code generation helpers
  ;;;; ------------------------------------------------------------

  (define (sym . parts)
    (string->symbol (apply string-append (map (lambda (p) (if (symbol? p) (symbol->string p) p)) parts))))

  (define (k-name i) (sym "k_" (number->string i)))

  (define (lit x) (crunch-flonum x))

  ;; Element c of vector v.
  (define (ref v) `(f64vector-ref ,v c))

  ;; (do over components c of y) with body.
  (define (component-loop body)
    `(let ((n (f64vector-length y)))
       (do ((c 0 (+ c 1))) ((= c n)) ,body)))

  ;; dst := src, componentwise.
  (define (copy-loop dst src)
    `(let ((n (f64vector-length ,src)))
       (do ((c 0 (+ c 1))) ((= c n)) (f64vector-set! ,dst c (f64vector-ref ,src c)))))

  ;; s = 0.0; s = s + coeff_j * x_j over the given (coeff . sexpr) terms.
  (define (accumulate terms)
    (fold (lambda (term acc) `(+ ,acc (* ,(lit (car term)) ,(cdr term)))) 0.0 terms))

  ;; (coefficient . k_j[c]) for the nonzero entries of row below limit.
  (define (nonzero-k-terms row limit)
    (filter-map (lambda (j)
                  (let ((a (f64vector-ref row j)))
                    (and (not (fp= a 0.0)) (cons a (ref (k-name j))))))
                (iota limit)))

  ;;;; ------------------------------------------------------------
  ;;;; The 'float kernel
  ;;;; ------------------------------------------------------------

  (define (float-kernels tab names rhs-call extra)
    (let* ((f (tableau->f64 tab))
           (s (tableau-stages tab))
           (c (f64-tableau-c f))
           (A (f64-tableau-A f))
           (b (f64-tableau-b f))
           (e (f64-tableau-e f))
           (dense (f64-tableau-dense f))
           (ks (map k-name (iota s))))
      (define step
        `(define (,(car names) sc y ynew err ,@ks ytmp tvs ,@extra)
           ;; the mode tests are bound to booleans first: crunch turns a chain
           ;; of equality tests on one float into a C switch, which C rejects
           (let* ((t (f64vector-ref sc 0)) (h (f64vector-ref sc 1)) (mode (f64vector-ref sc 2))
                  (copy-k1 (= mode 2.0)) (eval-k1 (= mode 0.0)))
             (if copy-k1
                 ,(copy-loop (k-name 0) (k-name (- s 1)))
                 (if eval-k1
                     (begin (f64vector-set! tvs 0 t) ,(rhs-call 'tvs 'y (k-name 0)))
                     (begin)))
             ,@(map (lambda (i)
                      `(begin
                         ,(component-loop
                           `(f64vector-set! ytmp c (+ ,(ref 'y) (* h ,(accumulate (nonzero-k-terms (vector-ref A i) i))))))
                         (f64vector-set! tvs 0 (+ t (* ,(lit (f64vector-ref c i)) h)))
                         ,(rhs-call 'tvs 'ytmp (k-name i))))
                    (iota (- s 1) 1))
             ,(component-loop
               `(f64vector-set! ynew c (+ ,(ref 'y) (* h ,(accumulate (nonzero-k-terms b s))))))
             ,(if e
                  `(if (> (f64vector-ref sc 3) 0.0)
                       ,(component-loop
                         `(f64vector-set! err c (* h ,(accumulate (nonzero-k-terms e s)))))
                       (begin))
                  '(begin)))))
      (define dense-kernel
        `(define (,(cadr names) sc y0 y1 out ,@ks fend ,@extra)
           (let* ((h (f64vector-ref sc 1)) (theta (f64vector-ref sc 2)) (y y0)
                  (at-start (= theta 0.0)) (at-end (= theta 1.0)))
             (if at-start
                 ,(copy-loop 'out 'y0)
                 (if at-end
                     ,(copy-loop 'out 'y1)
                     ,(if dense
                          (dense-extension dense ks)
                          (hermite ks)))))))
      (list (cons step (append '(f64vector f64vector f64vector f64vector)
                               (map (lambda (k) 'f64vector) ks) '(f64vector f64vector)))
            (cons dense-kernel (append '(f64vector f64vector f64vector f64vector)
                                       (map (lambda (k) 'f64vector) ks) '(f64vector))))))

  ;; Continuous extension: b_i(theta) = sum_p W_ip theta^(p+1), accumulated
  ;; from 0.0 with successive powers; stages whose weight is zero skipped.
  (define (dense-extension dense ks)
    (let* ((s (vector-length dense))
           (q (f64vector-length (vector-ref dense 0)))
           (powers (map (lambda (p) (sym "tp" (number->string p))) (iota q)))
           (weights (map (lambda (i) (sym "w" (number->string i))) (iota s))))
      `(let* (,@(map (lambda (p name)
                       (list name (if (= p 0) 'theta `(* ,(list-ref powers (- p 1)) theta))))
                     (iota q) powers)
              ,@(map (lambda (i w)
                       (let ((row (vector-ref dense i)))
                         (list w (fold (lambda (p acc) `(+ ,acc (* ,(lit (f64vector-ref row p)) ,(list-ref powers p))))
                                       0.0 (iota q)))))
                     (iota s) weights))
         ,(component-loop
           `(f64vector-set! out c
                            (+ ,(ref 'y0)
                               (* h ,(fold (lambda (i acc)
                                             (let ((w (list-ref weights i)))
                                               `(if (= ,w 0.0) ,acc (+ ,acc (* ,w ,(ref (list-ref ks i)))))))
                                           0.0 (iota s)))))))))

  ;; Cubic Hermite interpolation between (y0, k_1) and (y1, fend).
  (define (hermite ks)
    `(let* ((t2 (* theta theta)) (t3 (* t2 theta))
            (h01 (- (* 3.0 t2) (* 2.0 t3)))
            (a0 (- 1.0 h01)) (a1 h01)
            (b0 (+ (- t3 (* 2.0 t2)) theta)) (b1 (- t3 t2)))
       ,(component-loop
         `(let ((u (* 1.0 (+ (+ 0.0 (* a0 ,(ref 'y0))) (* a1 ,(ref 'y1))))))
            (f64vector-set! out c (+ u (* h (+ (+ 0.0 (* b0 ,(ref (car ks)))) (* b1 ,(ref 'fend))))))))))

  ;;;; ------------------------------------------------------------
  ;;;; The 'rcl kernel
  ;;;; ------------------------------------------------------------

  ;; The weighted sum of stages on component c for one RCL row (d . ns):
  ;; acc from 0.0, n k + acc per nonzero numerator (k + acc when n = 1),
  ;; then (h/d) acc.  ns pairs with k_1, k_2, ...
  (define (rcl-ksum rcl)
    (let ((d (car rcl)) (ns (cdr rcl)))
      `(* (/ h ,(lit d))
          ,(fold (lambda (n j acc)
                   (cond ((fp= n 0.0) acc)
                         ((fp= n 1.0) `(+ ,(ref (k-name j)) ,acc))
                         (else `(+ (* ,(lit n) ,(ref (k-name j))) ,acc))))
                 0.0 ns (iota (length ns))))))

  (define (rcl-kernels tab names rhs-call extra)
    (let* ((r (tableau->rcl tab))
           (s (tableau-stages tab))
           (cs (rcl-tableau-cs r))
           (as (rcl-tableau-as r))
           (bs (rcl-tableau-bs r))
           (ds (rcl-tableau-ds r))
           (ws (rcl-tableau-ws r))
           (ks (map k-name (iota s))))
      (unless ws
        (error 'tableau->crunch "the 'rcl kernel needs a tableau with dense output" (tableau-name tab)))
      (define step
        `(define (,(car names) sc y ynew err ,@ks ytmp tvs ,@extra)
           (let* ((t (f64vector-ref sc 0)) (h (f64vector-ref sc 1)) (mode (f64vector-ref sc 2))
                  (copy-k1 (= mode 2.0)) (eval-k1 (= mode 0.0)))
             (if copy-k1
                 ,(copy-loop (k-name 0) (k-name (- s 1)))
                 (if eval-k1
                     (begin (f64vector-set! tvs 0 (+ t (* ,(lit (car cs)) h)))
                            ,(rhs-call 'tvs 'y (k-name 0)))
                     (begin)))
             ,@(map (lambda (i)
                      `(begin
                         ,(component-loop
                           `(f64vector-set! ytmp c (+ ,(ref 'y) ,(rcl-ksum (list-ref as i)))))
                         (f64vector-set! tvs 0 (+ t (* ,(lit (list-ref cs i)) h)))
                         ,(rhs-call 'tvs 'ytmp (k-name i))))
                    (iota (- s 1) 1))
             ,(component-loop `(f64vector-set! ynew c (+ ,(ref 'y) ,(rcl-ksum bs))))
             ,(if ds
                  `(if (> (f64vector-ref sc 3) 0.0)
                       ,(component-loop `(f64vector-set! err c ,(rcl-ksum ds)))
                       (begin))
                  '(begin)))))
      (define dense-kernel
        (let* ((rows (length ws))
               (thetas (map (lambda (p) (sym "th" (number->string p))) (iota rows)))
               (bsums (map (lambda (i) (sym "bs" (number->string i))) (iota rows))))
          `(define (,(cadr names) sc y0 y1 out ,@ks fend ,@extra)
             (let ((h (f64vector-ref sc 1)) (theta (f64vector-ref sc 2)) (y y0))
               (if (<= theta 0.0)
                   ,(copy-loop 'out 'y0)
                   (let* (,@(map (lambda (p name) (list name `(fpexpt theta ,(lit (inexact (+ p 1))))))
                                 (iota rows) thetas)
                          ,@(map (lambda (i name)
                                   (let ((ns (cdr (list-ref ws i))))
                                     (list name (fold (lambda (n p acc) `(+ (* ,(lit n) ,(list-ref thetas p)) ,acc))
                                                      0.0 ns (iota (length ns))))))
                                 (iota rows) bsums))
                     ,(component-loop
                       ;; stages with a nonzero weight, summed from the last
                       ;; one down (addition is commutative, so starting the
                       ;; sum at the last term gives make-rcl-stepper's first
                       ;; two-term sum)
                       (let loop ((i (- rows 1)) (acc 'none))
                         (if (< i 0)
                             `(f64vector-set! out c (+ ,(ref 'y0) ,(car acc)))
                             (let* ((bsum (list-ref bsums i))
                                    (d (car (list-ref ws i)))
                                    (term `(* (/ h ,(lit d)) (if (= ,bsum 1.0) ,(ref (k-name i)) (* ,bsum ,(ref (k-name i))))))
                                    (acc-name (sym "acc" (number->string i)))
                                    (have-name (sym "have" (number->string i))))
                               (if (eq? acc 'none)
                                   `(let* ((,acc-name (if (= ,bsum 0.0) 0.0 ,term))
                                           (,have-name (not (= ,bsum 0.0))))
                                      ,(loop (- i 1) (list acc-name have-name)))
                                   `(let* ((,acc-name (if (= ,bsum 0.0) ,(car acc)
                                                          (if ,(cadr acc) (+ ,term ,(car acc)) ,term)))
                                           (,have-name (or ,(cadr acc) (not (= ,bsum 0.0)))))
                                      ,(loop (- i 1) (list acc-name have-name))))))))))))))
      (list (cons step (append '(f64vector f64vector f64vector f64vector)
                               (map (lambda (k) 'f64vector) ks) '(f64vector f64vector)))
            (cons dense-kernel (append '(f64vector f64vector f64vector f64vector)
                                       (map (lambda (k) 'f64vector) ks) '(f64vector))))))

  ;; The error scaling of both kernels, the operations of
  ;; scale-error-by-stage! (ode-erk): err_i := err_i * 1/(abstol + reltol
  ;; |k_s,i| + 1e-30), with sc = (abstol reltol).  Returns (definition .
  ;; argument types).
  (define (scale-error-kernel name)
    (cons `(define (,name sc err klast)
             (let ((abstol (f64vector-ref sc 0)) (reltol (f64vector-ref sc 1)))
               (let ((n (f64vector-length err)))
                 (do ((c 0 (+ c 1))) ((= c n))
                   (f64vector-set! err c
                                   (* (f64vector-ref err c)
                                      (/ 1.0 (+ (+ abstol (* reltol (abs (f64vector-ref klast c)))) 1e-30))))))))
          '(f64vector f64vector f64vector)))

  ;;;; ------------------------------------------------------------
  ;;;; Entry point
  ;;;; ------------------------------------------------------------

  ;; The kernels of a stepper for the explicit tableau tab, as (values
  ;; unit install): a CRUNCH unit (ode-crunch) defining the local names
  ;; step, dense and scale_error, and an alist from step, dense and
  ;; scale-error to references to those kernels.
  ;;
  ;;   kernel      'float or 'rcl (see the module header)
  ;;   unit        the name of the unit; <tableau>_<kernel> by default
  ;;   rhs-call    (lambda (tv y out) ...) returning the call of the
  ;;               right-hand side that writes f(tv[0], y) into out; it
  ;;               refers to a right-hand side in another unit by unit-ref
  ;;   extra-args  list of (name . crunch-type) appended to every kernel's
  ;;               arguments, for rhs-call to use
  (define (tableau->crunch tab #!key (kernel 'float) (unit #f) rhs-call (extra-args '()))
    (unless (tableau-explicit? tab)
      (error 'tableau->crunch "tableau is not explicit" (tableau-name tab)))
    (let* ((names '(step dense scale_error))
           (extra (map car extra-args))
           (extra-types (map cdr extra-args))
           (kernels (append
                     (case kernel
                       ((float) (float-kernels tab names rhs-call extra))
                       ((rcl) (rcl-kernels tab names rhs-call extra))
                       (else (error 'tableau->crunch "kernel must be 'float or 'rcl" kernel)))
                     (list (scale-error-kernel (caddr names)))))
           (u (make-crunch-unit
               (or unit (sym (symbol->string (tableau-name tab)) "_" (symbol->string kernel)))
               (append-map (lambda (k)
                             (let* ((def (car k))
                                    (name (caadr def))
                                    (scale-error? (eq? name 'scale_error)))
                               (list `(: (,name ,@(cdr k) ,@(if scale-error? '() extra-types)) void) def)))
                           kernels))))
      (values
       u
       (list (cons 'step (unit-ref u 'step)) (cons 'dense (unit-ref u 'dense))
             (cons 'scale-error (unit-ref u 'scale_error))))))

  ;;;; ------------------------------------------------------------
  ;;;; Stepper over compiled kernels
  ;;;; ------------------------------------------------------------

  ;; A stepper (the protocol of ode-erk) for tableau tab on f64vectors of
  ;; dimension n, over kernels, an alist from step, dense and scale-error to
  ;; the procedures of a module holding the stepper generated for tab and
  ;; kernel (method->crunch).  extra is a procedure of no arguments returning the
  ;; list of extra arguments to pass to the kernels.  The right-hand side is
  ;; compiled into the kernels; rhs, a Scheme procedure (lambda (t y ydot)
  ;; ...) computing the same f, is used only by the Hermite fallback of a
  ;; tableau without FSAL or continuous extension, to evaluate f once at
  ;; the end of the step, as ode-erk does.
  (define (make-crunch-stepper tab kernels n #!key (kernel 'float) (extra (lambda () '())) (rhs #f))
    (let* ((s (tableau-stages tab))
           (step (alist-ref 'step kernels))
           (dense (alist-ref 'dense kernels))
           (scale-error (alist-ref 'scale-error kernels))
           (fsal (kernel-fsal? tab kernel))
           (has-dense (and (tableau-dense tab) #t))
           (has-error (and (tableau-bhat tab) #t))
           (ks (list-tabulate s (lambda (i) (make-f64vector n 0.0))))
           (klast (last ks))
           (ytmp (make-f64vector n 0.0)) (tvs (make-f64vector 1 0.0))
           (dummy-err (make-f64vector n 0.0)) (f1 (make-f64vector n 0.0))
           (sc (make-f64vector 4 0.0)) (dsc (make-f64vector 3 0.0)) (esc (make-f64vector 2 0.0))
           (vs (make-f64-vspace n))
           (cache (make-stepper-cache #f #f #f)))
      (define (copy! dst src)
        (do ((i 0 (fx+ i 1))) ((fx= i n)) (f64vector-set! dst i (f64vector-ref src i))))
      (define (copy v) (let ((w (make-f64vector n 0.0))) (copy! w v) w))
      (object
       ((stepper? self) #t)
       ((stepper-name self) (tableau-name tab))
       ((stepper-order self) (tableau-order tab))
       ((stepper-embedded-order self) (and has-error (tableau-embedded-order tab)))
       ((stepper-dense-order self) (if has-dense (tableau-dense-order tab) 3))
       ((stepper-stages self) s)
       ((stepper-fsal? self) fsal)
       ((stepper-vspace self) vs)
       ((stepper-k1 self) (car ks))

       ((stepper-step! self t y h ynew err)
        ;; mode 0 evaluates k_1, 1 reuses it, 2 copies the last stage into it
        (let* ((how (stepper-cache-first-stage! cache))
               (mode (cond ((eq? how 'copy) 2.0)
                           ((eq? how 'reuse) 1.0)
                           (else 0.0))))
          (f64vector-set! sc 0 t) (f64vector-set! sc 1 h) (f64vector-set! sc 2 mode)
          (f64vector-set! sc 3 (if err 1.0 0.0))
          (apply step sc y ynew (or err dummy-err) (append ks (list ytmp tvs) (extra)))
          (if (fp= mode 0.0) s (fx- s 1))))

       ((stepper-accept! self) (stepper-cache-accept! cache fsal))

       ((stepper-invalidate! self) (stepper-cache-invalidate! cache))

       ((stepper-state self) (stepper-cache-snapshot cache copy (car ks) klast f1))
       ((stepper-set-state! self snapshot) (stepper-cache-restore! cache snapshot copy! (car ks) klast f1))

       ((stepper-dense! self theta t0 h y0 y1 out)
        (let ((nfe (if (or (eq? kernel 'rcl) has-dense fsal (stepper-cache-f1-valid? cache)
                           (fp= theta 0.0) (fp= theta 1.0))
                       0
                       (begin
                         (unless rhs
                           (error 'stepper-dense! "the Hermite fallback needs the rhs: of make-crunch-stepper"
                                  (tableau-name tab)))
                         (rhs (fp+ t0 h) y1 f1) (stepper-cache-f1-valid-set! cache #t) 1))))
          (f64vector-set! dsc 0 t0) (f64vector-set! dsc 1 h) (f64vector-set! dsc 2 theta)
          (apply dense dsc y0 y1 out (append ks (list (if fsal klast f1)) (extra)))
          nfe))

       ((stepper-scale-error! self err abstol reltol)
        (f64vector-set! esc 0 abstol) (f64vector-set! esc 1 reltol)
        (scale-error esc err klast)
        err))))

  ;; Whether the stepper of tab with kernel ('float or 'rcl) reuses its
  ;; last stage as the next step's first: tab is first-same-as-last, and
  ;; for 'rcl the coefficient list of its last row is that of b, so that
  ;; the last stage is f at the new solution.
  (define (kernel-fsal? tab kernel)
    (and (tableau-fsal? tab)
         (or (eq? kernel 'float)
             (let ((r (tableau->rcl tab)))
               (equal? (last (rcl-tableau-as r)) (rcl-tableau-bs r))))))

  ;;;; ------------------------------------------------------------
  ;;;; CRUNCH problems
  ;;;; ------------------------------------------------------------

  ;; A kernel of a problem: its key (rhs, or a key of make-crunch-problem's
  ;; kernels), its local name in the unit, its parameters in order, and an
  ;; alist from parameters to their roles.
  (define-record-type kernel-spec
    (make-kernel-spec key name params roles)
    kernel-spec?
    (key kspec-key) (name kspec-name) (params kspec-params) (roles kspec-roles))

  ;; What a CRUNCH problem holds:
  ;;   n         the dimension of y
  ;;   unit      the unit defining the kernels
  ;;   kspecs    the kernels, the right-hand side first
  ;;   names     the context arguments, in order, and their types
  ;;   types
  ;;   values    a vector of the current context values
  ;;   discrete  the current discrete state and regime flags (a discrete-state)
  ;;   compiled  alist from kernel keys to compiled kernels, after linking
  ;;   links     alist from methods to the kernels of their steppers
  ;;   options   the keyword arguments of the last crunch-link, for links
  ;;             made on first use
  (define-record-type crunch-spec
    (make-crunch-spec n unit kspecs names types values discrete compiled links options)
    crunch-spec?
    (n spec-n) (unit spec-unit) (kspecs spec-kspecs)
    (names spec-names) (types spec-types) (values spec-values) (discrete spec-discrete)
    (compiled spec-compiled spec-compiled-set!) (links spec-links spec-links-set!)
    (options spec-options spec-options-set!))

  (define (spec-kspec spec key)
    (or (find (lambda (k) (eq? (kspec-key k) key)) (spec-kspecs spec))
        (error 'crunch-problem "the problem has no such kernel" key)))
  (define (spec-rhs spec) (car (spec-kspecs spec)))

  (define-predicate crunch-problem?)
  (define-operation (crunch-problem-spec p) #f)

  (define (spec-of who p)
    (or (crunch-problem-spec p)
        (error who "not a CRUNCH problem" p)))

  ;; The parameters of the definition of kernel name in unit u.
  (define (kernel-params u name)
    (let ((def (find (lambda (f)
                       (and (pair? f) (eq? (car f) 'define) (pair? (cdr f))
                            (pair? (cadr f)) (eq? (caadr f) name)))
                     (crunch-unit-forms u))))
      (unless def
        (error 'make-crunch-problem "the unit does not define the kernel" (crunch-unit-name u) name))
      (cdadr def)))

  (define (value-of-type? type v)
    (case type
      ((f64vector) (f64vector? v))
      ((s64vector) (s64vector? v))
      (else #f)))

  ;; The CRUNCH types of the discrete state and regime flags.
  (define role-types '((disc . f64vector) (regime . s64vector)))

  ;; Parses a kernel description (name role: param ...) of unit u.
  (define (parse-kernel-spec unit key desc allowed required names)
    (define (bad) (error 'make-crunch-problem "a kernel is described as (name role: param ...)" key desc))
    (unless (and (pair? desc) (symbol? (car desc))) (bad))
    (let* ((name (car desc))
           (params (kernel-params unit name))
           (roles (let loop ((r (cdr desc)) (acc '()))
                    (cond ((null? r) (reverse acc))
                          ((and (pair? r) (keyword? (car r)) (pair? (cdr r)) (symbol? (cadr r)))
                           (let ((role (string->symbol (keyword->string (car r)))))
                             (unless (memq role allowed)
                               (error 'make-crunch-problem "unknown role for the kernel" key role))
                             (unless (memq (cadr r) params)
                               (error 'make-crunch-problem "the kernel has no such parameter" key (cadr r)))
                             (loop (cddr r) (cons (cons (cadr r) role) acc))))
                          (else (bad))))))
      (unit-ref unit name)
      (for-each (lambda (role)
                  (unless (find (lambda (r) (eq? (cdr r) role)) roles)
                    (error 'make-crunch-problem "the kernel has no parameter for the role" key role)))
                required)
      (for-each (lambda (prm)
                  (unless (or (assq prm roles) (memq prm names))
                    (error 'make-crunch-problem "a kernel parameter is neither a role nor in the context"
                           key prm)))
                params)
      (make-kernel-spec key name params roles)))

  ;; The problem y' = f(t, y) on vectors of dimension n, with f a kernel of
  ;; unit (a CRUNCH unit) described by rhs:
  ;;
  ;;   (name time: tv state: y out: dy)
  ;;
  ;; name is the kernel's local name in the unit, which must export it;
  ;; tv, y and dy are the names of its time, state and output parameters.
  ;; The right-hand side may also take the discrete state and regime
  ;; flags of a hybrid model (disc: d, regime: r): their current values
  ;; are set by crunch-problem-set-discrete!.  context lists every other
  ;; parameter of the problem's kernels as (name type value), type
  ;; f64vector or s64vector, value the vector to pass.
  ;;
  ;; kernels describes further kernels of the unit, as an alist from keys
  ;; to descriptions of the same form; their roles are time, state,
  ;; thresholds, disc, regime and out (which is required).  They are
  ;; compiled with the problem, for crunch-problem-kernel, and called by
  ;; generated code through crunch-problem-call.
  (define (make-crunch-problem #!key n unit rhs (context '()) (kernels '()))
    (unless (and (integer? n) (>= n 0))
      (error 'make-crunch-problem "n must be a nonnegative integer" n))
    (unless (crunch-unit? unit)
      (error 'make-crunch-problem "unit must be a CRUNCH unit" unit))
    (for-each (lambda (c)
                (unless (and (list? c) (= (length c) 3) (symbol? (car c))
                             (memq (cadr c) '(f64vector s64vector)) (value-of-type? (cadr c) (caddr c)))
                  (error 'make-crunch-problem
                         "a context argument is (name type value), type f64vector or s64vector" c)))
              context)
    (let* ((names (map car context))
           (types (map cadr context))
           (kspecs (cons (parse-kernel-spec unit 'rhs rhs '(time state out disc regime) '(time state out) names)
                         (map (lambda (k)
                                (unless (and (pair? k) (symbol? (car k)) (not (eq? (car k) 'rhs)))
                                  (error 'make-crunch-problem "kernels is an alist from keys to descriptions" k))
                                (parse-kernel-spec unit (car k) (cdr k)
                                                   '(time state thresholds disc regime out) '(out) names))
                              kernels))))
      (unless (= (length names) (length (delete-duplicates names eq?)))
        (error 'make-crunch-problem "context names must be distinct" names))
      (let ((spec (make-crunch-spec n unit kspecs names types (list->vector (map caddr context))
                                    (make-discrete-state (make-f64vector 0) (make-s64vector 0))
                                    '() '() '())))
        (object
         ((problem? self) #t)
         ((crunch-problem? self) #t)
         ((crunch-problem-spec self) spec)
         ((problem-dimension self) n)
         ((problem-crunch self) unit)
         ((problem-context self) (vector->list (spec-values spec)))
         ((problem-rhs! self) (rhs-procedure self spec))
         ((problem-stepper self m vspace)
          (let ((link (or (find-link spec m)
                          (begin (apply crunch-link (list (cons m self)) (spec-options spec))
                                 (find-link spec m)))))
            (make-crunch-stepper (method-tableau m) link n kernel: (method-kernel m)
                                 extra: (lambda () (map (lambda (a) (stepper-arg-value spec a))
                                                        (stepper-args spec)))
                                 rhs: (rhs-procedure self spec))))))))

  ;; Sets the context argument name of CRUNCH problem p to the vector v,
  ;; for every later call of its kernels.
  (define (crunch-problem-set-context! p name v)
    (let* ((spec (spec-of 'crunch-problem-set-context! p))
           (i (list-index (lambda (x) (eq? x name)) (spec-names spec))))
      (unless i (error 'crunch-problem-set-context! "no such context argument" name))
      (unless (value-of-type? (list-ref (spec-types spec) i) v)
        (error 'crunch-problem-set-context! "wrong type of context value" name (list-ref (spec-types spec) i)))
      (vector-set! (spec-values spec) i v)))

  ;; Sets the discrete state (an f64vector) and regime flags (an
  ;; s64vector of 1 and 0) that the stepper and right-hand side of CRUNCH
  ;; problem p pass to its right-hand side from now on.
  (define (crunch-problem-set-discrete! p d r)
    (let ((spec (spec-of 'crunch-problem-set-discrete! p)))
      (unless (and (f64vector? d) (s64vector? r))
        (error 'crunch-problem-set-discrete! "d is an f64vector and r an s64vector" d r))
      (discrete-state-set! (spec-discrete spec) d r)))

  ;; The keyword arguments of the last crunch-link of p (backend,
  ;; cache-directory, csc and on-failure), which links made on first use
  ;; repeat; () before any.
  (define (crunch-problem-link-options p) (spec-options (spec-of 'crunch-problem-link-options p)))

  ;; The context arguments of p as (name . type), in order.
  (define (crunch-problem-context-types p)
    (let ((spec (spec-of 'crunch-problem-context-types p)))
      (map cons (spec-names spec) (spec-types spec))))

  ;; Whether p has a kernel of the given key.
  (define (crunch-problem-has-kernel? p key)
    (and (find (lambda (k) (eq? (kspec-key k) key)) (spec-kspecs (spec-of 'crunch-problem-has-kernel? p))) #t))

  ;; The extra arguments of the stepper kernels: the parameters of the
  ;; right-hand side other than its time, state and output, in order, as
  ;; (context . name), (disc) or (regime).
  (define (stepper-args spec)
    (let ((k (spec-rhs spec)))
      (filter-map (lambda (prm)
                    (case (alist-ref prm (kspec-roles k))
                      ((time state out) #f)
                      ((disc) '(disc))
                      ((regime) '(regime))
                      (else (cons 'context prm))))
                  (kspec-params k))))

  (define (crunch-problem-stepper-args p) (stepper-args (spec-of 'crunch-problem-stepper-args p)))

  (define (stepper-arg-value spec a)
    (case (car a)
      ((disc) (discrete-state-d (spec-discrete spec)))
      ((regime) (discrete-state-r (spec-discrete spec)))
      (else (vector-ref (spec-values spec) (list-index (lambda (x) (eq? x (cdr a))) (spec-names spec))))))

  (define (stepper-arg-type spec a)
    (case (car a)
      ((disc regime) (alist-ref (car a) role-types))
      (else (list-ref (spec-types spec) (list-index (lambda (x) (eq? x (cdr a))) (spec-names spec))))))

  ;; The CRUNCH call of kernel key of p: role-expr maps a role to the
  ;; expression to pass, context-expr a context name.
  (define (crunch-problem-call p key role-expr context-expr)
    (let* ((spec (spec-of 'crunch-problem-call p))
           (k (spec-kspec spec key)))
      `(,(unit-ref (spec-unit spec) (kspec-name k))
        ,@(map (lambda (prm)
                 (let ((role (alist-ref prm (kspec-roles k))))
                   (if role (role-expr role) (context-expr prm))))
               (kspec-params k)))))

  ;; The compiled kernel key of p, linking p first when it has not been.
  (define (crunch-problem-kernel p key)
    (let ((spec (spec-of 'crunch-problem-kernel p)))
      (spec-kspec spec key)
      (when (null? (spec-compiled spec)) (apply crunch-link (list p) (spec-options spec)))
      (alist-ref key (spec-compiled spec))))

  ;; A Scheme procedure over the compiled kernel key of p, taking the
  ;; values of the given roles in that order; the context arguments are
  ;; those current at each call.  The kernel is looked up at each call, so
  ;; the procedure uses the module p was linked into last.
  (define (crunch-problem-procedure p key roles)
    (let* ((spec (spec-of 'crunch-problem-procedure p))
           (k (spec-kspec spec key))
           (vals (spec-values spec))
           (nroles (length roles))
           (args (make-vector nroles #f))
           (getters
            (map (lambda (prm)
                   (let ((role (alist-ref prm (kspec-roles k))))
                     (if role
                         (let ((i (list-index (lambda (r) (eq? r role)) roles)))
                           (unless i (error 'crunch-problem-procedure "a role is not given" key role))
                           (lambda () (vector-ref args i)))
                         (let ((i (list-index (lambda (x) (eq? x prm)) (spec-names spec))))
                           (lambda () (vector-ref vals i))))))
                 (kspec-params k))))
      (lambda xs
        (do ((i 0 (fx+ i 1)) (xs xs (cdr xs))) ((fx= i nroles))
          (vector-set! args i (car xs)))
        (apply (crunch-problem-kernel p key) (map (lambda (g) (g)) getters)))))

  (define (same-method? a b)
    (and (eq? (method-tableau a) (method-tableau b)) (eq? (method-kernel a) (method-kernel b))))

  (define (find-link spec m)
    (let ((e (find (lambda (e) (same-method? (car e) m)) (spec-links spec))))
      (and e (cdr e))))

  ;; The compiled right-hand side of p as (lambda (t y ydot) ...), with the
  ;; current discrete state and regime flags.
  (define (rhs-procedure p spec)
    (let ((f (crunch-problem-procedure p 'rhs '(time state out disc regime)))
          (tv (make-f64vector 1 0.0))
          (discrete (spec-discrete spec)))
      (lambda (t y out)
        (f64vector-set! tv 0 t)
        (f tv y out (discrete-state-d discrete) (discrete-state-r discrete)))))

  ;; The name of a stepper argument inside the generated kernels, distinct
  ;; from the kernels' own variables.
  (define (stepper-param spec a)
    (case (car a)
      ((context) (context-param (cdr a)))
      (else (context-param (car (find (lambda (r) (eq? (cdr r) (car a))) (kspec-roles (spec-rhs spec))))))))

  (define (context-param name) (sym "x_" (symbol->string name)))

  (define (stepper-unit-name m spec)
    (sym (symbol->string (crunch-unit-name (spec-unit spec))) "_" (symbol->string (kspec-name (spec-rhs spec)))
         "_" (symbol->string (method-name m)) "_" (symbol->string (method-kernel m))))

  ;; The stepper of method m (ode-method) for CRUNCH problem p, as (values
  ;; unit install): a unit defining its kernels, which call p's
  ;; right-hand side by reference and take the stepper arguments
  ;; (crunch-problem-stepper-args) after their own, and an alist from
  ;; step, dense and (for 'rcl) scale-error to references to them.
  (define (method->crunch m p)
    (let* ((spec (spec-of 'method->crunch p))
           (args (stepper-args spec)))
      (tableau->crunch (method-tableau m) kernel: (method-kernel m) unit: (stepper-unit-name m spec)
                       rhs-call: (lambda (tv y out)
                                   (crunch-problem-call p 'rhs
                                                        (lambda (role)
                                                          (case role
                                                            ((time) tv) ((state) y) ((out) out)
                                                            (else (stepper-param spec (list role)))))
                                                        context-param))
                       extra-args: (map (lambda (a) (cons (stepper-param spec a) (stepper-arg-type spec a)))
                                        args))))

  ;; Links, compiles and loads one module holding the kernels of the
  ;; problems of items and the steppers of their methods, and records the
  ;; kernels in the problems.  An item is a pair (method . problem), or a
  ;; CRUNCH problem alone for its own kernels only.  more is a list of
  ;; (units install on-load): further units to link (a unit named as a
  ;; generated stepper is that stepper and is linked once), their install
  ;; alist, and a procedure called with the installed alist.  Returns #t
  ;; when the module was compiled, #f when it is interpreted.  backend,
  ;; cache-directory, csc and on-failure are as in crunch-compile-module.
  (define (crunch-link items #!key (backend 'compiled) (cache-directory (ode-crunch-cache-directory))
                       (csc (ode-crunch-csc)) (on-failure #f) (more '()))
    (let* ((pairs (filter pair? items))
           (problems (delete-duplicates (append (map cdr pairs) (remove pair? items)) eq?))
           (specs (map (lambda (p) (spec-of 'crunch-link p)) problems))
           (units (delete-duplicates (map spec-unit specs) eq?))
           ;; one stepper unit per name: equal names have equal code
           (steppers
            (reverse
             (fold (lambda (pr acc)
                     (let ((name (stepper-unit-name (car pr) (spec-of 'crunch-link (cdr pr)))))
                       (if (assq name acc)
                           acc
                           (receive (u install) (method->crunch (car pr) (cdr pr))
                             (cons (list name u install) acc)))))
                   '() pairs)))
           (stepper-names (map car steppers))
           (more-units (delete-duplicates
                        (remove (lambda (u) (memq (crunch-unit-name u) stepper-names))
                                (append-map car more))
                        (lambda (a b) (eq? (crunch-unit-name a) (crunch-unit-name b)))))
           (install
            (append
             (append-map (lambda (spec i)
                           (map (lambda (k)
                                  (cons (list 'kernel i (kspec-key k)) (unit-ref (spec-unit spec) (kspec-name k))))
                                (spec-kspecs spec)))
                         specs (iota (length specs)))
             (append-map (lambda (st)
                           (map (lambda (k) (cons (list (car st) (car k)) (cdr k))) (caddr st)))
                         steppers)
             (append-map cadr more)))
           (module (crunch-link-units (append units (map cadr steppers) more-units) install)))
      (receive (K compiled?)
          (crunch-compile-module module backend: backend cache-directory: cache-directory
                                 csc: csc on-failure: on-failure)
        (for-each (lambda (spec)
                    (spec-options-set! spec (list backend: backend cache-directory: cache-directory
                                                  csc: csc on-failure: on-failure)))
                  specs)
        (for-each (lambda (spec i)
                    (spec-compiled-set! spec (map (lambda (k)
                                                    (cons (kspec-key k)
                                                          (alist-ref (list 'kernel i (kspec-key k)) K equal?)))
                                                  (spec-kspecs spec))))
                  specs (iota (length specs)))
        (for-each
         (lambda (pr)
           (let* ((spec (spec-of 'crunch-link (cdr pr)))
                  (name (stepper-unit-name (car pr) spec))
                  (kernels (filter-map (lambda (e)
                                         (and (pair? (car e)) (eq? (caar e) name)
                                              (cons (cadar e) (cdr e))))
                                       K)))
             (spec-links-set! spec (cons (cons (car pr) kernels)
                                         (remove (lambda (e) (same-method? (car e) (car pr)))
                                                 (spec-links spec))))))
         pairs)
        (for-each (lambda (m) ((caddr m) K)) more)
        compiled?)))

) ; end module ode-codegen
