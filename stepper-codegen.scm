;;;; stepper-codegen.scm
;;;;
;;;; Explicit Runge-Kutta steppers generated from tableaus as CRUNCH source
;;;; for the embedded compiler of the crunch egg (see ode-crunch), and a
;;;; stepper object (the protocol of ode-erk) over the compiled kernels.
;;;;
;;;; tableau->crunch writes, for one tableau and one right-hand side, the
;;;; kernels of a stepper with every stage unrolled.  CRUNCH has no
;;;; procedure values, so the right-hand side is called by name: rhs-call
;;;; builds the call, and extra-args are passed through every kernel to it
;;;; (a model's parameters, for instance).  The generated arithmetic is
;;;; that of one of ode-erk's kernels, operation by operation, so that the
;;;; compiled stepper computes the same values bit for bit:
;;;;
;;;;   'fast  make-erk-stepper: each stage value, the new solution and the
;;;;          error estimate are y + h sum_j a_ij k_j accumulated from 0.0
;;;;          over the nonzero coefficients; FSAL reuse of the last stage.
;;;;   'rcl   make-rcl-stepper: the common-denominator form of rk.sml (sums
;;;;          from the first nonzero numerator, scaled by h/d at the end),
;;;;          every stage evaluated, rk.sml's dense output and error scaling.
;;;;
;;;; Kernels (all arguments are f64vectors; extra arguments follow):
;;;;
;;;;   step        (sc y ynew err k_1 ... k_s ytmp tvs . extra)
;;;;               sc = (t h mode want-err).  mode 0 evaluates k_1 = f(t, y),
;;;;               1 reuses k_1, 2 first copies k_s into k_1 (FSAL); the
;;;;               error estimate is written when want-err is nonzero.
;;;;   dense       (sc y0 y1 out k_1 ... k_s fend . extra)
;;;;               sc = (t0 h theta); fend is f at the end of the step, used
;;;;               by the cubic Hermite fallback of a tableau without a
;;;;               continuous extension.
;;;;   salt-error  (sc err k_s), 'rcl only; sc = (abstol reltol).
;;;;
;;;; Every loop runs over the length of y, so one stepper serves any
;;;; dimension.

(module ode-codegen

  (tableau->crunch make-crunch-stepper)

  (import (scheme base) (scheme cxr) (scheme char) (chicken base) (chicken flonum) (chicken fixnum)
          srfi-1 srfi-4 yasos
          ode-tableau ode-vspace ode-erk ode-crunch)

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
  ;;;; The 'fast kernel
  ;;;; ------------------------------------------------------------

  (define (fast-kernels tab names rhs-call extra)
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

  ;; rk.sml's k_sum on component c: acc from 0.0, n k + acc per nonzero
  ;; numerator (k + acc when n = 1), then (h/d) acc.  ns pairs with k_1, k_2, ...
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
           (let ((t (f64vector-ref sc 0)) (h (f64vector-ref sc 1)))
             (f64vector-set! tvs 0 (+ t (* ,(lit (car cs)) h)))
             ,(rhs-call 'tvs 'y (k-name 0))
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
                       ;; sum at the last term gives rk.sml's first two-term sum)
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
      (define salt-error
        `(define (,(caddr names) sc err klast)
           (let ((abstol (f64vector-ref sc 0)) (reltol (f64vector-ref sc 1)))
             (let ((n (f64vector-length err)))
               (do ((c 0 (+ c 1))) ((= c n))
                 (f64vector-set! err c
                                 (* (f64vector-ref err c)
                                    (/ 1.0 (+ (+ abstol (* reltol (abs (f64vector-ref klast c)))) 1e-30)))))))))
      (list (cons step (append '(f64vector f64vector f64vector f64vector)
                               (map (lambda (k) 'f64vector) ks) '(f64vector f64vector)))
            (cons dense-kernel (append '(f64vector f64vector f64vector f64vector)
                                       (map (lambda (k) 'f64vector) ks) '(f64vector)))
            (cons salt-error '(f64vector f64vector f64vector)))))

  ;;;; ------------------------------------------------------------
  ;;;; Entry point
  ;;;; ------------------------------------------------------------

  ;; The kernels of a stepper for the explicit tableau tab, as (values
  ;; crunch-forms install): the declarations and definitions to place in a
  ;; (crunch ...) form, and an alist from step, dense and (for 'rcl)
  ;; salt-error to kernel names.
  ;;
  ;;   kernel      'fast or 'rcl (see the module header)
  ;;   prefix      string prefixed to every kernel name; it should contain
  ;;               crunch-id-placeholder
  ;;   rhs-call    (lambda (tv y out) ...) returning the call of the
  ;;               right-hand side that writes f(tv[0], y) into out
  ;;   extra-args  list of (name . crunch-type) appended to every kernel's
  ;;               arguments, for rhs-call to use
  (define (tableau->crunch tab #!key (kernel 'fast) (prefix (string-append "ode_" crunch-id-placeholder))
                           rhs-call (extra-args '()))
    (unless (tableau-explicit? tab)
      (error 'tableau->crunch "tableau is not explicit" (tableau-name tab)))
    (let* ((base (string-append prefix "_" (symbol->string (tableau-name tab)) "_"
                                (symbol->string kernel) "_"))
           (base (list->string (map (lambda (ch) (if (or (char-alphabetic? ch) (char-numeric? ch) (char=? ch #\_)) ch #\_))
                                    (string->list base))))
           (names (list (sym base "step") (sym base "dense") (sym base "salt_error")))
           (extra (map car extra-args))
           (extra-types (map cdr extra-args))
           (kernels (case kernel
                      ((fast) (fast-kernels tab names rhs-call extra))
                      ((rcl) (rcl-kernels tab names rhs-call extra))
                      (else (error 'tableau->crunch "kernel must be 'fast or 'rcl" kernel)))))
      (values
       (append-map (lambda (k)
                     (let* ((def (car k))
                            (name (caadr def))
                            (salt-error? (eq? name (caddr names))))
                       (list `(: (,name ,@(cdr k) ,@(if salt-error? '() extra-types)) void) def)))
                   kernels)
       (append (list (cons 'step (car names)) (cons 'dense (cadr names)))
               (if (eq? kernel 'rcl) (list (cons 'salt-error (caddr names))) '())))))

  ;;;; ------------------------------------------------------------
  ;;;; Stepper over compiled kernels
  ;;;; ------------------------------------------------------------

  ;; A stepper (the protocol of ode-erk) for tableau tab on f64vectors of
  ;; dimension n, over kernels, an alist from step, dense and salt-error to
  ;; the procedures of a module generated by tableau->crunch with the same
  ;; tab and kernel.  extra is a procedure of no arguments returning the
  ;; list of extra arguments to pass to the kernels.  The right-hand side is
  ;; compiled into the kernels; the rhs! argument of stepper-step! is not
  ;; used, and that of stepper-dense! only by the Hermite fallback of a
  ;; tableau without FSAL or continuous extension, to evaluate f once at
  ;; the end of the step, as ode-erk does.
  (define (make-crunch-stepper tab kernels n #!key (kernel 'fast) (extra (lambda () '())))
    (let* ((s (tableau-stages tab))
           (step (alist-ref 'step kernels))
           (dense (alist-ref 'dense kernels))
           (salt-error (alist-ref 'salt-error kernels))
           (fsal (and (eq? kernel 'fast) (tableau-fsal? tab)))
           (has-dense (and (tableau-dense tab) #t))
           (has-error (and (tableau-bhat tab) #t))
           (ks (list-tabulate s (lambda (i) (make-f64vector n 0.0))))
           (klast (last ks))
           (ytmp (make-f64vector n 0.0)) (tvs (make-f64vector 1 0.0))
           (dummy-err (make-f64vector n 0.0)) (f1 (make-f64vector n 0.0))
           (sc (make-f64vector 4 0.0)) (dsc (make-f64vector 3 0.0)) (esc (make-f64vector 2 0.0))
           (vs (make-f64-vspace n))
           (k1-valid #f) (fsal-pending #f) (f1-valid #f))
      (define (copy! dst src)
        (do ((i 0 (fx+ i 1))) ((fx= i n)) (f64vector-set! dst i (f64vector-ref src i))))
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

       ((stepper-step! self rhs! t y h ynew err)
        (let ((mode (cond ((eq? kernel 'rcl) 0.0)
                          (fsal-pending (set! fsal-pending #f) 2.0)
                          (k1-valid 1.0)
                          (else 0.0))))
          (f64vector-set! sc 0 t) (f64vector-set! sc 1 h) (f64vector-set! sc 2 mode)
          (f64vector-set! sc 3 (if err 1.0 0.0))
          (apply step sc y ynew (or err dummy-err) (append ks (list ytmp tvs) (extra)))
          (set! k1-valid #t)
          (set! f1-valid #f)
          (cond ((eq? kernel 'rcl) s)
                ((fp= mode 0.0) s)
                (else (fx- s 1)))))

       ((stepper-accept! self)
        (unless (eq? kernel 'rcl)
          (set! k1-valid #f)
          (when fsal (set! fsal-pending #t))))

       ((stepper-invalidate! self)
        (set! k1-valid #f)
        (set! fsal-pending #f))

       ((stepper-dense! self rhs! theta t0 h y0 y1 out)
        (let ((nfe (if (or (eq? kernel 'rcl) has-dense fsal f1-valid (fp= theta 0.0) (fp= theta 1.0))
                       0
                       (begin (rhs! (fp+ t0 h) y1 f1) (set! f1-valid #t) 1))))
          (f64vector-set! dsc 0 t0) (f64vector-set! dsc 1 h) (f64vector-set! dsc 2 theta)
          (apply dense dsc y0 y1 out (append ks (list (if fsal klast f1)) (extra)))
          nfe))

       ((stepper-salt-error! self err abstol reltol)
        (unless salt-error
          (error 'stepper-salt-error! "only the rcl kernel scales errors as rk.sml does"))
        (f64vector-set! esc 0 abstol) (f64vector-set! esc 1 reltol)
        (salt-error esc err klast)
        err))))

) ; end module ode-codegen
