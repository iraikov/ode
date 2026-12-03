;;;; tests/stepper-codegen.scm
;;;;
;;;; Tests for steppers generated from tableaus as CRUNCH (ode-codegen) and
;;;; compiled with ode-crunch: for every explicit tableau of the catalog,
;;;; the compiled 'fast stepper equals make-erk-stepper and the compiled
;;;; 'rcl stepper equals make-rcl-stepper bit for bit (steps, error
;;;; estimates, dense output, FSAL reuse); the compiled 'rcl stepper
;;;; reproduces salt's rk.sml trace; the interpreted module computes the
;;;; same.  Included from run.scm after explicit-solver.scm.

(test-group "steppers generated as CRUNCH"
  (define explicit-tableaus
    (list euler heun-euler kutta3 rk4 rk4-38 bs32 rkf45 rkn34 dopri5
          oz3 oz4 oz5 verner65 fehlberg78))
  (define rcl-tableaus (filter tableau-dense explicit-tableaus))

  ;; Right-hand sides, in CRUNCH and in Scheme with the same operations:
  ;; Van der Pol (mu = 1) and the time-dependent y0' = cos t, y1' = y0 cos t.
  (define vdp-name (string->symbol (string-append "t_" crunch-id-placeholder "_vdp")))
  (define cos-name (string->symbol (string-append "t_" crunch-id-placeholder "_cos")))
  (define rhs-forms
    `((: (,vdp-name f64vector f64vector f64vector) void)
      (define (,vdp-name tv y dy)
        (begin
          (f64vector-set! dy 0 (f64vector-ref y 1))
          (f64vector-set! dy 1 (- (* (* 1.0 (- 1.0 (* (f64vector-ref y 0) (f64vector-ref y 0))))
                                     (f64vector-ref y 1))
                                  (f64vector-ref y 0)))))
      (: (,cos-name f64vector f64vector f64vector) void)
      (define (,cos-name tv y dy)
        (let ((ct (cos (f64vector-ref tv 0))))
          (f64vector-set! dy 0 ct)
          (f64vector-set! dy 1 (* (f64vector-ref y 0) ct))))))
  (define (vdp! t y yd)
    (f64vector-set! yd 0 (f64vector-ref y 1))
    (f64vector-set! yd 1 (fp- (fp* (fp* 1.0 (fp- 1.0 (fp* (f64vector-ref y 0) (f64vector-ref y 0))))
                                    (f64vector-ref y 1))
                               (f64vector-ref y 0))))
  (define (cos! t y yd)
    (let ((ct (cos t)))
      (f64vector-set! yd 0 ct)
      (f64vector-set! yd 1 (fp* (f64vector-ref y 0) ct))))
  (define problems `((vdp ,vdp-name ,vdp! ,(f64vector 2.0 0.0)) (cos ,cos-name ,cos! ,(f64vector 0.5 1.0))))

  ;; One module with both kernels of every tableau, for both problems.
  (define module-parts
    (append-map
     (lambda (prob)
       (append-map
        (lambda (kernel)
          (map (lambda (tab)
                 (receive (forms install)
                     (tableau->crunch tab kernel: kernel
                                      prefix: (string-append "t_" crunch-id-placeholder "_"
                                                             (symbol->string (car prob)))
                                      rhs-call: (lambda (tv y out) `(,(cadr prob) ,tv ,y ,out)))
                   (list (list (car prob) kernel (tableau-name tab)) forms install)))
               (if (eq? kernel 'fast) explicit-tableaus rcl-tableaus)))
        '(fast rcl)))
     problems))
  (define text
    (crunch-module-text
     (append rhs-forms (append-map cadr module-parts))
     (append-map (lambda (part)
                   (map (lambda (k) (cons (list (car part) (car k)) (cdr k))) (caddr part)))
                 module-parts)))
  (define cache (create-temporary-directory))

  ;; The kernels of (problem kernel tableau-name) from an installed alist.
  (define (kernels-of installed key)
    (filter-map (lambda (e) (and (equal? (car (car e)) key) (cons (cadr (car e)) (cdr e)))) installed))

  (define (same? a b)
    (let loop ((i 0))
      (or (= i (f64vector-length a))
          (and (eqv? (f64vector-ref a i) (f64vector-ref b i)) (loop (+ i 1))))))

  ;; Runs the reference and the compiled stepper side by side; returns the
  ;; number of values that differ, out of the number compared.
  (define (compare ref cmp rhs! y0 kernel)
    (let ((y (f64vector-copy y0)) (yr (make-f64vector 2)) (yc (make-f64vector 2))
          (er (make-f64vector 2)) (ec (make-f64vector 2))
          (ur (make-f64vector 2)) (uc (make-f64vector 2))
          (h 0.05) (bad 0) (count 0))
      (define (check! a b) (set! count (+ count 1)) (unless (same? a b) (set! bad (+ bad 1))))
      (do ((k 0 (+ k 1)) (t 0.0 (fp+ t h))) ((= k 200))
        (when (= k 100) (stepper-invalidate! ref) (stepper-invalidate! cmp))
        (let ((nr (stepper-step! ref rhs! t y h yr er))
              (nc (stepper-step! cmp rhs! t y h yc ec)))
          (set! count (+ count 1)) (unless (= nr nc) (set! bad (+ bad 1)))
          (check! yr yc)
          (when (stepper-embedded-order ref)
            (when (eq? kernel 'rcl)
              (stepper-salt-error! ref er 1e-6 1e-3)
              (stepper-salt-error! cmp ec 1e-6 1e-3))
            (check! er ec))
          (for-each (lambda (theta)
                      (stepper-dense! ref rhs! theta t h y yr ur)
                      (stepper-dense! cmp rhs! theta t h y yc uc)
                      (check! ur uc))
                    '(0.25 0.5 0.75))
          (stepper-accept! ref) (stepper-accept! cmp)
          (do ((i 0 (+ i 1))) ((= i 2)) (f64vector-set! y i (f64vector-ref yr i)))))
      (values bad count)))

  (define (f64vector-copy v) (list->f64vector (f64vector->list v)))

  (receive (installed compiled?) (crunch-compile-module text cache-directory: cache)
    (test-assert "the module compiles" compiled?)
    (for-each
     (lambda (part)
       (let* ((key (car part)) (prob (assq (car key) problems))
              (kernel (cadr key)) (tab (catalog-ref (caddr key)))
              (ref (if (eq? kernel 'fast)
                       (make-erk-stepper tab (make-f64-vspace 2))
                       (make-rcl-stepper tab 2)))
              (cmp (make-crunch-stepper tab (kernels-of installed key) 2 kernel: kernel)))
         (receive (bad count) (compare ref cmp (caddr prob) (cadddr prob) kernel)
           (test (format "~a, ~a ~a: 0 of ~a values differ" (car key) (caddr key) kernel count) 0 bad))))
     module-parts)

    ;; salt's rk.sml trace, reproduced by the compiled 'rcl stepper
    (let ((field (lambda (e key) (cdr (assq key e)))))
      (for-each
       (lambda (entry)
         (let* ((name (car (field entry 'name)))
                (h (bits->flonum (car (field entry 'h))))
                (abstol (bits->flonum (car (field entry 'abstol))))
                (reltol (bits->flonum (car (field entry 'reltol))))
                (st (make-crunch-stepper (catalog-ref name) (kernels-of installed (list 'vdp 'rcl name)) 2
                                         kernel: 'rcl))
                (y (list->f64vector (map bits->flonum (field entry 'y0))))
                (yn (make-f64vector 2)) (err (make-f64vector 2)) (u (make-f64vector 2))
                (mismatches 0) (count 0))
           (define (check! expected actual)
             (set! count (+ count 1))
             (unless (fp= expected actual) (set! mismatches (+ mismatches 1))))
           (let loop ((rows (field entry 'steps)) (t 0.0))
             (unless (null? rows)
               (let ((row (map bits->flonum (car rows))))
                 (stepper-step! st vdp! t y h yn err)
                 (stepper-salt-error! st err abstol reltol)
                 (check! (list-ref row 1) (f64vector-ref yn 0))
                 (check! (list-ref row 2) (f64vector-ref yn 1))
                 (check! (list-ref row 3) (f64vector-ref err 0))
                 (check! (list-ref row 4) (f64vector-ref err 1))
                 (for-each (lambda (theta k)
                             (stepper-dense! st vdp! theta t h y yn u)
                             (check! (list-ref row k) (f64vector-ref u 0))
                             (check! (list-ref row (+ k 1)) (f64vector-ref u 1)))
                           '(0.25 0.5 0.75) '(5 7 9))
                 (f64vector-set! y 0 (f64vector-ref yn 0))
                 (f64vector-set! y 1 (f64vector-ref yn 1))
                 (loop (cdr rows) (fp+ t h)))))
           (test (format "compiled ~a reproduces rk.sml: 0 of ~a values differ" name count) 0 mismatches)))
       (read-all (data-file "rk-sml-steps-vdp.scm"))))

    ;; the interpreted module computes the same
    (receive (interp c2) (crunch-compile-module text backend: 'interpreted)
      (test-assert "interpreted, not compiled" (not c2))
      (for-each
       (lambda (key)
         (let* ((tab (catalog-ref (caddr key))) (kernel (cadr key))
                (a (make-crunch-stepper tab (kernels-of installed key) 2 kernel: kernel))
                (b (make-crunch-stepper tab (kernels-of interp key) 2 kernel: kernel)))
           (receive (bad count) (compare a b vdp! (f64vector 2.0 0.0) kernel)
             (test (format "interpreted ~a ~a equals compiled: 0 of ~a differ" (caddr key) kernel count) 0 bad))))
       '((vdp fast dopri5) (vdp rcl dopri5) (vdp fast fehlberg78)))))

  ;; the cache is reused; a failing compiler falls back to interpretation
  (receive (installed compiled?) (crunch-compile-module text cache-directory: cache)
    (test-assert "a cached module is loaded" compiled?))
  (let ((msg #f))
    (receive (installed compiled?)
        (crunch-compile-module text cache-directory: (create-temporary-directory) csc: "/bin/false"
                               on-failure: (lambda (m) (set! msg m)))
      (test-assert "a failing compiler gives interpreted code" (and (not compiled?) msg (pair? installed)))))
  (delete-directory cache #t))
