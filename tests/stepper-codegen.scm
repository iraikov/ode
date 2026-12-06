;;;; tests/stepper-codegen.scm
;;;;
;;;; Tests for CRUNCH problems and the steppers generated for them
;;;; (ode-codegen): for every explicit tableau of the catalog, the compiled
;;;; 'float stepper equals make-erk-stepper and the compiled 'rcl stepper
;;;; equals make-rcl-stepper on the Scheme twin of the problem, bit for bit
;;;; (steps, error estimates, dense output, FSAL reuse); the compiled 'rcl
;;;; stepper reproduces salt's rk.sml trace; the interpreted module
;;;; computes the same.  A solver on a CRUNCH problem equals the solver on
;;;; its Scheme twin, with context arguments set in place or replaced.
;;;; Included from run.scm after crunch-units.scm.

(test-group "steppers generated as CRUNCH"
  (define explicit-tableaus
    (list euler heun-euler kutta3 rk4 rk4-38 bs32 rkf45 rkn34 dopri5
          oz3 oz4 oz5 verner65 fehlberg78))
  (define rcl-tableaus (filter tableau-dense explicit-tableaus))

  ;; Right-hand sides, in CRUNCH and in Scheme with the same operations:
  ;; Van der Pol (mu = 1) and the time-dependent y0' = cos t, y1' = y0 cos t.
  (define rhs-unit
    (crunch-unit t_rhs (export vdp cosine)
      (: (vdp f64vector f64vector f64vector) void)
      (define (vdp tv y dy)
        (begin
          (f64vector-set! dy 0 (f64vector-ref y 1))
          (f64vector-set! dy 1 (- (* (* 1.0 (- 1.0 (* (f64vector-ref y 0) (f64vector-ref y 0))))
                                     (f64vector-ref y 1))
                                  (f64vector-ref y 0)))))
      (: (cosine f64vector f64vector f64vector) void)
      (define (cosine tv y dy)
        (let ((ct (cos (f64vector-ref tv 0))))
          (f64vector-set! dy 0 ct)
          (f64vector-set! dy 1 (* (f64vector-ref y 0) ct))))))
  (define (vdp t y yd)
    (f64vector-set! yd 0 (f64vector-ref y 1))
    (f64vector-set! yd 1 (fp- (fp* (fp* 1.0 (fp- 1.0 (fp* (f64vector-ref y 0) (f64vector-ref y 0))))
                                    (f64vector-ref y 1))
                               (f64vector-ref y 0))))
  (define (cosine t y yd)
    (let ((ct (cos t)))
      (f64vector-set! yd 0 ct)
      (f64vector-set! yd 1 (fp* (f64vector-ref y 0) ct))))
  ;; CRUNCH problems of both right-hand sides, with their Scheme twins
  ;; and initial values; each call makes new problem objects.
  (define (crunch-problems)
    `((vdp ,(make-crunch-problem n: 2 unit: rhs-unit rhs: '(vdp time: tv state: y out: dy))
           ,vdp ,(f64vector 2.0 0.0))
      (cos ,(make-crunch-problem n: 2 unit: rhs-unit rhs: '(cosine time: tv state: y out: dy))
           ,cosine ,(f64vector 0.5 1.0))))
  (define problems (crunch-problems))
  (define methods
    (append (map (lambda (tab) (erk-method tab)) explicit-tableaus)
            (map (lambda (tab) (erk-method tab kernel: 'rcl)) rcl-tableaus)))
  ;; (method . problem) for every method and problem: one module
  (define (pairs-of probs ms)
    (append-map (lambda (prob) (map (lambda (m) (cons m (cadr prob))) ms)) probs))
  (define cache (create-temporary-directory))

  (define (same? a b)
    (let loop ((i 0))
      (or (= i (f64vector-length a))
          (and (eqv? (f64vector-ref a i) (f64vector-ref b i)) (loop (+ i 1))))))

  ;; Runs the reference and the compiled stepper side by side; returns the
  ;; number of values that differ, out of the number compared.
  (define (compare ref cmp y0 kernel)
    (let ((y (f64vector-copy y0)) (yr (make-f64vector 2)) (yc (make-f64vector 2))
          (er (make-f64vector 2)) (ec (make-f64vector 2))
          (ur (make-f64vector 2)) (uc (make-f64vector 2))
          (h 0.05) (bad 0) (count 0))
      (define (check! a b) (set! count (+ count 1)) (unless (same? a b) (set! bad (+ bad 1))))
      (do ((k 0 (+ k 1)) (t 0.0 (fp+ t h))) ((= k 200))
        (when (= k 100) (stepper-invalidate! ref) (stepper-invalidate! cmp))
        (let ((nr (stepper-step! ref t y h yr er))
              (nc (stepper-step! cmp t y h yc ec)))
          (set! count (+ count 1)) (unless (= nr nc) (set! bad (+ bad 1)))
          (check! yr yc)
          (when (stepper-embedded-order ref)
            (when (eq? kernel 'rcl)
              (stepper-scale-error! ref er 1e-6 1e-3)
              (stepper-scale-error! cmp ec 1e-6 1e-3))
            (check! er ec))
          (for-each (lambda (theta)
                      (stepper-dense! ref theta t h y yr ur)
                      (stepper-dense! cmp theta t h y yc uc)
                      (check! ur uc))
                    '(0.25 0.5 0.75))
          (stepper-accept! ref) (stepper-accept! cmp)
          (do ((i 0 (+ i 1))) ((= i 2)) (f64vector-set! y i (f64vector-ref yr i)))))
      (values bad count)))

  (define (f64vector-copy v) (list->f64vector (f64vector->list v)))

  (test-assert "the module compiles" (crunch-link (pairs-of problems methods) cache-directory: cache))
  (for-each
   (lambda (prob)
     (for-each
      (lambda (m)
        (let ((ref (method-stepper m (make-ode-problem n: 2 rhs: (caddr prob))))
              (cmp (method-stepper m (cadr prob))))
          (receive (bad count) (compare ref cmp (cadddr prob) (method-kernel m))
            (test (format "~a, ~a ~a: 0 of ~a values differ" (car prob) (method-name m) (method-kernel m) count)
                  0 bad))))
      methods))
   problems)

  ;; salt's rk.sml trace, reproduced by the compiled 'rcl stepper
  (let ((field (lambda (e key) (cdr (assq key e))))
        (vdp-problem (cadr (assq 'vdp problems))))
    (for-each
     (lambda (entry)
       (let* ((name (car (field entry 'name)))
              (h (bits->flonum (car (field entry 'h))))
              (abstol (bits->flonum (car (field entry 'abstol))))
              (reltol (bits->flonum (car (field entry 'reltol))))
              (st (method-stepper (erk-method (catalog-ref name) kernel: 'rcl) vdp-problem))
              (y (list->f64vector (map bits->flonum (field entry 'y0))))
              (yn (make-f64vector 2)) (err (make-f64vector 2)) (u (make-f64vector 2))
              (mismatches 0) (count 0))
         (define (check! expected actual)
           (set! count (+ count 1))
           (unless (fp= expected actual) (set! mismatches (+ mismatches 1))))
         (let loop ((rows (field entry 'steps)) (t 0.0))
           (unless (null? rows)
             (let ((row (map bits->flonum (car rows))))
               (stepper-step! st t y h yn err)
               (stepper-scale-error! st err abstol reltol)
               (check! (list-ref row 1) (f64vector-ref yn 0))
               (check! (list-ref row 2) (f64vector-ref yn 1))
               (check! (list-ref row 3) (f64vector-ref err 0))
               (check! (list-ref row 4) (f64vector-ref err 1))
               (for-each (lambda (theta k)
                           (stepper-dense! st theta t h y yn u)
                           (check! (list-ref row k) (f64vector-ref u 0))
                           (check! (list-ref row (+ k 1)) (f64vector-ref u 1)))
                         '(0.25 0.5 0.75) '(5 7 9))
               ;; each step starts from the last result
               (stepper-accept! st)
               (f64vector-set! y 0 (f64vector-ref yn 0))
               (f64vector-set! y 1 (f64vector-ref yn 1))
               (loop (cdr rows) (fp+ t h)))))
         (test (format "compiled ~a reproduces rk.sml: 0 of ~a values differ" name count) 0 mismatches)))
     (read-all (data-file "rk-sml-steps-vdp.scm"))))

  ;; the interpreted module computes the same
  (let* ((iprobs (crunch-problems))
         (ms (list (erk-method dopri5) (erk-method dopri5 kernel: 'rcl) (erk-method fehlberg78))))
    (test-assert "interpreted, not compiled" (not (crunch-link (pairs-of iprobs ms) backend: 'interpreted)))
    (for-each
     (lambda (m)
       (let ((a (method-stepper m (cadr (assq 'vdp problems))))
             (b (method-stepper m (cadr (assq 'vdp iprobs)))))
         (receive (bad count) (compare a b (f64vector 2.0 0.0) (method-kernel m))
           (test (format "interpreted ~a ~a equals compiled: 0 of ~a differ" (method-name m) (method-kernel m) count)
                 0 bad))))
     ms))

  ;; the cache is reused; a failing compiler falls back to interpretation
  (test-assert "a cached module is loaded"
               (crunch-link (pairs-of (crunch-problems) methods) cache-directory: cache))
  (let ((msg #f))
    (test-assert "a failing compiler gives interpreted code"
                 (and (not (crunch-link (pairs-of (crunch-problems) (list (erk-method rk4)))
                                        cache-directory: (create-temporary-directory) csc: "/bin/false"
                                        on-failure: (lambda (m) (set! msg m))))
                      msg)))
  (delete-directory cache #t))

(test-group "solvers on CRUNCH problems"
  (define rhs-unit
    (crunch-unit s_rhs (export vdp vdpmu)
      (: (vdp f64vector f64vector f64vector) void)
      (define (vdp tv y dy)
        (begin
          (f64vector-set! dy 0 (f64vector-ref y 1))
          (f64vector-set! dy 1 (- (* (* 1.0 (- 1.0 (* (f64vector-ref y 0) (f64vector-ref y 0))))
                                     (f64vector-ref y 1))
                                  (f64vector-ref y 0)))))
      ;; Van der Pol with mu a context argument, before the state
      (: (vdpmu f64vector f64vector f64vector f64vector) void)
      (define (vdpmu tv mu y dy)
        (begin
          (f64vector-set! dy 0 (f64vector-ref y 1))
          (f64vector-set! dy 1 (- (* (* (f64vector-ref mu 0) (- 1.0 (* (f64vector-ref y 0) (f64vector-ref y 0))))
                                     (f64vector-ref y 1))
                                  (f64vector-ref y 0)))))))
  (define (vdp-mu mu)
    (lambda (t y yd)
      (f64vector-set! yd 0 (f64vector-ref y 1))
      (f64vector-set! yd 1 (fp- (fp* (fp* mu (fp- 1.0 (fp* (f64vector-ref y 0) (f64vector-ref y 0))))
                                      (f64vector-ref y 1))
                                 (f64vector-ref y 0)))))
  (define (vdp-problem)
    (make-crunch-problem n: 2 unit: rhs-unit rhs: '(vdp time: tv state: y out: dy)))
  (define cache (create-temporary-directory))

  ;; y at t = 1 ... 5 and the statistics of solver s from (2, 0)
  (define (run s #!optional (interp #f))
    (let ((y (make-f64vector 2)) (u (make-f64vector 2)))
      (solver-init! s 0.0 (f64vector 2.0 0.0))
      (let ((ys (map (lambda (tout)
                       (solver-advance! s tout y)
                       (when interp
                         (receive (t0 t1) (solver-last-step-bounds s)
                           (solver-interpolate! s (* 0.5 (+ t0 t1)) u)))
                       (append (f64vector->list y) (if interp (f64vector->list u) '())))
                     '(1.0 2.0 3.0 4.0 5.0))))
        (list ys (solver-statistics s)))))

  (parameterize ((ode-crunch-cache-directory cache))
    (let ((p (vdp-problem)) (q (make-ode-problem n: 2 rhs: (vdp-mu 1.0))))
      (test "a solver links an unlinked problem; it equals the Scheme solver"
            (run (make-ode-solver (erk-method dopri5) q rtol: 1e-8 atol: 1e-10))
            (run (make-ode-solver (erk-method dopri5) p rtol: 1e-8 atol: 1e-10)))
      (test "'rcl kernel" (run (make-ode-solver (erk-method oz5 kernel: 'rcl) q rtol: 1e-8 atol: 1e-10))
            (run (make-ode-solver (erk-method oz5 kernel: 'rcl) p rtol: 1e-8 atol: 1e-10)))
      (test "Hermite dense output uses the compiled right-hand side"
            (run (make-ode-solver (erk-method rk4) q fixed-step: 0.01) #t)
            (run (make-ode-solver (erk-method rk4) p fixed-step: 0.01) #t))
      (let ((a (make-f64vector 2)) (b (make-f64vector 2)) (y (f64vector 0.3 -1.2)))
        ((problem-rhs! p) 0.5 y a) ((problem-rhs! q) 0.5 y b)
        (test "the compiled right-hand side equals the Scheme one" (f64vector->list b) (f64vector->list a)))))

  ;; a context argument, set in place and replaced
  (parameterize ((ode-crunch-cache-directory cache))
    (let* ((mu (f64vector 1.0))
           (p (make-crunch-problem n: 2 unit: rhs-unit rhs: '(vdpmu time: tv state: y out: dy)
                                   context: `((mu f64vector ,mu))))
           (m (erk-method dopri5)))
      (test "the context" (list mu) (problem-context p))
      (test "context mu = 1" (run (make-ode-solver m (make-ode-problem n: 2 rhs: (vdp-mu 1.0)) rtol: 1e-8))
            (run (make-ode-solver m p rtol: 1e-8)))
      (f64vector-set! mu 0 2.0)
      (test "context changed in place" (run (make-ode-solver m (make-ode-problem n: 2 rhs: (vdp-mu 2.0)) rtol: 1e-8))
            (run (make-ode-solver m p rtol: 1e-8)))
      (crunch-problem-set-context! p 'mu (f64vector 0.5))
      (test "context replaced" (run (make-ode-solver m (make-ode-problem n: 2 rhs: (vdp-mu 0.5)) rtol: 1e-8))
            (run (make-ode-solver m p rtol: 1e-8)))
      (test-assert "a context value of the wrong type is an error"
                   (raises? (lambda () (crunch-problem-set-context! p 'mu (s64vector 1)))))))

  (test-assert "a missing role is an error"
               (raises? (lambda () (make-crunch-problem n: 2 unit: rhs-unit rhs: '(vdp time: tv state: y)))))
  (test-assert "a parameter outside the roles and the context is an error"
               (raises? (lambda () (make-crunch-problem n: 2 unit: rhs-unit rhs: '(vdpmu time: tv state: y out: dy)))))
  (test-assert "a context value of the wrong type is an error"
               (raises? (lambda () (make-crunch-problem n: 2 unit: rhs-unit rhs: '(vdpmu time: tv state: y out: dy)
                                                        context: `((mu s64vector ,(f64vector 1.0)))))))
  (test-assert "an unknown kernel is an error"
               (raises? (lambda () (make-crunch-problem n: 2 unit: rhs-unit rhs: '(vdq time: tv state: y out: dy)))))
  (delete-directory cache #t))
