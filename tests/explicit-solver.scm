;;;; tests/explicit-solver.scm
;;;;
;;;; Tests for the explicit solver core: vector space, steppers, dense
;;;; output, step control and the solver driver.  Included from run.scm.

(import (chicken flonum) (chicken number-vector) ode-vspace ode-erk ode-control ode-problem ode-method
        ode-solver)

;;;; Test problems -------------------------------------------------

;; y' = -y
(define (decay t y yd) (f64vector-set! yd 0 (fpneg (f64vector-ref y 0))))

;; harmonic oscillator: y0' = y1, y1' = -y0; exact (cos t, -sin t)
(define (osc t y yd)
  (f64vector-set! yd 0 (f64vector-ref y 1))
  (f64vector-set! yd 1 (fpneg (f64vector-ref y 0))))

(define (osc-exact t) (f64vector (cos t) (- (sin t))))

(define (max-diff a b)
  (let loop ((i 0) (m 0.0))
    (if (= i (f64vector-length a)) m
        (loop (+ i 1) (max m (abs (- (f64vector-ref a i) (f64vector-ref b i))))))))

;; Restricted three-body problem (Arenstorf orbit), Hairer-Norsett-Wanner I, II.0
(define arenstorf-mu 0.012277471)
(define (arenstorf t y yd)
  (let* ((mu arenstorf-mu) (mup (- 1.0 mu))
         (y1 (f64vector-ref y 0)) (y2 (f64vector-ref y 1))
         (y1d (f64vector-ref y 2)) (y2d (f64vector-ref y 3))
         (d1 (expt (+ (expt (+ y1 mu) 2) (* y2 y2)) 1.5))
         (d2 (expt (+ (expt (- y1 mup) 2) (* y2 y2)) 1.5)))
    (f64vector-set! yd 0 y1d)
    (f64vector-set! yd 1 y2d)
    (f64vector-set! yd 2 (- (+ y1 (* 2.0 y2d)) (* mup (/ (+ y1 mu) d1)) (* mu (/ (- y1 mup) d2))))
    (f64vector-set! yd 3 (- (- y2 (* 2.0 y1d)) (* mup (/ y2 d1)) (* mu (/ y2 d2))))))
(define arenstorf-y0 (f64vector 0.994 0.0 0.0 -2.00158510637908252240537862224))
(define arenstorf-period 17.0652165601579625588917206249)

(define explicit-catalog
  (filter tableau-explicit? catalog))

;; Global error at t = 1 of the oscillator with fixed step h.
(define (osc-error tab h)
  (let ((s (make-ode-solver (erk-method tab) (make-ode-problem n: 2 rhs: osc) fixed-step: h)) (o (make-f64vector 2)))
    (solver-init! s 0.0 (f64vector 1.0 0.0))
    (solver-advance! s 1.0 o)
    (max-diff o (osc-exact 1.0))))

;; Largest dense-output error over one step of size h from the exact
;; state at t0 = 0.3 (theta on a grid of 50 points).
(define (dense-local-error tab h)
  (let ((s (make-ode-solver (erk-method tab) (make-ode-problem n: 2 rhs: osc) fixed-step: h)) (o (make-f64vector 2)) (u (make-f64vector 2)))
    (solver-init! s 0.3 (osc-exact 0.3))
    (solver-advance! s 0.0 o 'one-step)
    (let loop ((i 1) (m 0.0))
      (if (= i 50) m
          (let ((tq (+ 0.3 (* h (/ i 50.0)))))
            (solver-interpolate! s tq u)
            (loop (+ i 1) (max m (max-diff u (osc-exact tq)))))))))

(define (observed-order f h)
  (/ (log (/ (f h) (f (/ h 2.0)))) (log 2.0)))

;;;; Vector space ---------------------------------------------------
(test-group "vector space"
  (let* ((vs (make-f64-vspace 3))
         (x (f64vector 1.0 2.0 3.0)) (a (f64vector 1.0 0.0 -1.0)) (b (f64vector 0.5 0.5 0.5))
         (d (vspace-new vs)))
    (test "dimension" 3 (vspace-dimension vs))
    (vspace-lincomb! vs d x 2.0 (f64vector 3.0 -1.0) (vector a b))
    (test "lincomb x + h(3a - b)" '(6.0 1.0 -4.0) (f64vector->list d))
    (vspace-lincomb! vs d #f 1.0 (f64vector 2.0) (vector a))
    (test "lincomb without x" '(2.0 0.0 -2.0) (f64vector->list d))
    (vspace-axpy! vs d 2.0 a x)
    (test "axpy" '(3.0 2.0 1.0) (f64vector->list d))
    (test "max norm" 2.0 (vspace-max-norm vs (f64vector 1.0 -4.0 2.0) (f64vector 0.5 0.5 0.5)))
    (test "wrms norm" (sqrt (/ 14.0 3.0)) (vspace-wrms-norm vs (f64vector 1.0 2.0 3.0) (f64vector 1.0 1.0 1.0)))))

;;;; Orders -----------------------------------------------------------
(test-group "observed step order (fixed steps)"
  (for-each
   (lambda (tab)
     (let* ((p (tableau-order tab))
            (h (if (>= p 6) 0.25 0.1))
            (q (observed-order (lambda (h) (osc-error tab h)) h)))
       (test-assert (format "~a: order ~a, observed ~a" (tableau-name tab) p q)
                    (< (- p 0.35) q (+ p 0.35)))))
   explicit-catalog))

(test-group "observed dense-output order (one step from the exact state)"
  ;; Local error of a uniform-order-q interpolant is O(h^(q+1)).
  (for-each
   (lambda (tab)
     (let* ((qd (if (tableau-dense tab) (tableau-dense-order tab) 3))
            (q (observed-order (lambda (h) (dense-local-error tab h)) 0.2)))
       (test-assert (format "~a: dense order ~a, observed local exponent ~a" (tableau-name tab) qd q)
                    (> q (+ qd 0.6)))))
   (list dopri5 oz3 oz4 oz5 rk4 bs32 verner65)))

;;;; Adaptive stepping ---------------------------------------------
(test-group "adaptive stepping"
  (define (arenstorf-error rtol)
    (let ((s (make-ode-solver (erk-method dopri5) (make-ode-problem n: 4 rhs: arenstorf) rtol: rtol atol: rtol)) (o (make-f64vector 4)))
      (solver-init! s 0.0 arenstorf-y0)
      (solver-advance! s arenstorf-period o)
      (values (max-diff o arenstorf-y0) (solver-statistics s))))
  (let-values (((e7 st7) (arenstorf-error 1e-7))
               ((e10 st10) (arenstorf-error 1e-10)))
    (test-assert (format "Arenstorf orbit closes, rtol 1e-10: error ~a" e10) (< e10 1e-5))
    (test-assert (format "tighter tolerance, smaller error (~a < ~a)" e10 e7) (< e10 (* 0.01 e7)))
    (test-assert "tighter tolerance, more steps"
                 (> (cdr (assq 'steps st10)) (cdr (assq 'steps st7)))))
  ;; FSAL: after the first step, each attempted DOPRI5 step costs 6
  ;; evaluations; the start costs 2 (initial step size) + 1 (first stage).
  (let ((s (make-ode-solver (erk-method dopri5) (make-ode-problem n: 4 rhs: arenstorf) rtol: 1e-8 atol: 1e-8)) (o (make-f64vector 4)))
    (solver-init! s 0.0 arenstorf-y0)
    (solver-advance! s 5.0 o)
    (let* ((st (solver-statistics s))
           (n (cdr (assq 'steps st))) (r (cdr (assq 'rejected st))) (f (cdr (assq 'rhs-evaluations st))))
      (test "FSAL evaluation count" (+ 3 (* 6 (+ n r))) (+ f 0))))
  ;; Every explicit embedded pair runs adaptively on the oscillator.
  (for-each
   (lambda (tab)
     (let ((s (make-ode-solver (erk-method tab) (make-ode-problem n: 2 rhs: osc) rtol: 1e-8 atol: 1e-10)) (o (make-f64vector 2)))
       (solver-init! s 0.0 (f64vector 1.0 0.0))
       (solver-advance! s 10.0 o)
       (test-assert (format "~a adaptive: error ~a" (tableau-name tab) (max-diff o (osc-exact 10.0)))
                    (< (max-diff o (osc-exact 10.0)) 1e-5))))
   (filter tableau-bhat explicit-catalog)))

;;;; Scheduled times ------------------------------------------------
(test-group "scheduled jump and step times"
  ;; y' = -y + u(t), u = 0 before 1.234 and 1 after; right-continuous.
  (define tj 1.234)
  (define (step-input t y yd)
    (f64vector-set! yd 0 (+ (- (f64vector-ref y 0)) (if (>= t tj) 1.0 0.0))))
  (define (exact t)
    (if (< t tj) (exp (- t)) (+ 1.0 (* (- (exp (- tj)) 1.0) (exp (- (- t tj)))))))
  (define (run schedule?)
    (let ((s (make-ode-solver (erk-method dopri5) (make-ode-problem n: 1 rhs: step-input) rtol: 1e-10 atol: 1e-12)) (o (make-f64vector 1)))
      (when schedule? (solver-add-jump-times! s (list tj)))
      (solver-init! s 0.0 (f64vector 1.0))
      (solver-advance! s 3.0 o)
      (values (abs (- (f64vector-ref o 0) (exact 3.0))) (solver-statistics s))))
  (let-values (((e1 st1) (run #t)) ((e0 st0) (run #f)))
    (test "scheduled jump: no rejected steps" 0 (cdr (assq 'rejected st1)))
    (test-assert (format "unscheduled jump: rejected steps (~a)" (cdr (assq 'rejected st0)))
                 (> (cdr (assq 'rejected st0)) 0))
    (test-assert (format "scheduled jump: error ~a" e1) (< e1 1e-10))
    (test-assert "scheduled jump: fewer steps in total"
                 (< (+ (cdr (assq 'steps st1)) (cdr (assq 'rejected st1)))
                    (+ (cdr (assq 'steps st0)) (cdr (assq 'rejected st0))))))
  ;; Output requested at the jump time itself gives the left limit.
  (let ((s (make-ode-solver (erk-method dopri5) (make-ode-problem n: 1 rhs: step-input) rtol: 1e-10 atol: 1e-12)) (o (make-f64vector 1)))
    (solver-add-jump-times! s (list tj))
    (solver-init! s 0.0 (f64vector 1.0))
    (solver-advance! s tj o)
    (test-assert "y(jump time) is the left limit" (< (abs (- (f64vector-ref o 0) (exp (- tj)))) 1e-10)))
  ;; Step times are landed on exactly.
  (let* ((grid (map (lambda (i) (* 0.37 i)) (iota 10 1)))
         (s (make-ode-solver (erk-method dopri5) (make-ode-problem n: 2 rhs: osc) rtol: 1e-6 atol: 1e-9))
         (o (make-f64vector 2)))
    (solver-add-step-times! s grid)
    (solver-init! s 0.0 (f64vector 1.0 0.0))
    (let loop ((ts '()))
      (if (< (solver-t s) 3.7)
          (begin (solver-advance! s 3.7 o 'one-step) (loop (cons (solver-t s) ts)))
          (test "every step time is a step end" '()
                (remove (lambda (g) (memv g ts)) (map exact->inexact grid))))))
  ;; A stop time is never passed.
  (let ((s (make-ode-solver (erk-method dopri5) (make-ode-problem n: 2 rhs: osc))) (o (make-f64vector 2)))
    (solver-set-stop-time! s 2.5)
    (solver-init! s 0.0 (f64vector 1.0 0.0))
    (let loop () (when (< (solver-t s) 2.5) (solver-advance! s 2.5 o 'one-step) (loop)))
    (test "stop time reached exactly" 2.5 (solver-t s))))

;;;; Kernels ----------------------------------------------------------
(test-group "float and rcl kernels agree"
  (for-each
   (lambda (tab)
     (let ((a (make-ode-solver (erk-method tab) (make-ode-problem n: 2 rhs: osc) fixed-step: 0.05))
           (b (make-ode-solver (erk-method tab kernel: 'rcl) (make-ode-problem n: 2 rhs: osc) fixed-step: 0.05))
           (oa (make-f64vector 2)) (ob (make-f64vector 2)))
       (solver-init! a 0.0 (f64vector 1.0 0.0))
       (solver-init! b 0.0 (f64vector 1.0 0.0))
       (solver-advance! a 2.0 oa)
       (solver-advance! b 2.0 ob)
       (test-assert (format "~a: |float - rcl| = ~a" (tableau-name tab) (max-diff oa ob))
                    (< (max-diff oa ob) 1e-13))))
   (list dopri5 oz3 oz4 oz5)))

;;;; rk.sml oracle ------------------------------------------------------
;; Reinterpret a 64-bit IEEE-754 bit pattern (an exact integer) as a flonum.
(define (bits->flonum n)
  (f64vector-ref (bytevector->f64vector/shared (u64vector->bytevector/shared (u64vector n))) 0))

;; The oracle steppers pair row i of A with the stages in stage order,
;; so the trace is replayed with the default stage-order 'forward; the
;; reversed pairing must then disagree with it.
(test-group "rcl kernel matches salt's rk.sml bit for bit"
  ;; Same right-hand side, written with the same operation order as the
  ;; SML oracle: mu * (1 - y0*y0) * y1 - y0.
  (define mu 1.0)
  (define (vdp t y yd)
    (let ((y0 (f64vector-ref y 0)) (y1 (f64vector-ref y 1)))
      (f64vector-set! yd 0 y1)
      (f64vector-set! yd 1 (fp- (fp* (fp* mu (fp- 1.0 (fp* y0 y0))) y1) y0))))
  (define (field e key) (cdr (assq key e)))
  (for-each
   (lambda (entry)
     (let* ((name (car (field entry 'name)))
            (h (bits->flonum (car (field entry 'h))))
            (abstol (bits->flonum (car (field entry 'abstol))))
            (reltol (bits->flonum (car (field entry 'reltol))))
            (st (make-rcl-stepper (catalog-ref name) 2 vdp))
            (rev (make-rcl-stepper (catalog-ref name) 2 vdp stage-order: 'reverse))
            (y (list->f64vector (map bits->flonum (field entry 'y0))))
            (yn (make-f64vector 2)) (err (make-f64vector 2)) (u (make-f64vector 2))
            (mismatches 0) (count 0))
       (define (check! expected actual)
         (set! count (+ count 1))
         ;; fp= rather than eqv?: -0.0 and 0.0 print alike in the oracle
         (unless (fp= expected actual) (set! mismatches (+ mismatches 1))))
       (let loop ((rows (field entry 'steps)) (t 0.0))
         (unless (null? rows)
           (let ((row (map bits->flonum (car rows))))
             (stepper-step! st t y h yn err)
             (stepper-scale-error! st err abstol reltol)
             (check! (list-ref row 0) t)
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
       (test (format "~a: 0 of ~a values differ" name count) 0 (+ mismatches 0))
       (let ((y0 (list->f64vector (map bits->flonum (field entry 'y0)))) (yf (make-f64vector 2)))
         (stepper-step! rev 0.0 y0 h yf #f)
         (test-assert (format "~a: stage-order 'reverse differs from the trace" name)
                      (not (fp= (f64vector-ref yf 0)
                                (bits->flonum (list-ref (car (field entry 'steps)) 1))))))))
   (read-all (data-file "rk-sml-steps-vdp.scm"))))

;;;; ARKODE reference -------------------------------------------------
;; ARKODE's ERKStep, given the same Butcher table and fixed step, forms
;; its sums in a different order, so agreement is to rounding error.
(test-group "float kernel agrees with ARKODE (same tableau, fixed step)"
  (define (vdp t y yd)
    (let ((y0 (f64vector-ref y 0)) (y1 (f64vector-ref y 1)))
      (f64vector-set! yd 0 y1)
      (f64vector-set! yd 1 (fp- (fp* (fp* 1.0 (fp- 1.0 (fp* y0 y0))) y1) y0))))
  (for-each
   (lambda (entry)
     (let* ((name (car (cdr (assq 'name entry))))
            (h (bits->flonum (cadr (assq 'h entry))))
            (outputs (map (lambda (row) (map bits->flonum row)) (cdr (assq 'outputs entry))))
            (s (make-ode-solver (erk-method (catalog-ref name)) (make-ode-problem n: 2 rhs: vdp) fixed-step: h))
            (o (make-f64vector 2)))
       (solver-add-step-times! s (map car outputs))
       (solver-init! s 0.0 (f64vector 2.0 0.0))
       (let ((worst (fold (lambda (row m)
                            (solver-advance! s (car row) o)
                            (max m (abs (- (f64vector-ref o 0) (cadr row)))
                                 (abs (- (f64vector-ref o 1) (caddr row)))))
                          0.0 outputs)))
         (test-assert (format "~a: max |ode - ARKODE| over t in [0, 10] = ~a" name worst)
                      (< worst 1e-11)))))
   (read-all (data-file "arkode-vdp-fixed.scm"))))

(test-group "methods and problems"
  (test-assert "an implicit tableau is not an explicit method" (raises? (lambda () (erk-method gauss2))))
  (test-assert "the 'rcl kernel needs dense output" (raises? (lambda () (erk-method rk4 kernel: 'rcl))))
  (test-assert "an unknown kernel is an error" (raises? (lambda () (erk-method rk4 kernel: 'slow))))
  (test "the method's tableau and kernel" '(dopri5 rcl)
        (let ((m (erk-method dopri5 kernel: 'rcl))) (list (method-name m) (method-kernel m))))
  (test-assert "a problem needs a dimension" (raises? (lambda () (make-ode-problem rhs: osc))))
  (test-assert "a problem needs a procedure" (raises? (lambda () (make-ode-problem n: 2 rhs: 'osc))))
  (let ((p (make-ode-problem n: 2 rhs: osc)))
    (test "a Scheme problem's dimension" 2 (problem-dimension p))
    (test "a Scheme problem has no CRUNCH form" #f (problem-crunch p))
    (test "a Scheme problem has no context" '() (problem-context p))
    ;; the bound stepper evaluates the problem's right-hand side
    (let ((st (method-stepper (erk-method euler) p)) (y1 (make-f64vector 2)))
      (stepper-step! st 0.0 (f64vector 1.0 0.0) 0.5 y1 #f)
      (test "a bound stepper steps with the problem's rhs" '(1.0 -0.5) (f64vector->list y1)))))

(test-group "digital filter controllers"
  (define (close? a b) (<= (abs (- a b)) (* 1e-12 (abs b))))
  (test "H211b coefficients" '(0.25 0.25 0.0 0.25 0.0) (filter-coefficients 'h211b))
  (test "H312b coefficients" '(0.125 0.25 0.125 0.375 0.125) (filter-coefficients 'h312b))
  (test "PI34 is the PI controller's (0.7, -0.4)" '(0.7 -0.4 0.0 0.0 0.0) (filter-coefficients 'pi34))
  (test-assert "an unknown filter is an error" (raises? (lambda () (make-filter-controller 4 filter: 'h999))))
  (test-assert "malformed coefficients are an error"
               (raises? (lambda () (make-filter-controller 4 coefficients: '(1.0 0.0)))))
  (test-assert "an unknown limiter is an error"
               (raises? (lambda () (make-filter-controller 4 limiter: 'hard))))

  ;; on accepted steps, PI34 with clipping proposes what the PI controller does
  (let ((pi (make-pi-controller 4))
        (f (make-filter-controller 4 filter: 'pi34 limiter: 'clip))
        (errs '(0.3 0.8 0.05 0.6 0.95 0.2)))
    (test-assert "PI34 with clipping equals the PI controller on accepted steps"
                 (every (lambda (e) (close? (controller-propose f 0.1 e #t) (controller-propose pi 0.1 e #t)))
                        errs)))

  ;; the smooth limiter, from a neutral history
  (let ((f (make-filter-controller 4 filter: 'h211b)))
    (test "smooth limiter at the tolerance" (* 0.1 (+ 1.0 (atan (- 0.9 1.0))))
          (controller-propose f 0.1 1.0 #t))
    (test-assert "the smooth limiter bounds growth" (< (controller-propose f 0.1 1e-12 #t) (* 0.1 2.6)))
    (controller-reset! f)
    (test "reset restores the neutral history" (* 0.1 (+ 1.0 (atan (- 0.9 1.0))))
          (controller-propose f 0.1 1.0 #t)))

  ;; a rejection shrinks the step, and the next accepted step does not grow
  (let* ((f (make-filter-controller 4 filter: 'h312b))
         (h1 (controller-propose f 0.1 4.0 #f))
         (h2 (controller-propose f h1 1e-6 #t)))
    (test-assert "a rejected step shrinks" (< h1 0.1))
    (test-assert "the step after a rejection does not grow" (<= h2 h1)))

  ;; every filter closes the Arenstorf orbit, through make-ode-solver
  (for-each
   (lambda (name)
     (let ((s (make-ode-solver (erk-method dopri5) (make-ode-problem n: 4 rhs: arenstorf)
                               rtol: 1e-10 atol: 1e-10 controller: name))
           (o (make-f64vector 4)))
       (solver-init! s 0.0 arenstorf-y0)
       (solver-advance! s arenstorf-period o)
       (let ((e (max-diff o arenstorf-y0)) (st (solver-statistics s)))
         (test-assert (format "~a closes the Arenstorf orbit: error ~a, ~a steps, ~a rejected"
                              name e (cdr (assq 'steps st)) (cdr (assq 'rejected st)))
                      (< e 1e-5)))))
   '(pi pi42 pi33 h211pi h211b h312pid h312b)))

(test-group "controller state"
  ;; proposals for a sequence of (err . accepted?) from the controller's
  ;; current history
  (define (proposals ctl steps)
    (map (lambda (s) (controller-propose ctl 0.1 (car s) (cdr s))) steps))
  (define warmup '((0.3 . #t) (0.8 . #t) (2.0 . #f) (0.4 . #t)))
  (define more '((0.6 . #t) (1.5 . #f) (0.2 . #t) (0.9 . #t)))
  (for-each
   (lambda (make label)
     (let ((ctl (make)))
       (proposals ctl warmup)
       (let* ((snapshot (controller-state ctl))
              (from-snapshot (lambda ()
                               (let ((c (make))) (controller-set-state! c snapshot) (proposals c more))))
              (before (from-snapshot))
              (first (proposals ctl more)))
         (test (format "~a: the snapshot is not changed by later steps" label)
               before (from-snapshot))
         (controller-set-state! ctl snapshot)
         (test (format "~a: replaying from a restored state gives the same proposals" label)
               first (proposals ctl more))
         (let ((fresh (make)))
           (controller-set-state! fresh snapshot)
           (test (format "~a: a restored state carries over to another controller" label)
                 first (proposals fresh more))))))
   (list (lambda () (make-pi-controller 4)) (lambda () (make-filter-controller 4 filter: 'h312b)))
   '("PI" "H312b"))
  (test-assert "the history records the last accepted error"
               (let ((ctl (make-pi-controller 4)))
                 (controller-propose ctl 0.1 0.5 #t)
                 (= (pi-state-err-prev (controller-state ctl)) 0.5)))
  (test-assert "a PI controller refuses a filter state"
               (raises? (lambda () (controller-set-state! (make-pi-controller 4)
                                                          (controller-state (make-filter-controller 4)))))))

(test-group "stepper state"
  (for-each
   (lambda (make label)
     (let* ((st (make)) (y (f64vector 1.0 0.0)) (y1 (make-f64vector 2)) (h 0.1))
       ;; two accepted steps, so a FSAL method has a stage to reuse
       (stepper-step! st 0.0 y h y1 #f) (stepper-accept! st)
       (stepper-step! st h y1 h y #f) (stepper-accept! st)
       (let* ((snapshot (stepper-state st))
              (next (lambda (s)
                      (let ((out (make-f64vector 2)))
                        (let ((nfe (stepper-step! s (* 2 h) y h out #f)))
                          (list nfe (f64vector->list out))))))
              (first (next st)))
         (stepper-invalidate! st)
         (stepper-set-state! st snapshot)
         (test (format "~a: the step after a restored state is the same" label) first (next st))
         (let ((fresh (make)))
           (stepper-set-state! fresh snapshot)
           (test (format "~a: a restored state carries over to another stepper" label)
                 first (next fresh))))))
   (list (lambda () (make-erk-stepper dopri5 (make-f64-vspace 2) osc))
         (lambda () (make-erk-stepper rk4 (make-f64-vspace 2) osc))
         (lambda () (make-rcl-stepper dopri5 2 osc)))
   '("dopri5, FSAL" "rk4" "dopri5, rcl kernel"))
  (let ((st (make-erk-stepper dopri5 (make-f64-vspace 2) osc)) (y1 (make-f64vector 2)))
    (stepper-step! st 0.0 (f64vector 1.0 0.0) 0.1 y1 #f) (stepper-accept! st)
    (let ((snap (stepper-state st)))
      (test-assert "a FSAL snapshot holds the last stage" (stepper-snapshot-fsal-pending? snap))
      (test-assert "a value that is not a snapshot is refused"
                   (raises? (lambda () (stepper-set-state! st 'not-a-snapshot)))))))
