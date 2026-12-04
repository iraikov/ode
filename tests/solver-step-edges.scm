;;;; tests/solver-step-edges.scm
;;;;
;;;; Tests for the solver driver at the edges of a step: output times
;;;; that fall inside a step ending at a jump, steps that would stop just
;;;; short of a boundary, dense output requests outside the last step,
;;;; stepping at the stop time, and the minimum step size.  Included from
;;;; run.scm after explicit-solver.scm.

(test-group "solver step edges"
  ;; y' = -y + u(t), u = 0 before tj and 1 after; right-continuous.
  (define tj 1.1)
  (define (step-input t y yd)
    (f64vector-set! yd 0 (+ (- (f64vector-ref y 0)) (if (>= t tj) 1.0 0.0))))
  (define (exact t0 t)
    (if (< t tj)
        (exp (- (- t t0)))
        (+ 1.0 (* (- (exp (- (- tj t0))) 1.0) (exp (- (- t tj)))))))

  ;; A step ending just below the jump that passes tout: y(tout) comes
  ;; from the dense output of that step, not from the step's end.
  (let ((s (make-ode-solver (erk-method dopri5) (make-ode-problem n: 1 rhs: step-input) fixed-step: 0.2)) (o (make-f64vector 1)))
    (solver-add-jump-times! s (list tj))
    (solver-init! s 0.9 (f64vector 1.0))
    (solver-advance! s 1.05 o)
    (test-assert (format "fixed step: y(tout) before a jump, error ~a"
                         (abs (- (f64vector-ref o 0) (exact 0.9 1.05))))
                 (< (abs (- (f64vector-ref o 0) (exact 0.9 1.05))) 1e-5))
    (solver-advance! s 1.3 o)
    (test-assert (format "fixed step: y(tout) after the jump, error ~a"
                         (abs (- (f64vector-ref o 0) (exact 0.9 1.3))))
                 (< (abs (- (f64vector-ref o 0) (exact 0.9 1.3))) 1e-5)))
  (let ((s (make-ode-solver (erk-method dopri5) (make-ode-problem n: 1 rhs: step-input) rtol: 1e-10 atol: 1e-12)) (o (make-f64vector 1)))
    (solver-add-jump-times! s (list tj))
    (solver-init! s 0.0 (f64vector 1.0))
    (let ((errs (map (lambda (tq)
                       (solver-advance! s tq o)
                       (abs (- (f64vector-ref o 0) (exact 0.0 tq))))
                     '(0.5 1.0 1.05 1.09 1.1 1.2 2.0))))
      (test-assert (format "adaptive: outputs around a jump, max error ~a" (apply max errs))
                   (< (apply max errs) 1e-9))))

  ;; Rounding in t must not leave sliver steps before step times.
  (let ((s (make-ode-solver (erk-method dopri5) (make-ode-problem n: 2 rhs: osc) fixed-step: 0.01)) (o (make-f64vector 2)))
    (solver-add-step-times! s (map (lambda (i) (* 0.5 i)) (iota 10 1)))
    (solver-init! s 0.0 (f64vector 1.0 0.0))
    (solver-advance! s 5.0 o)
    (test "fixed step: no sliver steps at step times" 500
          (cdr (assq 'steps (solver-statistics s)))))

  ;; Dense output is limited to the last step.
  (let ((s (make-ode-solver (erk-method dopri5) (make-ode-problem n: 2 rhs: osc))) (o (make-f64vector 2)))
    (solver-init! s 0.0 (f64vector 1.0 0.0))
    (solver-advance! s 5.0 o)
    (let-values (((t0 t1) (solver-last-step-bounds s)))
      (test-error "interpolation before the last step is an error"
                  (solver-interpolate! s (- t0 0.1) o))
      (test-error "interpolation after the last step is an error"
                  (solver-interpolate! s (+ t1 0.1) o))
      (test-assert "interpolation at the step ends is allowed"
                   (begin (solver-interpolate! s t0 o) (solver-interpolate! s t1 o) #t))))

  ;; One-step mode at the stop time returns the current state.
  (let ((s (make-ode-solver (erk-method dopri5) (make-ode-problem n: 2 rhs: osc))) (o (make-f64vector 2)))
    (solver-set-stop-time! s 1.0)
    (solver-init! s 0.0 (f64vector 1.0 0.0))
    (let loop () (when (< (solver-t s) 1.0) (solver-advance! s 1.0 o 'one-step) (loop)))
    (test "one step at the stop time stays there" 1.0 (solver-advance! s 1.0 o 'one-step))
    (test-assert "one step at the stop time returns y(stop)"
                 (< (max-diff o (osc-exact 1.0)) 1e-5)))

  ;; Steps at hmin are accepted even when the tolerance is not met.
  (let ((s (make-ode-solver (erk-method dopri5) (make-ode-problem n: 2 rhs: osc) rtol: 1e-14 atol: 1e-16 h0: 0.5 hmin: 0.5))
        (o (make-f64vector 2)))
    (solver-init! s 0.0 (f64vector 1.0 0.0))
    (solver-advance! s 2.0 o)
    (test-assert "steps at hmin are counted"
                 (> (cdr (assq 'hmin-accepts (solver-statistics s))) 0))))
