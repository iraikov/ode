;;;; examples/ivp.scm
;;;;
;;;; The Van der Pol oscillator
;;;;
;;;;   y0' = y1,  y1' = mu (1 - y0^2) y1 - y0
;;;;
;;;; as an initial value problem.  The problem holds only the model; a
;;;; method holds only the tableau; a solver binds the two.  The same
;;;; problem is then solved with a second method.
;;;;
;;;; Run with: csi -s examples/ivp.scm

(import srfi-4 ode-tableau-catalog ode-problem ode-method ode-solver)

(define mu 1.0)

(define (vdp t y ydot)
  (let ((y0 (f64vector-ref y 0)) (y1 (f64vector-ref y 1)))
    (f64vector-set! ydot 0 y1)
    (f64vector-set! ydot 1 (- (* (* mu (- 1.0 (* y0 y0))) y1) y0))))

(define problem (make-ode-problem n: 2 rhs: vdp))

;; y at t = 1, ..., 10 from (2, 0), and the solver's statistics
(define (report solver)
  (let ((y (make-f64vector 2)))
    (solver-init! solver 0.0 (f64vector 2.0 0.0))
    (do ((t 1.0 (+ t 1.0))) ((> t 10.0))
      (solver-advance! solver t y)
      (print "  t = " t "  y = " (f64vector-ref y 0) " " (f64vector-ref y 1)))
    (print "  " (solver-statistics solver))))

;; Adaptive steps of DOPRI5; y(t) comes from its continuous extension.
(print "dopri5, rtol 1e-8:")
(report (make-ode-solver (erk-method dopri5) problem rtol: 1e-8 atol: 1e-10))

;; The same problem with another method: fixed steps of the classical
;; fourth-order method.
(print "rk4, fixed step 0.01:")
(report (make-ode-solver (erk-method rk4) problem fixed-step: 0.01))
