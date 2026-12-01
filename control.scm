;;;; control.scm
;;;;
;;;; Step-size control for embedded Runge-Kutta methods.
;;;;
;;;; After a step with error estimate err, the solver measures the error
;;;; in a weighted norm in which a value of 1 means "exactly at the
;;;; tolerance":
;;;;
;;;;     w_i = 1 / (atol + rtol * max(|y_n,i|, |y_n+1,i|))
;;;;     ||err|| = sqrt(1/n sum_i (err_i w_i)^2)     (or max_i |err_i w_i|)
;;;;
;;;; The step is accepted when ||err|| <= 1.  A controller then proposes
;;;; the next step size.  The proportional-integral (PI) controller used
;;;; here (Gustafsson; Hairer and Wanner, Solving ODEs II, IV.2) is
;;;;
;;;;     h_new = h * clip(safety * ||err||^(-alpha) * ||err_prev||^beta)
;;;;
;;;; with k = q + 1, q the smaller of the method and embedding orders,
;;;; alpha = 0.7/k and beta = 0.4/k by default; beta = 0 gives the
;;;; classical integral (I) controller.  The factor is clipped to
;;;; [facmin, facmax], and to at most 1 for the step after a rejection.
;;;;
;;;; initial-step-size implements the starting step size algorithm of
;;;; Hairer, Norsett and Wanner, Solving ODEs I, II.4.

(module ode-control

  (controller? controller-propose controller-reset!
   make-pi-controller error-norm initial-step-size)

  (import (scheme base) (chicken base) (chicken flonum) yasos ode-vspace)

  (define-predicate controller?)

  ;; Propose the next step size after a step of size h whose error norm
  ;; was err; accepted? tells whether that step was accepted.
  (define-operation (controller-propose ctl h err accepted?))

  ;; Forget the error history (after a reset or discontinuity).
  (define-operation (controller-reset! ctl))

  ;; q: the order that governs the error estimate (the smaller of the
  ;; method and embedding orders).  kind: 'pi or 'i.
  (define (make-pi-controller q #!key (kind 'pi) (safety 0.9) (facmin 0.2) (facmax 10.0)
                              (alpha #f) (beta #f))
    (let* ((k (inexact (+ q 1)))
           (alpha (or alpha (if (eq? kind 'i) (/ 1.0 k) (/ 0.7 k))))
           (beta (or beta (if (eq? kind 'i) 0.0 (/ 0.4 k))))
           (err-prev 1.0)
           (after-reject #f))
      (object
       ((controller? self) #t)
       ((controller-reset! self) (set! err-prev 1.0) (set! after-reject #f))
       ((controller-propose self h err accepted?)
        (let* ((e (fpmax err 1e-10))
               (fac (fp* safety (fp* (fpexpt e (fpneg alpha)) (fpexpt err-prev beta))))
               (hi (if (or after-reject (not accepted?)) (fpmin 1.0 facmax) facmax))
               (fac (fpmin hi (fpmax facmin fac))))
          (if accepted?
              (begin (set! err-prev (fpmax err 1e-4)) (set! after-reject #f))
              (set! after-reject #t))
          (fp* h fac))))))

  ;; Weighted error norm; w is a work state, kind is 'wrms or 'max.
  (define (error-norm vs kind err y ynew w rtol atol)
    (vspace-error-weights! vs w y ynew rtol atol)
    (if (eq? kind 'max)
        (vspace-max-norm vs err w)
        (vspace-wrms-norm vs err w)))

  ;; Starting step size for a method of order p from (t0, y0) with
  ;; f0 = f(t0, y0).  ytmp and ftmp are work states.  Uses one extra
  ;; evaluation of the right-hand side; returns (values h nfe).
  (define (initial-step-size vs rhs! t0 y0 f0 p rtol atol ytmp ftmp w #!key (hmax +inf.0))
    (vspace-error-weights! vs w y0 #f rtol atol)
    (let* ((d0 (vspace-wrms-norm vs y0 w))
           (d1 (vspace-wrms-norm vs f0 w))
           (h0 (if (or (fp< d0 1e-5) (fp< d1 1e-5)) 1e-6 (fp* 0.01 (fp/ d0 d1))))
           (h0 (fpmin h0 hmax)))
      (vspace-axpy! vs ytmp h0 f0 y0)
      (rhs! (fp+ t0 h0) ytmp ftmp)
      (vspace-axpy! vs ftmp -1.0 f0 ftmp)
      (let* ((d2 (fp/ (vspace-wrms-norm vs ftmp w) h0))
             (dm (fpmax d1 d2))
             (h1 (if (fp<= dm 1e-15)
                     (fpmax 1e-6 (fp* h0 1e-3))
                     (fpexpt (fp/ 0.01 dm) (fp/ 1.0 (inexact (+ p 1)))))))
        (values (fpmin hmax (fpmin (fp* 100.0 h0) h1)) 1))))

) ; end module ode-control
