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
;;;; Digital filter controllers (Soderlind, "Digital filters in adaptive
;;;; time-stepping", ACM TOMS 29, 2003) generalize the I and PI
;;;; controllers.  With c_j = (1/||err_j||)^(1/k) for the current step
;;;; (j = 0) and the two accepted steps before it, and rho_1, rho_2 the
;;;; step-size ratios this controller proposed after those two steps,
;;;;
;;;;     rho = c_0^b1 c_1^b2 c_2^b3 rho_1^(-a2) rho_2^(-a3)
;;;;     h_new = h * limit(safety * rho)
;;;;
;;;; A filter is the coefficients (k*b1, k*b2, k*b3) on the error history
;;;; and (a2, a3) on the step-ratio history.  Filters that also use the
;;;; step-ratio history smooth the sequence of step sizes, which takes
;;;; fewer rejected steps through fast transients such as action
;;;; potentials, and makes the result depend more smoothly on the
;;;; tolerance.  The default limiter is the smooth one of Soderlind and
;;;; Wang ("Adaptive time-stepping and computational stability",
;;;; J. Comput. Appl. Math. 185, 2006),
;;;;
;;;;     limit(x) = 1 + kappa * atan((x - 1) / kappa),
;;;;
;;;; in place of clipping to [facmin, facmax].  The step after a
;;;; rejection uses the elementary controller, limit(safety * c_0),
;;;; capped at 1.  The named filters are those of Soderlind's paper
;;;; (filter-names, filter-coefficients); the PC filters are predictive
;;;; controllers in the style of Gustafsson, designed for implicit
;;;; methods.
;;;;
;;;; initial-step-size implements the starting step size algorithm of
;;;; Hairer, Norsett and Wanner, Solving ODEs I, II.4.

(module ode-control

  (controller? controller-propose controller-reset! controller-state controller-set-state!
   pi-state? pi-state-err-prev pi-state-after-reject?
   filter-state? filter-state-c1 filter-state-c2 filter-state-rho1 filter-state-rho2
   filter-state-after-reject?
   make-pi-controller make-filter-controller filter-names filter-coefficients
   error-norm initial-step-size)

  (import (scheme base) (scheme cxr) (chicken base) (chicken flonum) (only srfi-1 every)
          yasos ode-vspace)

  (define-predicate controller?)

  ;; Propose the next step size after a step of size h whose error norm
  ;; was err; accepted? tells whether that step was accepted.
  (define-operation (controller-propose ctl h err accepted?))

  ;; Forget the error history (after a reset or discontinuity).
  (define-operation (controller-reset! ctl))

  ;; A copy of the controller's history (a pi-state or a filter-state),
  ;; which later changes to the controller do not affect.
  (define-operation (controller-state ctl))

  ;; Replaces the controller's history with a copy of st, a state
  ;; obtained from controller-state of a controller of the same kind.
  (define-operation (controller-set-state! ctl st))

  ;;;; ------------------------------------------------------------
  ;;;; Controller state
  ;;;; ------------------------------------------------------------

  ;; The history of a PI controller between steps: the error norm of the
  ;; last accepted step, and whether the last attempt was rejected.
  (define-record-type pi-state
    (make-pi-state err-prev after-reject?)
    pi-state?
    (err-prev pi-state-err-prev pi-state-err-prev-set!)
    (after-reject? pi-state-after-reject? pi-state-after-reject-set!))

  (define (pi-state-reset! st)
    (pi-state-err-prev-set! st 1.0)
    (pi-state-after-reject-set! st #f))

  (define (pi-state-copy-into! dst src)
    (pi-state-err-prev-set! dst (pi-state-err-prev src))
    (pi-state-after-reject-set! dst (pi-state-after-reject? src)))

  (define (pi-state-copy st) (make-pi-state (pi-state-err-prev st) (pi-state-after-reject? st)))

  ;; The history of a digital filter controller between steps: the error
  ;; measures c1, c2 and the proposed step-size ratios rho1, rho2 of the
  ;; last two accepted steps (see the module header), and whether the
  ;; last attempt was rejected.
  (define-record-type filter-state
    (make-filter-state c1 c2 rho1 rho2 after-reject?)
    filter-state?
    (c1 filter-state-c1 filter-state-c1-set!)
    (c2 filter-state-c2 filter-state-c2-set!)
    (rho1 filter-state-rho1 filter-state-rho1-set!)
    (rho2 filter-state-rho2 filter-state-rho2-set!)
    (after-reject? filter-state-after-reject? filter-state-after-reject-set!))

  (define (filter-state-reset! st)
    (filter-state-c1-set! st 1.0) (filter-state-c2-set! st 1.0)
    (filter-state-rho1-set! st 1.0) (filter-state-rho2-set! st 1.0)
    (filter-state-after-reject-set! st #f))

  ;; Records an accepted step with error measure c0 and proposed ratio
  ;; rho as the newest history.
  (define (filter-state-push! st c0 rho)
    (filter-state-c2-set! st (filter-state-c1 st)) (filter-state-c1-set! st c0)
    (filter-state-rho2-set! st (filter-state-rho1 st)) (filter-state-rho1-set! st rho)
    (filter-state-after-reject-set! st #f))

  (define (filter-state-copy-into! dst src)
    (filter-state-c1-set! dst (filter-state-c1 src)) (filter-state-c2-set! dst (filter-state-c2 src))
    (filter-state-rho1-set! dst (filter-state-rho1 src)) (filter-state-rho2-set! dst (filter-state-rho2 src))
    (filter-state-after-reject-set! dst (filter-state-after-reject? src)))

  (define (filter-state-copy st)
    (make-filter-state (filter-state-c1 st) (filter-state-c2 st) (filter-state-rho1 st)
                       (filter-state-rho2 st) (filter-state-after-reject? st)))

  ;;;; ------------------------------------------------------------
  ;;;; Controllers
  ;;;; ------------------------------------------------------------

  ;; q: the order that governs the error estimate (the smaller of the
  ;; method and embedding orders).  kind: 'pi or 'i.
  (define (make-pi-controller q #!key (kind 'pi) (safety 0.9) (facmin 0.2) (facmax 10.0)
                              (alpha #f) (beta #f))
    (let* ((k (inexact (+ q 1)))
           (alpha (or alpha (if (eq? kind 'i) (/ 1.0 k) (/ 0.7 k))))
           (beta (or beta (if (eq? kind 'i) 0.0 (/ 0.4 k))))
           (st (make-pi-state 1.0 #f)))
      (object
       ((controller? self) #t)
       ((controller-reset! self) (pi-state-reset! st))
       ((controller-state self) (pi-state-copy st))
       ((controller-set-state! self new)
        (unless (pi-state? new)
          (error 'controller-set-state! "a PI controller takes a pi-state" new))
        (pi-state-copy-into! st new))
       ((controller-propose self h err accepted?)
        (let* ((e (fpmax err 1e-10))
               (fac (fp* safety (fp* (fpexpt e (fpneg alpha)) (fpexpt (pi-state-err-prev st) beta))))
               (hi (if (or (pi-state-after-reject? st) (not accepted?)) (fpmin 1.0 facmax) facmax))
               (fac (fpmin hi (fpmax facmin fac))))
          (if accepted?
              (begin (pi-state-err-prev-set! st (fpmax err 1e-4))
                     (pi-state-after-reject-set! st #f))
              (pi-state-after-reject-set! st #t))
          (fp* h fac))))))

  ;; Digital filters as (name scale (kb1 kb2 kb3) (a2 a3)): each
  ;; coefficient is the integer divided by scale.
  (define filter-table
    '((basic   1  (1 0 0)   (0 0))
      (pi30    3  (1 0 0)   (0 0))
      (pi42    5  (3 -1 0)  (0 0))
      (pi33    3  (2 -1 0)  (0 0))
      (pi34    10 (7 -4 0)  (0 0))
      (pc11    1  (2 -1 0)  (-1 0))
      (pc47    10 (11 -7 0) (-10 0))
      (pc36    10 (9 -6 0)  (-10 0))
      (h0211   2  (1 1 0)   (1 0))
      (h211b   4  (1 1 0)   (1 0))
      (h211pi  6  (1 1 0)   (0 0))
      (h0312   4  (1 2 1)   (3 1))
      (h312b   8  (1 2 1)   (3 1))
      (h312pid 18 (1 2 1)   (0 0))
      (h0321   4  (5 2 -3)  (-1 -3))
      (h321    18 (6 1 -5)  (-15 -3))))

  ;; The names of the digital filters.
  (define (filter-names) (map car filter-table))

  ;; The coefficients of filter name, as a list (kb1 kb2 kb3 a2 a3) of
  ;; flonums.
  (define (filter-coefficients name)
    (let ((e (assq name filter-table)))
      (unless e (error 'filter-coefficients "unknown filter" name (filter-names)))
      (let ((scale (inexact (cadr e))))
        (map (lambda (x) (fp/ (inexact x) scale)) (append (caddr e) (cadddr e))))))

  ;; A digital filter controller (see the module header).
  ;;
  ;;   q         the order that governs the error estimate; k = q + 1
  ;;   filter    the name of a filter (filter-names), used when
  ;;             coefficients is #f
  ;;   coefficients  a list (kb1 kb2 kb3 a2 a3), or #f
  ;;   limiter   'smooth (1 + kappa atan((x - 1)/kappa)) or 'clip
  ;;             (clip to [facmin, facmax])
  ;;   safety    factor applied to the proposal before the limiter
  ;;
  ;; As for the PI controller, the step after a rejection never grows,
  ;; and the history is updated only by accepted steps.
  (define (make-filter-controller q #!key (filter 'h211pi) (coefficients #f) (limiter 'smooth)
                                  (kappa 1.0) (safety 0.9) (facmin 0.2) (facmax 10.0))
    (define cs (or coefficients (filter-coefficients filter)))
    (unless (and (list? cs) (= (length cs) 5) (every flonum? cs))
      (error 'make-filter-controller "coefficients are a list (kb1 kb2 kb3 a2 a3) of flonums" cs))
    (unless (memq limiter '(smooth clip))
      (error 'make-filter-controller "limiter must be 'smooth or 'clip" limiter))
    (let* ((k (inexact (+ q 1)))
           (kb1 (list-ref cs 0)) (kb2 (list-ref cs 1)) (kb3 (list-ref cs 2))
           (a2 (list-ref cs 3)) (a3 (list-ref cs 4))
           (st (make-filter-state 1.0 1.0 1.0 1.0 #f))
           (limit (lambda (x)
                    (if (eq? limiter 'smooth)
                        (fp+ 1.0 (fp* kappa (fpatan (fp/ (fp- x 1.0) kappa))))
                        (fpmin facmax (fpmax facmin x))))))
      (object
       ((controller? self) #t)
       ((controller-reset! self) (filter-state-reset! st))
       ((controller-state self) (filter-state-copy st))
       ((controller-set-state! self new)
        (unless (filter-state? new)
          (error 'controller-set-state! "a filter controller takes a filter-state" new))
        (filter-state-copy-into! st new))
       ((controller-propose self h err accepted?)
        (let ((c0 (fpexpt (fp/ 1.0 (fpmax err 1e-10)) (fp/ 1.0 k))))
          (if accepted?
              (let* ((rho (fp* (fp* (fp* (fp* (fpexpt c0 kb1) (fpexpt (filter-state-c1 st) kb2))
                                         (fpexpt (filter-state-c2 st) kb3))
                                    (fpexpt (filter-state-rho1 st) (fpneg a2)))
                               (fpexpt (filter-state-rho2 st) (fpneg a3))))
                     (fac (limit (fp* safety rho)))
                     (fac (if (filter-state-after-reject? st) (fpmin fac 1.0) fac)))
                (filter-state-push! st c0 fac)
                (fp* h fac))
              (begin
                (filter-state-after-reject-set! st #t)
                (fp* h (fpmin 1.0 (limit (fp* safety c0)))))))))))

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
