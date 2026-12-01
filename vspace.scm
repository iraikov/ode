;;;; vspace.scm
;;;;
;;;; Vector spaces for ODE states.
;;;;
;;;; A vector space object describes one family of states of a fixed
;;;; dimension and provides the few operations a Runge-Kutta stepper
;;;; needs.  Every operation writes into a destination state passed by
;;;; the caller, so a stepper allocates its work states once and then
;;;; runs without allocating.
;;;;
;;;; The central operation is the linear combination
;;;;
;;;;     dst = x + h * (c_1 v_1 + ... + c_m v_m)
;;;;
;;;; which forms a stage value y_n + h sum_j a_ij k_j, a new solution, an
;;;; error estimate (with x omitted) or a dense-output value in a single
;;;; pass over the components.  Zero coefficients are expected to have
;;;; been removed by the caller.
;;;;
;;;; This module defines the protocol (yasos operations) and the
;;;; implementation over SRFI-4 f64vectors.  Other implementations
;;;; (array-morphisms structure-of-arrays states, SUNDIALS N_Vectors)
;;;; provide the same operations.

(module ode-vspace

  (vspace? vspace-dimension vspace-new vspace-copy!
   vspace-lincomb! vspace-axpy! vspace-scale!
   vspace-wrms-norm vspace-max-norm vspace-error-weights!
   vspace-abs-max
   make-f64-vspace)

  (import (scheme base) (chicken base) (chicken flonum) (chicken fixnum)
          srfi-4 yasos)

  ;;;; ------------------------------------------------------------
  ;;;; Protocol
  ;;;; ------------------------------------------------------------

  (define-predicate vspace?)

  ;; Number of components of a state.
  (define-operation (vspace-dimension vs))

  ;; A fresh state, initialized to zero.
  (define-operation (vspace-new vs))

  ;; dst := src
  (define-operation (vspace-copy! vs dst src))

  ;; dst := x + h * sum_j cs_j vs_j, or h * sum_j cs_j vs_j when x is #f.
  ;; cs is an f64vector of coefficients, vs a vector of states of the
  ;; same length.  dst may be the same object as x, but not as any v_j.
  (define-operation (vspace-lincomb! vs dst x h cs states))

  ;; dst := a * x + y
  (define-operation (vspace-axpy! vs dst a x y))

  ;; dst := a * x
  (define-operation (vspace-scale! vs dst a x))

  ;; Weighted root-mean-square norm sqrt(1/n sum_i (x_i w_i)^2).
  (define-operation (vspace-wrms-norm vs x w))

  ;; Weighted maximum norm max_i |x_i w_i|.
  (define-operation (vspace-max-norm vs x w))

  ;; w_i := 1 / (atol + rtol * max(|y_i|, |z_i|)), with z = #f meaning y.
  (define-operation (vspace-error-weights! vs w y z rtol atol))

  ;; max_i |x_i|
  (define-operation (vspace-abs-max vs x))

  ;;;; ------------------------------------------------------------
  ;;;; f64vector implementation
  ;;;; ------------------------------------------------------------

  (define (make-f64-vspace n)
    (unless (and (fixnum? n) (fx> n 0))
      (error 'make-f64-vspace "dimension must be a positive fixnum" n))
    (object
     ((vspace? self) #t)
     ((vspace-dimension self) n)
     ((vspace-new self) (make-f64vector n 0.0))
     ((vspace-copy! self dst src)
      (do ((i 0 (fx+ i 1))) ((fx= i n) dst)
        (f64vector-set! dst i (f64vector-ref src i))))
     ((vspace-lincomb! self dst x h cs states)
      (f64-lincomb! n dst x h cs states))
     ((vspace-axpy! self dst a x y)
      (do ((i 0 (fx+ i 1))) ((fx= i n) dst)
        (f64vector-set! dst i (fp+ (fp* a (f64vector-ref x i)) (f64vector-ref y i)))))
     ((vspace-scale! self dst a x)
      (do ((i 0 (fx+ i 1))) ((fx= i n) dst)
        (f64vector-set! dst i (fp* a (f64vector-ref x i)))))
     ((vspace-wrms-norm self x w)
      (let loop ((i 0) (s 0.0))
        (if (fx= i n)
            (fpsqrt (fp/ s (inexact n)))
            (let ((e (fp* (f64vector-ref x i) (f64vector-ref w i))))
              (loop (fx+ i 1) (fp+ s (fp* e e)))))))
     ((vspace-max-norm self x w)
      (let loop ((i 0) (m 0.0))
        (if (fx= i n)
            m
            (loop (fx+ i 1) (fpmax m (fpabs (fp* (f64vector-ref x i) (f64vector-ref w i))))))))
     ((vspace-error-weights! self w y z rtol atol)
      (let ((z (or z y)))
        (do ((i 0 (fx+ i 1))) ((fx= i n) w)
          (f64vector-set! w i (fp/ 1.0 (fp+ atol (fp* rtol (fpmax (fpabs (f64vector-ref y i))
                                                                  (fpabs (f64vector-ref z i))))))))))
     ((vspace-abs-max self x)
      (let loop ((i 0) (m 0.0))
        (if (fx= i n) m (loop (fx+ i 1) (fpmax m (fpabs (f64vector-ref x i)))))))))

  ;; One pass over the components: for each i, accumulate the weighted
  ;; sum of the stage components in coefficient order, scale by h, and
  ;; add x_i.
  (define (f64-lincomb! n dst x h cs states)
    (let ((m (f64vector-length cs)))
      (do ((i 0 (fx+ i 1))) ((fx= i n) dst)
        (let loop ((j 0) (s 0.0))
          (if (fx= j m)
              (f64vector-set! dst i (if x
                                        (fp+ (f64vector-ref x i) (fp* h s))
                                        (fp* h s)))
              (loop (fx+ j 1)
                    (fp+ s (fp* (f64vector-ref cs j)
                                (f64vector-ref (vector-ref states j) i)))))))))

) ; end module ode-vspace
