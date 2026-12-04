;;;; examples/crunch-ivp.scm
;;;;
;;;; The Van der Pol oscillator of ivp.scm with its right-hand side
;;;; written in CRUNCH, compiled to native code.
;;;;
;;;; The right-hand side is a kernel of a CRUNCH unit.  The problem
;;;; describes the kernel by the roles of its parameters (time, state,
;;;; output); its other parameter, mu, is a context argument: a vector the
;;;; problem passes to every call, which can be changed between runs.  The
;;;; solver generates a DOPRI5 stepper for the kernel, compiles it with the
;;;; kernel (cached in ~/.cache/ode/kernels), and steps in native code.
;;;; The results equal those of the same model written in Scheme, bit for
;;;; bit.
;;;;
;;;; Run with: csi -s examples/crunch-ivp.scm

(import srfi-4 ode-tableau-catalog ode-problem ode-method ode-solver ode-crunch ode-codegen)

(define vdp-unit
  (crunch-unit vdp (export rhs)
    (: (rhs f64vector f64vector f64vector f64vector) void)
    (define (rhs tv y mu dy)
      (let ((y0 (f64vector-ref y 0)) (y1 (f64vector-ref y 1)))
        (f64vector-set! dy 0 y1)
        (f64vector-set! dy 1 (- (* (* (f64vector-ref mu 0) (- 1.0 (* y0 y0))) y1) y0))))))

(define mu (f64vector 1.0))

(define problem
  (make-crunch-problem n: 2 unit: vdp-unit
                       rhs: '(rhs time: tv state: y out: dy)
                       context: `((mu f64vector ,mu))))

;; The same model in Scheme, for comparison.
(define (vdp-scheme t y ydot)
  (let ((y0 (f64vector-ref y 0)) (y1 (f64vector-ref y 1)))
    (f64vector-set! ydot 0 y1)
    (f64vector-set! ydot 1 (- (* (* (f64vector-ref mu 0) (- 1.0 (* y0 y0))) y1) y0))))
(define twin (make-ode-problem n: 2 rhs: vdp-scheme))

(define method (erk-method dopri5))

;; y(10) from (2, 0) on problem p
(define (y-at-10 p)
  (let ((s (make-ode-solver method p rtol: 1e-8 atol: 1e-10)) (y (make-f64vector 2)))
    (solver-init! s 0.0 (f64vector 2.0 0.0))
    (solver-advance! s 10.0 y)
    y))

(define (show label)
  (let ((a (y-at-10 problem)) (b (y-at-10 twin)))
    (print label ": y(10) = " (f64vector-ref a 0) " " (f64vector-ref a 1)
           (if (equal? (f64vector->list a) (f64vector->list b))
               "  (equal to the Scheme model)"
               "  (differs from the Scheme model)"))))

(show "mu = 1")

;; A context argument is read at every call: changing it in place
;; changes the model without compiling again.
(f64vector-set! mu 0 2.0)
(show "mu = 2")
