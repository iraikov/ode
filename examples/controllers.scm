;;;; examples/controllers.scm
;;;;
;;;; Step-size controllers on the Van der Pol oscillator with mu = 20,
;;;;
;;;;   y0' = y1,  y1' = mu (1 - y0^2) y1 - y0,
;;;;
;;;; whose relaxation oscillations alternate slow drifts with fast
;;;; jumps.  The same problem and method (adaptive DOPRI5) are solved
;;;; with the I and PI controllers and with several of Soderlind's
;;;; digital filter controllers, and the cost of each run is printed.
;;;; The last run builds a filter controller directly, to set its
;;;; limiter.
;;;;
;;;; At mu = 20 the problem is mildly stiff: on the slow parts the step
;;;; size of an explicit method is limited by stability rather than
;;;; accuracy, so no controller is best on every measure.
;;;;
;;;; Run with: csi -s examples/controllers.scm

(import srfi-4 (chicken format) ode-tableau ode-tableau-catalog ode-problem ode-method ode-control
        ode-solver)

(define mu 20.0)
(define t-end 200.0)
(define rtol 1e-6)
(define atol 1e-8)

(define (vdp t y ydot)
  (let ((y0 (f64vector-ref y 0)) (y1 (f64vector-ref y 1)))
    (f64vector-set! ydot 0 y1)
    (f64vector-set! ydot 1 (- (* (* mu (- 1.0 (* y0 y0))) y1) y0))))

(define problem (make-ode-problem n: 2 rhs: vdp))
(define method (erk-method dopri5))

;; Text padded to n characters, for the table.
(define (string-pad-right s n)
  (if (>= (string-length s) n) s
      (string-append s (make-string (- n (string-length s)) #\space))))
(define (string-pad-left s n)
  (if (>= (string-length s) n) s
      (string-append (make-string (- n (string-length s)) #\space) s)))

;; Integrates to t-end with the given controller (a name or a controller
;; object), and prints the statistics and y(t-end).
(define (run label controller)
  (let ((s (make-ode-solver method problem rtol: rtol atol: atol controller: controller))
        (y (make-f64vector 2)))
    (solver-init! s 0.0 (f64vector 2.0 0.0))
    (solver-advance! s t-end y)
    (let ((st (solver-statistics s)))
      (printf "~a ~a ~a ~a   y = ~a ~a~%"
              (string-pad-right label 22)
              (string-pad-left (number->string (alist-ref 'steps st)) 6)
              (string-pad-left (number->string (alist-ref 'rejected st)) 9)
              (string-pad-left (number->string (alist-ref 'rhs-evaluations st)) 14)
              (f64vector-ref y 0) (f64vector-ref y 1)))))

(printf "Van der Pol, mu = ~a, DOPRI5, rtol ~a, t from 0 to ~a~%~%" mu rtol t-end)
(printf "~a  steps  rejected  f evaluations~%" (string-pad-right "controller" 22))

;; The I and PI controllers of make-pi-controller.
(run "i" 'i)
(run "pi (default)" 'pi)

;; Digital filters by name, with the smooth limiter.
(for-each (lambda (name) (run (symbol->string name) name))
          '(pi42 h211pi h211b h312pid h312b))

;; A filter controller built directly: H211b with clipping in place of
;; the smooth limiter.  The order q is that of DOPRI5's error estimate.
(run "h211b, clipped"
     (make-filter-controller (min (tableau-order dopri5) (tableau-embedded-order dopri5))
                             filter: 'h211b limiter: 'clip facmin: 0.2 facmax: 5.0))
