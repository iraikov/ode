;;;; examples/izhfs.scm
;;;;
;;;; A fast-spiking interneuron in the form of Izhikevich's simple model
;;;; (Izhikevich EM, Dynamical Systems in Neuroscience, MIT Press, 2007),
;;;; with a slow variable u that relaxes to a cubic function of v:
;;;;
;;;;   C v' = k (v - vr) (v - vt) - u + I
;;;;     u' = a (U(v) - u),   U(v) = b (v - vb)^3
;;;;
;;;; with v in mV and t in ms.  When v reaches vpeak, the model spikes
;;;; and v is reset to c; u is left unchanged.  The model is a hybrid
;;;; model, integrated by the two drivers of ode-hybrid:
;;;;
;;;;   - the phase-cycle driver (make-hybrid-integral), which executes the
;;;;     phase-cycle step scheduler with the engine of make-phase-cycle-engine
;;;;     and the 'rcl kernel of DOPRI5;
;;;;   - hybrid-solve, on the general solver and its event location.
;;;;
;;;; Both are given the same tolerances, and both print the spike times
;;;; and the interval before each spike.  The first interval is short
;;;; and the second long while u settles from its initial value; after
;;;; that the neuron fires regularly, about every 6.58 ms.
;;;;
;;;; Last, the phase-cycle driver integrates 1000 ms with other engine
;;;; options: the 'float kernel (floating-point coefficients in place of
;;;; rational coefficient lists), and the PI and H211b controllers.  For
;;;; each, the number of spikes, the last spike time, the number of
;;;; right-hand side evaluations and the run time (the best of three
;;;; runs) are printed, with hybrid-solve's for comparison.
;;;; crunch-izhfs.scm runs the same model compiled to native code.
;;;;
;;;; Run with: csi -s examples/izhfs.scm

(import srfi-4 (chicken format) (chicken time) ode-tableau-catalog ode-method ode-events ode-hybrid)

(define C 20.0)                         ; capacitance (pF)
(define k 1.0)                          ; gain of the quadratic term (nS/mV)
(define vr -55.0) (define vt -40.0)     ; resting and threshold potentials (mV)
(define vpeak 25.0) (define c -45.0)    ; spike peak and reset potentials (mV)
(define a 0.2)                          ; rate of u (1/ms)
(define b 0.025)                        ; scale of U (pA/mV^3)
(define vb -55.0)                       ; potential where U is zero (mV)
(define I 400.0)                        ; injected current (pA)

(define v0 -65.0)
(define u0 (* b v0))
(define t-end 100.0)
(define rtol 1e-8)
(define atol 1e-10)

(define (U v) (let ((x (- v vb))) (* b x x x)))

(define rhs-evaluations 0)

(define izhfs
  (make-hybrid-model
   n: 2 nev: 1
   rhs: (lambda (t y d r ydot)
          (set! rhs-evaluations (+ rhs-evaluations 1))
          (let ((v (f64vector-ref y 0)) (u (f64vector-ref y 1)))
            (f64vector-set! ydot 0 (/ (+ (* k (- v vr) (- v vt)) (- u) I) C))
            (f64vector-set! ydot 1 (* a (- (U v) u)))))
   cond: (lambda (t y e d r eout)
           (f64vector-set! eout 0 (- (f64vector-ref y 0) vpeak))
           eout)
   pos: (lambda (t y e d r yout)
          (f64vector-set! yout 0 (if (signal-gte (f64vector-ref e 0) 0.0) c (f64vector-ref y 0)))
          (f64vector-set! yout 1 (f64vector-ref y 1))
          yout)))

;; x rounded to four decimals
(define (round4 x) (/ (round (* 1e4 x)) 1e4))

;; Prints the spike times ts (ms) and the interval before each spike.
(define (report ts)
  (let loop ((ts ts) (prev #f))
    (unless (null? ts)
      (printf "  spike at ~a ms~a~%" (round4 (car ts))
              (if prev (format ", ~a ms after the previous one" (round4 (- (car ts) prev))) ""))
      (loop (cdr ts) (car ts)))))

(printf "phase-cycle driver:~%")
(let-values (((step sch)
              (make-hybrid-integral
               izhfs engine: (make-phase-cycle-engine izhfs (erk-method dopri5 kernel: 'rcl)
                                              reltol: rtol abstol: atol))))
  (let ((ts '()))
    (hybrid-run step sch (make-hybrid-state izhfs sch 0.0 (f64vector v0 u0) 0.001) t-end
                on-state: (lambda (st)
                            (when (eq? (hybrid-root-tag (hybrid-state-ref sch st 'root)) 'found)
                              (set! ts (cons (hybrid-state-ref sch st 'x) ts)))))
    (report (reverse ts))))

(printf "hybrid-solve:~%")
(let-values (((y d r events) (hybrid-solve izhfs (erk-method dopri5) 0.0 (f64vector v0 u0) t-end
                                            rtol: rtol atol: atol)))
  (report (map car events)))

;; Engine options over a longer run.
(define t-long 1000.0)

;; Runs (thunk) three times, each from a zeroed evaluation count, and
;; prints the number of spikes it returns, the last one, the evaluations
;; and the best run time.
(define (summary label thunk)
  (let loop ((i 0) (best #f) (ts #f))
    (if (< i 3)
        (begin
          (set! rhs-evaluations 0)
          (let* ((t0 (current-process-milliseconds))
                 (ts (thunk))
                 (dt (- (current-process-milliseconds) t0)))
            (loop (+ i 1) (if best (min best dt) dt) ts)))
        (printf "  ~a ~a spikes, last at ~a ms, ~a evaluations, ~a ms~%"
                label (length ts) (round4 (car (reverse ts))) rhs-evaluations best))))

(printf "engine options, ~a ms:~%" t-long)
(for-each
 (lambda (kernel controller)
   (summary (format "phase-cycle, ~a kernel, ~a controller:" kernel controller)
            (lambda ()
              (let-values (((step sch)
                            (make-hybrid-integral
                             izhfs engine: (make-phase-cycle-engine izhfs (erk-method dopri5 kernel: kernel)
                                                                    controller: controller
                                                                    reltol: rtol abstol: atol))))
                (let ((ts '()))
                  (hybrid-run step sch (make-hybrid-state izhfs sch 0.0 (f64vector v0 u0) 0.001) t-long
                              on-state: (lambda (st)
                                          (when (eq? (hybrid-root-tag (hybrid-state-ref sch st 'root)) 'found)
                                            (set! ts (cons (hybrid-state-ref sch st 'x) ts)))))
                  (reverse ts))))))
 '(rcl float float float)
 '(rcl rcl pi h211b))
(summary "hybrid-solve:"
         (lambda ()
           (let-values (((y d r events) (hybrid-solve izhfs (erk-method dopri5) 0.0 (f64vector v0 u0) t-long
                                                      rtol: rtol atol: atol)))
             (map car events))))
