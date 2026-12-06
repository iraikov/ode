;;;; examples/hybrid-iaf.scm
;;;;
;;;; A leaky integrate-and-fire neuron as a hybrid model: the membrane
;;;; potential v obeys
;;;;
;;;;   C v' = -gL (v - vL) + Isyn
;;;;
;;;; and is reset to vreset when it reaches theta.  The model is
;;;; integrated by the two drivers of ode-hybrid:
;;;;
;;;;   - the phase-cycle driver (make-hybrid-integral), which executes the
;;;;     phase-cycle step scheduler with the engine of make-phase-cycle-engine
;;;;     and the 'rcl kernel of DOPRI5;
;;;;   - hybrid-solve, on the general solver and its event location.
;;;;
;;;; Both print the spike times.
;;;;
;;;; Run with: csi -s examples/hybrid-iaf.scm

(import srfi-4 ode-tableau-catalog ode-method ode-events ode-hybrid)

(define Isyn 20.0) (define gL 0.2) (define vL -70.0) (define C 1.0)
(define theta 25.0) (define vreset -65.0)

(define iaf
  (make-hybrid-model
   n: 1 nev: 1
   rhs: (lambda (t y d r ydot)
          (f64vector-set! ydot 0 (/ (+ (* (- gL) (- (f64vector-ref y 0) vL)) Isyn) C)))
   cond: (lambda (t y e d r eout)
           (f64vector-set! eout 0 (- (f64vector-ref y 0) theta))
           eout)
   pos: (lambda (t y e d r yout)
          (f64vector-set! yout 0 (if (signal-gte (f64vector-ref e 0) 0.0) vreset (f64vector-ref y 0)))
          yout)))

(print "phase-cycle driver:")
(let-values (((step sch) (make-hybrid-integral iaf method: (erk-method dopri5 kernel: 'rcl))))
  (hybrid-run step sch (make-hybrid-state iaf sch 0.0 (f64vector vreset) 0.001) 50.0
              on-state: (lambda (st)
                          (when (eq? (hybrid-root-tag (hybrid-state-ref sch st 'root)) 'found)
                            (print "  spike at " (hybrid-state-ref sch st 'x))))))

(print "hybrid-solve:")
(let-values (((y d r events) (hybrid-solve iaf (erk-method dopri5) 0.0 (f64vector vreset) 50.0)))
  (for-each (lambda (ev) (print "  spike at " (car ev))) events))
