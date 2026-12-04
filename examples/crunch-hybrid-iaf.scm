;;;; examples/crunch-hybrid-iaf.scm
;;;;
;;;; The integrate-and-fire neuron of hybrid-iaf.scm with its kernels
;;;; written in CRUNCH, its parameters in a context vector
;;;;
;;;;   p = (Isyn gL vL C theta vreset)
;;;;
;;;; A hybrid CRUNCH model describes each kernel by the roles of its
;;;; parameters, so that a driver can call it.  Three drivers run it:
;;;;
;;;;   - the compiled driver: the step scheduler, the model's kernels and
;;;;     a DOPRI5 stepper compiled into one native routine, which records
;;;;     every state;
;;;;   - the Scheme phase-cycle driver, stepping with the compiled stepper
;;;;     and evaluating the compiled kernels;
;;;;   - hybrid-solve, on the general solver.
;;;;
;;;; The first two give the same states bit for bit.
;;;;
;;;; Run with: csi -s examples/crunch-hybrid-iaf.scm

(import srfi-4 ode-tableau-catalog ode-method ode-hybrid ode-crunch ode-crunch-hybrid)

(define Isyn 20.0) (define gL 0.2) (define vL -70.0) (define C 1.0)
(define theta 25.0) (define vreset -65.0)

;; The parameters, passed to every kernel call; changing an element
;; changes the model without compiling again.
(define p (f64vector Isyn gL vL C theta vreset))

;; Each kernel names the elements of p it uses.
(define iaf-unit
  (crunch-unit iaf (export rhs threshold reset)
    (: (rhs f64vector f64vector f64vector f64vector) void)
    (define (rhs tv y p dy)
      (let ((Isyn (f64vector-ref p 0)) (gL (f64vector-ref p 1))
            (vL (f64vector-ref p 2)) (C (f64vector-ref p 3))
            (v (f64vector-ref y 0)))
        (f64vector-set! dy 0 (/ (+ (* (- gL) (- v vL)) Isyn) C))))
    (: (threshold f64vector f64vector f64vector f64vector f64vector) void)
    (define (threshold tv y e p out)
      (let ((theta (f64vector-ref p 4)))
        (f64vector-set! out 0 (- (f64vector-ref y 0) theta))))
    (: (reset f64vector f64vector f64vector f64vector f64vector) void)
    (define (reset tv y e p out)
      (let ((vreset (f64vector-ref p 5)))
        (f64vector-set! out 0 (if (>= (f64vector-ref e 0) 0.0) vreset (f64vector-ref y 0)))))))

(define iaf
  (make-crunch-hybrid-model
   n: 1 nev: 1 unit: iaf-unit
   rhs: '(rhs time: tv state: y out: dy)
   cond: '(threshold time: tv state: y thresholds: e out: out)
   pos: '(reset time: tv state: y thresholds: e out: out)
   context: `((p f64vector ,p))))

(define method (erk-method dopri5 kernel: 'rcl))

;; The compiled driver: a run context holds its buffers; each run
;; integrates to the given time and records the states.
(print "compiled driver:")
(define ctx (make-crunch-hybrid-context iaf method))
(crunch-hybrid-context-reset! ctx 0.0 (f64vector vreset) 0.001)
(let ((count (crunch-hybrid-run! ctx 50.0)))
  (do ((k 0 (+ k 1))) ((= k count))
    (let ((rc (crunch-hybrid-record ctx k)))   ; (x cx tag i ctl hs y e d r)
      (when (eq? (list-ref rc 2) 'found)
        (print "  spike at " (car rc))))))

;; The model is also an ordinary hybrid model: the Scheme drivers use its
;; compiled stepper and kernels.
(print "phase-cycle driver on the CRUNCH model:")
(let-values (((step sch) (make-hybrid-integral iaf method: method)))
  (hybrid-run step sch (make-hybrid-state iaf sch 0.0 (f64vector vreset) 0.001) 50.0
              on-state: (lambda (st)
                          (when (eq? (hybrid-root-tag (hybrid-state-ref sch st 'root)) 'found)
                            (print "  spike at " (hybrid-state-ref sch st 'x))))))

(print "hybrid-solve on the CRUNCH model:")
(let-values (((y d r events) (hybrid-solve iaf (erk-method dopri5) 0.0 (f64vector vreset) 50.0)))
  (for-each (lambda (ev) (print "  spike at " (car ev))) events))
