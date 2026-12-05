;;;; examples/pinsky-rinzel.scm
;;;;
;;;; The Pinsky-Rinzel two-compartment model of a CA3 pyramidal neuron
;;;; (Pinsky PF, Rinzel J, Intrinsic and network rhythmogenesis in a
;;;; reduced Traub model for CA3 neurons, J Comput Neurosci 1:39-60,
;;;; 1994), with voltages in mV relative to ground and time in ms.
;;;;
;;;; The soma has a leak, a fast sodium current with instantaneous
;;;; activation and a delayed rectifier; the dendrite has a leak, a
;;;; high-threshold calcium current, a calcium-activated potassium
;;;; current (C), an after-hyperpolarization current (AHP) and a calcium
;;;; pool.  The compartments are joined by a conductance gc; p is the
;;;; fraction of the membrane area in the soma.  A constant current Is is
;;;; injected into the soma.  The eight states are
;;;;
;;;;   y = (Vs Vd h n s c q Ca).
;;;;
;;;; With these parameters the cell fires bursts: a fast somatic spike
;;;; and a second, smaller one riding on a slow dendritic calcium spike,
;;;; then a long pause while the AHP current decays.  After a transient
;;;; the bursts recur with a period of about 495 ms.  The example
;;;; integrates the model with DOPRI5, locates every somatic spike as an
;;;; event of the solver (a rising crossing of Vs = -20 mV), groups the
;;;; spikes into bursts and prints the solver's statistics.
;;;;
;;;; Run with: csi -s examples/pinsky-rinzel.scm

(import srfi-4 (chicken format) (only srfi-1 last) ode-tableau-catalog ode-problem ode-method ode-solver)

;; Reversal potentials (mV)
(define VL -60.0) (define VNa 60.0) (define VK -75.0) (define VCa 80.0)

;; Maximal conductances (mS/cm2)
(define gLs 0.1) (define gNa 30.0) (define gKdr 15.0)
(define gLd 0.1) (define gCa 10.0) (define gKahp 0.8) (define gKC 15.0)

;; Coupling conductance, soma area fraction, membrane capacitance
;; (uF/cm2), somatic current (uA/cm2), AHP gate closing rate (1/ms)
(define gc 2.1) (define p 0.5) (define Cm 3.0)
(define Is 0.75) (define beta-q 0.001)

;; Soma rate functions (1/ms)
(define (alpha-m v) (/ (* 0.32 (- -46.9 v)) (- (exp (/ (- -46.9 v) 4.0)) 1.0)))
(define (beta-m v) (/ (* 0.28 (+ v 19.9)) (- (exp (/ (+ v 19.9) 5.0)) 1.0)))
(define (alpha-h v) (* 0.128 (exp (/ (- -43.0 v) 18.0))))
(define (beta-h v) (/ 4.0 (+ 1.0 (exp (/ (- -20.0 v) 5.0)))))
(define (alpha-n v) (/ (* 0.016 (- -24.9 v)) (- (exp (/ (- -24.9 v) 5.0)) 1.0)))
(define (beta-n v) (* 0.25 (exp (- -1.0 (* 0.025 v)))))

;; Dendrite rate functions (1/ms)
(define (alpha-s v) (/ 1.6 (+ 1.0 (exp (* -0.072 (- v 5.0))))))
(define (beta-s v) (/ (* 0.02 (+ v 8.9)) (- (exp (/ (+ v 8.9) 5.0)) 1.0)))
(define (alpha-c v)
  (if (> (+ v 10.0) 0.0)
      (* 2.0 (exp (/ (- -53.5 v) 27.0)))
      (/ (exp (- (/ (+ v 50.0) 11.0) (/ (+ v 53.5) 27.0))) 18.975)))
(define (beta-c v)
  (if (> (+ v 10.0) 0.0)
      0.0
      (- (* 2.0 (exp (/ (- -53.5 v) 27.0))) (alpha-c v))))
(define (alpha-q ca) (min (* 0.00002 ca) 0.01))
(define (chi ca) (min (/ ca 250.0) 1.0))

;; dx/dt of a gate x with opening rate a and closing rate b
(define (gate a b x) (- a (* (+ a b) x)))

(define (pinsky-rinzel t y ydot)
  (let ((Vs (f64vector-ref y 0)) (Vd (f64vector-ref y 1))
        (h (f64vector-ref y 2)) (n (f64vector-ref y 3))
        (s (f64vector-ref y 4)) (c (f64vector-ref y 5))
        (q (f64vector-ref y 6)) (Ca (f64vector-ref y 7)))
    (let* ((m-inf (/ (alpha-m Vs) (+ (alpha-m Vs) (beta-m Vs))))
           (INa (* gNa m-inf m-inf h (- Vs VNa)))
           (IKdr (* gKdr n (- Vs VK)))
           (ICa (* gCa s s (- Vd VCa)))
           (IKahp (* gKahp q (- Vd VK)))
           (IKC (* gKC c (chi Ca) (- Vd VK)))
           ;; coupling currents, per unit area of each compartment
           (Isd (/ (* gc (- Vd Vs)) p))
           (Ids (/ (* gc (- Vs Vd)) (- 1.0 p))))
      (f64vector-set! ydot 0 (/ (+ (- (* gLs (- Vs VL))) (- INa) (- IKdr) Isd (/ Is p)) Cm))
      (f64vector-set! ydot 1 (/ (+ (- (* gLd (- Vd VL))) (- ICa) (- IKahp) (- IKC) Ids) Cm))
      (f64vector-set! ydot 2 (gate (alpha-h Vs) (beta-h Vs) h))
      (f64vector-set! ydot 3 (gate (alpha-n Vs) (beta-n Vs) n))
      (f64vector-set! ydot 4 (gate (alpha-s Vd) (beta-s Vd) s))
      (f64vector-set! ydot 5 (gate (alpha-c Vd) (beta-c Vd) c))
      (f64vector-set! ydot 6 (gate (alpha-q Ca) beta-q q))
      (f64vector-set! ydot 7 (- (* -0.13 ICa) (* 0.075 Ca))))))

(define n 8)
(define y0 (f64vector -60.0 -60.0 0.25 0.2 0.01 0.08 0.01 1e-6))
(define t-end 2000.0)
(define spike-threshold -20.0)

(define problem (make-ode-problem n: n rhs: pinsky-rinzel))
(define solver (make-ode-solver (erk-method dopri5) problem rtol: 1e-6 atol: 1e-8))

;; A somatic spike is a rising crossing of the threshold by Vs.
(solver-set-events! solver 1
                    (lambda (t y g) (f64vector-set! g 0 (- (f64vector-ref y 0) spike-threshold)))
                    directions: (vector 1))
(solver-init! solver 0.0 y0)

;; The spike times, in increasing order.
(define spike-times
  (let ((y (make-f64vector n)))
    (let loop ((acc '()))
      (let ((t (solver-advance! solver t-end y)))
        (cond ((solver-root-info solver) (loop (cons t acc)))
              (else (reverse acc)))))))

;; The spikes grouped into bursts: a spike more than gap ms after the
;; previous one starts a new burst.
(define (bursts ts gap)
  (let loop ((ts ts) (current '()) (acc '()))
    (cond ((null? ts)
           (reverse (if (null? current) acc (cons (reverse current) acc))))
          ((or (null? current) (<= (- (car ts) (car current)) gap))
           (loop (cdr ts) (cons (car ts) current) acc))
          (else (loop (cdr ts) (list (car ts)) (cons (reverse current) acc))))))

(printf "Pinsky-Rinzel, Is = ~a uA/cm2, gc = ~a mS/cm2, DOPRI5, t from 0 to ~a ms~%~%"
        Is gc t-end)
(define (round1 x) (/ (round (* 10.0 x)) 10.0))

(printf "~a somatic spikes~%" (length spike-times))
(let loop ((bs (bursts spike-times 20.0)) (prev #f))
  (unless (null? bs)
    (let ((b (car bs)))
      (printf "  burst at ~a ms: ~a spikes over ~a ms~a~%"
              (round1 (car b)) (length b) (round1 (- (last b) (car b)))
              (if prev (format ", ~a ms after the previous burst" (round1 (- (car b) prev))) ""))
      (loop (cdr bs) (car b)))))
(printf "~%~a~%" (solver-statistics solver))
