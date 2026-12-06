;;;; examples/crunch-izhfs.scm
;;;;
;;;; The fast-spiking interneuron of izhfs.scm with its kernels written in
;;;; CRUNCH and compiled to native code, its parameters in a context
;;;; vector
;;;;
;;;;   p = (C k vr vt vpeak c a b vb I)
;;;;
;;;; and a second context vector counting the evaluations of the
;;;; right-hand side.  The model is integrated for 1000 ms, with the
;;;; tolerances of izhfs.scm, by
;;;;
;;;;   - the compiled driver, with each kernel of DOPRI5 ('rcl and
;;;;     'float): the step scheduler, the model's kernels and the stepper
;;;;     in one native routine;
;;;;   - the Scheme phase-cycle driver on the CRUNCH model, with each
;;;;     kernel: the compiled stepper and kernels, called from Scheme;
;;;;   - hybrid-solve on the CRUNCH model, with the compiled 'float
;;;;     stepper.
;;;;
;;;; For each, the number of spikes, the last spike time, the number of
;;;; right-hand side evaluations and the run time are printed.  The run
;;;; time is the best of three runs, after the module is compiled (or
;;;; loaded from the cache), and includes recording the states.
;;;;
;;;; Run with: csi -s examples/crunch-izhfs.scm

(import srfi-4 (chicken format) (chicken time) (only srfi-1 last)
        ode-tableau-catalog ode-method ode-hybrid ode-crunch ode-crunch-hybrid)

(define C 20.0) (define k 1.0) (define vr -55.0) (define vt -40.0)
(define vpeak 25.0) (define c -45.0)
(define a 0.2) (define b 0.025) (define vb -55.0) (define I 400.0)

(define v0 -65.0)
(define u0 (* b v0))
(define t-end 1000.0)
(define rtol 1e-8)
(define atol 1e-10)

;; The parameters and the evaluation counter, passed to every kernel call.
(define p (f64vector C k vr vt vpeak c a b vb I))
(define count (f64vector 0.0))

(define izhfs-unit
  (crunch-unit izhfs (export rhs threshold reset)
    (: (rhs f64vector f64vector f64vector f64vector f64vector) void)
    (define (rhs tv y p count dy)
      (let ((C (f64vector-ref p 0)) (k (f64vector-ref p 1))
            (vr (f64vector-ref p 2)) (vt (f64vector-ref p 3))
            (a (f64vector-ref p 6)) (b (f64vector-ref p 7))
            (vb (f64vector-ref p 8)) (I (f64vector-ref p 9))
            (v (f64vector-ref y 0)) (u (f64vector-ref y 1)))
        (f64vector-set! count 0 (+ (f64vector-ref count 0) 1.0))
        (let ((x (- v vb)))
          (f64vector-set! dy 0 (/ (+ (+ (* (* k (- v vr)) (- v vt)) (- u)) I) C))
          (f64vector-set! dy 1 (* a (- (* (* (* b x) x) x) u))))))
    (: (threshold f64vector f64vector f64vector f64vector f64vector f64vector) void)
    (define (threshold tv y e p count out)
      (f64vector-set! out 0 (- (f64vector-ref y 0) (f64vector-ref p 4))))
    (: (reset f64vector f64vector f64vector f64vector f64vector f64vector) void)
    (define (reset tv y e p count out)
      (f64vector-set! out 0 (if (>= (f64vector-ref e 0) 0.0) (f64vector-ref p 5) (f64vector-ref y 0)))
      (f64vector-set! out 1 (f64vector-ref y 1)))))

(define izhfs
  (make-crunch-hybrid-model
   n: 2 nev: 1 unit: izhfs-unit
   rhs: '(rhs time: tv state: y out: dy)
   cond: '(threshold time: tv state: y thresholds: e out: out)
   pos: '(reset time: tv state: y thresholds: e out: out)
   context: `((p f64vector ,p) (count f64vector ,count))))

(define rcl (erk-method dopri5 kernel: 'rcl))
(define float (erk-method dopri5 kernel: 'float))

;; One module holds both drivers, the steppers and the model's kernels.
(crunch-hybrid-link (list (cons izhfs rcl) (cons izhfs float)))

;; Runs (thunk) three times, each time from a zeroed counter; returns the
;; spike times of the last run and the best run time in ms.
(define (best-of-three thunk)
  (let loop ((i 0) (best #f) (ts #f))
    (if (= i 3)
        (values ts best)
        (begin
          (f64vector-set! count 0 0.0)
          (let* ((t0 (current-process-milliseconds))
                 (ts (thunk))
                 (dt (- (current-process-milliseconds) t0)))
            (loop (+ i 1) (if best (min best dt) dt) ts))))))

;; x >= 0 with four decimals (linking sets the flonum print precision to
;; 17 digits, so rounding alone does not shorten the printed number).
(define (fixed4 x)
  (let* ((n (inexact->exact (round (* 1e4 x))))
         (frac (number->string (remainder n 10000))))
    (string-append (number->string (quotient n 10000)) "."
                   (make-string (- 4 (string-length frac)) #\0) frac)))

(define (report label thunk)
  (let-values (((ts ms) (best-of-three thunk)))
    (printf "  ~a ~a spikes, last at ~a ms, ~a evaluations, ~a ms~%"
            label (length ts) (fixed4 (last ts))
            (inexact->exact (f64vector-ref count 0)) ms)))

;; The compiled driver: the spike times are the recorded states whose
;; phase is found.
(define (compiled method)
  (let ((ctx (make-crunch-hybrid-context izhfs method)))
    (lambda ()
      (crunch-hybrid-context-reset! ctx 0.0 (f64vector v0 u0) 0.001)
      (let ((n (crunch-hybrid-run! ctx t-end abstol: atol reltol: rtol)))
        (let loop ((i (- n 1)) (ts '()))
          (if (< i 0)
              ts
              (let ((rc (crunch-hybrid-record ctx i)))   ; (x cx tag i ctl hs y e d r)
                (loop (- i 1) (if (eq? (list-ref rc 2) 'found) (cons (car rc) ts) ts)))))))))

;; The Scheme phase-cycle driver on the CRUNCH model.
(define (phase-cycle method)
  (lambda ()
    (let-values (((step sch)
                  (make-hybrid-integral
                   izhfs engine: (make-phase-cycle-engine izhfs method reltol: rtol abstol: atol))))
      (let ((ts '()))
        (hybrid-run step sch (make-hybrid-state izhfs sch 0.0 (f64vector v0 u0) 0.001) t-end
                    on-state: (lambda (st)
                                (when (eq? (hybrid-root-tag (hybrid-state-ref sch st 'root)) 'found)
                                  (set! ts (cons (hybrid-state-ref sch st 'x) ts)))))
        (reverse ts)))))

(printf "izhfs in CRUNCH, ~a ms, rtol ~a, atol ~a:~%" t-end rtol atol)
(report "compiled driver, rcl kernel:     " (compiled rcl))
(report "compiled driver, float kernel:   " (compiled float))
(report "phase-cycle driver, rcl kernel:  " (phase-cycle rcl))
(report "phase-cycle driver, float kernel:" (phase-cycle float))
(report "hybrid-solve, float kernel:      "
        (lambda ()
          (let-values (((y d r events) (hybrid-solve izhfs float 0.0 (f64vector v0 u0) t-end
                                                     rtol: rtol atol: atol)))
            (map car events))))
