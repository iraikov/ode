;;;; tests/solver-events.scm
;;;;
;;;; Tests for event location in the solver (solver-set-events!) and for
;;;; the hybrid driver built on it (hybrid-solve).  Included from run.scm
;;;; after hybrid.scm, whose models it reuses.

(test-group "solver events"
  (define (drift t y yd) (f64vector-set! yd 0 1.0))
  (define (osc t y yd)
    (f64vector-set! yd 0 (f64vector-ref y 1))
    (f64vector-set! yd 1 (fpneg (f64vector-ref y 0))))
  (define (make s-rhs n y0 nev g . opts)
    (let ((s (make-ode-solver (erk-method dopri5) (make-ode-problem n: n rhs: s-rhs) rtol: 1e-10 atol: 1e-12)))
      (apply solver-set-events! s nev g opts)
      (solver-init! s 0.0 y0)
      s))
  (define o1 (make-f64vector 1)) (define o2 (make-f64vector 2))

  ;; rising crossing of t - c, directions
  (let ((s (make drift 1 (f64vector 0.0) 1 (lambda (t y g) (f64vector-set! g 0 (- (f64vector-ref y 0) 0.7))))))
    (let ((tr (solver-advance! s 2.0 o1)))
      (test-assert (format "rising root at 0.7: ~a" tr) (< (abs (- tr 0.7)) 1e-12))
      (test "root-info rise" (vector 1) (solver-root-info s))
      (test-assert "y at the root" (< (abs (- (f64vector-ref o1 0) 0.7)) 1e-12))
      (test "then tout, no root" 2.0 (solver-advance! s 2.0 o1))
      (test "root-info cleared" #f (solver-root-info s))))
  (for-each
   (lambda (dir expected)
     (let ((s (make drift 1 (f64vector 0.0) 1
                    (lambda (t y g) (f64vector-set! g 0 (- 0.7 (f64vector-ref y 0))))
                    directions: (vector dir))))
       (solver-advance! s 2.0 o1)
       (test (format "falling crossing with direction ~a" dir) expected (solver-root-info s))))
   '(1 -1 0)
   (list #f (vector -1) (vector -1)))

  ;; sin t from 0: the zero at t0 is not an event; then pi, 2 pi, 3 pi
  ;; alternate fall/rise and each is reported once
  (let ((s (make osc 2 (f64vector 0.0 1.0) 1 (lambda (t y g) (f64vector-set! g 0 (f64vector-ref y 0))))))
    (let loop ((k 1) (acc '()))
      (if (> k 3)
          (let ((acc (reverse acc)))
            (test-assert (format "sine zeros at k pi: ~a" acc)
                         (every (lambda (r k) (< (abs (- (car r) (* k (acos -1.0)))) 1e-8)) acc '(1 2 3)))
            (test "sine zero directions" '(-1 1 -1) (map cdr acc)))
          (let ((tr (solver-advance! s 20.0 o2)))
            (loop (+ k 1) (cons (cons tr (vector-ref (solver-root-info s) 0)) acc))))))

  ;; two conditions crossing at the same time are both flagged
  (let ((s (make drift 1 (f64vector 0.0) 2
                 (lambda (t y g)
                   (f64vector-set! g 0 (- (f64vector-ref y 0) 1.0))
                   (f64vector-set! g 1 (* 2.0 (- (f64vector-ref y 0) 1.0)))))))
    (solver-advance! s 3.0 (make-f64vector 1))
    (test "simultaneous roots" (vector 1 1) (solver-root-info s)))

  ;; a boolean condition fires at the end of the step where it becomes true
  (let ((s (make-ode-solver (erk-method dopri5) (make-ode-problem n: 1 rhs: drift) fixed-step: 0.1)))
    (solver-set-events! s 1 (lambda (t y g) (f64vector-set! g 0 (- t 0.55))) kinds: (vector 'boolean))
    (solver-init! s 0.0 (f64vector 0.0))
    (let ((tr (solver-advance! s 2.0 o1)))
      (test-assert (format "boolean condition at the step end after 0.55: ~a" tr)
                   (< (abs (- tr 0.6)) 1e-12))))

  ;; an output time before the event: tout first, then the event
  (let ((s (make drift 1 (f64vector 0.0) 1 (lambda (t y g) (f64vector-set! g 0 (- (f64vector-ref y 0) 0.7))))))
    (test "tout before the event" 0.3 (solver-advance! s 0.3 o1))
    (test "no root-info at tout" #f (solver-root-info s))
    (test-assert "then the event" (< (abs (- (solver-advance! s 2.0 o1) 0.7)) 1e-12)))

  ;; an event before a scheduled jump comes first; the jump is applied after
  (let* ((rhs (lambda (t y yd) (f64vector-set! yd 0 (if (>= t 1.0) 2.0 1.0))))
         (s (make-ode-solver (erk-method dopri5) (make-ode-problem n: 1 rhs: rhs) rtol: 1e-10 atol: 1e-12)))
    (solver-add-jump-times! s '(1.0))
    (solver-set-events! s 1 (lambda (t y g) (f64vector-set! g 0 (- (f64vector-ref y 0) 0.7))))
    (solver-init! s 0.0 (f64vector 0.0))
    (test-assert "event before the jump" (< (abs (- (solver-advance! s 2.0 o1) 0.7)) 1e-12))
    (test "then tout" 2.0 (solver-advance! s 2.0 o1))
    (test-assert (format "jump applied: y(2) = ~a" (f64vector-ref o1 0))
                 (< (abs (- (f64vector-ref o1 0) 3.0)) 1e-9))))

(test-group "hybrid driver on the solver"
  (define vinf (+ iaf-vL (/ iaf-Isyn iaf-gL)))
  (define T (* (/ iaf-C iaf-gL) (log (/ (- iaf-vreset vinf) (- iaf-theta vinf)))))
  (define (max-error ts expected) (fold (lambda (t e acc) (max acc (abs (- t e)))) 0.0 ts expected))

  (let-values (((y d r events) (hybrid-solve iaf-model (erk-method dopri5) 0.0 (f64vector iaf-vreset) 150.0 rtol: 1e-11 atol: 1e-11)))
    (let ((ts (map car events)))
      (test "iaf: spikes in 150 time units" (inexact->exact (floor (/ 150.0 T))) (length ts))
      (test-assert (format "iaf: spike times k T, max error ~a" (max-error ts (map (lambda (k) (* (+ k 1) T)) (iota (length ts)))))
                   (< (max-error ts (map (lambda (k) (* (+ k 1) T)) (iota (length ts)))) 1e-7))
      ;; the phase-cycle driver locates the same spikes
      (let ((eng (make-phase-cycle-engine iaf-model (erk-method dopri5 kernel: 'rcl) abstol: 1e-10 reltol: 1e-10)))
        (let-values (((step sch) (make-hybrid-integral iaf-model engine: eng)))
          (let ((pc '()))
            (hybrid-run step sch (make-hybrid-state iaf-model sch 0.0 (f64vector iaf-vreset) 0.001) 150.0
                        on-state: (lambda (st)
                                    (when (eq? (hybrid-root-tag (hybrid-state-ref sch st 'root)) 'found)
                                      (set! pc (cons (hybrid-state-ref sch st 'x) pc)))))
            (test-assert (format "iaf: both drivers agree, max difference ~a" (max-error ts (reverse pc)))
                         (and (= (length pc) (length ts)) (< (max-error ts (reverse pc)) 1e-7))))))))

  (let-values (((y d r events) (hybrid-solve iafrefr-model (erk-method dopri5) 0.0 (f64vector iaf-vreset) 150.0
                                             rtol: 1e-11 atol: 1e-11 d0: (f64vector 0.0) r0: (vector #t #f))))
    (let* ((ts (map car events))
           (expected (append-map (lambda (k) (list (+ (* (+ k 1) T) (* k iaf-trefr))
                                                   (* (+ k 1) (+ T iaf-trefr))))
                                 (iota (quotient (+ (length ts) 1) 2)))))
      (test-assert (format "iafrefr: spike and release times, max error ~a over ~a events"
                           (max-error ts expected) (length ts))
                   (and (> (length ts) 10) (< (max-error ts expected) 1e-7)))))

  ;; Bouncing ball with no step limit: a condition that is zero after the
  ;; bounce is judged just after it, so a whole flight inside one step is
  ;; still seen.
  (let* ((g 9.8) (k 0.8) (h0 1.0)
         (ball (make-hybrid-model
                n: 2 nev: 1
                rhs: (lambda (t y d r ydot)
                        (f64vector-set! ydot 0 (f64vector-ref y 1))
                        (f64vector-set! ydot 1 (- g)))
                cond: (lambda (t y e d r eout) (f64vector-set! eout 0 (fpneg (f64vector-ref y 0))) eout)
                pos: (lambda (t y e d r yout)
                        (f64vector-set! yout 0 (f64vector-ref y 0))
                        (f64vector-set! yout 1 (fp* (- k) (f64vector-ref y 1)))
                        yout)))
         (t1 (sqrt (/ (* 2.0 h0) g))) (v1 (* g t1))
         (expected (let loop ((j 0) (t t1) (acc '()))
                     (if (> t 3.5) (reverse acc)
                         (loop (+ j 1) (+ t (/ (* 2.0 (expt k (+ j 1)) v1) g)) (cons t acc))))))
    (let-values (((y d r events) (hybrid-solve ball (erk-method dopri5) 0.0 (f64vector h0 0.0) 3.5)))
      (let ((ts (map car events)))
        (test "bouncing ball: bounces before t = 3.5" (length expected) (length ts))
        (test-assert (format "bouncing ball: bounce times, max error ~a" (max-error ts expected))
                     (< (max-error ts expected) 1e-9))))))
