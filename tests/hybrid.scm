;;;; tests/hybrid.scm
;;;;
;;;; Tests for the phase-cycle hybrid driver (ode-hybrid compiled from
;;;; ode-step-scheduler): trajectories of salt's SML runtime reproduced
;;;; bit for bit, and event times against closed-form solutions.
;;;; Included from run.scm after explicit-solver.scm (for bits->flonum).

;;;; Models, written with the same operation order as the SML generated
;;;; by salt for its vdp, iaf and iafrefr examples.

(define vdp-model
  (make-hybrid-model
   n: 2
   rhs: (lambda (t y d r ydot)
                   (f64vector-set! ydot 1 (f64vector-ref y 0))
                   (f64vector-set! ydot 0 (fp- (fp* (fp- 1.0 (fpexpt (f64vector-ref y 1) 2.0))
                                                    (f64vector-ref y 0))
                                               (f64vector-ref y 1))))))

;; Leaky integrate-and-fire: C v' = -gL (v - vL) + Isyn, reset to vreset
;; when v reaches theta.
(define iaf-Isyn 20.0) (define iaf-gL 0.2) (define iaf-vL -70.0) (define iaf-C 1.0)
(define iaf-theta 25.0) (define iaf-vreset -65.0) (define iaf-trefr 5.0)

(define (iaf-dv v)
  (fp/ (fp+ (fp* (fpneg iaf-gL) (fp- v iaf-vL)) iaf-Isyn) iaf-C))

(define (iaf-pos t y e d r yout)
  (f64vector-set! yout 0 (if (signal-gte (f64vector-ref e 0) 0.0) iaf-vreset (f64vector-ref y 0)))
  yout)

(define (copy-neg t y e d r yout)
  (f64vector-set! yout 0 (f64vector-ref y 0))
  yout)

(define iaf-model
  (make-hybrid-model
   n: 1 nev: 1
   rhs: (lambda (t y d r ydot) (f64vector-set! ydot 0 (iaf-dv (f64vector-ref y 0))))
   cond: (lambda (t y e d r eout) (f64vector-set! eout 0 (fp- (f64vector-ref y 0) iaf-theta)) eout)
   pos: iaf-pos neg: copy-neg))

;; The same neuron with a sinusoidal input current Iamp sin(omega t): a
;; right-hand side that depends on t, so that a reused stage evaluated at
;; t + h differs from one evaluated at the next step's time.
(define forced-Iamp 10.0) (define forced-omega 0.5)
(define forced-model
  (make-hybrid-model
   n: 1 nev: 1
   rhs: (lambda (t y d r ydot)
          (f64vector-set! ydot 0 (fp/ (fp+ (fp+ (fp* (fpneg iaf-gL) (fp- (f64vector-ref y 0) iaf-vL)) iaf-Isyn)
                                           (fp* forced-Iamp (fpsin (fp* forced-omega t))))
                                      iaf-C)))
   cond: (lambda (t y e d r eout) (f64vector-set! eout 0 (fp- (f64vector-ref y 0) iaf-theta)) eout)
   pos: iaf-pos neg: copy-neg))

;; The same neuron with a refractory regime of length trefr after each
;; spike, during which v is held.
(define iafrefr-model
  (make-hybrid-model
   n: 1 nev: 2
   rhs: (lambda (t y d r ydot)
           (f64vector-set! ydot 0 (cond ((vector-ref r 1) 0.0)
                                        ((vector-ref r 0) (iaf-dv (f64vector-ref y 0)))
                                        (else 0.0))))
   cond: (lambda (t y e d r eout)
            (f64vector-set! eout 1 (if (vector-ref r 1) (fp- t (f64vector-ref d 0)) -1.0))
            (f64vector-set! eout 0 (if (vector-ref r 0) (fp- (f64vector-ref y 0) iaf-theta) -1.0))
            eout)
   pos: iaf-pos neg: copy-neg
   dsc: (lambda (t y e d)
          (f64vector (if (signal-gte (f64vector-ref e 0) 0.0) (fp+ t iaf-trefr) (f64vector-ref d 0))))
   regime: (lambda (e r)
             (let ((c0 (signal-gte (f64vector-ref e 0) 0.0))
                   (c1 (signal-gte (f64vector-ref e 1) 0.0)))
               (vector (cond (c0 #f) (c1 #t) (else (vector-ref r 0)))
                       (cond (c0 #t) (c1 #f) (else (vector-ref r 1))))))))

;; A state in the oracle's line format: (tag i (hs ...) x (y ...) (e ...) (d ...) (r ...)).
(define (state->line sch st)
  (define (ref f) (and (memq f (hybrid-state-fields sch)) (hybrid-state-ref sch st f)))
  (define (reals v) (if v (f64vector->list v) '()))
  (let ((rt (ref 'root)))
    (append
     (if rt
         (cases hybrid-root rt
           (RootBefore () (list 'before -1 '()))
           (RootStep (hs) (list 'step -1 hs))
           (RootFound (i hs) (list 'found i hs))
           (RootAfter (i hs) (list 'after i hs)))
         (list 'cont -1 '()))
     (list (ref 'x) (reals (ref 'y)) (reals (ref 'e)) (reals (ref 'd))
           (if (ref 'r) (vector->list (ref 'r)) '())))))

(define (oracle-line->values entry)
  ;; entry: (model k tag i (hs ...) x (y ...) (e ...) (d ...) (r ...))
  (match entry
    ((model k tag i hs x y e d r)
     (list tag i (map bits->flonum hs) (bits->flonum x)
           (map bits->flonum y) (map bits->flonum e) (map bits->flonum d) r))))

(test-group "phase-cycle driver reproduces dynamics.sml bit for bit"
  (let ((oracle (read-all (data-file "dynamics-traj.scm"))))
    (for-each
     (lambda (name m y0 e0 d0 r0)
       (let-values (((step sch) (make-hybrid-integral m method: (erk-method dopri5 kernel: 'rcl))))
         (let* ((lines (filter (lambda (l) (eq? (car l) name)) oracle))
                (st0 (make-hybrid-state m sch 0.0 y0 0.001 e0: e0 d0: d0 r0: r0)))
           (let loop ((lines lines) (st st0) (k 0) (first-bad #f) (nbad 0))
             (if (null? lines)
                 (begin
                   (test (format "~a: ~a states, first mismatch at ~a" name k first-bad) 0 nbad)
                   (test-assert (format "~a: oracle not empty" name) (> k 1000)))
                 (let* ((expected (oracle-line->values (car lines)))
                        (ours (state->line sch st))
                        (ok (equal? expected ours)))
                   (unless (or ok first-bad)
                     (print "  oracle: " expected)
                     (print "  ours:   " ours))
                   (loop (cdr lines) (step st) (+ k 1)
                         (or first-bad (and (not ok) k))
                         (if ok nbad (+ nbad 1)))))))))
     '(vdp iaf iafrefr)
     (list vdp-model iaf-model iafrefr-model)
     (list (f64vector -0.25 1.0) (f64vector -65.0) (f64vector -65.0))
     (list #f (f64vector -inf.0) (f64vector -inf.0 -inf.0))
     (list #f #f (f64vector 0.0))
     (list #f #f (vector #t #f)))))

(test-group "phase-cycle engine options reproduce dynamics.sml bit for bit"
  (import (only (chicken string) string-split))
  ;; runs named model/stepper/controller: rkdp is the 'rcl kernel, fdp
  ;; the 'float kernel.  The forced model's right-hand side depends on t,
  ;; so its runs also check that stages are reused at the same points.
  (let ((oracle (read-all (data-file "dynamics-traj-options.scm"))))
    (for-each
     (lambda (run)
       (let* ((parts (map string->symbol (string-split (symbol->string run) "/")))
              (name (car parts))
              (kernel (if (eq? (cadr parts) 'fdp) 'float 'rcl))
              (controller (caddr parts))
              (setup (alist-ref name
                                `((vdp ,vdp-model ,(f64vector -0.25 1.0) #f #f #f)
                                  (iaf ,iaf-model ,(f64vector -65.0) ,(f64vector -inf.0) #f #f)
                                  (forced ,forced-model ,(f64vector -65.0) ,(f64vector -inf.0) #f #f)
                                  (iafrefr ,iafrefr-model ,(f64vector -65.0) ,(f64vector -inf.0 -inf.0)
                                           ,(f64vector 0.0) ,(vector #t #f)))))
              (m (car setup)))
         (let-values (((step sch)
                       (make-hybrid-integral
                        m engine: (make-phase-cycle-engine m (erk-method dopri5 kernel: kernel)
                                                           controller: controller))))
           (let* ((lines (filter (lambda (l) (eq? (car l) run)) oracle))
                  (st0 (make-hybrid-state m sch 0.0 (cadr setup) 0.001
                                          e0: (caddr setup) d0: (cadddr setup) r0: (list-ref setup 4))))
             (let loop ((lines lines) (st st0) (k 0) (first-bad #f) (nbad 0))
               (if (null? lines)
                   (test-assert (format "~a: ~a states, first mismatch at ~a" run k first-bad)
                                (and (> k 500) (= nbad 0)))
                   (let* ((expected (oracle-line->values (car lines)))
                          (ours (state->line sch st))
                          (ok (equal? expected ours)))
                     (unless (or ok first-bad)
                       (print "  oracle: " expected)
                       (print "  ours:   " ours))
                     (loop (cdr lines) (step st) (+ k 1)
                           (or first-bad (and (not ok) k))
                           (if ok nbad (+ nbad 1))))))))))
     (delete-duplicates (map car oracle)))))

;;;; Closed-form event times

;; Steps st until the root is RootFound; returns (x . i) or #f after
;; max-steps steps.
(define (run-until-found step sch st max-steps)
  (let loop ((st st) (n max-steps))
    (let ((rt (hybrid-state-ref sch st 'root)))
      (cases hybrid-root rt
        (RootFound (i hs) (cons (hybrid-state-ref sch st 'x) i))
        (else (and (> n 0) (loop (step st) (- n 1))))))))

(test-group "closed-form event times, exact linear drift"
  ;; x' = a integrated exactly, so event times are limited only by the
  ;; crossing location.  The step size stays at h0 = maxstep = 0.5.
  (import yasos)
  (define h0 0.5)
  (define (tol t) (* 16.0 float-eps (max (abs t) 1.0)))
  (define (linear-stepper a)
    (object
     ((stepper-step! self t y h ynew err)
      (f64vector-set! ynew 0 (fp+ (f64vector-ref y 0) (fp* a h)))
      (f64vector-set! err 0 0.0)
      0)
     ((stepper-scale-error! self err abstol reltol) err)
     ((stepper-dense! self theta t0 h y0 y1 out)
      (f64vector-set! out 0 (fp+ (f64vector-ref y0 0) (fp* (fp* a theta) h)))
      0)))
  (define (identity-pos t y e d r yout) (f64vector-set! yout 0 (f64vector-ref y 0)) yout)
  ;; conds: list of procedures of time giving the threshold values
  (define (linear-model conds regime?)
    (make-hybrid-model
     n: 1 nev: (length conds)
     rhs: (lambda (t y d r ydot) (f64vector-set! ydot 0 1.0))
     cond: (lambda (t y e d r eout)
              (let loop ((cs conds) (i 0))
                (unless (null? cs)
                  (f64vector-set! eout i ((car cs) t))
                  (loop (cdr cs) (+ i 1))))
              eout)
     pos: identity-pos
     regime: (and regime? (lambda (e r) r))))
  (define (run conds max-steps #!key (regime? #f) (a 1.0) (x0 0.0))
    (let* ((m (linear-model conds regime?))
           (eng (make-phase-cycle-engine m #f stepper: (linear-stepper a))))
      (let-values (((step sch) (make-hybrid-integral m engine: eng)))
        (run-until-found
         step sch
         (make-hybrid-state m sch x0 (f64vector x0) h0
                            e0: (list->f64vector (map (lambda (c) (c x0)) conds))
                            d0: (and regime? (f64vector)) r0: (and regime? (vector)))
         max-steps))))
  (define (crossing c) (lambda (t) (fp- t c)))
  (define (check label c #!key (regime? #f))
    (let ((res (run (list (crossing c)) 10 regime?: regime?)))
      (test-assert (format "~a: t* = ~a, detected ~a" label c res)
                   (and res (= (cdr res) 0) (<= (abs (- (car res) c)) (tol c))))))

  (for-each
   (lambda (regime?)
     (let ((shape (if regime? "REGIME" "EVENT")))
       (check (string-append shape " ordinary crossing") (* 0.5 h0) regime?: regime?)
       (check (string-append shape " Near (theta=0)") 0.0 regime?: regime?)
       (check (string-append shape " Far (theta=1)") h0 regime?: regime?)
       (for-each (lambda (theta)
                   (check (format "~a Mid (theta=~a)" shape theta) (* h0 theta) regime?: regime?))
                 (if regime?
                     '(0.0001 0.001 0.01 0.5 0.99 0.999 0.9999)
                     '(0.0001 0.001 0.01 0.1 0.25 0.5 0.75 0.9 0.99 0.999 0.9999)))))
   '(#f #t))

  (test-assert "EVENT no crossing when the threshold lies behind"
               (not (run (list (crossing -100.0)) 200)))
  (let ((t0 (* 0.25 h0)))
    (test-assert "EVENT tangential condition (touches zero, no crossing) never fires"
                 (not (run (list (lambda (t) (fp* (fp- t t0) (fp- t t0)))) 20))))

  ;; Two thresholds k float-eps apart: the earlier wins (a tie goes to the
  ;; higher index), and the result is the same on every run.
  (let ((cmid (* 0.5 h0)))
    (for-each
     (lambda (k)
       (let* ((conds (list (crossing cmid) (crossing (+ cmid (* k float-eps)))))
              (r1 (run conds 10)) (r2 (run conds 10)))
         (test-assert (format "near-simultaneous k=~a deterministic" k) (equal? r1 r2))
         (test (format "near-simultaneous k=~a winner" k) (if (= k 0) 1 0) (and r1 (cdr r1)))))
     '(0 1 10 1000))
    (test "near-simultaneous: winner tracks time, not index" 1
          (cdr (run (list (crossing (+ cmid float-eps)) (crossing cmid)) 10)))))

(test-group "root search buffers and retry size"
  ;; Exact linear drift y' = 1 from y = x = 0 with h = maxstep = 0.5; the
  ;; engine's interpolant shares one buffer, as salt's does.
  (import yasos)
  (define h0 0.5)
  (define (close? a b) (<= (abs (- a b)) (* 16.0 float-eps (max (abs b) 1.0))))
  (define stepper
    (object
     ((stepper-step! self t y h ynew err)
      (f64vector-set! ynew 0 (fp+ (f64vector-ref y 0) h)) (f64vector-set! err 0 0.0) 0)
     ((stepper-scale-error! self err abstol reltol) err)
     ((stepper-dense! self theta t0 h y0 y1 out)
      (f64vector-set! out 0 (fp+ (f64vector-ref y0 0) (fp* theta h))) 0)))
  (define (found-state c0 c1)
    (let* ((m (make-hybrid-model
               n: 1 nev: 2
               rhs: (lambda (t y d r ydot) (f64vector-set! ydot 0 1.0))
               cond: (lambda (t y e d r eout)
                        (f64vector-set! eout 0 (fp- t c0))
                        (f64vector-set! eout 1 (fp- t c1))
                        eout)
               pos: (lambda (t y e d r yout) (f64vector-set! yout 0 (f64vector-ref y 0)) yout)))
           (eng (make-phase-cycle-engine m #f stepper: stepper)))
      (let-values (((step sch) (make-hybrid-integral m engine: eng)))
        (let loop ((st (make-hybrid-state m sch 0.0 (f64vector 0.0) h0 e0: (f64vector (- c0) (- c1))))
                   (k 0))
          (cond ((eq? (hybrid-root-tag (hybrid-state-ref sch st 'root)) 'found)
                 (list (hybrid-state-ref sch st 'x) (hybrid-state-ref sch st 'y)
                       (hybrid-state-ref sch st 'e)))
                ((> k 10) #f)
                (else (loop (step st) (+ k 1))))))))

  ;; Two Mid crossings, the earlier at the higher index (located first):
  ;; the located state belongs to the located time.
  (let ((res (found-state (* 0.6 h0) (* 0.4 h0))))
    (test-assert (format "two Mid crossings: located state matches located time ~a" res)
                 (and res (close? (car res) (* 0.4 h0))
                      (close? (f64vector-ref (cadr res) 0) (car res)))))
  ;; A Near crossing at index 0 wins over a Mid at index 1 located first:
  ;; the state keeps the end-of-step threshold values.
  (let ((res (found-state 0.0 (* 0.4 h0))))
    (test-assert (format "Near after Mid keeps end-of-step thresholds ~a" res)
                 (and res (close? (f64vector-ref (caddr res) 1) (* 0.6 h0)))))

  ;; A rejected step's retry is a fraction of the step attempted, even when
  ;; the stored step size is larger.
  (let ((next (rcl-controller (f64vector 4.0) 0.001
                               (make-controller-state #t 0.4 0.4 0.0 +inf.0) 0.5)))
    (test-assert "controller: rejected" (not (controller-state-accepted? next)))
    (test "controller: retry is 0.9 * 4^-1/4 of the attempted step"
          (* 0.9 (expt 4.0 -0.25) 0.001) (controller-state-h next))))

(test-group "closed-form event times, DOPRI5"
  ;; Collects the times of RootFound states up to tmax.
  (define (event-times m tmax #!key (y0 #f) (e0 #f) (d0 #f) (r0 #f) (abstol 1e-10) (reltol 1e-10)
                       (maxstep 0.5))
    (let ((eng (make-phase-cycle-engine m (erk-method dopri5 kernel: 'rcl) abstol: abstol reltol: reltol maxstep: maxstep)))
      (let-values (((step sch) (make-hybrid-integral m engine: eng)))
        (let ((times '()))
          (hybrid-run step sch (make-hybrid-state m sch 0.0 y0 0.001 e0: e0 d0: d0 r0: r0) tmax
                      on-state: (lambda (st)
                                  (cases hybrid-root (hybrid-state-ref sch st 'root)
                                    (RootFound (i hs) (set! times (cons (hybrid-state-ref sch st 'x) times)))
                                    (else #f))))
          (reverse times)))))
  (define (max-error ts expected)
    (fold (lambda (t e acc) (max acc (abs (- t e)))) 0.0 ts expected))

  ;; iaf: v(t) = v_inf + (vreset - v_inf) exp(-t/tau), v_inf = vL + Isyn/gL,
  ;; tau = C/gL; period T = tau ln((vreset - v_inf)/(theta - v_inf)).
  (let* ((vinf (+ iaf-vL (/ iaf-Isyn iaf-gL))) (tau (/ iaf-C iaf-gL))
         (T (* tau (log (/ (- iaf-vreset vinf) (- iaf-theta vinf)))))
         (ts (event-times iaf-model 150.0 y0: (f64vector iaf-vreset) e0: (f64vector -inf.0)))
         (expected (map (lambda (k) (* (+ k 1) T)) (iota (length ts)))))
    (test "iaf: spikes in 150 time units" (inexact->exact (floor (/ 150.0 T))) (length ts))
    (test-assert (format "iaf: spike times k T, T = ~a, max error ~a" T (max-error ts expected))
                 (< (max-error ts expected) 1e-7))
    ;; iafrefr: v is held for trefr after each spike, so spike k is at
    ;; k T + (k - 1) trefr.
    (let* ((ts (event-times iafrefr-model 150.0 y0: (f64vector iaf-vreset)
                            e0: (f64vector -inf.0 -inf.0) d0: (f64vector 0.0) r0: (vector #t #f)))
           (spikes (filter (lambda (t) #t) ts))
           ;; RootFound states alternate: spike (index 0), end of refractory (index 1)
           (expected (append-map (lambda (k) (list (+ (* (+ k 1) T) (* k iaf-trefr))
                                                   (* (+ k 1) (+ T iaf-trefr))))
                                 (iota (quotient (+ (length ts) 1) 2)))))
      (test-assert (format "iafrefr: spike and release times, max error ~a over ~a events"
                           (max-error spikes expected) (length spikes))
                   (and (> (length spikes) 10) (< (max-error spikes expected) 1e-7)))))

  ;; Bouncing ball: h'' = -g, bounce when h falls through 0 with
  ;; restitution k.  Impact at t1 = sqrt(2 h0/g) with speed v1 = g t1;
  ;; then intervals 2 k^j v1 / g.
  ;;
  ;; After a bounce the threshold -h is exactly zero, and a rise from zero
  ;; to positive within one step counts as a crossing at the step's start.
  ;; A step that holds a whole flight (up and down again) therefore
  ;; reports a spurious bounce at once; maxstep is kept below the
  ;; shortest flight checked here.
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
         (ts (event-times ball 2.9 y0: (f64vector h0 0.0) e0: (f64vector -1.0) maxstep: 0.05))
         (t1 (sqrt (/ (* 2.0 h0) g))) (v1 (* g t1))
         (expected (let loop ((j 0) (t t1) (acc '()))
                     (if (> t 2.9) (reverse acc)
                         (loop (+ j 1) (+ t (/ (* 2.0 (expt k (+ j 1)) v1) g)) (cons t acc))))))
    (test "bouncing ball: bounces before t = 2.9" (length expected) (length ts))
    (test-assert (format "bouncing ball: bounce times, max error ~a" (max-error ts expected))
                 (< (max-error ts expected) 1e-9))
    ;; With the default maxstep 0.5, the flight after the fifth bounce
    ;; (0.30) fits in one step and a spurious bounce follows at once.
    (let ((ts (event-times ball 2.9 y0: (f64vector h0 0.0) e0: (f64vector -1.0))))
      (test-assert "bouncing ball, maxstep 0.5: spurious repeated bounce after the fifth"
                   (and (> (length ts) 5) (< (abs (- (list-ref ts 5) (list-ref ts 4))) 1e-12))))))

(test-group "phase-cycle engine: kernels and controllers"
  (import (only ode-control pi-state?) ode-method)
  ;; iaf with a count of right-hand side evaluations.
  (define nrhs 0)
  (define counted-iaf
    (make-hybrid-model
     n: 1 nev: 1
     rhs: (lambda (t y d r ydot)
            (set! nrhs (+ nrhs 1))
            (f64vector-set! ydot 0 (/ (+ (* (- iaf-gL) (- (f64vector-ref y 0) iaf-vL)) iaf-Isyn) iaf-C)))
     cond: (lambda (t y e d r eout) (f64vector-set! eout 0 (- (f64vector-ref y 0) iaf-theta)) eout)
     pos: (lambda (t y e d r yout)
            (f64vector-set! yout 0 (if (signal-gte (f64vector-ref e 0) 0.0) iaf-vreset (f64vector-ref y 0)))
            yout)))
  ;; The states of a run to tmax with the given kernel and controller.
  (define (states kernel controller tmax)
    (let ((eng (make-phase-cycle-engine counted-iaf (erk-method dopri5 kernel: kernel)
                                        abstol: 1e-10 reltol: 1e-10 controller: controller)))
      (let-values (((step sch) (make-hybrid-integral counted-iaf engine: eng)))
        (set! nrhs 0)
        (let ((acc '()))
          (hybrid-run step sch (make-hybrid-state counted-iaf sch 0.0 (f64vector iaf-vreset) 0.001) tmax
                      on-state: (lambda (st) (set! acc (cons st acc))))
          (values sch (reverse acc))))))
  (define (tag sch st) (hybrid-root-tag (hybrid-state-ref sch st 'root)))
  (define T (let ((vinf (+ iaf-vL (/ iaf-Isyn iaf-gL))) (tau (/ iaf-C iaf-gL)))
              (* tau (log (/ (- iaf-vreset vinf) (- iaf-theta vinf))))))

  (for-each
   (lambda (kernel)
     (for-each
      (lambda (controller)
        (let-values (((sch sts) (states kernel controller 100.0)))
          (let* ((ts (filter-map (lambda (st) (and (eq? (tag sch st) 'found) (hybrid-state-ref sch st 'x))) sts))
                 (err (fold (lambda (t k acc) (max acc (abs (- t (* (+ k 1) T))))) 0.0 ts (iota (length ts)))))
            (test-assert (format "~a kernel, ~a controller: ~a spikes at k T, max error ~a"
                                 kernel controller (length ts) err)
                         (and (= (length ts) (inexact->exact (floor (/ 100.0 T)))) (< err 1e-7))))))
      '(rcl pi i h211b h312pid)))
   '(rcl float))

  ;; Both kernels take the same steps with the same evaluations: a retry
  ;; reuses the first stage, a step from the last result reuses the last
  ;; stage of DOPRI5, and only the first step and the step after each
  ;; response evaluate all seven stages.
  (let*-values (((sch-r sts-r) (states 'rcl 'rcl 100.0))
                ((n-rcl) nrhs)
                ((sch-f sts-f) (states 'float 'rcl 100.0))
                ((n-float) nrhs))
    (test "rcl and float kernels: the same number of states" (length sts-r) (length sts-f))
    (test "rcl and float kernels: the same number of evaluations" n-rcl n-float)
    (let ((spikes (length (filter (lambda (st) (eq? (tag sch-r st) 'found)) sts-r))))
      (test-assert (format "~a evaluations: 6 per attempt, and one more at the start and after each of ~a spikes"
                           n-rcl spikes)
                   (= 0 (modulo (- n-rcl (+ spikes 1)) 6)))))

  ;; The controller state carries the history of an ode-control
  ;; controller, which starts afresh after every response.
  (let-values (((sch sts) (states 'float 'pi 100.0)))
    (define (history st) (controller-state-history (hybrid-state-ref sch st 'cst)))
    ;; neither the initial state nor the probe step after a response
    ;; consults the controller, so the first step state and one step
    ;; state per spike have no history
    (let ((steps (filter (lambda (st) (eq? (tag sch st) 'step)) sts))
          (spikes (length (filter (lambda (st) (eq? (tag sch st) 'found)) sts))))
      (test-assert "pi controller: every history is a pi-state or none"
                   (every (lambda (st) (or (not (history st)) (pi-state? (history st)))) sts))
      (test "pi controller: step states without history: the first, and one per spike"
            (+ spikes 1) (length (filter (lambda (st) (not (history st))) steps))))
    (test-assert "pi controller: no history right after a response"
                 (every (lambda (st) (not (history st)))
                        (filter (lambda (st) (eq? (tag sch st) 'after)) sts))))
  (let-values (((sch sts) (states 'rcl 'rcl 20.0)))
    (test-assert "rcl controller: no history"
                 (every (lambda (st) (not (controller-state-history (hybrid-state-ref sch st 'cst)))) sts)))

  (test-assert "unknown controller name is an error"
               (raises? (lambda () (make-phase-cycle-engine counted-iaf (erk-method dopri5) controller: 'nonesuch))))
  (test-assert "a method without a continuous extension is an error"
               (raises? (lambda () (make-phase-cycle-engine counted-iaf (erk-method heun-euler))))))
