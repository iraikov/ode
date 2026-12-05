;;;; solver.scm
;;;;
;;;; An initial value problem solver: a method (ode-method) bound to a
;;;; problem y' = f(t, y) (ode-problem), with a step-size controller
;;;; (ode-control) and a vector space (ode-vspace).
;;;;
;;;; The interface follows CVODE/ARKODE so that other backends (the
;;;; SUNDIALS bindings) can implement the same operations:
;;;;
;;;;   (solver-init! s t0 y0)          start a new problem
;;;;   (solver-advance! s tout yout)   integrate to tout, write y(tout)
;;;;   (solver-advance! s tout yout 'one-step)
;;;;                                   take one accepted step, write y
;;;;   (solver-interpolate! s t out)   dense output within the last step
;;;;   (solver-reinit! s t y)          restart from a new state
;;;;   (solver-set-stop-time! s t)     never step past t
;;;;   (solver-statistics s)           steps, rejections, f evaluations
;;;;
;;;; In normal mode the solver steps past tout as long as no stop time
;;;; or scheduled time intervenes, and obtains y(tout) from the dense
;;;; output, as CVODE does.
;;;;
;;;; Scheduled times.  Two kinds of times known in advance can be
;;;; registered:
;;;;
;;;;   - jump times, where the right-hand side is discontinuous (a
;;;;     stimulus switching on, a synaptic input arriving).  The solver
;;;;     ends a step at the largest float below the jump time and begins
;;;;     the next step at the smallest float above it, so that no stage
;;;;     ever straddles the discontinuity; the first stage of the next
;;;;     step is evaluated afresh (no FSAL reuse across a jump).  The
;;;;     right-hand side is taken to be right-continuous: f evaluated at
;;;;     or after the jump time gives the post-jump value.
;;;;
;;;;   - step times, where the solver must land exactly (a recording
;;;;     grid, a protocol boundary) without any discontinuity.
;;;;
;;;; A step shortened to reach a scheduled time does not shrink the next
;;;; step: the controller's earlier proposal is kept if it was larger.  A
;;;; step that would stop short of a boundary by less than a millionth of
;;;; its length is stretched to reach it, so that rounding in t never
;;;; leaves a sliver step behind.
;;;;
;;;; Output times.  For a method with a continuous extension, normal mode
;;;; steps past tout and evaluates the extension there.  A method without
;;;; one has only the cubic Hermite fallback, whose error can exceed the
;;;; method's own by orders of magnitude at large steps; for such methods
;;;; normal mode lands on tout exactly instead.
;;;;
;;;; Fixed-step mode (fixed-step: h) takes steps of size h without error
;;;; control, still honouring tout, stop and scheduled times.
;;;;
;;;; Minimum step.  A step of size hmin or less is accepted even when its
;;;; error estimate exceeds the tolerance, so that integration continues
;;;; through a region the tolerance cannot be met in; each such step is
;;;; counted as hmin-accepts in the statistics.
;;;;
;;;; Dense output is available on the last accepted step [t0, t1] only,
;;;; widened by a few units of rounding so that the left limit at a jump
;;;; (just below the jump time) and y at t (just above it) can be read.
;;;;
;;;; Events.  solver-set-events! registers condition functions g(t, y)
;;;; (with a direction and kind per condition, see make-event-locator in
;;;; ode-events).  After every step the conditions are compared at both
;;;; ends of the part of the step not yet searched; a change is located on
;;;; the dense output, and solver-advance! returns at the event time with
;;;; y interpolated there, while the solver's own state stays at the end
;;;; of the step, as in CVODE.  solver-root-info then gives, per
;;;; condition, +1 (rise), -1 (fall) or 0; it is #f after a return that
;;;; was not an event.  A further call continues the search from the event
;;;; time.  At the start of a search from an event, or after init or
;;;; reinit, every condition is judged by its value a few rounding units
;;;; later (and elsewhere a condition that is exactly zero), so that a
;;;; condition left near zero by a reset neither fires again at once nor
;;;; misses a change of sign within the next step.  A change within those
;;;; few rounding units after an event is not reported separately.

(module ode-solver

  (ode-solver? solver-init! solver-advance! solver-interpolate! solver-reinit!
   solver-set-stop-time! solver-set-tolerances! solver-add-jump-times!
   solver-add-step-times! solver-statistics solver-t solver-y solver-h
   solver-last-step-bounds solver-stepper solver-set-events! solver-root-info
   make-ode-solver)

  (import (scheme base) (chicken base) (chicken flonum) (chicken fixnum)
          (only (chicken sort) sort merge)
          srfi-1 srfi-4 yasos mathh
          ode-vspace ode-tableau ode-erk ode-control ode-events ode-problem ode-method)

  (define-predicate ode-solver?)
  (define-operation (solver-init! s t0 y0))
  ;; mode: 'normal or 'one-step (see solver-advance!).
  (define-operation (solver-advance-mode! s tout yout mode))
  (define-operation (solver-interpolate! s t out))
  (define-operation (solver-reinit! s t y))
  (define-operation (solver-set-stop-time! s t))
  (define-operation (solver-set-tolerances! s rtol atol))
  (define-operation (solver-add-jump-times! s ts))
  (define-operation (solver-add-step-times! s ts))
  (define-operation (solver-statistics s))
  (define-operation (solver-t s))
  (define-operation (solver-y s))
  (define-operation (solver-h s))
  ;; (values t0 t1) of the last accepted step.
  (define-operation (solver-last-step-bounds s))
  (define-operation (solver-stepper s))
  (define-operation (solver-set-events-proc! s nev g! loc))
  (define-operation (solver-root-info s))

  ;; Registers nev event conditions: (g! t y gout) writes their values
  ;; into the f64vector gout.  directions, kinds and root-finder are as in
  ;; make-event-locator; tol is the time tolerance of event location
  ;; relative to max(1, |t|).
  (define (solver-set-events! s nev g! #!key (directions #f) (kinds #f)
                              (root-finder illinois))
    (solver-set-events-proc! s nev g!
                             (make-event-locator nev directions: directions kinds: kinds
                                                 root-finder: root-finder)))

  (define (solver-advance! s tout yout #!optional (mode 'normal))
    (solver-advance-mode! s tout yout mode))

  (define (prev-float x) (nextafter x -inf.0))
  (define (next-float x) (nextafter x +inf.0))

  ;;;; ------------------------------------------------------------
  ;;;; Solver state
  ;;;; ------------------------------------------------------------

  ;; Where the integration stands:
  ;;   t             the current time: the end of the last step, or a time
  ;;                 just past the jump time the last step ended below
  ;;   tprev tend    the bounds of the last accepted step
  ;;   h             the step size to try next
  ;;   initialized?  whether solver-init! has been called
  ;;   have-step?    whether a step has been taken since the last start
  ;;   pending       the kind of boundary the last step landed on ('jump,
  ;;                 'step, 'stop, 'tout) while a jump is still to be
  ;;                 crossed, or #f
  (define-record-type step-state
    (make-step-state t tprev tend h initialized? have-step? pending)
    step-state?
    (t step-state-t step-state-t-set!)
    (tprev step-state-tprev step-state-tprev-set!)
    (tend step-state-tend step-state-tend-set!)
    (h step-state-h step-state-h-set!)
    (initialized? step-state-initialized? step-state-initialized-set!)
    (have-step? step-state-have-step? step-state-have-step-set!)
    (pending step-state-pending step-state-pending-set!))

  ;; Records an accepted step from the current time to tnew.
  (define (step-state-accept! ss tnew)
    (step-state-tprev-set! ss (step-state-t ss))
    (step-state-t-set! ss tnew)
    (step-state-tend-set! ss tnew)
    (step-state-have-step-set! ss #t))

  ;; Starts again at time t0, with no step taken and nothing pending.
  (define (step-state-restart! ss t0)
    (step-state-t-set! ss t0)
    (step-state-have-step-set! ss #f)
    (step-state-pending-set! ss #f))

  ;; The times the solver must respect: pending jump times and step times
  ;; (sorted lists, all after the current time) and the stop time.
  (define-record-type schedule
    (make-schedule jumps steps tstop)
    schedule?
    (jumps schedule-jumps schedule-jumps-set!)
    (steps schedule-steps schedule-steps-set!)
    (tstop schedule-tstop schedule-tstop-set!))

  (define (drop-before ts t0) (drop-while (lambda (x) (fp<= x t0)) ts))

  ;; Forgets the jump and step times at or before t0.
  (define (schedule-drop-before! sc t0)
    (schedule-jumps-set! sc (drop-before (schedule-jumps sc) t0))
    (schedule-steps-set! sc (drop-before (schedule-steps sc) t0)))

  ;; Adds jump times ts; with after, forgets those at or before it.
  (define (schedule-add-jumps! sc ts after)
    (let ((js (merge (schedule-jumps sc) (sort (map inexact ts) <) <)))
      (schedule-jumps-set! sc (if after (drop-before js after) js))))

  ;; Adds step times ts; with after, forgets those at or before it.
  (define (schedule-add-steps! sc ts after)
    (let ((ss (merge (schedule-steps sc) (sort (map inexact ts) <) <)))
      (schedule-steps-set! sc (if after (drop-before ss after) ss))))

  ;; The first jump or step time has been reached.
  (define (schedule-pop-jump! sc) (schedule-jumps-set! sc (cdr (schedule-jumps sc))))
  (define (schedule-pop-step! sc) (schedule-steps-set! sc (cdr (schedule-steps sc))))

  ;; The next boundary: (values time kind), kind 'jump, 'step or 'stop, or
  ;; (values #f #f) when there is none.
  (define (schedule-next sc)
    (let ((j (and (pair? (schedule-jumps sc)) (car (schedule-jumps sc))))
          (s (and (pair? (schedule-steps sc)) (car (schedule-steps sc))))
          (tstop (schedule-tstop sc)))
      (cond ((and j (or (not s) (fp<= j s)) (fp<= j tstop)) (values j 'jump))
            ((and s (fp<= s tstop)) (values s 'step))
            ((fp< tstop +inf.0) (values tstop 'stop))
            (else (values #f #f)))))

  ;; The statistics of a solver since solver-init!.
  (define-record-type solver-counts
    (make-solver-counts steps rejected rhs hmin events)
    solver-counts?
    (steps counts-steps counts-steps-set!)
    (rejected counts-rejected counts-rejected-set!)
    (rhs counts-rhs counts-rhs-set!)
    (hmin counts-hmin counts-hmin-set!)
    (events counts-events counts-events-set!))

  (define (counts-reset! c)
    (counts-steps-set! c 0) (counts-rejected-set! c 0) (counts-rhs-set! c 0)
    (counts-hmin-set! c 0) (counts-events-set! c 0))

  (define (counts-add-rhs! c k) (counts-rhs-set! c (fx+ (counts-rhs c) k)))
  (define (counts-add-step! c) (counts-steps-set! c (fx+ (counts-steps c) 1)))
  (define (counts-add-reject! c) (counts-rejected-set! c (fx+ (counts-rejected c) 1)))
  (define (counts-add-hmin! c) (counts-hmin-set! c (fx+ (counts-hmin c) 1)))
  (define (counts-add-event! c) (counts-events-set! c (fx+ (counts-events c) 1)))

  (define (counts->alist c)
    `((steps . ,(counts-steps c)) (rejected . ,(counts-rejected c)) (rhs-evaluations . ,(counts-rhs c))
      (hmin-accepts . ,(counts-hmin c)) (event-evaluations . ,(counts-events c))))

  ;; The event search:
  ;;   nev, conditions, locator  the conditions ((conditions t y gout),
  ;;                 #f for none) and the locator of solver-set-events!
  ;;   tlo, glo      the start of the part [tlo, tend] of the last step
  ;;                 not yet searched, and the condition values there
  ;;   g1, gtmp      work vectors for condition values
  ;;   fresh?        whether the search starts afresh at tlo, after an
  ;;                 event or a restart
  ;;   root-info     the per-condition result of the last event returned,
  ;;                 or #f
  (define-record-type event-state
    (make-event-state nev conditions locator tlo glo g1 gtmp fresh? root-info)
    event-state?
    (nev event-state-nev event-state-nev-set!)
    (conditions event-state-conditions event-state-conditions-set!)
    (locator event-state-locator event-state-locator-set!)
    (tlo event-state-tlo event-state-tlo-set!)
    (glo event-state-glo event-state-glo-set!)
    (g1 event-state-g1 event-state-g1-set!)
    (gtmp event-state-gtmp event-state-gtmp-set!)
    (fresh? event-state-fresh? event-state-fresh-set!)
    (root-info event-state-root-info event-state-root-info-set!))

  ;; Registers n conditions evaluated by g with locator loc.
  (define (event-state-configure! es n g loc)
    (event-state-nev-set! es n)
    (event-state-conditions-set! es g)
    (event-state-locator-set! es loc)
    (event-state-glo-set! es (make-f64vector n 0.0))
    (event-state-g1-set! es (make-f64vector n 0.0))
    (event-state-gtmp-set! es (make-f64vector n 0.0)))

  ;; The relative and absolute tolerances of the error test.
  (define-record-type tolerances
    (make-tolerances rtol atol)
    tolerances?
    (rtol tolerances-rtol tolerances-rtol-set!)
    (atol tolerances-atol tolerances-atol-set!))

  (define (f64-copy-into! dst src)
    (do ((i 0 (fx+ i 1))) ((fx= i (f64vector-length src)))
      (f64vector-set! dst i (f64vector-ref src i))))

  ;;;; ------------------------------------------------------------
  ;;;; The solver
  ;;;; ------------------------------------------------------------

  ;; Build a solver for problem p (ode-problem) with method m (ode-method).
  ;;   rtol atol  relative and absolute tolerances
  ;;   vspace     vector space for y; an f64vector space of size n by default
  ;;   h0         first step size; estimated from f when #f
  ;;   hmax hmin  step size bounds (see Minimum step above)
  ;;   fixed-step a step size to use without error control, or #f
  ;;   norm       'wrms or 'max error norm
  ;;   controller 'pi, 'i, the name of a digital filter (filter-names in
  ;;              ode-control, for example 'h211b), or a controller object
  ;;   max-steps  bound on steps per call to solver-advance!
  (define (make-ode-solver m p #!key (rtol 1e-6) (atol 1e-9)
                           (vspace #f) (h0 #f) (hmax +inf.0) (hmin 0.0) (fixed-step #f)
                           (norm 'wrms) (controller 'pi) (max-steps 1000000))
    (let* ((tab (method-tableau m))
           (n (problem-dimension p))
           (vs (or vspace (make-f64-vspace n)))
           ;; the stepper first: for a CRUNCH problem it links the
           ;; problem, which gives the compiled right-hand side
           (st (method-stepper m p vspace: vs))
           (rhs! (problem-rhs! p))
           (q (let ((pe (stepper-embedded-order st)))
                (if pe (min pe (stepper-order st)) (stepper-order st))))
           (ctl (cond ((controller? controller) controller)
                      ((memq controller '(pi i)) (make-pi-controller q kind: controller))
                      (else (make-filter-controller q filter: controller))))
           (adaptive (and (not fixed-step) (stepper-embedded-order st) #t))
           ;; Without a continuous extension the dense output is only the
           ;; cubic Hermite fallback; land on output times exactly rather
           ;; than lose the method's accuracy there.
           (exact-tout (not (tableau-dense tab)))
           ;; work vectors: y and yprev are the state at the ends of the
           ;; last step [tprev, tend]
           (y (vspace-new vs)) (yprev (vspace-new vs)) (ynew (vspace-new vs))
           (err (vspace-new vs)) (w (vspace-new vs))
           (tmp1 (vspace-new vs)) (tmp2 (vspace-new vs)) (ytmp (vspace-new vs))
           (ss (make-step-state 0.0 0.0 0.0 0.0 #f #f #f))
           (sc (make-schedule '() '() +inf.0))
           (counts (make-solver-counts 0 0 0 0 0))
           (ev (make-event-state 0 #f #f 0.0 #f #f #f #f #f))
           (tol (make-tolerances rtol atol)))

      (unless (or fixed-step (stepper-embedded-order st))
        (error 'make-ode-solver
               "the method has no error estimate; give fixed-step: h" (tableau-name tab)))

      (define (start-step-size)
        (cond (fixed-step fixed-step)
              (h0 h0)
              (else
               (let ((t (step-state-t ss)))
                 (rhs! t y tmp1)
                 (counts-add-rhs! counts 1)
                 (let-values (((h1 n1) (initial-step-size vs rhs! t y tmp1 (stepper-order st)
                                                          (tolerances-rtol tol) (tolerances-atol tol)
                                                          tmp2 err w hmax: hmax)))
                   (counts-add-rhs! counts n1)
                   h1)))))

      ;; Take one accepted step (retrying after rejections).  tlimit, if
      ;; not #f, is an extra time to land on exactly (an output time).
      ;; Returns the kind of boundary landed on ('jump, 'step, 'stop,
      ;; 'tout) or #f.
      (define (one-step! tlimit)
        (let retry ((tries 0))
          (let ((t (step-state-t ss)) (h (step-state-h ss)))
            (when (fx> tries 100)
              (error 'solver-advance! "too many rejected steps" t h))
            (let-values (((b kind)
                          (let-values (((b kind) (schedule-next sc)))
                            (if (and tlimit (fp> tlimit t) (or (not b) (fp< tlimit b)))
                                (values tlimit 'tout)
                                (values b kind)))))
              (let* ((htry (fpmin h hmax))
                     ;; target end point: a jump is approached from below
                     (bend (and b (if (eq? kind 'jump) (prev-float b) b)))
                     (clipped (and bend (fp>= (fp+ t (fp* htry (fp+ 1.0 1e-6))) bend)))
                     (htry (if clipped (fp- bend t) htry)))
                (when (fp<= htry 0.0)
                  (error 'solver-advance! "step size underflow" t h))
                (counts-add-rhs! counts (stepper-step! st t y htry ynew (and adaptive err)))
                (let ((enorm (if adaptive
                                 (error-norm vs norm err y ynew w (tolerances-rtol tol) (tolerances-atol tol))
                                 0.0)))
                  (cond
                   ((and adaptive (fp> enorm 1.0) (fp> htry hmin))
                    (counts-add-reject! counts)
                    (step-state-h-set! ss (fpmax hmin (controller-propose ctl htry enorm #f)))
                    (retry (fx+ tries 1)))
                   (else
                    (when (and adaptive (fp> enorm 1.0)) (counts-add-hmin! counts))
                    (stepper-accept! st)
                    (vspace-copy! vs yprev y)
                    (vspace-copy! vs y ynew)
                    (step-state-accept! ss (if clipped bend (fp+ t htry)))
                    (counts-add-step! counts)
                    (unless fixed-step
                      (let ((hn (if adaptive (controller-propose ctl htry enorm #t) htry)))
                        (step-state-h-set! ss (if clipped (fpmax hn h) hn))))
                    (cond ((not clipped) #f)
                          ((eq? kind 'jump)
                           (schedule-pop-jump! sc)
                           (stepper-invalidate! st)
                           (controller-reset! ctl)
                           'jump)
                          ((eq? kind 'step) (schedule-pop-step! sc) 'step)
                          (else kind))))))))))

      ;; Move t across a jump that the last step ended just below, and
      ;; clear the pending boundary.
      (define (cross-pending!)
        (when (eq? (step-state-pending ss) 'jump)
          (let ((t (next-float (next-float (step-state-t ss)))))
            (step-state-t-set! ss t)
            (schedule-drop-before! sc (prev-float t))
            (reset-events!)))
        (step-state-pending-set! ss #f))

      (define (eval-g! tq yq out)
        (counts-add-event! counts)
        ((event-state-conditions ev) tq yq out)
        out)

      ;; Start the event search at the current (t, y).
      (define (reset-events!)
        (when (event-state-conditions ev)
          (let ((t (step-state-t ss)))
            (event-state-tlo-set! ev t)
            (event-state-fresh-set! ev #t)
            (eval-g! t y (event-state-glo ev)))))

      ;; Condition values at tq within the last step (into gtmp).
      (define (g-at tq)
        (let ((tprev (step-state-tprev ss)) (tend (step-state-tend ss)) (gtmp (event-state-gtmp ev)))
          (if (fp>= tq tend)
              (eval-g! tend y gtmp)
              (begin
                (counts-add-rhs! counts (stepper-dense! st (fp/ (fp- tq tprev) (fp- tend tprev))
                                                        tprev (fp- tend tprev) yprev y ytmp))
                (eval-g! tq ytmp gtmp)))))

      ;; Searches [tlo, tend] for events.  An event at tr <= tmax is
      ;; consumed: the search resumes from tr, root-info is set and tr
      ;; returned.  Otherwise returns #f; an event beyond tmax is left to
      ;; be found again by a later call.
      (define (root-check! tmax)
        (let ((tlo (event-state-tlo ev)) (tend (step-state-tend ss)) (nev (event-state-nev ev))
              (glo (event-state-glo ev)) (g1 (event-state-g1 ev)) (gtmp (event-state-gtmp ev)))
          (and (event-state-conditions ev) (step-state-have-step? ss) (fp< tlo tend)
               ;; look-ahead and root tolerance follow the size of t near
               ;; the event, not the step length or step end
               (let* ((scale (fpmax 1.0 (fpabs tlo)))
                      (delta (fp* 100.0 (fp* flonum-epsilon scale)))
                      (a (make-vector nev tlo))
                      (gl (make-f64vector nev 0.0)))
                 (eval-g! tend y g1)
                 ;; Left values.  At the start of a search from an event or
                 ;; a restart every value, and otherwise a zero value, is
                 ;; replaced by the value just after tlo.
                 (f64-copy-into! gl glo)
                 (when (or (event-state-fresh? ev)
                           (let loop ((i 0)) (and (fx< i nev) (or (fp= (f64vector-ref gl i) 0.0) (loop (fx+ i 1))))))
                   (let ((tq (fpmin (fp+ tlo delta) tend)))
                     (g-at tq)
                     (do ((i 0 (fx+ i 1))) ((fx= i nev))
                       (when (or (event-state-fresh? ev) (fp= (f64vector-ref gl i) 0.0))
                         (f64vector-set! gl i (f64vector-ref gtmp i))
                         (vector-set! a i tq)))))
                 (event-state-fresh-set! ev #f)
                 (let ((cands (filter (lambda (c) (fp< (vector-ref a (car c)) tend))
                                      (locator-scan (event-state-locator ev) gl g1))))
                   (if (null? cands)
                       (begin
                         (event-state-tlo-set! ev tend)
                         (f64-copy-into! glo g1)
                         #f)
                       (let-values (((tr roots)
                                     (locator-refine (event-state-locator ev) cands a tend g-at (fp* 1e-13 scale))))
                         (and (fp<= tr tmax)
                              (begin
                                (event-state-tlo-set! ev tr)
                                (g-at tr)
                                (f64-copy-into! glo gtmp)
                                (event-state-fresh-set! ev #t)
                                (let ((info (make-vector nev 0)))
                                  (for-each (lambda (c)
                                              (vector-set! info (car c) (cdr c))
                                              (f64vector-set! glo (car c) 0.0))
                                            roots)
                                  (event-state-root-info-set! ev info))
                                tr)))))))))

      ;; y at an event time tr within the last step, into out.
      (define (output-at! tr out)
        (let ((tprev (step-state-tprev ss)) (tend (step-state-tend ss)))
          (if (fp>= tr tend)
              (vspace-copy! vs out y)
              (counts-add-rhs! counts (stepper-dense! st (fp/ (fp- tr tprev) (fp- tend tprev))
                                                      tprev (fp- tend tprev) yprev y out)))))

      ;; Starts at (t0, y0): the stepper and controller forget their
      ;; history and the event search restarts.
      (define (restart! t0 y0)
        (step-state-restart! ss (inexact t0))
        (vspace-copy! vs y y0)
        (stepper-invalidate! st)
        (controller-reset! ctl)
        (schedule-drop-before! sc (step-state-t ss))
        (event-state-root-info-set! ev #f))

      (object
       ((ode-solver? self) #t)
       ((solver-stepper self) st)
       ((solver-t self) (step-state-t ss))
       ((solver-y self) y)
       ((solver-h self) (step-state-h ss))
       ((solver-last-step-bounds self) (values (step-state-tprev ss) (step-state-tend ss)))
       ((solver-root-info self) (event-state-root-info ev))
       ((solver-set-events-proc! self n gproc l)
        (event-state-configure! ev n gproc l)
        (when (step-state-initialized? ss) (reset-events!)))

       ((solver-init! self t0 y0)
        (restart! t0 y0)
        (counts-reset! counts)
        (step-state-h-set! ss (start-step-size))
        (reset-events!)
        (step-state-initialized-set! ss #t))

       ((solver-reinit! self t1 y1)
        (restart! t1 y1)
        (reset-events!))

       ((solver-set-stop-time! self ts) (schedule-tstop-set! sc (inexact ts)))
       ((solver-set-tolerances! self r a) (tolerances-rtol-set! tol r) (tolerances-atol-set! tol a))
       ((solver-add-jump-times! self ts)
        (schedule-add-jumps! sc ts (and (step-state-initialized? ss) (step-state-t ss))))
       ((solver-add-step-times! self ts)
        (schedule-add-steps! sc ts (and (step-state-initialized? ss) (step-state-t ss))))

       ((solver-statistics self) (counts->alist counts))

       ((solver-interpolate! self tq out)
        (unless (step-state-have-step? ss) (error 'solver-interpolate! "no step taken yet"))
        (let* ((tprev (step-state-tprev ss)) (tend (step-state-tend ss))
               (hh (fp- tend tprev))
               (slack (fp* 100.0 (fp* flonum-epsilon (fp+ (fpabs tend) hh)))))
          (cond ((or (fp< tq (fp- tprev slack)) (fp> tq (fp+ tend slack)))
                 (error 'solver-interpolate! "time outside the last step" tq tprev tend))
                ((fp<= tq tprev) (vspace-copy! vs out yprev))
                ((fp>= tq tend) (vspace-copy! vs out y))
                (else
                 (counts-add-rhs! counts (stepper-dense! st (fp/ (fp- tq tprev) hh)
                                                         tprev hh yprev y out))))
          out))

       ((solver-advance-mode! self tout yout mode)
        (unless (step-state-initialized? ss) (error 'solver-advance! "solver not initialized"))
        (event-state-root-info-set! ev #f)
        (let ((tout (inexact tout)))
          (case mode
            ((one-step)
             (cond ((root-check! +inf.0) => (lambda (tr) (output-at! tr yout) tr))
                   (else
                    (cross-pending!)
                    ;; at the stop time there is nothing left to step over
                    (when (fp< (step-state-t ss) (schedule-tstop sc))
                      (step-state-pending-set! ss (one-step! #f)))
                    (cond ((root-check! +inf.0) => (lambda (tr) (output-at! tr yout) tr))
                          (else (cross-pending!)
                                (vspace-copy! vs yout y)
                                (step-state-t ss))))))
            ((normal)
             (when (fp> tout (schedule-tstop sc))
               (error 'solver-advance! "tout is beyond the stop time" tout (schedule-tstop sc)))
             (let loop ((k 0))
               (let ((t (step-state-t ss)))
                 (cond
                  ((root-check! tout) => (lambda (tr) (output-at! tr yout) tr))
                  ;; The step ended just below a jump; once crossed, the
                  ;; dense output of this step is lost, so read tout first
                  ;; if it lies within the step or in the gap at the jump.
                  ((and (eq? (step-state-pending ss) 'jump) (fp<= tout (next-float (next-float t))))
                   (if (fp< tout t)
                       (solver-interpolate! self tout yout)
                       (vspace-copy! vs yout y))
                   (cross-pending!)
                   tout)
                  ((fp>= t tout)
                   (if (fp= t tout) (vspace-copy! vs yout y) (solver-interpolate! self tout yout))
                   tout)
                  ((fx>= k max-steps) (error 'solver-advance! "max-steps reached" t))
                  (else
                   (cross-pending!)
                   ;; never cross tout by more than the dense output can reach
                   (step-state-pending-set! ss (one-step! (and exact-tout tout)))
                   (loop (fx+ k 1)))))))
            (else (error 'solver-advance! "unknown mode" mode))))))))

) ; end module ode-solver
