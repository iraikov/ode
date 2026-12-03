;;;; step-scheduler.scm
;;;;
;;;; A small intermediate representation (IR) for the scheduling logic
;;;; of a hybrid dynamical system: an ODE integrator that also watches a
;;;; set of scalar threshold conditions and reacts to a threshold
;;;; crossing ("event") with a discrete jump in the state, optionally
;;;; switching between discrete operating modes ("regimes") as part of
;;;; that reaction.  A step scheduler decides which phase of the
;;;; integration cycle runs next, which named primitive fires, and which
;;;; state field receives the result.  The primitives themselves (the
;;;; adaptive step, the controller, event classification, root finding)
;;;; are opaque here and supplied by whoever executes or prints the
;;;; scheduler.
;;;;
;;;; State fields (see make-flat-step-scheduler and
;;;; make-phase-cycle-scheduler for the exact list per topology):
;;;;
;;;;   x, cx      the current time, plus a compensation term (Kahan
;;;;              summation) that keeps it accurate over many steps.
;;;;   y          the continuous state vector.
;;;;   e          the current value of each threshold condition
;;;;              (positive above threshold, negative below); needed at
;;;;              the start of the next trial step to tell whether its
;;;;              sign changes by the step's end.
;;;;   d, r       (regime schedulers only) discrete auxiliary state and
;;;;              the active regime's flags.
;;;;   ext, extev exogenous inputs, supplied from outside the integrator.
;;;;   cst        the step-size controller's state: the step size to try
;;;;              next and the error estimates it is chosen from.
;;;;   ynext, yrsp, enext
;;;;              buffers that their counterpart (y or e) last held and
;;;;              no longer needs, recycled as the write target of the
;;;;              next adapt-step!, apply-response or eval-condition, so
;;;;              those primitives never allocate.
;;;;   root       (phase-cycle schedulers only) the current phase of the
;;;;              four-phase cycle below and that phase's payload.
;;;;
;;;; Two topologies:
;;;;
;;;;  - flat-step: the model has no threshold conditions.  Every call
;;;;    takes one adaptive integration step and returns.
;;;;
;;;;  - phase-cycle: the model has at least one threshold condition.
;;;;    Advancing safely past a crossing takes more than one call, so
;;;;    the scheduler cycles through four phases:
;;;;
;;;;      before -> step -> found -> after -> (before or step)
;;;;
;;;;    `before` refreshes the threshold values at the current state and
;;;;    queues one full-size trial step.  `step` attempts that trial step
;;;;    and classifies what happened to each threshold over it with the
;;;;    primitive detect-events: no crossing; a crossing already at the
;;;;    step's start ('near); a crossing exactly at its end ('far); or a
;;;;    crossing strictly inside it ('mid, located by root finding on the
;;;;    step's interpolated trajectory).  A crossing sends the scheduler
;;;;    to `found`, which applies the model's response (a jump in y, and
;;;;    for a regime scheduler possibly in d and r), then to `after`,
;;;;    which takes one tiny probe step just past the crossing, so that a
;;;;    response landing exactly on a threshold does not retrigger it at
;;;;    once and a second crossing at the same point is still caught.  No
;;;;    crossing sends `step` back to `before`, or, if an earlier crossing
;;;;    cut the step short, back to `step` to finish the remainder.
;;;;
;;;;    The remainder of a trial step cut short by a 'mid crossing is
;;;;    carried in the RootStep/RootAfter payload as a stack of step
;;;;    sizes still owed, most urgent first.  hs-pop, hs-push, hs-empty?
;;;;    and subtract-h are the primitives that manage it.
;;;;
;;;; Semantic contract: a value inside an S:Trans's fields or root is
;;;; evaluated against the environment at phase-body entry, extended by
;;;; the S:Let, S:Act and S:MatchRoot bindings on the path to that
;;;; S:Trans.  A phase can therefore read both a field's old and new
;;;; value (for example, hand the old e to the enext slot while writing
;;;; the new value to e) with two plain field entries.
;;;;
;;;; Primitive glossary.  S:Act primitives (several outputs, or an
;;;; effect):
;;;;
;;;;   csum(x, cx, h) -> (x', cx')
;;;;     Advances time by h with compensated (Kahan) summation.
;;;;
;;;;   adapt-step!(..., h, x, y, ynext, cst) -> (y', h-used, cst', w)
;;;;     Takes one adaptive step of size at most h from (x, y), retrying
;;;;     with a smaller step until the local error estimate is
;;;;     acceptable.  Returns the new state, the step size actually used,
;;;;     the updated controller state, and the stage data w that
;;;;     interp-at reads.
;;;;
;;;;   interp-at(h, w, x, y, theta) -> y-at-theta
;;;;     The continuous state at fraction theta of the step whose stage
;;;;     data is w.
;;;;
;;;;   eval-condition(x, y, e, ..., enext) -> e'
;;;;     The model's threshold functions, evaluated at (x, y).
;;;;
;;;;   detect-events(h, w, x, cx, y, e, x', cx', y', e', ..., exclude)
;;;;     -> (tag i e_x e_cx e_theta e_y), tag one of near far mid none
;;;;     Compares each threshold's value at the step's start (e) and end
;;;;     (e').  A sign change from negative to positive is a crossing,
;;;;     classified as above; for 'mid, e_theta is the located fraction
;;;;     of the step and e_x, e_cx, e_y the located time and state.  When
;;;;     several thresholds cross in one step the earliest wins.
;;;;     exclude, when given, ignores one threshold index (the one whose
;;;;     response has just fired).
;;;;
;;;;   apply-response(i, x, y, e, ..., yrsp) -> y'  (regime: y', d', r')
;;;;     The model's response to threshold i.
;;;;
;;;;   controller-update-event(cst, e, e') -> cst'
;;;;     Shortens the controller's next step after an event, from how
;;;;     much the threshold values changed between two evaluations, so a
;;;;     second, nearly simultaneous crossing is not stepped over.
;;;;
;;;;   hs-pop(hs) -> (h, hs')
;;;;     Pops the next step size off the step-size stack.
;;;;
;;;;   copy(v) -> v'
;;;;     Copies a state buffer, so that one field is not aliased with a
;;;;     value read for another.
;;;;
;;;; Single-output primitives (plain SV:Op values):
;;;;
;;;;   controller-h(cst)       the step size to try next.
;;;;   controller-r(cst)       the most recent step's error estimate.
;;;;   controller-cst(cst)     the previous step's error estimate.
;;;;   controller-tevent(cst)  the shortest time-to-next-event estimate.
;;;;   hs-push(h, hs)          pushes a step size onto the stack.
;;;;   hs-singleton(h)         a one-entry stack.
;;;;   hs-empty?(hs)           true if no more steps are owed.
;;;;   subtract-h(taken, hs)   removes an amount already taken from the
;;;;                           front of the stack.
;;;;   resthr(e, i)            sets threshold i's value to exactly zero
;;;;                           (it is already near zero at a located
;;;;                           crossing; this clears rounding residue
;;;;                           that could register as a new sign).
;;;;   signal.mul, signal.gt   arithmetic and the tolerant comparison
;;;;                           of the target runtime.
;;;;   some(i)                 an optional value that is present.
;;;;
;;;; Constants: (SV:C 'none) is an absent optional value, (SV:C 'nil) an
;;;; empty step-size stack; (SV:Var 'float-eps) is the runtime's
;;;; floating-point tolerance.

(module ode-step-scheduler

  (step-scheduler step-scheduler? S:Scheduler
   step-schedule-phase step-schedule-phase? S:Phase
   step-schedule-stmt step-schedule-stmt? S:Let S:Act S:MatchRoot S:If S:Case S:Trans
   step-schedule-root step-schedule-root? S:RootBefore S:RootFound S:RootAfter S:RootStep
   step-schedule-value step-schedule-value? SV:C SV:Var SV:Op
   step-schedule-binding step-schedule-binding? SB:Val
   step-scheduler-topology step-scheduler-has-regime? step-scheduler-fields step-scheduler-phases
   step-scheduler-init-phase step-scheduler-phase step-scheduler-phase-name step-scheduler-phase-body
   make-flat-step-scheduler make-phase-cycle-scheduler)

  (import (scheme base) (chicken base) (chicken format) srfi-1 datatype)

  ;;;; ------------------------------------------------------------
  ;;;; Leaf values and bindings
  ;;;; ------------------------------------------------------------

  ;; A leaf value: a constant (symbol, number or boolean), a variable
  ;; reference, or a named operation applied to values.
  (define-datatype step-schedule-value step-schedule-value?
    (SV:C   (v (lambda (x) (or (symbol? x) (number? x) (boolean? x)))))
    (SV:Var (name symbol?))
    (SV:Op  (name symbol?) (args (lambda (x) (every step-schedule-value? x)))))

  (set-record-printer! step-schedule-value
    (lambda (x out)
      (fprintf out "~A"
               (cases step-schedule-value x
                 (SV:C (v) (sprintf "(SV:C ~A)" v))
                 (SV:Var (n) (sprintf "(SV:Var ~A)" n))
                 (SV:Op (n args) (sprintf "(SV:Op ~A ~A)" n args))))))

  ;; A named value, bound by S:Let.
  (define-datatype step-schedule-binding step-schedule-binding?
    (SB:Val (name symbol?) (v step-schedule-value?)))

  (set-record-printer! step-schedule-binding
    (lambda (x out)
      (fprintf out "~A"
               (cases step-schedule-binding x
                 (SB:Val (n v) (sprintf "(SB:Val ~A ~A)" n v))))))

  ;;;; ------------------------------------------------------------
  ;;;; Phase roots, statements, phases, schedulers
  ;;;; ------------------------------------------------------------

  ;; The phase a phase-cycle scheduler is in, with its payload.
  ;;
  ;;   RootBefore        about to queue a fresh trial step (`before`).
  ;;   RootStep hs       attempting the step at the head of stack hs.
  ;;   RootFound i hs    applying the response to threshold i, with hs
  ;;                     still owed afterwards.
  ;;   RootAfter i hs    response to i just applied; probing past it.
  ;;
  ;; hs is always a value referring to the stack, used only through the
  ;; stack primitives.
  (define-datatype step-schedule-root step-schedule-root?
    (S:RootBefore)
    (S:RootFound (i step-schedule-value?) (hs step-schedule-value?))
    (S:RootAfter (i step-schedule-value?) (hs step-schedule-value?))
    (S:RootStep  (hs step-schedule-value?)))

  (set-record-printer! step-schedule-root
    (lambda (x out)
      (fprintf out "~A"
               (cases step-schedule-root x
                 (S:RootBefore () "(S:RootBefore)")
                 (S:RootFound (i hs) (sprintf "(S:RootFound ~A ~A)" i hs))
                 (S:RootAfter (i hs) (sprintf "(S:RootAfter ~A ~A)" i hs))
                 (S:RootStep (hs) (sprintf "(S:RootStep ~A)" hs))))))

  (define (symbol-list? x) (and (list? x) (every symbol? x)))

  ;; One phase body, a small statement tree.
  (define-datatype step-schedule-stmt step-schedule-stmt?
    ;; Pure bookkeeping bindings, then the rest of the body.
    (S:Let (bnds (lambda (x) (every step-schedule-binding? x))) (rest step-schedule-stmt?))
    ;; A primitive call binding its outputs: outs := prim(args), then rest.
    (S:Act (outs symbol-list?) (prim symbol?)
           (args (lambda (x) (every step-schedule-value? x))) (rest step-schedule-stmt?))
    ;; Matches the incoming root against a phase tag and binds its payload.
    (S:MatchRoot (tag (lambda (x) (memq x '(before step found after))))
                 (outs symbol-list?) (rest step-schedule-stmt?))
    ;; A boolean guard over bound values.
    (S:If (test step-schedule-value?) (ift step-schedule-stmt?) (iff step-schedule-stmt?))
    ;; Dispatches on a classification tag bound by a preceding S:Act;
    ;; each arm is (tag . body).
    (S:Case (subject symbol?)
            (arms (lambda (x)
                    (every (lambda (a) (and (pair? a) (symbol? (car a)) (step-schedule-stmt? (cdr a))))
                           x))))
    ;; Terminal: the next phase, the complete next state as field/value
    ;; pairs, and the new root (#f for flat-step).
    (S:Trans (phase symbol?)
             (fields (lambda (x)
                       (every (lambda (f) (and (pair? f) (symbol? (car f)) (step-schedule-value? (cdr f))))
                              x)))
             (root (lambda (x) (or (not x) (step-schedule-root? x))))))

  (set-record-printer! step-schedule-stmt
    (lambda (x out)
      (fprintf out "~A"
               (cases step-schedule-stmt x
                 (S:Let (bnds rest) (sprintf "(S:Let ~A ~A)" bnds rest))
                 (S:Act (outs prim args rest) (sprintf "(S:Act ~A <- ~A~A ~A)" outs prim args rest))
                 (S:MatchRoot (tag outs rest) (sprintf "(S:MatchRoot ~A ~A ~A)" tag outs rest))
                 (S:If (test ift iff) (sprintf "(S:If ~A ~A ~A)" test ift iff))
                 (S:Case (subject arms) (sprintf "(S:Case ~A ~A)" subject arms))
                 (S:Trans (phase fields root) (sprintf "(S:Trans ~A ~A ~A)" phase fields root))))))

  ;; One named phase; its body is a single statement tree.
  (define-datatype step-schedule-phase step-schedule-phase?
    (S:Phase (name (lambda (x) (memq x '(run before step found after)))) (body step-schedule-stmt?)))

  (set-record-printer! step-schedule-phase
    (lambda (x out)
      (fprintf out "~A"
               (cases step-schedule-phase x
                 (S:Phase (name body) (sprintf "(S:Phase ~A ~A)" name body))))))

  ;; A scheduler: topology, the has-regime? flag (always #f for
  ;; flat-step), the ordered state-field list, the phases, and the
  ;; start phase.
  (define-datatype step-scheduler step-scheduler?
    (S:Scheduler (topology (lambda (x) (memq x '(flat-step phase-cycle))))
                 (has-regime? boolean?)
                 (fields symbol-list?)
                 (phases (lambda (x) (every step-schedule-phase? x)))
                 (init-phase symbol?)))

  (set-record-printer! step-scheduler
    (lambda (x out)
      (fprintf out "~A"
               (cases step-scheduler x
                 (S:Scheduler (topology has-regime? fields phases init-phase)
                   (sprintf "(S:Scheduler ~A has-regime?: ~A fields: ~A phases: ~A init: ~A)"
                            topology has-regime? fields phases init-phase))))))

  (define (step-scheduler-topology s) (cases step-scheduler s (S:Scheduler (t h f p i) t)))
  (define (step-scheduler-has-regime? s) (cases step-scheduler s (S:Scheduler (t h f p i) h)))
  (define (step-scheduler-fields s) (cases step-scheduler s (S:Scheduler (t h f p i) f)))
  (define (step-scheduler-phases s) (cases step-scheduler s (S:Scheduler (t h f p i) p)))
  (define (step-scheduler-init-phase s) (cases step-scheduler s (S:Scheduler (t h f p i) i)))
  (define (step-scheduler-phase-name ph) (cases step-schedule-phase ph (S:Phase (n b) n)))
  (define (step-scheduler-phase-body ph) (cases step-schedule-phase ph (S:Phase (n b) b)))

  ;; The phase of scheduler s named name.
  (define (step-scheduler-phase s name)
    (or (find (lambda (ph) (eq? (step-scheduler-phase-name ph) name)) (step-scheduler-phases s))
        (error 'step-scheduler-phase "no such phase" name)))

  ;;;; ------------------------------------------------------------
  ;;;; The two scheduler instances
  ;;;; ------------------------------------------------------------

  (define (rv s) (SV:Var s))

  ;; Builds the flat-step scheduler: no threshold conditions to watch, so
  ;; each call just takes one adaptive step and returns the advanced
  ;; state. Returns a `step-scheduler`.
  (define (make-flat-step-scheduler)
    (let ((run-phase
           (S:Phase 'run
             (S:Let (list (SB:Val 'h (SV:Op 'controller-h (list (rv 'cst)))))
               (S:Act (list 'y2 'hu 'cst2 'w) 'adapt-step!
                      (list (rv 'ext) (rv 'extev) (rv 'h) (rv 'x) (rv 'y) (rv 'ynext) (rv 'cst))
                 (S:Act (list 'x2 'cx2) 'csum (list (rv 'x) (rv 'cx) (rv 'hu))
                   (S:Trans 'run
                            (list (cons 'x (rv 'x2)) (cons 'cx (rv 'cx2)) (cons 'y (rv 'y2))
                                  (cons 'ext (rv 'ext)) (cons 'extev (rv 'extev))
                                  (cons 'ynext (rv 'y))
                                  (cons 'cst (rv 'cst2)))
                            #f)))))))
      (S:Scheduler 'flat-step #f '(x cx y ext extev ynext cst) (list run-phase) 'run)))


  ;; Builds a phase-cycle scheduler: has-regime?=#t builds the
  ;; regime-carrying variant (two extra state fields, `d` and `r`, and a
  ;; three-output apply-response that can also switch the active
  ;; regime); has-regime?=#f builds the plain event variant. Both run the
  ;; same four-phase cycle described in the file header comment. Returns
  ;; a `step-scheduler`.
  ;;
  ;; The two variants differ in the following places, beyond carrying
  ;; d/r:
  ;;
  ;;  1. RootStep 'near arm: `ynext` is left unchanged in the regime
  ;;     variant, but reset to the pre-step `y` in the event variant.
  ;;  2. RootStep 'far arm: `cst` carries forward the freshly adapted
  ;;     controller state in the regime variant, but the pre-step one in
  ;;     the event variant.
  ;;  3. RootStep 'mid arm: the regime variant only recomputes the
  ;;     located crossing's state if it falls strictly before the trial
  ;;     step's endpoint (`x' > e_x`); the event variant always
  ;;     recomputes it.
  ;;  4. RootFound arm: identical apart from apply-response's output
  ;;     count.
  ;;  5. RootAfter 'near arm: the mirror of #1.
  ;;  6. RootAfter 'far arm: field values match, but when the step-size
  ;;     stack is already empty the regime variant returns to `before`
  ;;     (dropping the located index), while the event variant still
  ;;     goes to `found` for it.
  ;;  7. RootAfter 'mid arm: the same guarded-vs-unconditional split as
  ;;     #3.
  ;;
  ;; RootBefore and the two 'none arms are identical apart from d/r.

  (define (make-phase-cycle-scheduler #!key (has-regime? #f))
    (let* ((fields (append '(x cx y e)
                            (if has-regime? '(d r) '())
                            '(ext extev ynext yrsp enext cst root)))
           ;; d/r as (name . value) pairs, or '() when !has-regime?.
           (dr-fields (lambda (d-val r-val)
                        (if has-regime? (list (cons 'd d-val) (cons 'r r-val)) '())))
           ;; d/r as trailing args, or '().
           (dr-args (lambda (d-val r-val)
                      (if has-regime? (list d-val r-val) '())))
           ;; Shared S:Trans field alist, parameterized by the fields
           ;; that vary per arm.
           (fld (lambda (x cx y e d-val r-val ext extev ynext yrsp enext cst)
                  (append (list (cons 'x x) (cons 'cx cx) (cons 'y y) (cons 'e e))
                          (dr-fields d-val r-val)
                          (list (cons 'ext ext) (cons 'extev extev) (cons 'ynext ynext)
                                (cons 'yrsp yrsp) (cons 'enext enext) (cons 'cst cst)))))
           ;; Shared recompute prefix for a located 'mid crossing: hpp is
           ;; the portion of the step needed to reach it, ypp/epp its
           ;; state and (cleaned) condition value there. trans-builder
           ;; receives (xpp cxpp ypp epp hpp) and returns the completed
           ;; schedule-stmt.
           (mid-recompute
            (lambda (h-val i-val e_x-val e_cx-val e_theta-val e_y-val trans-builder)
              (S:Let (list (SB:Val 'hpp (SV:Op 'signal.mul (list e_theta-val h-val))))
                (S:Act (list 'ypp) 'copy (list e_y-val)
                  (S:Act (list 'econd) 'eval-condition
                         (append (list e_x-val (rv 'ypp) (rv 'e)) (dr-args (rv 'd) (rv 'r))
                                 (list (rv 'ext) (rv 'extev) (rv 'enext)))
                    (S:Let (list (SB:Val 'epp (SV:Op 'resthr (list (rv 'econd) i-val))))
                      (trans-builder e_x-val e_cx-val (rv 'ypp) (rv 'epp) (rv 'hpp))))))))
           ;; -- before: refresh the threshold values at the current
           ;; state and queue one full-size trial step.
           (before-phase
            (S:Phase 'before
              (S:Act (list 'e2) 'eval-condition
                     (append (list (rv 'x) (rv 'y) (rv 'e)) (dr-args (rv 'd) (rv 'r))
                             (list (rv 'ext) (rv 'extev) (rv 'enext)))
                (S:Trans 'step
                         (fld (rv 'x) (rv 'cx) (rv 'y) (rv 'e2) (rv 'd) (rv 'r)
                              (rv 'ext) (rv 'extev) (rv 'ynext) (rv 'yrsp) (rv 'e) (rv 'cst))
                         (S:RootStep (SV:Op 'hs-singleton (list (SV:Op 'controller-h (list (rv 'cst))))))))))
           ;; -- step: attempt the trial step at the head of the
           ;; step-size stack and classify what happened to each
           ;; threshold over it.
           (step-phase
            (S:Phase 'step
              (S:MatchRoot 'step (list 'hs)
                (S:Act (list 'h 'hs2) 'hs-pop (list (rv 'hs))
                  ;; The step actually taken (hu) may be shorter than
                  ;; the one requested (h); time, the interpolant and the
                  ;; owed-step stack all follow hu.
                  (S:Act (list 'y2 'hu 'cst2 'w) 'adapt-step!
                         (append (dr-args (rv 'd) (rv 'r))
                                 (list (rv 'ext) (rv 'extev) (rv 'h) (rv 'x) (rv 'y) (rv 'ynext) (rv 'cst)))
                    (S:Act (list 'x2 'cx2) 'csum (list (rv 'x) (rv 'cx) (rv 'hu))
                      (S:Act (list 'yi) 'interp-at (list (rv 'hu) (rv 'w) (rv 'x) (rv 'y) (SV:C 1.0))
                        (S:Act (list 'e2) 'eval-condition
                               (append (list (rv 'x2) (rv 'yi) (rv 'e)) (dr-args (rv 'd) (rv 'r))
                                       (list (rv 'ext) (rv 'extev) (rv 'enext)))
                          (S:Act (list 'tag 'i 'e_x 'e_cx 'e_theta 'e_y) 'detect-events
                                 (append (list (rv 'hu) (rv 'w) (rv 'x) (rv 'cx) (rv 'y) (rv 'e)
                                               (rv 'x2) (rv 'cx2) (rv 'y2) (rv 'e2) (rv 'ext) (rv 'extev))
                                         (dr-args (rv 'd) (rv 'r))
                                         (list (rv 'enext) (SV:C 'none)))
                            (S:Case 'tag
                              (list
                               ;; 'near: the crossing was already at this
                               ;; substep's start. Nothing has actually
                               ;; been consumed, so the step size goes
                               ;; back onto the stack and the located
                               ;; point is the pre-step state.
                               (cons 'near
                                     (S:Trans 'found
                                              (fld (rv 'x) (rv 'cx) (rv 'y) (rv 'e2) (rv 'd) (rv 'r)
                                                   (rv 'ext) (rv 'extev)
                                                   (if has-regime? (rv 'ynext) (rv 'y))
                                                   (rv 'yrsp) (rv 'e) (rv 'cst))
                                              (S:RootFound (rv 'i) (SV:Op 'hs-push (list (rv 'hu) (rv 'hs2))))))
                               ;; 'far: the crossing lands at this
                               ;; substep's end -- accept the full trial
                               ;; step, h fully consumed.
                               (cons 'far
                                     (S:Trans 'found
                                              (fld (rv 'x2) (rv 'cx2) (rv 'y2) (rv 'e2) (rv 'd) (rv 'r)
                                                   (rv 'ext) (rv 'extev) (rv 'y) (rv 'yrsp) (rv 'e)
                                                   (if has-regime? (rv 'cst2) (rv 'cst)))
                                              (S:RootFound (rv 'i) (rv 'hs2))))
                               ;; 'mid: the crossing is strictly inside
                               ;; this substep, already located by
                               ;; detect-events. Cut the step short at
                               ;; the located point and re-queue what is
                               ;; still owed of it.
                               (cons 'mid
                                     (let ((recompute
                                            (mid-recompute (rv 'hu) (rv 'i) (rv 'e_x) (rv 'e_cx) (rv 'e_theta) (rv 'e_y)
                                              (lambda (xv cxv yv ev hv)
                                                (S:Trans 'found
                                                         (fld xv cxv yv ev (rv 'd) (rv 'r)
                                                              (rv 'ext) (rv 'extev) (rv 'y) (rv 'yrsp) (rv 'e) (rv 'cst2))
                                                         (S:RootFound (rv 'i)
                                                                      (SV:Op 'subtract-h
                                                                            (list hv (SV:Op 'hs-push (list (rv 'hu) (rv 'hs2))))))))))
                                           (fallback
                                            (S:Trans 'found
                                                     (fld (rv 'x2) (rv 'cx2) (rv 'y2) (rv 'e2) (rv 'd) (rv 'r)
                                                          (rv 'ext) (rv 'extev) (rv 'y) (rv 'yrsp) (rv 'e) (rv 'cst2))
                                                     (S:RootFound (rv 'i) (rv 'hs2)))))
                                       (if has-regime?
                                           (S:If (SV:Op 'signal.gt (list (rv 'x2) (rv 'e_x))) recompute fallback)
                                           recompute)))
                               ;; 'none: no crossing this substep --
                               ;; accept it and either finish (if nothing
                               ;; is left owed) or continue with the rest
                               ;; of the queued work.
                               (cons 'none
                                     (S:If (SV:Op 'hs-empty? (list (rv 'hs2)))
                                           (S:Trans 'before
                                                    (fld (rv 'x2) (rv 'cx2) (rv 'y2) (rv 'e2) (rv 'd) (rv 'r)
                                                         (rv 'ext) (rv 'extev) (rv 'y) (rv 'yrsp) (rv 'e) (rv 'cst2))
                                                    (S:RootBefore))
                                           (S:Trans 'step
                                                    (fld (rv 'x2) (rv 'cx2) (rv 'y2) (rv 'e2) (rv 'd) (rv 'r)
                                                         (rv 'ext) (rv 'extev) (rv 'y) (rv 'yrsp) (rv 'e) (rv 'cst2))
                                                    (S:RootStep (rv 'hs2)))))
                               )))))))))))
           ;; -- found: apply the model's response to the located
           ;; threshold, and update the controller's event-timing
           ;; estimate from how the threshold values just changed.
           (found-phase
            (S:Phase 'found
              (S:MatchRoot 'found (list 'i 'hs)
                (S:Act (if has-regime? (list 'y2 'd2 'r2) (list 'y2)) 'apply-response
                       (append (list (rv 'i) (rv 'x) (rv 'y) (rv 'e)) (dr-args (rv 'd) (rv 'r))
                               (list (rv 'ext) (rv 'extev) (rv 'yrsp)))
                  (S:Act (list 'cst2) 'controller-update-event (list (rv 'cst) (rv 'enext) (rv 'e))
                    (S:Trans 'after
                             (fld (rv 'x) (rv 'cx) (rv 'y2) (rv 'e)
                                  (if has-regime? (rv 'd2) (rv 'd)) (if has-regime? (rv 'r2) (rv 'r))
                                  (rv 'ext) (rv 'extev) (rv 'y) (rv 'ynext) (rv 'enext) (rv 'cst2))
                             (S:RootAfter (rv 'i) (rv 'hs))))))))
           ;; -- after: take a fixed, tiny probe step (half a floating-
           ;; point epsilon) just past the located crossing, then
           ;; re-classify, excluding that crossing's own index, so a
           ;; response landing exactly on the threshold does not
           ;; immediately retrigger it and a second, coincident crossing
           ;; is still caught.
           (after-phase
            (S:Phase 'after
              (S:MatchRoot 'after (list 'ei 'hs)
                (S:Let (list (SB:Val 'hev (SV:Op 'signal.mul (list (SV:C 0.5) (rv 'float-eps)))))
                  (S:Act (list 'y2 'hu 'discard2 'w) 'adapt-step!
                         (append (dr-args (rv 'd) (rv 'r))
                                 (list (rv 'ext) (rv 'extev) (rv 'hev) (rv 'x) (rv 'y) (rv 'ynext) (rv 'cst)))
                    (S:Act (list 'x2 'cx2) 'csum (list (rv 'x) (rv 'cx) (rv 'hu))
                      ;; The probe step is fixed and already so small
                      ;; that the condition is evaluated directly at its
                      ;; endpoint, unlike `step`, which interpolates to
                      ;; stay consistent with a trial step size the
                      ;; adaptive controller may have adjusted.
                      (S:Act (list 'e2) 'eval-condition
                             (append (list (rv 'x2) (rv 'y2) (rv 'e)) (dr-args (rv 'd) (rv 'r))
                                     (list (rv 'ext) (rv 'extev) (rv 'enext)))
                        (S:Act (list 'tag 'i 'e_x 'e_cx 'e_theta 'e_y) 'detect-events
                               (append (list (rv 'hu) (rv 'w) (rv 'x) (rv 'cx) (rv 'y) (rv 'e)
                                             (rv 'x2) (rv 'cx2) (rv 'y2) (rv 'e2) (rv 'ext) (rv 'extev))
                                       (dr-args (rv 'd) (rv 'r))
                                       (list (rv 'enext) (SV:Op 'some (list (rv 'ei)))))
                          (S:Case 'tag
                            (list
                             ;; 'none: nothing else at this point --
                             ;; finish, or continue with any work still
                             ;; queued from before the crossing.
                             (cons 'none
                                   (S:If (SV:Op 'hs-empty? (list (rv 'hs)))
                                         (S:Trans 'before
                                                  (fld (rv 'x2) (rv 'cx2) (rv 'y2) (rv 'e2) (rv 'd) (rv 'r)
                                                       (rv 'ext) (rv 'extev) (rv 'y) (rv 'yrsp) (rv 'e) (rv 'cst))
                                                  (S:RootBefore))
                                         (S:Trans 'step
                                                  (fld (rv 'x2) (rv 'cx2) (rv 'y2) (rv 'e2) (rv 'd) (rv 'r)
                                                       (rv 'ext) (rv 'extev) (rv 'y) (rv 'yrsp) (rv 'e) (rv 'cst))
                                                  (S:RootStep (SV:Op 'subtract-h (list (rv 'hu) (rv 'hs)))))))
                             ;; 'near: a second threshold is coincident
                             ;; with the one just handled -- dispatch to
                             ;; it too, mirroring step's 'near arm.
                             (cons 'near
                                   (S:Trans 'found
                                            (fld (rv 'x2) (rv 'cx2) (rv 'y2) (rv 'e2) (rv 'd) (rv 'r)
                                                 (rv 'ext) (rv 'extev)
                                                 (if has-regime? (rv 'y) (rv 'ynext))
                                                 (rv 'yrsp) (rv 'e) (rv 'cst))
                                            (S:RootFound (rv 'i) (SV:Op 'subtract-h (list (rv 'hu) (rv 'hs))))))
                             ;; 'far: another threshold is crossed right
                             ;; at the end of the probe step; if nothing
                             ;; is left owed, the regime variant treats
                             ;; this as finished instead of dispatching
                             ;; to it.
                             (cons 'far
                                   (S:If (SV:Op 'hs-empty? (list (rv 'hs)))
                                         (S:Trans (if has-regime? 'before 'found)
                                                  (fld (rv 'x2) (rv 'cx2) (rv 'y2) (rv 'e2) (rv 'd) (rv 'r)
                                                       (rv 'ext) (rv 'extev) (rv 'y) (rv 'yrsp) (rv 'e) (rv 'cst))
                                                  (if has-regime? (S:RootBefore) (S:RootFound (rv 'i) (SV:C 'nil))))
                                         (S:Trans 'found
                                                  (fld (rv 'x2) (rv 'cx2) (rv 'y2) (rv 'e2) (rv 'd) (rv 'r)
                                                       (rv 'ext) (rv 'extev) (rv 'y) (rv 'yrsp) (rv 'e) (rv 'cst))
                                                  (S:RootFound (rv 'i) (SV:Op 'subtract-h (list (rv 'hu) (rv 'hs)))))))
                             ;; 'mid: same located-crossing handling as
                             ;; step's 'mid arm, relative to the probe
                             ;; step.
                             (cons 'mid
                                   (let ((recompute-tail
                                          (mid-recompute (rv 'hu) (rv 'i) (rv 'e_x) (rv 'e_cx) (rv 'e_theta) (rv 'e_y)
                                            (lambda (xv cxv yv ev hv)
                                              (S:If (SV:Op 'hs-empty? (list (rv 'hs)))
                                                    (S:Trans 'found
                                                             (fld xv cxv yv ev (rv 'd) (rv 'r)
                                                                  (rv 'ext) (rv 'extev) (rv 'y) (rv 'yrsp) (rv 'e) (rv 'cst))
                                                             (S:RootFound (rv 'i) (SV:C 'nil)))
                                                    (S:Trans 'found
                                                             (fld xv cxv yv ev (rv 'd) (rv 'r)
                                                                  (rv 'ext) (rv 'extev) (rv 'y) (rv 'yrsp) (rv 'e) (rv 'cst))
                                                             (S:RootFound (rv 'i) (SV:Op 'subtract-h (list hv (rv 'hs)))))))))
                                         (fallback
                                          (S:If (SV:Op 'hs-empty? (list (rv 'hs)))
                                                (S:Trans 'found
                                                         (fld (rv 'x2) (rv 'cx2) (rv 'y2) (rv 'e2) (rv 'd) (rv 'r)
                                                              (rv 'ext) (rv 'extev) (rv 'y) (rv 'yrsp) (rv 'e) (rv 'cst))
                                                         (S:RootFound (rv 'i) (SV:C 'nil)))
                                                (S:Trans 'found
                                                         (fld (rv 'x2) (rv 'cx2) (rv 'y2) (rv 'e2) (rv 'd) (rv 'r)
                                                              (rv 'ext) (rv 'extev) (rv 'y) (rv 'yrsp) (rv 'e) (rv 'cst))
                                                         (S:RootFound (rv 'i) (SV:Op 'subtract-h (list (rv 'hu) (rv 'hs))))))))
                                     (if has-regime?
                                         (S:If (SV:Op 'signal.gt (list (rv 'x2) (rv 'e_x))) recompute-tail fallback)
                                         recompute-tail)))
                             )))))))))))
      (S:Scheduler 'phase-cycle has-regime? fields
                 (list before-phase step-phase found-phase after-phase)
                 'before)))

) ; end module ode-step-scheduler
