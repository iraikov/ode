;;;; hybrid.scm
;;;;
;;;; Drivers for hybrid systems: an ODE whose state jumps when a
;;;; threshold condition crosses zero, optionally with discrete state and
;;;; regime flags that change at those jumps.
;;;;
;;;; A model is described by make-hybrid-model.  A model is also a
;;;; problem (ode-problem) for its continuous part: its right-hand side is
;;;; evaluated with the discrete state and regime flags last set by
;;;; hybrid-model-set-discrete!, so that a method (ode-method) binds to a
;;;; model as to any problem.  The phase-cycle driver
;;;; executes a step scheduler (ode-step-scheduler): step-scheduler->procedure
;;;; compiles a scheduler and a table of primitives into a procedure that
;;;; maps one hybrid state to the next.  make-rcl-engine supplies the
;;;; primitives: adaptive explicit Runge-Kutta steps with the rcl
;;;; kernel's error scaling, the step-size controller rcl-controller,
;;;; and crossing location by Brent's method on the dense output.
;;;;
;;;; hybrid-solve is a second driver on the general solver (ode-solver)
;;;; with its event location: it integrates to the next event, applies the
;;;; responses there and restarts the solver from the new state.
;;;;
;;;; Model procedures (d and r are #f for a model without regimes), given
;;;; to make-hybrid-model as rhs:, cond:, pos:, neg:, dsc: and regime:
;;;;
;;;;   (rhs t y d r ydot)         writes y' into ydot.
;;;;   (cond t y e d r eout)      writes the threshold values into eout and
;;;;                              returns it; e holds the previous values.
;;;;   (pos t y e d r yout)       response to a crossing: writes the new
;;;;   (neg t y e d r yout)       state into yout and returns it.  pos is
;;;;                              applied first, then neg to its result.
;;;;   (dsc t y e d)              new discrete state (a fresh f64vector).
;;;;   (regime e r)               new regime flags (a fresh vector of
;;;;                              booleans).

(module ode-hybrid

  (make-hybrid-model hybrid-model? hybrid-model-n hybrid-model-nev
   hybrid-model-rhs! hybrid-model-cond! hybrid-model-pos! hybrid-model-neg!
   hybrid-model-dsc hybrid-model-regime hybrid-model-set-discrete! hybrid-model-step-scheduler
   hybrid-root hybrid-root? RootBefore RootStep RootFound RootAfter
   hybrid-root-tag
   make-controller-state controller-state? controller-state-accepted?
   controller-state-h controller-state-cst controller-state-r controller-state-tevent
   rcl-controller rms-error-norm rcl-controller-update-event subtract-h
   step-scheduler->procedure
   make-rcl-engine engine-prims engine-stepper
   make-hybrid-state hybrid-state-ref hybrid-state-fields
   make-hybrid-integral hybrid-run hybrid-solve)

  (import (scheme base) (chicken base) (chicken flonum) (chicken fixnum)
          srfi-1 srfi-4 datatype matchable yasos
          ode-vspace ode-tableau ode-erk ode-events ode-step-scheduler ode-problem ode-method ode-solver)

  ;; Fresh copy of an f64vector, and an element-wise copy into dst.
  (define (f64-copy v) (f64-copy-into! (make-f64vector (f64vector-length v)) v))
  (define (f64-copy-into! dst src)
    (let ((n (f64vector-length src)))
      (do ((i 0 (fx+ i 1))) ((fx= i n) dst)
        (f64vector-set! dst i (f64vector-ref src i)))))

  ;;;; ------------------------------------------------------------
  ;;;; Model description
  ;;;; ------------------------------------------------------------

  (define-predicate hybrid-model?)
  (define-operation (hybrid-model-n m))
  (define-operation (hybrid-model-nev m))
  (define-operation (hybrid-model-rhs! m))
  (define-operation (hybrid-model-cond! m) #f)
  (define-operation (hybrid-model-pos! m) #f)
  (define-operation (hybrid-model-neg! m) #f)
  (define-operation (hybrid-model-dsc m) #f)
  (define-operation (hybrid-model-regime m) #f)
  ;; Sets the discrete state d and regime flags r (#f for a model without
  ;; regimes) that the model's right-hand side as a problem is evaluated
  ;; with.
  (define-operation (hybrid-model-set-discrete! m d r))

  ;; Describes a hybrid model (see the module header for the
  ;; procedures).  n is the dimension of y and nev the number of
  ;; threshold conditions.  A model without cond is purely continuous;
  ;; one with regime has regimes.
  (define (make-hybrid-model #!key n (nev 0) rhs (cond #f) (pos #f) (neg #f) (dsc #f) (regime #f))
    (let ((cond! cond) (current (make-discrete-state #f #f)))
      (unless (and n rhs) (error 'make-hybrid-model "n and rhs are required"))
      (when (and regime (not cond!))
        (error 'make-hybrid-model "a model with regimes needs cond"))
      (when (and cond! (not regime) (not pos))
        (error 'make-hybrid-model "a model with conditions needs pos"))
      (let ((f (lambda (t y ydot)
                 (rhs t y (discrete-state-d current) (discrete-state-r current) ydot))))
        (object
         ((hybrid-model? self) #t)
         ((problem? self) #t)
         ((hybrid-model-n self) n)
         ((problem-dimension self) n)
         ((hybrid-model-nev self) nev)
         ((hybrid-model-rhs! self) rhs)
         ((problem-rhs! self) f)
         ((hybrid-model-cond! self) cond!)
         ((hybrid-model-pos! self) pos)
         ((hybrid-model-neg! self) neg)
         ((hybrid-model-dsc self) dsc)
         ((hybrid-model-regime self) regime)
         ((hybrid-model-set-discrete! self d r) (discrete-state-set! current d r))))))

  ;; The step scheduler for a model's shape.
  (define (hybrid-model-step-scheduler m)
    (cond ((hybrid-model-regime m) (make-phase-cycle-scheduler has-regime?: #t))
          ((hybrid-model-cond! m) (make-phase-cycle-scheduler has-regime?: #f))
          (else (make-flat-step-scheduler))))

  ;;;; ------------------------------------------------------------
  ;;;; Runtime roots and controller state
  ;;;; ------------------------------------------------------------

  ;; The phase of a running phase-cycle scheduler; hs is a list of step
  ;; sizes still owed.
  (define-datatype hybrid-root hybrid-root?
    (RootBefore)
    (RootStep (hs list?))
    (RootFound (i fixnum?) (hs list?))
    (RootAfter (i fixnum?) (hs list?)))

  (define (hybrid-root-tag r)
    (cases hybrid-root r
      (RootBefore () 'before) (RootStep (hs) 'step)
      (RootFound (i hs) 'found) (RootAfter (i hs) 'after)))

  ;; Step-size controller state: whether the last step was accepted,
  ;; the step size to try next, the previous and latest error norms,
  ;; and the shortest time-to-event estimate.
  (define-record-type controller-state
    (make-controller-state accepted? h cst r tevent)
    controller-state?
    (accepted? controller-state-accepted?) (h controller-state-h)
    (cst controller-state-cst) (r controller-state-r) (tevent controller-state-tevent))

  ;; Root mean square of the elements of es (0 for an empty vector),
  ;; summed from the first element.
  (define (rms-error-norm es)
    (let ((n (f64vector-length es)))
      (if (fx> n 0)
          (let loop ((i 0) (ax 0.0))
            (if (fx= i n)
                (fpsqrt (fp/ ax (inexact n)))
                (let ((e (f64vector-ref es i)))
                  (loop (fx+ i 1) (fp+ (fp* e e) ax)))))
          0.0)))

  ;; Updates controller state prev from the scaled error estimate es of
  ;; the step just attempted with size h: rejects it when the norm
  ;; exceeds 1 and proposes a retry that is a fraction of h; otherwise
  ;; proposes the next step size from the previous proposal.  Proposals
  ;; are bounded by maxstep above and float-eps below.
  (define (rcl-controller es h prev maxstep)
    (let ((cerr (rms-error-norm es))
          (h-prev (controller-state-h prev))
          (tevent (controller-state-tevent prev)))
      (if (fp> cerr 1.0)
          (let* ((cst-next (fp* 0.9 (fpexpt cerr -0.25)))
                 (ratio (if (fp> h float-eps) (fpmax cst-next 0.1) (fpmin cst-next 0.1)))
                 (h-next (fpmax (fpmin (fp* ratio h) maxstep) float-eps)))
            (make-controller-state #f h-next cerr cerr tevent))
          (let* ((k (fpexpt (fp/ 5.0 0.9) (fp/ 1.0 -0.2)))
                 (ratio (if (fp> cerr k) (fp* 0.9 (fpexpt cerr -0.2)) 2.0))
                 (h-next (fpmax (fpmin (fp* ratio h-prev) maxstep) float-eps)))
            (make-controller-state #t h-next cerr cerr tevent)))))

  ;; After an event: the next step is at most half the smallest decrease
  ;; of any threshold between ev and ev2 (and at least float-eps).
  (define (rcl-controller-update-event st ev ev2)
    (let* ((n (f64vector-length ev))
           (tevent (let loop ((i 0) (ax +inf.0))
                     (if (fx= i n)
                         ax
                         (let* ((a (f64vector-ref ev i)) (b (f64vector-ref ev2 i))
                                (d (fp- a b)))
                           (loop (fx+ i 1) (if (fp> d 0.0) (fpmin (fpabs (fp- a b)) ax) ax))))))
           (h (controller-state-h st))
           (h2 (fpmax (fpmin (fp* 0.5 tevent) h) float-eps)))
      (make-controller-state (controller-state-accepted? st) h2
                             (controller-state-cst st) (controller-state-r st) tevent)))

  ;; Removes the amount h already taken from the front of the stack of
  ;; owed step sizes hs.
  (define (subtract-h h hs)
    (cond ((null? hs) hs)
          ((fp> (car hs) h) (cons (fpmax (fp+ (fpneg h) (car hs)) float-eps) (cdr hs)))
          (else (subtract-h (fp+ (fpneg (car hs)) h) (cdr hs)))))

  ;;;; ------------------------------------------------------------
  ;;;; Hybrid states
  ;;;; ------------------------------------------------------------

  ;; The slots of a frame of a compiled scheduler phase: an alist from
  ;; names to slot indices, and the next free index, which is the frame
  ;; size so far.
  (define-record-type slot-table
    (make-slot-table alist next)
    slot-table?
    (alist slot-table-alist slot-table-alist-set!)
    (next slot-table-next slot-table-next-set!))

  ;; The index of name, or #f.
  (define (slot-table-ref tbl name)
    (cond ((assq name (slot-table-alist tbl)) => cdr)
          (else #f)))

  ;; The index of name, allocating the next free one on first use.
  (define (slot-table-intern! tbl name)
    (or (slot-table-ref tbl name)
        (let ((i (slot-table-next tbl)))
          (slot-table-alist-set! tbl (cons (cons name i) (slot-table-alist tbl)))
          (slot-table-next-set! tbl (fx+ i 1))
          i)))

  ;; A state is a vector of field values in the scheduler's field order.
  (define (hybrid-state-fields sch) (step-scheduler-fields sch))

  (define (field-index sch name)
    (or (list-index (lambda (f) (eq? f name)) (step-scheduler-fields sch))
        (error 'hybrid-state-ref "no such field" name)))

  ;; The value of field name in state st of scheduler sch.
  (define (hybrid-state-ref sch st name) (vector-ref st (field-index sch name)))

  ;; An initial state for model m: time x0, state y0, step size h0.
  ;; e0 is the initial threshold vector (default -inf for every
  ;; threshold, so that no crossing is seen on the first step), d0 and
  ;; r0 the initial discrete state and regime flags.
  (define (make-hybrid-state m sch x0 y0 h0 #!key (e0 #f) (d0 #f) (r0 #f))
    (let* ((nev (hybrid-model-nev m))
           (e (or e0 (make-f64vector nev -inf.0)))
           (vals `((x . ,(inexact x0)) (cx . 0.0) (y . ,(f64-copy y0))
                   (e . ,(f64-copy e))
                   (d . ,(and d0 (f64-copy d0))) (r . ,(and r0 (vector-copy r0)))
                   (ext . ,(make-f64vector 0)) (extev . ,(make-f64vector 0))
                   (ynext . ,(f64-copy y0)) (yrsp . ,(f64-copy y0))
                   (enext . ,(f64-copy e))
                   (cst . ,(make-controller-state #t (inexact h0) (inexact h0) 0.0 +inf.0))
                   (root . ,(RootBefore)))))
      (list->vector (map (lambda (f) (cdr (assq f vals))) (step-scheduler-fields sch)))))

  ;;;; ------------------------------------------------------------
  ;;;; Compiling a scheduler
  ;;;; ------------------------------------------------------------

  ;; Compiles scheduler sch into a procedure from one state (a vector,
  ;; see make-hybrid-state) to the next.
  ;;
  ;;   prims  an alist from primitive names to procedures.  S:Act
  ;;          primitives receive their arguments positionally and return
  ;;          their outputs as multiple values; SV:Op operations return
  ;;          one value.
  ;;
  ;; Variable names are resolved to slots of a frame vector at compile
  ;; time.  The constants none and nil become #f and the empty list;
  ;; float-eps is predefined.
  (define (step-scheduler->procedure sch prims)
    (let* ((fields (step-scheduler-fields sch))
           (nfields (length fields))
           (root-slot (list-index (lambda (f) (eq? f 'root)) fields)))
      (define (prim name)
        (cond ((assq name prims) => cdr)
              (else (error 'step-scheduler->procedure "no primitive" name))))

      ;; Compiles one phase body.  The slot table is shared by the whole
      ;; body; returns (values proc frame-size).
      (define (compile-body body)
        (let ((slots (make-slot-table (map cons fields (iota nfields)) nfields)))
          (define (slot! name) (slot-table-intern! slots name))
          (define (slot name) (slot-table-ref slots name))
          (define (cvalue v)
            (cases step-schedule-value v
              (SV:C (c) (let ((k (case c ((none) #f) ((nil) '()) (else c))))
                          (lambda (fr) k)))
              (SV:Var (n)
                (let ((i (slot n)))
                  (cond (i (lambda (fr) (vector-ref fr i)))
                        ((eq? n 'float-eps) (lambda (fr) float-eps))
                        (else (error 'step-scheduler->procedure "unbound variable" n)))))
              (SV:Op (n args)
                (let ((p (prim n)) (cargs (map cvalue args)))
                  (match cargs
                    ((a) (lambda (fr) (p (a fr))))
                    ((a b) (lambda (fr) (p (a fr) (b fr))))
                    (else (lambda (fr) (apply p (map (lambda (c) (c fr)) cargs)))))))))
          (define (croot r)
            (cases step-schedule-root r
              (S:RootBefore () (let ((v (RootBefore))) (lambda (fr) v)))
              (S:RootStep (hs) (let ((h (cvalue hs))) (lambda (fr) (RootStep (h fr)))))
              (S:RootFound (i hs) (let ((ci (cvalue i)) (h (cvalue hs)))
                                    (lambda (fr) (RootFound (ci fr) (h fr)))))
              (S:RootAfter (i hs) (let ((ci (cvalue i)) (h (cvalue hs)))
                                    (lambda (fr) (RootAfter (ci fr) (h fr)))))))
          (define (cstmt s)
            (cases step-schedule-stmt s
              (S:Let (bnds rest)
                (let* ((cbs (map (lambda (b)
                                   (cases step-schedule-binding b
                                     (SB:Val (n v) (let ((cv (cvalue v))) (cons (slot! n) cv)))))
                                 bnds))
                       (crest (cstmt rest)))
                  (lambda (fr)
                    (for-each (lambda (cb) (vector-set! fr (car cb) ((cdr cb) fr))) cbs)
                    (crest fr))))
              (S:Act (outs pname args rest)
                (let* ((p (prim pname))
                       (cargs (map cvalue args))
                       (is (map slot! outs))
                       (crest (cstmt rest)))
                  (lambda (fr)
                    (call-with-values
                        (lambda () (apply p (map (lambda (c) (c fr)) cargs)))
                      (lambda vals
                        (for-each (lambda (i v) (vector-set! fr i v)) is vals)))
                    (crest fr))))
              (S:MatchRoot (tag outs rest)
                (let* ((is (map slot! outs)) (crest (cstmt rest)))
                  (lambda (fr)
                    (let ((r (vector-ref fr root-slot)))
                      (unless (eq? (hybrid-root-tag r) tag)
                        (error 'step-scheduler->procedure "invalid root for phase" tag))
                      (let ((payload (cases hybrid-root r
                                       (RootBefore () '())
                                       (RootStep (hs) (list hs))
                                       (RootFound (i hs) (list i hs))
                                       (RootAfter (i hs) (list i hs)))))
                        (for-each (lambda (i v) (vector-set! fr i v)) is payload))
                      (crest fr)))))
              (S:If (test ift iff)
                (let ((ct (cvalue test)) (ci (cstmt ift)) (ce (cstmt iff)))
                  (lambda (fr) (if (ct fr) (ci fr) (ce fr)))))
              (S:Case (subject arms)
                (let ((si (slot subject))
                      (carms (map (lambda (a) (cons (car a) (cstmt (cdr a)))) arms)))
                  (lambda (fr)
                    (let ((tag (vector-ref fr si)))
                      (cond ((assq tag carms) => (lambda (a) ((cdr a) fr)))
                            (else (error 'step-scheduler->procedure "no case arm" tag)))))))
              (S:Trans (phase falist root)
                (let ((cfs (map (lambda (f)
                                  (if (eq? f 'root)
                                      (if root (croot root) (lambda (fr) #f))
                                      (cvalue (cdr (or (assq f falist)
                                                       (error 'step-scheduler->procedure
                                                              "field not set" f phase))))))
                                fields)))
                  (lambda (fr)
                    (list->vector (map (lambda (cf) (cf fr)) cfs)))))))
          (let ((proc (cstmt body)))
            (values proc (slot-table-next slots)))))

      (define (compile-phase name)
        (let-values (((proc size) (compile-body (step-scheduler-phase-body (step-scheduler-phase sch name)))))
          (lambda (st)
            (let ((fr (make-vector size #f)))
              (do ((i 0 (fx+ i 1))) ((fx= i nfields))
                (vector-set! fr i (vector-ref st i)))
              (proc fr)))))

      (case (step-scheduler-topology sch)
        ((flat-step) (compile-phase 'run))
        ((phase-cycle)
         (let ((before (compile-phase 'before)) (step (compile-phase 'step))
               (found (compile-phase 'found)) (after (compile-phase 'after)))
           (lambda (st)
             (case (hybrid-root-tag (vector-ref st root-slot))
               ((before) (before st))
               ((step) (step st))
               ((found) (found st))
               ((after) (after st)))))))))

  ;;;; ------------------------------------------------------------
  ;;;; The rcl engine
  ;;;; ------------------------------------------------------------

  (define-record-type engine
    (make-engine prims stepper)
    engine?
    (prims engine-prims) (stepper engine-stepper))

  ;; The buffer the last adaptive step of the rcl engine wrote its result
  ;; into; the response to a located crossing is copied into it.
  (define-record-type engine-buffers
    (make-engine-buffers last-out)
    engine-buffers?
    (last-out engine-buffers-last-out engine-buffers-last-out-set!))

  ;; The primitives of the phase-cycle driver for model m, stepping with
  ;; method (ode-method), an explicit method with the 'rcl kernel whose
  ;; tableau has an embedded error estimate, such as DOPRI5.  A step is
  ;; accepted when the root mean square of the scaled error estimate
  ;; (stepper-scale-error!) is at most 1; rcl-controller proposes the
  ;; next step size.  The stepper is the method bound to m
  ;; (method-stepper), a compiled one for a model written in CRUNCH; the
  ;; discrete state and regime flags are set in m before every adaptive
  ;; step.
  ;;
  ;;   abstol reltol  error tolerances of the step (stepper-scale-error!).
  ;;   maxstep        largest step size the controller proposes.
  ;;   maxiter        bound on retries of one adaptive step.
  ;;   stepper        a stepper (ode-erk's protocol) bound to m's
  ;;                  right-hand side, to use in place of the method's;
  ;;                  method may then be #f.
  ;;
  ;; Interpolated states share one buffer, and the response to a
  ;; located crossing is copied into the buffer the last step wrote.
  (define (make-rcl-engine m method #!key (abstol 1e-6) (reltol 1e-3) (maxstep 0.5) (maxiter 100)
                           (stepper #f))
    (unless (or stepper (eq? (method-kernel method) 'rcl))
      (error 'make-rcl-engine "the rcl engine needs a method with the 'rcl kernel" (method-name method)))
    (let* ((n (hybrid-model-n m))
           (st (or stepper (method-stepper method m)))
           (err (make-f64vector n 0.0))
           (yi (make-f64vector n 0.0))
           ;; scratch for the conditions evaluated during root finding
           (etmp (make-f64vector (hybrid-model-nev m) 0.0))
           (buffers (make-engine-buffers #f))
           (cond! (hybrid-model-cond! m))
           (pos! (hybrid-model-pos! m))
           (neg! (hybrid-model-neg! m))
           (dsc (hybrid-model-dsc m))
           (regime (hybrid-model-regime m))
           (has-regime (and regime #t)))

      ;; Adaptive step from (x, y) trying h first; writes into yout.
      (define (adapt-step d r h x y yout cst)
        (hybrid-model-set-discrete! m d r)
        (let loop ((iter 0) (h h) (cst cst))
          (unless (fx< iter maxiter)
            (error 'adapt-step! "convergence error in adaptive stepper" x h))
          (stepper-step! st x y h yout err)
          (stepper-scale-error! st err abstol reltol)
          (let ((cst2 (rcl-controller err h cst maxstep)))
            (engine-buffers-last-out-set! buffers yout)
            (if (controller-state-accepted? cst2)
                (values yout h cst2 st)
                (loop (fx+ iter 1) (controller-state-h cst2) cst2)))))

      ;; The interpolant of the last step, into the shared buffer yi.
      (define (finterp h w x y)
        (lambda (theta)
          (stepper-dense! st theta x h y y yi)
          yi))

      (define (interp-at h w x y theta) ((finterp h w x y) theta))

      (define (detect h w x cx y e x2 cx2 y2 e2 d r enext excl)
        (let ((res (rootval finterp
                            (lambda (ex ey) (cond! ex ey e d r etmp))
                            h w x cx y e x2 cx2 y2 e2 excl)))
          (if res
              (match res
                ((c ex ecx theta ey)
                 (values (crossing-kind c) (crossing-index c) ex ecx theta ey)))
              (values 'none #f #f #f #f #f))))

      ;; The response to a crossing: pos! (or a copy of y), then neg!.
      (define (respond-y x y e d r yrsp)
        (let ((y1 (if pos! (pos! x y e d r yrsp) (f64-copy-into! yrsp y))))
          (if neg! (neg! x y1 e d r yrsp) y1)))

      (define (respond-regime i x y e d r yrsp)
        (values (respond-y x y e d r yrsp) (if dsc (dsc x y e d) d) (regime e r)))

      (define (copy-into-last v)
        (let ((last-out (engine-buffers-last-out buffers)))
          (f64-copy-into! last-out v)
          last-out))

      (define prims
        `((csum . ,csum)
          (adapt-step!
           . ,(if has-regime
                  (lambda (d r ext extev h x y ynext cst) (adapt-step d r h x y ynext cst))
                  (lambda (ext extev h x y ynext cst) (adapt-step #f #f h x y ynext cst))))
          (interp-at . ,interp-at)
          (eval-condition
           . ,(if has-regime
                  (lambda (x y e d r ext extev enext) (fixthr! (cond! x y e d r enext)))
                  (lambda (x y e ext extev enext) (fixthr! (cond! x y e #f #f enext)))))
          (detect-events
           . ,(if has-regime
                  (lambda (h w x cx y e x2 cx2 y2 e2 ext extev d r enext excl)
                    (detect h w x cx y e x2 cx2 y2 e2 d r enext excl))
                  (lambda (h w x cx y e x2 cx2 y2 e2 ext extev enext excl)
                    (detect h w x cx y e x2 cx2 y2 e2 #f #f enext excl))))
          (apply-response
           . ,(if has-regime
                  (lambda (i x y e d r ext extev yrsp) (respond-regime i x y e d r yrsp))
                  (lambda (i x y e ext extev yrsp) (respond-y x y e #f #f yrsp))))
          (controller-update-event . ,rcl-controller-update-event)
          (hs-pop . ,(lambda (hs)
                       (when (null? hs) (error 'hs-pop "empty substep stack"))
                       (values (car hs) (cdr hs))))
          (copy . ,copy-into-last)
          (controller-h . ,controller-state-h)
          (controller-r . ,controller-state-r)
          (controller-cst . ,controller-state-cst)
          (controller-tevent . ,controller-state-tevent)
          (hs-push . ,cons)
          (hs-singleton . ,list)
          (hs-empty? . ,null?)
          (subtract-h . ,subtract-h)
          (resthr . ,resthr!)
          (signal.mul . ,fp*)
          (signal.gt . ,signal-gt)
          (some . ,(lambda (i) i))))

      (make-engine prims st)))

  ;; The step procedure for model m on engine eng (by default the rcl
  ;; engine of method, make-rcl-engine), and its scheduler: (values step
  ;; sch).
  (define (make-hybrid-integral m #!key (method #f) (engine #f))
    (let* ((sch (hybrid-model-step-scheduler m))
           (eng (or engine
                    (if method (make-rcl-engine m method)
                        (error 'make-hybrid-integral "give method: or engine:")))))
      (values (step-scheduler->procedure sch (engine-prims eng)) sch)))

  ;; Applies step to st until the time field reaches tmax, or max-steps
  ;; steps were taken; calls (on-state st) after every step.  Returns
  ;; the last state.
  (define (hybrid-run step sch st tmax #!key (on-state #f) (max-steps 10000000))
    (let ((xi (field-index sch 'x)))
      (let loop ((st st) (k 0))
        (if (or (fp>= (vector-ref st xi) tmax) (fx>= k max-steps))
            st
            (let ((st2 (step st)))
              (when on-state (on-state st2))
              (loop st2 (fx+ k 1)))))))

;;;; ------------------------------------------------------------
  ;;;; Driver on the general solver
  ;;;; ------------------------------------------------------------

  ;; Integrates model m with method (ode-method) from (t0, y0) to
  ;; tend, applying the model's responses at each event located by the
  ;; solver.  At an event the threshold values passed to the responses
  ;; have the conditions that fired set to exactly zero and the others
  ;; cleaned by fixthr!; the discrete state and regime are updated from
  ;; the state before the response, and the solver restarts from the new
  ;; state.
  ;;
  ;;   d0 r0         initial discrete state and regime flags
  ;;   directions    per-condition directions (default +1: rising, as in
  ;;                 the phase-cycle driver)
  ;;   root-finder   as in make-event-locator
  ;;   rtol atol h0 hmax   passed to make-ode-solver
  ;;   on-event      (lambda (t info y d r) ...) called after each event
  ;;                 with the new state; info is the solver's root-info
  ;;   max-events    bound on the number of events
  ;;
  ;; Returns (values y d r events): the state at tend and the list of
  ;; events as (t . root-info), in time order.
  (define (hybrid-solve m method t0 y0 tend #!key (d0 #f) (r0 #f) (directions #f)
                        (root-finder illinois) (rtol 1e-8) (atol 1e-10) (h0 #f) (hmax +inf.0)
                        (on-event #f) (max-events 100000))
    (let* ((n (hybrid-model-n m)) (nev (hybrid-model-nev m))
           (cond! (hybrid-model-cond! m))
           (pos! (hybrid-model-pos! m)) (neg! (hybrid-model-neg! m))
           (dsc (hybrid-model-dsc m)) (regime (hybrid-model-regime m))
           (d (and d0 (f64-copy d0))) (r (and r0 (vector-copy r0)))
           ;; the discrete state the event conditions are evaluated with
           (current (make-discrete-state d r))
           (eprev (make-f64vector nev -inf.0))
           (s (make-ode-solver method m
                               rtol: rtol atol: atol h0: h0 hmax: hmax))
           (y (make-f64vector n 0.0)) (yrsp (make-f64vector n 0.0)) (e (make-f64vector nev 0.0)))
      (when cond!
        (solver-set-events! s nev (lambda (t yy gout)
                                    (cond! t yy eprev (discrete-state-d current) (discrete-state-r current) gout))
                            directions: (or directions (make-vector nev 1))
                            root-finder: root-finder))
      (hybrid-model-set-discrete! m d r)
      (solver-init! s t0 y0)
      (let loop ((events '()) (k 0) (d d) (r r))
        (let* ((tr (solver-advance! s tend y))
               (info (solver-root-info s)))
          (cond
           ((not info) (values y d r (reverse events)))
           ((>= k max-events) (error 'hybrid-solve "too many events" tr))
           (else
            (cond! tr y eprev d r e)
            (fixthr! e)
            (do ((i 0 (fx+ i 1))) ((fx= i nev))
              (unless (fx= (vector-ref info i) 0) (f64vector-set! e i 0.0)))
            (let* ((y1 (if pos! (pos! tr y e d r yrsp) (f64-copy-into! yrsp y)))
                   (y2 (if neg! (neg! tr y1 e d r yrsp) y1))
                   (d2 (if dsc (dsc tr y e d) d))
                   (r2 (if regime (regime e r) r)))
              (discrete-state-set! current d2 r2)
              (hybrid-model-set-discrete! m d2 r2)
              (f64-copy-into! eprev e)
              (f64-copy-into! y y2)
              (when on-event (on-event tr info y d2 r2))
              (solver-reinit! s tr y)
              (loop (cons (cons tr info) events) (fx+ k 1) d2 r2))))))))

) ; end module ode-hybrid
