;;;; tests/crunch-hybrid.scm
;;;;
;;;; Tests for hybrid models written in CRUNCH and the step-scheduler
;;;; drivers compiled for them (ode-crunch-hybrid): each runtime helper,
;;;; compiled, equals its Scheme counterpart (ode-hybrid, ode-events) bit
;;;; for bit; the compiled drivers of vdp, iaf and iafrefr reproduce the
;;;; dynamics.sml trajectories and the Scheme driver's states; a resumed
;;;; run equals one run; the Scheme drivers on a hybrid CRUNCH model (its
;;;; compiled stepper and kernels) equal the compiled driver and the
;;;; Scheme model.  Included from run.scm after hybrid.scm and
;;;; stepper-codegen.scm.

(test-group "CRUNCH runtime of the step-scheduler driver"
  (define (P . parts) (string->symbol (apply string-append parts)))
  ;; the order of the extra arguments of the test models' kernels, and
  ;; that of the runtime helpers (the context, then the discrete state and
  ;; regime flags)
  (define extra '(p fld d r ext extev))
  (define helper-extra '(p fld ext extev d r))
  (define (model-context)
    (map (lambda (name) (list name 'f64vector (make-f64vector 0))) '(p fld ext extev)))
  ;; models whose kernels take time, state, the context p fld ext extev,
  ;; discrete state and regime flags: y' = 1 with conditions t - p0 and
  ;; t - p1, and Van der Pol
  (define lin-rhs (P "lin_rhs")) (define lin-cond (P "lin_cond")) (define vdp-rhs (P "vdp_rhs"))
  (define model-forms
    `((: (,lin-rhs f64vector f64vector f64vector f64vector f64vector s64vector f64vector f64vector f64vector) void)
      (define (,lin-rhs tv y p fld d r ext extev dy) (f64vector-set! dy 0 1.0))
      (: (,lin-cond f64vector f64vector f64vector f64vector f64vector f64vector s64vector f64vector f64vector f64vector) void)
      (define (,lin-cond tv y c p fld d r ext extev cout)
        (begin
          (f64vector-set! cout 0 (- (f64vector-ref tv 0) (f64vector-ref p 0)))
          (f64vector-set! cout 1 (- (f64vector-ref tv 0) (f64vector-ref p 1)))))
      (: (,vdp-rhs f64vector f64vector f64vector f64vector f64vector s64vector f64vector f64vector f64vector) void)
      (define (,vdp-rhs tv y p fld d r ext extev dy)
        (begin
          (f64vector-set! dy 0 (f64vector-ref y 1))
          (f64vector-set! dy 1 (- (* (- 1.0 (* (f64vector-ref y 0) (f64vector-ref y 0))) (f64vector-ref y 1))
                                  (f64vector-ref y 0)))))))
  (define model-unit (make-crunch-unit 'h_model model-forms))
  (define (M name) (unit-ref model-unit name))
  (define method (erk-method dopri5 kernel: 'rcl))
  (define lin-problem
    (make-crunch-problem n: 1 unit: model-unit rhs: '(lin_rhs time: tv state: y disc: d regime: r out: dy)
                         kernels: '((cond lin_cond time: tv state: y thresholds: c disc: d regime: r out: cout))
                         context: (model-context)))
  (define vdp-problem
    (make-crunch-problem n: 2 unit: model-unit rhs: '(vdp_rhs time: tv state: y disc: d regime: r out: dy)
                         context: (model-context)))
  (define-values (lin-rt lin-units) (crunch-hybrid-runtime "h_rl" method lin-problem))
  (define-values (vdp-rt vdp-units) (crunch-hybrid-runtime "h_rv" method vdp-problem))
  (define ks (map (lambda (i) (string->symbol (string-append "k_" (number->string i)))) (iota 7)))
  (define (rt names k) (cdr (assq k names)))
  ;; wrappers taking every scalar in a vector
  (define wrapper-forms
    `((define (,(P "tw_controller") es C hv iv)
        (,(rt vdp-rt 'controller) es C (f64vector-ref hv 0) (s64vector-ref iv 0) (s64vector-ref iv 1)
                                  (f64vector-ref hv 1)))
      (define (,(P "tw_update") C iv ev ev2)
        (,(rt vdp-rt 'update-event) C (s64vector-ref iv 0) (s64vector-ref iv 1) ev ev2))
      (define (,(P "tw_adapt") RI C y yout err ,@ks ytmp tvs sc esc MS MY0 MY1 MD MR ,@extra hv iv out)
        (f64vector-set! out 0
                        (,(rt vdp-rt 'adapt) RI C y yout err ,@ks ytmp tvs sc esc MS MY0 MY1 MD MR ,@helper-extra
                                             (f64vector-ref hv 0) (f64vector-ref hv 1)
                                             (s64vector-ref iv 0) (s64vector-ref iv 1) (s64vector-ref iv 2)
                                             (f64vector-ref hv 2) (f64vector-ref hv 3) (f64vector-ref hv 4))))
      (define (,(P "tw_detect") R RI sv y e y2 e2 iv yi MY1 ,@ks dsc et tv ,@extra)
        (,(rt lin-rt 'detect) R RI (f64vector-ref sv 0) (f64vector-ref sv 1) (f64vector-ref sv 2) y e
                              (f64vector-ref sv 3) (f64vector-ref sv 4) y2 e2 (s64vector-ref iv 0)
                              yi MY1 ,@ks dsc et tv ,@helper-extra))
      (define (,(P "tw_subtract") H RI hv iv)
        (s64vector-set! iv 2 (,(rt vdp-rt 'hs-subtract) H RI (s64vector-ref iv 0) (f64vector-ref hv 0)
                                                        (s64vector-ref iv 1))))))
  (define wrapper-unit (make-crunch-unit 'h_wrap wrapper-forms))
  (define (W name) (unit-ref wrapper-unit (P name)))
  (define install
    `((controller . ,(W "tw_controller")) (update . ,(W "tw_update")) (adapt . ,(W "tw_adapt"))
      (detect . ,(W "tw_detect")) (subtract . ,(W "tw_subtract")) (fixthr . ,(rt vdp-rt 'fixthr))
      (lin-step . ,(rt lin-rt 'step)) (lin-dense . ,(rt lin-rt 'dense))
      (lin-cond . ,(M 'lin_cond))
      (vdp-step . ,(rt vdp-rt 'step)) (vdp-dense . ,(rt vdp-rt 'dense))
      (vdp-scale-error . ,(rt vdp-rt 'scale-error))))
  (define cache (create-temporary-directory))

  (define (same? a b)
    (and (= (f64vector-length a) (f64vector-length b))
         (let loop ((i 0))
           (or (= i (f64vector-length a))
               (and (eqv? (f64vector-ref a i) (f64vector-ref b i)) (loop (+ i 1)))))))
  (define (ctl->list st)
    (list (controller-state-h st) (controller-state-cst st) (controller-state-r st)
          (controller-state-tevent st) (if (controller-state-accepted? st) 1.0 0.0)))
  (define (slot->list C s) (map (lambda (j) (f64vector-ref C (+ (* s 5) j))) (iota 5)))
  (define (put-ctl! C s st) (for-each (lambda (j v) (f64vector-set! C (+ (* s 5) j) v)) (iota 5) (ctl->list st)))

  (let* ((K #f)
         (compiled? (crunch-link (list lin-problem vdp-problem) cache-directory: cache
                                 more: (list (list (append lin-units vdp-units (list wrapper-unit)) install
                                                   (lambda (installed) (set! K installed)))))))
    (define (k name) (cdr (assq name K)))
    (test-assert "the runtime compiles" compiled?)

    ;; rcl-controller, accepted and rejected, short and long steps
    (for-each
     (lambda (es h prev)
       (let ((C (make-f64vector 15 0.0)) (st (apply make-controller-state prev)))
         (put-ctl! C 0 st)
         ((k 'controller) es C (f64vector h 0.5) (s64vector 0 1))
         (test (format "rcl-controller, error ~a, h ~a" (f64vector->list es) h)
               (ctl->list (rcl-controller es h st 0.5)) (slot->list C 1))))
     (list (f64vector 0.3 0.1) (f64vector 4.0 2.0) (f64vector 1e-9 1e-9) (f64vector 1.0000001)
           (f64vector 4.0) (make-f64vector 0))
     '(0.01 0.01 0.2 0.3 1e-17 0.1)
     (list '(#t 0.01 0.0 0.0 +inf.0) '(#t 0.4 0.0 0.0 5.0) '(#t 0.4 0.0 0.0 +inf.0)
           '(#f 0.3 2.0 2.0 1.0) '(#t 0.4 0.0 0.0 +inf.0) '(#t 0.1 0.0 0.0 +inf.0)))

    ;; rcl-controller-update-event
    (let ((C (make-f64vector 15 0.0)) (st (make-controller-state #t 0.4 0.1 0.1 7.0))
          (ev (f64vector 1.0 -2.0 0.5)) (ev2 (f64vector 0.25 -1.0 0.75)))
      (put-ctl! C 2 st)
      ((k 'update) C (s64vector 2 0) ev ev2)
      (test "rcl-controller-update-event" (ctl->list (rcl-controller-update-event st ev ev2))
            (slot->list C 0)))

    ;; fixthr!
    (let ((a (f64vector 1e-16 -2e-16 1.0 1e-15 -1e-15 2e-15)) (b (f64vector 1e-16 -2e-16 1.0 1e-15 -1e-15 2e-15)))
      ((k 'fixthr) a)
      (test-assert "fixthr!" (same? a (fixthr! b))))

    ;; subtract-h
    (for-each
     (lambda (lst h)
       (let ((H (make-f64vector (* 4 (+ crunch-hybrid-stack-capacity 1)) 0.0))
             (RI (make-s64vector 5 0)) (iv (s64vector 3 0 0)))
         ;; the list in slot 0, head last
         (f64vector-set! H 0 (inexact (length lst)))
         (for-each (lambda (x j) (f64vector-set! H (+ 1 j) x)) (reverse lst) (iota (length lst)))
         ((k 'subtract) H RI (f64vector h) iv)
         (let* ((s (s64vector-ref iv 2)) (base (* s (+ crunch-hybrid-stack-capacity 1)))
                (depth (inexact->exact (f64vector-ref H base)))
                (got (reverse (map (lambda (j) (f64vector-ref H (+ base 1 j))) (iota depth)))))
           (let ((want (subtract-h h lst))) (test (format "subtract-h ~a from ~a" h lst) want got)))))
     '((0.5) (0.5 0.25) (0.1 0.2 0.3) (0.1) () (1e-16 0.5))
     '(0.2 0.6 0.25 0.1 0.3 1e-16))

    ;; the adaptive step, with rejections (a long first try)
    (let* ((p (make-f64vector 0)) (e0 (make-f64vector 0)) (r0 (make-s64vector 0))
           (vks (list-tabulate 7 (lambda (i) (make-f64vector 2 0.0))))
           (cst (make-controller-state #t 0.5 0.5 0.0 +inf.0))
           (st (make-crunch-stepper dopri5 `((step . ,(k 'vdp-step)) (dense . ,(k 'vdp-dense))
                                             (scale-error . ,(k 'vdp-scale-error)))
                                    2 kernel: 'rcl extra: (lambda () (list p p e0 r0 p p))))
           (m (make-hybrid-model n: 2 rhs: (lambda (t y d r yd) #f)))
           (eng (make-phase-cycle-engine m #f stepper: st))
           (adapt (cdr (assq 'adapt-step! (engine-prims eng)))))
      (for-each
       (lambda (y0 h0)
         (let ((C (make-f64vector 15 0.0)) (RI (make-s64vector 5 0))
               (yc (make-f64vector 2 0.0)) (ys (make-f64vector 2 0.0)) (out (make-f64vector 1 0.0)))
           (put-ctl! C 0 cst)
           ((k 'adapt) RI C y0 yc (make-f64vector 2 0.0) (car vks) (cadr vks) (caddr vks) (cadddr vks)
                       (list-ref vks 4) (list-ref vks 5) (list-ref vks 6)
                       (make-f64vector 2 0.0) (make-f64vector 1 0.0) (make-f64vector 4 0.0) (make-f64vector 2 0.0)
                       (make-f64vector 2 0.0) (make-f64vector 2 0.0) (make-f64vector 2 0.0)
                       (make-f64vector 0) (make-s64vector 0)
                       p p e0 r0 p p (f64vector 0.0 h0 1e-6 1e-3 0.5) (s64vector 0 1 2) out)
           (receive (yout hu cst2 w) (adapt p p h0 0.0 y0 ys cst)
             (test-assert (format "adaptive step from ~a trying ~a: y, h used, controller" (f64vector->list y0) h0)
                          (and (same? yc ys) (eqv? (f64vector-ref out 0) hu)
                               (equal? (slot->list C (s64vector-ref RI 0)) (ctl->list cst2)))))))
       (list (f64vector 2.0 0.0) (f64vector -1.5 3.0) (f64vector 0.1 0.2))
       '(0.5 0.5 0.01)))

    ;; detect-events on y' = 1 over [0, 0.5], two thresholds at p0 and p1
    (for-each
     (lambda (c0 c1 excl x2 label)
       (let* ((p (f64vector c0 c1)) (e0 (make-f64vector 0)) (r0 (make-s64vector 0))
              (lks (list-tabulate 7 (lambda (i) (make-f64vector 1 0.0))))
              (y (f64vector 0.0)) (y2 (make-f64vector 1 0.0)) (h 0.5)
              (tv (make-f64vector 1 0.0))
              (cond-at (lambda (t yy out) (f64vector-set! tv 0 t)
                               ((k 'lin-cond) tv yy (make-f64vector 2 0.0) p p e0 r0 p p out) out))
              (e (fixthr! (cond-at 0.0 y (make-f64vector 2 0.0))))
              (e2 (fixthr! (cond-at x2 y (make-f64vector 2 0.0))))
              (dsc (make-f64vector 3 0.0)) (yi (make-f64vector 1 0.0)) (et (make-f64vector 2 0.0)))
         ;; one step of the stepper sets the stages both sides interpolate
         (apply (k 'lin-step) (f64vector 0.0 h 0.0 1.0) y y2 (make-f64vector 1 0.0)
                (append lks (list (make-f64vector 1 0.0) (make-f64vector 1 0.0) p p e0 r0 p p)))
         (let* ((finterp (lambda (h w x yy)
                           (lambda (theta)
                             (f64vector-set! dsc 0 x) (f64vector-set! dsc 1 h) (f64vector-set! dsc 2 theta)
                             (apply (k 'lin-dense) dsc yy yy yi (append lks (list (last lks) p p e0 r0 p p)))
                             yi)))
                (ref (rootval finterp (lambda (ex ey) (cond-at ex ey et)) h #f 0.0 0.0 y e x2 0.0 y2 e2
                              (and (>= excl 0) excl)))
                (ref-y (and ref (f64vector->list (list-ref ref 4))))
                (R (make-f64vector 5 0.0)) (RI (make-s64vector 5 0))
                (yic (make-f64vector 1 0.0)))
           (apply (k 'detect) R RI (f64vector 0.0 0.0 h x2 0.0) y e y2 e2 (s64vector excl) yic y2
                  (append lks (list dsc (make-f64vector 2 0.0) (make-f64vector 1 0.0) p p e0 r0 p p)))
           (let ((got (and (> (s64vector-ref RI 1) 0)
                           (list (vector-ref #(none near mid far) (s64vector-ref RI 1))
                                 (s64vector-ref RI 2) (f64vector-ref R 1) (f64vector-ref R 2) (f64vector-ref R 3)
                                 (f64vector->list (case (s64vector-ref RI 3) ((0) yic) ((1) y) (else y2))))))
                 (want (and ref (list (crossing-kind (car ref)) (crossing-index (car ref))
                                      (cadr ref) (caddr ref) (cadddr ref) ref-y))))
             (test (format "detect-events: ~a" label) want got)))))
     '(0.3 0.0 0.5 0.7 0.3 0.3 0.3)
     '(0.2 0.2 0.7 0.8 0.2 0.2 0.2)
     '(-1 -1 -1 -1 1 -1 0)
     '(0.5 0.5 0.5 0.5 0.5 0.0 0.0)
     '("two Mid crossings" "Near after Mid" "Far" "none" "excluded index"
       "zero-length step" "zero-length step with an excluded index")))
  (delete-directory cache #t))

(test-group "step-scheduler driver compiled to CRUNCH"
  (define (P . parts) (string->symbol (apply string-append parts)))
  (define kt '(f64vector f64vector f64vector f64vector f64vector s64vector f64vector f64vector))
  (define gte (P "gte"))
  ;; vdp, iaf and iafrefr of tests/hybrid.scm, with the same operations,
  ;; as kernels taking time, state, thresholds, the context p fld ext
  ;; extev, discrete state and regime flags
  (define model-forms
    `((: (,gte float float) boolean)
      (define (,gte a b)
        (let* ((aa (abs a)) (ba (abs b)))
          (or (<= (abs (- a b)) (* (if (> aa ba) ba aa) ,float-eps))
              (> (- a b) (* (if (< aa ba) ba aa) ,float-eps)))))
      (: (,(P "vdp_rhs") ,@kt f64vector) void)
      (define (,(P "vdp_rhs") tv y p fld d r ext extev dy)
        (begin
          (f64vector-set! dy 1 (f64vector-ref y 0))
          (f64vector-set! dy 0 (- (* (- 1.0 (fpexpt (f64vector-ref y 1) 2.0)) (f64vector-ref y 0))
                                  (f64vector-ref y 1)))))
      (: (,(P "iaf_dv") float) float)
      (define (,(P "iaf_dv") v) (/ (+ (* (- 0.2) (- v -70.0)) 20.0) 1.0))
      (: (,(P "iaf_rhs") ,@kt f64vector) void)
      (define (,(P "iaf_rhs") tv y p fld d r ext extev dy)
        (f64vector-set! dy 0 (,(P "iaf_dv") (f64vector-ref y 0))))
      (: (,(P "iaf_cond") f64vector f64vector f64vector ,@(cddr kt) f64vector) void)
      (define (,(P "iaf_cond") tv y e p fld d r ext extev out)
        (f64vector-set! out 0 (- (f64vector-ref y 0) 25.0)))
      (: (,(P "iaf_pos") f64vector f64vector f64vector ,@(cddr kt) f64vector) void)
      (define (,(P "iaf_pos") tv y e p fld d r ext extev out)
        (f64vector-set! out 0 (if (,gte (f64vector-ref e 0) 0.0) -65.0 (f64vector-ref y 0))))
      (: (,(P "copy_neg") f64vector f64vector f64vector ,@(cddr kt) f64vector) void)
      (define (,(P "copy_neg") tv y e p fld d r ext extev out)
        (f64vector-set! out 0 (f64vector-ref y 0)))
      (: (,(P "refr_rhs") ,@kt f64vector) void)
      (define (,(P "refr_rhs") tv y p fld d r ext extev dy)
        (f64vector-set! dy 0 (if (= (s64vector-ref r 1) 0)
                                 (if (= (s64vector-ref r 0) 0) 0.0 (,(P "iaf_dv") (f64vector-ref y 0)))
                                 0.0)))
      (: (,(P "refr_cond") f64vector f64vector f64vector ,@(cddr kt) f64vector) void)
      (define (,(P "refr_cond") tv y e p fld d r ext extev out)
        (begin
          (f64vector-set! out 1 (if (= (s64vector-ref r 1) 0) -1.0 (- (f64vector-ref tv 0) (f64vector-ref d 0))))
          (f64vector-set! out 0 (if (= (s64vector-ref r 0) 0) -1.0 (- (f64vector-ref y 0) 25.0)))))
      (: (,(P "refr_dsc") f64vector f64vector f64vector f64vector f64vector f64vector f64vector) void)
      (define (,(P "refr_dsc") tv y e d p fld out)
        (f64vector-set! out 0 (if (,gte (f64vector-ref e 0) 0.0) (+ (f64vector-ref tv 0) 5.0) (f64vector-ref d 0))))
      (: (,(P "refr_regime") f64vector s64vector s64vector) void)
      (define (,(P "refr_regime") e r out)
        (let ((c0 (,gte (f64vector-ref e 0) 0.0)) (c1 (,gte (f64vector-ref e 1) 0.0)))
          (s64vector-set! out 0 (if c0 0 (if c1 1 (s64vector-ref r 0))))
          (s64vector-set! out 1 (if c0 1 (if c1 0 (s64vector-ref r 1))))))))
  (define model-unit (make-crunch-unit 'd_model model-forms))
  (define method (erk-method dopri5 kernel: 'rcl))
  (define (model-context)
    (map (lambda (name) (list name 'f64vector (make-f64vector 0))) '(p fld ext extev)))
  (define (resp name) `(,name time: tv state: y thresholds: e disc: d regime: r out: out))
  ;; the three models, as new model objects
  (define (models)
    `((vdp . ,(make-crunch-hybrid-model
               n: 2 unit: model-unit rhs: '(vdp_rhs time: tv state: y disc: d regime: r out: dy)
               context: (model-context)))
      (iaf . ,(make-crunch-hybrid-model
               n: 1 nev: 1 unit: model-unit rhs: '(iaf_rhs time: tv state: y disc: d regime: r out: dy)
               cond: (resp 'iaf_cond) pos: (resp 'iaf_pos) neg: (resp 'copy_neg)
               context: (model-context)))
      (iafrefr . ,(make-crunch-hybrid-model
                   n: 1 nev: 2 nd: 1 nr: 2 unit: model-unit
                   rhs: '(refr_rhs time: tv state: y disc: d regime: r out: dy)
                   cond: (resp 'refr_cond) pos: (resp 'iaf_pos) neg: (resp 'copy_neg)
                   dsc: '(refr_dsc time: tv state: y thresholds: e disc: d out: out)
                   regime: '(refr_regime thresholds: e regime: r out: out)
                   context: (model-context)))))
  (define compiled-models (models))
  (define cache (create-temporary-directory))
  ;; (model y0 e0 d0 r0 scheme-model)
  (define setups
    (list (list 'vdp (f64vector -0.25 1.0) #f #f #f vdp-model)
          (list 'iaf (f64vector -65.0) (f64vector -inf.0) #f #f iaf-model)
          (list 'iafrefr (f64vector -65.0) (f64vector -inf.0 -inf.0) (f64vector 0.0) (vector #t #f)
                iafrefr-model)))
  (define (context ms setup capacity)
    (match setup
      ((name y0 e0 d0 r0 m)
       (crunch-hybrid-context-reset!
        (make-crunch-hybrid-context (cdr (assq name ms)) method capacity: capacity)
        0.0 y0 0.001 e0: e0 d0: d0 r0: r0))))
  (define (rows ctx count) (map (lambda (k) (crunch-hybrid-record ctx k)) (iota count)))
  ;; a record in the oracle's line format
  (define (record->line rc)
    (match rc ((x cx tag i ctl hs y e d r) (list tag i hs x y e d r))))
  (define oracle (read-all (data-file "dynamics-traj.scm")))
  ;; the number of positions where two lists differ (bit for bit), plus
  ;; the difference of their lengths; prints the first difference
  (define (count-mismatches as bs)
    (let loop ((as as) (bs bs) (k 0) (bad 0))
      (cond ((or (null? as) (null? bs)) (+ bad (length as) (length bs)))
            ((equal? (car as) (car bs)) (loop (cdr as) (cdr bs) (+ k 1) bad))
            (else
             (when (= bad 0)
               (print "  first difference at " k ":")
               (print "    expected " (car as))
               (print "    got      " (car bs)))
             (loop (cdr as) (cdr bs) (+ k 1) (+ bad 1))))))

  (let ((compiled? (crunch-hybrid-link (map (lambda (m) (cons (cdr m) method)) compiled-models)
                                       cache-directory: cache))
        (K compiled-models))
    (test-assert "the drivers compile" compiled?)
    (for-each
     (lambda (setup)
       (let* ((name (car setup))
              (lines (map oracle-line->values (cdr (filter (lambda (l) (eq? (car l) name)) oracle))))
              (ctx (context K setup 64))
              (count (crunch-hybrid-run! ctx +inf.0 max-steps: (length lines)))
              (ours (rows ctx count)))
         (let ((want (length lines))) (test (format "~a: ~a states recorded" name want) want count))
         (test (format "~a: compiled driver reproduces dynamics.sml" name)
               0 (count-mismatches lines (map record->line ours)))
         ;; the Scheme driver: time compensation and controller states too
         (let-values (((step sch) (make-hybrid-integral (list-ref setup 5) method: method)))
           (let loop ((st (step (make-hybrid-state (list-ref setup 5) sch 0.0 (list-ref setup 1) 0.001
                                                   e0: (list-ref setup 2) d0: (list-ref setup 3)
                                                   r0: (list-ref setup 4))))
                      (ours ours) (bad 0))
             (if (null? ours)
                 (test (format "~a: compiled driver equals the Scheme driver (cx, controller)" name) 0 bad)
                 (let* ((c (hybrid-state-ref sch st 'cst))
                        (want (list (hybrid-state-ref sch st 'x) (hybrid-state-ref sch st 'cx)
                                    (list (controller-state-h c) (controller-state-cst c) (controller-state-r c)
                                          (controller-state-tevent c) (controller-state-accepted? c))))
                        (got (list (car (car ours)) (cadr (car ours)) (list-ref (car ours) 4))))
                   (loop (step st) (cdr ours) (if (equal? want got) bad (+ bad 1)))))))))
     setups)

    ;; resuming: a run stopped at a time, then continued, and a small
    ;; recording buffer that grows, give the trajectory of one run
    (let* ((setup (caddr setups))
           (whole (let ((ctx (context K setup 4096)))
                    (rows ctx (crunch-hybrid-run! ctx +inf.0 max-steps: 2000))))
           (ctx (context K setup 3))
           (first (rows ctx (crunch-hybrid-run! ctx 40.0 max-steps: 2000)))
           (rest (rows ctx (crunch-hybrid-run! ctx +inf.0 max-steps: (- 2000 (length first))))))
      (test-assert "resumed run stopped near the given time" (< 0 (length first) 2000))
      (test "a resumed run equals one run" 0 (count-mismatches whole (append first rest))))

    ;; the Scheme drivers on a hybrid CRUNCH model: its compiled stepper
    ;; and kernels give the compiled driver's states, and hybrid-solve
    ;; gives the events of the Scheme model
    (for-each
     (lambda (setup)
       (match setup
         ((name y0 e0 d0 r0 sm)
          (let* ((cm (cdr (assq name K)))
                 (want (let ((ctx (context K setup 64)))
                         (map (lambda (rc) (list (car rc) (cadr rc) (list-ref rc 4)))
                              (rows ctx (crunch-hybrid-run! ctx +inf.0 max-steps: 300))))))
            (let-values (((step sch) (make-hybrid-integral cm method: method)))
              (let loop ((st (step (make-hybrid-state cm sch 0.0 y0 0.001 e0: e0 d0: d0 r0: r0)))
                         (want want) (bad 0))
                (if (null? want)
                    (test (format "~a: the Scheme driver on the CRUNCH model equals the compiled driver" name)
                          0 bad)
                    (let* ((c (hybrid-state-ref sch st 'cst))
                           (got (list (hybrid-state-ref sch st 'x) (hybrid-state-ref sch st 'cx)
                                      (list (controller-state-h c) (controller-state-cst c) (controller-state-r c)
                                            (controller-state-tevent c) (controller-state-accepted? c)))))
                      (loop (step st) (cdr want) (if (equal? (car want) got) bad (+ bad 1)))))))
            (unless (eq? name 'vdp)
              (let-values (((ys ds rs events) (hybrid-solve sm (erk-method dopri5) 0.0 y0 60.0 d0: d0 r0: r0))
                           ((yc dc rc eventc) (hybrid-solve cm (erk-method dopri5) 0.0 y0 60.0 d0: d0 r0: r0)))
                (test (format "~a: hybrid-solve on the CRUNCH model equals the Scheme model" name)
                      (list (f64vector->list ys) events) (list (f64vector->list yc) eventc))))))))
     setups)

    ;; the interpreted module computes the same
    (let ((KI (models)))
      (test-assert "interpreted, not compiled"
                   (not (crunch-hybrid-link (list (cons (cdr (assq 'iafrefr KI)) method)) backend: 'interpreted)))
      (let* ((setup (caddr setups))
             (a (context K setup 64)) (b (context KI setup 64))
             (ra (rows a (crunch-hybrid-run! a +inf.0 max-steps: 300)))
             (rb (rows b (crunch-hybrid-run! b +inf.0 max-steps: 300))))
        (test "interpreted iafrefr driver equals compiled" 0 (count-mismatches ra rb)))))

  ;; the 'float kernel: the compiled drivers reproduce dynamics.sml with
  ;; the floating-point DOPRI5 stepper (the model/fdp/rcl runs of the
  ;; options oracle), and equal the Scheme driver with the same method
  (let ((fmethod (erk-method dopri5 kernel: 'float))
        (KF (models))
        (options (read-all (data-file "dynamics-traj-options.scm"))))
    (test-assert "the float-kernel drivers compile"
                 (crunch-hybrid-link (map (lambda (m) (cons (cdr m) fmethod)) KF) cache-directory: cache))
    (for-each
     (lambda (setup)
       (match setup
         ((name y0 e0 d0 r0 sm)
          (let* ((run (string->symbol (string-append (symbol->string name) "/fdp/rcl")))
                 (lines (map oracle-line->values (cdr (filter (lambda (l) (eq? (car l) run)) options))))
                 (ctx (crunch-hybrid-context-reset!
                       (make-crunch-hybrid-context (cdr (assq name KF)) fmethod capacity: 64)
                       0.0 y0 0.001 e0: e0 d0: d0 r0: r0))
                 (count (crunch-hybrid-run! ctx +inf.0 max-steps: (length lines)))
                 (ours (rows ctx count)))
            (let ((want (length lines)))
              (test (format "~a, float kernel: ~a states recorded" name want) want count))
            (test (format "~a, float kernel: compiled driver reproduces dynamics.sml" name)
                  0 (count-mismatches lines (map record->line ours)))
            (let-values (((step sch) (make-hybrid-integral sm method: fmethod)))
              (let loop ((st (step (make-hybrid-state sm sch 0.0 y0 0.001 e0: e0 d0: d0 r0: r0)))
                         (ours ours) (bad 0))
                (if (null? ours)
                    (test (format "~a, float kernel: compiled driver equals the Scheme driver (cx, controller)" name)
                          0 bad)
                    (let* ((c (hybrid-state-ref sch st 'cst))
                           (want (list (hybrid-state-ref sch st 'x) (hybrid-state-ref sch st 'cx)
                                       (list (controller-state-h c) (controller-state-cst c) (controller-state-r c)
                                             (controller-state-tevent c) (controller-state-accepted? c))))
                           (got (list (car (car ours)) (cadr (car ours)) (list-ref (car ours) 4))))
                      (loop (step st) (cdr ours) (if (equal? want got) bad (+ bad 1)))))))))))
     setups))
  (delete-directory cache #t))
