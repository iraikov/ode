;;;; tests/crunch-hybrid.scm
;;;;
;;;; Tests for step-scheduler drivers compiled to CRUNCH
;;;; (ode-crunch-hybrid): each runtime helper, compiled, equals its Scheme
;;;; counterpart (ode-hybrid, ode-events) bit for bit; the compiled drivers
;;;; of vdp, iaf and iafrefr reproduce the dynamics.sml trajectories and
;;;; the Scheme driver's states; a resumed run equals one run.  Included
;;;; from run.scm after hybrid.scm and stepper-codegen.scm.

(test-group "CRUNCH runtime of the step-scheduler driver"
  (define (P . parts) (string->symbol (apply string-append "h_" crunch-id-placeholder "_" parts)))
  (define extra-args '((p . f64vector) (fld . f64vector) (d . f64vector) (r . s64vector)
                       (ext . f64vector) (extev . f64vector)))
  (define extra '(p fld d r ext extev))
  ;; models in the kernel ABI of salt: y' = 1 with conditions t - p0 and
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
  (define (stepper-of rhs prefix)
    (receive (forms install)
        (tableau->crunch dopri5 kernel: 'rcl prefix: prefix
                         rhs-call: (lambda (tv y out) `(,rhs ,tv ,y ,@extra ,out))
                         extra-args: extra-args)
      (cons forms install)))
  (define lin-st (stepper-of lin-rhs (string-append "h_" crunch-id-placeholder "_lin")))
  (define vdp-st (stepper-of vdp-rhs (string-append "h_" crunch-id-placeholder "_vdp")))
  (define ks (map (lambda (i) (string->symbol (string-append "k_" (number->string i)))) (iota 7)))
  (define-values (lin-rt lin-rt-forms)
    (crunch-hybrid-runtime (string-append "h_" crunch-id-placeholder "_rl")
                           stepper: (cdr lin-st) stages: 7
                           cond-call: (lambda (tv y e d r out) `(,lin-cond ,tv ,y ,e p fld ,d ,r ext extev ,out))))
  (define-values (vdp-rt vdp-rt-forms)
    (crunch-hybrid-runtime (string-append "h_" crunch-id-placeholder "_rv")
                           stepper: (cdr vdp-st) stages: 7))
  (define (rt names k) (cdr (assq k names)))
  ;; wrappers taking every scalar in a vector
  (define wrapper-forms
    `((define (,(P "tw_controller") es C hv iv)
        (,(rt vdp-rt 'controller) es C (f64vector-ref hv 0) (s64vector-ref iv 0) (s64vector-ref iv 1)
                                  (f64vector-ref hv 1)))
      (define (,(P "tw_update") C iv ev ev2)
        (,(rt vdp-rt 'update-event) C (s64vector-ref iv 0) (s64vector-ref iv 1) ev ev2))
      (define (,(P "tw_adapt") RI C y yout err ,@ks ytmp tvs sc esc ,@extra hv iv out)
        (f64vector-set! out 0
                        (,(rt vdp-rt 'adapt) RI C y yout err ,@ks ytmp tvs sc esc ,@extra
                                             (f64vector-ref hv 0) (f64vector-ref hv 1)
                                             (s64vector-ref iv 0) (s64vector-ref iv 1) (s64vector-ref iv 2)
                                             (f64vector-ref hv 2) (f64vector-ref hv 3) (f64vector-ref hv 4))))
      (define (,(P "tw_detect") R RI sv y e y2 e2 iv yi ,@ks dsc et tv ,@extra)
        (,(rt lin-rt 'detect) R RI (f64vector-ref sv 0) (f64vector-ref sv 1) (f64vector-ref sv 2) y e
                              (f64vector-ref sv 3) (f64vector-ref sv 4) y2 e2 (s64vector-ref iv 0)
                              yi ,@ks dsc et tv ,@extra))
      (define (,(P "tw_subtract") H RI hv iv)
        (s64vector-set! iv 2 (,(rt vdp-rt 'hs-subtract) H RI (s64vector-ref iv 0) (f64vector-ref hv 0)
                                                        (s64vector-ref iv 1))))))
  (define text
    (crunch-module-text
     (append model-forms (car lin-st) (car vdp-st) lin-rt-forms vdp-rt-forms wrapper-forms)
     `((controller . ,(P "tw_controller")) (update . ,(P "tw_update")) (adapt . ,(P "tw_adapt"))
       (detect . ,(P "tw_detect")) (subtract . ,(P "tw_subtract")) (fixthr . ,(rt vdp-rt 'fixthr))
       (lin-step . ,(cdr (assq 'step (cdr lin-st)))) (lin-dense . ,(cdr (assq 'dense (cdr lin-st))))
       (lin-cond . ,lin-cond)
       (vdp-step . ,(cdr (assq 'step (cdr vdp-st)))) (vdp-dense . ,(cdr (assq 'dense (cdr vdp-st))))
       (vdp-salt-error . ,(cdr (assq 'salt-error (cdr vdp-st)))))))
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

  (receive (K compiled?) (crunch-compile-module text cache-directory: cache)
    (define (k name) (cdr (assq name K)))
    (test-assert "the runtime compiles" compiled?)

    ;; salt-controller, accepted and rejected, short and long steps
    (for-each
     (lambda (es h prev)
       (let ((C (make-f64vector 15 0.0)) (st (apply make-controller-state prev)))
         (put-ctl! C 0 st)
         ((k 'controller) es C (f64vector h 0.5) (s64vector 0 1))
         (test (format "salt-controller, error ~a, h ~a" (f64vector->list es) h)
               (ctl->list (salt-controller es h st 0.5)) (slot->list C 1))))
     (list (f64vector 0.3 0.1) (f64vector 4.0 2.0) (f64vector 1e-9 1e-9) (f64vector 1.0000001)
           (f64vector 4.0) (make-f64vector 0))
     '(0.01 0.01 0.2 0.3 1e-17 0.1)
     (list '(#t 0.01 0.0 0.0 +inf.0) '(#t 0.4 0.0 0.0 5.0) '(#t 0.4 0.0 0.0 +inf.0)
           '(#f 0.3 2.0 2.0 1.0) '(#t 0.4 0.0 0.0 +inf.0) '(#t 0.1 0.0 0.0 +inf.0)))

    ;; salt-controller-update-event
    (let ((C (make-f64vector 15 0.0)) (st (make-controller-state #t 0.4 0.1 0.1 7.0))
          (ev (f64vector 1.0 -2.0 0.5)) (ev2 (f64vector 0.25 -1.0 0.75)))
      (put-ctl! C 2 st)
      ((k 'update) C (s64vector 2 0) ev ev2)
      (test "salt-controller-update-event" (ctl->list (salt-controller-update-event st ev ev2))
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
                                             (salt-error . ,(k 'vdp-salt-error)))
                                    2 kernel: 'rcl extra: (lambda () (list p p e0 r0 p p))))
           (m (make-hybrid-model n: 2 rhs!: (lambda (t y d r yd) #f)))
           (eng (make-salt-engine m dopri5 stepper: st))
           (adapt (cdr (assq 'adapt-step! (engine-prims eng)))))
      (for-each
       (lambda (y0 h0)
         (let ((C (make-f64vector 15 0.0)) (RI (make-s64vector 5 0))
               (yc (make-f64vector 2 0.0)) (ys (make-f64vector 2 0.0)) (out (make-f64vector 1 0.0)))
           (put-ctl! C 0 cst)
           ((k 'adapt) RI C y0 yc (make-f64vector 2 0.0) (car vks) (cadr vks) (caddr vks) (cadddr vks)
                       (list-ref vks 4) (list-ref vks 5) (list-ref vks 6)
                       (make-f64vector 2 0.0) (make-f64vector 1 0.0) (make-f64vector 4 0.0) (make-f64vector 2 0.0)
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
           (apply (k 'detect) R RI (f64vector 0.0 0.0 h x2 0.0) y e y2 e2 (s64vector excl) yic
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
  (define (P . parts) (string->symbol (apply string-append "d_" crunch-id-placeholder "_" parts)))
  (define extra-args '((p . f64vector) (fld . f64vector) (d . f64vector) (r . s64vector)
                       (ext . f64vector) (extev . f64vector)))
  (define kt '(f64vector f64vector f64vector f64vector f64vector s64vector f64vector f64vector))
  (define gte (P "gte"))
  ;; vdp, iaf and iafrefr of tests/hybrid.scm in the kernel ABI of salt,
  ;; with the same operations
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
  (define (call k) (lambda (tv y e d r out) `(,(P k) ,tv ,y ,e p fld ,d ,r ext extev ,out)))
  ;; (name rhs scheduler cond pos neg dsc regime)
  (define specs
    `((vdp "vdp_rhs" ,(make-flat-step-scheduler) #f #f #f #f #f)
      (iaf "iaf_rhs" ,(make-phase-cycle-scheduler) "iaf_cond" "iaf_pos" "copy_neg" #f #f)
      (iafrefr "refr_rhs" ,(make-phase-cycle-scheduler has-regime?: #t) "refr_cond" "iaf_pos" "copy_neg"
               "refr_dsc" "refr_regime")))
  (define parts
    (map (lambda (spec)
           (match spec
             ((name rhs sch cnd pos neg dsc reg)
              (let ((prefix (string-append "d_" crunch-id-placeholder "_" (symbol->string name))))
                (receive (st-forms st-names)
                    (tableau->crunch dopri5 kernel: 'rcl prefix: prefix
                                     rhs-call: (lambda (tv y out) `(,(P rhs) ,tv ,y p fld d r ext extev ,out))
                                     extra-args: extra-args)
                  (receive (run forms)
                      (step-scheduler->crunch sch prefix stepper: st-names stages: 7
                                              cond-call: (and cnd (call cnd)) pos-call: (and pos (call pos))
                                              neg-call: (and neg (call neg))
                                              dsc-call: (and dsc (lambda (tv y e d out) `(,(P dsc) ,tv ,y ,e ,d p fld ,out)))
                                              regime-call: (and reg (lambda (e r out) `(,(P reg) ,e ,r ,out))))
                    (list name (append st-forms forms) run)))))))
         specs))
  (define text (crunch-module-text (append model-forms (append-map cadr parts))
                                   (map (lambda (part) (cons (car part) (caddr part))) parts)))
  (define cache (create-temporary-directory))
  ;; (model n nev nd nr y0 e0 d0 r0 scheme-model)
  (define setups
    (list (list 'vdp 2 0 0 0 (f64vector -0.25 1.0) #f #f #f vdp-model)
          (list 'iaf 1 1 0 0 (f64vector -65.0) (f64vector -inf.0) #f #f iaf-model)
          (list 'iafrefr 1 2 1 2 (f64vector -65.0) (f64vector -inf.0 -inf.0) (f64vector 0.0) (vector #t #f)
                iafrefr-model)))
  (define (context K setup capacity)
    (match setup
      ((name n nev nd nr y0 e0 d0 r0 m)
       (crunch-hybrid-context-reset!
        (make-crunch-hybrid-context (cdr (assq name K)) n nev: nev nd: nd nr: nr stages: 7
                                    phase-cycle?: (not (eq? name 'vdp)) capacity: capacity)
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

  (receive (K compiled?) (crunch-compile-module text cache-directory: cache)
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
         (let-values (((step sch) (make-hybrid-integral (list-ref setup 9) tab: dopri5)))
           (let loop ((st (step (make-hybrid-state (list-ref setup 9) sch 0.0 (list-ref setup 5) 0.001
                                                   e0: (list-ref setup 6) d0: (list-ref setup 7)
                                                   r0: (list-ref setup 8))))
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

    ;; the interpreted module computes the same
    (receive (KI c2) (crunch-compile-module text backend: 'interpreted)
      (let* ((setup (caddr setups))
             (a (context K setup 64)) (b (context KI setup 64))
             (ra (rows a (crunch-hybrid-run! a +inf.0 max-steps: 300)))
             (rb (rows b (crunch-hybrid-run! b +inf.0 max-steps: 300))))
        (test "interpreted iafrefr driver equals compiled" 0 (count-mismatches ra rb)))))
  (delete-directory cache #t))
