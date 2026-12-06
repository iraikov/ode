;;;; erk.scm
;;;;
;;;; Explicit Runge-Kutta steppers built from Butcher tableaus.
;;;;
;;;; A stepper takes one step of an explicit method given by a tableau
;;;; (see ode-tableau): from (t, y) with step size h it computes the
;;;; stages k_1 ... k_s, the new solution y_new = y + h sum_i b_i k_i, and,
;;;; when the tableau has embedded weights, the error estimate
;;;; err = h sum_i (b_i - bh_i) k_i.  It also evaluates the dense output
;;;; of the last step at any theta in [0, 1].
;;;;
;;;; A stepper is made for one right-hand side f, (lambda (t y ydot) ...)
;;;; writing f(t, y) into ydot, and evaluates only that f.
;;;;
;;;; Steppers do not choose step sizes or decide acceptance; the solver
;;;; driver does that, and tells the stepper when a step was accepted, so
;;;; that a method with the first-same-as-last property (FSAL) can reuse
;;;; its last stage as the first stage of the next step.  The last stage
;;;; is copied into the first at the start of the next step rather than
;;;; when the step is accepted, so the stages, and with them the dense
;;;; output of the last step, stay valid until the next step begins.
;;;;
;;;; Two kernels share this protocol:
;;;;
;;;;   - make-erk-stepper: the floating-point ('float) kernel.  Each stage
;;;;     value, the new solution and the error estimate are one linear
;;;;     combination over the nonzero coefficients, each rounded to a
;;;;     flonum (vspace-lincomb!), on any vector space.
;;;;
;;;;   - make-rcl-stepper: the rational coefficient list (RCL) kernel.
;;;;     Each row of coefficients is a common denominator d and a list of
;;;;     numerators; a sum is accumulated from its first nonzero term and
;;;;     scaled by h/d at the end, and the dense output is summed from the
;;;;     last stage down.  It works on f64vectors only, and needs a
;;;;     tableau with a continuous extension.  Its last stage is reused
;;;;     as the next first stage when the coefficient list of the last
;;;;     row of A is that of b (summed in stage order).
;;;;
;;;; Both kernels reuse stages through the stepper cache: the first stage
;;;; on a retry from the same point, and the last stage of a
;;;; first-same-as-last method after stepper-accept!.
;;;;
;;;; On f64vectors, both kernels can scale their error estimate per
;;;; component by the last stage (stepper-scale-error!).
;;;;
;;;; Dense output uses the tableau's continuous extension when it has
;;;; one, and otherwise cubic Hermite interpolation between (y_n, f_n)
;;;; and (y_n+1, f_n+1).

(module ode-erk

  (stepper? stepper-name stepper-order stepper-embedded-order stepper-dense-order
   stepper-stages stepper-fsal? stepper-vspace
   stepper-step! stepper-accept! stepper-invalidate! stepper-dense!
   stepper-k1 stepper-scale-error! scale-error-by-stage! stepper-state stepper-set-state!
   stepper-cache? make-stepper-cache stepper-cache-k1-valid? stepper-cache-fsal-pending?
   stepper-cache-f1-valid? stepper-cache-f1-valid-set!
   stepper-cache-first-stage! stepper-cache-accept! stepper-cache-invalidate!
   stepper-cache-snapshot stepper-cache-restore!
   stepper-snapshot? stepper-snapshot-k1-valid? stepper-snapshot-fsal-pending?
   stepper-snapshot-f1-valid?
   make-erk-stepper make-rcl-stepper)

  (import (scheme base) (chicken base) (chicken flonum) (chicken fixnum)
          srfi-1 srfi-4 yasos ode-vspace ode-tableau)

  ;;;; ------------------------------------------------------------
  ;;;; Protocol
  ;;;; ------------------------------------------------------------

  (define-predicate stepper?)
  (define-operation (stepper-name st))
  (define-operation (stepper-order st))
  ;; Order of the embedded solution, or #f.
  (define-operation (stepper-embedded-order st))
  ;; Uniform order of the dense output (3 for the Hermite fallback).
  (define-operation (stepper-dense-order st))
  (define-operation (stepper-stages st))
  (define-operation (stepper-fsal? st))
  (define-operation (stepper-vspace st))

  ;; One step from (t, y) with step h: writes the new solution into ynew
  ;; and, if err is not #f and the method has an embedding, the error
  ;; estimate into err.  Returns the number of right-hand-side
  ;; evaluations.
  (define-operation (stepper-step! st t y h ynew err))

  ;; The last step was accepted: its last stage may be reused (FSAL).  A
  ;; stepper that reuses no stage need not handle it.
  (define-operation (stepper-accept! st) #t)

  ;; Forget any reusable stage (after a discontinuity or a reset).  A
  ;; stepper that reuses no stage need not handle it.
  (define-operation (stepper-invalidate! st) #t)

  ;; Dense output of the last step taken: out := u(t0 + theta h), where
  ;; the step went from (t0, y0) to y1 with size h.  Only the Hermite
  ;; fallback of a non-FSAL method evaluates f, once, at the end of the
  ;; step.  Returns the number of right-hand-side evaluations.
  (define-operation (stepper-dense! st theta t0 h y0 y1 out))

  ;; The first-stage derivative f(t, y) of the last step.
  (define-operation (stepper-k1 st))

  ;; A copy of what the next step and dense output reuse from earlier
  ;; steps (a stepper-snapshot), which later steps do not change.  The
  ;; stages of the last step are not part of it: dense output of the step
  ;; before a snapshot is not available after stepper-set-state!.
  (define-operation (stepper-state st))

  ;; Replaces the reusable state with that of snapshot, taken from a
  ;; stepper of the same method and dimension.
  (define-operation (stepper-set-state! st snapshot))

  ;; Scales the error estimate of the last step in place by its last
  ;; stage k_s (scale-error-by-stage!).  Returns err.  Only for steppers
  ;; on f64vectors.
  (define-operation (stepper-scale-error! st err abstol reltol))

  ;; err_i := err_i * yscal_i with yscal_i = 1/(abstol + reltol |k_i| + 1e-30),
  ;; for f64vectors err and k.  Returns err.
  (define (scale-error-by-stage! err k abstol reltol)
    (let ((n (f64vector-length err)))
      (do ((c 0 (fx+ c 1))) ((fx= c n) err)
        (let ((yscal (fp/ 1.0 (fp+ (fp+ abstol (fp* reltol (fpabs (f64vector-ref k c)))) 1e-30))))
          (f64vector-set! err c (fp* (f64vector-ref err c) yscal))))))

  ;;;; ------------------------------------------------------------
  ;;;; Stepper cache
  ;;;; ------------------------------------------------------------

  ;; What a stepper reuses from earlier steps:
  ;;   k1-valid?     k_1 already holds f(t, y) for the next step
  ;;   fsal-pending? the last stage must be copied into k_1 before the
  ;;                 next step (first-same-as-last methods)
  ;;   f1-valid?     f at the end of the last step has been evaluated,
  ;;                 for the cubic Hermite dense output
  (define-record-type stepper-cache
    (make-stepper-cache k1-valid? fsal-pending? f1-valid?)
    stepper-cache?
    (k1-valid? stepper-cache-k1-valid? stepper-cache-k1-valid-set!)
    (fsal-pending? stepper-cache-fsal-pending? stepper-cache-fsal-pending-set!)
    (f1-valid? stepper-cache-f1-valid? stepper-cache-f1-valid-set!))

  ;; How the step about to be taken obtains k_1: 'copy (from the last
  ;; stage of the previous step), 'reuse, or 'evaluate.  Records that k_1
  ;; is valid after this step, and that f at its end is not known yet.
  (define (stepper-cache-first-stage! c)
    (let ((how (cond ((stepper-cache-fsal-pending? c) 'copy)
                     ((stepper-cache-k1-valid? c) 'reuse)
                     (else 'evaluate))))
      (stepper-cache-fsal-pending-set! c #f)
      (stepper-cache-k1-valid-set! c #t)
      (stepper-cache-f1-valid-set! c #f)
      how))

  ;; The last step was accepted: k_1 of the next step starts at a new
  ;; point; for a first-same-as-last method it is the last stage.
  (define (stepper-cache-accept! c fsal?)
    (stepper-cache-k1-valid-set! c #f)
    (when fsal? (stepper-cache-fsal-pending-set! c #t)))

  ;; Forget every reusable stage.
  (define (stepper-cache-invalidate! c)
    (stepper-cache-k1-valid-set! c #f)
    (stepper-cache-fsal-pending-set! c #f))

  ;; A stepper's reusable state: the cache flags, and copies of k_1, of
  ;; the last stage, and of f at the end of the last step, each #f when
  ;; the flags say it is not reused.
  (define-record-type stepper-snapshot
    (make-stepper-snapshot k1-valid? fsal-pending? f1-valid? k1 klast f1)
    stepper-snapshot?
    (k1-valid? stepper-snapshot-k1-valid?) (fsal-pending? stepper-snapshot-fsal-pending?)
    (f1-valid? stepper-snapshot-f1-valid?)
    (k1 stepper-snapshot-k1) (klast stepper-snapshot-klast) (f1 stepper-snapshot-f1))

  ;; A snapshot of cache c, copying the vectors k1, klast and f1 with
  ;; (copy v) where the flags say they are reused.
  (define (stepper-cache-snapshot c copy k1 klast f1)
    (make-stepper-snapshot (stepper-cache-k1-valid? c) (stepper-cache-fsal-pending? c)
                           (stepper-cache-f1-valid? c)
                           (and (stepper-cache-k1-valid? c) (copy k1))
                           (and (stepper-cache-fsal-pending? c) (copy klast))
                           (and (stepper-cache-f1-valid? c) f1 (copy f1))))

  ;; Restores cache c and the vectors k1, klast and f1 from snapshot,
  ;; with (copy-into! dst src).
  (define (stepper-cache-restore! c snapshot copy-into! k1 klast f1)
    (unless (stepper-snapshot? snapshot)
      (error 'stepper-set-state! "not a stepper snapshot" snapshot))
    (stepper-cache-k1-valid-set! c (stepper-snapshot-k1-valid? snapshot))
    (stepper-cache-fsal-pending-set! c (stepper-snapshot-fsal-pending? snapshot))
    (stepper-cache-f1-valid-set! c (and f1 (stepper-snapshot-f1-valid? snapshot)))
    (when (stepper-snapshot-k1 snapshot) (copy-into! k1 (stepper-snapshot-k1 snapshot)))
    (when (stepper-snapshot-klast snapshot) (copy-into! klast (stepper-snapshot-klast snapshot)))
    (when (and f1 (stepper-snapshot-f1 snapshot)) (copy-into! f1 (stepper-snapshot-f1 snapshot))))

  ;;;; ------------------------------------------------------------
  ;;;; Shared helpers
  ;;;; ------------------------------------------------------------

  (define (require-explicit who tab)
    (unless (tableau-explicit? tab)
      (error who "tableau is not explicit" (tableau-name tab))))

  ;; Nonzero entries of a flonum row restricted to indices below `limit`,
  ;; as (values coefficient-f64vector index-list).
  (define (nonzero-terms row limit)
    (let loop ((j 0) (cs '()) (js '()))
      (if (fx= j limit)
          (values (list->f64vector (reverse cs)) (reverse js))
          (let ((a (f64vector-ref row j)))
            (if (fp= a 0.0)
                (loop (fx+ j 1) cs js)
                (loop (fx+ j 1) (cons a cs) (cons j js)))))))

  (define (select-states ks js)
    (list->vector (map (lambda (j) (vector-ref ks j)) js)))

  ;; Coefficients of the cubic Hermite interpolant at theta, as
  ;; (values c-y0 c-y1 c-f0 c-f1) with u = c-y0 y0 + c-y1 y1 + h (c-f0 f0 + c-f1 f1).
  (define (hermite-coefficients theta)
    (let* ((t2 (fp* theta theta)) (t3 (fp* t2 theta))
           (h01 (fp- (fp* 3.0 t2) (fp* 2.0 t3))))
      (values (fp- 1.0 h01) h01
              (fp+ (fp- t3 (fp* 2.0 t2)) theta)
              (fp- t3 t2))))

  ;;;; ------------------------------------------------------------
  ;;;; General kernel
  ;;;; ------------------------------------------------------------

  ;; Build a stepper for an explicit tableau over the vector space vs,
  ;; for the right-hand side rhs!.
  (define (make-erk-stepper tab vs rhs!)
    (require-explicit 'make-erk-stepper tab)
    (let* ((f (tableau->f64 tab))
           (s (tableau-stages tab))
           (c (f64-tableau-c f))
           (fsal (tableau-fsal? tab))
           (ks (list->vector (map (lambda (i) (vspace-new vs)) (iota s))))
           (ytmp (vspace-new vs))
           (f1 (vspace-new vs))            ; f at the end of the step (Hermite, non-FSAL)
           (cache (make-stepper-cache #f #f #f))
           ;; Per stage: coefficients and states of the nonzero a_ij.
           (stage-terms
            (list->vector
             (map (lambda (i)
                    (let-values (((cs js) (nonzero-terms (vector-ref (f64-tableau-A f) i) i)))
                      (cons cs (select-states ks js))))
                  (iota s))))
           (b-terms (let-values (((cs js) (nonzero-terms (f64-tableau-b f) s)))
                      (cons cs (select-states ks js))))
           (e-terms (and (f64-tableau-e f)
                         (let-values (((cs js) (nonzero-terms (f64-tableau-e f) s)))
                           (cons cs (select-states ks js)))))
           (dense (f64-tableau-dense f))
           (dense-q (and dense (f64vector-length (vector-ref dense 0)))))

      ;; b_i(theta) = sum_p W_ip theta^p, nonzero weights only.
      (define (dense-weights theta)
        (let loop ((i 0) (cs '()) (sts '()))
          (if (fx= i s)
              (values (list->f64vector (reverse cs)) (list->vector (reverse sts)))
              (let* ((row (vector-ref dense i))
                     (w (let p-loop ((p 0) (tp theta) (acc 0.0))
                          (if (fx= p dense-q)
                              acc
                              (p-loop (fx+ p 1) (fp* tp theta)
                                      (fp+ acc (fp* (f64vector-ref row p) tp)))))))
                (if (fp= w 0.0)
                    (loop (fx+ i 1) cs sts)
                    (loop (fx+ i 1) (cons w cs) (cons (vector-ref ks i) sts)))))))

      (object
       ((stepper? self) #t)
       ((stepper-name self) (tableau-name tab))
       ((stepper-order self) (tableau-order tab))
       ((stepper-embedded-order self) (and e-terms (tableau-embedded-order tab)))
       ((stepper-dense-order self) (if dense (tableau-dense-order tab) 3))
       ((stepper-stages self) s)
       ((stepper-fsal? self) fsal)
       ((stepper-vspace self) vs)
       ((stepper-k1 self) (vector-ref ks 0))

       ((stepper-step! self t y h ynew err)
        (let ((first (case (stepper-cache-first-stage! cache)
                       ((copy) (vspace-copy! vs (vector-ref ks 0) (vector-ref ks (fx- s 1))) 0)
                       ((reuse) 0)
                       (else (rhs! t y (vector-ref ks 0)) 1))))
          (do ((i 1 (fx+ i 1))) ((fx= i s))
            (let ((terms (vector-ref stage-terms i)))
              (vspace-lincomb! vs ytmp y h (car terms) (cdr terms))
              (rhs! (fp+ t (fp* (f64vector-ref c i) h)) ytmp (vector-ref ks i))))
          (vspace-lincomb! vs ynew y h (car b-terms) (cdr b-terms))
          (when (and err e-terms)
            (vspace-lincomb! vs err #f h (car e-terms) (cdr e-terms)))
          (fx+ first (fx- s 1))))

       ((stepper-accept! self) (stepper-cache-accept! cache fsal))
       ((stepper-invalidate! self) (stepper-cache-invalidate! cache))

       ((stepper-state self)
        (stepper-cache-snapshot cache (lambda (v) (let ((w (vspace-new vs))) (vspace-copy! vs w v) w))
                                (vector-ref ks 0) (vector-ref ks (fx- s 1)) f1))
       ((stepper-set-state! self snapshot)
        (stepper-cache-restore! cache snapshot (lambda (dst src) (vspace-copy! vs dst src))
                                (vector-ref ks 0) (vector-ref ks (fx- s 1)) f1))

       ((stepper-dense! self theta t0 h y0 y1 out)
        (cond ((fp= theta 0.0) (vspace-copy! vs out y0) 0)
              ((and (fp= theta 1.0)) (vspace-copy! vs out y1) 0)
              (dense
               (let-values (((cs sts) (dense-weights theta)))
                 (vspace-lincomb! vs out y0 h cs sts)
                 0))
              (else
               ;; f at the end of the step: the last stage (FSAL), or one
               ;; evaluation, kept for the other output points of this step
               (let ((nfe (cond ((or fsal (stepper-cache-f1-valid? cache)) 0)
                                (else (rhs! (fp+ t0 h) y1 f1)
                                      (stepper-cache-f1-valid-set! cache #t)
                                      1)))
                     (fend (if fsal (vector-ref ks (fx- s 1)) f1)))
                 (let-values (((a0 a1 b0 b1) (hermite-coefficients theta)))
                   (vspace-lincomb! vs out #f 1.0 (f64vector a0 a1) (vector y0 y1))
                   (vspace-lincomb! vs out out h (f64vector b0 b1) (vector (vector-ref ks 0) fend)))
                 nfe))))

       ((stepper-scale-error! self err abstol reltol)
        (let ((klast (vector-ref ks (fx- s 1))))
          (unless (and (f64vector? err) (f64vector? klast))
            (error 'stepper-scale-error! "the error estimate is scaled only on f64vectors"))
          (scale-error-by-stage! err klast abstol reltol))))))

  ;;;; ------------------------------------------------------------
  ;;;; Rational coefficient list kernel
  ;;;; ------------------------------------------------------------

  (define (f64vector-copy v) (list->f64vector (f64vector->list v)))
  (define (f64vector-copy-into! dst src)
    (do ((i 0 (fx+ i 1))) ((fx= i (f64vector-length src)))
      (f64vector-set! dst i (f64vector-ref src i))))

  ;; RCL rows as (d . ns-f64vector).
  (define (rcl->pair r) (cons (car r) (list->f64vector (cdr r))))

  ;; The weighted sum of stages on component i for one RCL row (d . ns):
  ;; acc starts at 0.0; each nonzero numerator n contributes n*k (or k
  ;; itself when n = 1) as acc := term + acc; the result is (h/d) * acc.
  ;; Numerator j is paired with stage kidx(j).
  (define (rcl-ksum h d ns ks i kidx)
    (let ((m (f64vector-length ns)))
      (let loop ((j 0) (acc 0.0))
        (if (fx= j m)
            (fp* (fp/ h d) acc)
            (let ((n (f64vector-ref ns j))
                  (k (f64vector-ref (vector-ref ks (kidx j)) i)))
              (cond ((fp= n 0.0) (loop (fx+ j 1) acc))
                    ((fp= n 1.0) (loop (fx+ j 1) (fp+ k acc)))
                    (else (loop (fx+ j 1) (fp+ (fp* n k) acc)))))))))

  (define (identity-index j) j)

  ;; tab: an explicit tableau with dense output; n: dimension; rhs!: the
  ;; right-hand side.
  ;; stage-order: 'forward pairs a_ij with stage j, as the method
  ;; defines; 'reverse pairs row i of A with the stages taken in reverse
  ;; order (a_i1 with k_(i-1), a_i2 with k_(i-2), ...), reproducing
  ;; steppers that hold the stages computed so far newest first.  The
  ;; b-sum, error estimate and dense output always use stage order.
  (define (make-rcl-stepper tab n rhs! #!key (stage-order 'forward))
    (require-explicit 'make-rcl-stepper tab)
    (unless (memq stage-order '(forward reverse))
      (error 'make-rcl-stepper "stage-order must be 'forward or 'reverse" stage-order))
    (let* ((r (tableau->rcl tab))
           (s (tableau-stages tab))
           (cs (list->f64vector (rcl-tableau-cs r)))
           (as (list->vector (map rcl->pair (rcl-tableau-as r))))
           (bs (rcl->pair (rcl-tableau-bs r)))
           (ds (and (rcl-tableau-ds r) (rcl->pair (rcl-tableau-ds r))))
           (ws (and (rcl-tableau-ws r) (list->vector (map rcl->pair (rcl-tableau-ws r)))))
           ;; the last stage is f at the new solution only when its row is
           ;; summed exactly as the new solution is: the same coefficient
           ;; list, in stage order
           (fsal (and (tableau-fsal? tab) (eq? stage-order 'forward)
                      (equal? (vector-ref as (fx- s 1)) bs)))
           (vs (make-f64-vspace n))
           (ks (list->vector (map (lambda (i) (make-f64vector n 0.0)) (iota s))))
           (ytmp (make-f64vector n 0.0))
           (cache (make-stepper-cache #f #f #f)))
      (unless ws
        (error 'make-rcl-stepper "the rcl kernel needs a tableau with a continuous extension"
               (tableau-name tab)))
      (object
       ((stepper? self) #t)
       ((stepper-name self) (tableau-name tab))
       ((stepper-order self) (tableau-order tab))
       ((stepper-embedded-order self) (and ds (tableau-embedded-order tab)))
       ((stepper-dense-order self) (tableau-dense-order tab))
       ((stepper-stages self) s)
       ((stepper-fsal? self) fsal)
       ((stepper-vspace self) vs)
       ((stepper-k1 self) (vector-ref ks 0))

       ;; Stage i at t + c_i*h with y + the sum of row a_i.  The first
       ;; stage is copied from the last one after an accepted step of a
       ;; first-same-as-last method, kept on a retry, and evaluated
       ;; otherwise (the stepper cache).
       ((stepper-step! self t y h ynew err)
        (define how (stepper-cache-first-stage! cache))
        (case how
          ((copy) (f64vector-copy-into! (vector-ref ks 0) (vector-ref ks (fx- s 1))))
          ((reuse) #t)
          (else (rhs! (fp+ t (fp* (f64vector-ref cs 0) h)) y (vector-ref ks 0))))
        (do ((i 1 (fx+ i 1))) ((fx= i s))
          (let* ((row (vector-ref as i)) (d (car row)) (ns (cdr row)))
            (let ((kidx (if (eq? stage-order 'reverse)
                            (lambda (j) (fx- (fx- i 1) j))
                            identity-index)))
              (do ((c 0 (fx+ c 1))) ((fx= c n))
                (f64vector-set! ytmp c (fp+ (f64vector-ref y c) (rcl-ksum h d ns ks c kidx)))))
            (rhs! (fp+ t (fp* (f64vector-ref cs i) h)) ytmp (vector-ref ks i))))
        (do ((c 0 (fx+ c 1))) ((fx= c n))
          (f64vector-set! ynew c (fp+ (f64vector-ref y c) (rcl-ksum h (car bs) (cdr bs) ks c identity-index))))
        (when (and err ds)
          (do ((c 0 (fx+ c 1))) ((fx= c n))
            (f64vector-set! err c (rcl-ksum h (car ds) (cdr ds) ks c identity-index))))
        (if (eq? how 'evaluate) s (fx- s 1)))

       ((stepper-accept! self) (stepper-cache-accept! cache fsal))
       ((stepper-invalidate! self) (stepper-cache-invalidate! cache))
       ((stepper-state self)
        (stepper-cache-snapshot cache f64vector-copy (vector-ref ks 0) (vector-ref ks (fx- s 1)) #f))
       ((stepper-set-state! self snapshot)
        (stepper-cache-restore! cache snapshot f64vector-copy-into! (vector-ref ks 0) (vector-ref ks (fx- s 1)) #f))

       ;; err (the sum of the error row) times yscal per component.
       ((stepper-scale-error! self err abstol reltol)
        (scale-error-by-stage! err (vector-ref ks (fx- s 1)) abstol reltol))

       ;; Dense output: thetas_p = pow(theta, p), p = 1 .. #rows;
       ;; per stage bsum = sum_p n_p theta_p accumulated from 0.0; the
       ;; stage term is (h/d) * (bsum * k) (or (h/d) * k when bsum = 1,
       ;; skipped when bsum = 0); terms are summed from the last stage
       ;; down; out = y0 + sum.  theta <= 0 copies y0.
       ((stepper-dense! self theta t0 h y0 y1 out)
        (if (fp<= theta 0.0)
            (begin (vspace-copy! vs out y0) 0)
            (let* ((rows (vector-length ws))
                   (thetas (list->f64vector
                            (map (lambda (p) (fpexpt theta (inexact (fx+ p 1)))) (iota rows))))
                   (bsums (map (lambda (r)
                                 (let* ((ns (cdr (vector-ref ws r))) (m (f64vector-length ns)))
                                   (let loop ((p 0) (acc 0.0))
                                     (if (fx= p m)
                                         acc
                                         (loop (fx+ p 1)
                                               (fp+ (fp* (f64vector-ref ns p) (f64vector-ref thetas p)) acc))))))
                               (iota rows)))
                   ;; stages with a nonzero term, last first
                   (terms (reverse (filter (lambda (rb) (not (fp= (cdr rb) 0.0)))
                                           (map cons (iota rows) bsums)))))
              (do ((c 0 (fx+ c 1))) ((fx= c n))
                (let* ((term (lambda (rb)
                               (let* ((r (car rb)) (bsum (cdr rb))
                                      (k (f64vector-ref (vector-ref ks r) c))
                                      (bk (if (fp= bsum 1.0) k (fp* bsum k))))
                                 (fp* (fp/ h (car (vector-ref ws r))) bk))))
                       (acc (if (null? (cdr terms))
                                (term (car terms))
                                (fold (lambda (rb acc) (fp+ (term rb) acc))
                                      (fp+ (term (car terms)) (term (cadr terms)))
                                      (cddr terms)))))
                  (f64vector-set! out c (fp+ (f64vector-ref y0 c) acc))))
              0))))))

) ; end module ode-erk
