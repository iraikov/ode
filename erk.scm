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
;;;;   - make-erk-stepper: the general kernel.  Each stage value, the new
;;;;     solution and the error estimate are one linear combination over
;;;;     the nonzero coefficients (vspace-lincomb!), on any vector space.
;;;;
;;;;   - make-rcl-stepper: reproduces, the arithmetic of the
;;;;   continuous steppers in the SML Runge-Kutta library of the salt egg
;;;;   (sml-lib/rk/rk.sml) (common-denominator coefficient lists, sums accumulated from
;;;;   the first nonzero term, scaling by h/d at the end, the dense
;;;;   output summed from the last stage down), so that its results
;;;;   can be compared with that implementation.  It works
;;;;   on f64vectors only.
;;;;
;;;; Dense output uses the tableau's continuous extension when it has
;;;; one, and otherwise cubic Hermite interpolation between (y_n, f_n)
;;;; and (y_n+1, f_n+1).

(module ode-erk

  (stepper? stepper-name stepper-order stepper-embedded-order stepper-dense-order
   stepper-stages stepper-fsal? stepper-vspace
   stepper-step! stepper-accept! stepper-invalidate! stepper-dense!
   stepper-k1 stepper-salt-error!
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

  ;; The last step was accepted: its last stage may be reused (FSAL).
  (define-operation (stepper-accept! st))

  ;; Forget any reusable stage (after a discontinuity or a reset).
  (define-operation (stepper-invalidate! st))

  ;; Dense output of the last step taken: out := u(t0 + theta h), where
  ;; the step went from (t0, y0) to y1 with size h.  Only the Hermite
  ;; fallback of a non-FSAL method evaluates f, once, at the end of the
  ;; step.  Returns the number of right-hand-side evaluations.
  (define-operation (stepper-dense! st theta t0 h y0 y1 out))

  ;; The first-stage derivative f(t, y) of the last step.
  (define-operation (stepper-k1 st))

  ;; rcl kernel only: err := err_i * yscal_i, the scaling rk.sml's core3
  ;; applies (yscal_i = 1/(abstol + reltol |k_s,i| + 1e-30)).
  (define-operation (stepper-salt-error! st err abstol reltol))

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
           (f1-valid #f)
           (k1-valid #f)                   ; ks[0] holds f(t, y) for the next step
           (fsal-pending #f)               ; ks[s-1] must be copied into ks[0]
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
        (let ((nfe 0))
          (cond (fsal-pending
                 (vspace-copy! vs (vector-ref ks 0) (vector-ref ks (fx- s 1)))
                 (set! fsal-pending #f))
                ((not k1-valid)
                 (rhs! t y (vector-ref ks 0))
                 (set! nfe (fx+ nfe 1))))
          (set! k1-valid #t)
          (do ((i 1 (fx+ i 1))) ((fx= i s))
            (let ((terms (vector-ref stage-terms i)))
              (vspace-lincomb! vs ytmp y h (car terms) (cdr terms))
              (rhs! (fp+ t (fp* (f64vector-ref c i) h)) ytmp (vector-ref ks i))
              (set! nfe (fx+ nfe 1))))
          (vspace-lincomb! vs ynew y h (car b-terms) (cdr b-terms))
          (when (and err e-terms)
            (vspace-lincomb! vs err #f h (car e-terms) (cdr e-terms)))
          (set! f1-valid #f)
          nfe))

       ((stepper-accept! self)
        (set! k1-valid #f)
        (when fsal (set! fsal-pending #t)))

       ((stepper-invalidate! self)
        (set! k1-valid #f)
        (set! fsal-pending #f))

       ((stepper-dense! self theta t0 h y0 y1 out)
        (cond ((fp= theta 0.0) (vspace-copy! vs out y0) 0)
              ((and (fp= theta 1.0)) (vspace-copy! vs out y1) 0)
              (dense
               (let-values (((cs sts) (dense-weights theta)))
                 (vspace-lincomb! vs out y0 h cs sts)
                 0))
              (else
               (let* ((nfe 0)
                      (fend (cond (fsal (vector-ref ks (fx- s 1)))
                                  (f1-valid f1)
                                  (else (rhs! (fp+ t0 h) y1 f1)
                                        (set! nfe 1)
                                        (set! f1-valid #t)
                                        f1))))
                 (let-values (((a0 a1 b0 b1) (hermite-coefficients theta)))
                   (vspace-lincomb! vs out #f 1.0 (f64vector a0 a1) (vector y0 y1))
                   (vspace-lincomb! vs out out h (f64vector b0 b1) (vector (vector-ref ks 0) fend)))
                 nfe))))

       ((stepper-salt-error! self err abstol reltol)
        (error 'stepper-salt-error! "only the rcl kernel scales errors as rk.sml does")))))

  ;;;; ------------------------------------------------------------
  ;;;; rk.sml-exact kernel
  ;;;; ------------------------------------------------------------

  ;; RCL rows as (d . ns-f64vector).
  (define (rcl->pair r) (cons (car r) (list->f64vector (cdr r))))

  ;; rk.sml's k_sum on component i: acc starts at 0.0; each nonzero
  ;; numerator n contributes n*k (or k itself when n = 1) as acc := term
  ;; + acc; the result is (h/d) * acc.  Numerator j is paired with stage
  ;; kidx(j).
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
           (fsal (tableau-fsal? tab))
           (vs (make-f64-vspace n))
           (ks (list->vector (map (lambda (i) (make-f64vector n 0.0)) (iota s))))
           (ytmp (make-f64vector n 0.0))
           (f1 (make-f64vector n 0.0))
           (f1-valid #f))
      (unless ws
        (error 'make-rcl-stepper "tableau has no dense output (rk.sml's core3 needs one)"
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

       ;; gen_ks + core3: every stage is evaluated (rk.sml does not reuse
       ;; the last stage), stage i at t + c_i*h with y + k_sum(a_i).
       ((stepper-step! self t y h ynew err)
        (rhs! (fp+ t (fp* (f64vector-ref cs 0) h)) y (vector-ref ks 0))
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
        (set! f1-valid #f)
        s)

       ((stepper-accept! self) #t)
       ((stepper-invalidate! self) #t)

       ;; core3's error: mul(k_sum(h, dl, ks), yscal), with
       ;; yscal = 1/(abstol + reltol*|k_s| + 1e-30), the last stage.
       ((stepper-salt-error! self err abstol reltol)
        (let ((klast (vector-ref ks (fx- s 1))))
          (do ((c 0 (fx+ c 1))) ((fx= c n) err)
            (let ((yscal (fp/ 1.0 (fp+ (fp+ abstol (fp* reltol (fpabs (f64vector-ref klast c))))
                                       1e-30))))
              (f64vector-set! err c (fp* (f64vector-ref err c) yscal))))))

       ;; hinterp / bk_sum: thetas_p = pow(theta, p), p = 1 .. #rows;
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
