;;;; events.scm
;;;;
;;;; Event detection primitives for hybrid simulation: tolerant
;;;; comparisons, compensated time summation, classification of
;;;; threshold crossings over a step, location of a crossing on a step's
;;;; interpolant, and root finders.
;;;;
;;;; The classification and location procedures follow the runtime of
;;;; salt's SML backend (sml-lib/dynamics) operation by operation, so
;;;; that a driver built on them reproduces that runtime's results
;;;; exactly.  A threshold condition is a real number; a crossing is a
;;;; change of sign from negative to non-negative over a step.  Values
;;;; within float-eps of zero are treated as zero (fixthr!).
;;;;
;;;; Root finders share the calling convention (finder f a b tol) and
;;;; return a point of [a, b] where f is within tol of zero:
;;;;
;;;;   brent      Brent's method (inverse quadratic interpolation,
;;;;              secant and bisection steps), as in salt's
;;;;              sml-lib/findroot.
;;;;   illinois   regula falsi with the Illinois modification.
;;;;
;;;; An event locator (make-event-locator) finds, for a general solver,
;;;; the conditions that change over an interval and the earliest time at
;;;; which they do.  Each condition has a direction (+1 rising, -1
;;;; falling, 0 either) and a kind: 'real conditions cross zero and are
;;;; located by root finding; 'boolean conditions (true when positive)
;;;; fire at the end of the first interval over which they become true.

(module ode-events

  (float-eps fpeq fpgt fplt signal-gt signal-gte signal-lt signal-lte csum
   real-sign
   crossing crossing? Near Mid Far crossing-index crossing-kind
   thr2 fixthr-s fixthr! resthr! posdetect rootval
   brent secant bisection illinois
   event-locator? make-event-locator locator-scan locator-refine locator-count)

  (import (scheme base) (chicken base) (chicken flonum) (chicken fixnum)
          srfi-1 srfi-4 datatype matchable yasos)

  ;;;; ------------------------------------------------------------
  ;;;; Tolerant comparisons and compensated summation
  ;;;; ------------------------------------------------------------

  (define float-eps 1e-15)

  ;; a = b within a relative tolerance eps of the smaller magnitude.
  (define (fpeq a b eps)
    (let ((aa (fpabs a)) (ba (fpabs b)))
      (fp<= (fpabs (fp- a b)) (fp* (if (fp> aa ba) ba aa) eps))))

  ;; a > b by more than eps times the larger magnitude.
  (define (fpgt a b eps)
    (let ((aa (fpabs a)) (ba (fpabs b)))
      (fp> (fp- a b) (fp* (if (fp< aa ba) ba aa) eps))))

  ;; a < b by more than eps times the larger magnitude.
  (define (fplt a b eps)
    (let ((aa (fpabs a)) (ba (fpabs b)))
      (fp> (fp- b a) (fp* (if (fp< aa ba) ba aa) eps))))

  (define (signal-gt a b) (fpgt a b float-eps))
  (define (signal-gte a b) (or (fpeq a b float-eps) (fpgt a b float-eps)))
  (define (signal-lt a b) (fplt a b float-eps))
  (define (signal-lte a b) (or (fpeq a b float-eps) (fplt a b float-eps)))

  ;; Advances time x (with compensation term cx) by h; returns
  ;; (values x' cx').
  (define (csum x cx h)
    (let* ((dx (fp+ h cx))
           (x1 (fp+ x dx))
           (cx1 (fp+ (fp- x x1) dx)))
      (values x1 cx1)))

  ;; -1, 0 or 1; both zeros have sign 0.
  (define (real-sign v)
    (cond ((fp> v 0.0) 1) ((fp< v 0.0) -1) (else 0)))

  ;;;; ------------------------------------------------------------
  ;;;; Crossing classification
  ;;;; ------------------------------------------------------------

  ;; Where a crossing of threshold i lies in a step: at its start
  ;; (Near), strictly inside (Mid), or at its end (Far).
  (define-datatype crossing crossing?
    (Near (i fixnum?))
    (Mid  (i fixnum?))
    (Far  (i fixnum?)))

  (define (crossing-index c)
    (cases crossing c (Near (i) i) (Mid (i) i) (Far (i) i)))

  (define (crossing-kind c)
    (cases crossing c (Near (i) 'near) (Mid (i) 'mid) (Far (i) 'far)))

  ;; Classifies threshold i from its values v1 at the step's start and
  ;; v2 at its end; #f when there is no rising crossing.  A start value
  ;; within float-eps of zero counts as a crossing at the start.
  (define (thr2 i v1 v2)
    (let ((s1 (real-sign v1)) (s2 (real-sign v2)))
      (cond ((and (fx= s1 -1) (fx= s2 1))
             (if (fp> (fpabs v1) float-eps) (Mid i) (Near i)))
            ((and (fx= s1 -1) (fx= s2 0)) (Far i))
            ((and (fx= s1 0) (fx= s2 1)) (Near i))
            (else #f))))

  (define (fixthr-s v) (if (fp> (fpabs v) float-eps) v 0.0))

  ;; Sets every element of v within float-eps of zero to zero; returns v.
  (define (fixthr! v)
    (let ((n (f64vector-length v)))
      (do ((i 0 (fx+ i 1))) ((fx= i n) v)
        (let ((x (f64vector-ref v i)))
          (unless (fp> (fpabs x) float-eps) (f64vector-set! v i 0.0))))))

  ;; Sets element i of v to zero; returns v.
  (define (resthr! v i) (f64vector-set! v i 0.0) v)

  ;; The crossings of all thresholds over a step from time x (values e)
  ;; to time x2 (values e2), as a list of (crossing v1 v2), highest
  ;; index first.  excl is #f or an index to ignore.  Without excl, a
  ;; step that does not advance time (x2 not above x) has no crossings.
  (define (posdetect x e x2 e2 excl)
    (let ((n (f64vector-length e)))
      (define (scan skip)
        (let loop ((i 0) (acc '()))
          (if (fx= i n)
              acc
              (let* ((v1 (f64vector-ref e i)) (v2 (f64vector-ref e2 i))
                     (c (and (not (eqv? i skip)) (thr2 i v1 v2))))
                (loop (fx+ i 1) (if c (cons (list c v1 v2) acc) acc))))))
      (if excl
          (scan excl)
          (if (fpgt x2 x float-eps) (scan #f) '()))))

  ;; Locates the earliest crossing over a step.
  ;;
  ;;   finterp  (lambda (h w x y) ...) returning a procedure of theta
  ;;            that gives the interpolated state at x + theta h.  The
  ;;            states it returns may share one buffer.
  ;;   cond-at  (lambda (x y) ...) returning the threshold values at
  ;;            (x, y).  Only one element is read from each result, at
  ;;            once, so cond-at may reuse a scratch buffer of its own; it
  ;;            must not write into a buffer the caller still holds.
  ;;   h w      the step size and stage data of the step.
  ;;   x cx y e     time, compensation, state and thresholds at the start.
  ;;   x2 cx2 y2 e2 the same at the end.
  ;;   excl     #f or a threshold index to ignore.
  ;;
  ;; Returns #f, or a list (crossing x cx theta y) giving the located
  ;; time, its compensation term, the fraction of the step and the
  ;; state.  Crossings are visited in posdetect's order; a Near crossing
  ;; replaces any earlier result, a Far crossing is kept only if nothing
  ;; was found before it, and a Mid crossing replaces an earlier result
  ;; only if it lies at an earlier time.  A Mid winner's state is
  ;; interpolated once, after all crossings have been compared.
  (define (rootval finterp cond-at h w x cx y e x2 cx2 y2 e2 excl)
    (let ((lst (posdetect x e x2 e2 excl)))
      (and (pair? lst)
           (let loop ((lst lst) (ax #f))
             (if (null? lst)
                 (and ax
                      (match-let (((c xr cxr theta yr) ax))
                        (list c xr cxr theta (or yr ((finterp h w x y) theta)))))
                 (let ((c (car (car lst))))
                   (loop
                    (cdr lst)
                    (cases crossing c
                      (Near (i) (list c x cx 0.0 y))
                      (Far (i) (or ax (list c x2 cx2 1.0 y2)))
                      (Mid (i)
                        (let* ((fi (finterp h w x y))
                               (evtest (lambda (theta)
                                         (let-values (((ex ecx) (csum x cx (fp* theta h))))
                                           (f64vector-ref (cond-at ex (fi theta)) i))))
                               (theta (brent evtest 0.0 1.0 float-eps)))
                          (let-values (((xi cxi) (csum x cx (fp* theta h))))
                            (if (or (not ax) (fp< xi (cadr ax)))
                                (list c xi cxi theta #f)
                                ax))))))))))))

  ;;;; ------------------------------------------------------------
  ;;;; Root finders
  ;;;; ------------------------------------------------------------

  (define (bracket-error who a fa b fb)
    (error who "root must be bracketed" a fa b fb))

  (define (bisect-int delta f a fa b fb)
    (let* ((m (fp* (fp+ a b) 0.5)) (fm (f m)))
      (if (or (fp< (fpabs fm) delta) (fp< (fp* (fp- b a) 0.5) delta))
          m
          (if (fp< (fp* fa fm) 0.0)
              (bisect-int delta f a fa m fm)
              (bisect-int delta f m fm b fb)))))

  ;; Bisection on [a, b]; f(a) and f(b) must differ in sign.
  (define (bisection f a b delta)
    (let ((fa (f a)) (fb (f b)))
      (if (fp>= (fp* fa fb) 0.0)
          (bracket-error 'bisection a fa b fb)
          (bisect-int delta f a fa b fb))))

  (define (secant-int delta f a fa b fb)
    (let* ((m (fp- b (fp/ (fp* fb (fp- b a)) (fp- fb fa)))) (fm (f m)))
      (if (or (fp< (fpabs fm) delta) (fp< (fp* (fp- b a) 0.5) delta))
          m
          (if (fp< (fp* fa fm) 0.0)
              (bisect-int delta f a fa m fm)
              (bisect-int delta f m fm b fb)))))

  ;; One secant step followed by bisection; f(a) and f(b) must differ
  ;; in sign.
  (define (secant f a b delta)
    (let ((fa (f a)) (fb (f b)))
      (if (fp>= (fp* fa fb) 0.0)
          (bracket-error 'secant a fa b fb)
          (secant-int delta f a fa b fb))))

  (define (brent-int xd yd f a fa b fb c fc mflag d)
    (let* ((s (if (and (not (fp= fb fc)) (not (fp= fa fc)))
                  (fp+ (fp+ (fp/ (fp/ (fp* (fp* a fb) fc) (fp- fa fb)) (fp- fa fc))
                            (fp/ (fp/ (fp* (fp* b fa) fc) (fp- fb fa)) (fp- fb fc)))
                       (fp/ (fp/ (fp* (fp* c fa) fb) (fp- fc fa)) (fp- fc fb)))
                  (fp- b (fp/ (fp* fb (fp- b a)) (fp- fb fa)))))
           (q (fp* (fp+ (fp* 3.0 a) b) 0.25))
           (c1 (if (fp< a b)
                   (and (fp< s q) (fp> s b))
                   (and (fp> s q) (fp< s b))))
           (c2 (and mflag (fp>= (fpabs (fp- s b)) (fp/ (fpabs (fp- b c)) 2.0))))
           (c3 (and (not mflag) (fp>= (fpabs (fp- s b)) (fp/ (fpabs (fp- c d)) 2.0))))
           (c4 (and mflag (fp< (fpabs (fp- b c)) xd)))
           (c5 (and (not mflag) (fp< (fpabs (fp- c d)) xd)))
           (bisect (or c1 c2 c3 c4 c5))
           (s (if bisect (fp/ (fp+ a b) 2.0) s))
           (mflag bisect)
           (fs (f s)))
      (cond ((fp< (fpabs fs) yd) s)
            ((fp< (fp* fa fs) 0.0) (brent-swap xd yd f a fa s fs b fb mflag c))
            (else (brent-swap xd yd f s fs b fb b fb mflag c)))))

  (define (brent-swap xd yd f a fa b fb c fc mflag d)
    (cond ((fp< (fpabs (fp- b a)) xd)
           (if (fp< (fpabs fb) yd) b (secant f a b yd)))
          ((fp< (fpabs fa) (fpabs fb))
           (brent-int xd yd f b fb a fa c fc mflag d))
          (else
           (brent-int xd yd f a fa b fb c fc mflag d))))

  ;; Brent's method on [a, b] with tolerance delta in both x and f.
  ;; When f does not change sign over [a, b], returns 0.0 if a = 0 and
  ;; b > 0, and signals an error otherwise.
  (define (brent f a b delta)
    (let ((fa (f a)) (fb (f b)))
      (if (fp>= (fp* fa fb) 0.0)
          (if (and (fx= (real-sign a) 0) (fx= (real-sign b) 1))
              0.0
              (bracket-error 'brent a fa b fb))
          (brent-swap delta delta f a fa b fb a fa #t 0.0))))

  ;; Regula falsi with the Illinois modification on [a, b]: the end
  ;; point retained twice in a row has its function value halved, which
  ;; restores superlinear convergence.  When the secant point does not
  ;; fall strictly inside the bracket (for instance when f is nearly zero
  ;; at one end), a bisection step is taken instead.  The bracket always
  ;; holds a sign change; iteration stops when it is narrower than tol,
  ;; when f is exactly zero, or when the bracket can no longer be split.
  ;; A small |f| alone does not stop it, so a nearby double root is not
  ;; mistaken for the crossing.  f(a) and f(b) must not have the same
  ;; strict sign; a zero end value is returned at once.
  (define (illinois f a b tol #!optional (max-iter 200))
    (define (inside? m a b) (and (fp< (fpmin a b) m) (fp< m (fpmax a b))))
    (let ((fa (f a)) (fb (f b)))
      (cond ((fp= fa 0.0) a)
            ((fp= fb 0.0) b)
            ((fp> (fp* fa fb) 0.0) (bracket-error 'illinois a fa b fb))
            (else
             (let loop ((a a) (fa fa) (b b) (fb fb) (side 0) (k 0))
               (let* ((ms (fp/ (fp- (fp* a fb) (fp* b fa)) (fp- fb fa)))
                      (mid (fp* 0.5 (fp+ a b)))
                      (secant? (inside? ms a b))
                      (m (if secant? ms mid)))
                 (if (or (fp< (fpabs (fp- b a)) tol) (fx>= k max-iter) (not (inside? m a b)))
                     (if (fp< (fpabs fa) (fpabs fb)) a b)
                     (let ((fm (f m)))
                       (cond ((fp= fm 0.0) m)
                             ((fp< (fp* fm fb) 0.0)
                              ;; root in [m, b]: a is replaced
                              (loop b fb m fm 0 (fx+ k 1)))
                             (else
                              ;; root in [a, m]: b is replaced, and a, kept
                              ;; again after a secant step, has its value halved
                              (loop a (if (and secant? (fx= side -1)) (fp* 0.5 fa) fa)
                                    m fm -1 (fx+ k 1))))))))))))

  ;;;; ------------------------------------------------------------
  ;;;; Event locator
  ;;;; ------------------------------------------------------------

  (define-predicate event-locator?)
  (define-operation (locator-count loc))
  ;; Conditions that fire over an interval, from their values gl at the
  ;; left end and g1 at the right end: a list of (i . direction), with
  ;; direction +1 for a rise and -1 for a fall.
  (define-operation (locator-scan loc gl g1))
  ;; Earliest event time among candidates cands (from locator-scan).
  ;; a is a vector of left ends per condition, t1 the right end, and
  ;; (g-at t) gives the condition values at t.  Returns (values tr
  ;; roots): the event time and the candidates whose events lie within
  ;; tol of it.
  (define-operation (locator-refine loc cands a t1 g-at tol))

  ;; An event locator for nev conditions.
  ;;   directions   vector of +1, -1 or 0 per condition (default 0)
  ;;   kinds        vector of 'real or 'boolean per condition (default 'real)
  ;;   root-finder  (finder f a b tol), default illinois
  (define (make-event-locator nev #!key (directions #f) (kinds #f) (root-finder illinois))
    (let ((dirs (or directions (make-vector nev 0)))
          (kinds (or kinds (make-vector nev 'real))))
      (unless (and (fx= (vector-length dirs) nev) (fx= (vector-length kinds) nev))
        (error 'make-event-locator "directions and kinds need one entry per condition" nev))
      (object
       ((event-locator? self) #t)
       ((locator-count self) nev)
       ((locator-scan self gl g1)
        (let loop ((i (fx- nev 1)) (acc '()))
          (if (fx< i 0)
              acc
              (let* ((a (f64vector-ref gl i)) (b (f64vector-ref g1 i))
                     (d (vector-ref dirs i))
                     (ev (case (vector-ref kinds i)
                           ((boolean) (and (fp<= a 0.0) (fp> b 0.0) 1))
                           (else (cond ((and (fp< a 0.0) (fp>= b 0.0)) 1)
                                       ((and (fp> a 0.0) (fp<= b 0.0)) -1)
                                       (else #f))))))
                (loop (fx- i 1)
                      (if (and ev (or (fx= d 0) (fx= d ev)))
                          (cons (cons i ev) acc)
                          acc))))))
       ((locator-refine self cands a t1 g-at tol)
        (let ((times
               (map (lambda (c)
                      (let ((i (car c)))
                        (if (eq? (vector-ref kinds i) 'boolean)
                            t1
                            (root-finder (lambda (t) (f64vector-ref (g-at t) i))
                                         (vector-ref a i) t1 tol))))
                    cands)))
          (let ((tr (fold fpmin +inf.0 times)))
            (values tr
                    (filter-map (lambda (c t) (and (fp<= (fp- t tr) tol) c))
                                cands times))))))))

) ; end module ode-events
