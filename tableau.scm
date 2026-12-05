;;;; tableau.scm
;;;;
;;;; Butcher tableaus as data.
;;;;
;;;; An s-stage Runge-Kutta method for y' = f(t, y) is given by its
;;;; Butcher tableau
;;;;
;;;;     c_1 | a_11 ... a_1s
;;;;     ... | ...
;;;;     c_s | a_s1 ... a_ss
;;;;     ----+--------------
;;;;         | b_1  ... b_s        (propagated solution, order p)
;;;;         | bh_1 ... bh_s       (optional embedded solution, order ph)
;;;;
;;;; with stages k_i = f(t_n + c_i h, y_n + h sum_j a_ij k_j) and step
;;;; y_{n+1} = y_n + h sum_i b_i k_i.  A continuous (dense output)
;;;; extension replaces each b_i by a polynomial
;;;;
;;;;     b_i(theta) = sum_{p=1}^{q} w_ip theta^p,     0 <= theta <= 1,
;;;;
;;;; so that y(t_n + theta h) ~ y_n + h sum_i b_i(theta) k_i.
;;;;
;;;; This module keeps the tableau as an inspectable value with exact
;;;; coefficients (see ode-coeff), separate from any code that steps
;;;; with it.  It provides:
;;;;
;;;;   - the tableau datatype and a declarative define-tableau form;
;;;;   - the structure of the method (explicit, DIRK, SDIRK, ESDIRK or
;;;;     fully implicit), derived from the matrix A;
;;;;   - order conditions checked in exact arithmetic over all rooted
;;;;     trees up to the claimed order, for b, for the embedded weights
;;;;     and for the dense output polynomials;
;;;;   - dense output of collocation methods, derived from c alone;
;;;;   - lowerings to floating-point form: a plain flonum form, and a
;;;;     common-denominator form (RCL, described below), in which each
;;;;     list of coefficients is a shared denominator and a list of
;;;;     integer numerators.
;;;;
;;;; Order conditions.  A method has order p when, for every rooted tree
;;;; t with at most p vertices, the elementary weight sum_i b_i g_i(t)
;;;; equals 1/gamma(t).  Here g(t) is a vector over the stages: a single
;;;; vertex gives the vector of ones, and a root whose subtrees are
;;;; t_1 ... t_m gives the componentwise product of A g(t_1), ...,
;;;; A g(t_m).  gamma(t) is the tree density: |t| times the product of
;;;; the densities of the subtrees.  For dense output of order q the
;;;; same identity must hold as a polynomial in theta:
;;;; sum_i b_i(theta) g_i(t) = theta^|t| / gamma(t) for |t| <= q.

(module ode-tableau

  (;; datatype and accessors
   tableau? make-tableau
   tableau-name tableau-title tableau-order tableau-embedded-order
   tableau-stages tableau-c tableau-A tableau-b tableau-bhat
   tableau-dense tableau-dense-order tableau-props tableau-prop
   tableau-structure tableau-fsal? tableau-explicit? tableau-radicand tableau-radicands
   tableau-swap-embedded
   ;; additive (IMEX) pairs
   additive-tableau? make-additive-tableau
   additive-tableau-name additive-tableau-explicit additive-tableau-implicit
   ;; declarative syntax
   define-tableau sexp->tableau
   ;; rooted trees and order conditions
   rooted-trees trees-up-to tree-order tree-gamma
   order-condition-failures dense-condition-failures
   row-sum-failures dense-endpoint-failures
   weights-attained-order tableau-validate tableau-validate!
   collocation-dense collocation-failures
   ;; lowerings
   tableau->f64 f64-tableau? f64-tableau-name f64-tableau-c f64-tableau-A
   f64-tableau-b f64-tableau-bhat f64-tableau-e f64-tableau-dense
   tableau->rcl rcl-tableau? rcl-tableau-name rcl-tableau-cs rcl-tableau-as
   rcl-tableau-bs rcl-tableau-ds rcl-tableau-ws rcl-tableau->sexp
   rational-list->rcl)

  (import (scheme base) (scheme inexact) (chicken base) (chicken format)
          (only (chicken sort) sort)
          srfi-1 srfi-4 srfi-69 datatype matchable ode-coeff)

  ;;;; ------------------------------------------------------------
  ;;;; Datatypes
  ;;;; ------------------------------------------------------------

  (define (maybe pred) (lambda (x) (or (not x) (pred x))))

  (define (coeff-vector? v) (and (vector? v) (every coeff? (vector->list v))))
  (define (coeff-matrix? m) (and (vector? m) (every coeff-vector? (vector->list m))))

  ;; c, b, bhat: vectors of length s.  A: s x s (vector of rows).
  ;; dense: s rows, row i holding w_i1 ... w_iq, or #f.
  ;; props: association list of further declared properties.
  (define-datatype tableau tableau?
    (Tableau (name symbol?) (title string?)
             (order exact-integer?) (embedded-order (maybe exact-integer?))
             (c coeff-vector?) (A coeff-matrix?) (b coeff-vector?)
             (bhat (maybe coeff-vector?))
             (dense (maybe coeff-matrix?)) (dense-order (maybe exact-integer?))
             (props list?)))

  ;; An additive pair for IMEX methods: an explicit tableau for the
  ;; nonstiff part and a diagonally implicit one for the stiff part.
  ;; Both must have the same number of stages; c and b are usually
  ;; shared, but this is checked by validation, not assumed.
  (define-datatype additive-tableau additive-tableau?
    (AdditiveTableau (name symbol?) (explicit tableau?) (implicit tableau?)))

  (define (make-additive-tableau name ex im)
    (unless (= (tableau-stages ex) (tableau-stages im))
      (error 'make-additive-tableau "stage counts differ" name))
    (unless (tableau-explicit? ex)
      (error 'make-additive-tableau "first tableau is not explicit" name))
    (AdditiveTableau name ex im))

  (define (additive-tableau-name at) (cases additive-tableau at (AdditiveTableau (n e i) n)))
  (define (additive-tableau-explicit at) (cases additive-tableau at (AdditiveTableau (n e i) e)))
  (define (additive-tableau-implicit at) (cases additive-tableau at (AdditiveTableau (n e i) i)))

  ;; Field k of a tableau, in constructor order.
  (define (tableau-field tab k)
    (cases tableau tab
      (Tableau (name title order embedded-order c A b bhat dense dense-order props)
               (case k
                 ((0) name) ((1) title) ((2) order) ((3) embedded-order)
                 ((4) c) ((5) A) ((6) b) ((7) bhat)
                 ((8) dense) ((9) dense-order) ((10) props)))))

  (define (tableau-name tab) (tableau-field tab 0))
  (define (tableau-title tab) (tableau-field tab 1))
  (define (tableau-order tab) (tableau-field tab 2))
  (define (tableau-embedded-order tab) (tableau-field tab 3))
  (define (tableau-c tab) (tableau-field tab 4))
  (define (tableau-A tab) (tableau-field tab 5))
  (define (tableau-b tab) (tableau-field tab 6))
  (define (tableau-bhat tab) (tableau-field tab 7))
  (define (tableau-dense tab) (tableau-field tab 8))
  (define (tableau-dense-order tab) (tableau-field tab 9))
  (define (tableau-props tab) (tableau-field tab 10))

  (define (tableau-stages tab) (vector-length (tableau-c tab)))

  (define (tableau-prop tab key #!optional default)
    (cond ((assq key (tableau-props tab)) => cdr)
          (else default)))

  ;; Pad a list of coefficients with zeros to length n.
  (define (pad-row who row n)
    (let ((len (length row)))
      (when (> len n)
        (error who "row longer than the number of stages" row n))
      (list->vector (append row (make-list (- n len) 0)))))

  ;; Build a tableau from lists of (already evaluated) coefficients.
  ;; Rows of A, b, bhat and dense rows may be ragged; missing trailing
  ;; entries are zero, as in the usual way of writing explicit methods.
  ;; dense may be the symbol collocation, in which case the dense output
  ;; is derived from c (see collocation-dense).
  (define (make-tableau name #!key (title #f) order (embedded-order #f)
                        c A b (bhat #f) (dense #f) (dense-order #f) (props '()))
    (let ((s (length c)))
      (unless (and (exact-integer? order) (positive? order))
        (error 'make-tableau "order must be a positive integer" name order))
      (unless (= (length A) s)
        (error 'make-tableau "A must have one row per stage" name (length A) s))
      (when (and bhat (not embedded-order))
        (error 'make-tableau "embedded weights given without embedded-order" name))
      (let* ((cv (list->vector c))
             (Am (list->vector (map (lambda (row) (pad-row 'make-tableau row s)) A)))
             (bv (pad-row 'make-tableau b s))
             (bh (and bhat (pad-row 'make-tableau bhat s)))
             (dm (cond ((eq? dense 'collocation) (collocation-dense cv))
                       (dense
                        (unless (<= (length dense) s)
                          (error 'make-tableau "more dense rows than stages" name))
                        (let* ((q (fold max 0 (map length dense)))
                               (rows (append dense (make-list (- s (length dense)) '()))))
                          (list->vector (map (lambda (r) (pad-row 'make-tableau r q)) rows))))
                       (else #f)))
             (dord (cond (dense-order dense-order)
                         ((eq? dense 'collocation) s)
                         (else #f))))
        (when (and dm (not dord))
          (error 'make-tableau "dense output given without dense-order" name))
        (Tableau name (or title (symbol->string name)) order embedded-order
                 cv Am bv bh dm dord
                 (if (eq? dense 'collocation) (cons '(collocation . #t) props) props)))))

  ;; Exchange the propagated and embedded solutions: the result steps
  ;; with the embedded weights and estimates error with the original b.
  ;; Dense output belongs to the original b, so it is dropped.
  (define (tableau-swap-embedded tab #!optional new-name)
    (cases tableau tab
      (Tableau (name title order embedded-order c A b bhat dense dense-order props)
        (unless bhat (error 'tableau-swap-embedded "tableau has no embedded weights" name))
        (Tableau (or new-name (symbol-append name '-embedded)) (string-append title " (embedded)")
                 embedded-order order c A bhat b #f #f
                 (remove (lambda (p) (memq (car p) '(fsal collocation))) props)))))

  ;;;; ------------------------------------------------------------
  ;;;; Structure
  ;;;; ------------------------------------------------------------

  (define (A-ref A i j) (vector-ref (vector-ref A i) j))

  ;; One of: explicit, dirk, sdirk, esdirk, implicit.
  ;;   explicit: a_ij = 0 for j >= i
  ;;   dirk:     a_ij = 0 for j > i, some a_ii nonzero
  ;;   sdirk:    dirk with all a_ii equal and nonzero
  ;;   esdirk:   dirk with a_11 = 0 and a_22 = ... = a_ss nonzero
  ;;   implicit: anything else
  (define (tableau-structure tab)
    (let* ((A (tableau-A tab)) (s (vector-length A))
           (upper-zero? (every (lambda (i) (every (lambda (j) (czero? (A-ref A i j)))
                                                  (iota (- s i 1) (+ i 1))))
                               (iota s)))
           (diag (map (lambda (i) (A-ref A i i)) (iota s))))
      (cond ((not upper-zero?) 'implicit)
            ((every czero? diag) 'explicit)
            ((and (every (lambda (d) (not (czero? d))) diag)
                  (every (lambda (d) (c= d (car diag))) diag))
             'sdirk)
            ((and (> s 1) (czero? (car diag))
                  (every (lambda (d) (not (czero? d))) (cdr diag))
                  (every (lambda (d) (c= d (cadr diag))) (cdr diag)))
             'esdirk)
            (else 'dirk))))

  (define (tableau-explicit? tab) (eq? (tableau-structure tab) 'explicit))

  ;; First same as last: the last stage is evaluated at the new point,
  ;; so its derivative is the first stage of the next step.  Holds when
  ;; c_s = 1 and the last row of A equals b.
  (define (tableau-fsal? tab)
    (let* ((A (tableau-A tab)) (s (tableau-stages tab)) (b (tableau-b tab)))
      (and (cone? (vector-ref (tableau-c tab) (- s 1)))
           (every (lambda (j) (c= (A-ref A (- s 1) j) (vector-ref b j))) (iota s)))))

  ;; The distinct radicands of all coefficients, dense output included.
  (define (tableau-radicands tab)
    (let ((all (append (vector->list (tableau-c tab))
                       (append-map vector->list (vector->list (tableau-A tab)))
                       (vector->list (tableau-b tab))
                       (if (tableau-bhat tab) (vector->list (tableau-bhat tab)) '())
                       (if (tableau-dense tab)
                           (append-map vector->list (vector->list (tableau-dense tab)))
                           '()))))
      (delete-duplicates (filter-map coeff-radicand all))))

  ;; The radicand shared by all coefficients, or #f if all are rational.
  (define (tableau-radicand tab)
    (let ((ks (tableau-radicands tab)))
      (cond ((null? ks) #f)
            ((null? (cdr ks)) (car ks))
            (else (error 'tableau-radicand "tableau mixes radicands" (tableau-name tab) ks)))))

  ;;;; ------------------------------------------------------------
  ;;;; Rooted trees
  ;;;; ------------------------------------------------------------

  ;; A rooted tree is the list of its subtrees, sorted by tree<?, so
  ;; each unlabeled tree has exactly one representation.  The single
  ;; vertex is the empty list.

  (define (tree-order t) (+ 1 (fold + 0 (map tree-order t))))

  (define (tree-gamma t) (* (tree-order t) (fold * 1 (map tree-gamma t))))

  ;; Total order on canonical trees: by number of vertices, then
  ;; lexicographically on the subtree lists.
  (define (tree<? x y)
    (let ((ox (tree-order x)) (oy (tree-order y)))
      (cond ((< ox oy) #t)
            ((> ox oy) #f)
            (else (forest<? x y)))))

  (define (forest<? xs ys)
    (cond ((null? xs) (pair? ys))
          ((null? ys) #f)
          ((tree<? (car xs) (car ys)) #t)
          ((tree<? (car ys) (car xs)) #f)
          (else (forest<? (cdr xs) (cdr ys)))))

  (define tree-cache (make-hash-table))

  ;; All rooted trees with exactly n vertices, in increasing order.
  ;; The counts are 1, 1, 2, 4, 9, 20, 48, 115, 286, ... (OEIS A000081).
  (define (rooted-trees n)
    (or (hash-table-ref/default tree-cache n #f)
        (let ((ts (if (= n 1)
                      (list '())
                      (map (lambda (f) (sort f tree<?)) (forests (- n 1) #f)))))
          (let ((sorted (sort ts tree<?)))
            (hash-table-set! tree-cache n sorted)
            sorted))))

  ;; Multisets of trees with m vertices in total, each tree not greater
  ;; than bound (#f for no bound), as lists in decreasing order.
  (define (forests m bound)
    (if (zero? m)
        (list '())
        (append-map
         (lambda (k)
           (append-map
            (lambda (t)
              (if (and bound (tree<? bound t))
                  '()
                  (map (lambda (rest) (cons t rest)) (forests (- m k) t))))
            (rooted-trees k)))
         (iota m 1))))

  ;; All trees with 1 .. n vertices.
  (define (trees-up-to n)
    (append-map rooted-trees (iota n 1)))

  ;;;; ------------------------------------------------------------
  ;;;; Elementary weights and order conditions
  ;;;; ------------------------------------------------------------

  (define (vector-map-index f n) (list->vector (map f (iota n))))

  ;; A table of g(t) for a fixed A, memoized per tree.
  (define (make-weight-table A)
    (let ((s (vector-length A)) (table (make-hash-table equal?)))
      (define (A* v)
        (vector-map-index
         (lambda (i) (csum (map (lambda (j) (c* (A-ref A i j) (vector-ref v j))) (iota s))))
         s))
      (define (g t)
        (or (hash-table-ref/default table t #f)
            (let ((v (if (null? t)
                         (make-vector s 1)
                         (let ((avs (map (lambda (u) (A* (g u))) t)))
                           (vector-map-index
                            (lambda (i) (cprod (map (lambda (av) (vector-ref av i)) avs)))
                            s)))))
              (hash-table-set! table t v)
              v)))
      g))

  (define (dot u v)
    (csum (map (lambda (i) (c* (vector-ref u i) (vector-ref v i))) (iota (vector-length u)))))

  ;; Trees of order <= p whose condition fails for weights w, as a list
  ;; of (tree weight expected).
  (define (order-condition-failures A w p)
    (let ((g (make-weight-table A)))
      (filter-map
       (lambda (t)
         (let ((phi (dot w (g t))) (expected (/ 1 (tree-gamma t))))
           (and (not (c= phi expected))
                (list t (coeff->sexp phi) expected))))
       (trees-up-to p))))

  ;; Largest p <= pmax for which weights w satisfy all conditions.
  (define (weights-attained-order A w pmax)
    (let ((g (make-weight-table A)))
      (let loop ((p 1))
        (if (or (> p pmax)
                (not (every (lambda (t) (c= (dot w (g t)) (/ 1 (tree-gamma t))))
                            (rooted-trees p))))
            (- p 1)
            (loop (+ p 1))))))

  ;; Dense output conditions up to order q.  Row i of dense holds the
  ;; coefficients of theta^1 .. theta^qmax in b_i(theta).  For each tree
  ;; t with |t| <= q and each power r, sum_i w_ir g_i(t) must be
  ;; 1/gamma(t) when r = |t| and 0 otherwise.  Powers above qmax have
  ;; zero coefficients, and are still checked up to q: a tree with more
  ;; vertices than the degree of the polynomials needs a nonzero
  ;; coefficient that is not there.  Failures are listed as
  ;; (tree power value expected).
  (define (dense-condition-failures A dense q)
    (let* ((g (make-weight-table A))
           (s (vector-length A))
           (qmax (vector-length (vector-ref dense 0)))
           (w (lambda (i r)
                (if (<= r qmax) (vector-ref (vector-ref dense i) (- r 1)) 0))))
      (append-map
       (lambda (t)
         (let ((gt (g t)) (ord (tree-order t)))
           (filter-map
            (lambda (r)
              (let ((val (csum (map (lambda (i) (c* (w i r) (vector-ref gt i))) (iota s))))
                    (expected (if (= r ord) (/ 1 (tree-gamma t)) 0)))
                (and (not (c= val expected))
                     (list t r (coeff->sexp val) expected))))
            (iota (max qmax q) 1))))
       (trees-up-to q))))

  ;; Stages i where c_i differs from the row sum of A.
  (define (row-sum-failures tab)
    (let ((A (tableau-A tab)) (c (tableau-c tab)) (s (tableau-stages tab)))
      (filter-map
       (lambda (i)
         (let ((rs (csum (vector->list (vector-ref A i)))))
           (and (not (c= rs (vector-ref c i)))
                (list i (coeff->sexp (vector-ref c i)) (coeff->sexp rs)))))
       (iota s))))

  ;; Stages i where b_i(1) differs from b_i.
  (define (dense-endpoint-failures tab)
    (let ((dense (tableau-dense tab)) (b (tableau-b tab)))
      (if (not dense)
          '()
          (filter-map
           (lambda (i)
             (let ((bi1 (csum (vector->list (vector-ref dense i)))))
               (and (not (c= bi1 (vector-ref b i)))
                    (list i (coeff->sexp bi1) (coeff->sexp (vector-ref b i))))))
           (iota (tableau-stages tab))))))

  ;;;; ------------------------------------------------------------
  ;;;; Collocation methods
  ;;;; ------------------------------------------------------------

  ;; Polynomials are lists of coefficients, lowest degree first.
  (define (poly* p q)
    (if (null? p)
        '()
        (poly+ (map (lambda (x) (c* (car p) x)) q)
               (cons 0 (poly* (cdr p) q)))))

  (define (poly+ p q)
    (cond ((null? p) q)
          ((null? q) p)
          (else (cons (c+ (car p) (car q)) (poly+ (cdr p) (cdr q))))))

  ;; Coefficients of int_0^theta p, as theta^1 .. theta^(n+1).
  (define (poly-integral p)
    (map (lambda (a k) (c/ a (+ k 1))) p (iota (length p))))

  (define (poly-eval p x)
    (fold-right (lambda (a acc) (c+ a (c* x acc))) 0 p))

  ;; Lagrange basis polynomial l_i for nodes c: l_i(c_j) = delta_ij.
  (define (lagrange-basis c i)
    (let ((ci (vector-ref c i)))
      (fold (lambda (j acc)
              (if (= j i)
                  acc
                  (let ((cj (vector-ref c j)))
                    (poly* acc (list (c/ (cneg cj) (c- ci cj)) (cinv (c- ci cj)))))))
            '(1)
            (iota (vector-length c)))))

  ;; Dense output of the collocation method with nodes c:
  ;; b_i(theta) = int_0^theta l_i(tau) dtau.  Row i holds the
  ;; coefficients of theta^1 .. theta^s.
  (define (collocation-dense c)
    (let ((s (vector-length c)))
      (unless (= s (length (delete-duplicates (vector->list c) c=)))
        (error 'collocation-dense "collocation nodes must be distinct"))
      (vector-map-index (lambda (i) (list->vector (poly-integral (lagrange-basis c i)))) s)))

  ;; A collocation method must satisfy a_ij = int_0^{c_i} l_j and
  ;; b_j = int_0^1 l_j.  Returns the entries that do not, as
  ;; (row column given expected), with row s standing for b.
  (define (collocation-failures tab)
    (let* ((c (tableau-c tab)) (s (vector-length c)) (A (tableau-A tab)) (b (tableau-b tab))
           (ints (map (lambda (j) (cons 0 (poly-integral (lagrange-basis c j)))) (iota s))))
      (append
       (append-map
        (lambda (i)
          (filter-map
           (lambda (j)
             (let ((expected (poly-eval (list-ref ints j) (vector-ref c i))))
               (and (not (c= expected (A-ref A i j)))
                    (list i j (coeff->sexp (A-ref A i j)) (coeff->sexp expected)))))
           (iota s)))
        (iota s))
       (filter-map
        (lambda (j)
          (let ((expected (poly-eval (list-ref ints j) 1)))
            (and (not (c= expected (vector-ref b j)))
                 (list s j (coeff->sexp (vector-ref b j)) (coeff->sexp expected)))))
        (iota s)))))

  ;;;; ------------------------------------------------------------
  ;;;; Validation
  ;;;; ------------------------------------------------------------

  ;; All validation failures of a tableau, as an association list from
  ;; check name to the failures it found; empty when the tableau is
  ;; consistent with every property it claims.  A tableau that mixes
  ;; radicands is reported as (radicand (k ...)) and nothing else is
  ;; checked, since its coefficients cannot be combined in one field.
  (define (tableau-validate tab)
    (let ((ks (tableau-radicands tab)))
      (if (and (pair? ks) (pair? (cdr ks)))
          (list (list 'radicand ks))
          (validate-in-field tab))))

  (define (validate-in-field tab)
    (let* ((A (tableau-A tab))
           (checks
            (list
             (cons 'row-sum (if (tableau-prop tab 'row-sum-exempt #f) '() (row-sum-failures tab)))
             (cons 'order (order-condition-failures A (tableau-b tab) (tableau-order tab)))
             (cons 'embedded-order
                   (if (tableau-bhat tab)
                       (order-condition-failures A (tableau-bhat tab) (tableau-embedded-order tab))
                       '()))
             (cons 'dense-endpoint (dense-endpoint-failures tab))
             (cons 'dense-order
                   (if (tableau-dense tab)
                       (dense-condition-failures A (tableau-dense tab) (tableau-dense-order tab))
                       '()))
             (cons 'collocation
                   (if (tableau-prop tab 'collocation #f) (collocation-failures tab) '())))))
      (filter (lambda (p) (pair? (cdr p))) checks)))

  (define (tableau-validate! tab)
    (let ((failures (tableau-validate tab)))
      (unless (null? failures)
        (error 'tableau-validate! (format "tableau ~a fails validation: ~s"
                                          (tableau-name tab) failures)))
      tab))

  ;;;; ------------------------------------------------------------
  ;;;; Declarative form
  ;;;; ------------------------------------------------------------

  ;; (define-tableau name clause ...) with clauses
  ;;
  ;;   (title "...")             (order p)          (embedded-order ph)
  ;;   (c e ...)                 (A (e ...) ...)    (b e ...)
  ;;   (bhat e ...)              (dense (e ...) ...) or (dense collocation)
  ;;   (dense-order q)           (props (key . value) ...)
  ;;   (validate #f)             ; skip validation (for tests only)
  ;;
  ;; where each e is a coefficient expression (see ode-coeff).  The
  ;; clauses are quoted data; the form builds the tableau and validates
  ;; it when the definition is evaluated.
  (define-syntax define-tableau
    (syntax-rules ()
      ((_ name clause ...)
       (define name (sexp->tableau 'name '(clause ...))))))

  (define (sexp->tableau name clauses)
    (define (clause key default)
      (cond ((assq key clauses) => cdr)
            (else default)))
    (define (row es) (map coeff-eval es))
    (let* ((dense-clause (clause 'dense #f))
           (tab (make-tableau
                 name
                 title: (match (clause 'title #f) ((s) s) (#f #f))
                 order: (match (clause 'order #f) ((p) p) (#f (error 'define-tableau "missing order" name)))
                 embedded-order: (match (clause 'embedded-order #f) ((p) p) (#f #f))
                 c: (row (clause 'c '()))
                 A: (map row (clause 'A '()))
                 b: (row (clause 'b '()))
                 bhat: (let ((bh (clause 'bhat #f))) (and bh (row bh)))
                 dense: (match dense-clause
                          (#f #f)
                          (('collocation) 'collocation)
                          (rows (map row rows)))
                 dense-order: (match (clause 'dense-order #f) ((q) q) (#f #f))
                 props: (clause 'props '()))))
      (if (equal? (clause 'validate '(#t)) '(#f))
          tab
          (tableau-validate! tab))))

  ;;;; ------------------------------------------------------------
  ;;;; Lowering to flonums
  ;;;; ------------------------------------------------------------

  ;; Flonum form: c, b, bhat and e = b - bhat as f64vectors, A and dense
  ;; as vectors of f64vector rows.  Every entry is a single rounding of
  ;; the exact value; in particular e is rounded after the exact
  ;; subtraction, not computed from rounded b and bhat.
  (define-record-type f64-tableau
    (make-f64-tableau name c A b bhat e dense)
    f64-tableau?
    (name f64-tableau-name) (c f64-tableau-c) (A f64-tableau-A)
    (b f64-tableau-b) (bhat f64-tableau-bhat) (e f64-tableau-e)
    (dense f64-tableau-dense))

  (define (coeff-vector->f64 v)
    (list->f64vector (map coeff->flonum (vector->list v))))

  (define (tableau->f64 tab)
    (let ((b (tableau-b tab)) (bhat (tableau-bhat tab)))
      (make-f64-tableau
       (tableau-name tab)
       (coeff-vector->f64 (tableau-c tab))
       (vector-map coeff-vector->f64 (tableau-A tab))
       (coeff-vector->f64 b)
       (and bhat (coeff-vector->f64 bhat))
       (and bhat (coeff-vector->f64 (vector-map c- b bhat)))
       (and (tableau-dense tab) (vector-map coeff-vector->f64 (tableau-dense tab))))))

  ;;;; ------------------------------------------------------------
  ;;;; Lowering to the RCL (rational coefficient list) form
  ;;;; ------------------------------------------------------------

  ;; An RCL holds a list of rational coefficients r_1 ... r_m as one
  ;; common denominator d and a list of integer numerators n_1 ... n_m,
  ;; all stored as flonums, so that r_i = n_i / d.  It is written as the
  ;; pair (d . (n_1 ... n_m)).  The form comes from Uwe Hollerbach's
  ;; Haskell library for Runge-Kutta methods (the rungekutta package on
  ;; Hackage, https://hackage.haskell.org/package/rungekutta-1.0.2),
  ;; where it serves two purposes: coefficients can be written
  ;; in the source as exact fractions, and a weighted sum of stages
  ;;
  ;;     h sum_i r_i k_i  =  (h / d) sum_i n_i k_i
  ;;
  ;; costs one scaling by h/d at the end instead of one per term.  Terms
  ;; whose numerator is 0 are skipped, and terms whose numerator is 1
  ;; need no multiplication.  Because the numerators are integers, they
  ;; are exact in floating point as long as they stay below 2^53.
  ;;
  ;; The RCL of a list is built as follows: d0 is the product of the
  ;; denominators (not their least common multiple), each numerator is
  ;; d0 * r_i, and the denominator and all numerators are then divided
  ;; by g = gcd(d0, d0 r_1, ..., d0 r_m), which is positive.  An empty
  ;; list gives (1.0).
  ;;
  ;; Lists are ragged: row i of A holds its i strictly-lower entries,
  ;; and each list (rows of A, b, the error weights b - bhat, and the
  ;; rows of the dense output matrix) stops at its last nonzero entry;
  ;; trailing all-zero dense rows are omitted.  A trailing zero would
  ;; change neither d (a zero has denominator 1, and gcd(0, g) = g) nor
  ;; any sum (zero terms are skipped), so dropping it loses nothing.
  ;; The nodes c are not an RCL; they are a plain list of flonums.

  (define-record-type rcl-tableau
    (make-rcl-tableau name cs as bs ds ws)
    rcl-tableau?
    (name rcl-tableau-name) (cs rcl-tableau-cs) (as rcl-tableau-as)
    (bs rcl-tableau-bs) (ds rcl-tableau-ds) (ws rcl-tableau-ws))

  ;; The RCL of a list of exact rationals.
  (define (rational-list->rcl rs)
    (if (null? rs)
        (cons 1.0 '())
        (let* ((d0 (fold * 1 (map denominator rs)))
               (ns (map (lambda (r) (* d0 r)) rs))
               (g (apply gcd d0 ns)))
          (cons (inexact (quotient d0 g))
                (map (lambda (n) (inexact (quotient n g))) ns)))))

  (define (strip-trailing pred xs)
    (reverse (drop-while pred (reverse xs))))

  (define (require-rational who tab)
    (when (tableau-radicand tab)
      (error who "the RCL form holds only rational coefficients" (tableau-name tab))))

  (define (tableau->rcl tab)
    (require-rational 'tableau->rcl tab)
    (let* ((s (tableau-stages tab))
           (A (tableau-A tab))
           (b (vector->list (tableau-b tab)))
           (bhat (and (tableau-bhat tab) (vector->list (tableau-bhat tab))))
           (b-list (strip-trailing zero? b)))
      (make-rcl-tableau
       (tableau-name tab)
       (map inexact (vector->list (tableau-c tab)))
       (map (lambda (i)
              (rational-list->rcl (strip-trailing zero? (take (vector->list (vector-ref A i)) i))))
            (iota s))
       (rational-list->rcl b-list)
       (and bhat (rational-list->rcl (strip-trailing zero? (map - b bhat))))
       (and (tableau-dense tab)
            (map rational-list->rcl
                 (strip-trailing null?
                                 (map (lambda (row) (strip-trailing zero? (vector->list row)))
                                      (vector->list (tableau-dense tab)))))))))

  (define (rcl->sexp rcl) (cons (car rcl) (cdr rcl)))

  ;; S-expression form, for printing and comparison:
  ;; ((name n) (cs x ...) (as (d n ...) ...) (bs d n ...) (ds d n ...) (ws (d n ...) ...))
  ;; where ds is the RCL of b - bhat and ws lists the RCLs of the dense
  ;; output rows; either is absent when the tableau has none.
  (define (rcl-tableau->sexp r)
    `((name ,(rcl-tableau-name r))
      (cs ,@(rcl-tableau-cs r))
      (as ,@(map rcl->sexp (rcl-tableau-as r)))
      (bs ,@(rcl->sexp (rcl-tableau-bs r)))
      ,@(if (rcl-tableau-ds r) `((ds ,@(rcl->sexp (rcl-tableau-ds r)))) '())
      ,@(if (rcl-tableau-ws r) `((ws ,@(map rcl->sexp (rcl-tableau-ws r)))) '())))

) ; end module ode-tableau
