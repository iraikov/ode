;;;; tests/run.scm
;;;;
;;;; Tests for the exact coefficient field, the tableau module and the
;;;; tableau catalog.

(import (scheme base) (scheme inexact) (scheme read) (scheme file)
        (chicken base) (chicken condition) (chicken format) (only (chicken string) substring-index) (only (chicken sort) sort)
        srfi-1 srfi-4 test
        ode-coeff ode-tableau ode-tableau-catalog ode-events
        datatype matchable ode-step-scheduler ode-hybrid
        (scheme cxr) (chicken file) ode-crunch ode-codegen ode-crunch-hybrid)

;; Path to a file in tests/data, whether run from tests/ (as
;; chicken-install does) or from the project directory.
(define (data-file name)
  (let ((p (string-append "data/" name)))
    (if (file-exists? p) p (string-append "tests/data/" name))))

(define (read-all path)
  (with-input-from-file path
    (lambda ()
      (let loop ((acc '()))
        (let ((x (read)))
          (if (eof-object? x) (reverse acc) (loop (cons x acc))))))))

;; Helpers for rebuilding catalog entries as clause data.
(define coeff->sexp* coeff->sexp)
(define (tableau-A-rows tab) (map vector->list (vector->list (tableau-A tab))))
(define exact->inexact* inexact)

(define (raises? thunk)
  (condition-case (begin (thunk) #f)
    ((exn) #t)))

;; Validation failures of a tableau built without validation.
(define (failures-of name . clauses)
  (tableau-validate (sexp->tableau name (cons '(validate #f) clauses))))

(define (failed-checks name . clauses)
  (map car (apply failures-of name clauses)))

(test-begin "ode")

;;;; ------------------------------------------------------------
(test-group "coefficients"

  (define g (coeff-eval '(+ 1/2 (* -1/6 (sqrt 3)))))

  (test "rationals stay rational" 13/21 (coeff-eval '(+ 1/3 2/7)))
  (test-assert "surd is a surd" (surd? g))
  (test "surd prints back" '(+ 1/2 (* -1/6 (sqrt 3))) (coeff->sexp g))
  (test "x * 1/x = 1" 1 (c* g (cinv g)))
  (test "(sqrt 3)^2 = 3" 3 (c* (coeff-eval '(sqrt 3)) (coeff-eval '(sqrt 3))))
  (test "square factors are extracted" '(* 2 (sqrt 3)) (coeff->sexp (coeff-eval '(sqrt 12))))
  (test "perfect squares are rational" 5 (coeff-eval '(sqrt 25)))
  (test "division rationalizes" '(+ 4/5 (* 2/15 (sqrt 6)))
        (coeff->sexp (coeff-eval '(/ 4 (- 6 (sqrt 6))))))
  (test-assert "c= on equal surds"
               (c= (coeff-eval '(* 1/2 (sqrt 2))) (coeff-eval '(/ (sqrt 2) 2))))
  (test-assert "mixing radicands is an error"
               (raises? (lambda () (coeff-eval '(+ (sqrt 2) (sqrt 3))))))
  (test "(sqrt 0) is 0" 0 (coeff-eval '(sqrt 0)))
  (test-assert "inexact coefficients are rejected"
               (raises? (lambda () (coeff-eval 0.5))))
  (test "rational to flonum" 0.2 (coeff->flonum 1/5))
  (test "surd to flonum" (- 1.0 (* 0.5 (sqrt 2.0)))
        (coeff->flonum (coeff-eval '(- 1 (* 1/2 (sqrt 2)))))))

;;;; ------------------------------------------------------------
(test-group "rooted trees"
  (test "tree counts by order (A000081)" '(1 1 2 4 9 20 48 115 286)
        (map (lambda (n) (length (rooted-trees n))) (iota 9 1)))
  (test "17 conditions up to order 5" 17 (length (trees-up-to 5)))
  (test "200 conditions up to order 8" 200 (length (trees-up-to 8)))
  (test "gamma of the bushy tree of order 4" 4 (tree-gamma '(() () ())))
  (test "gamma of the tall tree of order 4" 24 (tree-gamma '(((()))))))

;;;; ------------------------------------------------------------
(test-group "catalog validation"
  (for-each
   (lambda (tab)
     (test (format "~a validates" (tableau-name tab)) '() (tableau-validate tab))
     ;; The claimed order is the exact order: the conditions of order
     ;; p + 1 fail.
     (test (format "~a has exactly order ~a" (tableau-name tab) (tableau-order tab))
           (tableau-order tab)
           (weights-attained-order (tableau-A tab) (tableau-b tab) (+ 1 (tableau-order tab))))
     (when (tableau-bhat tab)
       (test (format "~a embedded weights have exactly order ~a"
                     (tableau-name tab) (tableau-embedded-order tab))
             (tableau-embedded-order tab)
             (weights-attained-order (tableau-A tab) (tableau-bhat tab)
                                     (+ 1 (tableau-embedded-order tab))))))
   catalog))

;;;; ------------------------------------------------------------
(test-group "structure"
  (test "explicit methods"
        '(explicit explicit explicit explicit)
        (map tableau-structure (list euler rk4 dopri5 fehlberg78)))
  (test "SDIRK" 'sdirk (tableau-structure sdirk2))
  (test "ESDIRK" 'esdirk (tableau-structure trapezoid))
  (test "fully implicit" '(implicit implicit implicit)
        (map tableau-structure (list gauss3 radau-iia3 lobatto-iiic3)))
  (test-assert "DOPRI5 is FSAL" (tableau-fsal? dopri5))
  (test-assert "RK4 is not FSAL" (not (tableau-fsal? rk4)))
  (test-assert "Radau IIA is stiffly accurate" (tableau-fsal? radau-iia3))
  (test "Gauss 3 radicand" 15 (tableau-radicand gauss3))
  (test "DOPRI5 has no radicand" #f (tableau-radicand dopri5))
  (test "catalog lookup" dopri5 (catalog-ref 'dopri5)))

;;;; ------------------------------------------------------------
(test-group "validation rejects known transcription errors"

  ;; ML/rklib/irk.sml writes the Gauss nodes with RAT 3 in place of
  ;; sqrt 3, because its rational type cannot hold a square root.
  (test-assert "irk.sml's Gauss tableau fails"
               (memq 'order
                     (failed-checks 'gauss2-irk
                                    '(order 4)
                                    '(c (+ 1/2 (* -1/6 3)) (+ 1/2 (* 1/6 3)))
                                    '(A (1/4 (+ 1/4 (* -1/6 3))) ((+ 1/4 (* 1/6 3)) 1/4))
                                    '(b 1/2 1/2))))

  ;; Verner 6(5) with the node c_7 = 115 in place of 1/15.
  (test-assert "Verner with c_7 = 115 fails the row sum"
               (memq 'row-sum
                     (failed-checks 'verner65-bad-c7
                                    '(order 6) '(embedded-order 5)
                                    '(c 0 1/6 4/15 2/3 5/6 1 115 1)
                                    (cons 'A (map (lambda (row) (map coeff->sexp* row))
                                                  (tableau-A-rows verner65)))
                                    '(b 3/40 0 875/2244 23/72 264/1955 0 125/11592 43/616)
                                    '(bhat 13/160 0 2375/5984 5/16 12/85 3/44))))

  ;; Overclaiming the order of DOPRI5's dense output fails.
  (test-assert "DOPRI5 dense output is not of order 5"
               (memq 'dense-order
                     (failed-checks 'dopri5-dense5
                                    '(order 5)
                                    (cons 'c (map coeff->sexp* (vector->list (tableau-c dopri5))))
                                    (cons 'A (map (lambda (row) (map coeff->sexp* row))
                                                  (tableau-A-rows dopri5)))
                                    (cons 'b (map coeff->sexp* (vector->list (tableau-b dopri5))))
                                    (cons 'dense (map (lambda (row) (map coeff->sexp* (vector->list row)))
                                                      (vector->list (tableau-dense dopri5))))
                                    '(dense-order 5))))

  ;; The misprint in Hairer, Norsett and Wanner: a_{13,10} = 19/41.
  (test-assert "Fehlberg 7(8) with a_{13,10} = 19/41 fails"
               (let ((rows (tableau-A-rows fehlberg78)))
                 (pair? (failures-of 'f78-misprint
                                     '(order 7) '(embedded-order 8)
                                     (cons 'c (map coeff->sexp* (vector->list (tableau-c fehlberg78))))
                                     (cons 'A (append (map (lambda (row) (map coeff->sexp* row))
                                                           (take rows 12))
                                                      (list (map coeff->sexp*
                                                                 (append (take (list-ref rows 12) 9)
                                                                         (list 19/41)
                                                                         (drop (list-ref rows 12) 10))))))
                                     (cons 'b (map coeff->sexp* (vector->list (tableau-b fehlberg78))))
                                     (cons 'bhat (map coeff->sexp* (vector->list (tableau-bhat fehlberg78))))))))

  ;; b(theta) = theta is Euler's interpolant, of dense order 1 only:
  ;; the theta^2 coefficient that order 2 needs is missing.
  (test-assert "a dense output of too low degree fails its claimed order"
               (memq 'dense-order
                     (failed-checks 'euler-dense2 '(order 1) '(c 0) '(A ()) '(b 1)
                                    '(dense (1)) '(dense-order 2))))
  (test "Euler's linear interpolant has dense order 1" '()
        (failures-of 'euler-dense1 '(order 1) '(c 0) '(A ()) '(b 1)
                     '(dense (1)) '(dense-order 1)))

  (test "mixed radicands are reported, not raised"
        '((radicand (2 3)))
        (map (lambda (p) (list (car p) (sort (cadr p) <)))
             (failures-of 'mixed '(order 1) '(c (sqrt 2) (sqrt 3))
                          '(A ((sqrt 2) 0) (0 (sqrt 3))) '(b 1 0))))

  (test-assert "define-tableau raises on a failing tableau"
               (raises? (lambda () (sexp->tableau 'bad '((order 2) (c 0 1) (A () (1)) (b 1 0))))))
  (test-assert "a wrong collocation tableau fails"
               (memq 'collocation
                     (failed-checks 'bad-colloc '(order 1) '(c 1/3 1)
                                    '(A (1/3 0) (1/2 1/2)) '(b 1/2 1/2) '(dense collocation)))))

;;;; ------------------------------------------------------------
(test-group "collocation dense output"
  ;; Gauss 2: b_i(theta) integrates the Lagrange basis on c.
  (let ((d (tableau-dense gauss2)))
    (test "Gauss 2 dense output has degree 2" 2 (vector-length (vector-ref d 0)))
    (test "b_1(theta) linear coefficient is 1/2 + sqrt(3)/2"
          '(+ 1/2 (* 1/2 (sqrt 3))) (coeff->sexp (vector-ref (vector-ref d 0) 0))))
  (test "Radau IIA 3 dense order is 3" 3 (tableau-dense-order radau-iia3))
  (test-assert "Radau IIA 3 is marked collocation" (tableau-prop radau-iia3 'collocation)))

;;;; ------------------------------------------------------------
(test-group "flonum lowering"
  (let ((f (tableau->f64 dopri5)))
    (test "DOPRI5 c_2" 0.2 (f64vector-ref (f64-tableau-c f) 1))
    (test "DOPRI5 e_7 = -1/40 rounded once" -0.025 (f64vector-ref (f64-tableau-e f) 6))
    (test "DOPRI5 a_43" (exact->inexact* 32/9) (f64vector-ref (vector-ref (f64-tableau-A f) 3) 2)))
  (let ((f (tableau->f64 gauss2)))
    (test "Gauss 2 c_1" (coeff->flonum (coeff-eval '(- 1/2 (* 1/6 (sqrt 3)))))
          (f64vector-ref (f64-tableau-c f) 0))
    ;; c_1 = 0.211..., in [1/8, 1/4), where one ulp is 2^-55.
    (test-assert "Gauss 2 c_1 within one ulp of the float formula"
                 (<= (abs (- (f64vector-ref (f64-tableau-c f) 0) (- 0.5 (/ (sqrt 3.0) 6.0))))
                     (expt 2.0 -55)))))

;;;; ------------------------------------------------------------
(test-group "RCL lowering matches rk.sml"

  ;; Compare two RCL s-expressions field by field; flonums must be
  ;; identical, so equal? on the parsed numbers is the right test.
  ;; Trailing zero numerators carry no arithmetic (see tableau->rcl)
  ;; and are removed from both sides first.
  (define (strip-zeros ns) (reverse (drop-while zero? (reverse ns))))
  (define (normalize-rcl r) (cons (car r) (strip-zeros (cdr r))))
  (define (normalize key xs)
    (case key
      ((as ws) (map normalize-rcl xs))
      ((bs ds) (normalize-rcl xs))
      (else xs)))
  (define (field sexp key) (normalize key (cdr (assq key sexp))))

  (define (check-against oracle-file skip)
    (for-each
     (lambda (expected)
       (let* ((name (car (field expected 'name)))
              (ours (rcl-tableau->sexp (tableau->rcl (catalog-ref name)))))
         (for-each
          (lambda (key)
            (unless (member (list name key) skip)
              (test (format "~a ~a" name key) (field expected key) (field ours key))))
          (filter (lambda (k) (assq k expected)) '(cs as bs ds ws)))))
     (read-all (data-file oracle-file))))

  (check-against "rcl-salt.scm" '())
  (check-against "rcl-rklib.scm" '())

  (test-assert "surd tableaus have no RCL form"
               (raises? (lambda () (tableau->rcl gauss2)))))

(include "explicit-solver.scm")
(include "solver-step-edges.scm")
(include "events.scm")
(include "step-scheduler.scm")
(include "hybrid.scm")
(include "solver-events.scm")
(include "crunch-units.scm")
(include "stepper-codegen.scm")
(include "crunch-hybrid.scm")

(test-end "ode")
(test-exit)
