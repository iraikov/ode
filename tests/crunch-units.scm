;;;; tests/crunch-units.scm
;;;;
;;;; Tests for CRUNCH units and linking (ode-crunch): local and exported
;;;; names, the shadowing check, renaming at link time, references between
;;;; units, the errors of linking, module IDs, and compiled and interpreted
;;;; kernels of two units that define the same local name.  Included from
;;;; run.scm before stepper-codegen.scm.

(test-group "CRUNCH units"
  (define factor 2.0)
  (define a
    (crunch-unit a (export scale)
      (: (scale f64vector f64vector) void)
      (define (scale v out)
        (let ((n (f64vector-length v)))
          (do ((i 0 (+ i 1))) ((= i n))
            (f64vector-set! out i (* ,factor (f64vector-ref v i))))))
      (: (unused f64vector) void)
      (define (unused v) (f64vector-set! v 0 0.0))))
  (define b
    (crunch-unit b
      (: (scale f64vector f64vector) void)
      (define (scale v out)
        (let ((n (f64vector-length v)))
          (do ((i 0 (+ i 1))) ((= i n))
            (f64vector-set! out i (* 3.0 (f64vector-ref v i))))))))
  (define c
    (crunch-unit c
      (: (twice f64vector f64vector f64vector) void)
      (define (twice v tmp out)
        (begin (,(unit-ref a 'scale) v tmp) (,(unit-ref a 'scale) tmp out)))))
  (define install
    `((a . ,(unit-ref a 'scale)) (b . ,(unit-ref b 'scale)) (c . ,(unit-ref c 'twice))))

  (test "local names" '(scale unused) (crunch-unit-locals a))
  (test "an export clause limits the exports" '(scale) (crunch-unit-exports a))
  (test "without one every local name is exported" '(scale) (crunch-unit-exports b))
  (test-assert "unquote inserts Scheme values"
               (substring-index "(* 2.0 (f64vector-ref v i))" (format "~s" (crunch-unit-forms a))))
  (test-assert "an unexported name has no reference" (raises? (lambda () (unit-ref a 'unused))))
  (test-assert "a parameter shadowing a local name is an error"
               (raises? (lambda () (crunch-unit s (define (f x) x) (define (g f) f)))))
  (test-assert "a let binding shadowing a local name is an error"
               (raises? (lambda () (crunch-unit s (define (f x) x) (define (g x) (let ((f x)) f))))))
  (test-assert "a do variable shadowing a local name is an error"
               (raises? (lambda () (crunch-unit s (define (f x) x) (define (g x) (do ((f 0 (+ f 1))) ((= f x))))))))
  (test-assert "quoted data is not a binding"
               (crunch-unit? (crunch-unit s (define (f x) x) (define (g x) '(let ((f 1)) f)))))

  (test-assert "two units with the same name are an error"
               (raises? (lambda () (crunch-link-units (list a (crunch-unit a (define (z v) v))) '()))))
  (test-assert "names that give the same C name are an error"
               (raises? (lambda ()
                          (crunch-link-units (list (crunch-unit p_q (define (r v) v))
                                                   (crunch-unit p (define (q_r v) v)))
                                             '()))))
  (test-assert "a reference to a unit that is not linked is an error"
               (raises? (lambda () (crunch-link-units (list c) '()))))

  (let* ((m (crunch-link-units (list a b c) install))
         (id (linked-module-id m))
         (text (linked-module-text m)))
    (test-assert "local names are renamed with the module ID"
                 (and (substring-index (string-append "a_" id "_scale") text)
                      (substring-index (string-append "b_" id "_scale") text)
                      (substring-index (string-append "c_" id "_twice") text)))
    (test-assert "the hashed code has no ID"
                 (and (substring-index "a_scale" (linked-module-key m))
                      (not (substring-index id (linked-module-key m)))))
    (test "the same code gives the same ID" id (linked-module-id (crunch-link-units (list a b c) install)))
    (test-assert "different code gives a different ID"
                 (not (equal? id (linked-module-id (crunch-link-units (list a b) (take install 2))))))

    (let ((cache (create-temporary-directory)))
      (define (results K)
        (let ((v (f64vector 1.0 -0.5)) (tmp (make-f64vector 2)) (out (make-f64vector 2)))
          (list (begin ((alist-ref 'a K) v out) (f64vector->list out))
                (begin ((alist-ref 'b K) v out) (f64vector->list out))
                (begin ((alist-ref 'c K) v tmp out) (f64vector->list out)))))
      (receive (K compiled?) (crunch-compile-module m cache-directory: cache)
        (test-assert "the module compiles" compiled?)
        (test "each unit's kernels use its own definitions"
              '((2.0 -1.0) (3.0 -1.5) (4.0 -2.0)) (results K))
        (receive (KI c2) (crunch-compile-module m backend: 'interpreted)
          (test "interpreted equals compiled" (results K) (results KI))))
      (receive (K compiled?) (crunch-compile-module (crunch-link-units (list a b c) install)
                                                    cache-directory: cache)
        (test-assert "a module linked again is loaded from the cache" compiled?))
      (delete-directory cache #t))))
