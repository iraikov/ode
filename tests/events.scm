;;;; tests/events.scm
;;;;
;;;; Tests for the event primitives (ode-events): crossing
;;;; classification, aggregation over thresholds, threshold cleanup,
;;;; compensated summation and the root finders.  Included from run.scm.

(test-group "event primitives"
  (define fe float-eps)
  (define (kind+index c) (and c (list (crossing-kind c) (crossing-index c))))

  ;; thr2: every cell of the (sign v1, sign v2) table, and the
  ;; float-eps boundary of the (-, +) cell.
  (for-each
   (lambda (case)
     (apply (lambda (name v1 v2 expected)
              (test (string-append "thr2 " name) expected (kind+index (thr2 0 v1 v2))))
            case))
   `(("(-,+)" -1.0 1.0 (mid 0))
     ("(-,0)" -1.0 0.0 (far 0))
     ("(0,+)" 0.0 1.0 (near 0))
     ("(+,-)" 1.0 -1.0 #f)
     ("(+,0)" 1.0 0.0 #f)
     ("(0,-)" 0.0 -1.0 #f)
     ("(+,+)" 1.0 1.0 #f)
     ("(-,-)" -1.0 -1.0 #f)
     ("(0,0)" 0.0 0.0 #f)
     ("|v1| above float-eps" ,(* -2.0 fe) 1.0 (mid 0))
     ("|v1| below float-eps" ,(* -0.5 fe) 1.0 (near 0))
     ("|v1| = float-eps (strict comparison)" ,(- fe) 1.0 (near 0))
     ("negative zero has sign 0" -0.0 1.0 (near 0))))
  (test "thr2 carries the index" '(mid 7) (kind+index (thr2 7 -1.0 1.0)))

  ;; posdetect
  (let ((e (f64vector -1.0 -1.0 1.0)) (e2 (f64vector 1.0 0.0 2.0)))
    (test "posdetect: classified thresholds, highest index first"
          '((far 1) (mid 0))
          (map (lambda (t) (kind+index (car t))) (posdetect 0.0 e 1.0 e2 #f)))
    (test "posdetect: values carried" '(-1.0 0.0) (cdr (car (posdetect 0.0 e 1.0 e2 #f))))
    (test "posdetect: excl skips a crossing index" '((mid 0))
          (map (lambda (t) (kind+index (car t))) (posdetect 0.0 e 1.0 e2 1)))
    (test "posdetect: zero-length step has no crossings" '() (posdetect 1.0 e 1.0 e2 #f))
    (test "posdetect: negative step has no crossings" '() (posdetect 1.0 e 0.5 e2 #f))
    (test "posdetect: excl bypasses the zero-length guard" '((mid 0))
          (map (lambda (t) (kind+index (car t))) (posdetect 1.0 e 1.0 e2 1))))

  ;; fixthr / resthr
  (test "fixthr-s at float-eps" 0.0 (fixthr-s fe))
  (test "fixthr-s below float-eps" 0.0 (fixthr-s (* 0.5 fe)))
  (test "fixthr-s above float-eps" (* 2.0 fe) (fixthr-s (* 2.0 fe)))
  (test "fixthr-s negative below" 0.0 (fixthr-s (* -0.5 fe)))
  (test "fixthr-s negative above" (* -2.0 fe) (fixthr-s (* -2.0 fe)))
  (let ((v (f64vector (* 0.5 fe) 1.0 (* -0.5 fe) -2.0 fe)))
    (test "fixthr! zeroes exactly the small entries" (f64vector 0.0 1.0 0.0 -2.0 0.0) (fixthr! v)))
  (test "resthr! zeroes one index" (f64vector 1.0 0.0 3.0) (resthr! (f64vector 1.0 2.0 3.0) 1))

  ;; csum keeps the rounding error of many small additions
  (let loop ((k 0) (x 0.0) (cx 0.0) (naive 0.0))
    (if (= k 100000)
        (begin
          (test-assert (format "csum: error ~a below naive sum's ~a" (abs (- x 10.0)) (abs (- naive 10.0)))
                       (< (abs (- x 10.0)) (abs (- naive 10.0))))
          (test-assert "csum: within 2 ulp of 10" (<= (abs (- x 10.0)) (* 4.0 flonum-epsilon 10.0))))
        (let-values (((x2 cx2) (csum x cx 1e-4)))
          (loop (+ k 1) x2 cx2 (+ naive 1e-4)))))

  ;; tolerant comparisons
  (test-assert "signal-gte equal" (signal-gte 1.0 1.0))
  (test-assert "signal-gt needs a relative margin" (not (signal-gt (+ 1.0 1e-16) 1.0)))
  (test-assert "signal-lt" (signal-lt 1.0 2.0))

  ;; Root finders on the test functions of salt's findroot.sml
  (define (cubic x) (- (+ (- (* 4.0 x x x) (* 16.0 x x)) (* 17.0 x)) 4.0))
  (define (double-root x) (* (+ x 3.0) (- x 1.0) (- x 1.0)))
  (define (tan2x x) (- (tan x) (* 2.0 x)))
  (for-each
   (lambda (finder name)
     (test-assert (string-append name ": cubic root 1")
                  (< (abs (- (finder cubic 0.0 1.0 1e-15) 0.3285384586114149)) 1e-12))
     (test-assert (string-append name ": cubic root 2")
                  (< (abs (- (finder cubic 1.0 2.0 1e-15) 1.2646582900644197)) 1e-12))
     (test-assert (string-append name ": cubic root 3")
                  (< (abs (- (finder cubic 2.0 3.0 1e-15) 2.4068032513241651)) 1e-12))
     ;; [-4, 4/3] holds the simple root -3 and the double root 1; either
     ;; is a zero of f
     (test-assert (string-append name ": a root of (x+3)(x-1)^2")
                  (let ((x (finder double-root -4.0 (/ 4.0 3.0) 1e-15)))
                    (or (< (abs (- x -3.0)) 1e-12) (< (abs (- x 1.0)) 1e-7))))
     (test-assert (string-append name ": tan x = 2x")
                  (< (abs (- (finder tan2x 0.5 1.5 1e-15) 1.16556118520721)) 1e-12)))
   (list brent illinois)
   (list "brent" "illinois"))
  ;; brent reproduces salt's FindRoot.brent bit for bit (same operation
  ;; order in the test functions as in the SML oracle).
  (let ((fns `((cubic-0-1 ,cubic 0.0 1.0) (cubic-1-2 ,cubic 1.0 2.0) (cubic-2-3 ,cubic 2.0 3.0)
               (double-root ,double-root -4.0 ,(/ 4.0 3.0)) (tan2x ,tan2x 0.5 1.5)
               (lin ,(lambda (x) (- x 0.3)) 0.0 1.0)
               (quad ,(lambda (x) (- (* x x) 0.5)) 0.0 1.0)
               (expm ,(lambda (x) (- (exp x) 1.5)) 0.0 1.0))))
    (for-each
     (lambda (entry)
       (let ((c (assq (car entry) fns)))
         (test (format "brent bit for bit: ~a" (car entry))
               (bits->flonum (cadr entry))
               (brent (cadr c) (caddr c) (cadddr c) 1e-15))))
     (read-all (data-file "findroot-brent.scm"))))
  (test "brent: no sign change from 0 to a positive end gives 0" 0.0
        (brent (lambda (x) (+ x 1.0)) 0.0 1.0 1e-15))
  (test-assert "brent: no sign change elsewhere is an error"
               (raises? (lambda () (brent (lambda (x) (+ x 1.0)) 0.5 1.0 1e-15))))
  (test-assert "illinois: no bracket is an error"
               (raises? (lambda () (illinois (lambda (x) (+ x 1.0)) 0.5 1.0 1e-15)))))
