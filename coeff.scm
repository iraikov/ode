;;;; coeff.scm
;;;;
;;;; Exact Butcher tableau coefficients.
;;;;
;;;; A coefficient is a number of the field Q(sqrt k): either an exact
;;;; rational number, or a surd a + b*sqrt(k), where a and b are exact
;;;; rationals, b is not zero, and k is a square-free integer greater
;;;; than one.  Explicit methods need only rationals; Gauss, Radau and
;;;; Lobatto methods need one square root each (sqrt 3, sqrt 6, sqrt 15,
;;;; and so on).  Within one computation all surds must share the same
;;;; radicand k; mixing radicands is an error, since the result would
;;;; leave the field.
;;;;
;;;; Coefficients are written in tableau sources as small expressions:
;;;;
;;;;   1/5   -56/15   (sqrt 3)   (+ 1/2 (* -1/6 (sqrt 3)))   (/ 4 (- 6 (sqrt 6)))
;;;;
;;;; and read with coeff-eval.  Inexact numbers are rejected, so every
;;;; coefficient is exact until it is converted to a flonum, which
;;;; coeff->flonum does with a correctly rounded result for rationals
;;;; and an error far below one ulp for surds.

(module ode-coeff

  (coeff? exact-rational? surd?
   make-coeff coeff-rational-part coeff-surd-part coeff-radicand
   c+ c- c* c/ cneg cinv c= czero? cone? csum cprod cexpt
   coeff-eval coeff->sexp coeff->flonum)

  (import (scheme base) (scheme inexact) (chicken base) datatype matchable srfi-1)

  ;; Square-free surd a + b*sqrt(k).
  (define-datatype surd surd?
    (Surd (a exact-rational?) (b exact-rational?) (k exact-integer?)))

  (define (exact-rational? x)
    (and (number? x) (exact? x) (rational? x)))

  (define (coeff? x)
    (or (exact-rational? x) (surd? x)))

  ;; Split k into m^2 * r with r square-free; returns (values m r).
  (define (square-free-split k)
    (let loop ((k k) (p 2) (m 1))
      (cond ((> (* p p) k) (values m k))
            ((zero? (remainder k (* p p)))
             (loop (quotient k (* p p)) p (* m p)))
            (else (loop k (+ p 1) m)))))

  ;; Build the canonical coefficient a + b*sqrt(k).
  (define (make-coeff a b k)
    (unless (and (exact-rational? a) (exact-rational? b) (exact-integer? k) (positive? k))
      (error 'make-coeff "invalid surd components" a b k))
    (if (zero? b)
        a
        (let-values (((m r) (square-free-split k)))
          (if (= r 1)
              (+ a (* b m))
              (Surd a (* b m) r)))))

  (define (coeff-rational-part x)
    (if (surd? x) (cases surd x (Surd (a b k) a)) x))

  (define (coeff-surd-part x)
    (if (surd? x) (cases surd x (Surd (a b k) b)) 0))

  ;; The radicand of a surd, or #f for a rational.
  (define (coeff-radicand x)
    (if (surd? x) (cases surd x (Surd (a b k) k)) #f))

  ;; Common radicand of two coefficients, or #f if both are rational.
  (define (common-radicand who x y)
    (let ((kx (coeff-radicand x)) (ky (coeff-radicand y)))
      (cond ((and kx ky (not (= kx ky)))
             (error who "coefficients with different radicands" (coeff->sexp x) (coeff->sexp y)))
            (else (or kx ky)))))

  (define (c+ x y)
    (if (and (exact-rational? x) (exact-rational? y))
        (+ x y)
        (make-coeff (+ (coeff-rational-part x) (coeff-rational-part y))
                    (+ (coeff-surd-part x) (coeff-surd-part y))
                    (common-radicand 'c+ x y))))

  (define (cneg x)
    (if (exact-rational? x)
        (- x)
        (make-coeff (- (coeff-rational-part x)) (- (coeff-surd-part x)) (coeff-radicand x))))

  (define (c- x y) (c+ x (cneg y)))

  (define (c* x y)
    (if (and (exact-rational? x) (exact-rational? y))
        (* x y)
        (let ((k (common-radicand 'c* x y))
              (a1 (coeff-rational-part x)) (b1 (coeff-surd-part x))
              (a2 (coeff-rational-part y)) (b2 (coeff-surd-part y)))
          (make-coeff (+ (* a1 a2) (* b1 b2 k))
                      (+ (* a1 b2) (* a2 b1))
                      k))))

  ;; 1/(a + b sqrt k) = (a - b sqrt k) / (a^2 - k b^2); the denominator
  ;; is nonzero because k is not a perfect square.
  (define (cinv x)
    (cond ((exact-rational? x)
           (when (zero? x) (error 'cinv "division by zero"))
           (/ 1 x))
          (else
           (let* ((a (coeff-rational-part x)) (b (coeff-surd-part x)) (k (coeff-radicand x))
                  (n (- (* a a) (* k b b))))
             (make-coeff (/ a n) (/ (- b) n) k)))))

  (define (c/ x y) (c* x (cinv y)))

  (define (c= x y)
    (and (= (coeff-rational-part x) (coeff-rational-part y))
         (= (coeff-surd-part x) (coeff-surd-part y))
         (or (exact-rational? x) (exact-rational? y)
             (= (coeff-radicand x) (coeff-radicand y)))))

  (define (czero? x) (and (exact-rational? x) (zero? x)))
  (define (cone? x) (and (exact-rational? x) (= x 1)))

  (define (csum xs) (fold (lambda (x acc) (c+ acc x)) 0 xs))
  (define (cprod xs) (fold (lambda (x acc) (c* acc x)) 1 xs))

  (define (cexpt x n)
    (if (zero? n) 1 (c* x (cexpt x (- n 1)))))

  ;; Read a coefficient expression (see the module header).
  (define (coeff-eval e)
    (match e
      ((? exact-rational? x) x)
      ((? number? x)
       (error 'coeff-eval "inexact coefficient; write it as an exact rational" x))
      (('sqrt 0) 0)
      (('sqrt (? exact-integer? n)) (make-coeff 0 1 n))
      (('+ . es) (csum (map coeff-eval es)))
      (('- e1) (cneg (coeff-eval e1)))
      (('- e1 . es) (c- (coeff-eval e1) (csum (map coeff-eval es))))
      (('* . es) (cprod (map coeff-eval es)))
      (('/ e1) (cinv (coeff-eval e1)))
      (('/ e1 . es) (c/ (coeff-eval e1) (cprod (map coeff-eval es))))
      (else (error 'coeff-eval "malformed coefficient expression" e))))

  ;; Inverse of coeff-eval, for printing.
  (define (coeff->sexp x)
    (if (exact-rational? x)
        x
        (let ((a (coeff-rational-part x)) (b (coeff-surd-part x)) (k (coeff-radicand x)))
          (let ((s (if (= b 1) `(sqrt ,k) `(* ,b (sqrt ,k)))))
            (if (zero? a) s `(+ ,a ,s))))))

  ;; Bits of precision used for the rational approximation of sqrt(k).
  (define sqrt-precision-bits 256)

  ;; Convert to the nearest flonum.  For a surd, sqrt(k) is replaced by
  ;; an exact rational within 2^-256 of it, so a + b*sqrt(k) is formed
  ;; exactly before a single final rounding; this avoids the
  ;; cancellation that a + b*(sqrt k) in floating point can suffer.
  (define (coeff->flonum x)
    (if (exact-rational? x)
        (inexact x)
        (let* ((a (coeff-rational-part x)) (b (coeff-surd-part x)) (k (coeff-radicand x))
               (scale (expt 2 sqrt-precision-bits))
               (s (/ (exact-integer-sqrt-floor (* k scale scale)) scale)))
          (inexact (+ a (* b s))))))

  (define (exact-integer-sqrt-floor n)
    (call-with-values (lambda () (exact-integer-sqrt n)) (lambda (s r) s)))

) ; end module ode-coeff
