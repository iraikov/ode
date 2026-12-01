;; Check transcriptions of the Muir-Owren (1993) CMIRK families and the
;; order-6 scheme with ode-tableau's validator.
(import (scheme base) (chicken base) (chicken format) (chicken condition)
        srfi-1 ode-coeff ode-tableau)

;; Polynomials: coefficient lists, lowest degree first.
(define (p+ p q) (cond ((null? p) q) ((null? q) p) (else (cons (+ (car p) (car q)) (p+ (cdr p) (cdr q))))))
(define (p* p q) (if (null? p) '() (p+ (map (lambda (x) (* (car p) x)) q) (cons 0 (p* (cdr p) q)))))
(define (ps k p) (map (lambda (x) (* k x)) p))
(define (peval p x) (fold-right (lambda (a acc) (+ a (* x acc))) 0 p))
(define theta '(0 1))
(define (integral p) (cons 0 (map (lambda (a k) (/ a (+ k 1))) p (iota (length p)))))
;; int_0^theta of the Lagrange basis polynomial for node i of nodes.
(define (lagrange-weight nodes i)
  (let ((ci (list-ref nodes i)))
    (integral
     (fold (lambda (j acc)
             (if (= j i) acc
                 (let ((cj (list-ref nodes j)))
                   (p* acc (list (/ (- cj) (- ci cj)) (/ 1 (- ci cj)))))))
           '(1) (iota (length nodes))))))
(define (trim p) (reverse (drop-while zero? (reverse p))))
(define (poly= p q) (equal? (trim p) (trim q)))

;; Build and validate a CMIRK given v, X rows (strictly lower, ragged),
;; and weight polynomials (with zero constant term).  c is computed as
;; v + X e and compared with the stated c.
(define (cmirk name order c v X bpolys)
  (let* ((s (length v))
         (b (map (lambda (p) (peval p 1)) bpolys))
         (Xf (map (lambda (row) (append row (make-list (- s (length row)) 0))) X))
         (A (map (lambda (vi row) (map (lambda (xij bj) (+ xij (* vi bj))) row b)) v Xf))
         (cc (map (lambda (vi row) (+ vi (fold + 0 row))) v Xf))
         (dense (map (lambda (p) (let ((t (trim p))) (if (null? t) '() (cdr t)))) bpolys)))
    (unless (every zero? (map (lambda (p) (if (null? p) 0 (car p))) bpolys))
      (print name ": weight polynomial with nonzero constant term"))
    (let* ((tab (make-tableau name order: order c: cc A: A b: b
                              dense: dense dense-order: order))
           (failures (tableau-validate tab)))
      (print (format "~a: c ~a; validate ~a; attained step order ~a; structure ~a"
                     name (if (equal? cc c) "matches" (list 'MISMATCH cc 'expected c))
                     (if (null? failures) "ok" (map car failures))
                     (weights-attained-order (tableau-A tab) (tableau-b tab) (+ order 2))
                     (tableau-structure tab)))
      tab)))

;; ---------------- order 1 ----------------
(cmirk 'o1-explicit-euler 1 '(0) '(0) '(()) (list '(0 1)))
(cmirk 'o1-implicit-euler 1 '(1) '(1) '(()) (list '(0 1)))

;; ---------------- order 2, C(1) family: c1, c2, v2 ----------------
(define (o2c1 c1 c2 v2)
  (cmirk (string->symbol (format "o2-C1 c1=~a c2=~a v2=~a" c1 c2 v2)) 2
         (list c1 c2) (list c1 v2) (list '() (list (- c2 v2)))
         (list (ps (/ 1 (- c2 c1)) (p* theta (list c2 -1/2)))
               (ps (/ 1 (- c1 c2)) (p* theta (list c1 -1/2))))))
(o2c1 1/3 1 1/2)
(o2c1 0 2/3 1/5)

;; ---------------- order 2, C(2) family: c2 ----------------
(define (o2c2 c2)
  (cmirk (string->symbol (format "o2-C2 c2=~a" c2)) 2
         (list 0 c2) (list 0 (* c2 c2)) (list '() (list (* c2 (- 1 c2))))
         (list (ps (/ 1 c2) (p* theta (list c2 -1/2)))
               (list 0 0 (/ 1 (* 2 c2))))))
(o2c2 1)      ; trapezoidal rule
(o2c2 2/3)

;; ---------------- order 3, C(2) family: c2, c3, v3 ----------------
(define (o3c2 c2 c3 v3)
  (cmirk (string->symbol (format "o3-C2 c2=~a c3=~a v3=~a" c2 c3 v3)) 3
         (list 0 c2 c3) (list 0 (* c2 c2) v3)
         (list '() (list (* c2 (- 1 c2)))
               (list (- c3 v3 (/ (- (* c3 c3) v3) (* 2 c2))) (/ (- (* c3 c3) v3) (* 2 c2))))
         (list (ps (/ 1 (* 6 c2 c3)) (p* theta (list (* 6 c2 c3) (* -3 (+ c2 c3)) 2)))
               (ps (/ 1 (* 6 c2 (- c3 c2))) (p* '(0 0 1) (list (* 3 c3) -2)))
               (ps (/ 1 (* 6 c3 (- c2 c3))) (p* '(0 0 1) (list (* 3 c2) -2))))))
(o3c2 1 1/2 1/3)
(o3c2 2/3 1/4 1/7)

;; ---------------- order 3, C(3) family: c3 ----------------
(define (o3c3 c3)
  (cmirk (string->symbol (format "o3-C3 c3=~a" c3)) 3
         (list 0 1 c3) (list 0 1 (* c3 c3 (- 3 (* 2 c3))))
         (list '() '(0) (list (* c3 (- c3 1) (- c3 1)) (* c3 c3 (- c3 1))))
         (list (ps (/ 1 (* 6 c3)) (p* theta (list (* 6 c3) (* -3 (+ 1 c3)) 2)))
               (ps (/ 1 (* 6 (- c3 1))) (p* '(0 0 1) (list (* 3 c3) -2)))
               (ps (/ 1 (* 6 c3 (- c3 1))) (p* '(0 0 1) (list -3 2))))))
(o3c3 1/2)    ; 3-point Lobatto
(o3c3 1/3)

;; ---------------- order 4, C(3) family: c3, c4, v4 ----------------
(define (o4 c3 c4 v4)
  (let* ((d2 (- (* c4 c4) v4)) (d3 (- (* c4 c4 c4) v4))
         (alpha (+ (* 6 c3 (- c4 v4)) (* -3 c3 d2) (* -3 d2) (* 2 d3)))
         (gamma (- (* 3 c3 d2) (* 2 d3)))
         (bp (lambda (k p) (p* '(0 0 1) (ps k p)))))
    (cmirk (string->symbol (format "o4 c3=~a c4=~a v4=~a" c3 c4 v4)) 4
           (list 0 1 c3 c4) (list 0 1 (* c3 c3 (- 3 (* 2 c3))) v4)
           (list '() '(0) (list (* c3 (- c3 1) (- c3 1)) (* c3 c3 (- c3 1)))
                 (list (/ alpha (* 6 c3)) (/ gamma (* 6 (- c3 1)))
                       (/ (+ (* -3 d2) (* 2 d3)) (* 6 c3 (- c3 1)))))
           (list (ps (/ -1 (* 12 c3 c4))
                     (p* theta (list (* -12 c3 c4) (* 6 (+ c3 c4 (* c3 c4))) (* -4 (+ 1 c3 c4)) 3)))
                 (bp (/ 1 (* 12 (- c3 1) (- c4 1))) (list (* 6 c3 c4) (* -4 (+ c3 c4)) 3))
                 (bp (/ 1 (* 12 c3 (- c3 1) (- c3 c4))) (list (* 6 c4) (* -4 (+ c4 1)) 3))
                 (bp (/ 1 (* 12 c4 (- c4 1) (- c4 c3))) (list (* 6 c3) (* -4 (+ c3 1)) 3))))))
(define o4a (o4 1/2 1/4 1/8))
(define o4b (o4 1/3 3/4 1/5))
;; The paper: b_r(theta) = int_0^theta L_r over {0, 1, c3, c4}.
(print "o4 weights equal Lagrange integrals over {0,1,1/2,1/4}: "
       (every (lambda (i)
                (poly= (cons 0 (vector->list (vector-ref (tableau-dense o4a) i)))
                       (lagrange-weight '(0 1 1/2 1/4) i)))
              (iota 4)))

;; ---------------- order 5 family: c3, c4, c5, c6, v5, v6, x61 ----------------
(define printed-v4? #f)
(define (o5 c3 c4 c5 c6 v5 v6 x61)
  (let* ((v4 (/ (* c4 c4 (+ (* 3 c4 c4) (* -4 c3 c4) (* 6 c3) (if printed-v4? (- c4) (* -4 c4)))) (- (* 2 c3) 1)))
         (x41 (/ (* c4 (- c4 1) (- c4 1) (+ (* 4 c3 c3) (* -3 c3 c4) (* -2 c3) c4))
                 (* 2 c3 (- (* 2 c3) 1))))
         (x42 (/ (* c4 c4 (- c4 1) (+ (* 4 c3 c3) (* -3 c3 c4) (* 2 c4) (* -3 c3)))
                 (* 2 (- c3 1) (- (* 2 c3) 1))))
         (x43 (/ (* c4 c4 (- c4 1) (- c4 1)) (* 2 c3 (- c3 1) (- (* 2 c3) 1))))
         (e (lambda (k c v) (- (expt c k) v)))
         (x51 (/ (+ (* 12 c3 c4 (- c5 v5)) (* -6 (+ c3 c4 (* c3 c4)) (e 2 c5 v5))
                    (* 4 (+ c3 c4 1) (e 3 c5 v5)) (* -3 (e 4 c5 v5)))
                 (* 12 c3 c4)))
         (x52 ((if printed-v4? - +) (/ (+ (* 6 c3 c4 (e 2 c5 v5)) (* -4 (+ c3 c4) (e 3 c5 v5)) (* 3 (e 4 c5 v5)))
                    (* 12 (- c3 1) (- c4 1)))))
         (x53 (/ (+ (* 6 c4 (e 2 c5 v5)) (* -4 (+ c4 1) (e 3 c5 v5)) (* 3 (e 4 c5 v5)))
                 (* 12 c3 (- c3 1) (- c3 c4))))
         (x54 (/ (+ (* 6 c3 (e 2 c5 v5)) (* -4 (+ c3 1) (e 3 c5 v5)) (* 3 (e 4 c5 v5)))
                 (* 12 c4 (- c4 1) (- c4 c3))))
         (r (- c6 v6 x61))
         (x62 (/ (+ (* 12 c3 c4 c5 r) (* -6 (+ (* c3 c4) (* c3 c5) (* c4 c5)) (e 2 c6 v6))
                    (* 4 (+ c3 c4 c5) (e 3 c6 v6)) (* -3 (e 4 c6 v6)))
                 (* 12 (- c3 1) (- c4 1) (- c5 1))))
         (x63 (/ (+ (* 12 c4 c5 r) (* -6 (+ c4 c5 (* c4 c5)) (e 2 c6 v6))
                    (* 4 (+ 1 c4 c5) (e 3 c6 v6)) (* -3 (e 4 c6 v6)))
                 (* 12 (- 1 c3) (- c4 c3) (- c5 c3))))
         (x64 (/ (+ (* 12 c3 c5 r) (* -6 (+ c3 c5 (* c3 c5)) (e 2 c6 v6))
                    (* 4 (+ 1 c3 c5) (e 3 c6 v6)) (* -3 (e 4 c6 v6)))
                 (* 12 (- 1 c4) (- c3 c4) (- c5 c4))))
         (x65 (/ (+ (* 12 c3 c4 r) (* -6 (+ c3 c4 (* c3 c4)) (e 2 c6 v6))
                    (* 4 (+ 1 c3 c4) (e 3 c6 v6)) (* -3 (e 4 c6 v6)))
                 (* 12 (- 1 c5) (- c3 c5) (- c4 c5))))
         (nodes (list 0 1 c4 c5 c6)))
    (cmirk (string->symbol (format "o5 c3..c6=~a,~a,~a,~a v5=~a v6=~a x61=~a" c3 c4 c5 c6 v5 v6 x61)) 5
           (list 0 1 c3 c4 c5 c6)
           (list 0 1 (* c3 c3 (- 3 (* 2 c3))) v4 v5 v6)
           (list '() '(0) (list (* c3 (- c3 1) (- c3 1)) (* c3 c3 (- c3 1)))
                 (list x41 x42 x43) (list x51 x52 x53 x54) (list x61 x62 x63 x64 x65))
           (list (lagrange-weight nodes 0) (lagrange-weight nodes 1) '()
                 (lagrange-weight nodes 2) (lagrange-weight nodes 3) (lagrange-weight nodes 4)))))
(o5 1/3 1/4 3/4 1/2 1/5 2/7 1/9)
(o5 1/5 2/5 3/5 4/5 1/3 1/2 0)

;; ---------------- order 6: the paper's numeric scheme ----------------
(define printed-b8? #f)
(define (o6 x53)
  (let ((bs (list (ps -1/216 (p* theta '(-216 1134 -2968 4113 -2880 800)))
                  (ps 1/216 (p* '(0 0 1) '(108 -684 1713 -1920 800)))
                  '() '()
                  (ps 64/189 (p* '(0 0 1) '(54 -234 411 -330 100)))
                  (ps -64/189 (p* '(0 0 1) '(18 -110 261 -270 100)))
                  (ps -125/1512 (p* '(0 0 1) '(270 -1440 2865 -2496 800)))
                  (ps (if printed-b8? -125/1512 125/1512) (p* '(0 0 1) '(180 -1060 2385 -2304 800))))))
    (cmirk (string->symbol (format "o6 printed table, x53=~a" x53)) 6
           '(0 1 1/8 7/8 1/4 3/4 2/5 3/5)
           '(0 1 11/256 1813/1280 37/928 441/928 2/5 3/5)
           (list '() '(0) '(49/512 -7/512) '(203/512 -609/2560 -7/10)
                 (list 387/12992 39/12992 x53 -15/812)
                 '(1791/12992 -877/12992 -265/812 25/812 1/2)
                 '(694/109375 -8114/328125 265424/1640625 -5008/328125 566/46875 -10954/78125)
                 '(0 -37292/815625 204368/1359375 -3856/271875 -88514/815625 -550682/3171875 8756/45675))
           bs)))
(o6 159/182)
(define o6t (o6 159/812))
(let ((nodes '(0 1 1/4 3/4 2/5 3/5)))
  (print "o6 printed weights equal Lagrange integrals over {0,1,c5..c8}: "
         (every (lambda (i j)
                  (poly= (cons 0 (vector->list (vector-ref (tableau-dense o6t) i)))
                         (lagrange-weight nodes j)))
                '(0 1 4 5 6 7) '(0 1 2 3 4 5))))
(print "o6 b = b(1): " (vector->list (tableau-b o6t)))

;; Stage order: largest k with C(k) for each stage (A = X + v b^T).
(define (stage-orders tab)
  (let* ((A (tableau-A tab)) (c (tableau-c tab)) (s (vector-length c)))
    (map (lambda (i)
           (let loop ((k 1))
             (if (and (<= k 8)
                      (c= (csum (map (lambda (j) (c* (vector-ref (vector-ref A i) j) (cexpt (vector-ref c j) (- k 1)))) (iota s)))
                          (c/ (cexpt (vector-ref c i) k) k)))
                 (loop (+ k 1))
                 (- k 1))))
         (iota s))))
(print "o6 stage orders C(k) per stage: " (stage-orders o6t))
(print "o4 (1/2,1/4,1/8) stage orders: " (stage-orders o4a))
(print "o5 stage orders: " (stage-orders (o5 1/3 1/4 3/4 1/2 1/5 2/7 1/9)))
(set! printed-v4? #t)
(print "-- with the v4 formula exactly as printed:")
(o5 1/3 1/4 3/4 1/2 1/5 2/7 1/9)
(set! printed-b8? #t)
(print "-- with b8 exactly as printed:")
(o6 159/812)
