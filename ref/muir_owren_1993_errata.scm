;; Diagnose the order-5 family's stage 4 and the order-6 weights.
(import (scheme base) (chicken base) (chicken format) srfi-1)

(define (p+ p q) (cond ((null? p) q) ((null? q) p) (else (cons (+ (car p) (car q)) (p+ (cdr p) (cdr q))))))
(define (p* p q) (if (null? p) '() (p+ (map (lambda (x) (* (car p) x)) q) (cons 0 (p* (cdr p) q)))))
(define (ps k p) (map (lambda (x) (* k x)) p))
(define theta '(0 1))
(define (integral p) (cons 0 (map (lambda (a k) (/ a (+ k 1))) p (iota (length p)))))
(define (lagrange-weight nodes i)
  (let ((ci (list-ref nodes i)))
    (integral
     (fold (lambda (j acc)
             (if (= j i) acc
                 (let ((cj (list-ref nodes j)))
                   (p* acc (list (/ (- cj) (- ci cj)) (/ 1 (- ci cj)))))))
           '(1) (iota (length nodes))))))

;; ---- order 6 weights ----
(define printed
  (list (ps -1/216 (p* theta '(-216 1134 -2968 4113 -2880 800)))
        (ps 1/216 (p* '(0 0 1) '(108 -684 1713 -1920 800)))
        (ps 64/189 (p* '(0 0 1) '(54 -234 411 -330 100)))
        (ps -64/189 (p* '(0 0 1) '(18 -110 261 -270 100)))
        (ps -125/1512 (p* '(0 0 1) '(270 -1440 2865 -2496 800)))
        (ps -125/1512 (p* '(0 0 1) '(180 -1060 2385 -2304 800)))))
(define nodes '(0 1 1/4 3/4 2/5 3/5))
(for-each
 (lambda (name p i)
   (let ((true (lagrange-weight nodes i)))
     (print name (if (equal? p true) " matches" " DIFFERS"))
     (unless (equal? p true)
       (print "   printed: " p)
       (print "   true:    " true)
       ;; express the true one with the same prefactor as printed
       (print "   true / (-125/1512 theta^2): " (cddr (ps (/ -1512 125) true))))))
 '(b1 b2 b5 b6 b7 b8) printed (iota 6))

;; ---- order 5, stage 4: solve sum_j x4j c_j^(k-1) = (c4^k - v4)/k, k = 1..4 ----
;; unknowns (x41 x42 x43 v4), nodes c1 = 0, c2 = 1, c3.
(define (solve M rhs)                    ; Gaussian elimination, exact
  (let* ((n (length rhs))
         (a (list->vector (map (lambda (row r) (list->vector (append row (list r)))) M rhs))))
    (do ((col 0 (+ col 1))) ((= col n))
      (let ((piv (find (lambda (r) (not (zero? (vector-ref (vector-ref a r) col)))) (iota (- n col) col))))
        (let ((tmp (vector-ref a col))) (vector-set! a col (vector-ref a piv)) (vector-set! a piv tmp))
        (let ((pr (vector-ref a col)))
          (do ((r 0 (+ r 1))) ((= r n))
            (unless (= r col)
              (let* ((row (vector-ref a r)) (f (/ (vector-ref row col) (vector-ref pr col))))
                (do ((k 0 (+ k 1))) ((> k n))
                  (vector-set! row k (- (vector-ref row k) (* f (vector-ref pr k)))))))))))
    (map (lambda (r) (/ (vector-ref (vector-ref a r) n) (vector-ref (vector-ref a r) r))) (iota n))))

(define (stage4 c3 c4)
  ;; equation k: x41*0^(k-1) + x42*1 + x43*c3^(k-1) + v4/k = c4^k/k
  (solve (map (lambda (k) (list (if (= k 1) 1 0) 1 (expt c3 (- k 1)) (/ 1 k))) '(1 2 3 4))
         (map (lambda (k) (/ (expt c4 k) k)) '(1 2 3 4))))

(define (printed4 c3 c4)
  (list (/ (* c4 (- c4 1) (- c4 1) (+ (* 4 c3 c3) (* -3 c3 c4) (* -2 c3) c4)) (* 2 c3 (- (* 2 c3) 1)))
        (/ (* c4 c4 (- c4 1) (+ (* 4 c3 c3) (* -3 c3 c4) (* 2 c4) (* -3 c3))) (* 2 (- c3 1) (- (* 2 c3) 1)))
        (/ (* c4 c4 (- c4 1) (- c4 1)) (* 2 c3 (- c3 1) (- (* 2 c3) 1)))
        (/ (* c4 c4 (+ (* 3 c4 c4) (* -4 c3 c4) (* 6 c3) (- c4))) (- (* 2 c3) 1))))

(for-each
 (lambda (c3 c4)
   (print (format "stage 4, c3=~a c4=~a" c3 c4))
   (print "   solved  (x41 x42 x43 v4): " (stage4 c3 c4))
   (print "   printed (x41 x42 x43 v4): " (printed4 c3 c4)))
 '(1/3 1/5 2/7) '(1/4 2/5 3/4))

;; ---- order 5, stages 5 and 6 under C(4) ----
;; stage 5: unknowns x51..x54 over nodes (0 1 c3 c4), given v5.
(define (stage5 c3 c4 c5 v5)
  (solve (map (lambda (k) (map (lambda (cj) (expt cj (- k 1))) (list 0 1 c3 c4))) '(1 2 3 4))
         (map (lambda (k) (/ (- (expt c5 k) v5) k)) '(1 2 3 4))))
;; stage 6: unknowns x62..x65 over nodes (1 c3 c4 c5), given v6 and x61.
(define (stage6 c3 c4 c5 c6 v6 x61)
  (solve (map (lambda (k) (map (lambda (cj) (expt cj (- k 1))) (list 1 c3 c4 c5))) '(1 2 3 4))
         (map (lambda (k) (- (/ (- (expt c6 k) v6) k) (if (= k 1) x61 0))) '(1 2 3 4))))
(define (e k c v) (- (expt c k) v))
(define (printed5 c3 c4 c5 v5)
  (list (/ (+ (* 12 c3 c4 (- c5 v5)) (* -6 (+ c3 c4 (* c3 c4)) (e 2 c5 v5)) (* 4 (+ c3 c4 1) (e 3 c5 v5)) (* -3 (e 4 c5 v5))) (* 12 c3 c4))
        (- (/ (+ (* 6 c3 c4 (e 2 c5 v5)) (* -4 (+ c3 c4) (e 3 c5 v5)) (* 3 (e 4 c5 v5))) (* 12 (- c3 1) (- c4 1))))
        (/ (+ (* 6 c4 (e 2 c5 v5)) (* -4 (+ c4 1) (e 3 c5 v5)) (* 3 (e 4 c5 v5))) (* 12 c3 (- c3 1) (- c3 c4)))
        (/ (+ (* 6 c3 (e 2 c5 v5)) (* -4 (+ c3 1) (e 3 c5 v5)) (* 3 (e 4 c5 v5))) (* 12 c4 (- c4 1) (- c4 c3)))))
(define (printed6 c3 c4 c5 c6 v6 x61)
  (let ((r (- c6 v6 x61)))
    (list (/ (+ (* 12 c3 c4 c5 r) (* -6 (+ (* c3 c4) (* c3 c5) (* c4 c5)) (e 2 c6 v6)) (* 4 (+ c3 c4 c5) (e 3 c6 v6)) (* -3 (e 4 c6 v6))) (* 12 (- c3 1) (- c4 1) (- c5 1)))
          (/ (+ (* 12 c4 c5 r) (* -6 (+ c4 c5 (* c4 c5)) (e 2 c6 v6)) (* 4 (+ 1 c4 c5) (e 3 c6 v6)) (* -3 (e 4 c6 v6))) (* 12 (- 1 c3) (- c4 c3) (- c5 c3)))
          (/ (+ (* 12 c3 c5 r) (* -6 (+ c3 c5 (* c3 c5)) (e 2 c6 v6)) (* 4 (+ 1 c3 c5) (e 3 c6 v6)) (* -3 (e 4 c6 v6))) (* 12 (- 1 c4) (- c3 c4) (- c5 c4)))
          (/ (+ (* 12 c3 c4 r) (* -6 (+ c3 c4 (* c3 c4)) (e 2 c6 v6)) (* 4 (+ 1 c3 c4) (e 3 c6 v6)) (* -3 (e 4 c6 v6))) (* 12 (- 1 c5) (- c3 c5) (- c4 c5))))))
(for-each
 (lambda (args)
   (apply (lambda (c3 c4 c5 c6 v5 v6 x61)
            (print (format "c3..c6=~a,~a,~a,~a v5=~a v6=~a x61=~a" c3 c4 c5 c6 v5 v6 x61))
            (print "   stage 5 solved  (x51..x54): " (stage5 c3 c4 c5 v5))
            (print "   stage 5 printed (x51..x54): " (printed5 c3 c4 c5 v5))
            (print "   stage 6 solved  (x62..x65): " (stage6 c3 c4 c5 c6 v6 x61))
            (print "   stage 6 printed (x62..x65): " (printed6 c3 c4 c5 c6 v6 x61)))
          args))
 '((1/3 1/4 3/4 1/2 1/5 2/7 1/9) (1/5 2/5 3/5 4/5 1/3 1/2 0)))
