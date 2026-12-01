;;;; catalog.scm
;;;;
;;;; A catalog of Butcher tableaus.
;;;;
;;;; Each entry is a define-tableau form, validated in exact arithmetic
;;;; when this module is loaded: row sums, order conditions for b and
;;;; for the embedded weights, and the dense output conditions.
;;;;
;;;; Sources.  Definitions are from Hairer, Norsett and Wanner,
;;;; Solving Ordinary Differential Equations I (2nd ed., 1993), and
;;;; Owren and Zennaro, Derivation of efficient, continuous, explicit
;;;; Runge-Kutta methods, SIAM J. Sci. Stat. Comput. 13 (1992).  The
;;;; implicit methods are the Gauss, Radau IIA and Lobatto families
;;;; and the two-stage SDIRK of Alexander, from Hairer and Wanner,
;;;; Solving Ordinary Differential Equations II (2nd ed., 1996),
;;;; section IV.5.
;;;;
;;;; Naming.  b is always the propagated solution and order its order;
;;;; bhat is the error-estimating solution, which may be of lower order
;;;; (most pairs) or higher order (Runge-Kutta-Norsett 3(4), Fehlberg
;;;; 7(8), Runge-Kutta-Fehlberg 4(5)), exactly as the source libraries
;;;; use them.

(module ode-tableau-catalog

  (euler heun-euler kutta3 rk4 rk4-38 bs32 rkf45 rkn34 dopri5
   oz3 oz4 oz5 verner65 fehlberg78
   backward-euler implicit-midpoint trapezoid
   gauss2 gauss3 radau-iia2 radau-iia3 lobatto-iiic2 lobatto-iiic3 sdirk2
   catalog catalog-ref)

  (import (scheme base) (chicken base) ode-tableau)

  ;;;; ------------------------------------------------------------
  ;;;; Explicit methods without error estimate
  ;;;; ------------------------------------------------------------

  (define-tableau euler
    (title "Forward Euler")
    (order 1)
    (c 0)
    (A ())
    (b 1))

  (define-tableau kutta3
    (title "Kutta's third-order method")
    (order 3)
    (c 0 1/2 1)
    (A () (1/2) (-1 2))
    (b 1/6 2/3 1/6))

  (define-tableau rk4
    (title "Classical fourth-order Runge-Kutta")
    (order 4)
    (c 0 1/2 1/2 1)
    (A () (1/2) (0 1/2) (0 0 1))
    (b 1/6 1/3 1/3 1/6))

  (define-tableau rk4-38
    (title "Kutta's 3/8-rule fourth-order method")
    (order 4)
    (c 0 1/3 2/3 1)
    (A () (1/3) (-1/3 1) (1 -1 1))
    (b 1/8 3/8 3/8 1/8))

  ;;;; ------------------------------------------------------------
  ;;;; Explicit embedded pairs
  ;;;; ------------------------------------------------------------

  (define-tableau heun-euler
    (title "Heun-Euler 2(1)")
    (order 2) (embedded-order 1)
    (c 0 1)
    (A () (1))
    (b 1/2 1/2)
    (bhat 1))

  (define-tableau bs32
    (title "Bogacki-Shampine 3(2)")
    (order 3) (embedded-order 2)
    (c 0 1/2 3/4 1)
    (A () (1/2) (0 3/4) (2/9 1/3 4/9))
    (b 2/9 1/3 4/9)
    (bhat 7/24 1/4 1/3 1/8))

  (define-tableau rkf45
    (title "Runge-Kutta-Fehlberg 4(5)")
    (order 4) (embedded-order 5)
    (c 0 1/4 3/8 12/13 1 1/2)
    (A ()
       (1/4)
       (3/32 9/32)
       (1932/2197 -7200/2197 7296/2197)
       (439/216 -8 3680/513 -845/4104)
       (-8/27 2 -3544/2565 1859/4104 -11/40))
    (b 25/216 0 1408/2565 2197/4104 -1/5)
    (bhat 16/135 0 6656/12825 28561/56430 -9/50 2/55))

  (define-tableau rkn34
    (title "Runge-Kutta-Norsett 3(4)")
    (order 3) (embedded-order 4)
    (c 0 3/8 9/16 25/32 1)
    (A ()
       (3/8)
       (0 9/16)
       (-125/672 325/336)
       (371/891 -200/297 1120/891))
    (b 37/225 44/117 0 448/975)
    (bhat 25/162 32/135 256/567 0 11/70))

  ;; DOPRI5 (Hairer, Norsett and Wanner, table II.5.2), with the
  ;; continuous extension of order 4 used by salt's cerkdp.
  (define-tableau dopri5
    (title "Dormand-Prince 5(4)")
    (order 5) (embedded-order 4)
    (c 0 1/5 3/10 4/5 8/9 1 1)
    (A ()
       (1/5)
       (3/40 9/40)
       (44/45 -56/15 32/9)
       (19372/6561 -25360/2187 64448/6561 -212/729)
       (9017/3168 -355/33 46732/5247 49/176 -5103/18656)
       (35/384 0 500/1113 125/192 -2187/6784 11/84))
    (b 35/384 0 500/1113 125/192 -2187/6784 11/84)
    (bhat 5179/57600 0 7571/16695 393/640 -92097/339200 187/2100 1/40)
    (dense (1 -1337/480 1039/360 -1163/1152)
           ()
           (0 4216/1113 -18728/3339 7580/3339)
           (0 -27/16 9/2 -415/192)
           (0 -2187/8480 2673/2120 -8991/6784)
           (0 33/35 -319/105 187/84))
    (dense-order 4))

  (define-tableau oz3
    (title "Owren-Zennaro 3(2), continuous")
    (order 3) (embedded-order 2)
    (c 0 12/23 4/5 1)
    (A ()
       (12/23)
       (-68/375 368/375)
       (31/144 529/1152 125/384))
    (b 31/144 529/1152 125/384)
    (bhat 1/24 23/24)
    (dense (1 -65/48 41/72)
           (0 529/384 -529/576)
           (0 125/128 -125/192)
           (0 -1 1))
    (dense-order 3))

  (define-tableau oz4
    (title "Owren-Zennaro 4(3), continuous")
    (order 4) (embedded-order 3)
    (c 0 1/6 11/37 11/17 13/15 1)
    (A ()
       (1/6)
       (44/1369 363/1369)
       (3388/4913 -8349/4913 8140/4913)
       (-36764/408375 767/1125 -32708/136125 210392/408375)
       (1697/18876 0 50653/116160 299693/1626240 3375/11648))
    (b 1697/18876 0 50653/116160 299693/1626240 3375/11648)
    (bhat 101/363 0 -1369/14520 11849/14520)
    (dense (1 -104217/37466 1806901/618189 -866577/824252)
           ()
           (0 861101/230560 -2178079/380424 12308679/5072320)
           (0 -63869/293440 6244423/5325936 -7816583/10144640)
           (0 -1522125/762944 982125/190736 -624375/217984)
           (0 165/131 -461/131 296/131))
    (dense-order 4))

  (define-tableau oz5
    (title "Owren-Zennaro 5(4), continuous")
    (order 5) (embedded-order 4)
    (c 0 1/6 1/4 1/2 1/2 9/14 7/8 1)
    (A ()
       (1/6)
       (1/16 3/16)
       (1/4 -3/4 1)
       (-3/4 15/4 -3 1/2)
       (369/1372 -243/343 297/343 1485/9604 297/4802)
       (-133/4512 1113/6016 7945/16544 -12845/24064 -315/24064 156065/198528)
       (83/945 0 248/825 41/180 1/36 2401/38610 6016/20475))
    (b 83/945 0 248/825 41/180 1/36 2401/38610 6016/20475)
    (bhat -1/9 0 40/33 -7/4 -1/12 343/198)
    (dense (1 -3292/819 17893/2457 -4969/819 596/315)
           ()
           (0 5112/715 -43568/2145 1344/65 -1984/275)
           (0 -123/52 3161/234 -1465/78 118/15)
           (0 -63/52 1061/234 -413/78 2)
           (0 -40817/33462 60025/50193 2401/1521 -9604/6435)
           (0 18048/5915 -637696/53235 96256/5915 -48128/6825)
           (0 -18/13 75/13 -109/13 4))
    (dense-order 5))

  ;; Verner's 6(5) pair as used in DVERK (Hull, Enright and Jackson).
  ;; Each c_i equals the sum of row i of A.
  (define-tableau verner65
    (title "Verner 6(5) (DVERK)")
    (order 6) (embedded-order 5)
    (c 0 1/6 4/15 2/3 5/6 1 1/15 1)
    (A ()
       (1/6)
       (4/75 16/75)
       (5/6 -8/3 5/2)
       (-165/64 55/6 -425/64 85/96)
       (12/5 -8 4015/612 -11/36 88/255)
       (-8263/15000 124/75 -643/680 -81/250 2484/10625)
       (3501/1720 -300/43 297275/52632 -319/2322 24068/84065 0 3850/26703))
    (b 3/40 0 875/2244 23/72 264/1955 0 125/11592 43/616)
    (bhat 13/160 0 2375/5984 5/16 12/85 3/44))

  ;; Fehlberg 7(8): b is the seventh-order solution, bhat the eighth.
  ;; a_{13,10} = 12/41, the value for which row 13 of A sums to c_13 = 1.
  (define-tableau fehlberg78
    (title "Fehlberg 7(8)")
    (order 7) (embedded-order 8)
    (c 0 2/27 1/9 1/6 5/12 1/2 5/6 1/6 2/3 1/3 1 0 1)
    (A ()
       (2/27)
       (1/36 1/12)
       (1/24 0 1/8)
       (5/12 0 -25/16 25/16)
       (1/20 0 0 1/4 1/5)
       (-25/108 0 0 125/108 -65/27 125/54)
       (31/300 0 0 0 61/225 -2/9 13/900)
       (2 0 0 -53/6 704/45 -107/9 67/90 3)
       (-91/108 0 0 23/108 -976/135 311/54 -19/60 17/6 -1/12)
       (2383/4100 0 0 -341/164 4496/1025 -301/82 2133/4100 45/82 45/164 18/41)
       (3/205 0 0 0 0 -6/41 -3/205 -3/41 3/41 6/41 0)
       (-1777/4100 0 0 -341/164 4496/1025 -289/82 2193/4100 51/82 33/164 12/41 0 1))
    (b 41/840 0 0 0 0 34/105 9/35 9/35 9/280 9/280 41/840)
    (bhat 0 0 0 0 0 34/105 9/35 9/35 9/280 9/280 0 41/840 41/840))

  ;;;; ------------------------------------------------------------
  ;;;; Implicit methods
  ;;;; ------------------------------------------------------------

  (define-tableau backward-euler
    (title "Backward Euler (Radau IIA, 1 stage)")
    (order 1)
    (c 1)
    (A (1))
    (b 1)
    (dense collocation))

  (define-tableau implicit-midpoint
    (title "Implicit midpoint (Gauss, 1 stage)")
    (order 2)
    (c 1/2)
    (A (1/2))
    (b 1)
    (dense collocation))

  (define-tableau trapezoid
    (title "Trapezoidal rule (Lobatto IIIA, 2 stages)")
    (order 2)
    (c 0 1)
    (A (0 0) (1/2 1/2))
    (b 1/2 1/2)
    (dense collocation))

  (define-tableau gauss2
    (title "Gauss-Legendre, 2 stages")
    (order 4)
    (c (- 1/2 (* 1/6 (sqrt 3))) (+ 1/2 (* 1/6 (sqrt 3))))
    (A (1/4 (- 1/4 (* 1/6 (sqrt 3))))
       ((+ 1/4 (* 1/6 (sqrt 3))) 1/4))
    (b 1/2 1/2)
    (dense collocation))

  (define-tableau gauss3
    (title "Gauss-Legendre, 3 stages")
    (order 6)
    (c (- 1/2 (* 1/10 (sqrt 15))) 1/2 (+ 1/2 (* 1/10 (sqrt 15))))
    (A (5/36 (- 2/9 (* 1/15 (sqrt 15))) (- 5/36 (* 1/30 (sqrt 15))))
       ((+ 5/36 (* 1/24 (sqrt 15))) 2/9 (- 5/36 (* 1/24 (sqrt 15))))
       ((+ 5/36 (* 1/30 (sqrt 15))) (+ 2/9 (* 1/15 (sqrt 15))) 5/36))
    (b 5/18 4/9 5/18)
    (dense collocation))

  (define-tableau radau-iia2
    (title "Radau IIA, 2 stages")
    (order 3)
    (c 1/3 1)
    (A (5/12 -1/12) (3/4 1/4))
    (b 3/4 1/4)
    (dense collocation))

  (define-tableau radau-iia3
    (title "Radau IIA, 3 stages")
    (order 5)
    (c (/ (- 4 (sqrt 6)) 10) (/ (+ 4 (sqrt 6)) 10) 1)
    (A ((/ (- 88 (* 7 (sqrt 6))) 360) (/ (- 296 (* 169 (sqrt 6))) 1800) (/ (+ -2 (* 3 (sqrt 6))) 225))
       ((/ (+ 296 (* 169 (sqrt 6))) 1800) (/ (+ 88 (* 7 (sqrt 6))) 360) (/ (- -2 (* 3 (sqrt 6))) 225))
       ((/ (- 16 (sqrt 6)) 36) (/ (+ 16 (sqrt 6)) 36) 1/9))
    (b (/ (- 16 (sqrt 6)) 36) (/ (+ 16 (sqrt 6)) 36) 1/9)
    (dense collocation))

  ;; Lobatto IIIC is not a collocation method; no dense output is
  ;; declared (Hermite interpolation serves for these).
  (define-tableau lobatto-iiic2
    (title "Lobatto IIIC, 2 stages")
    (order 2)
    (c 0 1)
    (A (1/2 -1/2) (1/2 1/2))
    (b 1/2 1/2))

  (define-tableau lobatto-iiic3
    (title "Lobatto IIIC, 3 stages")
    (order 4)
    (c 0 1/2 1)
    (A (1/6 -1/3 1/6) (1/6 5/12 -1/12) (1/6 2/3 1/6))
    (b 1/6 2/3 1/6))

  ;; Alexander's two-stage, L-stable SDIRK with gamma = 1 - sqrt(2)/2.
  (define-tableau sdirk2
    (title "SDIRK, 2 stages (Alexander)")
    (order 2)
    (c (- 1 (* 1/2 (sqrt 2))) 1)
    (A ((- 1 (* 1/2 (sqrt 2))) 0)
       ((* 1/2 (sqrt 2)) (- 1 (* 1/2 (sqrt 2)))))
    (b (* 1/2 (sqrt 2)) (- 1 (* 1/2 (sqrt 2)))))

  ;;;; ------------------------------------------------------------
  ;;;; Lookup
  ;;;; ------------------------------------------------------------

  (define catalog
    (list euler heun-euler kutta3 rk4 rk4-38 bs32 rkf45 rkn34 dopri5
          oz3 oz4 oz5 verner65 fehlberg78
          backward-euler implicit-midpoint trapezoid
          gauss2 gauss3 radau-iia2 radau-iia3 lobatto-iiic2 lobatto-iiic3 sdirk2))

  ;; The catalog entry with the given name, or #f.
  (define (catalog-ref name)
    (let loop ((ts catalog))
      (cond ((null? ts) #f)
            ((eq? (tableau-name (car ts)) name) (car ts))
            (else (loop (cdr ts))))))

) ; end module ode-tableau-catalog
