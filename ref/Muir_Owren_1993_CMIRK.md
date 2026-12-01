# Continuous mono-implicit Runge-Kutta (CMIRK) schemes: Muir and Owren (1993)

Source: Paul Muir and Brynjulf Owren, "Order barriers and characterizations
for continuous mono-implicit Runge-Kutta schemes", *Mathematics of
Computation* 61 (204), October 1993, pp. 675-699.
Local copy: `ref/Muir_Owren_1993_Order_Barriers.pdf` (PDF page = journal page - 674).

This file extracts the definitions, order barriers, families of schemes and
the one fully numeric scheme in the paper. Every scheme below was rebuilt
in exact arithmetic and checked with `ode-tableau`'s validator (step order,
uniform dense order, row sums). **The paper has four misprints in its
formulas and tables; they are listed in the Errata section and already
corrected everywhere else in this file.**

Verification scripts (run with `csi -s` after `chicken-install` of the `ode` egg):

- `ref/muir_owren_1993_check.scm`: builds every family at sample parameter
  values and the order-6 scheme, and validates them; at the end it repeats
  two checks with the misprints restored, to show they fail.
- `ref/muir_owren_1993_errata.scm`: solves the stage conditions exactly and
  compares with the printed formulas, which is how the misprints were found.

## 1. Definitions and notation

Formulas are written in plain text: `c3^2` is c_3 squared, `t` is theta.

**MIRK scheme** (eqs. 1.4, 1.5). One step from (x_i, y_i) with step h:

```
y_{i+1} = y_i + h sum_{r=1}^{s} b_r K_r
K_r     = f( x_i + c_r h,  (1 - v_r) y_i + v_r y_{i+1} + h sum_{j<r} x_rj K_j ),   r = 1..s
c_r     = v_r + sum_j x_rj          (c = v + X e)
```

X is strictly lower triangular, so the stages are implicit only through
y_{i+1}. Tableau layout used in the paper (and below):

```
c_r | v_r | x_r1 ... x_r,r-1  0 ... 0
----+-----+------------------------------
    |     | b_1(t)   ...      b_s(t)
```

**Equivalent Runge-Kutta tableau.** Substituting y_{i+1} gives an ordinary
implicit RK method with

```
A = X + v b^T,     b = b(1),     c = A e = v + X e   (since sum b = 1)
```

**Continuous scheme (CRK / CMIRK)** (eqs. 1.9, 1.10):

```
u(x_i + t h) = y_i + h sum_r b_r(t) K_r,     0 <= t <= 1,     b_r(0) = 0
```

The stages K_r are those of the discrete scheme; the discrete weights are
b_r = b_r(1).

**Uniform order** (eq. 2.1): the largest p with
`max_{0<=t<=1} |y(x0 + t h) - u(x0 + t h)| = O(h^(p+1))`. Following Zennaro,
the weight polynomials have degree d = p exactly (degree > p can make the
derivatives of u unbounded as h -> 0). In tree terms, with elementary
weights Phi_r(tau) and densities gamma(tau):
`sum_r b_r(t) Phi_r(tau) = t^rho(tau) / gamma(tau)` for every rooted tree tau
with rho(tau) <= p. This is exactly what `dense-condition-failures` in
`tableau.scm` checks.

**Simplifying condition C(xi)** (Def. 2.4): stage i satisfies C(xi) when
`k sum_j a_ij c_j^(k-1) = c_i^k` for 1 <= k <= xi. For a MIRK, in terms of
v and X this is `sum_j x_ij c_j^(k-1) = (c_i^k - v_i)/k`.

## 2. Theory results used

- **Prop. 2.2.** A defines an s-stage CRK scheme of order p iff
  rank F_p(A) = rank G_p(A), where F_p(A) is the matrix of elementary weights
  (rows = trees up to order p, columns = stages) and G_p(A) is F_p(A)
  augmented with the right-hand-side matrix Q.
- **Thm. 2.8.** A defines an s-stage CRK scheme of uniform order s iff A
  satisfies C(s-1) and the c_i are distinct. So the minimal-stage schemes of
  order p (s = p) are those satisfying C(p-1).
- **Thm. 2.9.** Such schemes are perturbed collocation (PECO) schemes in the
  sense of Norsett and Wanner, with u as the collocation polynomial.
- **Lemma 2.10.** If exactly p weight polynomials are nonzero, at stages
  i_1..i_p, then `b'_{i_r}(t) = L_{i_r}(t)`, the Lagrange basis polynomial on
  {c_{i_1}, ..., c_{i_p}}; that is, `b_{i_r}(t) = int_0^t L_{i_r}`. The
  families of orders 4, 5 and 6 have this form, which gives the weights
  without solving the order conditions.
- **Burrage, Chipman and Muir** (cited as [6]): for a CMIRK scheme the
  largest k for which C(k) can hold is 3, and the first three stages of an
  irreducible CMIRK cannot all satisfy C(4). Stage 1 (c = v = 0, X row zero)
  satisfies C(k) for every k.
- **Thm. 3.1.** A CMIRK scheme of uniform order q >= 5 that does not satisfy
  C(3) needs s >= q + 2 stages; hence every 6-stage 5th-order CMIRK
  satisfies C(3).
- **Thm. 3.2.** No 6th-order CMIRK scheme has seven stages or fewer.
- **Continuity.** All schemes of orders 4, 5 and 6 below, and all order-3
  schemes satisfying C(3), are C^1 continuous across steps (u' is
  continuous). For order >= 3, every minimal-stage CMIRK satisfying C(3) is
  C^1.

## 3. Order barriers

CMN(p): minimal stages of a CMIRK of uniform order p. MN(p): minimal stages
of a discrete MIRK of order p (from Burrage, Chipman and Muir).

| p | CMN(p) | MN(p) |
|---|--------|-------|
| 1 | 1 | 1 |
| 2 | 2 | 1 |
| 3 | 3 | 2 |
| 4 | 4 | 3 |
| 5 | 6 | 4 |
| 6 | 8 | 5 |

Compare the explicit case (Owren and Zennaro): 4, 6 and 8 stages for uniform
orders 3, 4 and 5. CMIRK reaches each of those orders with fewer stages.

## 4. Families of schemes

Each family is given with its free parameters and restrictions. "Checked"
lists the parameter values used for verification; all passed with step
order p, uniform dense order p and consistent c.

### 4.1 Order 1 (1 stage, satisfies C(1))

```
c | c | 0
--+---+-----
  |   | b(t) = t
```

c is free: c = 0 is continuous explicit Euler, c = 1 continuous implicit
Euler. Checked: c = 0 and c = 1.

### 4.2 Order 2, C(1) only (2 stages; parameters c1, c2, v2; c1 != c2)

```
c1 | c1 | 0        0
c2 | v2 | c2 - v2  0
---+----+-------------------
   |    | b1(t)    b2(t)

b1(t) = t (c2 - t/2) / (c2 - c1)
b2(t) = t (c1 - t/2) / (c1 - c2)
```

Checked: (c1, c2, v2) = (1/3, 1, 1/2) and (0, 2/3, 1/5).

### 4.3 Order 2, C(2) (2 stages; parameter c2 != 0)

```
0  | 0    | 0             0
c2 | c2^2 | c2 (1 - c2)   0
---+------+---------------------
   |      | b1(t)         b2(t)

b1(t) = t (c2 - t/2) / c2
b2(t) = t^2 / (2 c2)
```

c2 = 1 is the continuous trapezoidal rule. Checked: c2 = 1 and c2 = 2/3.
(At c2 = 2/3 the discrete step happens to have order 3, the Radau nodes
{0, 2/3}; the uniform order stays 2.)

### 4.4 Order 3, C(2) (3 stages; parameters c2, c3, v3; c2 != c3, c2 != 0, c3 != 0)

A third-order CMIRK needs C(2) to have only three stages.

```
0  | 0    | 0                                 0                    0
c2 | c2^2 | c2 (1 - c2)                       0                    0
c3 | v3   | c3 - v3 - (c3^2 - v3)/(2 c2)      (c3^2 - v3)/(2 c2)   0
---+------+----------------------------------------------------------------
   |      | b1(t)                             b2(t)                b3(t)

b1(t) = t (6 c2 c3 - 3 t (c2 + c3) + 2 t^2) / (6 c2 c3)
b2(t) = t^2 (3 c3 - 2 t) / (6 c2 (c3 - c2))
b3(t) = t^2 (3 c2 - 2 t) / (6 c3 (c2 - c3))
```

Checked: (c2, c3, v3) = (1, 1/2, 1/3) and (2/3, 1/4, 1/7).

### 4.5 Order 3, C(3) (3 stages; parameter c3 != 0, 1)

```
0  | 0               | 0                0                0
1  | 1               | 0                0                0
c3 | c3^2 (3 - 2 c3) | c3 (c3 - 1)^2    c3^2 (c3 - 1)    0
---+-----------------+---------------------------------------------
   |                 | b1(t)            b2(t)            b3(t)

b1(t) = t (6 c3 - 3 t (1 + c3) + 2 t^2) / (6 c3)
b2(t) = t^2 (3 c3 - 2 t) / (6 (c3 - 1))
b3(t) = t^2 (2 t - 3) / (6 c3 (c3 - 1))
```

c3 = 1/2 is the continuous 3-point Lobatto rule (Lobatto IIIA, discrete
order 4). Checked: c3 = 1/2 and c3 = 1/3.

### 4.6 Order 4, C(3) (4 stages; parameters c3, c4, v4; c3 != c4, c3, c4 not 0 or 1)

A 4-stage uniform-order-4 CMIRK exists iff it satisfies C(3).

```
0  | 0               | 0                0               0                                     0
1  | 1               | 0                0               0                                     0
c3 | c3^2 (3 - 2 c3) | c3 (c3 - 1)^2    c3^2 (c3 - 1)   0                                     0
c4 | v4              | alpha / (6 c3)   gamma / (6 (c3 - 1))
                                                         (-3 (c4^2 - v4) + 2 (c4^3 - v4))
                                                           / (6 c3 (c3 - 1))                  0
---+-----------------+------------------------------------------------------------------------------
   |                 | b1(t)            b2(t)           b3(t)                                 b4(t)

alpha = 6 c3 (c4 - v4) - 3 c3 (c4^2 - v4) - 3 (c4^2 - v4) + 2 (c4^3 - v4)
gamma = 3 c3 (c4^2 - v4) - 2 (c4^3 - v4)

b1(t) = -t (3 t^3 - 4 t^2 (1 + c3 + c4) + 6 t (c3 + c4 + c3 c4) - 12 c3 c4) / (12 c3 c4)
b2(t) = t^2 (3 t^2 - 4 t (c3 + c4) + 6 c3 c4) / (12 (c3 - 1)(c4 - 1))
b3(t) = t^2 (3 t^2 - 4 t (c4 + 1) + 6 c4) / (12 c3 (c3 - 1)(c3 - c4))
b4(t) = t^2 (3 t^2 - 4 t (c3 + 1) + 6 c3) / (12 c4 (c4 - 1)(c4 - c3))
```

Equivalently b_r(t) = int_0^t L_r, Lagrange basis on {0, 1, c3, c4}.
Checked: (c3, c4, v4) = (1/2, 1/4, 1/8) and (1/3, 3/4, 1/5); the weights
were also checked against the Lagrange integrals. Stage orders at
(1/2, 1/4, 1/8): C(inf), C(4), C(3), C(3).

### 4.7 Order 5 (6 stages, C(3); 7-parameter subfamily)

The full family satisfying C(3) and the order-5 conditions has ten free
parameters; the paper presents the subfamily in which **every stage except
the third satisfies C(4)**. Free parameters: c3, c4, c5, c6, v5, v6, x61;
c3, c4, c5, c6 distinct and not 0 or 1 (and 2 c3 != 1, from the
denominators below).

```
0  | 0               | 0               0              0     0     0     0
1  | 1               | 0               0              0     0     0     0
c3 | c3^2 (3 - 2 c3) | c3 (c3 - 1)^2   c3^2 (c3 - 1)  0     0     0     0
c4 | v4              | x41             x42            x43   0     0     0
c5 | v5              | x51             x52            x53   x54   0     0
c6 | v6              | x61             x62            x63   x64   x65   0
---+-----------------+------------------------------------------------------
   |                 | b1(t)  b2(t)  b3(t) = 0  b4(t)  b5(t)  b6(t)
```

Stage 4 (corrected v4, see Errata):

```
v4  = c4^2 (3 c4^2 - 4 c3 c4 - 4 c4 + 6 c3) / (2 c3 - 1)
x41 = c4 (c4 - 1)^2 (4 c3^2 - 3 c3 c4 - 2 c3 + c4) / (2 c3 (2 c3 - 1))
x42 = c4^2 (c4 - 1) (4 c3^2 - 3 c3 c4 + 2 c4 - 3 c3) / (2 (c3 - 1)(2 c3 - 1))
x43 = c4^2 (c4 - 1)^2 / (2 c3 (c3 - 1)(2 c3 - 1))
```

Stage 5, writing `e_k = c5^k - v5` (corrected sign of x52, see Errata):

```
x51 = (12 c3 c4 e_1 - 6 (c3 + c4 + c3 c4) e_2 + 4 (c3 + c4 + 1) e_3 - 3 e_4) / (12 c3 c4)
x52 = (6 c3 c4 e_2 - 4 (c3 + c4) e_3 + 3 e_4) / (12 (c3 - 1)(c4 - 1))
x53 = (6 c4 e_2 - 4 (c4 + 1) e_3 + 3 e_4) / (12 c3 (c3 - 1)(c3 - c4))
x54 = (6 c3 e_2 - 4 (c3 + 1) e_3 + 3 e_4) / (12 c4 (c4 - 1)(c4 - c3))
```

Stage 6, writing `f_k = c6^k - v6` and `r = c6 - v6 - x61` (x61 free):

```
x62 = (12 c3 c4 c5 r - 6 (c3 c4 + c3 c5 + c4 c5) f_2 + 4 (c3 + c4 + c5) f_3 - 3 f_4)
        / (12 (c3 - 1)(c4 - 1)(c5 - 1))
x63 = (12 c4 c5 r - 6 (c4 + c5 + c4 c5) f_2 + 4 (1 + c4 + c5) f_3 - 3 f_4)
        / (12 (1 - c3)(c4 - c3)(c5 - c3))
x64 = (12 c3 c5 r - 6 (c3 + c5 + c3 c5) f_2 + 4 (1 + c3 + c5) f_3 - 3 f_4)
        / (12 (1 - c4)(c3 - c4)(c5 - c4))
x65 = (12 c3 c4 r - 6 (c3 + c4 + c3 c4) f_2 + 4 (1 + c3 + c4) f_3 - 3 f_4)
        / (12 (1 - c5)(c3 - c5)(c4 - c5))
```

Weights (Lemma 2.10), with L_1..L_5 the Lagrange basis on
{0, 1, c4, c5, c6}:

```
b1(t) = int_0^t L_1,   b2(t) = int_0^t L_2,   b3(t) = 0,
b4(t) = int_0^t L_3,   b5(t) = int_0^t L_4,   b6(t) = int_0^t L_5
```

Stage 3 gets zero weight: the single non-quadrature order condition reduces
to a row with a nonzero only in column 3 and a zero right-hand side.
Checked: (c3, c4, c5, c6, v5, v6, x61) = (1/3, 1/4, 3/4, 1/2, 1/5, 2/7, 1/9)
and (1/5, 2/5, 3/5, 4/5, 1/3, 1/2, 0). Stage orders at the first set:
C(inf), C(6), C(3), C(4), C(4), C(4).

### 4.8 Order 6 (8 stages, C(3); 9-parameter family)

Strategy (section 4.6 of the paper): all stages except the 3rd and 4th
satisfy C(4), which then forces C(5) for them; stages 3 and 4 satisfy
C(3). Of the ten order-6 conditions left after C(3), six are quadrature
conditions and four are not:

```
b(t)^T (X c^3 + v/4)        = t^5/20
b(t)^T c (X c^3 + v/4)      = t^6/24
b(t)^T (X c^4 + v/5)        = t^6/30
b(t)^T (X (X c^3 + v/4) + v/20) = t^6/120
```

The coefficients are chosen so these reduce to two independent rows with
nonzeros only in columns 3 and 4, which forces b3(t) = b4(t) = 0 and leaves
a Vandermonde system. Free parameters: c3, c4, c5, c6, c7, v7, c8, v8, x81.
The paper does not print the general formulas (too long); it prints one
member of the family, which establishes CMN(6) = 8:

```
c     | v           | x_r1          x_r2            x_r3              x_r4            x_r5            x_r6              x_r7
------+-------------+-----------------------------------------------------------------------------------------------------------
0     | 0           |
1     | 1           | 0
1/8   | 11/256      | 49/512        -7/512
7/8   | 1813/1280   | 203/512       -609/2560       -7/10
1/4   | 37/928      | 387/12992     39/12992        159/812           -15/812
3/4   | 441/928     | 1791/12992    -877/12992      -265/812          25/812          1/2
2/5   | 2/5         | 694/109375    -8114/328125    265424/1640625    -5008/328125    566/46875       -10954/78125
3/5   | 3/5         | 0             -37292/815625   204368/1359375    -3856/271875    -88514/815625   -550682/3171875   8756/45675
```

(x_rj = 0 for j >= r; x53 corrected from the printed 159/182, see Errata.)

Weights (b8 corrected, see Errata):

```
b1(t) = (-t/216)     (-216 + 1134 t - 2968 t^2 + 4113 t^3 - 2880 t^4 + 800 t^5)
b2(t) = (t^2/216)    (108 - 684 t + 1713 t^2 - 1920 t^3 + 800 t^4)
b3(t) = 0
b4(t) = 0
b5(t) = (64 t^2/189)   (54 - 234 t + 411 t^2 - 330 t^3 + 100 t^4)
b6(t) = (-64 t^2/189)  (18 - 110 t + 261 t^2 - 270 t^3 + 100 t^4)
b7(t) = (-125 t^2/1512)(270 - 1440 t + 2865 t^2 - 2496 t^3 + 800 t^4)
b8(t) = (125 t^2/1512) (180 - 1060 t + 2385 t^2 - 2304 t^3 + 800 t^4)
```

These are b_r(t) = int_0^t L over the abscissae {0, 1, c5, c6, c7, c8} =
{0, 1, 1/4, 3/4, 2/5, 3/5} (stages 1, 2, 5, 6, 7, 8), which was checked
exactly. Discrete weights b = b(1):

```
b = (17/216, 17/216, 0, 0, 64/189, 64/189, 125/1512, 125/1512)
```

Verified: step order 6 (exactly), uniform dense order 6, row sums
consistent; stage orders C(inf), C(6), C(3), C(3), C(5), C(5), C(5), C(5).

**In `define-tableau` form** (dense rows are the coefficients of
t^1 .. t^6; A = X + v b^T computed exactly):

```scheme
(define-tableau cmirk6
  (title "Continuous MIRK, order 6, 8 stages (Muir and Owren 1993)")
  (order 6)
  (c 0 1 1/8 7/8 1/4 3/4 2/5 3/5)
  (A (0 0 0 0 0 0 0 0)
     (17/216 17/216 0 0 64/189 64/189 125/1512 125/1512)
     (5479/55296 -569/55296 0 0 11/756 11/756 1375/387072 1375/387072)
     (140441/276480 -34951/276480 -7/10 0 259/540 259/540 6475/55296 6475/55296)
     (46199/1403136 8615/1403136 159/812 -15/812 74/5481 74/5481 4625/1403136 4625/1403136)
     (27323/155904 -4693/155904 -265/812 25/812 115/174 14/87 875/22272 875/22272)
     (446827/11812500 79771/11812500 265424/1640625 -5008/328125 435658/2953125 -70306/14765625 25/756 25/756)
     (17/360 3263/2175000 204368/1359375 -3856/271875 180134/1903125 843862/28546875 9797/40600 25/504))
  (b 17/216 17/216 0 0 64/189 64/189 125/1512 125/1512)
  (dense (1 -21/4 371/27 -457/24 40/3 -100/27)
         (0 1/2 -19/6 571/72 -80/9 100/27)
         ()
         ()
         (0 128/7 -1664/21 8768/63 -7040/63 6400/189)
         (0 -128/21 7040/189 -1856/21 640/7 -6400/189)
         (0 -625/28 2500/21 -119375/504 13000/63 -12500/189)
         (0 625/42 -33125/378 33125/168 -4000/21 12500/189))
  (dense-order 6))
```

## 5. Errata (misprints in the paper)

Each was found by an exact check and confirmed independently; the
corrected versions validate, the printed versions do not.

| Where | Printed | Correct | Evidence |
|---|---|---|---|
| Order-6 scheme, x53 (p. 696 table) | 159/182 | **159/812** | Row sum: c5 = v5 + sum_j x5j = 1/4 only with 159/812 (0.1958); 159/182 (0.874) gives c5 = 4897/5278. The other stage-5 entries already use denominator 812. |
| Order-6 scheme, b8(t) (p. 697) | prefactor -125 t^2/1512 | **+125 t^2/1512** | The paper states b8 = int_0^t L for node 3/5; the integral has the opposite sign. With the printed sign, b8(1) = -125/1512, sum b != 1, and the nodes 2/5 and 3/5 (symmetric about 1/2) get weights of opposite sign. All other weights match their Lagrange integrals. |
| Order-5 family, v4 (p. 693 table) | c4^2 (3 c4^2 - 4 c3 c4 + 6 c3 - c4) / (2 c3 - 1) | c4^2 (3 c4^2 - 4 c3 c4 - **4 c4** + 6 c3) / (2 c3 - 1) | Solving C(4) for stage 4 exactly (unknowns x41, x42, x43, v4) at three parameter sets: the printed x41, x42, x43 agree, v4 does not; the corrected formula reproduces all three. |
| Order-5 family, x52 (p. 693) | leading minus sign | **no leading minus** | Solving C(4) for stage 5 exactly at two parameter sets: x51, x53, x54 agree with the printed formulas, x52 only up to sign. |

The order-1 to order-4 families, x41, x42, x43, x51, x53, x54, x61..x65, and
the order-6 entries other than x53 and b8 are correct as printed.

## 6. Notes for the `ode` project

- **Fits the existing datatype.** Every CMIRK above is an ordinary
  `Tableau` via A = X + v b^T, and `tableau-validate` checks its step order
  and uniform order with no changes. Stages with zero weight (stage 3 of
  order 5, stages 3-4 of order 6) need no special handling.
- **Structure detection is still to do (Phase 5, D5a).** `tableau-structure`
  currently reports these as `implicit` (or `dirk`/`esdirk` when v happens
  to make A lower triangular). The planned `mirk` detection (each row's
  entries a_ij for j >= i equal v_i b_j) and the `(v ...)`/`(X ...)` clauses
  would let the catalog entries be written exactly as in this file.
- **What the paper does not give.** It characterizes families and proves
  stage-count barriers; apart from the order-6 example it does not pick
  particular schemes, and it does not analyze stability (A- or
  L-stability, behavior at infinity) or error estimation. Its conclusion
  names choosing good members of each family, for defect-controlled
  boundary-value solvers, as future work. Choosing parameters for stiff
  initial-value use, and the stability check called for in D5a, therefore
  remain open.
- **Superconvergent members.** Some members have a higher discrete order
  than their uniform order (for example order-3 C(3) with c3 = 1/2 is
  Lobatto IIIA, discrete order 4; order-2 C(2) with c2 = 2/3 has discrete
  order 3). The validator's `weights-attained-order` reports this.
- **Lemma 2.10 matches `collocation-dense`.** For orders 4-6 the weights
  are integrals of Lagrange polynomials over the nonzero-weight nodes, the
  same computation `ode-tableau` already does for collocation methods, so
  the dense rows can be derived from c and the zero-weight stage set
  instead of being typed in.
