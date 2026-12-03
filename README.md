# ode

Solvers for ordinary differential equations (ODEs) and hybrid systems
(ODEs whose state jumps when a threshold condition crosses zero), built
from Runge-Kutta methods described as data.

## Overview

- **Methods as data.** A Runge-Kutta method is a Butcher tableau with
  exact coefficients (rationals, or surds a + b sqrt k). Each tableau
  in the catalog is checked when it loads: row sums, order conditions,
  and the order of its embedded and dense-output formulas.
- **Explicit steppers and a solver.** Steppers are built from any
  explicit tableau. The solver adds step-size control, dense output,
  scheduled times (discontinuities and output points) and event
  location. Its interface follows CVODE/ARKODE.
- **Hybrid systems.** The integration cycle of a hybrid system
  (trial step, event classification, response, a probe step past the
  event) is a small intermediate representation, the *step scheduler*.
  It can be run in Scheme, or compiled with the model and the stepper
  into one native routine. Both reproduce the event semantics of the
  salt modeling language's SML runtime bit for bit.
- **Generated native code.** Steppers and step schedulers can be
  generated as CRUNCH code (the crunch egg's statically typed Scheme
  subset), compiled to C and loaded into the running process. A
  generated stepper computes the same values as its Scheme counterpart
  bit for bit.

Implicit methods appear in the catalog (Gauss, Radau IIA, Lobatto IIIC,
SDIRK), but solvers for them are not implemented yet.

## Requirements

- CHICKEN 6 (this egg does not support CHICKEN 5).
- Eggs: srfi-1, srfi-4, srfi-69, datatype, matchable, yasos, mathh,
  and crunch (version 0.9996 or later).
- A C compiler, for the compiled code paths. When compiling fails, the
  same generated code runs in the Scheme interpreter instead.

## Installation

```
chicken-install ode
```

or, from a checkout, `chicken-install` in this directory.

## Modules

| Module | Contents |
|---|---|
| `ode-coeff` | Exact coefficients in Q(sqrt k) |
| `ode-tableau` | Butcher tableaus, `define-tableau`, rooted trees and order conditions |
| `ode-tableau-catalog` | Explicit tableaus: `euler`, `heun-euler`, `kutta3`, `rk4`, `rk4-38`, `bs32`, `rkf45`, `rkn34`, `dopri5`, `oz3`-`oz5`, `verner65`, `fehlberg78`; implicit tableaus (no solver yet) |
| `ode-vspace` | Vector spaces for states (f64vector by default) |
| `ode-erk` | Explicit Runge-Kutta steppers (`make-erk-stepper`, `make-rcl-stepper`) |
| `ode-control` | Step-size controllers (PI, I) and error norms |
| `ode-events` | Tolerant comparisons, crossing classification, root finders (Brent, Illinois, secant, bisection), event locator |
| `ode-solver` | Initial value problem solver (`make-ode-solver`) |
| `ode-step-scheduler` | The step-scheduler IR: flat-step and phase-cycle schedulers |
| `ode-hybrid` | Hybrid models, the Scheme driver (`make-hybrid-integral`, `hybrid-run`), and `hybrid-solve` on the general solver |
| `ode-crunch` | Compiling, caching and loading generated CRUNCH modules |
| `ode-codegen` | Steppers generated from tableaus (`tableau->crunch`, `make-crunch-stepper`) |
| `ode-crunch-hybrid` | Step schedulers compiled to native code (`step-scheduler->crunch`) and their run contexts |

Each module's source file starts with a description of its interface.

## Examples

### Solving an initial value problem

```scheme
(import srfi-4 ode-tableau-catalog ode-solver)

;; Van der Pol oscillator
(define (vdp! t y ydot)
  (f64vector-set! ydot 0 (f64vector-ref y 1))
  (f64vector-set! ydot 1 (- (* (- 1.0 (* (f64vector-ref y 0) (f64vector-ref y 0)))
                               (f64vector-ref y 1))
                            (f64vector-ref y 0))))

(define s (make-ode-solver dopri5 vdp! 2 rtol: 1e-8 atol: 1e-10))
(solver-init! s 0.0 (f64vector 2.0 0.0))
(define y (make-f64vector 2))
(do ((t 1.0 (+ t 1.0))) ((> t 5.0))
  (solver-advance! s t y)
  (print t " " y))
(print (solver-statistics s))
```

### A hybrid model

A leaky integrate-and-fire neuron: v rises toward -70 + 20/0.2 and
is reset to -65 when it reaches 25.

```scheme
(import srfi-4 ode-tableau-catalog ode-events ode-hybrid)

(define iaf
  (make-hybrid-model
   n: 1 nev: 1
   rhs!: (lambda (t y d r ydot)
           (f64vector-set! ydot 0 (/ (+ (* -0.2 (- (f64vector-ref y 0) -70.0)) 20.0) 1.0)))
   cond!: (lambda (t y e d r eout)
            (f64vector-set! eout 0 (- (f64vector-ref y 0) 25.0))
            eout)
   pos!: (lambda (t y e d r yout)
           (f64vector-set! yout 0 (if (signal-gte (f64vector-ref e 0) 0.0)
                                      -65.0
                                      (f64vector-ref y 0)))
           yout)))

(let-values (((step sch) (make-hybrid-integral iaf tab: dopri5)))
  (hybrid-run step sch (make-hybrid-state iaf sch 0.0 (f64vector -65.0) 0.001) 50.0
              on-state: (lambda (st)
                          (when (eq? (hybrid-root-tag (hybrid-state-ref sch st 'root)) 'found)
                            (print "spike at " (hybrid-state-ref sch st 'x))))))
```

### A generated stepper

`tableau->crunch` generates the step and dense-output kernels of a
tableau, calling a right-hand side written in CRUNCH, and
`crunch-compile-module` compiles and loads them. The string
`crunch-id-placeholder` in names is replaced by a hash of the module's
source, so that names differ between modules.

```scheme
(import srfi-4 ode-tableau-catalog ode-erk ode-crunch ode-codegen)

(define rhs (string->symbol (string-append "ex_" crunch-id-placeholder "_vdp")))
(define-values (forms names)
  (tableau->crunch dopri5 kernel: 'fast
                   prefix: (string-append "ex_" crunch-id-placeholder)
                   rhs-call: (lambda (tv y out) `(,rhs ,tv ,y ,out))))
(define text
  (crunch-module-text
   (append
    (list `(: (,rhs f64vector f64vector f64vector) void)
          `(define (,rhs tv y dy)
             (begin
               (f64vector-set! dy 0 (f64vector-ref y 1))
               (f64vector-set! dy 1 (- (* (- 1.0 (* (f64vector-ref y 0) (f64vector-ref y 0)))
                                          (f64vector-ref y 1))
                                       (f64vector-ref y 0))))))
    forms)
   names))
(define-values (kernels compiled?) (crunch-compile-module text))

;; the same protocol as make-erk-stepper's steppers
(define st (make-crunch-stepper dopri5 kernels 2))
(define y1 (make-f64vector 2))
(define err (make-f64vector 2))
(stepper-step! st #f 0.0 (f64vector 2.0 0.0) 0.01 y1 err)
```

### A compiled hybrid driver

`step-scheduler->crunch` compiles a step scheduler, with calls to the
model's kernels and a stepper generated with `kernel: 'rcl`, into one
`run` kernel. A run context holds that kernel's buffers. Each call to
`crunch-hybrid-run!` integrates to a given time in native code,
records every state, and can be resumed. Model kernels take the
arguments of salt's kernels: time, state, parameters, discrete state,
regime flags and external inputs.

```scheme
(import srfi-4 ode-tableau ode-tableau-catalog ode-crunch ode-codegen
        ode-step-scheduler ode-crunch-hybrid)

(define prefix (string-append "iaf_" crunch-id-placeholder))
(define (K name) (string->symbol (string-append prefix "_" name)))
(define kernel-args
  '(f64vector f64vector f64vector f64vector f64vector s64vector f64vector f64vector))
(define model-forms
  `((: (,(K "rhs") ,@kernel-args f64vector) void)
    (define (,(K "rhs") tv y p fld d r ext extev dy)
      (f64vector-set! dy 0 (/ (+ (* -0.2 (- (f64vector-ref y 0) -70.0)) 20.0) 1.0)))
    (: (,(K "cond") f64vector ,@kernel-args f64vector) void)
    (define (,(K "cond") tv y e p fld d r ext extev out)
      (f64vector-set! out 0 (- (f64vector-ref y 0) 25.0)))
    (: (,(K "pos") f64vector ,@kernel-args f64vector) void)
    (define (,(K "pos") tv y e p fld d r ext extev out)
      (f64vector-set! out 0 (if (>= (f64vector-ref e 0) 0.0) -65.0 (f64vector-ref y 0))))))

(define-values (st-forms st-names)
  (tableau->crunch dopri5 kernel: 'rcl prefix: prefix
                   rhs-call: (lambda (tv y out) `(,(K "rhs") ,tv ,y p fld d r ext extev ,out))
                   extra-args: '((p . f64vector) (fld . f64vector) (d . f64vector)
                                 (r . s64vector) (ext . f64vector) (extev . f64vector))))
(define (call name)
  (lambda (tv y e d r out) `(,(K name) ,tv ,y ,e p fld ,d ,r ext extev ,out)))
(define-values (run run-forms)
  (step-scheduler->crunch (make-phase-cycle-scheduler) prefix
                          stepper: st-names stages: (tableau-stages dopri5)
                          cond-call: (call "cond") pos-call: (call "pos")))
(define-values (installed compiled?)
  (crunch-compile-module
   (crunch-module-text (append model-forms st-forms run-forms) `((run . ,run)))))

(define ctx (make-crunch-hybrid-context (alist-ref 'run installed) 1 nev: 1
                                        stages: (tableau-stages dopri5)))
(crunch-hybrid-context-reset! ctx 0.0 (f64vector -65.0) 0.001)
(let ((count (crunch-hybrid-run! ctx 50.0)))
  (do ((k 0 (+ k 1))) ((= k count))
    (let ((rc (crunch-hybrid-record ctx k)))   ; (x cx tag i ctl hs y e d r)
      (when (eq? (list-ref rc 2) 'found)
        (print "spike at " (car rc))))))
```

The salt egg generates all of this from a model description; see its
`compile-model` and `salt-simulate`.

## Compiled code cache

Compiled modules are shared libraries named after a hash of their
source, kept in `$ODE_KERNEL_CACHE`, else
`$XDG_CACHE_HOME/ode/kernels`, else `~/.cache/ode/kernels`
(`ode-crunch-cache-directory`). A later process with the same source
loads the library without compiling it again. Next to each library
are the generated source (`.scm`), the hashed text (`.key`) and the
compiler's output (`.log`).

## Tests

`chicken-install -test`, or `csi -s run.scm` in `tests/`. The tests
compare against references:

- exact order conditions of every tableau;
- ARKODE results;
- salt's SML runtime (rk.sml steps, findroot, dynamics.sml
  trajectories, bit for bit);
- closed-form event times.

The generated stepper and compiled driver are compared bit for bit
with their Scheme counterparts. The programs that regenerate the
reference data are in `tests/oracle/`; they need MLton or SUNDIALS,
but the tests do not.

## Status

Version 0.1. The explicit and hybrid layers are complete and tested.
Implicit solvers (SDIRK/ESDIRK, Radau IIA, linear solvers and
Jacobians) are planned next; the stepper and solver interfaces may
change when they are added.

## License

GPL-3. Copyright Ivan Raikov.
