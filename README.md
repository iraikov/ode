# ode

Solvers for ordinary differential equations (ODEs) and hybrid systems
(ODEs whose state jumps when a threshold condition crosses zero),
constructed from Runge-Kutta methods described as Butcher tableaus.

## Overview

- **Declarative specifications.** A Runge-Kutta method is represented by a Butcher tableau with
  exact coefficients (rationals, or surds a + b sqrt k). Each tableau
  in the catalog is checked when it is parsed: row sums, order conditions,
  and the order of its embedded and dense-output formulas.
  A *surd* here is a number a + b sqrt k such that a and b are rational
  numbers, b is not zero, and k is a square-free integer greater than
  one, so that sqrt k is irrational. Gauss, Radau and Lobatto methods
  need such coefficients (with sqrt 3, sqrt 6, sqrt 15 and so on).
  The surds in one computation share the same k, so sums, products and
  quotients stay exact.
- **Methods, problems and solvers.** A method is constructed from a tableau;
  a problem contains the model alone (its dimension and right-hand side);
  a solver binds a method to a problem. The solver adds step-size control,
  dense output, scheduled times (discontinuities and output points) and event location.
  Its interface follows CVODE/ARKODE conventions.
- **Hybrid systems.** The integration cycle of a hybrid system
  (trial step, event classification, response, a probe step past the
  event) is a small intermediate representation, termed the *step scheduler*.
  It can be run in Scheme, or compiled with the model and the stepper
  into one native routine. 
- **Generated native code.** A model can be written in CRUNCH (the
  crunch egg's statically typed Scheme subset), its kernels described
  by the roles of their parameters. Steppers and step schedulers are
  then generated for it, compiled to C with the model and loaded into
  the running process. A generated stepper computes the same values as
  its Scheme counterpart.

Implicit methods appear in the catalog (Gauss, Radau IIA, Lobatto IIIC,
SDIRK), but solvers for them are not implemented yet.

## Requirements

- CHICKEN 6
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
| `ode-erk` | Explicit Runge-Kutta stepper (`make-erk-stepper`) |
| `ode-problem` | The problem protocol, and problems given by Scheme procedures (`make-ode-problem`) |
| `ode-method` | Methods made from tableaus (`erk-method`), and steppers bound to problems (`method-stepper`) |
| `ode-control` | Step-size controllers (PI, I, and Soderlind's digital filters such as H211b and H312PID) and error norms |
| `ode-events` | Tolerant comparisons, crossing classification, root finders (Brent, Illinois, secant, bisection), event locator |
| `ode-solver` | Initial value problem solver (`make-ode-solver`) |
| `ode-step-scheduler` | The step-scheduler IR: flat-step and phase-cycle schedulers |
| `ode-hybrid` | Hybrid models (`make-hybrid-model`), the low-level phase-cycle driver (`make-hybrid-integral`, `hybrid-run`) with its engine (`make-phase-cycle-engine`: either kernel, rcl, PI or filter controllers), and the high-level `hybrid-solve` on the general solver |
| `ode-crunch` | CRUNCH units (`crunch-unit`, `unit-ref`), linking, compiling, caching and loading generated modules |
| `ode-codegen` | Problems written in CRUNCH (`make-crunch-problem`), steppers generated for them (`method->crunch`, `crunch-link`) |
| `ode-crunch-hybrid` | Hybrid models written in CRUNCH (`make-crunch-hybrid-model`), step schedulers compiled to native code (`crunch-hybrid-link`) and their run contexts |


## Examples

The `examples` directory holds runnable programs; run each with
`csi -s examples/<name>.scm` after installing the egg:

| Example | Contents |
|---|---|
| `ivp.scm` | An initial value problem solved with two methods |
| `crunch-ivp.scm` | The same problem written in CRUNCH, with a context argument |
| `hybrid-iaf.scm` | An integrate-and-fire neuron on the phase-cycle driver and on `hybrid-solve` |
| `crunch-hybrid-iaf.scm` | The same neuron written in CRUNCH, on the compiled driver |
| `crunch-units.scm` | CRUNCH units, references between them, and linking |
| `controllers.scm` | Step-size controllers, including digital filters, on Van der Pol with mu = 20 |
| `pinsky-rinzel.scm` | The Pinsky-Rinzel two-compartment CA3 neuron, with somatic spikes located as solver events and grouped into bursts |
| `izhfs.scm` | Izhikevich's fast-spiking interneuron as a hybrid model, on the phase-cycle driver and on `hybrid-solve`, and the phase-cycle engine's kernel and controller options |
| `crunch-izhfs.scm` | The same interneuron written in CRUNCH: the compiled driver with each kernel, the phase-cycle driver and `hybrid-solve` on the CRUNCH model, timed over 1000 ms |

### Solving an initial value problem

```scheme
(import srfi-4 ode-tableau-catalog ode-problem ode-method ode-solver)

;; Van der Pol oscillator
(define mu 1.0)

(define (vdp t y ydot)
  (let ((y0 (f64vector-ref y 0)) (y1 (f64vector-ref y 1)))
    (f64vector-set! ydot 0 y1)
    (f64vector-set! ydot 1 (- (* (* mu (- 1.0 (* y0 y0))) y1) y0))))

(define problem (make-ode-problem n: 2 rhs: vdp))
(define s (make-ode-solver (erk-method dopri5) problem rtol: 1e-8 atol: 1e-10))
(solver-init! s 0.0 (f64vector 2.0 0.0))
(define y (make-f64vector 2))
(do ((t 1.0 (+ t 1.0))) ((> t 5.0))
  (solver-advance! s t y)
  (print t " " y))
(print (solver-statistics s))
```

The same problem with another method is
`(make-ode-solver (erk-method rk4) problem fixed-step: 0.01)`.

### A problem written in CRUNCH

The right-hand side is a kernel of a CRUNCH unit. The problem names
the roles of its parameters; every other parameter is a context
argument, a vector the problem passes to each call. The solver
generates a stepper for the kernel, compiles both and steps in native
code.

```scheme
(import srfi-4 ode-tableau-catalog ode-method ode-solver ode-crunch ode-codegen)

(define vdp-unit
  (crunch-unit vdp (export rhs)
    (: (rhs f64vector f64vector f64vector f64vector) void)
    (define (rhs tv y mu dy)
      (let ((y0 (f64vector-ref y 0)) (y1 (f64vector-ref y 1)))
        (f64vector-set! dy 0 y1)
        (f64vector-set! dy 1 (- (* (* (f64vector-ref mu 0) (- 1.0 (* y0 y0))) y1) y0))))))

(define mu (f64vector 1.0))
(define problem
  (make-crunch-problem n: 2 unit: vdp-unit
                       rhs: '(rhs time: tv state: y out: dy)
                       context: `((mu f64vector ,mu))))

(define s (make-ode-solver (erk-method dopri5) problem rtol: 1e-8 atol: 1e-10))
```

Names in a unit are local to it. When units are linked into one
module, each name `name` of unit `u` becomes `u_ID_name`, where `ID`
is a hash of the module's code, so that the C names of all loaded
modules differ.

### A hybrid model

A leaky integrate-and-fire neuron: v rises toward -70 + 20/0.2 and
is reset to -65 when it reaches 25.

```scheme
(import srfi-4 ode-tableau-catalog ode-method ode-events ode-hybrid)

(define Isyn 20.0) (define gL 0.2) (define vL -70.0) (define C 1.0)
(define theta 25.0) (define vreset -65.0)

(define iaf
  (make-hybrid-model
   n: 1 nev: 1
   rhs: (lambda (t y d r ydot)
          (f64vector-set! ydot 0 (/ (+ (* (- gL) (- (f64vector-ref y 0) vL)) Isyn) C)))
   cond: (lambda (t y e d r eout)
           (f64vector-set! eout 0 (- (f64vector-ref y 0) theta))
           eout)
   pos: (lambda (t y e d r yout)
          (f64vector-set! yout 0 (if (signal-gte (f64vector-ref e 0) 0.0)
                                     vreset
                                     (f64vector-ref y 0)))
          yout)))

(let-values (((step sch) (make-hybrid-integral iaf method: (erk-method dopri5 kernel: 'rcl))))
  (hybrid-run step sch (make-hybrid-state iaf sch 0.0 (f64vector vreset) 0.001) 50.0
              on-state: (lambda (st)
                          (when (eq? (hybrid-root-tag (hybrid-state-ref sch st 'root)) 'found)
                            (print "spike at " (hybrid-state-ref sch st 'x))))))
```

A hybrid model is also a problem for its continuous part, so
`hybrid-solve` integrates it with any method:
`(hybrid-solve iaf (erk-method dopri5) 0.0 (f64vector vreset) 50.0)`.

### Two interfaces to hybrid integration

`ode-hybrid` integrates a hybrid model through two interfaces.

- **`hybrid-solve` is the high-level interface.** It integrates from t0
  to tend with the general solver (`ode-solver`) and its event
  location. At each event it applies the model's responses, updates
  the discrete state and regime flags, and restarts the solver from
  the new state. It accepts any method, and returns the final state and
  the list of events; an optional `on-event` procedure is called after
  each event.
- **The phase-cycle driver (`make-hybrid-integral`, `hybrid-run`) is
  the low-level interface.** It gives access to the operational states
  of the integration. Each call of its step procedure performs one
  phase of the cycle (`before`, a trial `step`, the response in
  `found`, the probe step in `after`) and returns a new hybrid state:
  a record of the time, the continuous state, the threshold values,
  the controller state and the current phase, read with
  `hybrid-state-ref`. A program can examine every state, stop and
  resume at any phase, and replace the primitives of the cycle by
  passing its own engine; `make-phase-cycle-engine` builds the default one.
  This makes the driver suitable for analysing the integration itself
  and for custom extensions, and it is the interface that is compiled
  to native code (next section).

The two interfaces have different default tolerances (reltol 1e-3 for
`make-phase-cycle-engine`, rtol 1e-8 for `hybrid-solve`); give both the same
tolerances to compare them.

The engine of the phase-cycle driver steps with the kernel of its
method and a step-size controller of its own:

- **Kernel.** The method's kernel sets the arithmetic: `'rcl` (rational
  coefficient lists: integer numerators over a common denominator,
  scaled by h/d once per sum) or `'float` (each coefficient rounded to
  a double). With either, a retried step reuses its first stage, and a
  step that starts where the last one ended, with the same discrete
  state and regime flags, reuses the last stage of a first-same-as-last
  method such as DOPRI5.
- **Controller.** `controller:` is `'rcl` (the default, an integral
  controller), `'pi`, `'i`, the name of a digital filter of
  `ode-control` such as `'h211b`, or a controller object. The
  controller's error history is part of the controller state of every
  hybrid state (`controller-state-history`), and starts afresh after
  each event.
- **Error measure.** For both kernels, each component of the error
  estimate is divided by atol + rtol |f|, with f the last stage of the
  step, and the step is accepted when the root mean square is at most 1.

For example, `(make-phase-cycle-engine izhfs (erk-method dopri5 kernel: 'float) controller: 'h211b)`.
Reusing stages depends on the engine's previous step, so a run resumed
from an earlier saved state gives the same states only when the
right-hand side does not depend on t; otherwise they may differ in the
last bits. The compiled driver takes either kernel, with the default
controller.

As an example, a fast-spiking interneuron in the form of Izhikevich's
simple model, with v in mV and t in ms: v is reset to c when it reaches
vpeak, and u relaxes to a cubic function of v.

```scheme
(import srfi-4 (chicken format) (only srfi-1 last)
        ode-tableau-catalog ode-method ode-events ode-hybrid)

(define C 20.0) (define k 1.0) (define vr -55.0) (define vt -40.0)
(define vpeak 25.0) (define c -45.0)
(define a 0.2) (define b 0.025) (define vb -55.0) (define I 400.0)
(define rtol 1e-8) (define atol 1e-10)

(define (U v) (let ((x (- v vb))) (* b x x x)))

(define izhfs
  (make-hybrid-model
   n: 2 nev: 1
   rhs: (lambda (t y d r ydot)
          (let ((v (f64vector-ref y 0)) (u (f64vector-ref y 1)))
            (f64vector-set! ydot 0 (/ (+ (* k (- v vr) (- v vt)) (- u) I) C))
            (f64vector-set! ydot 1 (* a (- (U v) u)))))
   cond: (lambda (t y e d r eout)
           (f64vector-set! eout 0 (- (f64vector-ref y 0) vpeak))
           eout)
   pos: (lambda (t y e d r yout)
          (f64vector-set! yout 0 (if (signal-gte (f64vector-ref e 0) 0.0) c (f64vector-ref y 0)))
          (f64vector-set! yout 1 (f64vector-ref y 1))
          yout)))

(define y0 (f64vector -65.0 (* b -65.0)))

;; High level: the events, as (t . root-info)
(let-values (((y d r events)
              (hybrid-solve izhfs (erk-method dopri5) 0.0 y0 100.0 rtol: rtol atol: atol)))
  (printf "~a spikes, the last at ~a ms~%" (length events) (car (last events))))

;; Low level: the number of states in each phase of the cycle
(let-values (((step sch)
              (make-hybrid-integral
               izhfs engine: (make-phase-cycle-engine izhfs (erk-method dopri5 kernel: 'rcl)
                                              reltol: rtol abstol: atol))))
  (let ((counts (map (lambda (tag) (cons tag 0)) '(before step found after))))
    (hybrid-run step sch (make-hybrid-state izhfs sch 0.0 y0 0.001) 100.0
                on-state: (lambda (st)
                            (let ((p (assq (hybrid-root-tag (hybrid-state-ref sch st 'root))
                                           counts)))
                              (set-cdr! p (+ (cdr p) 1)))))
    (printf "states per phase: ~a~%" counts)))
```

This prints 16 spikes, the last at 98.29 ms, and 986 `before`, 1002
`step`, 16 `found` and 16 `after` states: one response and one probe
step per spike, and one extra trial step per spike to finish the part
of a step that the spike cut short. `examples/izhfs.scm` prints the
spike times from both interfaces.

### A compiled hybrid driver

A hybrid CRUNCH model describes each of its kernels by the roles of
its parameters (time, state, thresholds, discrete state, regime flags,
output). The step scheduler, the kernels and a stepper (either kernel)
are compiled into one `run` kernel, with the engine's default controller. A run context holds that kernel's buffers. Each
call to `crunch-hybrid-run!` integrates to a given time in native
code, records every state, and can be resumed. The body of a unit is
quasiquoted, so `,name` inserts the value of a Scheme constant into
the CRUNCH code; a constant that should change between runs belongs
in a context argument instead.

```scheme
(import srfi-4 ode-tableau-catalog ode-method ode-crunch ode-crunch-hybrid)

(define Isyn 20.0) (define gL 0.2) (define vL -70.0) (define C 1.0)
(define theta 25.0) (define vreset -65.0)

(define iaf-unit
  (crunch-unit iaf (export rhs threshold reset)
    (: (rhs f64vector f64vector f64vector) void)
    (define (rhs tv y dy)
      (f64vector-set! dy 0 (/ (+ (* (- ,gL) (- (f64vector-ref y 0) ,vL)) ,Isyn) ,C)))
    (: (threshold f64vector f64vector f64vector f64vector) void)
    (define (threshold tv y e out)
      (f64vector-set! out 0 (- (f64vector-ref y 0) ,theta)))
    (: (reset f64vector f64vector f64vector f64vector) void)
    (define (reset tv y e out)
      (f64vector-set! out 0 (if (>= (f64vector-ref e 0) 0.0) ,vreset (f64vector-ref y 0))))))

(define iaf
  (make-crunch-hybrid-model
   n: 1 nev: 1 unit: iaf-unit
   rhs: '(rhs time: tv state: y out: dy)
   cond: '(threshold time: tv state: y thresholds: e out: out)
   pos: '(reset time: tv state: y thresholds: e out: out)))

(define ctx (make-crunch-hybrid-context iaf (erk-method dopri5 kernel: 'rcl)))
(crunch-hybrid-context-reset! ctx 0.0 (f64vector vreset) 0.001)
(let ((count (crunch-hybrid-run! ctx 50.0)))
  (do ((k 0 (+ k 1))) ((= k count))
    (let ((rc (crunch-hybrid-record ctx k)))   ; (x cx tag i ctl hs y e d r)
      (when (eq? (list-ref rc 2) 'found)
        (print "spike at " (car rc))))))
```

The same model runs with the Scheme drivers as well, with its compiled
stepper and kernels. The salt egg generates such models from a model
description; see its `compile-model` and `salt-simulate`.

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
- salt's SML runtime (rk.sml steps, findroot, dynamics.sml trajectories);
- closed-form event times.

The generated stepper and compiled driver are compared with their
Scheme counterparts. The programs that regenerate the reference data
are in `tests/oracle/`; they need MLton or SUNDIALS, but the tests do
not.

## Status

Version 0.2. The explicit and hybrid layers are complete and tested.
Version 0.2 separates methods from problems, and writes generated code
in CRUNCH units; its interfaces differ from those of 0.1.
Implicit solvers (SDIRK/ESDIRK, Radau IIA, linear solvers and
Jacobians) are planned next; the stepper and solver interfaces may
change when they are added.

## Acknowledgments

The rational coefficient list (RCL) representation of tableaus, used
by the `'rcl` kernel, is based on Uwe Hollerbach's Haskell package
[rungekutta](https://hackage.haskell.org/package/rungekutta-1.0.2).
There, each list of coefficients is stored as a common denominator and
a list of integer numerators, so that a weighted sum of stages needs
only one scaling at the end.

## License

GPL-3. Copyright Ivan Raikov.
