;;;; method.scm
;;;;
;;;; Methods: how to take a step, apart from any problem.  A method is
;;;; made from a Butcher tableau and carries no right-hand side; binding it
;;;; to a problem (ode-problem) gives a stepper (ode-erk's protocol) whose
;;;; right-hand side is the problem's.
;;;;
;;;; An explicit Runge-Kutta method has one of two kernels (see ode-erk),
;;;; named after how they represent the coefficients:
;;;;
;;;;   'float  each coefficient rounded to a flonum, each sum one linear
;;;;           combination (make-erk-stepper), on any vector space;
;;;;   'rcl    rational coefficient lists, integer numerators over a common
;;;;           denominator (make-rcl-stepper), on f64vectors; the tableau
;;;;           needs a continuous extension.
;;;;
;;;; Both reuse stages between steps in the same way.

(module ode-method

  (method? erk-method method-tableau method-kernel method-name method-stepper)

  (import (scheme base) (chicken base) datatype
          ode-tableau ode-vspace ode-erk ode-problem)

  (define-datatype method method?
    (ERK (tab tableau?) (kernel symbol?)))

  ;; The explicit Runge-Kutta method of tableau tab with the given kernel.
  (define (erk-method tab #!key (kernel 'float))
    (unless (tableau-explicit? tab)
      (error 'erk-method "tableau is not explicit" (tableau-name tab)))
    (case kernel
      ((float) #t)
      ((rcl) (unless (tableau-dense tab)
               (error 'erk-method "the 'rcl kernel needs a tableau with dense output"
                      (tableau-name tab))))
      (else (error 'erk-method "kernel must be 'float or 'rcl" kernel)))
    (ERK tab kernel))

  (define (method-tableau m) (cases method m (ERK (tab kernel) tab)))
  (define (method-kernel m) (cases method m (ERK (tab kernel) kernel)))
  (define (method-name m) (tableau-name (method-tableau m)))

  ;; A stepper for method m bound to the right-hand side of problem p:
  ;; the problem's own stepper for m when it provides one (problem-stepper),
  ;; else one over the vector space vs (an f64vector space of the
  ;; problem's dimension by default; the 'rcl kernel works on f64vectors
  ;; only).
  (define (method-stepper m p #!key (vspace #f))
    (or (problem-stepper p m vspace)
        (make-method-stepper m p vspace)))

  (define (make-method-stepper m p vspace)
    (let ((n (problem-dimension p)) (rhs! (problem-rhs! p)))
      (cases method m
        (ERK (tab kernel)
          (case kernel
            ((float) (make-erk-stepper tab (or vspace (make-f64-vspace n)) rhs!))
            ((rcl) (make-rcl-stepper tab n rhs!)))))))

) ; end module ode-method
