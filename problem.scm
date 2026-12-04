;;;; problem.scm
;;;;
;;;; Initial value problems y' = f(t, y): the model, apart from any
;;;; method of solving it.  A problem gives the dimension of y and the
;;;; right-hand side f; a solver (ode-solver) binds a method (ode-method)
;;;; to a problem.
;;;;
;;;; The protocol:
;;;;
;;;;   (problem-dimension p)   the dimension of y
;;;;   (problem-rhs! p)        (lambda (t y ydot) ...), writing f(t, y)
;;;;                           into the f64vector (or vector-space element)
;;;;                           ydot
;;;;   (problem-crunch p)      the CRUNCH form of the problem, or #f for a
;;;;                           problem given only by a Scheme procedure
;;;;   (problem-context p)     the extra arguments of the problem's
;;;;                           compiled kernels, in order; () when none
;;;;   (problem-stepper p m vspace)
;;;;                           a stepper the problem itself provides for
;;;;                           method m (a compiled one, for a CRUNCH
;;;;                           problem), or #f to let the method make one
;;;;
;;;; make-ode-problem makes a problem from a Scheme procedure.

(module ode-problem

  (problem? problem-dimension problem-rhs! problem-crunch problem-context
   problem-stepper make-ode-problem)

  (import (scheme base) (chicken base) yasos)

  (define-predicate problem?)
  (define-operation (problem-dimension p))
  (define-operation (problem-rhs! p))
  (define-operation (problem-crunch p) #f)
  (define-operation (problem-context p) '())
  (define-operation (problem-stepper p m vspace) #f)

  ;; The problem y' = rhs(t, y) on vectors of dimension n.
  (define (make-ode-problem #!key n rhs)
    (unless (and (integer? n) (>= n 0))
      (error 'make-ode-problem "n must be a nonnegative integer" n))
    (unless (procedure? rhs)
      (error 'make-ode-problem "rhs must be a procedure (lambda (t y ydot) ...)" rhs))
    (object
     ((problem? self) #t)
     ((problem-dimension self) n)
     ((problem-rhs! self) rhs)))

) ; end module ode-problem
