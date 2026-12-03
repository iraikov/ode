;;;; tests/step-scheduler.scm
;;;;
;;;; Well-formedness of the step schedulers (ode-step-scheduler): every
;;;; transition sets every state field and names an existing phase, and
;;;; the roots of a phase-cycle scheduler match the phase they lead to.
;;;; Included from run.scm.

(test-group "step scheduler well-formedness"
  ;; All S:Trans nodes of a statement tree.
  (define (transitions s)
    (cases step-schedule-stmt s
      (S:Let (bnds rest) (transitions rest))
      (S:Act (outs prim args rest) (transitions rest))
      (S:MatchRoot (tag outs rest) (transitions rest))
      (S:If (test ift iff) (append (transitions ift) (transitions iff)))
      (S:Case (subject arms) (append-map (lambda (a) (transitions (cdr a))) arms))
      (S:Trans (phase fields root) (list s))))
  (define (root-tag r)
    (and r (cases step-schedule-root r
             (S:RootBefore () 'before) (S:RootStep (hs) 'step)
             (S:RootFound (i hs) 'found) (S:RootAfter (i hs) 'after))))
  (for-each
   (lambda (name sch)
     (let* ((fields (step-scheduler-fields sch))
            (value-fields (filter (lambda (f) (not (eq? f 'root))) fields))
            (phase-names (map step-scheduler-phase-name (step-scheduler-phases sch)))
            (ts (append-map (lambda (ph) (transitions (step-scheduler-phase-body ph)))
                            (step-scheduler-phases sch))))
       (test-assert (format "~a: has transitions" name) (pair? ts))
       (for-each
        (lambda (t)
          (cases step-schedule-stmt t
            (S:Trans (phase falist root)
              (test-assert (format "~a: transition to ~a sets exactly the state fields" name phase)
                           (lset= eq? value-fields (map car falist)))
              (test-assert (format "~a: transition to ~a names a phase" name phase)
                           (memq phase phase-names))
              (test-assert (format "~a: transition to ~a carries a matching root" name phase)
                           (if (eq? (step-scheduler-topology sch) 'flat-step)
                               (not root)
                               (eq? (root-tag root) phase))))
            (else #f)))
        ts)))
   '(flat-step event regime)
   (list (make-flat-step-scheduler)
         (make-phase-cycle-scheduler has-regime?: #f)
         (make-phase-cycle-scheduler has-regime?: #t))))
