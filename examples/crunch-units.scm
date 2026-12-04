;;;; examples/crunch-units.scm
;;;;
;;;; CRUNCH units and linking, the layer under CRUNCH problems.
;;;;
;;;; A unit is a named group of CRUNCH definitions with its own namespace:
;;;; code in a unit uses the unit's local names, and refers to an exported
;;;; name of another unit through unit-ref.  Linking puts units into one
;;;; module and gives every local name a C name unit_ID_name, where ID is a
;;;; hash of the module's code, so that two units may define the same
;;;; local name.  The module is compiled, cached and loaded; its installed
;;;; kernels are Scheme procedures.
;;;;
;;;; Run with: csi -s examples/crunch-units.scm

(import srfi-4 ode-crunch)

(define factor-a 2.0)
(define factor-b 3.0)

;; ,expr inserts a value computed in Scheme
(define a
  (crunch-unit a (export scale)
    (: (scale f64vector f64vector) void)
    (define (scale v out)
      (let ((n (f64vector-length v)))
        (do ((i 0 (+ i 1))) ((= i n))
          (f64vector-set! out i (* ,factor-a (f64vector-ref v i))))))))

;; the same local name in another unit
(define b
  (crunch-unit b
    (: (scale f64vector f64vector) void)
    (define (scale v out)
      (let ((n (f64vector-length v)))
        (do ((i 0 (+ i 1))) ((= i n))
          (f64vector-set! out i (* ,factor-b (f64vector-ref v i))))))))

;; a reference to a's kernel
(define c
  (crunch-unit c
    (: (twice f64vector f64vector f64vector) void)
    (define (twice v tmp out)
      (begin (,(unit-ref a 'scale) v tmp) (,(unit-ref a 'scale) tmp out)))))

(define module
  (crunch-link-units (list a b c)
                     `((a . ,(unit-ref a 'scale)) (b . ,(unit-ref b 'scale)) (c . ,(unit-ref c 'twice)))))

(print "module ID: " (linked-module-id module))

(receive (kernels compiled?) (crunch-compile-module module)
  (print (if compiled? "compiled" "interpreted (no C compiler)"))
  (let ((v (f64vector 1.0 -0.5)) (tmp (make-f64vector 2)) (out (make-f64vector 2)))
    ((alist-ref 'a kernels) v out) (print "a's scale:  " out)
    ((alist-ref 'b kernels) v out) (print "b's scale:  " out)
    ((alist-ref 'c kernels) v tmp out) (print "c's twice:  " out)))
