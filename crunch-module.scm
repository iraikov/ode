;;;; crunch-module.scm
;;;;
;;;; Compiles generated code with the embedded CRUNCH compiler of the
;;;; crunch egg and loads it into the running process.
;;;;
;;;; Generated code is written in units.  A unit is a named group of
;;;; CRUNCH forms (type declarations and definitions) with its own
;;;; namespace: the names it defines at top level are its local names,
;;;; and code in the unit refers to them by those names.  Code in one
;;;; unit refers to an exported name of another unit through a reference
;;;; made by unit-ref.  The crunch-unit form writes a unit as quasiquoted
;;;; code, so that ,expr inserts a value computed in Scheme:
;;;;
;;;;   (crunch-unit vdp (export rhs)
;;;;     (: (rhs f64vector f64vector f64vector) void)
;;;;     (define (rhs tv y dy) ...))
;;;;
;;;; A local binding (let, let*, letrec, do, lambda, or a parameter or
;;;; inner definition) of a unit's local name is an error, so that every
;;;; occurrence of a local name in a unit means the unit-level definition.
;;;;
;;;; crunch-link-units puts units into one module: a CHICKEN module whose
;;;; (crunch ...) form holds the units' code, and which, when loaded,
;;;; hands an alist from keys to its kernels to ode-crunch-install-module!.
;;;; The C names of all loaded kernels share one namespace, so every local
;;;; name becomes unit_ID_name, where ID is a hash of the module's code.
;;;; The hash is taken over the module written with the names unit_name,
;;;; which contain no ID; the names are then renamed in the code itself,
;;;; not in its text.
;;;;
;;;; crunch-compile-module compiles a linked module into a loadable library
;;;; in a cache directory, named after the module's ID, and loads it; a
;;;; later process with the same code loads the library without compiling.
;;;; When the compiler fails or is missing, the body of the (crunch ...)
;;;; form, read back from the same text, is evaluated by the interpreter
;;;; instead, so interpreted and compiled kernels always come from
;;;; identical source.
;;;;
;;;; Compiled kernels compute what interpreted ones compute: csc is called
;;;; with -ffp-contract=off (no fused multiply-add) and -fno-builtin (no
;;;; evaluation or rewriting of libm calls by the C compiler), and float
;;;; literals are written so that they read back as the same double
;;;; (crunch-flonum).

(module ode-crunch

  (crunch-unit make-crunch-unit crunch-unit? crunch-unit-name crunch-unit-locals
   crunch-unit-exports crunch-unit-forms unit-ref crunch-ref? crunch-ref-unit crunch-ref-name
   crunch-link-units linked-module? linked-module-id linked-module-key linked-module-text
   crunch-flonum crunch-compile-module
   ode-crunch-install-module! ode-crunch-cache-directory ode-crunch-csc
   crunch-source-hash)

  (import scheme (scheme base) (chicken base) (chicken foreign) (chicken file)
          (chicken pathname) (chicken process) (chicken process-context)
          (chicken process-context posix) (chicken platform) (chicken string)
          (chicken format) (chicken port) (chicken condition) (chicken bitwise)
          (chicken eval) (chicken flonum) (chicken io) (chicken pretty-print)
          (only srfi-1 filter-map find append-map every delete-duplicates)
          srfi-69)
  (import-for-syntax scheme (chicken base) (chicken io) (chicken syntax))

  ;;;; ------------------------------------------------------------
  ;;;; Settings
  ;;;; ------------------------------------------------------------

  ;; The directory holding compiled modules: $ODE_KERNEL_CACHE, else
  ;; $XDG_CACHE_HOME/ode/kernels, else ~/.cache/ode/kernels.  #f compiles in
  ;; a new temporary directory.
  (define (default-cache-directory)
    (let ((env (get-environment-variable "ODE_KERNEL_CACHE")))
      (if (and env (not (string=? env "")))
          env
          (let ((xdg (get-environment-variable "XDG_CACHE_HOME"))
                (home (get-environment-variable "HOME")))
            (cond ((and xdg (not (string=? xdg ""))) (make-pathname (list xdg "ode") "kernels"))
                  (home (make-pathname (list home ".cache" "ode") "kernels"))
                  (else #f))))))

  (define ode-crunch-cache-directory (make-parameter (default-cache-directory)))

  ;; The csc program that compiles generated modules.
  (define ode-crunch-csc
    (make-parameter (make-pathname (foreign-value "C_INSTALL_BIN_HOME" c-string) "csc")))

  (define csc-options
    '("-s" "-O2" "-d1" "-C" "-O3 -DNDEBUG -ffp-contract=off -fno-builtin"))

  ;; The directory of crunch.h, read from the crunch egg's installed-file
  ;; list, else taken from $CHICKEN_INSTALL_PREFIX; #f when not found.
  (define (find-crunch-include-directory)
    (define (egg-info-directories repo)
      (let ((info (make-pathname repo "crunch" "egg-info")))
        (if (file-exists? info)
            (let* ((data (handle-exceptions e #f (call-with-input-file info read)))
                   (files (cond ((and (pair? data) (assq 'installed-files data)) => cdr)
                                (else '()))))
              (filter-map (lambda (f)
                            (and (string? f)
                                 (equal? (pathname-strip-directory f) "crunch.h")
                                 (pathname-directory f)))
                          files))
            '())))
    (let ((prefix (get-environment-variable "CHICKEN_INSTALL_PREFIX")))
      (find (lambda (d) (file-exists? (make-pathname d "crunch.h")))
            (append (append-map egg-info-directories (repository-path))
                    (if prefix
                        (list (make-pathname prefix "include")
                              (make-pathname (list prefix "include") "chicken"))
                        '())))))

  (define crunch-include-options
    (let ((opts 'unknown))
      (lambda ()
        (when (eq? opts 'unknown)
          (set! opts (let ((d (find-crunch-include-directory)))
                       (if d (list "-C" (string-append "-I" d)) '()))))
        opts)))

  ;; The text of a file of ode's source directory, read when this module
  ;; is compiled.
  (define-syntax file-text
    (er-macro-transformer
     (lambda (form r c)
       (call-with-input-file (cadr form) (lambda (p) (read-string #f p))))))

  (define support-files
    (list (cons "crunch-numvector-fix.scm" (file-text "crunch-numvector-fix.scm"))))

  ;;;; ------------------------------------------------------------
  ;;;; Module text
  ;;;; ------------------------------------------------------------

  ;; A float literal that reads back as exactly x: x itself when its
  ;; 17-digit written form reads back exactly with CHICKEN's reader (module
  ;; text is written with 17 digits, and csc reads it), else x written as
  ;; an integer mantissa times a power of two, both of which read exactly.
  (define (crunch-flonum x)
    (if (or (not (finite? x))
            (eqv? (string->number (parameterize ((flonum-print-precision 17))
                                    (call-with-output-string (lambda (p) (write x p)))))
                  x))
        x
        (let* ((q (inexact->exact x))
               (k (- (integer-length (denominator q)) 1)))
          `(* ,(exact->inexact (numerator q)) (fpexpt 2.0 ,(exact->inexact (- k)))))))

  ;;;; ------------------------------------------------------------
  ;;;; Units
  ;;;; ------------------------------------------------------------

  (define-record-type crunch-unit-type
    (%make-crunch-unit name locals exports forms)
    crunch-unit?
    (name crunch-unit-name) (locals crunch-unit-locals)
    (exports crunch-unit-exports) (forms crunch-unit-forms))

  ;; A reference to the local name `name` of the unit named `unit`.
  (define-record-type crunch-ref
    (make-crunch-ref unit name)
    crunch-ref?
    (unit crunch-ref-unit) (name crunch-ref-name))

  ;; The name a top-level form defines or declares, or #f.
  (define (form-local f)
    (and (pair? f) (pair? (cdr f))
         (memq (car f) '(define :))
         (let ((target (cadr f)))
           (cond ((symbol? target) target)
                 ((and (pair? target) (symbol? (car target))) (car target))
                 (else #f)))))

  ;; Signals an error when a binding inside forms binds one of locals.
  (define (check-shadowing who locals forms)
    (define (bad v form)
      (error 'crunch-unit "a local binding shadows a unit-level name" who v
             (if (pair? form) (car form) form)))
    (define (check-var v form)
      (when (and (symbol? v) (memq v locals)) (bad v form)))
    (define (check-formals fs form)
      (cond ((symbol? fs) (check-var fs form))
            ((pair? fs) (check-var (car fs) form) (check-formals (cdr fs) form))))
    (define (check-bindings bs form)
      (when (list? bs)
        (for-each (lambda (b)
                    (if (pair? b)
                        (begin (check-var (car b) form) (walk-list (cdr b)))
                        (check-var b form)))
                  bs)))
    (define (walk-list xs)
      (cond ((pair? xs) (walk (car xs) #f) (walk-list (cdr xs)))))
    (define (walk x top?)
      (when (pair? x)
        (case (car x)
          ((quote) #t)
          ((let)
           (cond ((and (pair? (cdr x)) (symbol? (cadr x)) (pair? (cddr x)))
                  (check-var (cadr x) x)
                  (check-bindings (caddr x) x)
                  (walk-list (cdddr x)))
                 ((pair? (cdr x))
                  (check-bindings (cadr x) x)
                  (walk-list (cddr x)))))
          ((let* letrec letrec*)
           (when (pair? (cdr x))
             (check-bindings (cadr x) x)
             (walk-list (cddr x))))
          ((do)
           (when (pair? (cdr x))
             (check-bindings (cadr x) x)
             (walk-list (cddr x))))
          ((lambda)
           (when (pair? (cdr x))
             (check-formals (cadr x) x)
             (walk-list (cddr x))))
          ((define)
           (when (pair? (cdr x))
             (let ((target (cadr x)))
               (if (pair? target)
                   (begin (unless top? (check-var (car target) x))
                          (check-formals (cdr target) x))
                   (unless top? (check-var target x)))
               (walk-list (cddr x)))))
          (else (walk-list x)))))
    (for-each (lambda (f) (walk f #t)) forms))

  ;; A unit named name (a symbol or string) holding the CRUNCH forms
  ;; forms.  export is the list of local names other units may refer to,
  ;; or #t for all of them.
  (define (make-crunch-unit name forms #!key (export #t))
    (let* ((name (if (string? name) (string->symbol name) name))
           (locals (delete-duplicates (filter-map form-local forms) eq?))
           (exports (if (eq? export #t) locals export)))
      (unless (symbol? name)
        (error 'make-crunch-unit "a unit name is a symbol or string" name))
      (for-each (lambda (e)
                  (unless (memq e locals)
                    (error 'make-crunch-unit "exported name is not defined in the unit" name e)))
                exports)
      (check-shadowing name locals forms)
      (%make-crunch-unit name locals exports forms)))

  ;; (crunch-unit name [(export id ...)] form ...): a unit whose forms are
  ;; quasiquoted.  Without an export clause every local name is exported.
  (define-syntax crunch-unit
    (er-macro-transformer
     (lambda (form r c)
       (let* ((name (cadr form))
              (rest (cddr form))
              (spec (and (pair? rest) (pair? (car rest))
                         (eq? (strip-syntax (caar rest)) 'export)
                         (car rest)))
              (body (if spec (cdr rest) rest)))
         `(,(r 'make-crunch-unit) (,(r 'quote) ,name) (,(r 'quasiquote) ,body)
           ,@(if spec `(export: (,(r 'quote) ,(cdr spec))) '()))))))

  ;; A reference to the exported name `name` of unit u, for use in the
  ;; code of another unit or in the install alist of crunch-link-units.
  (define (unit-ref u name)
    (unless (memq name (crunch-unit-exports u))
      (error 'unit-ref "name is not exported by the unit" (crunch-unit-name u) name))
    (make-crunch-ref (crunch-unit-name u) name))

  ;;;; ------------------------------------------------------------
  ;;;; Linking
  ;;;; ------------------------------------------------------------

  (define-record-type linked-module
    (make-linked-module id key text)
    linked-module?
    (id linked-module-id) (key linked-module-key) (text linked-module-text))

  ;; A string with every character other than a letter, digit or
  ;; underscore replaced by an underscore.
  (define (c-identifier x)
    (list->string
     (map (lambda (ch) (if (or (char-alphabetic? ch) (char-numeric? ch) (char=? ch #\_)) ch #\_))
          (string->list (if (symbol? x) (symbol->string x) x)))))

  ;; forms with every local name of its unit and every reference renamed
  ;; by (namer unit-name local-name).  Quoted data is left alone.
  (define (rename-forms forms local? namer unit)
    (define (rename x)
      (cond ((symbol? x) (if (local? x) (namer unit x) x))
            ((crunch-ref? x) (namer (crunch-ref-unit x) (crunch-ref-name x)))
            ((pair? x) (if (eq? (car x) 'quote) x (rename-list x)))
            (else x)))
    (define (rename-list x)
      (cond ((pair? x) (cons (rename (car x)) (rename-list (cdr x))))
            ((null? x) '())
            (else (rename x))))
    (rename-list forms))

  ;; The text of the module of the given (crunch ...) forms, installing
  ;; install (an alist from keys to kernel names), for module id id (#f
  ;; for the text that is hashed).
  (define (module-text id forms install)
    (parameterize ((flonum-print-precision 17))
      (call-with-output-string
       (lambda (p)
         (pp `(module ,(string->symbol (if id (string-append "crunch-module-" id) "crunch-module")) ()
                (import scheme (chicken base) (chicken foreign) (chicken flonum)
                        (chicken number-vector) crunch (crunch c)
                        (only ode-crunch ode-crunch-install-module!))
                (include "crunch-numvector-fix.scm")
                (crunch ,@forms)
                (ode-crunch-install-module!
                 ,(or id "")
                 (list ,@(map (lambda (k) `(cons ',(car k) ,(cdr k))) install))))
             p)))))

  ;; The module holding the code of units, a list of units with distinct
  ;; names, and installing install, an alist from keys to references
  ;; (unit-ref) to the kernels to install under those keys.
  (define (crunch-link-units units install)
    (define (check-names)
      (let ((names (map crunch-unit-name units))
            (seen (make-hash-table equal?)))
        (unless (= (length names) (length (delete-duplicates names eq?)))
          (error 'crunch-link-units "two units have the same name" names))
        ;; unit_name must be distinct for distinct (unit, name) pairs
        (for-each
         (lambda (u)
           (for-each
            (lambda (l)
              (let* ((c (string-append (c-identifier (crunch-unit-name u)) "_" (c-identifier l)))
                     (prev (hash-table-ref/default seen c #f)))
                (when prev
                  (error 'crunch-link-units "two local names give the same C name"
                         prev (cons (crunch-unit-name u) l)))
                (hash-table-set! seen c (cons (crunch-unit-name u) l))))
            (crunch-unit-locals u)))
         units)))
    (define (check-ref r)
      (let ((u (find (lambda (u) (eq? (crunch-unit-name u) (crunch-ref-unit r))) units)))
        (unless (and u (memq (crunch-ref-name r) (crunch-unit-locals u)))
          (error 'crunch-link-units "reference to a unit that is not linked"
                 (crunch-ref-unit r) (crunch-ref-name r)))))
    (define (code namer)
      (append-map (lambda (u)
                    (let ((locals (crunch-unit-locals u)))
                      (rename-forms (crunch-unit-forms u)
                                    (lambda (s) (memq s locals))
                                    (lambda (unit l)
                                      (check-ref (make-crunch-ref unit l))
                                      (namer unit l))
                                    (crunch-unit-name u))))
                  units))
    (define (installed namer)
      (map (lambda (k)
             (let ((r (cdr k)))
               (unless (crunch-ref? r)
                 (error 'crunch-link-units "an installed kernel is given by unit-ref" (car k) r))
               (check-ref r)
               (cons (car k) (namer (crunch-ref-unit r) (crunch-ref-name r)))))
           install))
    (check-names)
    (let* ((plain (lambda (unit l)
                    (string->symbol (string-append (c-identifier unit) "_" (c-identifier l)))))
           (key (module-text #f (code plain) (installed plain)))
           (id (crunch-source-hash key))
           (final (lambda (unit l)
                    (string->symbol (string-append (c-identifier unit) "_" id "_" (c-identifier l))))))
      (make-linked-module id key (module-text id (code final) (installed final)))))

  ;;;; ------------------------------------------------------------
  ;;;; Utilities
  ;;;; ------------------------------------------------------------

  ;; 16 hex digits from two 32-bit FNV-1a hashes of s.
  (define (crunch-source-hash s)
    (define (fnv offset)
      (let ((n (string-length s)))
        (do ((k 0 (+ k 1))
             (h offset (bitwise-and (* (bitwise-xor h (char->integer (string-ref s k))) 16777619)
                                    #xffffffff)))
            ((= k n) h))))
    (define (hex8 x)
      (let ((t (number->string x 16)))
        (string-append (make-string (- 8 (string-length t)) #\0) t)))
    (string-append (hex8 (fnv 2166136261)) (hex8 (fnv 84696351))))

  (define (read-file path)
    (and (file-exists? path) (call-with-input-file path (lambda (p) (read-string #f p)))))

  (define (write-file path text)
    (call-with-output-file path (lambda (p) (display text p))))

  (define (shell-quote1 s) (string-append "'" (string-translate* s '(("'" . "'\\''"))) "'"))

  (define (ensure-directory dir)
    (handle-exceptions e #f
      (unless (directory-exists? dir) (create-directory dir #t))
      (and (directory-exists? dir) dir)))

  ;;;; ------------------------------------------------------------
  ;;;; Compiling and loading
  ;;;; ------------------------------------------------------------

  ;; Kernel alists installed by loaded modules, by id.
  (define installed-modules (make-hash-table equal?))

  ;; Called by a generated module when it is loaded.
  (define (ode-crunch-install-module! id kernels)
    (hash-table-set! installed-modules id kernels))

  ;; Loads module id from dir, compiling source first unless dir holds a
  ;; library compiled from the same key text.  Returns the kernel alist and
  ;; #f, or #f and a message.
  (define (load-module dir id key-text source csc)
    (let* ((base (make-pathname dir (string-append "crunch-module-" id)))
           (so (string-append base ".so"))
           (keyfile (string-append base ".key"))
           (cached? (and (file-exists? so) (equal? (read-file keyfile) key-text))))
      (define (do-load)
        (let ((ks (hash-table-ref/default installed-modules id #f)))
          (if ks
              (values ks #f)
              (handle-exceptions e
                  (values #f (string-append "loading " so " failed: "
                                            (or ((condition-property-accessor 'exn 'message #f) e) "")))
                (load so)
                (let ((ks (hash-table-ref/default installed-modules id #f)))
                  (if ks
                      (values ks #f)
                      (values #f (string-append so " did not install its kernels"))))))))
      (if cached?
          (do-load)
          (let* ((tag (string-append "." (number->string (current-process-id))))
                 (src (string-append base tag ".scm"))
                 (tmp (string-append base tag ".so"))
                 (log (string-append base ".log")))
            (for-each (lambda (f)
                        (let ((path (make-pathname dir (car f))))
                          (unless (equal? (read-file path) (cdr f))
                            (write-file path (cdr f)))))
                      support-files)
            (write-file src source)
            (let* ((cmd (string-append
                         (shell-quote1 csc) " "
                         (string-intersperse (map shell-quote1 (append csc-options (crunch-include-options))) " ")
                         " -I " (shell-quote1 dir) " " (shell-quote1 src) " -o " (shell-quote1 tmp)
                         " > " (shell-quote1 log) " 2>&1"))
                   (status (handle-exceptions e 1 (system cmd))))
              (cond ((and (eqv? status 0) (file-exists? tmp))
                     (rename-file tmp so #t)
                     (rename-file src (string-append base ".scm") #t)
                     (write-file keyfile key-text)
                     (do-load))
                    (else
                     (when (file-exists? tmp) (delete-file tmp))
                     (values #f (string-append "compiling " src " failed; see " log)))))))))

  ;;;; ------------------------------------------------------------
  ;;;; Interpreting
  ;;;; ------------------------------------------------------------

  ;; libm functions without a CRUNCH primitive, for interpreted code.
  (define libm-procedures
    `((tgamma . ,(foreign-lambda double "tgamma" double))
      (lgamma . ,(foreign-lambda double "lgamma" double))
      (log10 . ,(foreign-lambda double "log10" double))
      (log2 . ,(foreign-lambda double "log2" double))
      (log1p . ,(foreign-lambda double "log1p" double))
      (hypot . ,(foreign-lambda double "hypot" double double))
      (cosh . ,(foreign-lambda double "cosh" double))
      (sinh . ,(foreign-lambda double "sinh" double))
      (tanh . ,(foreign-lambda double "tanh" double))))

  (define interpreter-ready #f)

  ;; Evaluates the body of the (crunch ...) form of source, a module text
  ;; with its id substituted, and returns the installed alist.  Type
  ;; declarations are skipped; c-external declarations of libm functions
  ;; are bound to the same libm functions.
  (define (interpret-module source)
    (unless interpreter-ready
      (eval '(import scheme (chicken base) (chicken flonum) (chicken number-vector)))
      (set! interpreter-ready #t))
    (let* ((module (with-input-from-string source read))
           (crunch-form (find (lambda (f) (and (pair? f) (eq? (car f) 'crunch))) module))
           (install (find (lambda (f) (and (pair? f) (eq? (car f) 'ode-crunch-install-module!)))
                          module)))
      (for-each
       (lambda (f)
         (cond ((and (pair? f) (eq? (car f) ':)) #f)
               ((and (pair? f) (eq? (car f) 'define) (symbol? (cadr f))
                     (pair? (caddr f)) (eq? (car (caddr f)) 'c-external))
                (let ((fname (caddr (caddr f))))
                  (eval `(define ,(cadr f) ',(cdr (or (assq fname libm-procedures)
                                                       (error 'crunch-compile-module
                                                              "no interpreter binding for" fname)))))))
               (else (eval f))))
       (cdr crunch-form))
      (eval (caddr install))))

  ;; Compiles and loads a linked module (see crunch-link-units), or
  ;; interprets it.  Returns (values kernels compiled?), kernels an
  ;; alist from keys to procedures.
  ;;
  ;;   backend          'compiled (default) or 'interpreted
  ;;   cache-directory  as ode-crunch-cache-directory
  ;;   csc              as ode-crunch-csc
  ;;   on-failure       called with a message when compilation fails, before
  ;;                    the interpreter is used (default: a warning on the
  ;;                    current error port)
  (define (crunch-compile-module linked #!key (backend 'compiled)
                                 (cache-directory (ode-crunch-cache-directory))
                                 (csc (ode-crunch-csc))
                                 (on-failure #f))
    (let ((id (linked-module-id linked))
          (source (linked-module-text linked)))
      (if (eq? backend 'interpreted)
          (values (interpret-module source) #f)
          (receive (kernels msg)
              (load-module (or (and cache-directory (ensure-directory cache-directory))
                               (create-temporary-directory))
                           id (linked-module-key linked) source csc)
            (if kernels
                (values kernels #t)
                (begin
                  (if on-failure
                      (on-failure msg)
                      (let ((p (current-error-port)))
                        (display "ode-crunch: " p) (display msg p)
                        (display "; using interpreted code" p) (newline p)))
                  (values (interpret-module source) #f)))))))

) ; end module ode-crunch
