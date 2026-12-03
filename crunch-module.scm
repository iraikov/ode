;;;; crunch-module.scm
;;;;
;;;; Compiles generated code with the embedded CRUNCH compiler of the
;;;; crunch egg and loads it into the running process.
;;;;
;;;; A generated module is a CHICKEN module whose (crunch ...) form defines
;;;; kernels: procedures over numeric vectors.  Every generated name
;;;; contains crunch-id-placeholder, which is replaced by an identifier
;;;; derived from the module's text, because the C names of all loaded
;;;; kernels share one namespace.  When loaded, the module hands an alist
;;;; from keys to its kernels to ode-crunch-install-module!.
;;;;
;;;; crunch-compile-module compiles a module into a loadable library in a
;;;; cache directory, named after the hash of its text, and loads it; a
;;;; later process with the same text loads the library without compiling.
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

  (crunch-id-placeholder crunch-flonum crunch-module-text crunch-compile-module
   ode-crunch-install-module! ode-crunch-cache-directory ode-crunch-csc
   crunch-source-hash)

  (import scheme (scheme base) (chicken base) (chicken foreign) (chicken file)
          (chicken pathname) (chicken process) (chicken process-context)
          (chicken process-context posix) (chicken platform) (chicken string)
          (chicken format) (chicken port) (chicken condition) (chicken bitwise)
          (chicken eval) (chicken flonum) (chicken io) (chicken pretty-print)
          (only srfi-1 filter-map find append-map)
          srfi-69)
  (import-for-syntax scheme (chicken base) (chicken io))

  ;;;; ------------------------------------------------------------
  ;;;; Settings
  ;;;; ------------------------------------------------------------

  (define crunch-id-placeholder "CRUNCHMODULEID")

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

  ;; The text of a module whose (crunch ...) form holds crunch-forms
  ;; (declarations and definitions), and which installs install, an alist
  ;; from keys to the names of its kernels.
  (define (crunch-module-text crunch-forms install)
    (parameterize ((flonum-print-precision 17))
      (call-with-output-string
       (lambda (p)
         (pp `(module ,(string->symbol (string-append "crunch-module-" crunch-id-placeholder)) ()
                (import scheme (chicken base) (chicken foreign) (chicken flonum)
                        (chicken number-vector) crunch (crunch c)
                        (only ode-crunch ode-crunch-install-module!))
                (include "crunch-numvector-fix.scm")
                (crunch ,@crunch-forms)
                (ode-crunch-install-module!
                 ,crunch-id-placeholder
                 (list ,@(map (lambda (k) `(cons ',(car k) ,(cdr k))) install))))
             p)))))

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

  (define (string-replace-all s from to)
    (let ((n (string-length from)))
      (let loop ((start 0) (acc '()))
        (let ((k (substring-index from s start)))
          (if k
              (loop (+ k n) (cons to (cons (substring s start k) acc)))
              (apply string-append (reverse (cons (substring s start) acc))))))))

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

  ;; Compiles and loads a module of the given text (see crunch-module-text),
  ;; or interprets it.  Returns (values kernels compiled?), kernels an
  ;; alist from keys to procedures.
  ;;
  ;;   backend          'compiled (default) or 'interpreted
  ;;   cache-directory  as ode-crunch-cache-directory
  ;;   csc              as ode-crunch-csc
  ;;   on-failure       called with a message when compilation fails, before
  ;;                    the interpreter is used (default: a warning on the
  ;;                    current error port)
  (define (crunch-compile-module text #!key (backend 'compiled)
                                 (cache-directory (ode-crunch-cache-directory))
                                 (csc (ode-crunch-csc))
                                 (on-failure #f))
    (let* ((id (crunch-source-hash text))
           (source (string-replace-all text crunch-id-placeholder id)))
      (if (eq? backend 'interpreted)
          (values (interpret-module source) #f)
          (receive (kernels msg)
              (load-module (or (and cache-directory (ensure-directory cache-directory))
                               (create-temporary-directory))
                           id text source csc)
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
