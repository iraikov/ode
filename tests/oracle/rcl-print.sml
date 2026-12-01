(* Printing helpers for the RCL oracle: write rk.sml's internal tables
   as Scheme s-expressions, with enough digits to round-trip each real
   exactly. *)

structure RealState =
struct
  type state = real
  fun state () = 0.0
  fun copy (a, b) = a
  fun scale (a, b, y) = Real.* (a, b)
  fun sum (a, b, y) = Real.+ (a, b)
  fun mul (a, b, y) = Real.* (a, b)
  fun apply (f, x, y) = f x
  val show = Real.toString
end

structure RclPrint =
struct
  fun r x = String.translate (fn #"~" => "-" | c => String.str c)
                             (Real.fmt (StringCvt.SCI (SOME 17)) x)
  fun reals xs = String.concatWith " " (map r xs)
  fun rcl (d, ns) = "(" ^ r d ^ (if null ns then "" else " " ^ reals ns) ^ ")"
  fun rcls xs = String.concatWith " " (map rcl xs)
  fun entry (name, cs, ras, bs, ds, ws) =
      "((name " ^ name ^ ")\n (cs " ^ reals cs ^ ")\n (as " ^ rcls ras ^ ")\n (bs " ^
      (let val (d, ns) = bs in r d ^ (if null ns then "" else " " ^ reals ns) end) ^ ")\n (ds " ^
      (let val (d, ns) = ds in r d ^ (if null ns then "" else " " ^ reals ns) end) ^ ")" ^
      (case ws of NONE => "" | SOME w => "\n (ws " ^ rcls w ^ ")") ^ ")\n"
  fun out s = TextIO.output (TextIO.stdOut, s)
end
