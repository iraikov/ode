#!/bin/sh
# Rebuild the rk.sml RCL oracle data in tests/data with MLton.
# Usage: tests/oracle/regenerate.sh  (from any directory)
set -e
here=$(cd "$(dirname "$0")" && pwd)
salt_rk=${SALT_RK:-$HOME/src/scheme/salt/sml-lib/rk}
salt_lib=${SALT_LIB:-$HOME/src/scheme/salt/sml-lib}
rklib=${RKLIB:-$HOME/src/ML/rklib}
out=${OUT:-${TMPDIR:-/tmp}}
cd "$here"
mlton -mlb-path-var "SALT_RK $salt_rk" -output "$out/rcl-oracle-salt" rcl-oracle-salt.mlb
mlton -mlb-path-var "RKLIB $rklib" -output "$out/rcl-oracle-rklib" rcl-oracle-rklib.mlb
"$out/rcl-oracle-salt" > ../data/rcl-salt.scm
"$out/rcl-oracle-rklib" > ../data/rcl-rklib.scm
mlton -mlb-path-var "SALT_LIB $salt_lib" -output "$out/rk-sml-steps" rk-sml-steps.mlb
"$out/rk-sml-steps" > ../data/rk-sml-steps-vdp.scm
echo "wrote tests/data/rcl-salt.scm, tests/data/rcl-rklib.scm and tests/data/rk-sml-steps-vdp.scm"
