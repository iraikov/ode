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
mlton -mlb-path-var "SALT_LIB $salt_lib" -mlb-path-var "PRINTF_LIB $salt_lib/printf" \
      -output "$out/findroot-oracle" findroot-oracle.mlb
"$out/findroot-oracle" > ../data/findroot-brent.scm
echo "wrote tests/data/findroot-brent.scm"
mlton -default-ann "allowFFI true" -mlb-path-var "RK_LIB $salt_lib/rk" \
      -mlb-path-var "DYNAMICS_LIB $salt_lib/dynamics" -mlb-path-var "PRIOQ_LIB $salt_lib/prioq" \
      -mlb-path-var "STATE_LIB $salt_lib/state" -mlb-path-var "MODEL_LIB $salt_lib/model" \
      -mlb-path-var "PRINTF_LIB $salt_lib/printf" -mlb-path-var "FINDROOT_LIB $salt_lib/findroot" \
      -mlb-path-var "MLTON_CHECK ${MLTON_CHECK:-$HOME/src/scheme/salt/mlton-check}" \
      -output "$out/dynamics-traj" dynamics-traj.mlb
"$out/dynamics-traj" > ../data/dynamics-traj.scm
echo "wrote tests/data/dynamics-traj.scm"
mlton -default-ann "allowFFI true" -mlb-path-var "RK_LIB $salt_lib/rk" \
      -mlb-path-var "DYNAMICS_LIB $salt_lib/dynamics" -mlb-path-var "PRIOQ_LIB $salt_lib/prioq" \
      -mlb-path-var "STATE_LIB $salt_lib/state" -mlb-path-var "MODEL_LIB $salt_lib/model" \
      -mlb-path-var "PRINTF_LIB $salt_lib/printf" -mlb-path-var "FINDROOT_LIB $salt_lib/findroot" \
      -mlb-path-var "MLTON_CHECK ${MLTON_CHECK:-$HOME/src/scheme/salt/mlton-check}" \
      -output "$out/dynamics-traj-options" dynamics-traj-options.mlb
"$out/dynamics-traj-options" > ../data/dynamics-traj-options.scm
echo "wrote tests/data/dynamics-traj-options.scm"
echo "wrote tests/data/rcl-salt.scm, tests/data/rcl-rklib.scm and tests/data/rk-sml-steps-vdp.scm"
