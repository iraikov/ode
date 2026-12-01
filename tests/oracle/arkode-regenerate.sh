#!/bin/sh
# Rebuild the ARKODE fixed-step reference data in tests/data.
# Needs the ode egg installed (for the tableau) and SUNDIALS >= 7 with
# its OpenMPI build (the SUNDIALS headers include mpi.h).
set -e
here=$(cd "$(dirname "$0")" && pwd)
out=${OUT:-${TMPDIR:-/tmp}}
csi=${CSI:-csi}
cd "$here"
: > ../data/arkode-vdp-fixed.scm
for name in dopri5 oz5 verner65; do
  "$csi" -s arkode-table.scm $name > "$out/table.h"
  mpicc.openmpi -O2 -I"$out" arkode-ref.c -o "$out/arkode-ref" \
    -lsundials_arkode -lsundials_nvecserial -lsundials_core -lm
  "$out/arkode-ref" $name >> ../data/arkode-vdp-fixed.scm
done
echo "wrote tests/data/arkode-vdp-fixed.scm"
