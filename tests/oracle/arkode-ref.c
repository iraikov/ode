/* Fixed-step reference trajectories from ARKODE's ERKStep using a
   Butcher table taken from the ode egg's catalog (table.h, written by
   arkode-table.scm).  Problem: Van der Pol, mu = 1, y(0) = (2, 0),
   step h = 0.01, output every 0.5 up to t = 10.  Every real is printed
   as its IEEE-754 bit pattern (#x...) so it is read back exactly. */
#include <stdio.h>
#include <string.h>
#include <stdint.h>
#include <arkode/arkode_erkstep.h>
#include <nvector/nvector_serial.h>
#include "table.h"

static double bits(uint64_t u) { double x; memcpy(&x, &u, sizeof x); return x; }
static void put(double x) { uint64_t u; memcpy(&u, &x, sizeof u); printf(" #x%016llX", (unsigned long long)u); }

static int vdp(sunrealtype t, N_Vector y, N_Vector yd, void *ud) {
  double y0 = NV_Ith_S(y, 0), y1 = NV_Ith_S(y, 1);
  NV_Ith_S(yd, 0) = y1;
  NV_Ith_S(yd, 1) = 1.0 * (1.0 - y0 * y0) * y1 - y0;
  return 0;
}

int main(int argc, char **argv) {
  const char *name = argc > 1 ? argv[1] : "table";
  double c[TABLE_S], A[TABLE_S * TABLE_S], b[TABLE_S], d[TABLE_S];
  for (int i = 0; i < TABLE_S; i++) { c[i] = bits(table_c[i]); b[i] = bits(table_b[i]); d[i] = bits(table_d[i]); }
  for (int i = 0; i < TABLE_S * TABLE_S; i++) A[i] = bits(table_A[i]);

  SUNContext ctx;
  if (SUNContext_Create(SUN_COMM_NULL, &ctx)) return 1;
  N_Vector y = N_VNew_Serial(2, ctx);
  NV_Ith_S(y, 0) = 2.0; NV_Ith_S(y, 1) = 0.0;
  void *mem = ERKStepCreate(vdp, 0.0, y, ctx);
  ARKodeButcherTable B = ARKodeButcherTable_Create(TABLE_S, TABLE_Q, TABLE_P, c, A, b, d);
  if (!B || ERKStepSetTable(mem, B)) { fprintf(stderr, "table rejected\n"); return 2; }
  ARKodeSetFixedStep(mem, 0.01);
  ARKodeSetMaxNumSteps(mem, 100000);

  printf("((name %s) (solver \"ARKODE %s ERKStep fixed step\")\n (h", name, SUNDIALS_VERSION);
  put(0.01); printf(")\n (outputs\n");
  for (int k = 1; k <= 20; k++) {
    sunrealtype tout = 0.5 * k, tret;
    ARKodeSetStopTime(mem, tout);
    if (ARKodeEvolve(mem, tout, y, &tret, ARK_NORMAL) < 0) { fprintf(stderr, "evolve failed\n"); return 3; }
    printf("  ("); put(tret); put(NV_Ith_S(y, 0)); put(NV_Ith_S(y, 1)); printf(")\n");
  }
  long nst; ARKodeGetNumSteps(mem, &nst);
  printf(" ) (steps %ld))\n", nst);
  ARKodeButcherTable_Free(B); ARKodeFree(&mem); N_VDestroy(y); SUNContext_Free(&ctx);
  return 0;
}
