#!/bin/bash
# NWChem's own keyword forms at one grid, to check the explicit lines of run.sh against them,
# and PBE with PW91 LDA correlation added explicitly. NWCHEM names the nwchem binary.
set -euo pipefail
: "${NWCHEM:?set NWCHEM to the nwchem binary}"
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$here/work" && cd "$here/work"
export OMP_NUM_THREADS=1
run() { mpirun -np 4 "$NWCHEM" "$1.nw" > "$1.out" 2>&1 < /dev/null || true; grep -H "Total DFT energy" "$1.out" || echo "$1 FAILED"; }
while read -r n xc; do
  "$here/gen.sh" "$n" "$xc" 150 14; run "$n"
done <<'CASES'
water_b3lyp_kw_r150_l14 b3lyp
water_pbe0_kw_r150_l14 pbe0
water_pbe_kw_r150_l14 pbe96
water_pbe_pw91lda_r150_l14 xpbe96 cpbe96 pw91lda
water_pbe_explicit_r150_l14 xpbe96 cpbe96
water_b3lyp_explicit_r150_l14 HFexch 0.20 slater 0.80 becke88 nonlocal 0.72 lyp 0.81 vwn_1_rpa 0.19
water_pbe0_explicit_r150_l14 HFexch 0.25 xpbe96 0.75 cpbe96 1.0
CASES
