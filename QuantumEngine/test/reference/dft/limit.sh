#!/bin/bash
# Converged-grid limits for water/6-31G with the NWChem build of weight-cutoff.sh (grid_beckew.F's
# absolute weight cutoff set to zero). Per functional: a radial scan at Lebedev 2702, an angular
# scan at 300 radial points, and 600 radial / Lebedev 5810 as the run large in both directions.
# NWCHEM names the patched nwchem binary. Inputs and outputs are written to work/.
set -euo pipefail
: "${NWCHEM:?set NWCHEM to the patched nwchem binary}"
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$here/work" && cd "$here/work"
export OMP_NUM_THREADS=1
# The same lines as run.sh.
declare -A XC=(
  [lda]="slater vwn_5"
  [pbe]="xpbe96 cpbe96"
  [blyp]="becke88 lyp"
  [b3lyp]="HFexch 0.20 slater 0.80 becke88 nonlocal 0.72 lyp 0.81 vwn_1_rpa 0.19"
  [pbe0]="HFexch 0.25 xpbe96 0.75 cpbe96 1.0"
)
# (radial points):(Lebedev index); index 18 = 1454, 22 = 2702, 29 = 5810 points.
GRIDS="150:22 300:22 600:22 300:18 300:29 600:29"
methods=${*:-lda pbe blyp b3lyp pbe0}
for m in $methods; do
  for g in $GRIDS; do
    n="patched_water_${m}_r${g%:*}_l${g#*:}"
    "$here/gen.sh" "$n" "${XC[$m]}" "${g%:*}" "${g#*:}"
    mpirun -np 4 "$NWCHEM" "$n.nw" > "$n.out" 2>&1 < /dev/null || true
    grep -H "Total DFT energy" "$n.out" || echo "$n FAILED"
  done
done
