#!/bin/bash
# Water/6-31G restricted DFT reference runs with NWChem: a growing-grid sequence per functional
# and one run on the grid closest to QuantumEngine's level 1. NWCHEM names the nwchem binary.
# Inputs and outputs are written to work/ beside this script.
set -euo pipefail
: "${NWCHEM:?set NWCHEM to the nwchem binary}"
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$here/work" && cd "$here/work"
export OMP_NUM_THREADS=1
# Each line equals the PureXC definition term by term (README.md).
declare -A XC=(
  [lda]="slater vwn_5"
  [pbe]="xpbe96 cpbe96"
  [blyp]="becke88 lyp"
  [b3lyp]="HFexch 0.20 slater 0.80 becke88 nonlocal 0.72 lyp 0.81 vwn_1_rpa 0.19"
  [pbe0]="HFexch 0.25 xpbe96 0.75 cpbe96 1.0"
)
# (radial points):(Lebedev index); index 11 = 302, 13 = 434, 14 = 590, 16 = 974, 18 = 1454,
# 20 = 2030, 22 = 2702, 24 = 3470, 29 = 5810 points.
GRIDS="75:11 100:13 150:14 200:16 300:18 400:20 500:22 600:24 800:29"
run() { mpirun -np 4 "$NWCHEM" "$1.nw" > "$1.out" 2>&1 < /dev/null || true; grep -H "Total DFT energy" "$1.out" || echo "$1 FAILED"; }
methods=${*:-lda pbe blyp b3lyp pbe0}
for m in $methods; do
  "$here/gen.sh" "water_${m}_matched" "${XC[$m]}" 75 11 matched; run "water_${m}_matched"
  for g in $GRIDS; do
    n="water_${m}_r${g%:*}_l${g#*:}"
    "$here/gen.sh" "$n" "${XC[$m]}" "${g%:*}" "${g#*:}"; run "$n"
  done
done
