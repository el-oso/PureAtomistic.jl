#!/bin/bash
# DFT reference runs with NWChem for the molecule MOL (gen.sh; default water): a growing-grid
# sequence per functional and one run on the grid closest to QuantumEngine's level 1. NWCHEM names
# the nwchem binary; NP the MPI process count (default 4). Inputs and outputs are written to work/
# beside this script, named <MOL>_<method>_...
set -euo pipefail
: "${NWCHEM:?set NWCHEM to the nwchem binary}"
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$here/work" && cd "$here/work"
export OMP_NUM_THREADS=1
source "$here/methods.sh"
mol=${MOL:-water}
# (radial points):(Lebedev index); index 11 = 302, 13 = 434, 14 = 590, 16 = 974, 18 = 1454,
# 20 = 2030, 22 = 2702, 24 = 3470, 29 = 5810 points.
GRIDS="75:11 100:13 150:14 200:16 300:18 400:20 500:22 600:24 800:29"
run() { mpirun -np "${NP:-4}" "$NWCHEM" "$1.nw" > "$1.out" 2>&1 < /dev/null || true; grep -H "Total DFT energy" "$1.out" || echo "$1 FAILED"; }
methods=${*:-lda pbe blyp b3lyp pbe0}
for m in $methods; do
  method_env "$m"
  "$here/gen.sh" "${mol}_${m}_matched" "${XC[$m]}" 75 11 matched; run "${mol}_${m}_matched"
  for g in $GRIDS; do
    n="${mol}_${m}_r${g%:*}_l${g#*:}"
    "$here/gen.sh" "$n" "${XC[$m]}" "${g%:*}" "${g#*:}"; run "$n"
  done
done
