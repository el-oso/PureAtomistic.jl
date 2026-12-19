#!/bin/bash
# Converged-grid limits for the molecule MOL (gen.sh; default water) with the NWChem build of
# weight-cutoff.sh (grid_beckew.F's absolute weight cutoff set to zero). Per functional: a radial
# scan at Lebedev 2702, an angular scan at 300 radial points, and 600 radial / Lebedev 5810 as the
# run large in both directions. NWCHEM names the patched nwchem binary; NP the MPI process count
# (default 4). Inputs and outputs are written to work/, named patched_<MOL>_<method>_...
set -euo pipefail
: "${NWCHEM:?set NWCHEM to the patched nwchem binary}"
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$here/work" && cd "$here/work"
export OMP_NUM_THREADS=1
source "$here/methods.sh"
mol=${MOL:-water}
# (radial points):(Lebedev index); index 18 = 1454, 22 = 2702, 29 = 5810 points.
GRIDS=${GRIDS:-"150:22 300:22 600:22 300:18 300:29 600:29"}
methods=${*:-lda pbe blyp b3lyp pbe0}
for m in $methods; do
  method_env "$m"
  for g in $GRIDS; do
    n="patched_${mol}_${m}_r${g%:*}_l${g#*:}"
    "$here/gen.sh" "$n" "${XC[$m]}" "${g%:*}" "${g#*:}"
    ${MPIRUN:-mpirun} -np "${NP:-4}" "$NWCHEM" "$n.nw" > "$n.out" 2>&1 < /dev/null || true
    grep -H "Total DFT energy" "$n.out" || echo "$n FAILED"
  done
done
