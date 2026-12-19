#!/bin/bash
# NWChem at QuantumEngine's nwchem_default settings for the molecule MOL (gen.sh; default water):
# 75 radial points, Lebedev 434 (index 13), Becke partition, radial scale 3.3 R_BS, NWChem's own
# angular pruning kept (the "matched_pruned" mode of gen.sh). NWCHEM names the nwchem binary; NP the
# MPI process count (default 4). Inputs and outputs are written to work/, named
# <MOL>_<method>_matched_pruned.
set -euo pipefail
: "${NWCHEM:?set NWCHEM to the nwchem binary}"
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$here/work" && cd "$here/work"
export OMP_NUM_THREADS=1
source "$here/methods.sh"
mol=${MOL:-water}
methods=${*:-lda pbe blyp b3lyp pbe0}
for m in $methods; do
  method_env "$m"
  n="${mol}_${m}_matched_pruned"
  "$here/gen.sh" "$n" "${XC[$m]}" 75 13 matched_pruned
  ${MPIRUN:-mpirun} -np "${NP:-4}" "$NWCHEM" "$n.nw" > "$n.out" 2>&1 < /dev/null || true
  grep -H "Total DFT energy" "$n.out" || echo "$n FAILED"
done
