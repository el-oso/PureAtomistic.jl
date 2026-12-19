#!/bin/bash
# PBE for water, O2 and benzene on NWChem's default grid (medium, pruned), to record its grid
# summary. NWCHEM names the nwchem binary; NP the MPI process count (default 4). Inputs and outputs
# are written to work/, named default_<MOL>_pbe.
set -euo pipefail
: "${NWCHEM:?set NWCHEM to the nwchem binary}"
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$here/work" && cd "$here/work"
export OMP_NUM_THREADS=1
for mol in water o2 benzene; do
  n="default_${mol}_pbe"
  MOL=$mol "$here/gen.sh" "$n" "xpbe96 cpbe96" 0 0 default
  ${MPIRUN:-mpirun} -np "${NP:-4}" "$NWCHEM" "$n.nw" > "$n.out" 2>&1 < /dev/null || true
  grep -H "Total DFT energy" "$n.out" || echo "$n FAILED"
done
