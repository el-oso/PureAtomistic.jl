#!/bin/bash
# The largest grid of the converged-limit sequence (600 radial points, Lebedev index 29 = 5810
# points) at tol_rho 1e-300, for the molecule MOL (default water) and the methods given. NWCHEM
# names the patched nwchem binary; NP the MPI process count (default 4). Inputs and outputs are
# written to work/, named patched_<MOL>_<method>_r600_l29_tol1e-300.
set -euo pipefail
: "${NWCHEM:?set NWCHEM to the patched nwchem binary}"
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$here/work" && cd "$here/work"
export OMP_NUM_THREADS=1 TOL_RHO=1e-300
source "$here/methods.sh"
mol=${MOL:-water}
for m in "$@"; do
  method_env "$m"
  n="patched_${mol}_${m}_r600_l29_tol1e-300"
  "$here/gen.sh" "$n" "${XC[$m]}" 600 29
  ${MPIRUN:-mpirun} -np "${NP:-4}" "$NWCHEM" "$n.nw" > "$n.out" 2>&1 < /dev/null || true
  grep -H "Total DFT energy" "$n.out" || echo "$n FAILED"
done
