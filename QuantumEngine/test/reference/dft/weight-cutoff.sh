#!/bin/bash
# Tests whether NWChem's grid limit is set by the absolute weight cutoff in grid_beckew.F, which
# drops every point whose Becke-partitioned weight is at most toll_scr = 1e-14. Copies the built
# tree NWCHEM_TOP to DIAG_TOP, sets toll_scr to 0 there (only exact zeros are dropped), rebuilds
# with build.sh, then runs the same LDA radial and angular scans with both binaries into work/.
set -euo pipefail
: "${NWCHEM_TOP:?set NWCHEM_TOP to the built NWChem tree}"
: "${DIAG_TOP:?set DIAG_TOP to the directory for the patched copy}"
here=$(cd "$(dirname "$0")" && pwd)
[ -d "$DIAG_TOP" ] || cp -a "$NWCHEM_TOP" "$DIAG_TOP"
f=$DIAG_TOP/src/nwdft/grid/grid_beckew.F
if grep -q 'toll_scr=1d-14' "$f"; then sed -i 's/toll_scr=1d-14/toll_scr=0d0/' "$f"; fi
grep -n 'parameter(TOLL=0.95d0,toll_scr=0d0)' "$f"
NWCHEM_TOP=$DIAG_TOP "$here/build.sh"
mkdir -p "$here/work" && cd "$here/work"
export OMP_NUM_THREADS=1
for tag in stock patched; do
  if [ "$tag" = stock ]; then nw=$NWCHEM_TOP/bin/LINUX64/nwchem; else nw=$DIAG_TOP/bin/LINUX64/nwchem; fi
  for g in 75:14 150:14 300:14 600:14 150:11 150:18 150:22 150:29; do
    n="wcut_${tag}_lda_r${g%:*}_l${g#*:}"
    "$here/gen.sh" "$n" "slater vwn_5" "${g%:*}" "${g#*:}"
    mpirun -np 4 "$nw" "$n.nw" > "$n.out" 2>&1 < /dev/null || true
    grep -H "Total DFT energy" "$n.out" || echo "$n FAILED"
  done
done
