#!/bin/bash
# PBE for the single atoms H, C and O on NWChem's default grid (medium, pruned), to record the
# angular rule of every radial shell. NWCHEM names the nwchem binary; NP the MPI process count
# (default 4). Inputs and outputs are written to work/, named default_atom_<element>_pbe. The
# `print debug griddebug quadrature` directive makes NWChem print, per radial shell, "ictr, irsh, iang": the
# atom, the radial shell and the index of its Lebedev rule (xc_leb_nrd2acc: 1 = 38, 2 = 50, 3 = 74,
# 4 = 86, 5 = 110, ..., 11 = 302, 12 = 350, 13 = 434 points). The distinct (irsh, iang) pairs are
# kept in outputs/default_atom_<element>_pbe.shells, one "irsh iang" line per shell.
set -euo pipefail
: "${NWCHEM:?set NWCHEM to the nwchem binary}"
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$here/work" "$here/outputs" && cd "$here/work"
export OMP_NUM_THREADS=1
for el in h c o; do
  n="default_atom_${el}_pbe"
  TAIL="print debug griddebug quadrature" MOL=atom_$el "$here/gen.sh" "$n" "xpbe96 cpbe96" 0 0 default
  timeout 900 mpiexec.hydra -np "${NP:-4}" "$NWCHEM" "$n.nw" > "$n.out" 2>&1 < /dev/null || true
  # The grid is built before the SCF starts, so the open-shell atoms' SCF need not converge here;
  # only the echoed input deck and the XC and grid summaries are kept (the debug lines are
  # reduced to the two files below).
  awk '
    /echo of input deck/ { deck = 1 }
    deck { print; if (/^=+$/ && !/echo of input deck/) { deck = 0; print "" } ; next }
    /XC Information/ { summ = 1 }
    /Superposition of Atomic Density Guess/ { summ = 0 }
    summ { print }
  ' "$n.out" > "$here/outputs/$n.out"
  grep "ictr, irsh, iang" "$n.out" | LC_ALL=C sort -u | awk '{print $6, $7}' | LC_ALL=C sort -n \
    > "$here/outputs/$n.shells"
  # One shells line per radial shell; an empty file means NWChem did not reach the grid.
  [ -s "$here/outputs/$n.shells" ] || { echo "no grid lines in $n.out" >&2; exit 1; }
  # The radial nodes (bohr) of the shells, "irsh r", from `print ... quadrature`.
  awk '/Radial Pts. & Wghts./ {b = 1; next} b && NF == 3 && $1 ~ /^[0-9]+$/ {print $1, $2; next} {b = 0}' \
    "$n.out" | LC_ALL=C sort -u | LC_ALL=C sort -n > "$here/outputs/$n.radial"
done
