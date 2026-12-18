#!/bin/bash
# Trims every NWChem output in work/ to outputs/<case>.out: the echoed input deck, the XC, grid,
# convergence and screening summaries, the SCF iterations and the energy components. The job
# header (host, paths, dates) is left out. Fails if an output has no total energy or reports an
# unconverged SCF.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$here/outputs"
status=0
for f in "$here"/work/*.out; do
  n=$(basename "$f")
  if ! grep -q "Total DFT energy" "$f" || grep -qi "failed to converge" "$f"; then
    echo "$n: no converged energy"; status=1; continue
  fi
  awk '
    /echo of input deck/ { deck = 1 }
    deck { print; if (/^=+$/ && !/echo of input deck/) { deck = 0; print "" } ; next }
    /XC Information/ { summ = 1 }
    /Superposition of Atomic Density Guess/ { summ = 0 }
    summ { print; next }
    /convergence +iter +energy/ { scf = 1 }
    scf { print; if (/Nuclear repulsion energy/) scf = 0 }
  ' "$f" > "$here/outputs/$n"
done
exit $status
