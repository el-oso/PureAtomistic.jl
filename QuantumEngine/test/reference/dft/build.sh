#!/bin/bash
# Builds NWChem 7.3.1 from its release source with only the DFT, MP2 and RI-MP2 modules, without
# fast-math, the Python module, Libxc or ScaLAPACK, against system MPI and OpenBLAS (32-bit
# integers). NWCHEM_TOP names the unpacked source tree. Every python* on PATH during the build
# is a stub that appends its command line to $NWCHEM_TOP/python-calls.log and fails, so any
# Python call stops the build and leaves a record.
set -euo pipefail
: "${NWCHEM_TOP:?set NWCHEM_TOP to the unpacked NWChem source tree}"
export NWCHEM_TOP
trap_dir=$NWCHEM_TOP/nopython
log=$NWCHEM_TOP/python-calls.log
mkdir -p "$trap_dir"
for p in python python2 python3 python3.13 python-config python3-config; do
  printf '#!/bin/sh\necho "PYTHON CALLED: $0 $*" >> "%s"\nexit 1\n' "$log" > "$trap_dir/$p"
  chmod +x "$trap_dir/$p"
done
rm -f "$log"
export PATH=$trap_dir:$PATH
export NWCHEM_TARGET=LINUX64
export NWCHEM_MODULES="nwdft mp2_grad rimp2"
export USE_MPI=y
export ARMCI_NETWORK=MPI-PR
export BLASOPT="-lopenblas" LAPACK_LIB="-lopenblas" BLAS_SIZE=4 USE_64TO32=y
export USE_SERIALEIGENSOLVERS=y
unset USE_LIBXC BUILD_LIBXC USE_SCALAPACK BUILD_SCALAPACK PYTHONHOME PYTHONVERSION USE_PYTHONCONFIG
export MAKEFLAGS=-j4
cd "$NWCHEM_TOP/src"
# The release makefiles add -ffast-math to the default Fortran and C flags; remove it (and -Ofast and
# -funsafe-math-optimizations) from every makefile, and stop if any is left.
fm='-ffast-math|-Ofast|-funsafe-math-optimizations'
{ grep -rlE --include=makefile.h --include=GNUmakefile --include='*.mk' -e "$fm" . || true; } | xargs -r sed -i -E 's/ ?-(ffast-math|Ofast|funsafe-math-optimizations)//g'
if grep -rnE --include=makefile.h --include=GNUmakefile --include='*.mk' -e "$fm" .; then exit 1; fi
make nwchem_config
make 64_to_32
make
# Every object records its compiler flags (-g): none may carry a fast-math flag.
if strings -a "$NWCHEM_TOP"/lib/LINUX64/*.a "$NWCHEM_TOP"/src/tools/install/lib/*.a | grep -E -e "GNU (Fortran|C).*($fm)"; then exit 1; fi
ls -l "$NWCHEM_TOP/bin/LINUX64/nwchem"
