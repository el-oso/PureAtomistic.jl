#!/bin/bash
# gen.sh <name> "<xc line>" <radial points> <Lebedev index> [matched]
# Writes <name>.nw: water at the geometry of examples/h2o_631g_sp.inp in bohr (CODATA 2018),
# QuantumEngine's 6-31G (Cartesian), restricted DFT, Becke partition, Mura-Knowles radial grid,
# no pruning. "matched" sets the radial scale to 3.3 R_BS (dft:tol_reset false).
name=$1 xc=$2 nrad=$3 nang=$4 mode=${5:-}
{
cat <<IN
echo
title "$name"
start $name
memory total 2000 mb
geometry units bohr noautoz noautosym nocenter
  O  0.0  0.0                  0.22166487441860283
  H  0.0  1.4309006215666331  -0.88665949767441132
  H  0.0 -1.4309006215666331  -0.88665949767441132
end
basis "ao basis" cartesian
  H S
    0.1873113696E+02  0.3349460434E-01
    0.2825394365E+01  0.2347269535E+00
    0.6401216923E+00  0.8137573261E+00
  H S
    0.1612777588E+00  1.0000000
  O S
    0.5484671660E+04  0.1831074430E-02
    0.8252349460E+03  0.1395017220E-01
    0.1880469580E+03  0.6844507810E-01
    0.5296450000E+02  0.2327143360E+00
    0.1689757040E+02  0.4701928980E+00
    0.5799635340E+01  0.3585208530E+00
  O SP
    0.1553961625E+02 -0.1107775495E+00  0.7087426823E-01
    0.3599933586E+01 -0.1480262627E+00  0.3397528391E+00
    0.1013761750E+01  0.1130767015E+01  0.7271585773E+00
  O SP
    0.2700058226E+00  0.1000000000E+01  0.1000000000E+01
end
dft
  direct
  xc $xc
  grid lebedev $nrad $nang becke mura nodisk
  convergence energy 1e-11 density 1e-9 nolevelshifting
  # accAOfunc above 25 aborts in grid_nbfm ("silly accgauss"), so 25 is the tightest AO screen.
  tolerances tight tol_rho 1e-20 accCoul 30 accAOfunc 25 accXCfunc 40 accQrad 60
  iterations 200
  print "quadrature" "xc information" low
end
set dft:no_prune logical true
IN
[ "$mode" = matched ] && echo "set dft:tol_reset logical false"
echo "task dft energy"
} > $name.nw
