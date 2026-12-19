#!/bin/bash
# gen.sh <name> "<xc line>" <radial points> <Lebedev index> [matched|default]
# Writes <name>.nw: the molecule MOL (default water), QuantumEngine's 6-31G (Cartesian), Kohn-Sham
# DFT, Becke partition, Mura-Knowles radial grid, no pruning, in bohr (CODATA 2018).
#   MOL=water    examples/h2o_631g_sp.inp, restricted
#   MOL=o2       examples/o2_triplet.inp, unrestricted triplet
#   MOL=benzene  examples/benzene.xyz, restricted
#   MOL=atom_h, atom_c, atom_o  the single atom at the origin, unrestricted (doublet, triplet, triplet)
# "matched" sets the radial scale to 3.3 R_BS (dft:tol_reset false). "matched_pruned" is "matched"
# with NWChem's angular pruning kept. "default" writes no grid line and keeps NWChem's pruning:
# its default (medium) grid. DFT_EXTRA adds lines to the dft
# block, TAIL adds lines before the task line (the mp2 block of a double hybrid).
name=$1 xc=$2 nrad=$3 nang=$4 mode=${5:-}
mol=${MOL:-water}
{
cat <<IN
echo
title "$name"
start $name
memory total 2000 mb
geometry units bohr noautoz noautosym nocenter
IN
case $mol in
water) cat <<IN
  O  0.0  0.0                  0.22166487441860283
  H  0.0  1.4309006215666331  -0.88665949767441132
  H  0.0 -1.4309006215666331  -0.88665949767441132
IN
;;
o2) cat <<IN
  O  0.0                 0.0  0.0
  O  2.2827891585479305  0.0  0.0
IN
;;
benzene) cat <<IN
  C   2.6456165744760782   0.0                  0.0
  C   1.3228082872380391   2.2911719836367705   0.0
  C  -1.3228082872380391   2.2911719836367705   0.0
  C  -2.6456165744760782   0.0                  0.0
  C  -1.3228082872380391  -2.2911719836367705   0.0
  C   1.3228082872380391  -2.2911719836367705   0.0
  H   4.7054180503181682   0.0                  0.0
  H   2.3527090251590841   4.0749789589772663   0.0
  H  -2.3527090251590841   4.0749789589772663   0.0
  H  -4.7054180503181682   0.0                  0.0
  H  -2.3527090251590841  -4.0749789589772663   0.0
  H   2.3527090251590841  -4.0749789589772663   0.0
IN
;;
atom_h) echo "  H 0.0 0.0 0.0" ;;
atom_c) echo "  C 0.0 0.0 0.0" ;;
atom_o) echo "  O 0.0 0.0 0.0" ;;
*) echo "gen.sh: unknown MOL $mol" >&2; exit 1 ;;
esac
cat <<IN
end
basis "ao basis" cartesian
  H S
    0.1873113696E+02  0.3349460434E-01
    0.2825394365E+01  0.2347269535E+00
    0.6401216923E+00  0.8137573261E+00
  H S
    0.1612777588E+00  1.0000000
IN
{ [ "$mol" = benzene ] || [ "$mol" = atom_c ]; } && cat <<IN
  C S
    0.3047524880E+04  0.1834737132E-02
    0.4573695180E+03  0.1403732281E-01
    0.1039486850E+03  0.6884262226E-01
    0.2921015530E+02  0.2321844432E+00
    0.9286662960E+01  0.4679413484E+00
    0.3163926960E+01  0.3623119853E+00
  C SP
    0.7868272350E+01 -0.1193324198E+00  0.6899906659E-01
    0.1881288540E+01 -0.1608541517E+00  0.3164239610E+00
    0.5442492580E+00  0.1143456438E+01  0.7443082909E+00
  C SP
    0.1687144782E+00  0.1000000000E+01  0.1000000000E+01
IN
cat <<IN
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
IN
[ "$mol" = o2 ] && printf '  odft\n  mult 3\n'
case $mol in atom_h) printf '  odft\n  mult 2\n' ;; atom_c|atom_o) printf '  odft\n  mult 3\n' ;; esac
echo "  xc $xc"
[ "$mode" = default ] || echo "  grid lebedev $nrad $nang becke mura nodisk"
cat <<IN
  convergence energy 1e-11 density 1e-9 nolevelshifting
  # accAOfunc above 25 aborts in grid_nbfm ("silly accgauss"), so 25 is the tightest AO screen.
  tolerances tight tol_rho ${TOL_RHO:-1e-20} accCoul 30 accAOfunc 25 accXCfunc 40 accQrad 60
  iterations 200
IN
[ -n "${DFT_EXTRA:-}" ] && printf '%s\n' "$DFT_EXTRA"
echo "end"
case $mode in default | matched_pruned) ;; *) echo "set dft:no_prune logical true" ;; esac
case $mode in matched | matched_pruned) echo "set dft:tol_reset logical false" ;; esac
[ -n "${TAIL:-}" ] && printf '%s\n' "$TAIL"
echo "task dft energy"
} > $name.nw
