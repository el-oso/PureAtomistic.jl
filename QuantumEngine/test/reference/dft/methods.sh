# Sourced by run.sh and limit.sh: the NWChem xc line of each method, equal to the PureXC
# definition term by term (README.md), and the extra dft-block and mp2-block lines of the double
# hybrids. `method_env <method>` sets DFT_EXTRA and TAIL for gen.sh.
declare -A XC=(
  [lda]="slater vwn_5"
  [pbe]="xpbe96 cpbe96"
  [blyp]="becke88 lyp"
  [b3lyp]="HFexch 0.20 slater 0.80 becke88 nonlocal 0.72 lyp 0.81 vwn_1_rpa 0.19"
  [pbe0]="HFexch 0.25 xpbe96 0.75 cpbe96 1.0"
  [tpss]="xtpss03 ctpss03"
  [b2plyp]="HFexch 0.53 becke88 0.47 lyp 0.73 mp2 0.27"
  [dsd_pbep86]="HFexch 0.70 xpbe96 0.30 perdew81 0.43 perdew86 0.43 mp2 1.0"
)
method_env() {
  case $1 in
    b2plyp) DFT_EXTRA="  dftmp2 semidirect"; TAIL=$'mp2\n  tight\n  freeze atomic\nend' ;;
    dsd_pbep86) DFT_EXTRA="  dftmp2 semidirect"; TAIL=$'mp2\n  tight\n  scs\n  fss 0.25\n  fos 0.53\n  freeze atomic\nend' ;;
    *) DFT_EXTRA=""; TAIL="" ;;
  esac
  export DFT_EXTRA TAIL
}
