#!/bin/bash
# Prints the energies.toml entries of finished runs in work/ for the molecule MOL (gen.sh; default
# water) and each method named on the command line (methods.sh):
#   ./toml.sh limit  <method>...   [limit.<key>] from limit.sh: the (600, 5810) energy, the spread over
#                                  (300, 2702), (600, 2702), (300, 5810), (600, 5810), and the sequence
#   ./toml.sh pruned <method>...   [matched_pruned.<key>] from pruned.sh
# <key> is the method for water and <MOL>_<method> otherwise. A double hybrid also records the MP2 terms
# of its output.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
cd "$here/work"
mol=${MOL:-water}
kind=$1
shift

# Prints "energy mp2|same opposite scs total" of one output: the Kohn-Sham energy first.
fields() {
  awk '
    BEGIN { e = mp2 = ss = os = scs = tot = "-" }
    /Total DFT energy/ { e = $5 }
    /Unscaled MP2 energy/ { mp2 = $4 }
    /Same spin pairs/ { ss = $4 }
    /Opposite spin pairs/ { os = $4 }
    /SCS-MP2 correlation energy/ { scs = $4 }
    /Total DFT\+MP2 energy/ { tot = $4 }
    /Total DFT\+SCS-MP2 energy/ { tot = $4 }
    END { print e, mp2, ss, os, scs, tot }
  ' "$1"
}

# entry_fields <method> <energy> <mp2> <ss> <os> <scs> <total> -> the key = value list after the energy
extra() {
  case $1 in
    b2plyp) printf 'mp2 = %s, total = %s' "$3" "$7" ;;
    dsd_pbep86) printf 'same_spin = %s, opposite_spin = %s, scs_mp2 = %s, total = %s' "$4" "$5" "$6" "$7" ;;
  esac
}

f12() { printf '%.12f' "$1"; }

for m in "$@"; do
  key=$m
  [ "$mol" = water ] || key="${mol}_$m"
  case $kind in
    limit)
      declare -A E=() X=()
      seq=""
      # GRIDS as for limit.sh; the limit is the energy of the last grid of the (600, 5810) default or, for the
      # reduced set "150:22 300:22", of (300, 2702), with the spread over both grids.
      grids=${GRIDS:-"150:22 300:22 600:22 300:18 300:29 600:29"}
      for g in $grids; do
        n="patched_${mol}_${m}_r${g%:*}_l${g#*:}.out"
        read -r e mp2 ss os scs tot < <(fields "$n")
        E[$g]=$e
        x=$(extra "$m" "$e" "$mp2" "$ss" "$os" "$scs" "$tot")
        X[$g]=$x
        seq+="    { grid = [${g%:*}, $(case ${g#*:} in 18) echo 1454 ;; 22) echo 2702 ;; 29) echo 5810 ;; esac)], energy = $e${x:+, $x} },"$'\n'
      done
      if [ -z "${GRIDS:-}" ]; then
        top=600:29 sg="${E[300:22]} ${E[600:22]} ${E[300:29]} ${E[600:29]}"
        gridtxt="[600, 5810]" note="(300, 2702), (600, 2702), (300, 5810), (600, 5810)"
      else
        [ "$GRIDS" = "150:22 300:22" ] || { echo "toml.sh: GRIDS must be unset or \"150:22 300:22\"" >&2; exit 1; }
        top=300:22 sg="${E[150:22]} ${E[300:22]}"
        gridtxt="[300, 2702]" note="(150, 2702) and (300, 2702)"
      fi
      spread=$(printf '%s\n' $sg | awk 'NR == 1 { lo = hi = $1 } { if ($1 < lo) lo = $1; if ($1 > hi) hi = $1 } END { printf "%.1e", hi - lo }')
      printf '[limit.%s]\nenergy = %s\nbuild = "patched"\ngrid = %s\n' "$key" "${E[$top]}" "$gridtxt"
      printf '# Largest minus smallest energy over %s.\nspread = %s\n' "$note" "$spread"
      [ -n "${X[$top]}" ] && printf '%s\n' "${X[$top]}" | tr ',' '\n' | sed 's/^ //'
      printf 'sequence = [\n%s]\n\n' "$seq"
      unset E X
      ;;
    pruned)
      n="${mol}_${m}_matched_pruned.out"
      read -r e mp2 ss os scs tot < <(fields "$n")
      printf '[matched_pruned.%s]\nenergy = %s\n' "$key" "$e"
      extra "$m" "$e" "$mp2" "$ss" "$os" "$scs" "$tot" | tr ',' '\n' | sed 's/^ //'
      [ -n "$(extra "$m" "$e" "$mp2" "$ss" "$os" "$scs" "$tot")" ] && echo
      printf 'build = "stock"\n# 75 radial points, Lebedev 434, radial scale 3.3 R_BS, Becke partition, NWChem angular pruning kept.\ngrid = [75, 434]\n\n'
      ;;
    *) echo "toml.sh: unknown kind $kind" >&2; exit 1 ;;
  esac
done
