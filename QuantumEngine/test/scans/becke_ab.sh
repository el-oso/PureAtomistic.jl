#!/usr/bin/env bash
# A/B of the Becke weight-derivative contraction between two commits, in fresh processes:
# arm A (`ref_a`) against arm B (`ref_b`), each run twice per round so that A/A and B/B pairs give
# the noise band, the order alternating between rounds (A B A B, then B A B A). Each run is
# `test/scans/becke_ab.jl` of its own arm at 1 thread with --check-bounds=auto; before any timing,
# each arm's `becke_ab_check.jl` must pass. The arms are detached worktrees of `clone` under
# `outdir`, removed at the end; `outdir` keeps the per-run medians (`runs.txt`), the raw per-call
# samples (`samples.txt`) and the run metadata (`meta.txt`).
#
#     QuantumEngine/test/scans/becke_ab.sh <clone> <ref_a> <ref_b> <outdir> [rounds = 5]
#
# The Julia binary is `$JULIA` (default `julia`). Speed-ups are time(B) / time(A): above 1, A is faster.
set -euo pipefail
[ $# -ge 4 ] || { echo "usage: $0 <clone> <ref_a> <ref_b> <outdir> [rounds]" >&2; exit 2; }
clone=$1
ref_a=$2
ref_b=$3
mkdir -p "$4"
out=$(cd "$4" && pwd)
rounds=${5:-5}
jl=${JULIA:-julia}

: > "$out/runs.txt"
: > "$out/samples.txt"
{
    echo "date $(date -u +%Y-%m-%dT%H:%M:%SZ)"
    echo "julia $("$jl" --version)"
    echo "kernel $(uname -sr)"
} > "$out/meta.txt"

for arm in A B; do
    ref=$([ "$arm" = A ] && echo "$ref_a" || echo "$ref_b")
    wt="$out/wt_$arm"
    git -C "$clone" worktree add --detach "$wt" "$ref" > /dev/null
    echo "arm $arm $ref $(git -C "$wt" rev-parse HEAD)" >> "$out/meta.txt"
    "$jl" --project="$wt/QuantumEngine/bench" -e 'using Pkg; Pkg.instantiate()'
    "$jl" -t 1 --check-bounds=auto --project="$wt/QuantumEngine/bench" "$wt/QuantumEngine/test/scans/becke_ab_check.jl"
done

run_arm() {
    local arm=$1 label=$2
    local wt="$out/wt_$arm"
    "$jl" -t 1 --check-bounds=auto --project="$wt/QuantumEngine/bench" \
        "$wt/QuantumEngine/test/scans/becke_ab.jl" "$out/samples.txt" "$label" |
        awk -v l="$label" '$1 == "mol" { print l, $2, $4, $6 }' >> "$out/runs.txt"
}

for r in $(seq 1 "$rounds"); do
    if [ $((r % 2)) -eq 1 ]; then order="A B A B"; else order="B A B A"; fi
    declare -A rep=([A]=0 [B]=0)
    for arm in $order; do
        rep[$arm]=$((rep[$arm] + 1))
        run_arm "$arm" "r${r}_${arm}${rep[$arm]}"
    done
done

for arm in A B; do git -C "$clone" worktree remove --force "$out/wt_$arm"; done

# runs.txt: <round>_<arm><rep> <mol> <weights_ns> <contract_ns>
awk '
    function sortv(a, n,    i, j, t) { for (i = 2; i <= n; i++) { t = a[i]; for (j = i - 1; j >= 1 && a[j] > t; j--) a[j + 1] = a[j]; a[j + 1] = t } }
    function med(a, n) { sortv(a, n); return n % 2 ? a[(n + 1) / 2] : (a[n / 2] + a[n / 2 + 1]) / 2 }
    {
        split($1, p, "_"); r = p[1]; arm = substr(p[2], 1, 1); k = substr(p[2], 2)
        c[r, arm, k, $2] = $4; ratio[arm, $2, ++nr[arm, $2]] = $4 / $3
        rounds[r] = 1; mols[$2] = 1
    }
    END {
        for (m in mols) {
            ns = 0; nb = 0; lo = 1e9; hi = 0
            for (r in rounds) {
                for (k = 1; k <= 2; k++) s[++ns] = c[r, "B", k, m] / c[r, "A", k, m]
                aa = c[r, "A", 1, m] / c[r, "A", 2, m]; bb = c[r, "B", 1, m] / c[r, "B", 2, m]
                band[++nb] = aa; band[++nb] = bb
            }
            for (i = 1; i <= nb; i++) { if (band[i] < lo) lo = band[i]; if (band[i] > hi) hi = band[i] }
            slo = 1e9; shi = 0
            for (i = 1; i <= ns; i++) { if (s[i] < slo) slo = s[i]; if (s[i] > shi) shi = s[i] }
            printf "%s: contraction speed-up A over B (time B / time A) median %.3f, range %.3f to %.3f over %d pairs; A/A and B/B band %.3f to %.3f\n", m, med(s, ns), slo, shi, ns, lo, hi
            for (a = 1; a <= 2; a++) {
                arm = a == 1 ? "A" : "B"; n = nr[arm, m]; lo2 = 1e9; hi2 = 0
                for (i = 1; i <= n; i++) { v[i] = ratio[arm, m, i]; if (v[i] < lo2) lo2 = v[i]; if (v[i] > hi2) hi2 = v[i] }
                printf "%s: arm %s contraction / becke_weights! median %.2f, range %.2f to %.2f over %d runs\n", m, arm, med(v, n), lo2, hi2, n
            }
            delete s; delete band
        }
    }
' "$out/runs.txt" | sort | tee "$out/summary.txt"
