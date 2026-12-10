#!/bin/sh
# Runs PureXC/bench/libxc_speed.jl on a remote Linux host over ssh.
#
#   PureXC/bench/remote_speed.sh start <commit> [VAR=value ...]   copy the commit's tree, start the bench
#   PureXC/bench/remote_speed.sh wait [seconds]                   wait for it (default 840 s), print its log
#   PureXC/bench/remote_speed.sh fetch <local path>               copy its JSON record back; a valid
#                                                                 record is merged into the cache
#
# The environment names the host and the files on it; none of them is stored in the repository.
# The script refuses to run when any of these is unset:
#   PUREXC_SPEED_HOST    ssh destination
#   PUREXC_SPEED_DIR     directory of the copy on the host, relative to the remote home
#   PUREXC_SPEED_MHZ     the host's expected CPU clock in MHz, as `clock` below reads it
#   PUREXC_SPEED_LOCK    lock file on the host, relative to the remote home: the bench runs under
#                        `flock` on it, so that benchmarks sharing the file never overlap
#   PUREXC_RUSTXC_LIB    path of rustxc's shared library on the host
#   PUREXC_RUSTXC_COMMIT the rustxc commit that library was built from (recorded in the JSON)
#
# `start` copies the tree of the given commit's PureXC and PureTaylor to the host with
# `git archive` over ssh, so the host builds exactly the committed tree, checks that the host's
# Julia is 1.13, instantiates the bench environment, and starts the bench detached from the ssh
# session. Once the lock is held, the host reads its CPU clock, runs the bench in a transient
# systemd scope with 12 GB of memory and no swap (the bench runs each child with one thread),
# reads the clock again, and writes both readings and the bench's exit status into the record.
# The record is valid ("valid": true) only when both readings are within CLOCK_TOLERANCE_PERCENT of
# PUREXC_SPEED_MHZ, the bench exited with status 0, and the record holds every requested round
# ("complete", and as many kept rounds as "rounds_requested"); otherwise `fetch` fails. A run
# stopped by discards leaves a record of the rounds kept so far, which is never valid. The
# record is labeled with the commit. The VAR=value arguments of `start` (PUREXC_SPEED_ROUNDS,
# PUREXC_SPEED_ONLY, ...) are passed to the bench. The bench waits before each round until the
# host's 1-minute load is at most PUREXC_SPEED_MAX_LOAD (default 4).
#
# The copy carries the committed reference-time cache (PureXC/bench/results/reference_times_<hw>.json),
# from which the bench reuses the Libxc and rustxc times of cells it holds; `fetch` merges the newly
# timed cells of a valid record into the local cache with update_reference_cache.jl. Pass
# PUREXC_SPEED_RETIME=1 to `start` to time every cell instead.
#
# The clock is the cycles per microsecond of a one-second busy loop on CPU 0, counted by
# `perf stat` (user-mode cycles over the loop's task clock).
set -eu
CLOCK_TOLERANCE_PERCENT=1
for v in PUREXC_SPEED_HOST PUREXC_SPEED_DIR PUREXC_SPEED_MHZ PUREXC_SPEED_LOCK PUREXC_RUSTXC_LIB PUREXC_RUSTXC_COMMIT; do
    eval "val=\${$v:-}"
    if [ -z "$val" ]; then
        echo "remote_speed.sh: $v is not set (see the variables at the top of this script)" >&2
        exit 2
    fi
done
case $PUREXC_SPEED_MHZ in
'' | *[!0-9]*)
    echo "remote_speed.sh: PUREXC_SPEED_MHZ must be a whole number of MHz, got $PUREXC_SPEED_MHZ" >&2
    exit 2
    ;;
esac
dir=$PUREXC_SPEED_DIR
cmd=${1:?usage: remote_speed.sh start|wait|fetch}
shift

remote() {
    ssh "$PUREXC_SPEED_HOST" bash -s
}

case $cmd in
start)
    commit=${1:?usage: remote_speed.sh start <commit> [VAR=value ...]}
    shift
    root=$(git -C "$(dirname "$0")" rev-parse --show-toplevel)
    sha=$(git -C "$root" rev-parse --verify "$commit^{commit}")
    label=$(git -C "$root" rev-parse --short=12 "$sha")
    env_args="PUREXC_SPEED_COMMIT=$label PUREXC_SPEED_OUT=\$HOME/$dir/speed.json"
    env_args="$env_args PUREXC_RUSTXC_LIB=$PUREXC_RUSTXC_LIB PUREXC_RUSTXC_COMMIT=$PUREXC_RUSTXC_COMMIT"
    for a in "$@"; do
        env_args="$env_args $a"
    done
    remote <<EOF
set -eu
mkdir -p "\$HOME/$dir"
cd "\$HOME/$dir"
if [ -f run.pid ] && kill -0 "\$(cat run.pid)" 2>/dev/null; then
    echo "a bench is already running (pid \$(cat run.pid))" >&2
    exit 1
fi
case "\$(julia --version)" in
"julia version 1.13."*) ;;
*) echo "the host's Julia is \$(julia --version), not 1.13" >&2; exit 1 ;;
esac
command -v perf >/dev/null || { echo "perf is needed to read the clock" >&2; exit 1; }
# An earlier record and its log are kept under a name with the time they were set aside.
if [ -f speed.json ]; then
    stamp=\$(date -u +%Y%m%dT%H%M%SZ)
    mv -n speed.json "speed_\$stamp.json"
    [ -f run.log ] && mv -n run.log "run_\$stamp.log"
fi
rm -rf PureXC PureTaylor run.log run.status run.sh
EOF
    git -C "$root" archive --format=tar "$sha" PureXC PureTaylor |
        ssh "$PUREXC_SPEED_HOST" bash -c "'cd \"\$HOME/$dir\" && tar -xf -'"
    remote <<EOF
set -eu
cd "\$HOME/$dir"
cat >run.sh <<'RUN'
set -u
cd "\$HOME/$dir"
clock() {
    perf stat -x, -e cycles:u,task-clock:u -- taskset -c 0 timeout 1 sh -c 'while :; do :; done' 2>&1 |
        awk -F, '\$3 ~ /^cycles/ { c = \$1 } \$3 ~ /^task-clock/ { t = \$1 } END { if (c > 0 && t > 0) printf "%d\n", c / (t * 1000); else print 0 }'
}
before=\$(clock)
echo "clock before: \$before MHz (expected $PUREXC_SPEED_MHZ)"
systemd-run --user --scope -p MemoryMax=12G -p MemorySwapMax=0 env $env_args julia --project=PureXC/bench PureXC/bench/libxc_speed.jl
status=\$?
after=\$(clock)
echo "clock after: \$after MHz (expected $PUREXC_SPEED_MHZ)"
clock_ok=\$(awk -v b="\$before" -v a="\$after" -v e=$PUREXC_SPEED_MHZ -v t=$CLOCK_TOLERANCE_PERCENT 'BEGIN { d = e * t / 100; print (b - e <= d && e - b <= d && a - e <= d && e - a <= d) ? "true" : "false" }')
valid=false
if [ -f speed.json ]; then
    valid=\$(julia --project=PureXC/bench -e 'using JSON
f, b, a, e, t, c, s = ARGS
d = JSON.parsefile(f)
d["clock"] = Dict("expected_mhz" => parse(Int, e), "before_mhz" => parse(Int, b), "after_mhz" => parse(Int, a), "tolerance_percent" => parse(Float64, t))
d["bench_exit_status"] = parse(Int, s)
d["valid"] = c == "true" && s == "0" && get(d, "complete", false) === true && length(d["rounds"]) == d["rounds_requested"]
open(io -> (JSON.json(io, d; pretty = true); println(io)), f, "w")
print(d["valid"])' speed.json "\$before" "\$after" $PUREXC_SPEED_MHZ $CLOCK_TOLERANCE_PERCENT "\$clock_ok" "\$status") || { valid=false; status=1; }
fi
echo "clock within tolerance: \$clock_ok; bench exit status: \$status; record valid: \$valid"
echo \$status >run.status
RUN
julia --project=PureXC/bench -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()' >instantiate.log 2>&1 || { cat instantiate.log; exit 1; }
nohup flock "\$HOME/$PUREXC_SPEED_LOCK" bash run.sh >run.log 2>&1 </dev/null &
echo \$! >run.pid
echo "started: commit $label, pid \$(cat run.pid)"
EOF
    ;;
wait)
    secs=${1:-840}
    remote <<EOF
cd "\$HOME/$dir"
pid=\$(cat run.pid)
timeout $secs tail --pid="\$pid" -f /dev/null
if kill -0 "\$pid" 2>/dev/null; then echo "RUNNING (load \$(cut -d' ' -f1 /proc/loadavg))"; else echo "FINISHED, status \$(cat run.status 2>/dev/null)"; fi
tail -n 60 run.log
EOF
    ;;
fetch)
    out=${1:?usage: remote_speed.sh fetch <local path>}
    ssh "$PUREXC_SPEED_HOST" bash -c "'cat \"\$HOME/$dir/speed.json\"'" >"$out"
    echo "record copied to $out"
    if ! grep -q '"valid": true' "$out"; then
        echo "remote_speed.sh: the record is not valid: the clock moved or was not read (see \"clock\"), or the bench failed or kept fewer rounds than requested (see \"bench_exit_status\", \"rounds_kept\")" >&2
        exit 1
    fi
    # Only a valid record updates the reference-time cache of its hardware class.
    julia --project="$(dirname "$0")" "$(dirname "$0")/update_reference_cache.jl" "$out"
    ;;
*)
    echo "usage: remote_speed.sh start|wait|fetch" >&2
    exit 2
    ;;
esac
