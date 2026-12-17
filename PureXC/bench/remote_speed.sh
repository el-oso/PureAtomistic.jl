#!/bin/sh
# Runs a PureXC/bench script (libxc_speed.jl, or the one PUREXC_SPEED_SCRIPT names) on a remote Linux host over ssh.
#
#   PureXC/bench/remote_speed.sh start <commit> [VAR=value ...]   copy the commit's tree, start the bench
#   PureXC/bench/remote_speed.sh wait [seconds]                   wait for it (default 840 s), print its log
#   PureXC/bench/remote_speed.sh fetch <local path>               copy its JSON record back; a record of a
#                                                                 complete run is merged into the cache
#
# The environment names the host and the files on it; none of them is stored in the repository.
# The script refuses to run when any of these is unset:
#   PUREXC_SPEED_HOST    ssh destination
#   PUREXC_SPEED_DIR     directory of the copy on the host, relative to the remote home
#   PUREXC_SPEED_LOCK    lock file on the host, relative to the remote home: the bench runs under
#                        `flock` on it, so that benchmarks sharing the file never overlap
#   PUREXC_RUSTXC_LIB    path of rustxc's shared library on the host
#   PUREXC_RUSTXC_COMMIT the rustxc commit that library was built from (recorded in the JSON)
#
# Optional in the environment of `start`: PUREXC_SPEED_SCRIPT, the file of PureXC/bench to run (default
# libxc_speed.jl; nlc_speed.jl times the nonlocal term), and PUREXC_SPEED_SCRIPT_ARGS, its arguments.
#
# Optional, passed as VAR=value arguments of `start`:
#   PUREXC_LIBXC_LIB     path of a Libxc shared library on the host; the Libxc arm then times it
#                        through Libxc's public C functions instead of Libxc.jl
#   PUREXC_LIBXC_BUILD   build label of that library (one word, no spaces), recorded in the JSON; required with the path
#
# `start` copies the tree of the given commit's PureXC and PureTaylor to the host with
# `git archive` over ssh, so the host builds exactly the committed tree, checks that the host's
# Julia is 1.13, instantiates the bench environment, and starts the bench detached from the ssh
# session. Once the lock is held, the host reads its CPU clock, runs the bench in a transient
# systemd scope with 12 GB of memory and no swap (the bench runs each child with one thread),
# reads the clock again, and writes both readings and the bench's exit status into the record.
# The record holds `clock = {before_mhz, after_mhz}` and `bench_exit_status`. `fetch` updates the
# cache only when the bench exited with status 0 and the record is `complete` with as many kept
# rounds as "rounds_requested"; a run stopped by discards leaves a record of the rounds kept so
# far, which `fetch` refuses. The record is labeled with the commit. The VAR=value arguments of `start` (PUREXC_SPEED_ROUNDS,
# PUREXC_SPEED_ONLY, ...) are passed to the bench. The bench waits before each round until the
# host's 1-minute load is at most PUREXC_SPEED_MAX_LOAD (default 4).
#
# The copy carries the committed reference-time cache (PureXC/bench/results/reference_times_<hw>.json),
# from which the bench reuses the Libxc and rustxc times of cells it holds; `fetch` merges the newly
# timed cells of such a record into the local cache with update_reference_cache.jl. Pass
# PUREXC_SPEED_RETIME=1 to `start` to time every cell instead.
#
# The clock is the cycles per microsecond of a one-second busy loop on CPU 0, counted by
# `perf stat` (user-mode cycles over the loop's task clock).
set -eu
for v in PUREXC_SPEED_HOST PUREXC_SPEED_DIR PUREXC_SPEED_LOCK PUREXC_RUSTXC_LIB PUREXC_RUSTXC_COMMIT; do
    eval "val=\${$v:-}"
    if [ -z "$val" ]; then
        echo "remote_speed.sh: $v is not set (see the variables at the top of this script)" >&2
        exit 2
    fi
done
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
    script="${PUREXC_SPEED_SCRIPT:-libxc_speed.jl}"
    script_args="${PUREXC_SPEED_SCRIPT_ARGS:-}"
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
echo "clock before: \$before MHz"
systemd-run --user --scope -p MemoryMax=12G -p MemorySwapMax=0 env $env_args julia --project=PureXC/bench PureXC/bench/$script $script_args
status=\$?
after=\$(clock)
echo "clock after: \$after MHz"
if [ -f speed.json ]; then
    julia --project=PureXC/bench -e 'using JSON
f, b, a, s = ARGS
d = JSON.parsefile(f)
d["clock"] = Dict("before_mhz" => parse(Int, b), "after_mhz" => parse(Int, a))
d["bench_exit_status"] = parse(Int, s)
open(io -> (JSON.json(io, d; pretty = true); println(io)), f, "w")' speed.json "\$before" "\$after" "\$status" || status=1
fi
echo "bench exit status: \$status"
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
    # The updater refuses a record that is incomplete or from a failed bench, so only a record of a
    # complete run updates the reference-time cache of its hardware class.
    julia --project="$(dirname "$0")" "$(dirname "$0")/update_reference_cache.jl" "$out"
    ;;
*)
    echo "usage: remote_speed.sh start|wait|fetch" >&2
    exit 2
    ;;
esac
