#!/bin/sh
# Runs PureXC/bench/libxc_speed.jl on a remote Linux host over ssh.
#
#   PureXC/bench/remote_speed.sh start [VAR=value ...]   copy the tree, start the bench, return
#   PureXC/bench/remote_speed.sh wait [seconds]          wait for it (default 840 s), print its log
#   PureXC/bench/remote_speed.sh fetch <local path>      copy its JSON record back
#
# The environment names the host and the files on it; none of them is stored in the repository:
#   PUREXC_SPEED_HOST   ssh destination
#   PUREXC_SPEED_DIR    directory of the copy on the host, relative to the remote home
#   PUREXC_RUSTXC_LIB   path of rustxc's shared library on the host (optional: the rustxc arm)
#   PUREXC_RUSTXC_COMMIT the rustxc commit that library was built from (required with
#                       PUREXC_RUSTXC_LIB; recorded in the JSON)
#   PUREXC_SPEED_LOCK   lock file on the host, relative to the remote home (optional): the bench
#                       runs under `flock` on it, so that benchmarks sharing the file never overlap
#
# `start` copies PureXC and PureTaylor with rsync, instantiates the bench environment, and starts
# the bench detached from the ssh session in a transient systemd scope with 12 GB of memory and no
# swap. The record is labeled with the local commit, with "-dirty" when PureXC or PureTaylor has
# uncommitted changes. The VAR=value arguments of `start` (PUREXC_SPEED_ROUNDS, PUREXC_SPEED_ONLY,
# ...) are passed to the bench. The bench waits before each round until the host's 1-minute load
# is at most PUREXC_SPEED_MAX_LOAD (default 4).
set -eu
: "${PUREXC_SPEED_HOST:?set PUREXC_SPEED_HOST to the ssh destination}"
: "${PUREXC_SPEED_DIR:?set PUREXC_SPEED_DIR to the directory on the host}"
[ -z "${PUREXC_RUSTXC_LIB:-}" ] || : "${PUREXC_RUSTXC_COMMIT:?set PUREXC_RUSTXC_COMMIT to the rustxc commit of PUREXC_RUSTXC_LIB}"
root=$(git -C "$(dirname "$0")" rev-parse --show-toplevel)
dir=$PUREXC_SPEED_DIR
cmd=${1:?usage: remote_speed.sh start|wait|fetch}
shift

remote() {
    ssh "$PUREXC_SPEED_HOST" bash -s
}

case $cmd in
start)
    label=$(git -C "$root" rev-parse --short=12 HEAD)
    if [ -n "$(git -C "$root" status --porcelain --untracked-files=no -- PureXC PureTaylor)" ]; then
        label=$label-dirty
    fi
    ssh "$PUREXC_SPEED_HOST" bash -c "'mkdir -p \"$dir\"'"
    rsync -a --delete --exclude coverage/ "$root/PureXC" "$root/PureTaylor" "$PUREXC_SPEED_HOST:$dir/"
    env_args="PUREXC_SPEED_COMMIT=$label PUREXC_SPEED_OUT=\$HOME/$dir/speed.json"
    lock=""
    [ -z "${PUREXC_SPEED_LOCK:-}" ] || lock="flock \$HOME/$PUREXC_SPEED_LOCK"
    if [ -n "${PUREXC_RUSTXC_LIB:-}" ]; then
        env_args="$env_args PUREXC_RUSTXC_LIB=$PUREXC_RUSTXC_LIB PUREXC_RUSTXC_COMMIT=$PUREXC_RUSTXC_COMMIT"
    fi
    for a in "$@"; do
        env_args="$env_args $a"
    done
    remote <<EOF
set -eu
cd "\$HOME/$dir"
if [ -f run.pid ] && kill -0 "\$(cat run.pid)" 2>/dev/null; then
    echo "a bench is already running (pid \$(cat run.pid))" >&2
    exit 1
fi
rm -f speed.json run.log run.status
julia --project=PureXC/bench -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()' >instantiate.log 2>&1 || { cat instantiate.log; exit 1; }
nohup sh -c '$lock systemd-run --user --scope -p MemoryMax=12G -p MemorySwapMax=0 env $env_args julia --project=PureXC/bench PureXC/bench/libxc_speed.jl; echo \$? >run.status' >run.log 2>&1 </dev/null &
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
    rsync -a "$PUREXC_SPEED_HOST:$dir/speed.json" "$out"
    echo "record copied to $out"
    ;;
*)
    echo "usage: remote_speed.sh start|wait|fetch" >&2
    exit 2
    ;;
esac
