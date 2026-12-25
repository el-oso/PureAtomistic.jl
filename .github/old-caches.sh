#!/bin/bash
# old-caches.sh [--delete]: the caches of main that a newer one replaces, one line each: id, creation time, MB, key.
# With --delete they are deleted. The keys of julia-actions/cache end in `;run_id=<n>;run_attempt=<n>`, and a job restores the
# newest cache whose key has the same text before that; only this one is kept. A key without a run id is never listed.
# Nothing is deleted when the list holds the newest cache of a key, or more than MOST caches.
set -euo pipefail
MOST=60
all=$(gh cache list --repo "${GITHUB_REPOSITORY:-el-oso/PureAtomistic.jl}" --ref refs/heads/main --limit 1000 \
    --json id,key,createdAt,sizeInBytes)
old=$(jq -r '
        [.[] | select(.key | test(";run_id=[0-9]+;run_attempt=[0-9]+$"))]
        | group_by(.key | sub(";run_id=[0-9]+;run_attempt=[0-9]+$"; ""))
        | map(sort_by(.createdAt, .id) | .[:-1][]) | .[]
        | [.id, .createdAt, (.sizeInBytes / 1e6 | round), .key] | @tsv' <<< "$all")
[ -n "$old" ] || { echo "no old caches"; exit 0; }
printf '%s\n' "$old"

# The newest cache of each key, found apart from the list above: the first line of each key, newest line first.
newest=$(jq -r '.[] | [.createdAt, .id, .key] | @tsv' <<< "$all" | sort -r | awk -F'\t' '{ k = $3; sub(/;run_id=.*/, "", k) } !seen[k]++ { print $2 }')
if cut -f1 <<< "$old" | grep -qxFf <(printf '%s\n' "$newest"); then
    echo "the list holds the newest cache of a key; nothing is deleted" >&2
    exit 1
fi
if [ "$(wc -l <<< "$old")" -gt "$MOST" ]; then
    echo "more than $MOST old caches; nothing is deleted" >&2
    exit 1
fi

[ "${1:-}" = --delete ] || exit 0
cut -f1 <<< "$old" | while read -r id; do
    gh cache delete "$id" --repo "$GITHUB_REPOSITORY"
done
