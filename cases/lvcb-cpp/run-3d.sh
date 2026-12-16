#!/usr/bin/env bash
# Stages stop at absolute times. Continue only from the previous accepted frame.
set -euo pipefail
cd "$(dirname "$0")"
out=${1:-runs/volume}
profile=${2:-staged}
case $profile in
    baseline) stages=('0.001 .6'); fraction=.6 ;;
    direct) stages=('0.001 .9'); fraction=.9 ;;
    staged) stages=('0.0006000000000000001 .9' '0.0012 0'); fraction=.6 ;;
    *) echo 'Expected baseline, direct or staged' >&2; exit 2 ;;
esac
make build/arc3d
paths=()
resume=()
stage() {
    local stop=$1 force=$2 interval=$3
    local path="$out/to-$stop"
    build/arc3d "${resume[@]}" --out "$path" --end "$stop" --cell-force "$force" --write "$interval"
    paths+=("$path")
    resume=(--restart "$path/restart.dat")
}
stage .00025 .6 .00005
for row in "${stages[@]}"; do
    read -r end blend <<<"$row"
    stage "$end" "$blend" .00005
done
stage .002 "$fraction" .00005
stage .005 "$fraction" .0001
stage .010 "$fraction" .0002
python3 tools/bundle.py 3 "$out/3D" "${paths[@]}"
