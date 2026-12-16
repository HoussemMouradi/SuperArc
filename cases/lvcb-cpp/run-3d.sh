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
# The published trajectories span three development builds. An ordinary run
# uses the current code. REPLAY=1 rebuilds the recorded stages from Git.
solver=build/arc3d
choose_build() {
    if [[ ${REPLAY:-0} != 1 ]]; then return; fi
    local revision=$1 path="$out/revisions/$1"
    solver="$path/build/arc3d"
    if [[ ! -x $solver ]]; then
        mkdir -p "$path"
        git -C ../.. archive "$revision:cases/lvcb-cpp" src Makefile | tar -xf - -C "$path"
        make -C "$path" build/arc3d
    fi
}
if [[ ${REPLAY:-0} != 1 ]]; then make build/arc3d; fi
first=f2d3e40807ad4fb7af071f726b708615612ccf74
middle=16c17bf17cecdb0e85ec7c738148687f6ed727e6
last=9ba799aaff527a64549bfd20f3abce3e853c4d9d
paths=()
resume=()
stage() {
    local stop=$1 force=$2 interval=$3
    local path="$out/to-$stop"
    "$solver" "${resume[@]}" --out "$path" --end "$stop" --cell-force "$force" --write "$interval"
    paths+=("$path")
    resume=(--restart "$path/restart.dat")
}
choose_build "$first"
stage .00025 .6 .00005
choose_build "$middle"
for row in "${stages[@]}"; do
    read -r end blend <<<"$row"
    stage "$end" "$blend" .00005
done
stage .002 "$fraction" .00005
if [[ $profile == direct ]]; then choose_build "$last"; fi
stage .005 "$fraction" .0001
choose_build "$last"
stage .010 "$fraction" .0002
python3 tools/bundle.py 3 "$out/3D" "${paths[@]}"
