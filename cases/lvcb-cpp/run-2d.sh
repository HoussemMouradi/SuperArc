#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
make build/arc2d
out=${1:-runs/planar}
options=(--opening .29 --side-length .0007)
build/arc2d "${options[@]}" --out "$out/opening" --end .002
build/arc2d "${options[@]}" --restart "$out/opening/restart.dat" --out "$out/decay" --end .010 --write .0001
python3 tools/bundle.py 2 "$out/2D" "$out/opening" "$out/decay"
