#!/usr/bin/env bash
set -euo pipefail
scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT
for dim in 2 3; do
    solver="build/arc${dim}d"
    base="$scratch/$dim"
    "$solver" --out "$base/full" --end 8e-9 --write 4e-9
    "$solver" --out "$base/restart" --restart "$base/full/restart.dat" --end 1.2e-8 --write 4e-9
    "$solver" --out "$base/control" --end 1.2e-8 --write 4e-9
    python3 - "$base" <<'PY'
import csv, pathlib, sys, math, json
base = pathlib.Path(sys.argv[1])
def last(path):
    rows = list(csv.DictReader((path/"trace.csv").open()))
    frames = json.loads((path/"arc.vtk.series").read_text())["files"]
    assert all((path/f["name"]).stat().st_size > 10000 for f in frames)
    assert math.isclose(frames[-1]["time"],1.2e-8)
    return rows[-1]
test, ctrl = map(last, [base/"restart", base/"control"])
for key in ["current_A","voltage_V","gas_kg","gas_h_J","peak_K","min_p_Pa"]:
    assert math.isclose(float(test[key]),float(ctrl[key]),rel_tol=2e-6),key
PY
done
if build/arc2d --out "$scratch/bad" --restart "$scratch/3/full/restart.dat" --end 1e-7; then
    echo 'Wrong-dimension checkpoint accepted' >&2
    exit 1
fi
