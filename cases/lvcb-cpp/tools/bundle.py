"""Collect a chronological list of solver stages into a portable ParaView directory."""

import argparse
import json
import os
from pathlib import Path
import shutil
from compare import ROOT, evaluate, join, read, save


def copy(source, target):
    try:
        os.link(source, target)
    except OSError:
        shutil.copyfile(source, target)


def collect(dest, paths):
    dest.mkdir(parents=True)
    vtk = dest / "ParaView"
    vtk.mkdir()
    frames = []
    with (dest / "trace.csv").open("w") as full:
        for index, path in enumerate(paths, 1):
            stage = dest / f"stage-{index:02d}"
            stage.mkdir()
            for filename in ("restart.dat", "timing.csv", "initial.csv"):
                if (path / filename).exists():
                    shutil.copyfile(path / filename, stage / filename)
            with (path / "trace.csv").open() as f:
                if index > 1:
                    next(f)
                    next(f)
                shutil.copyfileobj(f, full)
            series = json.loads((path / "arc.vtk.series").read_text())["files"]
            for frame in series:
                if frames and abs(frame["time"] - frames[-1]["time"]) < 1.0e-14:
                    continue
                if frames and frame["time"] <= frames[-1]["time"]:
                    raise ValueError("Out-of-order frames")
                copy(path / frame["name"], vtk / frame["name"])
                frames.append(frame)
    (vtk / "arc.vtk.series").write_text(
        json.dumps({"file-series-version": "1.0", "files": frames}, indent=2) + "\n"
    )
    return frames


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("dim", type=int, choices=(2, 3))
    p.add_argument("out", type=Path)
    p.add_argument("runs", nargs="+", type=Path)
    args = p.parse_args()
    trace = join(args.runs)
    metrics, matched = evaluate(trace, read(ROOT / "reference/comsol.csv"), args.dim)
    frames = collect(args.out, args.runs)
    if abs(frames[-1]["time"] - 0.01) > 1e-14:
        raise ValueError("Missing 10 ms field")
    save(args.out, metrics, matched)
    print(len(frames), "frames", metrics)
