"""Re-read the complete ParaView series and compare field integrals to the trace."""

from argparse import ArgumentParser
import json
from pathlib import Path
import numpy as np
from compare import ROOT, evaluate, read
from render import grid


def verify(folder):
    run = read(folder / "trace.csv")
    metrics = json.loads((folder / "metrics.json").read_text())
    dimension = metrics["dimension"]
    checked, samples = evaluate(run, read(ROOT / "reference/comsol.csv"), dimension)
    for key in ["current_A", "voltage_V"]:
        np.testing.assert_allclose(
            checked[key]["nrmse_pct"], metrics[key]["nrmse_pct"], rtol=1e-10
        )
    match = read(folder / "matched.csv")
    for field, values in samples.items():
        np.testing.assert_allclose(match[field], values, rtol=1e-10, atol=1e-9)
    data = folder / "ParaView"
    frames = json.loads((data / "arc.vtk.series").read_text())["files"]
    times = np.array([f["time"] for f in frames])
    if times[0] != 0 or abs(times[-1] - 0.01) > 1.0e-14 or np.any(np.diff(times) <= 0):
        raise ValueError("Series chronology")
    for t in samples["time_s"]:
        if np.min(abs(times - t)) > 1e-14:
            raise ValueError(f"Missing frame {t}")
    worst = 0.0
    max_delta = 0.0
    for f in frames:
        p, c, v = grid(data / f["name"])
        i = np.argmin(abs(run["time_s"] - f["time"]))
        if abs(run["time_s"][i] - f["time"]) > 1e-14:
            raise ValueError(f["name"])
        a, b, d = p[c[:, :3]].transpose(1, 0, 2)
        area = np.cross(b - a, d - a)[:, 1] * 0.5e-6
        if dimension == 3:
            volume = area * (p[c[:, 3], 1] - p[c[:, 0], 1]) * 0.001 * 2
        else:
            volume = area * 0.006
        np.testing.assert_allclose(
            volume.sum(), 0.07 * 0.12 * (0.016 if dimension == 3 else 0.006), rtol=5e-6
        )
        expected = run["voltage_V"][i] * run["current_A"][i]
        measured = np.dot(v["joule_W_m3"], volume)
        delta = abs(float(measured - expected)) / max(abs(expected), 1.0e-10)
        worst = max(worst, delta)
        max_delta = max(max_delta, abs(float(v["T_K"].max()) - run["peak_K"][i]))
        if (
            c.shape[1] != (6 if dimension == 3 else 3)
            or not ((v["T_K"] > 0) == (v["material"] == 1)).all()
        ):
            raise ValueError("Unexpected topology or gas mask")
    if worst > 2e-4 or max_delta > 0.01:
        raise ValueError((worst, max_delta))
    return {
        "frames_read": len(frames),
        "cells_per_frame": len(c),
        "points_per_frame": len(p),
        "max_peak_error_K": max_delta,
        "max_relative_power_error_vtk": worst,
        "waveform_pass": checked["waveform_pass"],
    }


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    print(json.dumps(verify(p.parse_args().folder), indent=2))
