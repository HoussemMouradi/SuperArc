"""Independent postprocessor. The C++ binaries never open the reference CSV."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
CHANNELS = ("current_A", "voltage_V")
PLATES = tuple(f"plate_{i}_A" for i in range(1, 10))


def read(path):
    with path.open() as f:
        header = next(csv.reader(f))
    vals = np.loadtxt(path, delimiter=",", skiprows=1, ndmin=2)
    if not np.isfinite(vals).all() or len(header) != vals.shape[1]:
        raise ValueError(f"Invalid data in {path}")
    return dict(zip(header, vals.T))


def join(paths):
    segments = []
    for path in paths:
        trace = read(path / "trace.csv")
        time = trace["time_s"]
        if len(time) < 2 or (np.diff(time) <= 0).any() or time[0] < 0:
            raise ValueError(f"Invalid chronology in {path}")
        if segments:
            for key in ["time_s", "current_A", "gas_h_J", "gas_kg", "peak_K"]:
                left, right = segments[-1][key][-1], trace[key][0]
                if not np.isclose(left, right, atol=1e-14, rtol=1e-10):
                    raise ValueError(f"Discontinuity in {key} at {path}")
            trace = {k: v[1:] for k, v in trace.items()}
        segments.append(trace)
    return {key: np.concatenate([t[key] for t in segments]) for key in segments[0]}


def evaluate(trace, ref, dim):
    t = ref["time_s"]
    x = trace["time_s"]
    if len(t) != 96 or abs(x[0]) > 1e-14 or x[-1] < 0.01 - 1e-14:
        raise ValueError(
            "Requires a complete trajectory and exactly 96 reference samples"
        )
    expected = np.r_[0:2050:50, 2100:5100:100, 5200:10200:200] * 1e-6
    np.testing.assert_allclose(t, expected, rtol=0, atol=1e-14)
    limit = {2: 7.0, 3: 3.0}[dim]
    metrics = {
        "dimension": dim,
        "samples": len(t),
        "target_pct": limit,
        "accepted_steps": len(x) - 1,
    }
    match = {"time_s": t}
    for key in CHANNELS:
        a, b = ref[key], np.interp(t, x, trace[key])
        diff = b - a
        match.update({f"comsol_{key}": a, f"cpp_{key}": b, f"delta_{key}": diff})
        rms = np.sqrt(np.mean(diff**2))
        peak = abs(a).max()
        metrics[key] = {
            "nrmse_pct": 100 * rms / peak,
            "rms": rms,
            "normalizer": peak,
            "max_abs_error": abs(diff).max(),
            "time_max_abs_s": t[abs(diff).argmax()],
        }
    metrics["waveform_pass"] = all(metrics[k]["nrmse_pct"] <= limit for k in CHANNELS)
    match["comsol_estimated_peak_K"] = ref["estimated_peak_K"]
    for key in ["peak_K", "lower_A", "moving_A", *PLATES]:
        match[key] = np.interp(t, x, trace[key])
    weakest = np.min([match[k] for k in PLATES], axis=0)
    match["weakest_plate_A"] = weakest
    amps = match["cpp_current_A"]

    def first(condition):
        indices = np.flatnonzero(condition)
        return float(t[indices[0]]) if len(indices) else None

    metrics["events"] = {
        "first_transfer_95_s": first((amps > 1) & (-match["lower_A"] >= 0.95 * amps)),
        "first_all_plates_90_s": first((amps > 1) & (weakest >= 0.9 * amps)),
        "sustained_below_0.1_A_s": first(
            np.maximum.accumulate(abs(amps[::-1]))[::-1] < 0.1
        ),
        "peak_at_10ms_K": float(match["peak_K"][-1]),
        "estimated_reference_at_10ms_K": float(ref["estimated_peak_K"][-1]),
        "weakest_plate_at_1.45ms_A": float(weakest[29]),
        "current_at_1.45ms_A": float(amps[29]),
    }
    checks = [
        "mass_error_rel",
        "heat_error_J",
        "momentum_error_N_s",
        "current_error_rel",
        "power_error_rel",
        "kvl_V",
        "CFL",
        "delta_K",
        "pressure_residual_rel",
        "field_age_s",
    ]
    metrics["maximum_absolute"] = {k: float(np.max(abs(trace[k]))) for k in checks}
    metrics["max_mass_drift_rel"] = float(
        abs(trace["gas_kg"] / trace["gas_kg"][0] - 1).max()
    )
    metrics["min_pressure_Pa"] = float(trace["min_p_Pa"].min())
    metrics["peak_K"] = float(trace["peak_K"].max())
    return metrics, match


def save(out, metrics, matched):
    out.mkdir(exist_ok=True, parents=True)
    (out / "metrics.json").write_text(
        json.dumps(metrics, indent=2, allow_nan=False) + "\n"
    )
    np.savetxt(
        out / "matched.csv",
        np.column_stack(list(matched.values())),
        delimiter=",",
        header=",".join(matched),
        comments="",
        fmt="%.16g",
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("dim", type=int, choices=(2, 3))
    p.add_argument("out", type=Path)
    p.add_argument("runs", nargs="+", type=Path)
    args = p.parse_args()
    metrics, match = evaluate(
        join(args.runs), read(ROOT / "reference/comsol.csv"), args.dim
    )
    save(args.out, metrics, match)
    print(json.dumps(metrics, indent=2))
    raise SystemExit(0 if metrics["waveform_pass"] else 1)
