"""Plot terminal accuracy, current paths and thermal recovery on the scoring grid."""

import argparse
from pathlib import Path
import json
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
from compare import read

INK = "#11263a"
SUB = "#47627b"
LINE = "#dce4ec"
DARK = "#1c3657"
ARC = "#008579"
WARM = "#d45816"


def plot(folder):
    a = read(folder / "matched.csv")
    m = json.loads((folder / "metrics.json").read_text())
    t = a["time_s"] * 1.0e3
    dim = m["dimension"]
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "text.color": INK,
            "axes.labelcolor": SUB,
            "xtick.color": SUB,
            "ytick.color": SUB,
            "axes.edgecolor": LINE,
            "axes.titleweight": "bold",
            "axes.titlecolor": INK,
        }
    )
    fig, axes = plt.subplots(3, 2, figsize=(14, 11))
    fig.subplots_adjust(
        top=0.84, left=0.08, right=0.958, bottom=0.09, wspace=0.20, hspace=0.52
    )
    fig.text(
        0.08, 0.94, f"SuperArc    /    {dim}D validation", fontsize=23, weight="bold"
    )
    fig.text(
        0.08,
        0.905,
        "0–10 ms     •     96 signed samples     •     Normalization by the peak absolute reference value",
        fontsize=12,
        color=SUB,
    )
    fig.text(
        0.958,
        0.94,
        "BOTH WAVEFORMS PASS" if m["waveform_pass"] else "WAVEFORM TARGET MISSED",
        ha="right",
        fontsize=13,
        weight="bold",
        color=ARC if m["waveform_pass"] else WARM,
    )
    fig.text(
        0.958,
        0.905,
        f'Limit per waveform    {m["target_pct"]:g}%',
        ha="right",
        color=SUB,
        fontsize=12,
    )
    for ax in axes.flat:
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", color=LINE, linewidth=0.8)
        ax.set_axisbelow(True)
        ax.set_xlim(0, 10)
        ax.tick_params(length=0, pad=6)
    for col, key, name, unit in [
        (0, "current_A", "Terminal current", "A"),
        (1, "voltage_V", "Terminal voltage", "V"),
    ]:
        ax = axes[0, col]
        ax.set_title(f"{name}  ({unit})", loc="left", pad=10)
        ax.set_title(
            f'{m[key]["nrmse_pct"]:.3f}% NRMSE',
            loc="right",
            color=ARC if m[key]["nrmse_pct"] <= m["target_pct"] else WARM,
            pad=10,
        )
        ax.plot(
            t, a["comsol_" + key], ls="--", color=DARK, lw=2, label="COMSOL", zorder=3
        )
        ax.plot(t, a["cpp_" + key], color=ARC, lw=2, label="C++")
        ax.legend(frameon=False, ncol=2, loc="upper right")
        err = axes[1, col]
        err.set_title(f"{name} error  ({unit})", loc="left", pad=10)
        err.set_title("C++ minus COMSOL", loc="right", color=SUB, pad=10, fontsize=10)
        y = a["delta_" + key]
        err.axhline(0, color=SUB, lw=0.9)
        err.plot(t, y, color=WARM, lw=1.8)
        err.fill_between(t, y, color=WARM, alpha=0.13)
        err.set_xlim(0, 5.2)
        err.set_xlabel("Time (ms)   /   first 5.2 ms")
    ax = axes[2, 0]
    ax.set_title("Current transfer and splitting", loc="left", pad=10)
    i = a["cpp_current_A"]
    active = i > 1
    for key, factor, color, lab in [
        ("lower_A", -1, DARK, "Lower runner"),
        ("weakest_plate_A", 1, ARC, "Weakest plate"),
    ]:
        ax.plot(
            t[active], factor * a[key][active] / i[active], lw=2, color=color, label=lab
        )
    ax.set_xlim(0, 5)
    ax.set_ylim(-0.05, 1.25)
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.legend(frameon=False, ncol=2, loc="upper left")
    ax.set_xlabel("Time (ms)   /   terminal current above 1 A")
    ax = axes[2, 1]
    ax.set_title("Peak gas temperature  (K)", loc="left", pad=10)
    ax.plot(
        t,
        a["comsol_estimated_peak_K"],
        color=DARK,
        ls="--",
        lw=1.9,
        label="COMSOL estimate",
    )
    ax.plot(t, a["peak_K"], color=ARC, lw=2, label="C++")
    ax.legend(frameon=False, loc="upper right")
    ax.set_xlabel("Time (ms)")
    fig.text(
        0.08,
        0.024,
        "The waveform limits apply to current and voltage only. The temperature estimate uses candidate nodal values from the solved model.",
        fontsize=10,
        color=SUB,
    )
    for ext in ("png", "pdf"):
        fig.savefig(folder / f"comparison.{ext}", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    plot(p.parse_args().folder)
