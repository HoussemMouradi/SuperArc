"""Render the saved unstructured cells with the measured circuit history."""

import argparse
import json
from pathlib import Path
import subprocess
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize, LogNorm, to_rgba
from matplotlib.collections import PolyCollection
from matplotlib.cm import ScalarMappable
from vtkmodules.vtkIOLegacy import vtkUnstructuredGridReader
from vtkmodules.util.numpy_support import vtk_to_numpy
from compare import ROOT, read

BG = "#0b1423"
CELL = "#101f33"
INK = "#ecf4ff"
SUB = "#a4bbce"
CYAN = "#53ddde"
GOLD = "#ffb258"
LINE = "#263d56"
TEMP = LinearSegmentedColormap.from_list(
    "plasma_arc",
    [CELL, "#203c75", "#674bb4", "#cf4775", "#ff713a", "#ffca50", "#fffbd7"],
)
TC = Normalize(290, 21000, clip=True)
JC = LogNorm(1e4, 2e8, clip=True)
CURRENT = LinearSegmentedColormap.from_list(
    "current", [CELL, "#124758", "#158f90", "#4fdec3", "#c1ffd2", "#fff6b5"]
)
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.edgecolor": LINE,
        "text.color": INK,
        "axes.labelcolor": SUB,
        "xtick.color": SUB,
        "ytick.color": SUB,
        "axes.facecolor": CELL,
        "figure.facecolor": BG,
        "axes.titleweight": "bold",
    }
)


def grid(path):
    reader = vtkUnstructuredGridReader()
    reader.SetFileName(str(path))
    reader.ReadAllScalarsOn()
    reader.ReadAllVectorsOn()
    reader.Update()
    obj = reader.GetOutput()
    n = obj.GetNumberOfCells()
    data = obj.GetCellData()
    if not n or data.GetNumberOfArrays() != 11:
        raise ValueError(f"Incomplete VTK file {path}")
    values = {
        data.GetArrayName(k): vtk_to_numpy(data.GetArray(k)).copy()
        for k in range(data.GetNumberOfArrays())
    }
    pts = vtk_to_numpy(obj.GetPoints().GetData()).astype(float) * 1000
    conn = vtk_to_numpy(obj.GetCells().GetConnectivityArray()).copy().reshape(n, -1)
    a, b, c = pts[conn[:, :3]].transpose(1, 0, 2)
    jac = np.cross(b - a, c - a)[:, 1]
    if conn.shape[1] == 6:
        jac *= pts[conn[:, 3], 1] - pts[conn[:, 0], 1]
    if jac.min() <= 0 or any(not np.isfinite(x).all() for x in values.values()):
        raise ValueError(f"Invalid cell geometry or field at {path}")
    return pts, conn, values


def panel(ax, title):
    ax.set_xlim(-1, 65)
    ax.set_ylim(-3, 80)
    ax.set_aspect("equal")
    ax.set_title(title, loc="left", size=13, pad=12)
    ax.set_xlabel("x  (mm)")
    ax.set_ylabel("z  (mm)")
    ax.tick_params(labelsize=9, length=2)


def section(ax, p, c, v, which):
    ix = p[c[:, 0], 1] == 0
    poly = p[c[ix, :3]][:, :, [0, 2]]
    mat = v["material"][ix]
    if which == "temp":
        colors = TEMP(TC(v["T_K"][ix]))
        colors[(mat >= 2) & (mat <= 5)] = to_rgba("#8ea4b9")
        colors[mat >= 10] = to_rgba("#657d98")
        colors[mat == 6] = to_rgba("#3e526b")
    else:
        colors = CURRENT(JC(np.maximum(1, np.linalg.norm(v["J_A_m2"][ix], axis=1))))
    ax.add_collection(
        PolyCollection(poly, facecolors=colors, edgecolors="none", antialiased=False)
    )


def oblique(ax, p, c, v):
    # Orthographic half-model cutaway. View from y<0, so positive depth is farther away.
    tags = v["material"]
    hot = (tags == 1) & (v["T_K"] >= 3000)
    selected = (tags != 1) | hot
    ids = np.flatnonzero(selected)
    p = p.copy()
    p[:, 0] += p[:, 1] * 0.79
    p[:, 2] += p[:, 1] * 0.44
    # Exposed front caps and the two viewer-facing sidewall directions.
    tiles = []
    inks = []
    order = []
    cols = TEMP(TC(v["T_K"]))
    cols[(tags >= 2) & (tags <= 5)] = to_rgba("#90aabe")
    cols[tags >= 10] = to_rgba("#6c85a2")
    cols[tags == 6] = to_rgba("#445973")
    for face, light in [
        ([0, 2, 1], 1.0),
        ([0, 1, 4, 3], 0.70),
        ([1, 2, 5, 4], 0.70),
        ([2, 0, 3, 5], 0.70),
    ]:
        q = p[c[ids][:, face]][:, :, [0, 2]]
        v1 = q[:, 1] - q[:, 0]
        v2 = q[:, 2] - q[:, 0]
        use = v1[:, 0] * v2[:, 1] - v1[:, 1] * v2[:, 0] > 0
        tiles.append(q[use])
        color = cols[ids[use]].copy()
        color[:, :3] *= light
        inks.append(color)
        order.append(p[c[ids[use]][:, face], 1].mean(axis=1))
    tiles = [item for sub in tiles for item in sub]
    index = np.argsort(-np.concatenate(order), kind="stable")
    ax.add_collection(
        PolyCollection(
            [tiles[i] for i in index],
            facecolors=np.vstack(inks)[index],
            edgecolors="none",
            antialiased=False,
        )
    )
    ax.set_xlim(-1, 67)
    ax.set_ylim(-3, 82)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel("Half chamber   /   0 to 8 mm depth")
    ax.set_ylabel("")


def movie(dim, folder, out, single=None):
    vt = folder / "ParaView" if (folder / "ParaView").exists() else folder
    frames = json.loads((vt / "arc.vtk.series").read_text())["files"]
    data = read(folder / "trace.csv")
    ref = read(ROOT / "reference/comsol.csv")
    if single is not None:
        frames = [frames[single]]
    out.parent.mkdir(parents=True, exist_ok=True)
    writer = None
    try:
        if single is None:
            writer = subprocess.Popen(
                [
                    "ffmpeg",
                    "-v",
                    "error",
                    "-y",
                    "-f",
                    "rawvideo",
                    "-pixel_format",
                    "rgba",
                    "-video_size",
                    "1600x900",
                    "-framerate",
                    "10",
                    "-i",
                    "-",
                    "-an",
                    "-c:v",
                    "libx264",
                    "-threads",
                    "2",
                    "-preset",
                    "fast",
                    "-crf",
                    "17",
                    "-pix_fmt",
                    "yuv420p",
                    "-movflags",
                    "+faststart",
                    str(out),
                ],
                stdin=subprocess.PIPE,
            )
        for frame in frames:
            t = frame["time"]
            p, c, v = grid(vt / frame["name"])
            fig = plt.figure(figsize=(16, 9), dpi=100)
            fig.text(
                0.046,
                0.935,
                f"SuperArc    /    {dim}D switching arc",
                fontsize=22,
                weight="bold",
            )
            fig.text(
                0.046,
                0.898,
                (
                    "Moving contact and nine splitter plates     •     Half-depth symmetry"
                    if dim == 3
                    else "Moving contact and nine splitter plates     •     Planar approximation"
                ),
                color=SUB,
                fontsize=12,
            )
            fig.text(
                0.954,
                0.925,
                f"{t*1.e3:6.3f} ms",
                fontsize=24,
                weight="bold",
                color=GOLD,
                ha="right",
            )
            a = fig.add_axes([0.048, 0.16, 0.268, 0.65])
            panel(a, "Gas temperature" if dim == 2 else "Gas temperature at y = 0")
            section(a, p, c, v, "temp")
            b = fig.add_axes([0.372, 0.16, 0.268, 0.65])
            if dim == 2:
                panel(b, "Current density magnitude")
                section(b, p, c, v, "current")
            else:
                panel(b, "3D cutaway   /   gas ≥ 3,000 K")
                oblique(b, p, c, v)
            for x, cmap, norm, label in [
                (0.065, TEMP, TC, "Temperature (K)"),
                (0.388, CURRENT, JC, "Current density (A/m²)"),
            ]:
                if x > 0.3 and dim == 3:
                    continue
                bar = fig.colorbar(
                    ScalarMappable(norm, cmap),
                    cax=fig.add_axes([x, 0.068, 0.233, 0.013]),
                    orientation="horizontal",
                )
                bar.set_label(label, fontsize=10)
                bar.ax.tick_params(labelsize=9)
                if norm is TC:
                    bar.set_ticks([300, 5000, 10000, 15000, 21000])
            if dim == 3:
                fig.text(0.375, 0.070, "The cutaway hides colder gas.", color=SUB)
                fig.text(
                    0.375, 0.043, "The metal and cap are shown in blue-gray.", color=SUB
                )
            fig.text(0.69, 0.824, "●  C++", color=CYAN, weight="bold", size=12)
            fig.text(0.789, 0.824, "– –  COMSOL", color=GOLD, weight="bold", size=12)
            for y, key, label, unit, lim in [
                (0.545, "current_A", "Current", "A", (-80, 1580)),
                (0.235, "voltage_V", "Voltage", "V", (-340, 180)),
            ]:
                x = data["time_s"]
                value = np.interp(t, x, data[key])
                ax = fig.add_axes([0.705, y, 0.248, 0.195])
                ax.set_title(label, loc="left", pad=10, fontsize=13)
                ax.set_title(
                    f"{value:,.2f} {unit}", loc="right", color=CYAN, pad=10, fontsize=13
                )
                ax.plot(ref["time_s"] * 1e3, ref[key], color=GOLD, ls="--", lw=1.8)
                ix = x <= t + 1.0e-14
                ax.plot(x[ix] * 1e3, data[key][ix], color=CYAN, lw=2.0)
                ax.axvline(t * 1e3, color=SUB, alpha=0.6, lw=1)
                ax.scatter(t * 1e3, value, color=CYAN, s=32, zorder=4, clip_on=False)
                ax.set(xlim=(0, 10), ylim=lim)
                ax.grid(color=LINE, lw=0.8)
                if y < 0.4:
                    ax.set_xlabel("Physical time (ms)")
            fig.text(0.686, 0.113, "Peak gas temperature", color=SUB, size=12)
            fig.text(
                0.954,
                0.113,
                f'{v["T_K"].max():,.0f} K',
                ha="right",
                size=15,
                weight="bold",
            )
            fig.text(
                0.686,
                0.065,
                "One frame per saved state. Time spacing varies.",
                color=SUB,
                size=10,
            )
            if writer:
                fig.canvas.draw()
                writer.stdin.write(fig.canvas.buffer_rgba())
            else:
                fig.savefig(out)
            plt.close(fig)
    finally:
        if writer:
            writer.stdin.close()
            if writer.wait():
                raise RuntimeError("Video encoding failed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dim", type=int, choices=(2, 3))
    parser.add_argument("folder", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--frame", type=int)
    args = parser.parse_args()
    movie(args.dim, args.folder, args.out, args.frame)
