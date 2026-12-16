"""Build an offline comparison with synchronized field videos at the 96 reference times."""

import argparse
import base64
import json
from pathlib import Path
import numpy as np
from compare import read


def make(root, out):
    metrics = []
    cases = []
    movies = []
    for number, movie in [(2, "planar.mp4"), (3, "volume.mp4")]:
        directory = root / f"{number}D"
        m = json.loads((directory / "metrics.json").read_text())
        if m["dimension"] != number:
            raise ValueError(directory)
        a = read(directory / "matched.csv")
        times = np.asarray(
            [
                f["time"]
                for f in json.loads(
                    (directory / "ParaView/arc.vtk.series").read_text()
                )["files"]
            ]
        )
        indices = np.abs(a["time_s"][:, None] - times).argmin(axis=1)
        np.testing.assert_allclose(a["time_s"], times[indices], rtol=0, atol=1.0e-12)
        cases.append(
            {
                field: a[field].tolist()
                for field in [
                    "time_s",
                    "comsol_current_A",
                    "comsol_voltage_V",
                    "cpp_current_A",
                    "cpp_voltage_V",
                    "peak_K",
                    "lower_A",
                    "weakest_plate_A",
                ]
            }
            | {"frames": indices.tolist()}
        )
        movies.append(base64.b64encode((directory / movie).read_bytes()).decode())
        metrics.append(m)
    html = Path(__file__).with_name("report.html").read_text()
    for index, content in enumerate(movies):
        html = html.replace(f"__VIDEO{index}__", content)
    out.write_text(
        html.replace("__DATA__", json.dumps(cases, allow_nan=False)).replace(
            "__SCORES__", json.dumps(metrics, allow_nan=False)
        )
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    make(args.folder, args.out)
