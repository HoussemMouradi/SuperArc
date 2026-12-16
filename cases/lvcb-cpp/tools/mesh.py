"""Generate a conforming section and one global six-layer wedge topology.
Run with shapely >=2, triangle, scipy, numpy. Geometry coordinates here are mm.
"""

import argparse
from pathlib import Path
import numpy as np
import shapely as sh
from shapely.geometry import LineString, Polygon, box
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import spsolve
import triangle


def strip(path, width):
    return LineString(path).buffer(width, single_sided=True, quad_segs=4)


def motion(p):
    x, z = p.T
    return np.c_[z - 24, -x, x, z - 24]


def pose(p, d, a):
    return p + d[:, :2] * np.sin(a) + d[:, 2:] * (np.cos(a) - 1)


def bodies():
    shapes = {
        2: strip([(0, 0), (36, 0), (60, 30), (60, 65)], 2.5),
        3: strip(
            [(0, 40), (12, 40), (12, 30), (33, 30), (33, 33), (24, 38), (24, 65)], -2.5
        ),
        4: strip([(3, 21), (18, 18), (21, 24), (27, 24), (30, 17)], 2.5),
        5: Polygon([(9, 2.5), (11.5, 2.5), (11.5, 19.3), (9, 19.8)]),
        6: sh.union_all(
            [box(x, 65, x + 2.5, 75) for x in (24, 57.5)]
            + [box(x, 75, x + 9, 78) for x in (24, 51)]
        ),
    }
    for j in range(9):
        shapes[10 + j] = box(30 + 3 * j, 40, 31 + 3 * j, 70)
    return shapes


def generate(size):
    shape = bodies()
    outer = box(0, -18, 70, 102)
    split = [
        LineString([(x, z), (x + 1, z)])
        for x in range(30, 55, 3)
        for z in (50, 51.875, 53.125, 54.375, 55)
    ]
    lines = sh.union_all(
        [outer.boundary] + [p.boundary for p in shape.values()] + split, grid_size=1e-7
    )
    pts = {}
    edges = set()

    def node(p):
        return pts.setdefault(tuple(np.round(p, 7)), len(pts))

    for line in lines.geoms:
        for a, b in zip(line.coords, list(line.coords)[1:]):
            n = (
                max(1, round(np.linalg.norm(np.subtract(a, b)) / (size * 1.65)))
                if not outer.boundary.covers(LineString([a, b]))
                else 1
            )
            row = [node(p) for p in np.linspace(a, b, n + 1)]
            edges.update(zip(row, row[1:]))

    # Vary the target resolution smoothly between the narrow gap and the enclosure.
    def spacing(x, z):
        gap = np.hypot(np.maximum(abs(x - 24) - 3, 0), np.maximum(abs(z - 25) - 2, 0))
        core = np.maximum.reduce([16 - x, x - 60, 9 - z, z - 71, np.zeros_like(x)])
        return np.minimum.reduce(
            [0.52 + 0.18 * gap, size + 0.27 * core, np.full_like(x, 6.8)]
        )

    data = dict(vertices=np.array(list(pts)), segments=np.array(sorted(edges)))
    for _ in range(6):
        data = triangle.triangulate(data, "pq25Q")
        p = data["vertices"]
        t = data["triangles"]
        a, b, c = p[t].transpose(1, 0, 2)
        area = np.abs(np.linalg.det(np.stack([b - a, c - a], 1))) / 2
        mid = (a + b + c) / 3
        refine = area > 0.60 * spacing(*mid.T) ** 2
        if not refine.any():
            break
        data = {"vertices": np.vstack([p, mid[refine]]), "segments": data["segments"]}
    labels = np.ones(len(t), int)
    for tag, poly in shape.items():
        labels[sh.contains_xy(poly, *mid.T)] = tag
    ext = sh.distance(sh.points(p), outer.boundary) < 1.0e-6
    term = np.full(len(p), -1)
    term[(abs(p[:, 0]) < 1e-6) & (p[:, 1] >= -1e-6) & (p[:, 1] <= 2.50001)] = 0
    term[(abs(p[:, 0]) < 1e-6) & (p[:, 1] >= 37.49999) & (p[:, 1] <= 40.00001)] = 1
    # Positive spring weights give a common extension of the two angular modes.
    fixed = ext.copy()
    d = np.zeros((len(p), 4))
    fixed[t[labels != 1]] = True
    stem = np.unique(t[labels == 5])
    d[stem] = (
        motion(p[stem])
        * np.clip((p[stem, 1] - 2.5) / (19.1 - 0.2 * p[stem, 0]), 0, 1)[:, None]
    )
    arm = np.unique(t[labels == 4])
    d[arm] = motion(p[arm])
    i, j = np.vstack([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]).T
    w = 1 / np.linalg.norm(p[i] - p[j], axis=1) ** 2
    A = coo_matrix((w, (i, j)), shape=(len(p), len(p))).tocsr()
    A = A + A.T
    A = diags(np.array(A.sum(1)).ravel()) - A
    d[~fixed] = spsolve(A[~fixed][:, ~fixed], -(A @ d)[~fixed])

    def areas(a):
        v = pose(p, d, a)[t]
        return np.linalg.det(v[:, 1:] - v[:, :1]) / 2

    print(
        len(p),
        len(t),
        np.sum(labels == 1),
        "min area ratio",
        np.min(areas(0.36) / area),
    )
    if np.min(areas(0.36) / area) < 0.15:
        # Redistribute free vertices using a barrier on the deformed area.
        from scipy.optimize import minimize

        def energy(delta):
            dx = np.zeros_like(p)
            dx[~fixed] = delta.reshape(-1, 2)
            q = pose(p, d, 0.36) + dx
            v = q[t]
            a, b, c = v.transpose(1, 0, 2)
            det = np.linalg.det(v[:, 1:] - v[:, :1]) / (2 * area)
            grad = 0.01 * dx
            value = 0.005 * (dx**2).sum()
            penalty = np.minimum(det - 0.4, 0)
            value += np.dot(penalty, penalty)
            for k in range(3):
                edge = v[:, (k + 1) % 3] - v[:, (k + 2) % 3]
                np.add.at(
                    grad, t[:, k], (penalty / area)[:, None] * edge[:, ::-1] * [1, -1]
                )
            return value, grad[~fixed].ravel()

        res = minimize(
            energy,
            np.zeros(2 * (~fixed).sum()),
            jac=True,
            method="L-BFGS-B",
            options={"maxiter": 800},
        )
        d[~fixed, :2] += res.x.reshape(-1, 2) / np.sin(0.36)
    check = min((areas(a) / area).min() for a in np.linspace(0, 0.36, 51))
    print("minimum ratio", check)
    assert check > 0.04
    layers = np.tile(labels, (6, 1))
    layers[4:, labels < 10] = 1
    for k, y in enumerate([0.5, 1.5, 2.5, 3.5, 5, 7]):
        layers[k, (labels >= 10) & (mid[:, 1] < (55 - 1.25 * y if y < 4 else 40))] = 1
    return np.c_[p * 0.001, d * 0.001, term, ext.astype(int)], np.c_[t, labels], layers


def save(folder, size):
    points, section, layers = generate(size)
    folder.mkdir(exist_ok=True, parents=True)
    with (folder / "planar.dat").open("w") as f:
        print(
            len(points),
            len(section),
            (layers == 1).sum(),
            0.006,
            220,
            50,
            0.2,
            0.0001,
            file=f,
        )
        np.savetxt(f, points, fmt=["%.16g"] * 6 + ["%d"] * 2)
        np.savetxt(f, section, fmt="%d")
    np.savetxt(
        folder / "layers.dat",
        layers.T,
        fmt="%d",
        header="6 0 .001 .002 .003 .004 .006 .008",
        comments="",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--size", type=float, default=2.15)
    parser.add_argument("--out", type=Path, default=Path("inputs"))
    a = parser.parse_args()
    save(a.out, a.size)
