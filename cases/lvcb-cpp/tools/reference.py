"""Read the published 6.4 switching arc MPH. This decoder is specific to the SHA below."""

import argparse
import hashlib
from pathlib import Path
import zipfile

import numpy as np

SHA = "26f1a34e53df8d50309c8ab6514d4ff781824eac911fd2b4e195767935358fd5"


def vectors(archive, index):
    data = archive.read(f"solutionblock{index}.mphbin")
    count = int.from_bytes(data[121:125], "little")
    offset = 134 + 5 * count
    size = int.from_bytes(data[offset - 4 : offset], "little")
    if count not in (1, 2) or size < 700000:
        raise ValueError("Unexpected solution encoding")
    return [
        np.frombuffer(data, "<d", count=size, offset=offset + i * (8 * size + 5))
        for i in range(count)
    ]


def temperature_candidates(rows):
    # Approximate diagnostic only. Identify likely T,V pairs preceding a
    # unit-valued auxiliary DOF with zero or one intervening field.
    a = np.asarray(rows)
    ones = np.where((abs(a - 1) < 1.0e-4).all(axis=0))[0]
    ones = ones[ones > 4]
    result = []
    for offset in (2, 3):
        t = a[:, ones - offset]
        v = a[:, ones - offset + 1]
        mask = ((t > 120) & (t < 30000) & (abs(v) < 350)).mean(axis=0) >= 0.75
        result.extend(ones[mask] - offset)
    return np.array(result)


def extract(file):
    with open(file, "rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != SHA:
            raise ValueError("Wrong model revision or incomplete download")
    data = []
    with zipfile.ZipFile(file) as archive:
        for start in range(2, 15, 2):
            group = [*vectors(archive, start), *vectors(archive, start + 1)]
            if start == 14:
                for k in [16, 28, 43, 56]:
                    group.extend(vectors(archive, k))
            candidates = temperature_candidates(group)
            for block in range(start, start + 2 if start < 14 else 57):
                for row in vectors(archive, block):
                    # The first row after a remesh repeats the preceding circuit state.
                    if block == start and start > 2:
                        np.testing.assert_allclose(row[:3], data[-1][:3], rtol=1e-10)
                        continue
                    data.append([*row[:4], row[candidates].max()])
    times = np.r_[0:2050:50, 2100:5100:100, 5200:10200:200] * 1.0e-6
    current, derivative, voltage, angle, peak = np.asarray(data).T
    kvl = (
        220 * np.sqrt(2) * np.cos(100 * np.pi * times)
        - 0.2 * current
        - 1.0e-4 * derivative
        - voltage
    )
    print("Samples", len(data), "max circuit residual (V)", max(abs(kvl)))
    np.testing.assert_allclose(angle, -np.minimum(times * 180, 0.36), atol=1e-6)
    return np.column_stack((times, current, voltage, derivative, angle, peak, kvl))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path)
    parser.add_argument("--out", default="reference/comsol.csv")
    args = parser.parse_args()
    np.savetxt(
        args.out,
        extract(args.file),
        delimiter=",",
        comments="",
        fmt="%.17g",
        header="time_s,current_A,voltage_V,dI_dt_A_s,angle_rad,estimated_peak_K,kvl_V",
    )
