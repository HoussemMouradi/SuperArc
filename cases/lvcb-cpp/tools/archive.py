"""Create small independent ZIPs. Extract every part into the same directory."""

import argparse
from pathlib import Path
import zipfile


def archive(source, destination):
    directory = source.resolve()
    destination.mkdir(parents=True, exist_ok=True)
    files = sorted(p for p in directory.rglob("*") if p.is_file())
    if any(p.is_symlink() for p in files):
        raise ValueError("Only regular files can be archived")
    groups = []
    for is_field in (False, True):
        group = []
        total = 0
        for path in files:
            if (path.suffix == ".vtk") != is_field:
                continue
            size = path.stat().st_size
            if group and size + total > 44 * 1024**2:
                groups.append(group)
                group = []
                total = 0
            group.append(path)
            total += size
        if group:
            groups.append(group)
    for index, group in enumerate(groups):
        path = destination / f"{directory.name}-{index+1:02}.zip"
        with zipfile.ZipFile(
            path, "x", compression=zipfile.ZIP_DEFLATED, compresslevel=4
        ) as f:
            for file in group:
                f.write(file, file.relative_to(directory.parent))
        with zipfile.ZipFile(path) as f:
            if f.testzip() is not None:
                raise IOError(path)
        print(path, path.stat().st_size, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("archives", type=Path)
    args = p.parse_args()
    archive(args.folder, args.archives)
