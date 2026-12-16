"""Copy tracked case files and verified result artifacts to one Hugging Face dataset revision."""

import argparse
import hashlib
from pathlib import Path
import subprocess
import tempfile


def tracked(directory):
    names = subprocess.check_output(["git", "ls-files", "-z", "--", "."], cwd=directory)
    for item in names.split(b"\0"):
        if item:
            path = directory / item.decode()
            if not path.is_file() or path.is_symlink():
                raise ValueError(f"Invalid tracked file {path}")
            yield path


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def publish(results, repo, prefix):
    from huggingface_hub import HfApi, CommitOperationAdd, get_token, hf_hub_download

    if not get_token():
        raise RuntimeError(
            "No Hugging Face login. Provide a dataset write token via HF_TOKEN."
        )
    root = Path(__file__).resolve().parents[1]
    api = HfApi()
    api.whoami()
    base = api.dataset_info(repo).sha
    files = {}
    for directory, folder in [(root, "source"), (results, "results")]:
        for path in tracked(directory):
            files[f"{prefix}/{folder}/{path.relative_to(directory).as_posix()}"] = path
    sums = results / "SHA256SUMS"
    if not sums.is_file():
        raise ValueError("Missing results manifest")
    for line in sums.read_text().splitlines():
        sha, name = line.split(maxsplit=1)
        path = files[f"{prefix}/results/{name}"]
        if digest(path) != sha:
            raise ValueError(f"Checksum failed for {name}")
    commit = api.create_commit(
        repo_id=repo,
        repo_type="dataset",
        parent_commit=base,
        operations=[
            CommitOperationAdd(path_in_repo=name, path_or_fileobj=str(path))
            for name, path in files.items()
        ],
        commit_message="Archive standalone SuperArc C++ solvers and validation outputs",
    )
    with tempfile.TemporaryDirectory() as cache:
        for name, path in files.items():
            fetched = hf_hub_download(
                repo_id=repo,
                repo_type="dataset",
                filename=name,
                revision=commit.oid,
                cache_dir=cache,
            )
            if digest(Path(fetched)) != digest(path):
                raise IOError(f"Download differs for {name}")
    print(commit.commit_url, "verified", len(files), "files")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("results", type=Path)
    p.add_argument("--repo", default="RASJEBAL/SuperArc")
    p.add_argument("--prefix", default="standalone-cpp-reconstruction-v1")
    args = p.parse_args()
    publish(args.results.resolve(), args.repo, args.prefix)
