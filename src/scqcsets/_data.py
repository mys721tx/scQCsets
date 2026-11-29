"""Find the scQCsets-data files on disk.

The lists ship as a scQCsets-data release. Each scqcsets version pins one
release and its sha256. The tarball is downloaded once into a cache
directory. A local scQCsets-data checkout can stand in for it.
"""

from __future__ import annotations

import hashlib
import os
import shutil
import sys
import tarfile
import tempfile
import time
import urllib.request
from functools import lru_cache
from pathlib import Path
from typing import Any

import yaml

DATA_RELEASE: str | None = "v0.2.0"
DATA_SHA256: str | None = (
    "b117bb5bd5e56320c61652e50fd9052b1a5c251dfea131f4335326479fc642de"
)
ATTEMPTS = 10
RELEASE_URL = (
    "https://github.com/mys721tx/scQCsets-data/releases/download/"
    "{tag}/scQCsets-data-{tag}.tar.gz"
)


def cache_dir() -> Path:
    """Return the directory that holds downloaded releases.

    SCQCSETS_CACHE overrides the platform default.
    """
    if path := os.environ.get("SCQCSETS_CACHE"):
        return Path(path)
    if sys.platform == "win32":
        base = Path(os.environ.get("LOCALAPPDATA", Path.home() / "AppData/Local"))
    elif sys.platform == "darwin":
        base = Path.home() / "Library/Caches"
    else:
        base = Path(os.environ.get("XDG_CACHE_HOME", Path.home() / ".cache"))
    return base / "scqcsets"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        while block := handle.read(1 << 20):
            digest.update(block)
    return digest.hexdigest()


def fetch(url: str, path: Path) -> None:
    """Download a URL to a path.

    urllib reads a connection that closes early as a complete file. The
    size is checked against the length the server announced. A short
    transfer resumes with an HTTP range request.
    """
    path.write_bytes(b"")
    total = None
    for attempt in range(1, ATTEMPTS + 1):
        have = path.stat().st_size
        headers = {"Range": f"bytes={have}-"} if have else {}
        try:
            request = urllib.request.Request(url, headers=headers)
            with urllib.request.urlopen(request, timeout=120) as response:
                if response.status == 206:
                    mode = "ab"
                    total = int(response.headers["Content-Range"].rsplit("/", 1)[1])
                else:
                    mode = "wb"
                    length = response.headers.get("Content-Length")
                    total = int(length) if length else None
                with open(path, mode) as handle:
                    shutil.copyfileobj(response, handle)
        except OSError:
            if attempt == ATTEMPTS:
                raise
            time.sleep(attempt)
            continue
        if total is None or path.stat().st_size == total:
            return
        time.sleep(attempt)
    raise OSError(f"{url} stopped at {path.stat().st_size} of {total} bytes")


def extract(archive: Path, target: Path) -> None:
    """Extract a tarball without letting a member escape the target."""
    with tarfile.open(archive) as tar:
        if hasattr(tarfile, "data_filter"):
            tar.extractall(target, filter="data")
            return
        root = target.resolve()
        for member in tar.getmembers():
            path = (target / member.name).resolve()
            if root not in path.parents and path != root:
                raise ValueError(f"{member.name} lies outside the archive")
            if not (member.isfile() or member.isdir()):
                raise ValueError(f"{member.name} is not a file or directory")
        tar.extractall(target)


def download(tag: str, digest: str) -> Path:
    """Download and unpack a pinned release. Return its directory."""
    root = cache_dir() / tag
    data = root / f"scQCsets-data-{tag}"
    if (data / "references.yaml").exists():
        return data
    root.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=root) as scratch:
        archive = Path(scratch) / "release.tar.gz"
        fetch(RELEASE_URL.format(tag=tag), archive)
        if (got := sha256(archive)) != digest:
            raise OSError(f"release {tag} has sha256 {got}, expected {digest}")
        unpacked = Path(scratch) / "unpacked"
        extract(archive, unpacked)
        (unpacked / data.name).replace(data)
    return data


def data_dir(path: str | os.PathLike | None = None) -> Path:
    """Return the scQCsets-data directory to read.

    The order is the path argument, then SCQCSETS_DATA, then the pinned
    release.
    """
    if path is None:
        path = os.environ.get("SCQCSETS_DATA")
    if path is not None:
        path = Path(path)
        if not (path / "references.yaml").exists():
            raise FileNotFoundError(f"{path} has no references.yaml")
        return path
    if DATA_RELEASE is None or DATA_SHA256 is None:
        raise FileNotFoundError(
            "This scqcsets version pins no data release. "
            "Set SCQCSETS_DATA to a scQCsets-data checkout."
        )
    return download(DATA_RELEASE, DATA_SHA256)


@lru_cache
def manifest(path: Path) -> dict[str, Any]:
    """Return the manifest of a data directory.

    references.yaml holds the shared settings. Each file of references/
    holds one reference genome. Its name is the bundle ID.
    """
    with open(path / "references.yaml", encoding="utf-8") as handle:
        data = yaml.safe_load(handle) or {}
    data["references"] = {
        file.name.removesuffix(".yaml"): yaml.safe_load(file.read_text("utf-8"))
        for file in sorted((path / "references").glob("*.yaml"))
    }
    return data
