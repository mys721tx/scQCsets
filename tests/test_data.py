import io
import tarfile

import pytest

from scqcsets import _data


def tarball(path, members):
    with tarfile.open(path, "w:gz") as tar:
        for name, text in members.items():
            payload = text.encode()
            info = tarfile.TarInfo(name)
            info.size = len(payload)
            tar.addfile(info, io.BytesIO(payload))
    return path


def test_no_pinned_release(monkeypatch):
    monkeypatch.delenv("SCQCSETS_DATA", raising=False)
    monkeypatch.setattr(_data, "DATA_RELEASE", None)
    with pytest.raises(FileNotFoundError, match="SCQCSETS_DATA"):
        _data.data_dir()


def test_path_without_manifest(tmp_path):
    with pytest.raises(FileNotFoundError, match="references.yaml"):
        _data.data_dir(tmp_path)


def test_download_checks_and_caches(tmp_path, monkeypatch):
    tag = "v0"
    archive = tarball(
        tmp_path / "release.tar.gz",
        {f"scQCsets-data-{tag}/references.yaml": "references: {}\n"},
    )
    monkeypatch.setattr(_data, "RELEASE_URL", archive.as_uri())
    monkeypatch.setenv("SCQCSETS_CACHE", str(tmp_path / "cache"))
    path = _data.download(tag, _data.sha256(archive))
    assert (path / "references.yaml").exists()
    archive.unlink()
    assert _data.download(tag, "unused") == path


def test_download_rejects_bad_checksum(tmp_path, monkeypatch):
    archive = tarball(tmp_path / "release.tar.gz", {"x/references.yaml": ""})
    monkeypatch.setattr(_data, "RELEASE_URL", archive.as_uri())
    monkeypatch.setenv("SCQCSETS_CACHE", str(tmp_path / "cache"))
    with pytest.raises(OSError, match="sha256"):
        _data.download("v0", "0" * 64)


def test_extract_blocks_escape(tmp_path):
    archive = tarball(tmp_path / "bad.tar.gz", {"../escape.txt": "x"})
    with pytest.raises((ValueError, tarfile.TarError)):
        _data.extract(archive, tmp_path / "out")
    assert not (tmp_path / "escape.txt").exists()
