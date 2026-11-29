import io
import tarfile
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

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


PAYLOAD = bytes(range(256)) * 64


class Flaky(BaseHTTPRequestHandler):
    """Serve PAYLOAD. The first full response stops halfway."""

    served = 0

    def do_GET(self):
        start = 0
        if value := self.headers.get("Range"):
            start = int(value.removeprefix("bytes=").rstrip("-"))
            self.send_response(206)
            self.send_header(
                "Content-Range", f"bytes {start}-{len(PAYLOAD) - 1}/{len(PAYLOAD)}"
            )
        else:
            self.send_response(200)
        body = PAYLOAD[start:]
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        Flaky.served += 1
        if start == 0 and Flaky.served == 1:
            body = body[: len(body) // 2]
            self.close_connection = True
        self.wfile.write(body)

    def log_message(self, *args):
        pass


def test_fetch_resumes_short_transfer(tmp_path, monkeypatch):
    Flaky.served = 0
    try:
        httpd = ThreadingHTTPServer(("127.0.0.1", 0), Flaky)
    except PermissionError:
        pytest.skip("this environment cannot open a local port")
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    monkeypatch.setattr(_data.time, "sleep", lambda seconds: None)
    path = tmp_path / "file"
    try:
        _data.fetch(f"http://127.0.0.1:{httpd.server_port}/file", path)
    finally:
        httpd.shutdown()
    assert path.read_bytes() == PAYLOAD
    assert Flaky.served == 2
