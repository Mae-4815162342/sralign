"""Robustness of the HTTP streamer against servers that drop the connection and resume badly.

A deliberately faulty server drops the first connection in the middle of the file, then
misbehaves in various ways on the following requests (the failure seen on ENA: a resume
that announces the right offset but sends shifted bytes). sralign must either produce
exactly the same alignments as from the local file, or stop with a clear error; it must
never produce output from corrupted data.
"""
import hashlib
import http.server
import os
import socket
import threading

import pytest

import sralign

CUT_AT = 300_000  # bytes delivered before the first connection is dropped (> the 256 KiB overlap)
SHIFT = 4096      # offset error of a bad resume


class FaultyServer:
    """Serve files of a directory; behaviour after the first (dropped) connection is set by `mode`:
    ok          resumes correctly
    shift       ranged requests return data shifted by SHIFT bytes (Content-Range looks right);
                full GETs are correct
    shift-all   every response after the first one is shifted, full GETs included
    no-range    Range headers are ignored (200 with the whole file)
    wrong-start ranged requests announce and send another start offset
    new-etag    the file "changes" (new ETag) after the first connection
    """

    def __init__(self, directory, mode):
        self.dir, self.mode, self.requests = directory, mode, []
        server = self

        class H(http.server.BaseHTTPRequestHandler):
            protocol_version = "HTTP/1.1"

            def log_message(self, *a):
                pass

            def do_GET(self):
                path = os.path.join(server.dir, self.path.lstrip("/"))
                data = open(path, "rb").read()
                n = len(data)
                first = len(server.requests) == 0
                rng = self.headers.get("Range")
                server.requests.append(rng)
                etag = '"v1"' if (first or server.mode != "new-etag") else '"v2"'
                start = 0
                if rng and server.mode != "no-range":
                    start = int(rng.split("=")[1].split("-")[0])
                    if server.mode == "new-etag" and self.headers.get("If-Range") != etag:
                        start = 0  # If-Range mismatch: the whole (new) file
                shift = 0
                if not first and (
                    (server.mode == "shift" and rng) or server.mode == "shift-all" or (server.mode == "wrong-start" and rng)
                ):
                    shift = SHIFT
                if start and server.mode != "new-etag" or (start and self.headers.get("If-Range") == etag):
                    announced = start + (shift if server.mode == "wrong-start" else 0)
                    body = data[start + shift:] + b"\0" * shift
                    self.send_response(206)
                    self.send_header("Content-Range", f"bytes {announced}-{n - 1}/{n}")
                else:
                    body = data[shift:] + b"\0" * shift if shift else data
                    self.send_response(200)
                body = body[: n - start] if start else body[:n]
                self.send_header("Content-Length", str(len(body)))
                self.send_header("ETag", etag)
                self.send_header("Accept-Ranges", "bytes")
                self.end_headers()
                if first:
                    # drop the connection in the middle of the transfer
                    self.wfile.write(body[:CUT_AT])
                    self.wfile.flush()
                    self.connection.shutdown(socket.SHUT_RDWR)
                    self.close_connection = True
                    return
                self.wfile.write(body)

        class Quiet(http.server.ThreadingHTTPServer):
            def handle_error(self, request, client_address):
                pass  # dropped connections are part of the test

        self.httpd = Quiet(("127.0.0.1", 0), H)
        threading.Thread(target=self.httpd.serve_forever, daemon=True).start()
        self.base = f"http://127.0.0.1:{self.httpd.server_address[1]}"

    def close(self):
        self.httpd.shutdown()


@pytest.fixture(autouse=True)
def no_proxy(monkeypatch):
    for k in ("http_proxy", "HTTP_PROXY", "https_proxy", "HTTPS_PROXY", "all_proxy", "ALL_PROXY"):
        monkeypatch.delenv(k, raising=False)
    monkeypatch.setenv("NO_PROXY", "127.0.0.1")
    monkeypatch.setenv("no_proxy", "127.0.0.1")


def _sam_records(path):
    with open(path) as fh:
        return [l for l in fh if not l.startswith("@")]


def _md5(path):
    return hashlib.md5(open(path, "rb").read()).hexdigest()


@pytest.fixture(scope="module")
def reference_sam(data):
    idx = sralign.Index(str(data / "g.sri"))
    out = str(data / "local_reference.sam")
    sralign.align(idx, [{"type": "single", "r1": str(data / "pe_1.fastq.gz")}], out, format="sam", progress=False)
    return _sam_records(out)


@pytest.mark.parametrize("mode", ["ok", "shift", "no-range", "wrong-start"])
def test_recovers_identical_data(data, reference_sam, mode, tmp_path):
    assert os.path.getsize(data / "pe_1.fastq.gz") > CUT_AT + 20_000
    srv = FaultyServer(str(data), mode)
    try:
        idx = sralign.Index(str(data / "g.sri"))
        out = str(tmp_path / "out.sam")
        sralign.align(idx, [{"type": "single", "r1": f"{srv.base}/pe_1.fastq.gz", "md5_1": _md5(data / "pe_1.fastq.gz")}],
                      out, format="sam", progress=False)
    finally:
        srv.close()
    assert len(srv.requests) >= 2, "the connection was never resumed"
    if mode != "no-range":
        # the resume must be a ranged request starting 256 KiB before the cut
        assert srv.requests[1] == f"bytes={CUT_AT - 256 * 1024}-", srv.requests
    if mode in ("shift", "wrong-start"):
        assert srv.requests[2] is None, "a full re-download was expected after the bad resume"
    assert _sam_records(out) == reference_sam


@pytest.mark.parametrize("mode", ["shift-all", "new-etag"])
def test_fails_loudly_instead_of_corrupting(data, mode, tmp_path):
    srv = FaultyServer(str(data), mode)
    try:
        idx = sralign.Index(str(data / "g.sri"))
        with pytest.raises(RuntimeError) as e:
            sralign.align(idx, [{"type": "single", "r1": f"{srv.base}/pe_1.fastq.gz"}], str(tmp_path / "out.sam"),
                          format="sam", progress=False)
    finally:
        srv.close()
    msg = str(e.value)
    assert ("different data" in msg) or ("changed on the server" in msg), msg


def test_md5_mismatch_is_an_error(data, tmp_path):
    srv = FaultyServer(str(data), "ok")
    try:
        idx = sralign.Index(str(data / "g.sri"))
        with pytest.raises(RuntimeError, match="MD5 mismatch"):
            sralign.align(idx, [{"type": "single", "r1": f"{srv.base}/pe_1.fastq.gz", "md5_1": "0" * 32}],
                          str(tmp_path / "out.sam"), format="sam", progress=False)
    finally:
        srv.close()
