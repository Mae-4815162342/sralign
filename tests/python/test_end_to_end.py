"""End-to-end tests: simulate a genome and reads, index, align (SE, PE, HTTP streaming)."""
import functools
import http.server
import os
import subprocess
import sys
import threading

import pytest

import sralign

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
from evaluate import evaluate  # noqa: E402

SIM = os.path.join(ROOT, "scripts", "simulate.py")


@pytest.fixture(scope="module")
def data(tmp_path_factory):
    d = tmp_path_factory.mktemp("sralign")
    subprocess.check_call([sys.executable, SIM, "genome", "--size", "1000000", "--chroms", "2", "-o", str(d / "g.fa")])
    subprocess.check_call([sys.executable, SIM, "reads", "-r", str(d / "g.fa"), "-n", "3000", "-o", str(d / "se")])
    subprocess.check_call([sys.executable, SIM, "reads", "-r", str(d / "g.fa"), "-n", "3000", "--paired", "-o", str(d / "pe")])
    sralign.build_index(str(d / "g.fa"), str(d / "g.sri"))
    return d


def test_index(data):
    idx = sralign.Index(str(data / "g.sri"))
    assert idx.names == ["chr1", "chr2"]
    assert sum(idx.lengths) == 1000000


def test_single_end(data):
    idx = sralign.Index(str(data / "g.sri"))
    rep = sralign.align(idx, [{"type": "single", "r1": str(data / "se.fastq.gz")}], str(data / "se.bam"), progress=False)
    assert rep["reads"] == 3000
    ev = evaluate(str(data / "se.bam"))
    assert ev["sensitivity"] > 0.9
    assert ev["q10_precision"] > 0.99


@pytest.mark.parametrize("gpu", ["off", "emulate"])
def test_paired_end(data, gpu):
    idx = sralign.Index(str(data / "g.sri"))
    out = str(data / f"pe_{gpu}.bam")
    rep = sralign.align(idx, [{"type": "paired", "r1": str(data / "pe_1.fastq.gz"), "r2": str(data / "pe_2.fastq.gz"), "rg": "S1"}],
                        out, progress=False, gpu=gpu)
    assert rep["pairs"] == 3000
    ev = evaluate(out)
    assert ev["reads"] == 6000
    assert ev["sensitivity"] > 0.9
    assert ev["q10_precision"] > 0.99


def test_http_streaming_and_cli(data):
    handler = functools.partial(http.server.SimpleHTTPRequestHandler, directory=str(data))
    srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), handler)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{srv.server_address[1]}"
    env = dict(os.environ, NO_PROXY="127.0.0.1", no_proxy="127.0.0.1")
    for k in ("http_proxy", "HTTP_PROXY", "https_proxy", "HTTPS_PROXY"):
        env.pop(k, None)
    out = str(data / "http.sam")
    subprocess.check_call(["sralign", "align", "-q", "-x", str(data / "g.sri"), "-1", f"{base}/pe_1.fastq.gz",
                           "-2", f"{base}/pe_2.fastq.gz", "-o", out], env=env)
    srv.shutdown()
    ev = evaluate(out)
    assert ev["reads"] == 6000 and ev["sensitivity"] > 0.9
