"""Shared fixtures: a small simulated genome, reads and index."""
import os
import subprocess
import sys

import pytest

import sralign

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SIM = os.path.join(ROOT, "scripts", "simulate.py")


@pytest.fixture(scope="session")
def data(tmp_path_factory):
    d = tmp_path_factory.mktemp("sralign")
    subprocess.check_call([sys.executable, SIM, "genome", "--size", "1000000", "--chroms", "2", "-o", str(d / "g.fa")])
    subprocess.check_call([sys.executable, SIM, "reads", "-r", str(d / "g.fa"), "-n", "3000", "-o", str(d / "se")])
    subprocess.check_call([sys.executable, SIM, "reads", "-r", str(d / "g.fa"), "-n", "3000", "--paired", "-o", str(d / "pe")])
    sralign.build_index(str(d / "g.fa"), str(d / "g.sri"))
    return d
