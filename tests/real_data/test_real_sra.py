"""End-to-end tests on YOUR data: a real SRA/ENA run and a real reference genome.

Just edit the two lines of the "EDIT HERE" block below (or use environment variables),
then run:

    pip install sralign pytest pysam          # + minimap2 / sra-tools, optional
    pytest tests/real_data -v

or, without touching the file:

    SRALIGN_TEST_ACCESSION=SRR390728 \\
    SRALIGN_TEST_REFERENCE=/data/GRCh38.fa.gz \\
    pytest tests/real_data -v

What is tested (only the first MAX_READS reads/pairs are downloaded):
  1. the genome is downloaded (if it is a URL) and indexed; the index is cached;
  2. the accession is resolved (runs, single/paired layout, FASTQ URLs);
  3. streaming alignment produces a valid BAM (header, @RG, number of records);
  4. the alignment rate exceeds MIN_ALIGNMENT_RATE;
  5. single-end / paired-end consistency (flags, mates, concordant pairs, TLEN);
     the library orientation and fragment size are printed (pytest -s);
  6. tags (AS, NM, MD, YT) and MAPQs are plausible;
  7. no FASTQ is written to disk;
  8. [if minimap2 is installed] positions agree with minimap2 on the same reads;
  9. [if sra-tools is installed] same layout and alignment rate through fastq-dump;
 10. [if a CUDA GPU is available] identical GPU / CPU results.

These tests need network access; they do not run in GitHub CI.
"""
import gzip
import json
import os
import re
import shutil
import subprocess
import sys
import urllib.request

import pytest

_missing = []
try:
    import pysam
except ImportError:
    _missing.append("pysam")
try:
    import sralign
except ImportError:
    _missing.append("sralign")
if _missing:
    pytest.fail(
        f"module(s) not found for {sys.executable}: {', '.join(_missing)}\n"
        f"  install them with this same Python:\n"
        f"    {sys.executable} -m pip install pysam pytest\n"
        f"    {sys.executable} -m pip install .        # from the repository root (builds sralign)\n"
        f"  then run: {sys.executable} -m pytest tests/real_data -v",
        pytrace=False,
    )

# ============================== EDIT HERE ===============================
# SRA/ENA accession: a run (SRR/ERR/DRR) or an experiment/sample/project
# (SRX, SRS, SRP, PRJNA...); in the latter case, the first run is tested.
SRA_ACCESSION = os.environ.get("SRALIGN_TEST_ACCESSION", "SRR2584863")

# Reference genome: local path or URL (http/https/ftp), plain FASTA or .gz.
REFERENCE = os.environ.get(
    "SRALIGN_TEST_REFERENCE",
    "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/017/985/GCA_000017985.1_ASM1798v1/"
    "GCA_000017985.1_ASM1798v1_genomic.fna.gz",
)
# ========================================================================

# Optional settings
MAX_READS = int(os.environ.get("SRALIGN_TEST_MAX_READS", "20000"))  # reads (SE) or pairs (PE)
MIN_ALIGNMENT_RATE = float(os.environ.get("SRALIGN_TEST_MIN_RATE", "0.80"))
MIN_PROPER_PAIR_RATE = float(os.environ.get("SRALIGN_TEST_MIN_PROPER", "0.70"))
MIN_AGREEMENT = float(os.environ.get("SRALIGN_TEST_MIN_AGREEMENT", "0.95"))
SOURCE = os.environ.get("SRALIGN_TEST_SOURCE", "auto")  # auto | ena | sra-tools
THREADS = int(os.environ.get("SRALIGN_TEST_THREADS", "0"))  # 0 = all cores
CACHE_DIR = os.path.expanduser(os.environ.get("SRALIGN_TEST_CACHE", "~/.cache/sralign-tests"))
ENA_BASE = os.environ.get("SRALIGN_TEST_ENA_BASE")  # internal use (mirror / offline tests)

pytestmark = pytest.mark.real_data


# ---------------------------------------------------------------- helpers

def _run(cmd, **kw):
    print("+", " ".join(cmd), file=sys.stderr)
    return subprocess.run(cmd, check=True, **kw)


def _download(url, dest):
    url = re.sub(r"^ftp://", "https://", url)
    tmp = dest + ".part"
    with urllib.request.urlopen(url) as r, open(tmp, "wb") as fh:
        shutil.copyfileobj(r, fh, length=1 << 20)
    os.replace(tmp, dest)


def _spot(name):
    """Read name without mate suffix (/1, /2, or .1/.2 after an SRA spot id)."""
    name = name.split()[0]
    name = re.sub(r"/[12]$", "", name)
    if name.count(".") >= 2:
        name = re.sub(r"\.[12]$", "", name)
    return name


def _head_fastq(url, n_records, dest):
    """Write the first n FASTQ records of a (gzipped) URL to dest, stopping the download early."""
    url = re.sub(r"^ftp://", "https://", url)
    with urllib.request.urlopen(url) as r:
        stream = gzip.GzipFile(fileobj=r) if url.endswith(".gz") else r
        with open(dest, "wb") as out:
            for i, line in enumerate(stream):
                if i >= 4 * n_records:
                    break
                out.write(line)


def _primary(bam):
    """{(spot, mate): (chrom, strand, start_with_softclip, mapq)} for mapped primary records."""
    res = {}
    with pysam.AlignmentFile(bam, "rb" if bam.endswith(".bam") else "r", check_sq=False) as fh:
        for r in fh:
            if r.is_secondary or r.is_supplementary or r.is_unmapped:
                continue
            start = r.reference_start
            cig = r.cigartuples or []
            if cig and cig[0][0] == 4:
                start -= cig[0][1]
            mate = 2 if r.is_read2 else 1
            res[(_spot(r.query_name), mate)] = (r.reference_name, r.is_reverse, start, r.mapping_quality)
    return res


def _align_cli(index, run, out, *extra):
    cmd = ["sralign", "align", "-q", "-x", index, "--sra", run, "--max-reads", str(MAX_READS),
           "--source", SOURCE, "-p", str(THREADS), "-o", out, "--metrics", out + ".json", *extra]
    if ENA_BASE:
        cmd += ["--ena-base", ENA_BASE]
    _run(cmd)
    with open(out + ".json") as fh:
        return json.load(fh)[0]


# ---------------------------------------------------------------- fixtures

@pytest.fixture(scope="session")
def reference():
    os.makedirs(CACHE_DIR, exist_ok=True)
    if re.match(r"^(https?|ftp)://", REFERENCE):
        dest = os.path.join(CACHE_DIR, os.path.basename(REFERENCE.split("?")[0]))
        if not os.path.exists(dest):
            _download(REFERENCE, dest)
        return dest
    assert os.path.exists(REFERENCE), f"reference genome not found: {REFERENCE}"
    return REFERENCE


@pytest.fixture(scope="session")
def index(reference):
    base = re.sub(r"\.(fa|fasta|fna)(\.gz)?$", "", os.path.basename(reference))
    path = os.path.join(CACHE_DIR, base + ".sri")
    if not os.path.exists(path) or os.path.getmtime(path) < os.path.getmtime(reference):
        sralign.build_index(reference, path)
    return path


@pytest.fixture(scope="session")
def runs():
    return sralign.resolve(SRA_ACCESSION, ENA_BASE)


@pytest.fixture(scope="session")
def run(runs):
    return runs[0]


@pytest.fixture(scope="session")
def workdir(tmp_path_factory):
    return tmp_path_factory.mktemp("sralign_real")


@pytest.fixture(scope="session")
def alignment(index, run, workdir):
    out = str(workdir / "align" / f"{run['run']}.bam")
    os.makedirs(os.path.dirname(out))
    report = _align_cli(index, run["run"], out)
    return out, report


@pytest.fixture(scope="session")
def records(alignment):
    with pysam.AlignmentFile(alignment[0], "rb") as fh:
        header = fh.header.to_dict()
        recs = [r for r in fh]
    return header, recs


# ---------------------------------------------------------------- tests

def test_reference_index(index):
    idx = sralign.Index(index)
    assert len(idx.names) >= 1
    assert all(n > 0 for n in idx.lengths)
    assert idx.k == 21 and idx.w == 11


def test_resolve_accession(runs):
    assert len(runs) >= 1, f"no run found for {SRA_ACCESSION}"
    for r in runs:
        assert r["layout"] in ("single", "paired")
        if SOURCE != "sra-tools":
            assert r["urls"], f"{r['run']}: no FASTQ at ENA (try SRALIGN_TEST_SOURCE=sra-tools)"
        if r["layout"] == "paired" and r["urls"]:
            assert len(r["urls"]) == 2


def test_bam_is_valid(alignment, records, index, run):
    out, report = alignment
    header, recs = records
    idx = sralign.Index(index)
    assert [sq["SN"] for sq in header["SQ"]] == idx.names
    assert [sq["LN"] for sq in header["SQ"]] == idx.lengths
    assert [rg["ID"] for rg in header.get("RG", [])] == [run["run"]]
    mates = 2 if run["layout"] == "paired" else 1
    assert 0 < len(recs) <= MAX_READS * mates
    if run.get("read_count") and run["read_count"] >= MAX_READS:
        assert len(recs) == MAX_READS * mates
    assert all(r.get_tag("RG") == run["run"] for r in recs[:1000])
    assert report["records"] == len(recs)


def test_alignment_rate(records):
    _, recs = records
    rate = sum(not r.is_unmapped for r in recs) / len(recs)
    print(f"alignment rate: {rate:.2%}")
    assert rate >= MIN_ALIGNMENT_RATE, f"alignment rate {rate:.2%} < {MIN_ALIGNMENT_RATE:.0%}"


def test_layout_consistency(records, run):
    _, recs = records
    if run["layout"] == "single":
        assert not any(r.is_paired for r in recs)
        assert all(r.get_tag("YT") == "UU" for r in recs)
        return
    assert all(r.is_paired for r in recs)
    assert len(recs) % 2 == 0
    _print_library_diagnostic(recs)
    both, proper = 0, 0
    for a, b in zip(recs[0::2], recs[1::2]):
        assert a.query_name == b.query_name, "mates must be consecutive"
        assert a.is_read1 and b.is_read2
        if not a.is_unmapped and not b.is_unmapped:
            both += 1
            if a.is_proper_pair:
                proper += 1
                assert b.is_proper_pair
                assert a.template_length == -b.template_length
                assert a.reference_name == b.reference_name
                assert a.get_tag("YT") == "CP"
    rate = proper / max(both, 1)
    print(f"concordant pairs: {rate:.2%} of aligned pairs")
    assert rate >= MIN_PROPER_PAIR_RATE


def _print_library_diagnostic(recs):
    """Orientation and fragment lengths of confidently placed pairs, to explain a low
    concordance rate (unusual orientation, very long fragments, chimeric library...)."""
    orient = {"FR": 0, "RF": 0, "FF": 0}
    frags = []
    for a, b in zip(recs[0::2], recs[1::2]):
        if a.is_unmapped or b.is_unmapped or a.mapping_quality < 10 or b.mapping_quality < 10:
            continue
        if a.reference_name != b.reference_name:
            continue
        if a.is_reverse == b.is_reverse:
            orient["FF"] += 1
        else:
            plus, minus = (a, b) if not a.is_reverse else (b, a)
            orient["FR" if plus.reference_start <= minus.reference_start else "RF"] += 1
        frags.append(max(a.reference_end, b.reference_end) - min(a.reference_start, b.reference_start))
    if frags:
        frags.sort()
        q = lambda f: frags[int((len(frags) - 1) * f)]
        print(f"MAPQ>=10 pairs on the same chromosome: {len(frags)}; orientations {orient}; "
              f"median fragment {q(0.5)} bp (Q1 {q(0.25)}, Q3 {q(0.75)}, P95 {q(0.95)})")


def test_tags_and_mapq(records):
    _, recs = records
    mapped = [r for r in recs if not r.is_unmapped]
    assert mapped
    for r in mapped[:5000]:
        assert r.has_tag("AS") and r.has_tag("NM") and r.has_tag("MD") and r.has_tag("YT")
        assert 0 <= r.mapping_quality <= 44
        assert r.cigartuples and r.query_alignment_length > 0
        assert r.get_tag("NM") >= 0
        if r.has_tag("XS"):
            assert r.get_tag("XS") <= r.get_tag("AS") or r.is_paired
    q10 = sum(r.mapping_quality >= 10 for r in mapped) / len(mapped)
    print(f"MAPQ >= 10: {q10:.2%} of aligned reads")


def test_no_fastq_written(alignment):
    out, _ = alignment
    files = sorted(os.listdir(os.path.dirname(out)))
    assert files == sorted([os.path.basename(out), os.path.basename(out) + ".json"]), files


@pytest.mark.skipif(shutil.which("minimap2") is None, reason="minimap2 not installed")
def test_agreement_with_minimap2(alignment, run, reference, workdir):
    if not run["urls"]:
        pytest.skip("no FASTQ URL at ENA for this run")
    d = workdir / "minimap2"
    d.mkdir(exist_ok=True)
    fqs = []
    for i, url in enumerate(run["urls"][:2]):
        fq = str(d / f"r{i + 1}.fastq")
        _head_fastq(url, MAX_READS, fq)
        fqs.append(fq)
    sam = str(d / "mm2.sam")
    with open(sam, "w") as out:
        _run(["minimap2", "-ax", "sr", "-t", str(max(THREADS, 2)), reference, *fqs], stdout=out, stderr=subprocess.DEVNULL)
    ours, theirs = _primary(alignment[0]), _primary(sam)
    common = [k for k in ours if k in theirs and ours[k][3] >= 10 and theirs[k][3] >= 10]
    assert len(common) > 0.3 * len(ours), "too few reads confidently aligned by both tools"
    agree = sum(
        ours[k][0] == theirs[k][0] and ours[k][1] == theirs[k][1] and abs(ours[k][2] - theirs[k][2]) <= 20
        for k in common
    )
    rate = agree / len(common)
    print(f"agreement with minimap2: {rate:.2%} over {len(common)} reads (MAPQ >= 10 on both sides)")
    assert rate >= MIN_AGREEMENT


@pytest.mark.skipif(shutil.which("fastq-dump") is None, reason="sra-tools (fastq-dump) not installed")
def test_sra_tools_source(index, run, workdir, records):
    if not re.match(r"^[SED]RR\d+$", run["run"]):
        pytest.skip("not an NCBI run")
    # first check that sra-tools itself can reach NCBI from this machine
    probe = subprocess.run(["fastq-dump", "-X", "1", "--stdout", run["run"]], capture_output=True, text=True, timeout=300)
    if probe.returncode != 0 or not probe.stdout.startswith("@"):
        msg = (probe.stderr or probe.stdout).strip().splitlines()
        pytest.skip(
            "fastq-dump cannot fetch this run from this machine "
            f"({msg[-1] if msg else 'code ' + str(probe.returncode)}): update sra-tools (>= 3.0) "
            "or check network access to NCBI (vdb-config --interactive)"
        )
    out = str(workdir / "sratools" / "out.bam")
    os.makedirs(os.path.dirname(out))
    cmd = ["sralign", "align", "-q", "-x", index, "--sra", run["run"], "--source", "sra-tools",
           "--max-reads", str(min(MAX_READS, 5000)), "-p", str(THREADS), "-o", out]
    _run(cmd)
    with pysam.AlignmentFile(out, "rb") as fh:
        recs = list(fh)
    assert recs
    assert any(r.is_paired for r in recs) == (run["layout"] == "paired"), "detected layout differs from ENA"
    rate = sum(not r.is_unmapped for r in recs) / len(recs)
    _, ena_recs = records
    ena_rate = sum(not r.is_unmapped for r in ena_recs) / len(ena_recs)
    assert abs(rate - ena_rate) < 0.05


def test_gpu_matches_cpu(index, run, workdir, alignment):
    ok, msg = sralign.gpu_probe(sralign.Index(index))
    if not ok:
        pytest.skip(f"no CUDA GPU: {msg}")
    out = str(workdir / "gpu" / "out.bam")
    os.makedirs(os.path.dirname(out))
    report = _align_cli(index, run["run"], out, "--gpu", "on")
    assert report["backend"].startswith("CUDA")
    cpu, gpu = _primary(alignment[0]), _primary(out)
    same = sum(gpu.get(k, (None,))[:3] == v[:3] for k, v in cpu.items())
    assert same >= 0.999 * len(cpu)
