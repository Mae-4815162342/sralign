"""sralign: stream reads from SRA/ENA and align them on the fly.

Python API::

    import sralign
    sralign.build_index("genome.fa.gz", "genome.sri")
    idx = sralign.Index("genome.sri")
    runs = sralign.resolve("SRX000001")          # ENA lookup: runs, layout, URLs
    report = sralign.align(idx, [{"type": "paired", "r1": url1, "r2": url2, "rg": "SRR1"}],
                           "SRR1.bam")
    print(report["summary"])
"""
from ._sralign import (  # noqa: F401
    Index,
    __version__,
    align,
    build_index,
    cuda_compiled,
    gpu_probe,
    resolve,
    set_verbosity,
)

__all__ = ["Index", "align", "build_index", "resolve", "gpu_probe", "cuda_compiled", "set_verbosity", "__version__"]
