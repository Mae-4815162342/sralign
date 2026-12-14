# Changelog

## 0.2.4

### Fixed
- **Corrupted data after a bad resume.** When a server dropped the connection and then resumed at the wrong offset (announcing the right one), the bytes appended after the resume were not the continuation of the file. sralign then failed later on, with a gzip or FASTQ error, and could not recover. The HTTP streamer now verifies every resume:
  - it compares the last 256 KiB already received with the server's new answer, and re-downloads from the start on mismatch;
  - it validates `Content-Range`, the total size and the ETag (`If-Range`);
  - it requests raw bytes only.
- **Integrity check at the end of each file.** The total size is checked, along with the MD5 published by ENA (now returned by `sralign resolve` / `sralign.resolve()` in a `md5` field and passed automatically for `--sra` inputs). The Python API accepts `md5_1` / `md5_2` in input dicts.
- Resumes are logged with a `[stream]` prefix and the result of the overlap check.

### Tests
- `tests/python/test_stream_resume.py`: a faulty HTTP server drops the connection mid-file, then resumes with shifted data, a wrong start offset, without honouring `Range`, with data that stays wrong, or with a changed file. sralign must produce exactly the same alignments as from the local file, or stop with an explicit error.

## 0.2.0
- Minimap2-style seeding and chaining (minimizer index), replacing the bowtie2-style FM-index of 0.1.
- Paired-end library model (orientation, fragment range) inferred from the data.
- `--max-reads`, `--read-group`, `--sample`; `scripts/align_local.py`, `scripts/align_remote.py`; real-data test suite; PyPI release workflow.
