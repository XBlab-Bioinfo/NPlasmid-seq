"""The gzip level changes file size and speed, never read calls or content."""

from __future__ import annotations

import gzip
import json
from pathlib import Path

import pytest

from nplasmid.cli import main
from nplasmid.io.fastq import FastqWriter, Read, write_fastq


def _gunzip(path: Path) -> bytes:
    with gzip.open(path, "rb") as fh:
        return fh.read()


def test_gzip_level_cli_equivalence(tmp_path: Path) -> None:
    left = "ACGTTGCAACGTTGCAACGT"
    right = "GGCCTTAAGGCCTTAAGGCC"
    seq = left + "G" * 120 + right
    fq = tmp_path / "reads.fastq"
    fq.write_text("".join(f"@r{i}\n{seq}\n+\n{'I' * len(seq)}\n" for i in range(30)))
    manifest = tmp_path / "manifest.tsv"
    manifest.write_text("sample_id\tleft_signature\tright_signature\n" + f"S1\t{left}\t{right}\n")
    output = {}
    for level in (1, 6, 9):
        outdir = tmp_path / f"gzip{level}"
        rc = main(["demux", "--fastq", str(fq), "--manifest", str(manifest),
                   "--outdir", str(outdir), "--gzip-level", str(level)])
        assert rc == 0
        man = json.loads((outdir / "run_manifest.json").read_text())
        assert man["parameters"]["gzip_level"] == level
        output[level] = (
            (outdir / "read_assignments.tsv").read_bytes(),
            (outdir / "demux_summary.tsv").read_bytes(),
            _gunzip(outdir / "per_sample" / "S1.fastq.gz"),
            man["outputs"]["per_sample_fastq"]["S1"]["content_sha256"],
        )
    assert output[1] == output[6] == output[9]
    assert b"@r0\n" in output[6][2]


def test_gzip_level_rejects_out_of_range(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="gzip_level"):
        FastqWriter(tmp_path / "x.fastq.gz", gzip_level=10)
    with pytest.raises(SystemExit):
        main(["demux", "--fastq", "x.fastq", "--manifest", "x.tsv",
              "--outdir", str(tmp_path / "out"), "--gzip-level", "10"])


def test_writer_default_level_is_6_everywhere(tmp_path: Path) -> None:
    """The API default must match the CLI default, so no caller falls back to 9."""
    assert FastqWriter(tmp_path / "a.fastq.gz").gzip_level == 6
    reads = [Read(rid=f"r{i}", seq="ACGT" * 50, qual="I" * 200, header=f"@r{i}")
             for i in range(200)]
    write_fastq(tmp_path / "b.fastq.gz", reads)
    with FastqWriter(tmp_path / "c.fastq.gz", gzip_level=6) as w:
        w.write_all(reads)
    assert (tmp_path / "b.fastq.gz").read_bytes() == (tmp_path / "c.fastq.gz").read_bytes()


def test_gzip_output_is_byte_reproducible(tmp_path: Path) -> None:
    """mtime=0 in the gzip header: two runs give identical compressed bytes."""
    reads = [Read(rid=f"r{i}", seq="ACGT" * 25, qual="I" * 100, header=f"@r{i} d")
             for i in range(50)]
    write_fastq(tmp_path / "1.fastq.gz", reads)
    write_fastq(tmp_path / "2.fastq.gz", reads)
    assert (tmp_path / "1.fastq.gz").read_bytes() == (tmp_path / "2.fastq.gz").read_bytes()


def test_line_endings_are_lf(tmp_path: Path) -> None:
    reads = [Read(rid="r1", seq="ACGT", qual="IIII", header="@r1")]
    write_fastq(tmp_path / "x.fastq", reads)
    assert b"\r" not in (tmp_path / "x.fastq").read_bytes()
