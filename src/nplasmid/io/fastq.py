"""Strict FASTQ reading and writing.

This is the single FASTQ implementation in the package; every stage reads
and writes FASTQ through it, so malformed input is handled the same way
everywhere.

What "strict" means here
------------------------
A record is accepted only if all four lines are present, the header starts
with ``@``, the third line starts with ``+``, and ``len(seq) == len(qual)``.
Anything else raises :class:`FastqFormatError` with the record ordinal and the
file name, rather than letting a truncated record into a count.
"""

from __future__ import annotations

import contextlib
import gzip
import hashlib
import io
import os
from collections.abc import Iterable, Iterator
from dataclasses import dataclass
from pathlib import Path
from typing import IO


class FastqFormatError(ValueError):
    """Raised when a FASTQ record is malformed."""


@dataclass(frozen=True, slots=True)
class Read:
    """One FASTQ record.

    ``rid`` is the read identifier with ``@`` stripped and any description
    after the first whitespace removed, which is the identifier minimap2 and
    samtools will use.  ``header`` keeps the original line so a record can be
    written back unchanged.
    """

    rid: str
    seq: str
    qual: str
    header: str

    def __post_init__(self) -> None:
        if len(self.seq) != len(self.qual):
            raise FastqFormatError(
                f"sequence/quality length mismatch for read {self.rid!r}: "
                f"{len(self.seq)} vs {len(self.qual)}"
            )

    @property
    def length(self) -> int:
        return len(self.seq)

    def mean_q_phred(self) -> float:
        """Arithmetic mean of per-base Phred scores.

        This is **not** the per-read quality that the ONT basecaller reports.
        Use :meth:`mean_q_ont` for that.  Both are provided because the lab's
        earlier analyses used this one; which is used is recorded in the run
        manifest.
        """
        if not self.qual:
            return float("nan")
        # sum() over the encoded bytes runs in C; the equivalent generator
        # over ord(c) dominated the demultiplexer's runtime on multi-kilobase
        # reads, where it is executed once per read over the whole string.
        return sum(self.qual.encode("ascii", "ignore")) / len(self.qual) - 33.0

    def mean_q_ont(self) -> float:
        """Per-read quality the way ONT defines it.

        ``-10 * log10(mean(10 ** (-q/10)))``.  By Jensen's inequality this is
        always <= :meth:`mean_q_phred`, so a ``Q >= 10`` gate applied to the
        arithmetic mean admits reads whose ONT quality is below 10.
        """
        import math

        if not self.qual:
            return float("nan")
        p = sum(10.0 ** (-(ord(c) - 33) / 10.0) for c in self.qual) / len(self.qual)
        if p <= 0:
            return float("inf")
        return -10.0 * math.log10(p)

    def to_text(self) -> str:
        return f"{self.header}\n{self.seq}\n+\n{self.qual}\n"


def open_text(path: str | Path, mode: str = "rt") -> IO[str]:
    """Open a plain or gzipped text file, chosen by suffix."""
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, mode, encoding="utf-8")  # type: ignore[return-value]
    return open(path, mode, encoding="utf-8")


def read_fastq(path: str | Path, *, require_unique_ids: bool = True) -> Iterator[Read]:
    """Yield :class:`Read` records from ``path``.

    Parameters
    ----------
    require_unique_ids:
        Raise on a duplicate read identifier.  Duplicate identifiers silently
        overwrite each other in any dict-keyed downstream step, so the default
        is to refuse them rather than to pick a winner.
    """
    path = Path(path)
    seen: set[str] | None = set() if require_unique_ids else None
    n = 0
    with open_text(path) as fh:
        while True:
            header = fh.readline()
            if not header:
                break
            if header.strip() == "":
                continue
            n += 1
            seq = fh.readline()
            plus = fh.readline()
            qual = fh.readline()
            if not (seq and plus and qual):
                raise FastqFormatError(f"truncated FASTQ at record {n} of {path}")
            header = header.rstrip("\r\n")
            seq = seq.rstrip("\r\n")
            qual = qual.rstrip("\r\n")
            if not header.startswith("@"):
                raise FastqFormatError(
                    f"record {n} of {path}: header does not start with '@': {header[:40]!r}"
                )
            if not plus.startswith("+"):
                raise FastqFormatError(
                    f"record {n} of {path}: third line does not start with '+'"
                )
            if len(seq) != len(qual):
                raise FastqFormatError(
                    f"record {n} of {path}: sequence/quality length mismatch "
                    f"({len(seq)} vs {len(qual)})"
                )
            rid = header[1:].split()[0] if len(header) > 1 else ""
            if not rid:
                raise FastqFormatError(f"record {n} of {path}: empty read identifier")
            if seen is not None:
                if rid in seen:
                    raise FastqFormatError(
                        f"duplicate read identifier {rid!r} at record {n} of {path}"
                    )
                seen.add(rid)
            yield Read(rid=rid, seq=seq, qual=qual, header=header)


def count_reads(path: str | Path) -> int:
    """Count records by parsing them.

    Counting lines and dividing by four would report a plausible number for a
    file that is truncated mid-record; parsing does not.
    """
    return sum(1 for _ in read_fastq(path, require_unique_ids=False))


class FastqWriter:
    """Writes records and counts what it actually wrote.

    The count is taken from this object, never from the length of the input
    list.

    Output is reproducible byte for byte on every platform:

    * line endings are always ``\\n`` (text mode on Windows would otherwise
      write ``\\r\\n``);
    * gzip members are written with ``mtime=0``, so two runs of the same input
      give identical ``.fastq.gz`` bytes for a given zlib build;
    * :attr:`content_sha256` is the SHA-256 of the *decompressed* text, which
      is identical across compression levels and zlib versions and is what
      the run manifest records.

    ``gzip_level`` defaults to 6.  Python's own default is 9, which on a full
    pooled run costs well over twice the wall time for a few percent smaller
    files.
    """

    def __init__(
        self, path: str | Path, *, gzipped: bool | None = None, gzip_level: int = 6
    ) -> None:
        if not 0 <= gzip_level <= 9:
            raise ValueError("gzip_level must be between 0 and 9")
        self.gzip_level = gzip_level
        self.path = Path(path)
        if gzipped is None:
            gzipped = self.path.suffix == ".gz"
        self._gzipped = gzipped
        self._fh: IO[str] | None = None
        self._raw: IO[bytes] | None = None
        self._sha = hashlib.sha256()
        self.n_written = 0

    @property
    def content_sha256(self) -> str:
        """SHA-256 of the uncompressed FASTQ text written so far."""
        return self._sha.hexdigest()

    def __enter__(self) -> FastqWriter:
        self.path.parent.mkdir(parents=True, exist_ok=True)
        if self._gzipped:
            self._raw = open(self.path, "wb")
            gz = gzip.GzipFile(
                filename="", mode="wb", compresslevel=self.gzip_level,
                fileobj=self._raw, mtime=0,
            )
            self._fh = io.TextIOWrapper(gz, encoding="utf-8", newline="\n")
        else:
            self._fh = open(self.path, "w", encoding="utf-8", newline="\n")
        return self

    def write(self, read: Read) -> None:
        assert self._fh is not None, "FastqWriter used outside its context manager"
        text = read.to_text()
        self._fh.write(text)
        self._sha.update(text.encode("utf-8"))
        self.n_written += 1

    def write_all(self, reads: Iterable[Read]) -> int:
        for r in reads:
            self.write(r)
        return self.n_written

    def __exit__(self, *exc: object) -> None:
        if self._fh is not None:
            self._fh.flush()
            if self._raw is None:  # plain text: sync the file we wrote
                with contextlib.suppress(OSError, ValueError, io.UnsupportedOperation):
                    os.fsync(self._fh.fileno())
            self._fh.close()  # for gzip this writes the trailer; fileobj stays open
            self._fh = None
        if self._raw is not None:
            self._raw.flush()
            with contextlib.suppress(OSError, ValueError, io.UnsupportedOperation):
                os.fsync(self._raw.fileno())
            self._raw.close()
            self._raw = None


def write_fastq(path: str | Path, reads: Iterable[Read], *, gzip_level: int = 6) -> int:
    """Write ``reads`` to ``path`` and return the number of records written."""
    with FastqWriter(path, gzip_level=gzip_level) as w:
        return w.write_all(reads)
