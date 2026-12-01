"""Class-specific sequence classification of addressed reads.

Demultiplexing says *which address* a read came from.  Classification says
*which sequence* it actually is, by aligning the read against a FASTA of
class-diagnostic regions and asking which classes have qualifying evidence.

Calling rule
------------
An alignment *qualifies* when ``aln_len >= min_aln``,
``identity >= min_identity`` and ``mapq >= min_mapq``.  Identity is
``matches / aln_len`` taken from PAF columns 10 and 11 (residue matches over
alignment block length, gaps included; BLAST-style identity, not the
gap-compressed ``de:f`` tag).  Then, per read:

    exactly one class with a qualifying alignment  -> that class
    no class with a qualifying alignment           -> ambiguous_none
    two or more classes with qualifying alignments -> ambiguous_multi

``ambiguous_*`` reads are reported separately and are never counted as
misclassifications.

Thresholds are applied to every alignment *before* the best alignment of each
class is chosen (filter, then rank).  Choosing the best alignment first and
thresholding only that one (rank, then filter; the order used by the lab's
classifier v1.0.1) lets a long low-identity alignment hide a shorter
qualifying one from the same class.  For every read, the classes for which
the two orders would differ are written to ``read_evidence.tsv``
(``classes_masked_by_rank_then_filter``) and counted in ``call_summary.tsv``
(``n_reads_with_masked_evidence``), so the two policies can be compared on
any dataset.

Equal-length mode
-----------------
With ``end_bases = n > 0`` only the first and last ``n`` bases of each read
are aligned, as two fragments named ``<read>__LEFT`` and ``<read>__RIGHT``;
reads shorter than ``2n`` are ``too_short``.  A read qualifies for a class if
either fragment does.
"""

from __future__ import annotations

import shutil
import subprocess
from collections import Counter
from collections.abc import Iterable, Iterator, Sequence
from dataclasses import dataclass, field
from pathlib import Path

TOO_SHORT = "too_short"
FRAGMENT_SUFFIXES = ("__LEFT", "__RIGHT")
AMBIGUOUS_NONE = "ambiguous_none"
AMBIGUOUS_MULTI = "ambiguous_multi"


class RegionFastaError(ValueError):
    """Raised when the class-diagnostic region FASTA cannot be interpreted."""


@dataclass(frozen=True, slots=True)
class Evidence:
    """One alignment of one read (or read fragment) to one diagnostic region."""

    region: str
    cls: str
    fragment: str
    matches: int
    aln_len: int
    mapq: int
    qstart: int
    qend: int
    tstart: int
    tend: int

    @property
    def identity(self) -> float:
        """PAF column 10 / column 11: residue matches over block length."""
        return self.matches / self.aln_len if self.aln_len else 0.0

    def rank(self) -> tuple[int, int, float, int]:
        return (self.matches, self.aln_len, self.identity, self.mapq)


@dataclass(frozen=True, slots=True)
class Thresholds:
    min_aln: int = 100
    min_identity: float = 0.95
    min_mapq: int = 0

    def __post_init__(self) -> None:
        if self.min_aln < 1:
            raise ValueError(f"min_aln must be >= 1, got {self.min_aln}")
        if not 0.0 < self.min_identity <= 1.0:
            raise ValueError(
                f"min_identity is a fraction in (0, 1], got {self.min_identity} "
                f"(use 0.95, not 95)"
            )
        if self.min_mapq < 0:
            raise ValueError(f"min_mapq must be >= 0, got {self.min_mapq}")

    def qualifies(self, ev: Evidence) -> bool:
        return (
            ev.aln_len >= self.min_aln
            and ev.identity >= self.min_identity
            and ev.mapq >= self.min_mapq
        )


@dataclass(slots=True)
class ReadCall:
    read_id: str
    call: str
    qualifying: list[str] = field(default_factory=list)
    best_qualifying: dict[str, Evidence] = field(default_factory=dict)
    best_overall: dict[str, Evidence] = field(default_factory=dict)
    masked_classes: list[str] = field(default_factory=list)


def parse_class_from_header(header: str) -> str:
    """Extract ``class=`` from a region FASTA header."""
    for token in header.replace("|", " ").split():
        if token.startswith("class="):
            label = token.split("=", 1)[1].strip()
            if label:
                return label
    raise RegionFastaError(f"cannot parse class= from region header: {header!r}")


def load_regions(regions_fa: str | Path) -> tuple[list[str], int, dict[str, str]]:
    """Return (ordered class labels, region count, target name -> class)."""
    classes: list[str] = []
    seen: set[str] = set()
    target_to_class: dict[str, str] = {}
    n = 0
    with open(regions_fa, encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith(">"):
                continue
            header = line[1:].strip()
            target = header.split()[0]
            label = parse_class_from_header(header)
            n += 1
            prev = target_to_class.get(target)
            if prev is not None and prev != label:
                raise RegionFastaError(
                    f"conflicting class labels for target {target!r}: {prev} vs {label}"
                )
            target_to_class[target] = label
            if label not in seen:
                seen.add(label)
                classes.append(label)
    if len(classes) < 2:
        raise RegionFastaError(f"need at least two classes in {regions_fa}; found {classes}")
    return classes, n, target_to_class


def call_read(
    evidences: Sequence[Evidence],
    classes: Sequence[str],
    thresholds: Thresholds,
    read_id: str = "",
) -> ReadCall:
    """Apply the calling rule to all evidence for one read.

    Filter first, rank afterwards.  ``masked_classes`` names the classes
    whose qualifying alignment a rank-then-filter order would have hidden;
    it is recorded so that the two orders can be compared on any dataset.
    """
    best_qual: dict[str, Evidence] = {}
    best_all: dict[str, Evidence] = {}
    for ev in evidences:
        if ev.cls not in best_all or ev.rank() > best_all[ev.cls].rank():
            best_all[ev.cls] = ev
        if thresholds.qualifies(ev) and (
            ev.cls not in best_qual or ev.rank() > best_qual[ev.cls].rank()
        ):
            best_qual[ev.cls] = ev

    qualifying = [c for c in classes if c in best_qual]
    masked = [
        c
        for c in qualifying
        if c in best_all and not thresholds.qualifies(best_all[c])
    ]

    if len(qualifying) == 1:
        call = qualifying[0]
    elif not qualifying:
        call = AMBIGUOUS_NONE
    else:
        call = AMBIGUOUS_MULTI

    return ReadCall(
        read_id=read_id,
        call=call,
        qualifying=qualifying,
        best_qualifying=best_qual,
        best_overall=best_all,
        masked_classes=masked,
    )


def parse_paf(
    lines: Iterable[str],
    target_to_class: dict[str, str],
    *,
    strip_fragment_suffix: tuple[str, str] | None = None,
) -> Iterator[tuple[str, Evidence]]:
    """Parse PAF records into (read_id, Evidence).

    Kept separate from any subprocess call so the calling logic can be tested
    without minimap2 installed.  Malformed records are counted by the caller
    rather than silently skipped.
    """
    for line in lines:
        line = line.rstrip("\n")
        if not line.strip():
            continue
        f = line.split("\t")
        if len(f) < 12:
            raise ValueError(f"PAF record has {len(f)} fields, expected >= 12: {line[:80]!r}")
        qname = f[0]
        fragment = "FULL"
        if strip_fragment_suffix:
            left, right = strip_fragment_suffix
            if qname.endswith(left):
                qname, fragment = qname[: -len(left)], "LEFT"
            elif qname.endswith(right):
                qname, fragment = qname[: -len(right)], "RIGHT"
        target = f[5]
        region = target.split("|", 1)[0]
        cls = target_to_class.get(target)
        if cls is None:
            cls = parse_class_from_header(target)
        yield qname, Evidence(
            region=region,
            cls=cls,
            fragment=fragment,
            matches=int(f[9]),
            aln_len=int(f[10]),
            mapq=int(f[11]),
            qstart=int(f[2]),
            qend=int(f[3]),
            tstart=int(f[7]),
            tend=int(f[8]),
        )


def minimap2_version() -> str | None:
    exe = shutil.which("minimap2")
    if not exe:
        return None
    try:
        out = subprocess.run(
            [exe, "--version"], capture_output=True, text=True, timeout=30, check=True
        )
        return out.stdout.strip()
    except (subprocess.SubprocessError, OSError):
        return None


def run_minimap2(
    regions: str | Path,
    query: str | Path,
    *,
    threads: int = 4,
    preset: str = "map-ont",
    secondary: bool = True,
    max_secondary: int = 20,
    log_path: str | Path | None = None,
) -> list[str]:
    """Align ``query`` to ``regions`` and return PAF lines.

    The preset is an argument, not a constant, and is recorded in the run
    manifest: use ``map-ont`` for Oxford Nanopore and ``map-pb`` / ``map-hifi``
    for PacBio reads.
    """
    exe = shutil.which("minimap2")
    if not exe:
        raise RuntimeError(
            "minimap2 not found in PATH. Install it, or use "
            "`nplasmid classify --paf <file>` to classify from a PAF produced "
            "elsewhere."
        )
    cmd = [
        exe,
        "-x",
        preset,
        "-t",
        str(threads),
        f"--secondary={'yes' if secondary else 'no'}",
        "-N",
        str(max_secondary),
        str(regions),
        str(query),
    ]
    log = open(log_path, "w", encoding="utf-8") if log_path else subprocess.DEVNULL  # noqa: SIM115
    try:
        proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=log, text=True, check=False)
    finally:
        if log_path:
            log.close()  # type: ignore[union-attr]
    if proc.returncode != 0:
        detail = f"; see {log_path}" if log_path else ""
        raise RuntimeError(f"minimap2 exited with status {proc.returncode}{detail}")
    return proc.stdout.splitlines()


@dataclass(slots=True)
class ClassifyResult:
    sample_uid: str
    classes: list[str]
    counts: Counter[str]
    total_reads: int
    eligible_reads: int
    n_masked_reads: int
    evidence_path: Path | None
    summary_path: Path | None

    @property
    def classified(self) -> int:
        return sum(self.counts[c] for c in self.classes)

    def assert_closure(self) -> None:
        """Input = too_short + sum(classes) + ambiguous_multi + ambiguous_none."""
        got = (
            self.counts[TOO_SHORT]
            + self.classified
            + self.counts[AMBIGUOUS_MULTI]
            + self.counts[AMBIGUOUS_NONE]
        )
        if got != self.total_reads:
            raise AssertionError(
                f"classification counts do not close: total={self.total_reads}, "
                f"too_short={self.counts[TOO_SHORT]}, "
                f"classified={self.classified}, "
                f"ambiguous_multi={self.counts[AMBIGUOUS_MULTI]}, "
                f"ambiguous_none={self.counts[AMBIGUOUS_NONE]}, sum={got}"
            )

    def fraction(self, cls: str, *, denominator: str = "classified") -> float | None:
        """Class fraction with an explicit denominator.

        Returns ``None`` (reported as ``NA``) when the denominator is zero,
        never ``0``.
        """
        den = {
            "classified": self.classified,
            "eligible": self.eligible_reads,
            "total": self.total_reads,
        }[denominator]
        if den == 0:
            return None
        return self.counts[cls] / den


def write_summary(
    path: str | Path,
    result: ClassifyResult,
    *,
    analysis_mode: str,
    end_bases: int,
) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    cols = [
        "sample_uid",
        "analysis_mode",
        "end_bases",
        "retained_bases",
        "total_reads",
        "eligible_reads",
        "too_short",
        *result.classes,
        "ambiguous_multi",
        "ambiguous_none",
        "classified_reads",
        "classified_pct_of_eligible",
        "n_reads_with_masked_evidence",
    ]
    pct = (
        f"{100 * result.classified / result.eligible_reads:.4f}"
        if result.eligible_reads
        else "NA"
    )
    row = [
        result.sample_uid,
        analysis_mode,
        str(end_bases),
        str(0 if end_bases <= 0 else 2 * end_bases),
        str(result.total_reads),
        str(result.eligible_reads),
        str(result.counts[TOO_SHORT]),
        *[str(result.counts[c]) for c in result.classes],
        str(result.counts[AMBIGUOUS_MULTI]),
        str(result.counts[AMBIGUOUS_NONE]),
        str(result.classified),
        pct,
        str(result.n_masked_reads),
    ]
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(cols) + "\n")
        fh.write("\t".join(row) + "\n")
