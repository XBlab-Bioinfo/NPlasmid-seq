"""Sample manifest and run configuration.

Sample identity comes from a manifest file, never from a pattern matched
against file names, so any identifier is supported.  Per-sample parameters
live on :class:`SampleSpec` and are passed as arguments; nothing is carried
over from one sample to the next.

Because ``sample_id`` becomes an output file name, it is checked on load:
path separators, ``..``, characters that Windows forbids in file names, and
two identifiers that differ only in letter case (which would overwrite each
other on macOS and Windows) are all rejected.
"""

from __future__ import annotations

import csv
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Literal

import yaml

_DNA = re.compile(r"^[ACGTN]+$")
_BAD_ID_CHARS = re.compile(r'[\\/<>:"|?*\x00-\x1f]')


def check_sample_id(sid: str) -> None:
    """Refuse identifiers that cannot be used safely as a file name."""
    if sid in (".", "..") or ".." in sid or _BAD_ID_CHARS.search(sid) or sid != sid.strip():
        raise ManifestError(
            f"sample_id {sid!r} cannot be used as a file name; use letters, digits, "
            f"'-', '_' or '.', with no path separators"
        )

AbsentProbePolicy = Literal["error", "skip_sample", "require_other_end"]


class ManifestError(ValueError):
    """Raised when a sample manifest is missing, malformed or inconsistent."""


def normalise_sequence(seq: str | None, *, field_name: str, sample_id: str) -> str | None:
    """Upper-case and strip a DNA string, and refuse anything that is not DNA.

    The legacy ``reform_seq`` stripped whitespace and upper-cased but did not
    validate the alphabet, and the probes it produced were then passed to
    ``re.search`` as *patterns*.  A stray ``.`` from a spreadsheet cell became
    a wildcard that matches any base; a stray ``[`` raised an opaque regex
    error hundreds of lines later.  Probes in this package are matched
    literally (``str.find``), and are validated here regardless.
    """
    if seq is None:
        return None
    cleaned = "".join(str(seq).split()).upper()
    if not cleaned:
        return None
    if not _DNA.match(cleaned):
        bad = sorted({c for c in cleaned if c not in "ACGTN"})
        raise ManifestError(
            f"sample {sample_id!r}: field {field_name!r} contains non-DNA "
            f"characters {bad!r}. Expected only A, C, G, T, N."
        )
    return cleaned


@dataclass(frozen=True, slots=True)
class SampleSpec:
    """Everything the demultiplexer needs to know about one sample.

    ``left_signature`` / ``right_signature`` are the terminal sequences
    created by the programmed Cas9-RNP cut.  The scan window of an end is how
    far into that end of a read its probes are searched.  It is per sample:
    ``left_scan_window`` / ``right_scan_window`` from the manifest if given,
    otherwise the run-wide default (``--terminal-scan``), but never less than
    the signature itself, so a signature longer than the default is always
    searched in full.  A default wider than the signature tolerates extra
    bases (adapter remnants) before the cut site.
    """

    sample_id: str
    left_signature: str | None = None
    right_signature: str | None = None
    reference_id: str | None = None
    left_scan_window: int | None = None
    right_scan_window: int | None = None
    expected_class: str | None = None
    attributes: dict[str, str] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if not self.sample_id or not self.sample_id.strip():
            raise ManifestError("sample_id must be a non-empty string")
        if self.left_signature is None and self.right_signature is None:
            raise ManifestError(
                f"sample {self.sample_id!r}: at least one of left_signature / "
                f"right_signature must be given. A sample with neither cannot "
                f"be addressed and would otherwise match every read."
            )

    def window(self, end: Literal["left", "right"], default: int) -> int:
        explicit = self.left_scan_window if end == "left" else self.right_scan_window
        if explicit is not None:
            return explicit
        sig = self.left_signature if end == "left" else self.right_signature
        return max(default, len(sig)) if sig else default

    def window_source(self, end: Literal["left", "right"]) -> str:
        explicit = self.left_scan_window if end == "left" else self.right_scan_window
        return "manifest" if explicit is not None else "default"


@dataclass(frozen=True, slots=True)
class DemuxParams:
    """Parameters that apply to a whole demultiplexing run.

    Every one of these appears in the run manifest.  None of them is a module
    level global that has to be edited in the source, which is how
    ``main.search_seq`` worked.
    """

    probe_len: int = 20
    probe_step: int = 7
    min_probe_hits: int = 1
    default_scan_window: int = 50
    min_mean_q: float = 10.0
    quality_definition: Literal["arithmetic_phred", "ont"] = "arithmetic_phred"
    require_both_ends: bool = True
    absent_probe_policy: AbsentProbePolicy = "require_other_end"

    def __post_init__(self) -> None:
        if self.probe_len <= 0:
            raise ValueError("probe_len must be positive")
        if self.probe_step <= 0:
            raise ValueError("probe_step must be positive")
        if self.min_probe_hits <= 0:
            raise ValueError("min_probe_hits must be positive")
        if self.default_scan_window < self.probe_len:
            raise ValueError(
                f"default_scan_window ({self.default_scan_window}) is smaller than "
                f"probe_len ({self.probe_len}); no probe could ever be found"
            )

    def to_dict(self) -> dict[str, Any]:
        return {
            "probe_len": self.probe_len,
            "probe_step": self.probe_step,
            "min_probe_hits": self.min_probe_hits,
            "default_scan_window": self.default_scan_window,
            "min_mean_q": self.min_mean_q,
            "quality_definition": self.quality_definition,
            "require_both_ends": self.require_both_ends,
            "absent_probe_policy": self.absent_probe_policy,
        }


def _row_get(row: dict[str, str], *names: str) -> str | None:
    for n in names:
        if n in row and str(row[n]).strip() not in ("", "NA", "None"):
            return str(row[n]).strip()
    return None


def load_manifest(path: str | Path) -> list[SampleSpec]:
    """Load a sample manifest from TSV, CSV or YAML.

    Required column: ``sample_id``.  Recognised optional columns:
    ``left_signature``, ``right_signature``, ``reference_id``,
    ``left_scan_window``, ``right_scan_window``, ``expected_class``.  Any
    other column is kept verbatim in :attr:`SampleSpec.attributes` so that
    pool, replicate and input-fraction metadata travel with the sample
    instead of being re-derived from a file name later.
    """
    path = Path(path)
    if not path.exists():
        raise ManifestError(f"manifest not found: {path}")

    rows: list[dict[str, str]]
    if path.suffix.lower() in (".yaml", ".yml"):
        with open(path, encoding="utf-8") as fh:
            doc = yaml.safe_load(fh)
        if isinstance(doc, dict):
            doc = [{"sample_id": k, **(v or {})} for k, v in doc.items()]
        if not isinstance(doc, list):
            raise ManifestError(f"{path}: YAML manifest must be a list or a mapping")
        rows = [{str(k): ("" if v is None else str(v)) for k, v in r.items()} for r in doc]
    else:
        delim = "," if path.suffix.lower() == ".csv" else "\t"
        with open(path, encoding="utf-8-sig", newline="") as fh:
            rows = list(csv.DictReader(fh, delimiter=delim))

    if not rows:
        raise ManifestError(f"{path}: manifest contains no rows")

    known = {
        "sample_id",
        "left_signature",
        "right_signature",
        "reference_id",
        "left_scan_window",
        "right_scan_window",
        "expected_class",
    }

    specs: list[SampleSpec] = []
    seen: set[str] = set()
    for i, row in enumerate(rows, start=1):
        sid = _row_get(row, "sample_id", "sample", "id")
        if not sid:
            raise ManifestError(f"{path}: row {i} has no sample_id")
        check_sample_id(sid)
        if sid.casefold() in seen:
            raise ManifestError(
                f"{path}: duplicate sample_id {sid!r} at row {i} (identifiers are "
                f"compared case-insensitively because they become file names)"
            )
        seen.add(sid.casefold())

        def _win(name: str, _row: dict[str, str] = row) -> int | None:
            v = _row_get(_row, name)
            return int(v) if v is not None else None

        specs.append(
            SampleSpec(
                sample_id=sid,
                left_signature=normalise_sequence(
                    _row_get(row, "left_signature", "left_seqs", "left_seq"),
                    field_name="left_signature",
                    sample_id=sid,
                ),
                right_signature=normalise_sequence(
                    _row_get(row, "right_signature", "right_seqs", "right_seq"),
                    field_name="right_signature",
                    sample_id=sid,
                ),
                reference_id=_row_get(row, "reference_id", "reference"),
                left_scan_window=_win("left_scan_window"),
                right_scan_window=_win("right_scan_window"),
                expected_class=_row_get(row, "expected_class"),
                attributes={
                    k: str(v)
                    for k, v in row.items()
                    if k and k not in known and str(v).strip() != ""
                },
            )
        )
    return specs
