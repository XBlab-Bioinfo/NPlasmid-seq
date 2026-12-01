"""The output contract and the release gate.

A contract file declares, per output family, which artefacts a complete run
must contain.  ``nplasmid release-check`` walks that declaration against a
finished run directory and exits non-zero if anything that blocks is missing
or wrong.  Two kinds of check are made.

**Presence.**  Every declared artefact must exist, be at least ``min_bytes``
long and occur at least ``min_count`` times.  Each artefact belongs to a
``stage``:

* ``pipeline`` -- written by ``nplasmid demux`` / ``nplasmid classify``
  (provenance, demultiplexing, classification);
* ``manuscript`` -- figures, contamination panels and the HTML report, made
  by the figure scripts for a paper.

In ``--mode exploratory`` only ``pipeline`` artefacts block; missing
``manuscript`` artefacts are listed as deferred.  In ``--mode manuscript``
(the default) both stages block.

**Integrity.**  Presence alone can be satisfied by files that exist but are
wrong, so the gate also reads them:

* every ``run_manifest.json`` must say ``"status": "completed"``;
* every ``demux_summary.tsv`` must close
  (``total = confident + single_end + conflict + no_match + qfail``);
* every ``per_sample_counts.tsv`` must list exactly the FASTQ files present
  in ``per_sample/``, and its ``reads_written`` must add up to ``confident``;
* every ``call_summary.tsv`` must close
  (``total = too_short + sum(classes) + ambiguous_multi + ambiguous_none``);
* in manuscript mode, no classification may have been made from a PAF
  without the reads' FASTQ.

With ``--deep`` the per-sample FASTQ files are also re-read, and their
record counts and decompressed SHA-256 are compared with what the demux run
manifest recorded.  Integrity failures always block.
"""

from __future__ import annotations

import fnmatch
import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Literal

import yaml

Mode = Literal["exploratory", "manuscript"]
STAGES = ("pipeline", "manuscript")
_CATEGORIES = ("confident", "single_end", "conflict", "no_match", "qfail")


@dataclass(slots=True)
class ArtefactSpec:
    name: str
    pattern: str
    required: bool = True
    min_count: int = 1
    min_bytes: int = 1
    description: str = ""
    produced_by: str = ""
    stage: str = "pipeline"

    def check(self, root: Path) -> ArtefactResult:
        matches = sorted(root.glob(self.pattern))
        present = [p for p in matches if p.is_file() and p.stat().st_size >= self.min_bytes]
        empty = [p for p in matches if p.is_file() and p.stat().st_size < self.min_bytes]
        ok = len(present) >= self.min_count
        if not ok:
            if not matches:
                reason = f"no file matches {self.pattern!r}"
            elif empty:
                reason = (
                    f"{len(empty)} matching file(s) smaller than {self.min_bytes} bytes: "
                    + ", ".join(p.name for p in empty[:3])
                )
            else:
                reason = f"found {len(present)} file(s), need {self.min_count}"
        else:
            reason = ""
        return ArtefactResult(
            spec=self,
            ok=ok,
            n_found=len(present),
            paths=[p.relative_to(root).as_posix() for p in present[:20]],
            reason=reason,
        )


@dataclass(slots=True)
class ArtefactResult:
    spec: ArtefactSpec
    ok: bool
    n_found: int
    paths: list[str]
    reason: str
    blocking: bool = True

    @property
    def status(self) -> str:
        if self.ok:
            return "PASS"
        if not self.spec.required:
            return "SKIP"
        return "FAIL" if self.blocking else "DEFER"


@dataclass(slots=True)
class IntegrityResult:
    name: str
    path: str
    ok: bool
    detail: str = ""


@dataclass(slots=True)
class OutputContract:
    families: dict[str, list[ArtefactSpec]] = field(default_factory=dict)

    @classmethod
    def load(cls, path: str | Path) -> OutputContract:
        doc = yaml.safe_load(Path(path).read_text(encoding="utf-8"))
        families: dict[str, list[ArtefactSpec]] = {}
        for fam, items in ((doc or {}).get("families") or {}).items():
            specs = []
            for it in items:
                stage = str(it.get("stage", "pipeline"))
                if stage not in STAGES:
                    raise ValueError(f"{path}: {it['name']}: stage must be one of {STAGES}")
                specs.append(
                    ArtefactSpec(
                        name=it["name"],
                        pattern=it["pattern"],
                        required=bool(it.get("required", True)),
                        min_count=int(it.get("min_count", 1)),
                        min_bytes=int(it.get("min_bytes", 1)),
                        description=str(it.get("description", "")).strip(),
                        produced_by=str(it.get("produced_by", "")),
                        stage=stage,
                    )
                )
            families[fam] = specs
        if not families:
            raise ValueError(f"{path}: contract declares no families")
        return cls(families=families)

    def check(
        self,
        root: str | Path,
        *,
        mode: Mode = "manuscript",
        only: list[str] | None = None,
        deep: bool = False,
    ) -> ContractReport:
        root = Path(root)
        if not root.is_dir():
            raise FileNotFoundError(f"run directory not found: {root}")
        results: dict[str, list[ArtefactResult]] = {}
        for fam, specs in self.families.items():
            if only and not any(fnmatch.fnmatch(fam, pat) for pat in only):
                continue
            rs = []
            for s in specs:
                r = s.check(root)
                r.blocking = mode == "manuscript" or s.stage == "pipeline"
                rs.append(r)
            results[fam] = rs
        return ContractReport(
            root=root, mode=mode, results=results,
            integrity=integrity_checks(root, deep=deep, mode=mode),
        )


# --------------------------------------------------------------------------
# integrity checks
# --------------------------------------------------------------------------


def _read_tsv(path: Path) -> list[list[str]]:
    with open(path, encoding="utf-8") as fh:
        return [line.rstrip("\r\n").split("\t") for line in fh if line.strip()]


def integrity_checks(
    root: Path, *, deep: bool = False, mode: Mode = "manuscript"
) -> list[IntegrityResult]:
    out: list[IntegrityResult] = []

    for p in sorted(root.glob("**/run_manifest.json")):
        rel = p.relative_to(root).as_posix()
        try:
            man = json.loads(p.read_text(encoding="utf-8"))
            status = man.get("status")
        except (OSError, ValueError) as exc:
            out.append(IntegrityResult("run_completed", rel, False, f"unreadable: {exc}"))
            continue
        universe = (man.get("parameters") or {}).get("read_universe")
        if mode == "manuscript" and universe == "paf_records_only":
            out.append(IntegrityResult(
                "complete_read_set", rel, False,
                "classified from a PAF without --fastq: reads with no alignment are uncounted",
            ))
        out.append(
            IntegrityResult(
                "run_completed", rel, status == "completed",
                "" if status == "completed" else f"status is {status!r}, not 'completed'",
            )
        )

    for p in sorted(root.glob("**/demux_summary.tsv")):
        rel = p.relative_to(root).as_posix()
        try:
            kv = {r[0]: r[1] for r in _read_tsv(p)[1:] if len(r) >= 2}
            total = int(kv["total_reads"])
            parts = {c: int(kv[c]) for c in _CATEGORIES}
        except (KeyError, ValueError, OSError) as exc:
            out.append(IntegrityResult("demux_closure", rel, False, f"unreadable: {exc}"))
            continue
        ok = total == sum(parts.values()) and kv.get("closure_ok") == "True"
        out.append(
            IntegrityResult(
                "demux_closure", rel, ok,
                "" if ok else f"total_reads={total} but categories sum to {sum(parts.values())}",
            )
        )
        counts_path = p.parent / "per_sample_counts.tsv"
        if counts_path.is_file():
            out.extend(_check_per_sample(root, counts_path, parts["confident"], deep=deep))

    for p in sorted(root.glob("**/call_summary.tsv")):
        rel = p.relative_to(root).as_posix()
        try:
            rows = _read_tsv(p)
            head = rows[0]
            if len(rows) < 2:
                raise ValueError("no data row")
            i0, i1 = head.index("too_short"), head.index("ambiguous_multi")
            classes = head[i0 + 1 : i1]
            bad = []
            for row in rows[1:]:
                rec = dict(zip(head, row, strict=True))
                total = int(rec["total_reads"])
                got = (
                    int(rec["too_short"])
                    + sum(int(rec[c]) for c in classes)
                    + int(rec["ambiguous_multi"])
                    + int(rec["ambiguous_none"])
                )
                if got != total or int(rec["classified_reads"]) != sum(
                    int(rec[c]) for c in classes
                ):
                    bad.append(f"{rec.get('sample_uid', '?')}: total={total}, sum={got}")
        except (KeyError, ValueError, OSError, IndexError) as exc:
            out.append(IntegrityResult("classify_closure", rel, False, f"unreadable: {exc}"))
            continue
        out.append(IntegrityResult("classify_closure", rel, not bad, "; ".join(bad[:3])))
    return out


def _check_per_sample(
    root: Path, counts_path: Path, confident: int, *, deep: bool
) -> list[IntegrityResult]:
    rel = counts_path.relative_to(root).as_posix()
    rows = _read_tsv(counts_path)
    head, body = rows[0], rows[1:]
    try:
        i_sid, i_n, i_f = (head.index(c) for c in ("sample_id", "reads_written", "fastq_path"))
    except ValueError as exc:
        return [IntegrityResult("per_sample_files", rel, False, f"unreadable: {exc}")]
    per_dir = counts_path.parent / "per_sample"
    listed = {r[i_f] for r in body}
    on_disk = {q.name for q in per_dir.glob("*.fastq*")} if per_dir.is_dir() else set()
    problems = []
    if listed - on_disk:
        problems.append(f"listed but missing: {sorted(listed - on_disk)[:5]}")
    if on_disk - listed:
        problems.append(f"present but not listed: {sorted(on_disk - listed)[:5]}")
    written = sum(int(r[i_n]) for r in body)
    if written != confident:
        problems.append(f"reads_written sums to {written}, confident is {confident}")
    results = [IntegrityResult("per_sample_files", rel, not problems, "; ".join(problems))]

    if deep and not problems:
        from .io.fastq import read_fastq

        man_path = counts_path.parent / "run_manifest.json"
        recorded: dict[str, Any] = {}
        if man_path.is_file():
            recorded = (
                json.loads(man_path.read_text(encoding="utf-8"))
                .get("outputs", {})
                .get("per_sample_fastq", {})
            )
        import hashlib

        bad = []
        for r in body:
            sid, n, fname = r[i_sid], int(r[i_n]), r[i_f]
            h = hashlib.sha256()
            k = 0
            for rec in read_fastq(per_dir / fname, require_unique_ids=False):
                h.update(rec.to_text().encode("utf-8"))
                k += 1
            if k != n:
                bad.append(f"{sid}: file has {k} records, table says {n}")
            want = (recorded.get(sid) or {}).get("content_sha256")
            if want and want != h.hexdigest():
                bad.append(f"{sid}: content SHA-256 differs from run_manifest.json")
        results.append(IntegrityResult("per_sample_content", rel, not bad, "; ".join(bad[:5])))
    return results


@dataclass(slots=True)
class ContractReport:
    root: Path
    mode: Mode
    results: dict[str, list[ArtefactResult]]
    integrity: list[IntegrityResult] = field(default_factory=list)

    @property
    def failures(self) -> list[ArtefactResult]:
        return [
            r for rs in self.results.values() for r in rs
            if not r.ok and r.spec.required and r.blocking
        ]

    @property
    def deferred(self) -> list[ArtefactResult]:
        return [
            r for rs in self.results.values() for r in rs
            if not r.ok and r.spec.required and not r.blocking
        ]

    @property
    def missing_optional(self) -> list[ArtefactResult]:
        return [r for rs in self.results.values() for r in rs if not r.ok and not r.spec.required]

    @property
    def integrity_failures(self) -> list[IntegrityResult]:
        return [i for i in self.integrity if not i.ok]

    @property
    def ok(self) -> bool:
        return not self.failures and not self.integrity_failures

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema": "nplasmid/contract_report/2",
            "root": str(self.root.resolve()),
            "mode": self.mode,
            "release_ok": self.ok,
            "n_required_failed": len(self.failures),
            "n_deferred": len(self.deferred),
            "n_optional_missing": len(self.missing_optional),
            "n_integrity_failed": len(self.integrity_failures),
            "families": {
                fam: [
                    {
                        "name": r.spec.name,
                        "stage": r.spec.stage,
                        "status": r.status,
                        "pattern": r.spec.pattern,
                        "required": r.spec.required,
                        "n_found": r.n_found,
                        "paths": r.paths,
                        "reason": r.reason,
                        "produced_by": r.spec.produced_by,
                        "description": r.spec.description,
                    }
                    for r in rs
                ]
                for fam, rs in self.results.items()
            },
            "integrity": [
                {"check": i.name, "path": i.path, "ok": i.ok, "detail": i.detail}
                for i in self.integrity
            ],
        }

    def to_tsv(self) -> str:
        lines = ["family\tartefact\tstage\tstatus\trequired\tn_found\tpattern\treason"]
        for fam, rs in self.results.items():
            for r in rs:
                lines.append(
                    f"{fam}\t{r.spec.name}\t{r.spec.stage}\t{r.status}\t{r.spec.required}\t"
                    f"{r.n_found}\t{r.spec.pattern}\t{r.reason}"
                )
        for i in self.integrity:
            lines.append(
                f"integrity\t{i.name}\tpipeline\t{'PASS' if i.ok else 'FAIL'}\tTrue\t1\t"
                f"{i.path}\t{i.detail}"
            )
        return "\n".join(lines) + "\n"

    def render_text(self) -> str:
        width = max(
            (len(r.spec.name) for rs in self.results.values() for r in rs), default=10
        )
        out: list[str] = [f"Output contract: {self.root}  (mode={self.mode})", ""]
        for fam, rs in self.results.items():
            n_ok = sum(1 for r in rs if r.ok)
            out.append(f"[{fam}]  {n_ok}/{len(rs)} present")
            for r in rs:
                mark = {"PASS": "  ok  ", "FAIL": " FAIL ", "SKIP": " skip ",
                        "DEFER": " defer"}[r.status]
                detail = f"  {r.reason}" if r.reason else f"  ({r.n_found} file(s))"
                out.append(f"  {mark} {r.spec.name:<{width}}{detail}")
            out.append("")
        if self.integrity:
            n_ok = sum(1 for i in self.integrity if i.ok)
            out.append(f"[integrity]  {n_ok}/{len(self.integrity)} checks passed")
            for i in self.integrity:
                mark = "  ok  " if i.ok else " FAIL "
                tail = f"  {i.detail}" if i.detail else ""
                out.append(f"  {mark} {i.name:<18} {i.path}{tail}")
            out.append("")
        if self.ok:
            out.append("RELEASE CHECK PASSED: every blocking artefact is present and consistent.")
        else:
            out.append(
                f"RELEASE CHECK FAILED: {len(self.failures)} required artefact(s) missing, "
                f"{len(self.integrity_failures)} integrity check(s) failed."
            )
            for r in self.failures:
                out.append(f"  - {r.spec.name}: {r.reason}")
            for i in self.integrity_failures:
                out.append(f"  - {i.name} ({i.path}): {i.detail}")
        if self.deferred:
            out.append(
                f"({len(self.deferred)} manuscript-stage artefact(s) not yet present; "
                f"they block only in --mode manuscript.)"
            )
        if self.missing_optional:
            out.append(
                f"({len(self.missing_optional)} optional artefact(s) absent; "
                f"these do not block a release.)"
            )
        return "\n".join(out) + "\n"
