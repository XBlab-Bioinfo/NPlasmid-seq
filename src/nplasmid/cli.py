"""The ``nplasmid`` command line.

One entry point, explicit arguments, and an output directory that is never
the source tree.  Subcommands: ``demux``, ``classify``, ``release-check`` and
``selftest``.  ``python -m nplasmid`` is equivalent to ``nplasmid``.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import math
import shlex
import sys
from collections import Counter
from collections.abc import Sequence
from pathlib import Path

from . import __version__
from .classify import (
    AMBIGUOUS_MULTI,
    AMBIGUOUS_NONE,
    FRAGMENT_SUFFIXES,
    TOO_SHORT,
    ClassifyResult,
    Evidence,
    Thresholds,
    call_read,
    load_regions,
    parse_paf,
    run_minimap2,
    write_summary,
)
from .config import DemuxParams, load_manifest
from .contract import OutputContract
from .demux import CATEGORIES, demultiplex
from .io.fastq import FastqWriter, Read, read_fastq
from .provenance import RunManifest

# Shipped inside the package so that it is found after a normal
# ``pip install``, not only from a source checkout.
DEFAULT_CONTRACT = Path(__file__).resolve().parent / "data" / "contract.yaml"


def _command_line(args: argparse.Namespace) -> str:
    argv = getattr(args, "_argv", None)
    if argv is None:
        argv = sys.argv[1:]
    return "nplasmid " + shlex.join(str(a) for a in argv)


def _add_common(p: argparse.ArgumentParser) -> None:
    p.add_argument("--outdir", required=True, type=Path, help="run output directory")
    p.add_argument(
        "--mode",
        choices=("exploratory", "manuscript"),
        default="exploratory",
        help="recorded in run_manifest.json; for classify, manuscript mode also "
             "refuses inputs that cannot account for every read (a PAF without --fastq)",
    )


def cmd_demux(args: argparse.Namespace) -> int:
    samples = load_manifest(args.manifest)
    params = DemuxParams(
        probe_len=args.probe_len,
        probe_step=args.probe_step,
        min_probe_hits=args.min_probe_hits,
        default_scan_window=args.terminal_scan,
        min_mean_q=args.min_q,
        quality_definition=args.quality_definition,
        require_both_ends=not args.allow_single_end_confident,
        absent_probe_policy=args.absent_probe_policy,
    )
    man = RunManifest.start(
        args.outdir,
        parameters={
            "stage": "demux",
            "n_samples": len(samples),
            **params.to_dict(),
            "fastq_output": "plain" if args.plain_fastq else "gzip",
            "gzip_level": None if args.plain_fastq else args.gzip_level,
            "mode": args.mode,
        },
        tools=[],  # demux is pure Python and calls no external program
        command=_command_line(args),
    )
    man.parameters["scan_windows"] = {
        s.sample_id: {
            end: {"window": s.window(end, params.default_scan_window),
                  "from": s.window_source(end)}
            for end, sig in (("left", s.left_signature), ("right", s.right_signature))
            if sig
        }
        for s in samples
    }
    man.add_input("fastq", args.fastq)
    man.add_input("manifest", args.manifest)
    try:
        res = demultiplex(
            args.fastq, samples, params, args.outdir,
            gzip_output=not args.plain_fastq, gzip_level=args.gzip_level
        )
    except Exception as exc:
        man.finish("failed", f"{type(exc).__name__}: {exc}")
        raise

    summary = Path(args.outdir) / "demux_summary.tsv"
    with open(summary, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("metric\tvalue\n")
        fh.write(f"total_reads\t{res.total_reads}\n")
        for c in CATEGORIES:
            fh.write(f"{c}\t{res.counts[c]}\n")
        fh.write(f"closed_sum\t{sum(res.counts[c] for c in CATEGORIES)}\n")
        fh.write(f"closure_ok\t{res.closure_ok()}\n")
        fh.write(f"n_probes\t{res.index_probes}\n")
        fh.write(f"n_probes_shared_between_samples\t{res.shared_probes}\n")

    per_sample = Path(args.outdir) / "per_sample_counts.tsv"
    with open(per_sample, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("sample_id\treads_written\tfastq_path\n")
        for s in samples:
            fh.write(
                f"{s.sample_id}\t{res.per_sample_written[s.sample_id]}\t"
                f"{res.per_sample_paths[s.sample_id].name}\n"
            )

    man.metrics = {
        "total_reads": res.total_reads,
        **{c: res.counts[c] for c in CATEGORIES},
        "closure_ok": res.closure_ok(),
        "reads_written": sum(res.per_sample_written.values()),
        "samples_with_zero_reads": sum(
            1 for v in res.per_sample_written.values() if v == 0
        ),
    }
    man.add_output("demux_summary", summary)
    man.add_output("per_sample_counts", per_sample)
    if res.assignments_path:
        man.add_output("read_assignments", res.assignments_path)
    # Per-sample FASTQ: record count and SHA-256 of the *decompressed* text,
    # which does not depend on the gzip level or the zlib build.
    man.outputs["per_sample_fastq"] = {
        s.sample_id: {
            "file": res.per_sample_paths[s.sample_id].name,
            "records": res.per_sample_written[s.sample_id],
            "content_sha256": res.per_sample_sha256.get(s.sample_id),
        }
        for s in samples
    }
    man.finish()

    print(f"total_reads      = {res.total_reads:,}")
    for c in CATEGORIES:
        print(f"{c:<16} = {res.counts[c]:,}")
    print(f"written to FASTQ = {sum(res.per_sample_written.values()):,}")
    zero = [k for k, v in res.per_sample_written.items() if v == 0]
    if zero:
        print(f"samples with zero reads ({len(zero)}): {', '.join(zero[:10])}")
    if res.shared_probes:
        print(f"note: {res.shared_probes} probe(s) occur in more than one sample's "
              f"signatures; reads matching only those probes are reported as conflict")
    print(f"outputs          = {args.outdir}")
    return 0


def _classify_from_evidence(
    sample_uid: str,
    classes: Sequence[str],
    per_read: dict[str, list[Evidence]],
    read_meta: dict[str, tuple[int, float, bool]],
    thresholds: Thresholds,
    outdir: Path,
    *,
    analysis_mode: str,
    end_bases: int,
) -> ClassifyResult:
    outdir.mkdir(parents=True, exist_ok=True)
    counts: Counter[str] = Counter()
    n_masked = 0
    evidence_path = outdir / "read_evidence.tsv"
    cols = ["sample_uid", "read_id", "read_length", "mean_q", "analysis_mode",
            "end_bases", "length_eligible"]
    for c in classes:
        cols += [f"{c}_region", f"{c}_fragment", f"{c}_aln_len", f"{c}_identity",
                 f"{c}_mapq", f"{c}_qualifies"]
    cols += ["n_qualifying_classes", "qualifying_classes", "call",
             "classes_masked_by_rank_then_filter"]

    with open(evidence_path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(cols) + "\n")
        for rid, (length, qmean, eligible) in read_meta.items():
            if not eligible:
                counts[TOO_SHORT] += 1
                row = [sample_uid, rid, str(length), f"{qmean:.3f}", analysis_mode,
                       str(end_bases), "False"]
                for _ in classes:
                    row += [".", ".", "0", "0", "0", "False"]
                row += ["0", ".", TOO_SHORT, "."]
                fh.write("\t".join(row) + "\n")
                continue
            rc = call_read(per_read.get(rid, []), classes, thresholds, read_id=rid)
            counts[rc.call] += 1
            if rc.masked_classes:
                n_masked += 1
            row = [sample_uid, rid, str(length), f"{qmean:.3f}", analysis_mode,
                   str(end_bases), "True"]
            for c in classes:
                ev = rc.best_qualifying.get(c) or rc.best_overall.get(c)
                if ev is None:
                    row += [".", ".", "0", "0", "0", "False"]
                else:
                    row += [ev.region, ev.fragment, str(ev.aln_len),
                            f"{ev.identity:.6f}", str(ev.mapq),
                            str(c in rc.best_qualifying)]
            row += [str(len(rc.qualifying)), ",".join(rc.qualifying) or ".",
                    rc.call, ",".join(rc.masked_classes) or "."]
            fh.write("\t".join(row) + "\n")

    res = ClassifyResult(
        sample_uid=sample_uid,
        classes=list(classes),
        counts=counts,
        total_reads=len(read_meta),
        eligible_reads=sum(1 for _, _, ok in read_meta.values() if ok),
        n_masked_reads=n_masked,
        evidence_path=evidence_path,
        summary_path=outdir / "call_summary.tsv",
    )
    res.assert_closure()
    write_summary(res.summary_path, res, analysis_mode=analysis_mode, end_bases=end_bases)
    return res


def _check_classify_args(args: argparse.Namespace) -> None:
    if not args.fastq and not args.paf:
        raise SystemExit("classify: give --fastq (to align with minimap2), --paf, or both")
    if args.end_bases < 0:
        raise SystemExit("classify: --end-bases must be >= 0")
    if args.end_bases > 0 and not args.fastq:
        raise SystemExit(
            "classify: --end-bases needs --fastq, because read length decides which "
            "reads are too short for an equal-length comparison"
        )
    if 0 < args.end_bases < args.min_aln:
        raise SystemExit(
            f"classify: --end-bases {args.end_bases} is shorter than --min-aln "
            f"{args.min_aln}; no fragment could ever qualify"
        )
    if args.paf and not args.fastq and args.mode == "manuscript":
        raise SystemExit(
            "classify: --mode manuscript needs --fastq as well as --paf. A PAF lists "
            "only reads that aligned, so reads with no alignment at all would be "
            "missing from ambiguous_none and from every denominator."
        )


def cmd_classify(args: argparse.Namespace) -> int:
    _check_classify_args(args)
    classes, n_regions, target_to_class = load_regions(args.regions)
    thresholds = Thresholds(
        min_aln=args.min_aln, min_identity=args.min_identity, min_mapq=args.min_mapq
    )
    equal_length = args.end_bases > 0
    read_universe = "fastq" if args.fastq else "paf_records_only"
    man = RunManifest.start(
        args.outdir,
        parameters={
            "stage": "classify",
            "mode": args.mode,
            "sample_uid": args.sample_uid,
            "classes": classes,
            "n_regions": n_regions,
            "min_aln": args.min_aln,
            "min_identity": args.min_identity,
            "identity_definition": "PAF col10/col11 (matches / alignment block length)",
            "min_mapq": args.min_mapq,
            "end_bases": args.end_bases,
            "analysis_mode": "equal_length_two_ends" if equal_length else "full_length",
            "read_universe": read_universe,
            "alignment_source": "paf" if args.paf else "minimap2",
            "minimap2_preset": args.preset,
            "minimap2_secondary": "yes" if args.secondary else "no",
            "minimap2_N": args.max_secondary,
            "threads": args.threads,
            "evidence_policy": "filter_then_rank",
            "calling_rule": (
                "exactly one qualifying class => that class; zero => ambiguous_none; "
                ">=2 => ambiguous_multi"
            ),
        },
        tools=[] if args.paf else ["minimap2"],
        command=_command_line(args),
    )
    man.add_input("regions", args.regions)
    outdir = Path(args.outdir)
    try:
        read_meta: dict[str, tuple[int, float, bool]] = {}
        query: Path | None = None
        if args.fastq:
            man.add_input("fastq", args.fastq)
            frag_writer = None
            if equal_length and not args.paf:
                query = outdir / "end_fragments.fastq"
                frag_writer = FastqWriter(query, gzipped=False).__enter__()
            try:
                n = args.end_bases
                for r in read_fastq(args.fastq):
                    eligible = (not equal_length) or r.length >= 2 * n
                    qm = r.mean_q_ont() if args.quality_definition == "ont" else r.mean_q_phred()
                    read_meta[r.rid] = (r.length, qm, eligible)
                    if frag_writer is not None and eligible:
                        left, right = FRAGMENT_SUFFIXES
                        frag_writer.write(Read(rid=r.rid + left, seq=r.seq[:n],
                                               qual=r.qual[:n], header="@" + r.rid + left))
                        frag_writer.write(Read(rid=r.rid + right, seq=r.seq[-n:],
                                               qual=r.qual[-n:], header="@" + r.rid + right))
            finally:
                if frag_writer is not None:
                    frag_writer.__exit__()
            if query is None:
                query = Path(args.fastq)

        if args.paf:
            man.add_input("paf", args.paf)
            lines = Path(args.paf).read_text(encoding="utf-8").splitlines()
        else:
            assert query is not None
            lines = run_minimap2(
                args.regions,
                query,
                threads=args.threads,
                preset=args.preset,
                secondary=args.secondary,
                max_secondary=args.max_secondary,
                log_path=outdir / "minimap2.stderr.log",
            )

        per_read: dict[str, list[Evidence]] = {}
        suffixes = FRAGMENT_SUFFIXES if equal_length else None
        for rid, ev in parse_paf(lines, target_to_class, strip_fragment_suffix=suffixes):
            if equal_length and ev.fragment == "FULL":
                raise ValueError(
                    f"--end-bases {args.end_bases} was given but PAF query {rid!r} is not "
                    f"an end fragment (expected names ending in {FRAGMENT_SUFFIXES[0]} or "
                    f"{FRAGMENT_SUFFIXES[1]}); this PAF looks like a full-length alignment"
                )
            per_read.setdefault(rid, []).append(ev)

        if read_meta:
            unknown = [rid for rid in per_read if rid not in read_meta]
            if unknown:
                raise ValueError(
                    f"{len(unknown)} read(s) in the PAF are not in --fastq "
                    f"(first: {unknown[0]!r}); the PAF and the FASTQ do not belong together"
                )
            if equal_length:
                short = [rid for rid in per_read if not read_meta[rid][2]]
                if short:
                    raise ValueError(
                        f"{len(short)} read(s) shorter than 2 x --end-bases have alignments "
                        f"in the PAF (first: {short[0]!r}); the PAF was not made from "
                        f"{args.end_bases}-bp end fragments"
                    )
        else:
            print(
                "warning: classifying from a PAF without --fastq. Only reads that have at "
                "least one alignment are counted, so ambiguous_none and every denominator "
                "exclude reads with no alignment.",
                file=sys.stderr,
            )
            for rid, evs in per_read.items():
                read_meta[rid] = (max(e.qend for e in evs), math.nan, True)

        res = _classify_from_evidence(
            args.sample_uid,
            classes,
            per_read,
            read_meta,
            thresholds,
            outdir,
            analysis_mode="equal_length_two_ends" if equal_length else "full_length",
            end_bases=args.end_bases,
        )
    except Exception as exc:
        man.finish("failed", f"{type(exc).__name__}: {exc}")
        raise

    man.metrics = {
        "total_reads": res.total_reads,
        "eligible_reads": res.eligible_reads,
        TOO_SHORT: res.counts[TOO_SHORT],
        **{c: res.counts[c] for c in classes},
        AMBIGUOUS_MULTI: res.counts[AMBIGUOUS_MULTI],
        AMBIGUOUS_NONE: res.counts[AMBIGUOUS_NONE],
        "classified_reads": res.classified,
        "reads_with_masked_evidence": res.n_masked_reads,
    }
    if res.summary_path:
        man.add_output("call_summary", res.summary_path)
    if res.evidence_path:
        man.add_output("read_evidence", res.evidence_path)
    if equal_length and not args.paf:
        man.add_output("end_fragments", outdir / "end_fragments.fastq")
    man.finish()

    for k, v in man.metrics.items():
        print(f"{k:<28} = {v}")
    if res.n_masked_reads:
        print(
            f"\nnote: {res.n_masked_reads} read(s) have a qualifying alignment that a "
            f"rank-then-filter order would have hidden (see read_evidence.tsv)."
        )
    return 0


def cmd_release_check(args: argparse.Namespace) -> int:
    contract = OutputContract.load(args.contract)
    try:
        report = contract.check(args.rundir, mode=args.mode, only=args.only, deep=args.deep)
    except FileNotFoundError as exc:
        print(f"release-check: {exc}", file=sys.stderr)
        return 2
    print(f"contract: {Path(args.contract).resolve()}")
    sys.stdout.write(report.render_text())
    if args.json:
        with open(args.json, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(json.dumps(report.to_dict(), indent=2, ensure_ascii=False))
    if args.tsv:
        with open(args.tsv, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(report.to_tsv())
    return 0 if report.ok else 1


def cmd_selftest(args: argparse.Namespace) -> int:
    """Run the test suite shipped inside the installed package.

    The tests live in :mod:`nplasmid.tests`, so this works after an ordinary
    ``pip install`` from any working directory, not only from a source
    checkout.
    """
    import subprocess

    if importlib.util.find_spec("pytest") is None:
        print(
            "nplasmid selftest needs pytest. Install it with\n"
            '    pip install "nplasmid-seq[test]"     (or: pip install pytest)',
            file=sys.stderr,
        )
        return 2
    cmd = [sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider",
           "--pyargs", "nplasmid.tests"]
    print("running:", " ".join(cmd))
    return subprocess.run(cmd, check=False).returncode


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        prog="nplasmid",
        description="NPlasmid-seq: barcode-free pooled plasmid QC from long reads.",
    )
    ap.add_argument("--version", action="version", version=f"nplasmid {__version__}")
    sub = ap.add_subparsers(dest="command", required=True)

    d = sub.add_parser("demux", help="assign reads to samples by terminal signature")
    d.add_argument("--fastq", required=True, type=Path)
    d.add_argument("--manifest", required=True, type=Path,
                   help="TSV/CSV/YAML of sample_id and terminal signatures")
    _add_common(d)
    d.add_argument("--probe-len", type=int, default=20, dest="probe_len")
    d.add_argument("--probe-step", type=int, default=7, dest="probe_step")
    d.add_argument("--min-probe-hits", type=int, default=1, dest="min_probe_hits")
    d.add_argument("--terminal-scan", type=int, default=50,
                   help="how far into each read end probes are searched, for every end "
                        "whose manifest row sets no left/right_scan_window (never less "
                        "than the signature length); default 50")
    d.add_argument("--min-q", type=float, default=10.0)
    d.add_argument("--quality-definition", choices=("arithmetic_phred", "ont"),
                   default="arithmetic_phred",
                   help="arithmetic_phred (default) averages Phred scores, as the lab's "
                        "earlier analyses did; ont uses the basecaller's definition and "
                        "is stricter")
    d.add_argument("--allow-single-end-confident", action="store_true")
    d.add_argument("--absent-probe-policy",
                   choices=("error", "skip_sample", "require_other_end"),
                   default="require_other_end")
    d.add_argument("--plain-fastq", action="store_true", help="write .fastq, not .fastq.gz")
    d.add_argument("--gzip-level", type=int, choices=range(10), default=6,
                   help="FASTQ gzip compression level 0-9; default 6; ignored for --plain-fastq")
    d.set_defaults(func=cmd_demux)

    c = sub.add_parser("classify", help="classify reads against class-diagnostic regions")
    c.add_argument("--fastq", type=Path)
    c.add_argument("--paf", type=Path, help="classify from an existing PAF instead of aligning")
    c.add_argument("--regions", required=True, type=Path)
    c.add_argument("--sample-uid", required=True)
    _add_common(c)
    c.add_argument("--min-aln", type=int, default=100)
    c.add_argument("--min-identity", type=float, default=0.95)
    c.add_argument("--min-mapq", type=int, default=0)
    c.add_argument("--end-bases", type=int, default=0,
                   help="0 = full-length reads; n > 0 = align only the first and last n "
                        "bases of each read (reads shorter than 2n are too_short)")
    c.add_argument("--threads", type=int, default=4)
    c.add_argument("--preset", default="map-ont",
                   help="minimap2 preset; use map-pb for PacBio input")
    c.add_argument("--secondary", action="store_true", default=True)
    c.add_argument("--no-secondary", dest="secondary", action="store_false")
    c.add_argument("--max-secondary", type=int, default=20)
    c.add_argument("--quality-definition", choices=("arithmetic_phred", "ont"),
                   default="arithmetic_phred")
    c.set_defaults(func=cmd_classify)

    r = sub.add_parser("release-check", help="verify a run against the output contract")
    r.add_argument("rundir", type=Path)
    r.add_argument("--contract", type=Path, default=DEFAULT_CONTRACT)
    r.add_argument("--mode", choices=("exploratory", "manuscript"), default="manuscript",
                   help="exploratory: only pipeline outputs (provenance, demux, classify) "
                        "block; manuscript: figures and report block as well")
    r.add_argument("--only", nargs="*", help="limit to these output families (glob)")
    r.add_argument("--deep", action="store_true",
                   help="also re-read every per-sample FASTQ and compare record counts and "
                        "decompressed SHA-256 with the demux run manifest")
    r.add_argument("--json", type=Path)
    r.add_argument("--tsv", type=Path)
    r.set_defaults(func=cmd_release_check)

    s = sub.add_parser("selftest", help="run the bundled test suite")
    s.set_defaults(func=cmd_selftest)

    return ap


def main(argv: list[str] | None = None) -> int:
    ap = build_parser()
    args = ap.parse_args(argv)
    args._argv = list(argv) if argv is not None else sys.argv[1:]
    return int(args.func(args) or 0)


if __name__ == "__main__":
    raise SystemExit(main())
