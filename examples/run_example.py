#!/usr/bin/env python3
"""Generate a synthetic pool, run the whole pipeline on it, and gate the result.

Needs no sequencing data and no external tools.  This is the example that CI
runs, so if it is broken, CI is red: the documentation cannot drift away from
the code the way a hand-written README command can.

    python examples/run_example.py --outdir runs/example
    nplasmid release-check runs/example --mode manuscript
"""
from __future__ import annotations

import argparse
import random
from pathlib import Path

from nplasmid.cli import main as cli
from nplasmid.demux import reverse_complement
from nplasmid.figures import panels
from nplasmid.report import ReportBuilder, manifest_section

SAMPLES = ["P121", "P122", "P141", "P2045", "P2140", "S1361", "S1387", "S1398"]


def build_pool(root: Path, seed: int = 20261028) -> tuple[Path, Path]:
    rng = random.Random(seed)
    def rnd(n: int) -> str:
        return "".join(rng.choice("ACGT") for _ in range(n))

    sigs = {s: (rnd(40), rnd(40)) for s in SAMPLES}
    root.mkdir(parents=True, exist_ok=True)
    manifest = root / "samples.tsv"
    manifest.write_text(
        "sample_id\tleft_signature\tright_signature\tpool\n"
        + "".join(f"{s}\t{lf}\t{rt}\tdemo\n" for s, (lf, rt) in sigs.items())
    )
    recs, i = [], 0
    for _s, (lf, rt) in sigs.items():
        for _ in range(150):
            i += 1
            seq = lf + rnd(rng.randint(1500, 5000)) + rt
            if rng.random() < 0.5:
                seq = reverse_complement(seq)
            recs.append(f"@read{i}\n{seq}\n+\n{'I' * len(seq)}\n")
    for _ in range(400):           # unassignable background
        i += 1
        seq = rnd(rng.randint(1500, 5000))
        recs.append(f"@read{i}\n{seq}\n+\n{'I' * len(seq)}\n")
    rng.shuffle(recs)
    fastq = root / "pool.fastq"
    fastq.write_text("".join(recs))
    return fastq, manifest


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", type=Path, default=Path("runs/example"))
    args = ap.parse_args()
    run = args.outdir
    fastq, manifest = build_pool(run / "input")

    rc = cli(["demux", "--fastq", str(fastq), "--manifest", str(manifest),
              "--outdir", str(run / "demux"), "--plain-fastq"])
    if rc:
        return rc

    counts = {
        k: int(v)
        for k, v in (
            line.split("\t")
            for line in (run / "demux" / "demux_summary.tsv").read_text()
            .strip().splitlines()[1:]
        )
        if k in {"confident", "single_end", "conflict", "no_match", "qfail"}
    }

    fig = run / "figures"
    panels.read_assignment(counts, fig, subtitle=f"{len(SAMPLES)}-plex synthetic pool")
    panels.detection(
        [{"input_level": lv, "contaminant_reads": n, "pool": p}
         for lv, n, p in [(0.1, 0, "Pool 1"), (0.1, 2, "Pool 1"), (0.1, 6, "Pool 2"),
                          (0.5, 12, "Pool 1"), (0.5, 40, "Pool 2"),
                          (5.0, 150, "Pool 1"), (5.0, 405, "Pool 2")]],
        fig, group_key="pool", xlabel="Input fraction (mol %)")
    panels.observed_vs_input(
        [{"input_pct": i, "observed_pct": o, "pool": p}
         for i, o, p in [(0.1, 0.21, "Pool 1"), (1, 1.8, "Pool 1"), (50, 67.0, "Pool 1"),
                         (0.1, 0.8, "Pool 2"), (1, 7.0, "Pool 2"), (50, 71.9, "Pool 2")]],
        fig, background=0.017)
    panels.length_control(
        [{"sample_id": s, "full_length": f, "equal_length": e}
         for s, f, e in [("V01", 67.0, 66.1), ("V02", 71.9, 70.4), ("V03", 8.0, 7.6)]],
        fig)
    lengths = [len(x) for x in
               (run / "demux" / "per_sample" / f"{SAMPLES[0]}.fastq").read_text()
               .splitlines()[1::4]]
    panels.length_distribution(lengths, fig, sample_id=SAMPLES[0])
    panels.contamination_composition("P2045", {"cluster1": 58, "cluster2": 3},
                                     1000, run / "contamination")

    cls = run / "classify" / SAMPLES[0]
    cls.mkdir(parents=True, exist_ok=True)
    (cls / "call_summary.tsv").write_text(f"sample_uid\tP6\tP7\n{SAMPLES[0]}\t0\t1350\n")
    (cls / "read_evidence.tsv").write_text(
        f"sample_uid\tread_id\tcall\n{SAMPLES[0]}\tr1\tP7\n"
    )

    rb = ReportBuilder(title="NPlasmid-seq run report", subtitle="synthetic example run")
    rb.add_html("Provenance", manifest_section(run / "demux" / "run_manifest.json"))
    rb.add_table("Read assignment", ["category", "reads"],
                 sorted(counts.items(), key=lambda kv: -kv[1]), numeric=[1])
    for title, name in [("Read assignment", "Fig1E_read_assignment.png"),
                        ("Detection", "Fig2B_detection.png"),
                        ("Observed vs input", "Fig2C_observed_vs_input.png"),
                        ("Length control", "Fig2G_length_control.png"),
                        ("Read lengths", "length_distribution.png")]:
        rb.add_figure(title, fig / name)
    rb.add_figure("Contamination", run / "contamination" /
                  "P2045_contamination_composition.png")
    rb.add_figure("Poly(A) analysis", None,
                  absent_reason="The poly(A) module was not run for this dataset.")
    out = rb.write(run / "report" / "NPlasmid_seq_report.html")
    print(f"report = {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
