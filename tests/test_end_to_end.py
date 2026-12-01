"""End-to-end: synthetic pool -> demux -> classify -> figures -> report -> gate.

Runs without minimap2, samtools, seqkit or any sequencing data, so it works
in CI and on a laptop.  Classification is driven from a synthetic PAF, which
is also the supported way to classify when the alignment was produced
elsewhere.
"""

from __future__ import annotations

import json
import random
from pathlib import Path

import pytest

from nplasmid.cli import DEFAULT_CONTRACT as CONTRACT
from nplasmid.cli import main
from nplasmid.contract import OutputContract
from nplasmid.demux import reverse_complement

SAMPLES = [
    ("P121", "ACGTTGCAACGTTGCAACGT", "GGCCTTAAGGCCTTAAGGCC"),
    ("P2045", "TTACGGCATTACGGCATTAC", "CCGGTTAACCGGTTAACCGG"),
    ("S1361", "GATCGATCGATCGATCGATC", "TTCCAAGGTTCCAAGGTTCC"),
]


def _rand_seq(n: int, rng: random.Random) -> str:
    return "".join(rng.choice("ACGT") for _ in range(n))


@pytest.fixture
def pool(tmp_path: Path) -> dict:
    rng = random.Random(20261028)
    manifest = tmp_path / "manifest.tsv"
    manifest.write_text(
        "sample_id\tleft_signature\tright_signature\tpool\n"
        + "".join(f"{s}\t{ls}\t{rs}\tPool1\n" for s, ls, rs in SAMPLES)
    )
    records, expected = [], {s: 0 for s, _, _ in SAMPLES}
    i = 0
    for sid, ls, rs in SAMPLES:
        for _ in range(40):
            i += 1
            seq = ls + _rand_seq(rng.randint(300, 900), rng) + rs
            if rng.random() < 0.5:
                seq = reverse_complement(seq)
            records.append(f"@read{i}\n{seq}\n+\n{'I' * len(seq)}\n")
            expected[sid] += 1
    for _ in range(25):  # unassignable background
        i += 1
        seq = _rand_seq(rng.randint(300, 900), rng)
        records.append(f"@read{i}\n{seq}\n+\n{'I' * len(seq)}\n")
    for _ in range(10):  # low quality, must land in qfail
        i += 1
        sid, ls, rs = SAMPLES[0]
        seq = ls + _rand_seq(400, rng) + rs
        records.append(f"@read{i}\n{seq}\n+\n{'#' * len(seq)}\n")
    rng.shuffle(records)
    fq = tmp_path / "pool.fastq"
    fq.write_text("".join(records))
    return {"fastq": fq, "manifest": manifest, "expected": expected, "root": tmp_path}


def test_demux_recovers_every_sample(pool, tmp_path) -> None:
    out = tmp_path / "run" / "demux"
    rc = main(
        [
            "demux",
            "--fastq", str(pool["fastq"]),
            "--manifest", str(pool["manifest"]),
            "--outdir", str(out),
            "--plain-fastq",
        ]
    )
    assert rc == 0

    counts = dict(
        line.split("\t")
        for line in (out / "demux_summary.tsv").read_text().strip().splitlines()[1:]
    )
    assert counts["closure_ok"] == "True"
    assert int(counts["qfail"]) == 10
    assert int(counts["no_match"]) >= 25

    per = {
        r.split("\t")[0]: int(r.split("\t")[1])
        for r in (out / "per_sample_counts.tsv").read_text().strip().splitlines()[1:]
    }
    for sid, n in pool["expected"].items():
        assert per[sid] == n, f"{sid}: expected {n} reads, got {per[sid]}"

    from nplasmid.io.fastq import count_reads

    for sid in pool["expected"]:
        p = out / "per_sample" / f"{sid}.fastq"
        assert p.exists(), "every manifest sample gets a file, even an empty one"
        assert count_reads(p) == per[sid], "file content must match the reported count"

    man = json.loads((out / "run_manifest.json").read_text())
    assert man["status"] == "completed"
    assert man["code_sha256"]
    assert man["inputs"]["fastq"]["sha256"]


def test_classify_from_paf_and_release_gate(pool, tmp_path) -> None:
    run = tmp_path / "run"
    regions = run / "regions.fa"
    regions.parent.mkdir(parents=True, exist_ok=True)
    regions.write_text(
        ">P6_region1 class=P6\n" + "ACGT" * 50 + "\n"
        ">P7_region1 class=P7\n" + "TTGC" * 50 + "\n"
    )
    # Synthetic PAF: r1 clean P6; r2 a long low-identity P7 hit masking a short
    # qualifying one; r3 nothing qualifying.
    paf = run / "aln.paf"
    paf.write_text(
        "\t".join(["r1", "500", "0", "200", "+", "P6_region1", "200", "0", "200",
                   "198", "200", "60"]) + "\n"
        + "\t".join(["r2", "500", "0", "600", "+", "P7_region1", "600", "0", "600",
                     "500", "600", "60"]) + "\n"
        + "\t".join(["r2", "500", "0", "150", "+", "P7_region1", "150", "0", "150",
                     "149", "150", "60"]) + "\n"
        + "\t".join(["r3", "500", "0", "90", "+", "P6_region1", "90", "0", "90",
                     "60", "90", "60"]) + "\n"
    )
    out = run / "classify"
    assert main(
        [
            "classify",
            "--paf", str(paf),
            "--regions", str(regions),
            "--sample-uid", "Pool1_V01",
            "--outdir", str(out),
        ]
    ) == 0

    head, row = (out / "call_summary.tsv").read_text().strip().splitlines()
    rec = dict(zip(head.split("\t"), row.split("\t"), strict=True))
    assert rec["P6"] == "1"          # r1
    assert rec["P7"] == "1"          # r2, rescued by filter-then-rank
    assert rec["ambiguous_none"] == "1"  # r3
    assert rec["n_reads_with_masked_evidence"] == "1"
    assert int(rec["classified_reads"]) == 2

    report = OutputContract.load(CONTRACT).check(run, mode="manuscript")
    assert not report.ok, "a run without figures or a report is not a release"
    names = {r.spec.name for r in report.failures}
    assert "fig1e_read_assignment" in names
    assert "html_report" in names


def test_release_gate_passes_on_a_complete_run(pool, tmp_path) -> None:
    from nplasmid.figures import panels
    from nplasmid.report import ReportBuilder, manifest_section

    run = tmp_path / "full"
    demux_out = run / "demux"
    assert main(
        [
            "demux",
            "--fastq", str(pool["fastq"]),
            "--manifest", str(pool["manifest"]),
            "--outdir", str(demux_out),
            "--plain-fastq",
        ]
    ) == 0

    counts = {
        k: int(v)
        for k, v in (
            line.split("\t")
            for line in (demux_out / "demux_summary.tsv").read_text().strip().splitlines()[1:]
        )
        if k in {"confident", "single_end", "conflict", "no_match", "qfail"}
    }

    figdir = run / "figures"
    p1 = panels.read_assignment(counts, figdir)
    p2 = panels.detection(
        [
            {"input_level": lv, "contaminant_reads": n, "pool": pool_}
            for lv, n, pool_ in [
                (0.1, 0, "Pool1"), (0.1, 2, "Pool1"), (0.1, 5, "Pool2"),
                (1.0, 18, "Pool1"), (1.0, 23, "Pool2"), (5.0, 140, "Pool2"),
            ]
        ],
        figdir,
    )
    p3 = panels.observed_vs_input(
        [
            {"input_pct": 0.1, "observed_pct": 0.21, "pool": "Pool1"},
            {"input_pct": 1.0, "observed_pct": 1.8, "pool": "Pool1"},
            {"input_pct": 5.0, "observed_pct": 8.0, "pool": "Pool2"},
            {"input_pct": 50.0, "observed_pct": 68.0, "pool": "Pool2"},
        ],
        figdir,
        background=0.017,
    )
    for p in (p1, p2, p3):
        assert p.source_data.exists()
        assert all(img.exists() for img in p.images)

    _classify_first_sample(run, demux_out)

    rb = ReportBuilder(title="NPlasmid-seq run report", subtitle="synthetic end-to-end run")
    rb.add_html("Provenance", manifest_section(demux_out / "run_manifest.json"))
    rb.add_table(
        "Read assignment",
        ["category", "reads"],
        sorted(counts.items(), key=lambda kv: -kv[1]),
        numeric=[1],
    )
    rb.add_figure("Figure 1E", figdir / "Fig1E_read_assignment.png", "Run composition.")
    rb.add_figure("Figure 2B", figdir / "Fig2B_detection.png", "Detection against threshold.")
    rb.add_figure("Figure 2C", figdir / "Fig2C_observed_vs_input.png", "Observed vs input.")
    rb.add_figure("Contamination", None, absent_reason="No contamination module in this run.")
    html = rb.write(run / "report" / "NPlasmid_seq_report.html")
    assert "Not generated" in html.read_text(), "absent outputs must say so explicitly"
    assert "data:image/png;base64," in html.read_text(), "images must be embedded"

    report = OutputContract.load(CONTRACT).check(run, mode="manuscript")
    assert report.ok, report.render_text()


# --------------------------------------------------------------------------
# helpers and tests added for 2.0.0
# --------------------------------------------------------------------------

REGIONS = (
    ">P6_region1 class=P6\n" + "ACGT" * 50 + "\n"
    ">P7_region1 class=P7\n" + "TTGC" * 50 + "\n"
)


def _paf(qname: str, target: str, matches: int, aln: int, qlen: int = 500) -> str:
    return "\t".join([qname, str(qlen), "0", str(aln), "+", target, "200", "0",
                      str(aln), str(matches), str(aln), "60"]) + "\n"


def _classify_first_sample(run: Path, demux_out: Path) -> Path:
    """Classify the first demultiplexed sample from a synthetic PAF of its reads."""
    from nplasmid.io.fastq import read_fastq

    sid = SAMPLES[0][0]
    fq = demux_out / "per_sample" / f"{sid}.fastq"
    ids = [r.rid for r in read_fastq(fq)]
    regions = run / "regions.fa"
    regions.write_text(REGIONS)
    paf = run / f"{sid}.paf"
    paf.write_text("".join(_paf(rid, "P7_region1", 195, 200) for rid in ids[:-1]))
    out = run / "classify" / sid
    assert main(["classify", "--fastq", str(fq), "--paf", str(paf), "--regions",
                 str(regions), "--sample-uid", sid, "--outdir", str(out)]) == 0
    head, row = (out / "call_summary.tsv").read_text().strip().splitlines()
    rec = dict(zip(head.split("\t"), row.split("\t"), strict=True))
    assert rec["P7"] == str(len(ids) - 1)
    assert rec["ambiguous_none"] == "1", "a read with no alignment is still counted"
    return out


def _fastq(path: Path, reads: dict[str, str]) -> Path:
    path.write_text("".join(f"@{k}\n{v}\n+\n{'I' * len(v)}\n" for k, v in reads.items()))
    return path


def test_contract_and_tests_ship_inside_the_package() -> None:
    import nplasmid

    pkg = Path(nplasmid.__file__).resolve().parent
    assert CONTRACT.is_file() and CONTRACT.is_relative_to(pkg)
    assert (pkg / "tests" / "test_end_to_end.py").is_file()


def test_exploratory_gate_passes_on_pipeline_outputs_only(pool, tmp_path) -> None:
    run = tmp_path / "run"
    demux_out = run / "demux"
    assert main(["demux", "--fastq", str(pool["fastq"]), "--manifest", str(pool["manifest"]),
                 "--outdir", str(demux_out), "--plain-fastq"]) == 0
    _classify_first_sample(run, demux_out)
    contract = OutputContract.load(CONTRACT)
    assert contract.check(run, mode="exploratory").ok
    rep = contract.check(run, mode="manuscript")
    assert not rep.ok and "fig1e_read_assignment" in {r.spec.name for r in rep.failures}
    deep = contract.check(run, mode="exploratory", deep=True)
    assert deep.ok, deep.render_text()
    assert any(i.name == "per_sample_content" and i.ok for i in deep.integrity)


def test_gate_reads_files_not_just_their_names(pool, tmp_path) -> None:
    run = tmp_path / "run"
    demux_out = run / "demux"
    assert main(["demux", "--fastq", str(pool["fastq"]), "--manifest", str(pool["manifest"]),
                 "--outdir", str(demux_out), "--plain-fastq"]) == 0
    cls = _classify_first_sample(run, demux_out)
    contract = OutputContract.load(CONTRACT)
    assert contract.check(run, mode="exploratory").ok

    man = demux_out / "run_manifest.json"
    good = man.read_text()
    man.write_text(good.replace('"status": "completed"', '"status": "failed"'))
    assert not contract.check(run, mode="exploratory").ok, "a failed run is not a release"
    man.write_text(good)

    cs = cls / "call_summary.tsv"
    head, row = cs.read_text().strip().splitlines()
    vals = row.split("\t")
    vals[head.split("\t").index("total_reads")] = "999999"
    cs.write_text(head + "\n" + "\t".join(vals) + "\n")
    rep = contract.check(run, mode="exploratory")
    assert not rep.ok and any(i.name == "classify_closure" for i in rep.integrity_failures)


def test_end_bases_requires_end_fragment_paf(tmp_path) -> None:
    regions = tmp_path / "regions.fa"
    regions.write_text(REGIONS)
    fq = _fastq(tmp_path / "reads.fastq", {"r1": "A" * 1200, "r_short": "A" * 400})
    frag = tmp_path / "frag.paf"
    frag.write_text(_paf("r1__LEFT", "P6_region1", 198, 200))
    out = tmp_path / "eq"
    assert main(["classify", "--fastq", str(fq), "--paf", str(frag), "--regions",
                 str(regions), "--sample-uid", "S1", "--end-bases", "500",
                 "--outdir", str(out)]) == 0
    head, row = (out / "call_summary.tsv").read_text().strip().splitlines()
    rec = dict(zip(head.split("\t"), row.split("\t"), strict=True))
    assert rec["analysis_mode"] == "equal_length_two_ends"
    assert (rec["too_short"], rec["P6"], rec["retained_bases"]) == ("1", "1", "1000")

    full = tmp_path / "full.paf"
    full.write_text(_paf("r1", "P6_region1", 198, 200))
    with pytest.raises(ValueError, match="not an end fragment"):
        main(["classify", "--fastq", str(fq), "--paf", str(full), "--regions",
              str(regions), "--sample-uid", "S1", "--end-bases", "500",
              "--outdir", str(tmp_path / "bad")])


def test_paf_that_does_not_belong_to_the_fastq_is_refused(tmp_path) -> None:
    regions = tmp_path / "regions.fa"
    regions.write_text(REGIONS)
    fq = _fastq(tmp_path / "reads.fastq", {"r1": "A" * 600})
    paf = tmp_path / "other.paf"
    paf.write_text(_paf("someone_else", "P6_region1", 198, 200))
    with pytest.raises(ValueError, match="do not belong together"):
        main(["classify", "--fastq", str(fq), "--paf", str(paf), "--regions",
              str(regions), "--sample-uid", "S1", "--outdir", str(tmp_path / "o")])


def test_manuscript_mode_refuses_paf_without_fastq(tmp_path) -> None:
    regions = tmp_path / "regions.fa"
    regions.write_text(REGIONS)
    paf = tmp_path / "a.paf"
    paf.write_text(_paf("r1", "P6_region1", 198, 200))
    with pytest.raises(SystemExit):
        main(["classify", "--paf", str(paf), "--regions", str(regions), "--sample-uid",
              "S1", "--mode", "manuscript", "--outdir", str(tmp_path / "o")])
    out = tmp_path / "x"
    assert main(["classify", "--paf", str(paf), "--regions", str(regions), "--sample-uid",
                 "S1", "--outdir", str(out)]) == 0
    man = json.loads((out / "run_manifest.json").read_text())
    assert man["parameters"]["read_universe"] == "paf_records_only"
    rep = OutputContract.load(CONTRACT).check(tmp_path, mode="manuscript")
    assert any(i.name == "complete_read_set" for i in rep.integrity_failures)


def test_identity_threshold_must_be_a_fraction() -> None:
    from nplasmid.classify import Thresholds

    with pytest.raises(ValueError, match="fraction"):
        Thresholds(min_identity=95)


def test_sample_ids_must_be_safe_file_names(tmp_path) -> None:
    from nplasmid.config import ManifestError, load_manifest

    sig = "ACGTACGTACGTACGTACGT"
    for bad in ("../escape", "a/b", "x:y"):
        p = tmp_path / "m.tsv"
        p.write_text(f"sample_id\tleft_signature\tright_signature\n{bad}\t{sig}\t{sig}\n")
        with pytest.raises(ManifestError):
            load_manifest(p)
    p = tmp_path / "case.tsv"
    p.write_text("sample_id\tleft_signature\tright_signature\n"
                 f"P121\t{sig}\t{sig}\np121\t{sig}\t{sig}\n")
    with pytest.raises(ManifestError, match="case-insensitively"):
        load_manifest(p)


def test_manifest_records_the_command_actually_run(pool, tmp_path) -> None:
    out = tmp_path / "d"
    argv = ["demux", "--fastq", str(pool["fastq"]), "--manifest", str(pool["manifest"]),
            "--outdir", str(out), "--plain-fastq"]
    assert main(argv) == 0
    man = json.loads((out / "run_manifest.json").read_text())
    assert man["command"].startswith("nplasmid demux ")
    assert man["tools"] == {}, "demux calls no external program"


@pytest.mark.skipif(__import__("shutil").which("minimap2") is None, reason="needs minimap2")
def test_end_bases_really_aligns_only_the_ends(tmp_path) -> None:
    """A diagnostic region in the middle of a read is invisible to a 500-bp end analysis."""
    rng = random.Random(7)
    p6, p7 = _rand_seq(600, rng), _rand_seq(600, rng)
    regions = tmp_path / "regions.fa"
    regions.write_text(f">P6_r1 class=P6\n{p6}\n>P7_r1 class=P7\n{p7}\n")
    reads = {f"r{i}": _rand_seq(1500, rng) + (p6 if i < 6 else p7) + _rand_seq(1500, rng)
             for i in range(8)}
    fq = _fastq(tmp_path / "reads.fastq", reads)
    calls = {}
    for eb in (0, 500):
        out = tmp_path / f"eb{eb}"
        assert main(["classify", "--fastq", str(fq), "--regions", str(regions),
                     "--sample-uid", "S1", "--end-bases", str(eb), "--threads", "1",
                     "--outdir", str(out)]) == 0
        head, row = (out / "call_summary.tsv").read_text().strip().splitlines()
        calls[eb] = dict(zip(head.split("\t"), row.split("\t"), strict=True))
    assert (calls[0]["P6"], calls[0]["P7"]) == ("6", "2")
    assert calls[500]["classified_reads"] == "0"
    assert calls[500]["ambiguous_none"] == "8"


def test_same_input_gives_identical_bytes_under_different_hash_seeds(pool, tmp_path) -> None:
    """Outputs must not depend on PYTHONHASHSEED (set/dict iteration order)."""
    import os
    import subprocess
    import sys

    outs = []
    for seed in ("1", "3"):
        out = tmp_path / f"seed{seed}"
        env = {**os.environ, "PYTHONHASHSEED": seed}
        subprocess.run(
            [sys.executable, "-m", "nplasmid", "demux", "--fastq", str(pool["fastq"]),
             "--manifest", str(pool["manifest"]), "--outdir", str(out)],
            check=True, env=env, capture_output=True,
        )
        outs.append(out)
    for rel in ("read_assignments.tsv", "demux_summary.tsv", "per_sample_counts.tsv"):
        assert (outs[0] / rel).read_bytes() == (outs[1] / rel).read_bytes(), rel
    for f in sorted((outs[0] / "per_sample").iterdir()):
        assert f.read_bytes() == (outs[1] / "per_sample" / f.name).read_bytes(), f.name
