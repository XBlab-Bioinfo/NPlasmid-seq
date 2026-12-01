"""Regression tests for the defects found in repository snapshot 9192a42.

Each test names the file and line of the original defect in that snapshot, reproduces the old
behaviour in a local helper so the claim can be checked rather than believed,
and then asserts that the package does not have it.  A test that only asserts
the new behaviour would pass just as well if the defect had never existed;
these fail loudly if someone reintroduces one.
"""

from __future__ import annotations

import pytest

from nplasmid.classify import (
    AMBIGUOUS_MULTI,
    AMBIGUOUS_NONE,
    Evidence,
    Thresholds,
    call_read,
)
from nplasmid.config import DemuxParams, ManifestError, SampleSpec, normalise_sequence
from nplasmid.demux import ProbeIndex, assign_read, make_probes, reverse_complement
from nplasmid.io.fastq import FastqFormatError, Read, count_reads, read_fastq, write_fastq

# --------------------------------------------------------------------------
# 1. demultiplex_reads.py:418-423 — one record dropped per sample, and the
#    statistics file reports the number that was *not* written.
# --------------------------------------------------------------------------

def _legacy_write(reads: list[str]) -> tuple[list[str], int]:
    """Verbatim arithmetic of the original ``write_fastq``."""
    if reads:
        lines = reads[:-2]
        lines.append(reads[-1].strip())
        return lines, len(reads)  # (written, reported)
    return [], 0


@pytest.mark.parametrize("n", [2, 3, 4, 5, 200, 201])
def test_legacy_write_drops_exactly_one_record(n: int) -> None:
    records = [f"@r{i}\nACGT\n+\nIIII\n" for i in range(n)]
    written, reported = _legacy_write(list(records))
    assert len(written) == n - 1, "the legacy writer should drop one record"
    assert reported == n, "the legacy statistics line should still report n"


def test_writer_count_equals_records_written(tmp_path) -> None:
    reads = [Read(rid=f"r{i}", seq="ACGT", qual="IIII", header=f"@r{i}") for i in range(5)]
    p = tmp_path / "out.fastq"
    n = write_fastq(p, reads)
    assert n == 5
    assert count_reads(p) == 5, "file content must match the reported count"


def test_demux_closure_is_asserted(tmp_path) -> None:
    """Total must equal the sum of the five categories, or the run fails."""
    from nplasmid.demux import demultiplex

    left, right = "ACGTACGTACGTACGTACGT", "TTGGCCAATTGGCCAATTGG"
    spec = SampleSpec(sample_id="S1", left_signature=left, right_signature=right)
    filler = "GGGG" * 10
    seq = left + filler + right
    fq = tmp_path / "in.fastq"
    fq.write_text("".join(f"@r{i}\n{seq}\n+\n{'I' * len(seq)}\n" for i in range(7)))
    res = demultiplex(fq, [spec], DemuxParams(), tmp_path / "out", gzip_output=False)
    res.assert_closure()
    assert res.total_reads == 7
    assert res.per_sample_written["S1"] == res.counts["confident"]


# --------------------------------------------------------------------------
# 2. demultiplex_reads.py:159-175 — ``osearch`` returned True for an absent
#    probe set, so every missing criterion counted as a match.
# --------------------------------------------------------------------------

def _legacy_osearch(seqs_used, seq_searched, match=1):
    import re

    m = 0
    if seqs_used:
        for s in seqs_used:
            if re.search(s, seq_searched):
                m += 1
                if m >= match:
                    return m
    elif not seqs_used:
        return True  # <-- fail-open
    return None


def test_legacy_matcher_fails_open_on_absent_probes() -> None:
    assert _legacy_osearch(None, "ACGT") is True
    assert _legacy_osearch([], "ACGT") is True


def test_absent_signature_cannot_produce_a_confident_call() -> None:
    """A sample with only one signature can never reach ``confident``."""
    left = "ACGTACGTACGTACGTACGT"
    spec = SampleSpec(sample_id="S1", left_signature=left)  # no right signature
    params = DemuxParams()
    idx = ProbeIndex.build([spec], params)
    seq = left + "G" * 200
    read = Read(rid="r1", seq=seq, qual="I" * len(seq), header="@r1")
    a = assign_read(read, idx, {"S1": spec}, params)
    assert a.category == "single_end"
    assert a.sample_id == "S1"


def test_sample_with_no_signature_at_all_is_rejected() -> None:
    with pytest.raises(ManifestError):
        SampleSpec(sample_id="S1")


# --------------------------------------------------------------------------
# 3. demultiplex_reads.py:240-241 vs 301-306 — ``self.l_seq`` / ``self.r_seq``
#    held the LAST sample's signatures, so every sample was scanned with the
#    last sample's window.
# --------------------------------------------------------------------------

def test_scan_window_is_per_sample() -> None:
    short_sig = "ACGTACGTACGTACGTACGT"          # 20 bp
    long_sig = "TTTT" * 15 + "CCCCCCCCCCCCCCCCCCCC"  # 80 bp, probe at the end
    a = SampleSpec(sample_id="A", left_signature=short_sig, right_signature=short_sig,
                   left_scan_window=20, right_scan_window=20)
    b = SampleSpec(sample_id="B", left_signature=long_sig, right_signature=long_sig,
                   left_scan_window=80, right_scan_window=80)
    assert a.window("left", 50) == 20
    assert b.window("left", 50) == 80, (
        "B must keep its own 80 bp window even though A was processed first"
    )
    params = DemuxParams()
    idx = ProbeIndex.build([a, b], params)
    seq = long_sig + "G" * 100 + reverse_complement(long_sig)
    read = Read(rid="r", seq=seq, qual="I" * len(seq), header="@r")
    res = assign_read(read, idx, {"A": a, "B": b}, params)
    assert res.sample_id == "B"


# --------------------------------------------------------------------------
# 4. demultiplex_reads.py:167 — probes were passed to ``re.search`` as
#    patterns, so a stray '.' in a metadata cell became a wildcard.
# --------------------------------------------------------------------------

def test_non_dna_probe_is_rejected_not_silently_treated_as_regex() -> None:
    import re

    assert re.search("AC.T", "ACGT"), "a '.' in a regex matches any base"
    with pytest.raises(ManifestError):
        normalise_sequence("AC.T", field_name="left_signature", sample_id="S1")


# --------------------------------------------------------------------------
# 5. main.py:72,254 — ``r"(P\d{4})"`` silently dropped every sample whose ID
#    was not P followed by exactly four digits.
# --------------------------------------------------------------------------

MIXED_IDS = [
    "P121", "P122", "P141", "P143", "P2045", "P2047", "P2139", "P2140",
    "P2141", "P2190", "P2194", "P2195", "P2196", "S1361", "S1387", "S1398",
]


def test_filename_pattern_would_skip_identifiers_of_other_forms() -> None:
    import re

    pat = re.compile(r"^P\d{4}\.fastq$")
    kept = [s for s in MIXED_IDS if pat.match(f"{s}.fastq")]
    dropped = sorted(set(MIXED_IDS) - set(kept))
    assert len(kept) == 9
    assert dropped == ["P121", "P122", "P141", "P143", "S1361", "S1387", "S1398"]


def test_manifest_accepts_arbitrary_sample_ids(tmp_path) -> None:
    from nplasmid.config import load_manifest

    sig = "ACGTACGTACGTACGTACGT"
    p = tmp_path / "m.tsv"
    p.write_text(
        "sample_id\tleft_signature\tright_signature\n"
        + "".join(f"{s}\t{sig}\t{sig}\n" for s in MIXED_IDS)
    )
    specs = load_manifest(p)
    assert [s.sample_id for s in specs] == MIXED_IDS


# --------------------------------------------------------------------------
# 6. classifier v1.0.1:366-372, 382-389 — rank first, filter second, so a
#    long low-identity alignment masks a short qualifying one.
# --------------------------------------------------------------------------

def _legacy_call(evidences, classes, th):
    best = {}
    for ev in evidences:
        if ev.cls not in best or ev.rank() > best[ev.cls].rank():
            best[ev.cls] = ev
    passing = [c for c in classes if c in best and th.qualifies(best[c])]
    if len(passing) == 1:
        return passing[0]
    return AMBIGUOUS_NONE if not passing else AMBIGUOUS_MULTI


def _ev(cls, matches, aln_len, mapq=60):
    return Evidence(
        region=f"{cls}_r1", cls=cls, fragment="FULL", matches=matches,
        aln_len=aln_len, mapq=mapq, qstart=0, qend=aln_len, tstart=0, tend=aln_len,
    )


def test_rank_then_filter_loses_a_true_detection() -> None:
    th = Thresholds(min_aln=100, min_identity=0.95, min_mapq=0)
    evs = [
        _ev("P6", matches=500, aln_len=600),   # identity 0.833 -> fails
        _ev("P6", matches=150, aln_len=152),   # identity 0.987 -> qualifies
    ]
    assert _legacy_call(evs, ["P6", "P7"], th) == AMBIGUOUS_NONE
    rc = call_read(evs, ["P6", "P7"], th)
    assert rc.call == "P6"
    assert rc.masked_classes == ["P6"]


def test_rank_then_filter_can_manufacture_a_confident_call() -> None:
    """The damaging direction: an ambiguous read emitted as a single class."""
    th = Thresholds(min_aln=100, min_identity=0.95, min_mapq=0)
    evs = [
        _ev("P6", matches=200, aln_len=205),   # 0.976 -> qualifies
        _ev("P7", matches=500, aln_len=600),   # 0.833 -> fails, and masks...
        _ev("P7", matches=120, aln_len=122),   # 0.984 -> ...this qualifying hit
    ]
    assert _legacy_call(evs, ["P6", "P7"], th) == "P6", "legacy emits a confident P6"
    rc = call_read(evs, ["P6", "P7"], th)
    assert rc.call == AMBIGUOUS_MULTI, "both classes qualify, so the read is ambiguous"


def test_ambiguous_is_never_counted_as_a_class() -> None:
    th = Thresholds()
    rc = call_read([], ["P6", "P7"], th)
    assert rc.call == AMBIGUOUS_NONE
    assert rc.qualifying == []


# --------------------------------------------------------------------------
# 7. read_fastq.py:17-26 — plain FASTQ opened in text mode then ``.decode``d;
#    truncated records accepted.
# --------------------------------------------------------------------------

def test_truncated_fastq_raises(tmp_path) -> None:
    p = tmp_path / "t.fastq"
    p.write_text("@r1\nACGT\n+\n")
    with pytest.raises(FastqFormatError):
        list(read_fastq(p))


def test_quality_length_mismatch_raises(tmp_path) -> None:
    p = tmp_path / "t.fastq"
    p.write_text("@r1\nACGTACGT\n+\nIII\n")
    with pytest.raises(FastqFormatError):
        list(read_fastq(p))


def test_duplicate_read_id_raises(tmp_path) -> None:
    p = tmp_path / "t.fastq"
    p.write_text("@r1\nACGT\n+\nIIII\n@r1\nACGT\n+\nIIII\n")
    with pytest.raises(FastqFormatError):
        list(read_fastq(p))


def test_plain_and_gzipped_fastq_read_identically(tmp_path) -> None:
    import gzip

    body = "@r1 extra description\nACGTACGT\n+\nIIIIIIII\n"
    plain = tmp_path / "a.fastq"
    plain.write_text(body)
    gz = tmp_path / "a.fastq.gz"
    with gzip.open(gz, "wt") as fh:
        fh.write(body)
    assert [r.rid for r in read_fastq(plain)] == [r.rid for r in read_fastq(gz)] == ["r1"]


# --------------------------------------------------------------------------
# 8. main.py:98 vs 109 — the wedge label and matplotlib's autopct used
#    different denominators, so each wedge displayed two percentages.
# --------------------------------------------------------------------------

def test_contamination_panel_uses_one_denominator(tmp_path) -> None:
    from nplasmid.figures.panels import contamination_composition

    out = contamination_composition(
        "P2202", {"cluster1": 60, "cluster2": 5}, total_reads=1000, outdir=tmp_path
    )
    rows = out.source_data.read_text().strip().splitlines()
    assert rows[0].split("\t")[4] == "fraction_of_total"
    c1 = rows[1].split("\t")
    assert c1[1] == "cluster1"
    assert abs(float(c1[4]) - 0.06) < 1e-9, "fraction must be of the sample total"


def test_below_threshold_is_not_reported_as_no_contamination(tmp_path) -> None:
    from nplasmid.figures.panels import contamination_composition

    out = contamination_composition(
        "P1", {"c1": 2}, total_reads=10000, outdir=tmp_path, detection_min_reads=3
    )
    body = out.source_data.read_text()
    assert "no contamination" not in body.lower()
    assert body.strip().splitlines()[1].split("\t")[5] == "0"  # below read threshold


# --------------------------------------------------------------------------
# 9. mk_grepseq — ``round(length/step)`` made the probe count depend on
#    floating-point rounding and discarded the window flush with the 3' end.
# --------------------------------------------------------------------------

def _legacy_probes(ref, walk, step):
    greps = [ref[step * i : walk + step * i] for i in range(round(len(ref) / step))]
    return [s for s in greps if len(s) == walk]


def _covered_positions(sig: str, probes: list[str], walk: int) -> set[int]:
    """Which bases of the signature any probe actually spans."""
    covered: set[int] = set()
    for p in probes:
        start = sig.find(p)
        while start != -1:
            covered.update(range(start, start + walk))
            start = sig.find(p, start + 1)
    return covered


def test_probe_tiling_covers_the_end_of_the_signature() -> None:
    # A non-repeating signature: with a periodic one the legacy tiling can
    # coincidentally contain the terminal k-mer, which is why this is tested
    # as positional coverage rather than string membership.
    import random

    rng = random.Random(7)
    sig = "".join(rng.choice("ACGT") for _ in range(50))
    legacy = _legacy_probes(sig, 20, 7)
    new = make_probes(sig, 20, 7)

    legacy_cov = _covered_positions(sig, legacy, 20)
    new_cov = _covered_positions(sig, new, 20)
    assert max(legacy_cov) == 47, "the legacy tiling stops 2 bases short of the end"
    assert set(range(50)) - legacy_cov == {48, 49}
    assert new_cov == set(range(50)), "every base of the signature must be covered"
    assert sig[-20:] in new
    assert all(len(p) == 20 for p in new)


# --------------------------------------------------------------------------
# 10. Quality definition: the arithmetic mean of Phred scores is not the ONT
#     per-read quality, and is always the more permissive of the two.
# --------------------------------------------------------------------------

def test_arithmetic_mean_q_overstates_read_quality() -> None:
    # Jensen's inequality: averaging Phred scores always gives a number at
    # least as large as converting to error probabilities, averaging those,
    # and converting back, which is what the basecaller reports.
    qual = "".join(chr(33 + q) for q in ([30] * 90 + [2] * 10))
    r = Read(rid="r", seq="A" * 100, qual=qual, header="@r")
    assert r.mean_q_phred() > r.mean_q_ont()

    # A read that straddles a Q>=10 gate: it passes on the arithmetic mean
    # and fails on the ONT definition.
    qual2 = "".join(chr(33 + q) for q in ([12] * 85 + [1] * 15))
    r2 = Read(rid="r2", seq="A" * 100, qual=qual2, header="@r2")
    assert r2.mean_q_phred() > 10 > r2.mean_q_ont(), (
        f"arithmetic={r2.mean_q_phred():.2f} ont={r2.mean_q_ont():.2f}"
    )


# --------------------------------------------------------------------------
# --terminal-scan must take effect for every end the manifest does not set.
# In the 2026-11-05 candidate the window silently fell back to the signature
# length, so `--terminal-scan 50` with 40-nt signatures searched only 40 nt
# while the run manifest recorded 50.
# --------------------------------------------------------------------------

def test_terminal_scan_applies_when_the_manifest_sets_no_window() -> None:
    import random

    rng = random.Random(3)
    left = "".join(rng.choice("ACGT") for _ in range(40))
    right = "".join(rng.choice("ACGT") for _ in range(40))
    spec = SampleSpec(sample_id="S1", left_signature=left, right_signature=right)
    assert spec.window("left", 50) == 50
    assert spec.window("left", 30) == 40, "never narrower than the signature itself"
    hits = {}
    for scan in (40, 50):
        params = DemuxParams(default_scan_window=scan)
        idx = ProbeIndex.build([spec], params)
        found = []
        for shift in range(31):  # extra bases before the cut site
            seq = "".join(rng.choice("ACGT") for _ in range(shift)) + left + "G" * 300 + right
            r = Read(rid=f"s{shift}", seq=seq, qual="I" * len(seq), header=f"@s{shift}")
            found.append(assign_read(r, idx, {"S1": spec}, params).category == "confident")
        hits[scan] = max(i for i, ok in enumerate(found) if ok)
    assert hits[40] == 20 and hits[50] == 30


def test_tied_ends_are_reported_deterministically() -> None:
    """A read whose left end matches two samples equally is a conflict, labelled A|B."""
    shared = "ACGTTGCAAGGCTTACCGATGCATGCAAGT"  # both samples start with these 30 nt
    a = SampleSpec(sample_id="A", left_signature=shared + "TTTTTGGGGG",
                   right_signature="CCATGGCATCGATCGGATCCAAGCTTGCAT")
    b = SampleSpec(sample_id="B", left_signature=shared + "AAAAACCCCC",
                   right_signature="GGTACCGAGCTCGAATTCACTGGCCGTCGT")
    params = DemuxParams()
    idx = ProbeIndex.build([b, a], params)
    seq = shared + "G" * 300
    r = Read(rid="r", seq=seq, qual="I" * len(seq), header="@r")
    res = assign_read(r, idx, {"B": b, "A": a}, params)
    assert res.category == "conflict"
    assert res.left_sample == "A|B"
