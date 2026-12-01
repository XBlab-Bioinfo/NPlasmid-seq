"""Terminal-signature demultiplexing.

Reads are addressed by the paired terminal sequences created when Cas9-RNP
linearises the plasmid at programmed backbone coordinates.  There is no
barcode: the cut site *is* the address.

Design rules
------------
* An absent probe set never counts as a match; what happens to a sample with
  only one signature is governed by :attr:`DemuxParams.absent_probe_policy`.
* The scan window comes from the :class:`SampleSpec` being tested, never
  from whichever sample was processed last.
* Probes are matched literally through an inverted k-mer index, never as
  regular expressions.
* Assignment is single-valued: a read is written to at most one sample, and
  disagreement between the two ends is reported as ``conflict``.
* Counts come from :attr:`~nplasmid.io.fastq.FastqWriter.n_written`, and the
  closure identity is asserted before anything is reported.

Known limitation: addressing assumes each sample has its own terminal
signatures.  If two samples share an identical end (a combinatorial
left x right design), the shared end ties and the read is reported as
``conflict``.  ``n_probes_shared_between_samples`` in ``demux_summary.tsv``
reports how many probes are shared in a manifest.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from collections.abc import Iterable, Iterator, Mapping
from dataclasses import dataclass, field
from pathlib import Path
from typing import Literal

from .config import DemuxParams, SampleSpec
from .io.fastq import FastqWriter, Read, read_fastq

_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")

Category = Literal["confident", "single_end", "conflict", "no_match", "qfail"]
CATEGORIES: tuple[Category, ...] = (
    "confident",
    "single_end",
    "conflict",
    "no_match",
    "qfail",
)


def reverse_complement(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


def make_probes(signature: str, probe_len: int, probe_step: int) -> list[str]:
    """Tile ``signature`` with ``probe_len``-mers every ``probe_step`` bases.

    The legacy expression was
    ``[ref[s+step*i : walk+step*i] for i in range(round(length/step))]``
    followed by a filter that discarded windows shorter than ``walk``.  With
    a 50 bp signature, a 20 bp probe and a 7 bp step that generates seven
    candidates and throws two away; ``round`` also makes the candidate count
    depend on floating-point rounding.  The range below yields exactly the
    windows that fit, and always includes the final one flush with the end of
    the signature so the 3' extremity of the signature is covered.
    """
    if probe_len <= 0 or probe_step <= 0:
        raise ValueError("probe_len and probe_step must be positive")
    if len(signature) < probe_len:
        return []
    starts = list(range(0, len(signature) - probe_len + 1, probe_step))
    last = len(signature) - probe_len
    if starts[-1] != last:
        starts.append(last)
    return [signature[s : s + probe_len] for s in starts]


@dataclass(slots=True)
class ProbeIndex:
    """Inverted index from probe k-mer to the sample ends that contain it.

    Every ``probe_len``-mer of a terminal window is looked up once in a dict,
    so the cost per read depends on the window width and not on the number of
    multiplexed samples.  Matching is exact and literal.

    Measured on 6,000 synthetic reads (24.3 Mbp) across 16 samples, against a
    reimplementation of the earlier per-sample ``re.search`` loop doing the
    same work: 2.05 s versus 0.39 s for the matching step alone.  This is a
    micro-benchmark of the matcher, not an end-to-end timing; end-to-end
    wall time on real pools is dominated by FASTQ compression (see
    ``docs/BENCHMARK.md``).

    Two alternatives were measured and rejected: compiling all probes into one
    regular-expression alternation (slower; Python's ``re`` tries the
    alternatives in turn) and optimising the scan alone (the scan was never
    the hot spot on multi-kilobase reads; reverse-complementing whole reads
    was, which is why only the terminal windows are reverse-complemented).
    The per-read mean quality is still computed over the whole read.
    """

    probe_len: int
    table: dict[str, set[tuple[str, str]]] = field(default_factory=lambda: defaultdict(set))
    n_probes: int = 0
    shared: dict[str, set[tuple[str, str]]] = field(default_factory=dict)

    @classmethod
    def build(
        cls,
        samples: Iterable[SampleSpec],
        params: DemuxParams,
    ) -> ProbeIndex:
        idx = cls(probe_len=params.probe_len)
        for spec in samples:
            for end, sig in (("left", spec.left_signature), ("right", spec.right_signature)):
                if not sig:
                    continue
                win = spec.window(end, params.default_scan_window)  # type: ignore[arg-type]
                if win < params.probe_len or len(sig) < params.probe_len:
                    raise ValueError(
                        f"sample {spec.sample_id!r}: {end} end can never match "
                        f"(signature {len(sig)} nt, scan window {win} nt, "
                        f"probe_len {params.probe_len})"
                    )
            for end, sig in (("left", spec.left_signature), ("right", spec.right_signature)):
                if not sig:
                    continue
                for probe in make_probes(sig, params.probe_len, params.probe_step):
                    idx.table[probe].add((spec.sample_id, end))
                    idx.n_probes += 1
        idx.shared = {k: v for k, v in idx.table.items() if len(v) > 1}
        return idx

    def lookup_window(self, window: str) -> Counter[tuple[str, str]]:
        """Count probe hits per (sample_id, end) inside ``window``."""
        hits: Counter[tuple[str, str]] = Counter()
        for owner, positions in self.lookup_positions(window).items():
            hits[owner] = len(positions)
        return hits

    def lookup_positions(self, window: str) -> dict[tuple[str, str], list[int]]:
        """Map (sample_id, end) to the offsets at which its probes occur.

        One pass over ``window`` serves every sample at once.  Offsets are
        returned so that a per-sample scan window can be applied afterwards
        without re-scanning, which is what keeps the cost independent of the
        number of multiplexed samples.
        """
        out: dict[tuple[str, str], list[int]] = defaultdict(list)
        k = self.probe_len
        n = len(window)
        if n < k:
            return out
        get = self.table.get
        for i in range(n - k + 1):
            owners = get(window[i : i + k])
            if owners is not None:
                for owner in owners:
                    out[owner].append(i)
        return out


@dataclass(frozen=True, slots=True)
class Assignment:
    """The outcome of addressing one read."""

    read_id: str
    category: Category
    sample_id: str | None
    orientation: str | None
    left_sample: str | None
    right_sample: str | None
    left_hits: int
    right_hits: int
    length: int
    mean_q: float


def _best_owner(
    hits: Counter[tuple[str, str]],
    end: str,
    min_hits: int,
) -> tuple[str | None, int, bool]:
    """Return (sample_id, hit_count, ambiguous) for one end.

    ``ambiguous`` is True when two different samples tie on the same end,
    which must not be resolved arbitrarily: it is reported as a conflict.
    """
    per_sample = Counter({s: n for (s, e), n in hits.items() if e == end})
    if not per_sample:
        return None, 0, False
    # Sort explicitly: Counter.most_common() breaks ties by insertion order,
    # which here follows set iteration order and therefore Python's per-process
    # hash seed, so the reported name of a tied end changed from run to run.
    ranked = sorted(per_sample.items(), key=lambda kv: (-kv[1], kv[0]))
    top_id, top_n = ranked[0]
    if top_n < min_hits:
        return None, top_n, False
    tied = [s for s, n in ranked if n == top_n]
    if len(tied) > 1:
        return "|".join(tied), top_n, True  # reported as e.g. "V08|V09"
    return top_id, top_n, False


def assign_read(
    read: Read,
    index: ProbeIndex,
    samples: Mapping[str, SampleSpec],
    params: DemuxParams,
) -> Assignment:
    """Address a single read.

    Both orientations are always evaluated and the better-supported one wins.
    The legacy code used ``if forward: ... elif reverse: ...``, so a read that
    matched the forward left probe but then failed a downstream check was
    never tested in the reverse orientation at all.
    """
    mean_q = read.mean_q_ont() if params.quality_definition == "ont" else read.mean_q_phred()
    if mean_q < params.min_mean_q:
        return Assignment(
            read_id=read.rid,
            category="qfail",
            sample_id=None,
            orientation=None,
            left_sample=None,
            right_sample=None,
            left_hits=0,
            right_hits=0,
            length=read.length,
            mean_q=mean_q,
        )

    best: Assignment | None = None
    best_score = (-1, -1)

    # Widest window any sample asks for.  Both ends are scanned once at this
    # width and each sample's own window is then applied to the offsets, so
    # the per-read cost does not grow with the number of samples.
    max_left = max(s.window("left", params.default_scan_window) for s in samples.values())
    max_right = max(s.window("right", params.default_scan_window) for s in samples.values())
    k = index.probe_len
    seq = read.seq
    lw = min(max_left, len(seq))
    rw = min(max_right, len(seq))

    # Only the terminal windows are reverse-complemented.  Reverse-complementing
    # the whole read, as the legacy code did, costs O(read length) per read and
    # on 2-6 kb plasmid reads that dominated everything else; the identities
    # rc(s)[:w] == rc(s[-w:]) and rc(s)[-w:] == rc(s[:w]) make it unnecessary.
    windows = (
        ("+", seq[:lw], seq[-rw:] if rw else ""),
        ("-", reverse_complement(seq[-lw:]) if lw else "",
              reverse_complement(seq[:rw]) if rw else ""),
    )

    for orientation, left_sub, right_sub in windows:
        left_pos = index.lookup_positions(left_sub)
        right_pos = index.lookup_positions(right_sub)
        n_right = len(right_sub)

        left_counter: Counter[tuple[str, str]] = Counter()
        right_counter: Counter[tuple[str, str]] = Counter()
        for (sid, end), offsets in left_pos.items():
            if end != "left" or sid not in samples:
                continue
            w = samples[sid].window("left", params.default_scan_window)
            n = sum(1 for o in offsets if o + k <= w)
            if n:
                left_counter[(sid, "left")] = n
        for (sid, end), offsets in right_pos.items():
            if end != "right" or sid not in samples:
                continue
            w = samples[sid].window("right", params.default_scan_window)
            # distance of the probe's 5' base from the read end
            n = sum(1 for o in offsets if (n_right - o) <= w)
            if n:
                right_counter[(sid, "right")] = n

        l_id, l_n, l_tie = _best_owner(left_counter, "left", params.min_probe_hits)
        r_id, r_n, r_tie = _best_owner(right_counter, "right", params.min_probe_hits)

        category, sample_id = _categorise(
            l_id, r_id, l_tie, r_tie, samples, params
        )
        score = (
            {"confident": 3, "single_end": 2, "conflict": 1, "no_match": 0}[category],
            l_n + r_n,
        )
        if score > best_score:
            best_score = score
            best = Assignment(
                read_id=read.rid,
                category=category,
                sample_id=sample_id,
                orientation=orientation if category != "no_match" else None,
                left_sample=l_id,
                right_sample=r_id,
                left_hits=l_n,
                right_hits=r_n,
                length=read.length,
                mean_q=mean_q,
            )

    assert best is not None
    return best


def _categorise(
    l_id: str | None,
    r_id: str | None,
    l_tie: bool,
    r_tie: bool,
    samples: Mapping[str, SampleSpec],
    params: DemuxParams,
) -> tuple[Category, str | None]:
    if l_tie or r_tie:
        return "conflict", None
    if l_id and r_id:
        if l_id == r_id:
            return "confident", l_id
        return "conflict", None
    single = l_id or r_id
    if single is None:
        return "no_match", None

    # Only one end matched.  Whether that is acceptable depends on whether the
    # sample even has a signature at the other end.  The legacy code treated a
    # missing probe set as a match, which turned every such sample into a
    # one-ended matcher without saying so.
    spec = samples[single]
    other_present = (
        spec.right_signature is not None if l_id else spec.left_signature is not None
    )
    if not other_present:
        policy = params.absent_probe_policy
        if policy == "error":
            raise ValueError(
                f"sample {single!r} has no signature at the opposite end and "
                f"absent_probe_policy='error'"
            )
        if policy == "skip_sample":
            return "no_match", None
        # require_other_end: a one-ended sample can only ever be single_end.
        return "single_end", single
    if params.require_both_ends:
        return "single_end", single
    return "confident", single


@dataclass(slots=True)
class DemuxResult:
    """Counts and output paths from one demultiplexing run."""

    total_reads: int
    counts: Counter[str]
    per_sample_written: dict[str, int]
    per_sample_paths: dict[str, Path]
    assignments_path: Path | None
    index_probes: int
    shared_probes: int
    per_sample_sha256: dict[str, str] = field(default_factory=dict)

    def closure_ok(self) -> bool:
        return self.total_reads == sum(self.counts[c] for c in CATEGORIES)

    def assert_closure(self) -> None:
        """Total must equal the sum of the five mutually exclusive categories.

        This identity, and the identity between records written and
        confident reads, is checked before any number leaves the function.
        """
        got = sum(self.counts[c] for c in CATEGORIES)
        if got != self.total_reads:
            raise AssertionError(
                "demultiplexing counts do not close: "
                f"total={self.total_reads} but "
                + " + ".join(f"{c}={self.counts[c]}" for c in CATEGORIES)
                + f" = {got}"
            )
        written = sum(self.per_sample_written.values())
        if written != self.counts["confident"]:
            raise AssertionError(
                f"records written ({written}) != confident reads "
                f"({self.counts['confident']}); the per-sample FASTQ files do "
                f"not match the summary"
            )


def iter_assignments(
    fastq: str | Path,
    samples: list[SampleSpec],
    params: DemuxParams,
) -> Iterator[tuple[Read, Assignment]]:
    index = ProbeIndex.build(samples, params)
    by_id = {s.sample_id: s for s in samples}
    for read in read_fastq(fastq):
        yield read, assign_read(read, index, by_id, params)


def demultiplex(
    fastq: str | Path,
    samples: list[SampleSpec],
    params: DemuxParams,
    outdir: str | Path,
    *,
    write_assignments: bool = True,
    gzip_output: bool = True,
    gzip_level: int = 6,
) -> DemuxResult:
    """Run demultiplexing and write one FASTQ per sample.

    Every sample in the manifest gets an output file, including samples that
    received no reads: an empty file is evidence that the sample was
    processed, whereas an absent file is indistinguishable from a sample the
    pipeline never saw.
    """
    outdir = Path(outdir)
    (outdir / "per_sample").mkdir(parents=True, exist_ok=True)

    index = ProbeIndex.build(samples, params)
    by_id = {s.sample_id: s for s in samples}

    suffix = ".fastq.gz" if gzip_output else ".fastq"
    writers: dict[str, FastqWriter] = {}
    paths: dict[str, Path] = {}
    for s in samples:
        p = outdir / "per_sample" / f"{s.sample_id}{suffix}"
        paths[s.sample_id] = p
        writers[s.sample_id] = FastqWriter(p, gzip_level=gzip_level).__enter__()

    counts: Counter[str] = Counter()
    total = 0
    apath = outdir / "read_assignments.tsv" if write_assignments else None
    afh = open(apath, "w", encoding="utf-8", newline="\n") if apath else None  # noqa: SIM115
    try:
        if afh:
            afh.write(
                "read_id\tcategory\tsample_id\torientation\tleft_sample\t"
                "right_sample\tleft_hits\tright_hits\tlength\tmean_q\n"
            )
        for read in read_fastq(fastq):
            total += 1
            a = assign_read(read, index, by_id, params)
            counts[a.category] += 1
            if a.category == "confident" and a.sample_id:
                out_read = read
                if a.orientation == "-":
                    out_read = Read(
                        rid=read.rid,
                        seq=reverse_complement(read.seq),
                        qual=read.qual[::-1],
                        header=read.header,
                    )
                writers[a.sample_id].write(out_read)
            if afh:
                afh.write(
                    f"{a.read_id}\t{a.category}\t{a.sample_id or '.'}\t"
                    f"{a.orientation or '.'}\t{a.left_sample or '.'}\t"
                    f"{a.right_sample or '.'}\t{a.left_hits}\t{a.right_hits}\t"
                    f"{a.length}\t{a.mean_q:.3f}\n"
                )
    finally:
        if afh:
            afh.close()
        for w in writers.values():
            w.__exit__()

    result = DemuxResult(
        total_reads=total,
        counts=counts,
        per_sample_written={k: w.n_written for k, w in writers.items()},
        per_sample_paths=paths,
        assignments_path=apath,
        index_probes=index.n_probes,
        shared_probes=len(index.shared),
        per_sample_sha256={k: w.content_sha256 for k, w in writers.items()},
    )
    result.assert_closure()
    return result
