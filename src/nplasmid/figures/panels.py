"""Figure panels.

Every panel writes its own source-data table next to the image.  A figure
whose numbers exist only inside a PNG cannot be checked, and at revision time
someone re-derives them and gets a slightly different answer.  The rule here
is: one function, one panel, one ``*_source_data.tsv``.

Panels provided
---------------
``read_assignment``   stacked composition of a demultiplexing run (Fig 1E)
``detection``         per-sample contaminant read counts against the
                      detection threshold, on a log axis (Fig 2B)
``observed_vs_input`` observed against input fraction, log-log, grouped
                      (Fig 2C)
``length_control``    full-length against equal-length comparison (Fig 2G)
``contamination_composition``
                      per-sample composition chart with one percentage per
                      wedge and an explicit "none above threshold" state
``length_distribution``
                      read-length histogram of one sample
"""

from __future__ import annotations

import csv
import math
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path

from . import theme


def _write_source_data(path: Path, header: Sequence[str], rows: Iterable[Sequence[object]]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        for r in rows:
            w.writerow(r)
    return path


@dataclass(slots=True)
class PanelOutput:
    stem: str
    images: list[Path]
    source_data: Path


def read_assignment(
    counts: Mapping[str, int],
    outdir: str | Path,
    *,
    stem: str = "Fig1E_read_assignment",
    title: str = "Read assignment",
    subtitle: str = "",
    order: Sequence[str] = ("confident", "single_end", "conflict", "no_match", "qfail"),
) -> PanelOutput:
    """Composition of one demultiplexing run as a single stacked bar."""
    outdir = Path(outdir)
    cats = [c for c in order if c in counts]
    total = sum(counts[c] for c in cats)
    if total == 0:
        raise ValueError("read_assignment: all categories are zero; nothing to plot")

    fig, ax = theme.new_figure("bar")
    left = 0.0
    for i, c in enumerate(cats):
        v = counts[c]
        pct = 100.0 * v / total
        ax.barh(
            [0],
            [pct],
            left=[left],
            height=0.52,
            color=theme.PALETTE[i % len(theme.PALETTE)],
            edgecolor="white",
            linewidth=0.8,
            label=f"{c.replace('_', ' ')}  {v:,} ({pct:.1f}%)",
        )
        if pct >= 7:
            ax.text(
                left + pct / 2,
                0,
                f"{pct:.1f}%",
                ha="center",
                va="center",
                color="white",
                fontsize=7.5,
                fontweight="bold",
            )
        left += pct

    ax.set_xlim(0, 100)
    ax.set_ylim(-0.38, 0.38)
    ax.set_yticks([])
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("Percentage of reads (%)")
    theme.label_axes(
        ax,
        title=title,
        subtitle=subtitle or f"{total:,} reads in total",
    )
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.62), ncol=3)

    images = theme.save(fig, outdir, stem)
    sd = _write_source_data(
        outdir / f"{stem}_source_data.tsv",
        ["category", "reads", "percent_of_total"],
        [[c, counts[c], f"{100.0 * counts[c] / total:.4f}"] for c in cats]
        + [["total", total, "100.0000"]],
    )
    return PanelOutput(stem=stem, images=images, source_data=sd)


def detection(
    rows: Sequence[Mapping[str, object]],
    outdir: str | Path,
    *,
    stem: str = "Fig2B_detection",
    threshold: int = 3,
    level_key: str = "input_level",
    count_key: str = "contaminant_reads",
    group_key: str | None = None,
    title: str = "Contaminant detection",
    ylabel: str = "Contaminant-class reads per sample",
    xlabel: str = "Input fraction",
) -> PanelOutput:
    """Per-sample contaminant counts against the detection threshold.

    A sample is *detected* when its contaminant-class read count reaches
    ``threshold``.  The threshold is drawn, the detected fraction is annotated
    per level, and zero counts are shown on the axis floor rather than being
    dropped by the log scale, because silently removing zeros from a
    detection figure removes exactly the cases the figure is about.
    """
    outdir = Path(outdir)
    if not rows:
        raise ValueError("detection: no rows")

    levels: list[object] = []
    for r in rows:
        if r[level_key] not in levels:
            levels.append(r[level_key])
    levels.sort(key=lambda v: float(v))  # type: ignore[arg-type]

    groups: list[object] = []
    if group_key:
        for r in rows:
            if r[group_key] not in groups:
                groups.append(r[group_key])

    fig, ax = theme.new_figure("wide")
    floor = 0.5  # where a zero is drawn on a log axis
    rng_state = 0
    detected: list[tuple[int, int, int]] = []

    for i, lv in enumerate(levels):
        sub = [r for r in rows if r[level_key] == lv]
        for r in sub:
            n = int(r[count_key])  # type: ignore[arg-type]
            y = max(n, floor) if n > 0 else floor
            gi = groups.index(r[group_key]) if group_key else 0  # type: ignore[index]
            rng_state = (rng_state * 1103515245 + 12345) & 0x7FFFFFFF
            jitter = (rng_state / 0x7FFFFFFF - 0.5) * 0.30
            ax.plot(
                [i + jitter],
                [y],
                marker=theme.MARKERS[gi % len(theme.MARKERS)],
                color=theme.PALETTE[gi % len(theme.PALETTE)],
                markeredgecolor="white",
                markeredgewidth=0.6,
                linestyle="none",
                alpha=0.9,
                zorder=3,
            )
        detected.append((i, sum(1 for r in sub if int(r[count_key]) >= threshold), len(sub)))

    ax.axhline(threshold, color=theme.INK, linewidth=1.0, linestyle=(0, (4, 2)), zorder=2)
    ax.set_yscale("log")
    ax.set_xticks(range(len(levels)))
    ax.set_xticklabels([str(v) for v in levels])
    ax.set_xlim(-0.6, len(levels) - 0.4)

    # Headroom for the per-level detected fractions, so they sit inside the
    # axes instead of colliding with the title.
    top = max(max(int(r[count_key]) for r in rows), threshold)  # type: ignore[arg-type]
    ax.set_ylim(floor * 0.7, top * 6.0)
    for i, det, n in detected:
        ax.text(
            i,
            0.955,
            f"{det}/{n}",
            transform=ax.get_xaxis_transform(),
            ha="center",
            va="top",
            fontsize=7.5,
            fontweight="bold",
            color=theme.INK,
        )
    ax.text(
        len(levels) - 0.52,
        threshold * 1.2,
        f"detection threshold = {threshold} reads",
        ha="right",
        va="bottom",
        fontsize=7.2,
        color=theme.INK,
    )
    theme.label_axes(ax, x=xlabel, y=ylabel, title=title,
                     subtitle="each point is one sample; detected / total above each level")
    if group_key and len(groups) > 1:
        from matplotlib.lines import Line2D

        ax.legend(
            handles=[
                Line2D(
                    [], [], linestyle="none",
                    marker=theme.MARKERS[i % len(theme.MARKERS)],
                    color=theme.PALETTE[i % len(theme.PALETTE)],
                    label=str(g),
                )
                for i, g in enumerate(groups)
            ],
            loc="upper center",
            bbox_to_anchor=(0.5, -0.20),
            ncol=min(len(groups), 4),
        )

    images = theme.save(fig, outdir, stem)
    header = [level_key, count_key, "detected_at_threshold"] + ([group_key] if group_key else [])
    sd = _write_source_data(
        outdir / f"{stem}_source_data.tsv",
        header,
        [
            [r[level_key], r[count_key], int(int(r[count_key]) >= threshold)]  # type: ignore[arg-type]
            + ([r[group_key]] if group_key else [])  # type: ignore[index]
            for r in rows
        ],
    )
    return PanelOutput(stem=stem, images=images, source_data=sd)


def observed_vs_input(
    rows: Sequence[Mapping[str, object]],
    outdir: str | Path,
    *,
    stem: str = "Fig2C_observed_vs_input",
    input_key: str = "input_pct",
    observed_key: str = "observed_pct",
    group_key: str | None = "pool",
    title: str = "Observed against input fraction",
    xlabel: str = "Input fraction (mol %)",
    ylabel: str = "Observed fraction (% of classified reads)",
    background: float | None = None,
) -> PanelOutput:
    """Log-log observed-against-input, grouped, with an identity reference."""
    outdir = Path(outdir)
    pts = [r for r in rows if float(r[input_key]) > 0]  # type: ignore[arg-type]
    if not pts:
        raise ValueError("observed_vs_input: no points with a positive input fraction")

    groups: list[object] = []
    if group_key:
        for r in pts:
            if r[group_key] not in groups:
                groups.append(r[group_key])

    fig, ax = theme.new_figure("square")
    xs = [float(r[input_key]) for r in pts]  # type: ignore[arg-type]
    ys = [float(r[observed_key]) for r in pts]  # type: ignore[arg-type]
    positive_y = [y for y in ys if y > 0]
    lo = min(min(xs), min(positive_y) if positive_y else min(xs)) * 0.5
    if background is not None and background > 0:
        lo = min(lo, background * 0.5)  # the band must be visible, not clipped away
    hi = max(max(xs), max(ys)) * 2.0
    ax.plot([lo, hi], [lo, hi], color=theme.MUTED, linewidth=0.9,
            linestyle=(0, (3, 2)), zorder=1, label="identity")

    if background is not None and background > 0:
        ax.axhspan(lo, background, color=theme.LIGHT, zorder=0)
        ax.text(hi * 0.9, background * 1.1, f"background {background:g}%",
                ha="right", va="bottom", fontsize=7.0, color=theme.MUTED, zorder=4)

    for i, g in enumerate(groups or [None]):
        sub = [r for r in pts if (r[group_key] == g if group_key else True)]  # type: ignore[index]
        ax.plot(
            [float(r[input_key]) for r in sub],  # type: ignore[arg-type]
            [max(float(r[observed_key]), lo) for r in sub],  # type: ignore[arg-type]
            marker=theme.MARKERS[i % len(theme.MARKERS)],
            color=theme.PALETTE[i % len(theme.PALETTE)],
            linestyle="none",
            markeredgecolor="white",
            markeredgewidth=0.6,
            label=str(g) if g is not None else None,
            zorder=3,
        )

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_aspect("equal", adjustable="box")
    theme.label_axes(ax, x=xlabel, y=ylabel, title=title)
    ax.legend(loc="upper left")

    images = theme.save(fig, outdir, stem)
    header = [input_key, observed_key] + ([group_key] if group_key else [])
    sd = _write_source_data(
        outdir / f"{stem}_source_data.tsv",
        header,
        [
            [r[input_key], r[observed_key]] + ([r[group_key]] if group_key else [])  # type: ignore[index]
            for r in pts
        ],
    )
    return PanelOutput(stem=stem, images=images, source_data=sd)


def length_control(
    rows: Sequence[Mapping[str, object]],
    outdir: str | Path,
    *,
    stem: str = "Fig2G_length_control",
    sample_key: str = "sample_id",
    full_key: str = "full_length",
    equal_key: str = "equal_length",
    title: str = "Full-length against equal-length analysis",
    ylabel: str = "Observed fraction (%)",
) -> PanelOutput:
    """Paired comparison, drawn as connected pairs rather than two bars.

    Only samples with both values are plotted, and the number of samples
    dropped for lacking one of them is stated on the panel.
    """
    outdir = Path(outdir)
    paired = [
        r
        for r in rows
        if r.get(full_key) not in (None, "", "NA") and r.get(equal_key) not in (None, "", "NA")
    ]
    dropped = len(rows) - len(paired)
    if not paired:
        raise ValueError("length_control: no complete pairs")

    fig, ax = theme.new_figure("wide")
    for r in paired:
        a, b = float(r[full_key]), float(r[equal_key])  # type: ignore[arg-type]
        ax.plot([0, 1], [a, b], color=theme.MUTED, linewidth=0.7, alpha=0.7, zorder=2)
        ax.plot([0], [a], marker="o", color=theme.PALETTE[0], markeredgecolor="white",
                markeredgewidth=0.6, zorder=3)
        ax.plot([1], [b], marker="s", color=theme.PALETTE[1], markeredgecolor="white",
                markeredgewidth=0.6, zorder=3)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["full length", "equal length"])
    ax.set_xlim(-0.35, 1.35)
    sub = f"{len(paired)} paired samples"
    if dropped:
        sub += f"; {dropped} sample(s) without both values are not shown"
    theme.label_axes(ax, y=ylabel, title=title, subtitle=sub)

    images = theme.save(fig, outdir, stem)
    sd = _write_source_data(
        outdir / f"{stem}_source_data.tsv",
        [sample_key, full_key, equal_key, "delta"],
        [
            [
                r.get(sample_key, ""),
                r[full_key],
                r[equal_key],
                f"{float(r[equal_key]) - float(r[full_key]):.6g}",  # type: ignore[arg-type]
            ]
            for r in paired
        ],
    )
    return PanelOutput(stem=stem, images=images, source_data=sd)


def contamination_composition(
    sample_id: str,
    cluster_reads: Mapping[str, int],
    total_reads: int,
    outdir: str | Path,
    *,
    threshold_fraction: float = 0.005,
    detection_min_reads: int = 3,
    stem: str | None = None,
) -> PanelOutput:
    """Per-sample contamination composition.

    Every wedge shows one percentage, of the sample total.  The reporting
    threshold (fraction of reads) and the detection threshold (number of
    reads) are named and applied separately, and a sample with no cluster
    above both is drawn as an explicit "none above threshold" state, which
    is not the same as "no contamination".
    """
    outdir = Path(outdir)
    stem = stem or f"{sample_id}_contamination_composition"
    if total_reads <= 0:
        raise ValueError(f"{sample_id}: total_reads must be positive, got {total_reads}")

    rows = []
    for name, n in sorted(cluster_reads.items(), key=lambda kv: -kv[1]):
        frac = n / total_reads
        rows.append(
            {
                "cluster": name,
                "reads": n,
                "fraction_of_total": frac,
                "reaches_read_threshold": n >= detection_min_reads,
                "reaches_fraction_threshold": frac >= threshold_fraction,
            }
        )
    reportable = [r for r in rows if r["reaches_fraction_threshold"] and r["reaches_read_threshold"]]

    fig, ax = theme.new_figure("square")
    if reportable:
        sizes = [r["reads"] for r in reportable]
        other = total_reads - sum(sizes)
        labels = [
            f"{r['cluster']}\n{r['reads']:,} reads ({100 * r['fraction_of_total']:.2f}% of sample)"
            for r in reportable
        ]
        colors = [theme.PALETTE[i % len(theme.PALETTE)] for i in range(len(reportable))]
        if other > 0:
            sizes.append(other)
            labels.append(f"on-target / unflagged\n{other:,} reads "
                          f"({100 * other / total_reads:.2f}% of sample)")
            colors.append(theme.LIGHT)
        ax.pie(
            sizes,
            labels=labels,
            colors=colors,
            startangle=90,
            counterclock=False,
            wedgeprops={"edgecolor": "white", "linewidth": 1.0},
            textprops={"fontsize": 7.0},
        )
        sub = f"{len(reportable)} cluster(s) above threshold"
    else:
        ax.pie(
            [1],
            colors=[theme.LIGHT],
            wedgeprops={"edgecolor": "white", "linewidth": 1.0},
        )
        ax.text(
            0,
            0,
            "no cluster above\nreporting threshold",
            ha="center",
            va="center",
            fontsize=8.5,
            color=theme.INK,
        )
        sub = "not the same as 'no contamination'"
    ax.set_aspect("equal")
    ax.grid(visible=False)
    ax.set_title(f"{sample_id}", loc="left")
    ax.text(
        0.0,
        1.02,
        f"{sub} | reporting >= {100 * threshold_fraction:g}% of {total_reads:,} reads "
        f"and >= {detection_min_reads} reads",
        transform=ax.transAxes,
        fontsize=6.8,
        color=theme.MUTED,
        ha="left",
        va="bottom",
    )

    images = theme.save(fig, outdir, stem)
    sd = _write_source_data(
        outdir / f"{stem}_source_data.tsv",
        [
            "sample_id",
            "cluster",
            "reads",
            "sample_total_reads",
            "fraction_of_total",
            "reaches_read_threshold",
            "reaches_fraction_threshold",
        ],
        [
            [
                sample_id,
                r["cluster"],
                r["reads"],
                total_reads,
                f"{r['fraction_of_total']:.8f}",
                int(bool(r["reaches_read_threshold"])),
                int(bool(r["reaches_fraction_threshold"])),
            ]
            for r in rows
        ],
    )
    return PanelOutput(stem=stem, images=images, source_data=sd)


def length_distribution(
    lengths: Sequence[int],
    outdir: str | Path,
    *,
    stem: str = "length_distribution",
    sample_id: str = "",
    bins: int = 60,
) -> PanelOutput:
    """Read-length distribution of one sample, with its quantiles as source data."""
    outdir = Path(outdir)
    if not lengths:
        raise ValueError("length_distribution: no reads")
    fig, ax = theme.new_figure("single")
    ax.hist(lengths, bins=bins, color=theme.PALETTE[0], edgecolor="white", linewidth=0.4)
    n = len(lengths)
    srt = sorted(lengths)

    def q(p: float) -> int:
        return srt[min(n - 1, max(0, math.ceil(p * n) - 1))]

    med = q(0.50)  # the same definition the source-data table uses
    ax.axvline(med, color=theme.PALETTE[1], linewidth=1.1)
    ax.text(med, ax.get_ylim()[1] * 0.95, f" median {med:,} bp", fontsize=7.0,
            color=theme.PALETTE[1], va="top")
    theme.label_axes(
        ax,
        x="Read length (bp)",
        y="Reads",
        title=f"Read lengths{(' — ' + sample_id) if sample_id else ''}",
        subtitle=f"n = {len(lengths):,}",
    )
    images = theme.save(fig, outdir, stem)
    sd = _write_source_data(
        outdir / f"{stem}_source_data.tsv",
        ["statistic", "value"],
        [
            ["n_reads", n],
            ["min", srt[0]],
            ["q25", q(0.25)],
            ["median", q(0.50)],
            ["q75", q(0.75)],
            ["max", srt[-1]],
            ["mean", f"{sum(srt) / n:.2f}"],
        ],
    )
    return PanelOutput(stem=stem, images=images, source_data=sd)
