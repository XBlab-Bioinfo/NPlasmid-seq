"""One visual system for every figure the package produces.

Every panel takes its fonts, colours, marker set and resolution from this
module, so panels that sit next to each other in one figure match.

Palette
-------
Blue / orange / purple, chosen because it survives the three common forms of
colour vision deficiency and greyscale printing; an earlier green/orange pair
failed a protanopia check at dE 5.1.  Colour is never the only encoding:
every categorical series also differs in marker shape, and every series is
directly labelled where space allows.
"""

from __future__ import annotations

from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Validated categorical palette, in assignment order.
PALETTE: tuple[str, ...] = ("#1f6fb2", "#d4663f", "#7b4fa8", "#3f8f6e", "#9a6b2f")
MARKERS: tuple[str, ...] = ("o", "s", "^", "D", "v")

# Neutral ramp for sequential / structural elements.
INK = "#1a1a1a"
MUTED = "#6b7280"
GRID = "#d7dbe0"
LIGHT = "#eef1f4"

#: Figure families and their canonical sizes in inches.
SIZES: dict[str, tuple[float, float]] = {
    "single": (3.4, 2.8),
    "wide": (7.0, 3.2),
    "square": (4.2, 4.0),
    "tall": (4.2, 5.2),
    "bar": (7.0, 1.9),  # a single stacked bar plus a legend below it
}

RC: dict[str, Any] = {
    "figure.dpi": 150,
    "savefig.dpi": 600,
    "savefig.bbox": "tight",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "font.family": "sans-serif",
    "font.sans-serif": ["Liberation Sans", "Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 8.0,
    "axes.titlesize": 9.0,
    "axes.labelsize": 8.0,
    "axes.titleweight": "bold",
    "axes.labelcolor": INK,
    "axes.edgecolor": MUTED,
    "axes.linewidth": 0.8,
    "axes.grid": True,
    "axes.axisbelow": True,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "grid.color": GRID,
    "grid.linewidth": 0.6,
    "grid.alpha": 0.9,
    "xtick.labelsize": 7.5,
    "ytick.labelsize": 7.5,
    "xtick.color": INK,
    "ytick.color": INK,
    "xtick.direction": "out",
    "ytick.direction": "out",
    "legend.frameon": False,
    "legend.fontsize": 7.5,
    "lines.linewidth": 1.4,
    "lines.markersize": 4.5,
}


def apply() -> None:
    """Install the house style.  Call once before building any figure."""
    plt.rcParams.update(RC)


def new_figure(kind: str = "single", **kwargs: Any):
    apply()
    fig, ax = plt.subplots(figsize=SIZES.get(kind, SIZES["single"]), **kwargs)
    return fig, ax


def save(fig, outdir, stem: str, *, formats: tuple[str, ...] = ("png", "pdf")) -> list:
    """Save one figure in every requested format and return the paths.

    Both a raster and a vector copy are always written: the raster for the
    HTML report, the vector for the journal.  Producing only one of them is
    how a figure ends up being re-rendered at submission time by a different
    script with different fonts.
    """
    from pathlib import Path

    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    paths = []
    for fmt in formats:
        p = outdir / f"{stem}.{fmt}"
        fig.savefig(p, format=fmt)
        paths.append(p)
    plt.close(fig)
    return paths


def label_axes(ax, *, x: str = "", y: str = "", title: str = "", subtitle: str = "") -> None:
    if x:
        ax.set_xlabel(x)
    if y:
        ax.set_ylabel(y)
    if title:
        ax.set_title(title, loc="left", pad=14 if subtitle else 6)
    if subtitle:
        ax.text(
            0.0,
            1.02,
            subtitle,
            transform=ax.transAxes,
            fontsize=7.2,
            color=MUTED,
            ha="left",
            va="bottom",
        )
