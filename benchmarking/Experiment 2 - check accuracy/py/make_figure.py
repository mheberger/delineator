"""
Figure for Experiment 2: histogram of the Coefficient of Areal Correspondence
(CAC) between each tool's watersheds and the USGS reference, for 120 gages.

    python make_figure.py

Reads results/cacs_v3.csv (written by rerun_v3.py) and writes figures/
expt2_cac_histogram as PDF (vector, for the journal) and PNG (300 dpi), with a
.txt of the same name holding a note on how to read it. This replaces
results/make_histogram.m, which plotted the version 1 results.

Style follows Experiment 3's make_figures.py: the reference palette's first
two categorical slots (validated as a pair: worst CVD Delta E 24.7), Arial at
9/8 pt at the printed size (one column, 90 mm). Bars stand side by side, not
overlaid, so neither colour hides the other.
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

EXPT_DIR = Path(__file__).resolve().parents[1]
RESULTS_CSV = EXPT_DIR / "results" / "cacs_v3.csv"
OUT = EXPT_DIR / "figures" / "expt2_cac_histogram"

TOOLS = [  # column, label, colour
    ("cac_v3", "delineator 3.0", "#2a78d6"),
    ("cac_esri", "ESRI ArcGIS Online", "#eb6834"),
]
INK, INK_2, GRID, AXIS = "#0b0b0b", "#52514e", "#e1e0d9", "#3d3c39"
MM = 1 / 25.4
FONT, FONT_SMALL = 9, 8

plt.rcParams.update({
    "font.family": "Arial", "font.size": FONT,
    "axes.edgecolor": AXIS, "axes.linewidth": 0.6, "axes.labelcolor": INK_2,
    "xtick.color": AXIS, "ytick.color": AXIS, "xtick.labelcolor": INK_2, "ytick.labelcolor": INK_2,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.labelsize": FONT_SMALL, "ytick.labelsize": FONT_SMALL,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 3, "ytick.major.size": 3,
    "pdf.fonttype": 42, "svg.fonttype": "none",
})


def main():
    d = pd.read_csv(RESULTS_CSV, dtype={"site_no": str})
    edges = np.linspace(0, 1, 21)  # 0.05 wide; the last bin includes 1.0
    width = edges[1] - edges[0]
    bar = width * 0.42  # two bars per bin, with a gap between them and between bins

    fig, ax = plt.subplots(figsize=(90 * MM, 62 * MM), layout="constrained")
    counts = {}
    for i, (col, label, colour) in enumerate(TOOLS):
        n, _ = np.histogram(d[col].clip(0, 1), bins=edges)
        counts[col] = n
        x = edges[:-1] + width / 2 + (i - 0.5) * (bar + width * 0.04)
        ax.bar(x, n, width=bar, color=colour, label=label, linewidth=0, zorder=2)
        # Counts only in the end bins, where the tools differ most. A label is wider
        # than its bar, so where the neighbouring bar is taller (delineator's in the
        # last bin) it sits to the left of the bar's top instead of above it.
        for j in (0, len(n) - 1):
            if not n[j]:
                continue
            if i == 0 and j == len(n) - 1:
                ax.text(x[j] - bar * 0.7, n[j], str(n[j]), ha="right", va="center",
                        fontsize=FONT_SMALL, color=INK_2)
            else:
                ax.text(x[j], n[j] + 1.2, str(n[j]), ha="center", va="bottom",
                        fontsize=FONT_SMALL, color=INK_2)

    ax.set_xlim(-0.015, 1.015)
    ax.set_ylim(0, max(c.max() for c in counts.values()) * 1.12)
    ax.set_xticks(np.linspace(0, 1, 11))
    ax.set_xlabel("Coefficient of Areal Correspondence (CAC)")
    ax.set_ylabel("Number of watersheds")
    ax.yaxis.grid(True, color=GRID, linewidth=0.5, zorder=0)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.legend(loc="upper left", frameon=False, fontsize=FONT, handlelength=1.0, handleheight=0.8)

    OUT.parent.mkdir(exist_ok=True)
    fig.savefig(OUT.with_suffix(".pdf"))
    fig.savefig(OUT.with_suffix(".png"), dpi=300)

    lines = [
        "Experiment 2: CAC of each tool's watershed against the USGS NLDI reference, 120 gages.",
        "Bins 0.05 wide (last bin includes 1.0); counts printed on the end bins only.",
    ]
    for col, label, _ in TOOLS:
        c = d[col]
        lines.append(f"{label}: mean {c.mean():.3f}, median {c.median():.3f}, "
                     f"CAC > 0.9: {(c > 0.9).sum()}, CAC < 0.1: {(c < 0.1).sum()}; "
                     f"per bin: {counts[col].tolist()}")
    lines.append("Smoke Creek, NV (10353800): the reference appears to be wrong; both tools score 0.01.")
    OUT.with_suffix(".txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
