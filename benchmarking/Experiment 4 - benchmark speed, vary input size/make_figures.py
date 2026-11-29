"""
Figure for Experiment 4 from a results folder (after summarize.py).

    python make_figures.py results/<timestamp>

Writes figures/expt4_raster_size.pdf (vector, for the journal) and .png
(300 dpi), next to this script. One outlet per megabasin, each draining
about 10 million cells, so the watershed is held roughly constant while the
flow-direction raster grows from 0.2 to 2.9 billion cells.

  (a) Warm (batch): data in the file cache, setup excluded.
  (b) Cold (one-off): from process launch, data purged from the file cache.
  (c) Peak committed memory of each tool's process tree.

Points in (a) and (b) are medians, bars interquartile ranges. No trend lines
are fitted. The vertical line marks the raster size above which pysheds needs
more memory than was free (its peak bytes per cell times the cells, against
the median free memory at the start of its runs).

The values plotted are in timings.csv and memory.csv in the results folder.
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import FixedLocator, FuncFormatter, MultipleLocator, NullLocator  # noqa: E402

HERE = Path(__file__).resolve().parent

# Same tools, colours and markers as Experiment 3's figures (validated palette, slots 1-3)
TOOLS = [  # key, label, colour, marker
    ("delineator", "delineator", "#2a78d6", "o"),
    ("pysheds", "pysheds", "#eb6834", "s"),
    ("taudem", "TauDEM", "#1baf7a", "^"),
]
INK, INK_2, MUTED, GRID, AXIS = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7"
MM = 1 / 25.4

plt.rcParams.update({
    "font.family": "Arial", "font.size": 7.5, "mathtext.default": "regular",
    "axes.edgecolor": AXIS, "axes.linewidth": 0.6, "axes.labelcolor": INK_2, "axes.titlecolor": INK,
    "xtick.color": AXIS, "ytick.color": AXIS, "xtick.labelcolor": INK_2, "ytick.labelcolor": INK_2,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "pdf.fonttype": 42, "svg.fonttype": "none",
})


def style_axes(ax):
    ax.set_xlim(0, 3.1)
    ax.xaxis.set_major_locator(MultipleLocator(0.5))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.grid(True, which="major", color=GRID, linewidth=0.5)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.set_xlabel("Flow-direction raster (billion cells)")


def log_seconds(ax):
    ax.set_yscale("log")
    ax.set_ylim(0.3, 200)
    ax.yaxis.set_major_locator(FixedLocator([0.3, 1, 3, 10, 30, 100]))
    ax.yaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))


def main(results: Path):
    timings = pd.read_csv(results / "timings.csv")
    memory = pd.read_csv(results / "memory.csv")

    # Where pysheds stops fitting in the free memory
    pysheds = memory[memory.tool == "pysheds"]
    bytes_per_cell = (pysheds.peak_gb * 2**30 / (pysheds.raster_gcells * 1e9)).median()
    free_gb = memory.free_gb_at_start.median()
    limit_gcells = free_gb * 2**30 / bytes_per_cell / 1e9

    fig, axes = plt.subplots(1, 3, figsize=(190 * MM, 78 * MM))
    panels = [("warm", "Warm: seconds per outlet"), ("cold", "Cold: seconds from process launch")]
    for ax, (scenario, title) in zip(axes[:2], panels):
        style_axes(ax)
        log_seconds(ax)
        for key, _, colour, marker in reversed(TOOLS):
            d = timings[(timings.scenario == scenario) & (timings.tool == key)]
            ax.vlines(d.raster_gcells, d.q25, d.q75, color=colour, linewidth=0.9, alpha=0.6, zorder=2)
            ax.scatter(d.raster_gcells, d["median"], s=16, marker=marker, color=colour,
                       edgecolors="white", linewidths=0.6, zorder=3)
        ax.set_title(title, loc="left", fontsize=7.5, fontweight="bold", pad=6)

    ax = axes[2]
    style_axes(ax)
    for key, _, colour, marker in reversed(TOOLS):
        d = memory[memory.tool == key]
        ax.scatter(d.raster_gcells, d.peak_gb, s=16, marker=marker, color=colour,
                   edgecolors="white", linewidths=0.6, zorder=3)
    ax.set_ylim(0, 42)
    ax.yaxis.set_major_locator(MultipleLocator(10))
    ax.axhline(free_gb, color=MUTED, linewidth=0.8, zorder=1)
    ax.text(0.05, free_gb + 0.8, f"free memory at start, {free_gb:.0f} GB", fontsize=6.8, color=INK_2, va="bottom")
    ax.set_title("Peak memory (GB)", loc="left", fontsize=7.5, fontweight="bold", pad=6)

    for ax in axes:
        ax.axvline(limit_gcells, color=MUTED, linewidth=0.8, zorder=1)
    axes[0].text(limit_gcells - 0.04, 150, "pysheds needs more\nthan the free memory →", fontsize=6.8,
                 color=INK_2, ha="right", va="top", linespacing=1.2)

    # Name each tool once, in (a), just right of its point for the smallest raster,
    # where the space is empty (delineator's a little lower, clear of its cluster)
    warm = timings[timings.scenario == "warm"]
    first = warm[warm.raster_gcells == warm.raster_gcells.min()].set_index("tool")
    for key, label, _, _ in TOOLS:
        y = first.loc[key, "median"] * (0.72 if key == "delineator" else 1)
        axes[0].text(first.loc[key, "raster_gcells"] + 0.08, y, label, fontsize=7, color=INK,
                     va="center", ha="left")

    for i, ax in enumerate(axes):
        ax.text(-0.02, 1.08, f"({'abc'[i]})", transform=ax.transAxes, fontsize=7.5, fontweight="bold",
                color=INK, ha="right", va="bottom")

    handles = [Line2D([], [], linestyle="none", marker=m, markersize=5, markerfacecolor=c,
                      markeredgecolor="white", markeredgewidth=0.6, label=label) for _, label, c, m in TOOLS]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.055, 0.995), ncol=3, frameon=False,
               fontsize=7.5, handletextpad=0.3, columnspacing=1.6, labelcolor=INK)
    fig.text(0.985, 0.955, "One outlet per megabasin, ~10 million upstream cells each. "
             "Points: medians; bars: interquartile range.", ha="right", va="center", fontsize=6.8, color=INK_2)
    fig.subplots_adjust(left=0.06, right=0.985, top=0.80, bottom=0.15, wspace=0.28)

    out = HERE / "figures" / "expt4_raster_size"
    out.parent.mkdir(exist_ok=True)
    fig.savefig(out.with_suffix(".pdf"))
    fig.savefig(out.with_suffix(".png"), dpi=300)
    plt.close(fig)
    print(f"Wrote {out.with_suffix('.pdf').name} and {out.with_suffix('.png').name}; "
          f"pysheds {bytes_per_cell:.1f} bytes per cell, {free_gb:.1f} GB free -> limit {limit_gcells:.2f} billion cells")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    main(Path(sys.argv[1]))
