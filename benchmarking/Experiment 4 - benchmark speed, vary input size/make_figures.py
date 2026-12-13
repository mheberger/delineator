"""
Figure for Experiment 4 from a results folder (after summarize.py).

    python make_figures.py results/<timestamp>

Writes figures/expt4_raster_size.pdf (vector, for the journal) and .png
(300 dpi), next to this script, with a .txt of the same name holding a note on
how to read it, for the caption. One outlet per megabasin, each draining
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
from matplotlib.ticker import FixedLocator, FuncFormatter, LogLocator, MultipleLocator, NullFormatter  # noqa: E402

HERE = Path(__file__).resolve().parent

# Same tools, colours and markers as Experiment 3's figures (validated palette, slots 1-3)
TOOLS = [  # key, label, colour, marker
    ("delineator", "delineator", "#2a78d6", "o"),
    ("pysheds", "pysheds", "#eb6834", "s"),
    ("taudem", "TauDEM", "#1baf7a", "^"),
]
INK, INK_2, MUTED, GRID, AXIS = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#3d3c39"
MM = 1 / 25.4
# Scatter marker areas (pt²). A triangle covers about two-thirds the area of a circle of
# the same size, so TauDEM's is enlarged to about a circle's area at 16.
SIZE = {"o": 16, "s": 16, "^": 24}
# Point sizes at the printed size (190 mm wide), as in Experiment 3's figures.
# FONT: titles, axis labels, legend, panel letters. FONT_SMALL: tick labels, notes.
FONT, FONT_SMALL = 9, 8

plt.rcParams.update({
    "font.family": "Arial", "font.size": FONT, "mathtext.default": "regular",
    "axes.edgecolor": AXIS, "axes.linewidth": 0.6, "axes.labelcolor": INK_2, "axes.titlecolor": INK,
    "xtick.color": AXIS, "ytick.color": AXIS, "xtick.labelcolor": INK_2, "ytick.labelcolor": INK_2,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.labelsize": FONT_SMALL, "ytick.labelsize": FONT_SMALL, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 3, "ytick.major.size": 3,
    "xtick.minor.width": 0.45, "ytick.minor.width": 0.45, "xtick.minor.size": 1.6, "ytick.minor.size": 1.6,
    "pdf.fonttype": 42, "svg.fonttype": "none",
})


def style_axes(ax):
    ax.set_xlim(0, 3.1)
    ax.xaxis.set_major_locator(MultipleLocator(0.5))
    ax.xaxis.set_minor_locator(MultipleLocator(0.1))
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
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    # Unlabelled minor ticks at 2-9 in every decade (those at 3 are hidden under the majors)
    ax.yaxis.set_minor_locator(LogLocator(base=10, subs=range(2, 10), numticks=100))
    ax.yaxis.set_minor_formatter(NullFormatter())


def main(results: Path):
    timings = pd.read_csv(results / "timings.csv")
    memory = pd.read_csv(results / "memory.csv")

    # Where pysheds stops fitting in the free memory
    pysheds = memory[memory.tool == "pysheds"]
    bytes_per_cell = (pysheds.peak_gb * 2**30 / (pysheds.raster_gcells * 1e9)).median()
    free_gb = memory.free_gb_at_start.median()
    limit_gcells = free_gb * 2**30 / bytes_per_cell / 1e9

    fig, axes = plt.subplots(1, 3, figsize=(190 * MM, 78 * MM))
    panels = [("warm", "Warm: seconds per outlet"), ("cold", "Cold: seconds from launch")]
    titles = []  # the title text of each panel, to set its letter beside
    for ax, (scenario, title) in zip(axes[:2], panels):
        style_axes(ax)
        log_seconds(ax)
        for key, _, colour, marker in reversed(TOOLS):
            d = timings[(timings.scenario == scenario) & (timings.tool == key)]
            ax.vlines(d.raster_gcells, d.q25, d.q75, color=colour, linewidth=0.9, alpha=0.6, zorder=2)
            ax.scatter(d.raster_gcells, d["median"], s=SIZE[marker], marker=marker, color=colour,
                       edgecolors="white", linewidths=0.6, zorder=3)
        titles.append(ax.set_title(title, loc="left", fontsize=FONT, fontweight="bold", pad=6))
        ax.set_ylabel("Delineation time (s)")

    ax = axes[2]
    style_axes(ax)
    for key, _, colour, marker in reversed(TOOLS):
        d = memory[memory.tool == key]
        ax.scatter(d.raster_gcells, d.peak_gb, s=SIZE[marker], marker=marker, color=colour,
                   edgecolors="white", linewidths=0.6, zorder=3)
    ax.set_ylim(0, 42)
    ax.yaxis.set_major_locator(MultipleLocator(10))
    ax.yaxis.set_minor_locator(MultipleLocator(2))
    ax.axhline(free_gb, color=MUTED, linewidth=0.8, zorder=1)
    # Under the line, on two lines: on one it would run past the vertical line
    ax.text(0.12, free_gb - 0.8, f"free memory\nat start, {free_gb:.0f} GB", fontsize=FONT_SMALL, color=INK_2,
            va="top", linespacing=1.2)
    titles.append(ax.set_title("Memory", loc="left", fontsize=FONT, fontweight="bold", pad=6))
    ax.set_ylabel("Peak memory (GB)")

    for ax in axes:
        ax.axvline(limit_gcells, color=MUTED, linewidth=0.8, zorder=1)
    # In (c), where pysheds' points meet the free memory: (a) has no empty corner big enough
    axes[2].text(limit_gcells - 0.06, 41, "pysheds needs\nmore than the\nfree memory →", fontsize=FONT_SMALL,
                 color=INK_2, ha="right", va="top", linespacing=1.2)

    # No tool names inside the panels: beside a lone point they read as a second
    # legend. The legend above, with its distinct marker shapes, names the tools.
    # Each letter just left of its panel's title, on the same baseline: in the same font,
    # the two texts' boxes have the same depth below the baseline, so their bottoms line up
    for i, (ax, title) in enumerate(zip(axes, titles, strict=True)):
        ax.annotate(f"({'abc'[i]})", (0, 0), xycoords=title, xytext=(-3, 0), textcoords="offset points",
                    fontsize=FONT, fontweight="bold", color=INK, ha="right", va="bottom")

    # Reversed, so TauDEM comes first: in (a) and (b), the order the tools' points stack in, top to bottom
    handles = [Line2D([], [], linestyle="none", marker=m, markersize=1.5 * SIZE[m] ** 0.5, markerfacecolor=c,
                      markeredgecolor="white", markeredgewidth=0.6, label=label)
               for _, label, c, m in reversed(TOOLS)]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.055, 0.995), ncol=3, frameon=False,
               fontsize=FONT, handletextpad=0.3, columnspacing=1.6, labelcolor=INK)
    fig.subplots_adjust(left=0.075, right=0.985, top=0.80, bottom=0.15, wspace=0.36)
    # The interquartile ranges are mostly narrower than the points, so say so
    typical = ((timings.q75 - timings.q25) / timings["median"]).median()
    note = ("One outlet per megabasin, ~10 million upstream cells each. Points: medians. "
            f"Bars: interquartile range, mostly hidden by the points (typically {typical:.0%} of the median).")

    out = HERE / "figures" / "expt4_raster_size"
    out.parent.mkdir(exist_ok=True)
    fig.savefig(out.with_suffix(".pdf"))
    fig.savefig(out.with_suffix(".png"), dpi=300)
    plt.close(fig)
    out.with_suffix(".txt").write_text(note + "\n", encoding="utf-8")
    print(f"Wrote {out.name}.pdf, .png and .txt; "
          f"pysheds {bytes_per_cell:.1f} bytes per cell, {free_gb:.1f} GB free -> limit {limit_gcells:.2f} billion cells")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    main(Path(sys.argv[1]))
