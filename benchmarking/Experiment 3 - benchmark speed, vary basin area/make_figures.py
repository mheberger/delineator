"""
Figures for Experiment 3 from a results folder (after summarize.py).

    python make_figures.py results/<timestamp>

Writes to figures/ next to this script, as PDF (vector, for the journal) and
PNG (300 dpi), each with a .txt of the same name holding a note on how to read
it, for the caption:

  expt3_times     Delineation time against watershed area. Rows: warm (batch,
                  data in the file cache, setup excluded) and cold (one-off,
                  from process launch, data purged from the file cache).
                  Columns: the three megabasins, in order of raster size.
                  Points are medians per outlet; bars, interquartile ranges.
  expt3_speedups  How many times slower pysheds and TauDEM are than
                  delineator, per outlet (ratio of the medians), same layout.

No trend lines are fitted. The values plotted are in timings.csv and
speedups.csv in the results folder.
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.collections import LineCollection  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import FixedLocator, FuncFormatter, LogLocator, NullFormatter  # noqa: E402

HERE = Path(__file__).resolve().parent

# Categorical slots 1-3 of the reference palette, validated all-pairs on white
# (worst CVD Delta E 9.2). TauDEM's aqua is under 3:1 contrast on white, so
# every tool also has its own marker shape. The legend names the tools; names
# inside the panels were dropped because they read as a second legend.
TOOLS = [  # key, label, colour, marker
    ("delineator", "delineator", "#2a78d6", "o"),
    ("pysheds", "pysheds", "#eb6834", "s"),
    ("taudem", "TauDEM", "#1baf7a", "^"),
]
MEGABASINS = [(27, "Iceland"), (23, "Western Europe"), (62, "Amazon basin")]  # small to large raster
INK, INK_2, MUTED, GRID, AXIS = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#3d3c39"
MM = 1 / 25.4
# Scatter marker areas (pt²). A triangle covers about two-thirds the area of a circle of
# the same size, so TauDEM's is enlarged to about a circle's area at 16.
SIZE = {"o": 16, "s": 16, "^": 24}
# Point sizes at the printed size (190 mm wide). FONT: titles, axis labels, legend,
# panel letters. FONT_SMALL: tick labels, subtitles, notes.
FONT, FONT_SMALL = 9, 8

plt.rcParams.update({
    "font.family": "Arial", "font.size": FONT, "mathtext.default": "regular",
    "axes.edgecolor": AXIS, "axes.linewidth": 0.6, "axes.labelcolor": INK_2, "axes.titlecolor": INK,
    "xtick.color": AXIS, "ytick.color": AXIS, "xtick.labelcolor": INK_2, "ytick.labelcolor": INK_2,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.labelsize": FONT_SMALL, "ytick.labelsize": FONT_SMALL, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 3, "ytick.major.size": 3,
    "xtick.minor.width": 0.45, "ytick.minor.width": 0.45, "xtick.minor.size": 1.6, "ytick.minor.size": 1.6,
    # Math text in Arial too, for the bold words in the y-labels (see bold())
    "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold",
    "pdf.fonttype": 42, "svg.fonttype": "none",
})


def style_axes(ax, yticks, ylabel_fmt):
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.xaxis.set_major_locator(LogLocator(base=10, numticks=10))
    ax.yaxis.set_major_locator(FixedLocator(yticks))
    ax.yaxis.set_major_formatter(FuncFormatter(ylabel_fmt))
    # Unlabelled minor ticks at 2-9 in every decade (a locator can't be shared between axes)
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_minor_locator(LogLocator(base=10, subs=range(2, 10), numticks=100))
        axis.set_minor_formatter(NullFormatter())
    draw_grid(ax, yticks)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def draw_grid(ax, yticks):
    """Grid lines at the major ticks, in a layer under all the ticks.

    ax.grid() draws each axis's grid lines along with its ticks, so the y-axis's
    lines near the bottom can paint over the x-axis's inward ticks. Lines outside
    the axis limits are clipped.
    """
    decades = [10.0**k for k in range(-3, 10)]
    for segments, transform in (([[(x, 0), (x, 1)] for x in decades], ax.get_xaxis_transform()),
                                ([[(0, y), (1, y)] for y in yticks], ax.get_yaxis_transform())):
        ax.add_collection(LineCollection(segments, transform=transform, colors=GRID, linewidths=0.5,
                                         zorder=0.25), autolim=False)


def bold(word):
    """A word in bold within a label otherwise in the regular weight."""
    return rf"$\mathbf{{{word}}}$"


def seconds(v, _):
    return f"{v:g}"


def times_slower(v, _):
    return f"{v:g}×"


def column_titles(axes, cells):
    # The subtitle sits 3 pt above the axes, and the title one line of it higher
    for ax, (mb, name) in zip(axes, MEGABASINS):
        ax.set_title(f"{name} (megabasin {mb})", loc="left", fontsize=FONT, fontweight="bold",
                     pad=3 + 1.4 * FONT_SMALL)
        ax.annotate(f"flow-direction raster: {cells[mb]:.2f} billion cells", (0, 1), xycoords="axes fraction",
                    xytext=(0, 3), textcoords="offset points", fontsize=FONT_SMALL, color=INK_2, va="bottom")


def panel_letters(axes):
    for i, ax in enumerate(axes.flat):
        ax.text(0.03, 0.97, f"({'abcdef'[i]})", transform=ax.transAxes, fontsize=FONT,
                fontweight="bold", color=INK, va="top")


def legend(fig, tools):
    # Reversed, so TauDEM comes first: the order the tools' points stack in, top to bottom
    handles = [Line2D([], [], linestyle="none", marker=m, markersize=1.5 * SIZE[m] ** 0.5, markerfacecolor=c,
                      markeredgecolor="white", markeredgewidth=0.6, label=label)
               for _, label, c, m in reversed(tools)]
    # Call after subplots_adjust: the legend starts at the left edge of the panels
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(fig.subplotpars.left, 0.995),
               ncol=len(handles), frameon=False, fontsize=FONT, handletextpad=0.3, columnspacing=1.6,
               labelcolor=INK)


def times_figure(timings: pd.DataFrame, cells: dict, out: Path):
    fig, axes = plt.subplots(2, 3, figsize=(190 * MM, 144 * MM), sharex=True, sharey=True)
    rows = [("warm", f"{bold('Warm')}: seconds per outlet"), ("cold", f"{bold('Cold')}: seconds from launch")]
    for r, (scenario, ylabel) in enumerate(rows):
        for c, (mb, _) in enumerate(MEGABASINS):
            ax = axes[r, c]
            style_axes(ax, [0.1, 1, 10, 100], seconds)
            for key, _, colour, marker in reversed(TOOLS):
                d = timings[(timings.scenario == scenario) & (timings.tool == key) & (timings.megabasin == mb)]
                ax.vlines(d.area_km2, d.q25, d.q75, color=colour, linewidth=0.9, alpha=0.6, zorder=2)
                ax.scatter(d.area_km2, d["median"], s=SIZE[marker], marker=marker, color=colour,
                           edgecolors="white", linewidths=0.6, zorder=3)
            if c == 0:
                ax.set_ylabel(ylabel)
    axes[0, 0].set_xlim(30, 2e7)
    axes[0, 0].set_ylim(0.08, 400)
    for ax in axes[1]:
        ax.set_xlabel("Watershed area (km²)")
    column_titles(axes[0], cells)
    panel_letters(axes)
    # The interquartile ranges are mostly narrower than the points, so say so
    typical = ((timings.q75 - timings.q25) / timings["median"]).median()
    fig.subplots_adjust(left=0.08, right=0.985, top=0.875, bottom=0.0875, wspace=0.08, hspace=0.12)
    legend(fig, TOOLS)
    save(fig, out, "Points: median per outlet. Bars: interquartile range, mostly hidden "
                   f"by the points (typically {typical:.0%} of the median).")


def speedups_figure(speedups: pd.DataFrame, megabasin_of: dict, cells: dict, out: Path):
    speedups = speedups.assign(megabasin=speedups.id.map(megabasin_of))
    others = [t for t in TOOLS if t[0] != "delineator"]
    fig, axes = plt.subplots(2, 3, figsize=(190 * MM, 128 * MM), sharex=True, sharey=True)
    rows = [("warm", "total_s", f"{bold('Warm')}: times slower\nthan delineator"),
            ("cold", "wall_since_launch_s", f"{bold('Cold')}, from launch: times\nslower than delineator")]
    for r, (scenario, metric, ylabel) in enumerate(rows):
        for c, (mb, _) in enumerate(MEGABASINS):
            ax = axes[r, c]
            style_axes(ax, [1, 10, 100], times_slower)
            ax.axhline(1, color=MUTED, linewidth=0.8, zorder=1)
            for key, _, colour, marker in reversed(others):
                d = speedups[(speedups.scenario == scenario) & (speedups.metric == metric)
                             & (speedups.tool == key) & (speedups.megabasin == mb)]
                ax.scatter(d.area_km2, d.times_slower_than_delineator, s=SIZE[marker], marker=marker, color=colour,
                           edgecolors="white", linewidths=0.6, zorder=3)
            if c == 0:
                ax.set_ylabel(ylabel)
    axes[0, 0].set_xlim(30, 2e7)
    axes[0, 0].set_ylim(0.7, 700)
    # On the parity line where no points are near it: warm ratios are all well above 1
    axes[0, 0].text(1.5e7, 1.08, "same speed", fontsize=FONT_SMALL, color=INK_2, va="bottom", ha="right")
    for ax in axes[1]:
        ax.set_xlabel("Watershed area (km²)")
    column_titles(axes[0], cells)
    panel_letters(axes)
    fig.subplots_adjust(left=0.1, right=0.985, top=0.86, bottom=0.095, wspace=0.08, hspace=0.12)
    legend(fig, others)
    save(fig, out, "Each point: one outlet, the ratio of the two tools' median times.")


def save(fig, out: Path, note: str):
    out.parent.mkdir(exist_ok=True)
    fig.savefig(out.with_suffix(".pdf"))
    fig.savefig(out.with_suffix(".png"), dpi=300)
    plt.close(fig)
    out.with_suffix(".txt").write_text(note + "\n", encoding="utf-8")
    print(f"Wrote {out.name}.pdf, .png and .txt")


def main(results: Path):
    timings = pd.read_csv(results / "timings.csv")
    speedups = pd.read_csv(results / "speedups.csv")
    cells = timings.groupby("megabasin").raster_gcells.first().to_dict()
    megabasin_of = timings.drop_duplicates("id").set_index("id").megabasin.to_dict()
    out_dir = HERE / "figures"
    times_figure(timings, cells, out_dir / "expt3_times")
    speedups_figure(speedups, megabasin_of, cells, out_dir / "expt3_speedups")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    main(Path(sys.argv[1]))
