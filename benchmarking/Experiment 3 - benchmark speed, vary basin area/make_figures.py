"""
Figures for Experiment 3 from a results folder (after summarize.py).

    python make_figures.py results/<timestamp>

Writes to figures/ next to this script, as PDF (vector, for the journal) and
PNG (300 dpi):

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
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import FixedLocator, FuncFormatter, LogLocator, NullLocator  # noqa: E402

HERE = Path(__file__).resolve().parent

# Categorical slots 1-3 of the reference palette, validated all-pairs on white
# (worst CVD Delta E 9.2). TauDEM's aqua is under 3:1 contrast on white, so
# every tool also has its own marker shape, and the first panel labels them.
TOOLS = [  # key, label, colour, marker
    ("delineator", "delineator", "#2a78d6", "o"),
    ("pysheds", "pysheds", "#eb6834", "s"),
    ("taudem", "TauDEM", "#1baf7a", "^"),
]
MEGABASINS = [(27, "Iceland"), (23, "Western Europe"), (62, "Amazon basin")]  # small to large raster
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


def style_axes(ax, yticks, ylabel_fmt):
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.xaxis.set_major_locator(LogLocator(base=10, numticks=10))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_major_locator(FixedLocator(yticks))
    ax.yaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_major_formatter(FuncFormatter(ylabel_fmt))
    ax.grid(True, which="major", color=GRID, linewidth=0.5)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def seconds(v, _):
    return f"{v:g}"


def times_slower(v, _):
    return f"{v:g}×"


def column_titles(axes, cells):
    for ax, (mb, name) in zip(axes, MEGABASINS):
        ax.set_title(f"{name} (megabasin {mb})", loc="left", fontsize=7.5, fontweight="bold", pad=12)
        ax.text(0, 1.02, f"flow-direction raster: {cells[mb]:.2f} billion cells", transform=ax.transAxes,
                fontsize=6.8, color=INK_2, va="bottom")


def panel_letters(axes):
    for i, ax in enumerate(axes.flat):
        ax.text(0.03, 0.97, f"({'abcdef'[i]})", transform=ax.transAxes, fontsize=7.5,
                fontweight="bold", color=INK, va="top")


def legend(fig, tools, note):
    handles = [Line2D([], [], linestyle="none", marker=m, markersize=5, markerfacecolor=c,
                      markeredgecolor="white", markeredgewidth=0.6, label=label)
               for _, label, c, m in tools]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.075, 0.995), ncol=len(handles),
               frameon=False, fontsize=7.5, handletextpad=0.3, columnspacing=1.6, labelcolor=INK)
    fig.text(0.98, 0.975, note, ha="right", va="center", fontsize=6.8, color=INK_2)


def direct_labels(ax, points, x):
    """Name each tool once, beside its cluster, in the first panel."""
    for label, y in points:
        ax.text(x, y, label, fontsize=7, color=INK, va="center", ha="left")


def times_figure(timings: pd.DataFrame, cells: dict, out: Path):
    fig, axes = plt.subplots(2, 3, figsize=(190 * MM, 128 * MM), sharex=True, sharey=True)
    rows = [("warm", "Warm: seconds per outlet"), ("cold", "Cold: seconds from process launch")]
    for r, (scenario, ylabel) in enumerate(rows):
        for c, (mb, _) in enumerate(MEGABASINS):
            ax = axes[r, c]
            style_axes(ax, [0.1, 1, 10, 100], seconds)
            for key, _, colour, marker in reversed(TOOLS):
                d = timings[(timings.scenario == scenario) & (timings.tool == key) & (timings.megabasin == mb)]
                ax.vlines(d.area_km2, d.q25, d.q75, color=colour, linewidth=0.9, alpha=0.6, zorder=2)
                ax.scatter(d.area_km2, d["median"], s=16, marker=marker, color=colour,
                           edgecolors="white", linewidths=0.6, zorder=3)
            if c == 0:
                ax.set_ylabel(ylabel)
    axes[0, 0].set_xlim(30, 2e7)
    axes[0, 0].set_ylim(0.08, 400)
    for ax in axes[1]:
        ax.set_xlabel("Watershed area (km²)")
    column_titles(axes[0], cells)
    panel_letters(axes)
    first = timings[(timings.scenario == "warm") & (timings.megabasin == MEGABASINS[0][0])]
    direct_labels(axes[0, 0], [(label, first[first.tool == key]["median"].median()) for key, label, _, _ in TOOLS],
                  x=first.area_km2.max() * 2.5)
    legend(fig, TOOLS, "Points: median per outlet. Bars: interquartile range.")
    fig.subplots_adjust(left=0.075, right=0.985, top=0.86, bottom=0.085, wspace=0.08, hspace=0.12)
    save(fig, out)


def speedups_figure(speedups: pd.DataFrame, megabasin_of: dict, cells: dict, out: Path):
    speedups = speedups.assign(megabasin=speedups.id.map(megabasin_of))
    others = [t for t in TOOLS if t[0] != "delineator"]
    fig, axes = plt.subplots(2, 3, figsize=(190 * MM, 120 * MM), sharex=True, sharey=True)
    rows = [("warm", "total_s", "Warm: times slower\nthan delineator"),
            ("cold", "wall_since_launch_s", "Cold, from launch: times\nslower than delineator")]
    for r, (scenario, metric, ylabel) in enumerate(rows):
        for c, (mb, _) in enumerate(MEGABASINS):
            ax = axes[r, c]
            style_axes(ax, [1, 10, 100], times_slower)
            ax.axhline(1, color=MUTED, linewidth=0.8, zorder=1)
            for key, _, colour, marker in reversed(others):
                d = speedups[(speedups.scenario == scenario) & (speedups.metric == metric)
                             & (speedups.tool == key) & (speedups.megabasin == mb)]
                ax.scatter(d.area_km2, d.times_slower_than_delineator, s=16, marker=marker, color=colour,
                           edgecolors="white", linewidths=0.6, zorder=3)
            if c == 0:
                ax.set_ylabel(ylabel)
    axes[0, 0].set_xlim(30, 2e7)
    axes[0, 0].set_ylim(0.7, 700)
    # On the parity line where no points are near it: warm ratios are all well above 1
    axes[0, 0].text(1.5e7, 1.08, "same speed", fontsize=6.8, color=INK_2, va="bottom", ha="right")
    for ax in axes[1]:
        ax.set_xlabel("Watershed area (km²)")
    column_titles(axes[0], cells)
    panel_letters(axes)
    first = speedups[(speedups.scenario == "warm") & (speedups.metric == "total_s")
                     & (speedups.megabasin == MEGABASINS[0][0])]
    direct_labels(axes[0, 0],
                  [(label, first[first.tool == key].times_slower_than_delineator.median()) for key, label, _, _ in others],
                  x=first.area_km2.max() * 2.5)
    legend(fig, others, "Each point: one outlet, the ratio of the two tools' median times.")
    fig.subplots_adjust(left=0.085, right=0.985, top=0.85, bottom=0.09, wspace=0.08, hspace=0.12)
    save(fig, out)


def save(fig, out: Path):
    out.parent.mkdir(exist_ok=True)
    fig.savefig(out.with_suffix(".pdf"))
    fig.savefig(out.with_suffix(".png"), dpi=300)
    plt.close(fig)
    print(f"Wrote {out.with_suffix('.pdf').name} and {out.with_suffix('.png').name}")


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
