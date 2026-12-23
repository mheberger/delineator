"""
Draw the map of the megabasins in the README, docs/megabasins.jpg.

    python map_megabasins.py [output file]

Needs matplotlib. Greenland, which the package leaves out, comes from Natural
Earth (public domain) and is drawn in gray.

A megabasin made up of small, scattered islands gets a frame around them. The
script checks the frames and the labels, and prints what is wrong with them, so
run it again after the megabasins change. It is normal that frame 59 misses 253
islands, and that frame 55 contains them: they are islets in Fiji, among the
islands of megabasin 55.
"""

import sys
from pathlib import Path

import geopandas as gpd
import matplotlib

matplotlib.use("Agg")
import matplotlib.patheffects as pe
import numpy as np
import shapely
from matplotlib import pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.path import Path as MplPath
from matplotlib.patches import PathPatch
from pyproj import Transformer
from shapely.geometry import LineString, Point, Polygon, box

from delineator.util import _cut_at_180

REPO = Path(__file__).resolve().parents[2]
MEGABASINS_DB = REPO / "src" / "delineator" / "data" / "megabasins.db"
COUNTRIES = Path(r"C:\Data\GIS\Natural_Earth\ne_010m\countries\ne_10m_admin_0_countries.shp")

WIDTH_PX, DPI, FONT_PX = 2400, 200, 32
SOUTH, NORTH = -64, 90      # Latitudes the map covers
TOP_PX = 48                 # Space above the map, for labels

# ColorBrewer's Set 2, with five classes. A color says nothing about a megabasin: it only differs
# from those of the megabasins within about 450 km. Some pairs look alike to color-blind readers,
# so the numbers and the dark borders matter.
FILLS = ["#fc8d62", "#8da0cb", "#e78ac3", "#a6d854", "#66c2a5"]
COLOR = {
    11: 4, 12: 2, 13: 0, 14: 1, 15: 3, 16: 4, 17: 2, 18: 3, 19: 2, 21: 1, 22: 2, 23: 4, 24: 0, 25: 1, 26: 3, 27: 1,
    28: 4, 29: 0, 31: 0, 32: 2, 33: 1, 34: 0, 35: 2, 36: 4, 39: 4, 41: 3, 42: 4, 43: 0, 44: 4, 45: 3, 46: 1, 47: 3,
    48: 2, 49: 1, 51: 1, 52: 2, 53: 3, 54: 4, 55: 1, 56: 4, 57: 3, 58: 0, 59: 2, 61: 3, 62: 2, 63: 0, 64: 3, 65: 1,
    66: 4, 67: 0, 69: 0, 71: 4, 72: 2, 73: 1, 74: 3, 75: 4, 76: 0, 77: 2, 78: 1, 81: 3, 82: 0, 83: 3, 84: 1, 85: 0,
    86: 2,
}
OPACITY = 0.7       # Of the fills. They cover the grid all the same.
INK, OCEAN, GRID, BACKGROUND = "#1f2328", "#f1f5f9", "#a2c0de", "#e3f1ff"

# Frames around the islands, in the style of a subway map: every side is horizontal, vertical
# or at 45 degrees, and the corners are round. The corners are (x, y) on the map, in units of
# 100 km. A frame that goes on past 180° has corners outside the map, where it is cut off.
FRAMES = {
    19: [(52, -2.5), (58, -2.5), (66.5, 6), (66.5, 12), (72.7, 12), (72.7, -11.5), (103, -11.5), (103, -15),
         (59.5, -58.5), (59.5, -65.2), (52.4, -65.2), (46.5, -59.3), (28, -59.3), (28, -53.3), (40.7, -53.3),
         (49, -45), (49, -24.5), (52, -21.5)],
    54: [(123.3, 2.2), (123.3, 28.2), (134, 28.2), (139, 33.2), (149.8, 33.2), (170.9, 12.1), (170.9, -5),
         (154.9, -5), (150, -.1), (134.3, -.1), (132, 2.2)],
    55: [(190, -6.5), (162.9, -6.5), (144.6, -24.8), (144.6, -33.5), (139.3, -38.8), (139.3, -42), (148.5, -42),
         (162.5, -28), (190, -28)],
    58: [(-154, 22.5), (-154, 29.3), (-151.5, 31.8), (-142.5, 31.8), (-142.5, 22.5)],
    59: [(-190, 38), (-152.5, 38), (-152.5, 33.5), (-156.5, 29.5), (-156.5, 16), (-110, -30.5), (-92.5, -30.5),
         (-92.5, -37.2), (-131, -37.2), (-142.5, -48.7), (-142.5, -57), (-190, -57)],
    69: [(-60.5, 37.5), (-60.5, 43.5), (-40, 43.5), (-31.8, 51.7), (-18.6, 51.7), (-18.6, 4), (-2.6, -12),
         (-2.6, -53.5), (5.5, -61.6), (5.5, -70.5), (-34, -70.5), (-34, -54.7), (-29.3, -50), (-29.3, 37.5)],
    76: [(-79.6, 24.3), (-79.6, 30.3), (-74.2, 30.3), (-72.6, 31.9), (-72.6, 37), (-64, 37), (-55, 28), (-55, 19.2),
         (-74.5, 19.2)],
}
# Megabasin 39 is two groups of islets far apart: a circle around each, radius in km
CIRCLES = {39: [((76.7, 79.55), 120), ((157.3, 76.95), 120)]}

# Labels that aren't at the center of the megabasin's largest part
LABELS = {
    19: (82, -22), 21: (10.6, 44.9), 54: (160, 17.5), 55: (166.7, -25.5), 58: (-161.8, 20.3), 59: (-168.2, -31.1),
    69: (-16, -27), 76: (-71.2, 25.8), 84: (-113, 72.3),
}
# Labels beside a megabasin (or a part of one) that is too small for one, with lines to the
# places after it. A latitude above 90 is above the map, and a longitude below -180 left of it.
CALLOUTS = {
    25: [(0, 68.5), (9, 61.3)], 35: [(-196, 70), (-177, 67.5)], 39: [(115, 92.6), (76.7, 79.55), (157.3, 76.95)],
    41: [(150, 36.5), (140.2, 37.2)], 57: [(163, -39.5), (171.3, -43.2)], 66: [(-80.5, -38), (-72.3, -36.5)],
    67: [(-85, -11), (-78.1, -9)], 86: [(-85, 92.6), (-75, 81.3)],
}
ALSO_LABELED_INSIDE = {35}

_equal_earth = Transformer.from_crs("EPSG:4326", "EPSG:8857", always_xy=True)


def project(coords):
    """Project to Equal Earth. x is proportional to the longitude, so this works past 180° too."""
    lng, lat = np.asarray(coords, dtype=float).T
    x, y = _equal_earth.transform(np.ones(len(lng)), np.minimum(lat, 90))
    return np.column_stack([x * lng, y + 1e5 * np.maximum(lat - 90, 0)])


def outline(corners, step=.5):
    """Return a projected polygon whose sides follow straight lines in longitude and latitude."""
    return Polygon(project(shapely.segmentize(Polygon(corners), step).exterior.coords))


def round_corners(polygon, radius=250e3):
    return polygon.buffer(-radius).buffer(2 * radius).buffer(-radius)


def shade(color, factor):
    return tuple(factor * c for c in to_rgb(color))


def soften(color):
    return tuple(OPACITY * c + (1 - OPACITY) * o for c, o in zip(to_rgb(color), to_rgb(OCEAN), strict=True))


def patch(geometry, **kwargs):
    rings = [r for p in shapely.get_parts(geometry) for r in (p.exterior, *p.interiors)]
    codes = [np.r_[MplPath.MOVETO, np.full(len(r.coords) - 2, MplPath.LINETO), MplPath.CLOSEPOLY] for r in rings]
    return PathPatch(MplPath(np.concatenate([r.coords for r in rings]), np.concatenate(codes)), **kwargs)


def main(output):
    basins = gpd.read_file(MEGABASINS_DB).set_index("basin").geometry
    parts = {int(b): shapely.get_parts(shapely.transform(_cut_at_180(g), project)) for b, g in basins.items()}
    everything = {b: shapely.points(shapely.get_coordinates(shapely.centroid(p))) for b, p in parts.items()}
    parts = {b: shapely.simplify(p, 1500) for b, p in parts.items()}
    countries = gpd.read_file(COUNTRIES)
    greenland = shapely.transform(countries.geometry[countries["ADM0_A3"] == "GRL"].iloc[0], project)

    globe = outline([(-180, SOUTH), (180, SOUTH), (180, NORTH), (-180, NORTH)], 1)
    x0, y0, x1, y1 = globe.bounds
    margin = .006 * (x1 - x0)
    m_per_px = (x1 - x0 + 2 * margin) / WIDTH_PX
    fig = plt.figure(figsize=(WIDTH_PX / DPI, (y1 - y0 + margin) / m_per_px / DPI + TOP_PX / DPI), dpi=DPI, facecolor="white")
    ax = fig.add_axes((0, 0, 1, 1), xlim=(x0 - margin, x1 + margin), ylim=(y0 - margin, y1 + TOP_PX * m_per_px))
    ax.axis("off")
    pt = 72 / DPI   # Line widths below are in pixels

    ax.add_patch(patch(globe, fc=OCEAN, ec="none"))
    for lng in range(-150, 180, 30):
        ax.plot(*project([(lng, lat) for lat in np.linspace(SOUTH, NORTH, 99)]).T, color=GRID, lw=1.5 * pt, zorder=1)
    for lat in range(-60, 90, 30):
        ax.plot(*project([(-180, lat), (180, lat)]).T, color=GRID, lw=1.5 * pt, zorder=1)

    frames = {b: [round_corners(Polygon(1e5 * np.array(c))).intersection(globe)] for b, c in FRAMES.items()}
    frames |= {b: [Point(project([c])[0]).buffer(1000 * r) for c, r in circles] for b, circles in CIRCLES.items()}
    edge = globe.exterior.buffer(3000)
    for basin, shapes in frames.items():
        color = FILLS[COLOR[basin]]
        for shape in shapes:
            ax.add_patch(patch(shape, fc=color, ec="none", alpha=.16, zorder=2))
            # A frame is open where it goes on past 180°
            for line in shapely.get_parts(shapely.line_merge(shape.exterior.difference(edge))):
                ax.plot(*line.xy, color=shade(color, .72), lw=4 * pt, zorder=2.5, solid_capstyle="butt")

    ax.add_patch(patch(greenland, fc="#dbd9d9", ec="#a8a8a8", lw=pt, zorder=3))
    for basin, polygons in parts.items():
        # The outline keeps islands smaller than a pixel visible
        color = FILLS[COLOR[basin]]
        ax.add_patch(patch(polygons, fc=soften(color), ec=shade(color, .72), lw=1.6 * pt, zorder=3, joinstyle="round"))
    # Dark lines only where two megabasins meet, since along the coast they would hide islands and
    # inlets: draw each outline inside its neighbors, which leaves half of its width on either side
    large = {b: p[shapely.area(p) > 1e9] for b, p in parts.items()}
    tree, owner = shapely.STRtree(np.concatenate(list(large.values()))), np.repeat(list(large), [*map(len, large.values())])
    for basin, polygons in large.items():
        nearby = np.unique(tree.query(polygons, predicate="intersects")[1])
        nearby = nearby[owner[nearby] != basin]
        if len(nearby):
            border = patch(polygons, fc="none", ec="#33383e", lw=3 * pt, zorder=4, joinstyle="round")
            ax.add_patch(border)
            border.set_clip_path(patch(tree.geometries[nearby], transform=ax.transData))
    ax.add_patch(patch(globe, fc="none", ec="#aab4be", lw=2 * pt, zorder=5))

    halo = [pe.withStroke(linewidth=6 * pt, foreground="white")]
    texts = []

    def label(basin, xy, ink=INK):
        texts.append((basin, ax.text(*xy, str(basin), color=ink, fontsize=FONT_PX * pt, family=["Arial", "sans-serif"],
                                     weight="bold", ha="center", va="center_baseline", path_effects=halo, zorder=9)))

    for basin, polygons in parts.items():
        if basin in CALLOUTS:
            text_at, *targets = project(CALLOUTS[basin])
            for target in targets:
                line = LineString([text_at, target])
                if basin in frames:
                    line = line.difference(shapely.union_all(frames[basin]))
                ax.plot(*line.xy, color=INK, lw=2 * pt, zorder=8)
                if basin not in frames:
                    ax.plot(*target, "o", color=INK, ms=6 * pt, zorder=8)
            label(basin, text_at)
            if basin not in ALSO_LABELED_INSIDE:
                continue
        if basin in LABELS:
            label(basin, project([LABELS[basin]])[0])
        else:
            largest = polygons[shapely.area(polygons).argmax()]
            label(basin, shapely.maximum_inscribed_circle(largest, 20e3).coords[0])
    label(91, shapely.maximum_inscribed_circle(max(greenland.geoms, key=shapely.area), 20e3).coords[0], "#6b7178")

    check(ax, texts, parts, everything, frames)
    fig.savefig(output, dpi=DPI, pil_kwargs={"quality": 92, "subsampling": 0, "optimize": True})
    print(f"Wrote {output}")


def check(ax, texts, parts, centers, frames):
    """Print the megabasins without a label, labels that collide or are misplaced, and frames that miss islands."""
    missing = set(parts) - {basin for basin, _ in texts}
    print("Megabasins without a label:", sorted(missing) or "none")
    renderer = ax.figure.canvas.get_renderer()
    to_data = ax.transData.inverted()
    boxes = [(b, box(*to_data.transform(t.get_window_extent(renderer)).ravel())) for b, t in texts]
    trees = {b: shapely.STRtree(p) for b, p in parts.items()}
    for i, (basin, area) in enumerate(boxes):
        for other, other_area in boxes[i + 1:]:
            if area.intersects(other_area):
                print(f"Labels {basin} and {other} collide")
        for other, tree in trees.items():
            hit = shapely.area(shapely.intersection(parts[other][tree.query(area)], area)).sum() / area.area
            if other != basin and hit > .1:
                print(f"Label {basin} covers megabasin {other} ({hit:.0%} of the label)")
        if basin in FRAMES and not any(shape.contains(area) for shape in frames[basin]):
            print(f"Label {basin} is not inside its frame")
    for basin, (_, *targets) in CALLOUTS.items():
        for target in project(targets):
            if not shapely.intersects_xy(np.r_[parts[basin], frames.get(basin, [])], *target).any():
                print(f"A line from label {basin} does not end in megabasin {basin}")
    for basin, corners in FRAMES.items():
        dx, dy = np.abs(np.diff([*corners, corners[0]], axis=0)).T
        if not (np.isclose(dx, 0) | np.isclose(dy, 0) | np.isclose(dx, dy)).all():
            print(f"Frame {basin} has a side that isn't horizontal, vertical or at 45 degrees")
    for basin, shapes in frames.items():
        area = shapely.union_all(shapes).buffer(1000)    # Islands may touch the edge of the map
        shapely.prepare(area)
        for other, points in centers.items():
            inside = shapely.contains(area, points)
            if other == basin and not inside.all():
                print(f"Frame {basin} misses {(~inside).sum()} of its {len(points)} islands")
            elif other != basin and inside.any():
                print(f"Frame {basin} contains {inside.sum()} islands of megabasin {other}")
        for other, others in frames.items():
            if other > basin and area.intersects(shapely.union_all(others)):
                print(f"Frames {basin} and {other} overlap")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else REPO / "docs" / "megabasins.jpg")
