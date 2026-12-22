"""
Spin up a simple interactive watershed
delineation web map with a local Flask server.

A lightweight web app inspired by Global Watersheds web app,
https://mghydro.com/watersheds, but able to run locally without
a server or even a web connection.

Lets the user open http://localhost:5000 in your browser, then
click anywhere on the map to delineate the upstream watershed, or,
with the task switched to "Downstream", to trace the flow path from
that point to the sea. Very fast, easy to use, and facilitates
iteration and review.
"""

import copy
import json
import logging
import traceback
from importlib.resources import files

from flask import Flask, Response, jsonify, request

from delineator.core import delineate, trace_downstream
from delineator.download import _downloads_in_progress
from delineator.settings import DelineatorConfig

app = Flask(__name__)
logger = logging.getLogger(__name__)

# ---------------------------------------------------------------------------
# HTML / JS frontend (static single-page app; see static/index.html)
# ---------------------------------------------------------------------------

HTML = files("delineator").joinpath("static", "index.html").read_text(encoding="utf-8")


# ---------------------------------------------------------------------------
# Routes
# ---------------------------------------------------------------------------

# Flask config key under which serve() stashes the user-supplied DelineatorConfig.
_CONFIG_KEY = "DELINEATOR_CONFIG"

# The only DelineatorConfig fields the browser client is allowed to override per
# request. Deliberately excludes filesystem/download options (data_dir,
# output_dir, output_format, auto_download): those either don't apply here
# (results are streamed to the browser as GeoJSON, never written) or would let a
# page trigger arbitrary filesystem writes or large downloads.
_WEB_OPTIONS = frozenset({
    "calc_area",
    "clean",
    "fill",
    "fill_area_max",
    "high_res",
    "num_stream_orders",
    "outlets",
    "rivers",
    "round_coordinates",
    "search_dist",
    "simplify",
    "simplify_tolerance",
    "smooth",
    "snapping",
    "stream_threshold_km2",
})


def _apply_web_options(config: DelineatorConfig, options: dict) -> DelineatorConfig:
    """Apply whitelisted client options to a per-request config, in place.

    Only keys in _WEB_OPTIONS are considered; anything else is ignored. Values
    are validated (and coerced, e.g. int -> float) by constructing a throwaway
    DelineatorConfig, which raises ValueError/TypeError on bad input. The
    validated values are then copied onto the caller's config so its resolved
    data_dir/output_dir and custom_data_dir flag are preserved.
    """
    opts = {k: v for k, v in options.items() if k in _WEB_OPTIONS}
    if not opts:
        return config

    validated = DelineatorConfig(**opts)  # raises on invalid input
    for key in opts:
        setattr(config, key, getattr(validated, key))
    return config


def _request_config() -> DelineatorConfig:
    """Return the DelineatorConfig to use for one delineation request.

    Uses the config passed to serve() if there is one, otherwise a sensible
    default for the interactive app (rivers, outlets, a cleaned boundary, and
    caching, since map users often click several points along the same river).

    The object is copied per request because _apply_web_options() writes the
    client's per-request option overrides onto it; without the copy those
    overrides would leak into every later request sharing the same config.
    """
    base = app.config.get(_CONFIG_KEY)
    if base is None:
        return DelineatorConfig(rivers=True, outlets=True, clean=True, cache=True)
    return copy.deepcopy(base)


@app.route("/")
def index() -> Response:
    return Response(HTML, mimetype="text/html")


def _parse_request() -> tuple[float, float, DelineatorConfig] | tuple[Response, int]:
    """
    Read the clicked point and the options from a request's JSON body.

    Returns ``(lat, lng, config)``, or an error response and its status code
    (400) if the body or its options aren't JSON objects, the point is
    missing or not numeric, or an option is invalid.
    """
    body = request.get_json(silent=True) or {}
    if not isinstance(body, dict):
        return jsonify({"error": "Request body must be a JSON object with 'lat' and 'lng'."}), 400
    lat = body.get("lat")
    lng = body.get("lng")

    if lat is None or lng is None:
        return jsonify({"error": "Request body must include 'lat' and 'lng'."}), 400

    try:
        lat = float(lat)
        lng = float(lng)
    except (TypeError, ValueError):
        return jsonify({"error": "'lat' and 'lng' must be numeric."}), 400

    options = body.get("options") or {}
    if not isinstance(options, dict):
        return jsonify({"error": "'options' must be a JSON object."}), 400

    config = _request_config()
    try:
        _apply_web_options(config, options)
    except (ValueError, TypeError) as exc:
        return jsonify({"error": f"Invalid option: {exc}"}), 400

    return lat, lng, config


class _HideProgressPolls(logging.Filter):
    """
    Leave the page's GET /progress requests out of the server's request log.

    The page sends one a second while a click waits, and their log lines
    would break up the console's download progress bar.
    """

    def filter(self, record: logging.LogRecord) -> bool:
        return '"GET /progress ' not in record.getMessage()


_HIDE_PROGRESS_POLLS = _HideProgressPolls()


def _gdf_to_geojson(gdf):
    if gdf is None:
        return None
    return json.loads(gdf.to_json())


@app.route("/delineate", methods=["POST"])
def delineate_endpoint() -> Response:
    """Delineate the watershed upstream of the clicked point."""
    parsed = _parse_request()
    if isinstance(parsed[0], Response):
        return parsed
    lat, lng, config = parsed

    logger.info(f"Delineating watershed at lat={lat:.3f}, lng={lng:.3f}")

    try:
        watershed_gdf, rivers_gdf, outlets_gdf = delineate(lat, lng, config=config)
    except Exception as exc:
        logger.error(traceback.format_exc())
        return jsonify({"error": f"Delineation failed: {exc}"}), 500

    if watershed_gdf is None:
        return jsonify({
            "error": (
                "Could not delineate a watershed at that location. "
                "Make sure the point is over land (not ocean or a dry basin). "
                "If it is, the server's console says what went wrong."
            )
        }), 422

    return jsonify({
        "watershed": _gdf_to_geojson(watershed_gdf),
        "rivers":    _gdf_to_geojson(rivers_gdf),
        "outlets":   _gdf_to_geojson(outlets_gdf),
    })


@app.route("/flowpath", methods=["POST"])
def flowpath_endpoint() -> Response:
    """
    Trace the flow path downstream from the clicked point, the alternative
    to delineating its watershed. In high-res mode the path starts at the
    point itself and crosses the flow direction raster to the river network.
    """
    parsed = _parse_request()
    if isinstance(parsed[0], Response):
        return parsed
    lat, lng, config = parsed

    logger.info(f"Tracing flow path at lat={lat:.3f}, lng={lng:.3f}")

    try:
        flowpath_gdf = trace_downstream(lat, lng, config=config)
    except Exception as exc:
        logger.error(traceback.format_exc())
        return jsonify({"error": f"Flow path tracing failed: {exc}"}), 500

    if flowpath_gdf is None:
        return jsonify({
            "error": (
                "Could not trace a flow path from that location. Make sure the point is "
                "over land, not in the ocean or in an inland sink such as a salt flat, "
                "or a lake or swamp with no outlet. If it is, the server's console says "
                "what went wrong."
            )
        }), 422

    return jsonify({"flowpath": _gdf_to_geojson(flowpath_gdf)})


@app.route("/progress")
def progress_endpoint() -> Response:
    """
    List the data files downloading now, so the page can show them while a click waits.

    The first click in a region downloads its data files, which can take
    minutes, inside the /delineate or /flowpath request. The page asks here
    about once a second until that request returns. The answer is
    ``{"downloads": [{"file": "flowdir23.tif", "done_mb": 340.2, "total_mb": 820.5}]}``,
    or an empty list. It covers every download in the server, not only this
    browser's: the app is meant for one user on their own computer.
    """
    return jsonify({"downloads": _downloads_in_progress()})


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------
def serve(
    config: DelineatorConfig | None = None,
    host: str = "127.0.0.1",
    port: int = 5000,
    debug: bool = False,
) -> None:
    """
    Start the local watershed delineation web app.

    Works both from the command line (``delineator_serve``) and when called
    from Python. Blocks until the server is stopped.

    Parameters
    ----------
    config : DelineatorConfig, optional
        Applied to every delineation the app performs. If None, a default
        suited to interactive review is used (rivers, outlets, a cleaned
        boundary, and cache=True so repeated clicks along the same river
        reuse the upstream geometry). The output_format option is ignored
        here since results are streamed to the browser as GeoJSON; the map
        shows whichever layers the config produces. Options set in the
        browser override the config for that request only.
    host : str, optional
        Interface to bind. Defaults to localhost only.
    port : int, optional
        Port to listen on. Defaults to 5000.
    debug : bool, optional
        Enable Flask's debug error pages. The auto-reloader is always
        left off (use_reloader=False) so that calling serve() from a
        Python session, notebook, or another script reliably starts the
        server. Leave debug off when distributing the package.

    Examples
    --------
    >>> from delineator import serve, DelineatorConfig
    >>> serve()

    Customize how every click is delineated:

    >>> serve(DelineatorConfig(high_res=False, num_stream_orders=6, fill=False))
    """
    app.config[_CONFIG_KEY] = config

    # Show the package's warnings in the server's console. This is done here,
    # where the app runs, and not when the package is imported, which would
    # take over the logging of every program that imports delineator.
    # basicConfig does nothing if logging is already configured.
    logging.basicConfig(level=logging.WARNING)
    # werkzeug logs each request; addFilter skips a filter it already has
    logging.getLogger("werkzeug").addFilter(_HIDE_PROGRESS_POLLS)

    print("\n  Global Watershed Delineator Local Web App")
    print("  -----------------------------------------")
    print(f"  Open http://{host}:{port} in your browser")
    print("  Click anywhere on the map to delineate\n")
    # use_reloader=False is essential: the reloader runs the real server in a
    # re-executed child process, which only works when launched as a command.
    app.run(host=host, port=port, debug=debug, use_reloader=False, threaded=True)


if __name__ == "__main__":
    serve()
