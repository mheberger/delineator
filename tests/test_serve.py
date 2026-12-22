"""
Tests for the web app's endpoints (serve.py), with Flask's test client and
the bundled Iceland data. No server is started.

The app does one of two tasks per click, as on Global Watersheds:
/delineate for the watershed upstream of the point, and /flowpath for the
flow path downstream from it.
"""

import importlib
import logging
import sqlite3

import pytest
from shapely.geometry import shape

from delineator import core

# The module, not the serve() function that delineator/__init__.py exports
# under the same name
serve_module = importlib.import_module("delineator.serve")
app = serve_module.app

# Nordhura River at Stekkur. The point is 0.3 km off the river.
STEKKUR = {"lat": 64.71072, "lng": -21.60337}

# Offshore, more than search_dist (5 km) from land
OFFSHORE = {"lat": 64.5, "lng": -24.5}


@pytest.fixture
def client():
    app.config[serve_module._CONFIG_KEY] = None
    return app.test_client()


def test_root_serves_the_map_page(client):
    """GET / serves the single-page map app, static/index.html."""
    resp = client.get("/")

    assert resp.status_code == 200
    assert resp.mimetype == "text/html"
    assert resp.get_data(as_text=True) == serve_module.HTML
    assert "<html" in serve_module.HTML.lower()


def test_delineate_endpoint_returns_only_the_watershed_layers(client, monkeypatch):
    """/delineate returns the watershed, rivers and outlets, and never traces a flow path."""
    # Record calls rather than raise, in case the endpoint catches the error
    calls = []
    monkeypatch.setattr(serve_module, "trace_downstream", lambda *args, **kwargs: calls.append(args))

    resp = client.post("/delineate", json=STEKKUR)

    assert resp.status_code == 200
    data = resp.get_json()
    assert sorted(data) == ["outlets", "rivers", "watershed"]
    assert data["watershed"] is not None
    assert calls == []


def test_flowpath_endpoint_traces_from_the_clicked_point(client):
    """
    /flowpath returns the flow path, starting at the point the user clicked.

    The point is off the river, so the path first crosses the flow direction
    raster, then follows the river reaches to the sea.
    """
    resp = client.post("/flowpath", json=STEKKUR)

    assert resp.status_code == 200
    data = resp.get_json()
    assert sorted(data) == ["flowpath"]
    features = data["flowpath"]["features"]
    types = [f["properties"]["type"] for f in features]
    assert types[0] == "raster"
    assert set(types[1:]) == {"reach"}
    assert shape(features[0]["geometry"]).coords[0] == (STEKKUR["lng"], STEKKUR["lat"])
    assert features[-1]["properties"]["dist_km"] > 20
    # The raster segment has no stream order; JSON has no NaN, so it must be null
    assert features[0]["properties"]["sorder"] is None


def test_flowpath_endpoint_applies_the_options(client):
    """/flowpath honors the browser's options: in low-res mode, there is no raster segment."""
    resp = client.post("/flowpath", json={**STEKKUR, "options": {"high_res": False}})

    assert resp.status_code == 200
    types = [f["properties"]["type"] for f in resp.get_json()["flowpath"]["features"]]
    assert set(types) == {"reach"}


def test_flowpath_endpoint_offshore_is_a_422_error(client):
    """With no land near the point, /flowpath returns a 422 error with a message for the user."""
    resp = client.post("/flowpath", json=OFFSHORE)

    assert resp.status_code == 422
    assert "Could not trace a flow path" in resp.get_json()["error"]


@pytest.mark.parametrize(("endpoint", "function"), [("/delineate", "_delineate_in_megabasin"),
                                                    ("/flowpath", "_trace_downstream_in_megabasin")])
def test_endpoints_point_to_the_console_when_a_data_file_cant_be_read(client, monkeypatch, endpoint, function):
    """
    A damaged data file is a 422 error on the page that says to look in the server's console.

    delineate() and trace_downstream() log the reason there and return None,
    the same as for a point over the ocean, so the page can't tell which it was.
    """
    def fail(*args):
        raise sqlite3.DatabaseError("database disk image is malformed")

    monkeypatch.setattr(core, function, fail)

    resp = client.post(endpoint, json=STEKKUR)

    assert resp.status_code == 422
    assert "server's console" in resp.get_json()["error"]


@pytest.mark.parametrize("endpoint", ["/delineate", "/flowpath"])
@pytest.mark.parametrize(
    ("body", "message"),
    [
        ({"lat": 64.7}, "must include 'lat' and 'lng'"),
        ({"lat": "north", "lng": -21.6}, "must be numeric"),
        ({**STEKKUR, "options": {"search_dist": -1}}, "Invalid option"),
        ([64.7, -21.6], "must be a JSON object"),
        ("64.7, -21.6", "must be a JSON object"),
        ({**STEKKUR, "options": ["high_res"]}, "'options' must be a JSON object"),
    ],
)
def test_endpoints_reject_bad_requests(client, endpoint, body, message):
    """
    Both endpoints answer a bad request with a 400 error that says what is wrong.

    A missing or non-numeric point, an invalid option, or a body or options
    that aren't JSON objects. A JSON list or string as the body, or a list
    as the options, used to crash the endpoint with a 500 error.
    """
    resp = client.post(endpoint, json=body)

    assert resp.status_code == 400
    assert message in resp.get_json()["error"]


def test_progress_endpoint_lists_the_downloads_running(client):
    """
    GET /progress lists the data files downloading now, with the MB received, and nothing once they finish.

    The page asks while a click waits, since the first click in a region
    downloads its data files inside the /delineate or /flowpath request.
    """
    from delineator.download import _DownloadProgress
    mb = 1024 * 1024

    assert client.get("/progress").get_json() == {"downloads": []}

    with _DownloadProgress("accum23.tif") as progress:
        progress.total = 4 * mb
        progress.update(mb)
        resp = client.get("/progress")

    assert resp.status_code == 200
    assert resp.get_json() == {"downloads": [{"file": "accum23.tif", "done_mb": 1.0, "total_mb": 4.0}]}
    assert client.get("/progress").get_json() == {"downloads": []}


def test_request_log_leaves_out_progress_polls():
    """
    werkzeug's request log leaves out the page's GET /progress polls, and keeps every other request.

    The page polls once a second while a click waits, and the lines would
    break up the console's download progress bar.
    """
    hide = serve_module._HideProgressPolls()

    def request_line(line):
        return logging.LogRecord("werkzeug", logging.INFO, __file__, 0, "%s - - [%s] %s",
                                 ("127.0.0.1", "12/Dec/2026 09:10:42", line), None)

    assert not hide.filter(request_line('"GET /progress HTTP/1.1" 200 -'))
    assert hide.filter(request_line('"POST /delineate HTTP/1.1" 200 -'))
    assert hide.filter(request_line('"GET / HTTP/1.1" 200 -'))
