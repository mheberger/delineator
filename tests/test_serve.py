"""
Tests for the web app's /delineate endpoint (serve.py), with Flask's test
client and the bundled Iceland data. No server is started.
"""

import importlib

import pytest
from shapely.geometry import Point, shape

# The module, not the serve() function that delineator/__init__.py exports
# under the same name
serve_module = importlib.import_module("delineator.serve")
app = serve_module.app

# Nordhura River at Stekkur
STEKKUR = {"lat": 64.71072, "lng": -21.60337}


@pytest.fixture
def client():
    app.config[serve_module._CONFIG_KEY] = None
    return app.test_client()


def test_delineate_endpoint_leaves_out_the_downstream_path_by_default(client, monkeypatch):
    """Without the downstream option, the response's "downstream" is null and no trace runs."""
    # Record calls rather than raise: the endpoint catches errors from the trace
    calls = []
    monkeypatch.setattr(serve_module, "trace_downstream", lambda *args, **kwargs: calls.append(args))

    resp = client.post("/delineate", json=STEKKUR)

    assert resp.status_code == 200
    data = resp.get_json()
    assert data["watershed"] is not None
    assert data["downstream"] is None
    assert calls == []


def test_delineate_endpoint_traces_the_downstream_path_from_the_snapped_outlet(client):
    """
    With downstream on, the response holds the path, and it starts at the watershed's snapped outlet.

    The snapped outlet is on the river, so the path is all river reaches,
    with no raster segment, and the watershed and the path meet on the map.
    """
    resp = client.post("/delineate", json={**STEKKUR, "options": {"downstream": True}})

    assert resp.status_code == 200
    data = resp.get_json()
    features = data["downstream"]["features"]
    props = data["watershed"]["features"][0]["properties"]
    outlet = Point(props["outlet_lng"], props["outlet_lat"])

    assert [f["properties"]["type"] for f in features] == ["reach"] * len(features)
    first_vertex = Point(shape(features[0]["geometry"]).coords[0])
    assert first_vertex.distance(outlet) < 1 / 1200  # within one 3-arcsecond cell
    assert features[-1]["properties"]["dist_km"] > 20


def test_delineate_endpoint_rejects_a_non_boolean_downstream_option(client):
    """A downstream option that isn't true or false is a 400 error, as other invalid options are."""
    resp = client.post("/delineate", json={**STEKKUR, "options": {"downstream": "yes"}})

    assert resp.status_code == 400
    assert "downstream" in resp.get_json()["error"]


def test_delineate_endpoint_returns_the_watershed_when_the_trace_fails(client, monkeypatch):
    """If the downstream trace fails, the watershed still comes back, with "downstream" null."""
    monkeypatch.setattr(serve_module, "trace_downstream", lambda *args, **kwargs: None)

    resp = client.post("/delineate", json={**STEKKUR, "options": {"downstream": True}})

    assert resp.status_code == 200
    data = resp.get_json()
    assert data["watershed"] is not None
    assert data["downstream"] is None
