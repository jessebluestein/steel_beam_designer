"""Smoke tests for the JSON API: every endpoint answers with a result for its defaults."""
import pytest
from fastapi.testclient import TestClient

from server.app import app

client = TestClient(app)

CASES = [
    ("/api/beam/analyze", {"shape": "W12x26", "length": 20, "dist": [{"type": "D", "w1": 0.5, "x1": 0, "x2": 20}]}),
    ("/api/column/analyze", {"shape": "W10x33", "height": 12, "loads": [{"type": "D", "P": 100}]}),
    ("/api/tension/analyze", {"shape": "L4x4x3/8", "length": 10, "loads": [{"type": "D", "P": 20}]}),
    ("/api/composite/analyze", {}),
    ("/api/vibration", {}),
    ("/api/lintel", {}),
    ("/api/connections/shear-tab", {"beam": "W16x26", "Ru": 30}),
    ("/api/connections/double-angle", {"beam": "W18x50", "Ru": 40}),
    ("/api/connections/moment-bfp", {"beam": "W18x50", "column": "W14x90", "Mu": 150}),
    ("/api/connections/bolt-group", {"nrows": 3, "ncols": 2, "ex": 6, "Pu": 30}),
    ("/api/connections/weld-group", {"pattern": "C", "L": 8, "b": 4, "w": 0.25, "ex": 4, "Pu": 20}),
    ("/api/connections/base-plate", {"column": "W10x33", "Pu": 150}),
    ("/api/connections/bearing-plate", {"beam": "W18x50", "Ru": 50}),
]


@pytest.mark.parametrize("url,body", CASES)
def test_endpoint(url, body):
    r = client.post(url, json=body)
    assert r.status_code == 200, r.text
    d = r.json()
    assert "ok" in d and "checks" in d or "flexure" in d or "results" in d


def test_bad_input_is_400_with_message():
    r = client.post("/api/connections/shear-tab", json={"beam": "W16x26", "Ru": "abc"})
    assert r.status_code == 400 and "number" in r.json()["error"]


def test_shapes_and_meta():
    assert client.get("/api/health").json()["ok"]
    assert len(client.get("/api/shapes?family=W").json()) > 250
    assert client.get("/api/shapes/W18x50").json()["d"] == pytest.approx(18.0, abs=0.1)
    assert client.post("/api/composite/design", json={"model": {}, "count": 2}).status_code == 200
    assert client.post("/api/lintel/design", json={"model": {"opening": 5}, "count": 2}).status_code == 200


@pytest.mark.parametrize("page", ["/", "/app", "/js/main.js", "/css/app.css"])
def test_static(page):
    assert client.get(page).status_code == 200


def test_connection_sizing_endpoints():
    r = client.post("/api/connections/shear-tab/design", json={"model": {"beam": "W16x50", "Ru": 49.6}}).json()
    assert r and r[0]["n"] >= 2
    r = client.post("/api/connections/double-angle/design", json={"model": {"beam": "W18x50", "Ru": 100}}).json()
    assert r and r[0]["max_dcr"] <= 1.0


def test_wood_endpoints():
    m = {"length": 14, "dist": [{"type": "D", "x1": 0, "x2": 14, "w1": 15, "unit": "psf", "trib": 12},
                                {"type": "L", "x1": 0, "x2": 14, "w1": 40, "unit": "psf", "trib": 12}]}
    r = client.post("/api/wood/alternatives", json={"model": m})
    assert r.status_code == 200, r.text
    opts = r.json()["options"]
    assert opts
    c = client.post("/api/wood/check", json={"model": m, "member": {"name": opts[0]["name"]}})
    assert c.status_code == 200 and c.json()["ok"]
