"""Reinforced concrete beam against hand calculations (ACI 318-19)."""
import math

import pytest
from fastapi.testclient import TestClient

from server.app import app
from steeldesign import concretebeam as cb
from steeldesign.common import DesignError

client = TestClient(app)
BASE = dict(length=20, bw=12, h=20, fc=4000, fy=60, bot_n=3, bot_size="#8", top_n=0, stirrup_spacing=8,
            dist_loads=[dict(type="D", w1=1.0), dict(type="L", w1=1.2)])


def chk(r, name):
    return next(c for c in r["checks"] + r["limits"] if c["name"].startswith(name))


def test_singly_reinforced_flexure():
    r = cb.analyze(BASE)
    d = 20 - 1.5 - 0.375 - 0.5
    a = 2.37 * 60 / (0.85 * 4 * 12)
    assert r["section"]["d"] == pytest.approx(d)
    assert r["flexure"]["pos"]["phiMn"] == pytest.approx(0.9 * 2.37 * 60 * (d - a / 2) / 12, rel=1e-4)
    wu = 1.2 * (1.0 + 0.25) + 1.6 * 1.2
    assert r["flexure"]["pos"]["Mu"] == pytest.approx(wu * 400 / 8, rel=1e-4)
    assert r["flexure"]["pos"]["eps_t"] == pytest.approx(0.003 * (d - a / 0.85) / (a / 0.85), rel=1e-4)
    assert r["section"]["plf"] == pytest.approx(250)


def test_shear_and_stirrups():
    r = cb.analyze(BASE)
    d, sq = 17.625, math.sqrt(4000) / 1000
    rho = 2.37 / (12 * d)
    Vc = max(2 * sq, 8 * rho ** (1 / 3) * sq) * 12 * d
    Vs = 0.22 * 60 * d / 8
    assert r["shear"]["Vc"] == pytest.approx(Vc, rel=1e-6) and r["shear"]["Vs"] == pytest.approx(Vs, rel=1e-6)
    wu = 3.42
    assert r["shear"]["Vu"] == pytest.approx(wu * (10 - d / 12), rel=0.01)
    # no stirrups: size effect and lower Vc
    r0 = cb.analyze({**BASE, "stirrup_spacing": 0})
    ls = math.sqrt(2 / (1 + d / 10))
    assert r0["shear"]["Vc"] == pytest.approx(8 * ls * rho ** (1 / 3) * sq * 12 * d, rel=1e-6)
    assert not chk(r0, "Minimum shear reinforcement")["ok"]


def test_doubly_reinforced_and_tee():
    r1 = cb.analyze({**BASE, "top_n": 0})
    r2 = cb.analyze({**BASE, "top_n": 2, "top_size": "#8"})
    assert r2["flexure"]["pos"]["phiMn"] > r1["flexure"]["pos"]["phiMn"]
    assert r2["flexure"]["pos"]["c"] < r1["flexure"]["pos"]["c"]
    t = cb.analyze({**BASE, "shape": "tee", "bf": 48, "hf": 4})
    d = 17.625
    a = 2.37 * 60 / (0.85 * 4 * 48)
    Mu_extra = t["flexure"]["pos"]["phiMn"]
    assert Mu_extra == pytest.approx(0.9 * 2.37 * 60 * (d - a / 2) / 12, rel=1e-4)


def test_over_reinforced_phi_drops():
    r = cb.analyze({**BASE, "bot_n": 4, "bot_size": "#11", "bw": 12})
    assert r["flexure"]["pos"]["phi"] < 0.9 and not chk(r, "Tension-controlled")["ok"]


def test_continuous_beam_needs_top_steel():
    m = {**BASE, "length": 40, "supports": [dict(x=0, type="pin"), dict(x=20, type="pin"), dict(x=40, type="pin")]}
    with pytest.raises(DesignError):
        cb.analyze(m)
    r = cb.analyze({**m, "top_n": 3, "top_size": "#8"})
    wu = 3.42            # full load on both spans governs the support moment: wL²/8
    assert r["flexure"]["neg"]["Mu"] == pytest.approx(wu * 400 / 8, rel=1e-3)
    assert sum(x["by_type"]["D"] for x in r["reactions"]) == pytest.approx(1.25 * 40, rel=1e-6)


def test_deflection_uncracked_matches_elastic():
    # tiny load: Ie = Ig, live deflection = 5wL^4/(384 Ec Ig)
    m = {**BASE, "dist_loads": [dict(type="D", w1=0.01), dict(type="L", w1=0.05)], "self_weight": False}
    r = cb.analyze(m)
    Ec = 57 * math.sqrt(4000)
    Ig = 12 * 20 ** 3 / 12
    assert r["deflection"]["Ec"] == pytest.approx(Ec)
    assert r["deflection"]["spans"][0]["d_live"] == pytest.approx(5 * (0.05 / 12) * 240 ** 4 / (384 * Ec * Ig), rel=1e-3)


def test_design_and_api():
    d = cb.design(BASE)
    best = d["bottom"]["options"][0]
    assert best["As"] >= 2.39 and best["dcr"] <= 1.0 and d["top"]["options"] == []
    assert d["stirrup_spacing"] and d["stirrup_spacing"] <= 8.81
    assert client.post("/api/concrete/beam", json=BASE).status_code == 200
    assert client.post("/api/concrete/beam/design", json=BASE).status_code == 200
    assert client.post("/api/concrete/beam", json={**BASE, "bot_size": "#99"}).status_code == 400


def test_cantilever_shear_uses_top_steel():
    def vc(bn, tn):
        m = {**BASE, "length": 8, "supports": [dict(x=0, type="fixed")], "bot_n": bn, "top_n": tn, "top_size": "#8",
             "stirrup_spacing": 0}
        return cb.analyze(m)["shear"]["Vc"]
    assert vc(6, 2) == pytest.approx(vc(3, 2))      # bottom bars are in compression there
    assert vc(3, 4) > vc(3, 2) * 1.2
