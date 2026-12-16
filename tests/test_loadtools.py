"""Rigid diaphragm, wall anchorage, component force and live load reduction against hand values."""
import math

import pytest
from fastapi.testclient import TestClient

from server.app import app
from steeldesign import asce7tools as a7, diaphragm
from steeldesign.common import DesignError

client = TestClient(app)

BOX = dict(Lx=60, Ly=40, Fx=100, Fy=100, elements=[
    dict(name="S", x=30, y=0, angle=0, L=20), dict(name="N", x=30, y=40, angle=0, L=20),
    dict(name="W", x=0, y=20, angle=90, L=30), dict(name="E", x=60, y=20, angle=90, L=10)])


def test_diaphragm_hand():
    r = diaphragm.analyze(BOX)
    assert r["cr"] == pytest.approx([15.0, 20.0])
    assert r["Jp"] == pytest.approx(30 * 15**2 + 10 * 45**2 + 2 * 20 * 20**2)
    e = {x["name"]: x for x in r["elements"]}
    # Y load, +5% of 60 ft: T = 100 x (15 + 3) = 1800; east wall 25 + 1800 x 10 x 45 / 43000
    assert e["E"]["V"] == pytest.approx(25 + 1800 * 450 / 43000, rel=1e-6)
    assert e["W"]["V"] == pytest.approx(75 - 1200 * 30 * 15 / 43000, rel=1e-6)
    assert e["S"]["V"] == pytest.approx(50 + 100 * 2 * 20 * 20 / 43000, rel=1e-6)
    # statics for every case
    for i, c in enumerate(r["cases"]):
        assert sum(x["by_case"][i] for x in r["elements"] if x["angle"] == 0) == pytest.approx(c["Px"], abs=0.01)
        assert sum(x["by_case"][i] for x in r["elements"] if x["angle"] == 90) == pytest.approx(c["Py"], abs=0.01)
    irr = {w["dir"]: w for w in r["irregularity"]}
    assert irr["X"]["class"] == "none" and irr["Y"]["ratio"] > 1.4


def test_diaphragm_symmetric_and_wall_stiffness():
    m = dict(Lx=40, Ly=40, Fx=50, ecc_pct=0, elements=[
        dict(type="wall", name="a", x=20, y=0, angle=0, L=10, H=10, t=8, E=1800),
        dict(type="wall", name="b", x=20, y=40, angle=0, L=10, H=10, t=8, E=1800),
        dict(type="wall", name="c", x=0, y=20, angle=90, L=10, H=10, t=8, E=1800),
        dict(type="wall", name="d", x=40, y=20, angle=90, L=10, H=10, t=8, E=1800)])
    r = diaphragm.analyze(m)
    e = {x["name"]: x for x in r["elements"]}
    assert e["a"]["V"] == pytest.approx(25) and e["c"]["V"] == pytest.approx(0, abs=1e-9)
    I, A = 8 * 120**3 / 12, 8 * 120
    k = 1 / (120**3 / (3 * 1800 * I) + 1.2 * 120 / (720 * A))
    assert e["a"]["k"] == pytest.approx(k)
    assert r["cases"][0]["ux"] == pytest.approx(50 / (2 * k))


def test_diaphragm_unstable_and_orthogonal():
    with pytest.raises(DesignError):
        diaphragm.analyze(dict(Lx=40, Ly=40, Fx=10, elements=[dict(x=0, y=0, angle=0, L=10), dict(x=0, y=40, angle=0, L=10)]))
    r = diaphragm.analyze({**BOX, "orthogonal": "100_30"})
    assert len(r["cases"]) == 16
    base = diaphragm.analyze(BOX)
    for a, b in zip(r["elements"], base["elements"]):
        assert a["V"] >= b["V"] - 1e-6


def test_wall_anchorage():
    r = a7.wall_anchorage(dict(SDS=1.0, wall_weight=90, wall_height=24, parapet=3, spacing=4, flexible=True, Lf=200))
    assert r["Fp_plf"] == pytest.approx(0.4 * 2.0 * 90 * 27 ** 2 / 48) and r["F_anchor"] == pytest.approx(4.374)
    r = a7.wall_anchorage(dict(SDS=0.2, wall_weight=90, wall_height=24, flexible=False, z=12, h=24))
    assert r["min_governs"] and r["Fp_plf"] == pytest.approx(0.2 * 90 * 12)


def test_component_force():
    r = a7.component(dict(SDS=1.0, Ip=1, Wp=2, z=30, h=30, CAR=1, Rpo=1.5))
    assert r["Fp"] == pytest.approx(0.4 * 2 * 3.5 / 1.3 / 1.5)
    r = a7.component(dict(SDS=1.0, Ip=1.5, Wp=1, z=0, h=30, CAR=1, Rpo=2.5))
    assert r["governs"] == "minimum" and r["Fp"] == pytest.approx(0.45)
    r = a7.component(dict(SDS=1.0, Wp=1, z=30, h=30, CAR=2.8, Rpo=1.0))
    assert r["governs"] == "maximum" and r["Fp"] == pytest.approx(1.6)
    r = a7.component(dict(SDS=1.0, Wp=1, z=30, h=30, Ta=1.0, R=8, omega0=3, Ie=1))
    assert r["Hf"] == pytest.approx(1 + 1 + 0.84) and r["Rmu"] == pytest.approx((8.8 / 3) ** 0.5)


def test_live_reduction():
    r = a7.live_reduction(dict(rows=[
        dict(Lo=50, AT=900, element="interior_column", floors=2), dict(Lo=50, AT=5000, element="interior_column", floors=1),
        dict(Lo=50, AT=150, element="interior_beam"), dict(Lo=125, AT=900, element="interior_column", floors=2),
        dict(Lo=100, AT=900, occupancy="assembly"), dict(kind="roof", AT=400, slope=6), dict(kind="roof", AT=800, slope=12)]))["rows"]
    assert [round(x["L"], 2) for x in r] == [25.0, 25.0, 50.0, 100.0, 100.0, 14.4, 12.0]


def test_endpoints():
    for url, body in (("/api/loads/diaphragm", BOX), ("/api/loads/wall-anchorage", dict(SDS=1, wall_weight=80, wall_height=16)),
                      ("/api/loads/component", dict(SDS=1, Wp=2, h=20, z=20)), ("/api/loads/live-reduction", dict(rows=[dict(Lo=50, AT=500)]))):
        res = client.post(url, json=body)
        assert res.status_code == 200, res.text
    assert client.get("/api/loads/live-reduction/meta").json()["elements"]
    assert client.post("/api/loads/diaphragm", json={}).status_code == 400


def test_section_properties():
    from steeldesign import sectionprops as sp, shapes
    r = sp.analyze(dict(components=[dict(type="plate", b=6, h=12)]))
    assert (r["Ix"], r["Iy"]) == pytest.approx((864, 216)) and r["Zx"] == pytest.approx(216) and r["Zy"] == pytest.approx(108)
    w = shapes.get("W12x26")
    r = sp.analyze(dict(components=[dict(type="shape", shape="W12x26")]))
    assert r["Ix"] == pytest.approx(w["Ix"]) and r["Zx"] == pytest.approx(w["Zx"], rel=0.01) and r["Sx_top"] == pytest.approx(w["Sx"], rel=0.01)
    a = shapes.get("L4x3x3/8")
    r = sp.analyze(dict(components=[dict(type="shape", shape="L4x3x3/8")]))
    assert r["I2"] == pytest.approx(a["Iz"], rel=0.01) and abs(r["theta_p"]) == pytest.approx(28.85, abs=0.5)
    # W12x26 with an 8 x 1/2 cover plate on the top flange
    r = sp.analyze(dict(components=[dict(type="shape", shape="W12x26"), dict(type="plate", b=8, h=0.5, y=6.35)]))
    A = 7.65 + 4
    yb = 4 * 6.35 / A
    assert r["ybar"] == pytest.approx(yb)
    assert r["Ix"] == pytest.approx(204 + 7.65 * yb**2 + 8 * 0.5**3 / 12 + 4 * (6.35 - yb) ** 2)
    r = sp.analyze(dict(components=[dict(type="round", D=4, t=0.25)]))
    assert r["Zx"] == pytest.approx((4**3 - 3.5**3) / 6, rel=0.005)
    r = sp.analyze(dict(components=[dict(type="plate", b=6, h=12, angle=90)]))
    assert (r["Ix"], r["Iy"]) == pytest.approx((216, 864))
    assert client.post("/api/section-properties", json=dict(components=[dict(type="plate", b=2, h=4)])).status_code == 200
    assert client.post("/api/section-properties", json={}).status_code == 400


def test_general_beam():
    from steeldesign import genbeam
    r = genbeam.analyze(dict(length=20, E=10000, I=500, combos="sum", dist_loads=[dict(type="D", w1=1.0)]))
    assert r["M_pos"]["value"] == pytest.approx(50, rel=1e-4)
    assert r["defl"]["value"] == pytest.approx(5 * (1 / 12) * 240**4 / (384 * 10000 * 500), rel=1e-4)
    assert r["reactions"][0]["R_max"] == pytest.approx(10, rel=1e-4)
    # cantilever tip load: PL^3/3EI, fixing moment PL
    r = genbeam.analyze(dict(length=10, E=29000, I=100, combos="sum", supports=[dict(x=0, type="fixed")], point_loads=[dict(type="L", P=2, x=10)]))
    assert r["defl"]["value"] == pytest.approx(2 * 120**3 / (3 * 29000 * 100), rel=1e-4)
    assert r["M_neg"]["value"] == pytest.approx(-20, rel=1e-4)
    assert client.post("/api/general-beam", json=dict(length=10, dist_loads=[dict(type="D", w1=1)])).status_code == 200


def test_pile_group_slab_and_elastic_beam():
    import math
    from steeldesign import foundtools as f
    r = f.pile_group(dict(nx=3, ny=2, sx=3, sy=3, cases=[dict(name="a", P=300, My=120, Mx=60)]))
    # 50 ± 120 x 3 / 36 ± 60 x 1.5 / 13.5
    assert r["piles"][5]["R_max"] == pytest.approx(50 + 10 + 60 * 1.5 / 13.5) and r["piles"][0]["R_max"] == pytest.approx(50 - 10 - 60 * 1.5 / 13.5)
    assert sum(p["R_max"] for p in r["piles"]) == pytest.approx(300)
    tri = f.pile_group(dict(layout="custom", piles=[dict(x=0, y=0), dict(x=4, y=0), dict(x=0, y=3)], cases=[dict(P=90, Mx=30, My=40)]))
    R = [p["R_max"] for p in tri["piles"]]
    assert sum(R) == pytest.approx(90)
    assert sum(Ri * (p["y"] - tri["centroid"][1]) for Ri, p in zip(R, tri["piles"])) == pytest.approx(30)
    assert sum(Ri * (p["x"] - tri["centroid"][0]) for Ri, p in zip(R, tri["piles"])) == pytest.approx(40)
    with pytest.raises(DesignError):
        f.pile_group(dict(nx=3, ny=1, cases=[dict(P=10, Mx=5)]))

    s = f.slab_point_load(dict(P=10, h=6, fc=4000, k=150, bx=8, by=8))
    Ec = 57000 * math.sqrt(4000)
    l = (Ec * 216 / (12 * (1 - 0.15**2) * 150)) ** 0.25
    a = math.sqrt(64 / math.pi)
    assert s["l"] == pytest.approx(l)
    assert s["stress"]["corner"] == pytest.approx(3 * 10000 / 36 * (1 - (a * math.sqrt(2) / l) ** 0.6))
    assert s["stress"]["edge"] > s["stress"]["corner"] > s["stress"]["interior"]

    E, I, bw, ks = 3605, 24 * 18**3 / 12, 24, 100
    lam = (ks / 1000 * bw / (4 * E * I)) ** 0.25
    b = f.boef(dict(length=200, width=24, depth=18, E=E, ks=ks, tensionless=False, loads=[dict(P=50, x=100)]))
    assert b["M_max"] == pytest.approx(50 / (4 * lam) / 12, rel=0.01)          # Hetényi, infinite beam
    assert b["defl_max"] == pytest.approx(50 * lam / (2 * ks / 1000 * bw), rel=0.002)
    assert b["soil_resultant"] == pytest.approx(50, rel=1e-6)
    u = f.boef(dict(length=20, width=24, depth=18, ks=100, w=0.45, loads=[]))
    assert u["q_max"] == pytest.approx(225, rel=1e-3) and abs(u["M_max"]) < 0.05
    for url, body in (("/api/foundation/pile-group", {}), ("/api/foundation/slab-point-load", dict(P=5)), ("/api/foundation/elastic-beam", dict(length=20, w=0.5)),
                      ("/api/woodcolumn", {"P": {"D": 3000}}), ("/api/woodshearwall", {"V_wind": 3000})):
        assert client.post(url, json=body).status_code == 200, url


def test_torsion_closed_forms():
    import math
    from steeldesign import torsion as t, shapes
    from steeldesign.common import E, G
    s = shapes.get("W10x49")
    GJ, a, L, T = G * s["J"], math.sqrt(E * s["Cw"] / (G * s["J"])), 180.0, 90.0
    z, th, th1, th2, th3 = t.solve_theta(L, E * s["Cw"], GJ, ("pinned", "pinned"), [(L / 2, T)], [])
    assert th[200] == pytest.approx(T / (2 * GJ) * (L / 2 - a * math.tanh(L / (2 * a))), rel=1e-5)       # DG9 case 3
    assert th2[200] == pytest.approx(-T / (2 * GJ * a) * math.tanh(L / (2 * a)), rel=1e-4)
    assert abs(th3[200]) == pytest.approx(T / (2 * GJ * a * a), rel=0.01)
    z, th, th1, th2, th3 = t.solve_theta(L, E * s["Cw"], GJ, ("fixed", "free"), [(L, T)], [])
    assert th[-1] == pytest.approx(T / GJ * (L - a * math.tanh(L / a)), rel=1e-5)                          # cantilever
    r = t.analyze(dict(shape="W10x49", length=15, point_loads=[dict(x=7.5, P=15, e=6)]))
    sw = E * s["Wno"] * T / (2 * GJ * a) * math.tanh(L / (2 * a))
    assert r["sigma"]["warping"] == pytest.approx(sw, rel=1e-3) and r["sigma"]["bending"] == pytest.approx(15 * 180 / 4 / s["Sx"], rel=1e-3)
    assert client.post("/api/torsion", json=dict(shape="W12x58", length=16, point_loads=[dict(x=8, P=8, e=4)])).status_code == 200
    assert client.post("/api/torsion", json=dict(shape="HSS6x4x1/4", length=16, point_loads=[dict(x=8, P=8, e=4)])).status_code == 400
    assert client.post("/api/retainingwall", json={}).status_code == 200


def test_load_groups():
    from steeldesign import loadgroups as lg
    r = lg.analyze(dict(groups=[dict(name="Roof", slope=12, items=[dict(name="a", type="D", psf=10), dict(name="b", type="Lr", psf=20), dict(name="c", type="D", psf=2, mult=3)])],
                        members=[dict(name="B1", group="Roof", width=10, length=20)]))
    g = r["groups"][0]
    assert g["totals"]["D"] == pytest.approx(16 * 2**0.5) and g["totals"]["Lr"] == 20
    m = r["members"][0]
    assert m["klf"]["Lr"] == pytest.approx(0.2) and m["kips"]["Lr"] == pytest.approx(4.0)
    with pytest.raises(DesignError):
        lg.analyze(dict(groups=[dict(name="A", items=[])], members=[dict(group="B", width=1)]))
    assert client.get("/api/loads/groups/library").json()["dead"]


def test_audit_regressions():
    from steeldesign import sectionprops as sp, wind
    # plate rotated 30° counter-clockwise: Ixy = -(Ix - Iy)/2 · sin 60°
    r = sp.analyze(dict(components=[dict(type="plate", b=1, h=10, angle=30)]))
    Ix, Iy = 1000 / 12, 10 / 12
    assert r["Ixy"] == pytest.approx(-(Ix - Iy) / 2 * math.sin(math.radians(60)))
    assert r["Ix"] + r["Iy"] == pytest.approx(Ix + Iy)
    # monoslope roof: the high-eave-windward case governs and exceeds a gable of the same pitch
    b = dict(V=115, exposure="C", B=100, L=50, eave_height=20, roof_angle=20, ridge="normal")
    mono, gable = (wind.analyze({**b, "roof": k})["base_shear"] for k in ("monoslope", "gable"))
    assert mono > 2 * gable and mono == pytest.approx(89.56, rel=1e-3)
    # heavy live load: 20% reduction, not below the 4.7.2 value; roofs other than 20 psf are not reduced by 4.8.2
    rows = a7.live_reduction(dict(rows=[dict(Lo=125, AT=2000, element="interior_column", floors=2),
                                        dict(kind="roof", Lo=30, AT=800, slope=4)]))["rows"]
    assert rows[0]["L"] == pytest.approx(100) and rows[1]["L"] == pytest.approx(30)
