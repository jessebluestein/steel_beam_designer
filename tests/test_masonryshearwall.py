"""Masonry shear wall (in-plane) against hand calculations, TMS 402-16 strength design.

Run: python -m pytest tests/test_masonryshearwall.py -q

Hand example: lw = 12 ft (144 in), 8 in CMU (t = 7.625 in, face shell 1.25 in), f'm = 2000 psi, fy = 60 ksi,
one #5 in the end cell at each end and #5 web bars at not more than 72 in: bars at 4, 72 and 140 in.
One #4 in bond beams at 48 in. One level at 12 ft: E = 30 kip, D = 60 kip, self weight left out, SDS = 1.0.
  fully grouted: An = 144 × 7.625 = 1098 in²,  r = 7.625/√12 = 2.2011 in,  √f'm = 44.72 psi
  0.7D + E:  Pu = 42 kip, Vu = 30 kip, Mu = 360 k-ft,  Mu/(Vu dv) = 4320/(30 × 144) = 1.0
"""
import json

import pytest

from steeldesign import masonryshearwall as mw
from steeldesign.common import DesignError

BASE = dict(lw=12, t_nominal=8, grouting="full", wall_type="ordinary", fm=2000, fy=60, v_size="#5", v_spacing=72, end_count=1, end_size="#5",
            h_size="#4", h_spacing=48, h_count=1, self_weight=False, SDS=1.0, rho=1.0, levels=[{"h": 12, "E": 30, "D": 60}])


def chk(r, name):
    return next(c for c in r["checks"] + r["limits"] if c["name"].startswith(name))


def combo(r, name):
    return next(c for c in r["combos"] if c["name"] == name)


def test_defaults_run_and_serialise():
    r = mw.analyze({})
    json.dumps(r)
    assert r["checks"] and r["limits"] and r["steps"] and r["notes"] and len(r["curve"]["design"]) > 50
    json.dumps(mw.analyze({"grouting": "partial", "wall_type": "intermediate", "t_nominal": 12}))


def test_layout_and_section():
    r = mw.analyze(BASE)
    assert [b["x"] for b in r["bars"]] == pytest.approx([4, 72, 140])
    s = r["section"]
    assert s["An"] == pytest.approx(1098) and s["r"] == pytest.approx(2.2011, rel=1e-4) and s["Ast"] == pytest.approx(0.93)
    # partial grouting: three cells of 8 in → 24 in solid;  An = 2 × 1.25 × 144 + 5.125 × 24 = 360 + 123 = 483 in²
    # In = 144 × 7.625³/12 − 120 × 5.125³/12 = 3973.8 in⁴,  r = √(3973.8/483) = 2.868 in
    s = mw.analyze({**BASE, "grouting": "partial"})["section"]
    assert s["Lg"] == pytest.approx(24) and s["An"] == pytest.approx(483) and s["r"] == pytest.approx(2.8683, rel=1e-4) and s["gamma_g"] == 0.75
    # two end cells each end and 32 in spacing on a 16 ft wall: end bars 4, 12 … 180, 188; 168 in between → 6 spaces of 28 in
    b = mw.analyze({"lw": 16, "end_count": 2, "v_spacing": 32})["bars"]
    assert len(b) == 9 and b[1]["x"] == pytest.approx(12) and b[2]["x"] == pytest.approx(40)


def test_strain_compatibility_point_by_hand():
    sec = mw.Section(144, 7.625, 1.25, 2000, 60, [(4, 0.31), (72, 0.31), (140, 0.31)], [(0.0, 144.0)])
    p = sec.point(20.0)
    # a = 0.8 × 20 = 16 in;  C = 0.80 × 2 × 7.625 × 16 = 195.2 kip at 72 − 8 = 64 in from mid-length
    # bar at 4 in is in compression: neglected.  Bars at 72 and 140: ε = 0.0025 × 52/20 = 0.0065 and more → fy, 18.6 kip each
    # Pn = 195.2 − 37.2 = 158.0 kip;  Mn = 195.2 × 64 + 18.6 × 0 + 18.6 × 68 = 12492.8 + 1264.8 = 13757.6 k-in
    assert p["C"] == pytest.approx(195.2) and p["T"] == pytest.approx(37.2)
    assert p["Pn"] == pytest.approx(158.0) and p["Mn"] == pytest.approx(13757.6)
    assert sec.at_axial(158.0)["c"] == pytest.approx(20.0, rel=1e-4)
    # partially grouted, same c: face shells 0.80 × 2 × 2.5 × 16 = 64.0 kip, grouted cell 0–8 in: 0.80 × 2 × 5.125 × 8 = 65.6 kip
    # Mn = 64 × 64 + 65.6 × 68 + 1264.8 = 4096 + 4460.8 + 1264.8 = 9821.6 k-in
    sp = mw.Section(144, 7.625, 1.25, 2000, 60, [(4, 0.31), (72, 0.31), (140, 0.31)], mw.grouted_segments(144, [4, 72, 140]))
    p = sp.point(20.0)
    assert p["C"] == pytest.approx(129.6) and p["Mn"] == pytest.approx(9821.6)


def test_design_moment_at_pu():
    # Pu = 0.9 × 158.0 = 142.2 kip → φMn = 0.9 × 13757.6/12 = 1031.8 k-ft.  1.4D with D = 101.571 kip gives it.
    r = mw.analyze({**BASE, "levels": [{"h": 12, "E": 30, "D": 101.5714}]})
    c = combo(r, "1.4D")
    assert c["Pu"] == pytest.approx(142.2, rel=1e-5) and c["phiMn"] == pytest.approx(1031.8, rel=3e-3)


def test_axial_strength_with_slenderness():
    r = mw.analyze(BASE)
    # h/r = 144/2.2011 = 65.42;  1 − (65.42/140)² = 0.7816;  Pn = 0.80 × 0.80 × 2 × 1098 × 0.7816 = 1098.5 kip;  φPn = 988.7 kip
    assert r["section"]["slenderness"] == pytest.approx(65.42, rel=1e-4)
    assert chk(r, "Axial compression")["capacity"] == pytest.approx(988.69, rel=1e-4)
    # h = 24 ft: h/r = 130.84 > 99 → (70/130.84)² = 0.28623;  φPn = 0.9 × 0.64 × 2 × 1098 × 0.28623 = 362.05 kip
    r = mw.analyze({**BASE, "hu": 24})
    assert chk(r, "Axial compression")["capacity"] == pytest.approx(362.05, rel=1e-3)


def test_shear_strength_by_hand():
    r = mw.analyze(BASE)
    c = combo(r, "0.7D + E")
    # Vnm = (4.0 − 1.75 × 1.0) × 1098 × 44.72/1000 + 0.25 × 42 = 110.48 + 10.5 = 120.98 kip
    # Vns = 0.5 × (0.20/48) × 60 × 144 = 18.0 kip;  limit 4 × 1098 × 44.72/1000 = 196.4 kip
    assert c["MVd"] == pytest.approx(1.0) and c["Vnm"] == pytest.approx(120.984, rel=1e-4) and c["Vns"] == pytest.approx(18.0)
    assert c["Vn_limit"] == pytest.approx(196.42, rel=1e-4) and c["phiVn"] == pytest.approx(0.8 * 138.984, rel=1e-4)
    # partially grouted: Vnm = 2.25 × 483 × 44.72/1000 + 10.5 = 59.10 kip;  Vn = 0.75 × (59.10 + 18.0) = 57.83 kip
    c = combo(mw.analyze({**BASE, "grouting": "partial"}), "0.7D + E")
    assert c["Vn"] == pytest.approx(57.826, rel=1e-4) and c["phiVn"] == pytest.approx(46.26, rel=1e-3)


def test_shear_upper_limit_interpolation():
    assert mw.shear_limit_coef(0.2) == 6.0 and mw.shear_limit_coef(1.3) == 4.0 and mw.shear_limit_coef(0.625) == pytest.approx(5.0)
    # squat wall with heavy bond beams: force at 3 ft → Mu/(Vu dv) = 0.25; 2 #6 at 8 in: Vns = 0.5 × 0.88/8 × 60 × 144 = 475 kip
    r = mw.analyze({**BASE, "levels": [{"h": 3, "E": 30, "D": 60}], "hu": 12, "h_size": "#6", "h_count": 2, "h_spacing": 8})
    c = combo(r, "0.7D + E")
    # limit 6 × 1098 × 44.72/1000 = 294.6 kip governs
    assert c["limited"] and c["Vn"] == pytest.approx(294.62, rel=1e-4)


def test_maximum_reinforcement_by_hand():
    r = mw.analyze(BASE)
    k = chk(r, "Axial load for maximum reinforcement")
    # ordinary wall, Mu/(Vu dv) = 1: εs = 1.5 εy = 0.0031034;  c = 0.0025/0.0056034 × 140 = 62.46 in
    # C = 0.80 × 2 × 7.625 × 0.8 × 62.46 = 609.62 kip;  bar at 4 (compression, yields) +18.6;  bar at 72: ε = 0.000382 → 3.43 kip;  bar at 140: 18.6
    # allowed P = 609.62 + 18.6 − 3.43 − 18.6 = 606.19 kip;  P = D + 0.75L = 60 kip
    assert r["section"]["c_max"] == pytest.approx(62.4615, rel=1e-5)
    assert k["capacity"] == pytest.approx(606.19, rel=1e-4) and k["demand"] == pytest.approx(60) and k["ok"]
    # special wall: 4 εy → c = 0.0025/(0.0025 + 0.0082759) × 140 = 32.48 in
    assert mw.analyze({**BASE, "wall_type": "special"})["section"]["c_max"] == pytest.approx(32.48, rel=1e-3)
    # force at 6 ft: Mu/(Vu dv) = 0.5 < 1 → 1.5 εy even for a special wall
    assert mw.analyze({**BASE, "wall_type": "special", "levels": [{"h": 6, "E": 30, "D": 60}], "hu": 12})["section"]["alpha"] == 1.5


def test_special_wall_capacity_design_shear():
    r = mw.analyze({**BASE, "wall_type": "special"})
    c = combo(r, "0.7D + E")
    # Mn at Pn = 42 kip: both tension bars yield, C = 42 + 37.2 = 79.2 kip = 9.76 c → c = 8.115 in
    # Mn = 79.2 × (72 − 0.4 × 8.115) + 18.6 × 68 = 5445.3 + 1264.8 = 6710.1 k-in = 559.18 k-ft
    # shear at 1.25 Mn = 1.25 × 559.18/360 × 30 = 58.25 kip < φ × 2.5 Vu = 60 kip
    assert c["Mn"] == pytest.approx(559.18, rel=1e-4) and c["Vcap"] == pytest.approx(58.25, rel=1e-3)
    k = chk(r, "Shear at 1.25 Mn")
    assert k["capacity"] == pytest.approx(111.19, rel=1e-3)
    # 1.4D + E has more axial load and more Mn, so the 2.5 Vu cap (φ × 75 = 60 kip) governs there
    assert combo(r, "1.4D + E")["Vcap"] == pytest.approx(60.0)
    # prescriptive: ρv = 0.93/1098 = 0.00085, ρh = 0.20/(48 × 7.625) = 0.00055 < 0.0007 → fails; 72 in spacing > 48 in fails
    assert not chk(r, "Horizontal steel ratio")["ok"] and r["section"]["rho_h"] == pytest.approx(0.000546, rel=1e-2)
    assert r["section"]["rho_v"] == pytest.approx(0.000847, rel=1e-2)
    assert not chk(r, "Vertical bar spacing")["ok"] and chk(r, "Vertical bar spacing")["capacity"] == pytest.approx(48)
    assert not chk(r, "Sum of the steel ratios")["ok"]
    assert all(x["Vcap"] is None for x in mw.analyze(BASE)["combos"])


def test_self_weight_from_table():
    # fully grouted 8 in CMU = 83 psf: 83 × 12 × 12/1000 = 11.952 kip
    r = mw.analyze({**BASE, "self_weight": True})
    assert r["base"]["self_weight"] == pytest.approx(11.952) and r["base"]["P"]["D"] == pytest.approx(71.952)


def test_bad_input():
    with pytest.raises(DesignError):
        mw.analyze({"t_nominal": 9})
    with pytest.raises(DesignError):
        mw.analyze({"v_spacing": 20})
    with pytest.raises(DesignError):
        mw.analyze({"wall_type": "plain"})
    with pytest.raises(DesignError):
        mw.analyze({"lw": 2, "end_count": 3})
