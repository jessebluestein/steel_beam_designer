"""Concrete shear wall (in-plane) against hand calculations, ACI 318-19 Chapters 11, 18, 21 and 22.

Run: python -m pytest tests/test_concreteshearwall.py -q

Hand example: lw = 10 ft (120 in), h = 8 in, hw = 12 ft, f'c = 4000 psi, fy = 60 ksi, λ = 1,
one curtain: #5 at 18 in vertical, #4 at 12 in horizontal, no end bars, self weight left out.
One level at 12 ft: E = 50 kip, D = 100 kip, L = 40 kip. SDS = 1.0, ρ = 1.0.
  Acv = 120 × 8 = 960 in²,  hw/lw = 1.2 → αc = 3.0,  √f'c = 63.246 psi
  web bars: first bar 3 in clear of each end, n = floor(114/18) + 1 = 7 bars centred: 6, 24, 42, 60, 78, 96, 114 in
  ρl = 0.31/(18 × 8) = 0.002153,  ρt = 0.20/(12 × 8) = 0.002083
"""
import json

import pytest

from steeldesign import concreteshearwall as cw
from steeldesign.common import DesignError

BASE = dict(lw=10, t=8, fc=4000, fy=60, v_size="#5", v_spacing=18, h_size="#4", h_spacing=12, curtains=1, end_count=0,
            self_weight=False, SDS=1.0, rho=1.0, levels=[{"h": 12, "E": 50, "D": 100, "L": 40}])


def chk(r, name):
    return next(c for c in r["checks"] + r["limits"] if c["name"].startswith(name))


def combo(r, name):
    return next(c for c in r["combos"] if c["name"] == name)


def test_defaults_run_and_serialise():
    r = cw.analyze({})
    json.dumps(r)
    assert r["checks"] and r["limits"] and r["steps"] and r["notes"] and len(r["curve"]["design"]) > 50
    json.dumps(cw.analyze({"special": True, "shear_friction": True, "phi_shear_060": True}))


def test_base_actions_and_combinations():
    # two levels plus self weight: 150 pcf × 1 ft × 20 ft × 24 ft = 72 kip
    r = cw.analyze(dict(lw=20, t=12, self_weight=True, wc=150, SDS=0.5, rho=1.3, levels=[
        {"h": 12, "W": 10, "E": 20, "D": 50, "L": 30}, {"h": 24, "W": 6, "E": 30, "D": 40, "Lr": 12}]))
    b = r["base"]
    assert b["self_weight"] == pytest.approx(72.0)
    assert b["V"] == {"W": pytest.approx(16), "E": pytest.approx(50)}
    # M: W 10×12 + 6×24 = 264;  E 20×12 + 30×24 = 960 k-ft
    assert b["M"]["W"] == pytest.approx(264) and b["M"]["E"] == pytest.approx(960)
    assert b["P"]["D"] == pytest.approx(162) and b["P"]["L"] == pytest.approx(30) and b["P"]["Lr"] == pytest.approx(12)
    # (0.9 − 0.2 × 0.5) D + 1.3 E:  Pu = 0.8 × 162 = 129.6,  Vu = 65,  Mu = 1248
    c = combo(r, "0.8D + 1.3E")
    assert c["Pu"] == pytest.approx(129.6) and c["Vu"] == pytest.approx(65) and c["Mu"] == pytest.approx(1248)
    # 1.2D + L + 0.5Lr + W:  Pu = 194.4 + 30 + 6 = 230.4,  Vu = 16,  Mu = 264
    c = combo(r, "1.2D + L + 0.5Lr + W")
    assert c["Pu"] == pytest.approx(230.4) and c["Vu"] == pytest.approx(16) and c["Mu"] == pytest.approx(264)


def test_shear_strength_by_hand():
    r = cw.analyze(BASE)
    c = combo(r, "0.7D + E")
    # Vn = (3 × 63.246 + 0.002083 × 60000) × 960/1000 = (189.74 + 125.0) × 0.96 = 302.15 kip < 8√f'c Acv = 485.7 kip
    assert c["Vn"] == pytest.approx(302.15, rel=1e-4) and r["section"]["Vn_limit"] == pytest.approx(485.73, rel=1e-4)
    assert c["phiVn"] == pytest.approx(0.75 * 302.15, rel=1e-4)
    k = chk(r, "In-plane shear")
    assert k["demand"] == pytest.approx(50) and k["dcr"] == pytest.approx(50 / 226.61, rel=1e-3)
    # φ = 0.60 only in seismic combinations
    r6 = cw.analyze({**BASE, "phi_shear_060": True})
    assert combo(r6, "0.7D + E")["phiVn"] == pytest.approx(0.60 * 302.15, rel=1e-4)
    assert combo(r6, "1.2D + 1.6L")["phi_v"] == 0.75


def test_alpha_c_and_upper_limit():
    assert cw.alpha_c(1.0) == 3.0 and cw.alpha_c(2.5) == 2.0 and cw.alpha_c(1.75) == pytest.approx(2.5)
    # heavy horizontal steel: #6 at 4 in, ρt = 0.44/32 = 0.01375 → 189.74 + 825 psi > 8√f'c = 506 psi, so Vn = 485.7 kip
    r = cw.analyze({**BASE, "h_size": "#6", "h_spacing": 4})
    assert combo(r, "0.7D + E")["Vn"] == pytest.approx(485.73, rel=1e-4)


def test_strain_compatibility_point_by_hand():
    sec = cw.Section(120, 8, 4000, 60, [(x, 0.31) for x in (6, 24, 42, 60, 78, 96, 114)])
    p = sec.point(24.0)
    # a = 0.85 × 24 = 20.4 in;  Cc = 0.85 × 4 × 20.4 × 8 = 554.88 kip at 60 − 10.2 = 49.8 in from mid-length
    # bar at 6: ε = 0.003 × 18/24 = 0.00225 > εy → 60 − 3.4 = 56.6 ksi → 17.546 kip;  bar at 24: zero
    # bars at 42 … 114: ε ≤ −0.00225 → −60 ksi → −18.6 kip each
    # Pn = 554.88 + 17.546 − 5 × 18.6 = 479.43 kip
    # Mn = 554.88 × 49.8 + 17.546 × 54 + 18.6 × (−18 + 0 + 18 + 36 + 54) = 27633 + 947.5 + 1674 = 30254.5 k-in
    assert p["Pn"] == pytest.approx(479.426, rel=1e-5) and p["Mn"] == pytest.approx(30254.5, rel=1e-5)
    # εt = 0.003 (114 − 24)/24 = 0.01125 → tension controlled
    assert p["eps_t"] == pytest.approx(0.01125) and p["phi"] == pytest.approx(0.9)
    # transition: c = 42.75 → εt = 0.005, φ = 0.65 + 0.25 (0.005 − 0.002069)/0.003 = 0.8943;  c = 80 → εt < εy, φ = 0.65
    assert sec.point(42.75)["phi"] == pytest.approx(0.8943, rel=1e-3) and sec.point(80)["phi"] == pytest.approx(0.65)
    # Po = 0.85 × 4 × (960 − 2.17) + 60 × 2.17 = 3256.6 + 130.2 = 3386.8 kip
    assert sec.Po == pytest.approx(3386.82, rel=1e-5)
    assert sec.at_axial(479.426)["c"] == pytest.approx(24.0, rel=1e-4)


def test_design_moment_at_pu_matches_the_hand_point():
    # Pu = 0.9 × 479.43 = 431.48 kip → φMn = 0.9 × 30254.5/12 = 2269.1 k-ft.  1.2D + 1.6L with D = 306.24, L = 40 gives it.
    r = cw.analyze({**BASE, "levels": [{"h": 12, "E": 50, "D": 306.2362, "L": 40}]})
    c = combo(r, "1.2D + 1.6L")
    assert c["Pu"] == pytest.approx(431.483, rel=1e-5) and c["phiMn"] == pytest.approx(2269.1, rel=3e-3)
    # φPn,max = 0.65 × 0.80 × 3386.8 = 1761.1 kip
    assert chk(r, "Axial compression")["capacity"] == pytest.approx(1761.1, rel=1e-4)


def test_layout_with_end_bars():
    # 16 ft wall, 4 #8 lumped 6 in from each end; web bars start 12 in from each end: n = floor(168/12) + 1 = 15
    r = cw.analyze(dict(lw=16, t=12, v_spacing=12, curtains=2, end_count=4, end_size="#8", end_dist=6))
    web = [b for b in r["bars"] if b["kind"] == "web"]
    assert len(web) == 15 and web[0]["x"] == pytest.approx(12) and web[-1]["x"] == pytest.approx(180) and web[0]["As"] == pytest.approx(0.62)
    ends = [b for b in r["bars"] if b["kind"] == "end"]
    assert [b["x"] for b in ends] == [6, 186] and ends[0]["As"] == pytest.approx(3.16)
    assert r["section"]["Ast"] == pytest.approx(15 * 0.62 + 2 * 3.16)


def test_minimum_reinforcement_spacing_and_curtains():
    r = cw.analyze(BASE)
    # 0.5 φ αc λ √f'c Acv = 0.5 × 0.75 × 3 × 63.246 × 960/1000 = 68.3 kip > Vu = 50: Table 11.6.1, #5 and smaller (ratios are reported in percent)
    assert chk(r, "Vertical web steel ratio")["capacity"] == pytest.approx(0.12) and chk(r, "Horizontal web steel ratio")["capacity"] == pytest.approx(0.20)
    assert chk(r, "Vertical web steel ratio")["demand"] == pytest.approx(0.2153, abs=1e-4)
    assert chk(r, "Vertical bar spacing")["capacity"] == pytest.approx(18) and chk(r, "Curtains")["capacity"] == 1
    # E = 100 kip > 68.3: 11.6.2. ρt = 0.002083 < 0.0025 fails; ρl min = 0.0025; spacing lw/3 = 40 → 18, lw/5 = 24 → 18
    r = cw.analyze({**BASE, "levels": [{"h": 12, "E": 100, "D": 100, "L": 40}]})
    assert chk(r, "Horizontal web steel ratio")["capacity"] == pytest.approx(0.25) and not chk(r, "Horizontal web steel ratio")["ok"]
    assert chk(r, "Vertical web steel ratio")["capacity"] == pytest.approx(0.25) and not r["ok"]
    # 12 in wall needs two curtains (11.7.2.3)
    r = cw.analyze({**BASE, "t": 12})
    assert chk(r, "Curtains")["capacity"] == 2 and not chk(r, "Curtains")["ok"]


def test_shear_friction_by_hand():
    r = cw.analyze({**BASE, "shear_friction": True, "sf_surface": "roughened"})
    k = chk(r, "Shear friction")
    # 0.7D + E: Avf fy = 2.17 × 60 = 130.2 kip, Nu = 0.7 × 100 = 70 kip, μ = 1.0 → Vn = 200.2 kip
    # limit min(0.2 × 4000, 480 + 0.08 × 4000, 1600) = 800 psi × 960 = 768 kip;  φVn = 0.75 × 200.2 = 150.15 kip
    assert k["capacity"] == pytest.approx(150.15, rel=1e-4) and k["demand"] == pytest.approx(50)
    r = cw.analyze({**BASE, "shear_friction": True, "sf_surface": "smooth"})
    assert chk(r, "Shear friction")["capacity"] == pytest.approx(0.75 * 0.6 * 200.2, rel=1e-4)


def test_special_wall_boundary_triggers():
    r = cw.analyze({**BASE, "special": True, "du_ratio": 0.007})
    b = r["boundary"]
    # hw/lw = 1.2 < 2 → stress method. 1.4D + L + E: Pu = 180 kip, Mu = 600 k-ft
    # σ = 180/960 + 7200/(8 × 120²/6) = 0.1875 + 0.375 = 0.5625 ksi < 0.2 f'c = 0.8 ksi → not required
    assert b["method"] == "stress" and not b["displacement_applies"]
    assert b["stress"] == pytest.approx(562.5) and b["stress_limit"] == pytest.approx(800) and not b["required"]
    # displacement limit: lw/(600 × 1.5 × 0.007) = 120/6.3 = 19.05 in;  δu/hw below 0.005 is raised to 0.005 → 26.67 in
    assert b["c_limit"] == pytest.approx(19.048, rel=1e-4)
    assert cw.analyze({**BASE, "special": True, "du_ratio": 0.002})["boundary"]["c_limit"] == pytest.approx(26.667, rel=1e-4)
    # length = max(c − 0.1 lw, c/2)
    assert b["length"] == pytest.approx(max(b["c"] - 12, b["c"] / 2))
    # more moment: Mu = 1800 k-ft → σ = 0.1875 + 21600/19200 = 1.3125 ksi → required
    r = cw.analyze({**BASE, "special": True, "levels": [{"h": 12, "E": 150, "D": 100, "L": 40}]})
    assert r["boundary"]["required"] and r["boundary"]["stress"] == pytest.approx(1312.5)
    assert any(c["name"].startswith("Boundary element width") for c in r["limits"])


def test_special_wall_shear_amplification():
    # hw/lw = 36/12 = 3 > 2 with three levels: ωv = 0.9 + ns/10, ns = max(3, 0.007 × 432 = 3.024) → 1.2024
    assert cw.omega_w(3.0, 3.024) == pytest.approx(1.2024) and cw.omega_w(1.9, 5) == 1.0 and cw.omega_w(3, 30) == pytest.approx(1.8)
    r = cw.analyze({"lw": 12, "special": True, "shear_amp": 2.0})
    c = combo(r, "0.7D + E")
    assert c["Ve"] == pytest.approx(2.0 * c["Vu"])
    assert next(x for x in r["combos"] if "W" in x["factors"])["amp"] == 1.0
    r = cw.analyze({"lw": 12, "special": True})
    assert all(1.5 * 1.2024 - 1e-6 <= x["amp"] <= 3.0 for x in r["combos"] if x["seismic"])
    # an individual pier may use 10√f'c Acw (18.10.4.4)
    r10 = cw.analyze({"lw": 12, "special": True, "individual_pier": True})
    assert r10["section"]["Vn_limit"] == pytest.approx(1.25 * r["section"]["Vn_limit"])


def test_interaction_helpers():
    pts = [(0, -10), (50, 0), (80, 40), (60, 80), (0, 120)]
    assert cw.moment_at(pts, 20) == pytest.approx(65) and cw.moment_at(pts, 100) == pytest.approx(30) and cw.moment_at(pts, 130) is None
    cut = cw.clip_curve(pts, 100)
    assert cut[-1] == (pytest.approx(30), 100) and len(cut) == 5


def test_bad_input():
    with pytest.raises(DesignError):
        cw.analyze({"levels": []})
    with pytest.raises(DesignError):
        cw.analyze({"hw": 10})                     # below the top level
    with pytest.raises(DesignError):
        cw.analyze({"v_size": "#99"})
    with pytest.raises(DesignError):
        cw.analyze({"sf_surface": "glass"})
