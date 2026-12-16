"""Validation against AISC Design Examples (v16), AISC Manual tables and closed-form beam solutions.

Run: python -m pytest tests -q
"""
import math

import pytest

from steeldesign import beam, column, tension
from steeldesign.connections import base_plate, bearing_plate, bolts, shear_tab, welds
from steeldesign.members import Member


def close(a, b, rel=0.005):
    return abs(a - b) <= rel * abs(b)


# ------------------------------------------------------------------ flexure (Chapter F)
def test_w18x50_braced_phiMp():          # AISC Example F.1-1A
    assert close(Member("W18x50").flexure()["phiMn"] / 12, 378.8)


def test_w18x50_Lp_Lr():                 # AISC Example F.1-2B
    p = Member("W18x50").ltb_params()
    assert close(p["Lp"] / 12, 5.83, 0.003) and close(p["Lr"] / 12, 16.9, 0.005)


def test_w18x50_ltb_cb1():               # AISC Example F.1-2A
    assert close(Member("W18x50").flexure(Lb=11.67 * 12, Cb=1.0)["phiMn"] / 12, 302.0, 0.003)


def test_w21x48_flb():                   # AISC Example F.3A
    r = Member("W21x48").flexure()
    assert r["eq"] == "F3-1" and close(r["phiMn"] / 12, 397.7, 0.002)


def test_w18x50_shear():                 # AISC Manual Table 3-2
    assert close(Member("W18x50").shear()["phiVn"], 192, 0.005)


def test_w40x215_shear_nominal():
    r = Member("W40x215").shear()
    assert close(r["Aw"], 25.35, 0.002) and close(r["Vn"], 760.5, 0.002)


# ------------------------------------------------------------------ compression (Chapter E)
def test_w14x132_30ft():                 # AISC Manual Table 4-1a: 892 kip
    assert close(Member("W14x132").compression(360, 360)["phiPn"], 892, 0.003)


def test_w14x90_15ft():                  # AISC Manual Table 4-1a: 1000 kip
    assert close(Member("W14x90").compression(180, 180)["phiPn"], 1000, 0.005)


def test_hss_slender_wall_reduces_area():
    c = Member("HSS12x12x1/4").compression(120, 120)
    assert c["slender"] and c["Ae"] < Member("HSS12x12x1/4").A


# ------------------------------------------------------------------ combined (Chapter H)
def test_h1a_beam_column():              # AISC Example H.1A, W14x99: 0.928
    r = column.analyze({"shape": "W14x99", "height": 14, "settings": {"second_order": "none"},
                        "loads": [{"type": "D", "P": 400 / 1.4, "Mx_top": 250 / 1.4, "Mx_bot": 250 / 1.4,
                                   "My_top": 80 / 1.4, "My_bot": 80 / 1.4}]})
    assert close(r["gov"]["dcr"], 0.928, 0.01)


def test_b1_reverse_curvature_is_one():
    r = column.analyze({"shape": "W10x33", "height": 12,
                        "loads": [{"type": "D", "P": 50, "Mx_top": 20, "Mx_bot": -20}]})
    assert r["gov"]["B1x"] == 1.0


# ------------------------------------------------------------------ beam analysis
def simple(L=20, w=1.0, shape="W16x31", **kw):
    return {"shape": shape, "length": L, "self_weight": False,
            "supports": [{"x": 0, "type": "pin"}, {"x": L, "type": "pin"}],
            "dist_loads": [{"type": "D", "x1": 0, "x2": L, "w1": w}], **kw}


def test_simple_span_uniform():
    r = beam.analyze(simple())
    assert close(r["flexure"]["Mu"], 1.4 * 1.0 * 20 ** 2 / 8, 0.001)
    d = r["deflection"]["TL"]["governing"]["defl"]
    assert close(d, 5 * (1 / 12) * 240 ** 4 / (384 * 29000 * 375), 0.002)


def test_cantilever_tip():
    m = {"shape": "W12x26", "length": 8, "self_weight": False, "supports": [{"x": 0, "type": "fixed"}],
         "point_loads": [{"type": "D", "x": 8, "P": 2}]}
    r = beam.analyze(m)
    assert close(abs(r["flexure"]["Mu"]), 1.4 * 2 * 8, 0.001)
    assert close(r["deflection"]["TL"]["governing"]["defl"], 2 * 96 ** 3 / (3 * 29000 * 204), 0.003)


def test_two_span_middle_support_moment():
    m = {"shape": "W12x26", "length": 40, "self_weight": False,
         "supports": [{"x": 0, "type": "pin"}, {"x": 20, "type": "pin"}, {"x": 40, "type": "pin"}],
         "dist_loads": [{"type": "D", "x1": 0, "x2": 40, "w1": 1.0}]}
    r = beam.analyze(m)
    mid = [x for x in r["reactions"] if abs(x["x"] - 20) < 1e-6][0]
    assert close(mid["by_type"]["D"], 1.25 * 20, 0.002)


def test_project_file_roundtrip():
    import json
    from pathlib import Path
    proj = json.loads((Path(__file__).parents[1] / "examples" / "example-project.json").read_text())
    for b in proj["beams"]:
        r = beam.analyze(beam.from_project_beam(b, proj["project"]))
        assert r["checks"]["flexure"]["dcr"] > 0


def test_hss_beam_runs():
    r = beam.analyze(simple(shape="HSS8x4x1/4", L=12, w=0.3))
    assert r["section"]["family"] == "HSS" and r["checks"]["flexure"]["dcr"] > 0


def test_design_returns_lightest_first():
    opts = beam.design(simple(L=24, w=1.2), count=3)
    assert opts and opts[0]["W"] <= opts[-1]["W"]


# ------------------------------------------------------------------ connections
@pytest.mark.parametrize("n,ex,C", [(2, 2, 1.18), (3, 3, 1.75)])
def test_bolt_group_C(n, ex, C):         # AISC Manual Table 7-6, one column, s = 3 in.
    assert abs(bolts.bolt_group_C(bolts.grid(n, 1, 3), ex)[0] - C) < 0.015


def test_bolt_group_concentric():
    assert bolts.bolt_group_C(bolts.grid(4, 2), 0)[0] == 8


def test_weld_two_lines_concentric():    # AISC Manual Table 8-4, k = 0, a = 0: C = 3.71
    Rn, _ = welds.weld_group_strength(welds.weld_lines("two_vertical", 4, 10), 0, 0, 1 / 16)
    assert close(Rn / 10, 3.71, 0.003)


def test_weld_transverse_increase():
    Rn, _ = welds.weld_group_strength(welds.weld_lines("two_horizontal", 5, 4), 0, 0, 1 / 16)
    assert close(Rn / 10, 1.5 * 1.856, 0.01)


def test_bolt_strengths():               # 3/4 in. Group A-N: 17.9 kip; Group B-X: 27.8 kip (Table 7-1)
    assert close(bolts.shear_strength(0.75, "A325", "N"), 17.9, 0.003)
    assert close(bolts.shear_strength(0.75, "A490", "X"), 27.8, 0.003)


def test_shear_tab_runs():
    r = shear_tab.analyze({"beam": "W16x50", "Ru": 49.6, "n": 4, "tp": 0.375, "w": 0.3125})
    assert r["ok"]


def test_base_plate_axial():
    r = base_plate.analyze({"column": "W12x96", "Pu": 682, "B": 22, "N": 22, "tp": 1.5, "fc": 4, "A2_B": 24, "A2_N": 24})
    m = (22 - 0.95 * 12.7) / 2
    n = (22 - 0.8 * 12.2) / 2
    assert close(r["geometry"]["m"], m, 0.01) and close(r["geometry"]["n"], n, 0.01)


def test_bearing_plate():
    r = bearing_plate.analyze({"beam": "W18x50", "Ru": 60, "N": 6, "B": 10, "tp": 1.125, "fc": 3})
    assert r["ok"]


def test_tension_angle():
    r = tension.analyze({"shape": "L4x4x3/8", "length": 12, "loads": [{"type": "D", "P": 10}], "U": 0.8,
                         "holes": {"n": 1, "dia": 0.8125}})
    assert close(r["tension"]["phiPn_y"], 0.9 * 36 * 2.86, 0.002)


# ---------------------------------------------------------------- composite beam
def test_stud_strength_manual_table_3_21():
    from steeldesign.composite import stud_strength
    # 3/4 in stud, solid slab: 4 ksi NW 145 pcf -> 21.5 kip; 3 ksi LW 110 pcf -> 17.1 kip
    assert stud_strength(0.75, 65, 4, 145, "none")["Qn"] == pytest.approx(21.5, abs=0.05)
    assert stud_strength(0.75, 65, 3, 110, "none")["Qn"] == pytest.approx(17.1, abs=0.05)
    # deck perpendicular, 1 stud per rib, weak position: Rg 1.0, Rp 0.6 -> 0.6*0.442*65 = 17.2
    assert stud_strength(0.75, 65, 4, 145, "perpendicular", 1, "weak")["Qn"] == pytest.approx(17.2, abs=0.05)
    # 2 per rib weak: 0.85*0.6*0.4418*65 = 14.6
    assert stud_strength(0.75, 65, 4, 145, "perpendicular", 2, "weak")["Qn"] == pytest.approx(14.6, abs=0.05)


def test_composite_full_plastic_pna_in_slab():
    from steeldesign import shapes
    from steeldesign.composite import plastic_moment
    # W21x50, b = 90 in, tc = 7.5, hr = 3, f'c = 4: a = 735/(0.85*4*90) = 2.40, Y2 = 6.30
    pm = plastic_moment(shapes.get("W21x50"), 50, 90, 7.5, 3, 4, 1e9)
    assert pm["a"] == pytest.approx(2.402, abs=0.002)
    assert 0.9 * pm["Mn"] / 12 == pytest.approx(735 * (20.8 / 2 + 6.299) * 0.9 / 12, rel=1e-4)


def test_composite_partial_equilibrium_and_bounds():
    from steeldesign import shapes
    from steeldesign.composite import plastic_moment
    s = shapes.get("W21x50")
    prev = 0
    for q in (150, 300, 450, 600, 735):
        pm = plastic_moment(s, 50, 90, 7.5, 3, 4, q)
        assert pm["Mn"] > prev           # moment grows with stud force
        prev = pm["Mn"]
    assert prev / 12 * 0.9 <= 920.6 + 0.1
    # zero studs -> plastic moment of the steel alone
    # (fillets are ignored in the plastic distribution, so ~2 % under Zx·Fy)
    assert plastic_moment(s, 50, 90, 7.5, 3, 4, 0)["Mn"] == pytest.approx(50 * 110, rel=0.03)


def test_composite_design_returns_working_beams():
    from steeldesign import composite
    opts = composite.design({}, count=3)
    assert opts and all(o["max_dcr"] <= 1.0 for o in opts)
    r = composite.analyze({"shape": opts[0]["shape"], "studs": {"n": opts[0]["studs"]}})
    assert r["ok"]


# ------------------------------------------------- regressions from the formula audit
def test_unequal_angle_e5_short_leg_connected():
    from steeldesign.members import Member
    # L6x4x1/2 A36, 8 ft, connected through the short leg: Lc/r = 72 + 0.75(96/1.91) + 4((6/4)^2 - 1)
    r = Member("L6x4x1/2", "A36").compression(96, 96, 96, "short")
    assert r["phiPn"] == pytest.approx(77.0, abs=0.3)


def test_base_plate_thickness_continuous_with_tiny_moment():
    from steeldesign.connections import base_plate as bp
    base = dict(column="W10x33", Pu=150, N=20, B=14, tp=1.25)
    t0 = bp.analyze(dict(base, Mu=0))["t_required"]
    t1 = bp.analyze(dict(base, Mu=0.01))["t_required"]
    assert t1 >= 0.95 * t0      # the n cantilever still governs with a negligible moment


def test_tension_w_shape_holes_use_flange_thickness():
    from steeldesign import tension
    r = tension.analyze({"shape": "W12x40", "length": 10, "loads": [{"type": "D", "P": 50}],
                         "holes": {"n": 4, "dia": 0.875}})
    # An = 11.7 - 4 (15/16)(0.515) = 9.77 in^2
    assert r["tension"]["An"] == pytest.approx(11.7 - 4 * 0.9375 * 0.515, abs=0.02)


def test_masonry_bearing_uses_080_fm():
    from steeldesign.connections import bearing_plate
    r = bearing_plate.analyze({"beam": "W18x50", "Ru": 10, "N": 6, "B": 10, "tp": 0.75, "fc": 2, "support": "masonry"})
    brg = next(c for c in r["checks"] if c["name"].startswith("Bearing on"))
    assert brg["capacity"] == pytest.approx(0.60 * 0.80 * 2 * 60, rel=1e-6)


def test_bolt_group_edge_tearout_governs_short_edge():
    from steeldesign.connections import bolts
    base = dict(nrows=3, ncols=1, s=3, db=0.75, Pu=10, t_ply=0.5, Fu_ply=58)
    r0 = bolts.bolt_group(base)
    r1 = bolts.bolt_group(dict(base, le=1.0))
    # lc = 1.0 - 13/16/2 = 0.594; 0.75 * 1.2 * 0.594 * 0.5 * 58 = 15.5 kip per bolt
    assert r1["phi_rn_bearing"] == pytest.approx(0.75 * 1.2 * (1.0 - 0.8125 / 2) * 0.5 * 58, rel=1e-3)
    assert r1["phiRn"] < r0["phiRn"]


def test_shear_tab_coped_beam_checks_present():
    from steeldesign.connections import shear_tab
    r = shear_tab.analyze({"beam": "W16x26", "Ru": 40, "n": 4, "s": 3, "db": 0.75, "tp": 0.375,
                           "a": 3, "w": 0.25, "cope_top": 4, "cope_depth": 1.5})
    names = [c["name"] for c in r["checks"]]
    assert "Beam web shear rupture at cope" in names
    assert "Coped web local buckling / yielding" in names
    deep = shear_tab.analyze({"beam": "W16x26", "Ru": 40, "n": 4, "s": 3, "db": 0.75, "tp": 0.375,
                              "a": 3, "w": 0.25, "cope_top": 10, "cope_depth": 1.5})
    gb = lambda res: next(c for c in res["checks"] if c["name"].startswith("Coped web local"))["capacity"]
    assert gb(deep) < gb(r)       # longer cope buckles at lower moment


def test_double_angle_angle_limit_states():
    from steeldesign.connections import double_angle
    r = double_angle.analyze({"beam": "W18x50", "Ru": 60, "n": 4, "s": 3, "db": 0.75,
                              "angle": "L4x3-1/2x5/16", "Lev": 1.25, "g_beam": 2.25, "g_support": 2.5})
    cap = {c["name"]: c["capacity"] for c in r["checks"]}
    # 2 angles, L = 11.5, t = 0.313 (tabulated), A36: yield 2(0.6)(36)(11.5)(0.313)
    assert cap["Angle shear yielding"] == pytest.approx(2 * 0.6 * 36 * 11.5 * 0.313, rel=1e-4)
    # rupture 2(0.75)(0.6)(58)(11.5 - 4(13/16 + 1/16))(0.313)
    assert cap["Angle shear rupture"] == pytest.approx(2 * 0.75 * 0.6 * 58 * (11.5 - 4 * 0.875) * 0.313, rel=1e-4)
    # per-bolt sums (J3.6/J3.11): support side 2(13.8 + 3·17.9), beam side 27.5 + 3·31.15
    assert cap["Bolts at support (shear, bearing, tearout)"] == pytest.approx(134.9, abs=0.3)
    assert cap["Bolts at beam web (shear, bearing, tearout)"] == pytest.approx(121.0, abs=0.3)
    assert r["ok"]


def test_coped_beam_top_bolt_tearout_and_znet():
    from steeldesign.connections import double_angle, shear_tab
    base = {"beam": "W18x50", "Ru": 60, "n": 4, "s": 3, "db": 0.75, "angle": "L4x3-1/2x5/16", "Lev": 1.25}
    unc = double_angle.analyze(base)
    cop = double_angle.analyze(dict(base, cope_top=5, cope_depth=2))
    k = "Bolts at beam web (shear, bearing, tearout)"
    capof = lambda r: next(c["capacity"] for c in r["checks"] if c["name"] == k)
    assert capof(cop) < capof(unc)          # top bolt tears out toward the cope
    st = shear_tab.analyze({"beam": "W18x50", "Ru": 40, "n": 4, "s": 3, "db": 0.75, "tp": 0.375, "a": 3,
                            "w": 0.25, "cope_top": 5, "cope_depth": 2})
    rup = next(c for c in st["checks"] if c["name"] == "Coped section flexural rupture")
    # tee W18x50 coped 2 in: Znet = 42.5 in³ (plastic), φMn = 0.75·65·Znet
    assert rup["capacity"] == pytest.approx(0.75 * 65 * 42.46, rel=3e-3)


def test_moment_bfp_hand_values():
    from steeldesign.connections import moment_bfp
    r = moment_bfp.analyze({"beam": "W18x50", "column": "W14x90", "Mu": 200, "plate_t": 0.75, "plate_b": 8,
                            "db": 0.875, "rows": 4, "s": 3, "g": 4})
    cap = {c["name"]: c["capacity"] for c in r["checks"]}
    assert r["Puf"] == pytest.approx(2400 / (17.99 + 0.75), rel=2e-3)
    assert cap["Column flange local bending (tension flange)"] == pytest.approx(0.9 * 6.25 * 50 * 0.71 ** 2, rel=1e-3)
    assert cap["Column panel zone shear"] == pytest.approx(0.9 * 0.6 * 50 * 14.0 * 0.44, rel=1e-3)
    # F13.1: Fu Afn < Fy Afg, so Mn = Fu Afn / Afg Sx
    Afg = 7.5 * 0.57
    Afn = Afg - 2 * (15 / 16 + 1 / 16) * 0.57
    assert cap["Beam flexure with flange holes"] == pytest.approx(0.9 * 65 * Afn / Afg * 88.9 / 12, rel=2e-3)
    assert cap["Bolts: shear and bearing/tearout"] == pytest.approx(8 * 0.75 * 54 * math.pi * 0.875 ** 2 / 4, rel=1e-4)


# ------------------------------------------------------------------ floor vibration
def test_vibration_beam_only_hand_calc():
    from steeldesign import shapes, vibration
    from steeldesign.common import E
    r = vibration.analyze({"beam": "W18x35", "Lj": 30, "S": 10, "girder": None,
                           "slab": {"tc": 6.25, "hr": 3, "fc": 4, "wc": 110, "deck_psf": 2},
                           "sdl": 4, "live": 11, "beta": 0.03, "ao": 0.5, "floor_width": 1000})
    s = shapes.get("W18x35")
    Ec = 110 ** 1.5 * 2
    n = E / (1.35 * Ec)
    It, _ = vibration.composite_I(s, 120, 6.25, 3, n)
    w = ((110 * (3.25 + 1.5) / 12 + 2 + 15) * 10 + 35) / 1000
    dj = 5 * w / 12 * 360 ** 4 / (384 * E * It)
    fn = 0.18 * (386.1 / dj) ** 0.5
    assert r["fn"] == pytest.approx(fn, rel=1e-6)
    Ds = 4.75 ** 3 / n
    Bj = 2.0 * (Ds / (It / 10)) ** 0.25 * 30
    W = w / 10 * Bj * 30
    assert r["W"] == pytest.approx(W, rel=1e-6)
    assert r["ap"] == pytest.approx(0.065 * math.exp(-0.35 * fn) / (0.03 * W) * 100, rel=1e-6)


def test_vibration_composite_I_parallel_axis():
    from steeldesign import shapes, vibration
    s = shapes.get("W18x35")
    # no slab (b -> 0) gives the steel Ix
    I0, _ = vibration.composite_I(s, 1e-9, 6.25, 3, 9)
    assert I0 == pytest.approx(s["Ix"], rel=1e-6)


def test_vibration_girder_lowers_frequency():
    from steeldesign import vibration
    a = vibration.analyze({"beam": "W18x35", "girder": None})
    b = vibration.analyze({"beam": "W18x35", "girder": "W24x55", "Lg": 30})
    assert b["fn"] < a["fn"]


# ------------------------------------------------------------------ angle lintel (F10)
def test_lintel_f10_braced_yielding():
    from steeldesign import lintel, shapes
    s = shapes.get("L4x4x3/8")
    f = lintel.f10_flexure(s, 36, "long", braced=True)
    S_toe = 4.32 / (4 - 1.13)
    assert f["phiMn"] == pytest.approx(0.9 * 1.5 * 36 * S_toe, rel=1e-4)    # F10-1 governs (compact leg)


def test_lintel_f10_leg_local_buckling_thin_leg():
    from steeldesign import lintel, shapes
    s = shapes.get("L6x6x5/16")         # b/t = 19.2 > 0.54 sqrt(E/Fy) = 15.3 for A36
    f = lintel.f10_flexure(s, 36, "long", braced=True)
    assert f["limit_state"] == "leg local buckling"


def test_lintel_unbraced_less_than_braced_and_triangle_load():
    from steeldesign import lintel
    base = {"angle": "L4x4x3/8", "opening": 6, "wall_psf": 40, "wall_height": 8}
    assert lintel.analyze(dict(base, braced=False))["phiMn"] < lintel.analyze(base)["phiMn"]
    r = lintel.analyze(base)
    L = 6 + 4 / 12
    # arching: 45° triangle, peak 40 psf × L/2; M = w0 L²/12 (+ self weight)
    M_D = 0.040 * L / 2 * L ** 2 / 12 + 0.0098 * L ** 2 / 8
    assert r["arching"] and r["Mu"] == pytest.approx(1.4 * M_D, rel=1e-6)


# ----------------------------------------------------------------------------- wood (NDS ASD)
def _wood_model(L=20.0, D=0.15, Lv=0.4, top="continuous"):
    return {"length": L, "dist_loads": [{"x1": 0, "x2": L, "w1": D, "w2": D, "type": "D"},
                                        {"x1": 0, "x2": L, "w1": Lv, "w2": Lv, "type": "L"}],
            "bracing": {"top": {"mode": top}, "bottom": {"mode": "supports"}}}


def test_wood_glulam_hand_values():
    from steeldesign import wood
    r = wood.check_member(_wood_model(), {"name": "3-1/8 × 18 24F-V4 DF GLB"})
    w = 0.55 + 35 * 3.125 * 18 / 144 / 1000
    M = w * 20 ** 2 / 8
    assert r["bending"]["M"] == pytest.approx(M, rel=1e-3)
    assert r["bending"]["fb"] == pytest.approx(M * 12000 / (3.125 * 18 ** 2 / 6), rel=1e-3)
    assert r["bending"]["Fbp"] == pytest.approx(2400, rel=1e-6)          # CV capped at 1.0
    I = 3.125 * 18 ** 3 / 12
    dLL = 5 * (0.4 / 12) * 240 ** 4 / (384 * 1800 * I)
    assert r["defl_LL"]["defl"] == pytest.approx(dLL, rel=2e-3)
    assert r["ok"]


def test_wood_sawn_size_factor_and_stability():
    from steeldesign import wood
    # 6x14 No.1 B&S: CF = (12/13.5)^(1/9)
    r = wood.check_member(_wood_model(16, 0.2, 0.3), {"name": "6x14 DF-L No.1 B&S"})
    assert r["props"]["CF"] == pytest.approx((12 / 13.5) ** (1 / 9), rel=1e-6)
    assert r["bending"]["Fbp"] == pytest.approx(1350 * (12 / 13.5) ** (1 / 9), rel=1e-4)
    # unbraced top edge: CL < 1 per NDS 3.3.3
    u = wood.check_member(_wood_model(16, 0.2, 0.3, top="supports"), {"name": "6x14 DF-L No.1 B&S"})
    lu = 16 * 12
    Le = 1.63 * lu + 3 * 13.5 if lu / 13.5 <= 14.3 else 1.84 * lu
    RB = math.sqrt(Le * 13.5 / 5.5 ** 2)
    FbE = 1.2 * 580000 / RB ** 2
    Fs = 1350 * (12 / 13.5) ** (1 / 9)
    a = FbE / Fs
    CL = (1 + a) / 1.9 - math.sqrt(((1 + a) / 1.9) ** 2 - a / 0.95)
    assert u["bending"]["Fbp"] == pytest.approx(Fs * CL, rel=1e-4)


def test_wood_load_duration_snow():
    from steeldesign import wood
    m = {"length": 12, "dist_loads": [{"x1": 0, "x2": 12, "w1": 0.1, "w2": 0.1, "type": "D"},
                                      {"x1": 0, "x2": 12, "w1": 0.3, "w2": 0.3, "type": "S"}]}
    r = wood.check_member(m, {"name": "4x12 DF-L No.2"})
    assert "CD 1.15" in r["bending"]["factors"]
    assert r["bending"]["Fbp"] == pytest.approx(900 * 1.15 * 1.1, rel=1e-4)


def test_wood_alternatives_lists_passing_members():
    from steeldesign import wood
    out = wood.alternatives(_wood_model())
    assert out["options"]
    assert all(o["max_ratio"] <= 1.0 for o in out["options"])
    kinds = {o["kind"] for o in out["options"]}
    assert {"glulam", "lvl"} <= kinds


# ----------------------------------------------------------------------------- frames
def test_frame2d_pdelta_matches_amplifier():
    from steeldesign.frame2d import Frame
    f = Frame()
    a, b = f.node(0, 0), f.node(0, 144)
    f.support(a, True, True, True)
    f.member(a, b, 29000, 10, 100, nseg=8)
    d1 = f.solve({b: (1, -100, 0)}, {}, second_order=False)["U"][b][0]
    d2 = f.solve({b: (1, -100, 0)}, {}, second_order=True)["U"][b][0]
    assert d1 == pytest.approx(144 ** 3 / (3 * 29000 * 100), rel=1e-9)
    Pcr = math.pi ** 2 * 29000 * 100 / (4 * 144 ** 2)
    assert d2 == pytest.approx(d1 / (1 - 100 / Pcr), rel=0.01)


def _portal(kind="moment", H=10.0, layout="diagonal", base="pinned"):
    return {"kind": kind, "bays": [20], "braced_bays": [0],
            "settings": {"base": base, "layout": layout, "self_weight": False},
            "stories": [{"height": 15, "column": "W12x53", "beam": "W18x35", "brace": "HSS6x6x3/8", "W": H}]}


def test_moment_portal_pinned_base_statics():
    from steeldesign import frames
    r, (M, gf, combos, m, _) = frames.analyze(_portal(), _internal=True)
    # 0.9D + 1.0W →: no gravity, so the column top moment is H/2 · h (DAM stiffness does not change statics)
    ci = next(i for i, c in enumerate(combos) if c["factors"].get("W") == 1.0 and "D" in c["factors"] and c["factors"]["D"] == 0.9)
    col = next(i for i, g in enumerate(M.groups) if g["label"] == "C1-1")
    Mtop = abs(gf[ci][col]["Mj"]) / 12
    assert Mtop == pytest.approx(10 / 2 * 15, rel=0.01)
    assert abs(gf[ci][col]["Mi"]) < 1e-6
    assert r["dam"]["B2_ratio"] == pytest.approx(1.0, abs=0.01)


def test_braced_portal_diagonal_force():
    from steeldesign import frames
    r = frames.analyze(_portal("braced", 10.0))
    br = next(x for x in r["members"] if x["type"] == "brace")
    T = next(c for c in br["checks"] if "tension" in c["name"])["demand"]
    C = next(c for c in br["checks"] if "compression" in c["name"])["demand"]
    expect = 10 * math.hypot(20, 15) / 20
    assert T == pytest.approx(expect, rel=0.01)
    assert C == pytest.approx(expect, rel=0.01)


def test_seismic_drift_uses_cd_over_ie():
    from steeldesign import frames
    mdl = _portal("braced", 0.0)
    mdl["stories"][0]["E"] = 20.0
    mdl["settings"].update({"Cd": 4.0, "Ie": 1.25})
    r = frames.analyze(mdl)
    s = r["drift"]["seismic"]["stories"][0]
    assert s["drift"] == pytest.approx(4.0 * s["delta_xe"] / 1.25, rel=1e-9)
    assert s["allow"] == pytest.approx(0.020 * 15 * 12, rel=1e-9)


def test_frame_sizing_passes():
    from steeldesign import frames
    mf = {"kind": "moment", "bays": [25, 25], "stories": [
        {"height": 14, "column": "W14x68", "beam": "W21x44", "W": 12, "w": {"D": 1.2, "L": 1.0}},
        {"height": 13, "column": "W14x68", "beam": "W18x35", "W": 8, "w": {"D": 1.0, "S": 0.6}}]}
    d = frames.design(mf)
    assert d["ok"] and d["max_dcr"] <= 1.0


# ----------------------------------------------------------------------------- audit 3 regressions
def test_wood_off_grid_point_load_and_cantilever():
    from steeldesign import wood
    m = {"length": 20, "supports": [{"x": 0, "type": "pin"}, {"x": 8, "type": "pin"}],
         "dist_loads": [{"x1": 0, "x2": 20, "w1": 0.05, "w2": 0.05, "type": "D"}],
         "point_loads": [{"x": 7.31, "P": 0.5, "type": "L"}]}
    an = wood.Analysis(m)                         # used to fail on mismatched meshes
    assert an.lu["bottom"] == pytest.approx(12.0)  # the 12 ft overhang is unbraced
    fixed = {"length": 6, "supports": [{"x": 0, "type": "fixed"}],
             "dist_loads": [{"x1": 0, "x2": 6, "w1": 0.1, "w2": 0.1, "type": "D"}]}
    assert wood.Analysis(fixed).lu["bottom"] == pytest.approx(6.0)
    wood.alternatives(fixed)


def test_wood_timber_wet_factors_and_creep_without_self_weight():
    from steeldesign import wood
    m = _wood_model(16, 0.2, 0.3)
    dry = wood.check_member(m, {"name": "6x14 DF-L No.1 B&S"})
    wet = wood.check_member(m, {"name": "6x14 DF-L No.1 B&S"}, wet=True)
    assert wet["bending"]["Fbp"] == pytest.approx(dry["bending"]["Fbp"], rel=1e-9)   # Table 4D: CM = 1.0
    off = wood.check_member({**m, "self_weight": False}, {"name": "6x14 DF-L No.1 B&S"})
    I = 5.5 * 13.5 ** 3 / 12
    d = 5 * (0.2 / 12) * 192 ** 4 / (384 * 1600 * I)
    assert off["creep_extra"] == pytest.approx(d * 0.5, rel=2e-3)


def test_frame2d_dam_reduction_applied_once():
    from steeldesign.frame2d import Frame
    f = Frame()
    a, b = f.node(0, 0), f.node(0, 144)
    f.support(a, True, True, True)
    f.member(a, b, 29000, 10, 100, nseg=4)
    d = f.solve({b: (1, 0, 0)}, {}, second_order=False, stiff=0.8)["U"][b][0]
    assert d == pytest.approx(144 ** 3 / (3 * 0.8 * 29000 * 100), rel=1e-9)


def test_seismic_drift_amplified_and_rho_for_moment_frames():
    from steeldesign import frames
    mdl = _portal("moment", 0.0)
    mdl["stories"][0].update({"E": 4.0, "lean": {"D": 600.0}})
    mdl["settings"].update({"Cd": 3.0, "rho": 1.3})
    r = frames.analyze(mdl)
    s = r["drift"]["seismic"]["stories"][0]
    if s["theta"] > 0.10:
        assert s["amp"] == pytest.approx(1 / (1 - s["theta"]))
        assert s["drift"] == pytest.approx(3.0 * s["delta_xe"] * s["amp"], rel=1e-9)
    assert s["allow"] == pytest.approx(0.020 * 180 / 1.3, rel=1e-9)


# ----------------------------------------------------------------------------- ASCE 7-22 loads
def test_seismic_elf_hand_values():
    from steeldesign import seismic
    r = seismic.analyze({"SDS": 1.0, "SD1": 0.6, "S1": 0.6, "risk": "II", "system": "wood_wsp_bearing",
                         "levels": [{"h": 10, "w": 100}, {"h": 20, "w": 80}]})
    assert r["Ta"] == pytest.approx(0.02 * 20 ** 0.75, rel=1e-9)
    assert r["Cs"] == pytest.approx(1.0 / 6.5, rel=1e-9)             # T < Ts, Eq. 12.8-3 governs
    assert r["V"] == pytest.approx(180 / 6.5, rel=1e-9)
    roof, lvl1 = r["levels"]
    assert roof["Fx"] == pytest.approx(r["V"] * 1600 / 2600, rel=1e-9)   # k = 1: w h / Σ w h
    assert lvl1["Vx"] == pytest.approx(r["V"], rel=1e-9)
    assert lvl1["Fpx"] == pytest.approx(0.2 * 1.0 * 1.0 * 100)        # minimum 0.2 SDS Ie wpx governs
    assert r["M_base"] == pytest.approx(roof["Fx"] * 20 + lvl1["Fx"] * 10, rel=1e-9)
    assert r["sdc"] == "D"


def test_seismic_limits_and_sdc():
    from steeldesign import seismic
    # long period: upper limit SD1/(T R/Ie); S1 >= 0.6 minimum 0.5 S1/(R/Ie)
    r = seismic.analyze({"SDS": 1.2, "SD1": 0.7, "S1": 0.8, "risk": "III", "system": "steel_smf", "period_type": "steel_mrf",
                         "levels": [{"h": 150, "w": 5000}]})
    T = 0.028 * 150 ** 0.8
    assert r["Cs"] == pytest.approx(max(0.7 / (T * 8 / 1.25), 0.044 * 1.2 * 1.25, 0.5 * 0.8 / (8 / 1.25)), rel=1e-9)
    assert r["sdc"] == "E"
    assert seismic.sdc(0.3, 0.1, 0.1, "II") == "B" and seismic.sdc(0.3, 0.1, 0.1, "IV") == "C"
    assert seismic._cu(0.25) == pytest.approx(1.45)


def test_wind_velocity_pressure_and_walls():
    from steeldesign import wind
    assert wind.kz(33, "C") == pytest.approx(1.0, abs=0.005)
    assert wind.kz(10, "B") == pytest.approx(wind.kz(15, "B"))
    r = wind.analyze({"V": 100, "exposure": "C", "B": 50, "L": 100, "eave_height": 30, "roof": "flat",
                      "levels": [{"z": 15}, {"z": 30}]})
    Kh = 2.41 * (30 / 2460) ** (2 / 9.8)
    assert r["qh"] == pytest.approx(0.00256 * Kh * 100 ** 2, rel=1e-9)
    lee = next(s for s in r["surfaces"] if s["surface"] == "Leeward wall")
    assert lee["Cp"] == pytest.approx(-0.3)                            # L/B = 2
    assert lee["p_ext"] == pytest.approx(r["qh"] * 0.85 * 0.85 * -0.3, rel=1e-9)
    # roof level: tributary 22.5-30 ft, windward 0.8 with qz + leeward 0.3 with qh
    top = r["levels"][0]
    lo = (0.00256 * wind.kz(22.5, "C") * 1e4 * 0.8 + r["qh"] * 0.3) * 0.7225 * 7.5 * 50 / 1000
    hi = (r["qh"] * 0.8 + r["qh"] * 0.3) * 0.7225 * 7.5 * 50 / 1000
    assert lo < top["F"] < hi
    assert wind.ke(5000) == pytest.approx(math.exp(-0.181), rel=1e-6)
