"""Wood column engine (NDS 2018/2024, ASD) against hand calculations.

Run: python -m pytest tests/test_woodcolumn.py -q
"""
import math

import pytest

from steeldesign import woodcolumn as wc
from steeldesign.common import DesignError


def close(a, b, rel=0.005):
    return abs(a - b) <= rel * abs(b)


def chk(r, start):
    return next(c for c in r["checks"] if c["name"].startswith(start))


# ------------------------------------------------------------------ column stability factor
def test_cp_4x4_no2_8ft_hand():
    # 4x4 DF-L No.2 (3.5 x 3.5), 8 ft pinned, CD = 1.0
    # Fc* = 1350 x 1.15 (CF, 4 in wide) = 1552.5 psi
    # le/d = 96 / 3.5 = 27.43;  FcE = 0.822 x 580000 / 27.43^2 = 633.7 psi
    # a = FcE/Fc* = 0.4082;  (1 + a)/2c = 1.4082/1.6 = 0.8801
    # CP = 0.8801 - sqrt(0.8801^2 - 0.4082/0.8) = 0.8801 - sqrt(0.7746 - 0.5102) = 0.8801 - 0.5142 = 0.3659
    # F'c = 1552.5 x 0.3659 = 568.1 psi;  P = 568.1 x 12.25 = 6960 lb
    mem = wc.member_from_spec({"member": "4x4 DF-L No.2"})
    c = wc.axial_capacity(mem, 96, 96, cd=1.0)
    assert close(c["Fc_star"], 1552.5, 1e-6)
    assert close(c["FcEx"], 633.7, 0.001)
    assert close(c["CP"], 0.3659, 0.002)
    assert close(c["P_allow"], 6960, 0.003)


def test_cp_6x6_no1_post_10ft_hand():
    # 6x6 DF-L No.1 Posts & Timbers (5.5 x 5.5), 10 ft, CD = 1.0: Fc = 1000 psi, Emin = 580000 psi, CF = 1.0
    # le/d = 120/5.5 = 21.82;  FcE = 0.822 x 580000 / 476.0 = 1001.6 psi;  a = 1.0016
    # (1 + a)/1.6 = 1.2510;  CP = 1.2510 - sqrt(1.5650 - 1.2520) = 1.2510 - 0.5595 = 0.6915
    # P = 1000 x 0.6915 x 30.25 = 20,918 lb
    mem = wc.member_from_spec({"member": "6x6 DF-L No.1 P&T"})
    c = wc.axial_capacity(mem, 120, 120, cd=1.0)
    assert close(c["CP"], 0.6915, 0.002)
    assert close(c["P_allow"], 20918, 0.003)


def test_cp_glulam_c_090_hand():
    # Fc* = 1950, Emin' = 850000, le/d = 20, c = 0.9
    # FcE = 0.822 x 850000 / 400 = 1746.75;  a = 0.89577;  k = 1.89577/1.8 = 1.05321
    # CP = 1.05321 - sqrt(1.10924 - 0.99530) = 1.05321 - 0.33755 = 0.7157
    CP, FcE = wc.column_stability(1950, 850000, 20, 0.9)
    assert close(FcE, 1746.75, 1e-6) and close(CP, 0.7157, 0.001)
    assert wc.column_stability(1950, 850000, 0, 0.9) == (1.0, math.inf)       # braced


def test_load_duration_and_combination_govern():
    # 4x4 No.2, 8 ft, D = 2000, L = 3000: D + L at CD = 1.0 -> fc = 5000/12.25 = 408.2 psi vs 568.1 -> 0.718
    # D alone at CD = 0.9: Fc* = 1397.25, a = 0.4535, k = 0.90846, CP = 0.90846 - sqrt(0.82529 - 0.56691) = 0.4002
    #   F'c = 559.1; fc = 163.3 -> 0.292 (does not govern)
    r = wc.analyze({"member": "4x4 DF-L No.2", "height": 8, "P": {"D": 2000, "L": 3000}, "self_weight": False})
    c = chk(r, "Compression")
    assert "D + L" in c["name"] and close(c["dcr"], 0.7184, 0.003) and r["ok"]
    assert close(r["P_allow_CD1"], 6960, 0.003)
    d_only = next(x for x in r["combos"] if x["combo"] == "D")
    assert d_only["CD"] == 0.9 and close(d_only["axial"], 0.292, 0.01)


# ------------------------------------------------------------------ built-up, slenderness
def test_builtup_kf_nailed_and_bolted():
    # (3) 2x6 DF-L No.2 = 4.5 x 5.5, 10 ft unbraced both ways, CD = 1.0: Fc* = 1350 x 1.1 = 1485
    # about y (across the plies): le/b = 120/4.5 = 26.67, FcE = 0.822 x 580000/711.1 = 670.4, a = 0.4515
    #   k = 0.90717, CP = 0.90717 - sqrt(0.82295 - 0.56434) = 0.3986;  x Kf 0.6 = 0.2392 (nailed), x 0.75 = 0.2990
    # about x: le/d = 21.82, FcE = 1001.5, a = 0.6744, k = 1.0465, CP = 1.0465 - sqrt(1.0952 - 0.8430) = 0.5444
    # P = 1485 x 0.2392 x 24.75 = 8791 lb
    mem = wc.member_from_spec({"member": "(3) 2x6 DF-L No.2"})
    c = wc.axial_capacity(mem, 120, 120, cd=1.0)
    assert close(c["CPx"], 0.5444, 0.002) and close(c["CPy"], 0.2392, 0.002) and close(c["P_allow"], 8791, 0.003)
    assert close(wc.axial_capacity(mem, 120, 120, cd=1.0, builtup="bolted")["CPy"], 0.2990, 0.002)
    # braced about y by sheathing: Kf does not apply, buckling about x governs
    assert close(wc.axial_capacity(mem, 120, 0, cd=1.0)["CP"], 0.5444, 0.002)


def test_builtup_not_less_than_single_lamination():
    # (2) 2x4 braced at 24 in about y: lamination le/t = 24/1.5 = 16 is used when it beats Kf x CP of the pair
    mem = wc.member_from_spec({"member": "(2) 2x4 DF-L No.2"})
    c = wc.axial_capacity(mem, 96, 24, cd=1.0)
    lam = wc.column_stability(c["Fc_star"], 580000, 16, 0.8)[0]
    assert c["CP_lam"] == pytest.approx(lam) and c["CPy"] == pytest.approx(max(0.6 * c["CPy_solid"], lam))


def test_slenderness_limit_50():
    # 2x4 stud unbraced about its weak axis over 8 ft: le/b = 96/1.5 = 64 > 50
    r = wc.analyze({"member": "2x4 DF-L No.2", "height": 8, "P": {"D": 300}})
    s = chk(r, "Slenderness le/b")
    assert close(s["demand"], 64, 1e-6) and not s["ok"] and not r["ok"]
    # braced by sheathing (ly = 0): only le/d = 96/3.5 = 27.4 is checked
    r = wc.analyze({"member": "2x4 DF-L No.2", "height": 8, "ly": 0, "P": {"D": 300}})
    assert all(not c["name"].startswith("Slenderness le/b") for c in r["checks"]) and r["ok"]


# ------------------------------------------------------------------ size, wet and temperature factors
def test_table_4a_factors():
    f = wc.size_factors(wc.member_from_spec({"member": "2x6 DF-L No.2"}))
    assert (f["Fc"], f["Ft"], f["x"]["CF"], f["y"]["Cfu"]) == (1.1, 1.3, 1.3, 1.15)
    f = wc.size_factors(wc.member_from_spec({"member": "4x8 DF-L No.1"}))
    assert (f["Fc"], f["Ft"], f["x"]["CF"], f["y"]["Cfu"]) == (1.05, 1.2, 1.3, 1.05)
    f = wc.size_factors(wc.member_from_spec({"member": "2x4 DF-L Stud"}))
    assert (f["Fc"], f["Ft"], f["x"]["CF"]) == (1.05, 1.1, 1.1)
    f = wc.size_factors(wc.member_from_spec({"member": "2x12 DF-L No.2"}))
    assert (f["Fc"], f["x"]["CF"], f["y"]["Cfu"]) == (1.0, 1.0, 1.2)


def test_wet_and_temperature_factors():
    mem = wc.member_from_spec({"member": "4x4 DF-L No.2"})
    dry = wc.axial_capacity(mem, 96, 96)
    wet = wc.axial_capacity(mem, 96, 96, wet=True)
    # wet: Fc x 0.8 (Fc.CF = 1552 > 750), Emin x 0.9
    assert close(wet["Fc_star"], 1552.5 * 0.8, 1e-6) and close(wet["FcEx"], dry["FcEx"] * 0.9, 1e-6)
    hot = wc.axial_capacity(mem, 96, 96, temp="100-125")
    assert close(hot["Fc_star"], 1552.5 * 0.8, 1e-6) and close(hot["FcEx"], dry["FcEx"] * 0.9, 1e-6)   # Ct 0.8 / 0.9
    assert wc.temperature_factors("125-150", wet=True) == {"E": 0.9, "F": 0.5}
    # Posts & Timbers wet: Fc x 0.91, E unchanged
    p = wc.member_from_spec({"member": "6x6 DF-L No.1 P&T"})
    assert close(wc.axial_capacity(p, 120, 120, wet=True)["Fc_star"], 910, 1e-6)
    with pytest.raises(DesignError):
        wc.analyze({"member": "3-1/2 × 3-1/2 2.0E LVL column", "wet": True, "P": {"D": 1000}})


# ------------------------------------------------------------------ combined loading
def test_stud_wind_plus_axial_interaction_hand():
    # 2x6 DF-L No.2 stud at 16 in o.c., 10 ft, braced about y by sheathing, repetitive.
    # D = 600 lb, wind 25 psf -> w = 25 x 16/12 = 33.33 plf, M(W) = 33.33 x 10^2/8 = 416.7 lb-ft
    # Combination D + 0.6W, CD = 1.6:  M = 250 lb-ft = 3000 lb-in, S = 1.5 x 5.5^2/6 = 7.5625 -> fb = 396.7 psi
    #   F'b = 900 x 1.6 x 1.3 (CF) x 1.15 (Cr) x CL 1.0 = 2152.8 psi
    #   Fc* = 1350 x 1.6 x 1.1 = 2376;  le/d = 120/5.5 = 21.82;  FcE = 0.822 x 580000/476.0 = 1001.5
    #   a = 0.42152; k = 0.88845; CP = 0.88845 - sqrt(0.78934 - 0.52690) = 0.3762;  F'c = 893.8 psi
    #   fc = 600/8.25 = 72.73 psi
    #   Eq. 3.9-3: (72.73/893.8)^2 + 396.7/(2152.8 x (1 - 72.73/1001.5)) = 0.0066 + 0.1987 = 0.2053
    r = wc.analyze({"member": "2x6 DF-L No.2", "height": 10, "ly": 0, "P": {"D": 600}, "wx_psf": 25, "trib_in": 16,
                    "repetitive": True, "self_weight": False})
    b = chk(r, "Bending about x")
    assert close(b["demand"], 396.7, 0.002) and close(b["capacity"], 2152.8, 1e-4)
    c = chk(r, "Combined bending + compression")
    assert "D + 0.6W" in c["name"] and c["ref"] == "NDS Eq. 3.9-3" and close(c["demand"], 0.2053, 0.005)
    # service deflection with 0.42W: 5 x (0.42 x 33.33/12) x 120^4 / (384 x 1.6e6 x 20.80) = 0.0947 in
    assert close(chk(r, "Lateral deflection")["demand"], 0.0947, 0.005)


def test_interaction_equation_15_4_1_hand():
    # fc = 300, F'c = 900, FcE1 = 1500, axis 2 braced, FbE infinite; fb1 = 400, F'b1 = 1800, e1 = 1 in on d = 5.5 in
    # 6e/d = 1.0909 -> fc.6e/d = 327.27;  term = (400 + 327.27 x (1 + 0.234 x 300/1500)) / (1800 x (1 - 0.2))
    #      = (400 + 342.59)/1440 = 0.5157;  (300/900)^2 = 0.1111  -> 0.6268
    a1 = {"fb": 400, "Fb_p": 1800, "FcE": 1500, "ke": 6 * 1 / 5.5}
    a2 = {"fb": 0, "Fb_p": 1500, "FcE": math.inf, "ke": 0}
    val, stab, terms = wc.interaction(300, 900, a1, a2, math.inf)
    assert close(val, 0.6268, 0.001) and stab == 0
    # without eccentricity it is Eq. 3.9-3: 0.1111 + 400/1440 = 0.3889
    assert close(wc.interaction(300, 900, dict(a1, ke=0), a2, math.inf)[0], 0.3889, 0.001)
    # biaxial with FbE = 2000 and FcE2 = 1200, fb2 = 200, F'b2 = 1500, no eccentricity:
    #   third term = 200 / (1500 x (1 - 300/1200 - (400/2000)^2)) = 200/(1500 x 0.71) = 0.1878 -> 0.5767
    #   Eq. 3.9-4: 0.25 + 0.04 = 0.29
    val, stab, _ = wc.interaction(300, 900, dict(a1, ke=0), {"fb": 200, "Fb_p": 1500, "FcE": 1200, "ke": 0}, 2000)
    assert close(val, 0.5767, 0.001) and close(stab, 0.29, 1e-6)
    # fc above the Euler stress fails outright
    assert wc.interaction(1600, 900, a1, a2, math.inf)[0] == math.inf


def test_eccentric_load_uses_15_4_and_costs_capacity():
    base = {"member": "6x6 DF-L No.1 P&T", "height": 10, "P": {"D": 4000, "L": 6000}, "self_weight": False}
    r0 = wc.analyze(base)
    r1 = wc.analyze(dict(base, ex=5.5 / 6))          # e = d/6
    c = chk(r1, "Combined bending + compression")
    assert c["ref"] == "NDS Eq. 15.4-1" and c["dcr"] > chk(r0, "Compression")["dcr"]
    # hand, D + L, CD = 1.0: fc = 10000/30.25 = 330.6, F'c = 691.5, FcE = 1001.6, F'b = 1200
    #   (330.6/691.5)^2 + 330.6 x 1.0 x (1 + 0.234 x 0.3301)/(1200 x (1 - 0.3301)) = 0.2286 + 356.1/803.9 = 0.6716
    assert close(c["demand"], 0.6716, 0.005)


def test_beam_stability_cl_hand():
    # 2x10 edgewise (1.5 x 9.25), lu = 60 in: lu/d = 6.49 < 7 -> le = 2.06 x 60 = 123.6 in
    # RB = sqrt(123.6 x 9.25 / 1.5^2) = 22.54;  FbE = 1.2 x 580000 / 508.1 = 1369.7 psi
    # Fb* = 990: a = 1.3835, k = 2.3835/1.9 = 1.2545, CL = 1.2545 - sqrt(1.5737 - 1.4563) = 0.9119
    CL, RB, FbE = wc.beam_stability(990, 580000, 60, 9.25, 1.5)
    assert close(RB, 22.54, 0.001) and close(FbE, 1369.7, 0.002) and close(CL, 0.9119, 0.003)
    assert wc.beam_stability(990, 580000, 60, 3.5, 3.5)[0] == 1.0          # d = b: no lateral buckling
    assert wc.beam_stability(990, 580000, 0, 9.25, 1.5)[0] == 1.0          # continuously braced


# ------------------------------------------------------------------ tension and uplift
def test_net_uplift_tension_and_combined():
    # 6x6 No.1 P&T, D = 1000 lb, W = -6000 lb (uplift), lateral wind 50 plf over 10 ft
    # 0.6D + 0.6W: P = 600 - 3600 = -3000 lb -> ft = 3000/30.25 = 99.17 psi; F't = 825 x 1.6 = 1320 psi
    #   M = 0.6 x 50 x 100/8 = 375 lb-ft = 4500 lb-in, S = 27.73 -> fb = 162.3 psi; Fb* = 1200 x 1.6 = 1920
    #   Eq. 3.9-1: 99.17/1320 + 162.3/1920 = 0.0751 + 0.0845 = 0.1597
    r = wc.analyze({"member": "6x6 DF-L No.1 P&T", "height": 10, "P": {"D": 1000, "W": -6000}, "wx_plf": 50,
                    "self_weight": False})
    t = chk(r, "Tension")
    assert "0.6D + 0.6W" in t["name"] and close(t["demand"], 99.17, 0.001) and close(t["capacity"], 1320, 1e-6)
    assert close(chk(r, "Combined bending + tension")["demand"], 0.1597, 0.003)
    assert chk(r, "Net compression edge")["ref"] == "NDS Eq. 3.9-2"
    assert r["P_min"] < 0


# ------------------------------------------------------------------ bearing
def test_bearing_factor_and_plate_bearing_hand():
    # Cb = (lb + 0.375)/lb: 1.5 in -> 1.25, 3.5 in -> 1.107, 6 in or at a plate end -> 1.0
    assert wc.bearing_factor(1.5) == pytest.approx(1.25)
    assert wc.bearing_factor(3.5) == pytest.approx(1.1071, abs=1e-4)
    assert wc.bearing_factor(6.0) == 1.0 and wc.bearing_factor(1.5, near_end=True) == 1.0
    # 2x6 stud on a DF-L plate: F'c-perp = 625 x 1.25 = 781.25 psi on 8.25 in^2 -> 6445 lb
    b = wc.plate_bearing(1.5, 5.5, "DF-L")
    assert close(b["Fcp"], 781.25, 1e-6) and close(b["P"], 6445, 0.001)
    # Hem-Fir plate, wet: 405 x 0.67 x 1.25 = 339.2 psi
    assert close(wc.plate_bearing(1.5, 5.5, "Hem-Fir", wet=True)["Fcp"], 339.2, 0.001)


def test_plate_bearing_governs_short_stud_and_no_cd():
    # short braced stud: crushing of the plate governs over the stud itself, and takes no CD increase
    r = wc.analyze({"member": "2x4 DF-L No.2", "height": 4, "ly": 0, "P": {"D": 1500, "S": 4000}, "plate": "DF-L",
                    "self_weight": False})
    brg = chk(r, "Bearing on DF-L plate")
    # D + 0.7S = 4300 lb on 5.25 in^2 = 819 psi vs 625 x 1.25 = 781.25 psi -> 1.048
    assert close(brg["demand"], 819.0, 0.001) and close(brg["capacity"], 781.25, 1e-6) and not brg["ok"]
    assert r["governing"].startswith("Bearing")
    eg = chk(r, "End-grain bearing")
    assert eg["ref"] == "NDS 3.10.1" and eg["ok"]


# ------------------------------------------------------------------ glulam, catalog, design
def test_glulam_column_values_and_volume_factor():
    # 5-1/8 x 7-1/2 Comb. 2 DF, 12 ft, both axes unbraced, CD = 1.0: governs about y, le/b = 144/5.125 = 28.10
    # FcE = 0.822 x 850000/789.5 = 885.0; a = 0.4538; k = 1.4538/1.8 = 0.80769
    # CP = 0.80769 - sqrt(0.65236 - 0.50427) = 0.4229 -> P = 1950 x 0.4229 x 38.44 = 31,700 lb
    mem = wc.member_from_spec({"member": "5-1/8 × 7-1/2 Comb. 2 DF (L2) GLB"})
    c = wc.axial_capacity(mem, 144, 144)
    assert c["axis"] == "y" and close(c["CP"], 0.4229, 0.003) and close(c["P_allow"], 31700, 0.004)
    sec = wc.Section(mem, 144, 144, span=144)
    # CV = (21/12 x 12/7.5 x 5.125/5.125)^0.1 = 2.8^0.1 > 1 -> 1.0;  Cfu(y) = (12/5.125)^(1/9) = 1.099
    assert sec.CV == 1.0 and close(sec.y["Cfu"], 1.099, 0.001)
    assert sec.bending(1.0, "y")["Fb_p"] == pytest.approx(1800 * sec.y["Cfu"])


def test_catalog_and_custom_member():
    cat = wc.catalog()
    names = {c["name"] for c in cat}
    assert {"2x4 DF-L Stud", "(3) 2x6 DF-L No.2", "4x12 DF-L No.1", "8x8 DF-L Select Structural P&T"} <= names
    assert "2x8 DF-L Stud" not in names
    assert all(c["ref"]["Fc"] > 0 and c["ref"]["Emin"] > 0 and c["plf"] > 0 for c in cat)
    m = wc.member_from_spec({"custom": True, "kind": "sawn", "grade": "DF-L No.1", "b": 1.5, "d": 7.25, "plies": 2})
    assert (m["b"], m["d"], m["plies"]) == (3.0, 7.25, 2)
    for bad in ({"custom": True, "kind": "timber", "grade": "DF-L No.1 P&T", "b": 5.5, "d": 11.5},
                {"custom": True, "kind": "glulam", "grade": "Comb. 2 DF (L2)", "b": 5.125, "d": 18},
                {"custom": True, "kind": "sawn", "grade": "24F", "b": 1.5, "d": 5.5},
                {"member": "W10x33"}):
        with pytest.raises(DesignError):
            wc.member_from_spec(bad)
    with pytest.raises(DesignError):
        wc.analyze({"member": "4x4 DF-L No.2", "P": {}, "self_weight": False})


def test_design_returns_lightest_passing_per_family():
    model = {"height": 10, "P": {"D": 8000, "L": 12000}}
    opts = wc.design(model)
    kinds = [o["kind"] for o in opts]
    assert set(kinds) == {"sawn", "timber", "glulam", "lvl", "psl"}
    for o in opts:
        r = wc.analyze(dict(model, member=o["member"]))
        assert r["ok"] and r["max_dcr"] <= 1.0
    first = {}
    for o in opts:
        first.setdefault(o["kind"], o)
    # nothing lighter in the family passes
    for k, o in first.items():
        for c in wc.catalog([k]):
            if c["plf"] < o["plf"] - 0.01:      # design() rounds plf to 0.01
                assert not wc.analyze(dict(model, member=c["name"]))["ok"]
    assert wc.design(model, kinds=["timber"], max_d=5.5)[0]["d"] == 5.5


def test_result_is_json_safe():
    import json
    r = wc.analyze({"member": "(2) 2x6 DF-L No.2", "height": 9, "ly": 0, "P": {"D": 900, "L": 1200, "E": 500},
                    "wx_psf": 20, "plate": "SPF", "ex": 0.5})
    json.dumps(r, allow_nan=False)
    assert {"ok", "max_dcr", "governing", "checks", "steps", "notes"} <= set(r)
    assert all(c["ref"] for c in r["checks"])


def test_small_custom_lumber_and_reversed_wind():
    r = wc.analyze({"custom": True, "kind": "sawn", "grade": "DF-L No.2", "b": 1.5, "d": 2.5, "height": 8, "lx": 8,
                    "ly": 0, "P": {"D": 500}})
    assert r["ok"]
    r = wc.analyze({"member": "6x6 DF-L No.1 P&T", "height": 10, "P": {"D": 3000, "W": 4000}})
    assert any(c["name"].startswith("Tension") and "reversed" in c["name"] for c in r["checks"])
