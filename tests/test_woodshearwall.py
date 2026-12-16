"""Wood-frame segmented shear wall engine (SDPWS-2021, NDS) against hand calculations.

Run: python -m pytest tests/test_woodshearwall.py -q
"""
import math

import pytest

from steeldesign import woodshearwall as sw
from steeldesign.common import DesignError


def close(a, b, rel=0.005):
    return abs(a - b) <= rel * abs(b)


def chk(r, start):
    return next(c for c in r["checks"] if c["name"].startswith(start))


BASE = {"length": 10, "height": 10, "segments": [{"b": 10}], "V_wind": 0, "V_seismic": 7000,
        "grade": "Structural I", "thickness": "15/32", "nail": "10d", "spacing": 4, "panel": "OSB",
        "w_dead": 0, "wall_psf": 0, "chord": "(2) 2x6 DF-L No.2", "holdown_cap": 5000, "holdown_defl": 0.1,
        "bolt": "5/8", "bolt_spacing": 32, "sill": "2x", "framing_3x": True}


# ------------------------------------------------------------------ nominal capacities
def test_table_4_3a_values_and_2021_factors():
    # 15/32 Structural I, 10d at 4 in: vn = 1430 plf, Ga = 29 (OSB) / 20 (plywood)
    # ASD: 1430/2.8 = 510.7 plf seismic, 1430/2.0 = 715 plf wind;  LRFD: 0.5 x 1430 = 715, 0.8 x 1430 = 1144
    s = sw.sheathing({"grade": "Structural I", "thickness": "15/32", "nail": "10d", "spacing": 4})
    assert s["vn_wind"] == s["vn_seismic"] == 1430 and s["Ga"] == 29
    assert sw.sheathing({"grade": "Structural I", "thickness": "15/32", "nail": "10d", "spacing": 4, "panel": "Plywood"})["Ga"] == 20
    assert sw.OMEGA == {"wind": 2.0, "seismic": 2.8} and sw.PHI == {"wind": 0.8, "seismic": 0.5}
    # the 2021 single nominal value is 1.4 x the pre-2021 seismic value (2 x the IBC ASD value), rounded to 5 plf:
    # 15/32 Sheathing 8d: IBC ASD 260/380/490/640 -> x 2.8 = 728/1064/1372/1792 -> 730/1065/1370/1790
    assert sw.WSP[("Sheathing", "15/32", "8d")]["vn"] == (730, 1065, 1370, 1790)
    for row in sw.WSP.values():                       # tighter nailing is always stronger and stiffer
        assert list(row["vn"]) == sorted(row["vn"]) and list(row["osb"]) == sorted(row["osb"])
        assert all(o >= p for o, p in zip(row["osb"], row["ply"]))
    with pytest.raises(DesignError):
        sw.sheathing({"grade": "Structural I", "thickness": "19/32", "nail": "10d", "spacing": 4})


def test_specific_gravity_and_stud_spacing_adjustments():
    # Hem-Fir G = 0.43: 1 - (0.5 - 0.43) = 0.93;  SPF 0.92;  Southern Pine capped at 1.0
    assert sw.sg_factor("Hem-Fir") == pytest.approx(0.93) and sw.sg_factor("SPF") == pytest.approx(0.92)
    assert sw.sg_factor("Southern Pine") == 1.0
    m = {"grade": "Sheathing", "thickness": "7/16", "nail": "8d", "spacing": 6, "stud_spacing": 24}
    assert sw.sheathing(m)["vn_seismic"] == 670
    assert sw.sheathing(dict(m, species="Hem-Fir"))["vn_seismic"] == pytest.approx(670 * 0.93)
    # studs at 16 in: 7/16 panel may use the 15/32 value (730), Ga unchanged
    s = sw.sheathing(dict(m, stud_spacing=16))
    assert s["vn_seismic"] == 730 and s["Ga"] == 15


def test_two_sided_unblocked_and_gypsum():
    m = {"grade": "Sheathing", "thickness": "15/32", "nail": "8d", "spacing": 6, "stud_spacing": 24}
    one = sw.sheathing(m)
    two = sw.sheathing(dict(m, sides="two"))
    assert two["vn_seismic"] == 2 * one["vn_seismic"] and two["Ga"] == 2 * one["Ga"]
    # unblocked, studs 24 in, 6/12 nailing: Cub = 0.4 -> 0.4 x 730 = 292 plf, Ga = 0.4 x 13; aspect ratio limit 2:1
    u = sw.sheathing(dict(m, blocked=False, field_spacing=12))
    assert u["vn_seismic"] == pytest.approx(292) and u["Ga"] == pytest.approx(5.2) and u["max_ar"] == 2.0
    assert sw.sheathing(dict(m, blocked=False, field_spacing=6, stud_spacing=16))["cub"] == 0.8
    with pytest.raises(DesignError):
        sw.sheathing(dict(m, blocked=False, spacing=4))
    # gypsum on the back face adds for wind only (1/2 in, 7 in fasteners, studs 16 in: unblocked 200, blocked 250 plf)
    g = sw.sheathing(dict(m, sides="gyp", stud_spacing=16))
    assert g["vn_wind"] == 730 + 200 and g["vn_seismic"] == 730 and g["gyp_max_ar"] == 1.5
    assert sw.sheathing(dict(m, sides="gyp", stud_spacing=16, gyp_blocked=True))["vn_wind"] == 730 + 250
    assert sw.sheathing(dict(m, sides="gyp"))["vn_wind"] == 730 + 150          # studs at 24 in
    # gypsum alone: 1/2 in unblocked at 7 in, studs 16 in = 200 plf (2 x the IBC ASD 100 plf); 24 in studs 150 plf
    gy = sw.sheathing({"material": "gypsum", "spacing": 7, "blocked": False, "stud_spacing": 16})
    assert gy["vn_seismic"] == 200 and gy["Ga"] is None and gy["max_ar"] == 1.5
    assert sw.sheathing({"material": "gypsum", "spacing": 7, "blocked": False, "stud_spacing": 24})["vn_wind"] == 150
    assert sw.sheathing({"material": "gypsum", "spacing": 4, "blocked": True, "stud_spacing": 16, "sides": "two"})["vn_wind"] == 600


# ------------------------------------------------------------------ aspect ratio
def test_aspect_ratio_factors():
    # h = 9 ft, bs = 3 ft: h/bs = 3.0 -> 2bs/h = 0.667 (capacity distribution) or 1.25 - 0.125 x 3 = 0.875
    assert sw.aspect_factor(9, 3, "capacity") == pytest.approx(2 / 3)
    assert sw.aspect_factor(9, 3, "deflection") == pytest.approx(0.875)
    assert sw.aspect_factor(9, 4.5, "capacity") == 1.0 and sw.aspect_factor(9, 4.5, "deflection") == 1.0
    # 3.5:1 -> 0.571 and 0.8125
    assert sw.aspect_factor(7, 2, "capacity") == pytest.approx(4 / 7)
    assert sw.aspect_factor(7, 2, "deflection") == pytest.approx(0.8125)


def test_slender_segment_is_ignored_and_limits():
    r = sw.analyze(dict(BASE, length=20, height=9, segments=[{"b": 2}, {"b": 8}]))       # 9/2 = 4.5 > 3.5
    assert [s["active"] for s in r["segments"]] == [False, True] and r["sum_b"] == 8
    assert any("ignored" in n for n in r["notes"])
    with pytest.raises(DesignError):
        sw.analyze(dict(BASE, height=9, segments=[{"b": 2}]))
    with pytest.raises(DesignError):
        sw.analyze(dict(BASE, segments=[{"b": 6}, {"b": 6}]))                              # longer than the wall
    with pytest.raises(DesignError):
        sw.analyze(dict(BASE, V_seismic=0))


# ------------------------------------------------------------------ unit shear, chords, deflection
def test_single_segment_unit_shear_chords_deflection_hand():
    # 10 ft x 10 ft wall, VE = 7000 lb (strength): ASD V = 0.7 x 7000 = 4900 lb -> v = 490 plf
    # 15/32 Str I, 10d at 4 in: allowable = 1430/2.8 = 510.7 plf -> DCR 0.959;  LRFD 700 / (0.5 x 1430) = 0.979
    # chords: T = C = v h = 490 x 10 = 4900 lb (no dead load) -> holdown 4900/5000 = 0.98
    r = sw.analyze(BASE)
    u = chk(r, "Unit shear, seismic")
    assert close(u["demand"], 490, 1e-6) and close(u["capacity"], 510.71, 1e-4) and close(u["dcr"], 0.9594, 0.001)
    assert close(r["lrfd"][0]["vu"], 700, 1e-6) and close(r["lrfd"][0]["phi_vn"], 715, 1e-6)
    assert close(r["T_max"], 4900, 1e-6) and close(r["C_max"], 4900, 1e-6)
    assert close(chk(r, "Holdown")["dcr"], 0.98, 1e-3)
    # deflection at strength level, v = 700 plf, (2) 2x6 No.2 chord: E A = 1.6e6 x 16.5 = 26.4e6 lb, Ga = 29 k/in
    #   bending  8 v h^3/(E A b) = 8 x 700 x 1000/(26.4e6 x 10) = 0.0212 in
    #   shear    v h/(1000 Ga)   = 700 x 10/29000             = 0.2414 in
    #   holdown  h Da/b, Da = 0.1 x 7000/5000 = 0.14 in       = 0.1400 in       total 0.4026 in
    d = r["cases"]["seismic"]["deflection"][0]
    assert close(d["bending"], 0.02121, 0.002) and close(d["shear"], 0.24138, 0.001) and close(d["holdown"], 0.14, 1e-6)
    assert close(d["total"], 0.4026, 0.001)
    # drift = Cd d/Ie = 4 x 0.4026 = 1.610 in vs 0.025 x 120 = 3.0 in
    dr = chk(r, "Seismic story drift")
    assert close(dr["demand"], 1.6104, 0.001) and close(dr["capacity"], 3.0, 1e-6)
    assert r["ok"]


def test_dead_load_resists_uplift_wind_and_seismic():
    # 8 ft segment, h = 9 ft, wall line dead load 300 plf + wall 10 psf x 9 = 390 plf
    # wind VW = 6000 -> ASD 3600 lb, v = 450 plf, T = 4050 lb; resisting 0.6 x 390 x 8/2 = 936 lb -> net 3114 lb
    # seismic VE = 4000 -> ASD 2800, v = 350, T = 3150; resisting (0.6 - 0.14 x 1.0) x 390 x 4 = 717.6 -> net 2432.4
    m = dict(BASE, length=8, height=9, segments=[{"b": 8}], V_wind=6000, V_seismic=4000, w_dead=300, wall_psf=10,
             SDS=1.0, chord_trib=1.0, w_live=200, w_roof=100, roof_type="S")
    r = sw.analyze(m)
    w, e = r["cases"]["wind"]["segments"][0], r["cases"]["seismic"]["segments"][0]
    assert close(w["v"], 450, 1e-6) and close(w["T_gross"], 4050, 1e-6) and close(w["T_net"], 3114, 1e-6)
    assert close(e["v"], 350, 1e-6) and close(e["T_net"], 2432.4, 1e-6)
    # compression chord, wind: max(D + 0.6W, D + 0.75L + 0.525S + 0.45W) with 1 ft tributary
    #   = max(4050 + 390, 0.75 x 4050 + 390 + 150 + 52.5) = max(4440, 3630) = 4440 lb
    # seismic: max(3150 + 1.14 x 390, 0.75 x 3150 + 1.105 x 390 + 150 + 10) = max(3594.6, 2953.5)
    assert close(w["C"], 4440, 1e-6) and close(e["C"], 3594.6, 1e-6)
    assert close(r["T_max"], 3114, 1e-6) and "wind" in chk(r, "Holdown")["name"]
    # heavy dead load: no net uplift, no holdown check
    r2 = sw.analyze(dict(m, w_dead=3000))
    assert r2["T_max"] == 0 and not any(c["name"].startswith("Holdown") for c in r2["checks"])


def test_two_segments_capacity_distribution_hand():
    # h = 9 ft, segments 4 ft (h/bs = 2.25, factor 2 x 4/9 = 0.8889) and 8 ft (factor 1)
    # sum(bs x factor) = 3.556 + 8 = 11.556 ft;  ASD V = 0.7 x 5000 = 3500 lb
    # v1 = 3500 x 0.8889/11.556 = 269.2 plf,  v2 = 3500/11.556 = 302.9 plf;  F1 + F2 = 1076.9 + 2423.1 = 3500
    # 7/16 Sheathing 8d at 4 in, studs 24 in: vn = 980 -> 350 plf; segment 1: 350 x 0.8889 = 311.1
    m = dict(BASE, length=24, height=9, segments=[{"b": 4}, {"b": 8}], V_seismic=5000, grade="Sheathing",
             thickness="7/16", nail="8d", spacing=4, stud_spacing=24)
    r = sw.analyze(m)
    s1, s2 = r["cases"]["seismic"]["segments"]
    assert close(s1["v"], 269.23, 1e-4) and close(s2["v"], 302.88, 1e-4)
    assert close(s1["F"] + s2["F"], 3500, 1e-9)
    assert close(s1["v_allow"], 311.11, 1e-4) and close(s2["v_allow"], 350, 1e-6)
    assert close(s1["dcr"], s2["dcr"], 1e-9) and close(s1["dcr"], 3500 / (350 * 11.5556), 1e-4)
    assert close(r["cases"]["seismic"]["capacity_asd"], 350 * 11.5556, 1e-4)
    # all segments at 2:1 or less: plain distribution by length
    r = sw.analyze(dict(m, segments=[{"b": 6}, {"b": 10}]))
    a, b = r["cases"]["seismic"]["segments"]
    assert close(a["v"], 3500 / 16, 1e-9) and close(b["v"], 3500 / 16, 1e-9)


def test_deflection_compatible_distribution():
    m = dict(BASE, length=24, height=9, segments=[{"b": 4}, {"b": 8}], V_seismic=5000, spacing=6, method="deflection")
    r = sw.analyze(m)
    d1, d2 = r["cases"]["seismic"]["deflection"]
    assert close(d1["total"], d2["total"], 1e-6)                    # equal deflection (4.3.3.4.1)
    assert close(d1["v"] * 4 + d2["v"] * 8, 5000, 1e-6)              # strength-level shear is all distributed
    assert d1["v"] < d2["v"]                                         # the short segment is softer
    # each term of Eq. 4.3-1 for the short segment, from its own v:
    v = d1["v"]
    assert close(d1["bending"], 8 * v * 9 ** 3 / (1.6e6 * 16.5 * 4), 1e-9)
    assert close(d1["shear"], v * 9 / (1000 * 22), 1e-9)              # 15/32 Str I 10d at 6 in: Ga = 22
    assert close(d1["holdown"], 9 * (0.1 * v * 9 / 5000) / 4, 1e-9)
    # capacity of the 4 ft segment carries 1.25 - 0.125 x 2.25 = 0.96875
    s1 = r["cases"]["seismic"]["segments"][0]
    assert close(s1["factor"], 0.96875, 1e-9) and close(s1["v_allow"], 950 * 0.96875 / 2.8, 1e-9)
    assert close(sum(s["F"] for s in r["cases"]["seismic"]["segments"]), 3500, 1e-6)


def test_wind_only_wall_and_lrfd():
    # VW = 8000 lb on 10 ft: ASD 4800 lb -> 480 plf vs 1430/2 = 715;  LRFD 800 plf vs 0.8 x 1430 = 1144
    r = sw.analyze(dict(BASE, V_wind=8000, V_seismic=0))
    u = chk(r, "Unit shear, wind")
    assert close(u["demand"], 480, 1e-9) and close(u["capacity"], 715, 1e-9)
    assert r["lrfd"][0]["case"] == "wind" and close(r["lrfd"][0]["dcr"], 800 / 1144, 1e-9)
    assert r["drift"] is None and "seismic" not in r["cases"]
    # wind deflection is reported at 0.6W: shear term 480 x 10/29000 = 0.1655 in
    assert close(r["cases"]["wind"]["deflection"][0]["shear"], 0.16552, 1e-4)


# ------------------------------------------------------------------ chords and sill
def test_chord_compression_and_sill_bearing_use_column_engine():
    from steeldesign import woodcolumn as wc
    r = sw.analyze(BASE)
    # (2) 2x6 DF-L No.2, 10 ft about x, braced about y, CD = 1.6:
    #   Fc* = 1350 x 1.6 x 1.1 = 2376; le/d = 21.82; FcE = 1001.5; CP = 0.3762 (see the stud test) -> 893.8 psi
    #   P = 893.8 x 16.5 = 14,747 lb
    c = chk(r, "Chord compression")
    assert close(c["capacity"], 14747, 0.003) and close(c["demand"], 4900, 1e-6)
    assert c["capacity"] == pytest.approx(wc.axial_capacity(wc.member_from_spec({"member": "(2) 2x6 DF-L No.2"}), 120, 0, cd=1.6)["P_allow"], rel=1e-6)
    # bearing at the end of the sill plate: Cb = 1.0, 625 psi x 16.5 in^2 = 10,312 lb
    assert close(chk(r, "Chord bearing")["capacity"], 10312.5, 1e-6)
    # interior chord on a Hem-Fir sill: Cb = (3 + 0.375)/3 = 1.125 -> 405 x 1.125 x 16.5 = 7518 lb
    r = sw.analyze(dict(BASE, chord_at_end=False, sill_species="Hem-Fir"))
    assert close(chk(r, "Chord bearing")["capacity"], 7517.8, 1e-4)
    # chord tension on the gross area: 575 x 1.6 x 1.3 (CF) = 1196 psi x 16.5 = 19,734 lb
    assert close(chk(r, "Chord tension")["capacity"], 19734, 1e-4)


# ------------------------------------------------------------------ anchor bolts
def test_anchor_bolt_yield_modes_hand():
    # 1/2 in bolt, 2x DF-L sill (ts = 1.5 in, Fes = 11200 x 0.50 = 5600 psi), concrete Fem = 7500 psi, lm = 6 in
    # Re = 7500/5600 = 1.3393, Rt = 4, Fyb = 45000 psi
    # Im   = D lm Fem/4      = 0.5 x 6 x 7500/4             = 5625 lb
    # Is   = D ts Fes/4      = 0.5 x 1.5 x 5600/4           = 1050 lb
    # IIIs: k3 = -1 + sqrt(2(1 + Re)/Re + 2 Fyb (2 + Re) D^2/(3 Fem ts^2))
    #          = -1 + sqrt(3.4933 + 75134/50625) = -1 + sqrt(4.9774) = 1.2310
    #       Z  = k3 D ts Fem/((2 + Re) 3.2) = 1.2310 x 0.5 x 1.5 x 7500/(3.3393 x 3.2) = 648 lb   <- governs
    # IV   = D^2/3.2 x sqrt(2 Fem Fyb/(3 (1 + Re))) = 0.078125 x sqrt(6.75e8/7.0179) = 766 lb
    # NDS Table 12E lists 650 lb for this case.
    z = sw.bolt_Z(0.5, 1.5, 0.50)
    assert close(z["modes"]["Im"], 5625, 1e-9) and close(z["modes"]["Is"], 1050, 1e-9)
    assert close(z["modes"]["IIIs"], 648, 0.002) and close(z["modes"]["IV"], 766.2, 0.001)
    assert z["mode"] == "IIIs" and close(z["Z"], 650, 0.005)
    # 5/8 in bolt in a 2x DF-L sill: NDS Table 12E lists 930 lb
    assert close(sw.bolt_Z(0.625, 1.5, 0.50)["Z"], 930, 0.005)
    # mode II hand check, 1/2 in bolt: k1 = [sqrt(Re + 2Re^2(1 + Rt + Rt^2) + Rt^2 Re^3) - Re(1 + Rt)]/(1 + Re)
    #   = [sqrt(1.3393 + 75.335 + 38.436) - 6.6964]/2.3393 = (10.729 - 6.696)/2.3393 = 1.7239
    #   Z = k1 D ts Fes/3.6 = 1.7239 x 0.5 x 1.5 x 5600/3.6 = 2011 lb
    assert close(z["modes"]["II"], 2011, 0.003)
    # thicker sill and denser species raise Z; Hem-Fir lowers it
    assert sw.bolt_Z(0.5, 2.5, 0.50)["Z"] > z["Z"] > sw.bolt_Z(0.5, 1.5, 0.43)["Z"]


def test_anchor_bolt_spacing_check():
    # v = 490 plf, 5/8 in bolts at 32 in: 490 x 32/12 = 1306.7 lb per bolt vs Z' = 1.6 x 928.4 = 1485.4 lb
    # required spacing = 1485.4/490 x 12 = 36.4 in
    r = sw.analyze(BASE)
    a = chk(r, "Anchor bolts")
    assert close(a["demand"], 1306.67, 1e-4) and close(a["capacity"], 1485.4, 0.001)
    assert close(r["anchor"]["s_req"], 36.38, 0.002)
    r = sw.analyze(dict(BASE, bolt_spacing=48))
    assert not chk(r, "Anchor bolts")["ok"]
    # light walls are capped at 6 ft
    r = sw.analyze(dict(BASE, V_seismic=500, bolt_spacing=84))
    assert r["anchor"]["s_req"] == 72 and not chk(r, "Anchor bolt spacing")["ok"]


# ------------------------------------------------------------------ 3x framing trigger and design
def test_3x_framing_trigger():
    light = dict(BASE, V_seismic=1500, grade="Sheathing", thickness="7/16", nail="8d", spacing=6, framing_3x=False,
                 stud_spacing=24)
    r = sw.analyze(light)
    assert not r["framing_3x"]["required"] and chk(r, "Framing at adjoining")["ok"]
    # 10d at 3 in, 2 in nailing, or vn > 980 plf per face in SDC D-F each call for 3x framing
    assert sw.analyze(dict(light, thickness="15/32", nail="10d", spacing=3))["framing_3x"]["required"]
    assert sw.analyze(dict(light, spacing=2))["framing_3x"]["required"]
    r = sw.analyze(dict(light, spacing=4, stud_spacing=16))            # vn = 1065 > 980
    assert r["framing_3x"]["required"] and not chk(r, "Framing at adjoining")["ok"] and not r["ok"]
    assert not sw.analyze(dict(light, spacing=4, stud_spacing=24))["framing_3x"]["required"]      # vn = 980
    assert not sw.analyze(dict(light, spacing=4, stud_spacing=16, sdc_def=False))["framing_3x"]["required"]
    assert chk(sw.analyze(dict(light, spacing=4, stud_spacing=16, framing_3x=True)), "Framing at adjoining")["ok"]


def test_design_picks_lightest_adequate_sheathing():
    m = dict(BASE, V_seismic=5000, V_wind=3000)        # v = 350 plf ASD seismic -> needs vn >= 980 plf
    opts = sw.design(m, count=4)
    assert opts and all(o["max_dcr"] <= 1.0 for o in opts)
    first = opts[0]
    assert first["sides"] == "one" and first["vn"] >= 980
    # no one-sided option with wider nail spacing works: the best 6 in value is 950 plf
    assert first["spacing"] == 4
    r = sw.analyze(dict(m, **{k: first[k] for k in ("sides", "spacing", "grade", "thickness", "nail")}))
    assert chk(r, "Unit shear, seismic")["ok"]
    # very high shear needs both faces
    heavy = sw.design(dict(m, V_seismic=14000), count=2)
    assert heavy and heavy[0]["sides"] == "two"
    assert sw.design(dict(m, V_seismic=60000)) == []


def test_result_is_json_safe_and_cited():
    import json
    r = sw.analyze(dict(BASE, V_wind=5000, length=30, segments=[{"x": 0, "b": 6}, {"x": 12, "b": 4}, {"x": 22, "b": 8}]))
    json.dumps(r, allow_nan=False)
    assert all(c["ref"] for c in r["checks"])
    assert [s["x"] for s in r["segments"]] == [0, 12, 22]
    json.dumps(sw.options())
    # segments without positions are spread along the wall
    r = sw.analyze(dict(BASE, length=30, segments=[6, 4, 8]))
    assert [s["x"] for s in r["segments"]] == [0, 12, 22]
    with pytest.raises(DesignError):
        sw.analyze(dict(BASE, length=30, segments=[{"x": 0, "b": 6}, {"x": 4, "b": 4}]))


def test_gypsum_back_face_dropped_on_narrow_segment():
    # 8 ft high, one 3 ft segment (h/bs = 2.67): the gypsum face is not counted
    m = {"height": 8, "length": 3, "grade": "Sheathing", "thickness": "15/32", "nail": "10d", "spacing": 4,
         "sides": "gyp", "V_wind": 1000}
    row = sw.analyze(m)["cases"]["wind"]["segments"][0]
    assert row["v_allow"] == pytest.approx(1290 * 0.75 / 2, rel=1e-6)
