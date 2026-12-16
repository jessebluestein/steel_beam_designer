"""Wood ledger and the NDS yield limit equations against hand calculations and NDS table values.

Run: python -m pytest tests/test_woodledger.py -q
"""
import math

import pytest

from steeldesign import woodledger as wl
from steeldesign.common import DesignError


def chk(r, start):
    return next(c for c in r["checks"] + r["limits"] if c["name"].startswith(start))


# ------------------------------------------------------------------ dowel bearing and yield limit equations
def test_dowel_bearing_strengths():
    # G = 0.50: Fe∥ = 11200 x 0.5 = 5600 psi
    # Fe⊥ (1/2 in) = 6100 x 0.5^1.45 / sqrt(0.5) = 6100 x 0.36602 / 0.70711 = 3157.6 psi (NDS tabulates 3150)
    assert wl.dowel_bearing(0.5, 0.5, 0) == pytest.approx(5600)
    assert wl.dowel_bearing(0.5, 0.5, 90) == pytest.approx(3157.6, rel=1e-4)
    # Hankinson at 45°: 5600 x 3157.6 / (5600 x 0.5 + 3157.6 x 0.5) = 4038.2 psi
    assert wl.dowel_bearing(0.5, 0.5, 45) == pytest.approx(5600 * 3157.6 / (0.5 * 5600 + 0.5 * 3157.6), rel=1e-4)


def test_bolt_to_concrete_parallel_hand():
    # 1/2 in bolt, 1-1/2 in DF-L side member, 6 in in concrete (Fe = 7500 psi): NDS Table 12E gives Z∥ = 650 lb
    # Re = 7500/5600 = 1.3393, Rt = 6/1.5 = 4
    # k3 = -1 + sqrt(2(1 + Re)/Re + 2 Fyb (2 + Re) D² / (3 Fem ls²))
    #    = -1 + sqrt(3.4933 + 2 x 45000 x 3.3393 x 0.25 / (3 x 7500 x 2.25)) = -1 + sqrt(3.4933 + 1.4841) = 1.2310
    # IIIs: Z = k3 D ls Fem / ((2 + Re) Rd) = 1.2310 x 0.5 x 1.5 x 7500 / (3.3393 x 3.2) = 648 lb
    y = wl.yield_limit(0.5, 45000, 6.0, 1.5, 7500, 5600)
    assert y["mode"] == "IIIs"
    assert y["Z"] == pytest.approx(648, abs=1.0)
    assert round(y["Z"], -1) == 650
    # the other modes: Is = 0.5 x 1.5 x 5600 / 4 = 1050; Im = 0.5 x 6 x 7500 / 4 = 5625
    assert y["modes"]["Is"] == pytest.approx(1050)
    assert y["modes"]["Im"] == pytest.approx(5625)
    # IV = D²/Rd x sqrt(2 Fem Fyb / (3 (1 + Re))) = 0.25/3.2 x sqrt(675e6 / 7.0179) = 0.078125 x 9807.3 = 766.2
    assert y["modes"]["IV"] == pytest.approx(766.2, rel=1e-3)


def test_bolt_to_concrete_perpendicular_hand():
    # same joint, load perpendicular to the grain of the ledger: NDS Table 12E gives Z⊥ = 380 lb
    # Fes = 3157.6, Re = 2.3752, Kθ = 1.25 so Rd = 4.0 for mode III
    # k3 = -1 + sqrt(2 x 3.3752/2.3752 + 2 x 45000 x 4.3752 x 0.25 / 50625) = -1 + sqrt(2.8420 + 1.9445) = 1.1878
    # Z = 1.1878 x 0.5 x 1.5 x 7500 / (4.3752 x 4.0) = 381.8 lb
    y = wl.yield_limit(0.5, 45000, 6.0, 1.5, 7500, wl.dowel_bearing(0.5, 0.5, 90), theta=90)
    assert y["Z"] == pytest.approx(381.8, abs=0.5)
    assert round(y["Z"], -1) == 380


def test_wood_to_wood_table_values():
    # NDS Table 12A, 1/2 in bolt, G = 0.50, 1-1/2 in side member:
    #   1-1/2 in main: Z∥ = 480 (mode II: k1 = 0.4142, 0.4142 x 0.5 x 1.5 x 5600 / 3.6 = 483)
    #   3-1/2 in main: Z∥ = 610, Zs⊥ = 370, Zm⊥ = 430
    cfg = {"support": "rim", "D": 0.5, "Dr": 0.5, "Fyb": 45000, "lm": 1.5, "ls": 1.5, "Gm": 0.5}
    z = wl.fastener_value(cfg, 0.5, 0)
    assert z["mode"] == "II" and z["Z"] == pytest.approx((math.sqrt(2) - 1) * 0.5 * 1.5 * 5600 / 3.6, rel=1e-6)
    assert round(z["Z"], -1) == 480
    cfg35 = dict(cfg, lm=3.5)
    assert round(wl.fastener_value(cfg35, 0.5, 0)["Z"], -1) == 610
    studs = dict(cfg35, support="studs")     # stud grain vertical: gravity is perpendicular to the ledger only (Zs⊥)
    assert round(wl.fastener_value(studs, 0.5, 90)["Z"], -1) == 370
    assert round(wl.fastener_value(studs, 0.5, 0)["Z"], -1) == 430    # along the ledger: perpendicular to the stud (Zm⊥)


def test_double_shear_table_value():
    # NDS Table 12F, 1/2 in bolt, 1-1/2 in main and side members, G = 0.50: Z∥ = 1050 lb
    # mode Im = D lm Fem / Rd = 0.5 x 1.5 x 5600 / 4 = 1050
    y = wl.yield_limit(0.5, 45000, 1.5, 1.5, 5600, 5600, double=True)
    assert y["mode"] == "Im" and y["Z"] == pytest.approx(1050)
    # NDS Table 12G, 1/4 in A36 side plates, 1-1/2 in main, perpendicular: Im = 0.5 x 1.5 x 3157.6 / 5 = 473.6 (table 470)
    y = wl.yield_limit(0.5, 45000, 1.5, 0.25, wl.dowel_bearing(0.5, 0.5, 90), 87000, theta=90, double=True)
    assert y["Z"] == pytest.approx(473.6, abs=0.5)


def test_lag_screw_parallel_hand():
    # 1/2 in lag screw (Dr = 0.371), 1-1/2 in side member, 8D penetration, G = 0.50: NDS Table 12J gives Z∥ = 390 lb
    # IV: Dr²/3.2 x sqrt(2 x 5600 x 45000 / (3 x 2)) = 0.13764/3.2 x 9165.2 = 394.2
    # IIIs: k3 = -1 + sqrt(4 + 2 x 45000 x 3 x 0.13764 / (3 x 5600 x 2.25)) = -1 + sqrt(4.9831) = 1.2323
    #       Z = 1.2323 x 0.371 x 1.5 x 5600 / (3 x 3.2) = 400.0   -> mode IV governs
    y = wl.yield_limit(0.371, 45000, 4.0, 1.5, 5600, 5600)
    assert y["mode"] == "IV" and y["Z"] == pytest.approx(394.2, abs=0.5)
    assert y["modes"]["IIIs"] == pytest.approx(400.0, abs=1.0)


def test_hankinson_helper():
    assert wl.hankinson(650, 380, 0) == pytest.approx(650)
    assert wl.hankinson(650, 380, 90) == pytest.approx(380)
    assert wl.hankinson(650, 380, 45) == pytest.approx(650 * 380 / (0.5 * 650 + 0.5 * 380))


# ------------------------------------------------------------------ ledger
BASE = dict(size="2x10", grade="DF-L No.2", wD=100, wL=300, fastener="bolt", diameter=0.5, spacing=12,
            support="concrete", embed=6)


def test_gravity_only_ledger():
    r = wl.analyze(BASE)
    # D + L = 400 plf governs (CD = 1.0); per bolt 400 x 12/12 = 400 lb against Z⊥ = 381.8 lb
    c = chk(r, "Fastener resultant")
    assert c["demand"] == pytest.approx(400) and c["capacity"] == pytest.approx(381.8, abs=0.5)
    assert not c["ok"]
    assert r["governing_combo"]["theta"] == pytest.approx(90)
    # largest spacing = 381.8/400 x 12 = 11.45 in
    assert r["s_max"] == pytest.approx(381.8 / 400 * 12, abs=0.02)
    assert chk(r, "Fastener spacing")["dcr"] == pytest.approx(12 / 11.45, abs=0.003)
    # ledger: 1.5 x 9.25, S = 1.5 x 9.25²/6 = 21.39 in³, A = 13.875 in²
    # M = (400/12) x 12²/8 = 600 lb-in; fb = 28.05 psi; F'b = 900 x 1.1 (CF, 2x10) = 990 psi
    b = chk(r, "Ledger bending")
    assert b["demand"] == pytest.approx(600 / 21.39, rel=1e-3) and b["capacity"] == pytest.approx(990)
    # V = 400/12 x 12/2 = 200 lb; fv = 1.5 x 200/13.875 = 21.62 psi
    assert chk(r, "Ledger shear between")["demand"] == pytest.approx(21.62, abs=0.01)
    # at the bolt: de = 9.25/2 = 4.625 in; V'r = 2/3 x 180 x 1.5 x 4.625 = 832.5 lb
    assert chk(r, "Ledger shear at the fastener")["capacity"] == pytest.approx(832.5)
    assert chk(r, "Loaded (top) edge")["ok"]


def test_closer_spacing_passes():
    r = wl.analyze({**BASE, "spacing": 10})
    assert r["ok"] and r["max_dcr"] == pytest.approx(400 * 10 / 12 / 381.8, abs=0.003)


def test_diaphragm_shear_resultant_and_duration():
    # D = 100, L = 300 plf, seismic diaphragm shear 400 plf (strength), SDS = 1.0, bolts at 8 in
    # Combination 8: (1 + 0.14)D + 0.7E -> gravity 114, shear 280 plf, CD = 1.6
    #   resultant = sqrt(114² + 280²) = 302.3 plf -> 201.5 lb per bolt; θ = atan(114/280) = 22.2° to grain
    # Combination 9: 1.105D + 0.525E + 0.75L -> gravity 110.5 + 225 = 335.5, shear 210 plf, CD = 1.6
    #   resultant = 395.8 plf -> 263.9 lb per bolt; θ = atan(335.5/210) = 57.96°
    r = wl.analyze({**BASE, "v": 400, "v_type": "E", "sds": 1.0, "spacing": 8})
    rows = {x["combo"]: x for x in r["combos"]}
    c9 = next(x for x in r["combos"] if x["ref"] == "2.4.5 (9)" and x["wg"] > 300)
    assert c9["wg"] == pytest.approx(335.5) and c9["v"] == pytest.approx(210) and c9["CD"] == 1.6
    assert c9["theta"] == pytest.approx(math.degrees(math.atan2(335.5, 210)))
    assert c9["P"] == pytest.approx(math.hypot(335.5, 210) * 8 / 12)
    # Zθ lies between Z⊥ and Z∥ and Z' carries CD = 1.6
    assert 381.8 < c9["Z"] < 648
    assert c9["Zp"] == pytest.approx(c9["Z"] * 1.6)
    # Zθ from the yield equations with Feθ: Fes = 5600 x 3157.6/(5600 sin² + 3157.6 cos²), Kθ = 1 + 0.25 x 57.96/90
    th = math.radians(c9["theta"])
    Fes = 5600 * 3157.56 / (5600 * math.sin(th) ** 2 + 3157.56 * math.cos(th) ** 2)
    Re = 7500 / Fes
    k3 = -1 + math.sqrt(2 * (1 + Re) / Re + 2 * 45000 * (2 + Re) * 0.25 / (3 * 7500 * 2.25))
    Z = k3 * 0.5 * 1.5 * 7500 / ((2 + Re) * 3.2 * (1 + 0.25 * c9["theta"] / 90))
    assert c9["Z"] == pytest.approx(Z, rel=1e-4)
    # gravity alone still governs here: D + L = 400 plf x 8/12 = 266.7 lb against 381.8 lb (0.70) > 263.9/(Zθ x 1.6)
    assert r["governing_combo"]["combo"] == "D + L"
    assert "D + L" in rows
    assert any("12.11.2.2.3" in n for n in r["notes"])


def test_wind_shear_uses_0_6W():
    r = wl.analyze({**BASE, "wL": 0, "v": 500, "v_type": "W", "spacing": 8})
    c = next(x for x in r["combos"] if x["combo"] == "D + 0.6W")
    assert c["v"] == pytest.approx(300) and c["wg"] == pytest.approx(100) and c["CD"] == 1.6


def test_lag_screws_into_studs():
    # 2x8 ledger, 1/2 x 5 in lag screws into DF-L studs at 16 in: p = 5 - 1.5 - 0.3125 = 3.1875 in (≥ 4D = 2)
    r = wl.analyze({"size": "2x8", "wD": 60, "wL": 160, "fastener": "lag", "diameter": 0.5, "lag_length": 5,
                    "support": "studs", "spacing": 16})
    f = r["fastener"]
    assert f["lm"] == pytest.approx(3.1875) and f["Dr"] == pytest.approx(0.371)
    # gravity: perpendicular to the ledger, parallel to the stud: Fes = 3157.6, Fem = 5600, Re = 1.7735, Kθ = 1.25
    # IIIs: k3 = -1 + sqrt(2 x 2.7735/1.7735 + 2 x 45000 x 3.7735 x 0.13764/(3 x 5600 x 2.25)) = -1 + sqrt(3.1277 + 1.2367) = 1.0891
    #       Z = 1.0891 x 0.371 x 1.5 x 5600 / (3.7735 x 4.0) = 224.9 lb  (NDS Table 12J: Zs⊥ = 220)
    assert f["Z_perp"] == pytest.approx(224.9, abs=0.6)
    assert round(f["Z_perp"], -1) == 220
    c = chk(r, "Fastener resultant")
    assert c["demand"] == pytest.approx(220 * 16 / 12)
    assert chk(r, "Lag screw penetration")["ok"]
    with pytest.raises(DesignError):
        wl.analyze({"fastener": "lag", "support": "concrete"})


def test_wet_service_and_edge_limits():
    dry = wl.analyze({**BASE, "spacing": 8})
    wet = wl.analyze({**BASE, "spacing": 8, "wet": True})
    assert chk(wet, "Fastener resultant")["capacity"] == pytest.approx(0.7 * chk(dry, "Fastener resultant")["capacity"], rel=1e-6)
    # two rows 1.5 in from the top with 1/2 in bolts: loaded edge 1.5 < 4D = 2 in
    r = wl.analyze({**BASE, "spacing": 8, "rows": 2, "edge_top": 1.5, "edge_bot": 2})
    assert not chk(r, "Loaded (top) edge")["ok"] and not r["ok"]
    # effective depth for shear at the fastener is the 1.5 in above the top row: 2/3 x 180 x 1.5 x 1.5 = 270 lb
    assert chk(r, "Ledger shear at the fastener")["capacity"] == pytest.approx(270)


def test_bad_input():
    for bad in ({"size": "5x9"}, {"grade": "Oak"}, {"diameter": 0.55}, {"v_type": "X", "v": 100},
                {"wD": 0, "wL": 0}):
        with pytest.raises(DesignError):
            wl.analyze({**BASE, **bad})
