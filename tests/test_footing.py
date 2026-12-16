"""Hand-calculation checks for the spread and wall footing engine (ACI 318-19, ASCE 7-22).

Run: python -m pytest tests/test_footing.py -q
"""
import math

import pytest

from steeldesign import footing as F
from steeldesign.common import DesignError


def close(a, b, rel=0.005):
    return abs(a - b) <= rel * abs(b)


def chk(r, start):
    return next(c for c in r["checks"] if c["name"].startswith(start))


# 8 ft square × 20 in footing, 18 in square concrete column, 9 #6 each way, 3 in cover, no soil cover
BASE = dict(length=8, width=8, thickness=20, col_x=18, col_z=18, fc=4000, fy=60000, cover=3,
            bars_x={"size": "#6", "n": 9}, bars_z={"size": "#6", "n": 9}, qa=3000, soil_depth=0,
            loads={"D": {"P": 100}, "L": {"P": 60}})


# ------------------------------------------------------------------ soil pressure solver
def test_pressure_concentric():
    sp = F.soil_pressure(8, 6, 96, 0, 0)                     # 96 / 48 = 2.0 ksf everywhere
    assert close(sp["qmax"], 2.0, 1e-9) and close(sp["qmin"], 2.0, 1e-9) and sp["full"]


def test_pressure_within_kern():
    # L = 8, B = 6, N = 100, e = 0.5 ft < L/6 = 1.33:  q = 100/48·(1 ± 6·0.5/8) = 2.0833·(1 ± 0.375)
    sp = F.soil_pressure(8, 6, 100, 0.5, 0)
    assert close(sp["qmax"], 2.8646, 1e-4) and close(sp["qmin"], 1.3021, 1e-4) and sp["ratio"] == pytest.approx(1.0)


def test_pressure_biaxial_within_kern():
    # 6ex/L + 6ez/B = 0.375 + 0.4 = 0.775 < 1: q = 2.0833·(1 ± 0.375 ± 0.4) → 3.698 max, 0.469 min
    sp = F.soil_pressure(8, 6, 100, 0.5, 0.4)
    assert close(sp["qmax"], 100 / 48 * 1.775, 1e-9) and close(sp["qmin"], 100 / 48 * 0.225, 1e-9)
    # corners are ordered (-x,-z), (+x,-z), (+x,+z), (-x,+z): the maximum is at (+x,+z)
    assert sp["corners"][2] == pytest.approx(sp["qmax"])


@pytest.mark.parametrize("e", [1.5, 2.0, 2.5, 3.5])
def test_pressure_outside_kern_one_way(e):
    # e > L/6: triangular block of length 3(L/2 − e):  q = 2N / (3·B·(L/2 − e))
    L, B, N = 8.0, 6.0, 100.0
    sp = F.soil_pressure(L, B, N, e, 0)
    assert close(sp["qmax"], 2 * N / (3 * B * (L / 2 - e)), 1e-7)
    assert close(sp["ratio"], 3 * (L / 2 - e) / L, 1e-6) and not sp["full"]
    spz = F.soil_pressure(B, L, N, 0, -e)                    # same thing the other way, load toward −z
    assert close(spz["qmax"], sp["qmax"], 1e-7) and spz["corners"][0] == pytest.approx(spz["qmax"])


@pytest.mark.parametrize("ex,ez", [(1.6, 1.2), (2.5, 0.3), (-3.0, 2.2), (3.6, -2.7), (0.2, 2.9), (-3.5, -2.5)])
def test_pressure_biaxial_partial_contact_equilibrium(ex, ez):
    # Independent check by brute-force integration on a fine grid: the resultant of the pressure
    # block equals N and acts at (ex, ez). No pressure may be negative.
    L, B, N = 8.0, 6.0, 100.0
    sp = F.soil_pressure(L, B, N, ex, ez)
    a, b, c = sp["p"]
    n = 800
    tot = mx = mz = 0.0
    dA = (L / n) * (B / n)
    for i in range(n):
        x = -L / 2 + (i + 0.5) * L / n
        for j in range(n):
            z = -B / 2 + (j + 0.5) * B / n
            q = a + b * x + c * z
            if q > 0:
                tot += q * dA
                mx += q * x * dA
                mz += q * z * dA
    assert close(tot, N, 2e-4)
    assert abs(mx / tot - ex) < 2e-3 and abs(mz / tot - ez) < 2e-3
    assert sp["ratio"] < 1.0 and min(sp["corners"]) == 0.0 and sp["qmax"] > N / (L * B)


def test_pressure_diagonal_symmetric_corner_load():
    # Square footing loaded on the diagonal well outside the kern (ex = ez = 0.3·L): the contact zone is a
    # right triangle at the corner with legs s. Its pressure block is a tetrahedron of volume q·s²/6 whose
    # centroid is s/4 from each edge:  s/4 = L/2 − e → s = 4(0.5 − 0.3)·10 = 8 ft;  q = 6N/s² = 6·100/64
    sp = F.soil_pressure(10, 10, 100, 3.0, 3.0)
    assert close(sp["qmax"], 9.375, 1e-6) and close(sp["ratio"], 0.5 * 8 * 8 / 100, 1e-6)


def test_pressure_no_equilibrium():
    assert F.soil_pressure(8, 6, 100, 4.0, 0) is None        # resultant on the edge
    assert F.soil_pressure(8, 6, -5, 0, 0) is None           # uplift


# ------------------------------------------------------------------ section strength helpers
def test_flexure_phiMn():
    # As = 9·0.44 = 3.96 in², b = 96 in, d = 16.625 in, f'c = 4 ksi, fy = 60 ksi
    # a = 3.96·60/(0.85·4·96) = 0.7279 in; Mn = 3.96·60·(16.625 − 0.364) = 3863.6 kip-in; φ = 0.9 → 289.8 kip-ft
    fl = F.flexure(3.96, 96, 16.625, 4000, 60000)
    assert close(fl["a"], 0.7279, 1e-3) and fl["phi"] == 0.9 and close(fl["phiMn"] / 12, 289.8, 1e-3)


def test_flexure_transition_phi():
    # Heavily reinforced: b = 12, d = 10, As = 3.0 in², f'c = 4 ksi: a = 4.412, c = 5.190, εt = 0.003·4.81/5.19 = 0.00278
    # φ = 0.65 + 0.25(0.00278 − 0.00207)/0.003 = 0.709
    fl = F.flexure(3.0, 12, 10, 4000, 60000)
    assert close(fl["et"], 0.002780, 2e-3) and close(fl["phi"], 0.7093, 2e-3)


def test_as_required_inverts_flexure():
    need = F.as_required(289.8 * 12, 96, 16.625, 4000, 60000)
    assert close(need, 3.96, 2e-3)
    assert F.as_required(1e6, 12, 6, 3000, 60000) is None    # section too small


def test_min_steel_ratio():
    assert F.as_min_ratio(60000) == pytest.approx(0.0018) and F.as_min_ratio(40000) == pytest.approx(0.0020)
    assert F.as_min_ratio(80000) == pytest.approx(0.0014)    # 0.0018·60/80 = 0.00135 → 0.0014 floor


def test_one_way_shear_table_22_5_5_1():
    # b = 96, d = 16.625, ρw = 3.96/(96·16.625) = 0.002481, ρw^(1/3) = 0.13539
    # Vc = 8·0.13539·√4000·96·16.625 = 109.3 kip (λs neglected)
    assert close(F.vc_one_way(4000, 96, 16.625, 3.96 / (96 * 16.625), 1.0, size_effect=False), 109.32, 2e-3)
    # with size effect: λs = √(2/(1 + 16.625/10)) = 0.8667 → 94.75 kip
    assert close(F.lambda_s(16.625), 0.8667, 1e-3)
    assert close(F.vc_one_way(4000, 96, 16.625, 3.96 / (96 * 16.625), 1.0, size_effect=True), 94.75, 2e-3)
    # upper limit 5λ√f'c·b·d governs for heavy steel: ρ = 0.3 → 8·0.669 = 5.36 > 5
    assert close(F.vc_one_way(4000, 12, 10, 0.30, 1.0, False), 5 * math.sqrt(4000) * 120 / 1000, 1e-9)
    assert F.lambda_s(8) == 1.0


def test_two_way_shear_expressions():
    # square column: 4√f'c governs = 253.0 psi
    r = F.vc_two_way(4000, 16.25, 137.0, 1.0, 40, size_effect=False)
    assert r["governs"] == "a" and close(r["vc"], 252.98, 1e-4)
    # β = 4: 2 + 4/4 = 3 → 189.7 psi
    r = F.vc_two_way(4000, 16.25, 137.0, 4.0, 40, size_effect=False)
    assert r["governs"] == "b" and close(r["vc"], 3 * 63.2456, 1e-4)
    # large perimeter: 2 + 40·10/400 = 3.0; edge αs = 30: 2 + 30·10/400 = 2.75
    assert close(F.vc_two_way(4000, 10, 400, 1.0, 30, size_effect=False)["vc"], 2.75 * 63.2456, 1e-4)
    # λs with d = 30 in: √(2/4) = 0.7071
    assert close(F.vc_two_way(4000, 30, 200, 1.0, 40, size_effect=True)["vc"], 4 * 0.70711 * 63.2456, 1e-4)


def test_punching_section_properties_interior():
    # 18 in column, d = 16.25: b1 = b2 = 34.25, bo = 137.0
    # Jc = 2(d·b1³/12 + b1·d³/12) + 2·d·b2·(b1/2)² = 2(54408 + 12248) + 2·16.25·34.25·293.27 = 459 751 in⁴
    ps = F.punching_section(8, 8, 0, 0, 0.75, 0.75, 16.25)
    assert ps["kind"] == "interior" and close(ps["bo"], 137.0, 1e-9)
    assert close(ps["Jz"], 459751, 1e-3) and close(ps["Jx"], ps["Jz"], 1e-9)
    assert close(ps["gamma_v_z"], 0.4, 1e-9)                 # 1 − 1/(1 + 2/3)


def test_punching_section_edge_and_corner():
    # column 6 in from the −x edge (centre at −3.25 ft in an 8 ft footing, half column 0.75 ft): the d/2 line
    # (8.125 in) passes the edge → three sides, αs = 30; sides along x run from the edge: 6 + 18 + 8.125 = 32.125 in
    ps = F.punching_section(8, 8, -2.75, 0, 0.75, 0.75, 16.25)
    assert ps["kind"] == "edge" and ps["alpha_s"] == 30
    assert close(ps["bo"], 2 * 32.125 + 34.25, 1e-9)
    # centroid from the inner face: 2·32.125·16.0625 / 98.5 = 10.477 in
    x_face = (-2.75 + 0.75) * 12 + 8.125
    assert close(x_face - ps["xbar"] * 12, 10.477, 1e-3)
    ps = F.punching_section(8, 8, -2.75, -2.75, 0.75, 0.75, 16.25)
    assert ps["kind"] == "corner" and ps["alpha_s"] == 20 and close(ps["bo"], 2 * 32.125, 1e-9)


def test_development_length():
    # #6, f'c = 4000, fy = 60000, cover 3 in, spacing 11.16 in: cb = min(3.375, 5.58) = 3.375 → cb/db = 4.5 → 2.5
    # ld = (3/40)(60000/63.25)(0.8)/2.5 · 0.75 = 17.08 in
    assert close(F.development_length("#6", 4000, 60000, 3, 11.16)["ld"], 17.08, 2e-3)
    # #8 at 4 in spacing: cb = 2.0, cb/db = 2.0; ψs = 1.0: ld = 71.15/2.0 · 1.0 = 35.6 in
    assert close(F.development_length("#8", 4000, 60000, 3, 4.0)["ld"], 35.58, 2e-3)
    # never less than 12 in
    assert F.development_length("#3", 6000, 60000, 3, 12)["ld"] == 12.0


# ------------------------------------------------------------------ spread footing, concentric
def test_concentric_bearing():
    # footing weight 0.150·(20/12)·64 = 16.0 kip; D + L: (100 + 60 + 16)/64 = 2.75 ksf vs 3.0
    r = F.analyze(BASE)
    c = chk(r, "Soil bearing")
    assert close(c["demand"], 2750, 1e-4) and c["capacity"] == 3000 and "D + L" in c["name"]
    assert r["ok"] and close(r["weights"]["footing"], 16.0, 1e-9)


def test_concentric_strength_demands():
    # Pu = 1.2·100 + 1.6·60 = 216 kip; net qu = 216/64 = 3.375 ksf (footing weight cancels)
    r = F.analyze(BASE)
    # d: X bars in the lower layer 20 − 3 − 0.375 = 16.625; Z bars 20 − 3 − 0.75 − 0.375 = 15.875; average 16.25
    assert close(r["geom"]["dx"], 16.625, 1e-9) and close(r["geom"]["dz"], 15.875, 1e-9)
    # flexure at the column face: projection (96 − 18)/2 = 39 in = 3.25 ft; Mu = 3.375·8·3.25²/2 = 142.6 kip-ft
    c = chk(r, "Flexure, bars along X")
    assert close(c["demand"], 142.59, 1e-3) and close(c["capacity"], 289.8, 2e-3)
    # one-way shear at d from the face: (39 − 16.625)/12·8·3.375 = 50.34 kip; φVc = 0.75·109.3 = 82.0
    c = chk(r, "One-way shear, section across X")
    assert close(c["demand"], 50.34, 1e-3) and close(c["capacity"], 82.0, 2e-3)
    # the other direction uses dz: (39 − 15.875)/12·8·3.375 = 52.03 kip
    assert close(chk(r, "One-way shear, section across Z")["demand"], 52.03, 1e-3)
    # punching: Vu = 216 − 3.375·(34.25/12)² = 188.51 kip; vu = 188 510/(137·16.25) = 84.67 psi; φvc = 0.75·4·√4000 = 189.7
    c = chk(r, "Two-way shear")
    assert close(c["demand"], 84.67, 1e-3) and close(c["capacity"], 189.74, 1e-4)
    assert close(r["punch"]["Vu"], 188.51, 1e-3)
    # minimum steel 0.0018·96·20 = 3.456 in² < 3.96; spacing (96 − 6 − 0.75)/8 = 11.16 in
    assert close(chk(r, "Minimum steel, bars along X")["capacity"], 3.456, 1e-4)
    assert close(chk(r, "Bar spacing, bars along X")["demand"], 11.156, 1e-3)
    # development: ld = 17.08 in, × As,req/As,prov = 1.93/3.96 → 8.3 in, but not less than 12 in; 39 − 3 = 36 in available
    c = chk(r, "Development, bars along X")
    assert close(c["demand"], 12.0, 1e-9) and close(c["capacity"], 36.0, 1e-9)
    # without the excess-steel reduction, and with standard hooks:
    assert close(chk(F.analyze(dict(BASE, ld_excess=False)), "Development, bars along X")["demand"], 17.08, 2e-3)
    # ldh = 60000·1.0·1.25·(4000/15000 + 0.6)/(55·63.25)·0.75^1.5 = 12.14 in  (side cover 3 in < 6db → ψo = 1.25)
    assert close(chk(F.analyze(dict(BASE, hooks=True)), "Development, bars along X")["demand"], 12.14, 2e-3)


def test_bearing_at_column_base():
    # A1 = 324 in². Footing: √(A2/A1) = (18 + 2·39)/18 = 5.33 → 2: φBn = 0.65·0.85·4·324·2 = 1432 kip.
    # Column concrete (same f'c): 0.65·0.85·4·324 = 716.0 kip governs. Pu = 216 kip.
    c = chk(F.analyze(BASE), "Bearing at the column base")
    assert close(c["demand"], 216, 1e-9) and close(c["capacity"], 716.04, 1e-4)
    # stronger column: the footing side governs
    c = chk(F.analyze(dict(BASE, fc_col=10000)), "Bearing at the column base")
    assert close(c["capacity"], 1432.08, 1e-4)


def test_size_effect_option():
    a, b = F.analyze(BASE), F.analyze(dict(BASE, size_effect=True))
    # λs = √(2/(1 + 16.625/10)) = 0.8667 on one-way; √(2/(1 + 1.625)) = 0.8729 on two-way (d = 16.25)
    assert close(chk(b, "One-way shear, section across X")["capacity"] / chk(a, "One-way shear, section across X")["capacity"], 0.8667, 1e-3)
    assert close(chk(b, "Two-way shear")["capacity"] / chk(a, "Two-way shear")["capacity"], 0.8729, 1e-3)


def test_steel_base_plate_critical_section():
    # W-shape 12 × 12 on a 20 × 20 plate: critical section halfway between the column face and the plate edge,
    # i.e. an effective 16 in square. Flexure projection (96 − 16)/2 = 40 in: Mu = 3.375·8·(40/12)²/2 = 150.0 kip-ft
    r = F.analyze(dict(BASE, col_type="steel", col_x=12, col_z=12, plate_x=20, plate_z=20))
    assert close(chk(r, "Flexure, bars along X")["demand"], 150.0, 1e-3)
    assert close(r["punch"]["bo"], 4 * (16 + 16.25), 1e-9)


def test_round_column_equivalent_square():
    # 20 in round column → square of side 20·√(π/4) = 17.72 in
    r = F.analyze(dict(BASE, col_shape="round", col_dia=20))
    side = 20 * math.sqrt(math.pi / 4)
    proj = (96 - side) / 2 / 12
    assert close(chk(r, "Flexure, bars along X")["demand"], 3.375 * 8 * proj ** 2 / 2, 1e-3)


# ------------------------------------------------------------------ spread footing with moment
def test_eccentric_within_kern_service():
    # D only: P = 100 kip, Mz = 80 kip-ft, 8 × 8 × 20 in footing (16 kip), no soil.
    # N = 116, e = 80/116 = 0.690 ft < 1.333: q = 116/64 ± 80·6/8³ = 1.8125 ± 0.9375 → 2.75 / 0.875 ksf
    r = F.analyze(dict(BASE, loads={"D": {"P": 100, "Mz": 80}}))
    c = chk(r, "Soil bearing")
    assert close(c["demand"], 2750, 1e-4)
    row = next(s for s in r["service"] if s["name"] == "D")
    assert close(row["qmin"], 0.875, 1e-3) and close(row["ex"], 0.6897, 1e-3) and row["contact"] == pytest.approx(1.0)


def test_shear_adds_moment_at_base():
    # Vx = 10 kip at the top of a 28 in pedestal on a 20 in footing: arm = 48 in = 4 ft → 40 kip-ft at the base.
    # Pedestal weight 0.150·1.5²·(28/12) = 0.7875 kip.  N = 100 + 16 + 0.7875 = 116.79; e = 40/116.79 = 0.3425 ft
    r = F.analyze(dict(BASE, ped_height=28, loads={"D": {"P": 100, "Vx": 10}}))
    row = next(s for s in r["service"] if s["name"] == "D")
    assert close(row["N"], 116.7875, 1e-5) and close(row["ex"], 40 / 116.7875, 1e-3)
    # sliding with D alone: μN = 0.35·116.79 = 40.88 kip vs 10 kip → FS 4.09 (no passive entered)
    assert close(chk(r, "Sliding")["demand"], 4.088, 1e-3)


def test_outside_kern_spread_footing_matches_closed_form():
    # D: P = 40 kip, Mz = 150 kip-ft on 8 × 8 × 20 in: N = 56, e = 2.679 ft > 1.333
    # q = 2·56 / (3·8·(4 − 2.679)) = 3.532 ksf; contact 3·1.3214/8 = 49.6 %
    r = F.analyze(dict(BASE, loads={"D": {"P": 40, "Mz": 150}}))
    row = next(s for s in r["service"] if s["name"] == "D")
    e = 150 / 56
    assert close(row["qmax"], 2 * 56 / (3 * 8 * (4 - e)), 1e-5) and close(row["contact"], 3 * (4 - e) / 8, 1e-4)
    assert not chk(r, "Soil bearing")["ok"]
    # overturning (D): resisting 56·4 = 224 kip-ft, overturning 150 → FS 1.493 < 1.5
    c = chk(r, "Overturning along X")
    assert close(c["demand"], 224 / 150, 1e-3) and not c["ok"]


def test_overturning_sliding_uplift_wind():
    # 8 × 8 × 20 in footing, 1 ft of soil at 110 pcf (7.04 kip), D = 100, W: P = −20 (uplift), Mz = 150, Vx = 12.
    # 0.6D + 0.6W: down = 0.6(100 + 16 + 7.04) = 73.82 kip, uplift 12 kip, N = 61.82
    #   overturning = 0.6(150 + 12·20/12) + 12·4 = 102 + 48 = 150.0 kip-ft; resisting = 73.82·4 = 295.3 → FS 1.969
    #   sliding: friction 0.35·61.82 = 21.64; passive 0.150·(1 + 2.667)/2·1.667·8 = 3.667 kip; H = 7.2 → FS 3.515
    #   uplift FS = 73.82/12 = 6.152
    m = dict(BASE, soil_depth=1, passive=150, loads={"D": {"P": 100}, "W": {"P": -20, "Mz": 150, "Vx": 12}})
    r = F.analyze(m)
    c = chk(r, "Overturning along X")
    assert "0.6D + 0.6W" in c["name"] and close(c["demand"], 295.3 / 150.0, 1e-3)
    assert close(chk(r, "Sliding")["demand"], (21.637 + 3.667) / 7.2, 2e-3)
    assert close(chk(r, "Uplift")["demand"], 6.152, 1e-3)


def test_wind_is_reversed():
    r = F.analyze(dict(BASE, loads={"D": {"P": 100}, "W": {"Mz": 60}}))
    names = [s["name"] for s in r["service"]]
    assert "D + 0.6W" in names and "D - 0.6W" in names
    a = next(s for s in r["service"] if s["name"] == "D + 0.6W")
    b = next(s for s in r["service"] if s["name"] == "D - 0.6W")
    assert a["ex"] == pytest.approx(-b["ex"]) and a["qmax"] == pytest.approx(b["qmax"])


def test_strength_with_moment_free_body():
    # D only, 1.4D governs: Pu = 140 kip, Mu = 1.4·80 = 112 kip-ft; weights cancel in the net pressure.
    # qu,net = 140/64 ± 112·6/512 = 2.1875 ± 1.3125 → 3.5 at +x, 0.875 at −x; slope 0.328125 ksf/ft
    # At the +x face (x = 0.75): q = 2.1875 + 0.328125·0.75 = 2.4336. Cantilever 3.25 ft, 8 ft wide:
    #   Mu = 8·[2.4336·3.25²/2 + (3.5 − 2.4336)·3.25²/3] = 8·(12.852 + 3.755) = 132.86 kip-ft
    # One-way shear at d = 16.625 in beyond the face (x = 2.1354): q = 2.8882; Vu = 8·(2.8882 + 3.5)/2·1.8646 = 47.64 kip
    r = F.analyze(dict(BASE, loads={"D": {"P": 100, "Mz": 80}}))
    c = chk(r, "Flexure, bars along X")
    assert "1.4D" in c["name"] and close(c["demand"], 132.86, 1e-3)
    assert close(chk(r, "One-way shear, section across X")["demand"], 47.64, 1e-3)
    # Two-way: Vu = 140 − 2.1875·(34.25/12)² = 122.18 kip → 54.88 psi direct.
    # Unbalanced moment about the section centroid = moment of the net pressure outside the critical section
    #   = 112 − 0.328125·(b⁴/12) = 112 − 0.328125·(2.854⁴/12) = 110.19 kip-ft
    # γv = 0.4, c = 17.125 in, Jc = 459 751 in⁴: Δv = 0.4·110.19·12·17.125/459 751 = 19.70 psi → 74.58 psi
    c = chk(r, "Two-way shear")
    assert close(c["demand"], 54.88 + 19.70, 2e-3) and "unbalanced" in c["note"]


def test_partial_uplift_top_tension_reported():
    # big wind moment on a lightly loaded footing: part of the footing lifts off under 0.9D + W, so the
    # footing weight on the unloaded side puts the top in tension
    m = dict(BASE, soil_depth=2, loads={"D": {"P": 30}, "W": {"Mz": 140}})
    r = F.analyze(m)
    row = next(s for s in r["strength"] if s["name"] == "0.9D + W")
    assert row["contact"] < 1.0
    assert any(c["name"].startswith("Top tension") for c in r["checks"])
    r2 = F.analyze(dict(m, top_x={"size": "#5", "n": 9}))
    assert any(c["name"].startswith("Top steel") for c in r2["checks"])


def test_offset_column_shifts_resultant():
    # column 12 in off centre: D = 100 kip → moment 100 kip-ft about the footing centre, N = 116, e = 0.862 ft
    r = F.analyze(dict(BASE, offset_x=12, loads={"D": {"P": 100}}))
    row = next(s for s in r["service"] if s["name"] == "D")
    assert close(row["ex"], 100 / 116, 1e-4)
    assert close(row["qmax"], 116 / 64 + 100 * 6 / 512, 1e-4)
    # no applied overturning moment → no overturning check is reported
    assert not any(c["name"].startswith("Overturning") for c in r["checks"])


def test_allowable_bearing_options():
    # net allowable: 3000 + overburden 110·(2 + 20/12) = 3403 psf
    r = F.analyze(dict(BASE, soil_depth=2, qa_net=True))
    assert close(chk(r, "Soil bearing")["capacity"], 3000 + 110 * (2 + 20 / 12), 1e-4)
    # depth increase 200 psf/ft below 1 ft (base at 3.667 ft): 3000 + 200·2.667 = 3533; cap at 3400
    r = F.analyze(dict(BASE, soil_depth=2, qa_inc_depth=200, qa_depth_base=1))
    assert close(chk(r, "Soil bearing")["capacity"], 3533.3, 1e-4)
    r = F.analyze(dict(BASE, soil_depth=2, qa_inc_depth=200, qa_depth_base=1, qa_max=3400))
    assert close(chk(r, "Soil bearing")["capacity"], 3400, 1e-6)
    # short-term factor applies only to combinations with W or E
    r = F.analyze(dict(BASE, short_term=1.33, loads={"D": {"P": 100}, "W": {"Mz": 200}}))
    w = next(s for s in r["service"] if s["name"] == "D + 0.6W")
    d = next(s for s in r["service"] if s["name"] == "D")
    assert close(w["qall"], 3.99, 1e-6) and close(d["qall"], 3.0, 1e-6)


def test_input_errors():
    with pytest.raises(DesignError):
        F.analyze(dict(BASE, offset_x=45))                   # column past the edge
    with pytest.raises(DesignError):
        F.analyze(dict(BASE, bars_x={"size": "#15", "n": 4}))
    with pytest.raises(DesignError):
        F.analyze(dict(BASE, thickness="abc"))


def test_results_are_json_safe():
    import json
    json.dumps(F.analyze(dict(BASE, loads={"D": {"P": 40, "Mz": 150, "Mx": 60}, "E": {"Vx": 10}})))
    json.dumps(F.analyze_wall(WALL))


# ------------------------------------------------------------------ design()
def test_design_concentric():
    opts = F.design(BASE)
    assert opts and opts[0]["length"] == opts[0]["width"]
    o = opts[0]
    # multiples of 3 in, and bearing alone needs at least √(160/3) = 7.30 ft before the footing weight
    assert (o["length"] * 4) == int(o["length"] * 4) and 7.5 <= o["length"] <= 8.25
    r = F.analyze(dict(BASE, **{k: o[k] for k in ("length", "width", "thickness", "bars_x", "bars_z", "hooks")}))
    assert r["ok"] and r["max_dcr"] <= 1.0
    # one size smaller in plan fails bearing: the plan is not oversized
    small = F.analyze(dict(BASE, length=o["length"] - 0.25, width=o["width"] - 0.25, thickness=o["thickness"]))
    assert not chk(small, "Soil bearing")["ok"]


def test_design_with_moment_gives_rectangular_option():
    m = dict(BASE, soil_depth=1, passive=150, loads={"D": {"P": 100}, "L": {"P": 60}, "W": {"P": -20, "Mz": 150, "Vx": 12}})
    opts = F.design(m)
    assert len(opts) >= 2 and any(o["length"] > o["width"] for o in opts)
    for o in opts:
        r = F.analyze(dict(m, **{k: o[k] for k in ("length", "width", "thickness", "bars_x", "bars_z", "hooks")}))
        assert r["ok"]
    assert opts == sorted(opts, key=lambda o: o["volume"])


def test_design_needs_loads():
    with pytest.raises(DesignError):
        F.design(dict(BASE, loads={}))


# ------------------------------------------------------------------ wall footing
# 3 ft × 12 in footing under an 8 in concrete wall, #5 at 12 transverse (hooked), 3 #5 longitudinal
WALL = dict(width=3, thickness=12, wall_t=8, wall_type="concrete", fc=3000, fy=60000, cover=3, hooks=True,
            bars={"size": "#5", "spacing": 12}, long={"size": "#5", "n": 3}, qa=2000, soil_depth=0,
            loads={"D": {"P": 3.0}, "L": {"P": 1.5}})


def test_wall_bearing():
    # footing 0.150·1·3 = 0.45 klf; D + L: (3 + 1.5 + 0.45)/3 = 1.65 ksf
    r = F.analyze_wall(WALL)
    assert close(chk(r, "Soil bearing")["demand"], 1650, 1e-4) and r["ok"]


def test_wall_strength():
    # qu = (1.2·3 + 1.6·1.5)/3 = 2.0 ksf; d = 12 − 3 − 0.3125 = 8.6875 in; projection (36 − 8)/2 = 14 in
    # Mu = 2.0·(14/12)²/2 = 1.361 kip-ft/ft;  Vu = 2.0·(14 − 8.6875)/12 = 0.885 kip/ft
    r = F.analyze_wall(WALL)
    assert close(chk(r, "Flexure")["demand"], 1.3611, 1e-3)
    assert close(chk(r, "One-way shear")["demand"], 0.8854, 1e-3)
    # φMn: As = 0.31, a = 0.31·60/(0.85·3·12) = 0.6078; Mn = 0.31·60·(8.6875 − 0.3039) = 155.9 kip-in → φMn = 11.70 kip-ft
    assert close(chk(r, "Flexure")["capacity"], 11.70, 2e-3)
    # φVc = 0.75·8·(0.31/(12·8.6875))^(1/3)·√3000·12·8.6875/1000 = 0.75·8·0.14381·54.77·104.25/1000 = 4.927 kip
    assert close(chk(r, "One-way shear")["capacity"], 4.927, 2e-3)
    # minimum transverse steel 0.0018·12·12 = 0.259 in²/ft; longitudinal 0.0018·36·12 = 0.778 in² (3 #5 = 0.93)
    assert close(chk(r, "Minimum steel")["capacity"], 0.2592, 1e-4)
    assert close(chk(r, "Longitudinal shrinkage")["capacity"], 0.7776, 1e-4)
    # hooked #5: ldh = 60000·1.0·1.25·(3000/15000 + 0.6)/(55·54.77)·0.625^1.5 = 9.84 in ≤ 14 − 3 = 11 in available
    c = chk(r, "Development")
    assert close(c["demand"], 9.84, 2e-3) and close(c["capacity"], 11.0, 1e-9) and c["ok"]
    # straight #5: cb = 3.3125 → 2.5 cap: ld = (3/40)(60000/54.77)(0.8)/2.5·0.625 = 16.43 in > 11 in
    c = chk(F.analyze_wall(dict(WALL, hooks=False, ld_excess=False)), "Development")
    assert close(c["demand"], 16.43, 2e-3) and not c["ok"]
    # with the excess-steel reduction the 12 in minimum still exceeds the 11 in available
    c = chk(F.analyze_wall(dict(WALL, hooks=False)), "Development")
    assert c["demand"] == 12.0 and not c["ok"]


def test_wall_masonry_critical_section():
    # masonry wall: section for moment halfway between the centre and the face → 2 in from the centre:
    # projection 18 − 2 = 16 in: Mu = 2.0·(16/12)²/2 = 1.778 kip-ft; shear at d from there: 2.0·(16 − 8.6875)/12 = 1.219 kip
    r = F.analyze_wall(dict(WALL, wall_type="masonry"))
    assert close(chk(r, "Flexure")["demand"], 1.7778, 1e-3)
    assert close(chk(r, "One-way shear")["demand"], 1.2188, 1e-3)


def test_wall_eccentric_outside_middle_third():
    # D: P = 2.0 klf, M = 1.6 kip-ft/ft; N = 2.45, e = 0.653 ft > B/6 = 0.5:
    # q = 2·2.45/(3·(1.5 − 0.653)) = 1.929 ksf
    r = F.analyze_wall(dict(WALL, loads={"D": {"P": 2.0, "M": 1.6}}))
    row = next(s for s in r["service"] if s["name"] == "D")
    e = 1.6 / 2.45
    assert close(row["qmax"], 2 * 2.45 / (3 * (1.5 - e)), 1e-5) and row["contact"] < 1
    # overturning: resisting 2.45·1.5 = 3.675, overturning 1.6 → 2.297
    assert close(chk(r, "Overturning about the toe")["demand"], 3.675 / 1.6, 1e-3)


def test_wall_sliding():
    # V = 0.5 klf (D) at 24 in above a 12 in footing: moment 0.5·3 = 1.5 kip-ft; friction 0.35·4.95 with L? D only: N = 3.45
    r = F.analyze_wall(dict(WALL, load_height=24, loads={"D": {"P": 3.0, "V": 0.5}}))
    row = next(s for s in r["service"] if s["name"] == "D")
    assert close(row["ex"], 1.5 / 3.45, 1e-4)
    assert close(chk(r, "Sliding")["demand"], 0.35 * 3.45 / 0.5, 1e-3)


def test_wall_design():
    opts = F.design_wall(WALL)
    assert opts
    o = opts[0]
    # bearing: 4.5 klf + weight on 2000 psf → 2.25 ft is not enough once the footing weight is added → 2.5 ft
    assert o["width"] == 2.5
    r = F.analyze_wall(dict(WALL, **{k: o[k] for k in ("width", "thickness", "bars", "long", "hooks")}))
    assert r["ok"] and o["ok"]
    assert not chk(F.analyze_wall(dict(WALL, width=o["width"] - 0.25, thickness=o["thickness"])), "Soil bearing")["ok"]
