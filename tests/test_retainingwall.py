"""Retaining wall engine: independent hand calculations (per foot of wall).

Run: python -m pytest tests/test_retainingwall.py -q
"""
import math

import pytest

from steeldesign import retainingwall as rw
from steeldesign.common import DesignError


def close(a, b, rel=0.005):
    return abs(a - b) <= rel * abs(b) + 1e-9


def chk(r, start):
    return next(c for c in r["checks"] if c["name"].startswith(start))


# Wall A (used throughout): H = 10 ft, 12 in concrete stem (no taper), toe 2 ft, heel 4 ft,
# footing 15 in thick → B = 2 + 1 + 4 = 7 ft. Level backfill, φ = 30°, γ = 120 pcf (Rankine
# Ka = 1/3), no soil over the toe, passive 300 pcf with nothing neglected, μ = 0.40.
WALL_A = {"H": 10, "t_bot": 12, "t_top": 12, "toe": 2, "heel": 4, "footing_t": 15, "pressure": "rankine", "phi": 30,
          "gamma": 120, "use_toe_soil": False, "passive": 300, "passive_neglect": 0, "mu": 0.4, "q_allow": 3000,
          "fc": 4000, "fy": 60000, "stem_bar": "#6", "stem_spacing": 12, "stem_cover": 2}


# ------------------------------------------------------------------ earth pressure coefficients
def test_rankine_level_backfill():
    # Ka = tan²(45 − φ/2): φ = 30° → 1/3; φ = 34° → tan²(28°) = 0.2827
    assert close(rw.rankine_ka(30), 1 / 3, 1e-6)
    assert close(rw.rankine_ka(34), 0.2827, 0.001)


def test_rankine_sloping_backfill():
    # φ = 30°, β = 15°: cosβ = 0.96593, √(cos²β − cos²φ) = √(0.93301 − 0.75) = 0.42780
    # Ka = 0.96593·(0.96593 − 0.42780)/(0.96593 + 0.42780) = 0.3729
    assert close(rw.rankine_ka(30, 15), 0.3729, 0.001)
    # β = φ: Ka = cos φ
    assert close(rw.rankine_ka(30, 30), math.cos(math.radians(30)), 1e-6)
    with pytest.raises(DesignError):
        rw.rankine_ka(30, 35)


def test_coulomb_matches_rankine_and_tables():
    assert close(rw.coulomb_ka(30, 0, 0), 1 / 3, 1e-6)          # δ = 0, level: same as Rankine
    assert close(rw.coulomb_ka(30, 20, 0), 0.2973, 0.002)       # tabulated (e.g. Das), φ = 30°, δ = 20°
    assert close(rw.coulomb_ka(36, 24, 0), 0.2350, 0.004)       # φ = 36°, δ = 2φ/3


def test_mononobe_okabe():
    # φ = 30°, δ = β = 0, kh = 0.2: θ = atan(0.2) = 11.31°
    # Kae = cos²(18.69°) / [cos²(11.31°)·cos(11.31°)... ] written out:
    #     = 0.89731 / (0.98058 · 0.98058 · (1 + √(0.5·0.32044/0.98058))²) = 0.89731/(0.96154·1.97180) = 0.4733
    assert close(rw.mononobe_okabe_kae(30, 0.2), 0.4733, 0.002)
    assert close(rw.mononobe_okabe_kae(30, 0.0), 1 / 3, 1e-6)    # no shaking → Coulomb/Rankine


def test_at_rest():
    assert close(rw.at_rest_k0(30), 0.5, 1e-9)                  # Jaky 1 − sin φ


# ------------------------------------------------------------------ stability by hand
def test_overturning_and_resisting_moments_wall_a():
    r = rw.analyze(WALL_A)
    # Pressure plane at the heel: Ha = 10 + 1.25 = 11.25 ft
    # Ph = ½·(1/3)·120·11.25² = 2531.25 lb at 11.25/3 = 3.75 ft → M_OT = 9492.2 ft-lb
    # Stem    150·1·10    = 1500.0 lb at 2.5 ft  →  3750.0
    # Footing 150·7·1.25  = 1312.5 lb at 3.5 ft  →  4593.75
    # Soil    120·4·10    = 4800.0 lb at 5.0 ft  → 24000.0
    # ΣV = 7612.5 lb, M_R = 32343.75 ft-lb, FS = 32343.75/9492.19 = 3.407
    rows = {x["name"]: x for x in r["stability"]["resisting"]}
    assert close(rows["Stem"]["F"], 1500) and close(rows["Stem"]["arm"], 2.5)
    assert close(rows["Footing"]["F"], 1312.5) and close(rows["Footing"]["M"], 4593.75)
    assert close(rows["Soil over heel"]["F"], 4800) and close(rows["Soil over heel"]["M"], 24000)
    ot = r["stability"]["overturning"][0]
    assert close(ot["F"], 2531.25) and close(ot["arm"], 3.75) and close(ot["M"], 9492.2)
    c = r["stability"]["cases"][0]
    assert c["name"] == "D + H"
    assert close(c["V"], 7612.5) and close(c["MR"], 32343.75) and close(c["MOT"], 9492.2)
    assert close(r["fs_ot"], 3.407, 0.002)
    # the check line compares M_OT with M_R/1.5
    k = chk(r, "Overturning")
    assert close(k["capacity"], 32343.75 / 1.5) and close(k["dcr"], 1.5 / 3.407, 0.002)


def test_sliding_wall_a_without_and_with_key():
    # Friction 0.40·7612.5 = 3045.0; passive on the 1.25 ft footing ½·300·1.25² = 234.4
    # FS = (3045.0 + 234.4)/2531.25 = 1.296  → fails 1.5
    r = rw.analyze(WALL_A)
    assert close(r["fs_sl"], 1.296, 0.002)
    assert not chk(r, "Sliding")["ok"]
    # 18 in deep × 12 in key: weight 150·1.5·1 = 225 lb → ΣV = 7837.5, friction 3135.0
    # passive to 1.25 + 1.5 = 2.75 ft: ½·300·2.75² = 1134.4 → FS = 4269.4/2531.25 = 1.687
    rk = rw.analyze(dict(WALL_A, key_depth=18, key_width=12))
    assert close(rk["fs_sl"], 1.687, 0.002)
    assert chk(rk, "Sliding")["ok"]
    c = rk["stability"]["cases"][0]
    assert close(c["friction"], 3135.0) and close(c["passive"], 1134.4)
    # key as plain concrete: 1.6 × passive on the key face, z = 1.25 → 2.75 ft
    # Vu = 1.6·½·300·(2.75² − 1.25²) = 1440 lb; Mu = 1.6·300·[(2.75³ − 1.25³)/3 − 1.25·(2.75² − 1.25²)/2] = 1215 ft-lb
    # φMn = 0.6·5·√4000·(12·10²/6)/12000 = 3.162 kip-ft (h reduced 2 in, ACI 14.5.1.7)
    key = rk["footing"]["key"]
    assert close(key["Vu"], 1.44) and close(key["Mu"], 1.215) and close(key["phiMn"], 3.162, 0.002)


def test_passive_neglects_top_of_soil():
    # soil 1 ft over the toe, 15 in footing, top 12 in neglected: Pp = ½·300·(2.25² − 1.0²) = 609.4 lb
    r = rw.analyze(dict(WALL_A, toe_soil=1.0, use_toe_soil=True, passive_neglect=12))
    assert close(r["pressure"]["passive"]["Pp"], 609.4, 0.001)


def test_bearing_inside_middle_third():
    # x̄ = (32343.75 − 9492.19)/7612.5 = 3.0019 ft; e = 3.5 − 3.0019 = 0.4981 ft (5.98 in) < B/6 = 1.167 ft
    # q = 7612.5/7·(1 ± 6·0.4981/7) = 1087.5·(1 ± 0.42699) → 1551.9 psf toe, 623.1 psf heel
    r = rw.analyze(WALL_A)
    assert r["kern"]
    assert close(r["q_toe"], 1551.9, 0.002) and close(r["q_heel"], 623.1, 0.003)
    assert close(r["e"], 5.98, 0.005)
    assert chk(r, "Soil bearing")["ok"]


def test_bearing_outside_middle_third():
    # H = 6 ft, toe 1 ft, heel 1.5 ft → B = 3.5 ft, Ha = 7.25 ft
    # Ph = ½·(1/3)·120·7.25² = 1051.25 lb at 2.4167 ft → M_OT = 2540.5
    # Stem 900·1.5 = 1350; footing 150·3.5·1.25 = 656.25·1.75 = 1148.4; soil 120·1.5·6 = 1080·2.75 = 2970
    # ΣV = 2636.25, M_R = 5468.4; x̄ = 2927.9/2636.25 = 1.1106 ft; e = 0.6394 ft > B/6 = 0.5833 ft
    # q_toe = 2ΣV/(3x̄) = 5272.5/3.3319 = 1582.4 psf over a contact length of 3.332 ft
    r = rw.analyze(dict(WALL_A, H=6, toe=1, heel=1.5))
    assert not r["kern"]
    assert close(r["q_toe"], 1582.4, 0.002) and r["q_heel"] == 0
    assert close(r["contact"], 3.332, 0.002)
    assert close(r["e"], 0.6394 * 12, 0.003)
    # asking for the resultant in the middle third turns this into a failed limit
    r2 = rw.analyze(dict(WALL_A, H=6, toe=1, heel=1.5, middle_third=True))
    assert not chk(r2, "Resultant within the middle third")["ok"]


def test_sloping_backfill_vertical_component_and_wedge():
    # φ = 30°, β = 15°, Ka = 0.3729. Heel 4 ft → rise 4·tan15° = 1.0718 ft, Ha = 10 + 1.0718 + 1.25 = 12.3218 ft
    # Pa = ½·0.3729·120·12.3218² = 3397.0 lb parallel to the slope
    # Ph = Pa·cos15° = 3281.3 lb, Pv = Pa·sin15° = 879.2 lb acting at x = B = 7 ft
    # wedge weight = 120·½·4·1.0718 = 257.2 lb at 7 − 4/3 = 5.667 ft
    r = rw.analyze(dict(WALL_A, beta=15))
    rows = {x["name"]: x for x in r["stability"]["resisting"]}
    assert close(r["geometry"]["Ha"], 12.3218, 0.0005)
    assert close(r["pressure"]["Ph"], 3281.3, 0.002) and close(r["pressure"]["Pv"], 879.2, 0.002)
    assert close(rows["Vertical component of earth pressure"]["arm"], 7.0)
    assert close(rows["Sloping backfill wedge"]["F"], 257.2, 0.002) and close(rows["Sloping backfill wedge"]["arm"], 5.667, 0.001)
    # excluding the vertical component lowers the resisting moment
    r0 = rw.analyze(dict(WALL_A, beta=15, use_pv=False))
    assert r0["fs_ot"] < r["fs_ot"] and "Vertical component of earth pressure" not in {x["name"] for x in r0["stability"]["resisting"]}


def test_surcharge_lateral_and_live_weight_cases():
    # q = 100 psf live: lateral = Ka·q·Ha = (1/3)·100·11.25 = 375 lb at 5.625 ft (in every case)
    # weight 100·4 = 400 lb at 5 ft only in the D + H + L case
    r = rw.analyze(dict(WALL_A, surcharge=100, surcharge_type="L"))
    ot = {x["name"]: x for x in r["stability"]["overturning"]}
    assert close(ot["Surcharge (lateral)"]["F"], 375) and close(ot["Surcharge (lateral)"]["arm"], 5.625)
    c = {x["name"]: x for x in r["stability"]["cases"]}
    assert close(c["D + H"]["V"], 7612.5) and close(c["D + H + L"]["V"], 8012.5)
    # FS overturning (D + H) = 32343.75/(9492.19 + 375·5.625) = 2.788
    assert close(c["D + H"]["fs_ot"], 2.788, 0.002)
    assert r["stability"]["governing"]["overturning"] == "D + H"


def test_seismic_increment_and_safety_factor():
    # ΔKae = 0.15: ΔPae = ½·0.15·120·11.25² = 1139.1 lb at 0.6·Ha = 6.75 ft; 0.7E for stability, FS ≥ 1.1
    # M_OT = 9492.19 + 0.7·1139.06·6.75 = 14874.3 → FS = 32343.75/14874.3 = 2.174
    r = rw.analyze(dict(WALL_A, seismic="kae", dkae=0.15))
    c = {x["name"]: x for x in r["stability"]["cases"]}["D + H + 0.7E"]
    assert c["fs_ot_req"] == 1.1 and close(c["fs_ot"], 2.174, 0.002)
    s = r["pressure"]["seismic"]
    assert close(s["P"], 1139.1, 0.001)
    # trapezoid with its centroid at 0.6·Ha: p_top = 4·p_bot and ½(p_top + p_bot)·Ha = P
    assert close(s["p_top"], 4 * s["p_bot"], 0.002) and close((s["p_top"] + s["p_bot"]) / 2 * 11.25, 1139.1, 0.002)
    # stem: Mu = 1.6·(40·10³/6) + 1.0·(½·0.15·120·10²)·(0.6·10) = 10666.7 + 5400 = 16066.7 ft-lb
    assert close(r["stem"]["sections"][0]["Mu"], 16.067, 0.002)


# ------------------------------------------------------------------ stem strength
def test_stem_base_moment_and_shear():
    # triangular pressure Ka·γ·H = 40·10 = 400 psf at the base
    # Mu = 1.6·40·10³/6 = 10 666.7 ft-lb = 10.667 kip-ft; Vu = 1.6·40·10²/2 = 3200 lb
    r = rw.analyze(WALL_A)
    s = r["stem"]["sections"][0]
    assert close(s["Mu"], 10.667, 0.001) and close(s["Vu"], 3.2, 0.001)
    assert s["M_combo"].endswith("1.6H")


def test_stem_phi_mn_and_phi_vc():
    # #6 @ 12: As = 0.44 in²/ft, d = 12 − 2 − 0.375 = 9.625 in, f'c = 4000 psi
    # a = 0.44·60/(0.85·4·12) = 0.6471 in; Mn = 0.44·60·(9.625 − 0.3235)/12 = 20.463 kip-ft
    # c = 0.6471/0.85 = 0.761 in; εt = 0.003·(9.625 − 0.761)/0.761 = 0.0349 → φ = 0.90; φMn = 18.417 kip-ft
    r = rw.analyze(WALL_A)
    s = r["stem"]["sections"][0]
    assert close(s["d"], 9.625) and close(s["phiMn"], 18.417, 0.001) and s["phi"] == 0.9
    # ρw = 0.44/(12·9.625) = 0.003810; λs = √(2/(1 + 9.625/10)) = 1.0095 → 1.0
    # Vc = 8·1.0·0.003810^(1/3)·√4000·12·9.625 = 8·0.15618·63.246·115.5 = 9127 lb; φVc = 0.75·9.127 = 6.845 kip
    assert close(s["phiVn"], 6.845, 0.002) and s["lam_s"] == 1.0


def test_concrete_helpers_phi_transition_and_size_effect():
    # heavily reinforced: As = 3.0 in², d = 9.625, f'c = 3000: a = 3·60/(0.85·3·12) = 5.882, c = 6.920
    # εt = 0.003·(9.625 − 6.920)/6.920 = 0.001173 < εty = 0.00207 → φ = 0.65
    f = rw.conc_flexure(3.0, 9.625, 3000, 60000)
    assert f["phi"] == 0.65
    # transition: As = 2.0: a = 3.922, c = 4.614, εt = 0.003258 → φ = 0.65 + 0.25·(0.003258 − 0.002069)/0.003 = 0.749
    assert close(rw.conc_flexure(2.0, 9.625, 3000, 60000)["phi"], 0.749, 0.003)
    # size effect: d = 30 in → λs = √(2/(1 + 3)) = 0.7071
    assert close(rw.conc_shear(1.0, 30, 4000)["lam_s"], 0.7071, 0.001)
    assert rw.conc_shear(1.0, 30, 4000, size_effect=False)["lam_s"] == 1.0
    # upper limit 5√f'c·b·d governs for heavy steel: ρ = 0.03 → 8·0.3107 = 2.49 < 5, so not here;
    # check the cap directly with ρ = 0.30: φVc = 0.75·5·√4000·12·10/1000 = 28.46 kip
    assert close(rw.conc_shear(36.0, 10, 4000)["phiVc"], 28.46, 0.001)


def test_stem_curtailment_section():
    # 4 ft above the footing: 6 ft of soil above. Mu = 1.6·40·6³/6 = 2304 ft-lb; Vu = 1.6·40·6²/2 = 1152 lb
    # bars above 4 ft: #5 @ 18 → As = 0.2067 in²/ft; d = 12 − 2 − 0.3125 = 9.6875
    # a = 0.2067·60/(0.85·4·12) = 0.3039; φMn = 0.9·0.2067·60·(9.6875 − 0.152)/12 = 8.868 kip-ft
    r = rw.analyze(dict(WALL_A, stem_sections=[{"height": 4, "bar": "#5", "spacing": 18}]))
    s = r["stem"]["sections"][1]
    assert close(s["Mu"], 2.304, 0.001) and close(s["Vu"], 1.152, 0.001)
    assert close(s["As"], 0.2067, 0.002) and close(s["phiMn"], 8.868, 0.002)
    # 0.2067 < 0.0018·12·12 = 0.2592 in²/ft: minimum steel fails at the curtailed section
    assert not chk(r, "Minimum vertical steel, 4 ft")["ok"]


def test_tapered_stem_weight_and_depth():
    # 8 in top, 16 in base, front face battered, back face vertical at x = 2 + 16/12 = 3.333 ft
    # area = 10·(8 + 16)/2/12 = 10 ft² → 1500 lb. Centroid from the back face of a trapezoid with
    # the back vertical: (a² + ab + b²)/(3(a + b)) = (64 + 128 + 256)/(3·24) = 6.222 in → x = 3.333 − 0.5185 = 2.815 ft
    r = rw.analyze(dict(WALL_A, t_top=8, t_bot=16))
    row = next(x for x in r["stability"]["resisting"] if x["name"] == "Stem")
    assert close(row["F"], 1500) and close(row["arm"], 2.815, 0.001)
    # at mid-height the stem is 12 in thick → d = 9.625 for #6
    r2 = rw.analyze(dict(WALL_A, t_top=8, t_bot=16, stem_sections=[{"height": 5, "bar": "#6", "spacing": 12}]))
    assert close(r2["stem"]["sections"][1]["d"], 9.625)


def test_axial_load_eccentricity_adds_stem_moment():
    # P_D = 2000 plf at 3 in toward the toe: M = 2000·0.25 = 500 ft-lb; 1.4D + 1.6H → 10666.7 + 700 = 11366.7
    r = rw.analyze(dict(WALL_A, axial_D=2000, axial_e=3))
    assert close(r["stem"]["sections"][0]["Mu"], 11.367, 0.001)
    row = next(x for x in r["stability"]["resisting"] if x["name"].startswith("Axial dead"))
    assert close(row["arm"], 2.5 - 0.25)


def test_wind_on_fence_above_wall():
    # 30 psf on a 6 ft fence: F = 180 lb at 10 + 3 = 13 ft above the stem base
    # Mu = 1.6·6666.7 + 1.0·180·13 = 13006.7 ft-lb (1.2D + W + 1.6H); Vu = 3200 + 180 = 3380 lb
    r = rw.analyze(dict(WALL_A, ext_height=6, ext_type="fence", wind_psf=30))
    s = r["stem"]["sections"][0]
    assert close(s["Mu"], 13.007, 0.001) and close(s["Vu"], 3.38, 0.001)
    # stability uses 0.6W at 13 + 1.25 = 14.25 ft above the base: M_OT = 9492.19 + 0.6·180·14.25 = 11031.2
    c = {x["name"]: x for x in r["stability"]["cases"]}["D + H + 0.6W"]
    assert close(c["MOT"], 11031.2, 0.001)


# ------------------------------------------------------------------ masonry stem
def test_cmu_flexure_and_shear_strength():
    # 8 in CMU (7.625 actual), solid grouted, #5 @ 16 centred: As = 0.31·12/16 = 0.2325 in²/ft, d = 3.8125 in
    # a = 0.2325·60000/(0.80·2000·12) = 0.7266 in; Mn = 0.2325·60·(3.8125 − 0.3633)/12 = 4.010 kip-ft; φMn = 3.609
    m = {"stem_material": "cmu", "cmu_t": 8, "fm": 2000, "grout": "solid", "stem_bar": "#5", "stem_spacing": 16,
         "H": 4, "pressure": "efp", "efp": 35, "toe": 1, "heel": 2, "footing_t": 12}
    r = rw.analyze(m)
    s = r["stem"]["sections"][0]
    assert close(s["d"], 3.8125) and close(s["a"], 0.7266, 0.001) and close(s["phiMn"], 3.609, 0.001)
    # Mu = 1.6·35·4³/6 = 597.3 ft-lb, Vu = 1.6·35·16/2 = 448 lb → Mu/(Vu·dv) = 7168/(448·7.625) = 2.1 → 1.0
    # Vnm = (4 − 1.75)·(12·3.8125)·√2000 = 2.25·45.75·44.72 = 4603 lb; φVn = 0.8·4.603 = 3.683 kip
    assert close(s["Mu"], 0.5973, 0.001) and close(s["phiVn"], 3.683, 0.001)
    # weight: solid grouted 8 in = 81 psf × 4 ft at x = 1 + 7.625/24
    row = next(x for x in r["stability"]["resisting"] if x["name"].startswith("Stem"))
    assert close(row["F"], 324) and close(row["arm"], 1 + 7.625 / 24, 0.001)
    # ρmax (9.3.3.2): As ≤ 0.64·2000·12·3.8125·(0.0025/(0.0025 + 1.5·0.002069))/60000 = 0.435 in²/ft
    assert close(s["As_max"], 0.435, 0.005)


def test_cmu_partial_grout_reduces_shear_and_limits_width():
    # bars at 48 in in a 8 in wall: compression width per bar = min(48, 6·8, 72) = 48 in → b = 12 in/ft
    # grouted-cell shear width 8 in per 48 in → Anv = 2·3.8125 = 7.625 in²/ft, γg = 0.75
    # φVn = 0.8·0.75·2.25·7.625·√2000/1000 = 0.460 kip
    m = {"stem_material": "cmu", "cmu_t": 8, "fm": 2000, "grout": "partial", "stem_bar": "#5", "stem_spacing": 48,
         "H": 4, "pressure": "efp", "efp": 35, "toe": 1, "heel": 2, "footing_t": 12}
    s = rw.analyze(m)["stem"]["sections"][0]
    assert close(s["beff"], 12.0) and close(s["phiVn"], 0.460, 0.003)
    with pytest.raises(DesignError):
        rw.analyze(dict(m, stem_spacing=12))                    # not on the 8 in cell module


# ------------------------------------------------------------------ footing strength
def test_toe_moment_from_soil_pressure():
    # Governing upward pressure on the toe of wall A is 1.6 × the service pressure:
    #   q_toe = 1.6·1551.85 = 2483.0 psf, q_heel = 1.6·623.15 = 997.0 psf, slope 212.27 psf/ft
    #   q at the stem face (x = 2 ft) = 2058.4 psf
    #   M = 2058.4·2²/2 + (2483.0 − 2058.4)·2²/3 − 0.9·(150·1.25)·2²/2 = 4116.8 + 566.1 − 337.5 = 4345.4 ft-lb
    # (1.4D + 1.6H gives 3949, 1.2D + 1.6H gives 3815 and 0.9D + 1.6H, partial contact, 3667 ft-lb)
    r = rw.analyze(WALL_A)
    t = r["footing"]["toe"]
    assert close(t["Mu"], 4.3454, 0.001) and t["M_combo"].startswith("1.6 × service")
    # shear at d = 15 − 3 − 0.3125 = 11.6875 in from the face → x = 2 − 0.974 = 1.026 ft
    # q(1.026) = 2483.0 − 212.27·1.026 = 2265.2; V = (2483.0 + 2265.2)/2·1.026 − 0.9·187.5·1.026 = 2262.7 lb
    assert close(t["d"], 11.6875) and close(t["Vu"], 2.2627, 0.002)


def test_factored_pressure_distribution_helper():
    # 1.2D + 1.6H on wall A: ΣV = 9135, M_R = 38812.5, M_OT = 15187.5 → x̄ = 2.5862, e = 0.9138 ft
    # q = 1305·(1 ± 0.78325) → 2327.1 / 282.9 psf
    b = rw._bearing(9135.0, 38812.5 - 15187.5, 7.0)
    assert close(b["q_toe"], 2327.1, 0.001) and close(b["q_heel"], 282.9, 0.002)
    # force and moment of that pressure over the toe (0 to 2 ft) about x = 2:
    # q(2) = 2327.1 − 2·292.04 = 1743.1 → F = 4070.2 lb, M = 1743.1·2 + 584.1·4/3 = 4265.0 ft-lb
    F, M = rw._seg_force(b["seg"], 0, 2, 2)
    assert close(F, 4070.2, 0.001) and close(M, 4265.0, 0.001)
    # resultant outside the base → not ok
    assert not rw._bearing(1000.0, -10.0, 7.0)["ok"]


def test_heel_moment_and_shear_downward_loads():
    # heel 4 ft: footing 187.5 psf + soil 120·10 = 1200 psf = 1387.5 psf; 1.4D governs
    # Mu = 1.4·1387.5·4²/2 = 15540 ft-lb; Vu at the stem face = 1.4·1387.5·4 = 7770 lb
    r = rw.analyze(WALL_A)
    h = r["footing"]["heel"]
    assert close(h["Mu"], 15.54, 0.001) and close(h["Vu"], 7.77, 0.001)
    # #5 @ 12 top, d = 15 − 2 − 0.3125 = 12.6875; a = 0.31·60/(0.85·4·12) = 0.4559; φMn = 0.9·0.31·60·(12.6875 − 0.228)/12 = 17.38
    assert close(h["phiMn"], 17.38, 0.001)
    # φVc with λs = 1 (13.2.6.2): ρ = 0.31/(12·12.6875) = 0.002036; 0.75·8·0.12675·63.246·152.25/1000 = 7.32 kip
    assert close(h["phiVn"], 7.32, 0.002)
    assert not chk(r, "Heel one-way shear")["ok"]
    # counting the upward soil pressure reduces the demand
    ru = rw.analyze(dict(WALL_A, heel_upward=True))
    assert ru["footing"]["heel"]["Mu"] < h["Mu"] and ru["footing"]["heel"]["Vu"] < h["Vu"]


def test_development_lengths():
    # hook, #5 in 3000 psi, spacing 12 in ≥ 6db: ψr = 1.0, ψc = 3000/15000 + 0.6 = 0.8
    # ldh = 60000·0.8/(55·√3000)·0.625^1.5 = 15.934·0.4941 = 7.87 in
    assert close(rw.ldh_hook(0.625, 3000, 60000, 12), 7.87, 0.002)
    # spacing 3 in < 6db → ψr = 1.6 → 12.60 in
    assert close(rw.ldh_hook(0.625, 3000, 60000, 3), 12.60, 0.002)
    # straight #5: 60000/(25·√3000)·0.625 = 27.4 in; #7: 60000/(20·√4000)·0.875 = 41.5 in; top bar ×1.3
    assert close(rw.ld_straight(0.625, 3000, 60000), 27.39, 0.002)
    assert close(rw.ld_straight(0.875, 4000, 60000), 41.50, 0.002)
    assert close(rw.ld_straight(0.625, 3000, 60000, top=True), 35.60, 0.002)
    # a 12 in footing cannot develop a #8 hook: ldh = 60000·0.8667/(55·63.25)·1.0 = 14.95 in > 15 − 3 = 12 in
    r = rw.analyze(dict(WALL_A, stem_bar="#8"))
    assert not chk(r, "Stem dowel hook")["ok"]


# ------------------------------------------------------------------ restrained (propped) wall
PROPPED = {"mode": "restrained", "H": 10, "pressure": "efp", "efp_rest": 60, "t_bot": 12, "t_top": 12, "front_bar": "#5",
           "toe": 2, "heel": 3, "footing_t": 14}


def test_propped_cantilever_fixed_base():
    # triangular load, w0 = 60·10 = 600 psf at the fixed base, zero at the propped top, L = 10 ft
    # R_top = w0·L/10 = 600 lb; R_base = 2·w0·L/5 = 2400 lb; M_base = w0·L²/15 = 4000 ft-lb
    # maximum span moment = w0·L²/33.54 = 1789 ft-lb at 0.447·L from the top (5.53 ft above the base)
    r = rw.analyze(dict(PROPPED, base_fixity="fixed"))
    rc = r["stem"]["reaction"]
    assert close(rc["service"]["H"], 600, 0.001) and close(rc["factored"], 960, 0.001)
    base, span, top = r["stem"]["sections"]
    assert close(base["Mu"], 1.6 * 4.0, 0.001) and close(base["Vu"], 1.6 * 2.4, 0.001)
    assert close(span["Mu"], 1.6 * 1.789, 0.003) and abs(span["y"] - 5.53) < 0.2 and span["face"] == "front"
    assert close(top["Vu"], 0.96, 0.001)


def test_propped_pinned_base():
    # simply supported: R_top = w0·L/6 = 1000 lb, R_base = w0·L/3 = 2000 lb
    # M_max = w0·L²/(9√3) = 0.06415·600·100 = 3849 ft-lb at L/√3 = 5.774 ft from the top (4.23 ft above the base)
    r = rw.analyze(dict(PROPPED, base_fixity="pinned"))
    assert close(r["stem"]["reaction"]["service"]["H"], 1000, 0.001)
    base, span, top = r["stem"]["sections"]
    assert base["Mu"] == 0 and close(base["Vu"], 1.6 * 2.0, 0.001)
    assert close(span["Mu"], 1.6 * 3.849, 0.002) and abs(span["y"] - 4.23) < 0.2
    # no fixed-base moment → no hook development check
    assert not any(c["name"].startswith("Stem dowel hook") for c in r["checks"])


def test_propped_uniform_load_reaction_closed_form():
    # uniform surcharge pressure only on a fixed-base propped stem: R_top = 3wL/8
    sl = rw._StemLoads()
    sl.add(0, 12, 100, 100, "H", "surcharge")
    assert close(sl.top_reaction("H", 12, "fixed"), 3 * 100 * 12 / 8, 1e-5)
    assert close(sl.top_reaction("H", 12, "pinned"), 100 * 12 / 2, 1e-9)
    V, M = sl.cantilever(0, "H")
    assert close(V, 1200) and close(M, 7200)


def test_restrained_wall_free_body_uses_top_reaction():
    # the prop reaction (600 lb at 10 + 14/12 ft) reduces the overturning moment and the sliding force
    r = rw.analyze(dict(PROPPED, base_fixity="fixed"))
    row = next(x for x in r["stability"]["overturning"] if x["name"].startswith("Top restraint"))
    assert close(row["F"], -600, 0.001) and close(row["arm"], 10 + 14 / 12, 0.001)
    # at-rest thrust on Ha = 11.167 ft: ½·60·11.167² = 3740.8 lb; sliding force = 3740.8 − 600 = 3140.8 lb
    assert close(r["stability"]["cases"][0]["H"], 3140.8, 0.001)
    # with a slab on grade at the base sliding is not a failure mode of the footing
    rs = rw.analyze(dict(PROPPED, slab_restraint=True))
    assert chk(rs, "Sliding resisted by the slab")["ok"]


# ------------------------------------------------------------------ adjacent loads
def test_line_load_resultant_navfac():
    # line load Q = 1000 plf at x = 0.3H (m ≤ 0.4): resultant ≈ 0.55·Q; at x = 0.6H: 0.64·Q/(m² + 1) = 470.6 lb
    for dist, P in ((3.0, 550.0), (6.0, 470.6)):
        r = rw.analyze(dict(WALL_A, adj_type="line", adj_load=1000, adj_dist=dist))
        row = next(x for x in r["stability"]["overturning"] if x["name"].startswith("Adjacent"))
        assert close(row["F"], P, 0.03)


# ------------------------------------------------------------------ design and output
@pytest.mark.parametrize("extra", [
    {},
    {"H": 6, "pressure": "rankine", "phi": 32, "beta": 10, "surcharge": 100},
    {"stem_material": "cmu", "cmu_t": 8, "H": 5, "toe_soil": 1},
    {"mode": "restrained", "H": 9, "slab_restraint": True, "axial_D": 1200, "axial_L": 600},
])
def test_design_options_pass_all_checks(extra):
    base = {"H": 8, "pressure": "efp", "efp": 35, "toe_soil": 1.0, "q_allow": 2000, "mu": 0.35, "passive": 250}
    model = dict(base, **extra)
    opts = rw.design(model, count=3)
    assert opts
    skip = {"B", "fs_ot", "fs_sl", "q_max", "max_dcr", "governing", "concrete"}
    for o in opts:
        r = rw.analyze(dict(model, **{k: v for k, v in o.items() if k not in skip}))
        assert r["ok"], [c["name"] for c in r["checks"] if not c["ok"]]
        assert r["fs_ot"] >= 1.5 and r["fs_sl"] >= 1.5 and r["max_dcr"] <= 1.0
        assert close(r["max_dcr"], o["max_dcr"], 0.002)


def test_result_is_json_safe_and_cited():
    import json
    r = rw.analyze(dict(WALL_A, surcharge=100, seismic="mo", kh=0.15, key_depth=12, ext_height=4, wind_psf=25,
                        adj_type="strip", adj_load=250, adj_dist=2, adj_width=4, axial_D=500, axial_L=300, axial_e=2))
    json.dumps(r, allow_nan=False)
    assert all(c["ref"] for c in r["checks"])
    assert r["governing"] and r["notes"] and r["steps"]
    assert {"resisting", "overturning", "cases", "governing"} <= set(r["stability"])
    assert len(r["stem"]["diagram"]["y"]) == len(r["stem"]["diagram"]["Mpos"])


def test_bad_input_messages():
    with pytest.raises(DesignError):
        rw.analyze({"H": "tall"})
    with pytest.raises(DesignError):
        rw.analyze({"t_top": 14, "t_bot": 12})
    with pytest.raises(DesignError):
        rw.analyze({"stem_bar": "#14"})
    with pytest.raises(DesignError):
        rw.analyze({"pressure": "rankine", "phi": 28, "beta": 30})
