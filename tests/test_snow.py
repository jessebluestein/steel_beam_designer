"""ASCE 7-22 Chapter 7 snow loads against hand values."""
import math

import pytest

from steeldesign import snow
from steeldesign.common import DesignError


def hd(pg, lu, W2):
    g = min(0.13 * pg + 14, 30)
    return 1.5 * math.sqrt(pg ** 0.74 * lu ** 0.70 * W2 ** 1.7 / g)


def test_defaults_run():
    r = snow.analyze({})
    assert r["ok"] and r["steps"] and r["notes"] and r["checks"] == []


def test_flat_roof_and_minimum():
    # pg 40, terrain C partially exposed Ce 1.0, Ct 1.0: pf = 0.7 x 1.0 x 1.0 x 40 = 28 psf
    r = snow.analyze(dict(pg=40, roof="flat", risk="II"))
    assert r["pf"] == pytest.approx(28.0) and r["Cs"] == 1.0 and r["ps"] == pytest.approx(28.0)
    # Risk Category II: pm,max = 30; pg = 40 > 30 so pm = 30, which governs over 28
    assert r["pm"] == 30.0 and r["design_uniform"] == 30.0 and r["governs"] == "minimum pm"
    assert r["design_uniform_asd"] == pytest.approx(21.0)          # 0.7 S
    # density 0.13 x 40 + 14 = 19.2 pcf, hb = 28 / 19.2 = 1.458 ft
    assert r["gamma"] == pytest.approx(19.2) and r["hb"] == pytest.approx(28 / 19.2)
    # pm by risk category where pg exceeds the cap, and pm = pg below it
    assert [snow.analyze(dict(pg=60, roof="flat", risk=k))["pm"] for k in ("I", "II", "III", "IV")] == [25, 30, 35, 40]
    assert snow.analyze(dict(pg=18, roof="flat"))["pm"] == 18


def test_exposure_thermal_tables():
    # terrain B sheltered 1.2, unheated 1.2: pf = 0.7 x 1.2 x 1.2 x 50 = 50.4
    r = snow.analyze(dict(pg=50, terrain="B", roof_exposure="sheltered", thermal="unheated", roof="flat"))
    assert r["Ce"] == 1.2 and r["Ct"] == 1.2 and r["pf"] == pytest.approx(50.4)
    assert snow.analyze(dict(terrain="D", roof_exposure="full"))["Ce"] == 0.8
    with pytest.raises(DesignError):
        snow.analyze(dict(terrain="above_treeline", roof_exposure="sheltered"))
    # Table 7.3-3: R 30 at pg 40 is 1.13; R 25 at pg 25 is midway between (1.11+1.05)/2 = 1.08 and (1.17+1.14)/2 = 1.155
    assert snow.ct_unventilated(30, 40) == pytest.approx(1.13)
    assert snow.ct_unventilated(25, 25) == pytest.approx((1.08 + 1.155) / 2)
    assert snow.ct_unventilated(60, 40) == 1.2
    # density capped at 30 pcf: 0.13 x 150 + 14 = 33.5
    assert snow.density(150) == 30.0


def test_slope_factor():
    # Fig. 7.4-1(a), Ct <= 1.1: other surfaces 1.0 to 30 deg then linear to 0 at 70; slippery from 5 deg
    assert snow.slope_factor(30, 1.0) == 1.0
    assert snow.slope_factor(50, 1.0) == pytest.approx(1 - 20 / 40)
    assert snow.slope_factor(18.43, 1.0, True) == pytest.approx(1 - (18.43 - 5) / 65)
    # (b) 1.1 < Ct < 1.2: 37.5 and 10 deg; (c) Ct >= 1.2: 45 and 15 deg
    assert snow.slope_factor(45, 1.15) == pytest.approx(1 - 7.5 / 32.5)
    assert snow.slope_factor(40, 1.15, True) == pytest.approx(1 - 30 / 60)
    assert snow.slope_factor(45, 1.2) == 1.0 and snow.slope_factor(42.5, 1.2, True) == pytest.approx(0.5)
    assert snow.slope_factor(75, 1.0) == 0.0
    r = snow.analyze(dict(pg=40, roof="monoslope", slope=50))
    assert r["ps"] == pytest.approx(0.5 * 28) and r["pm"] == 0 and not r["low_slope"]


def test_rain_on_snow():
    # pg 20 <= pm,max 30 and flat roof (0 deg < W/50): 8 psf added to pf = 14 -> 22, above pm = 20
    r = snow.analyze(dict(pg=20, roof="flat", W=30))
    assert r["rain_on_snow"] == 8 and r["balanced"] == pytest.approx(22.0) and r["design_uniform"] == pytest.approx(22.0)
    # slope 2 deg, W = 60: W/50 = 1.2 deg, slope is steeper so no surcharge; W = 120 gives 2.4 deg so it applies
    assert snow.analyze(dict(pg=20, roof="monoslope", slope=2, W=60))["rain_on_snow"] == 0
    assert snow.analyze(dict(pg=20, roof="monoslope", slope=2, W=120))["rain_on_snow"] == 8
    assert snow.analyze(dict(pg=40, roof="flat"))["rain_on_snow"] == 0


def test_drift_height_formula():
    # 40^0.74 = 15.33, 100^0.70 = 25.12, 0.45^1.7 = 0.2574, gamma 19.2: 1.5 sqrt(15.33 x 25.12 x 0.2574 / 19.2) = 3.41 ft
    assert snow.drift_height(40, 100, 0.45) == pytest.approx(3.41, abs=0.01)
    assert snow.drift_height(40, 100, 0.45) == pytest.approx(hd(40, 100, 0.45))


def test_unbalanced_gable():
    # 4 on 12 (18.43 deg), W = 30: S = 3, hd(lu = 30)
    r = snow.analyze(dict(pg=40, roof="gable", slope=math.degrees(math.atan(4 / 12)), W=30))
    u, h30 = r["unbalanced"], hd(40, 30, 0.45)
    assert u["case"] == "general" and u["S"] == pytest.approx(3.0)
    assert u["windward"] == pytest.approx(0.3 * 28) and u["leeward"] == pytest.approx(28)
    assert u["surcharge"] == pytest.approx(h30 * 19.2 / math.sqrt(3))
    assert u["width"] == pytest.approx(8 * h30 * math.sqrt(3) / 3)
    # W <= 20 ft with simple rafters: pg on the leeward side, windward unloaded
    u = snow.analyze(dict(pg=40, roof="gable", slope=18.43, W=18))["unbalanced"]
    assert u["case"] == "simple" and u["leeward"] == 40 and u["windward"] == 0
    assert snow.analyze(dict(pg=40, roof="gable", slope=18.43, W=18, simple_rafters=False))["unbalanced"]["case"] == "general"
    # outside 1/2 on 12 to 7 on 12
    assert not snow.analyze(dict(roof="gable", slope=1.0))["unbalanced"]["required"]
    assert not snow.analyze(dict(roof="gable", slope=35))["unbalanced"]["required"]
    assert snow.analyze(dict(roof="flat"))["unbalanced"] is None


def test_step_drift_leeward_governs():
    r = snow.analyze(dict(pg=40, roof="flat", drifts=[dict(type="step", name="A", h=10, lu=100, lu2=50)]))
    d = r["drifts"][0]
    hb = 28 / 19.2
    assert d["hc"] == pytest.approx(10 - hb) and d["required"] and d["governing"] == "Leeward"
    lee, wind = d["cases"]
    # leeward: hd = 3.41 ft < hc, w = 4 hd, pd = hd x 19.2
    assert lee["hd"] == pytest.approx(hd(40, 100, 0.45)) and lee["w"] == pytest.approx(4 * lee["hd"])
    assert d["pd"] == pytest.approx(lee["hd"] * 19.2) and d["p_peak"] == pytest.approx(28 + d["pd"])
    # windward: 0.75 hd(lu = 50), width 8 x that height
    assert wind["hd"] == pytest.approx(0.75 * hd(40, 50, 0.45)) and wind["w"] == pytest.approx(8 * wind["hd"])
    assert d["load_plf"] == pytest.approx(0.5 * d["pd"] * d["w"])


def test_step_drift_capped_truncated_and_limits():
    # h = 4 ft, pg 25: pf = 17.5, gamma 17.25, hb = 1.014, hc = 2.986; leeward hd(200) = 3.93 > hc
    r = snow.analyze(dict(pg=25, roof="flat", drifts=[dict(type="step", h=4, lu=200, lu2=30, width=12)]))
    d = r["drifts"][0]
    g = 0.13 * 25 + 14
    hc, h0 = 4 - 17.5 / g, hd(25, 200, 0.45)
    lee = d["cases"][0]
    assert lee["capped"] and lee["hd"] == pytest.approx(hc)
    assert lee["w"] == pytest.approx(min(4 * h0 ** 2 / hc, 8 * hc))
    assert d["pd"] == pytest.approx(hc * g)
    # truncated at 12 ft: surcharge at the edge = pd (1 - 12 / w), trapezoid load
    assert d["w_used"] == 12 and d["pd_end"] == pytest.approx(d["pd"] * (1 - 12 / lee["w"]))
    assert d["load_plf"] == pytest.approx((d["pd"] + d["pd_end"]) / 2 * 12)
    # leeward hd limited to 60% of the lower roof length: 0.6 x 4 = 2.4 ft
    d = snow.analyze(dict(pg=40, roof="flat", drifts=[dict(type="step", h=10, lu=300, lu2=4)]))["drifts"][0]
    assert d["cases"][0]["hd"] == pytest.approx(2.4)
    # hc / hb < 0.2: h = 1.6 ft with hb = 1.458 gives hc/hb = 0.097, no drift
    d = snow.analyze(dict(pg=40, roof="flat", drifts=[dict(type="step", h=1.6, lu=100, lu2=50)]))["drifts"][0]
    assert not d["required"] and d["pd"] == 0
    d = snow.analyze(dict(pg=40, roof="flat", drifts=[dict(type="step", h=1.0, lu=100)]))["drifts"][0]
    assert not d["required"]


def test_parapet_and_projection():
    r = snow.analyze(dict(pg=40, roof="flat", drifts=[
        dict(type="parapet", h=6, lu=80), dict(type="projection", h=6, lu=30, lu2=60, side=20),
        dict(type="projection", h=6, lu=30, lu2=60, side=10)]))
    p, q, s = r["drifts"]
    # parapet: 0.75 hd(80), not capped (hc = 4.54 ft), width 8 x height
    assert p["hd"] == pytest.approx(0.75 * hd(40, 80, 0.45)) and p["w"] == pytest.approx(8 * p["hd"])
    assert p["pd"] == pytest.approx(p["hd"] * 19.2)
    # projection uses the longer of the two fetches; sides under 15 ft need no drift
    assert q["hd"] == pytest.approx(0.75 * hd(40, 60, 0.45))
    assert not s["required"] and "15 ft" in s["reason"]


def test_sliding():
    # pf = 28, upper roof W = 20 at 4 on 12: 0.4 x 28 x 20 = 224 plf over 15 ft = 14.93 psf
    r = snow.analyze(dict(pg=40, roof="flat", sliding=dict(enabled=True, W=20, slope=18.43, width=15)))
    s = r["sliding"]
    assert s["required"] and s["total_plf"] == pytest.approx(224) and s["p"] == pytest.approx(224 / 15)
    assert s["p_total"] == pytest.approx(28 + 224 / 15)
    # lower roof 10 ft wide: same intensity, 224 x 10/15 lands on it
    s = snow.analyze(dict(pg=40, roof="flat", sliding=dict(enabled=True, W=20, slope=18.43, width=10)))["sliding"]
    assert s["on_roof_plf"] == pytest.approx(224 * 10 / 15) and s["length"] == 10
    # non-slippery upper roof at 1 on 12 (4.76 deg) is below 2 on 12; slippery at 1 on 12 exceeds 1/4 on 12
    assert not snow.analyze(dict(sliding=dict(enabled=True, slope=4.76)))["sliding"]["required"]
    assert snow.analyze(dict(sliding=dict(enabled=True, slope=4.76, slippery=True)))["sliding"]["required"]
    assert snow.analyze({})["sliding"] is None


def test_bad_input():
    for bad in (dict(risk="V"), dict(pg="x"), dict(roof="dome"), dict(thermal="hot"), dict(drifts=[dict(type="step")]),
                dict(drifts=[dict(type="step", h=10)]), dict(drifts=[dict(type="wall", h=3, lu=10)])):
        with pytest.raises(DesignError):
            snow.analyze(bad)
