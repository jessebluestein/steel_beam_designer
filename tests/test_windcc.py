"""ASCE 7-22 Chapter 30 Part 1 components and cladding against hand values."""
import math

import pytest

from steeldesign import wind, windcc
from steeldesign.common import DesignError

BASE = dict(V=115, exposure="C", Kzt=1.0, Kd=0.85, elevation=0, h=20, B=60, L=100, roof="flat", enclosure="enclosed")


def comp(r, name):
    return next(c for c in r["components"] if c["name"] == name)


def test_defaults_run():
    r = windcc.analyze({})
    assert r["ok"] and len(r["components"]) == 5 and r["steps"] and r["notes"]


def test_velocity_pressure_matches_mwfrs_functions():
    r = windcc.analyze(BASE)
    # Kh = 2.41 (20/2460)^(2/9.8) = 0.902; qh = 0.00256 x 0.902 x 115^2 = 30.56 psf (no Kd in qh)
    Kh = 2.41 * (20 / 2460) ** (2 / 9.8)
    assert r["Kh"] == pytest.approx(Kh) == pytest.approx(wind.kz(20, "C"))
    assert r["qh"] == pytest.approx(0.00256 * Kh * 115 ** 2) and r["qh"] == pytest.approx(30.56, abs=0.01)
    assert r["qhKd"] == pytest.approx(0.85 * r["qh"])
    # elevation 5000 ft: Ke = e^(-0.181) = 0.834
    assert windcc.analyze({**BASE, "elevation": 5000})["qh"] == pytest.approx(r["qh"] * math.exp(-0.181))


def test_zone_width():
    # 60 ft least dimension, h 20: min(6, 8) = 6 >= max(2.4, 3)
    assert windcc.zone_width(60, 20) == 6
    # tall narrow: min(0.1 x 30, 0.4 x 50) = 3; 0.4h governs: min(20, 0.4 x 15) = 6
    assert windcc.zone_width(30, 50) == 3 and windcc.zone_width(200, 15) == pytest.approx(8.0)   # 4% of 200 = 8 > 6
    assert windcc.zone_width(20, 30) == 3                                                         # 3 ft minimum
    # exception: flat roof, least dimension over 300 ft, a limited to 0.8h: 4% x 400 = 16 > 0.8 x 15 = 12
    assert windcc.zone_width(400, 15, 5) == pytest.approx(12.0) and windcc.zone_width(400, 15, 15) == pytest.approx(16.0)
    r = windcc.analyze(BASE)
    assert r["a"] == 6 and r["edge_06h"] == pytest.approx(12) and r["corner_02h"] == pytest.approx(4)


def test_gcp_log_interpolation():
    pts = [(10, -1.7), (500, -1.0)]
    assert windcc.gcp(pts, 5) == -1.7 and windcc.gcp(pts, 10) == -1.7 and windcc.gcp(pts, 2000) == -1.0
    # A = 100: -1.7 + 0.7 x log(10)/log(50) = -1.7 + 0.7 x 0.5886 = -1.288
    assert windcc.gcp(pts, 100) == pytest.approx(-1.288, abs=0.001)
    # geometric mean of the end areas gives the average coefficient
    assert windcc.gcp(pts, math.sqrt(5000)) == pytest.approx(-1.35)


def test_effective_area():
    assert windcc.effective_area(dict(area=25), "x")[0] == 25
    # 30 ft span at 5 ft spacing: width taken as 30/3 = 10, A = 300; 10 ft span at 8 ft: A = 80
    assert windcc.effective_area(dict(span=30, width=5), "x")[0] == pytest.approx(300)
    assert windcc.effective_area(dict(span=10, width=8), "x")[0] == pytest.approx(80)
    assert windcc.effective_area(dict(span=12), "x")[0] == pytest.approx(48)
    with pytest.raises(DesignError):
        windcc.effective_area({}, "x")


def test_flat_roof_pressures():
    r = windcc.analyze({**BASE, "components": [dict(name="c3", zone="3", area=10), dict(name="c1", zone="1", area=100),
                                               dict(name="i", zone="1'", area=50), dict(name="big", zone="1'", area=1000)]})
    q = r["qhKd"]
    c = comp(r, "c3")
    # zone 3 at 10 sf: GCp -3.2; p = qhKd (-3.2 - 0.18) = 25.98 x -3.38 = -87.8 psf
    assert c["GCp_neg"] == -3.2 and c["p_neg"] == pytest.approx(q * -3.38) and c["p_neg"] == pytest.approx(-87.8, abs=0.1)
    # positive 0.3 + 0.18 = 0.48 x 25.98 = 12.5 psf, raised to the 16 psf minimum; ASD = 0.6 x
    assert c["p_pos_calc"] == pytest.approx(q * 0.48) and c["p_pos"] == 16.0 and c["p_pos_asd"] == pytest.approx(9.6)
    assert c["p_neg_asd"] == pytest.approx(0.6 * c["p_neg"])
    assert comp(r, "c1")["GCp_neg"] == pytest.approx(-1.288, abs=0.001) and comp(r, "c1")["GCp_pos"] == pytest.approx(0.2)
    assert comp(r, "i")["GCp_neg"] == -0.9 and comp(r, "big")["GCp_neg"] == -0.4
    # 1' at 1000 sf: 25.98 x (-0.4 - 0.18) = -15.07, raised to -16
    assert comp(r, "big")["p_neg"] == -16.0


def test_walls_and_reduction():
    rows = [dict(name="w4", zone="4", area=10), dict(name="w5", zone="5", area=10), dict(name="w5b", zone="5", area=500)]
    r = windcc.analyze({**BASE, "components": rows})
    # flat roof: wall values x 0.9 -> +0.9, -0.99, -1.26; at 500 sf +0.63, -0.72
    assert comp(r, "w4")["GCp_pos"] == pytest.approx(0.9) and comp(r, "w4")["GCp_neg"] == pytest.approx(-0.99)
    assert comp(r, "w5")["GCp_neg"] == pytest.approx(-1.26)
    assert comp(r, "w5b")["GCp_pos"] == pytest.approx(0.63) and comp(r, "w5b")["GCp_neg"] == pytest.approx(-0.72)
    assert comp(r, "w5")["p_neg"] == pytest.approx(r["qhKd"] * (-1.26 - 0.18))
    # 18 degree gable: no reduction
    g = windcc.analyze({**BASE, "roof": "gable", "roof_angle": 18, "components": rows})
    assert comp(g, "w5")["GCp_neg"] == pytest.approx(-1.4) and comp(g, "w4")["GCp_pos"] == pytest.approx(1.0)
    # partially enclosed: GCpi 0.55
    p = windcc.analyze({**BASE, "enclosure": "partially_enclosed", "components": rows})
    assert comp(p, "w4")["p_pos"] == pytest.approx(p["qhKd"] * (0.9 + 0.55))


def test_gable_figures_and_flags():
    rows = [dict(name="z1", zone="1", area=10), dict(name="z2", zone="2", area=10), dict(name="z3", zone="3", area=10),
            dict(name="z3b", zone="3", area=1000), dict(name="i", zone="1'", area=10)]
    for ang, fig, vals in ((5, "2A", (-1.7, -2.3, -3.2, -1.4)), (18, "2B", (-2.0, -2.7, -3.6, -1.8)),
                           (25, "2C", (-1.5, -2.5, -3.0, -1.4)), (40, "2D", (-1.8, -2.0, -2.5, -1.0))):
        r = windcc.analyze({**BASE, "roof": "gable", "roof_angle": ang, "components": rows})
        assert r["figure"] == fig
        assert tuple(comp(r, n)["GCp_neg"] for n in ("z1", "z2", "z3", "z3b")) == pytest.approx(vals)
        # the 7-22 steep gable tables are flagged until checked against the standard
        assert r["figure_verified"] == (fig == "2A")
        assert any("UNVERIFIED" in n for n in r["notes"]) == (fig != "2A")
        if fig != "2A":
            assert comp(r, "i")["GCp_neg"] == comp(r, "z1")["GCp_neg"] and comp(r, "i")["remarks"]
    # boundaries: 7 deg uses 2A, 20 deg uses 2B, 27 deg uses 2C
    assert [windcc.roof_figure(a) for a in (0, 7, 7.1, 20, 20.1, 27, 27.1, 45)] == ["2A", "2A", "2B", "2B", "2C", "2C", "2D", "2D"]
    # zone 2 of Fig. 2B at 100 sf: -2.7 + 1.7 x log(10)/log(20) = -1.393
    r = windcc.analyze({**BASE, "roof": "gable", "roof_angle": 18, "components": [dict(name="p", zone="2", area=100)]})
    assert comp(r, "p")["GCp_neg"] == pytest.approx(-2.7 + 1.7 / math.log10(20), abs=1e-6)


def test_parapet_rule():
    rows = [dict(name="z2", zone="2", area=10), dict(name="z3", zone="3", area=10)]
    r = windcc.analyze({**BASE, "parapet": True, "components": rows})
    # zone 3 suction as zone 2; positive values from the walls (x 0.9 for a flat roof)
    assert comp(r, "z3")["GCp_neg"] == -2.3 and comp(r, "z3")["GCp_pos"] == pytest.approx(0.9) and comp(r, "z2")["GCp_pos"] == pytest.approx(0.9)


def test_zone_table_and_bad_input():
    r = windcc.analyze(BASE)
    assert [z["zone"] for z in r["zone_table"]] == ["1'", "1", "2", "3", "4", "5"] and len(r["zone_table"][0]["values"]) == 7
    assert all(abs(v["p_neg"]) >= 16 and v["p_pos"] >= 16 for z in r["zone_table"] for v in z["values"])
    for bad in ({**BASE, "h": 75}, {**BASE, "enclosure": "open"}, {**BASE, "roof": "gable", "roof_angle": 50}, {**BASE, "exposure": "A"},
                {**BASE, "components": [dict(zone="7", area=10)]}, {**BASE, "components": [dict(zone="1")]}, {**BASE, "roof": "hip"}):
        with pytest.raises(DesignError):
            windcc.analyze(bad)
