"""Rebar development and splice lengths against hand arithmetic (ACI 318-19 Chapter 25)."""
import math

import pytest

from steeldesign import rebardev as rd
from steeldesign.common import DesignError

SQ = math.sqrt(4000)          # 63.246 psi


def row(r, size):
    return next(x for x in r["rows"] if x["size"] == size)


def test_simplified_table_no5_and_no9():
    # #5 (≤ #6), good case: 60000 / (25 × 63.246) = 37.95 db → 37.95 × 0.625 = 23.72 in
    assert rd.ld_simplified(0.625, 4000, 60) == pytest.approx(60000 / (25 * SQ) * 0.625)
    assert rd.ld_simplified(0.625, 4000, 60) == pytest.approx(23.72, abs=0.01)
    # top bar × 1.3 = 30.83 in
    assert rd.ld_simplified(0.625, 4000, 60, psi_t=1.3) == pytest.approx(30.83, abs=0.01)
    # other cases: 3 × 60000 / (50 × 63.246) = 56.92 db → 35.58 in
    assert rd.ld_simplified(0.625, 4000, 60, good=False) == pytest.approx(35.58, abs=0.01)
    # #9 (≥ #7), good case: 60000 / (20 × 63.246) = 47.43 db → 47.43 × 1.128 = 53.51 in
    assert rd.ld_simplified(1.128, 4000, 60) == pytest.approx(53.51, abs=0.01)
    # other cases: 3 × 60000 / (40 × 63.246) = 71.15 db → 80.26 in
    assert rd.ld_simplified(1.128, 4000, 60, good=False) == pytest.approx(80.26, abs=0.01)
    # 12 in minimum: #3 gives 14.23 in, but a #3 in 8000 psi concrete gives 10.06 → 12
    assert rd.ld_simplified(0.375, 8000, 60) == 12.0


def test_detailed_equation_no5_and_no9():
    # #5, cover 1.5 in, spacing 6 in: cb = min(1.5 + 0.3125, 3) = 1.8125; cb/db = 2.9 → 2.5
    # ld = (3/40)(60000/63.246)(1.0 × 1.0 × 0.8 × 1.0 / 2.5) × 0.625 = 71.15 × 0.32 × 0.625 = 14.23 in
    assert rd.ld_detailed(0.625, 4000, 60, 1.8125) == pytest.approx(14.23, abs=0.01)
    # #9: cb = min(1.5 + 0.564, 3) = 2.064; cb/db = 1.830
    # ld = 71.15 × (1.0 / 1.830) × 1.128 = 43.86 in
    cb = 1.5 + 0.564
    assert rd.ld_detailed(1.128, 4000, 60, cb) == pytest.approx(0.075 * 60000 / SQ / (cb / 1.128) * 1.128)
    assert rd.ld_detailed(1.128, 4000, 60, cb) == pytest.approx(43.86, abs=0.01)
    # with Ktr = 40 × 0.22 / (8 × 3) = 0.3667: (2.064 + 0.3667)/1.128 = 2.155 → 37.25 in
    assert rd.ld_detailed(1.128, 4000, 60, cb, Ktr=40 * 0.22 / 24) == pytest.approx(71.151 * 1.128 / 2.1548, abs=0.02)
    r = rd.analyze(dict(fc=4000, fy=60, cover=1.5, spacing=6))
    assert row(r, "#5")["ld_detail_other"] == pytest.approx(14.23, abs=0.01) and row(r, "#5")["conf"] == 2.5
    assert row(r, "#9")["ld_detail_other"] == pytest.approx(43.86, abs=0.01) and row(r, "#9")["cb"] == pytest.approx(2.064)
    assert row(r, "#9")["ld_detail_top"] == pytest.approx(1.3 * 43.86, abs=0.02)
    assert row(r, "#9")["ld_simple_other"] == pytest.approx(53.51, abs=0.01) and row(r, "#9")["good"]
    r2 = rd.analyze(dict(cover=1.5, spacing=6, Atr=0.22, s_tr=8, n_tr=3))
    assert r2["factors"]["Ktr"] == pytest.approx(0.3667, abs=1e-4)
    assert row(r2, "#9")["ld_detail_other"] == pytest.approx(37.25, abs=0.02)


def test_factors_and_caps():
    # epoxy with cover < 3db: ψe = 1.5; top bar 1.3 × 1.5 = 1.95 → capped at 1.7
    assert rd.psi_e_tension("epoxy", 1.5, 5.0, 1.128) == 1.5 and rd.psi_e_tension("epoxy", 4.0, 8.0, 1.128) == 1.2
    assert rd.psi_e_tension("none", 1.5, 5.0, 1.128) == 1.0
    base = rd.ld_simplified(1.128, 4000, 60)
    assert rd.ld_simplified(1.128, 4000, 60, psi_t=1.3, psi_e=1.5) == pytest.approx(1.7 * base)
    # grade factor: 1.0 / 1.15 / 1.3 and lightweight 1/0.75
    assert rd.psi_g(60) == 1.0 and rd.psi_g(80) == 1.15 and rd.psi_g(100) == 1.3
    assert rd.ld_simplified(1.128, 4000, 80) == pytest.approx(base * 80 / 60 * 1.15)
    assert rd.ld_simplified(1.128, 4000, 60, lam=0.75) == pytest.approx(base / 0.75)
    # √f'c limited to 100 psi: 12,000 psi behaves as 10,000 psi
    assert rd.ld_simplified(1.128, 12000, 60) == pytest.approx(rd.ld_simplified(1.128, 10000, 60))


def test_tension_lap_splices():
    r = rd.analyze(dict(fc=4000, fy=60, cover=1.5, spacing=6))
    n9, n5, n3 = row(r, "#9"), row(r, "#5"), row(r, "#3")
    # Class B = 1.3 × 43.86 = 57.02 in, Class A = 43.86 in
    assert n9["lap_a_other"] == pytest.approx(43.86, abs=0.01) and n9["lap_b_other"] == pytest.approx(57.02, abs=0.02)
    assert n9["lap_b_top"] == pytest.approx(1.3 * 1.3 * 43.86, abs=0.03)
    assert n5["lap_b_other"] == pytest.approx(1.3 * 14.23, abs=0.01)
    # #3: ld = 71.15 × 0.32 × 0.375 = 8.54 in before the 12 in minimum → Class B = max(11.10, 12) = 12
    assert n3["ld_detail_other"] == 12.0 and n3["lap_b_other"] == 12.0
    # top #3: 1.3 × 1.3 × 8.538 = 14.43 in (1.3 applied to ld without the minimum)
    assert n3["lap_b_top"] == pytest.approx(14.43, abs=0.01)
    # simplified basis
    rs = rd.analyze(dict(cover=1.5, spacing=6, splice_basis="simplified"))
    assert row(rs, "#9")["lap_b_other"] == pytest.approx(1.3 * 53.51, abs=0.02)
    # #14 and #18 cannot be lap spliced
    assert row(r, "#14")["lap_b_other"] is None and row(r, "#18")["lap_c"] is None and row(r, "#14")["ld_detail_other"] > 0


def test_compression_development_and_lap():
    # #9: max(60000/(50 × 63.246) = 18.97 db, 0.0003 × 60000 = 18 db) → 18.97 × 1.128 = 21.40 in
    assert rd.ldc(1.128, 4000, 60) == pytest.approx(21.40, abs=0.01)
    # #5: 18.97 × 0.625 = 11.86 in; with ψr = 0.75: 8.89 in
    assert rd.ldc(0.625, 4000, 60) == pytest.approx(11.86, abs=0.01) and rd.ldc(0.625, 4000, 60, psi_r=0.75) == pytest.approx(8.89, abs=0.01)
    # high strength concrete: 0.0003 fy db governs, 18 × 1.128 = 20.30 in; 8 in minimum for a #3
    assert rd.ldc(1.128, 8000, 60) == pytest.approx(20.30, abs=0.01) and rd.ldc(0.375, 8000, 60) == 8.0
    # compression lap: 0.0005 × 60000 = 30 db → #9 33.84 in, #5 18.75 in; #3 11.25 → 12 in
    assert rd.lap_compression(1.128, 4000, 60) == pytest.approx(33.84) and rd.lap_compression(0.625, 4000, 60) == pytest.approx(18.75)
    assert rd.lap_compression(0.375, 4000, 60) == 12.0
    # Grade 80: (0.0009 × 80000 − 24) = 48 db; f'c < 3000 psi adds one third
    assert rd.lap_compression(1.128, 4000, 80) == pytest.approx(48 * 1.128)
    assert rd.lap_compression(1.128, 2500, 60) == pytest.approx(33.84 * 4 / 3)


def test_standard_hook_318_19():
    # ψc = 4000/15000 + 0.6 = 0.8667
    assert rd.psi_c(4000) == pytest.approx(0.86667, abs=1e-5) and rd.psi_c(6000) == 1.0
    # #5, ψr = 1.6, ψo = 1.25: 60000 × 1.6 × 1.25 × 0.8667 / (55 × 63.246) × 0.625^1.5
    #   = 29.898 × 0.49411 = 14.77 in
    assert rd.ldh(0.625, 4000, 60) == pytest.approx(60000 * 1.6 * 1.25 * (4000 / 15000 + 0.6) / (55 * SQ) * 0.625 ** 1.5)
    assert rd.ldh(0.625, 4000, 60) == pytest.approx(14.77, abs=0.01)
    # #9: 29.898 × 1.128^1.5 = 29.898 × 1.1980 = 35.82 in
    assert rd.ldh(1.128, 4000, 60) == pytest.approx(35.82, abs=0.01)
    # confined and with side cover (ψr = ψo = 1.0): #9 → 14.949 × 1.1980 = 17.91 in
    assert rd.ldh(1.128, 4000, 60, psi_r=1.0, psi_o=1.0) == pytest.approx(17.91, abs=0.01)
    # #5 with ψr = ψo = 1: 7.39 in, above 8db = 5 in and 6 in; #3: 3.43 → 6 in minimum
    assert rd.ldh(0.625, 4000, 60, psi_r=1.0, psi_o=1.0) == pytest.approx(7.39, abs=0.01)
    assert rd.ldh(0.375, 4000, 60, psi_r=1.0, psi_o=1.0) == 6.0
    r = rd.analyze(dict(hook_confined=True, hook_side_cover=True, coating="epoxy"))
    assert row(r, "#9")["ldh"] == pytest.approx(1.2 * 17.91, abs=0.02)
    assert row(r, "#14")["psi_r"] == 1.6 and row(r, "#14")["psi_o"] == 1.25      # the 1.0 values stop at #11


def test_headed_bars():
    # #9: 60000 × 1.6 × 1.25 × 0.8667 / (75 × 63.246) × 1.128^1.5 = 21.925 × 1.1980 = 26.27 in
    assert rd.ldt(1.128, 4000, 60) == pytest.approx(26.27, abs=0.01)
    r = rd.analyze({})
    assert row(r, "#9")["ldt"] == pytest.approx(26.27, abs=0.01) and row(r, "#14")["ldt"] is None
    assert row(rd.analyze(dict(fy=80)), "#9")["ldt"] is None and row(rd.analyze(dict(lightweight=True)), "#9")["ldt"] is None


def test_condition_selection_and_detail_steps():
    # tight spacing: #9 at 2.5 in centres, clear = 1.372 in = 1.22 db: good only with minimum ties
    assert row(rd.analyze(dict(spacing=2.5, min_ties=True)), "#9")["good"]
    assert not row(rd.analyze(dict(spacing=2.5, min_ties=False)), "#9")["good"]
    assert not row(rd.analyze(dict(spacing=2.5, condition="other")), "#5")["good"]
    # cover less than db is always the other case
    assert not row(rd.analyze(dict(cover=0.75, spacing=8)), "#9")["good"]
    r = rd.analyze(dict(detail_bar="#9"))
    assert r["selected"] == "#9" and any(s.get("label") == "ldh" and s["value"] == pytest.approx(35.82, abs=0.01) for s in r["steps"])
    assert [x["size"] for x in r["rows"]] == rd.SIZES and r["notes"]
    with pytest.raises(DesignError):
        rd.analyze(dict(fy=75))
    with pytest.raises(DesignError):
        rd.analyze(dict(spacing=1.2))
