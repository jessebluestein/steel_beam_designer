"""Hand-calculation checks for the pole footing module (IBC 2021 1807.3.2).

Run: python -m pytest tests/test_polefooting.py -q
"""
import math

import pytest

from steeldesign import polefooting as PF
from steeldesign.common import DesignError


def close(a, b, rel=0.005):
    return abs(a - b) <= rel * abs(b)


BASE = dict(shape="round", size=24, soil="sand", isolated=True, restraint="free", P=1500, h=10, depth=7)


def test_eq_18_1_single_evaluation():
    # P = 1500 lb, h = 10 ft, b = 2 ft, S1 = 600 psf:
    # A = 2.34·1500/(600·2) = 2.925;  d = 0.5·2.925·(1 + √(1 + 43.6/2.925)) = 1.4625·(1 + 3.9882) = 7.295 ft
    assert close(PF.nonconstrained_eq(1500, 15000, 600, 2.0), 7.295, 1e-3)


def test_eq_18_1_hand_iteration():
    # sand 150 psf/ft × 2 (isolated) = 300 psf/ft; S1 = 300·d/3 = 100·d
    # try d = 7.00: S1 = 700, A = 2.5071, d = 1.2536·(1 + √18.390) = 6.629
    # try d = 6.80: S1 = 680, A = 2.5809, d = 1.2904·(1 + √17.893) = 6.749
    # try d = 6.77: S1 = 677, A = 2.5923, d = 1.2962·(1 + √17.819) = 6.768  → converged at about 6.77 ft
    for d0, d1 in ((7.0, 6.629), (6.8, 6.749), (6.77, 6.768)):
        assert close(PF.nonconstrained_eq(1500, 15000, 100 * d0, 2.0), d1, 1e-3)
    r = PF.analyze(BASE)
    assert close(r["d_req"], 6.768, 1e-3) and close(r["S"], 676.8, 1e-3)
    # the answer satisfies the code equation exactly
    assert close(PF.nonconstrained_eq(1500, 15000, r["S"], 2.0), r["d_req"], 1e-6)
    assert r["ok"] and close(r["max_dcr"], 6.768 / 7, 1e-3)
    assert not PF.analyze(dict(BASE, depth=6.5))["ok"]


def test_without_isolated_pole_increase():
    # S1 = 150·d/3 = 50·d. d = 8.85: S1 = 442.5, A = 3.9661, d = 1.983·(1 + √(1 + 10.993)) = 8.851
    r = PF.analyze(dict(BASE, isolated=False, depth=9))
    assert close(r["d_req"], 8.85, 2e-3)


def test_depth_cap_12ft():
    # big load: beyond 12 ft the pressure stops increasing: S1 = 300·12/3 = 1200 psf
    # P = 20 000 lb, h = 20 ft, b = 2: A = 2.34·20000/(1200·2) = 19.5; d = 9.75·(1 + √(1 + 4.4718)) = 32.56 ft
    r = PF.analyze(dict(BASE, P=20000, h=20, depth=33))
    assert close(r["S"], 1200, 1e-9) and close(r["d_req"], 32.56, 1e-3)


def test_square_uses_diagonal():
    r = PF.analyze(dict(BASE, shape="square", size=24))
    assert close(r["b"], 2 * math.sqrt(2), 1e-9)
    # larger b → shallower than the round 24 in footing
    assert r["d_req"] < PF.analyze(BASE)["d_req"]


def test_constrained_eq_18_2():
    # clay 100 psf/ft, not isolated; S3 = 100·d; d² = 4.25·P·h/(S3·b) → d³ = 4.25·1500·10/(100·2) = 318.75 → d = 6.830 ft
    r = PF.analyze(dict(BASE, soil="clay", isolated=False, restraint="constrained"))
    assert close(r["d_req"], 318.75 ** (1 / 3), 1e-6) and close(r["S"], 683.0, 1e-3)
    assert close(math.sqrt(4.25 * 1500 * 10 / (r["S"] * 2.0)), r["d_req"], 1e-6)
    # with the 12 ft cap: P·h = 600 000: d³ = 4.25·600000/200 = 12750 → 23.4 > 12 → d = √(4.25·600000/(1200·2)) = 32.60 ft
    r = PF.analyze(dict(BASE, soil="clay", isolated=False, restraint="constrained", P=30000, h=20, depth=33))
    assert close(r["d_req"], 32.596, 1e-3)


def test_moment_and_shear_input():
    a = PF.analyze(BASE)
    b = PF.analyze(dict(BASE, load_mode="mv", V=1500, M=15000))
    assert close(a["d_req"], b["d_req"], 1e-9) and close(b["h"], 10, 1e-9)
    # pure moment (no shear): limit of Eq. 18-1 as P → 0 with P·h = M: d = 0.5·√(4.36·2.34·M/(S1·b))
    c = PF.analyze(dict(BASE, load_mode="mv", V=0, M=15000))
    S1 = c["S"]
    assert close(c["d_req"], 0.5 * math.sqrt(4.36 * 2.34 * 15000 / (S1 * 2)), 1e-6)
    tiny = PF.required_depth(1e-6, 15000, 300, 2.0)
    assert close(c["d_req"], tiny, 1e-5)


def test_load_factor_and_short_term():
    # strength-level wind 2500 lb × 0.6 = 1500 lb → same as BASE
    assert close(PF.analyze(dict(BASE, P=2500, load_factor=0.6))["d_req"], PF.analyze(BASE)["d_req"], 1e-9)
    # 1.33 short-term increase: lateral 150·2·1.33 = 399 psf/ft
    assert close(PF.analyze(dict(BASE, short_term=1.33))["lateral"], 399, 1e-9)


def test_custom_soil():
    r = PF.analyze(dict(BASE, soil="custom", lateral=300, isolated=False))
    assert close(r["d_req"], PF.analyze(BASE)["d_req"], 1e-9)


def test_vertical_load():
    # 24 in round: area π·2²/4 = 3.1416 ft²; sand 2000 psf → 6283 lb end bearing; skin 100 psf·π·2·7 = 4398 lb
    r = PF.analyze(dict(BASE, axial=8000))
    c = next(c for c in r["checks"] if c["name"] == "Vertical load")
    assert close(c["capacity"], 6283.2, 1e-4) and not c["ok"]
    r = PF.analyze(dict(BASE, axial=8000, skin=100))
    c = next(c for c in r["checks"] if c["name"] == "Vertical load")
    assert close(c["capacity"], 6283.2 + 4398.2, 1e-4) and c["ok"]


def test_design_options():
    opts = PF.design(BASE)
    assert len(opts) >= 5
    o = next(o for o in opts if o["size"] == 24)
    assert o["depth"] == 7.0 and close(o["d_req"], 6.768, 1e-3)
    # wider footings need less depth, and each option passes
    ds = [o["d_req"] for o in opts]
    assert ds == sorted(ds, reverse=True)
    for o in opts:
        assert PF.analyze(dict(BASE, size=o["size"], depth=o["depth"]))["ok"]


def test_errors():
    with pytest.raises(DesignError):
        PF.analyze(dict(BASE, P=0, h=0))
    with pytest.raises(DesignError):
        PF.analyze(dict(BASE, soil="mud"))
    with pytest.raises(DesignError):
        PF.analyze(dict(BASE, restraint="constrained", h=0))
