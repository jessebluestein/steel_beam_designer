"""General plane frame and truss against statics and closed-form results."""
import pytest
from fastapi.testclient import TestClient

from server.app import app
from steeldesign import framegen as fg
from steeldesign.common import DesignError

client = TestClient(app)
PIN = dict(rel_i=True, rel_j=True)


def test_simple_beam_moment_and_reaction():
    # W12x26 (26 plf), 20 ft, 1 klf dead: 1.4D governs, M = 1.4·1.026·20²/8 = 71.82 k-ft, R = 1.026·10
    m = dict(joints=[dict(x=0, y=0, support="pin"), dict(x=20, y=0, support="roller")],
             members=[dict(i=1, j=2, shape="W12x26", Lb=0)], member_loads=[dict(member=1, type="D", w=1.0)])
    r = fg.analyze(m)
    assert r["members"][0]["M_pos"] == pytest.approx(71.82, rel=1e-4)
    assert r["reactions"][0]["Ry_max"] == pytest.approx(10.26, rel=1e-4)
    # φMp = 0.9·50·37.2/12 = 139.5 k-ft
    assert r["members"][0]["dcr"] == pytest.approx(71.82 / 139.5, rel=1e-3)


def test_three_bar_truss():
    # 8 ft base, 3 ft rise, 30 kip live at the apex: 1.6L = 48; rafters 24/0.6 = 40 C, tie 40·0.8 = 32 T
    m = dict(joints=[dict(x=0, y=0, support="pin"), dict(x=8, y=0, support="roller"), dict(x=4, y=3)],
             members=[dict(i=1, j=3, shape="HSS4x4x1/4", **PIN), dict(i=3, j=2, shape="HSS4x4x1/4", **PIN),
                      dict(i=1, j=2, shape="HSS4x4x1/4", **PIN)],
             joint_loads=[dict(joint=3, type="L", Fy=-30)], self_weight=False, second_order=False)
    r = fg.analyze(m)
    a, b, c = r["members"]
    assert a["C"] == pytest.approx(40, rel=2e-3) and b["C"] == pytest.approx(40, rel=2e-3) and c["T"] == pytest.approx(32, rel=2e-3)
    assert r["reactions"][0]["Ry_max"] == pytest.approx(15, rel=1e-6)          # service: L alone
    assert "E3" in r["checks"][0]["ref"] and r["ok"]


def test_portal_frame_statics_and_asd():
    m = dict(joints=[dict(x=0, y=0, support="pin"), dict(x=0, y=12), dict(x=24, y=12), dict(x=24, y=0, support="pin")],
             members=[dict(i=1, j=2, shape="W10x45"), dict(i=2, j=3, shape="W16x40"), dict(i=3, j=4, shape="W10x45")],
             joint_loads=[dict(joint=2, type="W", Fx=10)], member_loads=[dict(member=2, type="D", w=1.0)], self_weight=False)
    r = fg.analyze({**m, "second_order": False})
    w = [x["cases"]["W"] for x in r["reactions"]]
    assert sum(x["Rx"] for x in w) == pytest.approx(-10, rel=1e-6)
    assert w[1]["Ry"] == pytest.approx(10 * 12 / 24, rel=1e-6) and w[0]["Ry"] == pytest.approx(-5, rel=1e-6)
    assert sum(x["cases"]["D"]["Ry"] for x in r["reactions"]) == pytest.approx(24, rel=1e-6)
    # second-order amplifies the sway moments; ASD allowables are the LRFD values / 1.5
    r2 = fg.analyze(m)
    assert r2["members"][0]["M_neg"] + r2["members"][0]["M_pos"] > r["members"][0]["M_neg"] + r["members"][0]["M_pos"]
    asd = fg.analyze({**m, "method": "ASD"})
    assert asd["members"][1]["Vc"] == pytest.approx(r["members"][1]["Vc"] / 1.5)
    assert any("reversed" in n for n in r["notes"])


def test_cantilever_custom_section_deflection():
    # custom member, P = 2 kip at the tip of a 10 ft cantilever: Δ = PL³/3EI = 2·120³/(3·29000·100)
    m = dict(joints=[dict(x=0, y=0, support="fix"), dict(x=10, y=0)], members=[dict(i=1, j=2, shape="custom", A=10, I=100)],
             joint_loads=[dict(joint=2, type="D", Fy=-2)], second_order=False)
    r = fg.analyze(m)
    assert r["displacements"][1]["dy"] == pytest.approx(-2 * 120 ** 3 / (3 * 29000 * 100), rel=1e-3)
    assert r["members"][0]["dcr"] is None and r["reactions"][0]["M_max"] == pytest.approx(20, rel=1e-6)


def test_bad_models_and_api():
    with pytest.raises(DesignError):
        fg.analyze(dict(joints=[dict(x=0, y=0), dict(x=5, y=0)], members=[dict(i=1, j=2, shape="W8x10")],
                        joint_loads=[dict(joint=2, type="D", Fy=-1)]))          # no supports
    with pytest.raises(DesignError):                                             # mechanism: one roller only
        fg.analyze(dict(joints=[dict(x=0, y=0, support="roller"), dict(x=5, y=0, support="roller")],
                        members=[dict(i=1, j=2, shape="W8x10")], joint_loads=[dict(joint=2, type="W", Fx=1)]))
    ok = dict(joints=[dict(x=0, y=0, support="pin"), dict(x=20, y=0, support="roller")], members=[dict(i=1, j=2, shape="W12x26")],
              member_loads=[dict(member=1, type="L", w=1)])
    assert client.post("/api/frame2d", json=ok).status_code == 200
    assert client.post("/api/frame2d", json={**ok, "members": [dict(i=1, j=1, shape="W12x26")]}).status_code == 400
