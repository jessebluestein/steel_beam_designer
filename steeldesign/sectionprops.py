"""Properties of a built-up section made of rolled shapes, plates and round bars or tubes.

Every component is reduced to signed polygons (positive solid, negative hole). Rolled shapes use
the database area and moments of inertia; their polygon outline (without fillets) supplies the
outline, the product of inertia and the plastic modulus, scaled to the database area.

Units: inches. Angles in degrees, counter-clockwise positive.
"""
from __future__ import annotations

import math

from . import shapes
from .common import DesignError, num

STEEL_PLF_PER_IN2 = 490.0 / 144.0


# ----------------------------------------------------------------- polygon maths
def _props(p):
    """Area, centroid and second moments about the origin of a polygon (CCW positive)."""
    A = Sx = Sy = Ix = Iy = Ixy = 0.0
    n = len(p)
    for i in range(n):
        x0, y0 = p[i]
        x1, y1 = p[(i + 1) % n]
        c = x0 * y1 - x1 * y0
        A += c
        Sx += (y0 + y1) * c
        Sy += (x0 + x1) * c
        Ix += (y0 * y0 + y0 * y1 + y1 * y1) * c
        Iy += (x0 * x0 + x0 * x1 + x1 * x1) * c
        Ixy += (x0 * y1 + 2 * x0 * y0 + 2 * x1 * y1 + x1 * y0) * c
    return A / 2, Sy / 6, Sx / 6, Ix / 12, Iy / 12, Ixy / 24      # A, Qy(=A·x̄), Qx(=A·ȳ), Ix, Iy, Ixy


def _clip_below(p, y):
    """Part of polygon p with coordinate ≤ y (Sutherland–Hodgman against one half-plane)."""
    out = []
    n = len(p)
    for i in range(n):
        a, b = p[i], p[(i + 1) % n]
        ina, inb = a[1] <= y, b[1] <= y
        if ina:
            out.append(a)
        if ina != inb:
            t = (y - a[1]) / (b[1] - a[1])
            out.append((a[0] + t * (b[0] - a[0]), y))
    return out


def _rect(b, h, cx=0.0, cy=0.0):
    return [(cx - b / 2, cy - h / 2), (cx + b / 2, cy - h / 2), (cx + b / 2, cy + h / 2), (cx - b / 2, cy + h / 2)]


def _circle(D, n=72):
    return [(D / 2 * math.cos(2 * math.pi * i / n), D / 2 * math.sin(2 * math.pi * i / n)) for i in range(n)]


def _angle_poly(bh, bv, t):
    """Angle with the heel at the origin, legs along +x (bh) and +y (bv)."""
    return [(0, 0), (bh, 0), (bh, t), (t, t), (t, bv), (0, bv)]


def _shape_polys(s):
    f = s["family"]
    if f in ("W", "HP", "M", "S"):
        d, b, tf, tw = s["d"], s["bf"], s["tf"], s["tw"]
        return [(1, [(-b / 2, -d / 2), (b / 2, -d / 2), (b / 2, -d / 2 + tf), (tw / 2, -d / 2 + tf), (tw / 2, d / 2 - tf), (b / 2, d / 2 - tf),
                     (b / 2, d / 2), (-b / 2, d / 2), (-b / 2, d / 2 - tf), (-tw / 2, d / 2 - tf), (-tw / 2, -d / 2 + tf), (-b / 2, -d / 2 + tf)])]
    if f in ("C", "MC"):
        d, b, tf, tw = s["d"], s["bf"], s["tf"], s["tw"]
        return [(1, [(0, -d / 2), (b, -d / 2), (b, -d / 2 + tf), (tw, -d / 2 + tf), (tw, d / 2 - tf), (b, d / 2 - tf), (b, d / 2), (0, d / 2)])]
    if f in ("WT", "MT", "ST"):
        d, b, tf, tw = s["d"], s["bf"], s["tf"], s["tw"]
        return [(1, [(-b / 2, 0), (-b / 2, -tf), (-tw / 2, -tf), (-tw / 2, -d), (tw / 2, -d), (tw / 2, -tf), (b / 2, -tf), (b / 2, 0)][::-1])]
    if f == "L":
        return [(1, _angle_poly(s["d"], s["b"], s["t"]))]
    if f == "2L":
        g = float(s.get("gap") or 0.0)
        a = _angle_poly(s["b"], s["d"], s["t"])
        right = [(x + g / 2, -y) for x, y in a][::-1]              # heel at top, vertical leg down
        left = [(-x - g / 2, -y) for x, y in a]
        return [(1, right), (1, left)]
    if f == "HSS":
        t = s["tdes"]
        return [(1, _rect(s["B"], s["Ht"])), (-1, _rect(s["B"] - 2 * t, s["Ht"] - 2 * t))]
    if f in ("HSSR", "PIPE"):
        t = s["tdes"]
        return [(1, _circle(s["OD"])), (-1, _circle(s["OD"] - 2 * t))]
    raise DesignError(f"Shape family {f} is not supported in the section builder.")


def _totals(polys):
    A = Qy = Qx = Ix = Iy = Ixy = 0.0
    for sg, p in polys:
        a, qy, qx, ix, iy, ixy = _props(p)
        if a < 0:                       # clockwise input
            a, qy, qx, ix, iy, ixy = -a, -qy, -qx, -ix, -iy, -ixy
        A += sg * a; Qy += sg * qy; Qx += sg * qx; Ix += sg * ix; Iy += sg * iy; Ixy += sg * ixy
    return A, Qy, Qx, Ix, Iy, Ixy


def _component(c, i):
    kind = c.get("type", "plate")
    label = str(c.get("name") or "").strip()
    scale = None
    if kind == "shape":
        s = shapes.get(str(c.get("shape") or "W12x26"))
        polys = _shape_polys(s)
        label = label or s["shape"]
        scale = (float(s["A"]), float(s["Ix"]), float(s["Iy"]))
    elif kind == "plate":
        b, hh = num(c.get("b"), f"Component {i + 1}: width", 0.01), num(c.get("h"), f"Component {i + 1}: height", 0.01)
        polys = [(1, _rect(b, hh))]
        label = label or f"PL {b:g} × {hh:g}"
    elif kind == "round":
        D = num(c.get("D"), f"Component {i + 1}: diameter", 0.01)
        t = num(c.get("t"), f"Component {i + 1}: wall thickness", 0, default=0)
        polys = [(1, _circle(D))]
        if 0 < t < D / 2:
            polys.append((-1, _circle(D - 2 * t)))
        label = label or (f"Tube {D:g} × {t:g}" if 0 < t < D / 2 else f"Round {D:g}")
        # correct the polygon approximation of the circle to the exact values
        Ae = math.pi / 4 * (D ** 2 - (D - 2 * t) ** 2 if 0 < t < D / 2 else D ** 2)
        Ie = math.pi / 64 * (D ** 4 - (D - 2 * t) ** 4 if 0 < t < D / 2 else D ** 4)
        scale = (Ae, Ie, Ie)
    else:
        raise DesignError(f"Component {i + 1}: unknown type '{kind}'.")
    if c.get("mirror"):
        polys = [(sg, [(-x, y) for x, y in p][::-1]) for sg, p in polys]
    # move to own centroid
    A, Qy, Qx, *_ = _totals(polys)
    cx0, cy0 = Qy / A, Qx / A
    polys = [(sg, [(x - cx0, y - cy0) for x, y in p]) for sg, p in polys]
    ang = math.radians(num(c.get("angle"), f"Component {i + 1}: rotation", -360, 360, default=0))
    ca, sa = math.cos(ang), math.sin(ang)
    A, _, _, Ix, Iy, Ixy = _totals(polys)
    k = 1.0
    if scale:                           # database or exact values in the unrotated position
        k = scale[0] / A
        Ixy *= k
        A, Ix, Iy = scale
    # second moments of the part after rotating the part itself counter-clockwise by ang
    Ixr = (Ix + Iy) / 2 + (Ix - Iy) / 2 * math.cos(2 * ang) + Ixy * math.sin(2 * ang)
    Iyr = (Ix + Iy) / 2 - (Ix - Iy) / 2 * math.cos(2 * ang) - Ixy * math.sin(2 * ang)
    Ixyr = -(Ix - Iy) / 2 * math.sin(2 * ang) + Ixy * math.cos(2 * ang)
    X, Y = num(c.get("x"), f"Component {i + 1}: x", default=0), num(c.get("y"), f"Component {i + 1}: y", default=0)
    polys = [(sg, [(X + x * ca - y * sa, Y + x * sa + y * ca) for x, y in p]) for sg, p in polys]
    n = num(c.get("n"), f"Component {i + 1}: modular ratio", 0.001, 1000, default=1)
    return {"name": label, "type": kind, "A": A, "x": X, "y": Y, "Ix": Ixr, "Iy": Iyr, "Ixy": Ixyr, "polys": polys, "k": k, "n": n}


def _plastic(comps, axis, A):
    """Plastic modulus about the equal-area axis parallel to x (axis='x') or y."""
    def pts(p):
        return p if axis == "x" else [(-y, x) for x, y in p]        # rotate so the cut is always horizontal

    items = [(sg * c["k"] * c["n"], pts(p)) for c in comps for sg, p in c["polys"]]
    lo = min(y for _, p in items for _, y in p)
    hi = max(y for _, p in items for _, y in p)

    def below(yc):
        a = q = 0.0
        for w, p in items:
            cl = _clip_below(p, yc)
            if len(cl) >= 3:
                ar, _, qx, *_ = _props(cl)
                sgn = 1 if ar >= 0 else -1
                a += w * sgn * ar
                q += w * sgn * qx
        return a, q

    a, b = lo, hi
    for _ in range(60):
        mid = (a + b) / 2
        if below(mid)[0] < A / 2:
            a = mid
        else:
            b = mid
    yp = (a + b) / 2
    ab, qb = below(yp)
    at, qt = below(hi + 1)
    Z = (qt - qb) - yp * (at - ab) + yp * ab - qb
    return Z, yp


def analyze(model: dict) -> dict:
    raw = model.get("components") or []
    if not raw:
        raise DesignError("Add at least one component.")
    if len(raw) > 30:
        raise DesignError("At most 30 components.")
    comps = [_component(c, i) for i, c in enumerate(raw)]
    A = sum(c["A"] * c["n"] for c in comps)
    Ag = sum(c["A"] for c in comps)
    xb = sum(c["A"] * c["n"] * c["x"] for c in comps) / A
    yb = sum(c["A"] * c["n"] * c["y"] for c in comps) / A
    Ix = sum(c["n"] * (c["Ix"] + c["A"] * (c["y"] - yb) ** 2) for c in comps)
    Iy = sum(c["n"] * (c["Iy"] + c["A"] * (c["x"] - xb) ** 2) for c in comps)
    Ixy = sum(c["n"] * (c["Ixy"] + c["A"] * (c["x"] - xb) * (c["y"] - yb)) for c in comps)
    xs = [x for c in comps for sg, p in c["polys"] if sg > 0 for x, _ in p]
    ys = [y for c in comps for sg, p in c["polys"] if sg > 0 for _, y in p]
    ct, cb_, cr, cl = max(ys) - yb, yb - min(ys), max(xs) - xb, xb - min(xs)
    if abs(Ixy) < 1e-9 * max(Ix, Iy):
        Ixy = 0.0
    avg, rad = (Ix + Iy) / 2, math.hypot((Ix - Iy) / 2, Ixy)
    I1, I2 = avg + rad, avg - rad
    theta = round(0.5 * math.degrees(math.atan2(-2 * Ixy, Ix - Iy)), 6) + 0.0 if rad > 1e-9 * max(avg, 1) else 0.0
    Zx, ypx = _plastic(comps, "x", A)
    Zy, ypy = _plastic(comps, "y", A)
    transformed = any(abs(c["n"] - 1) > 1e-9 for c in comps)
    notes = ["Parallel-axis theorem about the centroid of the assembly: I = Σ(Io + A d²). The parts are assumed to act as one section (fully connected).",
             "Rolled shapes use the database A, Ix and Iy; their product of inertia and the plastic modulus come from the outline without fillets, scaled to the database area.",
             "Section moduli are about the X and Y axes through the centroid, not the principal axes. The torsion constant J and warping constant Cw are not computed.",
             "Plastic moduli assume one yield strength for all parts."]
    if transformed:
        notes.append("Areas and inertias are transformed by each part's modular ratio n; weight uses the gross area as steel.")
    if abs(Ixy) > 0.01 * max(I2, 1e-9):
        notes.append("The product of inertia is not zero: bending about X or Y causes deflection in both directions unless the section is restrained. Use the principal axes for unrestrained bending and for buckling.")
    return {
        "ok": True, "A": A, "A_gross": Ag, "weight": Ag * STEEL_PLF_PER_IN2, "xbar": xb, "ybar": yb, "Ix": Ix, "Iy": Iy, "Ixy": Ixy,
        "rx": math.sqrt(Ix / A), "ry": math.sqrt(Iy / A), "Sx_top": Ix / ct, "Sx_bot": Ix / cb_, "Sy_right": Iy / cr, "Sy_left": Iy / cl,
        "c_top": ct, "c_bot": cb_, "c_right": cr, "c_left": cl, "Zx": Zx, "Zy": Zy, "pna_y": ypx, "pna_x": ypy,
        "I1": I1, "I2": I2, "theta_p": theta, "r_min": math.sqrt(max(I2, 0) / A), "Ip": Ix + Iy,
        "extents": {"xmin": min(xs), "xmax": max(xs), "ymin": min(ys), "ymax": max(ys)},
        "components": [{"name": c["name"], "type": c["type"], "A": c["A"], "n": c["n"], "x": c["x"], "y": c["y"], "dx": c["x"] - xb, "dy": c["y"] - yb,
                        "Ix": c["Ix"], "Iy": c["Iy"], "Ix_total": c["n"] * (c["Ix"] + c["A"] * (c["y"] - yb) ** 2),
                        "Iy_total": c["n"] * (c["Iy"] + c["A"] * (c["x"] - xb) ** 2),
                        "polys": [{"sign": sg, "pts": [[round(x, 4), round(y, 4)] for x, y in p]} for sg, p in c["polys"]]} for c in comps],
        "notes": notes,
    }
