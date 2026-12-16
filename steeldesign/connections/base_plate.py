"""Column base plates on concrete: AISC Design Guide 1 (3rd Ed.) with AISC 360-22 J8.

Axial compression, axial compression with moment (small and large eccentricity),
axial uplift, anchor rod tension and shear. Units: kip, inch, ksi (moments kip-in internally,
entered in kip-ft).

model = {
  "column": "W10x33", "Pu": 150, "Mu": 0, "Vu": 0, "Tu": 0,   # Mu kip-ft, Tu = uplift (kip)
  "B": 14, "N": 14, "tp": 1.0, "plate_grade": "A36",
  "fc": 4.0, "A2_B": 24, "A2_N": 24,                           # pedestal / support dimensions
  "rod_dia": 0.75, "rod_grade": "F1554 Gr. 36", "n_rods": 4, "rod_edge": 1.5,
  "grout": true
}
"""
from __future__ import annotations

import math

from .. import materials
from ..common import DesignError, num, check, limit, summarize, Steps, frac
from ..members import Member

PHI_C = 0.65   # J8 bearing on concrete
PHI_B = 0.90


def analyze(model: dict) -> dict:
    steps = Steps()
    col = Member(model.get("column") or "W10x33", model.get("column_grade"))
    fam = col.family
    if fam not in ("W", "HP", "M", "S", "HSS", "HSSR", "PIPE"):
        raise DesignError("Base plate column must be an I-shape, HSS or pipe.")
    s = col.s
    Pu = num(model.get("Pu"), "Pu", -5000, 10000, default=0)
    Mu = num(model.get("Mu"), "Mu", -10000, 10000, default=0) * 12
    Vu = num(model.get("Vu"), "Vu", 0, 5000, default=0)
    B = num(model.get("B"), "Plate width B", 2, 120, default=14)
    N = num(model.get("N"), "Plate length N", 2, 120, default=14)
    tp = num(model.get("tp"), "Plate thickness", 0.25, 6, default=1.0)
    pl = materials.plate(model.get("plate_grade") or "A36")
    fc = num(model.get("fc"), "f'c", 2, 12, default=4.0)
    A2B = num(model.get("A2_B"), "Support width", B, 400, default=B)
    A2N = num(model.get("A2_N"), "Support length", N, 400, default=N)
    rd = num(model.get("rod_dia"), "Anchor rod diameter", 0.5, 3, default=0.75)
    rods = materials.ROD_GRADES.get(model.get("rod_grade") or "F1554 Gr. 36")
    if rods is None:
        raise DesignError("Unknown anchor rod grade.")
    nr = int(num(model.get("n_rods"), "Number of anchor rods", 2, 16, default=4))
    edge = num(model.get("rod_edge"), "Anchor rod edge distance", 0.75, 12, default=1.5)

    if fam in ("W", "HP", "M", "S"):
        d, bf = s["d"], s["bf"]
        m = (N - 0.95 * d) / 2
        n = (B - 0.80 * bf) / 2
        col_desc = f"d = {d} in, bf = {bf} in"
    elif fam == "HSS":
        d, bf = s["Ht"], s["B"]
        m = (N - 0.95 * d) / 2
        n = (B - 0.95 * bf) / 2
        col_desc = f"H = {d} in, B = {bf} in"
    else:
        d = bf = s["OD"]
        m = n = (N - 0.80 * d) / 2
        col_desc = f"D = {d} in"
    if m < 0 or n < 0:
        raise DesignError("The plate is smaller than the column.")
    A1 = B * N
    A2 = A2B * A2N
    ratio = min(math.sqrt(A2 / A1), 2.0)
    fpmax = PHI_C * 0.85 * fc * ratio                          # J8-2 (stress), ksi
    checks = []
    steps.head("Concrete bearing (J8)")
    steps.add("A1 = B·N", A1, "in²")
    steps.add("√(A2/A1) ≤ 2", ratio, "", ref="Eq. J8-2")
    steps.add("φc fp(max) = 0.65·0.85f'c·√(A2/A1)", fpmax, "ksi", ref="Eq. J8-2 / DG1 Eq. 3.1.3")
    steps.add("m = (N − 0.95d)/2", m, "in", ref="DG1 Eq. 3.1.5")
    steps.add("n = (B − 0.8bf)/2", n, "in", ref="DG1 Eq. 3.1.6")

    e = abs(Mu) / Pu if Pu > 0 else float("inf")
    tension_per_rod = 0.0
    treq_list = []
    mode = ""
    if Pu > 0 and abs(Mu) < 1e-9:
        mode = "axial compression"
        phiPp = fpmax * A1
        checks.append(check("Concrete bearing", Pu, phiPp, ref="AISC 360-22 J8", unit="kip"))
        X = (4 * d * bf / (d + bf) ** 2) * Pu / phiPp if fam in ("W", "HP", "M", "S") else 0.0
        lam = min(1.0, 2 * math.sqrt(X) / (1 + math.sqrt(max(1 - X, 0)))) if X < 1 else 1.0
        lnp = lam * math.sqrt(d * bf) / 4 if fam in ("W", "HP", "M", "S") else 0.0
        l = max(m, n, lnp)
        treq = l * math.sqrt(2 * Pu / (PHI_B * pl["Fy"] * B * N))   # DG1 Eq. 3.1.7
        steps.add("X", X, "", ref="DG1 Eq. 3.1.9")
        steps.add("λn′", lnp, "in", ref="DG1 Eq. 3.1.8")
        steps.add("ℓ = max(m, n, λn′)", l, "in")
        steps.add("t_req = ℓ·√(2Pu/(0.9FyBN))", treq, "in", ref="DG1 Eq. 3.1.7")
        treq_list.append(("Plate thickness, bearing", treq))
    elif Pu > 0:
        # DG1 Section 3.3 / 3.4: moment with axial compression
        qmax = fpmax * B
        ecrit = N / 2 - Pu / (2 * qmax)
        steps.head("Moment (DG1 Section 3.3/3.4)")
        steps.add("e = Mu/Pu", e, "in")
        steps.add("e_crit = N/2 − Pu/(2qmax)", ecrit, "in", ref="DG1 Eq. 3.3.7")
        if e <= ecrit:
            mode = "small eccentricity"
            Y = N - 2 * e
            q = Pu / Y
            fp = q / B
            checks.append(check("Concrete bearing (Y = N − 2e)", fp, fpmax, ref="DG1 Section 3.3", unit="ksi"))
            if Y >= m:
                treq = 1.5 * m * math.sqrt(fp / pl["Fy"])           # DG1 Eq. 3.3.14a
            else:
                treq = 2.11 * math.sqrt(fp * Y * (m - Y / 2) / pl["Fy"])
            treq = max(treq, 1.5 * n * math.sqrt(fp / pl["Fy"]))     # n-direction cantilever (DG1 3.3)
            steps.add("Bearing length Y", Y, "in")
            steps.add("fp", fp, "ksi")
            steps.add("t_req (bearing interface)", treq, "in", ref="DG1 Eq. 3.3.14")
            treq_list.append(("Plate thickness, bearing", treq))
        else:
            mode = "large eccentricity"
            f = N / 2 - edge
            disc = (f + N / 2) ** 2 - 2 * Pu * (e + f) / qmax
            steps.add("f = N/2 − rod edge", f, "in")
            if disc < 0:
                checks.append(check("Concrete bearing (large eccentricity)", 1.0, 0.0,
                                    ref="DG1 Eq. 3.4.4", unit="",
                                    note="No real solution: increase plate size or concrete strength."))
                Y, T = N, 0.0
            else:
                Y = (f + N / 2) - math.sqrt(disc)                      # DG1 Eq. 3.4.3
                T = qmax * Y - Pu                                       # DG1 Eq. 3.4.2
                steps.add("Bearing length Y", Y, "in", ref="DG1 Eq. 3.4.3")
                steps.add("Anchor rod tension T = qmax·Y − Pu", T, "kip", ref="DG1 Eq. 3.4.2")
            fp = fpmax
            if Y >= m:
                treq = 1.5 * m * math.sqrt(fp / pl["Fy"])
            else:
                treq = 2.11 * math.sqrt(fp * Y * (m - Y / 2) / pl["Fy"])
            treq = max(treq, 1.5 * n * math.sqrt(fp / pl["Fy"]))     # n-direction cantilever (DG1 3.4)
            treq_list.append(("Plate thickness, bearing side", treq))
            x = f - d / 2 + (s.get("tf") or s.get("tdes") or 0.5) / 2
            if T > 0 and x > 0:
                tt = 2.11 * math.sqrt(T * x / (B * pl["Fy"]))           # DG1 Eq. 3.4.7a
                steps.add("x = f − d/2 + tf/2", x, "in")
                steps.add("t_req (tension side)", tt, "in", ref="DG1 Eq. 3.4.7")
                treq_list.append(("Plate thickness, tension side", tt))
            n_t = max(nr // 2, 1)
            tension_per_rod = max(T, 0) / n_t
    else:
        mode = "uplift"
    Tu = num(model.get("Tu"), "Tu", 0, 10000, default=0)
    if Pu < 0:
        Tu = max(Tu, -Pu)
    if Tu > 0:
        tension_per_rod = max(tension_per_rod, Tu / nr)
        # plate bending from rod tension, conservative cantilever about the column face
        g = max(m, n) - 0.0
        x_r = max(g - edge, 0.5)
        beff = min(B, 2 * x_r + 2 * edge) if B > 0 else B
        Mpl = Tu / nr * 2 * x_r if nr >= 2 else Tu * x_r
        tt = math.sqrt(4 * Mpl / (PHI_B * pl["Fy"] * max(beff, 1e-6)))
        steps.add("Uplift: t_req (rod tension bending the plate)", tt, "in",
                  ref="DG1 Section 3.5 (45° distribution)")
        treq_list.append(("Plate thickness, uplift", tt))

    for name, t in treq_list:
        checks.append(limit(name, tp, t, ref="AISC Design Guide 1", unit="in"))

    # anchor rods
    Ab = math.pi * rd ** 2 / 4
    phiRnt = 0.75 * 0.75 * rods["Fu"] * Ab                          # J3-1 with Fnt = 0.75Fu
    phiRnv = 0.75 * 0.45 * rods["Fu"] * Ab                          # Fnv = 0.45Fu (threads included)
    steps.head("Anchor rods")
    steps.add("φRn tension per rod = 0.75(0.75Fu)Ab", phiRnt, "kip", ref="Table J3.2")
    if tension_per_rod > 0:
        checks.append(check("Anchor rod tension (steel)", tension_per_rod, phiRnt, ref="AISC 360-22 J3.6", unit="kip/rod"))
    if Vu > 0:
        vr = Vu / nr
        if tension_per_rod > 0:
            frv = vr / Ab
            Fnt = 0.75 * rods["Fu"]
            Fnv = 0.45 * rods["Fu"]
            Fpnt = min(Fnt, 1.3 * Fnt - Fnt / (0.75 * Fnv) * frv)
            checks.append(check("Anchor rod combined tension + shear", tension_per_rod, 0.75 * max(Fpnt, 0) * Ab,
                                ref="AISC 360-22 J3.7", unit="kip/rod"))
        checks.append(check("Anchor rod shear (steel, all rods)", vr, phiRnv, ref="AISC 360-22 J3.6", unit="kip/rod",
                            note="Assumes rods bear in holes with plate washers; consider friction or shear lugs."))
    checks.append(limit("Anchor rod edge distance in plate", edge, max(1.5 * rd, 1.0), ref="DG1 Table 2.3 (practice)", unit="in"))
    sm = summarize(checks)
    tmax = max([t for _, t in treq_list], default=0.0)
    return {
        "ok": sm["ok"], "max_dcr": sm["max_dcr"], "governing": sm["governing"],
        "mode": mode, "checks": checks, "steps": steps.list(),
        "geometry": {"B": B, "N": N, "tp": tp, "d": d, "bf": bf, "m": m, "n": n, "family": fam,
                     "tf": s.get("tf"), "tw": s.get("tw"), "t": s.get("tdes"), "rod_dia": rd, "n_rods": nr,
                     "rod_edge": edge, "A2_B": A2B, "A2_N": A2N, "tp_frac": frac(tp)},
        "column": {"name": col.name, "desc": col_desc},
        "t_required": tmax, "fpmax": fpmax,
        "notes": [
            "Concrete anchorage (breakout, pullout, side-face blowout) must be checked per ACI 318 Chapter 17.",
            "Plate thickness formulas from AISC Design Guide 1, 3rd Ed.; rod tension from the DG1 "
            "large-eccentricity method uses half the rods on the tension side.",
        ],
    }


def size(model: dict) -> dict:
    """Smallest square-ish plate (1 in. increments) and thickness (1/8 in.) that pass."""
    col = Member(model.get("column") or "W10x33")
    s = col.s
    d = s.get("d") or s.get("Ht") or s.get("OD")
    bf = s.get("bf") or s.get("B") or s.get("OD")
    start = int(math.ceil(max(d, bf) + 2))
    for dim in range(start, start + 40):
        for t16 in range(4, 49, 2):
            tp = t16 / 16
            trial = dict(model, B=max(dim, int(math.ceil(bf + 3))), N=dim, tp=tp)
            trial["A2_B"] = max(float(model.get("A2_B") or 0), trial["B"])
            trial["A2_N"] = max(float(model.get("A2_N") or 0), trial["N"])
            try:
                r = analyze(trial)
            except DesignError:
                continue
            if r["ok"]:
                return {"B": trial["B"], "N": trial["N"], "tp": tp, "tp_frac": frac(tp), "result": r}
    raise DesignError("No plate up to the search limit works; check the loads.")
