"""Reinforced concrete beam per ACI 318-19 (strength design).

Analysis reuses the beam finite element model (multi-span, cantilevers, pattern live load)
with ASCE 7 strength combinations. Checks: flexure by strain compatibility for sagging and
hogging moments, minimum steel, tension-controlled strain, one-way shear with stirrups,
bar spacing, and deflection with the cracked effective moment of inertia.

Units: kip, inch, ksi internally; f'c is entered in psi, loads in klf and kips, lengths in ft.
"""
from __future__ import annotations

import math

import numpy as np

from . import beam as _beam
from .combos import strength_combos
from .common import DesignError, num, check, limit, Steps

BARS = {"#3": (0.375, 0.11), "#4": (0.5, 0.20), "#5": (0.625, 0.31), "#6": (0.75, 0.44), "#7": (0.875, 0.60),
        "#8": (1.0, 0.79), "#9": (1.128, 1.00), "#10": (1.27, 1.27), "#11": (1.41, 1.56), "#14": (1.693, 2.25), "#18": (2.257, 4.00)}
ES = 29000.0
E_PROXY = 29000.0   # the FE model uses E = 29000 ksi with I = 1


class _Proxy:
    def __init__(self, plf):
        self.Ix = self.Iy = 1.0
        self.W = plf
        self.name = "concrete"


def _bar(size, label):
    s = str(size).strip()
    if not s.startswith("#"):
        s = "#" + s
    if s not in BARS:
        raise DesignError(f"{label}: unknown bar size '{size}'.")
    return s, BARS[s][0], BARS[s][1]


def beta1(fc):
    return min(0.85, max(0.65, 0.85 - 0.05 * (fc - 4000) / 1000))


def flexure(fc, fy, bc, hf, bw, layers):
    """Nominal moment by strain compatibility.

    fc psi, fy ksi. Compression face width bc for the first hf inches, then bw.
    layers: (As, depth from the compression face). Returns Mn (kip-in), c, eps_t, phi.
    """
    f = fc / 1000
    b1 = beta1(fc)
    dt = max(d for _, d in layers)
    ety = fy / ES

    def forces(c):
        a = b1 * c
        Cc = 0.85 * f * (bc * min(a, hf) + bw * max(0.0, a - hf))
        Mc = 0.85 * f * (bc * min(a, hf) * min(a, hf) / 2 + bw * max(0.0, a - hf) * (hf + max(0.0, a - hf) / 2))
        Fs = Ms = 0.0
        for As, d in layers:
            fs = max(-fy, min(fy, ES * 0.003 * (c - d) / c))     # + compression
            if d < a and fs > 0:
                fs -= 0.85 * f
            Fs += As * fs
            Ms += As * fs * d
        return Cc + Fs, Mc + Ms

    lo, hi = 1e-4, dt * 3
    for _ in range(80):
        c = (lo + hi) / 2
        if forces(c)[0] > 0:
            hi = c
        else:
            lo = c
    c = (lo + hi) / 2
    Mn = -forces(c)[1]             # moments about the compression face; tension steel dominates
    et = 0.003 * (dt - c) / c
    phi = min(0.9, max(0.65, 0.65 + 0.25 * (et - ety) / 0.003))
    return Mn, c, et, phi


def _as_required(Mu, fc, fy, b, d, phi=0.9):
    """Tension steel for Mu (kip-in) on a rectangular compression zone of width b."""
    f = fc / 1000
    k = 2 * Mu / (phi * 0.85 * f * b)
    if k >= d * d:
        return None
    a = d - math.sqrt(d * d - k)
    return 0.85 * f * b * a / fy


def _section(model):
    bw = num(model.get("bw"), "Web width bw", 4, 120)
    h = num(model.get("h"), "Overall depth h", 6, 200)
    tee = model.get("shape", "rect") == "tee"
    bf = num(model.get("bf"), "Flange width bf", bw, 400) if tee else bw
    hf = num(model.get("hf"), "Flange thickness hf", 1, h) if tee else h
    A = bw * h + (bf - bw) * hf
    yb = (bw * h * h / 2 + (bf - bw) * hf * (h - hf / 2)) / A        # centroid from the bottom
    Ig = bw * h ** 3 / 12 + bw * h * (h / 2 - yb) ** 2 + (bf - bw) * hf ** 3 / 12 + (bf - bw) * hf * (h - hf / 2 - yb) ** 2
    return {"bw": bw, "h": h, "bf": bf, "hf": hf, "tee": tee, "A": A, "yb": yb, "yt": h - yb, "Ig": Ig}


def _icr(b, hf, bw, As, d, Asc, dc, n):
    """Cracked transformed moment of inertia; compression face width b for hf, then bw."""
    def q(c):       # first moment about the neutral axis
        comp = b * min(c, hf) * (c - min(c, hf) / 2) + bw * max(0.0, c - hf) ** 2 / 2
        return comp + (n - 1) * Asc * (c - dc) * (c > dc) - n * As * (d - c)
    lo, hi = 1e-6, d
    for _ in range(70):
        c = (lo + hi) / 2
        if q(c) > 0:
            hi = c
        else:
            lo = c
    t = min(c, hf)
    I = b * t ** 3 / 12 + b * t * (c - t / 2) ** 2 + bw * max(0.0, c - hf) ** 3 / 3
    I += n * As * (d - c) ** 2 + ((n - 1) * Asc * (c - dc) ** 2 if c > dc else 0.0)
    return I, c


def _ie(Ma, Mcr, Ig, Icr):
    """ACI 318-19 Table 24.2.3.5."""
    if Ma <= (2 / 3) * Mcr or Icr >= Ig:
        return Ig
    return min(Ig, Icr / (1 - ((2 / 3) * Mcr / Ma) ** 2 * (1 - Icr / Ig)))


def analyze(model: dict, diagrams: bool = True) -> dict:
    sec = _section(model)
    bw, h, bf, hf = sec["bw"], sec["h"], sec["bf"], sec["hf"]
    fc = num(model.get("fc"), "f'c", 2500, 12000, default=4000)
    fy = num(model.get("fy"), "fy", 40, 100, default=60)
    fyt = min(60.0, num(model.get("fyt"), "fyt", 40, 100, default=60))
    lam = num(model.get("lambda"), "Lightweight factor λ", 0.75, 1.0, default=1.0)
    wc = num(model.get("wc"), "Concrete unit weight", 90, 160, default=150)
    cover = num(model.get("cover"), "Clear cover to stirrups", 0.75, 6, default=1.5)
    st_size, st_db, st_ab = _bar(model.get("stirrup_size", "#3"), "Stirrups")
    legs = num(model.get("stirrup_legs"), "Stirrup legs", 0, 12, default=2)
    s_st = num(model.get("stirrup_spacing"), "Stirrup spacing", 0, 48, default=0)
    nb = int(num(model.get("bot_n"), "Bottom bars", 1, 40, default=3))
    bs, bdb, bab = _bar(model.get("bot_size", "#7"), "Bottom bars")
    nt = int(num(model.get("top_n"), "Top bars", 0, 40, default=2))
    ts, tdb, tab = _bar(model.get("top_size", "#5"), "Top bars")
    Asb, Ast = nb * bab, nt * tab
    db_ = h - cover - st_db - bdb / 2          # effective depth, bottom steel
    dt_ = h - cover - st_db - tdb / 2          # effective depth, top steel (from the bottom face)
    cb, ct = cover + st_db + bdb / 2, cover + st_db + tdb / 2
    if db_ <= 0.5 * h:
        raise DesignError("Cover and bar sizes leave too little effective depth.")

    plf = sec["A"] / 144 * wc
    m = _beam.normalize({**model, "shape": "W12x26"})
    stg = m["settings"]
    stg["shear_deformation"], stg["axis"] = False, "x"
    fe = _beam._FE(m, _Proxy(plf))
    if not fe.types_present:
        raise DesignError("No loads on the beam.")
    W, labels = fe.expand(strength_combos(fe.types_present, stg))
    Mi, Mj = W @ fe.Mi, W @ fe.Mj                       # combos × elements, kip-in
    Vi, Vj = W @ fe.Vi, W @ fe.Vj
    Mall, Vall = np.concatenate([Mi, Mj], axis=1), np.concatenate([Vi, Vj], axis=1)
    xe = np.concatenate([fe.x[:-1], fe.x[1:]]) / 12      # ft
    ip, ineg = np.unravel_index(np.argmax(Mall), Mall.shape), np.unravel_index(np.argmin(Mall), Mall.shape)
    Mu_pos, Mu_neg = max(0.0, float(Mall[ip])), max(0.0, -float(Mall[ineg]))
    name = lambda i: _beam._label(labels[i])

    f_ksi = fc / 1000
    sq = math.sqrt(fc) / 1000                 # √f'c in ksi
    sq_v = min(sq, 0.1)                       # √f'c ≤ 100 psi for shear (22.5.3.1)
    checks, lims, notes = [], [], []
    stp = Steps()
    stp.head("Section")
    stp.add("Self weight", plf, "plf", f"{sec['A']:.0f} in² × {wc:g} pcf")
    stp.add("d (bottom steel)", db_, "in", f"{h:g} − {cover:g} − {st_db:g} − {bdb:g}/2")
    stp.add("β1", beta1(fc), "", "", "ACI 22.2.2.4.3")

    # ---------------- flexure
    ety = fy / ES

    def flex(tag, Mu, As, d, bc, hfc, comp, combo, x, bt):
        lay = [(As, d)] + ([comp] if comp[0] > 0 else [])
        Mn, c, et, phi = flexure(fc, fy, bc, hfc, bw, lay)
        stp.head(f"Flexure, {tag}")
        stp.add("Mu", Mu / 12, "k-ft", f"{combo} at x = {x:.2f} ft")
        stp.add("c", c, "in", "neutral axis depth from strain compatibility")
        stp.add("εt", et, "", f"0.003 (d − c)/c", "ACI 21.2.2")
        stp.add("φ", phi, "", "", "ACI Table 21.2.2")
        stp.add("φMn", phi * Mn / 12, "k-ft", "")
        checks.append(check(f"Flexure, {tag}", Mu / 12, phi * Mn / 12, "ACI 318-19 22.2, 9.5.2", "k-ft", f"{combo} at {x:.2f} ft"))
        lims.append(limit(f"Tension-controlled, {tag}", et * 1000, (ety + 0.003) * 1000, "ACI 9.3.3.1", "×10⁻³", "min", "εt ≥ εty + 0.003"))
        Asmin = max(3 * math.sqrt(fc) / (fy * 1000), 200 / (fy * 1000)) * bt * d
        Areq = _as_required(Mu, fc, fy, bc, d)
        waived = Areq is not None and As >= 4 / 3 * Areq
        stp.add("As,min", Asmin, "in²", f"max(3√f'c, 200) bw d / fy" + (", waived: As ≥ 4/3 As,req" if waived and As < Asmin else ""), "ACI 9.6.1.2")
        lims.append(limit(f"Minimum steel, {tag}", As, Asmin if not waived else min(Asmin, As), "ACI 9.6.1.2, 9.6.1.3", "in²", "min",
                          "waived, As ≥ 4/3 of required" if waived and As < Asmin else ""))
        return {"Mu": Mu / 12, "phiMn": phi * Mn / 12, "c": c, "eps_t": et, "phi": phi, "As": As, "As_req": Areq, "As_min": Asmin, "d": d}

    flex_out = {}
    flex_out["pos"] = flex("bottom steel", Mu_pos, Asb, db_, bf, hf, (Ast, ct), name(ip[0]), xe[ip[1]], bw)
    # statically determinate flange in tension: bw for As,min taken as min(bf, 2bw) (9.6.1.2)
    if Mu_neg > 1e-6:
        if nt == 0:
            raise DesignError("The beam has negative moment: provide top bars.")
        btneg = min(bf, 2 * bw) if sec["tee"] else bw
        flex_out["neg"] = flex("top steel", Mu_neg, Ast, dt_, bw, h, (Asb, cb), name(ineg[0]), xe[ineg[1]], btneg)

    # ---------------- shear
    d = db_
    sup_x = np.array([s["x"] for s in m["supports"]])
    dist = np.min(np.abs(xe[None, :] - sup_x[:, None]), axis=0)
    mask = dist >= d / 12 - float(fe.le.max()) / 12       # first node at or just inside d: conservative
    Vabs = np.abs(Vall)
    Vm = np.where(mask[None, :], Vabs, 0.0) if mask.any() else Vabs
    iv = np.unravel_index(np.argmax(Vm), Vm.shape)
    Vu = float(Vm[iv])
    # tension steel at the governing shear section: top steel where that combination's moment is hogging
    hog = float(Mall[iv]) < -1e-6 and nt > 0
    As_v, d = (Ast, dt_) if hog else (Asb, db_)
    rho_w = As_v / (bw * d)
    Av_min_s = max(0.75 * math.sqrt(fc), 50.0) * bw / (fyt * 1000)       # Av/s, in²/in
    Av = legs * st_ab
    has_st = s_st > 0 and Av > 0
    meets_min = has_st and Av / s_st >= Av_min_s - 1e-12
    Vc_cap = 5 * lam * sq_v * bw * d
    if meets_min:
        Vc = min(Vc_cap, max(2 * lam * sq_v, 8 * lam * rho_w ** (1 / 3) * sq_v) * bw * d)
        vc_txt = "max(2λ√f'c, 8λ ρw^⅓ √f'c) bw d"
    else:
        ls = min(1.0, math.sqrt(2 / (1 + d / 10)))
        Vc = min(Vc_cap, 8 * ls * lam * rho_w ** (1 / 3) * sq_v * bw * d)
        vc_txt = f"8 λs λ ρw^⅓ √f'c bw d, λs = {ls:.2f} (Av < Av,min)"
    Vs = Av * fyt * d / s_st if has_st else 0.0
    Vs_max = 8 * sq_v * bw * d
    phiv = 0.75
    stp.head("Shear")
    stp.add("Vu", Vu, "kip", f"{name(iv[0])} at x = {xe[iv[1]]:.2f} ft (d from the support or beyond)", "ACI 9.4.3.2")
    stp.add("ρw", rho_w, "", f"{As_v:.2f} / ({bw:g} × {d:.2f})" + (", top steel (hogging moment)" if hog else ""))
    stp.add("Vc", Vc, "kip", vc_txt, "ACI Table 22.5.5.1")
    if has_st:
        stp.add("Vs", Vs, "kip", f"{Av:.2f} × {fyt:g} × {d:.2f} / {s_st:g}", "ACI 22.5.8.5.3")
    stp.add("φVn", phiv * (Vc + min(Vs, Vs_max)), "kip", "0.75 (Vc + Vs)")
    checks.append(check("Shear", Vu, phiv * (Vc + min(Vs, Vs_max)), "ACI 318-19 22.5", "kip", f"{name(iv[0])} at {xe[iv[1]]:.2f} ft"))
    checks.append(check("Section size for shear", max(0.0, Vu / phiv - Vc), Vs_max, "ACI 22.5.1.2", "kip", "Vs ≤ 8√f'c bw d"))
    need_min = Vu > phiv * lam * sq_v * bw * d            # 9.6.3.1: Vu > φ λ √f'c bw d
    s_max = min(d / 2, 24.0) if max(0.0, Vu / phiv - Vc) <= 4 * sq_v * bw * d else min(d / 4, 12.0)
    if need_min or has_st:
        if need_min and not has_st:
            lims.append(limit("Minimum shear reinforcement", 0.0, Av_min_s * 12, "ACI 9.6.3.1", "in²/ft", "min", "Vu > φλ√f'c bw d: stirrups required"))
        elif has_st:
            if need_min:
                lims.append(limit("Minimum shear reinforcement", Av / s_st * 12, Av_min_s * 12, "ACI 9.6.3.4", "in²/ft", "min"))
            lims.append(limit("Stirrup spacing", s_st, s_max, "ACI 9.7.6.2.2", "in", "max"))
    # required stirrup spacing for the provided bar and legs
    s_req = None
    if Av > 0:
        Vc_a = min(Vc_cap, max(2 * lam * sq_v, 8 * lam * rho_w ** (1 / 3) * sq_v) * bw * d)
        vs_need = Vu / phiv - Vc_a
        s_req = min(s_max, Av / Av_min_s)
        if vs_need > 0:
            s_req = min(s_req, Av * fyt * d / vs_need, min(d / 2, 24.0) if vs_need <= 4 * sq_v * bw * d else min(d / 4, 12.0))
        s_req = math.floor(s_req * 2) / 2 if s_req >= 1 else s_req

    # ---------------- detailing
    def spacing(n, dbar):
        return (bw - 2 * (cover + st_db) - n * dbar) / (n - 1) if n > 1 else None

    for tag, n, dbar, used in (("bottom", nb, bdb, True), ("top", nt, tdb, Mu_neg > 1e-6)):
        sclr = spacing(n, dbar)
        if sclr is not None:
            lims.append(limit(f"Clear bar spacing, {tag}", sclr, max(1.0, dbar), "ACI 25.2.1", "in", "min"))
            if used:
                fs = 2 / 3 * fy * 1000
                cc = cover + st_db
                smax = min(15 * 40000 / fs - 2.5 * cc, 12 * 40000 / fs)
                lims.append(limit(f"Crack control spacing, {tag}", sclr + dbar, smax, "ACI 24.3.2", "in", "max", "centre to centre, fs = 2/3 fy"))

    # ---------------- deflection
    Ec = 57 * math.sqrt(fc) if lam >= 1.0 else min(wc, 145.0) ** 1.5 * 33 * math.sqrt(fc) / 1000
    n_mod = ES / Ec
    fr = 7.5 * lam * sq
    Icr_p, _ = _icr(bf, hf, bw, Asb, db_, Ast, ct, n_mod)
    Icr_n, _ = _icr(bw, h, bw, Ast, dt_, Asb, cb, n_mod) if nt else (sec["Ig"], 0)
    Mcr_p, Mcr_n = fr * sec["Ig"] / sec["yb"], fr * sec["Ig"] / sec["yt"]
    keys = fe.case_keys
    sus_frac = num(model.get("sustained_live"), "Sustained live load fraction", 0, 1, default=0.25)
    xi = num(model.get("xi"), "Time factor ξ", 0, 2, default=2.0)
    transient = [t for t in ("L", "Lr", "S", "R") if t in fe.types_present]

    def wvec(fac):
        return np.array([fac.get(t, 0.0) for (t, sp) in keys])

    Mel = np.concatenate([fe.Mi, fe.Mj], axis=1)          # cases × 2ne
    spans = []
    worst_l = worst_t = None
    ne = fe.ne
    for i in range(fe.nspans):
        a, b = fe.bounds[i], fe.bounds[i + 1]
        cant = fe.span_cant[i]
        nodes = np.where((fe.x / 12 >= a - 1e-6) & (fe.x / 12 <= b + 1e-6))[0]
        cols = np.where((xe >= a - 1e-6) & (xe <= b + 1e-6))[0]
        Lsp = (b - a) * 12

        def delta(fac, fac_ie=None):
            w = wvec(fac)
            Msp = (wvec(fac_ie or fac) @ Mel)[cols]
            dfl = (w @ fe.defl)[nodes]
            Mp, Mn_ = max(0.0, Msp.max()), max(0.0, -Msp.min())
            Iep = _ie(Mp, Mcr_p, sec["Ig"], Icr_p)
            Ien = _ie(Mn_, Mcr_n, sec["Ig"], Icr_n)
            if cant:
                Ie = Ien
            elif Mn_ > 1e-6 and Mp > 1e-6:
                Ie = 0.7 * Iep + 0.3 * Ien          # weighted for continuous spans
            else:
                Ie = Iep if Mp > 1e-6 else Ien
            # chord-relative deflection for supported spans, absolute for cantilevers
            if not cant:
                xs = fe.x[nodes]
                dfl = dfl - (dfl[0] + (dfl[-1] - dfl[0]) * (xs - xs[0]) / (xs[-1] - xs[0]))
            return dfl * E_PROXY / (Ec * Ie), Ie

        dD, IeD = delta({"D": 1.0})
        best = {"span": i + 1, "cantilever": cant, "L": b - a, "d_live": 0.0, "d_long": 0.0, "Ie": IeD, "live": ""}
        for t in transient or [None]:
            facs = {"D": 1.0, **({t: 1.0} if t else {})}
            dDL, IeDL = delta(facs)
            dSus, _ = delta({"D": 1.0, **({t: sus_frac} if t else {})}, facs)
            # immediate transient deflection = (D + L) − D, each with its own Ie
            dL = dDL - dD
            lamD = xi / (1 + 50 * (Ast if not cant else Asb) / ((bf if not cant else bw) * (db_ if not cant else dt_)))
            # after attachment of nonstructural elements: long-term of sustained + immediate live
            dLT = lamD * dSus + dL
            vl, vt = float(np.abs(dL).max()), float(np.abs(dLT).max())
            if vl >= best["d_live"]:
                best.update(d_live=vl, live=t or "", Ie=IeDL)
            if vt >= best["d_long"]:
                best.update(d_long=vt, lambda_delta=lamD)
        k = 2 if cant else 1
        best["live_limit"] = k * Lsp / stg["defl_limit_LL"]
        best["long_limit"] = k * Lsp / stg["defl_limit_TL"]
        spans.append(best)
        if worst_l is None or best["d_live"] / best["live_limit"] > worst_l["d_live"] / worst_l["live_limit"]:
            worst_l = best
        if worst_t is None or best["d_long"] / best["long_limit"] > worst_t["d_long"] / worst_t["long_limit"]:
            worst_t = best
    if transient:
        checks.append(check("Live load deflection", worst_l["d_live"], worst_l["live_limit"], "ACI Table 24.2.2", "in",
                            f"span {worst_l['span']}, L/{stg['defl_limit_LL']:g}, Ie = {worst_l['Ie']:.0f} in⁴"))
    checks.append(check("Long-term deflection", worst_t["d_long"], worst_t["long_limit"], "ACI 24.2.4, Table 24.2.2", "in",
                        f"span {worst_t['span']}, L/{stg['defl_limit_TL']:g}: λΔ × sustained + immediate live"))
    stp.head("Deflection")
    stp.add("Ec", Ec, "ksi", "57,000 √f'c" if lam >= 1.0 else "wc^1.5 × 33 √f'c", "ACI 19.2.2.1")
    stp.add("Ig", sec["Ig"], "in⁴", "")
    stp.add("Mcr (bottom tension)", Mcr_p / 12, "k-ft", f"fr Ig / yt, fr = 7.5λ√f'c = {fr * 1000:.0f} psi", "ACI 24.2.3.5")
    stp.add("Icr (bottom tension)", Icr_p, "in⁴", f"n = {n_mod:.2f}")
    stp.add("λΔ", worst_t.get("lambda_delta", 0), "", f"ξ / (1 + 50ρ'), ξ = {xi:g}", "ACI 24.2.4.1")

    # ---------------- reactions
    sw = [{"name": "D", "ref": "", "factors": {"D": 1.0}}] + [{"name": t, "ref": "", "factors": {t: 1.0}} for t in sorted(fe.types_present - {"D"})]
    reactions = []
    R = fe.R[[2 * i for i in fe.sup_nodes]]            # supports × cases
    for j, s in enumerate(m["supports"]):
        by = {}
        for (t, sp), col in zip(keys, range(len(keys))):
            by[t] = by.get(t, 0.0) + float(R[j, col])
        Ru = (W @ R[j]).max() if len(W) else 0.0
        reactions.append({"x": s["x"], "type": s["type"], "by_type": {k: round(v, 3) for k, v in by.items()}, "Ru": float(Ru), "Ru_min": float((W @ R[j]).min())})

    notes += ["Strength design per ACI 318-19 with ASCE 7-22 load combinations. Bars are taken as continuous and fully developed over the whole beam; check development, splices and cutoffs separately.",
              "Flexure uses strain compatibility with both layers of steel. Shear is checked at d from the supports; Vc follows Table 22.5.5.1 with the size effect factor where stirrups are below the minimum.",
              f"Deflection uses Ie from Table 24.2.3.5 for each load level; the long-term value is λΔ times the sustained deflection (dead + {sus_frac * 100:g}% live) plus the immediate live deflection.",
              "Torsion, deep beam behaviour, seismic detailing (Chapter 18) and development lengths are not checked."]
    ln_min = None
    simple = fe.nspans == 1 and not fe.span_cant[0] and all(s["type"] == "pin" for s in m["supports"])
    if simple:
        ln_min = m["length"] * 12 / 16 * (0.4 + fy / 100)
        notes.append(f"Minimum depth without a deflection calculation for a simply supported beam: {ln_min:.1f} in (ACI Table 9.3.1.1); h = {h:g} in.")
    if sec["tee"] and flex_out["pos"]["c"] * beta1(fc) > hf:
        notes.append("The compression block extends below the flange at positive moment.")

    allc = checks + lims
    ok = all(c["ok"] for c in allc)
    gov = max(checks, key=lambda c: c["dcr"])
    out = {
        "ok": ok, "dcr": gov["dcr"], "governing": gov["name"], "checks": checks, "limits": lims,
        "section": {**sec, "d": db_, "d_top": dt_, "plf": plf, "cover": cover},
        "bars": {"bottom": f"{nb} {bs}", "top": f"{nt} {ts}" if nt else "none", "As_bot": Asb, "As_top": Ast,
                 "stirrups": f"{st_size} × {legs:g} legs at {s_st:g} in" if has_st else "none", "bot_n": nb, "top_n": nt, "bot_db": bdb, "top_db": tdb, "st_db": st_db},
        "flexure": flex_out, "shear": {"Vu": Vu, "Vc": Vc, "Vs": Vs, "phiVn": phiv * (Vc + min(Vs, Vs_max)), "s_max": s_max, "s_required": s_req,
                                       "min_required": bool(need_min), "Av_min_per_ft": Av_min_s * 12},
        "deflection": {"Ec": Ec, "Ig": sec["Ig"], "Icr_pos": Icr_p, "Icr_neg": Icr_n, "Mcr_pos": Mcr_p / 12, "Mcr_neg": Mcr_n / 12, "spans": spans},
        "reactions": reactions, "min_depth": ln_min, "length": m["length"],
        "supports": m["supports"], "steps": stp.list(), "notes": notes,
    }
    if diagrams:
        nel = fe.ne
        step = max(1, nel // 240)
        idx = sorted(set(list(range(0, nel, step)) + [nel - 1]))
        x, Mmax, Mmin, Vmax, Vmin = [], [], [], [], []
        for e in idx:
            for xv, col in ((fe.x[e] / 12, e), (fe.x[e + 1] / 12, nel + e)):
                x.append(round(float(xv), 4))
                Mmax.append(round(float(Mall[:, col].max()) / 12, 3))
                Mmin.append(round(float(Mall[:, col].min()) / 12, 3))
                Vmax.append(round(float(Vall[:, col].max()), 3))
                Vmin.append(round(float(Vall[:, col].min()), 3))
        out["diagrams"] = {"x": x, "M_max": Mmax, "M_min": Mmin, "V_max": Vmax, "V_min": Vmin,
                           "phiMn_pos": flex_out["pos"]["phiMn"], "phiMn_neg": flex_out.get("neg", {}).get("phiMn")}
    return out


def design(model: dict) -> dict:
    """Suggest bar layouts and a stirrup spacing for the section and loads given."""
    base = analyze({**model, "bot_n": 2, "bot_size": "#11", "top_n": 2, "top_size": "#11"}, diagrams=False)
    sec = _section(model)
    cover = num(model.get("cover"), "Clear cover", 0.75, 6, default=1.5)
    _, st_db, _ = _bar(model.get("stirrup_size", "#3"), "Stirrups")
    opts = {}
    for face, key in (("bottom", "pos"), ("top", "neg")):
        Mu = base["flexure"].get(key, {}).get("Mu", 0.0)
        rows = []
        for size in ("#4", "#5", "#6", "#7", "#8", "#9", "#10", "#11"):
            dbar, ab = BARS[size]
            nmax = int((sec["bw"] - 2 * (cover + st_db) + max(1.0, dbar)) // (dbar + max(1.0, dbar)))
            for n in range(2, max(2, nmax) + 1):
                trial = {**model, f"{'bot' if face == 'bottom' else 'top'}_n": n, f"{'bot' if face == 'bottom' else 'top'}_size": size}
                if face == "bottom":
                    trial.update(top_n=2, top_size="#11") if base["flexure"].get("neg") else None
                else:
                    trial.update(bot_n=2, bot_size="#11")
                try:
                    r = analyze(trial, diagrams=False)
                except DesignError:
                    continue
                tag = "bottom steel" if face == "bottom" else "top steel"
                rel = [c for c in r["checks"] + r["limits"] if tag in c["name"] or f", {face}" in c["name"]]
                if rel and all(c["ok"] for c in rel):
                    fl = r["flexure"][key] if key in r["flexure"] else None
                    rows.append({"n": n, "size": size, "As": n * ab, "phiMn": fl["phiMn"] if fl else None,
                                 "dcr": (fl["Mu"] / fl["phiMn"]) if fl and fl["phiMn"] else 0.0})
                    break
        if Mu <= 1e-6:
            rows = []
        rows.sort(key=lambda r: r["As"])
        opts[face] = {"Mu": Mu, "options": rows[:5]}
    return {"bottom": opts["bottom"], "top": opts["top"], "stirrup_spacing": base["shear"]["s_required"],
            "stirrups_required": base["shear"]["min_required"]}
