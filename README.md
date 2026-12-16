# Steel Designer

Design steel beams, columns, tension members and connections to **AISC 360-22 (LRFD)** with
**ASCE 7-22** load combinations, in a fast web app with live diagrams and printable calc sheets.

| Module | What it checks |
|---|---|
| **Beam** | Continuous beams, cantilevers and fixed ends by finite elements; span-by-span pattern live load; flexure (F2–F9) with Cb from the moment diagram and bracing on either flange; shear (G2–G5); live and total deflection; web local yielding and crippling (J10); reactions by load type. W, HP, M, S, C, MC, WT, rectangular and round HSS, pipe; strong or weak axis. |
| **Column** | Flexural, torsional and flexural-torsional buckling (E3, E4), single angles (E5), slender elements (E7); biaxial bending; H1 interaction; B1 amplification (Appendix 8); P–M diagram and column curve. |
| **Tension member** | Yielding and rupture (D2) with net area and Table D3.1 shear lag. |
| **Shear tab** | Conventional single-plate connection (Manual Part 10): eccentric bolt group, bolt bearing and tearout, plate shear yielding/rupture, block shear, plate flexure, weld, beam web. |
| **Bolt group** | Instantaneous center of rotation (Manual Part 7) and elastic methods, any load angle. |
| **Weld group** | Instantaneous center of rotation with the directional strength increase (Manual Part 8) and elastic method. |
| **Base plate** | Design Guide 1: axial, small and large eccentricity, uplift, anchor rod tension and shear, auto-sizing. |
| **Bearing plate** | Beam bearing on concrete or masonry (Manual Part 14) with J10 web checks. |
| **Shapes** | All 2,299 shapes in AISC Shapes Database v16.0. |

Every module reports demand, capacity, DCR, governing load combination and the AISC equation
number, and prints a letter-size calc sheet from the browser.

## Quick start

```bash
python3 -m venv venv && source venv/bin/activate
pip install -r requirements.txt
uvicorn server.app:app --reload
```

Open http://127.0.0.1:8000 for the website and http://127.0.0.1:8000/app for the app.
The JSON API is documented at http://127.0.0.1:8000/docs.

## Using the engine from Python

```python
from steeldesign import beam, column
from steeldesign.connections import bolts

r = beam.analyze({
    "shape": "W16x31", "length": 24,
    "supports": [{"x": 0, "type": "pin"}, {"x": 24, "type": "pin"}],
    "dist_loads": [{"type": "D", "x1": 0, "x2": 24, "w1": 0.36},
                   {"type": "L", "x1": 0, "x2": 24, "w1": 0.80}],
    "bracing": {"top": {"mode": "continuous"}, "bottom": {"mode": "supports"}},
})
print(r["ok"], r["checks"])               # DCRs for flexure, shear, deflection, web
print(beam.design(r["model"], count=5))   # lightest passing W shapes

c = column.analyze({"shape": "W10x33", "height": 12,
                    "loads": [{"type": "D", "P": 45}, {"type": "L", "P": 60, "Mx_top": 12}]})
print(c["gov"])

C, ic = bolts.bolt_group_C(bolts.grid(4, 1, s=3), ex=3)   # AISC Manual Table 7-6
```

Beam inputs also accept the project-file format used by the Steel Beam Designer app
(`dist` with `psf` × `trib`, `points`), see `examples/example-project.json`. The app's
**Open/Save** buttons read and write that format.

## Units and conventions

- Inputs: feet for member lengths, inches for connection geometry, kips, kip-ft, ksi, psf.
- Loads positive downward; sagging moment positive (top flange in compression).
- Load types: `D`, `L`, `Lr`, `S`, `R`, `W`, `E` (enter seismic as QE; ρ or Ω0 and 0.2 SDS D are applied).
- Strength checks use ASCE 7-22 LRFD combinations; deflections use ASD combinations
  (live: L, Lr or 0.7S alone; total: gravity and wind combinations). Cantilevers use 2L.

## Validation

`python -m pytest tests -q` runs the validation suite (27 cases), including:

| Case | Published | Steel Designer |
|---|---|---|
| W18x50 φMp, AISC Example F.1-1A | 378.8 kip-ft | 378.8 |
| W18x50 Lb = 11.67 ft, Cb = 1, Example F.1-2A | 302 kip-ft | 302.4 |
| W21x48 flange local buckling, Example F.3A | 397.7 kip-ft | 397.9 |
| W14x132 Lc = 30 ft, Manual Table 4-1a | 892 kip | 893 |
| W14x90 Lc = 15 ft, Manual Table 4-1a | 1000 kip | 1003 |
| W14x99 beam-column, Example H.1A | 0.928 | 0.929 |
| Bolt group C, n = 3, ex = 3 in., Table 7-6 | 1.75 | 1.75 |
| Two weld lines, concentric, Table 8-4 | C = 3.71 | 3.71 |
| Closed-form beam cases (simple, cantilever, two-span) | Manual Table 3-23 | within 0.2 % |

The beam module reproduces the validated Steel Beam Designer engine exactly on the
five-beam example project (`examples/example-project.json`).

## Limitations

Not checked: torsion, floor vibration, ponding, composite action, slender-web girders (F5),
single-angle flexure (F10), concrete anchorage (ACI 318 Chapter 17), and support-side checks of
connections. The engineer of record is responsible for the design.

## Project layout

```
steeldesign/          engine (pure Python + numpy)
  members.py          member strength for every AISC shape family (Ch. D–G)
  beam.py             beam FE analysis and checks
  column.py           columns and beam-columns (Ch. E, F, H, App. 8)
  tension.py          tension members (Ch. D)
  combos.py           ASCE 7-22 load combinations
  connections/        bolts, welds, shear tab, base plate, bearing plate
  data/shapes.json    AISC Shapes Database v16.0
server/app.py         FastAPI JSON API + static site
web/                  landing page and single-page app (vanilla JS, no build step)
tests/                validation suite
tools/build_shapes.py rebuilds the shape database
steel_beam_analysis/  legacy LaTeX report generator (see LEGACY_README.md)
```

Shape data: AISC Shapes Database v16.0, as packaged in the Apache-2.0 `steelpy` project.
