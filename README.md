# Spanwise

[![Deploy to Render](https://render.com/images/deploy-to-render-button.svg)](https://render.com/deploy?repo=https://github.com/jessebluestein/steel_beam_designer/tree/claude/funny-gauss-rzzy9j)

A structural design suite in the browser: steel to **AISC 360-22 (LRFD)**, concrete to **ACI 318-19**,
wood to the **NDS (ASD)** and **SDPWS**, masonry to **TMS 402**, loads to **ASCE 7-22**, plus foundations,
retaining walls and analysis tools. Live diagrams, step-by-step calculations and printable calc sheets.
Every steel beam also gets wood alternatives (sawn lumber, glulam, LVL, PSL), and the beam page can switch to a wood beam design.

| Module | What it checks |
|---|---|
| **Beam** | Continuous beams, cantilevers and fixed ends by finite elements; span-by-span pattern live load; flexure (F2–F9) with Cb from the moment diagram and bracing on either flange; shear (G2–G5); live and total deflection; web local yielding and crippling (J10); reactions by load type. W, HP, M, S, C, MC, WT, rectangular and round HSS, pipe; strong or weak axis. |
| **Wood alternatives** | Shown beside every steel beam: the lightest passing DF-L sawn lumber (dimension, 4x, Beams & Stringers), 24F-V4/V8 glulam and generic 2.0E LVL / 2.2E PSL for the same spans, supports, loads and bracing. NDS ASD with ASCE 7-22 2.4 combinations: bending with CD, CM, CF/CV, CL (beam stability, 3.3.3), shear, live and total deflection, creep (Kcr), bearing length; a full calc sheet for any option. |
| **Composite beam** | AISC 360-22 Chapter I: effective width, stud strength Qn with Rg/Rp by deck geometry (I8.2a), plastic stress distribution with the PNA in the slab, flange or web, construction stage, 25 % minimum composite, stud and deck detailing limits, camber, lower-bound deflection; sizes the lightest W and stud count. |
| **Floor vibration** | AISC Design Guide 11 (2nd Ed.) walking excitation: beam, girder and combined natural frequency, effective panel weight, peak acceleration against the occupancy limit. |
| **Angle lintel** | Single angle over a masonry opening: F10 yielding, lateral-torsional buckling and leg local buckling about the geometric axis, shear, 45° arching or full-height masonry load, TMS 402 L/600 ≤ 0.3 in deflection, bearing and seat width; sizes the lightest angle. |
| **Column** | Flexural, torsional and flexural-torsional buckling (E3, E4), single angles (E5), slender elements (E7); biaxial bending; H1 interaction; B1 amplification (Appendix 8); P–M diagram and column curve. |
| **Moment frame** | 1–6 bays, 1–8 stories, fixed or pinned bases. Direct Analysis Method (C2): rigorous second-order analysis with P-Δ and P-δ, 0.8τb stiffness reduction, notional loads; leaning columns; H1 checks of every beam and column with Cb from the moment diagram; beam deflection; wind drift and ASCE 7 seismic drift with the stability coefficient θ; auto-sizing per story. |
| **Braced frame** | Concentrically braced frames with X, chevron or single-diagonal bracing in any bays: pinned beams and braces, continuous columns; the same DAM analysis; brace compression (Lc = L/2 for connected X braces), tension yield and slenderness; beam-columns, drift and auto-sizing as above. |
| **Tension member** | Yielding and rupture (D2) with net area and Table D3.1 shear lag. |
| **Shear tab** | Conventional single-plate connection (Manual Part 10): eccentric bolt group, bolt bearing and tearout, plate shear yielding/rupture, block shear, plate flexure, weld, beam web. |
| **Double angle** | All-bolted double-angle shear connection (Manual Part 10): bolts in double shear through the web and single shear to the support, bearing and tearout, angle shear yielding, rupture and block shear, coped-beam checks. |
| **Moment connection** | Bolted flange-plate moment connection (Manual Part 12): beam flange rupture (F13.1), bolts, plate tension, compression and block shear, welds; column flange local bending, web yielding, crippling, compression buckling and panel zone shear (J10). |
| **Bolt group** | Instantaneous center of rotation (Manual Part 7) and elastic methods, any load angle. |
| **Weld group** | Instantaneous center of rotation with the directional strength increase (Manual Part 8) and elastic method. |
| **Base plate** | Design Guide 1: axial, small and large eccentricity, uplift, anchor rod tension and shear, auto-sizing. |
| **Bearing plate** | Beam bearing on concrete or masonry (Manual Part 14) with J10 web checks. |
| **Calc package** | Press **Package** in any module to snapshot a calc; the package page re-runs them all and prints one set with a cover sheet, index and overall pass/fail. |
| **Shapes** | All 2,299 shapes in AISC Shapes Database v16.0. |

### Loads (ASCE 7-22)

| Module | What it does |
|---|---|
| **Load build-up** | Dead and live load assemblies from a library of common weights and Table 4.3-1 minimum live loads; sloped-roof conversion; line loads on members from tributary widths. |
| **Seismic base shear** | Equivalent Lateral Force (12.8): Ta, Cs with its limits, vertical distribution, story shears, overturning, diaphragm forces Fpx, Seismic Design Category. |
| **Wind loads** | Directional Procedure for the MWFRS (Ch. 26, 27): Kz, Ke, qz, wall and roof pressures with internal pressure, story forces, 27.1.5 minimum. |
| **Wind C&C** | Components and cladding, Chapter 30 Part 1 (h ≤ 60 ft): wall and roof zones by effective wind area, zone width a. Steep-gable GCp tables are flagged for verification. |
| **Snow loads** | Flat and sloped roof snow, minimum pm, unbalanced gable loads, leeward and windward drifts, parapet drifts, sliding snow, rain-on-snow. |
| **Rigid diaphragm** | Story shear to walls and frames with inherent and accidental torsion; centre of rigidity; torsional irregularity ratio and Ax; 100% + 30% option. |
| **Wall anchorage** | 12.11 out-of-plane wall force and anchorage force with ka for flexible diaphragms. |
| **Component seismic force** | Chapter 13 Fp with Hf, Rμ, CAR, Rpo; vertical force; anchor tension and shear for a floor-mounted unit. |
| **Live load reduction** | 4.7 floor and 4.8 roof live load reduction for a list of members. |

### Concrete, masonry and wood

| Module | What it checks |
|---|---|
| **Concrete beam** | ACI 318-19 multi-span beams: flexure by strain compatibility (rectangular and tee), φ by strain, minimum steel, one-way shear with the size effect and stirrups, bar spacing and crack control, deflection with Ie and long-term multipliers; suggests bar layouts. |
| **Concrete column** | P-M-M interaction by strain compatibility with a true biaxial solver, rectangular and circular sections, nonsway moment magnification, detailing limits. |
| **Rebar development** | Tension and compression development, Class A/B laps, hooks and headed bars for #3 to #18. |
| **Concrete slender wall** | Tilt-up or cast-in-place panels out of plane by the 11.8 alternative method: P-delta moment, φMn with axial load, cracking, service deflection. |
| **Masonry wall** | TMS 402 strength design of reinforced CMU walls out of plane with second-order moments, axial stress limits and service deflection. |
| **Masonry lintel** | TMS 402 reinforced CMU lintels: arching wall load, flexure, 1.3 Mcr, shear and stirrups, deflection. |
| **Concrete shear wall** | ACI 318-19 in-plane walls: P-M interaction, shear with Chapter 18 amplification for special walls, boundary element triggers, shear friction. |
| **Masonry shear wall** | TMS 402 in-plane strength design: flexure with axial load, shear, maximum reinforcement and prescriptive seismic detailing by wall type. |
| **Wood beam** | The beam page's wood mode: sawn, glulam, LVL and PSL with CD, CM, CF/CV, CL, shear, deflection with creep and bearing. |
| **Wood column** | NDS columns: CP, combined bending and axial (3.9), eccentricity, built-up columns, sizing. |
| **Wood shear wall** | SDPWS-2021 segmented shear walls: unit shear, aspect ratio factors, chords and holdowns, deflection and drift, anchor bolts, sizing. |
| **Flitch beam** | Steel plates bolted between wood plies: load sharing by stiffness, wood and plate checks, bolt pattern by NDS yield limits. |
| **Wood ledger** | Ledgers bolted to concrete or masonry or lag screwed to studs for gravity and diaphragm shear. |

### Foundations and earth retention

| Module | What it checks |
|---|---|
| **Spread footing** | Soil bearing with biaxial eccentricity and partial contact, overturning, sliding, uplift, one-way and punching shear with unbalanced moment, flexure, development; sizing. |
| **Wall footing** | Strip footings under concrete or masonry walls with the same checks. |
| **Pole footing** | IBC 1807.3 embedment of poles, constrained and unconstrained. |
| **Pile group** | Pile reactions under a rigid cap for axial load and biaxial moment, any layout. |
| **Slab on grade load** | Westergaard interior, edge and corner stresses for a post or wheel load; punching and bearing. |
| **Beam on elastic foundation** | Winkler springs with lift-off: soil pressure, moment, shear and settlement. |
| **Retaining wall** | Cantilevered or restrained walls with concrete or CMU stems: overturning, sliding, bearing, stem, toe, heel and key design, seismic increment; sizing. |

### Analysis and other steel tools

| Module | What it does |
|---|---|
| **Beam torsion** | AISC Design Guide 9: warping and pure torsion stresses in W shapes combined with bending, and the angle of twist, for any torque pattern and end restraint. |
| **General beam analysis** | Moments, shears, reactions and deflections for any material with a typed E and I. |
| **2D frame & truss** | Free-form plane frames and trusses with end releases, truss and frame templates, second-order analysis, AISC member checks (LRFD or ASD), reactions and deflected shape. |
| **Section properties** | Built-up sections from rolled shapes, plates and rounds: centroid, I, S, Z, principal axes. |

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

`python -m pytest tests -q` runs the validation suite (45 cases), including:

| Case | Published | Spanwise |
|---|---|---|
| W18x50 φMp, AISC Example F.1-1A | 378.8 kip-ft | 378.8 |
| W18x50 Lb = 11.67 ft, Cb = 1, Example F.1-2A | 302 kip-ft | 302.4 |
| W21x48 flange local buckling, Example F.3A | 397.7 kip-ft | 397.9 |
| W14x132 Lc = 30 ft, Manual Table 4-1a | 892 kip | 893 |
| W14x90 Lc = 15 ft, Manual Table 4-1a | 1000 kip | 1003 |
| W14x99 beam-column, Example H.1A | 0.928 | 0.929 |
| Bolt group C, n = 3, ex = 3 in., Table 7-6 | 1.75 | 1.75 |
| Two weld lines, concentric, Table 8-4 | C = 3.71 | 3.71 |
| 3/4 in stud, solid slab, Manual Table 3-21 | 21.5 / 17.1 kip | 21.5 / 17.1 |
| L6x4x1/2 connected by the short leg, E5 | 77.0 kip | 77.0 |
| Closed-form beam cases (simple, cantilever, two-span) | Manual Table 3-23 | within 0.2 % |

The beam module reproduces the validated Steel Beam Designer engine exactly on the
five-beam example project (`examples/example-project.json`).

## Limitations

Frames: AISC 341 seismic detailing (SMF/IMF/SCBF requirements, capacity design, expected-strength
brace forces) is not checked, live load is not patterned in frames, and panel zone deformation is not modeled.
Wood: DF-L species and generic SCL values only; verify proprietary products against their evaluation reports.

Not checked in the steel beam module: ponding, continuous composite beams, slender-web girders (F5),
single-angle principal-axis flexure for unbraced unequal-leg angles, concrete anchorage (ACI 318 Chapter 17), and support-side checks of
connections. The engineer of record is responsible for the design.

## Project layout

```
steeldesign/          engine (pure Python + numpy)
  members.py          member strength for every AISC shape family (Ch. D–G)
  beam.py             beam FE analysis and checks
  column.py           columns and beam-columns (Ch. E, F, H, App. 8)
  tension.py          tension members (Ch. D)
  combos.py           ASCE 7-22 load combinations
  composite.py        composite beams (Ch. I)
  vibration.py        floor vibration (Design Guide 11)
  lintel.py           single-angle lintels (F10)
  frame2d.py          plane frame solver with end releases and P-Δ / P-δ
  frames.py           moment and braced frames (Direct Analysis Method, drift)
  wood.py             wood beams per the NDS (ASD)
  woodcolumn.py, woodshearwall.py             wood columns (NDS) and shear walls (SDPWS)
  concretebeam.py, concretecolumn.py, rebardev.py   ACI 318-19
  slenderwall.py, masonrywall.py              out-of-plane walls (ACI 318 11.8, TMS 402)
  footing.py, polefooting.py, foundtools.py   footings, pole embedment, piles, slab on grade, elastic foundation
  retainingwall.py    cantilevered and restrained retaining walls
  seismic.py, wind.py, windcc.py, snow.py, diaphragm.py, asce7tools.py, loadgroups.py   ASCE 7-22 loads
  torsion.py, genbeam.py, sectionprops.py     torsion (DG9), general beam analysis, section properties
  connections/        bolts, welds, shear tab, double angle, moment (BFP), base plate, bearing plate
  data/shapes.json    AISC Shapes Database v16.0
server/app.py         FastAPI JSON API + static site
web/                  landing page and single-page app (vanilla JS, no build step)
tests/                validation suite
tools/build_shapes.py rebuilds the shape database
steel_beam_analysis/  legacy LaTeX report generator (see LEGACY_README.md)
```

Shape data: AISC Shapes Database v16.0, as packaged in the Apache-2.0 `steelpy` project.
