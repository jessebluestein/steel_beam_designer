"""Steel Designer web server: JSON API over the steeldesign engine plus the static site.

Run:  uvicorn server.app:app --reload        (from the repository root)
Then open http://127.0.0.1:8000/
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import numpy as np  # noqa: E402
from fastapi import Body, FastAPI, HTTPException, Request  # noqa: E402
from fastapi.middleware.gzip import GZipMiddleware  # noqa: E402
from fastapi.responses import FileResponse, JSONResponse  # noqa: E402
from fastapi.staticfiles import StaticFiles  # noqa: E402

from steeldesign import beam, column, composite, lintel, materials, shapes, tension, vibration, wood, frames, seismic, wind, diaphragm, asce7tools, concretebeam, sectionprops, footing, polefooting, genbeam, woodcolumn, woodshearwall, foundtools, torsion, retainingwall, slenderwall, masonrywall, loadgroups, concretecolumn, rebardev, snow, windcc, concreteshearwall, masonryshearwall, framegen, flitch, woodledger, masonrybeam  # noqa: E402
from steeldesign.combos import LOAD_TYPES  # noqa: E402
from steeldesign.common import DesignError  # noqa: E402
from steeldesign.connections import (base_plate, bearing_plate, bolts, double_angle, moment_bfp, shear_tab,  # noqa: E402
                                     welds)
from steeldesign.version import __version__  # noqa: E402

WEB = ROOT / "web"

app = FastAPI(title="Steel Designer API", version=__version__,
              description="AISC 360-22 / ASCE 7-22 steel member and connection design.")
app.add_middleware(GZipMiddleware, minimum_size=1000)


def clean(o):
    """Make results JSON-safe (numpy types, NaN/inf)."""
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, np.ndarray):
        return clean(o.tolist())
    if isinstance(o, (np.floating, float)):
        v = float(o)
        return v if math.isfinite(v) else None
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.bool_):
        return bool(o)
    return o


@app.exception_handler(DesignError)
async def design_error(_: Request, exc: DesignError):
    return JSONResponse(status_code=400, content={"error": str(exc)})


def run(fn, *a, **k):
    try:
        return clean(fn(*a, **k))
    except DesignError:
        raise
    except (KeyError, TypeError, ValueError, ZeroDivisionError) as e:  # bad input shape
        raise HTTPException(status_code=400, detail=f"Invalid input: {e}")


# ----------------------------------------------------------------------------- meta
@app.get("/api/health")
def health():
    return {"ok": True, "version": __version__}


@app.get("/api/meta")
def meta():
    return {
        "version": __version__,
        "load_types": LOAD_TYPES,
        "grades": materials.GRADES,
        "default_grade": materials.DEFAULT_GRADE,
        "plate_grades": materials.PLATE_GRADES,
        "rod_grades": materials.ROD_GRADES,
        "bolt_grades": {k: v["label"] for k, v in bolts.BOLT_GRADES.items()},
        "bolt_diameters": bolts.DIAMETERS,
        "families": shapes.FAMILY_LABELS,
        "beam_families": list(beam.BEAM_FAMILIES),
        "column_families": list(column.COLUMN_FAMILIES),
        "shear_lag": tension.SHEAR_LAG,
        "codes": {"steel": "AISC 360-22", "loads": "ASCE 7-22", "manual": "AISC Steel Construction Manual, 16th Ed."},
    }


_LIST_KEYS = ("W", "A", "d", "bf", "tw", "tf", "Ht", "B", "tdes", "OD", "b", "t", "Ix", "Iy", "Zx", "Sx",
              "rx", "ry", "Zy", "Sy", "J")


@app.get("/api/shapes")
def list_shapes(family: str | None = None):
    fams = [f.strip() for f in family.split(",")] if family else None
    return [{"shape": s["shape"], "family": s["family"], **{k: s[k] for k in _LIST_KEYS if s.get(k) is not None}}
            for s in shapes.all_shapes(fams)]


@app.get("/api/shapes/{name:path}")
def get_shape(name: str):
    return clean(shapes.get(name))


# ----------------------------------------------------------------------------- members
@app.post("/api/beam/analyze")
def beam_analyze(model: dict = Body(...)):
    return run(beam.analyze, model)


@app.post("/api/beam/design")
def beam_design(payload: dict = Body(...)):
    model = payload.get("model") or payload
    fams = tuple(payload.get("families") or ["W"])
    return run(beam.design, model, families=fams, min_depth=payload.get("min_depth"),
               max_depth=payload.get("max_depth"), count=int(payload.get("count") or 8))


@app.post("/api/column/analyze")
def column_analyze(model: dict = Body(...)):
    return run(column.analyze, model)


@app.post("/api/composite/analyze")
def composite_analyze(model: dict = Body(...)):
    return run(composite.analyze, model)


@app.post("/api/composite/design")
def composite_design(payload: dict = Body(...)):
    model = payload.get("model") or payload
    return run(composite.design, model, min_depth=payload.get("min_depth"),
               max_depth=payload.get("max_depth"), count=int(payload.get("count") or 8))


@app.post("/api/loads/seismic")
def loads_seismic(model: dict = Body(...)):
    return run(seismic.analyze, model)


@app.get("/api/loads/seismic/meta")
def loads_seismic_meta():
    return seismic.meta()


@app.post("/api/loads/wind")
def loads_wind(model: dict = Body(...)):
    return run(wind.analyze, model)


@app.post("/api/footing/spread")
def footing_spread(model: dict = Body(...)):
    return run(footing.analyze, model)


@app.post("/api/footing/spread/design")
def footing_spread_design(payload: dict = Body(...)):
    return run(footing.design, payload.get("model") or payload, count=int(payload.get("count") or 3))


@app.post("/api/footing/wall")
def footing_wall(model: dict = Body(...)):
    return run(footing.analyze_wall, model)


@app.post("/api/footing/wall/design")
def footing_wall_design(payload: dict = Body(...)):
    return run(footing.design_wall, payload.get("model") or payload)


@app.post("/api/polefooting")
def polefooting_analyze(model: dict = Body(...)):
    return run(polefooting.analyze, model)


@app.post("/api/polefooting/design")
def polefooting_design(payload: dict = Body(...)):
    return run(polefooting.design, payload.get("model") or payload)


@app.post("/api/woodcolumn")
def woodcolumn_analyze(model: dict = Body(...)):
    return run(woodcolumn.analyze, model)


@app.post("/api/woodcolumn/design")
def woodcolumn_design(payload: dict = Body(...)):
    return run(woodcolumn.design, payload.get("model") or payload, kinds=payload.get("kinds"),
               max_d=payload.get("max_d"), max_b=payload.get("max_b"))


@app.get("/api/woodcolumn/catalog")
def woodcolumn_catalog():
    return clean(woodcolumn.catalog_summary())


@app.post("/api/woodshearwall")
def woodshearwall_analyze(model: dict = Body(...)):
    return run(woodshearwall.analyze, model)


@app.post("/api/woodshearwall/design")
def woodshearwall_design(payload: dict = Body(...)):
    return run(woodshearwall.design, payload.get("model") or payload, count=int(payload.get("count") or 6))


@app.get("/api/woodshearwall/options")
def woodshearwall_options():
    return clean(woodshearwall.options())


@app.post("/api/foundation/pile-group")
def foundation_pile_group(model: dict = Body(...)):
    return run(foundtools.pile_group, model)


@app.post("/api/foundation/slab-point-load")
def foundation_slab(model: dict = Body(...)):
    return run(foundtools.slab_point_load, model)


@app.post("/api/foundation/elastic-beam")
def foundation_boef(model: dict = Body(...)):
    return run(foundtools.boef, model)


@app.post("/api/torsion")
def torsion_analyze(model: dict = Body(...)):
    return run(torsion.analyze, model)


@app.post("/api/retainingwall")
def retainingwall_analyze(model: dict = Body(...)):
    return run(retainingwall.analyze, model)


@app.post("/api/retainingwall/design")
def retainingwall_design(payload: dict = Body(...)):
    return run(retainingwall.design, payload.get("model") or payload, count=int(payload.get("count") or 4))


@app.post("/api/walls/concrete-slender")
def walls_concrete_slender(model: dict = Body(...)):
    return run(slenderwall.analyze, model)


@app.post("/api/walls/masonry")
def walls_masonry(model: dict = Body(...)):
    return run(masonrywall.analyze, model)


@app.post("/api/loads/groups")
def loads_groups(model: dict = Body(...)):
    return run(loadgroups.analyze, model)


@app.get("/api/loads/groups/library")
def loads_groups_library():
    return loadgroups.library()


@app.post("/api/concrete/column")
def concrete_column(model: dict = Body(...)):
    return run(concretecolumn.analyze, model)


@app.post("/api/concrete/rebar-development")
def concrete_rebar_development(model: dict = Body(...)):
    return run(rebardev.analyze, model)


@app.post("/api/loads/snow")
def loads_snow(model: dict = Body(...)):
    return run(snow.analyze, model)


@app.post("/api/loads/windcc")
def loads_windcc(model: dict = Body(...)):
    return run(windcc.analyze, model)


@app.post("/api/walls/concrete-shear")
def walls_concrete_shear(model: dict = Body(...)):
    return run(concreteshearwall.analyze, model)


@app.post("/api/walls/masonry-shear")
def walls_masonry_shear(model: dict = Body(...)):
    return run(masonryshearwall.analyze, model)


@app.post("/api/frame2d")
def frame2d_general(model: dict = Body(...)):
    return run(framegen.analyze, model)


@app.post("/api/wood/flitch")
def wood_flitch(model: dict = Body(...)):
    return run(flitch.analyze, model)


@app.post("/api/wood/ledger")
def wood_ledger(model: dict = Body(...)):
    return run(woodledger.analyze, model)


@app.post("/api/walls/masonry-beam")
def masonry_beam(model: dict = Body(...)):
    return run(masonrybeam.analyze, model)


@app.post("/api/general-beam")
def general_beam(model: dict = Body(...)):
    return run(genbeam.analyze, model)


@app.post("/api/section-properties")
def section_properties(model: dict = Body(...)):
    return run(sectionprops.analyze, model)


@app.post("/api/concrete/beam")
def concrete_beam(model: dict = Body(...)):
    return run(concretebeam.analyze, model)


@app.post("/api/concrete/beam/design")
def concrete_beam_design(model: dict = Body(...)):
    return run(concretebeam.design, model)


@app.post("/api/loads/diaphragm")
def loads_diaphragm(model: dict = Body(...)):
    return run(diaphragm.analyze, model)


@app.post("/api/loads/wall-anchorage")
def loads_wall_anchorage(model: dict = Body(...)):
    return run(asce7tools.wall_anchorage, model)


@app.post("/api/loads/component")
def loads_component(model: dict = Body(...)):
    return run(asce7tools.component, model)


@app.post("/api/loads/live-reduction")
def loads_live_reduction(model: dict = Body(...)):
    return run(asce7tools.live_reduction, model)


@app.get("/api/loads/live-reduction/meta")
def loads_live_reduction_meta():
    return asce7tools.meta()


@app.post("/api/frame/analyze")
def frame_analyze(model: dict = Body(...)):
    return run(frames.analyze, model)


@app.post("/api/frame/design")
def frame_design(payload: dict = Body(...)):
    model = payload.get("model") or payload
    return run(frames.design, model, beam_depth_max=payload.get("beam_depth_max"))


@app.post("/api/wood/alternatives")
def wood_alternatives(payload: dict = Body(...)):
    model = payload.get("model") or payload
    return run(wood.alternatives, model, kinds=payload.get("kinds"), wet=bool(payload.get("wet")),
               max_depth=payload.get("max_depth"), per_kind=int(payload.get("per_kind") or 2))


@app.get("/api/wood/catalog")
def wood_catalog():
    return clean({"members": [{k: c[k] for k in ("name", "kind", "b", "d", "grade", "plf")} for c in wood.catalog()],
                  "grades": {k: list(v) for k, v in wood.GRADES.items()}, "labels": wood.KIND_LABEL})


@app.post("/api/wood/check")
def wood_check(payload: dict = Body(...)):
    return run(wood.check_member, payload.get("model") or {}, payload.get("member") or {}, wet=bool(payload.get("wet")))


@app.post("/api/lintel")
def lintel_analyze(model: dict = Body(...)):
    return run(lintel.analyze, model)


@app.post("/api/lintel/design")
def lintel_design(payload: dict = Body(...)):
    return run(lintel.design, payload.get("model") or payload, count=int(payload.get("count") or 8))


@app.post("/api/vibration")
def vibration_analyze(model: dict = Body(...)):
    return run(vibration.analyze, model)


@app.post("/api/column/design")
def column_design(payload: dict = Body(...)):
    model = payload.get("model") or payload
    fams = tuple(payload.get("families") or ["W"])
    return run(column.design, model, families=fams, min_depth=payload.get("min_depth"),
               max_depth=payload.get("max_depth"), count=int(payload.get("count") or 8),
               square_only=bool(payload.get("square_only")))


@app.post("/api/tension/analyze")
def tension_analyze(model: dict = Body(...)):
    return run(tension.analyze, model)


# ----------------------------------------------------------------------------- connections
@app.post("/api/connections/shear-tab")
def conn_shear_tab(model: dict = Body(...)):
    return run(shear_tab.analyze, model)


@app.post("/api/connections/bolt-group")
def conn_bolt_group(model: dict = Body(...)):
    return run(bolts.bolt_group, model)


@app.post("/api/connections/weld-group")
def conn_weld_group(model: dict = Body(...)):
    return run(welds.weld_group, model)


@app.post("/api/connections/base-plate")
def conn_base_plate(model: dict = Body(...)):
    return run(base_plate.analyze, model)


@app.post("/api/connections/base-plate/size")
def conn_base_plate_size(model: dict = Body(...)):
    return run(base_plate.size, model)


@app.post("/api/connections/shear-tab/design")
def conn_shear_tab_design(payload: dict = Body(...)):
    return run(shear_tab.design, payload.get("model") or payload)


@app.post("/api/connections/double-angle/design")
def conn_double_angle_design(payload: dict = Body(...)):
    return run(double_angle.design, payload.get("model") or payload)


@app.post("/api/connections/double-angle")
def conn_double_angle(model: dict = Body(...)):
    return run(double_angle.analyze, model)


@app.post("/api/connections/moment-bfp")
def conn_moment_bfp(model: dict = Body(...)):
    return run(moment_bfp.analyze, model)


@app.post("/api/connections/bearing-plate")
def conn_bearing_plate(model: dict = Body(...)):
    return run(bearing_plate.analyze, model)


# ----------------------------------------------------------------------------- static site
@app.get("/", include_in_schema=False)
def index():
    return FileResponse(WEB / "index.html")


@app.get("/app", include_in_schema=False)
def app_page():
    return FileResponse(WEB / "app.html")


app.mount("/", StaticFiles(directory=WEB), name="web")
