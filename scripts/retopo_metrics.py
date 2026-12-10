"""retopo_metrics.py - full numeric QA of a retopology object (Blender).

Command line:
    blender -b scene.blend --python retopo_metrics.py -- \
        --retopo RETOPO --target Target --out qa/iter03 [--subd 2] [--samples 30000] \
        [--mesh-mode control|base|evaluated] [--no-qa-object] [--gates gates.json]

Measures the control cage by default (base mesh + viewport-enabled Mirror,
without Subdivision or other modifiers), the same stage retopo_loops.py
checks; the --subd check subdivides that same stage.  Gates passed in
--gates must resolve to a number in the report, otherwise they fail. The
CLI exits with status 1 after writing a failing report.

Live session (Blender MCP / Text Editor):
    import sys; sys.path.insert(0, r"<skill>/scripts")
    import retopo_metrics; rep = retopo_metrics.run("RETOPO", "Target", out="qa/iter03")

Also useful on a *reference* model (no --target) to score its wiring
objectively per region (assign RG_* groups to the reference first, on a copy).

Writes <out>.json (everything), <out>.md (summary + gate table) and a hidden
QA mesh '<retopo>_QA' in collection RETOPO_QA carrying qa_* attributes and
qac_* colour attributes for heat-map renders (retopo_views.py --modes heat:<field>).
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import blender_io as bio  # noqa: E402
import bpy  # noqa: E402
import retopo_core as core  # noqa: E402
from mathutils import Matrix, Vector  # noqa: E402

SURFACE_GATES = {
    "surface.forward_vertices.p95": 0.05,   # retopo vertices must sit on the target
    "surface.backward.p95": 0.25,           # target -> retopo (chord error, missing shape)
    "surface.backward.max": 0.75,
}


def _stats_rel(d, h):
    d = np.asarray(d, dtype=float)
    d = d[np.isfinite(d)] / max(h, 1e-30)
    if d.size == 0:
        return {"count": 0}
    return {"count": int(d.size), "mean": float(d.mean()), "rms": float(np.sqrt((d ** 2).mean())),
            "p95": float(np.percentile(d, 95)), "max": float(d.max())}


def surface_report(V, F, proj, h, samples=30000, seed=0):
    if samples < 1:
        raise ValueError("Surface sampling requires at least one sample")
    # forward: retopo -> target
    _, dv, _ = proj.nearest(V)
    centers = np.array([V[f].mean(0) for f in F])
    _, dc, _ = proj.nearest(centers)
    # backward: target -> retopo
    origin = bio.qa_world_origin(V)
    rbvh, owner = bio.mesh_bvh(V - origin, F)
    TV, TT = proj.V, proj.T
    rng = np.random.default_rng(seed)
    cent = TV[TT].mean(axis=1)
    pts = np.vstack([TV, cent])
    if len(pts) > samples:
        pts = pts[rng.choice(len(pts), samples, replace=False)]
    db = np.empty(len(pts))
    face_err = np.zeros(len(F))
    for i, p in enumerate(pts):
        loc, nor, ti, d = rbvh.find_nearest(Vector(p - origin))
        db[i] = d if loc is not None else np.inf
        if loc is not None:
            fi = owner[ti]
            face_err[fi] = max(face_err[fi], d / h)
    face_err = np.maximum(face_err, dc / h)
    rep = {
        "forward_vertices": _stats_rel(dv, h),
        "forward_face_centers": _stats_rel(dc, h),
        "backward": _stats_rel(db, h),
        "uncovered_ratio": float(np.mean(db / h > 1.0)),
        "units": "distances divided by the retopo mean edge length",
    }
    return rep, face_err


def subd_report(obj, proj, h, levels=2, mesh_mode="control"):
    """度量指定阶段额外细分后的贴合与二面角。

    Args:
        obj: 待细分的 Blender 网格对象。
        proj: 指向测距目标的 SurfaceProjector。
        h: 用于归一化距离的控制网平均边长。
        levels, mesh_mode: 额外细分级数与起始视口阶段。

    Returns:
        阶段、细分级数及面数、到目标表面的距离分布和二面角统计。
    """
    with bio.mesh_stage(obj, mesh_mode, read_groups=False) as (mesh, matrix, _):
        with bio.subdivided_mesh(mesh, levels) as surface:
            V, F, _ = bio.mesh_arrays(surface, matrix)
    _, d, _ = proj.nearest(V)
    topo = core.Topology(len(V), F)
    fn = core.face_newell(V, topo.faces)
    fn = fn / np.maximum(np.linalg.norm(fn, axis=1, keepdims=True), 1e-30)
    dih = []
    for e, fl in topo.edge_faces.items():
        if len(fl) == 2:
            dih.append(np.degrees(np.arccos(np.clip((fn[fl[0]] * fn[fl[1]]).sum(), -1, 1))))
    dih = np.array(dih)
    return {
        "levels": levels,
        "mesh_mode": mesh_mode,
        "faces": len(F),
        "error_count": 0,
        "forward_vertices": _stats_rel(d, h),
        "dihedral_p99_deg": float(np.percentile(dih, 99)) if dih.size else None,
        "dihedral_max_deg": float(dih.max()) if dih.size else None,
        "note": "large forward distance = shrinkage/volume loss; dihedral spikes = pinches or creases",
    }


def _json_default(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    return str(o)


def run(retopo, target=None, out=None, evaluated=None, samples=30000, subd=2,
        gates=None, qa_object=True, save=False, *, mesh_mode=None):
    """Measure the retopo object and judge the gates.

    mesh_mode: control (default) = base mesh + viewport-enabled Mirror, the
    cage the gates are written for; base = editable mesh only; evaluated =
    full viewport stack (a Subdivision preview would be measured too).
    evaluated: legacy switch, True -> "evaluated", False -> "base".
    """
    obj = bio.get_mesh_object(retopo)
    subd = bio.subdivision_levels(subd)
    tgt = bio.get_mesh_object(target) if target else None
    if evaluated is not None:
        legacy = "evaluated" if evaluated else "base"
        if mesh_mode is not None and mesh_mode != legacy:
            raise ValueError("evaluated and mesh_mode request different meshes")
        mesh_mode = legacy
    mesh_mode = mesh_mode or "control"
    # 区域统计必须从与顶点编号相同的网格读取权重，包括镜像后的另一侧。
    V, F, E, groups = bio.loop_mesh_arrays(obj, mesh_mode=mesh_mode)
    rep, fields = core.analyze(V, F, E, groups=groups, gates=gates, return_fields=True)
    rep["object"] = {"name": obj.name, "mesh_mode": mesh_mode,
                     "evaluated": bio.stage_uses_evaluated_indices(obj, mesh_mode),
                     "identity_transform": bio.is_identity(obj),
                     "modifiers": [m.type for m in obj.modifiers]}
    h = rep["scale"]["mean_edge"]
    if tgt is not None:
        proj = bio.SurfaceProjector(tgt)
        srep, face_err = surface_report(V, F, proj, h, samples=samples)
        rep["surface"] = srep
        fields["face"]["dist_rel_h"] = face_err
        if subd:
            try:
                rep["surface_subd"] = subd_report(obj, proj, h, levels=subd, mesh_mode=mesh_mode)
            except Exception as ex:  # keep the rest of the report
                rep["surface_subd"] = {"error": repr(ex), "error_count": 1, "levels": subd, "mesh_mode": mesh_mode}
    # surface gates are defaults (n/a without data); only the user's --gates must resolve
    rep["gates"] = core.evaluate_gates(rep, gates, defaults=SURFACE_GATES if tgt is not None else None)
    if rep.get("surface_subd", {}).get("error"):
        rep["gates"].append({"gate": "surface_subd.error_count", "op": "<=", "limit": 0, "value": 1,
                             "pass": False, "note": rep["surface_subd"]["error"]})
    rep["passed"] = all(g["pass"] for g in rep["gates"] if g["pass"] is not None)
    if qa_object:
        origin = bio.qa_world_origin(V)
        qa = bio.write_qa_object(f"{obj.name}_QA", V - origin, F, fields["vertex"], fields["face"])
        qa.matrix_world = Matrix.Translation(origin)
        qa["qa_world_origin"] = origin.tolist()
        qa["qa_mesh_mode"] = mesh_mode
        qa["qa_subd_levels"] = subd
        if tgt is not None:
            qa["qa_target"] = tgt
            qa["qa_target_signature"] = bio.surface_signature(proj.V, proj.T)
        rep["qa_object"] = f"{obj.name}_QA"
    if out:
        os.makedirs(os.path.dirname(os.path.abspath(out)) or ".", exist_ok=True)
        with open(out + ".json", "w", encoding="utf-8") as fh:
            json.dump(rep, fh, indent=1, default=_json_default, ensure_ascii=False)
        with open(out + ".md", "w", encoding="utf-8") as fh:
            fh.write(core.report_markdown(rep, title=f"Retopology QA - {obj.name}"))
    fails = [g for g in rep["gates"] if g["pass"] is False]
    print(f"[metrics] {obj.name}: {'PASS' if rep['passed'] else 'FAIL'} "
          f"({len(fails)} failing gate(s)){' -> ' + out + '.json/.md' if out else ''}")
    for g in fails:
        print(f"   FAIL {g['gate']}: {g['value']} (limit {g['op']} {g['limit']})"
              + (f" - {g['note']}" if g.get("note") else ""))
    if save and bpy.data.filepath:
        bpy.ops.wm.save_mainfile()
    return rep


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--retopo", required=True)
    ap.add_argument("--target")
    ap.add_argument("--out")
    modes = ap.add_mutually_exclusive_group()
    modes.add_argument("--mesh-mode", choices=("control", "base", "evaluated"), default="control",
                       help="control: base mesh + viewport Mirror (default); base: no modifiers; "
                            "evaluated: full viewport stack")
    modes.add_argument("--base-mesh", dest="mesh_mode", action="store_const", const="base")
    ap.add_argument("--samples", type=int, default=30000)
    ap.add_argument("--subd", type=int, default=2, help="0 disables the subdivision check")
    ap.add_argument("--gates", help="JSON file with gate overrides {gate: limit | [op, limit]}, op is <= or >=")
    ap.add_argument("--no-qa-object", action="store_true")
    ap.add_argument("--save", action="store_true", help="save the .blend (keeps the QA object for later renders)")
    a = ap.parse_args(bio.script_args())
    gates = None
    try:
        if a.gates:
            with open(a.gates, encoding="utf-8") as fh:
                gates = json.load(fh)
            if not isinstance(gates, dict):
                raise ValueError("--gates expects a JSON object mapping report paths to limits")
        report = run(a.retopo, a.target, a.out, mesh_mode=a.mesh_mode, samples=a.samples,
                     subd=a.subd, gates=gates, qa_object=not a.no_qa_object, save=a.save)
    except (ValueError, OSError) as exc:
        ap.error(str(exc))
    if not report["passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
