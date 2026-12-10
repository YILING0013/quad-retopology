"""retopo_optimize.py - surface-constrained joint optimisation of a retopo mesh.

Geometry only: connectivity is never changed.  A rollback snapshot
RETOPO_S##_before_<label> is stored first, then the working object's own
mesh is updated in place.

Command line:
    blender -b scene.blend --python retopo_optimize.py -- \
        --retopo RETOPO --target Target [--iters 80] [--label opt1] \
        [--regions RG_cheek TZ_cheek__mouth] [--boundary slide|pin|free] \
        [--sym x] [--project-first] [--w-curve 1 --w-spacing .6 --w-quad .35 \
        --w-smooth .05 --preserve 1.0] [--log qa/opt1.json] [--save]

Live session:
    import retopo_optimize; retopo_optimize.run("RETOPO", "Target", regions=["TZ_a__b"])

Vertex groups read from the retopo object: LOCK (never moves),
FEATURE_* (slide along the feature line only), RG_*/TZ_* (for --regions).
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
import retopo_fair as fair  # noqa: E402


def run(retopo, target, iters=80, label="opt", regions=None, boundary="slide", sym=None,
        project_first=False, weights=None, step=0.9, max_move=0.25, sj_floor=0.2,
        lock_group="LOCK", feature_prefix="FEATURE", max_dist_rel=0.6, log=None,
        snapshot=True, save=False, sizing=None):
    """sizing: optional (n,) array of target edge length per base-mesh vertex
    (graded density, e.g. finer around a feature)."""
    obj = bio.get_mesh_object(retopo)
    tgt = bio.get_mesh_object(target)
    if obj == tgt:
        raise ValueError("retopo and target must be different objects")
    if snapshot:
        snap = bio.snapshot_stage(obj, f"before_{label}")
        print(f"[optimize] snapshot {snap.name}")
    V, F, _ = bio.object_arrays(obj, evaluated=False)
    groups = bio.vertex_groups(obj)
    topo = core.Topology(len(V), F)
    h = float(core.vertex_mean_edge(V, topo).mean())

    pinned = groups.get(lock_group, np.zeros(0, dtype=int))
    chains = []
    for name, members in groups.items():
        if name.startswith(feature_prefix):
            cs = fair.order_chains(topo, members)
            if len(cs) > 1:
                print(f"[optimize] warning: {name} splits into {len(cs)} chains (branch or gap)")
            chains += cs
    movable = None
    if regions:
        sel = [groups[g] for g in regions if g in groups]
        missing = [g for g in regions if g not in groups]
        if missing:
            print(f"[optimize] warning: groups not found: {missing}")
        movable = np.unique(np.concatenate(sel)) if sel else np.zeros(0, dtype=int)

    sym_axis = None
    if sym:
        sym_axis = "xyz".index(sym.lower())
        if not bio.is_identity(obj):
            print("[optimize] warning: --sym assumes an identity transform on the retopo object")

    proj = bio.SurfaceProjector(tgt, max_dist=max_dist_rel * h)
    N = core.vertex_normals(V, F)
    sign = proj.calibrate(V, N)
    if sign < 0:
        print("[optimize] note: retopo normals point opposite to the target normals (handled)")

    if project_first:
        P, ok = proj.project(V, N, max_dist=4.0 * h)
        keep = np.ones(len(V), dtype=bool)
        keep[np.asarray(pinned, dtype=int)] = False
        V[ok & keep] = P[ok & keep]
        print(f"[optimize] initial projection: {int((ok & keep).sum())}/{len(V)} vertices, "
              f"{int((~ok).sum())} failed (check those areas)")

    V2, hist = fair.optimize(
        V, F, proj.project, iters=iters, weights=weights, step=step, max_move=max_move,
        pinned=pinned, movable=movable, feature_chains=chains, boundary=boundary,
        sj_floor=sj_floor, sym_axis=sym_axis, sym_value=0.0, log=print,
        sizing=None if sizing is None else np.asarray(sizing, dtype=float))
    bio.write_positions(obj, V2)
    first, best = hist[0], min(hist, key=lambda e: e["E_total"])
    print(f"[optimize] E_total {first['E_total']:.5g} -> {best['E_total']:.5g}  "
          f"(wobble {first['E_curve_hf']:.3g} -> {best['E_curve_hf']:.3g}, "
          f"spacing {first['E_spacing']:.3g} -> {best['E_spacing']:.3g}, "
          f"orth {first['E_orth']:.3g} -> {best['E_orth']:.3g}, SJmin {best['sj_min']:.3f})")
    if any(e["proj_fail"] for e in hist[1:]):
        print("[optimize] some vertices could not be projected (normal test / distance): "
              "inspect thin or concave areas, consider LOCK or a better initial placement")
    if log:
        os.makedirs(os.path.dirname(os.path.abspath(log)) or ".", exist_ok=True)
        with open(log, "w", encoding="utf-8") as fh:
            json.dump({"label": label, "history": hist, "weights": weights or fair.DEFAULT_WEIGHTS,
                       "regions": regions, "boundary": boundary, "pinned": int(len(pinned)),
                       "feature_chains": len(chains)}, fh, indent=1)
    if save and bpy.data.filepath:
        bpy.ops.wm.save_mainfile()
        print(f"[optimize] saved {bpy.data.filepath}")
    return hist


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--retopo", required=True)
    ap.add_argument("--target", required=True)
    ap.add_argument("--iters", type=int, default=80)
    ap.add_argument("--label", default="opt")
    ap.add_argument("--regions", nargs="*")
    ap.add_argument("--boundary", default="slide", choices=["slide", "pin", "free"])
    ap.add_argument("--sym", choices=["x", "y", "z"])
    ap.add_argument("--project-first", action="store_true",
                    help="project every vertex onto the target before optimising (fresh layouts)")
    ap.add_argument("--w-curve", type=float)
    ap.add_argument("--w-spacing", type=float)
    ap.add_argument("--w-quad", type=float)
    ap.add_argument("--w-smooth", type=float)
    ap.add_argument("--preserve", type=float, help="1 = de-wobble only, <1 also straightens")
    ap.add_argument("--step", type=float, default=0.9)
    ap.add_argument("--max-move", type=float, default=0.25)
    ap.add_argument("--sj-floor", type=float, default=0.2)
    ap.add_argument("--log")
    ap.add_argument("--save", action="store_true", help="save the .blend afterwards")
    a = ap.parse_args(bio.script_args())
    w = {k: v for k, v in {"curve": a.w_curve, "spacing": a.w_spacing, "quad": a.w_quad,
                           "smooth": a.w_smooth, "preserve": a.preserve}.items() if v is not None}
    run(a.retopo, a.target, iters=a.iters, label=a.label, regions=a.regions, boundary=a.boundary,
        sym=a.sym, project_first=a.project_first, weights=w or None, step=a.step,
        max_move=a.max_move, sj_floor=a.sj_floor, log=a.log, save=a.save)


if __name__ == "__main__":
    main()
