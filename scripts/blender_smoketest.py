"""blender_smoketest.py - one-time check that the Blender side of the skill works.

    blender -b --factory-startup --python scripts/blender_smoketest.py -- --out <dir>

Builds a dense torus 'SMOKE_Target' and a coarse, deliberately wobbly quad
torus 'SMOKE_Retopo' in a factory-startup session (nothing of yours is
touched), then runs metrics -> optimize -> metrics -> views and checks that
wobble, zig-zag and spacing improve while the vertices stay on the target.
A mirrored half cylinder, a replacement mesh and Blender's native selector
check loop tracing, interface counts and vertex-group safety; a sphere with
a pit checks the target survey and the lost-detail checks.
Prints 'SMOKETEST PASSED' or the failing checks.
"""
from __future__ import annotations

import argparse
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import blender_io as bio  # noqa: E402
import bpy  # noqa: E402
from blender_loop_smoketest import check_loop_tools  # noqa: E402
from blender_survey_smoketest import check_survey  # noqa: E402
from blender_views_smoketest import check_view_stages  # noqa: E402
import retopo_metrics  # noqa: E402
import retopo_optimize  # noqa: E402
import retopo_views  # noqa: E402


def torus(nu, nv, R=2.0, r=0.7, jitter=0.0, seed=3):
    rng = np.random.default_rng(seed)
    V = []
    for j in range(nv):
        for i in range(nu):
            phi = 2 * math.pi * i / nu + jitter * (2 * math.pi / nu) * rng.uniform(-1, 1)
            th = 2 * math.pi * j / nv + jitter * (2 * math.pi / nv) * rng.uniform(-1, 1)
            V.append(((R + r * math.cos(th)) * math.cos(phi), (R + r * math.cos(th)) * math.sin(phi), r * math.sin(th)))
    idx = lambda i, j: (j % nv) * nu + (i % nu)
    F = [[idx(i, j), idx(i + 1, j), idx(i + 1, j + 1), idx(i, j + 1)] for j in range(nv) for i in range(nu)]
    return np.array(V), F


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(os.getcwd(), "retopo_smoketest"))
    ap.add_argument("--no-render", action="store_true")
    a = ap.parse_args(bio.script_args())
    out = os.path.abspath(a.out)
    os.makedirs(out, exist_ok=True)
    fails = []

    Vt, Ft = torus(192, 64)
    bio.create_mesh_object("SMOKE_Target", Vt, Ft)
    Vr, Fr = torus(48, 16, jitter=0.3)
    bio.create_mesh_object("SMOKE_Retopo", Vr, Fr)

    r0 = retopo_metrics.run("SMOKE_Retopo", "SMOKE_Target", out=os.path.join(out, "before"), subd=2)
    hist = retopo_optimize.run("SMOKE_Retopo", "SMOKE_Target", iters=60, label="smoke",
                               project_first=True, log=os.path.join(out, "optimize_log.json"))
    r1 = retopo_metrics.run("SMOKE_Retopo", "SMOKE_Target", out=os.path.join(out, "after"), subd=2)

    def chk(cond, msg):
        print(("PASS " if cond else "FAIL ") + msg)
        if not cond:
            fails.append(msg)

    e0, e1 = r0["edge_flow"], r1["edge_flow"]
    chk(e1["hf_residual_p95_deg"] < 0.5 * e0["hf_residual_p95_deg"],
        f"wobble p95 {e0['hf_residual_p95_deg']:.2f} -> {e1['hf_residual_p95_deg']:.2f} deg")
    chk(e1["zigzag_ratio"] <= e0["zigzag_ratio"], f"zig-zag {e0['zigzag_ratio']:.3f} -> {e1['zigzag_ratio']:.3f}")
    chk(e1["spacing_ratio_p95"] < e0["spacing_ratio_p95"],
        f"spacing p95 {e0['spacing_ratio_p95']:.3f} -> {e1['spacing_ratio_p95']:.3f}")
    chk(r1["surface"]["forward_vertices"]["p95"] < 0.05,
        f"vertices on target (p95 {r1['surface']['forward_vertices']['p95']:.4f} h)")
    chk(r1["topology"]["faces"] == r0["topology"]["faces"], "topology unchanged by optimizer")
    chk(any(o.name.startswith("RETOPO_S") for o in bpy.data.objects), "stage snapshot created")
    chk("SMOKE_Retopo_QA" in bpy.data.objects, "QA object with heat attributes created")
    chk(len(hist) > 1, "optimizer ran")

    print(f"Blender {bpy.app.version_string}")
    check_loop_tools(out, chk)
    check_view_stages(out, chk, render=not a.no_render)
    check_survey(out, chk, render=not a.no_render)

    if not a.no_render:
        imgs = retopo_views.run("SMOKE_Retopo", os.path.join(out, "views"), views=["front", "oblique_fl"],
                                modes=["wire", "subd", "heat:flow_hf_deg"], res=600)
        chk(len(imgs) == 6 and all(os.path.exists(p) for p in imgs), f"{len(imgs)} renders written")

    print("SMOKETEST PASSED" if not fails else f"SMOKETEST FAILED ({len(fails)})")
    print(f"outputs: {out}")
    if fails:
        sys.exit(1)


if __name__ == "__main__":
    main()
