"""retopo_metrics.py - full numeric QA of a retopology object (Blender).

Command line:
    blender -b scene.blend --python retopo_metrics.py -- \
        --retopo RETOPO --target Target --out qa/iter03 [--subd 2] [--samples 30000] \
        [--mesh-mode control|base|evaluated] [--no-qa-object] [--gates gates.json] \
        [--review-region RG_NAME | --only-gates] \
        [--details survey/target.json]

Measures the control cage by default (base mesh + viewport-enabled Mirror,
without Subdivision or other modifiers), the same stage retopo_loops.py
checks; the --subd check subdivides that same stage (pass the delivery
level, 0 for a game cage).  Gates passed in --gates must resolve to a
number in the report, otherwise they fail. With --only-gates, the selected
measures and their survey prerequisites determine the verdict. The CLI
exits with status 1 after writing a failing report.

Detail coverage (needs --target).  Global distance percentiles hide a small
detail that was bridged over (a navel is a tiny share of the body), so:
    surface.lost_clusters / lost_cluster_list
        connected target areas farther than 0.25 mean edges from the retopo
        whose farthest vertex exceeds 0.4 mean edges (gate: 0 by default);
    details (with --details, the JSON written by retopo_survey.py)
        Automated details use fixed local cross-sections. Three parallel
        rays sample the middle and both sides of each section on the target
        and on each candidate stage. Depth is measured relative to the
        two sides along their common axis. Outer and inner spans capture
        both overall relief and a rounded-off crest or valley. Opposite-facing
        crossings are excluded. Hand-entered details with no width use
        their declared depth and same-side point offsets (measurement:
        point_offset). The 25th percentile of candidate/target depth ratios
        is compared with min_retention (default 0.5). Failures are counted
        in details.lost, details.subd_lost, and details.regions.<RG>.
        details.openings_missing: kept target openings (survey "openings")
        with no border loop of the retopo near them (gate 0).
        details.survey_current: 0 when the survey was taken on a different
        target surface (gate >= 1: re-run retopo_survey.py, which keeps the
        names and decisions already written into the JSON).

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
import survey_core as sc  # noqa: E402
from mathutils import Matrix, Vector  # noqa: E402

SURFACE_GATES = {
    "surface.forward_vertices.p95": 0.05,   # retopo vertices must sit on the target
    "surface.backward.p95": 0.25,           # target -> retopo (chord error, missing shape)
    "surface.backward.max": 0.75,
    "surface.lost_clusters": 0,             # bridged pits / cut-off bumps, see module doc
}
DETAIL_GATES = {
    "details.lost": 0,
    "details.subd_lost": 0,             # n/a with --subd 0
    "details.openings_missing": 0,
    "details.openings_unexpected": 0,
    "details.survey_current": [">=", 1],
}
LOST_TAU = 0.25        # mean edges: target vertices farther than this form clusters
LOST_PEAK = 0.4        # mean edges: a cluster counts when its farthest vertex exceeds this
CROSSING_WINDOW = 3.0  # surveyed depths searched on each side of a detail sample


def _bvh_distances(bvh, origin, points):
    """Nearest distance of each point to a BVH built around `origin`."""
    P = np.asarray(points, dtype=float) - origin
    d = np.full(len(P), np.inf)
    for i, p in enumerate(P):
        loc, _, _, dist = bvh.find_nearest(Vector(p))
        if loc is not None:
            d[i] = dist
    return d


def _lost_clusters(proj, dist, h, areas):
    """Connected target areas the mesh does not reach (see module doc)."""
    clusters, count = sc.lost_clusters(proj.V, proj.T, dist, LOST_TAU * h, LOST_PEAK * h, areas=areas)
    for c in clusters:
        c["max_dist_rel_h"] = c["max_dist"] / max(h, 1e-30)
    return count, clusters


def load_details(path):
    """Kept and dropped details and openings of a retopo_survey.py JSON."""
    src = sc.load_details(path)
    src["path"] = os.path.abspath(path)
    data = src.pop("data")
    src["signature"] = data.get("target_signature")
    merged = data.get("merged_from_previous", {})
    src["pending_items"] = [
        {"kind": kind, "id": item.get("id"), "name": item.get("name", ""), "region": item.get("region", "")}
        for kind in ("details", "openings")
        for item in merged.get(kind, {}).get("previous_unmatched", [])
        if item.get("keep", True) is not False
    ]
    return src


def _retopo_winding(proj, V, F, samples=2000):
    """+1 when the retopo winds like the target, judged at its own vertices
    (which sit on the target), not at the details, where a bridged pit lies
    closer to the back of a thin shell than to its own surface."""
    N = sc.vertex_normals(V, sc.triangulate(F))
    dots = []
    for i in np.linspace(0, len(V) - 1, min(samples, len(V))).astype(int):
        loc, _, ti, _ = proj.bvh.find_nearest(Vector(V[i] - proj.bvh_origin))
        if loc is not None:
            dots.append(float(np.dot(proj.tri_n[ti], N[i])))
    return 1.0 if not dots or np.median(dots) >= 0 else -1.0


def _target_facing(proj, points, normals):
    """Per sample: +1 when the target triangle under it winds along the
    sample's outward normal, -1 when against it."""
    out = np.ones(len(points))
    for i, (p, n) in enumerate(zip(points, normals)):
        loc, _, ti, _ = proj.bvh.find_nearest(Vector(p - proj.bvh_origin))
        if loc is not None and float(np.dot(proj.tri_n[ti], n)) < 0:
            out[i] = -1.0
    return out


def prepare_details(proj, details, V, F):
    """在目标曲面确定同侧剖面。控制网和每个细分级都沿这组固定射线复测。

    Args:
        proj: 目标的三角面投影器。
        details: 载入的细节；原位写入射线、局部窗口和目标基准深度。
        V, F: 控制网顶点和面，用于判断绕序是否与目标一致。

    Returns:
        成品相对于目标的绕序符号。
    """
    winding = _retopo_winding(proj, V, F)
    for d in details:
        points, normals = d["points"], d["normals"]
        facing = _target_facing(proj, points, normals)
        d["facing"] = winding * facing
        width = d["width"]
        if width is None:
            # 人工条目只给单点深度时，复测原点位的同侧位移，不声称测出了坑口形状。
            d["measurement"] = "point_offset"
            d["reference_depths"] = d["heights"]
            continue

        # 同一横截面的中心和两侧用同一轴。严禁把陡壁自身法线量出的位移当成坑底方向的位移。
        tangent = np.cross(normals, d["axis"])
        bad = np.linalg.norm(tangent, axis=1) < 1e-6
        if bad.any():
            least_parallel = np.eye(3)[np.argmin(np.abs(normals[bad]), axis=1)]
            tangent[bad] = np.cross(normals[bad], least_parallel)
        tangent /= np.linalg.norm(tangent, axis=1, keepdims=True)
        rays = np.repeat(normals, 3, axis=0)
        sense = np.repeat(facing, 3)
        sign = np.sign(d["depth"])
        section_points, axes, senses, windows, depths = [], [], [], [], []
        # 外缘截面控制整体凹深；再量一个窄截面，识别保持了外轮廓却丢失沟底陡度的情况。
        for radius in (0.5 * width, min(0.25 * width, abs(d["depth"]))):
            offsets = np.array([-radius, 0.0, radius])
            window = np.maximum(2.0 * np.abs(d["heights"]), radius)
            section = np.zeros((len(points), 3, 3))
            ref_depth = np.zeros(len(points))
            # 在目标上选较能表现形状的截面方向，成品始终复用这个方向。
            for direction in (tangent, np.cross(normals, tangent)):
                starts = points[:, None, :] + direction[:, None, :] * offsets[None, :, None]
                hit = _crossings(proj.bvh, proj.bvh_origin, starts.reshape(-1, 3), rays,
                                 np.repeat(window, 3), sense).reshape(-1, 3)
                depth = hit[:, 1] - 0.5 * (hit[:, 0] + hit[:, 2])
                use = sign * depth > sign * ref_depth
                ref_depth[use] = depth[use]
                section[use] = starts[use] + normals[use, None, :] * hit[use, :, None]
            valid = np.abs(ref_depth) >= 0.01 * np.abs(d["heights"])
            section_points.append(section[valid].reshape(-1, 3))
            axes.append(np.repeat(normals[valid], 3, axis=0))
            senses.append(np.repeat(d["facing"][valid], 3))
            windows.append(np.repeat(window[valid], 3))
            depths.append(ref_depth[valid])
        d["measurement"] = "cross_section"
        d["reference_depths"] = np.concatenate(depths)
        d["section_points"] = np.concatenate(section_points)
        d["section_normals"] = np.concatenate(axes)
        d["section_facing"] = np.concatenate(senses)
        d["section_windows"] = np.concatenate(windows)
    return winding


def _crossings(bvh, origin, points, normals, windows, facing, max_steps=8):
    """Signed offset along each normal to the nearest crossing of the mesh
    whose face normal (times `facing`) points the same way, NaN when none
    lies within the window.  Crossings facing the other way (the back of a
    thin shell, the far side of a fold) are passed through."""
    out = np.full(len(points), np.nan)
    for i, (p, n, w, sign) in enumerate(zip(points, normals, windows, facing)):
        best = None
        for direction in (1.0, -1.0):
            dvec = Vector(direction * n)
            start = Vector(p - origin)
            travelled = 0.0
            for _ in range(max_steps):
                if travelled >= w:
                    break
                loc, nor, _, d = bvh.ray_cast(start, dvec, w - travelled)
                if loc is None:
                    break
                travelled += d
                if sign * float(np.dot(np.asarray(nor), n)) > 0:
                    if best is None or travelled < abs(best):
                        best = direction * travelled
                    break
                step = 1e-4 * w
                start = loc + dvec * step
                travelled += step
        if best is not None:
            out[i] = best
    return out


def measure_details(bvh, origin, details):
    """沿已固定的局部剖面测成品深度。

    Args:
        bvh, origin: 当前阶段的三角面树和局部原点。
        details: 已由 prepare_details 取得目标剖面的条目。

    Returns:
        每项细节的有符号深度数组。缺少同侧交点的截面记作 NaN。
    """
    depths = []
    for d in details:
        if d["measurement"] == "point_offset":
            hit = _crossings(bvh, origin, d["points"], d["normals"],
                             CROSSING_WINDOW * np.abs(d["heights"]), d["facing"])
            depths.append(d["heights"] + hit)
        else:
            hit = _crossings(bvh, origin, d["section_points"], d["section_normals"],
                             d["section_windows"], d["section_facing"]).reshape(-1, 3)
            depths.append(d["reference_depths"] + hit[:, 1] - 0.5 * (hit[:, 0] + hit[:, 2]))
    return depths


def _stats_rel(d, h):
    d = np.asarray(d, dtype=float)
    d = d[np.isfinite(d)] / max(h, 1e-30)
    if d.size == 0:
        return {"count": 0}
    return {"count": int(d.size), "mean": float(d.mean()), "rms": float(np.sqrt((d ** 2).mean())),
            "p95": float(np.percentile(d, 95)), "max": float(d.max())}


def surface_report(V, F, proj, h, samples=30000, seed=0, details=None, groups=None):
    """Distances between the retopo (V, F) and the target held by `proj`.

    Returns (report, per-face error, measured local detail depths
    or None, target vertex areas).  Every target vertex is measured for the
    lost-cluster check; the backward statistics keep using `samples` random
    points."""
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
    areas = sc.vertex_areas(TV, TT)
    lost_count, lost_list = _lost_clusters(proj, _bvh_distances(rbvh, origin, TV), h, areas)
    rep = {
        "forward_vertices": _stats_rel(dv, h),
        "forward_face_centers": _stats_rel(dc, h),
        "backward": _stats_rel(db, h),
        "uncovered_ratio": float(np.mean(db / h > 1.0)),
        "lost_clusters": lost_count,
        "lost_cluster_list": lost_list,
        "units": "distances divided by the retopo mean edge length; lost_cluster_list positions and "
                 "max_dist / area are in world units",
    }
    if groups is not None:
        # 同一阶段的逐顶点距离已经算过，按正权重组成员取样；归一化单位与整身距离一致。
        rep["group_forward_vertices"] = {name: _stats_rel(dv[members], h)
                                         for name, members in groups.items() if len(members)}
    crossings = measure_details(rbvh, origin, details) if details else None
    return rep, face_err, crossings, areas


def subd_report(obj, proj, h, levels=2, mesh_mode="control", details=None, target_areas=None):
    """度量指定阶段额外细分后的贴合、二面角和细节覆盖。

    Args:
        obj: 待细分的 Blender 网格对象。
        proj: 指向测距目标的 SurfaceProjector。
        h: 用于归一化距离的控制网平均边长。
        levels, mesh_mode: 额外细分级数与起始视口阶段。
        details: 测绘清单中保留的细节；给出时在细分面上同侧复测其深度。
        target_areas: 目标顶点面积，缺省时重新计算。

    Returns:
        阶段、细分级数及面数、到目标表面的距离分布、二面角统计、
        目标上未被细分面覆盖的连片区域；给出 details 时另含逐项穿越偏移
        detail_crossings（供 details_report 计算保留率）。
    """
    with bio.mesh_stage(obj, mesh_mode, read_groups=False) as (mesh, matrix, _):
        with bio.subdivided_mesh(mesh, levels) as surface:
            V, F, _ = bio.mesh_arrays(surface, matrix)
    _, d, _ = proj.nearest(V)
    origin = bio.qa_world_origin(V)
    sbvh, _ = bio.mesh_bvh(V - origin, F)
    areas = sc.vertex_areas(proj.V, proj.T) if target_areas is None else target_areas
    lost_count, lost_list = _lost_clusters(proj, _bvh_distances(sbvh, origin, proj.V), h, areas)
    topo = core.Topology(len(V), F)
    fn = core.face_newell(V, topo.faces)
    fn = fn / np.maximum(np.linalg.norm(fn, axis=1, keepdims=True), 1e-30)
    dih = []
    for e, fl in topo.edge_faces.items():
        if len(fl) == 2:
            dih.append(np.degrees(np.arccos(np.clip((fn[fl[0]] * fn[fl[1]]).sum(), -1, 1))))
    dih = np.array(dih)
    rep = {
        "levels": levels,
        "mesh_mode": mesh_mode,
        "faces": len(F),
        "error_count": 0,
        "forward_vertices": _stats_rel(d, h),
        "lost_clusters": lost_count,
        "lost_cluster_list": lost_list,
        "dihedral_p99_deg": float(np.percentile(dih, 99)) if dih.size else None,
        "dihedral_max_deg": float(dih.max()) if dih.size else None,
        "note": "large forward distance = shrinkage/volume loss; dihedral spikes = pinches or creases; "
                "lost clusters = details rounded away by the subdivision",
    }
    if details:
        rep["detail_crossings"] = measure_details(sbvh, origin, details)
    return rep


def details_report(source, crossings, subd_crossings=None, target_signature=None, border_loops=None, region_names=()):
    """汇总测绘清单在控制网和交付细分级上的保留结果。

    Args:
        source: 已读取的测绘清单和人工处置。
        crossings, subd_crossings: 当前阶段、额外细分阶段的同侧采样结果。
        target_signature, border_loops: 当前目标的签名和成品的边界。
        region_names: 已施工区域的名称，用来识别存在但没有保留细节的区域。

    Returns:
        含细节、区域、未决处置和开口验收结果的字典。
    """
    kept = source["kept"]
    items = sc.detail_retention(kept, crossings or [])
    current = int(bool(source["signature"]) and source["signature"] == target_signature)
    out = {
        "source": source["path"],
        "survey_current": current,
        "pending_items": source.get("pending_items", []),
        "pending_review": len(source.get("pending_items", [])),
        "checked": len(items),
        "lost": sum(i["lost"] for i in items),
        "retention_quantile": sc.RETENTION_QUANTILE,
        "dropped": source["dropped"],
        "items": items,
    }
    if subd_crossings is not None:
        sub = sc.detail_retention(kept, subd_crossings)
        for item, s in zip(items, sub):
            item["retention_subd"], item["lost_subd"] = s["retention"], s["lost"]
            item["measured_depth_subd"] = s["measured_depth"]
        out["subd_lost"] = sum(s["lost"] for s in sub)
    # 已建区域尚无保留细节时，丢失数为零；未知区域名仍按显式门槛缺测处理。
    names = {name for name in region_names if name.startswith(("RG_", "TZ_"))}
    names.update(item["region"] for item in items if item["region"])
    names.update(item["region"] for item in out["pending_items"] if item["region"])
    regions = {name: {"checked": 0, "lost": 0, "pending_review": 0} for name in sorted(names)}
    if subd_crossings is not None:
        for row in regions.values():
            row["subd_lost"] = 0
    for item in items:
        if item["region"]:
            r = regions[item["region"]]
            r["checked"] += 1
            r["lost"] += int(item["lost"])
            if "lost_subd" in item:
                r["subd_lost"] += int(item["lost_subd"])
    for item in out["pending_items"]:
        if item["region"]:
            regions[item["region"]]["pending_review"] += 1
    out["regions"] = regions
    if border_loops is not None:
        openings = sc.match_openings(source["openings"], border_loops)
        out["openings"] = openings
        out["openings_missing"] = sum(not o["found"] for o in openings)
        matched = {o["matched_index"] for o in openings if o["found"]}
        unexpected = [loop for j, loop in enumerate(border_loops) if loop["closed"] and j not in matched]
        out["unexpected_opening_list"] = unexpected
        out["openings_unexpected"] = len(unexpected)
        out["damaged_borders"] = [loop for loop in border_loops if not loop["closed"]]
    out["openings_dropped"] = source["openings_dropped"]
    return out


def _json_default(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    return str(o)


def run(retopo, target=None, out=None, evaluated=None, samples=30000, subd=2,
        gates=None, qa_object=True, save=False, *, mesh_mode=None, details=None, only_gates=False,
        review_region=None):
    """Measure the retopo object and judge the gates.

    mesh_mode: control (default) = base mesh + viewport-enabled Mirror, the
    cage the gates are written for; base = editable mesh only; evaluated =
    full viewport stack (a Subdivision preview would be measured too).
    evaluated: legacy switch, True -> "evaluated", False -> "base".
    details: path of a retopo_survey.py JSON (or load_details() result);
    needs target.
    only_gates: judge the selected measures and their survey prerequisites.
    review_region: apply standard local shape, flow, density, pole and optional
        surface/detail gates to this RG_ or TZ_ vertex group.
    """
    if review_region is not None and (only_gates or not review_region.startswith(("RG_", "TZ_"))):
        raise ValueError("--review-region requires an RG_ or TZ_ group and cannot be combined with --only-gates")
    if only_gates and not gates:
        raise ValueError("--only-gates needs --gates: list the gates of the region under review")
    obj = bio.get_mesh_object(retopo)
    subd = bio.subdivision_levels(subd)
    tgt = bio.get_mesh_object(target) if target else None
    source = None
    if details is not None:
        if tgt is None:
            raise ValueError("--details needs --target: details are measured against the target surface")
        source = load_details(details) if isinstance(details, (str, os.PathLike)) else details
    if evaluated is not None:
        legacy = "evaluated" if evaluated else "base"
        if mesh_mode is not None and mesh_mode != legacy:
            raise ValueError("evaluated and mesh_mode request different meshes")
        mesh_mode = legacy
    mesh_mode = mesh_mode or "control"
    # 区域统计必须从与顶点编号相同的网格读取权重，包括镜像后的另一侧。
    V, F, E, groups = bio.loop_mesh_arrays(obj, mesh_mode=mesh_mode)
    rep, fields = core.analyze(V, F, E, groups=groups, gates=gates, return_fields=True)
    rep["gate_scope"] = "explicit" if only_gates else "overall"
    if review_region:
        rep["gate_scope"] = "region"
        rep["review_region"] = review_region
    rep["object"] = {"name": obj.name, "mesh_mode": mesh_mode,
                     "evaluated": bio.stage_uses_evaluated_indices(obj, mesh_mode),
                     "identity_transform": bio.is_identity(obj),
                     "modifiers": [m.type for m in obj.modifiers]}
    h = rep["scale"]["mean_edge"]
    target_signature = None
    if tgt is not None:
        proj = bio.SurfaceProjector(tgt)
        target_signature = bio.surface_signature(proj.V, proj.T)
        kept = source["kept"] if source else None
        if kept:
            prepare_details(proj, kept, V, F)
        srep, face_err, crossings, target_areas = surface_report(
            V, F, proj, h, samples=samples, details=kept, groups=groups)
        for name, summary in srep.pop("group_forward_vertices").items():
            rep["regions"][name]["forward_vertices"] = summary
        rep["surface"] = srep
        fields["face"]["dist_rel_h"] = face_err
        subd_crossings = None
        if subd:
            try:
                sd = subd_report(obj, proj, h, levels=subd, mesh_mode=mesh_mode, details=kept,
                                 target_areas=target_areas)
                subd_crossings = sd.pop("detail_crossings", [] if source else None)
                rep["surface_subd"] = sd
            except Exception as ex:  # keep the rest of the report
                rep["surface_subd"] = {"error": repr(ex), "error_count": 1, "levels": subd, "mesh_mode": mesh_mode}
        if source is not None:
            rep["details"] = details_report(source, crossings, subd_crossings, target_signature,
                                            border_loops=sc.boundary_loops(V, F), region_names=rep.get("regions", {}))
    # surface and detail gates are defaults (n/a without data); only the user's --gates must resolve
    defaults = None
    if tgt is not None:
        defaults = dict(SURFACE_GATES)
        if source is not None:
            defaults.update(DETAIL_GATES)
    requested = dict(gates or {})
    det = rep.get("details")
    region_defaults = None
    if review_region:
        prefix = f"regions.{review_region}."
        # 沿用整网同类指标的默认尺度；规则四边面和含极点的面分开取样。
        region_defaults = {prefix + "ngons": core.DEFAULT_GATES["topology.ngons"]}
        for path, limit in core.DEFAULT_GATES.items():
            namespace, field = path.split(".", 1)
            if namespace == "quads":
                region_defaults[prefix + path.replace("quads.all.", "quads.")] = limit
            elif namespace in {"edge_flow", "density", "poles"}:
                region_defaults[prefix + field] = limit
        # 错名、空组以及只含一串线的组都无法验收一个面区；即使所有形状指标均为 n/a 也须报告失败。
        region_defaults[prefix + "faces"] = [">=", 1]
        if not rep.get("regions", {}).get(review_region, {}).get("faces"):
            requested[prefix + "faces"] = [">=", 1]
        defaults = {}
        if tgt is not None:
            defaults[prefix + "forward_vertices.p95"] = SURFACE_GATES["surface.forward_vertices.p95"]
        if det is not None:
            defaults[f"details.regions.{review_region}.lost"] = DETAIL_GATES["details.lost"]
            if subd:
                defaults[f"details.regions.{review_region}.subd_lost"] = DETAIL_GATES["details.subd_lost"]
    if det is not None:
        detail_regions = det["regions"]
        # 同名开头的组允许带点。先取能匹配门槛路径的最长组名，再决定哪些待复核项属于本轮。
        selected_regions = {review_region} if review_region else set()
        for path in requested:
            matches = [name for name in detail_regions
                       if path.startswith((f"regions.{name}.", f"details.regions.{name}."))]
            if matches:
                selected_regions.add(max(matches, key=len))
        whole_survey = any(path.startswith("details.") and not path.startswith("details.regions.")
                           and path not in {"details.survey_current", "details.pending_in_scope"} for path in requested)
        check_regions = (only_gates or bool(review_region)) and bool(selected_regions) and not whole_survey
        det["pending_in_scope"] = sum(not check_regions or not item["region"] or item["region"] in selected_regions
                                      for item in det["pending_items"])
        # 这些是测绘证据有效的前提，区域文件不能跳过或放宽。
        requested["details.survey_current"] = [">=", 1]
        requested["details.pending_in_scope"] = 0
    rep["gates"] = core.evaluate_gates(rep, requested, defaults=defaults, only=only_gates, base_gates=region_defaults)
    applicable_requested = any(g["gate"] in (gates or {}) and g["value"] is not None for g in rep["gates"])
    for g in rep["gates"]:
        if g["gate"] == "details.survey_current" and g["pass"] is False:
            if source is None:
                g["note"] = "provide --details and --target to verify the survey"
            else:
                g["note"] = (f"{source['path']}: missing or mismatched target signature; re-run "
                             "retopo_survey.py with the same --out and review the carried decisions")
        if g["gate"] == "details.pending_in_scope" and g["pass"] is False:
            g["note"] = "review the unmatched kept items of this scope in the survey"
        if det is not None and subd == 0 and (review_region or only_gates and applicable_requested) and g["value"] is None:
            region = g["gate"].removeprefix("details.regions.").removesuffix(".subd_lost")
            if g["gate"] == f"details.regions.{region}.subd_lost" and region in det["regions"]:
                g.update({"pass": None, "note": "control-cage delivery (--subd 0); subdivision is not requested"})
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
            qa["qa_target_signature"] = target_signature
        rep["qa_object"] = f"{obj.name}_QA"
    if out:
        os.makedirs(os.path.dirname(os.path.abspath(out)) or ".", exist_ok=True)
        with open(out + ".json", "w", encoding="utf-8") as fh:
            json.dump(rep, fh, indent=1, default=_json_default, ensure_ascii=False)
        with open(out + ".md", "w", encoding="utf-8") as fh:
            fh.write(core.report_markdown(rep, title=f"Retopology QA - {obj.name}"))
    fails = [g for g in rep["gates"] if g["pass"] is False]
    scope_label = "selected gates" if only_gates else "overall gates"
    if review_region:
        scope_label = f"region review: {review_region}"
    print(f"[metrics] {obj.name}: {'PASS' if rep['passed'] else 'FAIL'} ({scope_label}) "
          f"({len(fails)} failing gate(s)){' -> ' + out + '.json/.md' if out else ''}")
    for g in fails:
        print(f"   FAIL {g['gate']}: {g['value']} (limit {g['op']} {g['limit']})"
              + (f" - {g['note']}" if g.get("note") else ""))
    det = rep.get("details", {})
    for item in det.get("items", []):
        if review_region and item["region"] != review_region:
            continue
        stages = [(label, item[key]) for label, key, lost in
                  (("cage", "retention", "lost"), ("subdivided", "retention_subd", "lost_subd")) if item.get(lost)]
        if stages:
            kept = ", ".join(f"{label} retention {value:.0%}" for label, value in stages)
            print(f"   LOST {item['id']} {item['name'] or item['type']}: {kept} "
                  f"(needs {item['min_retention']:.0%}) at {[round(x, 4) for x in item['peak']]}")
    for o in det.get("openings", []):
        if not o["found"]:
            print(f"   MISSING opening {o['id']} {o['name']}: perimeter {o['perimeter']:.4g} at "
                  f"{[round(x, 4) for x in o['centroid']]}")
    for o in det.get("unexpected_opening_list", []):
        print(f"   UNEXPECTED opening: {o['edge_count']} edges at {[round(x, 4) for x in o['centroid']]}")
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
    scope = ap.add_mutually_exclusive_group()
    scope.add_argument("--only-gates", action="store_true",
                       help="diagnose only the --gates file and survey prerequisites")
    scope.add_argument("--review-region", metavar="RG_NAME",
                       help="judge standard wiring quality of one RG_ or TZ_ group, plus any --gates overrides")
    ap.add_argument("--details", help="retopo_survey.py JSON: check that every kept detail survives (needs --target)")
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
                     subd=a.subd, gates=gates, qa_object=not a.no_qa_object, save=a.save, details=a.details,
                     only_gates=a.only_gates, review_region=a.review_region)
    except (ValueError, OSError) as exc:
        ap.error(str(exc))
    if not report["passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
