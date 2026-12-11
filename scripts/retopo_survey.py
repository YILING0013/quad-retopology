"""retopo_survey.py - survey the target before planning a retopology (Blender).

Command line:
    blender -b scene.blend --python-exit-code 1 --python retopo_survey.py -- \
        --target Target --out retopo_work/survey/target \
        [--up z] [--scale S] [--min-depth D] [--tolerance T] [--max-details 200] \
        [--no-views] [--focus-top 12] [--res 1200]

Reads the target's evaluated viewport mesh (read only) and writes
    <out>.json   details list, open borders ("openings"), density estimate,
                 height bands, parameters and the target signature
                 (retopo_metrics.py --details reads it)
    <out>.md     the same as tables, with what to do next
    <out>_views/ relief maps (blue = pit / groove, red = bump / ridge; white
                 = smooth base) from six directions, plus a close-up of each
                 of the first --focus-top surface details, rendered from
                 temporary copies in a temporary scene.

Lengths are in the target's world units.  Defaults follow the height along
--up: scale 4 % (forms larger than this belong to the base surface),
min-depth 0.15 % (shallower relief is not listed), tolerance 0.05 % (chord
error used for the edge length estimate).

Edit the JSON afterwards: give every detail and opening a "name", set
"keep": false with a "reason" for anything deliberately dropped (noise, baked
to a normal map, a hole closed on purpose, the cut of a half model), add
"region" (the RG_ group the brief assigns it to), and add details the survey
missed: {"id", "name", "points": [[x, y, z], ...] on the bottom / crest,
"depth" (negative for a pit or groove), "normal": outward [x, y, z]}.

Re-running with the same --out keeps that work: a fresh detail takes the id,
name, keep, reason, region and min_retention of the previous one at the same
place. Manual points follow verified rigid changes of object frame. After a
shape edit they await review in merged_from_previous.details.previous_unmatched;
unmatched opening decisions are recorded under the corresponding openings key.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import tempfile
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import blender_io as bio  # noqa: E402
import bpy  # noqa: E402
import retopo_core as core  # noqa: E402
import survey_core as sc  # noqa: E402

AXES = {"x": 0, "y": 1, "z": 2}
RELIEF_VIEWS = ["front", "back", "left", "right", "oblique_fl", "oblique_br"]


def is_surface_detail(d):
    """Not a protrusion, an open-rim artefact or a filter halo."""
    return not (d["protrusion"] or d["near_boundary"] or d.get("halo"))


def target_arrays(obj, *, include_frame=False):
    """取得目标求值网格的世界坐标、面、边和三角形。

    Args:
        obj: 待测网格对象。
        include_frame: 额外返回局部网格签名及求值对象的世界矩阵，用于迁移人工采样。
    Returns:
        几何数组；指定 include_frame 时末尾另有签名和矩阵。
    """
    with bio.mesh_stage(obj, "evaluated", read_groups=False) as (me, matrix, _):
        V, F, E = bio.mesh_arrays(me, matrix)
        me.calc_loop_triangles()
        tri = np.empty(len(me.loop_triangles) * 3, dtype=np.int32)
        me.loop_triangles.foreach_get("vertices", tri)
        tri = tri.reshape(-1, 3)
        result = (V, F, np.asarray(E, dtype=np.int64).reshape(-1, 2), tri)
        if include_frame:
            return (*result, bio.surface_signature(bio.mesh_coordinates(me), tri), np.asarray(matrix).tolist())
    return result


def _relief_colors(height, min_depth):
    x = np.clip(np.asarray(height) / (3.0 * min_depth), -1.0, 1.0)[:, None]
    white = np.array([0.86, 0.86, 0.84])
    blue = np.array([0.10, 0.28, 0.90])
    red = np.array([0.88, 0.12, 0.08])
    col = np.where(x < 0, white + (blue - white) * (-x), white + (red - white) * x)
    return np.c_[col, np.ones(len(col))]


def render_relief(V, T, height, min_depth, details, out_dir, res=1200, focus_top=12):
    """Relief maps of the whole target plus close-ups of the first details."""
    import retopo_views as rv

    origin = bio.qa_world_origin(V)
    P = V - origin
    me = bpy.data.meshes.new("RETOPO_SURVEY_relief")
    me.from_pydata(P.tolist(), [], T.tolist())
    me.update()
    ca = me.color_attributes.new("relief", 'FLOAT_COLOR', 'POINT')
    ca.data.foreach_set("color", _relief_colors(height, min_depth).astype(np.float32).ravel())
    bio.set_active_color(me, "relief")
    e = float(np.linalg.norm(P[T[:, 1]] - P[T[:, 0]], axis=1).mean())
    center = (P.max(0) + P.min(0)) / 2
    radius = float(np.linalg.norm(P - center, axis=1).max())
    shots = [(name, center, radius, rv.VIEW_DIRS[name]) for name in RELIEF_VIEWS]
    picked = [d for d in details if is_surface_detail(d) and d.get("keep", True) is not False][:focus_top]
    for d in picked:
        r = max(0.75 * d["length"], 1.5 * d["width"], 8.0 * e)
        n = np.asarray(d["normal"], dtype=float)
        side = np.cross(n, [0.0, 0.0, 1.0])
        if np.linalg.norm(side) < 1e-3:
            side = np.cross(n, [1.0, 0.0, 0.0])
        side /= np.linalg.norm(side)
        c = np.asarray(d["peak"]) - origin
        shots.append((f"detail_{d['id']}_normal", c, r, tuple(n)))
        shots.append((f"detail_{d['id']}_oblique", c, r, tuple(n + 0.8 * side)))

    os.makedirs(out_dir, exist_ok=True)
    scn, world, cam = rv._setup_scene(res)
    cam_data = cam.data
    written = []
    try:
        sh = scn.display.shading
        sh.light, sh.color_type = 'STUDIO', 'VERTEX'
        dup = rv._copy(me, scn, "SURVEY_relief", flat=False)
        bio.set_active_color(dup.data, "relief")
        for name, c, r, d in shots:
            rv._frame(cam, c, r, d)
            written.append(rv._render(scn, os.path.join(out_dir, f"{name}__relief.png")))
    finally:
        rv._clear(scn, keep=set())
        bpy.data.scenes.remove(scn)
        bpy.data.worlds.remove(world)
        if cam_data.users == 0:
            bpy.data.cameras.remove(cam_data)
        bpy.data.meshes.remove(me)
    return written


def _fmt(v, digits=4):
    return "n/a" if v is None else f"{v:.{digits}g}"


def report_markdown(rep, title):
    p, dn = rep["params"], rep["density"]
    lines = [f"# {title}", ""]
    lines.append(f"- target `{rep['target']}`: {rep['source']['vertices']} vertices, {rep['source']['faces']} faces, "
                 f"area {_fmt(rep['source']['area'])}, height {_fmt(rep['height'])} along {rep['up_axis']}")
    lines.append(f"- scale {_fmt(p['scale'])} (heat flow, {p['cg_iterations']} solver iterations), "
                 f"min depth {_fmt(p['min_depth'])}, chord tolerance {_fmt(p['tolerance'])}, "
                 f"mean source edge {_fmt(p['mean_edge'])}")
    merged = rep.get("merged_from_previous")
    if merged:
        md, mo = merged["details"], merged["openings"]
        lines.append(f"- merged with the previous survey: {md['matched']} detail(s) kept their id and decisions, "
                     f"{md['new']} new, {md['manual_kept']} hand-added kept; openings {mo['matched']} matched, "
                     f"{mo['new']} new")
        for item in md["previous_unmatched"] + mo["previous_unmatched"]:
            label = f"{item.get('id')} {item.get('name') or ''}".strip()
            if item.get("keep") is False:
                lines.append(f"  - previously dropped: {label} ({item.get('reason') or 'no reason recorded'})")
            else:
                lines.append(f"  - **review required: {label}** — recheck its position and restore it with "
                             "the same id, or record a drop decision with a reason")
    lines.append(f"- edge length for the tolerance: p10 {_fmt(dn['edge_p10'])}, p50 {_fmt(dn['edge_p50'])}, "
                 f"p90 {_fmt(dn['edge_p90'])}; estimated quads {dn['estimated_quads']:.0f} "
                 f"(target has {rep['source']['faces']} faces)")
    limited = dn["source_limited"]
    lines.append(f"- if limited to the source mean edge {_fmt(limited['source_mean_edge'])}: "
                 f"p50 {_fmt(limited['edge_p50'])}, estimated quads {limited['estimated_quads']:.0f}; "
                 f"surface area exceeding chord tolerance {_fmt(limited['area_above_tolerance'])}")
    if limited["floor_exceeds_max"]:
        lines.append(f"- source mean edge exceeds the planned maximum {_fmt(limited['max_edge'])}; "
                     "both length limits cannot be met together")
    lines.append("")
    lines.append("## Details")
    lines.append("Name every row in the JSON; set keep false with a reason only for what is deliberately dropped. "
                 "Protrusions (fingers, ears), rows touching an open boundary and halos (the shallow opposite "
                 "ring the filter leaves around a strong detail) are listed last; check them on the relief map "
                 "and drop the artefacts with a reason.")
    lines.append("")
    lines.append("| id | name | type | peak | depth | width | length | edge hint | flags |")
    lines.append("|---|---|---|---|---|---|---|---|---|")
    for d in rep["details"]:
        flags = [f for f, on in (("protrusion", d.get("protrusion")), ("near boundary", d.get("near_boundary")),
                                 ("halo", d.get("halo")), ("dropped", d.get("keep") is False)) if on]
        if d.get("rim_samples_without_direction"):
            flags.append(f"{d['rim_samples_without_direction']} rim sample(s) without direction omitted")
        peak = ", ".join(f"{x:.4g}" for x in d.get("peak") or d["points"][0])
        lines.append(f"| {d['id']} | {d.get('name', '')} | {d.get('type', 'manual')} | ({peak}) | {_fmt(d['depth'])} | "
                     f"{_fmt(d.get('width'))} | {_fmt(d.get('length'))} | {_fmt(d.get('edge_hint'))} | {', '.join(flags)} |")
    if rep.get("details_omitted"):
        lines.append(f"\n{rep['details_omitted']} weaker details omitted (raise --max-details or --min-depth).")
    lines.append("")
    lines.append("## Openings (closed boundary loops of the target)")
    lines.append("Real openings (mouth, eyes, a hole) must stay open in the retopo; retopo_metrics.py --details "
                 "fails when one is closed over. Set keep false with a reason for a border that is not meant "
                 "to survive (the mirror cut of a half model, scan holes).")
    lines.append("")
    lines.append("| id | name | centroid | perimeter | edges | closed | kept |")
    lines.append("|---|---|---|---|---|---|---|")
    for o in rep.get("openings", []):
        c = ", ".join(f"{x:.4g}" for x in o["centroid"])
        lines.append(f"| {o['id']} | {o.get('name', '')} | ({c}) | {_fmt(o['perimeter'])} | {o.get('edge_count', '')} | "
                     f"{o.get('closed', '')} | {o.get('keep', True)} |")
    for chain in rep.get("damaged_borders", []):
        lines.append(f"- damaged boundary (not an opening): {chain['edge_count']} edges at {chain['centroid']}")
    lines.append("")
    lines.append(f"## Height bands ({rep['up_axis']})")
    lines.append("| from | to | area | edge p50 | estimated quads | details |")
    lines.append("|---|---|---|---|---|---|")
    for b in rep["bands"]:
        lines.append(f"| {_fmt(b['from'])} | {_fmt(b['to'])} | {_fmt(b['area'])} | {_fmt(b['edge_p50'])} | "
                     f"{b['estimated_quads']:.0f} | {' '.join(b['details'])} |")
    if rep.get("views"):
        lines.append("")
        lines.append(f"## Views\n{len(rep['views'])} image(s) in `{os.path.dirname(rep['views'][0])}`")
    return "\n".join(lines) + "\n"


def run(target, out, *, up="z", scale=None, min_depth=None, tolerance=None, max_details=200,
        views=True, focus_top=12, res=1200):
    """Survey `target` and write <out>.json / <out>.md / <out>_views."""
    obj = bio.get_mesh_object(target)
    if up not in AXES:
        raise ValueError("--up must be x, y or z")
    t0 = time.time()
    V, F, E, T, local_signature, frame = target_arrays(obj, include_frame=True)
    core.validate_coordinates(V, label=f"target {obj.name}")
    if not len(T):
        raise ValueError(f"Target {obj.name!r} has no faces to survey")
    rep, fields = sc.survey(V, F, T=T, E=E, scale=scale, min_depth=min_depth, tolerance=tolerance,
                            up=AXES[up], max_details=max_details)
    rep["target"] = obj.name
    rep["target_signature"] = bio.surface_signature(V, T)
    rep["target_local_signature"] = local_signature
    rep["target_frame"] = frame
    rep["source_file"] = bpy.data.filepath
    previous = None
    if os.path.exists(out + ".json"):
        with open(out + ".json", encoding="utf-8") as fh:
            previous = json.load(fh)
        # 历史测绘没有版本号，但有稳定的几何、参数和特征字段。报告等其他 JSON 不能被接管。
        if (not isinstance(previous, dict) or not isinstance(previous.get("details"), list)
                or not isinstance(previous.get("params"), dict) or "min_depth" not in previous["params"]
                or not isinstance(previous.get("source"), dict) or "vertices" not in previous["source"]
                or "height" not in previous or not isinstance(previous.get("density"), dict)
                or not previous.get("target_signature") or not previous.get("target")):
            raise ValueError(f"{out}.json exists but is not a target survey; use a different --out")
        if previous.get("survey_version") not in (None, 1, sc.SURVEY_VERSION):
            raise ValueError(f"{out}.json uses an unsupported survey version; use a different --out")
        if previous["target"] != obj.name:
            raise ValueError(f"{out}.json belongs to {previous['target']!r}, not {obj.name!r}; use a different --out")
        old_file, new_file = previous.get("source_file"), rep["source_file"]
        if (old_file and new_file and os.path.normcase(old_file) != os.path.normcase(new_file)
                and previous["target_signature"] != rep["target_signature"]
                and previous.get("target_local_signature") != local_signature):
            raise ValueError(f"{out}.json belongs to a different file and surface; use a different --out")
        sc.merge_survey(previous, rep)
    rep["seconds"] = round(time.time() - t0, 2)
    sc.load_details(out + ".json", data=rep)
    if views:
        rep["views"] = render_relief(V, T, fields["height"], rep["params"]["min_depth"],
                                     [d for d in rep["details"] if "vertex_ids" in d],
                                     out + "_views", res=res, focus_top=focus_top)
    for d in rep["details"]:
        d.pop("vertex_ids", None)
    os.makedirs(os.path.dirname(os.path.abspath(out)) or ".", exist_ok=True)
    markdown = report_markdown(rep, f"Target survey - {obj.name}")
    # 清单承载人工处置。先完整写入同卷临时文件，以免中断截断唯一的 JSON。
    staged = tempfile.NamedTemporaryFile("w", dir=os.path.dirname(os.path.abspath(out)), delete=False,
                                         encoding="utf-8")
    try:
        with staged:
            json.dump(rep, staged, indent=1, ensure_ascii=False, allow_nan=False)
        os.replace(staged.name, out + ".json")
    finally:
        if os.path.exists(staged.name):
            os.unlink(staged.name)
    with open(out + ".md", "w", encoding="utf-8") as fh:
        fh.write(markdown)
    surface = [d for d in rep["details"] if "score" in d and is_surface_detail(d)]
    print(f"[survey] {obj.name}: {len(rep['details'])} detail(s) ({len(surface)} surface), "
          f"{len(rep['openings'])} opening(s), estimated quads {rep['density']['estimated_quads']:.0f}, "
          f"edge p50 {rep['density']['edge_p50']:.4g}, {rep['seconds']} s -> {out}.json/.md")
    merged = rep.get("merged_from_previous")
    if merged:
        print(f"[survey] merged with the previous {out}.json: {merged['details']['matched']} detail(s) kept their "
              f"decisions, {merged['details']['manual_kept']} hand-added kept")
        for kind in ("details", "openings"):
            for item in merged[kind]["previous_unmatched"]:
                if item.get("keep") is not False:
                    print(f"[survey] review {item.get('id')} {item.get('name') or ''}: "
                          f"see merged_from_previous.{kind}.previous_unmatched")
    return rep


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--target", required=True)
    ap.add_argument("--out", required=True, help="output prefix, e.g. retopo_work/survey/target")
    ap.add_argument("--up", default="z", choices=sorted(AXES))
    ap.add_argument("--scale", type=float, help="largest detail size kept out of the base surface")
    ap.add_argument("--min-depth", type=float, help="smallest relief listed as a detail")
    ap.add_argument("--tolerance", type=float, help="chord error for the edge length estimate")
    ap.add_argument("--max-details", type=int, default=200)
    ap.add_argument("--no-views", action="store_true")
    ap.add_argument("--focus-top", type=int, default=12, help="close-ups of the first N surface details")
    ap.add_argument("--res", type=int, default=1200)
    a = ap.parse_args(bio.script_args())
    for name in ("scale", "min_depth", "tolerance"):
        v = getattr(a, name)
        if v is not None and not (math.isfinite(v) and v > 0):
            ap.error(f"--{name.replace('_', '-')} must be a positive number")
    try:
        run(a.target, a.out, up=a.up, scale=a.scale, min_depth=a.min_depth, tolerance=a.tolerance,
            max_details=a.max_details, views=not a.no_views, focus_top=a.focus_top, res=a.res)
    except (ValueError, OSError) as exc:
        ap.error(str(exc))


if __name__ == "__main__":
    main()
