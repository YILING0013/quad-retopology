"""在真实的 Blender 后台场景里核对分阶段度量、出图的几何和相机。"""

import json
import os
from pathlib import Path
from unittest.mock import patch

import bmesh
import bpy
import numpy as np
from bpy_extras.object_utils import world_to_camera_view
from mathutils import Vector

import blender_io as bio
import retopo_metrics
import retopo_views


def _world_points(obj, mesh):
    """用独立的双精度矩阵运算转换原生顶点，避免远坐标下的毫米偏移被截断。"""
    matrix = np.array(obj.matrix_world, dtype=np.float64)
    local = np.array([v.co[:] for v in mesh.vertices], dtype=np.float64)
    return local @ matrix[:3, :3].T + matrix[:3, 3]


def _point_error(a, b):
    """比较两组实际空间点，允许 Blender 在物化网格时改变顶点编号。"""
    if len(a) != len(b):
        return None
    delta = a[:, None, :] - b[None, :, :]
    dist2 = np.einsum("ijk,ijk->ij", delta, delta)
    return float(np.sqrt(max(dist2.min(axis=0).max(), dist2.min(axis=1).max())))


def _expect_stale(src, folder, stage, field, reason, chk):
    """检查过期热图是否在开始渲染前给出相应原因。"""
    with patch.object(retopo_views, "_render", side_effect=AssertionError("stale heat map reached the renderer")):
        try:
            retopo_views.run(src.name, str(folder / "stale"), views=["front"], modes=["heat:" + field], mesh_mode=stage)
        except ValueError as exc:
            chk(reason in str(exc), f"heat:{field} rejects {reason}: {exc}")
        else:
            chk(False, f"heat:{field} should reject {reason}")


def check_view_stages(out, chk, render):
    """对照原生修改器求值、度量和每张图送渲时的几何，验证三种网格阶段。

    Args:
        out: 烟雾测试的输出目录。
        chk: 接收布尔值和说明的测试记录函数。
        render: 为假时只做网格和细分度量，跳过所有渲染与读图。
    Returns:
        None。实际测量和渲染记录写入输出目录。
    """
    folder = Path(out) / "view_stages"
    folder.mkdir(exist_ok=True, parents=True)
    verts = [(0.5 * x, -0.14 * x * (3 - x) - 0.06 * z, 0.6 * z) for z in range(5) for x in range(4)]
    faces = [[i, i + 1, i + 5, i + 4] for z in range(4) for i in range(4 * z, 4 * z + 3)]
    src = bio.create_mesh_object("SMOKE_ViewStages", verts, faces)
    # 在 10 万单位处，单精度相邻可表示数的间隔大于该模型的整圈宽度。
    src.location = (100000.0, -120000.0, 75000.0)
    src.scale = (.001, .001, .001)
    bio.set_vertex_group(src, "RG_upper", [i for i in range(len(verts)) if i % 4 >= 2 and i // 4 >= 2])
    src.modifiers.new("M", 'MIRROR')
    smooth = src.modifiers.new("S", 'SUBSURF')
    smooth.levels, smooth.render_levels = 1, 2
    shift = src.modifiers.new("D", 'DISPLACE')
    shift.direction, shift.mid_level, shift.strength = 'X', 0.0, 16.0
    shift.show_render = False

    # 真值来自一份可见副本，直接在 Blender 中开关原生修改器。大位移会让错阶段取景的热图全空。
    truth = src.copy()
    truth.name = "SMOKE_VisibleOracle"
    bpy.context.scene.collection.objects.link(truth)
    extra = truth.modifiers.new("Extra", 'SUBSURF')
    extra.levels = 1
    src.hide_viewport = True
    src.hide_render = True
    target = bio.create_mesh_object("SMOKE_ViewsTarget", verts, faces)
    target.location = src.location
    target.scale = src.scale
    target.modifiers.new("M", 'MIRROR')
    modifier_state = [(m.as_pointer(), m.show_viewport, m.show_render) for m in src.modifiers]
    observations = {}

    for stage in ("control", "base", "evaluated"):
        truth.modifiers["M"].show_viewport = stage != "base"
        truth.modifiers["S"].show_viewport = truth.modifiers["D"].show_viewport = stage == "evaluated"
        expected = {}
        for subdivided in (False, True):
            extra.show_viewport = subdivided
            bpy.context.view_layer.update()
            eo = truth.evaluated_get(bpy.context.evaluated_depsgraph_get())
            points = _world_points(eo, eo.data)
            if not subdivided:
                gid = truth.vertex_groups["RG_upper"].index
                members = [v.index for v in eo.data.vertices if any(g.group == gid and g.weight > 0 for g in v.groups)]
                focus_points = points[members]
                focus_center = focus_points.mean(axis=0)
            expected[subdivided] = (points, len(eo.data.polygons))

        opts = {} if stage == "control" else {"mesh_mode": stage}
        report = retopo_metrics.run(src.name, target.name, subd=1, samples=500, out=str(folder / f"metrics_{stage}"), **opts)
        qa = bpy.data.objects[report["qa_object"]]
        pts, nfaces = expected[False]
        subd_pts, subd_faces = expected[True]
        tolerance = float(np.ptp(pts, axis=0).max() * 1e-5)
        qa_anchor = np.array(qa.matrix_world.translation, dtype=np.float64)
        chk(np.max(abs(pts)) >= 100000 and .001 < np.ptp(pts, axis=0).max() < .004
            and len(np.unique(pts, axis=0)) == len(pts),
            f"{stage}: independent native world coordinates preserve all {len(pts)} vertices of the millimetre mesh")
        error = _point_error(_world_points(qa, qa.data), pts)
        chk(report["object"]["mesh_mode"] == stage and report["topology"]["faces"] == nfaces
            and len(qa.data.polygons) == nfaces and error is not None and error < tolerance,
            f"hidden {stage}: metrics and its QA mesh agree with visible native geometry ({nfaces} faces, error {error})")
        sd = report["surface_subd"]
        # 原生细分点到可见目标的距离也应一致，面数相同仍可能位于错误的世界位置。
        _, distances, _ = bio.SurfaceProjector(target).nearest(subd_pts)
        expected_p95 = float(np.percentile(distances, 95) / report["scale"]["mean_edge"])
        actual_p95 = sd.get("forward_vertices", {}).get("p95")
        chk(sd.get("faces") == subd_faces and actual_p95 is not None and np.isclose(actual_p95, expected_p95, rtol=1e-6, atol=1e-5),
            f"hidden {stage}: one additional native Subsurf level gives {subd_faces} faces, distance p95 {expected_p95:.5f} (got {sd.get('faces')}, {actual_p95})")
        observations[stage] = {"native_faces": nfaces, "native_extra_subd_faces": subd_faces, "qa_point_error": error,
                               "native_extra_subd_distance_p95": expected_p95, "shots": {}}
        if not render:
            continue

        stage_dir = folder / stage
        original_render = retopo_views._render

        def observe(scene, path):
            # 在生产渲染入口观察实际临时场景。相机和实体都从该场景的依赖图读取。
            shot, mode = Path(path).stem.split("__", 1)
            ref, count = expected[mode == "subd"]
            with bpy.context.temp_override(scene=scene, view_layer=scene.view_layers[0]):
                dg = bpy.context.evaluated_depsgraph_get()
                origin = np.array(scene.get("qa_world_origin", (0., 0., 0.)))
                solids = [o for o in scene.objects if o.type == 'MESH' and not any(m.type == 'WIREFRAME' for m in o.modifiers)]
                solid = solids[0].evaluated_get(dg)
                coords = _world_points(solid, solid.data) + origin
                solid_error = _point_error(coords, ref)
                mesh_faces = len(solid.data.polygons)
                wires = [o for o in scene.objects if o.type == 'MESH' and any(m.type == 'WIREFRAME' for m in o.modifiers)]
                wire_error = None
                if wires:
                    wire_error = _point_error(_world_points(wires[0], wires[0].data) + origin, ref)
                cam = scene.camera.evaluated_get(dg)
                center = focus_center if shot.startswith("focus_") else (pts.min(axis=0) + pts.max(axis=0)) / 2
                center_uvz = world_to_camera_view(scene, cam, Vector(center - origin))
                framing_error = float(max(abs(center_uvz.x - .5), abs(center_uvz.y - .5)))
                framing_ok = framing_error < .01 and center_uvz.z > 0
                framed_points = focus_points if shot.startswith("focus_") else ref
                uvz = np.array([tuple(world_to_camera_view(scene, cam, Vector(p - origin))) for p in framed_points])
                framing_ok = framing_ok and bool(np.all((uvz[:, :2] >= 0) & (uvz[:, :2] <= 1)) and np.all(uvz[:, 2] > 0))
            saved = original_render(scene, path)
            image = bpy.data.images.load(os.fspath(saved), check_existing=False)
            try:
                pixels = np.empty(len(image.pixels), dtype=np.float32)
                image.pixels.foreach_get(pixels)
                rgb = pixels.reshape(-1, 4)[:, :3]
                # Workbench 背景可有轻微色差；热图本身具有明显饱和度，可直接检出只有背景的图。
                foreground = np.ptp(rgb, axis=1) > .20 if mode.startswith("heat_") else np.max(abs(rgb - rgb[0]), axis=1) > .15
                foreground_pixels = int(foreground.sum())
            finally:
                bpy.data.images.remove(image)
            geom_ok = np.array_equal(origin, qa_anchor) and mesh_faces == count and solid_error is not None and solid_error < tolerance
            wire_ok = (not wires) if mode == "subd" else (len(wires) == 1 and wire_error is not None and wire_error < tolerance)
            key = Path(path).name if Path(path).parent == stage_dir else str(Path(path).relative_to(folder).as_posix())
            observations[stage]["shots"][key] = {
                "faces": mesh_faces, "solid_point_error": solid_error, "wire_point_error": wire_error,
                "render_origin": origin.tolist(), "saved_qa_origin": qa_anchor.tolist(),
                "center_image_error": framing_error, "foreground_pixels": foreground_pixels,
                "passed": bool(geom_ok and wire_ok and framing_ok and foreground_pixels > 100),
            }
            return saved

        # 默认用本轮指标记录的一层细分；另外两种阶段明确传参。
        if opts:
            opts["subd"] = 1
        with patch.object(retopo_views, "_render", side_effect=observe):
            paths = retopo_views.run(src.name, str(stage_dir), views=["front"], focus=["RG_upper"],
                                     modes=["wire", "smooth", "subd", "heat:dist_rel_h"], res=160, **opts)
        shots = observations[stage]["shots"]
        failed = [name for name, item in shots.items() if not item["passed"]]
        chk(len(paths) == len(shots) == 12 and not failed, f"{stage}: 12 global/focus renders match native geometry, framing and pixels; failed {failed}")

        if stage == "control":
            # 没跑过度量的文件也能直接看控制线。另一个目录保留该次真实默认出图。
            qa.name = "SMOKE_PriorQA"
            with patch.object(retopo_views, "_render", side_effect=observe):
                standalone = retopo_views.run(src.name, str(folder / "no_qa"), views=["front"], modes=["wire"], res=160)
            chk(len(standalone) == 1 and shots["no_qa/front__wire.png"]["passed"], "without a prior QA object the default wire view shows the control cage")
            qa.name = report["qa_object"]
        elif stage == "evaluated":
            with patch.object(retopo_views, "_render", side_effect=observe):
                inherited = retopo_views.run(src.name, str(folder / "from_qa"), views=["front"], modes=["subd"], res=160)
            chk(len(inherited) == 1 and shots["from_qa/front__subd.png"]["passed"],
                "a prior evaluated QA report supplies both mesh stage and extra subdivision level")

    _expect_stale(src, folder, "base", "dist_rel_h", "matching measured stage", chk)

    # 用有空间变化的目标形变生成距离与颜色。比较同一个目标切换显隐前后的完整反向采样集。
    deform = target.vertex_groups.new(name="upper")
    deform.add([i for i in range(len(verts)) if i // 4 >= 2], 1, 'REPLACE')
    offset = target.modifiers.new("Local offset", 'DISPLACE')
    offset.vertex_group = deform.name
    offset.direction, offset.mid_level, offset.strength = 'Y', 0, 0.22
    captures = []
    for hidden in (False, True):
        target.hide_viewport = hidden
        bpy.context.view_layer.update()
        prefix = "target_hidden" if hidden else "target_visible"
        result = retopo_metrics.run(src.name, target.name, mesh_mode="base", subd=1, samples=1000,
                                    out=str(folder / prefix))
        qa = bpy.data.objects[result["qa_object"]]
        tv, triangles = bio.triangles_world(target)
        # 小网格低于抽样上限，实际反向检测逐个使用所有顶点和三角面中心。
        samples = np.vstack([tv, tv[triangles].mean(axis=1)])
        distances = np.array([v.value for v in qa.data.attributes["qa_dist_rel_h"].data])
        colors = np.array([v.color[:] for v in qa.data.color_attributes["qac_dist_rel_h"].data])
        pixels = None
        if render:
            path, = retopo_views.run(src.name, str(folder / prefix), views=["front"], modes=["heat:dist_rel_h"], res=160)
            image = bpy.data.images.load(path, check_existing=False)
            try:
                pixels = np.array(image.pixels[:])
            finally:
                bpy.data.images.remove(image)
        captures.append((result["surface"], result["surface_subd"], samples, distances, colors, pixels))
        chk(target.hide_viewport == hidden, f"measuring the {prefix} surface preserves its visibility")
    vis, hid = captures
    chk(vis[0] == hid[0] and vis[1] == hid[1] and vis[0]["backward"]["count"] == len(vis[2])
        and len(vis[2]) > len(verts) and np.ptp(vis[3]) > .05
        and all(np.array_equal(a, b) for a, b in zip(vis[2:5], hid[2:5])),
        f"visible and hidden modified target give identical surface reports, {len(vis[2])} samples, face distances and heat colors")
    if render:
        chk(np.array_equal(vis[5], hid[5]), "visible and hidden modified target produce pixel-identical distance heat renders")
    observations["base"]["target_visibility"] = {"visible_samples": len(vis[2]), "hidden_samples": len(hid[2]),
                                                  "face_distance_span": float(np.ptp(vis[3]))}
    target.hide_viewport = False

    src.data.vertices[0].co.y += .125
    src.data.update()
    _expect_stale(src, folder, "base", "sj_min", "source geometry changed", chk)
    src.data.vertices[0].co.y -= .125
    src.data.update()
    # 旋转两个相邻四边面之间的共享边。保持每个点的位置、顶点数、面数及面朝向。
    original = src.data
    changed = original.copy()
    bm = bmesh.new()
    bm.from_mesh(changed)
    bm.verts.ensure_lookup_table()
    edge = bm.edges.get((bm.verts[5], bm.verts[9]))
    bmesh.ops.rotate_edges(bm, edges=[edge], use_ccw=True)
    bm.to_mesh(changed)
    bm.free()
    old_edges = {tuple(sorted(e.vertices)) for e in original.edges}
    new_edges = {tuple(sorted(e.vertices)) for e in changed.edges}
    chk(old_edges != new_edges and len(changed.polygons) == len(original.polygons)
        and [v.co[:] for v in changed.vertices] == [v.co[:] for v in original.vertices],
        "source connectivity changes at exactly the same vertex coordinates and face count")
    src.data = changed
    _expect_stale(src, folder, "base", "sj_min", "source geometry changed", chk)
    src.data = original
    bpy.data.meshes.remove(changed)
    target.location.y += .5
    _expect_stale(src, folder, "base", "dist_rel_h", "target geometry changed", chk)
    if render:
        result = retopo_views.run(src.name, str(folder / "unrelated_heat"), views=["front"], modes=["heat:sj_min"], res=160)
        chk(len(result) == 1 and Path(result[0]).is_file(), "target-only movement leaves the source SJ heat map usable")
    del qa["qa_mesh_mode"]
    _expect_stale(src, folder, "base", "sj_min", "matching measured stage", chk)

    chk(src.hide_viewport and src.hide_render and smooth.levels == 1 and smooth.render_levels == 2
        and modifier_state == [(m.as_pointer(), m.show_viewport, m.show_render) for m in src.modifiers],
        "view QA preserves the hidden source, original modifiers, visibility and subdivision settings")
    with (folder / "observations.json").open("w", encoding="utf-8") as fh:
        json.dump(observations, fh, indent=2)
