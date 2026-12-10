"""retopo_views.py - visual QA renders of the bare wireframe (Blender, Workbench).

Renders in a temporary scene, from temporary copies, so the user's scene,
objects and render settings are untouched.  Back-facing wires are hidden by
the solid surface, so what you see is the visible-surface wiring.

Command line:
    blender -b scene.blend --python retopo_views.py -- \
        --retopo RETOPO --out qa/iter03/views \
        [--views front back left right oblique_fl oblique_br top] \
        [--modes wire smooth subd heat:flow_hf_deg heat:sj_min heat:dist_rel_h] \
        [--focus RG_eye TZ_cheek__mouth] [--res 1400] [--wire-scale 0.035] \
        [--mesh-mode control|base|evaluated] [--subd 2]

Modes
    wire     flat shading + wireframe        (edge flow, spacing, checkerboard)
    smooth   smooth shading + wireframe
    subd     extra Catmull-Clark levels on the selected stage (pinches, shrinkage)
    heat:F   QA colour field F + wireframe   (needs retopo_metrics.py first;
             fields: flow_hf_deg spacing_ratio zigzag pole sj_min angle_dev
             aspect ortho_cos warp opp_edge_angle density_ratio dist_rel_h
             is_triangle is_ngon)
--focus renders each vertex group from its own mean normal plus an oblique.
Stage and extra subdivision levels follow the saved metrics QA when available;
without a matching QA they default to control and 2. Heat maps require the
current geometry at the measured stage.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import blender_io as bio  # noqa: E402
import bpy  # noqa: E402
import retopo_core as core  # noqa: E402
from mathutils import Euler, Matrix, Vector  # noqa: E402

VIEW_DIRS = {
    "front": (0, -1, 0), "back": (0, 1, 0), "left": (-1, 0, 0), "right": (1, 0, 0),
    "top": (0, 0, 1), "bottom": (0, 0, -1),
    "oblique_fl": (-1, -1, 0.6), "oblique_fr": (1, -1, 0.6),
    "oblique_bl": (-1, 1, 0.6), "oblique_br": (1, 1, 0.6),
}
DEFAULT_VIEWS = ["front", "back", "left", "right", "oblique_fl", "oblique_br"]
DEFAULT_MODES = ["wire", "subd"]


def _setup_scene(res):
    scn = bpy.data.scenes.new("RETOPO_QA_RENDER")
    scn.render.engine = 'BLENDER_WORKBENCH'
    scn.render.resolution_x = res
    scn.render.resolution_y = res
    scn.render.resolution_percentage = 100
    scn.render.film_transparent = False
    scn.render.image_settings.file_format = 'PNG'
    for attr, val in (("view_transform", "Standard"), ("look", "None")):
        try:
            setattr(scn.view_settings, attr, val)
        except Exception:
            pass
    try:
        scn.display.render_aa = '8'
    except Exception:
        pass
    sh = scn.display.shading
    sh.light = 'STUDIO'
    sh.color_type = 'OBJECT'
    for attr, val in (("show_shadows", False), ("show_cavity", False),
                      ("show_object_outline", False), ("show_specular_highlight", False)):
        try:
            setattr(sh, attr, val)
        except Exception:
            pass
    world = bpy.data.worlds.new("RETOPO_QA_WORLD")
    world.color = (0.20, 0.20, 0.22)
    scn.world = world
    cam_data = bpy.data.cameras.new("RETOPO_QA_CAM")
    cam_data.type = 'ORTHO'
    cam = bpy.data.objects.new("RETOPO_QA_CAM", cam_data)
    scn.collection.objects.link(cam)
    scn.camera = cam
    return scn, world, cam


def _copy(mesh, scn, name, color=(0.8, 0.8, 0.8, 1.0), flat=None, mods=(), matrix=None):
    # 使用已冻结的几何，后台渲染不会再套用一遍源对象的 render_levels。
    dup = bpy.data.objects.new(name, mesh.copy())
    scn.collection.objects.link(dup)
    if matrix is not None:
        # 保留法线等方向数据的变换；顶点在相机原点附近以双精度计算后才写回 Mesh。
        dup.data.transform(Matrix(matrix[:3, :3]).to_4x4())
        co = bio.mesh_coordinates(mesh, matrix)
        dup.data.vertices.foreach_set("co", co.astype(np.float32).ravel())
        dup.data.update()
    dup.hide_render = False
    dup.hide_viewport = False
    dup.color = color
    if flat is not None:
        dup.data.polygons.foreach_set("use_smooth", [not flat] * len(dup.data.polygons))
        dup.data.update()
    for kind, settings in mods:
        m = dup.modifiers.new(name=f"QA_{kind}", type=kind)
        for k, v in settings.items():
            setattr(m, k, v)
    return dup


def _wire_mods(thickness):
    return [('WIREFRAME', {"thickness": thickness, "use_replace": True, "use_even_offset": True,
                           "use_relative_offset": False, "use_boundary": True, "offset": 0.0})]


def _frame(cam, center, radius, direction, margin=1.25):
    d = Vector(direction).normalized()
    cam.data.ortho_scale = 2.0 * radius * margin
    cam.location = Vector(center) + d * (radius * 4.0)
    cam.data.clip_start = max(radius * 0.01, 1e-4)
    cam.data.clip_end = radius * 10.0
    if abs(d.z) > 0.999:
        cam.rotation_euler = Euler((0.0, 0.0, 0.0)) if d.z > 0 else Euler((math.pi, 0.0, 0.0))
    else:
        cam.rotation_euler = (-d).to_track_quat('-Z', 'Y').to_euler()


def _render(scn, path):
    os.makedirs(os.path.dirname(os.path.abspath(path)) or ".", exist_ok=True)
    scn.render.filepath = path
    bpy.ops.render.render(write_still=True, scene=scn.name)
    return path


def _clear(scn, keep):
    for o in list(scn.collection.objects):
        if o not in keep:
            me = o.data
            bpy.data.objects.remove(o, do_unlink=True)
            if me is not None and getattr(me, "users", 1) == 0 and isinstance(me, bpy.types.Mesh):
                bpy.data.meshes.remove(me)


def run(retopo, out, views=None, modes=None, focus=None, res=1400, wire_scale=0.035, *,
        mesh_mode=None, subd=None):
    """为同一阶段出全身、局部、热图和额外细分图，返回写出的图片路径。

    Args:
        retopo, out: 待验收网格对象名、输出目录。
        views, modes: 方向和模式列表；默认正反侧及斜视，绘制线框与细分图。
        focus: 需要按本阶段顶点组取景的组名列表。
        res, wire_scale: 图像边长和相对于平均边长的线宽。
        mesh_mode, subd: 阶段和额外细分级数。默认沿用配套度量；单独运行用 control 和 2。

    Returns:
        已写出的 PNG 路径列表。
    """
    obj = bio.get_mesh_object(retopo)
    views = views or DEFAULT_VIEWS
    modes = modes or DEFAULT_MODES
    qa = bpy.data.objects.get(f"{obj.name}_QA")
    measured_mode = qa.get("qa_mesh_mode") if qa else None
    if mesh_mode is None:
        mesh_mode = measured_mode or "control"
    if subd is None:
        subd = qa.get("qa_subd_levels", 2) if measured_mode == mesh_mode else 2
    subd = bio.subdivision_levels(subd)

    with bio.mesh_stage(obj, mesh_mode) as (mesh, matrix, groups):
        V, F, E = bio.mesh_arrays(mesh, matrix)
        if not F:
            raise ValueError(f"{obj.name} has no faces at stage {mesh_mode}")
        origin = bio.qa_world_origin(V)
        V -= origin
        render_matrix = np.array(matrix, dtype=np.float64)
        render_matrix[:3, 3] -= origin
        heat = [mode.split(":", 1)[1] for mode in modes if mode.startswith("heat:")]
        if heat:
            rerun = f"rerun retopo_metrics.py for {obj.name!r} with --mesh-mode {mesh_mode}"
            if qa is None or measured_mode != mesh_mode:
                raise ValueError(f"Heat map requires a matching measured stage (QA={measured_mode!r}); {rerun}")
            qa_v, qa_f, _ = bio.mesh_arrays(qa.data)
            if (not np.array_equal(qa.get("qa_world_origin"), origin)
                    or qa_f != F or not np.array_equal(qa_v, V.astype(np.float32))):
                raise ValueError(f"Heat map is stale: source geometry changed; {rerun}")
            for field in heat:
                if f"qac_{field}" not in qa.data.color_attributes:
                    raise ValueError(f"Missing heat field {field!r}; {rerun} with the required target")
            if "dist_rel_h" in heat:
                target = qa.get("qa_target")
                if target is None or bio.surface_signature(*bio.triangles_world(target)) != qa.get("qa_target_signature"):
                    raise ValueError(f"Distance heat map is stale: target geometry changed; {rerun} with --target")

        edges = np.asarray(E)
        h = float(np.linalg.norm(V[edges[:, 1]] - V[edges[:, 0]], axis=1).mean())
        center = (V.max(0) + V.min(0)) / 2
        radius = float(np.linalg.norm(V - center, axis=1).max())
        thick = wire_scale * h

        shots = [(v, center, radius, VIEW_DIRS[v]) for v in views]
        if focus:
            normals = core.vertex_normals(V, F)
            for g in focus:
                if g not in groups or len(groups[g]) == 0:
                    print(f"[views] focus group {g} not found / empty")
                    continue
                P = V[groups[g]]
                c = P.mean(0)
                r = max(float(np.linalg.norm(P - c, axis=1).max()), 2 * h)
                n = normals[groups[g]].sum(0)
                # 整圈顶点组的法向可能相互抵消，此时从正面取景。
                norm = np.linalg.norm(n)
                n = n / norm if norm > 1e-8 * len(P) else np.array(VIEW_DIRS["front"], dtype=float)
                side = np.cross(n, [0, 0, 1])
                if np.linalg.norm(side) < 1e-3:
                    side = np.cross(n, [1, 0, 0])
                side /= np.linalg.norm(side)
                shots.append((f"focus_{g}_normal", c, r, tuple(n)))
                shots.append((f"focus_{g}_oblique", c, r, tuple(n + 0.7 * side)))

        os.makedirs(out, exist_ok=True)
        scn, world, cam = _setup_scene(res)
        scn["qa_world_origin"] = origin.tolist()
        cam_data = cam.data
        written = []
        try:
            for mode in modes:
                _clear(scn, keep={cam})
                sh = scn.display.shading
                if mode in ("wire", "smooth"):
                    sh.light, sh.color_type = 'STUDIO', 'OBJECT'
                    _copy(mesh, scn, "QA_solid", flat=mode == "wire", matrix=render_matrix)
                    _copy(mesh, scn, "QA_wire", color=(0.03, 0.03, 0.03, 1), mods=_wire_mods(thick),
                          matrix=render_matrix)
                elif mode == "subd":
                    sh.light, sh.color_type = 'STUDIO', 'OBJECT'
                    with bio.subdivided_mesh(mesh, subd) as surface:
                        _copy(surface, scn, "QA_subd", flat=False, matrix=render_matrix)
                elif mode.startswith("heat:"):
                    field = mode.split(":", 1)[1]
                    sh.light, sh.color_type = 'FLAT', 'VERTEX'
                    solid = _copy(qa.data, scn, "QA_heat", flat=True)
                    bio.set_active_color(solid.data, f"qac_{field}")
                    wire = _copy(qa.data, scn, "QA_wire", mods=_wire_mods(thick))
                    ca = wire.data.color_attributes.new("qa_wire_dark", 'FLOAT_COLOR', 'CORNER')
                    ca.data.foreach_set("color", np.tile([0.03, 0.03, 0.03, 1.0], len(wire.data.loops)).astype(np.float32))
                    bio.set_active_color(wire.data, "qa_wire_dark")
                else:
                    print(f"[views] unknown mode {mode}")
                    continue
                tag = mode.replace(":", "_")
                for shot_name, c, r, d in shots:
                    _frame(cam, c, r, d)
                    written.append(_render(scn, os.path.join(out, f"{shot_name}__{tag}.png")))
        finally:
            _clear(scn, keep=set())
            bpy.data.scenes.remove(scn)
            bpy.data.worlds.remove(world)
            if cam_data.users == 0:
                bpy.data.cameras.remove(cam_data)
        with open(os.path.join(out, "views_index.json"), "w", encoding="utf-8") as fh:
            json.dump({"object": obj.name, "mesh_mode": mesh_mode, "subd": subd, "images": written}, fh, indent=1)
        print(f"[views] {len(written)} image(s) -> {out}")
        return written


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--retopo", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--views", nargs="*")
    ap.add_argument("--modes", nargs="*")
    ap.add_argument("--focus", nargs="*")
    ap.add_argument("--res", type=int, default=1400)
    ap.add_argument("--wire-scale", type=float, default=0.035)
    ap.add_argument("--mesh-mode", choices=("base", "control", "evaluated"))
    ap.add_argument("--subd", type=int, help="extra Catmull-Clark levels on the chosen stage")
    a = ap.parse_args(bio.script_args())
    run(a.retopo, a.out, views=a.views, modes=a.modes, focus=a.focus, res=a.res, wire_scale=a.wire_scale,
        mesh_mode=a.mesh_mode, subd=a.subd)


if __name__ == "__main__":
    main()
