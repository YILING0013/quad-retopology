"""回路工具的真实 Blender 回归场景，由 blender_smoketest.py 在独立场景运行。"""

import json
import math
import os
from pathlib import Path
import subprocess
from unittest.mock import patch

import bmesh
import bpy
import numpy as np

import blender_io as bio
import retopo_loops
import retopo_metrics


def _expect_mark_refusal(obj, mode, seed, chk):
    """确认不安全的写组操作在改动已有组之前就被拒绝。"""
    try:
        retopo_loops.run(obj.name, mesh_mode=mode, seeds=[seed], mark=True)
    except ValueError:
        chk(True, f"{obj.name} rejects --mark on {mode} in {obj.mode} mode")
    else:
        chk(False, f"{obj.name} must reject --mark on {mode} in {obj.mode} mode")


def _edit_state(obj):
    """记录编辑网格里的选择、顶点组顺序和各顶点权重，比较检查前后的状态。"""
    bm = bmesh.from_edit_mesh(obj.data)
    layer = bm.verts.layers.deform.active
    return (obj.mode, obj.vertex_groups.active_index,
            tuple(group.name for group in obj.vertex_groups),
            tuple(v.index for v in bm.verts if v.select),
            tuple(e.index for e in bm.edges if e.select),
            tuple(f.index for f in bm.faces if f.select),
            tuple(v.index for v in bm.select_history),
            tuple((v.index, tuple(sorted(v[layer].items()))) for v in bm.verts))


def check_loop_tools(out, chk):
    """用真实修改器、编辑网格和原生选择器检查回路工具。

    Args:
        out: 本次烟雾测试的报告目录。
        chk: 接收布尔值和说明的烟雾测试记录函数。
    Returns:
        None。逐项结果经 chk 汇入整套烟雾测试。
    """
    # 半圆柱的控制接口是 20 边，全栈细分后是 40 边。组名和种子必须属于同一求值网格。
    half_count, rows = 10, 4
    stride = half_count + 1
    verts = []
    for row in range(rows):
        for k in range(stride):
            t = math.pi * (k / half_count - 0.5)
            verts.append((0.0 if k in (0, half_count) else math.cos(t), math.sin(t), 0.5 * row))
    faces = [[i, i + 1, i + stride + 1, i + stride]
             for row in range(rows - 1) for i in range(row * stride, row * stride + half_count)]
    half = bio.create_mesh_object("SMOKE_Half", verts, faces)
    bio.set_vertex_group(half, "LOOP_mid", range(stride, stride * 2))
    mirror = half.modifiers.new("Mirror", 'MIRROR')
    mirror.use_clip = True
    mirror.use_mirror_merge = True
    subd = half.modifiers.new("Subdivision", 'SUBSURF')
    subd.levels = 1
    bpy.context.view_layer.update()
    mod_state = [(m.as_pointer(), m.show_viewport, m.show_render, m.show_in_editmode) for m in half.modifiers]
    control = retopo_loops.run(half.name, groups=["LOOP_mid"], borders=True, start_near=(0, -1, 0),
                               out=os.path.join(out, "loops"))
    prefixes = [[b["edge_count"], b["closed"]] for b in control["borders"]]
    chk(control["mesh_mode"] == "control" and control["passed"] and prefixes == [[20, True], [20, True]],
        f"default control reads two closed 20-edge interfaces with Mirror + Subsurf: {prefixes}")
    loop = control["groups"]["LOOP_mid"]
    chk(loop["ok"] and loop["size"] == 20 and all(t["closed"] and t["edge_count"] == 20 for t in loop["traces"]),
        "LOOP_mid is one selectable 20-edge control loop across Mirror")
    bounds = loop["world_bounds"]
    chk(np.allclose(bounds["min"], [-1, -1, 0.5]) and np.allclose(bounds["max"], [1, 1, 0.5])
        and np.allclose(bounds["span"], [2, 2, 0]),
        "the mirrored ring spans the full limb cross-section and has zero axial height")
    seed = loop["traces"][0]["seed"]
    traced = retopo_loops.run(half.name, seeds=[seed], rings=[seed])
    chk(traced["passed"] and traced["seeds"][0]["closed"] and traced["seeds"][0]["edge_count"] == 20
        and not traced["rings"][0]["closed"] and len(traced["rings"][0]["edges"]) == rows,
        "the same control seed traces a circumference loop and a longitudinal strip of opposite edges")
    base = retopo_loops.run(half.name, evaluated=False, groups=["LOOP_mid"], borders=True)
    chk(base["mesh_mode"] == "base" and not base["passed"] and not base["groups"]["LOOP_mid"]["ok"]
        and [b["edge_count"] for b in base["borders"]] == [26], "legacy False reads the open editable half")
    full = retopo_loops.run(half.name, evaluated=True, borders=True, out=os.path.join(out, "loops_full_stack"))
    chk(full["mesh_mode"] == "evaluated" and full["passed"] and [b["edge_count"] for b in full["borders"]] == [40, 40],
        "legacy True includes Subsurf and measures two 40-edge interfaces")
    # 度量与回路检查同一阶段：默认量镜像后的控制网，细分检查不叠在已有的细分预览上。
    cage_faces = 2 * half_count * (rows - 1)
    m_control = retopo_metrics.run(half.name, half.name, qa_object=False, subd=1, samples=2000)
    m_full = retopo_metrics.run(half.name, mesh_mode="evaluated", qa_object=False, subd=0)
    chk(m_control["object"]["mesh_mode"] == "control" and m_control["topology"]["faces"] == cage_faces
        and m_full["topology"]["faces"] == 4 * cage_faces,
        f"metrics measures the {cage_faces}-face mirrored cage by default, the Subsurf preview only on request")
    chk(m_control["surface_subd"].get("faces") == 4 * cage_faces,
        f"subdivision check adds one level to the cage, not to the Subsurf preview: {m_control['surface_subd']}")
    m_base = retopo_metrics.run(half.name, mesh_mode="base", qa_object=False)
    chk(all(metrics["object"]["evaluated"] is expected and loops["evaluated"] is expected
            and metrics["topology"]["verts"] == loops["verts"]
            for metrics, loops, expected in ((m_control, control, True), (m_base, base, False),
                                             (m_full, full, True))),
        "metrics and loops agree on vertex indices for the base, mirrored control and evaluated stages")
    mirror.show_viewport = False
    without_mirror = retopo_metrics.run(half.name, qa_object=False)
    cage = retopo_loops.run(half.name, borders=True)
    chk(not without_mirror["object"]["evaluated"] and not cage["evaluated"]
        and without_mirror["topology"]["verts"] == cage["verts"] == len(verts),
        "a disabled Mirror leaves control indices on the editable mesh even with Subsurf enabled")
    mirror.show_viewport = True
    typo_key = "regions.RG_nosuch.hf_residual_p95_deg"
    m_typo = retopo_metrics.run(half.name, half.name, qa_object=False, subd=0, samples=500, gates={typo_key: 3.0})
    failing = [g["gate"] for g in m_typo["gates"] if g["pass"] is False]
    chk(not m_typo["passed"] and failing == [typo_key]
        and all(g["pass"] is not None for g in m_typo["gates"] if g["gate"].startswith("surface.")),
        f"metrics fails a misspelt region gate and still judges the surface gates as defaults: {failing}")
    chk(mod_state == [(m.as_pointer(), m.show_viewport, m.show_render, m.show_in_editmode) for m in half.modifiers]
        and subd.levels == 1, "original modifiers, order, visibility and Subsurf level preserved")

    # 真实进程退出码决定批处理是否继续。只在临时报告目录和 Blender 出厂场景上测试。
    cli_dir = Path(out) / "metrics_cli"
    cli_dir.mkdir(exist_ok=True)
    for label, rule, status in [("pass", {}, 0), ("missing", {typo_key: 3.0}, 1),
                                ("invalid_op", {"topology.quads": ["==", 0]}, 2), ("missing_file", None, 2)]:
        prefix = cli_dir / label
        config = cli_dir / (label + "_gates.json")
        if rule is not None:
            config.write_text(json.dumps({"poles.max_cluster_size": 8, **rule}), encoding="utf-8")
        result = subprocess.run([bpy.app.binary_path, "-b", "--factory-startup", "--disable-autoexec", "-t", "1",
                                 "--python-expr", "import sys; sys.dont_write_bytecode = True",
                                 "--python-exit-code", "1", "--python", retopo_metrics.__file__, "--",
                                 "--retopo", "Cube", "--gates", str(config), "--no-qa-object", "--out", str(prefix)],
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, encoding="utf-8", errors="replace")
        correct = result.returncode == status
        if status in (0, 1) and correct:
            written = json.loads(prefix.with_suffix(".json").read_text(encoding="utf-8"))
            failed_gates = [g["gate"] for g in written["gates"] if g["pass"] is False]
            correct = (written["passed"] == (status == 0) and failed_gates == ([typo_key] if status else [])
                       and prefix.with_suffix(".md").is_file())
        chk(correct, f"metrics CLI {label} returns {status} with its expected result"
            + ("" if correct else f" (exit {result.returncode}): {result.stdout[-1000:]}"))

    half.vertex_groups.new(name="LOOP_empty")
    missing = retopo_loops.run(half.name, groups=["LOOP_mid", "NO_SUCH_*"])
    empty = retopo_loops.run(half.name, groups=["LOOP_mid", "LOOP_empty"])
    overlap = retopo_loops.run(half.name, groups=["LOOP_mid"], arcs=["*_mid"])
    chk(not missing["passed"] and bool(missing["problems"]), "missing required glob fails even when another loop passes")
    chk(not empty["passed"] and not empty["groups"]["LOOP_empty"]["ok"], "existing empty required group fails")
    chk(not overlap["passed"] and not overlap["groups"]["LOOP_mid"]["ok"], "one group cannot pass as both loop and arc")

    # 后台调用者依赖退出码。Blender 默认会吞掉普通 Python 异常的进程状态。
    for args, expected in [(["--retopo", half.name, "--groups", "NO_SUCH_*"], 1),
                           (["--retopo", half.name, "--mesh-mode", "evaluated",
                             "--seed", *map(str, seed), "--mark"], 2)]:
        with patch.object(bio, "script_args", return_value=args):
            try:
                retopo_loops.main()
            except SystemExit as exc:
                chk(exc.code == expected, f"CLI failure for {args[2:]} returns {expected}")
            else:
                chk(False, f"CLI failed to signal an error for {args[2:]}")

    saved = half.vertex_groups.new(name="TRACE_0")
    saved.add([0], 0.25, 'REPLACE')
    saved.add([stride], 0.75, 'REPLACE')
    _expect_mark_refusal(half, "control", seed, chk)
    chk(saved.weight(0) == 0.25 and saved.weight(stride) == 0.75, "refused Mirror mark preserves existing fractional weights")
    bpy.ops.object.select_all(action='DESELECT')
    half.select_set(True)
    bpy.context.view_layer.objects.active = half
    bpy.ops.object.mode_set(mode='EDIT')
    bpy.context.tool_settings.mesh_select_mode = (True, False, False)
    bpy.ops.mesh.select_all(action='DESELECT')
    bm = bmesh.from_edit_mesh(half.data)
    bm.verts.ensure_lookup_table()
    # 不切回对象模式、不刷新 Mesh，模拟用户刚在一条口沿边插入顶点。
    _, inserted = bmesh.utils.edge_split(bm.edges.get((bm.verts[2], bm.verts[3])), bm.verts[2], 0.5)
    bm.verts.index_update()
    bm.edges.index_update()
    inserted.select_set(True)
    bm.select_history.add(inserted)
    inserted[bm.verts.layers.deform.active][half.vertex_groups["LOOP_empty"].index] = 0.5
    before = _edit_state(half)
    live = retopo_loops.run(half.name, mesh_mode="base", borders=True)
    chk(live["verts"] == len(verts) + 1 and [b["edge_count"] for b in live["borders"]] == [27],
        "base reads the live Edit Mode split before switching back to Object Mode")
    live_members = retopo_loops.run(half.name, mesh_mode="base", groups=["LOOP_empty"])
    chk(live_members["groups"]["LOOP_empty"]["size"] == 1, "base reads a newly assigned Edit Mode weight")
    live_control = retopo_loops.run(half.name, borders=True)
    chk(live_control["passed"] and sorted(b["edge_count"] for b in live_control["borders"]) == [20, 22],
        "control mirrors the live Edit Mode split without adding Subsurf")
    live_full = retopo_loops.run(half.name, mesh_mode="evaluated", borders=True)
    chk(live_full["passed"] and sorted(b["edge_count"] for b in live_full["borders"]) == [40, 44],
        "evaluated mode includes the same live split before subdivision")
    edit_metrics = retopo_metrics.run(half.name, qa_object=False)
    chk(edit_metrics["topology"]["verts"] == live_control["verts"],
        "numeric QA reads the same edited mirrored cage as the loop checker")
    _expect_mark_refusal(half, "base", (stride + 1, stride + 2), chk)
    chk(before == _edit_state(half) and bpy.context.active_object == half and half.select_get(),
        "Edit Mode, selection, active group/history and every vertex group and weight preserved")
    bpy.ops.object.mode_set(mode='OBJECT')

    # 脚本里刚移动对象就查接口，首点仍应按此时的世界坐标选取。
    square = bio.create_mesh_object("SMOKE_WorldBoundary", [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0)],
                                    [[0, 1, 2, 3]])
    duplicate = [tuple(v.co) for v in square.data.vertices] * 2
    bad_target = bio.create_mesh_object("SMOKE_InvalidTarget", duplicate, [[0, 1, 2, 3], [4, 5, 6, 7]])
    bad_target.data.vertices[5].co.x = float("nan")
    bad_target.data.update()
    try:
        retopo_metrics.run(square.name, bad_target.name, qa_object=False, subd=0)
    except ValueError as exc:
        chk(bad_target.name in str(exc) and "vertex 5" in str(exc),
            "non-finite target vertex is identified before invalid surface samples can disappear")
    else:
        chk(False, "a coincident good target face must not mask the other face's NaN coordinate")
    empty_target = bio.create_mesh_object("SMOKE_TargetWithoutFaces", [(0, 0, 0)], [])
    for target, samples, reason in [(empty_target, 16, "no triangles"), (square, 0, "at least one sample")]:
        try:
            retopo_metrics.run(square.name, target.name, qa_object=False, subd=0, samples=samples)
        except ValueError as exc:
            chk(reason in str(exc), f"unmeasurable surface is reported: {reason}")
        else:
            chk(False, f"empty surface samples must not pass: {reason}")
    bpy.context.view_layer.update()
    for mode, x in [("base", 10), ("control", 20)]:
        square.location.x = x
        square.rotation_euler.z = math.pi
        report = retopo_loops.run(square.name, mesh_mode=mode, borders=True, start_near=(x, 0, 0))
        border = report["borders"][0]
        chk(report["passed"] and border["verts"][0] == 0 and
            math.dist(border["centroid"], (x - 0.5, -0.5, 0)) < 1e-5,
            f"{mode} uses the latest world transform when numbering an interface")

    # 将大平移直接写入 Blender 的单精度 Mesh 会让 2 mm 边的两端合并。
    far = bio.create_mesh_object("SMOKE_FarSmallQuad",
                                 [(0, 0, 0), (.002, 0, 0), (.002, .002, 0), (0, .002, 0)],
                                 [[0, 1, 2, 3]])
    far.location = (100000, 100000, 0)
    points, _, _, _ = bio.loop_mesh_arrays(far, mesh_mode="control")
    report = retopo_metrics.run(far.name, qa_object=False, subd=0)
    edge_length = math.dist(points[0], points[1])
    chk(len({tuple(p) for p in points}) == 4 and math.isclose(edge_length, .002, rel_tol=1e-5)
        and report["topology"]["duplicate_verts"] == 0 and report["passed"],
        "far from the origin, a valid 2 mm control quad still has four distinct measured vertices")

    # GN 输出另一张顶点数完全相同、编号倒序的网格。原组的编号仍能组成一个圈，但它指向另一行。
    count = 12
    cyl = [(math.cos(2 * math.pi * i / count), math.sin(2 * math.pi * i / count), j)
           for j in range(4) for i in range(count)]
    sides = [[j * count + i, j * count + (i + 1) % count,
              (j + 1) * count + (i + 1) % count, (j + 1) * count + i] for j in range(3) for i in range(count)]
    src = bio.create_mesh_object("SMOKE_SourceIds", cyl, sides)
    bio.set_vertex_group(src, "LOOP_mid", range(count, 2 * count))
    bio.set_vertex_group(src, "RG_band", range(2 * count))
    replacement = bio.create_mesh_object("SMOKE_ReversedIds", cyl[::-1],
                                         [[len(cyl) - 1 - v for v in face] for face in sides])
    graph = bpy.data.node_groups.new("SMOKE_Reindex", 'GeometryNodeTree')
    if hasattr(graph, "interface"):
        graph.interface.new_socket(name="Geometry", in_out='OUTPUT', socket_type='NodeSocketGeometry')
    else:
        graph.outputs.new('NodeSocketGeometry', "Geometry")
    obj_info = graph.nodes.new('GeometryNodeObjectInfo')
    obj_info.inputs["Object"].default_value = replacement
    graph.links.new(obj_info.outputs["Geometry"], graph.nodes.new('NodeGroupOutput').inputs["Geometry"])
    src.modifiers.new("Replace geometry", 'NODES').node_group = graph
    bpy.context.view_layer.update()
    # 该分区在基础网上覆盖两圈顶点、其间一排面；替换网格同顶点数但没有这些权重。
    base_metrics = retopo_metrics.run(src.name, evaluated=False, qa_object=False, out=os.path.join(out, "regions_base"))
    eval_metrics = retopo_metrics.run(src.name, evaluated=True, qa_object=False, out=os.path.join(out, "regions_evaluated"))
    band = base_metrics["regions"]["RG_band"]
    chk(band["verts"] == 2 * count and band["faces"] == count and "RG_band" not in eval_metrics.get("regions", {}),
        "metrics measures the 24-vertex, 12-face base region and omits it from the weightless replacement mesh")
    good = retopo_loops.run(src.name, groups=["LOOP_mid"], seeds=[(count, count + 1)], mark=True)
    traced_ids = bio.vertex_groups(src)["TRACE_0"]
    chk(good["passed"] and set(traced_ids) == set(range(count, 2 * count)), "base-equivalent control mark uses the editable IDs")
    src.vertex_groups["TRACE_0"].add([count], 0.375, 'REPLACE')
    invalid = retopo_loops.run(src.name, mesh_mode="evaluated", groups=["LOOP_mid"])
    chk(invalid["verts"] == len(cyl) and not invalid["passed"] and not invalid["groups"]["LOOP_mid"]["ok"],
        "same-count reindexed GN output without weights cannot use the original loop group")
    _expect_mark_refusal(src, "evaluated", (count, count + 1), chk)
    chk(src.vertex_groups["TRACE_0"].weight(count) == 0.375 and set(bio.vertex_groups(src)["TRACE_0"]) == set(traced_ids),
        "refused evaluated mark leaves original base IDs and fractional weights intact")

    # 第一条种子可追到另一行，第二条是非邻接顶点。任何一条失败，整批都应不写组。
    batch = retopo_loops.run(src.name, mesh_mode="base", seeds=[(2 * count, 2 * count + 1), (0, 2)], mark=True)
    chk(not batch["passed"] and batch["seeds"][0]["closed"] and "error" in batch["seeds"][1]
        and set(bio.vertex_groups(src)["TRACE_0"]) == set(traced_ids) and src.vertex_groups["TRACE_0"].weight(count) == 0.375
        and src.vertex_groups.get("TRACE_1") is None, "one invalid seed prevents every TRACE write in the batch")
    chk("marks_skipped" in batch and "marked_groups" not in batch, "a skipped batch says so in the report")

    ngon = [(math.cos(2 * math.pi * i / 5), math.sin(2 * math.pi * i / 5), 0) for i in range(5)]
    pentagon = bio.create_mesh_object("SMOKE_Pentagon", ngon, [range(5)])
    pentagon.vertex_groups.new(name="TRACE_0").add([3], 0.25, 'REPLACE')
    stopped = retopo_loops.run(pentagon.name, mesh_mode="base", seeds=[(0, 1)], mark=True)
    chk(not stopped["passed"] and any(end["reason"] == "unsupported_ngon" for end in stopped["seeds"][0]["ends"])
        and set(bio.vertex_groups(pentagon)["TRACE_0"]) == {3} and pentagon.vertex_groups["TRACE_0"].weight(3) == 0.25,
        "a pentagon seed reports unsupported_ngon and preserves the original TRACE group")

    grid = [(x, y, 0) for y in range(7) for x in range(7)]
    tiles = [[i, i + 1, i + 8, i + 7] for y in range(6) for i in range(7 * y, 7 * y + 6) if i != 16]
    tiles.extend([[16, 17, 24], [16, 24, 23]])
    mixed = bio.create_mesh_object("SMOKE_NativeLoop", grid, tiles)
    bpy.ops.object.select_all(action='DESELECT')
    mixed.select_set(True)
    bpy.context.view_layer.objects.active = mixed
    bpy.ops.object.mode_set(mode='EDIT')
    bpy.context.tool_settings.mesh_select_mode = (False, True, False)
    bpy.ops.mesh.select_all(action='DESELECT')
    bm = bmesh.from_edit_mesh(mixed.data)
    bm.verts.ensure_lookup_table()
    bm.edges.get((bm.verts[18], bm.verts[19])).select_set(True)
    bmesh.update_edit_mesh(mixed.data, loop_triangles=False, destructive=False)
    # 新版和早期 Blender 的无鼠标原生环选操作符名称不同。
    if "select_edge_loop_multi" in dir(bpy.ops.mesh):
        bpy.ops.mesh.select_edge_loop_multi()
    else:
        bpy.ops.mesh.loop_multi_select(ring=False)
    native = {tuple(sorted(v.index for v in e.verts)) for e in bm.edges if e.select}
    trace = retopo_loops.run(mixed.name, mesh_mode="base", seeds=[(18, 19)])["seeds"][0]["verts"]
    checked = {tuple(sorted(pair)) for pair in zip(trace, trace[1:])}
    chk(native == checked == {(16, 17), (17, 18), (18, 19), (19, 20)},
        f"mixed triangle/quad seed agrees with Blender native loop selection: {sorted(native)}")
    bpy.ops.object.mode_set(mode='OBJECT')
