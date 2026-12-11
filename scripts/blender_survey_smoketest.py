"""在 Blender 后台核对目标测绘、细节保留与开口检查、区域复审门槛和起伏图。"""

import json
import math
import os
from pathlib import Path
from unittest.mock import patch

import bpy
import numpy as np

import blender_io as bio
import retopo_metrics
import retopo_survey
import survey_core as sc
from selftest import _grid, _icosphere

PIT_DIR = np.array([1.0, 0.0, 0.0])
SHEET_PIT = (-0.1, 0.0)
SHEET_BACK = -0.032
HOLE = (0.25, 0.30)


def _pitted(directions, radius=0.5, depth=0.035, sigma=0.1):
    """球面上朝 +X 的高斯凹坑，作为“肚脐”。"""
    ang = np.arccos(np.clip(directions @ PIT_DIR, -1.0, 1.0))
    return directions * (radius - depth * np.exp(-(ang / sigma) ** 2))[:, None]


def _sheet_pit(X, Y):
    return -0.03 * np.exp(-((X - SHEET_PIT[0]) ** 2 + (Y - SHEET_PIT[1]) ** 2) / (2 * 0.04 ** 2))


def _two_layer(n, fn, hole):
    """上层朝 +Z 的薄片（可挖一个方孔），下方 2 mm 处是朝 -Z 的背层：凹坑底几乎贴着背层。"""
    xs = np.linspace(-0.5, 0.5, n + 1)
    X, Y = np.meshgrid(xs, xs)
    top = np.c_[X.ravel(), Y.ravel(), fn(X, Y).ravel()]
    back = np.c_[X.ravel(), Y.ravel(), np.full(X.size, SHEET_BACK)]
    idx = lambda i, j: i * (n + 1) + j  # noqa: E731
    faces = []
    for i in range(n):
        for j in range(n):
            cx, cy = (xs[j] + xs[j + 1]) / 2, (xs[i] + xs[i + 1]) / 2
            if hole and HOLE[0] < cx < HOLE[1] and HOLE[0] < cy < HOLE[1]:
                continue
            faces.append([idx(i, j), idx(i, j + 1), idx(i + 1, j + 1), idx(i + 1, j)])
    off = len(top)
    faces += [[off + idx(i + 1, j), off + idx(i + 1, j + 1), off + idx(i, j + 1), off + idx(i, j)]
              for i in range(n) for j in range(n)]
    return np.vstack([top, back]), faces


def check_cross_sections(chk):
    """陡壁浅槽整体平移后深度保持不变，槽底变浅到 32% 后能量回同一比例。

    Args:
        chk: 记录断言结果的函数。
    """
    V, F = _grid(80, 0.24, lambda x, y: -0.02 * np.maximum(1 - abs(x) / 0.006, 0.0))
    target = bio.create_mesh_object("SMOKE_SteepGroove", V, F)
    projector = bio.SurfaceProjector(target)
    sample = sc._detail_samples({
        "points": [[0, y, -0.02] for y in (-0.024, 0, 0.024)],
        "normal": [0, 0, 1], "depth": -0.02, "width": 0.04, "axis": [0, 1, 0],
        "rim_points": [[-0.003, 0, -0.01], [0.003, 0, -0.01]],
        "rim_normals": [[0.99, 0, 0.1], [-0.99, 0, 0.1]],
    }, "groove")
    for factor in (1.0, 0.32):
        candidate = V.copy()
        candidate[:, 2] = factor * V[:, 2] + 0.003
        origin = bio.qa_world_origin(candidate)
        bvh, _ = bio.mesh_bvh(candidate - origin, F)
        retopo_metrics.prepare_details(projector, [sample], candidate, F)
        depths = retopo_metrics.measure_details(bvh, origin, [sample])
        item = sc.detail_retention([sample], depths)[0]
        left, center, right = np.asarray(item["reference_section"]["points"])
        saved_depth = np.dot(center - 0.5 * (left + right), item["reference_section"]["normal"])
        chk(item["samples"] == 6 and item["not_found"] == 0 and item["lost"] == (factor < 0.5)
            and abs(item["retention"] - factor) < 0.001 and abs(item["reference_depth"] + 0.02) < 1e-5
            and abs(saved_depth - item["reference_depth"]) < 1e-7
            and abs(item["measured_depth"] + factor * 0.02) < 1e-5,
            f"same local sections on a shifted steep groove measure {item['retention']:.3f}, expected {factor:.2f}")


def check_survey(out, chk, render):
    """测绘应列出凹坑与开口；抹平凹坑或封住开口的网格判失败，贴合的网格通过。

    Args:
        out: 烟雾测试的输出目录。
        chk: 接收布尔值和说明的测试记录函数。
        render: 为假时不出起伏图。
    """
    folder = Path(out) / "survey"
    folder.mkdir(parents=True, exist_ok=True)
    U, F = _icosphere(5)
    target = bio.create_mesh_object("SMOKE_SurveyTarget", _pitted(U), F)
    target.hide_viewport = True          # 隐藏的目标也要按视口网格测绘
    prefix = str(folder / "target")
    rep = retopo_survey.run(target.name, prefix, scale=0.25, views=render, focus_top=4, res=240)
    surface = [d for d in rep["details"] if retopo_survey.is_surface_detail(d)]
    pit = surface[0] if surface else None
    chk(pit is not None and pit["type"] == "pit" and math.dist(pit["peak"], 0.465 * PIT_DIR) < 0.01
        and len(surface) == 1 and target.hide_viewport and rep["openings"] == [],
        f"survey lists the navel-like pit and nothing else on the closed sphere: {[(d['type'], d['peak']) for d in rep['details']]}")
    if pit is None:
        return
    saved = json.loads(Path(prefix + ".json").read_text(encoding="utf-8"))
    chk(Path(prefix + ".md").is_file() and saved["target_signature"] == bio.surface_signature(*bio.triangles_world(target))
        and all("vertex_ids" not in d and d["points"] and d["normals"] and d["rim_points"] for d in saved["details"]),
        "survey JSON carries the target signature, core and rim samples, not vertex ids")
    if render:
        imgs = rep.get("views", [])
        close = [p for p in imgs if f"detail_{pit['id']}_normal" in p]
        blue = 0
        if close:
            image = bpy.data.images.load(close[0], check_existing=False)
            try:
                px = np.empty(len(image.pixels), dtype=np.float32)
                image.pixels.foreach_get(px)
                rgb = px.reshape(-1, 4)[:, :3]
                blue = int(((rgb[:, 2] - rgb[:, 0]) > 0.25).sum())
            finally:
                bpy.data.images.remove(image)
        chk(len(imgs) == 8 and all(os.path.isfile(p) for p in imgs) and blue > 50,
            f"relief maps: 6 views + 2 close-ups written, pit shows blue ({blue} px)")

    # 按任务书的做法给清单命名：凹坑叫“肚脐”，滤波光环等其余项标为放弃并写理由；再用同一前缀重跑，决定应保留。
    for item in saved["details"]:
        if item["id"] == pit["id"]:
            item.update(name="navel", region="RG_torso")
        else:
            item.update(keep=False, reason="filter halo around the navel")
    Path(prefix + ".json").write_text(json.dumps(saved, indent=1), encoding="utf-8")
    again = retopo_survey.run(target.name, prefix, scale=0.25, views=False)
    by_id = {d["id"]: d for d in again["details"]}
    chk(by_id.get(pit["id"], {}).get("name") == "navel" and by_id[pit["id"]].get("region") == "RG_torso"
        and all(d.get("keep") is False for i, d in by_id.items() if i != pit["id"])
        and again["merged_from_previous"]["details"]["previous_unmatched"] == [],
        "re-running the survey with the same --out keeps names, regions and drop decisions")
    named = prefix + ".json"

    # 粗网格直接跨过凹坑；细一级的网格沿原方向投到目标上。
    coarse, cf = _icosphere(3)
    bridged = bio.create_mesh_object("SMOKE_SurveyBridged", 0.5 * coarse, cf)
    fine, ff = _icosphere(4)
    follows = bio.create_mesh_object("SMOKE_SurveyFollows", _pitted(fine), ff)
    lost = retopo_metrics.run(bridged.name, target.name, subd=1, samples=4000, qa_object=False,
                              details=named, out=str(folder / "bridged"))
    d = lost["details"]
    failing = [g["gate"] for g in lost["gates"] if g["pass"] is False]
    item = d["items"][0] if d["items"] else {}
    chk(d["checked"] == 1 and len(d["dropped"]) == len(saved["details"]) - 1 and d["lost"] == 1 and d["subd_lost"] == 1
        and item.get("name") == "navel" and item.get("retention", 1) < 0.2 and d["survey_current"] == 1
        and {"details.lost", "details.subd_lost"} <= set(failing) and not lost["passed"],
        f"a mesh that bridges the navel loses it on the cage and after subdivision: {item}")
    chk(lost["surface"]["lost_clusters"] >= 1 and "surface.lost_clusters" in failing
        and any(math.dist(c["peak"], 0.465 * PIT_DIR) < 0.02 for c in lost["surface"]["lost_cluster_list"]),
        f"the bridged pit is also reported as an area the mesh does not reach: {lost['surface']['lost_cluster_list'][:2]}")
    md = Path(str(folder / "bridged") + ".md").read_text(encoding="utf-8")
    chk("**LOST**" in md and "navel" in md and "not reached" in md and "filter halo" in md,
        "the Markdown report marks the lost detail, the area and the dropped items with their reason")
    kept = retopo_metrics.run(follows.name, target.name, subd=1, samples=4000, qa_object=False, details=named)
    k = kept["details"]
    gate = {g["gate"]: g["pass"] for g in kept["gates"]}
    ki = k["items"][0] if k["items"] else {}
    chk(k["lost"] == 0 and k["subd_lost"] == 0 and ki.get("retention", 0) > 0.7 and ki.get("retention_subd", 0) > 0.5
        and gate.get("details.lost") is True and gate.get("details.subd_lost") is True
        and gate.get("surface.lost_clusters") is True,
        f"a mesh that follows the pit keeps it: cage {ki.get('retention')}, subdivided {ki.get('retention_subd')}")

    # 测绘之后目标被改动：测绘过期判失败，并提示重跑。
    target.data.vertices[0].co.z += 0.01
    target.data.update()
    stale = retopo_metrics.run(follows.name, target.name, subd=0, samples=500, qa_object=False, details=named)
    row = next((g for g in stale["gates"] if g["gate"] == "details.survey_current"), {})
    chk(stale["details"]["survey_current"] == 0 and row.get("pass") is False and "re-run" in row.get("note", "")
        and not stale["passed"] and "subd_lost" not in stale["details"],
        "a survey of an older target surface fails its gate and says to re-run the survey")
    target.data.vertices[0].co.z -= 0.01
    target.data.update()
    for argv, why in ((["--retopo", follows.name, "--details", named], "--details without --target"),
                      (["--retopo", follows.name, "--target", target.name, "--only-gates"], "--only-gates without --gates")):
        with patch.object(bio, "script_args", return_value=argv):
            try:
                retopo_metrics.main()
            except SystemExit as exc:
                chk(exc.code == 2, f"{why} is a usage error")
            else:
                chk(False, f"{why} must be refused")

    check_sheet(folder, chk)
    check_cross_sections(chk)
    check_survey_rerun(folder, chk)

    # 反向检查新增破洞：源与成品在同一平面，距离门槛单独看会漏掉这一格。
    flat, faces = _grid(24, 1.0, lambda x, y: x * 0)
    intact = bio.create_mesh_object("SMOKE_IntactSheet", flat, faces)
    cut = 12 * 24 + 12
    perforated = bio.create_mesh_object("SMOKE_UnexpectedHole", flat, faces[:cut] + faces[cut + 1:])
    prefix = str(folder / "intact")
    survey = retopo_survey.run(intact.name, prefix, views=False)
    report = retopo_metrics.run(perforated.name, intact.name, details=prefix + ".json",
                                subd=0, qa_object=False, samples=500)
    unexpected = report["details"]["unexpected_opening_list"]
    chk(not report["passed"] and report["details"]["openings_missing"] == 0
        and len(unexpected) == 1 and unexpected[0]["edge_count"] == 4
        and any(g["gate"] == "details.openings_unexpected" and g["pass"] is False for g in report["gates"]),
        "a newly cut interior face fails even when a coplanar mesh passes the distance gates")
    # 用户明确新开的接口可在清单里指定其位置和周长，仍然逐圈配对。
    survey["openings"].append({"id": "port", "name": "planned port", "reason": "new interface",
                               "centroid": unexpected[0]["centroid"], "perimeter": unexpected[0]["perimeter"]})
    revised = folder / "planned_port.json"
    revised.write_text(json.dumps(survey), encoding="utf-8")
    planned = retopo_metrics.run(perforated.name, intact.name, details=revised, subd=0, qa_object=False, samples=500)
    chk(planned["passed"] and planned["details"]["openings_unexpected"] == 0,
        "a deliberately added and matched opening passes with no blanket exemption")


def check_survey_rerun(folder, chk):
    """核对持久人工采样的编号、位置迁移和非测绘文件的写入保护。

    Args:
        folder: 独立测试输出目录。
        chk: 记录断言结果的函数。
    """
    V, F = _grid(10, 1.0, lambda x, y: 0 * x)
    target = bio.create_mesh_object("SMOKE_SurveyRerun", V, F)
    prefix = folder / "manual_rerun"
    path = prefix.with_suffix(".json")
    first = retopo_survey.run(target.name, str(prefix), views=False)
    first["details"].append({"name": "manual", "points": [[0, 0, 0]], "normal": [0, 0, 1], "depth": -0.03})
    path.write_text(json.dumps(first), encoding="utf-8")
    target.location.z += 1
    bpy.context.view_layer.update()
    moved = retopo_survey.run(target.name, str(prefix), views=False)
    manual = next(d for d in moved["details"] if d.get("name") == "manual")
    chk(bool(manual["id"]) and np.allclose(manual["points"], [[0, 0, 1]])
        and manual["id"] in prefix.with_suffix(".md").read_text(encoding="utf-8"),
        "a hand-added sample without an id migrates with the target and is included in both output files")
    target.data.vertices[4].co.z += 0.03
    target.data.update()
    changed = retopo_survey.run(target.name, str(prefix), views=False)
    pending = changed["merged_from_previous"]["details"]["previous_unmatched"]
    chk(any(d["id"] == manual["id"] and d["manual"] for d in pending)
        and all(d["id"] != manual["id"] for d in changed["details"]),
        "after a shape edit a manual sample requires remeasurement")
    occupied = folder / "unrelated.json"
    original = b'{"details":[],"note":"user data"}'
    occupied.write_bytes(original)
    try:
        retopo_survey.run(target.name, str(occupied.with_suffix("")), views=False)
    except ValueError as exc:
        chk("not a target survey" in str(exc) and occupied.read_bytes() == original,
            "survey refuses to replace an unrelated JSON and leaves its bytes intact")
    else:
        chk(False, "unrelated JSON must be preserved")


def check_sheet(folder, chk):
    """双层薄片：坑底贴着背层，最近距离会误判为保住；同侧测量必须判丢失。另查真实开口被封。"""
    V, F = _two_layer(40, _sheet_pit, hole=True)
    target = bio.create_mesh_object("SMOKE_SheetTarget", V, F)
    prefix = str(folder / "sheet")
    rep = retopo_survey.run(target.name, prefix, scale=0.2, min_depth=0.005, views=False)
    pits = [d for d in rep["details"] if d["type"] == "pit" and retopo_survey.is_surface_detail(d)]
    pit = pits[0] if pits else None
    small = [o for o in rep["openings"] if o["perimeter"] < 0.5]
    chk(pit is not None and math.dist(pit["peak"][:2], SHEET_PIT) < 0.02 and pit["depth"] < -0.015
        and len(rep["openings"]) == 3 and len(small) == 1 and math.isclose(small[0]["perimeter"], 0.2, rel_tol=1e-4),
        f"open two-layer sheet: the pit keeps its sign and the openings are listed "
        f"({[(d['type'], round(d['depth'], 4)) for d in rep['details']][:3]}, {[round(o['perimeter'], 3) for o in rep['openings']]})")
    if pit is None or not small:
        return
    saved = json.loads(Path(prefix + ".json").read_text(encoding="utf-8"))
    for item in saved["details"]:
        if item["id"] == pit["id"]:
            item.update(name="navel", region="RG_A")
        else:
            item.update(keep=False, reason="rim artefact")
    for o in saved["openings"]:
        o["name"] = "hole" if o["id"] == small[0]["id"] else "sheet border"
    Path(prefix + ".json").write_text(json.dumps(saved, indent=1), encoding="utf-8")

    flat_V, flat_F = _two_layer(20, lambda X, Y: 0 * X, hole=False)
    bridged = bio.create_mesh_object("SMOKE_SheetBridged", flat_V, flat_F)
    good_V, good_F = _two_layer(40, _sheet_pit, hole=True)
    good = bio.create_mesh_object("SMOKE_SheetGood", good_V, good_F)
    lost = retopo_metrics.run(bridged.name, target.name, subd=1, samples=4000, qa_object=False,
                              details=prefix + ".json", out=str(folder / "sheet_bridged"))
    d = lost["details"]
    item = d["items"][0] if d["items"] else {}
    missing = [o["name"] for o in d.get("openings", []) if not o["found"]]
    failing = {g["gate"] for g in lost["gates"] if g["pass"] is False}
    chk(item.get("lost") and item.get("lost_subd") and item.get("retention", 1) < 0.2 and missing == ["hole"]
        and {"details.lost", "details.openings_missing"} <= failing,
        f"the bridged top layer loses the pit although its bottom is 2 mm from the back layer "
        f"(kept {item.get('retention')}), and the closed hole is missing: {missing}")
    ok = retopo_metrics.run(good.name, target.name, subd=1, samples=4000, qa_object=False, details=prefix + ".json")
    od = ok["details"]
    oi = od["items"][0] if od["items"] else {}
    chk(od["lost"] == 0 and od["subd_lost"] == 0 and od["openings_missing"] == 0 and oi.get("retention", 0) > 0.8,
        f"the matching two-layer mesh keeps the pit (cage {oi.get('retention')}, subdivided "
        f"{oi.get('retention_subd')}) and the hole")

    # 区域复审：只判本区门槛文件里的项；未施工区的失败不算，本区细节丢失仍判失败。
    region_only = retopo_metrics.run(bridged.name, target.name, subd=0, samples=1000, qa_object=False,
                                     details=prefix + ".json", gates={"surface.forward_vertices.p95": 0.05},
                                     only_gates=True)
    region_detail = retopo_metrics.run(bridged.name, target.name, subd=0, samples=1000, qa_object=False,
                                       details=prefix + ".json", gates={"details.regions.RG_A.lost": 0},
                                       only_gates=True)
    chk(region_only["passed"] and {g["gate"] for g in region_only["gates"]} ==
        {"surface.forward_vertices.p95", "details.survey_current", "details.pending_in_scope"}
        and not region_detail["passed"] and region_detail["details"]["regions"]["RG_A"]["lost"] == 1,
        "region review judges selected gates and survey prerequisites; a local detail gate catches the lost pit")
    check_region_fit(folder, chk)


def check_region_fit(folder, chk):
    """在平面边角构造局部偏移，核对分区贴合、清单有效性与控制网报告。

    Args:
        folder: 独立测试输出目录。
        chk: 记录断言结果的函数。
    """
    verts, faces = _grid(32, 32, lambda x, y: 0 * x)
    target = bio.create_mesh_object("SMOKE_LocalFitTarget", verts, faces)
    survey_prefix = str(folder / "local_fit_survey")
    survey = retopo_survey.run(target.name, survey_prefix, views=False)
    verts[(verts[:, 0] >= 13) & (verts[:, 1] >= 13), 2] = 0.2
    obj = bio.create_mesh_object("SMOKE_LocalFitCandidate", verts, faces)
    members = np.flatnonzero((verts[:, 0] >= 12) & (verts[:, 1] >= 12))
    obj.vertex_groups.new(name="RG_corner.L").add(members.tolist(), 1.0, "REPLACE")
    fit = "regions.RG_corner.L.forward_vertices.p95"
    detail = "details.regions.RG_corner.L."
    kwargs = dict(subd=0, samples=100, qa_object=False, only_gates=True)
    survey_path = survey_prefix + ".json"
    out = str(folder / "local_fit_report")
    local = retopo_metrics.run(obj.name, target.name, details=survey_path, out=out, **kwargs,
                               gates={fit: 0.05, detail + "lost": 0, detail + "subd_lost": 0})
    rows = {g["gate"]: g for g in local["gates"]}
    md = Path(out + ".md").read_text(encoding="utf-8")
    chk(local["surface"]["forward_vertices"]["p95"] == 0 and rows[fit]["pass"] is False
        and 0.19 < rows[fit]["value"] < 0.21 and local["regions"]["RG_corner.L"]["forward_vertices"]["count"] == 25
        and "partial review" in md and "Overall gates" not in md,
        "local fit catches 16 displaced vertices in a group of 25 while whole-body p95 is zero")
    chk(local["details"]["regions"]["RG_corner.L"]["checked"] == 0 and rows[detail + "lost"]["pass"] is True
        and rows[detail + "subd_lost"]["pass"] is None and "subd 0" in rows[detail + "subd_lost"]["note"],
        "a known region with no kept details has zero losses; cage delivery reports subdivision as untested")
    wrong = retopo_metrics.run(obj.name, target.name, details=survey_path, **kwargs,
                               gates={"details.regions.RG_typo.lost": 0})
    chk(not wrong["passed"], "a misspelled region still fails an explicit detail gate")
    pending_path = folder / "local_fit_pending.json"
    survey["merged_from_previous"] = {"details": {"previous_unmatched": [
        {"id": "M01", "name": "pit", "keep": True, "region": "RG_other"}]}}
    pending_path.write_text(json.dumps(survey), encoding="utf-8")
    elsewhere = retopo_metrics.run(obj.name, target.name, details=pending_path, **kwargs, gates={fit: 0.25})
    survey["merged_from_previous"]["details"]["previous_unmatched"][0]["region"] = "RG_corner.L"
    pending_path.write_text(json.dumps(survey), encoding="utf-8")
    here = retopo_metrics.run(obj.name, target.name, details=pending_path, **kwargs, gates={fit: 0.25})
    chk(elsewhere["passed"] and elsewhere["details"]["pending_review"] == 1
        and not here["passed"] and here["details"]["pending_in_scope"] == 1,
        "a kept decision pending in another region waits; a pending decision here blocks local acceptance")
    target.data.vertices[0].co.z -= 0.2
    target.data.update()
    stale = retopo_metrics.run(obj.name, target.name, details=survey_path, **kwargs, gates={fit: 0.25})
    chk(not stale["passed"] and stale["details"]["survey_current"] == 0,
        "a changed target rejects a partial review even when the local gate passes")
    survey.pop("target_signature")
    pending_path.write_text(json.dumps(survey), encoding="utf-8")
    unsigned = retopo_metrics.run(obj.name, target.name, details=pending_path, **kwargs, gates={fit: 0.25})
    chk(any(g["gate"] == "details.survey_current" and g["pass"] is False for g in unsigned["gates"]),
        "a survey without a signature fails the freshness gate")
    no_source = retopo_metrics.run(obj.name, target.name, out=out + "_missing", **kwargs,
                                   gates={"details.survey_current": [">=", 1]})
    chk(not no_source["passed"] and Path(out + "_missing.md").is_file()
        and "--details" in no_source["gates"][0]["note"],
        "an explicit survey gate without a survey writes the failure report")

    # 两张网格完全贴合同一平面。一条交错偏移的纵线和横跨区域边界的极点簇只会影响布线。
    vertices, quads = _grid(12, 12, lambda x, y: 0 * x)
    sheet = bio.create_mesh_object("SMOKE_WiringSheet", vertices, quads)
    members = np.flatnonzero((vertices[:, 0] >= -3) & (vertices[:, 0] <= -1)
                             & (vertices[:, 1] >= -4) & (vertices[:, 1] <= -1)).tolist()
    sheet.vertex_groups.new(name="RG_patch.L").add(members, 1.0, "REPLACE")
    modifiers = dict(subd=0, samples=100, qa_object=False)
    accepted = retopo_metrics.run(sheet.name, sheet.name, review_region="RG_patch.L", **modifiers)
    coordinates = vertices.copy()
    interior = (abs(vertices[:, 0]) < 6) & (abs(vertices[:, 1]) < 6)
    coordinates[interior, 0] += 0.35 * np.where(vertices[interior, 1].astype(int) % 2, 1, -1)
    faces = []
    for i, (a, b, c, d) in enumerate(quads):
        if i // 12 == 5 and 3 <= i % 12 < 8:
            faces.extend([[a, b, c], [a, c, d]])
        else:
            faces.append([a, b, c, d])
    crooked = bio.create_mesh_object("SMOKE_WiringCandidate", coordinates, faces)
    crooked.vertex_groups.new(name="RG_patch.L").add(members, 1.0, "REPLACE")
    fit = "regions.RG_patch.L.forward_vertices.p95"
    fit_only = retopo_metrics.run(crooked.name, sheet.name, gates={fit: 0.05}, only_gates=True, **modifiers)
    reviewed = retopo_metrics.run(crooked.name, sheet.name, gates={fit: 0.05}, review_region="RG_patch.L",
                                  out=out + "_wiring", **modifiers)
    gates = {g["gate"]: g for g in reviewed["gates"]}
    row = reviewed["regions"]["RG_patch.L"]
    chk(accepted["passed"] and fit_only["passed"] and not reviewed["passed"] and gates[fit]["pass"]
        and not gates["regions.RG_patch.L.hf_residual_p95_deg"]["pass"]
        and reviewed["gate_scope"] == "region" and "Region review (RG_patch.L)" in Path(out + "_wiring.md").read_text(encoding="utf-8"),
        "a selected distance gate passes on a coplanar zigzag, but regional wiring acceptance fails")
    chk(row["poles"] == 3 and row["max_cluster_size"] == 12 and not gates["regions.RG_patch.L.max_cluster_size"]["pass"],
        "the reviewed patch contains three of twelve connected poles; the full cluster is judged")
    unknown = retopo_metrics.run(sheet.name, review_region="RG_typo", **modifiers)
    chk(not unknown["passed"] and any(g["gate"] == "regions.RG_typo.faces" and g["pass"] is False for g in unknown["gates"]),
        "formal review of an absent face group fails even when wiring measures have no samples")
