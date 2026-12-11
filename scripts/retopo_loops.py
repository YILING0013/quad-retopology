"""retopo_loops.py - edge-loop, edge-ring and opening checks (Blender).

A wireframe screenshot cannot prove that a ring is ONE edge loop that loop
selection reproduces from any of its edges, where an open arc really stops,
or how many edges an opening has.  This script answers exactly that, on the
mesh itself, and writes a JSON + Markdown record for the QA folder.

Command line:
    blender -b work.blend --python-exit-code 1 --python retopo_loops.py -- --retopo RETOPO \
        [--groups "LOOP_*"] [--arcs "ARC_*"] [--seed 120 121 [--seed 88 89 ...]] \
        [--ring 120 121] [--borders] [--start-near X Y Z] [--mesh-mode control|base|evaluated] \
        [--mark] [--out retopo_work/qa/it03/loops] [--save]

    --groups   vertex groups (glob patterns) that must each be one closed loop
    --arcs     vertex groups that must each be one open arc (ends are reported)
    --seed     trace the edge loop through edge (A, B) and report it
    --ring     trace the edge ring through edge (A, B)
    --borders  list every opening / interface ring with its edge count
    --start-near  rotate each opening to start at its vertex nearest this point
    --mesh-mode   control (default: base mesh plus enabled Mirror modifiers),
                  base (editable vertex indices), or evaluated (full stack)
    --base-mesh   alias for --mesh-mode base
    --mark     write each traced seed/ring to a vertex group TRACE_<n> on the
               retopo object (base mesh only) for retopo_views.py --focus

Live session:
    import sys; sys.path.insert(0, r"<skill>/scripts")
    import retopo_loops as lp
    rep = lp.run("RETOPO", groups=["LOOP_*"], borders=True, out=r"retopo_work/qa/it03/loops")

Failed requested checks are recorded in the report and exit with status 1.
"""
from __future__ import annotations

import argparse
import fnmatch
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import blender_io as bio  # noqa: E402
import bpy  # noqa: E402
import retopo_core as core  # noqa: E402


def _match(names, patterns, expect, problems):
    matched = set()
    for p in patterns or []:
        hits = [n for n in names if fnmatch.fnmatchcase(n, p)]
        if not hits:
            problems.append(f"No vertex group matches {expect} request {p!r}")
        matched.update(hits)
    return matched


def _fmt_ends(ends):
    return ", ".join(f"{e['reason']}@{e['vertex']}(val {e['valence']})" for e in ends) or "-"


def markdown(rep):
    """将一次回路检查的网格口径、路径和失败原因写成 Markdown。"""
    mode = rep.get("mesh_mode") or ("evaluated" if rep["evaluated"] else "base")
    L = [f"# Loop / opening check - {rep['object']}", "",
         f"mesh: {mode}; "
         f"overall: **{'PASS' if rep['passed'] else 'FAIL'}**", ""]
    if rep.get("problems"):
        L += ["## Failed requests", ""] + [f"- {msg}" for msg in rep["problems"]] + [""]
    if rep.get("marks_skipped"):
        L += [f"Marks: {rep['marks_skipped']}.", ""]
    elif rep.get("marked_groups"):
        L += [f"Marks written: {', '.join(rep['marked_groups'])}.", ""]
    if rep["groups"]:
        L += ["## Vertex-group loops and arcs", "",
              "| group | expect | verts | connected | traced edges | world span X/Y/Z | problems / ends |",
              "|---|---|---|---|---|---|---|"]
        for name, g in rep["groups"].items():
            tr = g.get("traces", [])
            ends = _fmt_ends(tr[0]["ends"]) if tr and tr[0]["ends"] else ""
            info = "; ".join(g["problems"]) or (f"ends: {ends}" if ends else "")
            if g.get("continues"):
                info += " (selection continues past the group)"
            span = ", ".join(f"{v:.4g}" for v in g.get("world_bounds", {}).get("span", ()))
            L.append(f"| {name} | {g['expect']} | {g['size']} | {'yes' if g['ok'] else 'NO'} | "
                     f"{', '.join(str(t['edge_count']) for t in tr)} | {span} | {info} |")
        L.append("")
    if rep["seeds"]:
        L += ["## Traced edge loops", "", "| seed | closed | edges | ends |", "|---|---|---|---|"]
        for s in rep["seeds"]:
            L.append(f"| {s['seed']} | {s['closed']} | {s['edge_count']} | {_fmt_ends(s['ends'])} |")
        L.append("")
    if rep["rings"]:
        L += ["## Traced edge rings", "", "| seed | closed | edges | faces | ends |", "|---|---|---|---|---|"]
        for r in rep["rings"]:
            ends = ", ".join(f"{e['reason']}@{e.get('edge')}" for e in r["ends"]) or "-"
            L.append(f"| {r['seed']} | {r['closed']} | {len(r['edges'])} | {len(r['faces'])} | {ends} |")
        L.append("")
    if rep["borders"] is not None:
        L += ["## Openings (open borders)", "", "| # | edges | closed | perimeter | centroid | first verts |",
              "|---|---|---|---|---|---|"]
        for i, b in enumerate(rep["borders"]):
            L.append(f"| {i} | {b['edge_count']} | {b['closed']}{' (ambiguous)' if b['ambiguous'] else ''} | "
                     f"{b.get('perimeter', 0):.4f} | {b.get('centroid')} | {b['verts'][:6]} |")
        L.append("")
    L.append("Connectivity only: shape, spacing and deformation are checked separately "
             "(retopo_metrics.py, retopo_views.py, pose tests).")
    return "\n".join(L) + "\n"


def run(retopo, groups=None, arcs=None, seeds=None, rings=None, borders=False,
        start_near=None, evaluated=None, mark=False, out=None, save=False, *, mesh_mode=None):
    """检查控制网的环、弧与开口，返回包含通过状态和诊断的报告。

    Args:
        retopo: Blender 中要检查的网格对象名。
        groups, arcs: 必须命中的闭环及开放弧顶点组名称或通配符。
        seeds, rings: 以所选网格上的一对顶点编号指定循环边或并排边。
        borders, start_near: 列出开口，并从最近的世界坐标点开始编号。
        evaluated: 兼容旧调用，True 选完整求值网格，False 选基础网格。
        mark, out, save: 用基础网格编号写 TRACE 组、输出报告前缀、保存场景。
        mesh_mode: control 只计算可见镜像，base 读基础网格，evaluated 读完整栈。
    Returns:
        包含 mesh_mode、passed、problems 和各项检查结果的字典。
    """
    obj = bio.get_mesh_object(retopo)
    if evaluated is not None:
        legacy_mode = "evaluated" if evaluated else "base"
        if mesh_mode is not None and mesh_mode != legacy_mode:
            raise ValueError("evaluated and mesh_mode request different meshes")
        mesh_mode = legacy_mode
    if mesh_mode is None:
        mesh_mode = "control"
    evaluated_indices = bio.stage_uses_evaluated_indices(obj, mesh_mode)
    if mark:
        if obj.mode != 'OBJECT':
            raise ValueError("--mark requires Object Mode; existing groups were left untouched")
        if evaluated_indices:
            raise ValueError("--mark requires base vertex indices; rerun with --base-mesh and matching seeds")

    V, F, E, vg = bio.loop_mesh_arrays(obj, mesh_mode=mesh_mode)
    topo = core.Topology(len(V), F, E)
    rep = {"object": obj.name, "mesh_mode": mesh_mode,
           "evaluated": evaluated_indices,
           "verts": len(V), "problems": [], "groups": {}, "seeds": [], "rings": [], "borders": None}
    if not any((groups, arcs, seeds, rings, borders)):
        rep["problems"].append("No loop, arc, seed, ring or border check requested")

    # 原对象只提供组名。实际成员必须来自正在检查的网格，以免跨拓扑借用顶点编号。
    names = set(vg) | {group.name for group in obj.vertex_groups}
    loops = _match(names, groups, "closed loop", rep["problems"])
    open_arcs = _match(names, arcs, "open arc", rep["problems"])
    for name in sorted(loops | open_arcs):
        members = vg.get(name, ())
        if name in loops and name in open_arcs:
            rep["groups"][name] = {"size": len(members), "expect": "conflict", "ok": False,
                                   "problems": ["Requested as both a closed loop and an open arc"]}
        elif len(members) == 0:
            rep["groups"][name] = {"size": 0, "expect": "closed" if name in loops else "open", "ok": False,
                                   "problems": [f"No positive group weights on the {mesh_mode} mesh"]}
        else:
            rep["groups"][name] = core.check_loop_set(topo, members, closed=name in loops)
            # 只量指定的特征段。开放弧的原生选环可能继续走过腋下或绕到肢体背面。
            positions = V[np.asarray(members, dtype=int)]
            lower, upper = positions.min(axis=0), positions.max(axis=0)
            rep["groups"][name]["world_bounds"] = {
                "min": lower.tolist(), "max": upper.tolist(), "span": (upper - lower).tolist()}

    marks = []
    for a, b in seeds or []:
        try:
            t = core.trace_edge_loop(topo, a, b)
        except ValueError as ex:
            rep["seeds"].append({"seed": [a, b], "error": str(ex), "closed": False, "edge_count": 0, "ends": []})
            continue
        rep["seeds"].append({"seed": [a, b], "closed": t["closed"], "edge_count": t["edge_count"],
                             "ends": t["ends"], "verts": t["verts"]})
        marks.append(t["verts"])
    for a, b in rings or []:
        try:
            r = core.trace_edge_ring(topo, a, b)
        except ValueError as ex:
            rep["rings"].append({"seed": [a, b], "error": str(ex), "closed": False, "edges": [], "faces": [], "ends": []})
            continue
        rep["rings"].append({"seed": [a, b], **r})
        marks.append(sorted({v for e in r["edges"] for v in e}))
    if borders:
        rep["borders"] = core.border_loops(topo, V, start_near=start_near)
        for i, boundary in enumerate(rep["borders"]):
            if boundary["ambiguous"] or not boundary["closed"]:
                rep["problems"].append(f"Border {i} is not a single unambiguous cycle")
    for trace in rep["seeds"] + rep["rings"]:
        if "error" in trace:
            rep["problems"].append(trace["error"])
        else:
            for end in trace["ends"]:
                if end["reason"] in core.INDETERMINATE_TRACE_ENDS:
                    rep["problems"].append(f"Trace from {trace['seed']} stopped: {end['reason']}")
                    break
    rep["passed"] = not rep["problems"] and all(g["ok"] for g in rep["groups"].values())

    if mark and rep["passed"]:
        for i, vs in enumerate(marks):
            bio.set_vertex_group(obj, f"TRACE_{i}", vs)
        rep["marked_groups"] = [f"TRACE_{i}" for i in range(len(marks))]
    elif mark:
        # 整批要么全写要么全不写；不写时必须说明，否则用户会以为标记已更新。
        rep["marks_skipped"] = (f"no TRACE_ group written: the run failed, so none of the "
                                f"{len(marks)} traced path(s) was marked; existing TRACE_ groups are unchanged")

    if out:
        os.makedirs(os.path.dirname(os.path.abspath(out)) or ".", exist_ok=True)
        with open(out + ".json", "w", encoding="utf-8") as fh:
            json.dump(rep, fh, indent=1, ensure_ascii=False,
                      default=lambda o: o.tolist() if isinstance(o, np.ndarray) else int(o) if isinstance(o, np.integer) else str(o))
        with open(out + ".md", "w", encoding="utf-8") as fh:
            fh.write(markdown(rep))

    print(f"[loops] {obj.name}: {'PASS' if rep['passed'] else 'FAIL'}"
          f"{' -> ' + out + '.json/.md' if out else ''}")
    for problem in rep["problems"]:
        print(f"   FAIL {problem}")
    if rep.get("marks_skipped"):
        print(f"   NOTE {rep['marks_skipped']}")
    elif rep.get("marked_groups"):
        print(f"   marked {', '.join(rep['marked_groups'])}{'' if save else ' (not saved; add --save)'}")
    for name, g in rep["groups"].items():
        print(f"   {'ok  ' if g['ok'] else 'FAIL'} {name} ({g['expect']}, {g['size']} verts)"
              + ("" if g["ok"] else ": " + "; ".join(g["problems"])))
    for s in rep["seeds"]:
        print(f"   loop {s['seed']}: " + (s["error"] if "error" in s else
              f"{'closed' if s['closed'] else 'open'}, {s['edge_count']} edges, ends {_fmt_ends(s['ends'])}"))
    for r in rep["rings"]:
        print(f"   ring {r['seed']}: " + (r["error"] if "error" in r else
              f"{'closed' if r['closed'] else 'open'}, {len(r['edges'])} edges"))
    if rep["borders"] is not None:
        print(f"   openings: {[b['edge_count'] for b in rep['borders']]}")
    if save and bpy.data.filepath:
        bpy.ops.wm.save_mainfile()
    return rep


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--retopo", required=True)
    ap.add_argument("--groups", nargs="+", default=[], help="required closed-loop vertex groups (glob)")
    ap.add_argument("--arcs", nargs="+", default=[], help="required open-arc vertex groups (glob)")
    ap.add_argument("--seed", nargs=2, type=int, action="append", metavar=("A", "B"))
    ap.add_argument("--ring", nargs=2, type=int, action="append", metavar=("A", "B"))
    ap.add_argument("--borders", action="store_true")
    ap.add_argument("--start-near", nargs=3, type=float, metavar=("X", "Y", "Z"))
    modes = ap.add_mutually_exclusive_group()
    modes.add_argument("--mesh-mode", choices=("control", "base", "evaluated"), default="control")
    modes.add_argument("--base-mesh", dest="mesh_mode", action="store_const", const="base")
    ap.add_argument("--mark", action="store_true")
    ap.add_argument("--out")
    ap.add_argument("--save", action="store_true")
    a = ap.parse_args(bio.script_args())
    try:
        report = run(a.retopo, groups=a.groups, arcs=a.arcs, seeds=a.seed, rings=a.ring, borders=a.borders,
                     start_near=a.start_near, mesh_mode=a.mesh_mode, mark=a.mark, out=a.out, save=a.save)
    except ValueError as exc:
        ap.error(str(exc))
    if not report["passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
