"""selftest.py - verify the pure-numpy tools without Blender.

    python scripts/selftest.py

Checks metrics, the optimizer (wobbly torus -> fair torus, vertices stay on
the analytic surface), topology diagnostics and the layout builder.
"""
from __future__ import annotations

import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import quad_patch as qp  # noqa: E402
import retopo_core as core  # noqa: E402
import retopo_fair as fair  # noqa: E402
import survey_core as sc  # noqa: E402

FAILS = []


def check(cond, msg):
    print(("  PASS  " if cond else "  FAIL  ") + msg)
    if not cond:
        FAILS.append(msg)


# --------------------------------------------------------------------------
def torus(nu=48, nv=16, R=2.0, r=0.7, jitter=0.0, seed=1):
    rng = np.random.default_rng(seed)
    V = []
    for j in range(nv):
        for i in range(nu):
            phi = 2 * math.pi * i / nu
            th = 2 * math.pi * j / nv
            if jitter:
                phi += jitter * (2 * math.pi / nu) * rng.uniform(-1, 1)
                th += jitter * (2 * math.pi / nv) * rng.uniform(-1, 1)
            V.append(((R + r * math.cos(th)) * math.cos(phi),
                      (R + r * math.cos(th)) * math.sin(phi),
                      r * math.sin(th)))
    idx = lambda i, j: (j % nv) * nu + (i % nu)
    F = [[idx(i, j), idx(i + 1, j), idx(i + 1, j + 1), idx(i, j + 1)] for j in range(nv) for i in range(nu)]
    return np.array(V), F


def torus_projector(R=2.0, r=0.7):
    def project(P, N):
        phi = np.arctan2(P[:, 1], P[:, 0])
        c = np.stack([R * np.cos(phi), R * np.sin(phi), np.zeros(len(P))], axis=1)
        d = P - c
        out = c + r * d / np.maximum(np.linalg.norm(d, axis=1, keepdims=True), 1e-30)
        return out, np.ones(len(P), dtype=bool)
    return project


def torus_dist(P, R=2.0, r=0.7):
    q = np.sqrt(P[:, 0] ** 2 + P[:, 1] ** 2) - R
    return np.abs(np.sqrt(q ** 2 + P[:, 2] ** 2) - r)


# --------------------------------------------------------------------------
def test_regular_torus():
    print("[1] regular torus metrics")
    V, F = torus()
    rep = core.analyze(V, F)
    t = rep["topology"]
    check(t["quads"] == len(F) and t["triangles"] == 0 and t["ngons"] == 0, "all quads")
    check(rep["poles"]["count"] == 0, "no poles on a torus grid")
    check(t["orientation_inconsistent_edges"] == 0 and t["nonmanifold_edges"] == 0, "manifold + consistent")
    ef = rep["edge_flow"]
    check(ef["closed_loops"] == 48 + 16 and ef["paths"] == 64, f"64 closed loops traced (got {ef['paths']})")
    check(ef["hf_residual_max_deg"] < 1e-6, "no high-frequency wobble")
    check(ef["zigzag_ratio"] == 0.0, "no zig-zag")


def test_optimizer():
    print("[2] optimizer on a wobbly torus")
    V0, F = torus(jitter=0.35)
    rep0 = core.analyze(V0, F)
    V1, hist = fair.optimize(V0, F, torus_projector(), iters=80, log=None)
    rep1 = core.analyze(V1, F)
    a0, a1 = rep0["edge_flow"]["hf_residual_p95_deg"], rep1["edge_flow"]["hf_residual_p95_deg"]
    z0, z1 = rep0["edge_flow"]["zigzag_ratio"], rep1["edge_flow"]["zigzag_ratio"]
    s0, s1 = rep0["edge_flow"]["spacing_ratio_p95"], rep1["edge_flow"]["spacing_ratio_p95"]
    o0, o1 = rep0["quads"]["all"]["ortho_cos_p95"], rep1["quads"]["all"]["ortho_cos_p95"]
    print(f"      wobble p95 {a0:.2f} -> {a1:.2f} deg | zig-zag {z0:.3f} -> {z1:.3f} | "
          f"spacing p95 {s0:.3f} -> {s1:.3f} | ortho p95 {o0:.3f} -> {o1:.3f} | iters {len(hist) - 1}")
    check(a1 < 0.3 * a0, "wobble reduced by > 70 %")
    check(z1 < 0.3 * max(z0, 1e-9), "zig-zag reduced by > 70 %")
    check(s1 < s0, "spacing more uniform")
    check(o1 < o0, "more orthogonal")
    check(rep1["quads"]["all"]["sj_min"] >= rep0["quads"]["all"]["sj_min"], "worst scaled Jacobian not worse")
    check(float(torus_dist(V1).max()) < 1e-9, "all vertices stay on the target surface")
    check(rep1["topology"]["faces"] == rep0["topology"]["faces"], "topology untouched")


def test_preserve_curvature():
    print("[3] structural curvature is preserved (circle loops stay circles)")
    # planar disk-like annulus grid: rings are curved loops by design
    nu, nv = 40, 6
    V = []
    for j in range(nv):
        rr = 1.0 + 0.25 * j
        for i in range(nu):
            a = 2 * math.pi * i / nu
            V.append((rr * math.cos(a), rr * math.sin(a), 0.0))
    V = np.array(V)
    idx = lambda i, j: j * nu + (i % nu)
    F = [[idx(i, j), idx(i + 1, j), idx(i + 1, j + 1), idx(i, j + 1)] for j in range(nv - 1) for i in range(nu)]
    plane = lambda P, N: (np.c_[P[:, :2], np.zeros(len(P))], np.ones(len(P), dtype=bool))
    V1, _ = fair.optimize(V, F, plane, iters=40, boundary="slide", log=None)
    radii0 = np.linalg.norm(V[:, :2], axis=1)
    radii1 = np.linalg.norm(V1[:, :2], axis=1)
    check(float(np.abs(radii1 - radii0).max()) < 0.02, "ring radii unchanged (no straightening of designed curves)")


def test_topology_checks():
    print("[4] topology diagnostics")
    # 3x3 grid of quads
    m = 3
    idx = lambda i, j: j * (m + 1) + i
    V = np.array([(i, j, 0.0) for j in range(m + 1) for i in range(m + 1)], dtype=float)
    F = [[idx(i, j), idx(i + 1, j), idx(i + 1, j + 1), idx(i, j + 1)] for j in range(m) for i in range(m)]
    F[4] = F[4][::-1]                       # flip the centre face
    V = np.vstack([V, [[0.5, 1.0, 1.0], [9, 9, 9], [0.5, -1.0, 0.0]]])  # 16 apex, 17 loose, 18 outside
    F.append([idx(0, 1), idx(1, 1), 16])     # third face on an interior edge -> non-manifold edge
    F.append([idx(0, 0), 18, idx(1, 0)])     # ordinary triangle on the boundary
    rep = core.analyze(V, F)
    t = rep["topology"]
    check(t["orientation_inconsistent_edges"] == 4, f"flipped face detected ({t['orientation_inconsistent_edges']} edges)")
    check(t["nonmanifold_edges"] >= 1, "non-manifold edge detected")
    check(t["triangles"] == 2, "triangles counted")
    check(t["loose_verts"] == 1, "loose vertex detected")
    check(not rep["passed"], "gates fail on a broken mesh")


def test_layout():
    print("[5] topology-first layout builder")
    L = qp.QuadLayout()
    for name, xyz in {"a": (0, 0, 0), "b": (4, 0, 0), "c": (4, 3, 0), "d": (0, 3, 0),
                      "e": (8, 0, 0), "f": (8, 3, 0)}.items():
        L.corner(name, xyz)
    L.curve("ab", "a", "b", 4)
    L.curve("bc", "b", "c", 3)
    L.curve("dc", "d", "c", 4)
    L.curve("ad", "a", "d", 3)
    L.curve("be", "b", "e", 8)
    L.curve("ef", "e", "f", 3)
    L.curve("cf", "c", "f", 4)
    L.patch("ab", "bc", "dc", "ad", name="grid")
    L.patch("be", "ef", "cf", "bc", name="8->4 transition")
    V, F = L.arrays()
    rep = core.analyze(V, F)
    t = rep["topology"]
    check(t["ngons"] == 0 and t["triangles"] == 0, "all quads")
    check(t["duplicate_verts"] == 0 and t["nonmanifold_edges"] == 0, "welded by construction")
    check(t["orientation_inconsistent_edges"] == 0, "consistent orientation across patches")
    check(t["boundary_loops"] == 1 and t["components"] == 1, "one connected patch with one boundary loop")
    sj = rep["quads"]["all"]["sj_min"]
    check(sj is not None and sj > 0.2, f"transition quads valid (SJ min {sj:.3f})")
    poles = rep["poles"]["poles"]
    n3 = sum(1 for p in poles if not p["boundary"] and p["valence"] == 3)
    nhi = sum(1 for p in poles if (not p["boundary"] and p["valence"] == 5) or (p["boundary"] and p["valence"] == 4))
    check(n3 == 4 and nhi == 4 and len(poles) == 8, f"two 3->1 units = four 3-poles + four 5-poles (got {[(p['valence'], p['boundary']) for p in poles]})")
    check(rep["poles"]["max_cluster_size"] <= 4, "the two units' pole clusters stay separate")

    # 紧凑的半数减线在旧方案里会连成一排 64 个极点；从实际网格价数和邻接验收。
    uv, faces, sides = qp.transition_patch_uv(64, 32, 6)
    patch = core.analyze(np.c_[uv[:, 0] * 32, uv[:, 1] * 6, np.zeros(len(uv))], faces)
    poles = patch["poles"]["poles"]
    three = [p["vertex"] for p in poles if p["valence"] == 3 and not p["boundary"]]
    five = [p for p in poles if p["valence"] == 5 or (p["valence"] == 4 and p["boundary"])]
    check(len(three) == len(five) == 32 and len(poles) == 64
          and len(np.unique(uv[three, 1])) > 1 and patch["poles"]["max_cluster_size"] == 4,
          "16 reductions occupy staggered rows, each with an isolated cluster of two 3- and two 5-poles")
    for side, count, axis, fixed in (("bottom", 64, 0, 0), ("top", 32, 0, 1),
                                      ("left", 6, 1, 0), ("right", 6, 1, 1)):
        boundary = uv[sides[side]]
        check(len(boundary) == count + 1 and np.allclose(boundary[:, axis], np.linspace(0, 1, count + 1))
              and np.allclose(boundary[:, 1 - axis], fixed), f"{side} interface keeps ordered shared vertices")
    topology = patch["topology"]
    check(topology["quads"] == len(faces) and topology["boundary_loops"] == topology["components"] == 1
          and topology["nonmanifold_edges"] == topology["orientation_inconsistent_edges"] == 0
          and patch["quads"]["all"]["sj_min"] > 0.3, "staggered reductions form one consistently wound quad disk")
    narrow, fs, _ = qp.transition_patch_uv(6, 4, 1)
    check(len(fs) == 7 and qp.check_patch([6, 1, 4, 1])["ok"] and np.isfinite(narrow).all(),
          "one necessary reduction still fits a single row")

    print("[6] parity / feasibility diagnosis")
    check(not qp.check_patch([3, 2, 2, 2])["ok"], "odd boundary total rejected")
    check(qp.check_patch([6, 2, 4, 2])["pattern"] == "transition_t", "6->4 recognised as transition")
    check(qp.check_patch([4, 4, 4])["ok"], "3-sided patch with centre 3-pole")
    check(qp.ngon_spokes([2, 2, 2, 2, 2]) == [1, 1, 1, 1, 1], "5-sided spokes")

    print("[7] n-gon fill + expansion direction")
    L2 = qp.QuadLayout()
    pts = {"p": (0, 0, 0), "q": (4, 0, 0), "r": (2, 3.4, 0)}
    for k, v in pts.items():
        L2.corner(k, v)
    L2.curve("pq", "p", "q", 4)
    L2.curve("qr", "q", "r", 4)
    L2.curve("rp", "r", "p", 4)
    L2.ngon_patch(["pq", "qr", "rp"], name="tri")
    V2, F2 = L2.arrays()
    rep2 = core.analyze(V2, F2)
    check(rep2["topology"]["quads"] == len(F2) and rep2["topology"]["orientation_inconsistent_edges"] == 0,
          f"triangle region filled with {len(F2)} consistent quads")
    inner = [p["valence"] for p in rep2["poles"]["poles"] if not p["boundary"]]
    check(inner == [3], f"single interior valence-3 centre pole (got {inner})")

    L3 = qp.QuadLayout()
    for k, v in {"a": (0, 0, 0), "b": (2, 0, 0), "c": (2, 6, 0), "d": (0, 6, 0)}.items():
        L3.corner(k, v)
    L3.curve("ab", "a", "b", 2)
    L3.curve("bc", "b", "c", 6)
    L3.curve("dc", "d", "c", 2)
    L3.curve("ad", "a", "d", 4)
    L3.patch("ab", "bc", "dc", "ad", name="s-transition 4->6")
    V3, F3 = L3.arrays()
    rep3 = core.analyze(V3, F3)
    check(rep3["topology"]["orientation_inconsistent_edges"] == 0 and rep3["quads"]["all"]["sj_min"] > 0.1,
          "transition along s (right side longer) builds valid quads")
    n3 = (np.cross(V3[F3[0][1]] - V3[F3[0][0]], V3[F3[0][3]] - V3[F3[0][0]]))[2]
    check(n3 > 0, "faces keep the CCW (+Z) orientation of the given sides")

    print("[8] local rebuild of a deleted region inside an existing mesh")
    m = 6
    idx = lambda i, j: j * (m + 1) + i
    V4 = np.array([(i, j, 0.0) for j in range(m + 1) for i in range(m + 1)], dtype=float)
    F4 = [[idx(i, j), idx(i + 1, j), idx(i + 1, j + 1), idx(i, j + 1)] for j in range(m) for i in range(m)]
    kept = [f for k, f in enumerate(F4) if not (1 <= k % m <= 4 and 1 <= k // m <= 4)]
    L4 = qp.QuadLayout.from_mesh(V4)
    L4.curve_from_indices("b", [idx(i, 1) for i in range(1, 6)])
    L4.curve_from_indices("r", [idx(5, j) for j in range(1, 6)])
    L4.curve_from_indices("t", [idx(i, 5) for i in range(1, 6)])
    L4.curve_from_indices("l", [idx(1, j) for j in range(1, 6)])
    L4.patch("b", "r", "t", "l", name="refill")
    V5, newF = L4.arrays()
    V5, F5, _ = qp.compact_mesh(V5, kept + newF)   # drop the old interior vertices
    rep5 = core.analyze(V5, F5)
    t5 = rep5["topology"]
    check(t5["faces"] == 36 and t5["orientation_inconsistent_edges"] == 0 and t5["boundary_loops"] == 1
          and t5["duplicate_verts"] == 0 and rep5["poles"]["count"] == 0,
          "hole refilled, welded to the existing boundary, orientation consistent")


def test_loops():
    print("[9] edge loops, edge rings, openings, loop-group verification")
    nu, nv = 48, 16
    V, F = torus(nu, nv)
    topo = core.Topology(len(V), F)
    idx = lambda i, j: (j % nv) * nu + (i % nu)
    lu = core.trace_edge_loop(topo, idx(0, 0), idx(1, 0))
    lv = core.trace_edge_loop(topo, idx(0, 0), idx(0, 1))
    check(lu["closed"] and lu["edge_count"] == nu and lv["closed"] and lv["edge_count"] == nv,
          f"torus loops closed with {nu} / {nv} edges (got {lu['edge_count']} / {lv['edge_count']})")
    ring = core.trace_edge_ring(topo, idx(0, 0), idx(1, 0))
    check(ring["closed"] and len(ring["edges"]) == nv and len(ring["faces"]) == nv,
          f"edge ring closed across {nv} quads (got {len(ring['edges'])})")
    good = core.check_loop_set(topo, [idx(i, 3) for i in range(nu)], closed=True)
    check(good["ok"], "LOOP group that is a real loop passes")
    zig = core.check_loop_set(topo, [idx(i, 3 + i % 2) for i in range(nu)], closed=True)
    check(not zig["ok"], "zig-zag vertex set (a coloured band, not a loop) fails")
    half = core.check_loop_set(topo, [idx(i, 3) for i in range(nu // 2)], closed=True)
    check(not half["ok"], "half a loop fails the closed-loop check")

    m = 6
    gidx = lambda i, j: j * (m + 1) + i
    G = np.array([(i, j, 0.0) for j in range(m + 1) for i in range(m + 1)], dtype=float)
    GF = [[gidx(i, j), gidx(i + 1, j), gidx(i + 1, j + 1), gidx(i, j + 1)] for j in range(m) for i in range(m)]
    gt = core.Topology(len(G), GF)
    arc = core.check_loop_set(gt, [gidx(i, 3) for i in range(m + 1)], closed=False)
    ends = [e["reason"] for e in arc["traces"][0]["ends"]]
    check(arc["ok"] and not arc["continues"] and ends == ["border", "border"],
          f"open arc across a grid ends on both borders (got {ends})")
    part = core.check_loop_set(gt, [gidx(i, 3) for i in range(1, 4)], closed=False)
    check(part["ok"] and part["continues"], "arc that is part of a longer line is flagged as continuing")
    bl = core.border_loops(gt, G)
    check(len(bl) == 1 and bl[0]["closed"] and bl[0]["edge_count"] == 4 * m,
          f"grid border = one closed ring of {4 * m} edges")

    L2 = qp.QuadLayout()
    for k, v in {"p": (0, 0, 0), "q": (4, 0, 0), "r": (2, 3.4, 0)}.items():
        L2.corner(k, v)
    L2.curve("pq", "p", "q", 4)
    L2.curve("qr", "q", "r", 4)
    L2.curve("rp", "r", "p", 4)
    L2.ngon_patch(["pq", "qr", "rp"], name="tri")
    V2, F2 = L2.arrays()
    t2 = core.Topology(len(V2), F2)
    c = int(np.nonzero(t2.pole & ~t2.boundary_vert)[0][0])
    w = sorted(t2.nbrs[c])[0]
    lp = core.trace_edge_loop(t2, c, w)
    reasons = {(e["vertex"], e["reason"]) for e in lp["ends"]}
    check(not lp["closed"] and (c, "pole") in reasons, f"loop stops at the centre 3-pole (ends {sorted(reasons)})")

    nu2, nr = 40, 6
    A = np.array([((1 + 0.25 * j) * math.cos(2 * math.pi * i / nu2), (1 + 0.25 * j) * math.sin(2 * math.pi * i / nu2), 0.0)
                  for j in range(nr) for i in range(nu2)])
    aidx = lambda i, j: j * nu2 + (i % nu2)
    AF = [[aidx(i, j), aidx(i + 1, j), aidx(i + 1, j + 1), aidx(i, j + 1)] for j in range(nr - 1) for i in range(nu2)]
    ab = core.border_loops(core.Topology(len(A), AF), A, start_near=(3.0, 0.0, 0.0))
    check(len(ab) == 2 and all(b["closed"] and b["edge_count"] == nu2 for b in ab),
          f"annulus has two openings of {nu2} edges (got {[b['edge_count'] for b in ab]})")
    check(sorted(b["verts"][0] for b in ab) == [aidx(0, 0), aidx(0, nr - 1)],
          "openings start at the vertex nearest the requested point")

    print("[10] selection regressions: mixed faces, bounded walks and ambiguous connections")
    mixed = GF.copy()
    mixed[2 * m + 2:2 * m + 3] = [[16, 17, 24], [16, 24, 23]]
    mt = core.Topology(len(G), mixed)
    native_arc = [16, 17, 18, 19, 20]  # Blender 5.2.4 编辑模式下从四条边任取一条。
    for u, v in zip(native_arc, native_arc[1:]):
        tr = core.trace_edge_loop(mt, u, v)
        check(tr["verts"] == native_arc and not tr["closed"],
              f"native selection through three quads and one triangle from ({u}, {v})")
    check(core.check_loop_set(mt, native_arc, closed=False)["ok"] and mt.next_straight(18, 17) is None,
          "mixed-face selection passes without changing optimizer continuation")
    mixed_boundary = GF.copy()
    mixed_boundary[:1] = [[0, 1, 7], [1, 8, 7]]
    bt = core.Topology(len(G), mixed_boundary)
    check(core.trace_edge_loop(bt, 1, 2)["verts"] == list(range(7)),
          "boundary loop follows the visible edge through a four-valent boundary vertex")
    split_edge = core.Topology(5, [[0, 1, 2, 4], [2, 3, 0, 4]])
    check(core.trace_edge_loop(split_edge, 0, 4)["verts"] == [0, 4, 2],
          "native selection crosses a two-valent vertex inserted along a shared edge")
    ngon = core.Topology(5, [[0, 1, 2, 3, 4]])
    tr = core.trace_edge_loop(ngon, 0, 1)
    check(all(e["reason"] == "unsupported_ngon" for e in tr["ends"]) and
          not core.check_loop_set(ngon, [0, 1], closed=False)["ok"],
          "n-gon selection requires native verification")

    # 两方向都绕遍所有顶点，但 0→1 和 1→5 永远不在同一连续边流上。
    skew = core.Topology(15, [[i, (i+1) % 15, (i+5) % 15, (i+4) % 15] for i in range(15)])
    turn = core.check_loop_set(skew, [0, 1, 5], closed=False)
    check(not turn["ok"] and not turn["continues"] and
          all(t["missing"] == 0 and t["missing_edges"] == 1 for t in turn["traces"]),
          "a turn between two loops visiting the same vertices fails the arc check")
    wrapped = core.check_loop_set(topo, [idx(i, 0) for i in (-1, 0, 1, 2)], closed=False)
    check(wrapped["ok"] and all(t["member_edge_runs"] == 1 for t in wrapped["traces"]),
          "a single consecutive arc can cross the start of a closed trace")

    tv, tf = torus(8, 5)
    tt = core.Topology(len(tv), tf)
    for budget in (1, 4, 7, 8):
        tr = core.trace_edge_loop(tt, 0, 1, max_len=budget)
        vertices = tr["verts"] + ([tr["verts"][0]] if tr["closed"] else [])
        edges = {core.ekey(x, y) for x, y in zip(vertices, vertices[1:])}
        check(len(edges) == tr["edge_count"] == budget and tr["closed"] == (budget == 8),
              f"budget {budget} on an 8-edge loop counts each edge once")
    for budget in (1, 4, 5):
        tr = core.trace_edge_ring(tt, 0, 1, max_len=budget)
        check(len({core.ekey(*e) for e in tr["edges"]}) == len(tr["edges"]) == budget and
              len(tr["faces"]) == budget - (budget < 5) and tr["closed"] == (budget == 5),
              f"budget {budget} on a 5-edge ring counts only faces actually crossed")
    branched = core.Topology(10, [[0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6],
                                  [3, 0, 4, 7], [0, 4, 8, 9]])
    r = core.trace_edge_ring(branched, 0, 4)
    check(not r["closed"] and r["edges"] == [(0, 4)] and r["faces"] == [] and
          r["ends"] == [{"edge": [0, 4], "reason": "nonmanifold"}],
          "starting on a three-face edge reports the branch before entering the tube")
    uncertain = core.check_loop_set(branched, [0, 4], closed=False)
    check(not uncertain["ok"] and any("nonmanifold" in s for s in uncertain["problems"]),
          "a group covering an entire ambiguous seed still fails verification")
    towards = core.trace_edge_ring(branched, 1, 5)
    check((0, 4) not in {core.ekey(*e) for e in towards["edges"]} and
          any(core.ekey(*e["edge"]) == (0, 4) and e["reason"] == "nonmanifold" for e in towards["ends"]),
          "a manifold ring seed stops before selecting the branched edge, as in Blender")
    for join in (0, 6):
        others = [i for i in range(7) if i != join]
        bt = core.Topology(7, [[join, *others[:3]], [join, *others[3:]]])
        outlines = core.border_loops(bt)
        check(sum(b["edge_count"] for b in outlines) == 8 and all(b["ambiguous"] for b in outlines),
              f"boundary sharing vertex {join} is flagged for either numbering")
        suspect = core.check_loop_set(bt, [join, others[0]], closed=False)
        check(not suspect["ok"] and any(e["reason"] == "nonmanifold" for e in suspect["traces"][0]["ends"]),
              "a trace ending on disconnected boundary fans requires native verification")


def test_region_gates():
    """验证单个区域的量测与显式阈值可独立于整网门槛。"""
    print("[11] local measurements and explicit region gates")
    m = 10
    g = lambda x, y: x + (m + 1) * y
    V = np.array([(x, y, 0.) for y in range(m + 1) for x in range(m + 1)])
    F = [[g(x, y), g(x+1, y), g(x+1, y+1), g(x, y+1)] for y in range(m) for x in range(m)]
    V[g(5, 5), 0] += 0.05
    groups = {"RG_local": [g(x, y) for y in range(4, 7) for x in range(4, 7)]}
    field = "hf_residual_p95_deg"
    key = f"regions.RG_local.{field}"
    default = core.analyze(V, F, groups=groups)
    custom = core.analyze(V, F, groups=groups, gates={key: 3.0})
    check(default["passed"] and default["edge_flow"][field] < 3.0 < default["regions"]["RG_local"][field],
          "local high-frequency turn exceeds 3 degrees while the global default gates pass")
    check(not custom["passed"] and [g["gate"] for g in custom["gates"] if g["pass"] is False] == [key],
          "the explicit local gate alone fails the same mesh")

    dotted = core.analyze(V, F, groups={"RG_arm.L": groups["RG_local"]},
                          gates={f"regions.RG_arm.L.{field}": 3.0})
    row = [x for x in dotted["gates"] if x["gate"].startswith("regions.")][0]
    check(row["value"] is not None and row["pass"] is False and not dotted["passed"],
          f"a Blender-style dotted region name (RG_arm.L) is resolved and judged (value {row['value']})")
    typo = core.analyze(V, F, groups=groups, gates={f"regions.RG_lcoal.{field}": 30.0})
    row = [x for x in typo["gates"] if x["gate"].startswith("regions.")][0]
    check(row["pass"] is False and row.get("note") and not typo["passed"],
          "a misspelt explicit region gate fails with a note instead of passing silently")
    flat = {"RG_corner": [g(0, 0)]}   # a corner vertex: paths end there, no along-path samples
    nosample = core.analyze(V, F, groups=flat, gates={f"regions.RG_corner.{field}": 30.0})
    check(nosample["regions"]["RG_corner"][field] is None and not nosample["passed"],
          "an explicit gate on a region without samples fails (reported as not measured)")
    square = np.array([(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0)], dtype=float)
    quad = [[0, 1, 2, 3]]
    single = core.analyze(square, quad)
    check(single["passed"] and any(x["pass"] is None for x in single["gates"]),
          "default gates without data stay n/a and do not fail the mesh")
    bent = core.analyze([[0, 0, 0], [1, .25, 0], [2, 0, 0], [0, 1, 0], [1, 1.25, 0], [2, 1, 0]],
                        [[0, 1, 4, 3], [1, 2, 5, 4]])
    flow = json.loads(json.dumps(bent, allow_nan=False))["edge_flow"]
    check(flow["dturn_p95_deg"] is None and math.isclose(flow["fairness_energy"], (2 * math.atan(.25)) ** 2),
          "a short bent strip keeps its measured first-order energy and produces strict JSON")

    for bad in (float("nan"), float("inf"), float("-inf")):
        damaged = square.copy()
        damaged[2, 2] = bad
        try:
            core.analyze(damaged, quad)
        except ValueError as err:
            check("mesh:" in str(err) and "vertex 2" in str(err),
                  f"invalid coordinate {bad} identifies the affected mesh and vertex")
        else:
            check(False, f"invalid coordinate {bad} must be rejected")

        metric = "quads.all.sj_min"
        measured = {"quads": {"all": {"sj_min": bad}}}
        for override in ({}, {metric: [">=", 0.3]}):
            row = next(r for r in core.evaluate_gates(measured, override) if r["gate"] == metric)
            check(row["pass"] is False and "non-finite" in row["note"],
                  f"non-finite measurement {bad} fails the {'explicit' if override else 'default'} gate")

    # 最长的组名前缀只有在其下确实存在目标字段时才能决定这个门槛的读数。
    short = "regions.RG_arm.quads.sj_min"
    long = "regions.RG_arm.quads.verts"
    overlap = core.analyze(square, quad, groups={"RG_arm": range(4), "RG_arm.quads": [0, 1]},
                           gates={short: [">=", 0.3], long: ("<=", 2)})
    matched = {r["gate"]: r["value"] for r in overlap["gates"] if r["gate"] in {short, long}}
    check(overlap["passed"] and matched == {short: 1.0, long: 2.0},
          "overlapping group names resolve both the nested SJ and the longer group's own vertex count")
    check(not core.analyze(square, quad, gates={"topology.quads": ["<=", 0]})["passed"] and
          not core.analyze(square, quad, gates={"topology.quads": (">=", 2)})["passed"],
          "JSON lists and Python tuples apply both supported comparisons in their stated direction")
    for spec in (["==", 0], ["=<", 1], [">="], ["<=", 1, 2], ["<=", True], float("inf"), "0"):
        try:
            core.evaluate_gates({}, {"topology.quads": spec})
        except ValueError as err:
            check("topology.quads" in str(err), f"invalid gate {spec!r} identifies its path")
        else:
            check(False, f"invalid gate {spec!r} must be rejected even if the measurement is missing")


def _grid(n, size, fn):
    xs = np.linspace(-size / 2, size / 2, n + 1)
    X, Y = np.meshgrid(xs, xs)
    V = np.c_[X.ravel(), Y.ravel(), fn(X, Y).ravel()]
    idx = lambda i, j: i * (n + 1) + j
    return V, [[idx(i, j), idx(i, j + 1), idx(i + 1, j + 1), idx(i + 1, j)] for i in range(n) for j in range(n)]


def _icosphere(sub):
    t = (1 + 5 ** 0.5) / 2
    V = [np.array(v, float) / np.linalg.norm(v) for v in
         [(-1, t, 0), (1, t, 0), (-1, -t, 0), (1, -t, 0), (0, -1, t), (0, 1, t), (0, -1, -t), (0, 1, -t),
          (t, 0, -1), (t, 0, 1), (-t, 0, -1), (-t, 0, 1)]]
    F = [(0, 11, 5), (0, 5, 1), (0, 1, 7), (0, 7, 10), (0, 10, 11), (1, 5, 9), (5, 11, 4), (11, 10, 2), (10, 7, 6),
         (7, 1, 8), (3, 9, 4), (3, 4, 2), (3, 2, 6), (3, 6, 8), (3, 8, 9), (4, 9, 5), (2, 4, 11), (6, 2, 10),
         (8, 6, 7), (9, 8, 1)]
    for _ in range(sub):
        cache, nf = {}, []

        def mid(a, b):
            key = (min(a, b), max(a, b))
            if key not in cache:
                m = V[a] + V[b]
                V.append(m / np.linalg.norm(m))
                cache[key] = len(V) - 1
            return cache[key]
        for a, b, c in F:
            ab, bc, ca = mid(a, b), mid(b, c), mid(c, a)
            nf += [(a, ab, ca), (b, bc, ab), (c, ca, bc), (ab, bc, ca)]
        F = nf
    return np.array(V), [list(f) for f in F]


def test_survey():
    print("[12] target survey: details, edge length, protrusions, lost areas and detail preservation")

    # 平面上一个高斯凹坑（直径约 0.09）和一条直骨脊（宽约 0.043）。
    def surface(X, Y):
        pit = -0.03 * np.exp(-((X - 0.2) ** 2 + (Y - 0.1) ** 2) / (2 * 0.025 ** 2))
        ridge = 0.02 * np.exp(-((Y + 0.2) ** 2) / (2 * 0.02 ** 2)) * (np.abs(X) < 0.3)
        return pit + ridge
    V, F = _grid(80, 1.0, surface)
    rep, fields = sc.survey(V, F, scale=0.15, min_depth=0.005, tolerance=0.001, up=2)
    by_type = {d["type"]: d for d in rep["details"]}
    pit, ridge = by_type.get("pit"), by_type.get("ridge")
    check(len(rep["details"]) == 2 and pit is not None and ridge is not None,
          f"a pit and a ridge are found on the plane: {[d['type'] for d in rep['details']]}")
    if pit and ridge:
        check(math.dist(pit["peak"][:2], (0.2, 0.1)) < 0.02 and pit["depth"] < -0.02 and 0.06 < pit["width"] < 0.12,
              f"pit at its centre, depth {pit['depth']:.4f}, width {pit['width']:.3f} (true about 0.09)")
        check(abs(ridge["peak"][1] + 0.2) < 0.02 and 0.03 < ridge["width"] < 0.065 and ridge["length"] > 0.4
              and abs(ridge["axis"][0]) > 0.95,
              f"ridge along x, width {ridge['width']:.3f} (true about 0.043), length {ridge['length']:.2f}")
        check(math.isclose(pit["edge_hint"], pit["width"] / 3) and math.isclose(ridge["edge_hint"], ridge["width"] / 4)
              and len(pit["points"]) >= 3 and not pit["protrusion"] and not pit["near_boundary"],
              "edge hints follow the detail width; core points are kept for the preservation check")
    check([d["id"] for d in rep["details"]] == ["D01", "D02"] and all(d["keep"] for d in rep["details"]),
          "details are numbered and kept by default")

    # 曲率边长：球面 κ = 1/r，弦高公式 L = sqrt(8 ε r)。
    U, SF = _icosphere(4)
    L, kmax = sc.curvature_edge_length(U * 0.5, np.asarray(SF), 0.001)
    check(abs(np.median(kmax) - 2.0) < 0.02 and abs(np.median(L) - math.sqrt(8 * 0.001 * 0.5)) < 1e-3,
          f"sphere r=0.5: k_max {np.median(kmax):.4f} (2), edge {np.median(L):.4f} ({math.sqrt(0.004):.4f})")

    # 弯曲的骨脊（约 2.5 条边宽，网格分辨得出）：宽度按到边缘的测地距离算，不被弧的弦高撑大；面片朝向反了也给同样的结果。
    U, SF = _icosphere(5)
    ridge_mask = U[:, 0] < -0.3
    rad = 0.5 - 0.02 * np.exp(-(np.arccos(np.clip(U[:, 0], -1, 1)) / 0.06) ** 2) \
        + 0.012 * np.exp(-(np.abs(U[:, 2]) / 0.045) ** 2) * ridge_mask
    results = []
    for faces in (SF, [f[::-1] for f in SF]):
        r2, _ = sc.survey(U * rad[:, None], faces, scale=0.1, min_depth=0.004, tolerance=0.001, up=2)
        results.append(r2)
    kinds = [[(d["type"], round(d["depth"], 5)) for d in r2["details"]] for r2 in results]
    arc = next((d for d in results[0]["details"] if d["type"] == "ridge"), None)
    check(kinds[0] == kinds[1] and results[1]["params"]["normals_flipped"] and arc is not None
          and 0.02 < arc["width"] < 0.04 and arc["length"] > 1.0,
          f"curved ridge width {arc and round(arc['width'], 3)} (true about 0.03); inward faces give the same signs")

    # 细圆环整体高于基面，法线互相抵消：标为突出形体（手指、耳朵一类），排在表面细节之后。
    nu, nv = 160, 12
    TV = np.array([((1 + 0.04 * math.cos(2 * math.pi * j / nv)) * math.cos(2 * math.pi * i / nu),
                    (1 + 0.04 * math.cos(2 * math.pi * j / nv)) * math.sin(2 * math.pi * i / nu),
                    0.04 * math.sin(2 * math.pi * j / nv)) for j in range(nv) for i in range(nu)])
    TF = [[(j % nv) * nu + i % nu, (j % nv) * nu + (i + 1) % nu, ((j + 1) % nv) * nu + (i + 1) % nu,
           ((j + 1) % nv) * nu + i % nu] for j in range(nv) for i in range(nu)]
    r3, _ = sc.survey(TV, TF, scale=0.4, min_depth=0.005, tolerance=0.001, up=2)
    check(len(r3["details"]) == 1 and r3["details"][0]["protrusion"] and r3["details"][0]["normal_coherence"] < 0.1,
          "a thin tube is flagged as a protrusion")

    # 强凹坑外的反号浅环是滤波光环，排在真细节之后。
    pitted = U * (0.5 - 0.035 * np.exp(-(np.arccos(np.clip(U[:, 0], -1, 1)) / 0.1) ** 2))[:, None]
    r5, _ = sc.survey(pitted, SF, scale=0.25, up=2)
    first, rest = r5["details"][0], r5["details"][1:]
    check(first["type"] == "pit" and not first["halo"] and rest and all(d["halo"] for d in rest),
          f"the ring around a strong pit is flagged as a halo: {[(d['type'], d['halo']) for d in r5['details']]}")

    # 开口圆柱：中段无起伏；口沿附近的伪起伏被标出。
    n, m = 64, 80
    ang = np.linspace(0, 2 * np.pi, n, endpoint=False)
    CV = np.array([(0.1 * math.cos(a), 0.1 * math.sin(a), z) for z in np.linspace(0, 1, m) for a in ang])
    CF = [[i * n + j, i * n + (j + 1) % n, (i + 1) * n + (j + 1) % n, (i + 1) * n + j] for i in range(m - 1) for j in range(n)]
    r4, f4 = sc.survey(CV, CF, scale=0.1, min_depth=0.002, tolerance=0.001, up=2)
    middle = (CV[:, 2] > 0.2) & (CV[:, 2] < 0.8)
    check(np.abs(f4["height"][middle]).max() < 0.002 and all(d["near_boundary"] for d in r4["details"]),
          f"a cylinder is base surface; rim artefacts are flagged ({len(r4['details'])})")

    # 平面重拓扑把凹坑和骨脊都抹平：两处都报告为丢失区块，细节保留比约为 1。
    T = sc.triangulate(F)
    flat = np.abs(V[:, 2])
    clusters, count = sc.lost_clusters(V, T, flat, threshold=0.005, report_above=0.01)
    peaks = [c["peak"][:2] for c in clusters]
    check(count == 2 and any(math.dist(p, (0.2, 0.1)) < 0.02 for p in peaks) and any(abs(p[1] + 0.2) < 0.02 for p in peaks),
          f"bridged pit and cut ridge are found as lost areas: {np.round(peaks, 3).tolist()}")
    check(sc.lost_clusters(V, T, np.zeros(len(V)), 0.005, 0.01)[1] == 0, "a mesh that follows the target loses nothing")
    # 疏密无关：同一张网格左半粗、右半密，两侧相同的凸起测得相近的高度；平面加密后预估面数不变。
    def two_bumps(X, Y):
        return sum(0.02 * np.exp(-((X - cx) ** 2 + Y ** 2) / (2 * 0.03 ** 2)) for cx in (-0.25, 0.25))
    xs = np.concatenate([np.arange(-0.5, 0.0, 0.02), np.arange(0.0, 0.5 + 1e-9, 0.007)])
    ys = np.arange(-0.4, 0.4 + 1e-9, 0.01)
    GX, GY = np.meshgrid(xs, ys)
    GV = np.c_[GX.ravel(), GY.ravel(), two_bumps(GX, GY).ravel()]
    nx = len(xs)
    GF = [[j * nx + i, j * nx + i + 1, (j + 1) * nx + i + 1, (j + 1) * nx + i] for j in range(len(ys) - 1) for i in range(nx - 1)]
    rb, _ = sc.survey(GV, GF, scale=0.2, min_depth=0.005, tolerance=0.001, up=2)
    depths = sorted((d["peak"][0] > 0, d["depth"]) for d in rb["details"] if d["type"] == "bump")
    check(len(depths) == 2 and abs(depths[0][1] / depths[1][1] - 1) < 0.15,
          f"the same bump on coarse and dense halves: {[round(d, 4) for _, d in depths]}")
    est = [sc.survey(*_grid(n, 1.0, lambda X, Y: 0 * X), scale=0.2, min_depth=0.005, tolerance=0.001, up=2)[0]
           ["density"]["estimated_quads"] for n in (20, 60)]
    check(abs(est[0] - est[1]) < 1e-6 * est[0], f"a flat plane needs the same quads at any resolution: {est}")

    far, _ = sc.survey(GV + 10000, GF, scale=0.2, min_depth=0.005, tolerance=0.001, up=2)
    far_depths = sorted(d["depth"] for d in far["details"] if d["type"] == "bump")
    check(np.allclose(far_depths, sorted(d for _, d in depths), atol=1e-8),
          "both bumps retain their depth after a translation of 10000 on every axis")
    coarse_ball, coarse_faces = _icosphere(2)
    budgets = [sc.survey(coarse_ball * 0.5, coarse_faces, tolerance=tol)[0]["density"] for tol in (0.0005, 0.000005)]
    check(budgets[1]["estimated_quads"] > 90 * budgets[0]["estimated_quads"]
          and budgets[0]["source_limited"]["floor_exceeds_max"]
          and budgets[1]["source_limited"]["area_above_tolerance"] > 0,
          "a 100x tighter tolerance increases the chord budget even when the source-spacing limit conflicts")

    # 开放面按自身绕序定内外：凹坑仍是凹坑；同一模型里朝内的闭合球只翻它自己。
    sheet_V, sheet_F = _grid(60, 1.0, lambda X, Y: -0.03 * np.exp(-(X ** 2 + Y ** 2) / (2 * 0.05 ** 2)))
    ball_V, ball_F = _icosphere(2)
    mixed_V = np.vstack([sheet_V, ball_V * 0.2 + [0, 0, -2]])
    mixed_F = sheet_F + [[i + len(sheet_V) for i in f[::-1]] for f in ball_F]
    flip = sc.orientation_flip(mixed_V, sc.triangulate(mixed_F))
    rs, _ = sc.survey(sheet_V, sheet_F, scale=0.3, min_depth=0.005, up=2)
    check(rs["details"] and rs["details"][0]["type"] == "pit" and (flip[:len(sheet_V)] == 1).all()
          and (flip[len(sheet_V):] == -1).all(),
          "an open sheet keeps its winding; only the inward closed component is flipped")

    # 非流形交界的零法线可能落在簇外一圈；留下其余可用边缘点，并保留该条目供验收。
    patch_v, patch_f = _grid(8, 1.0, lambda x, y: 0 * x)
    patch_t, patch_e = sc.triangulate(patch_f), sc.polygon_edges(patch_f)
    patch_n = sc.vertex_normals(patch_v, patch_t)
    inside = np.max(np.abs(patch_v[:, :2]), axis=1) <= 0.13
    border_edges = patch_e[inside[patch_e[:, 0]] ^ inside[patch_e[:, 1]]]
    cancelled = next(i for i in border_edges.ravel() if not inside[i])
    patch_n[cancelled] = 0
    raw = sc.detail_clusters(patch_v, patch_t, patch_e, 0.02 * inside, 0.01, normals=patch_n)[0]
    detail = sc._detail_samples(raw, "fixture")
    check(raw["rim_samples_without_direction"] == 1 and len(detail["rim_points"]) > 1
          and patch_v[cancelled].tolist() not in raw["rim_points"]
          and (np.linalg.norm(detail["rim_normals"], axis=1) > 0.99).all(),
          "an automatic rim with one cancelled normal stays loadable and retains the other anchors")

    # 固定剖面的成品深度：抹平为零，复制为一。
    if pit and ridge:
        P = sc._detail_samples(pit, "pit")
        R = sc._detail_samples(ridge, "ridge")
        for d in (P, R):
            d.update(reference_depths=d["heights"], measurement="cross_section")
        flat_pit = sc.detail_retention([P], [np.zeros_like(P["heights"])])[0]
        kept_pit = sc.detail_retention([P], [P["heights"]])[0]
        missing = sc.detail_retention([P], [np.full(len(P["points"]), np.nan)])[0]
        part = R["heights"].copy()
        part[: len(part) * 3 // 10] = 0
        partial = sc.detail_retention([R], [part])[0]
        check(flat_pit["lost"] and abs(flat_pit["retention"]) < 1e-9 and not kept_pit["lost"]
              and abs(kept_pit["retention"] - 1) < 1e-9 and missing["lost"] and partial["lost"],
              f"retention: flattened {flat_pit['retention']:.2f}, kept {kept_pit['retention']:.2f}, "
              f"not found lost, ridge flattened over 30 % lost ({partial['retention']:.2f})")
        strict = sc.detail_retention([dict(P, min_retention=0.9)], [0.8 * P["heights"]])[0]
        check(strict["lost"] and not sc.detail_retention([P], [0.8 * P["heights"]])[0]["lost"],
              "an entry may ask for more than the default half of its depth")

    # 开口：目标上挖掉 2x2 面；成品缺这个洞时判丢失。
    hole_V, hole_F = _grid(40, 1.0, lambda X, Y: 0 * X)
    centre = lambda f: hole_V[f].mean(0)  # noqa: E731
    holed = [f for f in hole_F if not (0.25 < centre(f)[0] < 0.30 and 0.25 < centre(f)[1] < 0.30)]
    loops = sc.boundary_loops(hole_V, sc.triangulate(holed))
    small = next((o for o in loops if o["perimeter"] < 0.5), None)
    check(len(loops) == 2 and small is not None and math.isclose(small["perimeter"], 0.2, rel_tol=1e-6)
          and math.dist(small["centroid"][:2], (0.275, 0.275)) < 1e-6,
          f"target openings: outer border and the hole ({[round(o['perimeter'], 3) for o in loops]})")
    coarse_V, coarse_F = _grid(20, 1.0, lambda X, Y: 0 * X)
    with_hole = [f for f in coarse_F if not (0.25 < coarse_V[f].mean(0)[0] < 0.30 and 0.25 < coarse_V[f].mean(0)[1] < 0.30)]
    openings = [dict(o, id=f"O{i + 1:02d}") for i, o in enumerate(loops)]
    found = sc.match_openings(openings, sc.boundary_loops(coarse_V, sc.triangulate(with_hole)))
    closed = sc.match_openings(openings, sc.boundary_loops(coarse_V, sc.triangulate(coarse_F)))
    check(all(o["found"] for o in found) and [o["found"] for o in closed] == [True, False],
          "a coarser mesh with the hole keeps it; one that closes it over misses it")
    # 原有大口与计划新增的小口几乎同心，先读大口也应给小口留下唯一合适的成品边界。
    adjacent = [{"id": "original", "centroid": [0, 0, 0], "perimeter": 8},
                {"id": "planned", "centroid": [0, 0, .02], "perimeter": 4}]
    actual = [{"closed": True, "centroid": [0, 0, -.03], "perimeter": 8.1},
              {"closed": True, "centroid": [0, 0, .019], "perimeter": 4}]
    for order in (adjacent, adjacent[::-1]):
        pairs = sc.match_openings(order, actual)
        check({p["id"]: p["matched_index"] for p in pairs} == {"original": 0, "planned": 1},
              "a nearby planned opening and the existing opening match in either inventory order")
    # 三个接口各有两个可行候选，第三个必须经由第一个已占用的候选重新分配才能全部配对。
    three = [{"id": str(i), "centroid": [x, 0, 0], "perimeter": 5} for i, x in enumerate((-.25, .4, .5))]
    rims = [{"closed": True, "centroid": [x, 0, 0], "perimeter": 5} for x in (0., -1., 1.)]
    check({p["matched_index"] for p in sc.match_openings(three, rims)} == {0, 1, 2},
          "previous assignments can move to their other valid border when all immediate candidates are taken")
    # 两个三角盘若只在一点相接，边界分叉；绕序冲突也不应将一个完整盘拆成伪开口。
    touching = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [-1, 0, 0], [0, -1, 0]], float)
    cracked = sc.boundary_loops(touching, np.array([[0, 1, 2], [0, 3, 4]]))
    square_border = sc.boundary_loops(coarse_V, sc.triangulate([f[::-1] if i % 2 else f
                                                               for i, f in enumerate(coarse_F)]))
    check(len(cracked) == 1 and not cracked[0]["closed"] and cracked[0]["edge_count"] == 6
          and len(square_border) == 1 and square_border[0]["closed"],
          "branched boundaries are damage; inconsistent winding does not invent open chains")
    check(not sc.match_openings([openings[0]], [dict(loops[0], closed=False)])[0]["found"],
          "a damaged chain cannot stand in for a closed opening with the same perimeter and centre")

    # 测绘 JSON：放弃项带理由列出；手动补录项可只给法线和深度；缺法线的条目报错。
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "survey.json")
        for old in ({"details": [], "target_signature": "unchanged"},
                    {"details": [], "openings": []}, {"survey_version": sc.SURVEY_VERSION, "details": []}):
            try:
                sc.load_details(path, data=old)
            except ValueError as err:
                check("re-run" in str(err), "legacy or incomplete inventories require a new survey")
            else:
                check(False, "a missing inventory must not count as zero openings")
        manual = {"id": "M01", "name": "scar", "points": [[0.0, 0.3, 0.0]], "depth": -0.004, "normal": [0, 0, 1]}
        items = [dict(pit, name="navel"), dict(ridge, keep=False, reason="baked to normal map"), manual]
        with open(path, "w", encoding="utf-8") as fh:
            json.dump({"survey_version": sc.SURVEY_VERSION, "details": items,
                       "openings": [dict(openings[1], keep=False, reason="closed on purpose")]}, fh)
        src = sc.load_details(path)
        check([d["name"] for d in src["kept"]] == ["navel", "scar"] and src["kept"][1]["heights"].tolist() == [-0.004]
              and src["dropped"] == [{"id": ridge["id"], "name": "", "reason": "baked to normal map"}]
              and not src["openings"] and src["openings_dropped"][0]["reason"] == "closed on purpose",
              "survey JSON splits kept and dropped details and openings; a hand-added detail needs only a normal")
        for bad, why in (({"id": "D09", "depth": -0.01}, "points"),
                         ({"id": "D09", "depth": -0.01, "points": [[0, 0, 0]]}, "normal")):
            with open(path, "w", encoding="utf-8") as fh:
                json.dump({"survey_version": sc.SURVEY_VERSION, "details": [bad], "openings": []}, fh)
            try:
                sc.load_details(path)
            except ValueError as err:
                check("D09" in str(err) and why in str(err), f"a detail without {why} is rejected by id")
            else:
                check(False, f"a detail without {why} must be rejected")

    # 重跑测绘：名字、取舍、区域按位置继承；手动补录项保留；对不上的旧决定列出。
    old = json.loads(json.dumps(rep))
    old["target_signature"] = "same surface"
    for d in old["details"]:
        d.update(name="navel" if d["type"] == "pit" else "rib", region="RG_torso")
        if d["type"] == "ridge":
            d.update(keep=False, reason="baked")
    old["details"].append(dict(manual))
    old["details"].append({"id": "D07", "type": "bump", "sign": 1, "peak": [-0.4, 0.4, 0.0], "width": 0.05,
                           "score": 1.0, "name": "gone", "keep": True})
    again, _ = sc.survey(V, F, scale=0.15, min_depth=0.005, tolerance=0.001, up=2)
    again["target_signature"] = old["target_signature"]
    sc.merge_survey(old, again)
    names = {d["id"]: (d.get("name"), d.get("keep"), d.get("region")) for d in again["details"]}
    summary = again["merged_from_previous"]["details"]
    check(names.get(pit["id"]) == ("navel", True, "RG_torso") and names.get(ridge["id"]) == ("rib", False, "RG_torso")
          and "M01" in names and summary["previous_unmatched"][0]["id"] == "D07" and summary["matched"] == 2
          and any(pit["id"] in b["details"] for b in again["bands"]),
          f"a re-run keeps names and decisions: {names}, unmatched {[u['id'] for u in summary['previous_unmatched']]}")

    old["details"][0]["min_retention"] = 0.83
    old["details"][-2].pop("id")                    # 不带编号的合法手工样点
    hidden = dict(rep, details=[], target_signature=old["target_signature"])
    sc.merge_survey(old, hidden)
    hidden_again = dict(rep, details=[], target_signature=old["target_signature"])
    sc.merge_survey(hidden, hidden_again)
    restored = json.loads(json.dumps(rep))
    restored["target_signature"] = old["target_signature"]
    sc.merge_survey(hidden_again, restored)
    restored_first = next(d for d in restored["details"] if d.get("name") == old["details"][0]["name"])
    check(restored_first["id"] == old["details"][0]["id"] and restored_first["min_retention"] == 0.83
          and restored_first["region"] == "RG_torso" and all(d.get("id") for d in restored["details"]),
          "unmatched decisions survive two re-runs and hand-added items receive stable ids")

    # 三个边界几乎同心；旧破链及周长相差十倍的旧接口都比正确的旧环更靠近新中心。
    opening = {"id": "O10", "edge_count": 12, "closed": True, "perimeter": 1.0, "centroid": [0, 0, 0]}
    ambiguous = dict(old, details=[], openings=[
        dict(opening, id="O01", closed=False, name="broken", keep=False),
        dict(opening, id="O02", perimeter=0.1, name="small", keep=False),
        dict(opening, id="O03", centroid=[0.01, 0, 0], name="intended", keep=True),
    ])
    for _ in range(2):
        fresh = dict(rep, details=[], openings=[dict(opening)], target_signature=old["target_signature"])
        sc.merge_survey(ambiguous, fresh)
        ambiguous = fresh
    saved = {o["id"]: o for o in fresh["merged_from_previous"]["openings"]["previous_unmatched"]}
    check(fresh["openings"][0]["id"] == "O03" and fresh["openings"][0]["keep"]
          and set(saved) == {"O01", "O02"} and saved["O01"]["closed"] is False,
          "a damaged chain and a concentric wrong-size opening cannot donate decisions to a valid opening on later runs")

    old["target_frame"] = np.eye(4).tolist()
    old["target_local_signature"] = "same evaluated local shape"
    matrix = [[0,-1,0,2],[1,0,0,5],[0,0,1,7],[0,0,0,1]]
    moved = dict(rep, details=[], openings=[], target_signature="moved", target_frame=matrix,
                 target_local_signature=old["target_local_signature"])
    sc.merge_survey(old, moved)
    scar = next(d for d in moved["details"] if d.get("name") == "scar")
    check(np.allclose(scar["points"], [[1.7, 5, 7]]) and np.allclose(scar["normal"], [0, 0, 1]),
          "manual world-space samples follow a verified rigid change of object frame")
    reshaped = dict(moved, details=[], openings=[], target_signature="changed", target_local_signature="deformed")
    sc.merge_survey(moved, reshaped)
    check(not reshaped["details"] and any(d.get("manual") and d.get("name") == "scar"
          for d in reshaped["merged_from_previous"]["details"]["previous_unmatched"]),
          "manual samples from changed geometry stay available for review without becoming current samples")

    # 报告与默认门槛：细节丢失、开口被封、测绘过期都判失败，并在 Markdown 中标出。
    square = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]], float)
    base = core.analyze(square, [[0, 1, 2, 3]])
    base["surface"] = {"backward": {"mean": 0.1, "p95": 0.2, "max": 0.3}, "lost_clusters": 1,
                       "lost_cluster_list": [{"peak": [0.2, 0.1, -0.03], "max_dist_rel_h": 0.6, "vertex_count": 9, "area": 0.002}]}
    base["details"] = {"checked": 1, "lost": 0, "subd_lost": 1, "survey_current": 0, "retention_quantile": 25,
                       "dropped": [{"id": "D02", "name": "", "reason": "filter halo"}],
                       "items": [{"id": "D01", "name": "navel", "region": "RG_torso", "type": "pit", "depth": -0.03,
                                  "reference_depth": -0.025, "measured_depth": -0.022, "measured_depth_subd": -0.008,
                                  "measurement": "cross_section", "retention": 0.88, "retention_subd": 0.32, "min_retention": 0.5,
                                  "lost": False, "lost_subd": True}],
                       "regions": {"RG_torso": {"checked": 1, "lost": 0, "subd_lost": 1}},
                       "openings": [{"id": "O02", "name": "mouth", "centroid": [0, 0, 1], "perimeter": 0.2,
                                     "found": False, "offset": None, "perimeter_ratio": None}],
                       "openings_missing": 1, "openings_dropped": []}
    detail_gates = {"details.lost": 0, "details.subd_lost": 0, "details.openings_missing": 0,
                    "details.survey_current": [">=", 1], "surface.lost_clusters": 0}
    gates = core.evaluate_gates(base, defaults=detail_gates)
    failing = sorted(g["gate"] for g in gates if g["pass"] is False)
    md = core.report_markdown(dict(base, gates=gates, passed=False))
    check(failing == ["details.openings_missing", "details.subd_lost", "details.survey_current", "surface.lost_clusters"]
          and "**LOST**" in md and "navel" in md and "32%" in md and "**MISSING**" in md
          and "missing or mismatched target signature" in md and "not reached" in md and "- dropped D02: filter halo" in md
          and "-0.025 | -0.022 | -0.008" in md and "cross_section" in md,
          f"lost details, closed openings and a stale survey fail the default gates: {failing}")
    only = core.evaluate_gates(base, {"details.regions.RG_torso.lost": 0}, defaults=detail_gates, only=True)
    check([(g["gate"], g["pass"]) for g in only] == [("details.regions.RG_torso.lost", True)],
          "an explicit diagnostic judges only the gates it lists")


if __name__ == "__main__":
    test_regular_torus()
    test_optimizer()
    test_preserve_curvature()
    test_topology_checks()
    test_layout()
    test_loops()
    test_region_gates()
    test_survey()
    print()
    if FAILS:
        print(f"{len(FAILS)} check(s) FAILED")
        sys.exit(1)
    print("all checks passed")
