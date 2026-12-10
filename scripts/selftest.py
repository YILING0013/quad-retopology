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


if __name__ == "__main__":
    test_regular_torus()
    test_optimizer()
    test_preserve_curvature()
    test_topology_checks()
    test_layout()
    test_loops()
    test_region_gates()
    print()
    if FAILS:
        print(f"{len(FAILS)} check(s) FAILED")
        sys.exit(1)
    print("all checks passed")
