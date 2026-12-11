"""retopo_core.py - pure-numpy topology, edge-flow and quad-quality analysis.

No Blender dependency, so it runs inside Blender (via retopo_metrics.py) and in
plain Python (selftest.py).  Everything is measured on the mesh itself:

  * topology      - n-gons, triangles, non-manifold, orientation, duplicates ...
  * valence/poles - valence histogram, pole list, pole clusters
  * edge flow     - continuous edge paths (loops and open chains) traced through
                    regular vertices; per-vertex *geodesic* turning angle (the
                    left/right wobble measured in the local tangent plane, so the
                    model's own surface bending is NOT counted as a defect),
                    curvature change, high-frequency residual, zig-zag rate,
                    spacing ratio along the path
  * quads         - corner angles, scaled Jacobian, aspect, orthogonality,
                    warp, opposite-edge parallelism / ratio
  * density       - neighbour face-area ratios

Conventions
-----------
V : (n, 3) float array (world space)
F : list of vertex-index lists (any arity)
E : optional list of (a, b) pairs - only used to find loose edges
groups : optional {name: array_of_vertex_indices} - region statistics
         (RG_* regions, TZ_* transition zones, any other vertex group)
"""
from __future__ import annotations

import math
from collections import defaultdict

import numpy as np

# --------------------------------------------------------------------------
# default acceptance gates (see references/validation-and-report.md)
# --------------------------------------------------------------------------
DEFAULT_GATES = {
    # hard topology gates (value must be <= limit)
    "topology.ngons": 0,
    "topology.nonmanifold_edges": 0,
    "topology.nonmanifold_verts": 0,
    "topology.orientation_inconsistent_edges": 0,
    "topology.degenerate_faces": 0,
    "topology.duplicate_verts": 0,
    "topology.duplicate_faces": 0,
    "topology.loose_verts": 0,
    "topology.loose_edges": 0,
    # triangles are allowed only when documented -> gate is informational
    # quad quality (all quads)
    "quads.all.sj_min": (">=", 0.30),
    "quads.all.sj_p05": (">=", 0.60),
    # quad quality (regular quads = all four corners are regular vertices)
    "quads.regular.angle_dev_p95_deg": 25.0,
    "quads.regular.aspect_p95": 2.0,
    "quads.regular.ortho_cos_p95": 0.26,
    "quads.regular.opp_edge_angle_p95_deg": 15.0,
    # edge flow - curvature *variation*, not absolute curvature
    "edge_flow.hf_residual_p95_deg": 3.0,
    "edge_flow.hf_residual_max_deg": 10.0,
    "edge_flow.dturn_p95_deg": 5.0,
    "edge_flow.zigzag_ratio": 0.03,
    "edge_flow.spacing_ratio_p95": 1.35,
    # density transition
    "density.area_ratio_p95": 1.6,
    # poles
    "poles.max_cluster_size": 4,
}


# --------------------------------------------------------------------------
# small helpers
# --------------------------------------------------------------------------
def ekey(a, b):
    a = int(a)
    b = int(b)
    return (a, b) if a < b else (b, a)


def _unit(x, eps=1e-20):
    n = np.linalg.norm(x, axis=-1, keepdims=True)
    return x / np.maximum(n, eps)


def _pct(x, q):
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    if x.size == 0:
        return None
    return float(np.percentile(x, q))


def _stats(x):
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    if x.size == 0:
        return {"count": 0}
    return {
        "count": int(x.size),
        "mean": float(x.mean()),
        "min": float(x.min()),
        "p05": float(np.percentile(x, 5)),
        "p50": float(np.percentile(x, 50)),
        "p95": float(np.percentile(x, 95)),
        "max": float(x.max()),
    }


# --------------------------------------------------------------------------
# topology
# --------------------------------------------------------------------------
class Topology:
    """Adjacency for an arbitrary polygon mesh."""

    def __init__(self, n_verts, faces, edges=None):
        self.n = int(n_verts)
        self.faces = [[int(i) for i in f] for f in faces]
        self.edge_faces = defaultdict(list)
        self.directed = defaultdict(int)
        self.vert_faces = [[] for _ in range(self.n)]
        self.nbrs = [set() for _ in range(self.n)]
        for fi, f in enumerate(self.faces):
            k = len(f)
            for j in range(k):
                a, b = f[j], f[(j + 1) % k]
                if a == b:
                    continue
                self.edge_faces[ekey(a, b)].append(fi)
                self.directed[(a, b)] += 1
                self.nbrs[a].add(b)
                self.nbrs[b].add(a)
            for v in set(f):
                self.vert_faces[v].append(fi)
        self.loose_edges = []
        if edges is not None:
            for a, b in edges:
                if ekey(a, b) not in self.edge_faces:
                    self.loose_edges.append(ekey(a, b))
        self.valence = np.array([len(s) for s in self.nbrs], dtype=int)
        self.boundary_edges = [e for e, fl in self.edge_faces.items() if len(fl) == 1]
        self.boundary_vert = np.zeros(self.n, dtype=bool)
        for a, b in self.boundary_edges:
            self.boundary_vert[a] = True
            self.boundary_vert[b] = True
        self.face_arity = np.array([len(f) for f in self.faces], dtype=int)
        self._classify_vertices()

    def is_boundary_edge(self, a, b):
        return len(self.edge_faces.get(ekey(a, b), ())) == 1

    def _classify_vertices(self):
        """regular / pole / corner / loose classification."""
        n = self.n
        self.all_quads_around = np.ones(n, dtype=bool)
        for v in range(n):
            for fi in self.vert_faces[v]:
                if len(self.faces[fi]) != 4:
                    self.all_quads_around[v] = False
                    break
        nf = np.array([len(x) for x in self.vert_faces], dtype=int)
        interior = ~self.boundary_vert
        self.regular = np.zeros(n, dtype=bool)
        self.regular |= interior & (self.valence == 4) & (nf == 4) & self.all_quads_around
        self.regular |= self.boundary_vert & (self.valence == 3) & (nf == 2) & self.all_quads_around
        self.corner = self.boundary_vert & (self.valence == 2) & (nf == 1)
        self.loose = nf == 0
        self.pole = ~(self.regular | self.corner | self.loose)

    # ---------------- straight continuation through a vertex -------------
    def next_straight(self, u, v):
        """Vertex that continues the edge path u->v straight through v, or None."""
        if not self.regular[v]:
            return None
        if self.is_boundary_edge(u, v):
            cands = [w for w in self.nbrs[v] if w != u and self.is_boundary_edge(v, w)]
            return cands[0] if len(cands) == 1 else None
        excluded = set()
        for fi in self.edge_faces.get(ekey(u, v), ()):
            excluded.update(self.faces[fi])
        cands = [w for w in self.nbrs[v] if w not in excluded]
        return cands[0] if len(cands) == 1 else None


# --------------------------------------------------------------------------
# geometry
# --------------------------------------------------------------------------
def face_newell(V, faces):
    """Newell vector per face: direction = normal, length = 2 * area."""
    out = np.zeros((len(faces), 3))
    for fi, f in enumerate(faces):
        P = V[f]
        Q = np.roll(P, -1, axis=0)
        out[fi] = np.cross(P, Q).sum(axis=0)
    return out


def vertex_normals(V, faces, newell=None):
    if newell is None:
        newell = face_newell(V, faces)
    N = np.zeros_like(V)
    for fi, f in enumerate(faces):
        for v in set(f):
            N[v] += newell[fi]
    return _unit(N)


def edge_length_stats(V, topo):
    keys = np.array(list(topo.edge_faces.keys()), dtype=int).reshape(-1, 2)
    if keys.size == 0:
        return keys, np.zeros(0)
    L = np.linalg.norm(V[keys[:, 0]] - V[keys[:, 1]], axis=1)
    return keys, L


def vertex_mean_edge(V, topo):
    keys, L = edge_length_stats(V, topo)
    s = np.zeros(topo.n)
    c = np.zeros(topo.n)
    if keys.size:
        np.add.at(s, keys[:, 0], L)
        np.add.at(s, keys[:, 1], L)
        np.add.at(c, keys[:, 0], 1)
        np.add.at(c, keys[:, 1], 1)
    h = s / np.maximum(c, 1)
    if keys.size:
        h[c == 0] = L.mean()
    return h


# --------------------------------------------------------------------------
# edge paths
# --------------------------------------------------------------------------
def extract_edge_paths(topo):
    """Trace maximal edge paths through regular vertices.

    Returns list of (vertex_list, closed_flag).  Every face-edge belongs to
    exactly one path.  Paths stop at poles, corners and boundary ends - those
    are the places where an edge flow legitimately starts, ends or branches.
    """
    visited = set()
    paths = []
    for (a, b) in list(topo.edge_faces.keys()):
        if (a, b) in visited:
            continue
        seq = [a, b]
        visited.add(ekey(a, b))
        closed = False
        u, v = a, b
        while True:
            w = topo.next_straight(u, v)
            if w is None:
                break
            k = ekey(v, w)
            if w == seq[0]:
                visited.add(k)
                closed = True
                break
            if k in visited:
                break
            visited.add(k)
            seq.append(w)
            u, v = v, w
        if not closed:
            u, v = b, a
            back = []
            while True:
                w = topo.next_straight(u, v)
                if w is None:
                    break
                k = ekey(v, w)
                if k in visited:
                    break
                visited.add(k)
                back.append(w)
                u, v = v, w
            seq = back[::-1] + seq
        paths.append((seq, closed))
    return paths


# --------------------------------------------------------------------------
# selection-level connectivity: edge loops, edge rings, open borders
# --------------------------------------------------------------------------
INDETERMINATE_TRACE_ENDS = frozenset({"nonmanifold", "ambiguous", "repeat", "limit", "unsupported_ngon"})


def _selection_step(topo, u, v):
    """沿三角/四边面流形的面角找对边，返回下一顶点或停止原因。"""
    faces = topo.vert_faces[v]
    if not topo.all_quads_around[v] and any(topo.face_arity[i] > 4 for i in faces):
        return None, "unsupported_ngon"
    if (any(len(topo.edge_faces[ekey(v, w)]) > 2 for w in topo.nbrs[v])
            or _vertex_has_split_fan(topo, v)):
        return None, "nonmanifold"
    if topo.corner[v]:
        return None, "corner"
    if topo.boundary_vert[v]:
        if not topo.is_boundary_edge(u, v):
            return None, "border"
        if len(faces) != topo.valence[v] - 1:
            return None, "border_pole"
        other = [w for w in topo.nbrs[v] if w != u and topo.is_boundary_edge(v, w)]
    elif topo.valence[v] == 2 and len(faces) == 2:
        # 公共边中途被拆出一个顶点时，两个邻面和另一半边仍属于同一条线。
        other = topo.nbrs[v] - {u}
    else:
        if topo.valence[v] != 4 or len(faces) != 4:
            return None, "pole"
        # 入边两侧紧邻的面角给出横向的两条边；三角面不会改变这条规则。
        adjacent = {u}
        for i in topo.edge_faces[ekey(u, v)]:
            f = topo.faces[i]
            j = f.index(v)
            adjacent.update((f[j - 1], f[(j + 1) % len(f)]))
        other = topo.nbrs[v] - adjacent
    if len(other) == 1:
        return next(iter(other)), None
    return None, "ambiguous"


def trace_edge_loop(topo, a, b, max_len=None):
    """在可见的三角/四边流形上，沿种子边向两端追踪循环边。

    Args:
        topo: 含面和顶点邻接信息的 Topology。
        a, b: 种子边的两个顶点索引。
        max_len: 可选的总边数上限，计入种子边。None 或 0 追踪至自然终点。

    Returns:
        包含有序 verts、closed、edge_count 和 ends 的字典。每个端点记录
        vertex、valence 和 reason。遇到多边形特殊选环会标记 unsupported_ngon。
        此处只处理面边，不模拟编辑模式的隐藏元素、分隔选项和线框边选择。
    """
    a, b = int(a), int(b)
    if ekey(a, b) not in topo.edge_faces:
        raise ValueError(f"({a}, {b}) is not a face edge of this mesh")
    limit = int(max_len or len(topo.edge_faces))
    if limit < 1:
        raise ValueError("max_len must be positive")
    seen = {ekey(a, b)}

    def walk(u, v, start):
        seq = []
        while True:
            w, reason = _selection_step(topo, u, v)
            if w is None:
                break
            if start is not None and (v, w) == start:
                return seq, None, True
            k = ekey(v, w)
            if k in seen:
                reason = "repeat"
                break
            if len(seen) >= limit:
                reason = "limit"
                break
            seen.add(k)
            seq.append(w)
            u, v = v, w
        return seq, {"vertex": int(v), "valence": int(topo.valence[v]), "reason": reason}, False

    fwd, end_f, closed = walk(a, b, (a, b))
    if closed:
        verts = [a, b] + fwd[:-1]          # fwd ends with a again
        return {"verts": verts, "closed": True, "edge_count": len(verts), "ends": []}
    back, end_b, _ = walk(b, a, None)
    verts = back[::-1] + [a, b] + fwd
    return {"verts": verts, "closed": False, "edge_count": len(verts) - 1,
            "ends": [end_b, end_f]}


def _quad_opposite(face, u, v):
    """Edge of quad `face` opposite to (u, v), oriented parallel to u->v."""
    if len(face) != 4:
        return None
    for s in range(4):
        p, q = face[s], face[(s + 1) % 4]
        if (p, q) == (u, v):
            return face[(s + 3) % 4], face[(s + 2) % 4]
        if (p, q) == (v, u):
            return face[(s + 2) % 4], face[(s + 3) % 4]
    return None


def trace_edge_ring(topo, a, b, max_len=None):
    """跨四边面追踪种子边对应的并排边，可处理开口、闭环和非流形中止。

    Args:
        topo: 含面和顶点邻接信息的 Topology。
        a, b: 种子边的两个顶点索引。
        max_len: 可选的总边数上限，计入种子边。None 或 0 追踪至自然终点。

    Returns:
        包含有序 edges、经过的 faces、closed 和 ends 的字典。种子本身有
        三个或更多邻面时只返回该边，端点原因记为 nonmanifold。
    """
    a, b = int(a), int(b)
    k0 = ekey(a, b)
    if k0 not in topo.edge_faces:
        raise ValueError(f"({a}, {b}) is not a face edge of this mesh")
    limit = int(max_len or len(topo.edge_faces))
    if limit < 1:
        raise ValueError("max_len must be positive")
    fl = topo.edge_faces[k0]
    if len(fl) > 2:
        return {"edges": [(a, b)], "faces": [], "closed": False,
                "ends": [{"edge": [a, b], "reason": "nonmanifold"}]}

    def walk(u, v, fi, seen):
        edges, faces = [], []
        while True:
            if fi is None:
                return edges, faces, {"edge": [u, v], "reason": "border"}, False
            opp = _quad_opposite(topo.faces[fi], u, v)
            if opp is None:
                return edges, faces, {"edge": [u, v], "face": int(fi), "reason": "non_quad"}, False
            k = ekey(*opp)
            if k == k0:
                faces.append(int(fi))
                return edges, faces, None, True
            if k in seen:
                return edges, faces, {"edge": [u, v], "reason": "repeat"}, False
            nxt = [g for g in topo.edge_faces[k] if g != fi]
            if len(nxt) > 1:
                # Blender 在分叉边之前结束选取，报告仍指出阻断的那条边。
                return edges, faces, {"edge": list(opp), "reason": "nonmanifold"}, False
            if len(seen) >= limit:
                return edges, faces, {"edge": [u, v], "reason": "limit"}, False
            faces.append(int(fi))
            seen.add(k)
            edges.append(tuple(int(x) for x in opp))
            fi = nxt[0] if nxt else None
            u, v = opp

    seen = {k0}
    e1, f1, end1, closed = walk(a, b, fl[0], seen)
    if closed:
        return {"edges": [(a, b)] + e1, "faces": f1, "closed": True, "ends": []}
    e2, f2, end2, _ = walk(a, b, fl[1] if len(fl) > 1 else None, seen)
    return {"edges": e2[::-1] + [(a, b)] + e1, "faces": f2[::-1] + f1, "closed": False,
            "ends": [end2, end1]}


def border_loops(topo, V=None, start_near=None):
    """Open borders (openings, interface rings, the seam of a half model) as
    ordered vertex cycles.  Order follows the winding of the adjacent faces,
    so the mesh lies to the left when seen from the front side.

    start_near: optional point; each loop is rotated to start at its vertex
    closest to it (e.g. the front midline of a neck opening).
    Returns [{"verts", "edge_count", "closed", "ambiguous", "perimeter", "centroid"}, ...]
    sorted by edge count (largest first).
    """
    succ = defaultdict(list)
    degree = defaultdict(int)
    for a, b in topo.boundary_edges:
        degree[a] += 1
        degree[b] += 1
        f = topo.faces[topo.edge_faces[(a, b)][0]]
        k = len(f)
        for j in range(k):
            p, q = f[j], f[(j + 1) % k]
            if {p, q} == {a, b}:
                succ[p].append(q)
                break
    # 分叉可能在起点或另一条已走过的边上，必须用完整边界图判断。
    irregular = {v for v, d in degree.items() if d != 2 or len(succ.get(v, ())) != 1}
    used = set()
    loops = []
    for s in sorted(succ):
        for t in list(succ[s]):
            if (s, t) in used:
                continue
            seq, closed = [s], False
            u, v = s, t
            used.add((u, v))
            while True:
                if v == s:
                    closed = True
                    break
                seq.append(v)
                nx = [w for w in succ.get(v, []) if (v, w) not in used]
                if not nx:
                    break
                u, v = v, nx[0]
                used.add((u, v))
            loop = {"verts": [int(x) for x in seq], "edge_count": len(seq) if closed else len(seq) - 1,
                    "closed": closed, "ambiguous": any(v in irregular for v in seq)}
            if V is not None:
                P = np.asarray(V, dtype=float)[seq]
                if start_near is not None and closed:
                    i0 = int(np.argmin(np.linalg.norm(P - np.asarray(start_near, dtype=float), axis=1)))
                    loop["verts"] = loop["verts"][i0:] + loop["verts"][:i0]
                    P = np.roll(P, -i0, axis=0)
                seg = np.linalg.norm(np.diff(np.vstack([P, P[:1]]) if closed else P, axis=0), axis=1)
                loop["perimeter"] = float(seg.sum())
                loop["centroid"] = [round(float(x), 6) for x in P.mean(axis=0)]
            loops.append(loop)
    loops.sort(key=lambda d: -d["edge_count"])
    return loops


def check_loop_set(topo, verts, closed=True, seeds=4):
    """Does a vertex set (e.g. a LOOP_* vertex group) form ONE edge loop that
    loop selection reproduces from any of its edges?

    closed=True : expects a single closed loop - every member has exactly two
                  member neighbours along mesh edges and every seed traces
                  exactly the set.
    closed=False: expects one open arc - two members with one member neighbour;
                  traces must contain every member edge in one consecutive run;
                  if a trace runs on past the set
                  this is reported as `continues` (the arc is part of a longer
                  line), not as a failure.
    """
    S = sorted({int(v) for v in verts})
    Sset = set(S)
    out = {"size": len(S), "expect": "closed" if closed else "open", "problems": []}
    if len(S) < 2:
        out["problems"].append("fewer than two vertices")
        out["ok"] = False
        return out
    ind = sorted(e for e in topo.edge_faces if e[0] in Sset and e[1] in Sset)
    deg = defaultdict(int)
    adj = defaultdict(list)
    for x, y in ind:
        deg[x] += 1
        deg[y] += 1
        adj[x].append(y)
        adj[y].append(x)
    seen, comps = set(), 0
    for s in S:
        if s in seen:
            continue
        comps += 1
        stack = [s]
        seen.add(s)
        while stack:
            x = stack.pop()
            for y in adj[x]:
                if y not in seen:
                    seen.add(y)
                    stack.append(y)
    d = [deg[v] for v in S]
    out.update({"member_edges": len(ind), "components": comps,
                "degree_hist": {k: d.count(k) for k in sorted(set(d))}})
    if comps != 1:
        out["problems"].append(f"{comps} separate pieces (gaps or stray vertices)")
    if closed and any(x != 2 for x in d):
        bad = [v for v in S if deg[v] != 2]
        out["problems"].append(f"{len(bad)} member(s) without exactly two member neighbours, e.g. {bad[:8]}")
    if not closed and (d.count(1) != 2 or any(x not in (1, 2) for x in d)):
        out["problems"].append("not a simple arc (expected two ends and degree 2 elsewhere)")
    traces = []
    member_edges = set(ind)
    picks = [ind[i] for i in sorted({int(round(t)) for t in np.linspace(0, len(ind) - 1, max(1, min(seeds, len(ind))))})] if ind else []
    for e in picks:
        t = trace_edge_loop(topo, *e)
        tv = set(t["verts"])
        miss, extra = sorted(Sset - tv), sorted(tv - Sset)
        path = t["verts"]
        path_edges = [ekey(x, y) for x, y in zip(path, path[1:])]
        if t["closed"]:
            path_edges.append(ekey(path[-1], path[0]))
        missing_edges = sorted(member_edges.difference(path_edges))
        inside = [edge in member_edges for edge in path_edges]
        # 闭环可能恰从弧中间开始；此时序列首尾的组内边属于同一段。
        previous = inside[-1] if t["closed"] else False
        runs = 0
        for current in inside:
            if current and not previous:
                runs += 1
            previous = current
        if all(inside):
            runs = 1
        traces.append({"seed": list(e), "closed": t["closed"], "edge_count": t["edge_count"],
                       "missing": len(miss), "extra": len(extra), "missing_sample": miss[:8],
                       "extra_sample": extra[:8], "missing_edges": len(missing_edges),
                       "missing_edge_sample": [list(edge) for edge in missing_edges[:8]],
                       "member_edge_runs": runs, "ends": t["ends"]})
        if miss:
            out["problems"].append(f"loop selection from {list(e)} misses {len(miss)} member(s) "
                                   f"(stops at {[x['reason'] + '@' + str(x['vertex']) for x in t['ends']]})")
        if closed and extra:
            out["problems"].append(f"loop selection from {list(e)} leaves the set ({len(extra)} extra vertices)")
        if closed and not t["closed"]:
            out["problems"].append(f"loop selection from {list(e)} is not closed")
        if missing_edges or runs != 1:
            out["problems"].append(f"trace from {list(e)} misses {len(missing_edges)} member edge(s); "
                                   f"selected edges occur in {runs} consecutive run(s)")
        unresolved = sorted({end["reason"] for end in t["ends"]} & INDETERMINATE_TRACE_ENDS)
        if unresolved:
            out["problems"].append(f"trace from {list(e)} has an undetermined end "
                                   f"({', '.join(unresolved)}); verify in Blender")
    if not closed:
        out["continues"] = not out["problems"] and any(t["edge_count"] > len(ind) for t in traces)
    out["traces"] = traces
    # de-duplicate messages, keep order
    out["problems"] = list(dict.fromkeys(out["problems"]))
    out["ok"] = not out["problems"]
    return out


def build_path_stencils(paths, min_len=3):
    """Flatten paths into per-occurrence stencil arrays (vectorised use).

    For each interior path vertex (occurrence o): prev[o], cur[o], nxt[o];
    and occurrence neighbours o_m1, o_p1, o_m2, o_p2 (-1 if absent) for
    smoothing quantities *along* the path.
    """
    prev, cur, nxt, pid = [], [], [], []
    om1, op1, om2, op2 = [], [], [], []
    base = 0
    for p_i, (seq, closed) in enumerate(paths):
        m = len(seq)
        if closed:
            if m < 3:
                continue
            idx = list(range(m))
        else:
            if m < min_len:
                continue
            idx = list(range(1, m - 1))
        k = len(idx)
        for j_local, j in enumerate(idx):
            prev.append(seq[(j - 1) % m])
            cur.append(seq[j])
            nxt.append(seq[(j + 1) % m])
            pid.append(p_i)

            def occ(d):
                jl = j_local + d
                if closed:
                    if k < 2 * abs(d) + 1:
                        return -1
                    return base + (jl % k)
                return base + jl if 0 <= jl < k else -1

            om1.append(occ(-1))
            op1.append(occ(1))
            om2.append(occ(-2))
            op2.append(occ(2))
        base += k
    a = lambda x: np.asarray(x, dtype=int)
    return {
        "prev": a(prev), "cur": a(cur), "next": a(nxt), "path": a(pid),
        "o_m1": a(om1), "o_p1": a(op1), "o_m2": a(om2), "o_p2": a(op2),
    }


def smooth_along(values, st, weights=(1.0, 4.0)):
    """Neighbour-only smoothing of a scalar along paths ([1,4,_,4,1] window)."""
    w2, w1 = weights
    acc = np.zeros_like(values)
    wsum = np.zeros_like(values)
    for key, w in (("o_m1", w1), ("o_p1", w1), ("o_m2", w2), ("o_p2", w2)):
        o = st[key]
        m = o >= 0
        acc[m] += w * values[o[m]]
        wsum[m] += w
    out = np.where(wsum > 0, acc / np.maximum(wsum, 1e-20), 0.0)
    return out, wsum > 0


def path_flow_fields(V, N, st):
    """Per-occurrence edge-flow quantities.

    geo_turn  signed geodesic turning angle (rad) in tangent plane of cur
    total_turn unsigned 3-D turning angle (rad)
    hf        high-frequency residual |geo - smooth(geo)| (rad)
    dturn     |geo[o+1] - geo[o]| (rad), curvature change along the path
    ratio     max(|e1|,|e2|)/min  (spacing along the path)
    zig       True where the turn sign flips against both neighbours
    """
    p, c, n = st["prev"], st["cur"], st["next"]
    if c.size == 0:
        z = np.zeros(0)
        return {"geo_turn": z, "total_turn": z, "hf": z, "dturn": z,
                "ratio": z, "zig": np.zeros(0, dtype=bool)}
    e1 = V[c] - V[p]
    e2 = V[n] - V[c]
    Nc = N[c]
    t1 = e1 - (e1 * Nc).sum(1, keepdims=True) * Nc
    t2 = e2 - (e2 * Nc).sum(1, keepdims=True) * Nc
    sin = (Nc * np.cross(t1, t2)).sum(1)
    cos = (t1 * t2).sum(1)
    geo = np.arctan2(sin, cos)
    l1 = np.linalg.norm(e1, axis=1)
    l2 = np.linalg.norm(e2, axis=1)
    tot = np.arccos(np.clip((e1 * e2).sum(1) / np.maximum(l1 * l2, 1e-30), -1, 1))
    ratio = np.maximum(l1, l2) / np.maximum(np.minimum(l1, l2), 1e-30)
    sm, has = smooth_along(geo, st)
    hf = np.where(has, np.abs(geo - sm), 0.0)
    o1 = st["o_p1"]
    dturn = np.full(c.size, np.nan)
    m = o1 >= 0
    dturn[m] = np.abs(geo[o1[m]] - geo[m])
    thr = math.radians(1.5)
    zig = np.zeros(c.size, dtype=bool)
    om, op = st["o_m1"], st["o_p1"]
    m2 = (om >= 0) & (op >= 0)
    g = geo
    zig[m2] = (
        (np.abs(g[m2]) > thr)
        & (np.abs(g[om[m2]]) > thr)
        & (np.abs(g[op[m2]]) > thr)
        & (np.sign(g[m2]) != np.sign(g[om[m2]]))
        & (np.sign(g[m2]) != np.sign(g[op[m2]]))
    )
    return {"geo_turn": geo, "total_turn": tot, "hf": hf, "dturn": dturn,
            "ratio": ratio, "zig": zig}


# --------------------------------------------------------------------------
# quad quality
# --------------------------------------------------------------------------
def quad_fields(V, quads, N_vert=None):
    """Quality fields for an (q,4) array of quads.  Angles in degrees."""
    Q = np.asarray(quads, dtype=int).reshape(-1, 4)
    if Q.size == 0:
        z = np.zeros(0)
        return {k: z for k in ("sj_min", "angle_dev", "angle_min", "angle_max",
                               "aspect", "ortho_cos", "warp", "area",
                               "opp_edge_angle", "opp_edge_ratio")}
    P = V[Q]                      # (q,4,3)
    nxt = np.roll(P, -1, axis=1)
    prv = np.roll(P, 1, axis=1)
    newell = np.cross(P, nxt).sum(axis=1)
    area = 0.5 * np.linalg.norm(newell, axis=1)
    Nf = _unit(newell)
    en = nxt - P
    ep = prv - P
    ln = np.linalg.norm(en, axis=2)
    lp = np.linalg.norm(ep, axis=2)
    cr = np.cross(en, ep)
    sj = (cr * Nf[:, None, :]).sum(2) / np.maximum(ln * lp, 1e-30)
    cosang = (en * ep).sum(2) / np.maximum(ln * lp, 1e-30)
    ang = np.degrees(np.arccos(np.clip(cosang, -1, 1)))
    L = np.linalg.norm(nxt - P, axis=2)   # ab, bc, cd, da
    r = (L[:, 0] + L[:, 2]) / np.maximum(L[:, 1] + L[:, 3], 1e-30)
    aspect = np.maximum(r, 1.0 / np.maximum(r, 1e-30))
    a, b, c, d = P[:, 0], P[:, 1], P[:, 2], P[:, 3]
    u = 0.5 * ((b - a) + (c - d))
    v = 0.5 * ((d - a) + (c - b))
    ortho = np.abs((u * v).sum(1)) / np.maximum(
        np.linalg.norm(u, axis=1) * np.linalg.norm(v, axis=1), 1e-30)
    n1 = _unit(np.cross(b - a, c - a))
    n2 = _unit(np.cross(c - a, d - a))
    n3 = _unit(np.cross(c - b, d - b))
    n4 = _unit(np.cross(d - b, a - b))
    w1 = np.degrees(np.arccos(np.clip((n1 * n2).sum(1), -1, 1)))
    w2 = np.degrees(np.arccos(np.clip((n3 * n4).sum(1), -1, 1)))
    warp = np.maximum(w1, w2)

    def tproj(x):
        return x - (x * Nf).sum(1, keepdims=True) * Nf

    ab, dc = tproj(b - a), tproj(c - d)
    ad, bc = tproj(d - a), tproj(c - b)

    def angle(x, y):
        return np.degrees(np.arccos(np.clip(
            (x * y).sum(1) / np.maximum(np.linalg.norm(x, axis=1) * np.linalg.norm(y, axis=1), 1e-30), -1, 1)))

    opp_ang = np.maximum(angle(ab, dc), angle(ad, bc))
    opp_ratio = np.maximum(
        np.maximum(L[:, 0], L[:, 2]) / np.maximum(np.minimum(L[:, 0], L[:, 2]), 1e-30),
        np.maximum(L[:, 1], L[:, 3]) / np.maximum(np.minimum(L[:, 1], L[:, 3]), 1e-30))
    return {
        "sj_min": sj.min(axis=1),
        "angle_dev": np.abs(ang - 90.0).max(axis=1),
        "angle_min": ang.min(axis=1),
        "angle_max": ang.max(axis=1),
        "aspect": aspect,
        "ortho_cos": ortho,
        "warp": warp,
        "area": area,
        "opp_edge_angle": opp_ang,
        "opp_edge_ratio": opp_ratio,
    }


# --------------------------------------------------------------------------
# topology checks
# --------------------------------------------------------------------------
def _vertex_has_split_fan(topo, v):
    """检查邻面能否沿经过 v 的边连成单一面扇，且开口最多两条边。"""
    faces = topo.vert_faces[v]
    if len(faces) <= 1:
        return False
    parent = {f: f for f in faces}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    boundary_count = 0
    for w in topo.nbrs[v]:
        adjacent = topo.edge_faces[ekey(v, w)]
        boundary_count += len(adjacent) == 1
        for f in adjacent[1:]:
            parent[find(f)] = find(adjacent[0])
    return boundary_count > 2 or len({find(f) for f in faces}) > 1


def _nonmanifold_vertices(topo):
    return [v for v in range(topo.n) if _vertex_has_split_fan(topo, v)]


def _duplicate_vertices(V, eps):
    if len(V) == 0:
        return []
    cells = defaultdict(list)
    keys = np.floor(V / eps).astype(np.int64)
    for i, k in enumerate(map(tuple, keys)):
        cells[k].append(i)
    dup = set()
    offs = [(dx, dy, dz) for dx in (-1, 0, 1) for dy in (-1, 0, 1) for dz in (-1, 0, 1)]
    for i, k in enumerate(map(tuple, keys)):
        for o in offs:
            for j in cells.get((k[0] + o[0], k[1] + o[1], k[2] + o[2]), ()):
                if j > i and np.linalg.norm(V[i] - V[j]) < eps:
                    dup.add(i)
                    dup.add(j)
    return sorted(dup)


def _components(topo):
    nf = len(topo.faces)
    seen = np.zeros(nf, dtype=bool)
    comps = 0
    for s in range(nf):
        if seen[s]:
            continue
        comps += 1
        stack = [s]
        seen[s] = True
        while stack:
            f = stack.pop()
            fv = topo.faces[f]
            for j in range(len(fv)):
                for g in topo.edge_faces.get(ekey(fv[j], fv[(j + 1) % len(fv)]), ()):
                    if not seen[g]:
                        seen[g] = True
                        stack.append(g)
    return comps


def _boundary_loops(topo):
    adj = defaultdict(list)
    for a, b in topo.boundary_edges:
        adj[a].append(b)
        adj[b].append(a)
    seen = set()
    loops = 0
    for s in adj:
        if s in seen:
            continue
        loops += 1
        stack = [s]
        seen.add(s)
        while stack:
            x = stack.pop()
            for y in adj[x]:
                if y not in seen:
                    seen.add(y)
                    stack.append(y)
    return loops


def topology_checks(V, topo, h_mean):
    faces = topo.faces
    newell = face_newell(V, faces)
    area = 0.5 * np.linalg.norm(newell, axis=1)
    degenerate = []
    for fi, f in enumerate(faces):
        if len(set(f)) != len(f) or len(f) < 3 or area[fi] < 1e-8 * h_mean * h_mean:
            degenerate.append(fi)
    seen = {}
    dup_faces = []
    for fi, f in enumerate(faces):
        k = frozenset(f)
        if k in seen:
            dup_faces.append(fi)
        else:
            seen[k] = fi
    nonman_e = [e for e, fl in topo.edge_faces.items() if len(fl) > 2]
    incons = [e for e, fl in topo.edge_faces.items()
              if len(fl) == 2 and not (topo.directed[(e[0], e[1])] == 1 and topo.directed[(e[1], e[0])] == 1)]
    nonman_v = _nonmanifold_vertices(topo)
    dup_v = _duplicate_vertices(V, max(1e-6 * h_mean, 1e-12))
    loose_v = [int(i) for i in np.nonzero(topo.loose)[0]]
    nE = len(topo.edge_faces)
    return {
        "verts": int(topo.n),
        "edges": int(nE + len(topo.loose_edges)),
        "faces": int(len(faces)),
        "quads": int((topo.face_arity == 4).sum()),
        "triangles": int((topo.face_arity == 3).sum()),
        "ngons": int((topo.face_arity > 4).sum()),
        "quad_ratio": float((topo.face_arity == 4).mean()) if len(faces) else 0.0,
        "nonmanifold_edges": len(nonman_e),
        "nonmanifold_verts": len(nonman_v),
        "orientation_inconsistent_edges": len(incons),
        "degenerate_faces": len(degenerate),
        "duplicate_verts": len(dup_v),
        "duplicate_faces": len(dup_faces),
        "loose_verts": len(loose_v),
        "loose_edges": len(topo.loose_edges),
        "boundary_edges": len(topo.boundary_edges),
        "boundary_loops": _boundary_loops(topo),
        "components": _components(topo),
        "euler_characteristic": int(topo.n - (nE + len(topo.loose_edges)) + len(faces)),
        "_lists": {
            "triangles": [i for i, k in enumerate(topo.face_arity) if k == 3],
            "ngons": [i for i, k in enumerate(topo.face_arity) if k > 4],
            "nonmanifold_edges": [list(e) for e in nonman_e],
            "nonmanifold_verts": nonman_v,
            "orientation_inconsistent_edges": [list(e) for e in incons],
            "degenerate_faces": degenerate,
            "duplicate_verts": dup_v,
            "duplicate_faces": dup_faces,
            "loose_verts": loose_v,
        },
    }


# --------------------------------------------------------------------------
# poles
# --------------------------------------------------------------------------
def pole_analysis(V, topo, N=None):
    poles = np.nonzero(topo.pole)[0]
    pole_set = set(int(p) for p in poles)
    # clusters = connected components of poles through mesh edges
    seen = set()
    clusters = []
    for p in poles:
        p = int(p)
        if p in seen:
            continue
        comp = [p]
        seen.add(p)
        stack = [p]
        while stack:
            x = stack.pop()
            for y in topo.nbrs[x]:
                if y in pole_set and y not in seen:
                    seen.add(y)
                    comp.append(y)
                    stack.append(y)
        clusters.append(sorted(comp))
    # crease estimate around each pole: max dihedral angle of incident edges
    crease = {}
    if N is not None or True:
        newell = face_newell(V, topo.faces)
        fn = _unit(newell)
        for p in poles:
            mx = 0.0
            for w in topo.nbrs[int(p)]:
                fl = topo.edge_faces.get(ekey(p, w), ())
                if len(fl) == 2:
                    c = float(np.clip((fn[fl[0]] * fn[fl[1]]).sum(), -1, 1))
                    mx = max(mx, math.degrees(math.acos(c)))
            crease[int(p)] = mx
    hist_int = defaultdict(int)
    hist_bnd = defaultdict(int)
    for v in range(topo.n):
        if topo.loose[v]:
            continue
        (hist_bnd if topo.boundary_vert[v] else hist_int)[int(topo.valence[v])] += 1
    pole_list = [{
        "vertex": int(p),
        "valence": int(topo.valence[p]),
        "boundary": bool(topo.boundary_vert[p]),
        "max_dihedral_deg": round(crease.get(int(p), 0.0), 2),
        "co": [round(float(x), 6) for x in V[p]],
    } for p in poles]
    sizes = [len(c) for c in clusters]
    return {
        "count": int(len(poles)),
        "valence_hist_interior": dict(sorted(hist_int.items())),
        "valence_hist_boundary": dict(sorted(hist_bnd.items())),
        "max_cluster_size": int(max(sizes) if sizes else 0),
        "clusters_size_ge2": [c for c in clusters if len(c) >= 2],
        "poles": pole_list,
    }


# --------------------------------------------------------------------------
# full analysis
# --------------------------------------------------------------------------
def _region_face_mask(topo, members):
    s = np.zeros(topo.n, dtype=bool)
    s[np.asarray(members, dtype=int)] = True
    return np.array([all(s[v] for v in f) for f in topo.faces], dtype=bool), s


def validate_coordinates(V, label="mesh"):
    """确认输入网格的每个顶点坐标均为有限数。

    Args:
        V: 一组顶点坐标，支持 NumPy 数组或坐标列表。
        label: 面向使用者的网格名称或用途，例如目标网格的对象名。

    Returns:
        无返回值。遇到非有限坐标时抛出 ValueError 并指出顶点编号。
    """
    points = np.asarray(V)
    finite = np.isfinite(points)
    if not finite.all():
        vertex = int(np.nonzero(~finite)[0][0])
        raise ValueError(f"{label}: non-finite coordinate at vertex {vertex}: {points[vertex].tolist()}")


def analyze(V, F, E=None, groups=None, gates=None, worst_n=15, return_fields=False):
    """度量网格并验收全局及分区门槛。

    Args:
        V, F: 顶点坐标与各面的有序顶点编号。坐标须为有限数。
        E: 可选的边，用于检查孤立边。
        groups, gates: 可选的顶点分组和显式门槛。
        worst_n: 报告中保留的异常样本数量。
        return_fields: 是否同时返回逐顶点、逐面字段和边路径。

    Returns:
        度量报告；return_fields 为真时返回报告和字段字典。
    """
    V = np.asarray(V, dtype=float)
    validate_coordinates(V)
    topo = Topology(len(V), F, E)
    keys, L = edge_length_stats(V, topo)
    h_mean = float(L.mean()) if L.size else 1.0
    newell = face_newell(V, topo.faces)
    N = vertex_normals(V, topo.faces, newell)

    rep = {"scale": {"mean_edge": h_mean,
                     "bbox_diag": float(np.linalg.norm(V.max(0) - V.min(0))) if len(V) else 0.0,
                     "edge_length": _stats(L),
                     "edge_length_cv": float(L.std() / max(L.mean(), 1e-30)) if L.size else 0.0}}
    topo_rep = topology_checks(V, topo, h_mean)
    lists = topo_rep.pop("_lists")
    rep["topology"] = topo_rep
    rep["poles"] = pole_analysis(V, topo)

    # ---- edge flow
    paths = extract_edge_paths(topo)
    st = build_path_stencils(paths)
    ff = path_flow_fields(V, N, st)
    deg = np.degrees
    n_occ = int(st["cur"].size)
    closed = sum(1 for _, c in paths if c)
    lens = [len(s) for s, _ in paths]
    # 三点短线可度量一次转角，却没有下一处转角供求差；只排除没有邻点的占位。
    dturn_samples = ff["dturn"][st["o_p1"] >= 0]
    fairness_energy = float(np.mean(ff["geo_turn"] ** 2)) if n_occ else 0.0
    if dturn_samples.size:
        fairness_energy += float(np.mean(dturn_samples ** 2))
    rep["edge_flow"] = {
        "paths": len(paths),
        "closed_loops": closed,
        "path_len_mean": float(np.mean(lens)) if lens else 0.0,
        "path_len_max": int(max(lens)) if lens else 0,
        "samples": n_occ,
        "geo_turn_abs_deg": _stats(deg(np.abs(ff["geo_turn"]))),
        "hf_residual_deg": _stats(deg(ff["hf"])),
        "hf_residual_p95_deg": _pct(deg(ff["hf"]), 95),
        "hf_residual_max_deg": float(deg(ff["hf"]).max()) if n_occ else None,
        "dturn_deg": _stats(deg(ff["dturn"])),
        "dturn_p95_deg": _pct(deg(ff["dturn"]), 95),
        "zigzag_count": int(ff["zig"].sum()),
        "zigzag_ratio": float(ff["zig"].mean()) if n_occ else 0.0,
        "spacing_ratio": _stats(ff["ratio"]),
        "spacing_ratio_p95": _pct(ff["ratio"], 95),
        "fairness_energy": fairness_energy,
    }
    # per-path worst
    path_scores = defaultdict(float)
    for o in range(n_occ):
        path_scores[int(st["path"][o])] = max(path_scores[int(st["path"][o])], float(ff["hf"][o]))
    worst_paths = sorted(path_scores.items(), key=lambda kv: -kv[1])[:worst_n]
    rep["edge_flow"]["worst_paths"] = [{
        "path": pid, "hf_max_deg": round(math.degrees(s), 3),
        "closed": paths[pid][1], "length": len(paths[pid][0]),
        "vertices": paths[pid][0] if len(paths[pid][0]) <= 64 else paths[pid][0][:64] + ["..."],
    } for pid, s in worst_paths]

    # ---- quads
    quad_idx = [i for i, f in enumerate(topo.faces) if len(f) == 4]
    Q = np.array([topo.faces[i] for i in quad_idx], dtype=int).reshape(-1, 4)
    qf = quad_fields(V, Q)
    reg_mask = topo.regular[Q].all(axis=1) if Q.size else np.zeros(0, dtype=bool)

    def qsum(mask):
        return {
            "count": int(mask.sum()),
            "sj_min": float(qf["sj_min"][mask].min()) if mask.any() else None,
            "sj_p05": _pct(qf["sj_min"][mask], 5),
            "angle_dev_p95_deg": _pct(qf["angle_dev"][mask], 95),
            "angle_range_deg": [float(qf["angle_min"][mask].min()), float(qf["angle_max"][mask].max())] if mask.any() else None,
            "aspect_p95": _pct(qf["aspect"][mask], 95),
            "ortho_cos_p95": _pct(qf["ortho_cos"][mask], 95),
            "warp_p95_deg": _pct(qf["warp"][mask], 95),
            "opp_edge_angle_p95_deg": _pct(qf["opp_edge_angle"][mask], 95),
            "opp_edge_ratio_p95": _pct(qf["opp_edge_ratio"][mask], 95),
            "area_cv": float(qf["area"][mask].std() / max(qf["area"][mask].mean(), 1e-30)) if mask.any() else None,
        }

    allm = np.ones(len(Q), dtype=bool)
    rep["quads"] = {"all": qsum(allm), "regular": qsum(reg_mask), "near_poles": qsum(~reg_mask)}

    # ---- density (neighbour area ratio)
    farea = 0.5 * np.linalg.norm(newell, axis=1)
    ratios = []
    edge_ratio_vals = []
    for e, fl in topo.edge_faces.items():
        if len(fl) == 2:
            a1, a2 = farea[fl[0]], farea[fl[1]]
            r = max(a1, a2) / max(min(a1, a2), 1e-30)
            ratios.append(r)
            edge_ratio_vals.append((r, fl[0], fl[1]))
    ratios = np.array(ratios)
    rep["density"] = {"area_ratio": _stats(ratios), "area_ratio_p95": _pct(ratios, 95)}

    # ---- per-element fields (for heat maps / worst lists)
    vf = {k: np.zeros(topo.n) for k in ("flow_hf_deg", "flow_geo_deg", "spacing_ratio", "zigzag")}
    if n_occ:
        np.maximum.at(vf["flow_hf_deg"], st["cur"], deg(ff["hf"]))
        np.maximum.at(vf["flow_geo_deg"], st["cur"], deg(np.abs(ff["geo_turn"])))
        np.maximum.at(vf["spacing_ratio"], st["cur"], ff["ratio"])
        np.maximum.at(vf["zigzag"], st["cur"], ff["zig"].astype(float))
    vf["pole"] = topo.pole.astype(float)
    nfaces = len(topo.faces)
    fdict = {k: np.full(nfaces, np.nan) for k in ("sj_min", "angle_dev", "aspect", "ortho_cos", "warp", "opp_edge_angle")}
    for k in fdict:
        if len(quad_idx):
            fdict[k][np.array(quad_idx)] = qf[k]
    dens = np.ones(nfaces)
    for r, f1, f2 in edge_ratio_vals:
        dens[f1] = max(dens[f1], r)
        dens[f2] = max(dens[f2], r)
    fdict["density_ratio"] = dens
    fdict["is_triangle"] = (topo.face_arity == 3).astype(float)
    fdict["is_ngon"] = (topo.face_arity > 4).astype(float)

    # ---- worst lists
    def worst_faces(field, n=worst_n, reverse=False):
        vals = fdict[field]
        idx = np.nonzero(np.isfinite(vals))[0]
        order = idx[np.argsort(vals[idx])] if not reverse else idx[np.argsort(-vals[idx])]
        out = []
        for fi in order[:n]:
            c = V[topo.faces[fi]].mean(0)
            out.append({"face": int(fi), "value": round(float(vals[fi]), 4),
                        "center": [round(float(x), 6) for x in c]})
        return out

    def worst_verts(field, n=worst_n):
        vals = vf[field]
        order = np.argsort(-vals)[:n]
        return [{"vertex": int(v), "value": round(float(vals[v]), 4),
                 "co": [round(float(x), 6) for x in V[v]]} for v in order if vals[v] > 0]

    rep["worst"] = {
        "flow_hf_deg_vertices": worst_verts("flow_hf_deg"),
        "spacing_ratio_vertices": worst_verts("spacing_ratio"),
        "sj_min_faces": worst_faces("sj_min"),
        "angle_dev_faces": worst_faces("angle_dev", reverse=True),
        "ortho_cos_faces": worst_faces("ortho_cos", reverse=True),
        "density_ratio_faces": worst_faces("density_ratio", reverse=True),
        "topology_lists": {k: v[:200] for k, v in lists.items() if v},
    }

    # ---- regions
    if groups:
        regs = {}
        # 区域边界可能切过一串相连极点；在整网标好簇大小，分区时保留整串的长度。
        cluster_size = topo.pole.astype(int)
        for cluster in rep["poles"]["clusters_size_ge2"]:
            cluster_size[cluster] = len(cluster)
        adjacent = np.asarray([(f1, f2) for _, f1, f2 in edge_ratio_vals], dtype=int).reshape(-1, 2)
        vertex_edges = vertex_mean_edge(V, topo)
        for name, members in groups.items():
            members = np.asarray(members, dtype=int)
            if members.size == 0:
                continue
            fmask, vmask = _region_face_mask(topo, members)
            qmask = fmask[np.array(quad_idx, dtype=int)] if len(quad_idx) else np.zeros(0, dtype=bool)
            omask = vmask[st["cur"]] if n_occ else np.zeros(0, dtype=bool)
            local_quads = qsum(qmask) if qmask.any() else {"count": 0}
            local_quads["regular"] = qsum(qmask & reg_mask)
            regs[name] = {
                "verts": int(members.size),
                "faces": int(fmask.sum()),
                "triangles": int(((topo.face_arity == 3) & fmask).sum()),
                "ngons": int(((topo.face_arity > 4) & fmask).sum()),
                "poles": int((topo.pole & vmask).sum()),
                "max_cluster_size": int(cluster_size[members].max()),
                "quads": local_quads,
                "area_ratio_p95": _pct(ratios[fmask[adjacent].any(axis=1)], 95),
                "hf_residual_p95_deg": _pct(deg(ff["hf"][omask]), 95) if omask.any() else None,
                "hf_residual_max_deg": float(deg(ff["hf"][omask]).max()) if omask.any() else None,
                "dturn_p95_deg": _pct(deg(ff["dturn"][omask]), 95) if omask.any() else None,
                "zigzag_ratio": float(ff["zig"][omask].mean()) if omask.any() else None,
                "spacing_ratio_p95": _pct(ff["ratio"][omask], 95) if omask.any() else None,
                "mean_edge": float(vertex_edges[vmask].mean()),
            }
        rep["regions"] = regs

    rep["gates"] = evaluate_gates(rep, gates)
    rep["passed"] = all(g["pass"] for g in rep["gates"] if g["pass"] is not None)
    if return_fields:
        return rep, {"vertex": vf, "face": fdict, "paths": paths}
    return rep


def _get(rep, dotted):
    """按点分路径读取报告；带点的组名优先匹配能完整解析的最长键。"""
    pending = [(rep, dotted)]
    while pending:
        cur, rest = pending.pop()
        if not isinstance(cur, dict):
            continue
        if rest in cur:
            return cur[rest]
        # 例如 RG_arm.quads 也可能是一个组名；若其下无 sj_min，
        # 还应尝试 RG_arm 组内真实存在的 quads.sj_min。
        for i, char in enumerate(rest):
            if char == "." and rest[:i] in cur:
                pending.append((cur[rest[:i]], rest[i + 1:]))
    return None


def _is_number(x):
    return isinstance(x, (int, float, np.integer, np.floating)) and not isinstance(x, bool)


def evaluate_gates(rep, gates=None, defaults=None, only=False, *, base_gates=None):
    """按报告中的实测数值检查门槛。

    Args:
        rep: 含全局及分区度量的报告。
        gates: 显式门槛。键为报告路径，值为上限或 [比较符, 阈值]，
            比较符支持 <=、>=，阈值须为有限数。也可传 Python 二元组。
        defaults: 补充默认门槛，例如目标表面距离。
        only: 为真时只判 gates（分区复审：未施工部分暂不判），不加默认门槛。
        base_gates: 标准验收项。省略时用整模门槛，分区验收时传入对应区域的门槛。

    Returns:
        逐项结果。缺少样本时，默认项记为 n/a，显式项失败。
        已算出的非有限度量在两类门槛中均失败。
    """
    if only and not gates:
        raise ValueError("only=True needs explicit gates")
    g = {} if only else dict(DEFAULT_GATES if base_gates is None else base_gates)
    if not only:
        g.update(defaults or {})
    explicit = set(gates or ())
    if gates:
        g.update(gates)
    out = []
    for key, spec in g.items():
        if isinstance(spec, (tuple, list)):
            if len(spec) != 2:
                raise ValueError(f"Gate {key!r} expects [operator, limit], got {spec!r}")
            op, lim = spec
        else:
            op, lim = "<=", spec
        if op not in ("<=", ">="):
            raise ValueError(f"Gate {key!r}: unsupported operator {op!r}; expected <= or >=")
        if not _is_number(lim) or not math.isfinite(float(lim)):
            raise ValueError(f"Gate {key!r}: expected a finite numeric limit, got {lim!r}")
        val = _get(rep, key)
        if not _is_number(val):
            row = {"gate": key, "op": op, "limit": lim, "value": None,
                   "pass": False if key in explicit else None}
            if key in explicit:
                row["note"] = ("no value in the report: check the path / region name, and that the region "
                               "has samples for this quantity" if val is None else f"not a number ({type(val).__name__})")
            out.append(row)
            continue
        if not math.isfinite(float(val)):
            out.append({"gate": key, "op": op, "limit": lim, "value": None, "pass": False,
                        "note": f"non-finite measurement: {val}"})
            continue
        ok = val <= lim if op == "<=" else val >= lim
        out.append({"gate": key, "op": op, "limit": lim, "value": round(float(val), 4), "pass": bool(ok)})
    return out


def report_markdown(rep, title="Retopology QA report"):
    """Compact human-readable summary."""
    t = rep["topology"]
    ef = rep["edge_flow"]
    qa = rep["quads"]["all"]
    qr = rep["quads"]["regular"]
    pl = rep["poles"]
    lines = [f"# {title}", ""]
    scope = "Selected gates (partial review)" if rep.get("gate_scope") == "explicit" else "Overall gates"
    if rep.get("gate_scope") == "region":
        scope = f"Region review ({rep['review_region']})"
    lines.append(f"**{scope}: {'PASS' if rep['passed'] else 'FAIL'}**")
    if rep.get("gate_scope") == "region":
        lines.append("The Gates table lists the checks used for this region. Whole-mesh statistics provide context.")
    lines.append("")
    lines.append("## Counts")
    lines.append(f"- verts {t['verts']}, edges {t['edges']}, faces {t['faces']} "
                 f"(quads {t['quads']}, tris {t['triangles']}, ngons {t['ngons']}, quad ratio {t['quad_ratio']:.4f})")
    lines.append(f"- components {t['components']}, boundary loops {t['boundary_loops']}, Euler {t['euler_characteristic']}")
    lines.append(f"- poles {pl['count']} | interior valence {pl['valence_hist_interior']} | boundary valence {pl['valence_hist_boundary']} | max pole cluster {pl['max_cluster_size']}")
    lines.append("")
    lines.append("## Edge flow")
    lines.append(f"- paths {ef['paths']} (closed loops {ef['closed_loops']}), samples {ef['samples']}")
    f = lambda x: "n/a" if x is None else f"{x:.3f}"
    lines.append(f"- high-frequency wobble p95 {f(ef['hf_residual_p95_deg'])} deg, max {f(ef['hf_residual_max_deg'])} deg")
    lines.append(f"- curvature change p95 {f(ef['dturn_p95_deg'])} deg; zig-zag ratio {ef['zigzag_ratio']:.4f}")
    lines.append(f"- spacing ratio along paths p95 {f(ef['spacing_ratio_p95'])}")
    lines.append("")
    lines.append("## Quads")
    lines.append(f"- all: SJ min {f(qa['sj_min'])}, SJ p05 {f(qa['sj_p05'])}, angle dev p95 {f(qa['angle_dev_p95_deg'])}")
    lines.append(f"- regular: angle dev p95 {f(qr['angle_dev_p95_deg'])}, aspect p95 {f(qr['aspect_p95'])}, "
                 f"ortho |cos| p95 {f(qr['ortho_cos_p95'])}, opposite-edge angle p95 {f(qr['opp_edge_angle_p95_deg'])}")
    lines.append(f"- density: neighbour area ratio p95 {f(rep['density']['area_ratio_p95'])}")
    if "surface" in rep:
        s = rep["surface"]
        lines.append("")
        lines.append("## Surface fit (relative to mean edge length)")
        for k, v in s.items():
            if isinstance(v, dict) and "p95" in v:
                lines.append(f"- {k}: mean {v['mean']:.4f}, p95 {v['p95']:.4f}, max {v['max']:.4f}")
        for label, part in (("control", s), ("subdivided", rep.get("surface_subd") or {})):
            if "lost_clusters" not in part:
                continue
            lines.append(f"- target areas not reached ({label}): {part['lost_clusters']}")
            for c in part.get("lost_cluster_list", [])[:10]:
                peak = ", ".join(f"{x:.4g}" for x in c["peak"])
                lines.append(f"  - at ({peak}): max {c['max_dist_rel_h']:.3f} h, "
                             f"{c['vertex_count']} target vertices, area {c['area']:.4g}")
    if rep.get("details"):
        d = rep["details"]
        lines.append("")
        lines.append("## Surveyed details (whole mesh)" if rep.get("gate_scope") == "region" else "## Surveyed details")
        lines.append(f"- checked {d['checked']}, lost {d['lost']}"
                     + (f", lost after subdivision {d['subd_lost']}" if "subd_lost" in d else "")
                     + f"; dropped on purpose {len(d['dropped'])}")
        if d.get("survey_current") == 0:
            lines.append("- **missing or mismatched target signature: re-run retopo_survey.py with the same "
                         "--out and review the carried decisions**")
        if d.get("pending_items"):
            lines.append(f"- pending survey decisions in this review: {d['pending_in_scope']} "
                         f"(whole survey: {d['pending_review']})")
            for item in d["pending_items"]:
                lines.append(f"  - {item['kind']}: {item['id']} {item['name']} ({item['region'] or 'unassigned'})")
        pct = lambda x: "n/a" if x is None else f"{x:.0%}"  # noqa: E731
        if d["items"]:
            lines.append("")
            stage = rep.get("object", {}).get("mesh_mode", "control")
            lines.append("Depths are signed model units at the same deepest reference sample. "
                         f"Kept % is p{d.get('retention_quantile', 25)} across all samples.")
            lines.append("")
            lines.append(f"| id | name | region | type / method | target depth | {stage} depth | subd depth | "
                         f"kept ({stage}) | kept (subd) | needs | result |")
            lines.append("|---|---|---|---|---|---|---|---|---|---|---|")
            for i in d["items"]:
                res = "**LOST**" if i["lost"] or i.get("lost_subd") else "kept"
                depths = [i.get(k) for k in ("reference_depth", "measured_depth", "measured_depth_subd")]
                values = " | ".join("n/a" if v is None else f"{v:.4g}" for v in depths)
                lines.append(f"| {i['id']} | {i['name']} | {i.get('region', '')} | {i['type']} "
                             f"{i.get('measurement', '')} | {values} | "
                             f"{pct(i['retention'])} | {pct(i.get('retention_subd'))} | {pct(i['min_retention'])} | {res} |")
        for drop in d["dropped"]:
            label = " ".join(x for x in (str(drop.get("id", "")), drop.get("name", "")) if x)
            lines.append(f"- dropped {label}: {drop.get('reason') or '(no reason given)'}")
        if "openings_missing" in d:
            lines.append("")
            lines.append(f"### Openings: {d['openings_missing']} missing, {d.get('openings_unexpected', 0)} unexpected")
            for o in d.get("openings", []):
                c = ", ".join(f"{x:.4g}" for x in o["centroid"])
                state = (f"found (offset {o['offset']:.4g}, perimeter x{o['perimeter_ratio']:.2f})" if o["found"]
                         else "**MISSING** (closed over or moved)")
                lines.append(f"- {' '.join(x for x in (o['id'], o.get('name', '')) if x)} at ({c}), "
                             f"perimeter {o['perimeter']:.4g}: {state}")
            for drop in d.get("openings_dropped", []):
                label = " ".join(x for x in (str(drop.get("id", "")), drop.get("name", "")) if x)
                lines.append(f"- closed on purpose {label}: {drop.get('reason') or '(no reason given)'}")
            for o in d.get("unexpected_opening_list", []):
                lines.append(f"- **UNEXPECTED** opening at {o['centroid']}, {o['edge_count']} edges")
            for chain in d.get("damaged_borders", []):
                lines.append(f"- damaged boundary at {chain['centroid']}, {chain['edge_count']} edges")
    if rep.get("regions"):
        lines.append("")
        lines.append("## Regions")
        lines.append("| region | faces | tris | poles | largest touching pole cluster | SJ min | wobble p95 | zig-zag | spacing p95 | fit p95 (h) |")
        lines.append("|---|---|---|---|---|---|---|---|---|---|")
        for name, r in rep["regions"].items():
            if rep.get("gate_scope") == "region" and name != rep["review_region"]:
                continue
            q = r.get("quads", {})
            lines.append(f"| {name} | {r['faces']} | {r['triangles']} | {r['poles']} | {r.get('max_cluster_size', 'n/a')} | {f(q.get('sj_min'))} | "
                         f"{f(r['hf_residual_p95_deg'])} | {f(r['zigzag_ratio'])} | {f(r['spacing_ratio_p95'])} | "
                         f"{f(r.get('forward_vertices', {}).get('p95'))} |")
    lines.append("")
    lines.append("## Gates")
    lines.append("| gate | value | limit | result |")
    lines.append("|---|---|---|---|")
    for g in rep["gates"]:
        res = "n/a" if g["pass"] is None else ("PASS" if g["pass"] else "**FAIL**")
        if g.get("note"):
            res += f" ({g['note']})"
        lines.append(f"| {g['gate']} | {g['value']} | {g['op']} {g['limit']} | {res} |")
    return "\n".join(lines) + "\n"
