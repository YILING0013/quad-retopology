"""survey_core.py - pure numpy survey of a target surface before retopology,
and the matching coverage checks after it.  No bpy: retopo_survey.py and
retopo_metrics.py pass arrays in.

relief()
    Signed height of every vertex above a smoothed copy of the surface.  The
    smoothing is heat flow with the cotangent Laplacian (physical units, so
    the result does not depend on how densely the source is sampled), applied
    with "twicing" (residual (I-G)^2 X): large forms such as breasts,
    buttocks and limbs stay in the base, while pits (navel, dimples), bumps
    (patella, olecranon), grooves (spine, gluteal cleft) and ridges
    (clavicle) stand out.
detail_clusters()
    Connected relief areas with centre, size, depth, axis, the edge length
    needed to hold them, and core sample points (position, outward normal,
    height) for the preservation check.
boundary_loops()
    Open borders of the target (real openings, cut interfaces).
curvature_edge_length()
    Edge length that keeps the chord error under a tolerance: a chord of
    length L on curvature k sags by about L^2 k / 8, so L = sqrt(8 tol / k).
survey() / merge_survey()
    All of the above plus height bands and an estimated quad count; a re-run
    keeps the ids and decisions written into the previous survey JSON.
lost_clusters()
    Connected target areas whose distance to another mesh is large (a pit
    bridged over, a bump cut off).  Global percentiles hide these.
detail_retention() / match_openings()
    How much of each surveyed detail's depth the new surface keeps, measured
    along the detail's own normal on the same side, and which target
    openings the new mesh still has.
"""
from __future__ import annotations

import heapq
import json
import math
import re
from collections import deque

import numpy as np

DECISION_KEYS = ("name", "keep", "reason", "region", "min_retention")
DEFAULT_MIN_RETENTION = 0.5
RETENTION_QUANTILE = 25
SURVEY_VERSION = 2

# ---------------------------------------------------------------------------
# mesh helpers
# ---------------------------------------------------------------------------


def triangulate(F):
    """Fan-triangulate polygons (lists of vertex ids) into an (m, 3) array."""
    tris = [(f[0], f[k], f[k + 1]) for f in F for k in range(1, len(f) - 1)]
    return np.asarray(tris, dtype=np.int64).reshape(-1, 3)


def polygon_edges(F):
    """Unique undirected polygon edges (diagonals of the fan are not edges)."""
    pairs = [(f[i], f[(i + 1) % len(f)]) for f in F for i in range(len(f))]
    if not pairs:
        return np.zeros((0, 2), dtype=np.int64)
    e = np.sort(np.asarray(pairs, dtype=np.int64), axis=1)
    return np.unique(e, axis=0)


def triangle_edges(T):
    e = np.sort(np.vstack([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]]), axis=1)
    return np.unique(e, axis=0)


def boundary_mask(T, n):
    """Vertices on an open boundary (an edge used by exactly one triangle)."""
    e = np.sort(np.vstack([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]]), axis=1)
    u, cnt = np.unique(e, axis=0, return_counts=True)
    m = np.zeros(n, dtype=bool)
    m[u[cnt == 1].ravel()] = True
    return m


def _face_normals(V, T):
    return np.cross(V[T[:, 1]] - V[T[:, 0]], V[T[:, 2]] - V[T[:, 0]])


def vertex_areas(V, T):
    """Barycentric (one third of each triangle) area per vertex."""
    area = 0.5 * np.linalg.norm(_face_normals(V, T), axis=1)
    return np.bincount(T.ravel(), np.repeat(area / 3.0, 3), minlength=len(V))


def vertex_normals(V, T):
    n = _face_normals(V, T)
    N = np.zeros((len(V), 3))
    for c in range(3):
        for k in range(3):
            N[:, c] += np.bincount(T[:, k], n[:, c], minlength=len(V))
    return N / np.maximum(np.linalg.norm(N, axis=1, keepdims=True), 1e-30)


def mean_edge_length(V, E):
    if not len(E):
        return 0.0
    return float(np.linalg.norm(V[E[:, 1]] - V[E[:, 0]], axis=1).mean())


def _components(mask, E):
    """Connected components of the masked vertices along edges E."""
    idx = np.flatnonzero(mask)
    if not len(idx):
        return []
    parent = np.arange(len(mask))

    def find(i):
        root = i
        while parent[root] != root:
            root = parent[root]
        while parent[i] != root:
            parent[i], i = root, parent[i]
        return root

    sub = E[mask[E[:, 0]] & mask[E[:, 1]]]
    for a, b in sub:
        ra, rb = find(int(a)), find(int(b))
        if ra != rb:
            parent[max(ra, rb)] = min(ra, rb)
    roots = np.array([find(int(i)) for i in idx])
    order = np.argsort(roots, kind="stable")
    roots, idx = roots[order], idx[order]
    cuts = np.flatnonzero(np.diff(roots)) + 1
    return np.split(idx, cuts)


def _adjacency(V, E):
    """Neighbour lists with edge lengths, as plain Python lists for Dijkstra."""
    n = len(V)
    a = np.concatenate([E[:, 0], E[:, 1]])
    b = np.concatenate([E[:, 1], E[:, 0]])
    w = np.linalg.norm(V[a] - V[b], axis=1)
    order = np.argsort(a, kind="stable")
    start = np.searchsorted(a[order], np.arange(n + 1))
    return start.tolist(), b[order].tolist(), w[order].tolist()


def _dijkstra(adj, seeds, limit=math.inf, allowed=None):
    """Along-edge distances from seed vertices {vertex: start distance}."""
    start, nb, w = adj
    dist = dict(seeds)
    heap = [(d, v) for v, d in seeds.items()]
    heapq.heapify(heap)
    while heap:
        d, v = heapq.heappop(heap)
        if d > dist[v]:
            continue
        for k in range(start[v], start[v + 1]):
            u = nb[k]
            if allowed is not None and not allowed[u]:
                continue
            nd = d + w[k]
            if nd <= limit and nd < dist.get(u, math.inf):
                dist[u] = nd
                heapq.heappush(heap, (nd, u))
    return dist


def signed_volume(V, T):
    """Enclosed volume, positive when the triangles wind outward."""
    c = V.mean(axis=0)
    a, b, d = V[T[:, 0]] - c, V[T[:, 1]] - c, V[T[:, 2]] - c
    return float((a * np.cross(b, d)).sum() / 6.0)


def orientation_flip(V, T):
    """Per-vertex factor (+1 / -1) that makes vertex normals point outward.

    Only a closed component has a meaningful inside, so only a closed
    component wound inward is flipped; open sheets keep their winding."""
    n = len(V)
    flip = np.ones(n)
    border = boundary_mask(T, n)
    used = np.zeros(n, dtype=bool)
    used[T.ravel()] = True
    for idx in _components(used, triangle_edges(T)):
        if border[idx].any():
            continue
        inside = np.zeros(n, dtype=bool)
        inside[idx] = True
        if signed_volume(V, T[inside[T[:, 0]]]) < 0:
            flip[idx] = -1.0
    return flip


# ---------------------------------------------------------------------------
# heat flow and relief
# ---------------------------------------------------------------------------


def cotan_weights(V, T):
    """Unique edges (I, J) and their cotangent weights, clamped at zero so the
    Laplacian stays positive semi-definite on badly shaped triangles."""
    a, b, c = V[T[:, 0]], V[T[:, 1]], V[T[:, 2]]

    def cot(p, q, r):
        u, v = q - p, r - p
        return (u * v).sum(axis=1) / np.maximum(np.linalg.norm(np.cross(u, v), axis=1), 1e-30)

    E = np.sort(np.vstack([T[:, [1, 2]], T[:, [2, 0]], T[:, [0, 1]]]), axis=1)
    w = 0.5 * np.clip(np.concatenate([cot(a, b, c), cot(b, c, a), cot(c, a, b)]), -1e3, 1e3)
    u, inv = np.unique(E, axis=0, return_inverse=True)
    W = np.maximum(np.bincount(inv.ravel(), w, len(u)), 0.0)
    return u[:, 0], u[:, 1], W


class HeatOperator:
    """Backward-Euler heat flow: each step solves (M + dt K) X = M X0 with the
    cotangent stiffness K and lumped vertex areas M, by Jacobi-preconditioned
    conjugate gradients.  Fixed vertices (open rims) keep their values.
    Flowing for time t blurs by a Gaussian of sigma = sqrt(2 t) whatever the
    sampling density of the mesh."""

    def __init__(self, V, T, fixed=None):
        n = len(V)
        self.n = n
        self.I, self.J, self.W = cotan_weights(V, T)
        M = vertex_areas(V, T)
        self.M = np.maximum(M, 1e-12 * max(float(M.max()), 1e-30))
        self.D = np.bincount(self.I, self.W, n) + np.bincount(self.J, self.W, n)
        self.free = np.ones(n, dtype=bool) if fixed is None else ~np.asarray(fixed, dtype=bool)
        self.cg_iterations = 0

    def stiffness(self, X):
        d = (X[self.I] - X[self.J]) * self.W[:, None]
        out = np.empty_like(X)
        for c in range(X.shape[1]):
            out[:, c] = np.bincount(self.I, d[:, c], self.n) - np.bincount(self.J, d[:, c], self.n)
        return out

    def _step(self, B, dt, tol, max_iter):
        free = self.free
        A = lambda X: self.M[:, None] * X + dt * self.stiffness(X)  # noqa: E731
        fixed_part = np.where(free[:, None], 0.0, B)
        rhs = self.M[:, None] * B - dt * self.stiffness(fixed_part)
        rhs[~free] = 0.0
        precond = (self.M + dt * self.D)[:, None]
        X = np.where(free[:, None], B, 0.0)
        R = rhs - A(X)
        R[~free] = 0.0
        Z = R / precond
        P = Z.copy()
        rz = (R * Z).sum(axis=0)
        target = tol * np.maximum(np.sqrt((rhs ** 2).sum(axis=0)), 1e-300)
        for it in range(max_iter):
            if np.all(np.sqrt((R ** 2).sum(axis=0)) <= target):
                break
            AP = A(P)
            AP[~free] = 0.0
            alpha = rz / np.maximum((P * AP).sum(axis=0), 1e-300)
            X += alpha * P
            R -= alpha * AP
            Z = R / precond
            rz_new = (R * Z).sum(axis=0)
            P = Z + (rz_new / np.maximum(rz, 1e-300)) * P
            rz = rz_new
        self.cg_iterations += it
        X[~free] = B[~free]
        return X

    def smooth(self, X, t, steps=3, tol=1e-6, max_iter=3000):
        X = np.asarray(X, dtype=float)
        one_d = X.ndim == 1
        X = X[:, None] if one_d else X.copy()
        for _ in range(steps):
            X = self._step(X, t / steps, tol, max_iter)
        return X[:, 0] if one_d else X


def band_residual(X, op, t):
    """按热流尺度提取局部起伏，第二遍抵消平滑曲面的收缩。

    Args:
        X: 每行一个采样坐标。
        op: 网格的热流求解器。
        t: 每一遍热流的时间。
    Returns:
        各采样点相对低频曲面的位移向量。
    """
    # 刚体平移不改变形状。以局部原点求解，防止大世界坐标放宽相对残差阈值。
    X = X - X.mean(axis=0)
    Y = X - op.smooth(X, t)
    return Y - op.smooth(Y, t)


def flow_time(scale):
    """Heat-flow time whose blur (sigma = scale / 2) moves forms smaller than
    `scale` into the relief."""
    return scale * scale / 8.0


def relief(V, T, scale, op=None, flip=None):
    """Signed height of each vertex above the band-limited base surface.

    Returns (height, base, normals, op).  Positive = bump/ridge, negative =
    pit/groove, relative to outward vertex normals (see orientation_flip)."""
    V = np.asarray(V, dtype=float)
    fixed = boundary_mask(T, len(V))
    op = HeatOperator(V, T, fixed) if op is None else op
    R = band_residual(V, op, flow_time(scale))
    flip = orientation_flip(V, T) if flip is None else flip
    N = vertex_normals(V, T) * flip[:, None]
    height = (R * N).sum(axis=1)
    height[fixed] = 0.0
    return height, V - R, N, op


# ---------------------------------------------------------------------------
# curvature and density
# ---------------------------------------------------------------------------


def curvature(V, T):
    """Per-vertex |H| (cotan mean curvature along the normal) and K (angle
    defect).  On an open rim only the normal part of the Laplacian counts and
    K is 0: a straight cut edge of a flat patch is not curved."""
    a, b, c = V[T[:, 0]], V[T[:, 1]], V[T[:, 2]]

    def corner(p, q, r):
        u, v = q - p, r - p
        cr = np.linalg.norm(np.cross(u, v), axis=1)
        dt = (u * v).sum(axis=1)
        return np.arctan2(cr, dt), dt / np.maximum(cr, 1e-30)

    ang0, cot0 = corner(a, b, c)
    ang1, cot1 = corner(b, c, a)
    ang2, cot2 = corner(c, a, b)
    n = len(V)
    L = np.zeros((n, 3))
    for (i, j), w in (((1, 2), cot0), ((2, 0), cot1), ((0, 1), cot2)):
        w = np.clip(w, -10.0, 10.0)
        d = V[T[:, j]] - V[T[:, i]]
        for comp in range(3):
            L[:, comp] += np.bincount(T[:, i], w * d[:, comp], n) - np.bincount(T[:, j], w * d[:, comp], n)
    A = np.maximum(vertex_areas(V, T), 1e-30)
    H = np.abs((L * vertex_normals(V, T)).sum(axis=1)) / (4.0 * A)   # |Delta x . n| / 2
    angle_sum = (np.bincount(T[:, 0], ang0, n) + np.bincount(T[:, 1], ang1, n) + np.bincount(T[:, 2], ang2, n))
    K = np.where(boundary_mask(T, n), 0.0, (2 * math.pi - angle_sum) / A)
    return H, K


def curvature_edge_length(V, T, tolerance, l_min=None, l_max=None):
    """Edge length per vertex from the chord-error rule L = sqrt(8 tol / k_max)."""
    H, K = curvature(V, T)
    kmax = H + np.sqrt(np.maximum(H * H - K, 0.0))
    L = np.sqrt(8.0 * tolerance / np.maximum(kmax, 1e-12))
    if l_min is not None or l_max is not None:
        L = np.clip(L, l_min if l_min is not None else 0.0, l_max if l_max is not None else np.inf)
    return L, kmax


# ---------------------------------------------------------------------------
# details and openings
# ---------------------------------------------------------------------------


def _inscribed_width(V, idx, E, adj, strength, level):
    """Twice the largest along-surface distance from the cluster's rim inward.

    Unlike a PCA extent this stays the real width for a curved ridge or
    groove (a clavicle, a gluteal fold).  The rim is placed where `strength`
    crosses `level` on each edge leaving the cluster, so a band only one
    vertex wide still gets its width.  Returns 0 when the cluster has no rim."""
    inside = np.zeros(len(V), dtype=bool)
    inside[idx] = True
    seeds = {}
    for a, b in E[inside[E[:, 0]] ^ inside[E[:, 1]]].tolist():
        if not inside[a]:
            a, b = b, a
        sa, sb = strength[a], strength[b]
        t = (sa - level) / (sa - sb) if sa > sb else 0.5
        d = float(np.clip(t, 0.0, 1.0) * np.linalg.norm(V[b] - V[a]))
        if d < seeds.get(a, math.inf):
            seeds[a] = d
    if not seeds:
        return 0.0
    return 2.0 * max(_dijkstra(adj, seeds, allowed=inside).values())


def _spread(ids, V, c, axis, count):
    """At most `count` of the vertices `ids`, evenly spaced along `axis`."""
    if len(ids) <= count:
        return ids
    ids = ids[np.argsort((V[ids] - c) @ axis)]
    return ids[np.linspace(0, len(ids) - 1, count).round().astype(int)]


def detail_clusters(V, T, E, height, min_depth, normals=None, areas=None, min_verts=3,
                    max_points=64, coherence_min=0.5, near_border=None, halo_ratio=2.5, adj=None):
    """Group |height| >= min_depth into details, strongest first.

    A cluster whose area-weighted mean normal is short (normal coherence
    below coherence_min) wraps around itself: a finger, an ear, a whole limb
    end.  Those are flagged as protrusions and listed after surface details.
    near_border: vertices close enough to an open boundary that the relief
    there is an artefact of the fixed rim (see survey()); details touching
    them are flagged and listed last as well.  So are halos: weak clusters
    of the opposite sign right next to a detail at least halo_ratio times
    deeper, which the band-pass filter leaves around strong pits and bumps.

    Each detail keeps up to max_points core samples (|height| >= half its
    depth, spread along its axis: points, outward normals, heights) and as
    many rim samples (the ring of vertices just outside the cluster)."""
    V = np.asarray(V, dtype=float)
    areas = vertex_areas(V, T) if areas is None else areas
    normals = vertex_normals(V, T) if normals is None else normals
    adj = _adjacency(V, E) if adj is None else adj
    e = mean_edge_length(V, E)
    border = boundary_mask(T, len(V)) if near_border is None else near_border
    out = []
    for sign in (-1.0, 1.0):
        mask = (height * sign) >= min_depth
        for idx in _components(mask, E):
            if len(idx) < min_verts:
                continue
            hv = height[idx]
            a = areas[idx]
            w = a * np.abs(hv)
            peak = int(idx[np.argmax(np.abs(hv))])
            depth = float(height[peak])
            centroid = (V[idx] * w[:, None]).sum(0) / max(w.sum(), 1e-30)
            c = (V[idx] * a[:, None]).sum(0) / max(a.sum(), 1e-30)
            X = V[idx] - c
            C = (X * a[:, None]).T @ X / max(a.sum(), 1e-30)
            lam, vec = np.linalg.eigh(C)
            width = _inscribed_width(V, idx, E, adj, height * sign, min_depth)
            if width <= 0:            # 整块都超过阈值（没有边缘），退回主轴估计
                width = 4.0 * math.sqrt(max(lam[1], 0.0))
            width = max(width, e)
            # 带状区的弧长 = 面积 / 宽；圆盘的面积 / 宽² 约 0.8。
            length = max(float(a.sum()) / width, width)
            if length / width >= 2.5:
                kind = "groove" if sign < 0 else "ridge"
                hint = width / 4.0
            else:
                kind = "pit" if sign < 0 else "bump"
                hint = width / 3.0
            # 沿主轴分散布置截面测点，使长骨脊的两端都参与验收；保留簇外一圈，供复核细节边缘。
            core = _spread(idx[np.abs(hv) >= 0.5 * abs(depth)], V, c, vec[:, 2], max_points)
            inside = np.zeros(len(V), dtype=bool)
            inside[idx] = True
            cross = E[inside[E[:, 0]] ^ inside[E[:, 1]]]
            rim = np.unique(np.where(inside[cross[:, 0]], cross[:, 1], cross[:, 0]))
            # 非流形交界处相邻面的法线可能恰好抵消。这些点无法确定同侧，不能写进坑缘采样。
            valid_rim = np.linalg.norm(normals[rim], axis=1) >= 1e-12
            omitted_rim = int((~valid_rim).sum())
            rim = _spread(rim[valid_rim], V, c, vec[:, 2], max_points)
            coherence = float(np.linalg.norm((normals[idx] * a[:, None]).sum(0)) / max(a.sum(), 1e-30))
            out.append({
                "type": kind,
                "sign": int(sign),
                "centroid": centroid.tolist(),
                "peak": V[peak].tolist(),
                "normal": normals[peak].tolist(),
                "depth": depth,
                "length": float(length),
                "width": float(width),
                "axis": vec[:, 2].tolist(),
                "area": float(a.sum()),
                "vertex_count": int(len(idx)),
                "edge_hint": float(hint),
                "near_boundary": bool(border[idx].any()),
                "normal_coherence": coherence,
                "protrusion": bool(coherence < coherence_min),
                "score": float(abs(depth) * math.sqrt(max(a.sum(), 0.0))),
                "points": V[core].tolist(),
                "normals": normals[core].tolist(),
                "heights": height[core].tolist(),
                "rim_points": V[rim].tolist(),
                "rim_normals": normals[rim].tolist(),
                "rim_samples_without_direction": omitted_rim,
                "vertex_ids": idx.tolist(),
            })
    # 带通滤波在强凹坑外会留下一圈反号的浅“光环”（凸起旁亦然）：标出，不当作独立细节。
    for d in out:
        ids = np.asarray(d["vertex_ids"])
        d["halo"] = any(
            o["sign"] != d["sign"] and abs(o["depth"]) >= halo_ratio * abs(d["depth"])
            and np.linalg.norm(V[ids] - np.asarray(o["peak"]), axis=1).min() <= d["width"] + o["width"]
            for o in out)
    # 指趾、耳朵这类整块突出的形体、开口附近和光环里的伪起伏排在后面，避免淹没肚脐、骨脊等表面细节。
    out.sort(key=lambda d: (d["protrusion"] or d["near_boundary"] or d["halo"], -d["score"]))
    return out


def boundary_loops(V, faces):
    """按无向边界的连通分量统计周长与中心，区分整圈与损坏边链。

    Args:
        V, faces: 世界顶点及面的有序顶点索引。优先传入原多边面，避免把剖分对角线算作拓扑边。
    Returns:
        按周长排序的边界分量。只有每个点恰接两条边的简单环才是开口。
    """
    if isinstance(faces, np.ndarray) and faces.ndim == 2:
        he = np.stack((faces, np.roll(faces, -1, axis=1)), axis=-1).reshape(-1, 2)
    else:
        he = np.asarray([(face[i - 1], v) for face in faces for i, v in enumerate(face)],
                        dtype=np.int64).reshape(-1, 2)
    edges, counts = np.unique(np.sort(he, axis=1), axis=0, return_counts=True)
    border = edges[counts == 1]
    neighbors = {}
    for a, b in border.tolist():
        neighbors.setdefault(a, []).append(b)
        neighbors.setdefault(b, []).append(a)
    seen, loops = set(), []
    for start in neighbors:
        if start in seen:
            continue
        stack, component = [start], []
        seen.add(start)
        closed = True
        while stack:
            a = stack.pop()
            closed = closed and len(neighbors[a]) == 2
            for b in neighbors[a]:
                if a <= b:
                    component.append((a, b))
                if b not in seen:
                    stack.append(b)
                    seen.add(b)
        a, b = np.asarray(component).T
        lengths = np.linalg.norm(V[a] - V[b], axis=1)
        perimeter = float(lengths.sum())
        mid = 0.5 * (V[a] + V[b])
        centroid = np.average(mid, axis=0, weights=lengths) if perimeter else mid.mean(axis=0)
        loops.append({"centroid": centroid.tolist(), "perimeter": perimeter, "edge_count": len(a),
                      "closed": bool(closed and len(a) >= 3 and perimeter > 0)})
    loops.sort(key=lambda o: -o["perimeter"])
    return loops


def survey(V, F, *, T=None, E=None, scale=None, min_depth=None, tolerance=None, up=2,
           bands=10, max_details=200):
    """Survey a target surface.

    Defaults scale with the height along `up`: scale 4 %, min_depth 0.15 %,
    tolerance (chord error) 0.05 %.  Returns (report, fields); fields holds
    per-vertex arrays (height, edge_length, base, kmax) for rendering, and
    each detail keeps its vertex_ids for highlighting (drop them before
    saving)."""
    V = np.asarray(V, dtype=float)
    if not np.isfinite(V).all():
        raise ValueError("target has non-finite coordinates")
    T = triangulate(F) if T is None else np.asarray(T, dtype=np.int64)
    E = polygon_edges(F) if E is None else np.asarray(E, dtype=np.int64)
    if not len(T):
        raise ValueError("target has no faces")
    lo, hi = V.min(0), V.max(0)
    height_extent = float(hi[up] - lo[up])
    if height_extent <= 0:
        height_extent = float(np.linalg.norm(hi - lo))
    scale = 0.04 * height_extent if scale is None else float(scale)
    min_depth = 0.0015 * height_extent if min_depth is None else float(min_depth)
    tolerance = 0.0005 * height_extent if tolerance is None else float(tolerance)
    if min(scale, min_depth, tolerance) <= 0:
        raise ValueError("scale, min_depth and tolerance must be positive")

    border = boundary_mask(T, len(V))
    op = HeatOperator(V, T, border)
    flip = orientation_flip(V, T)
    h, base, N, _ = relief(V, T, scale, op=op, flip=flip)
    areas = vertex_areas(V, T)
    adj = _adjacency(V, E)
    rim = np.zeros(len(V), dtype=bool)
    if border.any():
        rim[list(_dijkstra(adj, {int(v): 0.0 for v in np.flatnonzero(border)}, limit=scale))] = True
    details = detail_clusters(V, T, E, h, min_depth, normals=N, areas=areas, near_border=rim, adj=adj)
    omitted = max(len(details) - max_details, 0)
    details = details[:max_details]
    for i, d in enumerate(details, 1):
        d["id"] = f"D{i:02d}"
        d.update({"name": "", "keep": True, "reason": ""})
    borders = boundary_loops(V, F)
    openings = [b for b in borders if b["closed"]]
    for i, o in enumerate(openings, 1):
        o.update({"id": f"O{i:02d}", "name": "", "keep": True, "reason": ""})

    e = mean_edge_length(V, E)
    # 曲率取自轻度去噪的目标（约 4 条边的尺度）：雕刻噪点不抬高面数，手指这类细长形体也不被压扁。
    light = V - band_residual(V, op, flow_time(4.0 * e))
    chord_length, kmax = curvature_edge_length(light, T, tolerance)
    max_edge = 0.1 * height_extent
    Lgt = np.minimum(chord_length, max_edge)
    # 源采样不足时仍要报告容差所需的边长，另列按源平均边长限制密度的代价。
    source_length = np.maximum(Lgt, e)
    est = float((areas / np.maximum(Lgt, 1e-30) ** 2).sum())
    z = V[:, up]
    edges_b = np.linspace(lo[up], hi[up], bands + 1)
    band_rows = []
    for b in range(bands):
        sel = (z >= edges_b[b]) & ((z < edges_b[b + 1]) if b < bands - 1 else (z <= edges_b[b + 1]))
        if not sel.any():
            continue
        Lb = Lgt[sel]
        band_rows.append({
            "from": float(edges_b[b]), "to": float(edges_b[b + 1]),
            "area": float(areas[sel].sum()),
            "edge_p10": float(np.percentile(Lb, 10)), "edge_p50": float(np.percentile(Lb, 50)),
            "edge_p90": float(np.percentile(Lb, 90)),
            "estimated_quads": float((areas[sel] / Lb ** 2).sum()),
            "details": [],
        })
    report = {
        "survey_version": SURVEY_VERSION,
        "units": "model units (world space of the evaluated target)",
        "up_axis": "XYZ"[up],
        "height": height_extent,
        "params": {"scale": scale, "min_depth": min_depth, "tolerance": tolerance, "mean_edge": e,
                   "flow_time": flow_time(scale), "cg_iterations": op.cg_iterations,
                   "normals_flipped": bool((flip < 0).any())},
        "source": {"vertices": int(len(V)), "faces": int(len(F)), "triangles": int(len(T)),
                   "area": float(areas.sum())},
        "density": {
            "edge_p10": float(np.percentile(Lgt, 10)), "edge_p50": float(np.percentile(Lgt, 50)),
            "edge_p90": float(np.percentile(Lgt, 90)),
            "estimated_quads": est,
            "chord_edge_p50": float(np.median(chord_length)),
            "source_limited": {
                "source_mean_edge": e, "max_edge": max_edge, "floor_exceeds_max": bool(e > max_edge),
                "edge_p50": float(np.median(source_length)),
                "estimated_quads": float((areas / np.maximum(source_length, 1e-30) ** 2).sum()),
                "area_above_tolerance": float(areas[source_length > chord_length].sum()),
            },
            "note": "edge percentiles and estimated_quads use the chord tolerance with a maximum edge; "
                    "source_limited shows what happens if edges must also stay at least as long as the source mean",
        },
        "bands": band_rows,
        "details": details,
        "details_omitted": omitted,
        "openings": openings,
        "damaged_borders": [b for b in borders if not b["closed"]],
    }
    band_details(report)
    return report, {"height": h, "edge_length": Lgt, "base": base, "kmax": kmax}


def band_details(report):
    """List detail ids under the height band holding their peak."""
    up = "XYZ".index(report["up_axis"])
    for b in report["bands"]:
        b["details"] = [d["id"] for d in report["details"]
                        if d.get("peak") is not None and b["from"] <= d["peak"][up] <= b["to"]]


def _has_decision(item):
    return bool(item.get("name") or item.get("keep") is False or item.get("reason")
                or item.get("region") or "min_retention" in item)


def _merge_items(old_items, new_items, pending, prefix, key, mean_edge, generated, same_surface, motion):
    def number(i):
        m = re.fullmatch(prefix + r"(\d+)", str(i))
        return int(m.group(1)) if m else 0

    active_ids = {o["id"] for o in old_items if o.get("id")}
    # 人工已复核的条目可按原 id 放回活动清单；不能再用待复核副本覆盖它。
    pending = [o for o in pending if not o.get("id") or o["id"] not in active_ids]
    next_id = max((number(d.get("id")) for d in old_items + pending), default=0) + 1
    auto, manual, gone = [], [], []
    for previous, was_pending in [(o, False) for o in old_items] + [(o, True) for o in pending]:
        o = dict(previous)
        if not o.get("id"):
            o["id"] = f"{prefix}{next_id:02d}"
            next_id += 1
        is_manual = o.get("manual", False) if was_pending else not generated(o)
        if is_manual and (was_pending or not same_surface and motion is None):
            o["manual"] = True
            gone.append(o)
            continue
        if motion is not None:
            # 采样点随目标一起刚体移动，方向只有旋转分量；深度、宽度及周长不变。
            position_keys = ("points", "rim_points", "peak", "centroid") if is_manual else (key,)
            for k in position_keys:
                if o.get(k) is not None and np.asarray(o[k]).size:
                    o[k] = (np.asarray(o[k]) @ motion[:3, :3].T + motion[:3, 3]).tolist()
            if is_manual:
                for k in ("normal", "normals", "rim_normals", "axis"):
                    if o.get(k) is not None and np.asarray(o[k]).size:
                        o[k] = (np.asarray(o[k]) @ motion[:3, :3].T).tolist()
        (manual if is_manual else auto).append(o)
    pairs = {}  # 新条目下标 -> 旧条目下标
    if key == "centroid":
        # 使用与开口验收一致的一对一匹配；历史破链、无周长或未知闭合性的存档不能替新孔做决定。
        eligible = [j for j, o in enumerate(auto) if o.get("closed") is True and o.get(key)
                    and o.get("perimeter", 0) > 0]
        for j, row in zip(eligible, match_openings([auto[j] for j in eligible], new_items)):
            if row["found"]:
                pairs[row["matched_index"]] = j
    else:
        signs = {"pit": -1, "groove": -1, "ridge": 1, "bump": 1}
        available = set(range(len(auto)))
        for i, d in enumerate(new_items):
            candidates = []
            for j in available:
                o = auto[j]
                if o.get(key) is None or o.get("sign", signs.get(o.get("type"))) != d.get("sign"):
                    continue
                dist = math.dist(o[key], d[key])
                if dist <= max(0.5 * max(o.get("width", 0.0), d.get("width", 0.0)), 2.0 * mean_edge):
                    candidates.append((dist, j))
            if candidates:
                _, j = min(candidates)
                pairs[i] = j
                available.remove(j)
    for i, d in enumerate(new_items):
        if i not in pairs:
            d["id"] = f"{prefix}{next_id:02d}"
            next_id += 1
            continue
        o = auto[pairs[i]]
        d["id"] = o["id"]
        for k in DECISION_KEYS:
            if k in o:
                d[k] = o[k]
    used = set(pairs.values())
    for j, o in enumerate(auto):
        if j not in used and _has_decision(o):
            gone.append({k: o[k] for k in ("id", "type", "sign", "width", "perimeter", "closed", key, *DECISION_KEYS) if k in o})
    return new_items + manual, {"matched": len(pairs), "new": len(new_items) - len(pairs),
                                "manual_kept": len(manual), "previous_unmatched": gone}


def merge_survey(old, new):
    """按同号起伏的峰位和开口中心迁移编号、人工处置及之前未匹配的记录。

    Args:
        old: 上次测绘与人工复核留下的清单。
        new: 同一目标的新测绘清单，原地更新。
    Returns:
        合并后的新清单。刚体运动时同步人工采样；几何已变的人工项等待重新定位。
    """
    e = new["params"]["mean_edge"]
    same_surface = bool(old.get("target_signature") and old["target_signature"] == new.get("target_signature"))
    motion = None
    if not same_surface and old.get("target_local_signature") and old["target_local_signature"] == new.get("target_local_signature"):
        old_frame = np.asarray(old["target_frame"], dtype=float)
        if np.linalg.matrix_rank(old_frame[:3, :3]) == 3:
            transform = np.asarray(new["target_frame"]) @ np.linalg.inv(old_frame)
            rotation = transform[:3, :3]
            if np.allclose(rotation.T @ rotation, np.eye(3), atol=1e-6, rtol=1e-6) and np.linalg.det(rotation) > 0:
                motion = transform
    prior = old.get("merged_from_previous", {})
    summary = {}
    new["details"], summary["details"] = _merge_items(
        old.get("details", []), new["details"], prior.get("details", {}).get("previous_unmatched", []), "D", "peak", e,
        generated=lambda d: "score" in d, same_surface=same_surface, motion=motion)
    new["openings"], summary["openings"] = _merge_items(
        old.get("openings", []), new["openings"], prior.get("openings", {}).get("previous_unmatched", []), "O", "centroid", e,
        generated=lambda d: "edge_count" in d or d.get("closed") is False, same_surface=same_surface, motion=motion)
    new["merged_from_previous"] = summary
    band_details(new)
    return new


# ---------------------------------------------------------------------------
# coverage checks after retopology
# ---------------------------------------------------------------------------


def lost_clusters(V, T, dist, threshold, report_above, areas=None, min_verts=3, limit=20):
    """Connected areas of mesh (V, T) whose distance `dist` to another mesh
    exceeds `threshold`; clusters whose peak exceeds `report_above` count."""
    dist = np.asarray(dist, dtype=float)
    dist = np.where(np.isfinite(dist), dist, np.inf)
    areas = vertex_areas(V, T) if areas is None else areas
    E = triangle_edges(T)
    out = []
    for idx in _components(dist > threshold, E):
        if len(idx) < min_verts:
            continue
        peak = int(idx[np.argmax(dist[idx])])
        if dist[peak] <= report_above:
            continue
        a = areas[idx]
        out.append({
            "peak": V[peak].tolist(),
            "centroid": ((V[idx] * a[:, None]).sum(0) / max(a.sum(), 1e-30)).tolist(),
            "max_dist": float(dist[peak]),
            "vertex_count": int(len(idx)),
            "area": float(a.sum()),
        })
    out.sort(key=lambda c: -c["max_dist"] * math.sqrt(c["area"]))
    return out[:limit], len(out)


def _vec3_list(value, label):
    arr = np.asarray(value, dtype=float)
    if arr.ndim != 2 or arr.shape[1:] != (3,) or not len(arr) or not np.isfinite(arr).all():
        raise ValueError(f"{label} needs a non-empty list of 3D points")
    return arr


def _detail_samples(d, label):
    """Normalise one kept detail: points, unit outward normals, heights."""
    pts = _vec3_list(d.get("points", []), f"{label} 'points'")
    depth = d.get("depth")
    if not isinstance(depth, (int, float)) or isinstance(depth, bool) or not math.isfinite(depth) or depth == 0:
        raise ValueError(f"{label} needs a non-zero 'depth' (negative for a pit or groove)")
    if d.get("normals") is not None:
        nrm = _vec3_list(d["normals"], f"{label} 'normals'")
    elif d.get("normal") is not None:
        nrm = np.repeat(_vec3_list([d["normal"]], f"{label} 'normal'"), len(pts), axis=0)
    else:
        raise ValueError(f"{label} needs an outward 'normal' (or per-point 'normals')")
    length = np.linalg.norm(nrm, axis=1)
    if len(nrm) != len(pts) or (length < 1e-12).any():
        raise ValueError(f"{label}: 'normals' must be non-zero and match 'points'")
    hts = np.asarray(d["heights"], dtype=float) if d.get("heights") is not None else np.full(len(pts), float(depth))
    if hts.shape != (len(pts),) or not np.isfinite(hts).all() or (hts == 0).any() or (np.sign(hts) != np.sign(depth)).any():
        raise ValueError(f"{label}: 'heights' must be non-zero, match 'points' and share the sign of 'depth'")
    min_ret = d.get("min_retention", DEFAULT_MIN_RETENTION)
    if not isinstance(min_ret, (int, float)) or isinstance(min_ret, bool) or not 0 < min_ret <= 1.5:
        raise ValueError(f"{label}: 'min_retention' must be a number in (0, 1.5]")
    rim = np.zeros((0, 3))
    rim_n = np.zeros((0, 3))
    if d.get("rim_points"):
        rim = _vec3_list(d["rim_points"], f"{label} 'rim_points'")
        if d.get("rim_normals") is not None:
            rim_n = _vec3_list(d["rim_normals"], f"{label} 'rim_normals'")
        else:
            rim_n = np.repeat(nrm.mean(axis=0, keepdims=True), len(rim), axis=0)
        rl = np.linalg.norm(rim_n, axis=1)
        if len(rim_n) != len(rim) or (rl < 1e-12).any():
            raise ValueError(f"{label}: 'rim_normals' must be non-zero and match 'rim_points'")
        rim_n = rim_n / rl[:, None]
    peak = d.get("peak") or pts[int(np.argmax(np.abs(hts)))].tolist()
    width = d.get("width")
    if width is not None and (not isinstance(width, (int, float)) or isinstance(width, bool)
                              or not math.isfinite(width) or width <= 0):
        raise ValueError(f"{label}: 'width' must be a positive finite span")
    axis = np.asarray(d.get("axis", [1.0, 0.0, 0.0]), dtype=float)
    if axis.shape != (3,) or not np.isfinite(axis).all() or np.linalg.norm(axis) < 1e-12:
        raise ValueError(f"{label}: 'axis' must be a non-zero direction")
    return {"id": str(d.get("id", label)), "name": d.get("name", ""), "type": d.get("type", "manual"),
            "region": d.get("region", ""), "peak": list(peak), "depth": float(depth),
            "points": pts, "normals": nrm / length[:, None], "heights": hts,
            "rim_points": rim, "rim_normals": rim_n, "min_retention": float(min_ret),
            "width": width, "axis": axis / np.linalg.norm(axis)}


def load_details(path, *, data=None):
    """读取并验证任务书所用的细节与开口，供写入前检查和最终验收复用。

    Args:
        path: 测绘 JSON 路径，也用于指出错误条目的位置。
        data: 可选的内存报告，给出时直接验证。
    Returns:
        原始报告、保留与放弃的细节，以及对应的开口清单。
    """
    if data is None:
        with open(path, encoding="utf-8") as fh:
            data = json.load(fh)
    items = data.get("details") if isinstance(data, dict) else None
    if not isinstance(items, list):
        raise ValueError(f"{path}: expected a survey JSON with a 'details' list")
    if data.get("survey_version") != SURVEY_VERSION or not isinstance(data.get("openings"), list):
        raise ValueError(f"{path}: survey format or opening inventory is incomplete; "
                         "re-run retopo_survey.py with the same --out to migrate your decisions")
    out = {"data": data, "kept": [], "dropped": [], "openings": [], "openings_dropped": []}
    for i, d in enumerate(items):
        if not isinstance(d, dict):
            raise ValueError(f"{path}: detail #{i} is not an object")
        if d.get("keep", True) is False:
            out["dropped"].append({"id": d.get("id", f"#{i}"), "name": d.get("name", ""), "reason": d.get("reason", "")})
            continue
        out["kept"].append(_detail_samples(d, f"{path}: detail {d.get('id', i)}"))
    for i, o in enumerate(data["openings"]):
        label = f"{path}: opening {o.get('id', i) if isinstance(o, dict) else i}"
        if not isinstance(o, dict):
            raise ValueError(f"{label} is not an object")
        if o.get("keep", True) is False:
            out["openings_dropped"].append({"id": o.get("id", f"#{i}"), "name": o.get("name", ""),
                                            "reason": o.get("reason", "")})
            continue
        centroid = _vec3_list([o.get("centroid")], f"{label} 'centroid'")[0]
        perimeter = o.get("perimeter")
        if (isinstance(perimeter, bool) or not isinstance(perimeter, (int, float))
                or not math.isfinite(perimeter) or perimeter <= 0):
            raise ValueError(f"{label} needs a positive 'perimeter'")
        if o.get("closed") is False:
            raise ValueError(f"{label}: an open chain is not a closed opening; re-run the survey")
        out["openings"].append({"id": str(o.get("id", label)), "name": o.get("name", ""),
                                "centroid": centroid.tolist(), "perimeter": float(perimeter)})
    return out


def detail_retention(details, measured_depths, quantile=RETENTION_QUANTILE):
    """用相同截面各自的成品深度除以目标深度，按分位数评价整段细节。

    Args:
        details: 已准备好的细节与各截面的基准深度。
        measured_depths: 同一阶段按各条目原截面复测的深度。
        quantile: 保留率分位数；低分位能反映长沟中局部丢失的形状。

    Returns:
        保留率、目标最深有效截面的原始与成品深度，以及缺测数量和验收结论。
    """
    items = []
    for d, measured in zip(details, measured_depths, strict=True):
        measured = np.asarray(measured, dtype=float)
        reference = d["reference_depths"]
        valid = np.isfinite(measured)
        ratio = np.where(valid, measured / reference, 0.0)
        retention = float(np.percentile(ratio, quantile)) if ratio.size else 0.0
        min_ret = d.get("min_retention", DEFAULT_MIN_RETENTION)
        deepest = int(np.argmax(np.abs(reference))) if len(reference) else None
        items.append({"id": d["id"], "name": d.get("name", ""), "type": d.get("type", ""),
                      "region": d.get("region", ""), "peak": d.get("peak"), "depth": float(d["depth"]),
                      "measurement": d["measurement"], "reference_depth": None if deepest is None else float(reference[deepest]),
                      "measured_depth": float(measured[deepest]) if deepest is not None and valid[deepest] else None,
                      "retention": retention, "min_retention": min_ret, "samples": int(ratio.size),
                      "not_found": int((~valid).sum()), "lost": bool(retention < min_ret)})
        if deepest is None:
            items[-1]["measurement_note"] = "No measurable same-side target section. Review its samples and width."
        elif "section_points" in d:
            # 保留产生绝对深度值的三处世界坐标和共同方向，便于在建模软件里独立量回。
            start = 3 * deepest
            items[-1]["reference_section"] = {"points": d["section_points"][start:start + 3].tolist(),
                                              "normal": d["section_normals"][start].tolist()}
    return items


def match_openings(openings, loops, max_offset=0.15, perimeter_range=(0.5, 2.0)):
    """按位置和周长一对一配对预期开口与成品的闭合边界。

    Args:
        openings, loops: 任务书要求的开口和成品的边界分量。
        max_offset, perimeter_range: 相对周长允许的中心偏差和周长比范围。
    Returns:
        每个预期开口的匹配结果及成品索引，用于在反向检查中定位多出的洞。
    """
    candidates = []
    for o in openings:
        eligible = []
        for j, loop in enumerate(loops):
            if not loop["closed"] or not loop["perimeter"]:
                continue
            dist = math.dist(o["centroid"], loop["centroid"])
            ratio = loop["perimeter"] / o["perimeter"]
            if dist <= max_offset * o["perimeter"] and perimeter_range[0] <= ratio <= perimeter_range[1]:
                eligible.append((dist / o["perimeter"] + abs(math.log(ratio)), j))
        candidates.append([j for _, j in sorted(eligible)])

    # 同一个成品边界有时能配多个接口。沿已有配对找增广路，避免先处理的接口占走另一个接口的唯一候选。
    owners = {}
    matched = [None] * len(openings)
    for start in sorted(range(len(openings)), key=lambda i: (len(candidates[i]), str(openings[i]["id"]))):
        queue = deque([start])
        reached_from = {}
        free = None
        while queue and free is None:
            i = queue.popleft()
            for j in candidates[i]:
                if j in reached_from:
                    continue
                reached_from[j] = i
                if j not in owners:
                    free = j
                    break
                queue.append(owners[j])
        while free is not None:
            i = reached_from[free]
            owners[free] = i
            previous = matched[i]
            matched[i] = free
            free = previous

    out = []
    for o, j in zip(openings, matched):
        out.append({"id": o["id"], "name": o.get("name", ""), "centroid": o["centroid"],
                    "perimeter": o["perimeter"], "found": j is not None, "matched_index": j,
                    "offset": None if j is None else math.dist(o["centroid"], loops[j]["centroid"]),
                    "perimeter_ratio": None if j is None else loops[j]["perimeter"] / o["perimeter"]})
    return out
