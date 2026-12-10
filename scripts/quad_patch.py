"""quad_patch.py - topology-first quad layout construction (pure numpy).

Build the connectivity from a *planned* layout of corners, boundary curves and
patches, instead of generating loose quads and stitching them afterwards.
Positions produced here are Coons blends of the boundary curves; project them
onto the target afterwards (blender_io.SurfaceProjector) and then run the
optimizer.

Main pieces
-----------
resample_polyline(points, n_seg, closed=False, sizing=None)
    arc-length (or sizing-graded) resampling of a dense polyline.
check_patch(side_counts)
    feasibility / parity diagnosis for an n-sided patch before building it.
transition_patch_uv(m_bottom, m_top, rows)
    parametric quad pattern that reduces the edge count from m_bottom to
    m_top (difference must be even) with *spread-out* 3->1 units, one row band.
ngon_spokes(side_counts)
    spoke counts for filling a 3/5/n-sided patch with one centre pole.
QuadLayout
    corners -> curves -> patches, shared boundaries welded by construction.

Canonical 4-sided patch frame (s to the right, t up, faces CCW):

    P01 ---- top ----> P11
     ^                  ^
    left              right
     |                  |
    P00 --- bottom ---> P10
"""
from __future__ import annotations

import math

import numpy as np


# --------------------------------------------------------------------------
# polylines
# --------------------------------------------------------------------------
def resample_polyline(points, n_seg, closed=False, sizing=None):
    """Return n_seg+1 points (n_seg if closed) spaced evenly by arc length.

    sizing: optional callable s->relative target edge length (s in [0,1]) for a
    graded distribution (density transition along a curve).
    """
    P = np.asarray(points, dtype=float)
    if closed:
        P = np.vstack([P, P[:1]])
    seg = np.linalg.norm(np.diff(P, axis=0), axis=1)
    cum = np.concatenate([[0.0], np.cumsum(seg)])
    total = cum[-1]
    if total <= 0:
        raise ValueError("degenerate polyline")
    if sizing is None:
        targets = np.linspace(0.0, total, n_seg + 1)
    else:
        xs = np.linspace(0, 1, 512)
        dens = 1.0 / np.maximum(np.array([sizing(x) for x in xs]), 1e-9)
        cdf = np.concatenate([[0.0], np.cumsum(0.5 * (dens[1:] + dens[:-1]) * np.diff(xs))])
        cdf /= cdf[-1]
        targets = np.interp(np.linspace(0, 1, n_seg + 1), cdf, xs) * total
    out = np.empty((n_seg + 1, 3))
    for d in range(3):
        out[:, d] = np.interp(targets, cum, P[:, d])
    return out[:-1] if closed else out


def _eval_index_param(points, s):
    """Piecewise-linear evaluation of a polyline at s in [0,1] by *index*."""
    P = np.asarray(points, dtype=float)
    m = len(P) - 1
    x = np.clip(np.asarray(s, dtype=float) * m, 0, m)
    i = np.minimum(np.floor(x).astype(int), m - 1) if m > 0 else np.zeros_like(x, dtype=int)
    f = (x - i)[..., None]
    if m == 0:
        return np.repeat(P[:1], np.size(s), axis=0)
    return (1 - f) * P[i] + f * P[i + 1]


def coons(bottom, right, top, left, uv):
    """Index-parameterised Coons map of uv (k,2) into the patch bounded by the
    four polylines (canonical frame).  Boundary vertices are reproduced exactly."""
    uv = np.asarray(uv, dtype=float)
    s, t = uv[:, 0], uv[:, 1]
    B = _eval_index_param(bottom, s)
    T = _eval_index_param(top, s)
    L = _eval_index_param(left, t)
    R = _eval_index_param(right, t)
    P00, P10 = np.asarray(bottom[0]), np.asarray(bottom[-1])
    P01, P11 = np.asarray(top[0]), np.asarray(top[-1])
    s_, t_ = s[:, None], t[:, None]
    return ((1 - t_) * B + t_ * T + (1 - s_) * L + s_ * R
            - ((1 - s_) * (1 - t_) * P00 + s_ * (1 - t_) * P10 + (1 - s_) * t_ * P01 + s_ * t_ * P11))


# --------------------------------------------------------------------------
# feasibility
# --------------------------------------------------------------------------
def check_patch(side_counts):
    """Diagnose whether an n-sided patch with these edge counts can be filled
    with quads, and with which pattern.  Returns dict(ok, pattern, notes)."""
    c = [int(x) for x in side_counts]
    n = len(c)
    total = sum(c)
    notes = []
    if total % 2:
        return {"ok": False, "pattern": None,
                "notes": [f"boundary edge total {total} is odd: no all-quad fill exists "
                          "(4F = 2E_int + E_boundary). Change one side's count by 1, or move "
                          "the odd edge into a neighbouring patch."]}
    if n == 4:
        b, r, t, l = c
        if b == t and l == r:
            return {"ok": True, "pattern": "grid", "notes": ["regular grid, no poles"]}
        for pair, other, pat, axis in (((b, t), (l, r), "transition_t", "t"),
                                       ((l, r), (b, t), "transition_s", "s")):
            if other[0] == other[1] and (pair[0] - pair[1]) % 2 == 0 and pair[0] != pair[1]:
                k = abs(pair[0] - pair[1]) // 2
                ok = _units_fit(min(pair), k)
                rows = other[0]
                msg = [f"{k} spread 3->1 unit(s) along {axis} (each: 2 valence-3 + 2 valence-5 poles)"]
                if not ok:
                    msg.append("too steep for one band: split into two transition bands")
                if rows < 2:
                    msg.append("only 1 row across the transition: widen the zone to >= 2 rows "
                               "so the change is spread out and the band can be aligned")
                return {"ok": ok, "pattern": pat, "notes": msg}
        notes.append("both opposite pairs differ: split the patch with an inner curve into a grid "
                     "part and a transition part, or re-route a loop (3/5 pole pair) so one pair matches")
        if (b - t) % 2 and (l - r) % 2:
            notes.append("both differences are odd: a loop must turn the corner inside this patch "
                         "(loop redirection with one valence-3 and one valence-5 pole)")
        return {"ok": False, "pattern": "split", "notes": notes}
    sp = ngon_spokes(c)
    if sp is not None:
        return {"ok": True, "pattern": f"{n}-sided centre pole (valence {n})",
                "notes": [f"spoke edge counts {sp}"]}
    return {"ok": False, "pattern": "split",
            "notes": [f"no single-pole fill for counts {c}; split the {n}-sided region into 4-sided "
                      "patches along planned loops (prefer poles where the flow really branches)"]}


def ngon_spokes(side_counts):
    """Spokes s_i so that side_i = s_{i-1} + s_{i+1} (centre-pole fill).
    Returns list of ints >= 1 or None."""
    c = np.asarray(side_counts, dtype=float)
    n = len(c)
    if n < 3:
        return None
    A = np.zeros((n, n))
    for i in range(n):
        A[i, (i - 1) % n] += 1
        A[i, (i + 1) % n] += 1
    s, *_ = np.linalg.lstsq(A, c, rcond=None)
    si = np.rint(s).astype(int)
    if np.all(A @ si == c) and np.all(si >= 1):
        return [int(x) for x in si]
    return None


# --------------------------------------------------------------------------
# parametric patterns (uv in the canonical frame)
# --------------------------------------------------------------------------
def _units_fit(m_top, k):
    """k 3->1 units fit into one band without touching (touching units would
    share a top vertex and create a valence-6 pole)."""
    return k == 0 or m_top >= 2 * k - 1


def _unit_columns(m_top, k):
    """Columns (of the m_top top edges) that receive a 3->1 unit, spread out.

    Preferred: >= 2 regular columns between units, so each unit's four poles
    stay an isolated cluster.  Fallback: 1 regular column (pole clusters of
    neighbouring units then touch through one edge - acceptable but report it).
    """
    if k == 0:
        return set()
    if not _units_fit(m_top, k):
        raise ValueError(f"{k} reduction units cannot fit into {m_top} columns without touching: "
                         "split the transition into two bands (e.g. with an inner curve)")
    for gap in (3, 2):
        if m_top < gap * (k - 1) + 1:
            continue
        cols = sorted({int(math.floor((q + 0.5) * m_top / k)) for q in range(k)})
        if len(cols) == k and all(b - a >= gap for a, b in zip(cols, cols[1:])):
            return set(cols)
        start = (m_top - (gap * (k - 1) + 1)) // 2
        return {start + gap * q for q in range(k)}
    raise AssertionError("unreachable")


def grid_uv(m, n):
    """(m x n) grid. returns uv, faces, boundary dict of uv-vertex indices."""
    idx = lambda i, j: j * (m + 1) + i
    uv = np.array([(i / m, j / n) for j in range(n + 1) for i in range(m + 1)], dtype=float)
    faces = [[idx(i, j), idx(i + 1, j), idx(i + 1, j + 1), idx(i, j + 1)]
             for j in range(n) for i in range(m)]
    bnd = {"bottom": [idx(i, 0) for i in range(m + 1)],
           "top": [idx(i, n) for i in range(m + 1)],
           "left": [idx(0, j) for j in range(n + 1)],
           "right": [idx(m, j) for j in range(n + 1)]}
    return uv, faces, bnd


def transition_patch_uv(m_bottom, m_top, rows):
    """Reduce m_bottom -> m_top (m_bottom > m_top, even difference) inside a
    patch of `rows` rows.  The 3->1 units sit in one band in the middle and
    are spread evenly along it, separated by regular columns.

    3->1 unit (bottom A0..A3, top B0,B1, interior P,Q):
        B0 ----------- B1
        |  \\        /  |
        |   P ------ Q  |
        |   |        |  |
        A0--A1------A2--A3
    """
    mb, mt = int(m_bottom), int(m_top)
    if mb < mt:
        raise ValueError("use m_bottom >= m_top (flip the patch for expansion)")
    if (mb - mt) % 2:
        raise ValueError("edge-count difference must be even for an all-quad transition")
    k = (mb - mt) // 2
    unit_cols = _unit_columns(mt, k)
    rows = max(int(rows), 1)
    # band sits low-middle so that its top row is interior whenever rows >= 2:
    # interior rows can be aligned with the band, boundary rows cannot.
    band = (rows - 1) // 2
    verts = {}
    uv = []

    def vid(key, s, t):
        if key not in verts:
            verts[key] = len(uv)
            uv.append((s, t))
        return verts[key]

    # bottom-row index where each top column starts
    starts = [0]
    for col in range(mt):
        starts.append(starts[-1] + (3 if col in unit_cols else 1))
    assert starts[-1] == mb
    aligned = np.array(starts, dtype=float) / mb       # top-of-band aligned over its columns
    uniform_top = np.arange(mt + 1) / mt
    faces = []
    for j in range(rows + 1):
        if j <= band:
            for i in range(mb + 1):
                vid(("r", j, i), i / mb, j / rows)
        else:
            if j == rows:
                w = 1.0
            else:
                w = (j - (band + 1)) / max(rows - (band + 1), 1)
            s_row = (1 - w) * aligned + w * uniform_top
            for i in range(mt + 1):
                vid(("r", j, i), float(s_row[i]), j / rows)
    for j in range(band):
        for i in range(mb):
            faces.append([verts[("r", j, i)], verts[("r", j, i + 1)],
                          verts[("r", j + 1, i + 1)], verts[("r", j + 1, i)]])
    for j in range(band + 1, rows):
        for i in range(mt):
            faces.append([verts[("r", j, i)], verts[("r", j, i + 1)],
                          verts[("r", j + 1, i + 1)], verts[("r", j + 1, i)]])
    # the band between row `band` (mb cols) and row `band+1` (mt cols)
    for col in range(mt):
        a = starts[col]
        B0 = verts[("r", band + 1, col)]
        B1 = verts[("r", band + 1, col + 1)]
        if col in unit_cols:
            A = [verts[("r", band, a + d)] for d in range(4)]
            c00, c10 = np.array(uv[A[0]]), np.array(uv[A[3]])
            c01, c11 = np.array(uv[B0]), np.array(uv[B1])

            def bil(x, y):
                return (1 - x) * (1 - y) * c00 + x * (1 - y) * c10 + (1 - x) * y * c01 + x * y * c11

            P = vid(("p", col), *bil(1 / 3, 0.5))
            Qv = vid(("q", col), *bil(2 / 3, 0.5))
            faces += [[A[0], A[1], P, B0], [A[1], A[2], Qv, P],
                      [A[2], A[3], B1, Qv], [P, Qv, B1, B0]]
        else:
            A0, A1 = verts[("r", band, a)], verts[("r", band, a + 1)]
            faces.append([A0, A1, B1, B0])
    bnd = {"bottom": [verts[("r", 0, i)] for i in range(mb + 1)],
           "top": [verts[("r", rows, i)] for i in range(mt + 1)],
           "left": [verts[("r", j, 0)] for j in range(rows + 1)],
           "right": [verts[("r", j, mb if j <= band else mt)] for j in range(rows + 1)]}
    return np.array(uv, dtype=float), faces, bnd


# --------------------------------------------------------------------------
# layout builder
# --------------------------------------------------------------------------
class QuadLayout:
    """Corners -> curves -> patches.  Shared curves give shared vertices, so
    the result is welded by construction (no merge-by-distance needed).

    Orientation: give every patch's sides so that bottom->right->top->left
    runs counter-clockwise when the surface is seen from outside.
    """

    def __init__(self):
        self.V = []
        self.F = []
        self.corners = {}
        self.curves = {}
        self.patch_log = []

    # -- local rebuild inside an existing mesh ------------------------------
    @classmethod
    def from_mesh(cls, V):
        """Start from an existing mesh's vertices (indices are kept), e.g. to
        refill a hole left by deleting a badly wired transition zone.  New
        faces end up in .F, new vertices are appended after len(V)."""
        lay = cls()
        lay.V = [np.asarray(p, dtype=float) for p in V]
        return lay

    def curve_from_indices(self, name, indices):
        """Register an existing vertex chain (e.g. part of a hole boundary) as a curve."""
        idx = [int(i) for i in indices]
        self.corners.setdefault(f"v{idx[0]}", idx[0])
        self.corners.setdefault(f"v{idx[-1]}", idx[-1])
        self.curves[name] = idx
        return idx

    # -- elements ---------------------------------------------------------
    def corner(self, name, xyz):
        if name not in self.corners:
            self.corners[name] = len(self.V)
            self.V.append(np.asarray(xyz, dtype=float))
        return self.corners[name]

    def curve(self, name, a, b, segments, points=None, sizing=None):
        """Curve from corner a to corner b with `segments` edges.
        points: optional dense polyline a->b (e.g. traced on the target)."""
        ia, ib = self.corners[a], self.corners[b]
        Pa, Pb = self.V[ia], self.V[ib]
        if points is None:
            pts = np.linspace(Pa, Pb, segments + 1)
        else:
            dense = np.vstack([Pa, np.asarray(points, dtype=float), Pb])
            pts = resample_polyline(dense, segments, sizing=sizing)
        idx = [ia]
        for p in pts[1:-1]:
            idx.append(len(self.V))
            self.V.append(p)
        idx.append(ib)
        self.curves[name] = idx
        return idx

    def side(self, ref):
        """'name' or '-name' (reversed)."""
        if ref.startswith("-"):
            return self.curves[ref[1:]][::-1]
        return list(self.curves[ref])

    # -- patches ----------------------------------------------------------
    def _fill(self, uv, faces, bnd, sides, flip):
        bottom, right, top, left = sides
        P = [np.array([self.V[i] for i in s]) for s in sides]
        Xi = coons(P[0], P[1], P[2], P[3], uv)
        local = [-1] * len(uv)
        for key, ids in (("bottom", bottom), ("right", right), ("top", top), ("left", left)):
            for k_uv, gid in zip(bnd[key], ids):
                if local[k_uv] not in (-1, gid):
                    raise ValueError("inconsistent corner sharing between sides")
                local[k_uv] = gid
        for k_uv in range(len(uv)):
            if local[k_uv] == -1:
                local[k_uv] = len(self.V)
                self.V.append(Xi[k_uv])
        for f in faces:
            g = [local[i] for i in f]
            self.F.append(g[::-1] if flip else g)

    def patch(self, bottom, right, top, left, name=None):
        """Fill a 4-sided patch (side refs, see side()).  Picks grid or
        transition automatically; raises with a diagnosis otherwise."""
        S = [self.side(r) for r in (bottom, right, top, left)]
        b, r, t, l = S
        if not (b[0] == l[0] and b[-1] == r[0] and t[0] == l[-1] and t[-1] == r[-1]):
            raise ValueError("sides do not meet at corners: need bottom P00->P10, right P10->P11, "
                             "top P01->P11, left P00->P01")
        cb, cr, ct, cl = (len(x) - 1 for x in S)
        diag = check_patch([cb, cr, ct, cl])
        if not diag["ok"]:
            raise ValueError(f"patch {name or ''} {cb, cr, ct, cl}: " + "; ".join(diag["notes"]))
        if diag["pattern"] == "grid":
            uv, faces, bnd = grid_uv(cb, cl)
            self._fill(uv, faces, bnd, S, flip=False)
        elif diag["pattern"] == "transition_t":
            if cb >= ct:
                uv, faces, bnd = transition_patch_uv(cb, ct, cl)
                self._fill(uv, faces, bnd, S, flip=False)
            else:  # mirror t
                uv, faces, bnd = transition_patch_uv(ct, cb, cl)
                self._fill(uv, faces, bnd, [t, r[::-1], b, l[::-1]], flip=True)
        else:  # transition_s: swap s and t
            if cl >= cr:
                uv, faces, bnd = transition_patch_uv(cl, cr, cb)
                self._fill(uv, faces, bnd, [l, t, r, b], flip=True)
            else:
                uv, faces, bnd = transition_patch_uv(cr, cl, cb)
                self._fill(uv, faces, bnd, [r, t[::-1], l, b[::-1]], flip=False)
        self.patch_log.append({"name": name, "counts": [cb, cr, ct, cl], "pattern": diag["pattern"],
                               "notes": diag["notes"]})

    def ngon_patch(self, sides, name=None):
        """Fill an n-sided region (n=3,5,6..) with one centre pole of valence n.
        sides: list of side refs, CCW, side i from corner C_i to C_{i+1}."""
        S = [self.side(r) for r in sides]
        n = len(S)
        for i in range(n):
            if S[i][-1] != S[(i + 1) % n][0]:
                raise ValueError("ngon sides must form a closed CCW chain")
        counts = [len(s) - 1 for s in S]
        sp = ngon_spokes(counts)
        if sp is None:
            raise ValueError(f"ngon {name or ''} counts {counts}: " + "; ".join(check_patch(counts)["notes"]))
        allpts = np.array([self.V[i] for s in S for i in s])
        cname = f"__c_{name or len(self.patch_log)}"
        self.corner(cname, allpts.mean(0))
        mids = []
        for i in range(n):
            x_i = sp[(i - 1) % n]
            mids.append(S[i][x_i])
        spokes = []
        for i in range(n):
            mname = f"{cname}_m{i}"
            self.corners[mname] = mids[i]
            spokes.append(self.curve(f"{cname}_s{i}", cname, mname, sp[i]))
        for i in range(n):
            x_i = sp[(i - 1) % n]
            j = (i + 1) % n
            x_j = sp[(j - 1) % n]
            bottom = S[i][x_i:]
            right = S[j][:x_j + 1]
            top = spokes[j]          # O -> M_j   (P01 -> P11)
            left = spokes[i][::-1]   # M_i -> O   (P00 -> P01)
            uv, faces, bnd = grid_uv(len(bottom) - 1, len(left) - 1)
            self._fill(uv, faces, bnd, [bottom, right, top, left], flip=False)
        self.patch_log.append({"name": name, "counts": counts, "pattern": f"centre pole valence {n}",
                               "notes": [f"spokes {sp}"]})

    def arrays(self):
        return np.array(self.V, dtype=float), [list(f) for f in self.F]


def compact_mesh(V, F):
    """Drop vertices no face uses (e.g. interior vertices of a deleted region)
    and remap faces.  Returns (V2, F2, old_to_new) with -1 for dropped."""
    V = np.asarray(V, dtype=float)
    used = np.zeros(len(V), dtype=bool)
    for f in F:
        used[list(f)] = True
    old_to_new = np.full(len(V), -1, dtype=int)
    old_to_new[used] = np.arange(int(used.sum()))
    return V[used], [[int(old_to_new[i]) for i in f] for f in F], old_to_new
