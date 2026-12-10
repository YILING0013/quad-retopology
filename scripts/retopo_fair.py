"""retopo_fair.py - surface-constrained, multi-objective tangential optimizer.

Pure numpy.  Topology is never changed here: this is the *geometry* stage that
runs after the connectivity has been designed (see references/edge-flow-and-optimization.md).

Every iteration builds one displacement per vertex from independent terms

  curve    remove high-frequency wobble of every continuous edge path:
           the across-path (geodesic) residual k of each path vertex is driven
           toward the *neighbour-smoothed* residual  preserve * smooth(k).
           preserve = 1.0  -> keep the low-frequency, structural bending and
                              remove only the meaningless zig-zag / S-wobble
           preserve < 1.0  -> additionally straighten paths toward geodesics
  spacing  equal (or sizing-field graded) arc-length spacing along each path
  quad     move quad corners toward the best-fitting rectangle (orthogonality,
           shear and twist removal); damped for quads touching poles
  smooth   a small tangential umbrella term (stabiliser only)

scales the sum by step / (summed worst-case gain of the terms) - a Jacobi
normalisation that keeps every step in (0, 2) stable, so adding weight to one
term never makes the iteration oscillate -
then removes the normal component (tangential move), clamps the step to a
fraction of the local edge length, applies constraints (pinned vertices,
feature chains that may only slide along themselves, symmetry plane), and
finally lets the caller-supplied projector put moved vertices back on the
target surface along their normal.  A guard reverts any vertex whose move
would push an incident quad's scaled Jacobian below `sj_floor`.

The projector is the coupling to the target surface:

    project(points (k,3), normals (k,3)) -> (projected (k,3), ok (k,) bool)

Inside Blender use blender_io.SurfaceProjector(target).project.
"""
from __future__ import annotations

import math
from collections import defaultdict

import numpy as np

from retopo_core import (
    Topology,
    _unit,
    build_path_stencils,
    ekey,
    extract_edge_paths,
    face_newell,
    path_flow_fields,
    quad_fields,
    smooth_along,
    vertex_mean_edge,
    vertex_normals,
)

DEFAULT_WEIGHTS = {
    "curve": 1.0,       # E_curve_fairness / E_edge_flow
    "preserve": 1.0,    # 1 = de-wobble only, <1 = also straighten
    "spacing": 0.6,     # E_spacing
    "quad": 0.35,       # E_orthogonality + E_quad_quality
    "smooth": 0.05,     # stabiliser
    "pole_quad": 0.3,   # quad weight multiplier next to poles
    "density": 0.2,     # weight of E_density in the reported total
}


# --------------------------------------------------------------------------
# chains (feature lines, boundaries) from an unordered vertex set
# --------------------------------------------------------------------------
def order_chains(topo, members):
    """Order a vertex set into edge-connected chains.  -> [(seq, closed)]"""
    S = set(int(v) for v in members)
    adj = defaultdict(list)
    for v in S:
        for w in topo.nbrs[v]:
            if w in S and ekey(v, w) in topo.edge_faces:
                adj[v].append(w)
    seen = set()
    chains = []
    # open chains first (start at degree != 2)
    starts = [v for v in S if len(adj[v]) != 2] + [v for v in S if len(adj[v]) == 2]
    for s in starts:
        if s in seen:
            continue
        seq = [s]
        seen.add(s)
        cur = s
        while True:
            nxt = [w for w in adj[cur] if w not in seen]
            if not nxt:
                break
            cur = nxt[0]
            seen.add(cur)
            seq.append(cur)
        closed = len(seq) > 2 and seq[0] in adj[seq[-1]] and all(len(adj[v]) == 2 for v in seq)
        chains.append((seq, closed))
    return chains


def _closest_on_polyline(P, poly, closed):
    """Closest points of P (k,3) on polyline poly (m,3)."""
    A = poly
    B = np.roll(poly, -1, axis=0)
    if not closed:
        A, B = A[:-1], B[:-1]
    if len(A) == 0:
        return np.repeat(poly[:1], len(P), axis=0)
    AB = B - A
    denom = np.maximum((AB * AB).sum(1), 1e-30)
    t = ((P[:, None, :] - A[None]) * AB[None]).sum(2) / denom[None]
    t = np.clip(t, 0, 1)
    C = A[None] + t[..., None] * AB[None]
    d = ((C - P[:, None, :]) ** 2).sum(2)
    j = d.argmin(1)
    return C[np.arange(len(P)), j]


# --------------------------------------------------------------------------
# energies (all dimensionless)
# --------------------------------------------------------------------------
def energies(V, topo, st, Q, weights, N=None):
    if N is None:
        N = vertex_normals(V, topo.faces)
    ff = path_flow_fields(V, N, st)
    qf = quad_fields(V, Q)
    e = {}
    e["E_curve_hf"] = float(np.mean(ff["hf"] ** 2)) if ff["hf"].size else 0.0
    d = ff["dturn"][np.isfinite(ff["dturn"])]
    e["E_curve_var"] = float(np.mean(d ** 2)) if d.size else 0.0
    e["E_spacing"] = float(np.mean(np.log(ff["ratio"]) ** 2)) if ff["ratio"].size else 0.0
    e["E_orth"] = float(np.mean(qf["ortho_cos"] ** 2)) if qf["ortho_cos"].size else 0.0
    e["E_quad"] = float(np.mean((1.0 - qf["sj_min"]) ** 2)) if qf["sj_min"].size else 0.0
    newell = face_newell(V, topo.faces)
    area = 0.5 * np.linalg.norm(newell, axis=1)
    rs = []
    for _, fl in topo.edge_faces.items():
        if len(fl) == 2:
            a1, a2 = area[fl[0]], area[fl[1]]
            rs.append(math.log(max(a1, a2) / max(min(a1, a2), 1e-30)))
    e["E_density"] = float(np.mean(np.square(rs))) if rs else 0.0
    e["sj_min"] = float(qf["sj_min"].min()) if qf["sj_min"].size else 1.0
    e["zigzag_ratio"] = float(ff["zig"].mean()) if ff["zig"].size else 0.0
    w = weights
    e["E_total"] = (w["curve"] * (e["E_curve_hf"] + e["E_curve_var"])
                    + w["spacing"] * e["E_spacing"]
                    + w["quad"] * (e["E_orth"] + e["E_quad"])
                    + w["density"] * e["E_density"])
    return e


# --------------------------------------------------------------------------
# optimizer
# --------------------------------------------------------------------------
def optimize(V, F, project=None, *, iters=80, weights=None, step=0.9, max_move=0.25,
             pinned=None, movable=None, feature_chains=None, boundary="slide",
             sizing=None, sj_floor=0.2, sym_axis=None, sym_value=0.0, sym_eps=None,
             tol=1e-4, patience=8, log=print):
    """Run the joint optimisation.  Returns (V_best, history).

    V          (n,3) start positions (world space)
    F          faces (list of lists) - connectivity is fixed
    project    projector callable or None (None = free tangential moves; only
               for tests on analytic surfaces you must pass one)
    pinned     iterable of vertex ids that must not move
    movable    optional iterable: restrict optimisation to these vertices
    feature_chains  [(seq, closed)] vertices may only slide along their chain
    boundary   'slide' (boundary loops become feature chains), 'pin' or 'free'
    sizing     optional (n,) target edge length per vertex (density gradient)
    sym_axis   0/1/2 to keep vertices on the plane coord==sym_value
    """
    w = dict(DEFAULT_WEIGHTS)
    if weights:
        w.update(weights)
    V = np.array(V, dtype=float)
    n = len(V)
    topo = Topology(n, F)
    paths = extract_edge_paths(topo)
    st = build_path_stencils(paths)
    quad_idx = [i for i, f in enumerate(topo.faces) if len(f) == 4]
    Q = np.array([topo.faces[i] for i in quad_idx], dtype=int).reshape(-1, 4)
    q_w = np.where(topo.pole[Q].any(axis=1), w["pole_quad"], 1.0) if Q.size else np.zeros(0)
    ekeys = np.array(list(topo.edge_faces.keys()), dtype=int).reshape(-1, 2)

    free = np.ones(n, dtype=bool)
    free[topo.loose] = False
    if movable is not None:
        m = np.zeros(n, dtype=bool)
        m[np.asarray(list(movable), dtype=int)] = True
        free &= m
    if pinned is not None:
        free[np.asarray(list(pinned), dtype=int)] = False

    chains = list(feature_chains or [])
    if boundary == "pin":
        free[topo.boundary_vert] = False
    elif boundary == "slide":
        bverts = np.nonzero(topo.boundary_vert)[0]
        if bverts.size:
            chains += order_chains(topo, bverts)
    chain_of = {}
    chain_polys = []
    for ci, (seq, closed) in enumerate(chains):
        chain_polys.append((np.array(seq, dtype=int), V[seq].copy(), closed))
        for v in seq:
            chain_of[int(v)] = ci
    # chain endpoints of open chains stay put (they anchor the feature)
    for seq, closed in chains:
        if not closed and len(seq) >= 1:
            free[seq[0]] = False
            free[seq[-1]] = False

    sym_mask = np.zeros(n, dtype=bool)
    if sym_axis is not None:
        eps = sym_eps if sym_eps is not None else 1e-4 * max(float(np.ptp(V, axis=0).max()), 1e-9)
        sym_mask = np.abs(V[:, sym_axis] - sym_value) < eps

    # worst-case gain of each term for an alternating (zig-zag) perturbation:
    # curve 2*(1 + 0.6*preserve), spacing 2, quad 1, umbrella 2
    gain = (2.0 * (1.0 + 0.6 * w["preserve"]) * w["curve"] + 2.0 * w["spacing"]
            + 1.0 * w["quad"] + 2.0 * w["smooth"])
    gain = max(gain, 1e-9)

    hist = []
    N = vertex_normals(V, topo.faces)
    best = V.copy()
    e0 = energies(V, topo, st, Q, w, N)
    best_e = e0["E_total"]
    e0.update({"iter": 0, "moved": 0, "reverted": 0, "proj_fail": 0})
    hist.append(e0)
    if log:
        log(f"[fair] it 0  E_total {best_e:.6g}  hf {e0['E_curve_hf']:.3g}  sp {e0['E_spacing']:.3g}  "
            f"orth {e0['E_orth']:.3g}  quad {e0['E_quad']:.3g}  sjmin {e0['sj_min']:.3f}")
    stall = 0
    c, p, nx = st["cur"], st["prev"], st["next"]

    for it in range(1, iters + 1):
        N = vertex_normals(V, topo.faces)
        h = vertex_mean_edge(V, topo)
        disp = np.zeros_like(V)

        # ---- path terms: curve fairness + spacing
        if c.size:
            Nc = N[c]
            ch = V[nx] - V[p]
            t = _unit(ch - (ch * Nc).sum(1, keepdims=True) * Nc)
            b = np.cross(Nc, t)
            Lv = 0.5 * (V[p] + V[nx]) - V[c]
            k = (Lv * b).sum(1)
            ks, has = smooth_along(k, st)
            kstar = np.where(has, w["preserve"] * ks, k)
            d_curve = (k - kstar)[:, None] * b
            if sizing is None:
                f = 0.5
            else:
                hp, hc, hn = sizing[p], sizing[c], sizing[nx]
                f = ((hp + hc) / np.maximum(hp + 2 * hc + hn, 1e-30))[:, None]
            target = V[p] + f * (V[nx] - V[p])
            d_space = ((target - V[c]) * t).sum(1, keepdims=True) * t
            np.add.at(disp, c, w["curve"] * d_curve + w["spacing"] * d_space)

        # ---- quad rectangle term
        if Q.size and w["quad"] > 0:
            P = V[Q]
            c0 = P.mean(axis=1)
            Nf = _unit(np.cross(P, np.roll(P, -1, axis=1)).sum(axis=1))
            a_, b_, c_, d_ = P[:, 0], P[:, 1], P[:, 2], P[:, 3]
            u = 0.5 * ((b_ - a_) + (c_ - d_))
            v = 0.5 * ((d_ - a_) + (c_ - b_))
            u -= (u * Nf).sum(1, keepdims=True) * Nf
            v -= (v * Nf).sum(1, keepdims=True) * Nf
            lu = np.linalg.norm(u, axis=1)
            lv = np.linalg.norm(v, axis=1)
            uh, vh = _unit(u), _unit(v)
            s_ = uh + vh
            d2 = uh - vh
            ok = (np.linalg.norm(s_, axis=1) > 1e-6) & (np.linalg.norm(d2, axis=1) > 1e-6) & (lu > 0) & (lv > 0)
            pp, qq = _unit(s_), _unit(d2)
            u2 = (pp + qq) / math.sqrt(2.0) * lu[:, None]
            v2 = (pp - qq) / math.sqrt(2.0) * lv[:, None]
            tgt = np.stack([c0 - 0.5 * u2 - 0.5 * v2, c0 + 0.5 * u2 - 0.5 * v2,
                            c0 + 0.5 * u2 + 0.5 * v2, c0 - 0.5 * u2 + 0.5 * v2], axis=1)
            dq = (tgt - P) * (q_w * ok)[:, None, None]
            acc = np.zeros_like(V)
            cnt = np.zeros(n)
            np.add.at(acc, Q.ravel(), dq.reshape(-1, 3))
            np.add.at(cnt, Q.ravel(), 1.0)
            disp += w["quad"] * acc / np.maximum(cnt, 1)[:, None]

        # ---- small tangential umbrella (stabiliser)
        if w["smooth"] > 0 and ekeys.size:
            acc = np.zeros_like(V)
            cnt = np.zeros(n)
            np.add.at(acc, ekeys[:, 0], V[ekeys[:, 1]])
            np.add.at(acc, ekeys[:, 1], V[ekeys[:, 0]])
            np.add.at(cnt, ekeys[:, 0], 1)
            np.add.at(cnt, ekeys[:, 1], 1)
            lap = acc / np.maximum(cnt, 1)[:, None] - V
            disp += w["smooth"] * lap

        # ---- stable step: normalise by the summed worst-case (alternating
        # mode) gain of all terms, so step in (0, 2) is always stable and
        # step = 1 removes a pure zig-zag in one iteration
        disp *= step / gain
        # ---- tangential, clamp, constraints
        disp -= (disp * N).sum(1, keepdims=True) * N
        mag = np.linalg.norm(disp, axis=1)
        lim = max_move * h
        scale = np.where(mag > lim, lim / np.maximum(mag, 1e-30), 1.0)
        disp *= scale[:, None]
        disp[~free] = 0.0
        if chain_of:
            for ci, (seq, poly, closed) in enumerate(chain_polys):
                m = len(seq)
                if m < 2:
                    continue
                nxt = np.roll(seq, -1)
                prv = np.roll(seq, 1)
                tf = V[nxt] - V[prv]
                if not closed:
                    tf[0] = V[seq[1]] - V[seq[0]]
                    tf[-1] = V[seq[-1]] - V[seq[-2]]
                tf = _unit(tf)
                disp[seq] = (disp[seq] * tf).sum(1, keepdims=True) * tf
                disp[seq[~free[seq]]] = 0.0
        if sym_mask.any():
            disp[sym_mask, sym_axis] = 0.0

        Vn = V + disp
        moved = np.nonzero(np.linalg.norm(disp, axis=1) > 0)[0]
        proj_fail = 0
        if project is not None and moved.size:
            P2, okp = project(Vn[moved], N[moved])
            okp = np.asarray(okp, dtype=bool)
            Vn[moved[okp]] = P2[okp]
            Vn[moved[~okp]] = V[moved[~okp]]
            proj_fail = int((~okp).sum())
        for seq, poly, closed in chain_polys:
            mv = free[seq]
            if mv.any():
                Vn[seq[mv]] = _closest_on_polyline(Vn[seq[mv]], poly, closed)
        if sym_mask.any():
            Vn[sym_mask, sym_axis] = sym_value

        # ---- flip / degeneration guard
        reverted = 0
        if Q.size:
            sj_old = quad_fields(V, Q)["sj_min"]
            for _ in range(4):
                sj_new = quad_fields(Vn, Q)["sj_min"]
                bad = (sj_new < sj_floor) & (sj_new < sj_old - 1e-9)
                if not bad.any():
                    break
                bv = np.unique(Q[bad].ravel())
                bv = bv[np.any(Vn[bv] != V[bv], axis=1)]
                if bv.size == 0:
                    break
                Vn[bv] = V[bv]
                reverted += int(bv.size)

        V = Vn
        e = energies(V, topo, st, Q, w)
        e.update({"iter": it, "moved": int(moved.size), "reverted": reverted, "proj_fail": proj_fail})
        hist.append(e)
        if log and (it % 5 == 0 or it == 1 or it == iters):
            log(f"[fair] it {it}  E_total {e['E_total']:.6g}  hf {e['E_curve_hf']:.3g}  sp {e['E_spacing']:.3g}  "
                f"orth {e['E_orth']:.3g}  quad {e['E_quad']:.3g}  sjmin {e['sj_min']:.3f}  "
                f"reverted {reverted}  proj_fail {proj_fail}")
        if e["E_total"] < best_e * (1 - tol):
            best_e = e["E_total"]
            best = V.copy()
            stall = 0
        else:
            stall += 1
            if stall >= patience:
                if log:
                    log(f"[fair] stop: no improvement for {patience} iterations")
                break
    return best, hist
