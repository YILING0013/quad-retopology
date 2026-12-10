"""blender_io.py - thin bpy adapter between Blender objects and the numpy tools.

Import inside Blender (any version with bpy.types.Mesh.color_attributes,
i.e. 3.2+; developed against the 4.x/5.x API):

    import sys; sys.path.insert(0, r"<skill>/scripts")
    import blender_io as bio

Conventions used by every script of this skill
-----------------------------------------------
* The retopo object keeps an identity transform (apply transforms first);
  everything is computed in world space.
* Original target / reference objects are only read, never written.
* Stage snapshots go to collection RETOPO_Stages (hidden copies).
* QA meshes (metrics + colour attributes for heat maps) go to RETOPO_QA.
* Vertex groups on the retopo object:
      RG_<region>        topology regions          (statistics per region)
      TZ_<a>__<b>        transition zones           (statistics per zone)
      LOCK               vertices the optimizer must not move
      FEATURE_<name>     ordered feature lines (may only slide along themselves)
      LOOP_<name>        rings that must be one selectable closed edge loop
      ARC_<name>         open arcs whose ends are reported (retopo_loops.py)
      TRACE_<n>          loops/rings written by retopo_loops.py --mark
"""
from __future__ import annotations

import hashlib
import operator
import os
import sys
from contextlib import contextmanager

import bpy
import numpy as np
from mathutils import Vector
from mathutils.bvhtree import BVHTree

_HERE = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else os.environ.get("RETOPO_SKILL_SCRIPTS", "")
if _HERE and _HERE not in sys.path:
    sys.path.insert(0, _HERE)

import retopo_core as core

STAGE_COLLECTION = "RETOPO_Stages"
QA_COLLECTION = "RETOPO_QA"


# --------------------------------------------------------------------------
# misc
# --------------------------------------------------------------------------
def script_args(argv=None):
    """Arguments after '--' on the blender command line."""
    argv = sys.argv if argv is None else argv
    return argv[argv.index("--") + 1:] if "--" in argv else []


def get_mesh_object(name):
    obj = bpy.data.objects.get(name)
    if obj is None:
        raise ValueError(f"object '{name}' not found; available meshes: "
                         + ", ".join(o.name for o in bpy.data.objects if o.type == 'MESH'))
    if obj.type != 'MESH':
        raise ValueError(f"object '{name}' is a {obj.type}, not a MESH")
    return obj


def stage_uses_evaluated_indices(obj, mesh_mode):
    """判断报告里的顶点编号是否应按求值网格解释。

    Args:
        obj: 被检查的网格对象。
        mesh_mode: base、control 或 evaluated。
    Returns:
        完整求值或启用镜像的控制网返回 True，其编号不能直接写回基础网格。
    """
    return mesh_mode == "evaluated" or (
        mesh_mode == "control" and any(m.type == 'MIRROR' and m.show_viewport for m in obj.modifiers)
    )


def ensure_collection(name, hidden=True):
    coll = bpy.data.collections.get(name)
    if coll is None:
        coll = bpy.data.collections.new(name)
        bpy.context.scene.collection.children.link(coll)
    if hidden:
        coll.hide_render = True
    return coll


def is_identity(obj, eps=1e-6):
    M = np.array(obj.matrix_world)
    return np.allclose(M, np.eye(4), atol=eps)


# --------------------------------------------------------------------------
# object <-> arrays
# --------------------------------------------------------------------------
def mesh_coordinates(me, matrix=None):
    """用双精度把局部顶点变换到指定坐标系，保留远处物体的细小边距。

    Args:
        me: 要读取的 Blender Mesh。
        matrix: 可选的 4×4 坐标变换矩阵。

    Returns:
        顶点坐标 (n, 3)。
    """
    n = len(me.vertices)
    co = np.empty(n * 3, dtype=np.float32)
    me.vertices.foreach_get("co", co)
    co = co.reshape(-1, 3).astype(np.float64)
    if matrix is not None:
        M = np.array(matrix, dtype=np.float64)
        co = co @ M[:3, :3].T + M[:3, 3]
    return co


def mesh_arrays(me, matrix=None):
    """把 Blender Mesh 转为独立的坐标与连接数组。

    Args:
        me: 要读取的 Blender Mesh。
        matrix: 可选的 4×4 坐标变换矩阵。

    Returns:
        顶点坐标 (n, 3)、多边面的有序顶点列表及边的端点列表。
    """
    npoly = len(me.polygons)
    ls = np.empty(npoly, dtype=np.int32)
    lt = np.empty(npoly, dtype=np.int32)
    me.polygons.foreach_get("loop_start", ls)
    me.polygons.foreach_get("loop_total", lt)
    lv = np.empty(len(me.loops), dtype=np.int32)
    me.loops.foreach_get("vertex_index", lv)
    faces = [lv[s:s + t].tolist() for s, t in zip(ls, lt)]
    ev = np.empty(len(me.edges) * 2, dtype=np.int32)
    me.edges.foreach_get("vertices", ev)
    return mesh_coordinates(me, matrix), faces, ev.reshape(-1, 2).tolist()


def object_arrays(obj, evaluated=False, world=True):
    """(V world (n,3), faces, edges).  evaluated=True includes modifiers
    (e.g. Mirror) - use it for measuring, not for writing back."""
    if evaluated:
        dg = bpy.context.evaluated_depsgraph_get()
        oe = obj.evaluated_get(dg)
        me = oe.to_mesh()
        try:
            return mesh_arrays(me, oe.matrix_world if world else None)
        finally:
            oe.to_mesh_clear()
    return mesh_arrays(obj.data, obj.matrix_world if world else None)


def triangles_world(obj):
    """取得用于测距和投影的完整视口三角网，包括隐藏物体。

    Args:
        obj: 待求值的 Blender 网格对象。

    Returns:
        世界顶点坐标 (n, 3) 和三角面顶点编号 (m, 3)。
    """
    with mesh_stage(obj, "evaluated", read_groups=False) as (me, matrix, _):
        me.calc_loop_triangles()
        tri = np.empty(len(me.loop_triangles) * 3, dtype=np.int32)
        me.loop_triangles.foreach_get("vertices", tri)
        return mesh_coordinates(me, matrix), tri.reshape(-1, 3)


def write_positions(obj, V_world):
    """Write world-space positions back into obj's own mesh data."""
    M = np.array(obj.matrix_world, dtype=np.float64)
    inv = np.linalg.inv(M)
    local = np.asarray(V_world, dtype=np.float64) @ inv[:3, :3].T + inv[:3, 3]
    me = obj.data
    if len(me.vertices) != len(local):
        raise ValueError("vertex count mismatch (did you pass evaluated positions?)")
    me.vertices.foreach_set("co", local.astype(np.float32).ravel())
    me.update()


def create_mesh_object(name, V, F, collection=None, replace=True):
    """New object from world-space arrays (identity transform)."""
    if replace and name in bpy.data.objects:
        old = bpy.data.objects[name]
        old_me = old.data
        bpy.data.objects.remove(old, do_unlink=True)
        if old_me is not None and old_me.users == 0:
            bpy.data.meshes.remove(old_me)
    me = bpy.data.meshes.new(name)
    me.from_pydata([tuple(map(float, v)) for v in V], [], [list(map(int, f)) for f in F])
    me.validate(clean_customdata=False)
    me.update()
    obj = bpy.data.objects.new(name, me)
    (collection or bpy.context.scene.collection).objects.link(obj)
    return obj


def recalc_normals(obj, inside=False):
    import bmesh
    bm = bmesh.new()
    bm.from_mesh(obj.data)
    bmesh.ops.recalc_face_normals(bm, faces=bm.faces)
    if inside:
        bmesh.ops.reverse_faces(bm, faces=bm.faces)
    bm.to_mesh(obj.data)
    bm.free()
    obj.data.update()


def vertex_groups(obj, me=None, include_empty=False):
    """读取网格的正权重顶点组。

    Args:
        obj: 网格所属对象，读取求值网格时传入对应的求值对象。
        me: 与对象同一版本的网格，默认使用 obj.data。
        include_empty: 同时返回已定义但没有正权重顶点的组。

    Returns:
        以组名为键、以顶点编号数组为值的字典。
    """
    names = {vg.index: vg.name for vg in obj.vertex_groups}
    out = {name: [] for name in names.values()}
    for v in (me if me is not None else obj.data).vertices:
        for g in v.groups:
            if g.weight > 0 and g.group in names:
                out[names[g.group]].append(v.index)
    return {k: np.asarray(v, dtype=int) for k, v in out.items() if include_empty or v}


def evaluated_arrays_and_groups(obj, world=True, include_empty=False):
    """从同一次修改器求值取得网格、组名与权重。

    Args:
        obj: 待求值的网格对象。
        world: 为真时把坐标变换到世界空间。
        include_empty: 同时保留求值对象中没有正权重成员的组。

    Returns:
        顶点坐标、各面顶点序列、边和顶点组。
    """
    dg = bpy.context.evaluated_depsgraph_get()
    oe = obj.evaluated_get(dg)
    me = oe.to_mesh(preserve_all_data_layers=True, depsgraph=dg)
    try:
        V, F, E = mesh_arrays(me, oe.matrix_world if world else None)
        return V, F, E, vertex_groups(oe, me, include_empty)
    finally:
        oe.to_mesh_clear()


@contextmanager
def mesh_stage(obj, mesh_mode="control", *, read_groups=True):
    """冻结指定阶段的视口网格，保留折痕、求值顶点组和当前编辑形态。

    Args:
        obj: 要验收的网格对象。
        mesh_mode: base 是可编辑基网，control 只应用视口启用的镜像，
            evaluated 取视口完整求值结果。
        read_groups: 需要分区或回路成员时读取权重，单纯测距或细分可关闭。

    Yields:
        已冻结的局部网格、对应世界矩阵及正权重顶点组（含空组）。网格仅在 with 块内有效。
    """
    if mesh_mode not in {"base", "control", "evaluated"}:
        raise ValueError(f"Unknown loop mesh mode: {mesh_mode}")
    if obj.data.is_editmode:
        # 同步正在编辑的 BMesh，不切换模式或改变选择。
        obj.update_from_editmode()

    probe = probe_mesh = frozen = None
    try:
        source = obj
        # 完整求值优先读对象本身，使引用自身的节点和驱动仍看到原对象。
        # 隐藏的对象会跳过视口修改器；在可见副本上测量，保持用户的可见性设置。
        if mesh_mode != "evaluated" or not obj.visible_get():
            probe = obj.copy()
            probe_mesh = obj.data.copy()
            probe.data = probe_mesh
            if mesh_mode != "evaluated":
                for mod in list(probe.modifiers):
                    if mesh_mode == "base" or mod.type != "MIRROR" or not mod.show_viewport:
                        probe.modifiers.remove(mod)
                if probe_mesh.shape_keys is not None:
                    probe.active_shape_key_index = obj.active_shape_key_index if obj.mode == 'EDIT' else 0
                    probe.show_only_shape_key = True
            probe.hide_viewport = False
            bpy.context.scene.collection.objects.link(probe)
            source = probe
        dg = bpy.context.evaluated_depsgraph_get()
        oe = source.evaluated_get(dg)
        frozen = bpy.data.meshes.new_from_object(oe, preserve_all_data_layers=True, depsgraph=dg)
        yield frozen, oe.matrix_world.copy(), vertex_groups(oe, frozen, include_empty=True) if read_groups else {}
    finally:
        if frozen is not None:
            bpy.data.meshes.remove(frozen)
        if probe is not None:
            bpy.data.objects.remove(probe, do_unlink=True)
        if probe_mesh is not None:
            bpy.data.meshes.remove(probe_mesh)


def loop_mesh_arrays(obj, mesh_mode="control", world=True):
    """读取回路和数字验收所用网格。

    Args:
        obj: 需要验收的 Blender 网格对象。
        mesh_mode: base 为基网，control 为仅应用视口镜像的基网，evaluated 为完整视口栈。
        world: 为真时变换为世界坐标，否则使用局部坐标。

    Returns:
        顶点、面、边和同一阶段的顶点组成员字典。空组也会列出。
    """
    with mesh_stage(obj, mesh_mode) as (mesh, matrix, groups):
        return (*mesh_arrays(mesh, matrix if world else None), groups)


def qa_world_origin(vertices):
    """为 Blender 的单精度网格选择邻近原点，以保存或渲染远处的微小细节。

    Args:
        vertices: 用双精度计算的世界顶点坐标。

    Returns:
        可精确写入 Blender 物体位置的原点，供线框、着色、相机共用。
    """
    if not len(vertices):
        return np.zeros(3)
    center = (vertices.min(axis=0) + vertices.max(axis=0)) * 0.5
    return center.astype(np.float32).astype(np.float64)


def surface_signature(vertices, triangles):
    """校验测距后目标的世界坐标或三角连接是否改变。

    Args:
        vertices, triangles: 世界顶点坐标与有序三角面顶点编号。

    Returns:
        两组数据的 SHA-256 十六进制串。
    """
    digest = hashlib.sha256(np.ascontiguousarray(vertices, dtype="<f8"))
    digest.update(np.ascontiguousarray(triangles, dtype="<i4"))
    return digest.hexdigest()


def subdivision_levels(levels):
    """校验当前 Blender 可以实际执行的额外细分级数。

    Args:
        levels: 请求的整数级数，0 表示不再细分。

    Returns:
        已通过 Blender 属性范围检查的整数。
    """
    maximum = bpy.types.SubsurfModifier.bl_rna.properties["levels"].hard_max
    try:
        value = operator.index(levels)
    except TypeError:
        raise ValueError(f"Subdivision levels must be an integer from 0 to {maximum}") from None
    if not 0 <= value <= maximum:
        raise ValueError(f"Subdivision levels must be between 0 and {maximum}")
    return value


@contextmanager
def subdivided_mesh(mesh, levels):
    """在已冻结的阶段网格上计算额外 Catmull–Clark 细分。

    Args:
        mesh: 含边及顶点折痕的阶段网格。
        levels: 额外级数，0 直接使用输入网格。

    Yields:
        指定级数的网格，仅在 with 块内有效。
    """
    levels = subdivision_levels(levels)
    if levels == 0:
        yield mesh
        return
    # 单独场景让原场景的 Simplify 上限只影响已有视口栈，不压低本次指定的细分级数。
    scene = bpy.data.scenes.new("RETOPO_Subdivision")
    probe = bpy.data.objects.new("RETOPO_Subdivision", mesh)
    result = None
    try:
        scene.collection.objects.link(probe)
        mod = probe.modifiers.new("QA_SUBD", 'SUBSURF')
        mod.levels = levels
        with bpy.context.temp_override(scene=scene, view_layer=scene.view_layers[0]):
            dg = bpy.context.evaluated_depsgraph_get()
            result = bpy.data.meshes.new_from_object(probe.evaluated_get(dg), preserve_all_data_layers=True,
                                                     depsgraph=dg)
        yield result
    finally:
        if result is not None:
            bpy.data.meshes.remove(result)
        bpy.data.objects.remove(probe, do_unlink=True)
        bpy.data.scenes.remove(scene)


def set_vertex_group(obj, name, indices, weight=1.0, replace=True):
    """给指定顶点赋权，可保留组本身并移除其他成员。

    Args:
        obj: 未处于网格编辑模式的对象。
        name: 新建或更新的顶点组名。
        indices: 使用基础网格编号的目标顶点序列。
        weight: 指定顶点的新权重。
        replace: 为真时清除不在 indices 中的既有成员。

    Returns:
        已更新的 Blender 顶点组。
    """
    if obj.data.is_editmode:
        raise ValueError("Cannot write vertex groups while the mesh is in Edit Mode")
    ids = [int(i) for i in indices]
    if any(i < 0 or i >= len(obj.data.vertices) for i in ids):
        raise ValueError("Vertex-group index outside the base mesh")
    if not 0.0 <= weight <= 1.0:
        raise ValueError("Vertex-group weight must be in [0, 1]")
    vg = obj.vertex_groups.get(name)
    stale = []
    if vg is not None and replace:
        members = set(ids)
        stale = [v.index for v in obj.data.vertices if v.index not in members
                 and any(g.group == vg.index for g in v.groups)]
    if vg is None:
        vg = obj.vertex_groups.new(name=name)
    if ids:
        vg.add(ids, weight, 'REPLACE')
    if stale:
        vg.remove(stale)
    return vg


# --------------------------------------------------------------------------
# stages
# --------------------------------------------------------------------------
def snapshot_stage(obj, label):
    """Hidden full copy RETOPO_S##_<label> in RETOPO_Stages (rollback point)."""
    coll = ensure_collection(STAGE_COLLECTION)
    n = 1 + sum(1 for o in coll.objects if o.name.startswith("RETOPO_S"))
    dup = obj.copy()
    dup.data = obj.data.copy()
    dup.name = f"RETOPO_S{n:02d}_{label}"
    dup.data.name = dup.name
    coll.objects.link(dup)
    dup.hide_viewport = True
    dup.hide_render = True
    return dup


def restore_stage(obj, stage_name):
    """Copy a stage's mesh back into the working object (same topology or not)."""
    st = bpy.data.objects[stage_name]
    old = obj.data
    obj.data = st.data.copy()
    obj.data.name = old.name + "_restored"
    return obj


# --------------------------------------------------------------------------
# target surface
# --------------------------------------------------------------------------
class SurfaceProjector:
    """Projects points onto the (evaluated) target along their normal.

    * ray casts along +N and -N within max_dist and accepts the closest hit
      whose surface normal agrees with N (avoids snapping to the opposite
      side of thin shells, lips, eyelids, fingers ...)
    * falls back to the nearest point under the same normal test
    * otherwise reports failure (the caller keeps the old position)
    """

    def __init__(self, target_obj, max_dist=None, normal_cos=0.25):
        V, T = triangles_world(target_obj)
        # 在建 BVH 前定位坏点；无效目标点会使距离采样缺失，看起来仍可能全部贴合。
        core.validate_coordinates(V, label=f"target {target_obj.name}")
        if not len(T):
            raise ValueError(f"Target {target_obj.name!r} has no triangles for surface measurements")
        self.V, self.T = V, T
        # BVHTree 与 mathutils.Vector 均使用单精度。所有查询共用该原点，返回点再换回世界坐标。
        self.bvh_origin = qa_world_origin(V)
        self.bvh = BVHTree.FromPolygons([tuple(p) for p in V - self.bvh_origin], T.tolist(), all_triangles=True)
        n = np.cross(V[T[:, 1]] - V[T[:, 0]], V[T[:, 2]] - V[T[:, 0]])
        self.tri_n = n / np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1e-30)
        self.max_dist = max_dist
        self.normal_cos = normal_cos
        self.sign = 1.0

    def calibrate(self, P, N, samples=2000):
        """Detect whether retopo normals point the same way as target normals."""
        idx = np.linspace(0, len(P) - 1, min(samples, len(P))).astype(int)
        dots = []
        for i in idx:
            loc, nor, ti, d = self.bvh.find_nearest(Vector(P[i] - self.bvh_origin))
            if loc is not None:
                dots.append(float(np.dot(self.tri_n[ti], N[i])))
        self.sign = 1.0 if (not dots or np.median(dots) >= 0) else -1.0
        return self.sign

    def nearest(self, P):
        P = np.asarray(P, dtype=float)
        Q = np.empty_like(P)
        D = np.full(len(P), np.inf)
        I = np.full(len(P), -1, dtype=int)
        for i, p in enumerate(P):
            loc, nor, ti, d = self.bvh.find_nearest(Vector(p - self.bvh_origin))
            if loc is not None:
                Q[i] = self.bvh_origin + np.asarray(loc)
                D[i] = d
                I[i] = ti
            else:
                Q[i] = p
        return Q, D, I

    def project(self, P, N, max_dist=None):
        md = max_dist if max_dist is not None else (self.max_dist or 1e30)
        P = np.asarray(P, dtype=float)
        N = np.asarray(N, dtype=float)
        out = P.copy()
        ok = np.zeros(len(P), dtype=bool)
        cs = self.normal_cos
        for i in range(len(P)):
            p = Vector(P[i] - self.bvh_origin)
            n = Vector(N[i])
            best, bd = None, None
            for dvec in (n, -n):
                loc, nor, ti, d = self.bvh.ray_cast(p, dvec, md)
                if loc is not None and self.sign * float(np.dot(self.tri_n[ti], N[i])) >= cs:
                    if bd is None or d < bd:
                        best, bd = loc, d
            if best is None:
                loc, nor, ti, d = self.bvh.find_nearest(p, md)
                if loc is not None and self.sign * float(np.dot(self.tri_n[ti], N[i])) >= cs:
                    best = loc
            if best is not None:
                out[i] = self.bvh_origin + np.asarray(best)
                ok[i] = True
        return out, ok


def surface_polyline(projector, control_points, samples=64, iters=8, smooth=0.5):
    """Polyline through control points that lies on the target surface.

    Repeats: arc-length resample -> nearest-point projection -> light
    Laplacian smoothing of interior points.  End points stay fixed.  Use it to
    lay out feature lines / main loops between landmarks before building
    patches (positions only; topology comes from the plan)."""
    import quad_patch as qp
    P = np.asarray(control_points, dtype=float)
    if len(P) < 2:
        raise ValueError("need at least two control points")
    a, b = P[0].copy(), P[-1].copy()
    pts = qp.resample_polyline(P, samples)
    for _ in range(iters):
        q, _, _ = projector.nearest(pts[1:-1])
        pts[1:-1] = q
        pts[1:-1] = (1 - smooth) * pts[1:-1] + smooth * 0.5 * (pts[:-2] + pts[2:])
        pts = qp.resample_polyline(pts, samples)
        pts[0], pts[-1] = a, b
    q, _, _ = projector.nearest(pts[1:-1])
    pts[1:-1] = q
    return pts


def mesh_bvh(V, F):
    """BVH of a polygon mesh (fan-triangulated) + tri->face map."""
    tris, owner = [], []
    for fi, f in enumerate(F):
        for k in range(1, len(f) - 1):
            tris.append((f[0], f[k], f[k + 1]))
            owner.append(fi)
    bvh = BVHTree.FromPolygons([tuple(p) for p in V], tris, all_triangles=True)
    return bvh, np.asarray(owner, dtype=int)


# --------------------------------------------------------------------------
# QA mesh with attributes / heat colours
# --------------------------------------------------------------------------
# field: (domain, good value, bad value) - colour runs blue (good) -> yellow -> red (bad)
FIELD_SPECS = {
    "flow_hf_deg": ("POINT", 0.0, 6.0),
    "flow_geo_deg": ("POINT", 0.0, 30.0),
    "spacing_ratio": ("POINT", 1.0, 1.7),
    "zigzag": ("POINT", 0.0, 1.0),
    "pole": ("POINT", 0.0, 1.0),
    "sj_min": ("FACE", 1.0, 0.3),
    "angle_dev": ("FACE", 0.0, 40.0),
    "aspect": ("FACE", 1.0, 3.0),
    "ortho_cos": ("FACE", 0.0, 0.5),
    "warp": ("FACE", 0.0, 30.0),
    "opp_edge_angle": ("FACE", 0.0, 25.0),
    "density_ratio": ("FACE", 1.0, 2.2),
    "dist_rel_h": ("FACE", 0.0, 0.5),
    "is_triangle": ("FACE", 0.0, 1.0),
    "is_ngon": ("FACE", 0.0, 1.0),
}


def _colormap(x):
    x = np.clip(np.nan_to_num(x, nan=0.0), 0.0, 1.0)[:, None]
    blue = np.array([0.10, 0.30, 0.85])
    yellow = np.array([0.98, 0.85, 0.15])
    red = np.array([0.85, 0.05, 0.05])
    lo = blue + (yellow - blue) * np.clip(x * 2, 0, 1)
    hi = yellow + (red - yellow) * np.clip(x * 2 - 1, 0, 1)
    return np.where(x < 0.5, lo, hi)


def write_qa_object(name, V, F, vertex_fields, face_fields, hide=True):
    """Mesh copy of the analysed geometry carrying qa_<field> float attributes
    and qac_<field> corner colour attributes (for Workbench 'Attribute' heat maps)."""
    coll = ensure_collection(QA_COLLECTION)
    obj = create_mesh_object(name, V, F, collection=coll)
    me = obj.data
    nl = len(me.loops)
    lv = np.empty(nl, dtype=np.int32)
    me.loops.foreach_get("vertex_index", lv)
    lt = np.empty(len(me.polygons), dtype=np.int32)
    me.polygons.foreach_get("loop_total", lt)
    lf = np.repeat(np.arange(len(me.polygons)), lt)
    for key, vals in list(vertex_fields.items()) + list(face_fields.items()):
        vals = np.asarray(vals, dtype=float)
        domain = "POINT" if key in vertex_fields else "FACE"
        a = me.attributes.new(f"qa_{key}", 'FLOAT', domain)
        a.data.foreach_set("value", np.nan_to_num(vals, nan=-1.0).astype(np.float32))
        spec = FIELD_SPECS.get(key)
        if spec is None:
            continue
        _, good, bad = spec
        x = (vals - good) / (bad - good)
        per_loop = x[lv] if domain == "POINT" else x[lf]
        cols = np.ones((nl, 4), dtype=np.float32)
        cols[:, :3] = _colormap(per_loop)
        ca = me.color_attributes.new(f"qac_{key}", 'FLOAT_COLOR', 'CORNER')
        ca.data.foreach_set("color", cols.ravel())
    if hide:
        obj.hide_viewport = True
        obj.hide_render = True
    return obj


def set_active_color(me, name):
    attr = me.color_attributes.get(name)
    if attr is None:
        raise KeyError(f"colour attribute {name} not found")
    for setter in (
        lambda: setattr(me.color_attributes, "active_color", attr),
        lambda: setattr(me.color_attributes, "active_color_name", name),
        lambda: setattr(me.color_attributes, "render_color_index", me.color_attributes.find(name)),
        lambda: setattr(me.color_attributes, "default_color_name", name),
    ):
        try:
            setter()
        except Exception:
            pass
    return attr
