# 拓扑规划、构建与过渡区设计

（参考布线流程中对应阶段 3–6；从目标自身设计时同样适用。）

目录
1. 把网格当作拓扑图
2. 规划文档模板
3. 可行性检查（建网格之前）
4. 四边面、极点与三角面规则
5. 拓扑优先的构建方法（QuadLayout）
6. 过渡区设计
7. 局部重建与修改连接关系

---

## 1. 把网格当作拓扑图

高质量四边面网格可以看成一组**四边形面片（patch）**：面片内部是规则网格（全部价数 4），
面片的边界由连接极点的“分隔线”组成，极点只出现在面片角上。由此得到几条硬规律：

- **条带守恒**：沿一条四边面条带（quad strip）前进，横穿它的边数不变。想在某处增加/减少
  环线，必须引入极点（过渡单元）。
- **边界一致**：相邻区域共享的边界，两侧边数必须完全相同——这是规划阶段就要定下的整数，
  不是建完网格再去缝。
- **极点即结构**：价数 3 极点适合凸角、环线汇合；价数 5 极点适合分流、绕开口、转向。
  三价顶点 ≠ 三角面，全四边面拓扑中三价/五价顶点是正常的结构元素。
- **先图后点**：先确定“哪些点相连”，再算“点在哪里”。不要先铺一堆局部四边面再随机连接、
  填洞和修补。

## 2. 规划文档模板（写入 `plan.md`）

```yaml
target_edge: 1.0 cm            # 基础目标边长；细节区单独给值，渐变而非突变
directions:                     # 两组主网格方向（每个区域说明）
  RG_cheek_L: [沿颧骨向嘴角, 垂直于前者]
regions:                        # scheme：参考布线时写来源与取舍；从目标自身设计时写主线控制的形体
  - id: RG_eye_L
    scheme: "沿眼睑开口建主环，在眼睑厚度转折处增加支撑"
    loops: 6 rings around the opening
    edge: 0.6 cm
  - id: RG_cheek_L
    scheme: "沿颧骨坡面导向嘴角，将收线放在较宽缓的面颊区"
loops:                          # 需要整圈续选的主环与开放弧 -> LOOP_* / ARC_* 顶点组，用 retopo_loops.py 验收
  - { group: LOOP_eye_L_3, closed: true, edges: 16, purpose: "眼眶整圈编辑" }
  - { group: ARC_nasolabial_L, closed: false, ends: ["鼻翼上方 5 极点", "嘴角外侧消隐处"] }
boundaries:                     # 两侧必须一致的边数
  - { between: [RG_eye_L, RG_cheek_L], segments: 16 }
poles:
  - { near: "外眼角下方 1 环", valence: 5, purpose: "眼环汇入面颊纵向边流" }
transitions:
  - { id: TZ_cheek_L__mouth, from: 12, to: 8, rows: 3, pattern: "2 x spread 3->1" }
features: [FEATURE_jaw_L, FEATURE_lip_upper, FEATURE_nostril_L]
protect: [ear helix silhouette, lip line]
```

## 3. 可行性检查（建网格之前）

1. **奇偶约束**：全四边面片满足 4F = 2E_内 + E_边界，所以任何要填成四边面的闭合边界，
   边数总和必须是偶数。奇数 → 改某条边界的边数，或把那条多余的边移到相邻面片。
2. **四边面片**（边数 b, r, t, l 依次为下、右、上、左）：
   - b = t 且 l = r → 规则网格，无极点；
   - 一对相等、另一对差为偶数 2k → 过渡面片，需要 k 个 3→1 单元（每个单元 2 个三价 +
     2 个五价极点），过渡宽度至少 2 行；
   - 两对都不等 → 用一条内部曲线把面片拆成规则部分 + 过渡部分，或用 3/5 极点对改变环线走向；
   - 两个差都是奇数 → 必须有一条环线在面片内拐弯（环线重定向）。
3. **N 边形区域**（3、5、6 边）：中心放一个价数 N 的极点，从中心向每条边引辐条，
   要求 第 i 边边数 = s(i−1) + s(i+1)（s 为辐条边数），解出的 s 必须是 ≥1 的整数。
4. **极点预算**：对四边面网格，Σ_内部点 (4 − 价数) + Σ_边界点 (3 − 价数) = 4χ
   （χ 为欧拉示性数：闭合类球体 2、环面 0、单边界圆盘 1）。例如封闭的类球体模型，三价极点
   至少比五价多 8 个。计划里的极点总账必须满足这个等式，否则一定有地方会被迫出现意外极点或三角面。

```python
import quad_patch as qp
qp.check_patch([12, 3, 8, 3])   # {'ok': True, 'pattern': 'transition_t', 'notes': [...]}
qp.check_patch([5, 4, 4, 4])    # 奇数总和 -> ok False 并说明原因
qp.ngon_spokes([4, 4, 4])       # [2, 2, 2]
```
规划没过检查就不要开始建网格。不能指望位置优化弥补拓扑条件。

## 4. 四边面、极点与三角面规则

**四边面组织**：每个四边面都要属于所在区域的排列规律，与邻面共同构成连续的网格方向。禁止：
为凑四边而随意连点；无结构意义的边线转折；扭曲/凹陷/自交/近退化/极端狭长的面；
不必要的螺旋；无目的的边流中断；为填剩余空间而产生的杂乱面。

**极点**：规则区内部全部价数 4。改变方向、调整环线数、处理复杂结构时才用 3/5 极点，每个都要有
目的。避免：不必要的高价数（≥6）顶点；多个极点挤在一小块（一个 3→1 单元的 4 个极点
是允许的最大聚集）；极点落在轮廓线、高曲率处或主要变形区；用一堆极点掩盖规划不足。
`retopo_metrics.py` 的 `poles.poles[].max_dihedral_deg` 可以帮助发现压在折边上的极点。

**三角面**：只有当合理的全四边方案会造成更严重缺陷时才少量使用。不得用三角面解决：
边界边数不一致、环线数不同、边流接不上、规划不完善、算法剩下的空隙。最终若有三角面，
报告中逐个写明位置、用途、为何没有更好的四边方案。

## 5. 拓扑优先的构建方法（QuadLayout）

### 5.1 在目标表面上得到特征线 / 主环线
- 在目标上放 `LM_<名>` 空物体作为 landmark（新增对象，不改目标）；或读取用户在目标上选中的
  边链坐标（只读）。
- 用 `blender_io.surface_polyline(projector, control_points)` 在 landmark 之间生成贴合
  表面的折线（反复“重采样 → 最近点投影 → 轻微平滑”）。

### 5.2 组装面片
```python
import sys; sys.path.insert(0, r"<skill>/scripts")
import bpy, numpy as np, blender_io as bio, quad_patch as qp

proj = bio.SurfaceProjector(bio.get_mesh_object("Target"))
L = qp.QuadLayout()
for name in ["a", "b", "c", "d"]:                       # LM_a ... LM_d 是放在目标表面的空物体
    L.corner(name, bpy.data.objects["LM_" + name].matrix_world.translation)

def curve(name, a, b, segments):
    """贴着目标表面从角点 a 到 b 的边界曲线；segments 取自规划（两侧必须一致）。"""
    pts = bio.surface_polyline(proj, [L.V[L.corners[a]], L.V[L.corners[b]]])
    return L.curve(name, a, b, segments, points=pts[1:-1])

curve("ab", "a", "b", 12)      # 下
curve("bc", "b", "c", 3)       # 右
curve("dc", "d", "c", 8)       # 上（12 -> 8：两个分散的 3->1 单元）
curve("ad", "a", "d", 3)       # 左
L.patch("ab", "bc", "dc", "ad", name="TZ_cheek__mouth")   # 自动选择规则网格或过渡
# 3/5/6 边区域：L.ngon_patch(["s0", "s1", "s2"], name="RG_corner")
for row in L.patch_log:
    print(row)                                            # 写进 plan.md

V, F = L.arrays()
obj = bio.create_mesh_object("RETOPO", V, F)
bio.recalc_normals(obj)
```
然后 `retopo_optimize.run("RETOPO", "Target", project_first=True, label="build")`，
再跑一次 `retopo_metrics`。边界曲线方向约定：每个面片的 下→右→上→左 从外侧看逆时针。

### 5.3 也可以手工/用 bmesh 构建
Grid Fill、Bridge Edge Loops、逐面绘制都可以，前提是严格执行规划（边数、极点位置），
建完立刻用 `retopo_metrics.py` 核对价数分布和极点清单与计划是否一致。

## 6. 过渡区设计

先沿目标上的接口核对起点、点序、边数、两族边流的方向和逐排疏密。若这些条件已相容，共用有序边界即可。从两侧分别追一遍接入的主线，确认衔接后的真实路径。

### 6.1 建立过渡区
若边数、点位对应、方向或密度不相容，划出能容纳转向或加减线的面带（`TZ_<a>__<b>` 顶点组）。按选用的过渡单元和目标坡面决定带宽，使进入与离开该区的线都能顺接。必要时移动区域边界，重分配两侧采样，或舍弃会截断主环的局部走线。

### 6.2 兼容性计算（先算再建）
边界顶点数与顺序、边界边数、两侧环线一一对应关系、边流方向差、密度差、可用空间、
全四边可行性（第 3 节）、需要的极点及位置。条件不满足时改规划，不要靠移动顶点掩盖。

### 6.3 环线数调整的模式
优先使用结构化的四边面过渡，并**分散**在过渡区内，而不是集中在一条线上：

分散式 3→1 单元（`quad_patch.transition_patch_uv` 自动放置，单元之间至少隔 2 个规则列）：
```
B0 ───────────── B1        上：1 段
│ ╲             ╱ │
│   P ───────── Q │        P、Q：三价极点
│   │         │   │        B0、B1：在网格中成为五价极点
A0──A1───────A2──A3        下：3 段
```
4→2 单元（3 个内部点，X、Y 三价，P 四价）：
```
B0──────────B1──────────B2
│ ╲         │         ╱ │
│   X───────P───────Y   │
│   │       │       │   │
A0──A1──────A2──────A3──A4
```
其他常用手段：环线汇入与分流（五价极点）、3/5 极点对实现环线重定向（不改变两侧边数而改变走向）、
四边面环线终止结构、按 1→2 / 2→1 的比例逐行渐变密度。

禁止：大量四边面在一行内突然收缩/拉伸/倾斜；多条边汇聚到单个顶点；用三角面填补边数差。

### 6.4 过渡区的联合优化
连接完成后对整个过渡区**和两侧相邻网格**一起优化：
`retopo_optimize.run(..., regions=["TZ_a__b", "RG_a", "RG_b"])`，而不是只动接缝上的几个点。
达标标准：拓扑正确、边流方向渐变、路径平滑、间距与面积渐进、无明显扭曲、无多余复杂度、
看不出拼接痕迹。多次位置优化仍不达标 → 回到拓扑设计重建该区。

## 7. 局部重建与修改连接关系

拓扑问题要改连接关系，常用操作（bmesh）：
- `bmesh.ops.rotate_edges`：旋转边，修正局部对角走向；
- `bmesh.ops.dissolve_edges` / `dissolve_verts`：去掉多余环线或极点（注意可能产生 N-gon）；
- `bmesh.ops.subdivide_edgering`：在条带上加环线；
- **整块重建**（最可靠）：删除问题区域的面，以洞口边界为边重新填充：

```python
V, F, _ = bio.object_arrays(obj)                 # 基础网格（无修改器）
bad = set(face_indices_of_TZ)                    # 例如 TZ_ 组完全覆盖的面
kept = [f for i, f in enumerate(F) if i not in bad]
L = qp.QuadLayout.from_mesh(V)
L.curve_from_indices("b", bottom_vertex_chain)   # 洞口边界按规划拆成 4 条边
L.curve_from_indices("r", right_chain)
L.curve_from_indices("t", top_chain)
L.curve_from_indices("l", left_chain)
L.patch("b", "r", "t", "l", name="TZ_rebuilt")
V2, F2 = L.arrays()
V2, F2, _ = qp.compact_mesh(V2, kept + F2)       # 去掉旧的内部顶点
new = bio.create_mesh_object("RETOPO_rebuild", V2, F2)
bio.recalc_normals(new)
```
注意：`compact_mesh` 会重新编号顶点，原对象上的顶点组需要按 `old_to_new` 映射后重建
（`bio.set_vertex_group`）。重建后先快照，再优化、再验证。
