# 验证、可视化检查与交付报告

（参考布线流程中对应阶段 10–11；从目标自身设计时同样适用。）

目录
1. 检查项与报告字段对照
2. 默认门槛与覆盖规则
3. 区域统计、异常值与问题定位
4. 可视化检查流程
5. 迭代记录
6. 最终报告模板

完成初步重拓扑后不要立即结束：几何、拓扑、边流、网格质量四方面都要检查，有问题就回到对应阶段。
连通、静态形状与动作形变分开记账（见[回路构建与验证](loop-design.md)）：数值门槛只覆盖前两项。
每个区域完成后的复审、回读和回归基线见[任务书与区域复审](task-brief.md)；本页是全身验收与报告的依据。

---

## 1. 检查项与报告字段对照

`retopo_metrics.py` 输出 `<out>.json`（全部数据）和 `<out>.md`（摘要与门槛表）。默认度量基础网格加视口启用的镜像，所用阶段记在 `object.mesh_mode`。`--subd` 从这个阶段开始细分。度量完整视口结果用 `--mesh-mode evaluated`，只看可编辑基础网格用 `--base-mesh`。两份报告的旧字段 `evaluated` 均表示编号来自求值网格，完整求值或启用镜像的控制网为真。

数值检查写完报告后，通过返回退出码 0，门槛未通过返回 1。无效门槛配置返回 2。其他 Python 执行错误可用 Blender 的 `--python-exit-code 1` 传给后台调用者。
`retopo_loops.py` 输出 `<out>.json/.md`，记录所查网格阶段、各组及开口的结果。默认检查镜像后的控制网。检查失败时命令行返回 1，查看 `problems` 和各组的 `ok/problems` 可定位未满足的请求。

| 检查 | 字段 |
|---|---|
| 指定主环是否为一条可续选的闭环、开放弧止于何处 | `retopo_loops.py --groups "LOOP_*" --arcs "ARC_*"`：`groups.<名>.ok/problems/traces[].ends` |
| 开口与接口的整圈边数、首点与走向 | `retopo_loops.py --borders [--start-near X Y Z]`：`borders[].edge_count/verts/centroid` |
| 四边面占比、三角面数量及位置、N-gon | `topology.quad_ratio/triangles/ngons`，`worst.topology_lists.triangles/ngons` |
| 非流形边/点、重复点/面、孤立点/边、退化面 | `topology.*`，具体索引在 `worst.topology_lists` |
| 面翻转（朝向不一致） | `topology.orientation_inconsistent_edges` |
| 自交 | 数值脚本不判定；在可视化与细分检查中重点看，必要时用 3D Print Toolbox 的 Intersections 在副本上检查 |
| 价数分布、极点分布与聚集 | `poles.valence_hist_*`，`poles.poles[]`（含位置、所在二面角），`poles.max_cluster_size` |
| 环线组织与连续性 | `edge_flow.paths/closed_loops/path_len_*`，与任务书的主环与主弧总表对照 |
| 边路径是否平滑、有无波动/锯齿/蛇形 | `edge_flow.hf_residual_*`，`dturn_*`，`zigzag_ratio`，`worst_paths` |
| 连续边段长度是否均匀 | `edge_flow.spacing_ratio_*` |
| 相邻边路径是否协调 | `quads.regular.opp_edge_angle_p95_deg`，`opp_edge_ratio_p95` |
| 顶点分布、边长变异、面积变异 | `scale.edge_length_cv`，`quads.*.area_cv`，`density.area_ratio_*` |
| 内角、宽高比、正交、剪切、扭曲、参数映射质量 | `quads.{all,regular,near_poles}.angle_*`，`aspect_p95`，`ortho_cos_p95`，`warp_p95_deg`，`sj_min/sj_p05` |
| 正向 / 反向表面距离、未覆盖区域 | `surface.forward_*`，`surface.backward`，`surface.uncovered_ratio` |
| 目标上被抹平或没覆盖的区块（凹坑被填平、凸起被削掉） | `surface.lost_clusters`（数量），`surface.lost_cluster_list[]`（中心、最大距离、顶点数、面积） |
| 测绘清单中的细节是否保住 | `--details <测绘>.json`：`details.lost`、`details.subd_lost`、`details.items[].retention` / `retention_subd`（同侧保留的深度 / 原深度）、`details.regions.<RG>` |
| 开口逐圈配对和新增破洞 | `details.openings_missing`、`details.openings_unexpected`、`details.openings[]`、`details.unexpected_opening_list[]`（世界中心、周长）。分叉或不闭合的边界在测绘中列于 `damaged_borders`，在成品报告中列于 `details.damaged_borders` |
| 测绘是否对应当前目标 | `details.survey_current`（0 = 目标改过，测绘已过期） |
| 细分后形态、收缩、夹痕 | `surface_subd.forward_vertices`，`surface_subd.lost_clusters`，`dihedral_p99_deg`，`dihedral_max_deg` |
| 各区域与过渡区 | `regions.RG_*`，`regions.TZ_*` |

## 2. 默认门槛与覆盖规则

| 门槛 | 默认 |
|---|---|
| N-gon、非流形边/点、朝向不一致、退化面、重复点/面、孤立点/边 | 0 |
| 三角面 | 0，或逐个说明理由 |
| Scaled Jacobian 最小值 / 5% 分位（全部四边面） | ≥ 0.30 / ≥ 0.60 |
| 规则四边面：直角偏差 p95 / 长宽比 p95 / 正交 \|cos\| p95 / 对边夹角 p95 | ≤ 25° / ≤ 2.0 / ≤ 0.26 / ≤ 15° |
| 边流高频摆动 p95 / 最大值 | ≤ 3° / ≤ 10° |
| 曲率变化 Δθ p95；锯齿率 | ≤ 5°；≤ 3% |
| 沿路径相邻边长比 p95；相邻面积比 p95 | ≤ 1.35；≤ 1.6 |
| 极点聚集（相连极点数） | ≤ 4（一个 3→1 单元的 4 个极点） |
| 正向距离 p95 / 反向距离 p95 / 反向最大（单位：平均边长） | ≤ 0.05 / ≤ 0.25 / ≤ 0.75 |
| 被抹平或未覆盖的区块 `surface.lost_clusters`（目标上离成品超过 0.25 平均边长的连片区域，且最远点超过 0.4 平均边长） | 0，或逐个说明 |
| 测绘细节丢失数：控制网 `details.lost`、交付细分级 `details.subd_lost`（给出 `--details` 时） | 0；放弃的细节在测绘 JSON 中标 `keep: false` 并写理由 |
| 应保留的开口缺失 / 成品意外多出的开口 | `details.openings_missing`、`details.openings_unexpected` 均为 0。有意封口时在目标条目标 `keep: false` 并写理由；有意新增的接口，在测绘清单 `openings` 中补录名称、`centroid`、`perimeter` 和用途，按实际位置验收 |
| 测绘与目标一致 `details.survey_current` | ≥ 1（过期时用同一 `--out` 重跑测绘，已填的名字和取舍会保留） |
| `LOOP_*` 闭环组、`ARC_*` 开放弧组（`retopo_loops.py`） | 全部 ok |

全局反向距离合格，不代表小细节都保住了：肚脐这类小凹坑只占目标面积的极小一部分，被抹平后几乎不影响 P95，最大值也可能低于门槛。冒烟测试里，一个直接跨过凹坑的网格反向 P95 为 0.025、最大 0.30（都过线），只有 `surface.lost_clusters` 和 `details.lost` 判它失败。所以要同时看 `surface.lost_cluster_list` 和 `details`。区块阈值以平均边长计，保留件很密时平均边长偏小，浅坑也更容易被报出；细节检查按测绘深度计，不受此影响。

对含宽度的细节，脚本在目标上固定外缘和较窄的内侧截面。每个截面的中心和两侧都沿同一方向取同侧交点，以两侧平均高度为基准量中心深度。控制网和交付细分级沿相同位置和方向复测，能区分坑底变浅、沟底变宽与整片表面的平移。检查范围限制在该细节附近，反向的薄片背面不计入。只有点、深度和法线的人工条目按点位移复核，在报告中标为 `point_offset`。

每项的 `retention` 和 `retention_subd` 取各采样保留率的 25% 分位，默认低于 0.5 就判丢失。需要更严格时可设 `min_retention`。`reference_depth`、`measured_depth` 和 `measured_depth_subd` 对应同一条最深有效基准截面，`reference_section` 记录三个世界坐标及测量方向。找不到可测截面时，报告会注明原因，该项须复核。一项肚脐实测中，独立固定截面量得原模 5.67 mm、控制网 5.01 mm、细分一级 1.79 mm。记录截面的位置、宽度和方向，复审时才能重现这个结果。`--subd` 设为交付级别，只交控制网时设为 0。细分整体收缩也会影响 `surface_subd.lost_clusters`，可按项目需要另设门槛。

目标里有不在本次范围内的部分（例如只拓扑身体，目标却带着头），这些部分会整块报成未覆盖区块。应先把目标限定到本次范围；做不到时在门槛文件里写明允许的数量和理由。中途复审用 `--review-region <组名>`；未建部分到整体验收时再判。只查单项可用 `--only-gates`（见[任务书](task-brief.md)第 5 节）。

测地转角的**绝对值**不是门槛：围绕开口、关节的环线本来就该弯，被限制的是无意义的高频摆动和曲率突变。
支撑边有意收紧的折痕、甲缘等局部，长宽比与面积比可能超限；在报告中按区域说明即可，不要为了过门槛把支撑边推开。

完整列表在 `retopo_core.DEFAULT_GATES`、`retopo_metrics.SURFACE_GATES` 与 `retopo_metrics.DETAIL_GATES`。
模型确有需要时用 `--gates gates.json` 覆盖，例如：
```json
{"quads.regular.aspect_p95": 3.0, "surface.backward.max": 1.2, "quads.all.sj_min": [">=", 0.35]}
```
单个数值表示上限。成对写法接受 `<=` 或 `>=` 和有限数值。顶点坐标出现 NaN 或无穷大时，脚本报告对应顶点并停止；已有度量算出非有限值时，该门槛失败。

任何放宽都要在报告“门槛调整”一节写明理由（例如：指甲区域刻意使用方向性长条面；
细于网格分辨率的皱纹将烘焙到法线贴图，因此反向最大距离放宽）。没有理由的放宽等于降低标准。

三角面数量属于人工验收项。若保留三角面，在报告中逐个列出位置与用途。需要自动限制数量时，可在门槛文件中显式设置 `"topology.triangles": 0`。

## 3. 区域统计、异常值与问题定位

默认门槛针对全模型。关节或过渡区有局部验收要求时，展开 `regions` 核对该区实测值，也可在 `--gates` 文件中给具体字段设置门槛，例如 `"regions.RG_shoulder_L.hf_residual_p95_deg": 3.0`。区域名可以含点（如 `RG_arm.L`），写法相同。显式给出的门槛取不到数值时判为失败，门槛表的结果列注明原因；常见原因是区域名写错，或该区没有这项指标的样本。默认门槛缺少数据时仍记为 n/a，不影响结论。报告中数值缺失的区域应标为未测。

- `regions` 给出每个组的面数、面形、极点、摆动、锯齿率及间距比。指定目标时，`regions.<RG>.forward_vertices.p95` 只统计该组顶点，距离以同阶段整身平均边长为单位。区域复审检查与该组相交的极点簇；跨过组界的簇按整簇大小报告。给出测绘清单时还须通过目标签名与本区待复核项检查。
- `worst` 给出最差的顶点/面（索引 + 世界坐标），以及最差的边路径（顶点序列）；
- `RETOPO_QA` 集合里的 `<retopo>_QA` 网格带 `qa_*` 数值属性和 `qac_*` 颜色属性，可在视口用
  Attribute 着色直接看热力图，也可交给 `retopo_views.py --modes heat:<field>` 渲染。

需要标出问题位置时，可在工作对象上建 `QA_flagged` 顶点组（`bio.set_vertex_group`）。

保留了不可修改的部件（如原手足）时，它们的样本会拉低整身统计。用 `RG_` 组把新建区和保留件分开，分别报告；说明哪些整身超限只来自保留件，新建区自身的结果另列。

## 4. 可视化检查流程

```
blender -b work.blend --python scripts/retopo_views.py -- --retopo RETOPO --out retopo_work/qa/iterNN/views \
  --views front back left right oblique_fl oblique_br \
  --modes wire smooth subd heat:flow_hf_deg heat:spacing_ratio heat:sj_min heat:dist_rel_h \
  --focus RG_eye_L TZ_cheek_L__mouth
```
线框、热图和局部取景沿用最近一次生成 QA 对象时的网格阶段，细分图在该阶段上应用记录的细分级数。单独出图且没有 QA 记录时，默认取控制网、细分两级。可用 `--mesh-mode base|control|evaluated` 与 `--subd N` 指定阶段和级数，出图清单 `views_index.json` 记录实际设置。

热图须先在相同阶段运行 `retopo_metrics.py`，跨进程使用时加 `--save` 保存 QA 对象。旧 QA 对象缺少阶段信息、控制网几何已编辑，或贴合热图所用的目标变动时，重新度量后再出图。

至少覆盖：正/侧/后/主要斜视图；实体 + 线框叠加（背面网格被遮挡，只看可见表面布线）；平直与平滑着色；
高曲率区域与每个过渡区的放大图；细分曲面形态；必要的热力图。

看图时逐项问：
- **wire**：每条连续边线是否顺滑？有没有左右摆动、折线感、局部方向突变？相邻平行线是否协调？
  沿主线的点距与相邻面带的宽度是否渐变？过渡区（含借用参考走向之处）能否顺接两侧主线？极点是否在计划的位置？
- **subd**：有无夹痕、尖刺、收缩、局部塌陷？轮廓是否与目标一致？
- **heat**：红色区域是否与数值报告的 `worst` 一致？是否集中在某个极点或过渡区（→ 拓扑问题）？

**必须真正打开图片查看**（用所在客户端的看图功能，如 Codex 的图片查看、Claude Code 的 Read 工具），不能只看数值或只看平滑着色外观。
数值良好但实际布线仍明显歪斜、杂乱或有无意义波动，任务就没有完成。

## 5. 迭代记录

每轮一个目录：
```
retopo_work/qa/iter03/
  optimize_log.json   优化器每步能量（E_total、各分项、回退数、投影失败数）
  report.json / .md   数值报告与门槛
  views/*.png         截图
  notes.md            这一轮改了什么（拓扑还是几何）、为什么、结果如何
```
在同一模型和网格阶段比较各轮。挑候选时，先在同一视角核实主线仍贴住形体、接缝顺接，且面数在约定范围内，再比较细节和贴合。若提分来自把整条肢围翻倍，导致原本平顺的宽面长出一排极点，保留上一版的接线并局部重铺失真的特征。没有达到交付要求时，提供可编辑的在制副本并标出待修部位，继续施工。

在 Blender 内直接调用 `retopo_metrics.run()` 时，失败结果会正常返回。读取返回报告的 `passed`、`gate_scope` 和具体失败项来决定回到哪一步。命令行则会在写出失败报告后返回退出码 1。两种入口都可以为失败候选出图定位问题；整体验收、局部分区和单项诊断的结论分开记录。

## 6. 最终报告模板（`retopo_work/report.md`）

```markdown
# 重拓扑质量报告 - <模型名>

## 1. 交付物
- 重拓扑对象：RETOPO（文件：<name>_retopo_work.blend）；可编辑半模 / 镜像 / 独立部件的状态
- 原始目标（及参考，如有）：<对象名列表>，未修改（说明如何保证）
- 阶段快照：RETOPO_S01_build … RETOPO_Snn_final

## 2. 区域方案
| 区域 | 主线与支撑（控制哪段形体） | 来源（目标自身设计 / 用户指定的参考路径） | 理由 |

## 2a. 细节清单处置结果
| 编号 | 名称 | 处置 | 做法 | 控制网保留深度 | 交付细分级保留深度 | 结论 |

开口：| 编号 | 名称 | 保留 / 有意封上 / 计划新增及理由 | 配对结果及意外多出的开口 |

## 2b. 区域复审与回归
| 区域 | 复审轮次 | 结论 | 回归基线项与最终复测值 |

## 3. 过渡设计
| 过渡区 | 两侧边数 | 模式（如 2 x 分散 3->1） | 宽度（行） | 极点 | 结果指标 |

## 3a. 回路、接口与形变
| 部位 | 连通（retopo_loops 结果） | 静态形状（截面 / 剖面复测） | 形变（测试的姿态与条件） | 状态：通过 / 待修 / 未测 |

## 4. 统计
- 顶点 / 边 / 面 / 四边面 / 三角面 / N-gon / 四边面占比
- 价数分布（内部、边界），极点清单（位置、价数、目的）

## 5. 质量结果（全模型 + 分区域，含门槛表）
- 边流：摆动 p95/最大、曲率变化 p95、锯齿率、间距比
- 四边面：SJ 最小/5%、直角偏差、长宽比、正交度、对边夹角
- 密度：相邻面积比
- 几何拟合：正向/反向距离（均值、p95、最大，单位平均边长）、未覆盖比例、细分后收缩与夹痕

## 6. 可视化
- 各视图截图列表（路径），关键过渡区放大图，热力图

## 7. 门槛调整与三角面说明
## 8. 仍存在的缺陷、限制及原因
## 9. 使用的脚本、参数与自定义算法
```
