---
name: quad-retopology
description: 在 Blender 中按目标形体设计、重拓扑或修整四边面网格：规划循环边与特征弧、关节支撑环、极点与加减线、边距疏密，追踪验收可续选的闭环与接口边数，度量边流、四边面质量与贴合，检查细分外观和形变；也用于评审已有布线及核对角色身体比例。仅在用户明确要求借鉴其他模型的布线时启用内置的参考布线子流程。Use for quad retopology (retopo), edge flow, edge loops and rings, pole placement, joint deformation loops, topology review and wireframe QA in Blender.
license: MIT
---

# 四边面布线与回路设计

先回答两个问题：这条线控制哪段形体，移动或弯曲时哪一侧需要展开？能在目标表面指出这些位置后，再决定连接关系和面数。若任务只要求评审或测量，交付可复查的判断和测量结果即可。

默认按下文从目标自身设计。只有用户明确要求参考其他模型的布线（如“按这个模型的肩环走线”“综合这几个网格的拓扑”），才读取[参考布线子技能](references/reference-flow/workflow.md)，并只用于指定区域。场景里附有其他模型，或用户只说参考其体型、比例或外观时，继续通用流程。

## 从形体到网格

1. **明确可编辑范围。** 目标形体与原模型只读，所有修改在工作副本中进行。在副本中标出开口、已有接口、受保护部件和可重建区，记录原有轮廓与对称方式。面数按用户约定的单位及阶段验收。半模四边面预算看基础半模，全身游戏三角面预算看导出时的整模与三角化结果。要求接近原模型时，把两者放在同一口径下计数，优先为转折和形变区保留密度。已成型的手足、甲缘等从可靠边界接入，保留原有连接、UV 和材质归属。
2. **在目标上定位。** 用不同方向的轮廓和局部截面标出峰、谷、折线、开口及关节的屈伸方向。给要保住的特征记下中心、跨度和走向。围住开口或需要独立控制的隆起可用闭环，有起止的骨脊或压痕可用开放弧。再沿形体生长方向、肌束或构件长轴画纵线，决定主线在哪里转向和接入邻区。
3. **先建主线，再铺面。** 在目标表面建立主环、特征弧及必要的支撑边。锁定共享边界的点序和边数，再用四边面接成连续的带。将加减线与转向安排在有足够面积的缓坡。活动折痕、尖锐轮廓和需要整圈编辑的边上，优先保住原走向。具体取舍见[回路构建与验证](references/loop-design.md)。铺面前用[拓扑规划与构建](references/topology-planning.md)核对各区域边数、奇偶和极点预算；检查不通过就改连接，不要指望后续滑点补救。
4. **分别修连接和间距。** 缺环、岔向邻区或极点扎堆时，重新安排局部面片的接法。路径已经正确但边长忽大忽小时，固定特征边，在目标面上沿路径滑点并逐排调整疏密：特征边放进 `FEATURE_*` 组只沿自身滑动，不许动的点放进 `LOCK`，用 `retopo_optimize.py --regions` 只动局部（原理与调参见[边流与曲面约束优化](references/edge-flow-and-optimization.md)）。滑点后不要再跑 Shrinkwrap 或 Smooth Vertices，它们会让点沿切向漂走。用裸线检查是否消除了无意义的折返，同时用细分外观检查是否抹平了原有凸度或压出了新沟。
5. **在交付网格上复核。** 从主环不同方位的边复选，核对是否选中同一条路径；把要求整圈可选的主环存为 `LOOP_*`、开放弧存为 `ARC_*`，用 `retopo_loops.py` 留下记录。对照目标截面复测尺寸，并检查与改动区相邻的主线。按用途查看剪影、细分表面和代表动作，把连通性、静态形状与已测试的形变分别记账。数值与出图见[验证与交付报告](references/validation-and-report.md)；数值合格不能代替逐张查看裸线框。有配色要求时，可在验收副本上按实际拓扑给回路面带着色，并附裸线视图。已认可的区域可用相同视角和剖面复核回归。

## 人体与角色

- 肩带、肋弓、骨盆、膝肘和肢干肌线的判断依据，以及腕踝接入既有手足的做法，见[人体解剖边流](references/anatomical-edge-flow.md)。先读当前改动区及其相邻一节，沿同一条主线检查跨区连接。
- 涉及实际尺寸、头身比、头肩宽度、颈长或试装观感时，见[身体比例与头身试装](references/body-proportions.md)。把测点、坐标方向、包含的部件和姿态写进结果。原尺寸、整体定标和头部局部缩放是三个不同的量，分别记录。

## 接口与交付状态

预留接口按已有配件的实际边界或用户规定的整圈边数制作。记录前后中线、首点、绕行方向和对应点，检查配对后的空隙与扭转。`retopo_loops.py --borders --start-near X Y Z` 默认从基础网格单独计算已启用的镜像，按焊接后的控制边列出各开口，再从离指定世界坐标最近的点编号。用开口位置和边序识别要接合的接口，核对其边数。用 `--mesh-mode evaluated` 检查包含细分在内的完整视口结果。试装阶段保留可编辑半模、镜像和独立部件，要求一体化交付时再在另一份副本焊接并复查。

## 脚本

脚本在本技能的 `scripts/` 目录。下文的 `<skill>` 指本技能目录，即 SKILL.md 所在的目录：Claude Code 中为 `${CLAUDE_SKILL_DIR}`，Codex 中通常为 `~/.codex/skills/quad-retopology`。后台命令使用 `blender -b <工作副本>.blend --python-exit-code 1 --python <skill>/scripts/<脚本> -- <参数>`，使未捕获的执行错误返回非零退出码。需要保存到工作副本的步骤加 `--save`。实时会话里先 `sys.path.insert(0, r"<skill>/scripts")`，再调用脚本的 `run()`。找不到 Blender 可执行文件时先问用户路径，不要猜。`retopo_loops.py` 与 `retopo_metrics.py` 默认都检查 `control` 阶段（基础网格加视口启用的镜像，不含细分等其他修改器），要看完整视口结果时加 `--mesh-mode evaluated`。首次使用可运行 `python scripts/selftest.py` 和 `blender -b --factory-startup --python-exit-code 1 --python scripts/blender_smoketest.py -- --out <目录>`。

| 脚本 | 作用 |
|---|---|
| `retopo_loops.py` | 追环线与并排边；验收 `LOOP_*` 闭环、`ARC_*` 开放弧；列出开口和接口的整圈边数 |
| `retopo_metrics.py` | 度量拓扑、边流、四边面与贴合。默认门槛判全局，`RG_` / `TZ_` 另列分区统计。用 `--gates` 为指定区域设门槛。门槛失败时写出报告并返回退出码 1 |
| `retopo_views.py` | 在同一网格阶段渲染裸线框、细分、热图和分区放大图。默认沿用 QA 对象记录的阶段和细分级数，裸线与热图可逐边对照 |
| `retopo_optimize.py` | 只动几何、不动连接的切向优化，再投影回目标；运行前自动存阶段快照 |
| `quad_patch.py` | 面片可行性检查、Coons 面片、分散式 3→1 过渡、N 边形中心极点填充、局部重建 |
| `retopo_core.py` / `retopo_fair.py` / `blender_io.py` | 纯 numpy 的度量、追环和优化器，以及 Blender 读写适配 |

```
blender -b work.blend --python-exit-code 1 --python <skill>/scripts/retopo_loops.py -- --retopo RETOPO --groups "LOOP_*" --arcs "ARC_*" --borders --out retopo_work/qa/it03/loops
blender -b work.blend --python-exit-code 1 --python <skill>/scripts/retopo_optimize.py -- --retopo RETOPO --target Target --label it03 --regions RG_shoulder_L --save
blender -b work.blend --python-exit-code 1 --python <skill>/scripts/retopo_metrics.py  -- --retopo RETOPO --target Target --out retopo_work/qa/it03/report --save
blender -b work.blend --python-exit-code 1 --python <skill>/scripts/retopo_views.py    -- --retopo RETOPO --out retopo_work/qa/it03/views --modes wire subd heat:flow_hf_deg --focus RG_shoulder_L
```

工作对象 `RETOPO` 保持单位变换。顶点组约定：`RG_<区域>`、`TZ_<a>__<b>`（过渡区）、`LOCK`、`FEATURE_<名>`、`LOOP_<名>`、`ARC_<名>`。每轮结果放进 `retopo_work/qa/itNN/`。
