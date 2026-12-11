---
name: quad-retopology
description: 在 Blender 中按目标形体设计、重拓扑或修整四边面网格：先测绘目标的细节与曲率并写任务书，按区域规划循环边与特征弧、关节支撑环、极点与加减线、边距疏密，逐区施工与复审；追踪验收可续选的闭环与接口边数，度量边流、四边面质量、贴合与细节保留，检查细分外观和形变；也用于评审已有布线及核对角色身体比例。仅在用户明确要求借鉴其他模型的布线时启用内置的参考布线子流程。Use for quad retopology (retopo), edge flow, edge loops and rings, pole placement, joint deformation loops, topology review and wireframe QA in Blender.
license: MIT
---

# 四边面布线与回路设计

先回答两个问题：这条线控制哪段形体？移动或弯曲时哪一侧需要展开？能在目标表面指出这些位置后，再决定连接关系和面数。若任务只要求评审或测量，交付可复查的判断和测量结果即可。

默认按下文从目标自身设计。只有用户明确要求参考其他模型的布线（如“按这个模型的肩环走线”“综合这几个网格的拓扑”），才读取[参考布线子技能](references/reference-flow/workflow.md)，并只用于指定区域。场景里附有其他模型，或用户只说参考其体型、比例或外观时，继续通用流程。

## 工作方式

整模重拓扑或同时改多个区域时，按以下五步进行。任务书 `retopo_work/brief.md` 是唯一的计划和进度记录，写法见[任务书、区域任务与复审](references/task-brief.md)，模板见 `assets/task-brief-template.md`。只修一个区域时，可以从第 4 步开始，但同样要先回读该区卡片，并补齐该区的测绘数值。

1. **测绘目标。** 先看原模实体、裸线和动作所需的转折，区分可直接保留的连接与需重建的面带。用 `retopo_survey.py` 查漏细节、开口和破损边界。在目标上核实每条候选起伏，连续坡面上的多个测点可以共用一条主线。弦高面数是几何估计；可编辑控制网的预算还要考虑原面数、特征跨度和动作。
2. **写全局任务书。** 写明以下内容，并生成 `retopo_work/gates.json`：
   - 范围与交付阶段；
   - 细节逐项处置（保留或放弃，放弃要写理由）；
   - 两族主边流、主环与主弧总表、区域划分与共享边界边数；
   - 各区疏密的依据、极点与 3→1 预算；
   - 动作要求。
3. **把主线做成可编辑的粗控制网。** 在原表面描出要表达的峰谷、褶线和穿过邻区的主线。先用少量面带接通一个最难的交汇处及其两侧，例如从下腹沿腹股沟经过会阴接向臀下。斜看裸线，沿主线与旁边的面带各追一遍。两侧共用同一串有序顶点；发现需要沿整圈排出收线单元时，趁网格稀疏重分两侧边数、调转主线或移动接缝。具体做法见[从形体线建面带](references/topology-planning.md#51-在目标表面上得到特征线--主环线)。
4. **逐区施工与复审。** 开工或恢复上下文时，回读任务书的全局约束、本区卡片和已验收邻区的接线基线。粗网走向成立后，再给真实转折加支撑。用 `retopo_metrics.py --review-region <组名>` 查本区边流、极点、面形和贴合。打开包含接缝两侧的裸线图，检查平缓面有没有一排菱形收线、纵线横跳或间距骤变。发现这些问题就退回粗网改接法，再测细节深度。用任务书保留前后图和复测值。
5. **整体验收与回归。** 合并或加密后，重跑跨区主线、线框、细分和动作检查。候选仍出现成排收线、主线离开应控制的形体或关键动作失败时，状态写“需返工”，继续修对应的连接。只有实际通过或用户明确接受的例外才能计入完成。各项结果记录在[验证与交付报告](references/validation-and-report.md)。

## 布线原则

- **每条线和每个极点都要有依据。** 主环、主弧对应测绘出的骨脊、褶线、开口或隆起；支撑边对应要保持的转折宽度；极点对应必须改变环数或方向的位置。写不出依据的线和极点不要加。
- **关节不套模板。** 骨性环的大小和位置来自截面实测；屈侧按压缩、伸侧按展开分别安排行距。肢段纵线绕过关节继续，关节上下的环数保持一致。只有突起在测绘中清楚可见，或用户要求整圈编辑时，才做独立闭环；否则用开放弧带起已有横环。
- **3→1 少用，并列入预算。** 先考虑环线改向、在宽缓面终止或整体换密度。必须收线时，把单元分散到宽缓面，避开隆起顶部、褶线、骨脊、剪影和肢干中段。
- **疏密随形体和动作变化。** 曲率大、细节窄、剪影转折处和高频运动区加密，大面积平缓区放宽。突出的骨脊（如锁骨）用一条主线加两侧支撑。屈曲区要在压缩侧留足可折叠的排数，主线连续穿过，极点移出褶线和运动路径。
- **先建主线，再铺面。** 锁定共享边界的点序和边数后，再用四边面接成连续的带。铺面前用[拓扑规划与构建](references/topology-planning.md)核对边数、奇偶和极点总账；检查不通过就改连接，不要指望后续滑点补救。环线和弧线的接法见[回路构建与验证](references/loop-design.md)。
- **先修连接，再修间距。** 缺环、岔向邻区或极点扎堆时，重新安排局部面片的接法。路径正确但边长不匀时：
  - 特征边放进 `FEATURE_*` 组，只沿自身滑动；不许动的点放进 `LOCK`；
  - 用 `retopo_optimize.py --regions` 只在局部、沿目标面滑点，原理见[边流与曲面约束优化](references/edge-flow-and-optimization.md)；
  - 滑点后不要再跑 Shrinkwrap 或 Smooth Vertices，它们会让点沿切向漂走。
- **数值合格不能代替看图。** 逐张查看裸线框和细分图。全局贴合合格也可能已经抹平了小凹坑，细节清单要逐项核对。

## 人体与角色

先读[人体解剖边流总则](references/anatomical-edge-flow.md)，再读当前区域的卡片。卡片按同一结构写成：先量什么、必备主线、布线、疏密、与邻区衔接、常见错误、复审清单和案例数值。改动跨区主线时，相邻卡片也要读。

| 区域 | 卡片 |
|---|---|
| 锁骨、肩帽、肩胛与腋下 | [肩带](references/body-regions/shoulder-girdle.md) |
| 胸前、乳房与肋弓 | [胸廓](references/body-regions/chest-and-ribcage.md) |
| 颈、腹、肚脐、腰与背 | [腹背与颈](references/body-regions/abdomen-back-neck.md) |
| 腹股沟、会阴、臀下缘与臀沟 | [骨盆与髋](references/body-regions/pelvis-and-hip.md) |
| 大腿、髌骨、膝窝与小腿 | [下肢](references/body-regions/leg-and-knee.md) |
| 上臂、鹰嘴、肘窝与前臂 | [上肢](references/body-regions/arm-and-elbow.md) |
| 保留的手足、甲面与腕踝口 | [手足与接口](references/body-regions/hands-feet-interfaces.md) |

涉及实际尺寸、头身比、头肩宽度、颈长或试装观感时，见[身体比例与头身试装](references/body-proportions.md)。把测点、坐标方向、包含的部件和姿态写进结果。原尺寸、整体定标和头部局部缩放是三个不同的量，分别记录。

## 接口与交付状态

预留接口按已有配件的实际边界或用户规定的整圈边数制作。记录前后中线、首点、绕行方向和对应点，检查配对后的空隙与扭转。

`retopo_loops.py --borders --start-near X Y Z` 默认从基础网格单独计算已启用的镜像，按焊接后的控制边列出各开口，再从离指定世界坐标最近的点开始编号。用开口位置和边序识别要接合的接口，核对其边数。要检查包含细分在内的完整视口结果时，用 `--mesh-mode evaluated`。

试装阶段保留可编辑半模、镜像和独立部件；要求一体化交付时，再在另一份副本焊接并复查。

## 脚本

脚本在本技能的 `scripts/` 目录。下文的 `<skill>` 指本技能目录，即 SKILL.md 所在的目录：Claude Code 中为 `${CLAUDE_SKILL_DIR}`，Codex 中通常为 `~/.codex/skills/quad-retopology`。

- **后台运行**：`blender -b <工作副本>.blend --python-exit-code 1 --python <skill>/scripts/<脚本> -- <参数>`。`--python-exit-code 1` 使未捕获的执行错误返回非零退出码。需要把结果保存到工作副本的步骤加 `--save`。
- **实时会话**：先 `sys.path.insert(0, r"<skill>/scripts")`，再调用脚本的 `run()`。
- 找不到 Blender 可执行文件时，先问用户路径，不要猜。
- `retopo_loops.py` 与 `retopo_metrics.py` 默认都检查 `control` 阶段，即基础网格加视口启用的镜像，不含细分等其他修改器。要看完整视口结果时加 `--mesh-mode evaluated`。
- 首次使用可运行 `python scripts/selftest.py` 和 `blender -b --factory-startup --python-exit-code 1 --python scripts/blender_smoketest.py -- --out <目录>`。

| 脚本 | 作用 |
|---|---|
| `retopo_survey.py` | 输出起伏细节、开口、边长与面数估计及放大图。在同一 `--out` 重跑可迁移旧清单，继承能配对的名字和取舍。对不上的旧决定留在 `merged_from_previous` 供复核 |
| `retopo_loops.py` | 追环线与并排边；验收 `LOOP_*` 闭环、`ARC_*` 开放弧；列出开口和接口的整圈边数 |
| `retopo_metrics.py` | 默认检查整网；`--review-region RG_name` 复审一个施工区，`--only-gates --gates <文件>` 单查指定指标。`--details` 可复核同一截面在控制网和交付细分级的深度，以及缺失和意外新增的开口。门槛失败时写出报告并返回退出码 1 |
| `retopo_views.py` | 在同一网格阶段渲染裸线框、细分、热图和分区放大图。默认沿用 QA 对象记录的阶段和细分级数，裸线与热图可逐边对照 |
| `retopo_optimize.py` | 只动几何、不动连接的切向优化，再投影回目标；运行前自动存阶段快照 |
| `quad_patch.py` | 面片可行性检查、Coons 面片、分散式 3→1 过渡、N 边形中心极点填充、局部重建 |
| `retopo_core.py` / `survey_core.py` / `retopo_fair.py` / `blender_io.py` | 纯 numpy 的度量、追环、测绘和优化器，以及 Blender 读写适配 |

```
blender -b work.blend --python-exit-code 1 --python <skill>/scripts/retopo_survey.py   -- --target Target --out retopo_work/survey/target
blender -b work.blend --python-exit-code 1 --python <skill>/scripts/retopo_loops.py    -- --retopo RETOPO --groups "LOOP_*" --arcs "ARC_*" --borders --out retopo_work/qa/it03/loops
blender -b work.blend --python-exit-code 1 --python <skill>/scripts/retopo_optimize.py -- --retopo RETOPO --target Target --label it03 --regions RG_shoulder_L --save
blender -b work.blend --python-exit-code 1 --python <skill>/scripts/retopo_metrics.py  -- --retopo RETOPO --target Target --details retopo_work/survey/target.json --subd 1 --review-region RG_shoulder_L --out retopo_work/qa/it03/shoulder
blender -b work.blend --python-exit-code 1 --python <skill>/scripts/retopo_metrics.py  -- --retopo RETOPO --target Target --details retopo_work/survey/target.json --subd 1 --gates retopo_work/gates.json --out retopo_work/qa/it03/report --save
blender -b work.blend --python-exit-code 1 --python <skill>/scripts/retopo_views.py    -- --retopo RETOPO --out retopo_work/qa/it03/views --modes wire subd heat:flow_hf_deg --focus RG_shoulder_L
```

工作对象 `RETOPO` 保持单位变换。顶点组约定：`RG_<区域>`、`TZ_<a>__<b>`（过渡区）、`LOCK`、`FEATURE_<名>`、`LOOP_<名>`、`ARC_<名>`。文件约定：任务书 `retopo_work/brief.md`，门槛 `retopo_work/gates.json`，测绘 `retopo_work/survey/`，每轮结果 `retopo_work/qa/itNN/`。
