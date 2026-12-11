# quad-retopology · 四边面重拓扑与布线技能

这是一个给 AI 编程助手用的 Agent Skill，适用于 **Codex** 和 **Claude Code**。它让 AI 在 Blender 里对**已有模型**重新铺四边面，并按规则规划和检查布线：循环边怎么走、极点放在哪里、各处疏密的依据，以及完成后的量化验收和出图检查。

## 使用前请先读

> [!IMPORTANT]
> **这是拓扑与布线技能，不能从零建模。**
> 你需要先有一个成型的目标模型，可以是雕刻、扫描、高模或旧网格。技能只在这个模型的表面上重新铺四边面、调整边流、检查结果。它不会雕刻形体、设计角色，也不会生成新模型。
>
> **布线只能尽量按符合拓扑规则的方式进行。**
> 技能提供的是规则、检查脚本和工作流程，真正动手布线的仍是大模型。结果好坏取决于模型本身的能力，也取决于你的指导。
>
> **使用者自己要懂布线。**
> 如果不了解循环边、极点、关节变形环、加减线这些机制，只对 AI 说一句“帮我拓扑得好看点”，结果多半不尽人意。效果最好的用法是：由你说清楚哪里要环、环多少条边、哪里允许加减线；AI 负责执行和测量；你逐区看线框纠正。

## 功能

- **布线规则**：从目标形体出发定主环、特征弧和支撑边；关节变形环、极点和加减线放在哪里；疏密怎么分配。
- **人体边流总则**：肩带、肋弓、骨盆、膝肘、肢干肌线，以及腕踝如何接入已有的手足。还包括身体比例与头身试装的测量方法。
- **规划与构建**：边数奇偶、极点总账、Coons 面片、分散式 3→1 过渡、N 边形中心极点填充。
- **验收**：
  - 追环验收 `LOOP_*` / `ARC_*` 顶点组，核对接口边数；
  - 度量边流平滑度、四边面质量、表面贴合和细分后形态；
  - 支持按 `RG_*` 区域设门槛；
  - 渲染裸线框、细分外观和热力图。
- **切向优化**：只滑动顶点、不改连接，然后投影回目标表面。
- **参考布线子流程**：只有在你明确要求时，才借用其他模型的布线。

## 环境要求

- **Blender**：已在 5.2.4 LTS 上测试。脚本只用 Blender 自带的 Python 和 numpy。
- **运行方式**：AI 要能运行 Blender，可以是后台命令行（`blender -b ...`），也可以连到正在运行的 Blender（如 Blender MCP）。找不到 Blender 时，它会先问你可执行文件的路径。
- **纯 numpy 自检**（`scripts/selftest.py`）：需要 Python 3 和 numpy。

## 安装

本仓库根目录就是技能目录。安装的本质是把它放进对应助手的技能目录，目录名保持 `quad-retopology`。

### 一句话安装（直接发给 AI）

**Codex**

```text
请把 https://github.com/YILING0013/quad-retopology 的 main 分支克隆到 Codex 技能目录 ~/.codex/skills/quad-retopology（Windows 为 %USERPROFILE%\.codex\skills\quad-retopology），完成后确认其中有 SKILL.md。
```

**Claude Code**

```text
请把 https://github.com/YILING0013/quad-retopology 的 main 分支克隆到 Claude Code 技能目录 ~/.claude/skills/quad-retopology（Windows 为 %USERPROFILE%\.claude\skills\quad-retopology），完成后确认其中有 SKILL.md。
```

### 命令行安装

Codex，Windows PowerShell：

```powershell
git clone https://github.com/YILING0013/quad-retopology.git "$env:USERPROFILE\.codex\skills\quad-retopology"
```

Codex，macOS / Linux：

```bash
git clone https://github.com/YILING0013/quad-retopology.git ~/.codex/skills/quad-retopology
```

Claude Code，Windows PowerShell：

```powershell
git clone https://github.com/YILING0013/quad-retopology.git "$env:USERPROFILE\.claude\skills\quad-retopology"
```

Claude Code，macOS / Linux：

```bash
git clone https://github.com/YILING0013/quad-retopology.git ~/.claude/skills/quad-retopology
```

设置了 `CODEX_HOME` 时，Codex 的技能目录是 `$CODEX_HOME/skills`。

### Claude Code 插件方式（可选）

仓库里带有 `.claude-plugin/` 清单，也可以作为插件市场添加。在 Claude Code 中依次输入：

```text
/plugin marketplace add YILING0013/quad-retopology
/plugin install quad-retopology@quad-retopology
```

用这种方式安装时，技能名为 `quad-retopology:quad-retopology`。git clone 和插件方式选一种即可，两者同时安装会出现两份同样的技能。

### 生效与更新

- **生效**：Codex 在新开会话后生效。Claude Code 通常在当前会话里就能识别新技能；没有出现时，新开一个会话。
- **git 安装的更新**：`git -C <技能目录> pull`。
- **插件安装的更新**：在 `/plugin` 界面里更新。

## 实验分支

> [!WARNING]
> 分支 [`feature/anatomical-edge-flow`](https://github.com/YILING0013/quad-retopology/tree/feature/anatomical-edge-flow) 在本分支的基础上加入了目标测绘、任务书、人体区域卡片、逐区复审和细节保留检查。这个版本的表现不太稳定：有时布线明显更好，有时反而比主分支更乱。请按需使用。

安装实验分支时，在上面的 `git clone` 命令里加 `-b feature/anatomical-edge-flow`。例如在 Windows 上装给 Claude Code：

```powershell
git clone -b feature/anatomical-edge-flow https://github.com/YILING0013/quad-retopology.git "$env:USERPROFILE\.claude\skills\quad-retopology"
```

插件方式安装时，把 marketplace 地址写成 `YILING0013/quad-retopology#feature/anatomical-edge-flow`。

已经用 git 装好的，可以直接在技能目录里切换分支：`git -C <技能目录> switch feature/anatomical-edge-flow`，换回来用 `switch main`。

## 使用

直接描述 Blender 里的重拓扑或布线任务，AI 会自动启用技能。也可以显式调用：Codex 中写 `$quad-retopology`，Claude Code 中写 `/quad-retopology`。

给出具体约束，效果才会好。

**好的说法：**

```text
目标是 Body_Sculpt，工作副本 RETOPO。肩部用 3 圈闭环，锁骨线与肩袖在四价点相交；
膝盖用开放弧带起横环，腿干中段不放极点；肚脐保留 8 边小环。
先只做肩部，做完用 retopo_loops.py 验环，把线框图给我看。
```

```text
评审 RETOPO 的肩部布线：列出极点位置、断掉的环和不能续选的地方，先不要改网格。
```

**效果差的说法：**

```text
帮我把这个模型拓扑得好看一点。
```

这样说时，AI 只能自己猜环怎么走、密度多少。

## 自检

```bash
python scripts/selftest.py
blender -b --factory-startup --python-exit-code 1 --python scripts/blender_smoketest.py -- --out <输出目录>
```

第一条只用 numpy，检查度量、追环、优化等核心算法。第二条在 Blender 后台跑完整流程，最后应输出 `SMOKETEST PASSED`。

## 目录

| 路径 | 内容 |
|---|---|
| `SKILL.md` | 技能入口：工作流程、人体与接口要点、脚本说明（AI 只读这个文件和它链接的文档） |
| `references/` | 规划构建、回路设计、边流优化、验证与报告、人体边流、身体比例 |
| `references/reference-flow/` | 参考布线子流程 |
| `assets/` | 流程与边流示意图 |
| `scripts/` | Blender 脚本与纯 numpy 核心算法、自检和冒烟测试 |
| `agents/openai.yaml` | Codex 界面中的显示名称与默认提示 |
| `.claude-plugin/` | Claude Code 插件与插件市场清单 |
| `LICENSE` | MIT 许可证 |

## 分支对照

| 分支 | 内容 | 表现 |
|---|---|---|
| `main`（本分支） | 布线规则、规划工具、追环验收、度量、出图、切向优化 | 基础版 |
| `feature/anatomical-edge-flow` | 在 main 的基础上增加目标测绘、任务书、人体区域卡片、逐区复审和细节保留检查 | 不太稳定：可能更好，也可能更乱，按需使用 |

## 许可证

本项目采用 [MIT 许可证](LICENSE)。你可以自由使用、复制、修改、合并、发布、分发、再授权和销售本项目，包括用于商业用途。唯一的要求是：在所有副本或主要部分中保留原版权声明和许可声明。

本项目按“原样”提供，不附带任何明示或默示的担保。作者不对使用本技能产生的任何结果负责，包括布线质量和对模型文件的改动。使用前请备份你的 .blend 文件。
