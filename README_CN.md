# XORBIT

[English](README.md)

[![许可证：MIT](https://img.shields.io/badge/License-MIT-0F766E.svg)](LICENSE) [![上一版：v0.3.0](https://img.shields.io/badge/Last%20release-v0.3.0-2563EB.svg)](https://github.com/Frankkk1912/xorbit/releases/tag/v0.3.0)

> **eXaminable Orchestration of Receptor Binding, Interactions & Trajectories。** 面向 Coding Agent 的可审计分子对接到分子动力学工作流。

> [!NOTE]
> **在找文献工作台（Literature Workbench）？** 本仓库原名 *AI4S Workbench*，曾同时包含两个工作台。文献部分现已独立为 **XPOLAR**，仓库在 [Frankkk1912/ai4s-literature-workbench](https://github.com/Frankkk1912/ai4s-literature-workbench)。本仓库现在只保留分子建模部分，并更名为 **XORBIT**。两者合一的旧版本仍可从 [v0.1.0](https://github.com/Frankkk1912/xorbit/releases/tag/v0.1.0) 获取。

## 概览（Overview）

XORBIT 是一套面向 Codex CLI 与 Claude Code 的插件和可复用 Agent Skill，负责 WSL2 原生的分子对接到分子动力学（Molecular Dynamics, MD）工作流。它把长周期的建模工作转化为文件化、可审阅的交接：从环境引导开始，一路保存环境凭证、项目简报、manifest、哈希、阶段记录和分析数据，贯通对接、GROMACS 与绘图。

安全边界清晰可见。环境引导会 fail closed，不静默执行特权操作，并要求科学项目位于 WSL Linux home 文件系统，而不是 `/mnt/*`。

## 功能特性（Features）

- 审计 Windows 11、名称严格为 `Ubuntu-22.04` 的 WSL2 发行版、原生 ext4 路径、锁定 Python、科学 CLI、Docker 与 NVIDIA GPU 证据，绝不静默提权。
- 先把受体准备成一次有记录的决策：清点原始结构，定下保留哪些链、水和辅因子、在什么 pH 下加氢，结构缺陷必须书面接受或直接拒绝，最后留下一张 docking 步骤会按哈希绑定的收据。
- 运行以 GNINA 为先、明确回退到 AutoDock Vina 的对接，保留规范化 pose、引擎特异评分、manifest 和报告；还可以用记录在案的多个随机种子重复搜索并报告重复之间的一致性，而不是把一次随机搜索当作答案。
- 分析蛋白–配体或蛋白–蛋白接触，并生成 ChimeraX 优先、PyMOL 回退的可编辑场景。
- 完成配体参数化，将受保护输入绑定到 `md_handoff.json`；拓扑、力场或哈希不匹配时立即 fail closed。
- 从记录在案的随机种子出发，分阶段运行 GROMACS 能量最小化、NVT、NPT 与 production，再测量 RMSD、RMSF、Rg、SASA、DSSP、配体稳定性、PCA 或 DCCM；每次分析都会写出 analysis manifest，记录轨迹哈希、执行过的每条命令，以及每个输出文件的哈希。
- 说清楚采样到底支持什么结论：漂移、分块均值、每个平均值背后的有效样本数、第一主成分的余弦含量，以及独立重复之间是否一致。最强的结论也只是“在这个窗口内未检出漂移”，绝不会说“已收敛”。
- 由该分析出图时，指纹写进图片文件本身，旁边再放一份 figure manifest，用 `md-plot verify` 即可确认图与数据是否仍然一致。

<!-- Screenshot: 使用 ChimeraX 或 PyMOL 渲染对接复合物的 3D 图。 -->

<!-- ![ChimeraX 或 PyMOL 对接复合物 3D 渲染图](assets/docked-complex-3d-render.png) -->

## 快速开始（Quick Start）

```text
请从 https://github.com/Frankkk1912/xorbit 拉取并为 Codex CLI 或 Claude Code 安装 XORBIT 插件。先确认 Windows 11、名称严格为 Ubuntu-22.04 的 WSL2 发行版，以及位于 WSL Linux home 而非 `/mnt/*` 的工作区；适用时运行只读 Windows 预检，初始化 WSL 工作台，并使用 `molecular-modeling-environment` 审计和验证当前 `environment_receipt.json`。请报告每项缺失要求；未经我审阅，不执行特权或破坏性变更；开始科研任务前，引导我完成首次配置。
```

科学计算锁定在 Windows 11 + WSL2 `Ubuntu-22.04`，要求 Python `>=3.10,<3.13`、`uv` 和原生 ext4 工作区；外部科学工具始终由用户明确管理。

## 手动安装与配置（Manual installation & configuration）

克隆仓库：

```bash
git clone https://github.com/Frankkk1912/xorbit.git
cd xorbit
```

在 Windows PowerShell 中运行只读预检；它会创建一个新的诊断目录：

```powershell
cd plugins\xorbit
.\scripts\Start-XORBIT.ps1
```

在 WSL Linux home 文件系统下克隆或移动 checkout，禁止使用 `/mnt/*`；随后从 `Ubuntu-22.04` 初始化：

```bash
cd "$HOME/xorbit/plugins/xorbit"
node scripts/assemble-plugin.mjs check
node scripts/verify-plugin.mjs
bash scripts/setup-wsl-workbench.sh \
  --agent codex \
  --workspace "$HOME/XORBIT-Projects"
```

Claude Code 请改用 `--agent claude`。审阅生成的 checklist，只配置你批准的缺失工具，并让 Agent 运行 `molecular-modeling-environment`，直到当前 `environment_receipt.json` 显示 `ready: true`；否则对接与 MD 始终保持阻塞。

没有 Windows 11 + WSL2 机器？实验性的 Docker 镜像（CPU 版，以及带 GNINA 的 NVIDIA GPU 版）内置 Vina、GROMACS、Open Babel 和 acpype，并把镜像版本与锁文件哈希写进环境凭证；见 [Docker 运行环境](plugins/xorbit/README_CN.md#docker-运行环境实验性)。

## 安装（Installation）

安装插件后，仍需运行上面的 WSL 初始化。

### Codex CLI

安装 Codex CLI，把本地 checkout 添加为 marketplace，然后用 `codex plugin marketplace add` 输出的 marketplace 别名替换 `<marketplace-alias>`：

```bash
npm install -g @openai/codex
codex plugin marketplace add <repo-path>
codex plugin add xorbit@<marketplace-alias>
```

不要假设 `personal` 这类本机别名在其他安装中也存在。

### Claude Code

以下是 Claude Code 插件命令，不是 shell 命令：

```text
/plugin marketplace add Frankkk1912/xorbit
/plugin install xorbit@xorbit
```

## 配置（Configuration）

无需 API Key，也不需要项目 `.env`。harness 只能通过提供商官方流程认证。科学命令和大型计算文件必须保存在 WSL Linux `$HOME` 下；严禁在 `/mnt/c` 或任何其他 `/mnt/*` 路径执行科学计算。

受支持的 onboarding 目标是 Windows 11 与名称严格为 `Ubuntu-22.04` 的 WSL2 发行版。锁定 Runtime 使用 Python `>=3.10,<3.13`、`pyproject.toml`、`uv.lock` 和 `uv`。环境凭证会记录 GNINA、Vina、GROMACS（`gmx`）、acpype、Open Babel（`obabel`）、ChimeraX 与 PyMOL 的绝对路径和版本。缺少工具意味着能力检查失败，绝不代表可以静默替换后端或科学参数。

## Prompt 示例（Prompt Examples）

### 1. 审计分子建模环境

```text
请使用 molecular-modeling-environment 在对接前审计这个 Ubuntu-22.04 WSL2 工作区。检查原生 ext4 路径、锁定的 Python 与 uv Runtime、GNINA/Vina、GROMACS、acpype、Open Babel、ChimeraX/PyMOL、Docker 和 NVIDIA GPU 证据。不要安装任何内容，也不要使用 sudo。写出 checklist 与 environment receipt，报告每项缺失能力，并提出可审阅的配置计划。
```

**涉及组件：** `molecular-modeling-environment`。

### 2. 对接、分析并准备 3D 场景

```text
请为受体 [receptor.pdb] 和配体 [ligand.sdf] 创建可审计的 docking 项目。验证 ready 环境凭证，要求我确认质子化、配体电荷、结合位点中心与 box size；GNINA GPU 能力通过验证时运行 GNINA，否则明确记录 Vina 回退。排序单个 pose、分析接触信息并准备以 ChimeraX 为先的可视化；不要把 docking score 转述为结合能结论。
```

**涉及组件：** `docking-project-manager`、`receptor-preparation`、`docking-simulation-run`、`docking-complex-analysis`、`docking-visualization`。

更多示例（包括完整的 GROMACS 运行）见 [`plugins/xorbit/README_CN.md`](plugins/xorbit/README_CN.md)。

## 可用技能（Available Skills）

插件会打包以下 Skill；匹配的公共安全源文件也位于 [`skills/`](skills/) 下。内部 helper `molecular-geometry-common` 不作为独立的用户工作流提供。

| 技能                               | 适用场景                                         |
| ---------------------------------- | ------------------------------------------------ |
| `molecular-modeling-environment` | 环境审计、onboarding、规划、bootstrap 与验证     |
| `docking-project-manager`        | 持久化 docking brief、决策、路由与最终报告       |
| `receptor-preparation`           | 受体的链、水、辅因子与质子化决策，全部留痕        |
| `docking-simulation-run`         | GNINA 优先或 Vina 回退的对接，可多种子重复      |
| `docking-complex-analysis`       | 确定性的蛋白–配体或蛋白–蛋白接触几何分析       |
| `docking-visualization`          | ChimeraX 优先或 PyMOL 回退的离线 3D 场景         |
| `ligand-parameterization`        | 可审计的小分子参数化与 `ligand_parameters.json` |
| `docking-to-md-handoff`          | 以哈希绑定选定 pose，完成配体 MD 准入            |
| `md-project-manager`             | 模拟前 brief 与基于证据的最终报告                |
| `md-simulation-run`              | 分阶段 GROMACS 准备、执行与恢复                  |
| `md-trajectory-analysis`         | 基础 QC、高级分析，以及收敛性与重复间一致性      |
| `md-simulation-plotting`         | 发表级 QC、FEL、DCCM/network、几何与收敛性图     |

插件本身不注册 MCP server。Docker 镜像内置了一个可选的 MCP server（`xorbit mcp`），见 [Docker 运行环境](plugins/xorbit/README_CN.md#docker-运行环境实验性)。

## 项目结构（Project Structure）

```text
xorbit/
├── .claude-plugin/                    # Claude Code marketplace manifest
├── .github/workflows/                 # CI 与 release contract
├── plugins/
│   └── xorbit/
│       ├── source-skills/             # 可编辑的 Skill 源码
│       ├── skills/                    # 生成的打包 Skill
│       ├── scripts/                   # 装配、检查、测试、onboarding
│       └── runtime-contract.json      # WSL/Python/工具证据策略
├── skills/                            # 公共安全的 Skill 源码
├── CITATION.cff
├── LICENSE
├── package.json                       # 根版本来源
├── README.md
└── README_CN.md
```

## 开发（Development）

不要让私有数据和本地 Agent 状态进入 Git；生成区域只能通过对应源码工作流更新。先编辑 `source-skills/`，再重新生成并验证（`npm run sync` 同时刷新仓库根目录对外公开的 `skills/` 副本，`npm run check` 会报告那里的任何偏移）：

```bash
cd plugins/xorbit
npm run sync
npm run check
npm test
```

Ubuntu CPU contract 是必需的 CI 门禁。根 Tag 代表整个仓库；插件版本由其自身 manifest 管理。

## 许可证与引用（License & Citation）

XORBIT 采用 [MIT License](LICENSE) 发布。使用 XORBIT 时，请遵循 [`CITATION.cff`](CITATION.cff) 中的说明与元数据，并同时引用工作流实际使用的底层科学软件。根仓库 Release 版本由 `package.json` 与 `release-meta.json` 定义。
