# XORBIT

[中文文档](README_CN.md)

[![License: MIT](https://img.shields.io/badge/License-MIT-0F766E.svg)](LICENSE) [![Last release: v0.3.0](https://img.shields.io/badge/Last%20release-v0.3.0-2563EB.svg)](https://github.com/Frankkk1912/xorbit/releases/tag/v0.3.0)

> **eXaminable Orchestration of Receptor Binding, Interactions & Trajectories.** An auditable docking-to-molecular-dynamics workflow for coding agents.

> [!NOTE]
> **Looking for the Literature Workbench?** This repository used to be *AI4S Workbench* and held two workbenches. The literature half is now **XPOLAR** and lives at [Frankkk1912/ai4s-literature-workbench](https://github.com/Frankkk1912/ai4s-literature-workbench). This repository now holds only the molecular modeling half, renamed **XORBIT**. The combined release stays available as [v0.1.0](https://github.com/Frankkk1912/xorbit/releases/tag/v0.1.0).

## Overview

XORBIT is a plugin of reusable Agent Skills for Codex CLI and Claude Code that runs WSL2-native docking-to-molecular-dynamics (MD) work. It turns long-running modeling into file-based, reviewable handoffs: environment receipts, project briefs, manifests, hashes, stage records, and analysis data are kept from onboarding through docking, GROMACS, and plotting.

Safety boundaries are explicit. Onboarding fails closed, makes no silent privileged changes, and requires scientific projects to run under the WSL Linux home filesystem rather than `/mnt/*`.

## Features

- Audit Windows 11, the exact `Ubuntu-22.04` WSL2 distribution, native ext4 paths, locked Python, scientific CLIs, Docker, and NVIDIA GPU evidence without silent elevation.
- Prepare the receptor through a recorded decision: inventory the raw structure, choose which chains, waters and cofactors it keeps and at what pH it is protonated, accept or refuse its structural defects in writing, and leave a receipt the docking step binds to by hash.
- Run GNINA-preferred or explicit AutoDock Vina fallback docking with normalized poses, engine-specific scores, manifests, and reports; repeat the search under recorded seeds and report how far the replicates agree, rather than presenting one stochastic search as the answer.
- Analyze protein–ligand or protein–protein contacts and generate editable ChimeraX-first or PyMOL-fallback scenes.
- Parameterize ligands, bind protected inputs into `md_handoff.json`, and fail closed when topology, force-field, or hashes do not match.
- Run staged GROMACS energy minimization, NVT, NPT, and production from recorded seeds; then measure RMSD, RMSF, Rg, SASA, DSSP, ligand stability, PCA or DCCM, each run leaving an analysis manifest with the trajectory's hash, every command, and the hash of every file it produced.
- Say what the sampling supports: drift, block averages, the effective sample count behind each mean, the cosine content of the first principal component, and whether independent replicates agree. The strongest verdict is "no drift detected in this window", never "converged".
- Draw the figures from that analysis with a fingerprint of the data inside each file and a figure manifest beside it, so `md-plot verify` can tell whether a figure still matches the data it was drawn from.

<!-- Screenshot: ChimeraX or PyMOL 3D render of a docked complex. -->

<!-- ![ChimeraX or PyMOL docked-complex 3D render](assets/docked-complex-3d-render.png) -->

## Quick Start

```text
Fetch and install the XORBIT plugin from https://github.com/Frankkk1912/xorbit for Codex CLI or Claude Code. Confirm Windows 11 with the exact Ubuntu-22.04 WSL2 distribution and a workspace under the WSL Linux home rather than `/mnt/*`, run the read-only Windows preflight when applicable, initialize the WSL workbench, and use `molecular-modeling-environment` to audit and verify a current `environment_receipt.json`. Report every missing requirement, make no privileged or destructive change without my review, and guide me through first-use configuration before starting research work.
```

Scientific execution is locked to Windows 11 with `Ubuntu-22.04` on WSL2, Python `>=3.10,<3.13`, `uv`, and a native ext4 workspace. External scientific tools remain explicit user-managed prerequisites.

## Manual installation & configuration

Clone the repository:

```bash
git clone https://github.com/Frankkk1912/xorbit.git
cd xorbit
```

From Windows PowerShell, the preflight is read-only and creates a new diagnostics directory:

```powershell
cd plugins\xorbit
.\scripts\Start-XORBIT.ps1
```

Clone or move the checkout under the WSL Linux home filesystem (not `/mnt/*`), then initialize from `Ubuntu-22.04`:

```bash
cd "$HOME/xorbit/plugins/xorbit"
node scripts/assemble-plugin.mjs check
node scripts/verify-plugin.mjs
bash scripts/setup-wsl-workbench.sh \
  --agent codex \
  --workspace "$HOME/XORBIT-Projects"
```

Use `--agent claude` for Claude Code. Review the generated checklist, configure only approved missing tools, and have the Agent run `molecular-modeling-environment` until the current `environment_receipt.json` reports `ready: true`; docking and MD stay blocked otherwise.

No Windows 11 + WSL2 machine? Experimental Docker images (CPU, and NVIDIA GPU with GNINA) bundle Vina, GROMACS, Open Babel and acpype and record their own version and lock hashes in the environment receipt; see [Docker runtime](plugins/xorbit/README.md#docker-runtime-experimental).

## Installation

After plugin installation, still run the WSL initialization above.

### Codex CLI

Install Codex CLI, add a local checkout as a marketplace, then use the marketplace alias printed by `codex plugin marketplace add` in place of `<marketplace-alias>`:

```bash
npm install -g @openai/codex
codex plugin marketplace add <repo-path>
codex plugin add xorbit@<marketplace-alias>
```

Do not assume that a machine-local alias such as `personal` will exist on another installation.

### Claude Code

Run these as Claude Code plugin commands, not shell commands:

```text
/plugin marketplace add Frankkk1912/xorbit
/plugin install xorbit@xorbit
```

## Configuration

No API key or project `.env` is required. Authenticate the Coding Agent only through its provider's official flow. Scientific commands and large calculation files must remain under the WSL Linux `$HOME`; `/mnt/c` and every other `/mnt/*` path are forbidden for scientific execution.

The supported onboarding target is Windows 11 with the exact `Ubuntu-22.04` WSL2 distribution. The locked runtime uses Python `>=3.10,<3.13`, `pyproject.toml`, `uv.lock`, and `uv`. The environment receipt records absolute paths and versions for GNINA, Vina, GROMACS (`gmx`), acpype, Open Babel (`obabel`), ChimeraX, and PyMOL. Missing tools are failed capability checks, not permission to silently change a backend or scientific parameter.

## Prompt Examples

### 1. Audit a molecular environment

```text
Use molecular-modeling-environment to audit this Ubuntu-22.04 WSL2 workspace before docking. Check the native ext4 path, locked Python and uv runtime, GNINA/Vina, GROMACS, acpype, Open Babel, ChimeraX/PyMOL, Docker, and NVIDIA GPU evidence. Do not install anything or use sudo. Write the checklist and environment receipt, report every missing capability, and propose a reviewable configuration plan.
```

**Involved:** `molecular-modeling-environment`.

### 2. Dock, analyze, and prepare a 3D scene

```text
Create an auditable docking project for receptor [receptor.pdb] and ligand [ligand.sdf]. Validate the ready environment receipt, ask me to confirm protonation, ligand charge, binding-site center, and box size, then run GNINA when its GPU capability is verified or record an explicit Vina fallback. Rank individual poses, analyze contacts, and prepare a ChimeraX-first visualization without turning docking scores into binding-energy claims.
```

**Involved:** `docking-project-manager`, `receptor-preparation`, `docking-simulation-run`, `docking-complex-analysis`, `docking-visualization`.

More examples, including a full GROMACS run, are in [`plugins/xorbit/README.md`](plugins/xorbit/README.md).

## Available Skills

The plugin bundles these skills; matching public-safe sources also live under [`skills/`](skills/). The internal `molecular-geometry-common` helper is intentionally not offered as a standalone user workflow.

| Skill                              | Use it for                                                              |
| ---------------------------------- | ----------------------------------------------------------------------- |
| `molecular-modeling-environment` | Environment audit, onboarding, planning, bootstrap, and verification    |
| `docking-project-manager`        | Persistent docking briefs, decisions, routing, and final reports        |
| `receptor-preparation`           | Recorded chain, water, cofactor and protonation decisions for the receptor |
| `docking-simulation-run`         | GNINA-preferred or Vina-fallback docking, with replicate seeds          |
| `docking-complex-analysis`       | Deterministic protein–ligand or protein–protein contact geometry      |
| `docking-visualization`          | ChimeraX-first or PyMOL-fallback offline 3D scenes                      |
| `ligand-parameterization`        | Auditable small-molecule parameterization and `ligand_parameters.json` |
| `docking-to-md-handoff`          | Hash-bound selected-pose admission to ligand MD                         |
| `md-project-manager`             | Pre-simulation brief and final evidence-based report                    |
| `md-simulation-run`              | Staged GROMACS preparation, execution, and resumption                   |
| `md-trajectory-analysis`         | Basic QC, advanced analysis, and convergence and replicate agreement    |
| `md-simulation-plotting`         | Publication-grade QC, FEL, DCCM/network, geometry and convergence plots |

The plugin itself does not register an MCP server. The Docker images ship an optional one (`xorbit mcp`); see [Docker runtime](plugins/xorbit/README.md#docker-runtime-experimental).

## Project Structure

```text
xorbit/
├── .claude-plugin/                    # Claude Code marketplace manifest
├── .github/workflows/                 # CI and release contracts
├── plugins/
│   └── xorbit/
│       ├── source-skills/             # Editable skill source
│       ├── skills/                    # Generated bundled skills
│       ├── scripts/                   # Assembly, checks, tests, onboarding
│       └── runtime-contract.json      # WSL/Python/tool evidence policy
├── skills/                            # Public-safe skill sources
├── CITATION.cff
├── LICENSE
├── package.json                       # Root version source
├── README.md
└── README_CN.md
```

## Development

Keep private data and local Agent state out of Git, and edit generated areas only through their source workflows. Edit `source-skills/`, then regenerate and verify (`npm run sync` also refreshes the public `skills/` copy at the repository root, and `npm run check` reports any drift there):

```bash
cd plugins/xorbit
npm run sync
npm run check
npm test
```

The Ubuntu CPU contract is the required CI gate. Root tags represent the entire repository; the plugin version stays in its own manifests.

## License & Citation

XORBIT is released under the [MIT License](LICENSE). If you use XORBIT, follow the message and metadata in [`CITATION.cff`](CITATION.cff) and also cite the underlying scientific software used in your workflow. Root repository releases are versioned by `package.json` and `release-meta.json`.
