---
name: docking-simulation-run
description: >-
  Prepare and execute reproducible GNINA-preferred or AutoDock Vina docking,
  writing normalized poses, engine-specific scores, manifests, and reports.
---

# Docking Simulation Run

## Overview

Run protein-ligand docking with one normalized output contract. GNINA is used
when an environment receipt supports it; Vina is the fallback only if GNINA
fails before a valid result. The fallback preserves the supplied inputs and
search box exactly.

## Dependencies

- `molecular-modeling-environment` for an environment receipt.
- `receptor-preparation` for the receptor and the receipt that records how it
  was prepared.
- `docking-project-manager` for the project brief and decisions.
- `docking-to-md-handoff` for selected-pose MD admission.

## Quick Start

```bash
uv run scripts/docking_run.py run --backend auto --profile wsl2-gpu --receptor receptor.pdbqt \
  --ligand ligand.pdbqt --center 10,12,8 --size 20,20,20 --seed 7 \
  --exhaustiveness 8 --num-modes 9 --cpu 1 --cnn-scoring rescore \
  --environment-receipt environment_receipt.json --output-dir docking
```

When a co-crystal ligand or another reference pose defines the pocket, derive
the box from it instead of typing six numbers, so the manifest records where the
pocket came from:

```bash
uv run scripts/docking_run.py run --backend auto --profile container-gpu --receptor receptor.pdbqt \
  --ligand ligand.pdbqt --autobox-ligand crystal_ligand.pdb --autobox-padding 4 --seed 7 \
  --environment-receipt environment_receipt.json --output-dir docking
```

The runner computes the box itself from the reference heavy atoms rather than
delegating to GNINA's `--autobox_ligand`, so the same box is recorded, reused by
a Vina fallback, and reproducible from the manifest. `search_box.basis` is
`reference-ligand` with the reference path, its SHA256, and the padding, or
`explicit` when `--center`/`--size` were given. Exactly one of the two forms is
accepted.

## How hard the search is

Nothing about the search is left to an engine default. `--exhaustiveness`
(default 8), `--num-modes` (9), `--cpu` (1) and, for GNINA, `--cnn-scoring`
(`rescore`) are always passed on the command line and recorded in
`docking_manifest.json` under `search`, together with the engine's own version
string. A rerun from the manifest is the same run; a run with a different
search effort is visibly a different one. Raise `--exhaustiveness` (16 or 32)
for a large or shallow pocket, and raise `--cpu` to use more cores — note that
the thread count changes the search, so keep it fixed across the runs you mean
to compare. `--cnn-scoring` is recorded even when Vina ends up producing the
poses, and the manifest then carries a warning saying the scores are Vina's.

Outputs are `docking_manifest.json`, `ranked_poses.json`, raw engine output,
`individual-poses/pose_###.pdbqt`, `docking_report.md`, and a command log.
Each normalized pose has a `coordinate_file` path and SHA256 for one individual
PDBQT model; use that file, rather than the shared multi-model raw output, for
any downstream MD handoff. Scores remain explicitly named by engine and are
never described as experimental affinities.

## The receptor it docks into

`--receptor-preparation prep/receipt.json` binds the run to the
`receptor-preparation` receipt that produced the receptor. The receptor file
must hash to what that receipt recorded, so a structure edited afterwards, or a
different structure with the same name, is refused rather than docked. The
chain, water, cofactor and protonation decisions, and any accepted structural
defects with their rationale, are copied into `docking_manifest.json` and from
there into the MD handoff.

Without the flag the run still works, and the manifest carries a warning saying
that the receptor's preparation is outside the audit chain. That is the honest
record of an unprepared receptor, not a reason to leave the flag off.

## Replicates

Docking is a stochastic search: one seed is one sample of it. `--replicates N`
runs the search N times with seeds `--seed`, `--seed+1`, ..., each in its own
`replicate_NN/` folder, and records in `reproducibility`:

- the best ranking score of each replicate, with their range and spread,
- the heavy-atom RMSD of each replicate's top pose to the primary one,
- a verdict counting how many replicates landed within 2 A of the primary pose.

The top-level `ranked_poses.json` is the first replicate's, so the rest of the
pipeline is unchanged. Three replicates is the cheapest useful number.

Two warnings come out of this. With one seed the manifest says that the run is
not evidence of a reproducible pose. With replicates that disagree by more than
2 A, or whose scores span more than 1 kcal/mol, it says the search is either
unconverged (raise `--exhaustiveness`) or looking at more than one binding
mode. The RMSD is taken atom by atom in file order and is **not** symmetry
corrected, so a symmetric ligand can show a large value for two placements a
chemist would call the same; the manifest states this beside the number.

## Boundaries

- v1 executes protein-small-molecule docking only. PPI must use an explicitly
  selected specialized backend and records a no-run route here.
- A backend fallback never regenerates the search box or scientific inputs.
- The search box is either explicit numbers or a hash-bound reference ligand;
  the manifest always records which, so a reviewer can tell a measured pocket
  from a typed one.
- The receipt must be schema `1.1`, `ready: true`, profile-matched, no older
  than seven days, and prove the selected engine is available at an existing
  absolute executable path. The runner uses that receipt-bound path instead of
  re-resolving the engine through `PATH`.
- If both engines fail, execution stops with saved diagnostics.
- The manifest records the receptor and ligand, the environment receipt, the
  raw pose file and the engine log, each with its SHA256, so the handoff can
  check that the receptor the MD system is built on is the one that was docked.
- A run whose MODEL count cannot be matched one-to-one with ranked poses fails
  instead of emitting ambiguous MD starting coordinates.
