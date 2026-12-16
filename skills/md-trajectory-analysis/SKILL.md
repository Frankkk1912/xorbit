---
name: md-trajectory-analysis
description: Measures a finished MD trajectory with GROMACS and records what it did. A basic pass (PBC, RMSD, RMSF, Rg, SASA, hydrogen bonds, DSSP, and ligand stability when a ligand is named) and advanced passes on request (PCA for a free-energy landscape, cross-correlation and contact maps, an MM/PBSA input to run by hand). Every run writes an analysis manifest: the trajectory's hash, each command with its group selections, and the hash of every file produced.
---

# MD trajectory analysis (`md-trajectory-analysis`)

## Overview

This skill sits between `md-simulation-run` and `md-simulation-plotting`. It
runs GROMACS tools on a finished trajectory and leaves a record that lets
someone else check the numbers: `analysis_manifest.json` names the TPR and XTC
by SHA256, the GROMACS that ran, every command with the groups it was given,
the log of each command, and the SHA256 of every output.

Two things it never does: it never reuses results it finds lying in the output
folder (give it an empty `--outdir`, or `--overwrite`), and it never guesses
which group a command should act on — it builds one named index file first and
every later command uses it.

---

## 1. Basic pass — run it as soon as the simulation finishes

```bash
uv run /path/to/skills/md-trajectory-analysis/scripts/md_analyze_cli.py basic \
  --tpr md_prod.tpr --xtc md_prod.xtc --outdir analysis_out \
  --md-manifest md_run_manifest.json \
  --environment-receipt environment_receipt.json \
  --ligand-resname LIG
```

- `--md-manifest` binds the analysis to the run: the TPR and XTC must match a
  completed stage of that manifest, or the command stops. Without it the
  manifest carries a warning that the trajectory's origin was not checked.
- `--environment-receipt` makes the analysis use the exact `gmx` the receipt
  verified. Without it, `gmx` comes from PATH and the manifest says so.
- `--ligand-resname` adds the ligand metrics; leave it out for a protein-only
  system.
- `--rmsf-begin-ns` leaves the first part of the run out of the RMSF.
- `--overwrite` recomputes into a folder that already holds results.

**Outputs** (all listed in the manifest with their hashes):

| File | What it is |
| --- | --- |
| `analysis_index.ndx` | Named groups: Protein, Backbone, C-alpha, System, and with a ligand Ligand, Ligand_heavy, Protein_Ligand |
| `md_pbc.xtc` | Molecules made whole, protein centered, compact cell. Not rotationally fitted: every later command does its own fit |
| `rmsd.xvg` | Backbone RMSD against the TPR structure (ns) |
| `rmsf.xvg` | C-alpha RMSF per residue |
| `rg.xvg`, `sasa.xvg` | Radius of gyration and solvent-accessible surface of the protein |
| `hbonds_protein.xvg` | Protein–protein hydrogen bonds. Its name says which groups it holds |
| `dssp.dat` | Secondary structure per residue per frame (`gmx dssp`, DSSP 4 states) |
| `reference_frame0.gro` | Frame 0, the reference the ligand RMSD is measured against |
| `ligand_rmsd.xvg` | Ligand heavy-atom RMSD after a protein backbone fit: did the pose hold? |
| `ligand_mindist.xvg`, `ligand_contacts.xvg` | Minimum protein–ligand distance, and contacts within 0.4 nm |
| `hbonds_protein_ligand.xvg` | Protein–ligand hydrogen bonds |

Pass the folder to `md-simulation-plotting` as `--sys1-dir`.

## 2. Advanced passes — only when a question calls for them

### Free-energy landscape (PCA)

```bash
uv run .../md_analyze_cli.py advanced-fel \
  --tpr md_prod.tpr --xtc analysis_out/md_pbc.xtc --outdir fel_out
```

Backbone covariance and the projection on PC1 and PC2 (`pca_2dproj.xvg`). The
manifest records the share of variance each component carries and the
thermostat temperature read from the TPR, which the plotting skill then uses;
no temperature is assumed anywhere. The manifest also states plainly that one
trajectory shows where this run went, not a converged free energy.

### Cross-correlation and contact maps

```bash
uv run .../md_analyze_cli.py advanced-network \
  --tpr md_prod.tpr --xtc analysis_out/md_pbc.xtc --outdir network_out
```

C-alpha cross-correlation (`dccm.csv`) from the GROMACS covariance matrix, and
the fraction of frames each residue pair spends within 0.8 nm
(`contact.csv`). Pure GROMACS and numpy; no MDAnalysis.

### MM/PBSA

```bash
uv run .../md_analyze_cli.py advanced-mmpbsa \
  --tpr md_prod.tpr --xtc analysis_out/md_pbc.xtc --top topol.top --outdir mmpbsa_out
```

Writes a starting `mmpbsa.in` and prints the command to run. It does not run
`gmx_MMPBSA`, produce a binding free energy, or write a receipt.

## 3. Is the window worth averaging?

```bash
uv run .../md_analyze_cli.py convergence \
  --analysis-manifest run1/analysis_manifest.json \
  --analysis-manifest run2/analysis_manifest.json \
  --fel-manifest fel_out/analysis_fel_manifest.json \
  --equilibration-ns 10 --outdir convergence_out
```

Runs no GROMACS. It reads the time series a `basic` analysis already produced,
verifies each one against the hash in its manifest, and for every series
reports over the post-equilibration window:

- the least-squares **drift**, as a slope and as a fraction of the series' own
  standard deviation,
- **block averages** in five blocks, and how far the block means move compared
  to the scatter inside a block,
- the integrated autocorrelation time and the **effective sample count** it
  leaves (a 200 ns run is not 20,000 independent samples),
- the **two halves** of the window compared using those effective counts,
- with `--fel-manifest`, the **cosine content** of PC1 (Hess, Phys. Rev. E 65,
  031910): near 1 means the principal component is free diffusion, so a
  free-energy landscape drawn on it shows a random walk.

Repeat `--analysis-manifest` once per replicate and it also compares the runs
with each other: a set of trajectories that each look settled but disagree with
one another is the signature of sampling different parts of the space.

The verdicts are `no_drift_detected`, `undersampled` and `not_converged`. The
first is deliberately not called "converged": no measurement on one window can
show that the states nobody sampled do not exist. Outputs are
`convergence_report.json`, a readable `convergence_summary.md`, and a manifest
`verify` accepts. `md-plot convergence --report convergence_report.json` draws
it.

## 4. Checking a manifest later

```bash
uv run .../md_analyze_cli.py verify --manifest analysis_out/analysis_manifest.json
```

Re-hashes every output, and every input still at its recorded path. It exits
non-zero and names the file when something changed since the analysis ran.

## Prerequisites

- GROMACS 2023 or newer (`gmx dssp`, `gmx select`), on PATH or in a verified
  environment receipt.
- `uv`, and the workbench Python runtime (numpy).
