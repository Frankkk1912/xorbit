# Changelog

All notable repository releases are documented here. The repository was named
AI4S Workbench up to v0.1.0 and is XORBIT from then on.

## [Unreleased]

## [0.3.0] - 2026-12-16

The two limitations v0.2.0 listed and did not fix: the receptor was prepared
outside the audit chain, and neither docking nor MD said anything about
reproducibility.

### The receptor enters the audit chain

- New skill `receptor-preparation`. `inventory` reports what is actually in a
  PDB file — every chain, every heteroatom group split into waters, ions,
  crystallization additives and the rest, chain breaks measured from the Ca
  positions, residues and atoms missing according to `REMARK 465`/`470`,
  alternate locations, insertion codes, partial occupancy — and ends with the
  decisions a person has to make. `plan` records the answers in a hashed plan
  and refuses to plan around missing residues, missing atoms or chain breaks
  unless `--accept-defects-rationale` says in words why they do not matter.
  `execute` filters the structure, protonates it with the receipt-bound
  Open Babel and writes the docking receptor, recording every removal, every
  command and every output hash. `verify` re-hashes them.
- It repairs nothing, and says so: missing residues and side chains are
  reported and accepted, never modelled; the pH model does not flip
  histidines or assign metal coordination.
- `dock run --receptor-preparation` binds a run to that receipt and refuses a
  receptor whose hash does not match it. Without the flag the manifest carries
  a warning that the receptor's preparation is outside the audit chain.
- `handoff create` carries the preparation decisions, their warnings and the
  docking reproducibility verdict into the MD plan, so a limitation recorded
  upstream is not lost at the step that acts on it.

### Replicates and convergence

- `dock run --replicates N` repeats the search with seeds `--seed`,
  `--seed+1`, ..., each in its own `replicate_NN/` folder, and records the
  score spread, the heavy-atom RMSD of each top pose to the primary one, and a
  verdict counting the replicates that landed within 2 A of it. Disagreeing
  poses and a score spread over 1 kcal/mol each raise a warning; a single seed
  raises the warning that the run is not evidence of a reproducible pose. The
  RMSD is in file order and not symmetry corrected, which the manifest states
  beside the number.
- New `md-analyze convergence`. It runs no GROMACS: it reads the time series a
  `basic` analysis recorded, verifies each against its hash, and reports the
  least-squares drift in units of the series' own standard deviation, five
  block averages against the scatter inside a block, the integrated
  autocorrelation time and the effective sample count it leaves, and the two
  halves of the window compared on those effective counts. With
  `--fel-manifest` it adds the cosine content of PC1 (Hess, Phys. Rev. E 65,
  031910), which says whether a free-energy landscape is drawn on a
  conformational change or on free diffusion. Repeat `--analysis-manifest` per
  replicate and it compares the runs with each other.
- The verdicts are `no_drift_detected`, `undersampled` and `not_converged`.
  Nothing is ever called converged: no measurement on one window can show that
  the states nobody sampled do not exist.
- `md-plot convergence` draws it — the window, the block means, the fitted
  drift and the cosine content — hashing both the report and every series
  behind it.
- `md-run plan-grompp` refuses an MDP that generates velocities with
  `gen_seed = -1` or no seed at all: a clock-derived seed cannot be repeated
  and records nothing about what made a replicate different. An unrecorded
  `ld_seed` under a stochastic thermostat or integrator is a warning, because
  GROMACS cannot reproduce a run bit-for-bit across thread counts anyway. The
  NVT template now carries explicit seeds.
- `md-run plan-stage --replicate N` labels a stage with the replicate it
  belongs to, and the label is carried into the grompp plan.

### Also

- The CPU image smoke test now prepares the receptor through the new skill and
  docks it with two seeds, checking the receipt binding and the reproducibility
  block.
- 16 contract tests and 255 Python tests (62 new).

## [0.2.0] - 2026-12-15

First release under the name XORBIT. Everything below the "Analysis, figures
and provenance" block was already on `main`; this release adds that block and
the fixes after it.

### Analysis, figures and provenance

- `md-analyze` now writes `analysis_manifest.json`: the TPR and XTC by SHA256,
  the GROMACS that ran, every command with the groups it was given and its
  log, and the SHA256 of every output. `md-analyze verify` re-hashes them.
  `--md-manifest` binds the analysis to a completed MD stage, and
  `--environment-receipt` makes it use the receipt-bound `gmx`.
- `md-analyze basic` builds one named index file and passes `-n` to every
  later command. Before, the index was generated and never used, so `gmx
  hbond` silently measured protein-protein hydrogen bonds while the figure
  called them interfacial. The file is now `hbonds_protein.xvg`, named for
  what it holds.
- `md-analyze basic --ligand-resname LIG` adds the measurements a
  docking-to-MD run exists for: ligand heavy-atom RMSD after a protein fit,
  minimum protein-ligand distance, contacts within 0.4 nm, and
  protein-ligand hydrogen bonds.
- An analysis no longer skips a step because an output file already exists.
  It refuses a folder that holds results unless `--overwrite` is given, so one
  trajectory's numbers can never be reported for another.
- `md-plot` writes a fingerprint of the input data into every figure (PNG,
  PDF, SVG and TIFF) and a `<prefix>_figure_manifest.json` beside it, the way
  XSTARS does for its figures. `md-plot verify` checks the figure against the
  manifest and the manifest against the data. Data files are checked against
  the analysis manifest as they are read, so an edited file stops the figure.
- `md-plot advanced-fel` takes the temperature from the run instead of
  assuming 300 K while every template runs at 310 K.
- Figure fixes: the moving average is centered instead of lagging by half a
  window; the mean and standard deviation are printed as a note instead of a
  band across the whole panel, and say which window they cover; the DSSP
  residue axis is no longer upside down for `gmx dssp` output; the free-energy
  landscape uses a grid sized to the number of frames; geometry and RDF axes
  follow the unit the file states instead of labelling picoseconds as
  nanoseconds; the 600 dpi TIFF is written only when asked for.

### Docking, alignment and the audit chain

- `dock run` passes and records `--exhaustiveness`, `--num-modes`, `--cpu` and
  GNINA's `--cnn-scoring`; nothing about the search is left to a default. The
  manifest also records the engine's version, the environment receipt's hash,
  the receptor's hash, and the hash of the raw pose file and the engine log.
- The MD handoff reads the receptor from the hashed `inputs` record and
  verifies it, instead of taking an unhashed path.
- The ligand pose alignment is a least-squares rigid fit over every mapped
  heavy atom (Horn's quaternion method) instead of a frame built from the
  first three shared atoms, and reports the largest single deviation and any
  heavy atom without a partner. A ligand whose conformation differs from the
  docked pose is now told apart from one that is merely misplaced.
- `ligand-params finalize` checks that the topology's atom charges add up to
  the net charge the ligand was parameterized for, and records the sum.
- `assemble` caps `--preion-maxwarn` at 2, as `md-run grompp-plan` already
  did, and the plan is re-checked when it is executed.
- The MCP server appends every `run_command` call to
  `.xorbit/command-log.jsonl`, so pass-through tools such as `obabel` and
  `pdb2gmx` leave a record too.
- The MD run manifest records the environment receipt's hash, and large files
  are hashed in blocks instead of being read into memory.
- The NVT and NPT templates carry the same `DispCorr` as production, and the
  manual `gmx grompp ... -maxwarn 2` example is gone.
- The images install Liberation Sans, so figures made in the container match
  figures made locally instead of falling back to DejaVu Sans.

### Engineering

- CI runs every Python test suite; none is deferred. The docking-visualization
  suite had been skipped by default.
- `npm run sync` also writes the public `skills/` copy at the repository root,
  and `npm run check` reports drift there, so it cannot quietly diverge from
  `source-skills/`.
- Scripts that had been compressed into 600-character one-line statements are
  formatted normally.


- Added an experimental CPU Docker runtime image (`plugins/xorbit/Dockerfile`):
  AutoDock Vina, GROMACS, Open Babel, acpype, DSSP and gmx_MMPBSA at pinned
  versions, the locked Python runtime and an `xorbit` command for the packaged
  skill scripts. `xorbit smoke-test` verifies the tools and runs one tiny Vina
  docking and one short energy minimization. CI builds the image and runs that
  test when its inputs change.
- The audited `md-run plan-grompp` and `grompp` steps now accept the
  `cpu-fallback` profile. They bind and execute the native `gmx` path and
  version recorded in the environment receipt; GPU profiles are unchanged and
  still use the digest-pinned GROMACS image.
- Added a GPU image variant (`--build-arg XORBIT_VARIANT=gpu`): the CUDA build
  of GROMACS plus the checksum-pinned GNINA 1.3.3 release binary, and a new
  `container-gpu` profile for running inside it. Readiness needs the image
  metadata, a visible NVIDIA GPU and a GPU-enabled native `gmx`; docking and
  MD then use the receipt-bound native executables.
- Added an MCP server to both images (`xorbit mcp`, source in
  `plugins/xorbit/mcp-server` with its own lock). Twelve tools expose the
  dispatcher's audited commands, background jobs, skill instructions and the
  project folder to MCP clients; nothing is passed through a shell.
- `dock run` can derive the search box from a reference ligand with
  `--autobox-ligand` (and `--autobox-padding`, default 4 A). The runner
  computes the box itself, so a Vina fallback reuses it unchanged, and the
  manifest records `search_box.basis` with the reference file's hash. A box
  given as `--center`/`--size` is recorded as `explicit`.
- `md-run plan-grompp` and `grompp` accept `--index`, hash-bound like every
  other input, so a protein-ligand run can couple `Protein_LIG` against
  `Water_and_ions` instead of leaving the ligand in the solvent bath.
  `make_ndx` is reachable through the dispatcher.
- Protein-ligand composition no longer hardcodes the ligand name `BNZ` or the
  `amber99sb-ildn` force-field include; both are read from the supplied files.
  It also rewrites include paths it flattened into the work directory (a
  `pdb2gmx -i` path broke every POSRES stage) and wires acpype's
  `posre_<name>.itp` to a `POSRES_LIG` switch so the ligand is restrained
  during equilibration.
- The MD skill's reference MDP decks now split the non-bonded settings by
  force-field family (AMBER 1.0 nm; CHARMM36 1.2 nm with `vdw-modifier =
  force-switch`) instead of giving one 1.2 nm deck for both, and show how to
  build the coupling groups and restrain the ligand.
- Plotting accepts the DSSP 4 states `gmx dssp` emits (`P` polyproline II and
  `=` chain break) and labels SASA in nm^2, the unit `gmx sasa` writes.
- Environment reports and receipts now record `runtime_image` (image version,
  Git revision, conda and Python lock hashes) when run inside the image.
- Fixed the recorded tool version for tools that print a banner rule first
  (acpype was recorded as a line of `=`).
- Renamed to **XORBIT** (eXaminable Orchestration of Receptor Binding,
  Interactions & Trajectories). The repository now holds only the molecular
  modeling plugin, at `plugins/xorbit` (was
  `plugins/molecular-modeling-workbench`). Plugin and marketplace name are now
  `xorbit`.
- Removed the Literature Workbench. It continues as XPOLAR in
  [Frankkk1912/ai4s-literature-workbench](https://github.com/Frankkk1912/ai4s-literature-workbench).
- Removed the standalone skills `scientific-infographic-onepager`,
  `western-blot-processor` and `workflow-skill-creator`. They remain in the
  v0.1.0 tag.
- The Windows preflight is now `scripts/Start-XORBIT.ps1` and writes
  `xorbit-onboarding-*` folders. The default WSL workspace is now
  `~/XORBIT-Projects`; pass `--workspace ~/AI4S-Workbench-Projects` to keep
  using an existing one.
- Development environment variables `AI4S_REPO_ROOT`, `AI4S_SKILLS_ROOT` and
  `AI4S_TEST_CACHE_DIR` are now `XORBIT_*`.

## [0.1.0] — 2026-08-09

First public release of AI4S Workbench.

- Includes the public Molecular Modeling Workbench and Literature Workbench
  plugins, plus public-safe reusable skills.
- Establishes repository-wide release metadata, cross-platform verification,
  and GitHub release archives.
- Root tags represent AI4S Workbench releases only; individual plugin versions
  are maintained in their own manifests and changelogs.
