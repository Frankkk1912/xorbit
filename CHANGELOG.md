# Changelog

All notable repository releases are documented here. The repository was named
AI4S Workbench up to v0.1.0 and is XORBIT from then on.

## [Unreleased]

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
