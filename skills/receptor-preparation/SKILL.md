---
name: receptor-preparation
description: >-
  Take a raw PDB to a docking-ready receptor through a recorded decision:
  which chains, waters and cofactors are kept, at what pH it is protonated,
  and which structural defects were accepted. Produces the
  receptor_preparation_receipt.json that docking-simulation-run binds to.
---

# Receptor Preparation

## Overview

Most of the silent scientific choices in a docking study live in the receptor,
not in the search. Which chain was docked into. Whether the crystallographic
waters were kept. Whether the zinc in the active site survived. Whether the
missing loop was noticed. What protonation state the histidines ended up in.
None of that is visible in a pose, a score, or a figure, and a structure that
quietly lost its cofactor will still dock something.

This skill makes those choices explicit before they are made, and records them
afterwards. The CLI inventories the raw structure, refuses to plan around
defects that were not acknowledged, performs only the operations the plan
permits, and writes a receipt the docking step verifies by hash.

**Nothing here repairs a structure.** Missing residues and missing side-chain
atoms are reported and must be accepted explicitly with a written rationale;
this tool will not model them and will not pretend to. If the defect matters,
rebuild the structure in a tool meant for it (Modeller, SwissModel, the PDB
redo entry) and prepare the rebuilt file instead.

## Dependencies

- `molecular-modeling-environment`: supplies the `environment_receipt.json`
  that verifies `obabel`; the executable recorded there is the one used.
- `docking-simulation-run`: takes the receipt with `--receptor-preparation`
  and refuses to dock into any receptor other than the one it produced.
- `docking-to-md-handoff`: carries the decisions and warnings forward, so the
  MD system records which chains, waters and cofactors it inherited.

## Quick Start

```bash
uv run scripts/receptor_preparation.py inventory \
  --receptor 1abc.pdb --output prep/inventory.json

uv run scripts/receptor_preparation.py plan \
  --inventory prep/inventory.json \
  --environment-receipt environment_receipt.json \
  --keep-chains A --keep-hetero ZN --protonation-ph 7.4 \
  --accept-defects-rationale "Loop 128-133 is on the far face; no side chain within 12 A of the pocket is missing." \
  --output prep/plan.json

uv run scripts/receptor_preparation.py execute \
  --plan prep/plan.json --output-dir prep/prepared --output prep/receipt.json

uv run scripts/receptor_preparation.py verify --receipt prep/receipt.json
```

## The four steps

### `inventory`

Reads the PDB without changing it and reports what is actually in the file:
every chain with its residue and atom counts, every heteroatom group split
into waters, ions, cryoprotectants and everything else, and the structural
notes that decide whether the file is usable — chain breaks (consecutive
Cα atoms more than 0.45 nm apart), residues listed in `REMARK 465`, residues
with atoms listed in `REMARK 470`, alternate locations, insertion codes,
partial occupancy, hydrogens already present, disulfide bonds and modified
residues.

It closes with `decisions_required`: the list of things a human has to choose
before anything is prepared. The point of this step is that nothing is
*implicitly* dropped — a cofactor you never knew was there cannot be removed
silently.

### `plan`

Turns the answers into a hashed plan. `--keep-chains` is required: there is no
default chain. Chain ids and heteroatom names are checked against the
inventory, so a typo is caught before it becomes a missing cofactor.

If the inventory found missing residues, missing atoms or chain breaks, the
plan is **refused** unless `--accept-defects-rationale` says in words why they
do not matter for this question. That rationale travels into the receipt, the
docking manifest and the MD handoff.

| Flag | Decision |
| --- | --- |
| `--keep-chains A,B` | which chains the receptor is made of |
| `--keep-waters` | keep crystallographic waters (default: remove) |
| `--keep-hetero ZN,NAD` | heteroatom groups to keep, by residue name |
| `--protonation-ph 7.4` | pH Open Babel protonates at |
| `--accept-defects-rationale` | why the recorded defects are acceptable |

### `execute`

Filters the structure to the selection, drops existing hydrogens and
non-first alternate locations (counting every removal), then runs two recorded
Open Babel steps: protonation at the requested pH, and conversion to the
`.pdbqt` the docking engines read. The receipt records the tool path and
version, each command with its return code and a hash of its log, every output
with its SHA-256, how many hydrogens were added, and the warnings that follow
from the decisions — accepted defects with their rationale, removed waters, a
receptor with no cofactor kept.

An existing output set is never overwritten without `--overwrite`.

### `verify`

Re-hashes the inputs and outputs the receipt recorded. Exits non-zero if any
of them changed, which is what stops a receptor edited after preparation from
being docked under a receipt that no longer describes it.

## What this does not do

- It does not model missing residues or side chains.
- It does not pick protonation states per residue. Open Babel's pH model is a
  rule-based approximation; for a histidine in a metal site or a catalytic
  aspartate, decide the state yourself (PROPKA, H++, or the literature) and
  prepare a structure that already carries it.
- It does not assign metal coordination or covalent modifications.
- It does not choose the biological assembly. If the asymmetric unit is not
  the biological unit, fetch the assembly file first.

Each of these is a real limitation, and each is better recorded than quietly
worked around.
