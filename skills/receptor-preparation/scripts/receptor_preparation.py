#!/usr/bin/env python3
"""Bring receptor preparation into the audit chain.

A docking result is only as good as the structure it docked into, yet the
decisions that make that structure — which chains, which waters, which
cofactors, what protonation, what was left broken — used to happen in a
terminal and leave nothing behind.

Four steps, each writing a file the next one checks:

  inventory  read the raw structure and list what is in it, including the
             problems someone has to decide about
  plan       record those decisions, with a rationale where the decision is
             to accept a defect; the plan is hashed
  execute    filter the structure exactly as the plan says, add hydrogens at
             the stated pH with Open Babel, write the docking receptor, and
             hash every command and every file
  verify     re-hash a receipt's inputs and outputs later

Nothing here repairs a structure. Missing side chains and missing residues
are reported and must be accepted explicitly; this tool will not pretend to
model them.
"""

from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

SCHEMA_VERSION = "1.0"
INVENTORY_TYPE = "receptor_inventory"
PLAN_TYPE = "receptor_preparation_plan"
RECEIPT_TYPE = "receptor_preparation_receipt"
ENVIRONMENT_RECEIPT_TYPE = "molecular_modeling_environment_receipt"

STANDARD_RESIDUES = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    # Protonation and tautomer variants that crystallographers also write.
    "HID", "HIE", "HIP", "CYX", "CYM", "ASH", "GLH", "LYN", "MSE", "SEC", "PYL",
}
WATERS = {"HOH", "WAT", "DOD", "H2O", "TIP", "TIP3", "SOL"}
IONS = {
    "NA", "K", "LI", "CS", "RB", "MG", "CA", "ZN", "MN", "FE", "FE2", "CO",
    "NI", "CU", "CU1", "CD", "HG", "CL", "BR", "IOD", "F", "SO4", "PO4",
}
# Residues that are usually crystallization additives rather than cofactors.
CRYO = {"GOL", "EDO", "PEG", "PG4", "MPD", "DMS", "ACT", "FMT", "TRS", "EPE", "SCN", "AZI", "NO3"}
CHAIN_BREAK_NM = 0.45  # CA-CA further apart than this is a break, in nanometres


class PreparationError(ValueError):
    pass


def now() -> str:
    return dt.datetime.now(dt.timezone.utc).isoformat()


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def reference(path: Path | str, label: str = "file") -> dict[str, str]:
    resolved = Path(path).expanduser().resolve()
    if not resolved.is_file() or resolved.stat().st_size == 0:
        raise PreparationError(f"{label} is missing or empty: {resolved}")
    return {"path": str(resolved), "sha256": sha256(resolved)}


def verify_reference(value: Any, label: str) -> Path:
    if not isinstance(value, dict) or not isinstance(value.get("path"), str):
        raise PreparationError(f"{label} reference is incomplete.")
    path = Path(value["path"]).expanduser()
    if not path.is_file():
        raise PreparationError(f"{label} is missing: {path}")
    if sha256(path) != value.get("sha256"):
        raise PreparationError(f"{label} changed since it was recorded: {path}")
    return path


def payload_hash(payload: dict[str, Any], field: str) -> str:
    body = {key: value for key, value in payload.items() if key != field}
    return hashlib.sha256(json.dumps(body, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def load(path: Path, label: str) -> dict[str, Any]:
    try:
        data = json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise PreparationError(f"Cannot read {label} {path}: {exc}") from exc
    if not isinstance(data, dict):
        raise PreparationError(f"{label} must contain a JSON object: {path}")
    return data


def write(path: Path, data: dict[str, Any]) -> None:
    path = Path(path).expanduser().resolve()
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")


# --------------------------------------------------------------------------
# Reading a PDB file
# --------------------------------------------------------------------------


class Atom:
    __slots__ = ("record", "serial", "name", "altloc", "resname", "chain", "resseq", "icode", "xyz", "occupancy", "element", "line")

    def __init__(self, line: str):
        self.record = line[:6].strip()
        self.name = line[12:16].strip()
        self.altloc = line[16].strip()
        self.resname = line[17:20].strip().upper()
        self.chain = line[21].strip() or " "
        self.icode = line[26].strip()
        self.line = line.rstrip("\n")
        try:
            self.serial = int(line[6:11])
        except ValueError:
            self.serial = 0
        try:
            self.resseq = int(line[22:26])
        except ValueError as exc:
            raise PreparationError(f"Unreadable residue number in: {line.rstrip()}") from exc
        try:
            self.xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        except ValueError as exc:
            raise PreparationError(f"Unreadable coordinates in: {line.rstrip()}") from exc
        try:
            self.occupancy = float(line[54:60])
        except ValueError:
            self.occupancy = 1.0
        element = line[76:78].strip().upper() if len(line) >= 78 else ""
        self.element = element or self.name.lstrip("0123456789")[:1].upper()

    @property
    def residue_key(self) -> tuple[str, int, str, str]:
        return (self.chain, self.resseq, self.icode, self.resname)


def read_pdb(path: Path) -> tuple[list[Atom], list[str]]:
    """Atoms, and the header lines that say what is missing."""
    atoms: list[Atom] = []
    remarks: list[str] = []
    for line in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            if len(line) < 54:
                raise PreparationError(f"Truncated atom record: {line.rstrip()}")
            atoms.append(Atom(line))
        elif line.startswith(("REMARK 465", "REMARK 470", "SSBOND", "MODRES")):
            remarks.append(line.rstrip())
        elif line.startswith("ENDMDL"):
            break  # Only the first model; NMR ensembles are the user's choice to make.
    if not atoms:
        raise PreparationError(f"No ATOM or HETATM records in {path}")
    return atoms, remarks


def classify(resname: str) -> str:
    if resname in WATERS:
        return "water"
    if resname in IONS:
        return "ion"
    if resname in CRYO:
        return "crystallization additive"
    if resname in STANDARD_RESIDUES:
        return "standard residue"
    return "other heteroatom group"


def missing_from_remarks(remarks: list[str]) -> dict[str, Any]:
    """Count what REMARK 465 and 470 say the file does not contain."""
    residues, atoms, section = [], [], None
    for line in remarks:
        if line.startswith("REMARK 465"):
            section = 465
        elif line.startswith("REMARK 470"):
            section = 470
        else:
            continue
        body = line[11:].strip()
        if not body or body.upper().startswith(("MISSING", "M RES", "RES C SSSEQI", "THE FOLLOWING", "I=INSERTION")):
            continue
        fields = body.split()
        # "<RES> <CHAIN> <SEQ>" possibly preceded by a model number.
        if len(fields) >= 3 and fields[0].isalpha() and len(fields[0]) <= 3:
            entry = " ".join(fields[:3])
            (residues if section == 465 else atoms).append(entry)
    return {
        "missing_residues": sorted(set(residues)),
        "residues_with_missing_atoms": sorted({" ".join(item.split()[:3]) for item in atoms}),
    }


def distance_nm(first: tuple[float, float, float], second: tuple[float, float, float]) -> float:
    return math.dist(first, second) / 10.0


def build_inventory(receptor: Path) -> dict[str, Any]:
    atoms, remarks = read_pdb(receptor)
    chains: dict[str, dict[str, Any]] = {}
    hetero: dict[str, dict[str, Any]] = {}
    altloc_residues: set[tuple] = set()
    insertion_codes: set[tuple] = set()
    partial_occupancy = 0
    hydrogens = 0
    alpha_carbons: dict[str, list[tuple[int, tuple[float, float, float]]]] = {}

    for atom in atoms:
        if atom.element == "H":
            hydrogens += 1
        if atom.altloc:
            altloc_residues.add(atom.residue_key)
        if atom.icode:
            insertion_codes.add(atom.residue_key)
        if atom.occupancy < 1.0:
            partial_occupancy += 1
        kind = classify(atom.resname)
        if kind == "standard residue":
            chain = chains.setdefault(
                atom.chain, {"chain": atom.chain, "residues": set(), "atoms": 0, "first": None, "last": None}
            )
            chain["residues"].add((atom.resseq, atom.icode))
            chain["atoms"] += 1
            chain["first"] = atom.resseq if chain["first"] is None else min(chain["first"], atom.resseq)
            chain["last"] = atom.resseq if chain["last"] is None else max(chain["last"], atom.resseq)
            if atom.name == "CA" and atom.altloc in ("", "A"):
                alpha_carbons.setdefault(atom.chain, []).append((atom.resseq, atom.xyz))
        else:
            group = hetero.setdefault(
                atom.resname, {"residue_name": atom.resname, "kind": kind, "copies": set(), "atoms": 0, "chains": set()}
            )
            group["copies"].add((atom.chain, atom.resseq, atom.icode))
            group["chains"].add(atom.chain)
            group["atoms"] += 1

    breaks = []
    for chain, carbons in sorted(alpha_carbons.items()):
        carbons.sort()
        for (first_seq, first_xyz), (second_seq, second_xyz) in zip(carbons, carbons[1:]):
            gap = distance_nm(first_xyz, second_xyz)
            if gap > CHAIN_BREAK_NM:
                breaks.append(
                    {
                        "chain": chain,
                        "between_residues": [first_seq, second_seq],
                        "ca_distance_nm": round(gap, 3),
                        "numbering_gap": second_seq - first_seq - 1,
                    }
                )

    missing = missing_from_remarks(remarks)
    inventory = {
        "schema_version": SCHEMA_VERSION,
        "artifact_type": INVENTORY_TYPE,
        "created_at": now(),
        "receptor": reference(receptor, "receptor structure"),
        "chains": [
            {
                "chain": name,
                "residues": len(record["residues"]),
                "atoms": record["atoms"],
                "first_residue": record["first"],
                "last_residue": record["last"],
            }
            for name, record in sorted(chains.items())
        ],
        "heteroatom_groups": [
            {
                "residue_name": record["residue_name"],
                "kind": record["kind"],
                "copies": len(record["copies"]),
                "atoms": record["atoms"],
                "chains": sorted(record["chains"]),
            }
            for _, record in sorted(hetero.items())
        ],
        "structure_notes": {
            "chain_breaks": breaks,
            "missing_residues_in_header": missing["missing_residues"],
            "residues_with_missing_atoms_in_header": missing["residues_with_missing_atoms"],
            "residues_with_alternate_locations": len(altloc_residues),
            "residues_with_insertion_codes": len(insertion_codes),
            "atoms_with_partial_occupancy": partial_occupancy,
            "hydrogens_present": hydrogens,
            "disulfide_records": sum(1 for line in remarks if line.startswith("SSBOND")),
            "modified_residue_records": sum(1 for line in remarks if line.startswith("MODRES")),
        },
    }
    inventory["decisions_required"] = decisions_required(inventory)
    return inventory


def decisions_required(inventory: dict[str, Any]) -> list[str]:
    """What a person has to settle before this structure can be docked into."""
    needed = []
    chains = inventory["chains"]
    if len(chains) > 1:
        needed.append(
            f"{len(chains)} protein chains are present ({', '.join(item['chain'] for item in chains)}): "
            "choose which belong to the receptor."
        )
    notes = inventory["structure_notes"]
    waters = [item for item in inventory["heteroatom_groups"] if item["kind"] == "water"]
    if waters:
        needed.append(f"{sum(item['copies'] for item in waters)} waters: keep or remove them.")
    for item in inventory["heteroatom_groups"]:
        if item["kind"] in ("ion", "other heteroatom group", "crystallization additive"):
            needed.append(
                f"{item['residue_name']} ({item['kind']}, {item['copies']} copies): keep it in the receptor or remove it."
            )
    if notes["missing_residues_in_header"]:
        needed.append(
            f"{len(notes['missing_residues_in_header'])} residues are listed as unmodelled: "
            "accept the gap or model it before docking (this tool does not model it)."
        )
    if notes["residues_with_missing_atoms_in_header"]:
        needed.append(
            f"{len(notes['residues_with_missing_atoms_in_header'])} residues have missing atoms: "
            "accept them or rebuild the side chains elsewhere (this tool does not rebuild them)."
        )
    if notes["chain_breaks"]:
        needed.append(f"{len(notes['chain_breaks'])} chain breaks in the coordinates: accept or repair.")
    if notes["residues_with_alternate_locations"]:
        needed.append(
            f"{notes['residues_with_alternate_locations']} residues have alternate locations: "
            "the first location of each is kept and the rest are dropped."
        )
    return needed


# --------------------------------------------------------------------------
# Plan
# --------------------------------------------------------------------------


def read_inventory(path: Path) -> dict[str, Any]:
    inventory = load(path, "receptor inventory")
    if inventory.get("artifact_type") != INVENTORY_TYPE:
        raise PreparationError("--inventory is not a receptor_inventory.")
    verify_reference(inventory.get("receptor"), "receptor structure")
    return inventory


def validate_environment_receipt(path: Path) -> dict[str, Any]:
    record = reference(path, "environment receipt")
    receipt = load(Path(record["path"]), "environment receipt")
    if receipt.get("artifact_type") != ENVIRONMENT_RECEIPT_TYPE or receipt.get("ready") is not True:
        raise PreparationError("Environment receipt is not a ready molecular_modeling_environment_receipt.")
    if not receipt.get("report", {}).get("tools", {}).get("obabel", {}).get("available"):
        raise PreparationError("Environment receipt does not verify Open Babel (obabel).")
    return record


def name_list(value: str | None) -> list[str]:
    if not value:
        return []
    names = [item.strip().upper() for item in value.split(",") if item.strip()]
    for name in names:
        if not re.fullmatch(r"[A-Z0-9]{1,3}", name):
            raise PreparationError(f"Not a residue name: {name}")
    return sorted(dict.fromkeys(names))


def build_plan(args: argparse.Namespace) -> dict[str, Any]:
    inventory = read_inventory(args.inventory)
    if not 0.0 <= args.protonation_ph <= 14.0:
        raise PreparationError("--protonation-ph must be between 0 and 14.")
    available = [item["chain"] for item in inventory["chains"]]
    chains = [item.strip() for item in (args.keep_chains or "").split(",") if item.strip()]
    if not chains:
        raise PreparationError(
            f"--keep-chains is required; this structure has {', '.join(available) or 'no protein chain'}."
        )
    unknown = [chain for chain in chains if chain not in available]
    if unknown:
        raise PreparationError(f"Chains not in the structure: {', '.join(unknown)}.")
    keep_hetero = name_list(args.keep_hetero)
    groups = {item["residue_name"]: item for item in inventory["heteroatom_groups"]}
    missing_groups = [name for name in keep_hetero if name not in groups]
    if missing_groups:
        raise PreparationError(f"Heteroatom groups not in the structure: {', '.join(missing_groups)}.")
    notes = inventory["structure_notes"]
    defects = {
        "missing_residues": len(notes["missing_residues_in_header"]),
        "residues_with_missing_atoms": len(notes["residues_with_missing_atoms_in_header"]),
        "chain_breaks": len(notes["chain_breaks"]),
    }
    if any(defects.values()) and not args.accept_defects_rationale:
        raise PreparationError(
            "This structure has unmodelled residues, missing atoms or chain breaks "
            f"({defects}). Repair them in a modelling tool, or record why docking into it is "
            "acceptable with --accept-defects-rationale."
        )
    plan = {
        "schema_version": SCHEMA_VERSION,
        "artifact_type": PLAN_TYPE,
        "created_at": now(),
        "inputs": {
            "receptor": inventory["receptor"],
            "inventory": reference(args.inventory, "receptor inventory"),
            "environment_receipt": validate_environment_receipt(args.environment_receipt),
        },
        "decisions": {
            "keep_chains": chains,
            "keep_waters": bool(args.keep_waters),
            "keep_heteroatom_groups": keep_hetero,
            "alternate_locations": "first location of each residue",
            "protonation": {
                "tool": "obabel",
                "ph": args.protonation_ph,
                "scope": "hydrogens added at the stated pH; it does not flip histidines or rebuild side chains",
            },
            "accepted_defects": defects if any(defects.values()) else {},
            "accepted_defects_rationale": args.accept_defects_rationale or None,
        },
        "outputs": {
            "filtered_pdb": "receptor_filtered.pdb",
            "protonated_pdb": "receptor_protonated.pdb",
            "docking_receptor": "receptor.pdbqt",
        },
        "scope": (
            "Selects chains and heteroatoms and adds hydrogens. It never models a missing residue, "
            "rebuilds a side chain, flips a histidine or assigns a metal coordination state."
        ),
    }
    plan["plan_sha256"] = payload_hash(plan, "plan_sha256")
    return plan


def read_plan(path: Path) -> dict[str, Any]:
    plan = load(path, "receptor preparation plan")
    if plan.get("artifact_type") != PLAN_TYPE or plan.get("schema_version") != SCHEMA_VERSION:
        raise PreparationError("--plan is not a receptor_preparation_plan.")
    if plan.get("plan_sha256") != payload_hash(plan, "plan_sha256"):
        raise PreparationError("Receptor preparation plan changed after it was written.")
    for label in ("receptor", "inventory", "environment_receipt"):
        verify_reference(plan.get("inputs", {}).get(label), label.replace("_", " "))
    return plan


# --------------------------------------------------------------------------
# Execute
# --------------------------------------------------------------------------


def filter_structure(plan: dict[str, Any], receptor: Path, destination: Path) -> dict[str, Any]:
    """Write the kept atoms, and count exactly what was left out."""
    atoms, _ = read_pdb(receptor)
    decisions = plan["decisions"]
    chains = set(decisions["keep_chains"])
    keep_hetero = set(decisions["keep_heteroatom_groups"])
    kept: list[Atom] = []
    removed = {"other_chains": 0, "waters": 0, "heteroatoms": 0, "alternate_locations": 0, "hydrogens": 0}
    seen_altloc: set[tuple[str, int, str, str]] = set()
    for atom in atoms:
        kind = classify(atom.resname)
        if kind == "standard residue":
            if atom.chain not in chains:
                removed["other_chains"] += 1
                continue
        elif kind == "water":
            if not decisions["keep_waters"] or atom.chain not in chains:
                removed["waters"] += 1
                continue
        elif atom.resname not in keep_hetero:
            removed["heteroatoms"] += 1
            continue
        if atom.element == "H":
            # Hydrogens are added again below at the stated pH, so the file
            # cannot carry a mix of someone else's and ours.
            removed["hydrogens"] += 1
            continue
        if atom.altloc:
            key = (atom.chain, atom.resseq, atom.icode, atom.name)
            if key in seen_altloc:
                removed["alternate_locations"] += 1
                continue
            seen_altloc.add(key)
        kept.append(atom)
    if not kept:
        raise PreparationError("The plan's selection keeps no atoms at all.")
    lines = [atom.line for atom in kept]
    destination.write_text("\n".join(lines) + "\nEND\n", encoding="utf-8")
    residues = {atom.residue_key for atom in kept}
    return {
        "atoms_kept": len(kept),
        "residues_kept": len(residues),
        "chains_kept": sorted({atom.chain for atom in kept}),
        "heteroatom_groups_kept": sorted(
            {atom.resname for atom in kept if classify(atom.resname) != "standard residue"}
        ),
        "atoms_removed": removed,
    }


def obabel_executable(plan: dict[str, Any]) -> str:
    receipt = load(Path(plan["inputs"]["environment_receipt"]["path"]), "environment receipt")
    recorded = receipt.get("report", {}).get("tools", {}).get("obabel", {}).get("path")
    if isinstance(recorded, str):
        candidate = Path(recorded)
        if candidate.is_absolute() and candidate.is_file() and os.access(candidate, os.X_OK):
            return str(candidate.resolve())
        raise PreparationError(
            "The environment receipt's obabel path is not an executable file; rerun environment verify."
        )
    found = shutil.which("obabel")
    if not found:
        raise PreparationError("obabel is not on PATH and the receipt records no path for it.")
    return str(Path(found).resolve())


def tool_version(executable: str) -> str | None:
    try:
        result = subprocess.run(
            [executable, "-V"], stdin=subprocess.DEVNULL, text=True, capture_output=True, timeout=60, check=False
        )
    except (OSError, subprocess.SubprocessError):
        return None
    text = (result.stdout or result.stderr).strip().splitlines()
    return text[0].strip() if text else None


def run_step(executable: str, arguments: list[str], outdir: Path, name: str, produces: Path) -> dict[str, Any]:
    command = [executable, *arguments]
    logs = outdir / "logs"
    logs.mkdir(parents=True, exist_ok=True)
    try:
        result = subprocess.run(
            command, cwd=outdir, stdin=subprocess.DEVNULL, text=True, capture_output=True, timeout=3600, check=False
        )
        returncode, stdout, stderr = result.returncode, result.stdout, result.stderr
    except (OSError, subprocess.SubprocessError) as exc:
        returncode, stdout, stderr = 127, "", str(exc)
    log = logs / f"{name}.log"
    log.write_text(stdout + "\n--- STDERR ---\n" + stderr, encoding="utf-8")
    if returncode != 0 or not produces.is_file() or produces.stat().st_size == 0:
        raise PreparationError(
            f"{name} failed (exit {returncode}); see {log}.\n{stderr.strip()[-600:]}"
        )
    return {
        "name": name,
        "command": ["obabel", *arguments],
        "returncode": returncode,
        "log": {"path": log.name, "sha256": sha256(log)},
    }


def count_atoms(path: Path, element: str) -> int:
    return sum(
        1
        for line in path.read_text(encoding="utf-8", errors="replace").splitlines()
        if line.startswith(("ATOM  ", "HETATM")) and Atom(line).element == element
    )


def execute(args: argparse.Namespace) -> dict[str, Any]:
    plan = read_plan(args.plan)
    receptor = Path(plan["inputs"]["receptor"]["path"])
    outdir = Path(args.output_dir).expanduser().resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    names = plan["outputs"]
    existing = [name for name in names.values() if (outdir / name).exists()]
    if existing and not args.overwrite:
        raise PreparationError(
            f"{outdir} already holds {', '.join(existing)}. Use a new --output-dir, or --overwrite."
        )

    filtered = outdir / names["filtered_pdb"]
    selection = filter_structure(plan, receptor, filtered)

    executable = obabel_executable(plan)
    protonated = outdir / names["protonated_pdb"]
    docking = outdir / names["docking_receptor"]
    steps = [
        run_step(
            executable,
            [filtered.name, "-O", protonated.name, "-p", f"{plan['decisions']['protonation']['ph']:g}"],
            outdir,
            "add_hydrogens",
            protonated,
        ),
        run_step(
            executable,
            [protonated.name, "-O", docking.name, "-xr"],
            outdir,
            "write_docking_receptor",
            docking,
        ),
    ]
    warnings = []
    if plan["decisions"]["accepted_defects"]:
        warnings.append(
            "Docked into a structure with accepted defects: "
            f"{plan['decisions']['accepted_defects']}. Rationale: {plan['decisions']['accepted_defects_rationale']}"
        )
    if not plan["decisions"]["keep_waters"]:
        warnings.append("All waters were removed; any water-mediated contact cannot be found by this docking.")
    if not plan["decisions"]["keep_heteroatom_groups"]:
        warnings.append("No heteroatom group was kept; cofactors and metals are absent from the receptor.")
    receipt = {
        "schema_version": SCHEMA_VERSION,
        "artifact_type": RECEIPT_TYPE,
        "created_at": now(),
        "plan": reference(args.plan, "receptor preparation plan"),
        "inputs": plan["inputs"],
        "decisions": plan["decisions"],
        "selection": selection,
        "tool": {"path": executable, "version": tool_version(executable)},
        "steps": steps,
        "outputs": {
            "filtered_pdb": {"path": str(filtered), "sha256": sha256(filtered)},
            "protonated_pdb": {"path": str(protonated), "sha256": sha256(protonated)},
            "docking_receptor": {"path": str(docking), "sha256": sha256(docking)},
        },
        "hydrogens_added": count_atoms(protonated, "H"),
        "warnings": warnings,
        "scope": plan["scope"],
    }
    return receipt


def verify(path: Path) -> dict[str, Any]:
    receipt = load(path, "receptor preparation receipt")
    if receipt.get("artifact_type") != RECEIPT_TYPE:
        raise PreparationError("--receipt is not a receptor_preparation_receipt.")
    failures, notes = [], []
    for label, record in {**receipt.get("inputs", {}), "plan": receipt.get("plan")}.items():
        try:
            verify_reference(record, label)
        except PreparationError as exc:
            (notes if "missing" in str(exc) else failures).append(str(exc))
    base = Path(path).expanduser().resolve().parent
    for label, record in receipt.get("outputs", {}).items():
        target = Path(record.get("path", ""))
        if not target.is_file():
            target = base / Path(record.get("path", "")).name
        if not target.is_file():
            notes.append(f"output {label} is no longer at its recorded path: {record.get('path')}")
        elif sha256(target) != record.get("sha256"):
            failures.append(f"output {label} changed after preparation: {record.get('path')}")
    return {
        "receipt": str(Path(path).resolve()),
        "valid": not failures,
        "failures": failures,
        "notes": notes,
        "docking_receptor_sha256": receipt.get("outputs", {}).get("docking_receptor", {}).get("sha256"),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)

    survey = commands.add_parser("inventory", help="List what the raw structure contains and what needs deciding.")
    survey.add_argument("--receptor", type=Path, required=True, help="The raw PDB file, as downloaded.")
    survey.add_argument("--output", type=Path, required=True)

    planner = commands.add_parser("plan", help="Record the preparation decisions.")
    planner.add_argument("--inventory", type=Path, required=True)
    planner.add_argument("--environment-receipt", type=Path, required=True)
    planner.add_argument("--keep-chains", required=True, help="Comma-separated chain ids, for example A or A,B.")
    planner.add_argument("--keep-waters", action="store_true", help="Keep crystallographic waters in the receptor.")
    planner.add_argument("--keep-hetero", help="Comma-separated residue names to keep, for example ZN,NAD.")
    planner.add_argument("--protonation-ph", type=float, default=7.4)
    planner.add_argument(
        "--accept-defects-rationale",
        help="Why docking into a structure with missing residues, missing atoms or chain breaks is acceptable.",
    )
    planner.add_argument("--output", type=Path, required=True)

    runner = commands.add_parser("execute", help="Carry out the plan and write a receipt.")
    runner.add_argument("--plan", type=Path, required=True)
    runner.add_argument("--output-dir", type=Path, required=True)
    runner.add_argument("--overwrite", action="store_true")
    runner.add_argument("--output", type=Path, required=True)

    checker = commands.add_parser("verify", help="Re-hash a receipt's inputs and outputs.")
    checker.add_argument("--receipt", type=Path, required=True)

    args = parser.parse_args(argv)
    try:
        if args.command == "inventory":
            data = build_inventory(args.receptor)
        elif args.command == "plan":
            data = build_plan(args)
        elif args.command == "execute":
            data = execute(args)
        else:
            result = verify(args.receipt)
            print(json.dumps(result, indent=2))
            return 0 if result["valid"] else 1
    except PreparationError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1
    write(args.output, data)
    if args.command == "inventory":
        for item in data["decisions_required"]:
            print(f"- {item}")
    print(f"Success! Data written to: {Path(args.output).resolve()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
