#!/usr/bin/env python3
"""GNINA/Vina runner with a normalized, auditable result contract."""

from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import math
import os
import re
import subprocess
import sys
from pathlib import Path
from typing import Any


class DockingError(ValueError):
    pass


def stamp() -> str:
    return dt.datetime.now(dt.timezone.utc).isoformat()


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_json(path: Path) -> dict[str, Any]:
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception as e:
        raise DockingError(f"Cannot read {path}: {e}") from e


def validate_environment_receipt(
    receipt: dict[str, Any], profile: str, engine: str
) -> None:
    if (
        receipt.get("artifact_type") != "molecular_modeling_environment_receipt"
        or receipt.get("schema_version") != "1.1"
    ):
        raise DockingError(
            "Environment receipt schema is unsupported; rerun environment verify."
        )
    if receipt.get("profile") != profile:
        raise DockingError("Environment receipt profile does not match --profile.")
    ready = receipt.get("ready")
    if not isinstance(ready, bool) or not ready:
        raise DockingError(
            "Environment receipt is not ready; resolve its warnings before docking."
        )
    try:
        created_at = dt.datetime.fromisoformat(
            receipt["created_at"].replace("Z", "+00:00")
        )
    except (KeyError, TypeError, ValueError) as exc:
        raise DockingError(
            "Environment receipt has no valid created_at timestamp."
        ) from exc
    if dt.datetime.now(dt.timezone.utc) - created_at.astimezone(
        dt.timezone.utc
    ) > dt.timedelta(days=7):
        raise DockingError(
            "Environment receipt is older than seven days; rerun environment verify."
        )
    tools = receipt.get("report", {}).get("tools", {})
    if engine and not tools.get(engine, {}).get("available"):
        raise DockingError(f"Environment receipt does not verify {engine}.")


def receipt_executable(receipt: dict[str, Any], engine: str) -> str:
    """Return the exact executable that the verified receipt recorded.

    A later PATH lookup could select a different binary than the audited one,
    especially after a user-space package-manager install.  Require an
    absolute, currently executable path instead.
    """
    record = receipt.get("report", {}).get("tools", {}).get(engine, {})
    raw_path = record.get("path")
    if not record.get("available") or not isinstance(raw_path, str):
        raise DockingError(f"Environment receipt does not verify {engine}.")
    executable = Path(raw_path)
    try:
        valid = (
            executable.is_absolute()
            and executable.is_file()
            and os.access(executable, os.X_OK)
        )
    except OSError:
        valid = False
    if not valid:
        raise DockingError(
            f"Environment receipt does not contain a verified absolute executable path for {engine}; rerun environment verify."
        )
    return str(executable.resolve())


def receptor_preparation(path: str | None, receptor: Path) -> dict[str, Any] | None:
    """Bind this run to the receipt that produced the receptor, if there is one.

    The receptor is where most of the silent scientific choices live: which
    chains, which waters, which cofactors, what protonation. When a
    `receptor-preparation` receipt is given, the receptor file must be the one
    it produced, and the manifest records it.
    """
    if path is None:
        return None
    record = read_json(Path(path))
    if record.get("artifact_type") != "receptor_preparation_receipt":
        raise DockingError("--receptor-preparation is not a receptor_preparation_receipt.")
    prepared = record.get("outputs", {}).get("docking_receptor", {})
    if not isinstance(prepared, dict) or not isinstance(prepared.get("sha256"), str):
        raise DockingError("The receptor preparation receipt records no docking receptor hash.")
    if digest(receptor) != prepared["sha256"]:
        raise DockingError(
            "The receptor file is not the one the preparation receipt produced "
            f"({prepared.get('path')}). Dock into the prepared receptor, or prepare this one."
        )
    return {
        **file_reference(Path(path)),
        "decisions": record.get("decisions"),
        "accepted_defects": record.get("decisions", {}).get("accepted_defects") or {},
        "warnings": record.get("warnings", []),
    }


def parse_vector(value: str, name: str) -> list[float]:
    try:
        vals = [float(v) for v in value.split(",")]
    except ValueError as e:
        raise DockingError(f"{name} must be x,y,z") from e
    if len(vals) != 3:
        raise DockingError(f"{name} must contain three numbers")
    if name == "size" and any(v <= 0 for v in vals):
        raise DockingError(f"{name} must contain three positive numbers")
    return vals


def reference_ligand_atoms(path: Path) -> list[tuple[float, float, float]]:
    """Heavy-atom coordinates of a reference ligand, for deriving a search box."""
    suffix = path.suffix.lower()
    atoms: list[tuple[float, float, float]] = []
    text = path.read_text(encoding="utf-8", errors="replace")
    if suffix in (".pdb", ".pdbqt", ".ent"):
        for line in text.splitlines():
            if not line.startswith(("ATOM", "HETATM")):
                continue
            element = line[76:78].strip().upper() or line[12:16].strip()[:1].upper()
            if element in ("H", "HD", "HS"):
                continue
            try:
                atoms.append(
                    (float(line[30:38]), float(line[38:46]), float(line[46:54]))
                )
            except ValueError as error:
                raise DockingError(
                    f"Reference ligand has an unreadable coordinate line: {line[:30]}"
                ) from error
    elif suffix in (".sdf", ".mol"):
        lines = text.splitlines()
        if len(lines) < 4:
            raise DockingError("Reference ligand SDF is too short to read.")
        try:
            count = int(lines[3][:3])
        except ValueError as error:
            raise DockingError(
                "Reference ligand SDF has no readable counts line."
            ) from error
        for line in lines[4 : 4 + count]:
            fields = line.split()
            if len(fields) < 4:
                raise DockingError("Reference ligand SDF has a malformed atom block.")
            if fields[3].upper() == "H":
                continue
            atoms.append((float(fields[0]), float(fields[1]), float(fields[2])))
    else:
        raise DockingError("Reference ligand must be a PDB, PDBQT, SDF, or MOL file.")
    if not atoms:
        raise DockingError("Reference ligand contains no heavy atoms.")
    return atoms


def box_from_reference(path: Path, padding: float) -> tuple[list[float], list[float]]:
    """Bounding box of the reference ligand, padded on every side."""
    atoms = reference_ligand_atoms(path)
    center: list[float] = []
    size: list[float] = []
    for axis in range(3):
        values = [atom[axis] for atom in atoms]
        low, high = min(values), max(values)
        center.append(round((low + high) / 2, 3))
        size.append(round(high - low + 2 * padding, 3))
    return center, size


def optional_float(value: str | None) -> float | None:
    try:
        return float(value) if value is not None else None
    except ValueError:
        return None


def engine_command(
    engine: str,
    receptor: Path,
    ligand: Path,
    center: list[float],
    size: list[float],
    seed: int,
    out: Path,
    search: dict[str, Any],
) -> list[str]:
    """The full command line, with every search setting written out.

    Nothing is left to the engine's default, so the manifest and the command
    agree on how much searching was done; a rerun with the same manifest is
    the same run.
    """
    if engine == "gnina":
        return [
            "gnina",
            "-r",
            str(receptor),
            "-l",
            str(ligand),
            "--center_x",
            str(center[0]),
            "--center_y",
            str(center[1]),
            "--center_z",
            str(center[2]),
            "--size_x",
            str(size[0]),
            "--size_y",
            str(size[1]),
            "--size_z",
            str(size[2]),
            "--seed",
            str(seed),
            "--exhaustiveness",
            str(search["exhaustiveness"]),
            "--num_modes",
            str(search["num_modes"]),
            "--cpu",
            str(search["cpu"]),
            "--cnn_scoring",
            str(search["cnn_scoring"]),
            "-o",
            str(out),
        ]
    return [
        "vina",
        "--receptor",
        str(receptor),
        "--ligand",
        str(ligand),
        "--center_x",
        str(center[0]),
        "--center_y",
        str(center[1]),
        "--center_z",
        str(center[2]),
        "--size_x",
        str(size[0]),
        "--size_y",
        str(size[1]),
        "--size_z",
        str(size[2]),
        "--seed",
        str(seed),
        "--exhaustiveness",
        str(search["exhaustiveness"]),
        "--num_modes",
        str(search["num_modes"]),
        "--cpu",
        str(search["cpu"]),
        "--out",
        str(out),
    ]


def make_pose(
    engine: str,
    rank: int,
    affinity: float,
    source_file: Path,
    score_source: str,
) -> dict[str, Any]:
    score_key = (
        "vina_affinity_kcal_mol" if engine == "vina" else "gnina_vina_affinity_kcal_mol"
    )
    return {
        "pose_id": f"pose_{rank:03d}",
        "rank": rank,
        "source_file": str(source_file.resolve()),
        "score_source": score_source,
        "scores": {score_key: affinity},
        "confidence": {},
    }


def parse_poses_from_pdbqt(engine: str, path: Path) -> list[dict[str, Any]]:
    """Primary parser: per-pose REMARK records inside the output PDBQT."""
    poses: list[dict[str, Any]] = []
    for line in path.read_text(errors="replace").splitlines():
        if line.startswith("REMARK VINA RESULT:"):
            parts = line.split()
            try:
                score = float(parts[3])
            except (IndexError, ValueError):
                continue
            poses.append(make_pose(engine, len(poses) + 1, score, path, "pdbqt_remark"))
        elif engine == "gnina" and line.startswith("REMARK minimizedAffinity"):
            try:
                score = float(line.split()[-1])
            except ValueError:
                continue
            poses.append(make_pose(engine, len(poses) + 1, score, path, "pdbqt_remark"))
        elif engine == "gnina" and poses and line.startswith("REMARK CNNscore"):
            parts = line.split()
            score = optional_float(parts[-1] if parts else None)
            if score is not None:
                poses[-1]["scores"]["gnina_cnn_score"] = score
        elif engine == "gnina" and poses and line.startswith("REMARK CNNaffinity"):
            parts = line.split()
            affinity = optional_float(parts[-1] if parts else None)
            if affinity is not None:
                poses[-1]["scores"]["gnina_cnn_affinity_kcal_mol"] = affinity
    return poses


# mode | affinity | rmsd l.b. | rmsd u.b.        (vina table)
# mode | affinity | CNNscore   | CNNaffinity      (gnina table)
_TABLE_ROW = re.compile(
    r"^\s*(\d+)\s+(-?\d+(?:\.\d+)?)(?:\s+(-?\d+(?:\.\d+)?))?(?:\s+(-?\d+(?:\.\d+)?))?\s*$"
)
_MINIMIZED_AFFINITY = re.compile(r"minimizedAffinity:\s*(-?\d+(?:\.\d+)?)")


def parse_poses_from_log(engine: str, log_path: Path) -> list[dict[str, Any]]:
    """Fallback parser: recover ranked scores from the engine's stdout table.

    Used when the PDBQT lacks parseable REMARK records (engine version drift,
    truncated output). Scores are identical to the REMARK values; only the
    provenance flag differs.
    """
    lines = log_path.read_text(errors="replace").splitlines()
    poses: list[dict[str, Any]] = []
    in_table = False
    for line in lines:
        if line.startswith("-----"):
            in_table = True
            continue
        if in_table:
            if not line.strip():
                in_table = False
                continue
            match = _TABLE_ROW.match(line)
            if not match:
                continue
            affinity = optional_float(match.group(2))
            if affinity is None:
                continue
            pose = make_pose(
                engine, len(poses) + 1, affinity, log_path, "engine_log_table"
            )
            if engine == "gnina" and match.group(3) and match.group(4):
                cnn_score = optional_float(match.group(3))
                cnn_affinity = optional_float(match.group(4))
                if cnn_score is not None and cnn_affinity is not None:
                    pose["scores"]["gnina_cnn_score"] = cnn_score
                    pose["scores"]["gnina_cnn_affinity_kcal_mol"] = cnn_affinity
            poses.append(pose)
    if poses:
        return poses
    if engine == "gnina":
        # Last resort: per-pose "minimizedAffinity:" lines from verbose GNINA logs.
        affinities = []
        for line in lines:
            match = _MINIMIZED_AFFINITY.search(line)
            if not match:
                continue
            affinity = optional_float(match.group(1))
            if affinity is not None:
                affinities.append(affinity)
        poses = [
            make_pose(engine, i + 1, score, log_path, "gnina_minimized_affinity")
            for i, score in enumerate(affinities)
        ]
    return poses


def parse_scores(
    engine: str, path: Path, log_path: Path | None = None
) -> list[dict[str, Any]]:
    poses = parse_poses_from_pdbqt(engine, path) if path.is_file() else []
    if not poses and log_path is not None and log_path.is_file():
        poses = parse_poses_from_log(engine, log_path)
    return poses


def export_pose_coordinates(
    source: Path, poses: list[dict[str, Any]], output_dir: Path
) -> None:
    """Write one hash-bound PDBQT file per ranked pose.

    A docking output with multiple MODEL blocks is not a safe MD coordinate
    reference until the selected model has its own immutable file.
    """
    if not poses:
        return
    text = source.read_text(encoding="utf-8", errors="replace")
    lines = text.splitlines(keepends=True)
    models: list[str] = []
    current: list[str] | None = None
    for line in lines:
        if line.startswith("MODEL"):
            if current is not None:
                raise DockingError("Docking PDBQT contains a nested MODEL block.")
            current = [line]
        elif current is not None:
            current.append(line)
            if line.startswith("ENDMDL"):
                models.append("".join(current))
                current = None
    if current is not None:
        raise DockingError("Docking PDBQT has a MODEL block without ENDMDL.")
    if not models:
        if len(poses) != 1:
            raise DockingError(
                "Docking output has multiple ranked poses but no MODEL blocks."
            )
        models = [text]
    if len(models) != len(poses):
        raise DockingError("Docking MODEL count does not match the ranked-pose count.")
    output_dir.mkdir(parents=True, exist_ok=True)
    for index, (pose, model) in enumerate(zip(poses, models, strict=True), start=1):
        path = output_dir / f"pose_{index:03d}.pdbqt"
        path.write_text(model, encoding="utf-8")
        pose["coordinate_file"] = {
            "path": str(path.resolve()),
            "sha256": digest(path),
            "format": "pdbqt",
        }


def engine_version(executable: str) -> str | None:
    """The engine's own version string, so a rerun can be compared to this one."""
    try:
        result = subprocess.run(
            [executable, "--version"],
            stdin=subprocess.DEVNULL,
            text=True,
            capture_output=True,
            timeout=60,
            check=False,
        )
    except (OSError, subprocess.SubprocessError):
        return None
    text = (result.stdout or result.stderr).strip().splitlines()
    return text[0].strip() if text else None


def file_reference(path: Path) -> dict[str, Any] | None:
    path = Path(path)
    if not path.is_file():
        return None
    return {"path": str(path.resolve()), "sha256": digest(path)}


def run_engine(
    engine: str,
    executable: str,
    args: argparse.Namespace,
    center: list[float],
    size: list[float],
    outdir: Path,
    search: dict[str, Any],
    seed: int,
) -> dict[str, Any]:
    raw = outdir / f"{engine}_poses.pdbqt"
    log_path = outdir / f"{engine}.log"
    command = engine_command(
        engine,
        Path(args.receptor).resolve(),
        Path(args.ligand).resolve(),
        center,
        size,
        seed,
        raw,
        search,
    )
    command[0] = executable
    result = subprocess.run(
        command, stdin=subprocess.DEVNULL, text=True, capture_output=True, check=False
    )
    log_path.write_text(
        result.stdout + "\n--- STDERR ---\n" + result.stderr, encoding="utf-8"
    )
    poses = parse_scores(engine, raw, log_path) if result.returncode == 0 else []
    reason = None
    if poses:
        try:
            export_pose_coordinates(raw, poses, outdir / "individual-poses")
        except DockingError as exc:
            poses = []
            reason = str(exc)
    return {
        "engine": engine,
        "status": "completed" if poses else "failed",
        "seed": seed,
        "executable": {"path": executable, "version": engine_version(executable)},
        "returncode": result.returncode,
        "command": command,
        "search": dict(search),
        "raw_output": str(raw.resolve()),
        "artifacts": {
            kind: reference
            for kind, reference in (
                ("raw_poses", file_reference(raw)),
                ("log", file_reference(log_path)),
            )
            if reference is not None
        },
        "poses": poses,
        "reason": None if poses else reason or "No valid pose output was produced.",
    }


AGREEMENT_RMSD_ANGSTROM = 2.0


def top_pose_file(run: dict[str, Any] | None) -> Path | None:
    """The hash-bound file of a replicate's best-ranked pose."""
    if run is None:
        return None
    poses = run.get("poses") or []
    if not poses:
        return None
    reference = poses[0].get("coordinate_file") or {}
    path = reference.get("path")
    return Path(path) if isinstance(path, str) and Path(path).is_file() else None


def pose_rmsd(primary: Path | None, other: Path | None) -> float | None:
    """Heavy-atom RMSD between two poses of the same ligand, atoms in file order.

    Both files come from the same input ligand through the same engine, so the
    atom order matches and no correspondence search is needed. This is *not* a
    symmetry-corrected RMSD: for a symmetric ligand (a benzene ring, a
    tert-butyl group) two placements that a chemist would call the same can
    still score a large value here. The manifest says so beside the number.
    """
    if primary is None or other is None:
        return None
    try:
        left = reference_ligand_atoms(primary)
        right = reference_ligand_atoms(other)
    except DockingError:
        return None
    if len(left) != len(right) or not left:
        return None
    total = sum(
        (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2
        for a, b in zip(left, right, strict=True)
    )
    return round(math.sqrt(total / len(left)), 3)


RANKING_SCORE_KEYS = ("vina_affinity_kcal_mol", "gnina_vina_affinity_kcal_mol")


def best_score(run: dict[str, Any] | None) -> float | None:
    """The ranking score of a replicate's best-ranked pose.

    Only the score the engine ranks by is compared across seeds. GNINA also
    reports a CNN score (0 to 1, higher is better) and a CNN affinity on its
    own scale; folding those into one number would make the spread meaningless.
    """
    if run is None:
        return None
    poses = run.get("poses") or []
    if not poses:
        return None
    scores = poses[0].get("scores") or {}
    for key in RANKING_SCORE_KEYS:
        value = scores.get(key)
        if isinstance(value, (int, float)):
            return float(value)
    return None


def reproducibility(records: list[dict[str, Any]]) -> dict[str, Any]:
    """What repeating the search with other seeds did and did not agree on.

    Docking is a stochastic search. One seed says nothing about whether the
    pose is the engine's answer or one lucky run, so this summarizes the
    spread across seeds instead of hiding it. It is a statement about the
    search, not about the biology: agreeing replicates mean the engine is
    consistent, not that the pose is right.
    """
    completed = [r for r in records if r["status"] == "completed"]
    scores = [r["best_score"] for r in completed if r["best_score"] is not None]
    deviations = [
        r["top_pose_rmsd_to_primary_angstrom"]
        for r in records[1:]
        if r.get("top_pose_rmsd_to_primary_angstrom") is not None
    ]
    agreeing = [d for d in deviations if d <= AGREEMENT_RMSD_ANGSTROM]
    summary: dict[str, Any] = {
        "replicates": len(records),
        "completed": len(completed),
        "seeds": [r["seed"] for r in records],
        "best_score_per_replicate": [r["best_score"] for r in records],
        "top_pose_rmsd_to_primary_angstrom": [
            r.get("top_pose_rmsd_to_primary_angstrom") for r in records
        ],
        "agreement_cutoff_angstrom": AGREEMENT_RMSD_ANGSTROM,
        "score_note": (
            "Scores are the engine's own ranking score in kcal/mol; GNINA's CNN outputs "
            "are not mixed in."
        ),
        "rmsd_note": (
            "Atoms are compared in file order and symmetry is not corrected for, so a "
            "symmetric ligand can show a large RMSD for two placements that are "
            "chemically the same."
        ),
    }
    if scores:
        summary["best_score_range"] = {
            "min": round(min(scores), 3),
            "max": round(max(scores), 3),
            "spread": round(max(scores) - min(scores), 3),
            "mean": round(sum(scores) / len(scores), 3),
        }
        if len(scores) > 1:
            mean = sum(scores) / len(scores)
            variance = sum((v - mean) ** 2 for v in scores) / (len(scores) - 1)
            summary["best_score_range"]["stdev"] = round(math.sqrt(variance), 3)
    if len(records) < 2:
        summary["verdict"] = (
            "Single seed: this run makes no statement about whether the pose is "
            "reproducible. Rerun with --replicates to get one."
        )
    elif len(completed) < len(records):
        summary["verdict"] = (
            f"{len(completed)} of {len(records)} replicates produced poses; "
            "the ones that failed are in engine_attempts."
        )
    elif not deviations:
        summary["verdict"] = (
            "Replicates completed but their top poses could not be compared; "
            "see top_pose_rmsd_to_primary_angstrom."
        )
    else:
        summary["verdict"] = (
            f"{len(agreeing) + 1} of {len(records)} replicates placed the ligand within "
            f"{AGREEMENT_RMSD_ANGSTROM} A of the primary pose "
            f"(largest deviation {max(deviations)} A)."
        )
    return summary


def reproducibility_warnings(summary: dict[str, Any]) -> list[str]:
    """Say in the manifest itself where the replicate evidence is thin."""
    warnings: list[str] = []
    if summary["replicates"] < 2:
        warnings.append(
            "Docked with one seed. A single stochastic search is not evidence that the "
            "pose is reproducible; --replicates 3 or more is the cheapest way to find out."
        )
        return warnings
    deviations = [
        value
        for value in summary["top_pose_rmsd_to_primary_angstrom"][1:]
        if value is not None
    ]
    if deviations and max(deviations) > AGREEMENT_RMSD_ANGSTROM:
        warnings.append(
            f"Replicate top poses disagree by up to {max(deviations)} A. Either the "
            "search is not converged (raise --exhaustiveness) or there is more than one "
            "plausible binding mode; look at the poses before carrying one into MD."
        )
    spread = (summary.get("best_score_range") or {}).get("spread")
    if isinstance(spread, (int, float)) and spread > 1.0:
        warnings.append(
            f"Best scores across seeds span {spread} kcal/mol, which is wide for one "
            "ligand in one box; treat the ranking as unsettled."
        )
    return warnings


def backend_fallback_reason(
    runs: list[dict[str, Any]], successful: dict[str, Any] | None
) -> str | None:
    if successful is None:
        return None
    return next(
        (
            str(run["reason"])
            for run in runs
            if run["status"] != "completed" and run.get("reason")
        ),
        None,
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="cmd", required=True)
    run = sub.add_parser("run")
    run.add_argument("--backend", choices=("auto", "gnina", "vina"), required=True)
    run.add_argument(
        "--profile",
        choices=("wsl2-gpu", "linux-gpu", "cpu-fallback", "container-gpu"),
        required=True,
    )
    run.add_argument("--receptor", required=True)
    run.add_argument("--ligand", required=True)
    run.add_argument("--center")
    run.add_argument("--size")
    run.add_argument(
        "--autobox-ligand",
        help="derive the search box from this reference ligand (for example the co-crystal ligand) instead of --center/--size",
    )
    run.add_argument(
        "--autobox-padding",
        type=float,
        default=4.0,
        help="angstroms added on every side of the reference ligand (default: 4.0)",
    )
    run.add_argument("--seed", type=int, required=True)
    run.add_argument(
        "--replicates",
        type=int,
        default=1,
        help=(
            "independent searches to run, seeded --seed, --seed+1, ...; the first is the "
            "primary run and the rest test whether its pose is reproducible (default: 1)"
        ),
    )
    run.add_argument(
        "--receptor-preparation",
        help=(
            "receptor-preparation receipt that produced --receptor, so the chain, water, "
            "cofactor and protonation decisions are recorded with the docking result"
        ),
    )
    run.add_argument(
        "--exhaustiveness",
        type=int,
        default=8,
        help="how hard the engine searches each pose (both engines' own default: 8)",
    )
    run.add_argument(
        "--num-modes",
        type=int,
        default=9,
        help="how many poses to keep (default: 9)",
    )
    run.add_argument(
        "--cpu",
        type=int,
        default=1,
        help="CPU threads the engine may use; fixed so a rerun searches the same way (default: 1)",
    )
    run.add_argument(
        "--cnn-scoring",
        choices=("none", "rescore", "refinement", "all"),
        default="rescore",
        help="GNINA CNN stage, recorded in the manifest and ignored by Vina (default: rescore)",
    )
    run.add_argument("--environment-receipt", required=True)
    run.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()

    receptor = Path(args.receptor).resolve()
    ligand = Path(args.ligand).resolve()
    started_at = stamp()
    try:
        if not receptor.is_file() or not ligand.is_file():
            raise DockingError("Receptor and ligand input files are required")
        receipt = read_json(Path(args.environment_receipt))
        if args.exhaustiveness < 1 or args.num_modes < 1 or args.cpu < 1:
            raise DockingError(
                "--exhaustiveness, --num-modes and --cpu must each be at least 1."
            )
        if args.replicates < 1:
            raise DockingError("--replicates must be at least 1.")
        preparation = receptor_preparation(args.receptor_preparation, receptor)
        search = {
            "exhaustiveness": args.exhaustiveness,
            "num_modes": args.num_modes,
            "cpu": args.cpu,
            "cnn_scoring": args.cnn_scoring,
        }
        explicit = args.center is not None and args.size is not None
        if explicit == bool(args.autobox_ligand):
            raise DockingError(
                "Give either --center with --size or --autobox-ligand, not both and not neither."
            )
        if explicit:
            center = parse_vector(args.center, "center")
            size = parse_vector(args.size, "size")
            box_basis: dict[str, Any] = {"basis": "explicit"}
        else:
            reference = Path(args.autobox_ligand).resolve()
            if not reference.is_file():
                raise DockingError(
                    "Reference ligand file is required for --autobox-ligand"
                )
            if args.autobox_padding <= 0:
                raise DockingError("--autobox-padding must be greater than zero")
            center, size = box_from_reference(reference, args.autobox_padding)
            box_basis = {
                "basis": "reference-ligand",
                "reference_ligand": {
                    "path": str(reference),
                    "sha256": digest(reference),
                    "padding_angstrom": args.autobox_padding,
                },
            }
        args.output_dir.mkdir(parents=True, exist_ok=True)

        if args.backend == "auto":
            validate_environment_receipt(receipt, args.profile, "")
            try:
                validate_environment_receipt(receipt, args.profile, "gnina")
                route = ["gnina", "vina"]
            except DockingError:
                validate_environment_receipt(receipt, args.profile, "vina")
                route = ["vina"]
        else:
            validate_environment_receipt(receipt, args.profile, args.backend)
            route = [args.backend]
        seeds = [args.seed + offset for offset in range(args.replicates)]
        replicates: list[dict[str, Any]] = []
        runs: list[dict[str, Any]] = []
        successful: dict[str, Any] | None = None
        primary_pose: Path | None = None
        for index, seed in enumerate(seeds, start=1):
            outdir = (
                args.output_dir
                if args.replicates == 1
                else args.output_dir / f"replicate_{index:02d}"
            )
            outdir.mkdir(parents=True, exist_ok=True)
            attempts: list[dict[str, Any]] = []
            for engine in route:
                executable = receipt_executable(receipt, engine)
                attempt = run_engine(
                    engine, executable, args, center, size, outdir, search, seed
                )
                attempts.append(attempt)
                if attempt["status"] == "completed":
                    break
            completed = next(
                (r for r in attempts if r["status"] == "completed"), None
            )
            pose_file = top_pose_file(completed)
            if index == 1:
                runs, successful, primary_pose = attempts, completed, pose_file
            replicates.append(
                {
                    "replicate": index,
                    "seed": seed,
                    "directory": str(outdir.resolve()),
                    "status": "completed" if completed else "failed",
                    "engine": completed["engine"] if completed else None,
                    "best_score": best_score(completed),
                    "top_pose": file_reference(pose_file) if pose_file else None,
                    "top_pose_rmsd_to_primary_angstrom": (
                        (0.0 if pose_file else None)
                        if index == 1
                        else pose_rmsd(primary_pose, pose_file)
                    ),
                    "engine_attempts": [
                        {k: v for k, v in r.items() if k != "poses"} for r in attempts
                    ],
                }
            )
        agreement = reproducibility(replicates)

        manifest = {
            "schema_version": "1.1",
            "artifact_type": "docking_manifest",
            "created_at": started_at,
            "inputs": {
                "receptor": {"path": str(receptor), "sha256": digest(receptor)},
                "ligand": {"path": str(ligand), "sha256": digest(ligand)},
            },
            "receptor": {"path": str(receptor), "sha256": digest(receptor)},
            "engine": successful["engine"] if successful else None,
            "engine_executable": successful["executable"] if successful else None,
            "search": search,
            "engine_attempts": [
                {k: v for k, v in r.items() if k != "poses"} for r in runs
            ],
            "seed": args.seed,
            "seeds": seeds,
            "replicates": replicates,
            "reproducibility": agreement,
            "receptor_preparation": preparation,
            "search_box": {"center": center, "size": size, **box_basis},
            "environment_receipt": {
                **file_reference(Path(args.environment_receipt)),
                "ready": receipt.get("ready"),
                "profile": args.profile,
            },
            "backend_fallback": backend_fallback_reason(runs, successful),
            "warnings": (
                [
                    "Vina produced these poses, so --cnn-scoring was recorded but not applied; "
                    "the scores are Vina's own."
                ]
                if successful and successful["engine"] == "vina" and args.cnn_scoring != "none"
                else []
            )
            + reproducibility_warnings(agreement)
            + (
                []
                if preparation
                else [
                    "No receptor-preparation receipt was given, so how this receptor was "
                    "protonated and which chains, waters and cofactors it keeps is outside "
                    "the audit chain. Run the receptor-preparation step and pass its receipt "
                    "with --receptor-preparation."
                ]
            )
            + (preparation.get("warnings") or [] if preparation else []),
            "timestamps": {"started_at": started_at, "completed_at": stamp()},
        }
        (args.output_dir / "docking_manifest.json").write_text(
            json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
        )
        poses_doc = {
            "schema_version": "1.0",
            "artifact_type": "ranked_docking_poses",
            "engine": successful["engine"] if successful else None,
            "poses": successful["poses"] if successful else [],
        }
        (args.output_dir / "ranked_poses.json").write_text(
            json.dumps(poses_doc, indent=2) + "\n", encoding="utf-8"
        )
        (args.output_dir / "docking_report.md").write_text(
            "# Docking report\n\n"
            f"Backend: {manifest['engine'] or 'failed'}\n\n"
            f"Replicates: {agreement['completed']} of {agreement['replicates']} completed. "
            f"{agreement['verdict']}\n\n"
            "Docking and CNN values are engine-specific ranking outputs, "
            "not experimental affinities or binding free energies.\n",
            encoding="utf-8",
        )
    except DockingError as e:
        print(f"Error: {e}", file=sys.stderr)
        raise SystemExit(1) from e
    print(f"Success! Data written to: {args.output_dir / 'docking_manifest.json'}")
    if not successful:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
