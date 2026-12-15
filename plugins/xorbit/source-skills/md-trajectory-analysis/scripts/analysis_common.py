"""Shared bookkeeping for trajectory analysis: every run leaves a manifest.

An analysis manifest names the trajectory it read (path and SHA256), the
GROMACS that ran, every command with its group selections and log, and the
SHA256 of every file it wrote. `md-simulation-plotting` reads it, so a figure
can be traced back to the trajectory it was drawn from.
"""

from __future__ import annotations

import datetime as dt
import hashlib
import json
import os
import shutil
import subprocess
from pathlib import Path
from typing import Any

SCHEMA_VERSION = "1.0"
RECEIPT_TYPE = "molecular_modeling_environment_receipt"


class AnalysisError(ValueError):
    pass


def now() -> str:
    return dt.datetime.now(dt.timezone.utc).isoformat()


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_json(path: Path, label: str) -> dict[str, Any]:
    try:
        data = json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise AnalysisError(f"Cannot read {label} {path}: {exc}") from exc
    if not isinstance(data, dict):
        raise AnalysisError(f"{label} must contain a JSON object: {path}")
    return data


def input_reference(path: Path, label: str) -> dict[str, str]:
    resolved = Path(path).expanduser().resolve()
    try:
        valid = resolved.is_file() and resolved.stat().st_size > 0
    except OSError:
        valid = False
    if not valid:
        raise AnalysisError(f"{label} is missing or empty: {resolved}")
    return {"path": str(resolved), "sha256": sha256(resolved)}


def resolve_gromacs(receipt_path: Path | None) -> dict[str, Any]:
    """The GROMACS to run: the receipt-verified one, or the one on PATH.

    With an environment receipt the analysis uses exactly the executable the
    receipt recorded, like docking and MD do. Without one it still records the
    absolute path and version it found, and says so.
    """
    if receipt_path is not None:
        reference = input_reference(receipt_path, "environment receipt")
        receipt = read_json(Path(reference["path"]), "environment receipt")
        tool = receipt.get("report", {}).get("tools", {}).get("gmx", {})
        raw_path = tool.get("path") if isinstance(tool, dict) else None
        if (
            receipt.get("artifact_type") != RECEIPT_TYPE
            or not isinstance(tool, dict)
            or tool.get("available") is not True
            or not isinstance(raw_path, str)
        ):
            raise AnalysisError("Environment receipt does not verify GROMACS (gmx).")
        executable = Path(raw_path)
        if not (executable.is_absolute() and executable.is_file() and os.access(executable, os.X_OK)):
            raise AnalysisError(
                "Environment receipt does not point at an executable gmx; rerun environment verify."
            )
        return {
            "path": str(executable.resolve()),
            "version": tool.get("version"),
            "source": "environment_receipt",
            "environment_receipt": reference,
        }
    found = shutil.which("gmx")
    if not found:
        raise AnalysisError("gmx is not on PATH; pass --environment-receipt or install GROMACS.")
    version = None
    try:
        result = subprocess.run([found, "--version"], stdin=subprocess.DEVNULL, text=True, capture_output=True, timeout=30, check=False)
        for line in result.stdout.splitlines():
            if line.startswith("GROMACS version:"):
                version = line.split(":", 1)[1].strip()
                break
    except (OSError, subprocess.SubprocessError):
        pass
    return {
        "path": str(Path(found).resolve()),
        "version": version,
        "source": "PATH",
        "environment_receipt": None,
    }


class Recorder:
    """Runs commands in the output folder and remembers what each one did."""

    def __init__(self, outdir: Path, gmx: str):
        self.outdir = Path(outdir).resolve()
        self.gmx = gmx
        self.logs = self.outdir / "logs"
        self.logs.mkdir(parents=True, exist_ok=True)
        self.steps: list[dict[str, Any]] = []
        self.outputs: dict[str, dict[str, Any]] = {}

    def relative(self, path: Path) -> str:
        return Path(path).resolve().relative_to(self.outdir).as_posix()

    def run(
        self,
        name: str,
        arguments: list[str],
        outputs: dict[str, Path],
        *,
        stdin: str | None = None,
        required: bool = True,
        describes: str = "",
    ) -> bool:
        """Run `gmx <arguments>`; return whether it produced every output."""
        for path in outputs.values():
            Path(path).unlink(missing_ok=True)
        command = [self.gmx, *arguments]
        print(f"Running: gmx {' '.join(arguments)}")
        environment = {**os.environ, "GMX_MAXBACKUP": "-1"}
        try:
            result = subprocess.run(
                command,
                cwd=self.outdir,
                input=stdin if stdin is not None else "",
                text=True,
                capture_output=True,
                check=False,
                env=environment,
            )
            returncode, stdout, stderr = result.returncode, result.stdout, result.stderr
        except OSError as exc:
            returncode, stdout, stderr = 127, "", f"Cannot execute GROMACS: {exc}"
        log = self.logs / f"{len(self.steps) + 1:02d}_{name}.log"
        log.write_text(stdout + "\n--- STDERR ---\n" + stderr, encoding="utf-8")
        produced = returncode == 0 and all(
            Path(path).is_file() and Path(path).stat().st_size > 0 for path in outputs.values()
        )
        step = {
            "name": name,
            "describes": describes,
            "command": ["gmx", *arguments],
            "stdin_selections": stdin.split() if stdin else [],
            "returncode": returncode,
            "status": "completed" if produced else "failed",
            "log": {"path": self.relative(log), "sha256": sha256(log)},
            "outputs": sorted(outputs) if produced else [],
        }
        self.steps.append(step)
        if produced:
            for key, path in outputs.items():
                self.add_output(key, Path(path), produced_by=name, describes=describes)
        elif required:
            raise AnalysisError(
                f"gmx {arguments[0]} failed (exit {returncode}); see {log}.\n{stderr.strip()[-600:]}"
            )
        else:
            print(f"Warning: optional step '{name}' did not finish; see {log}.")
        return produced

    def add_output(self, key: str, path: Path, *, produced_by: str, describes: str = "") -> None:
        self.outputs[key] = {
            "path": self.relative(path),
            "sha256": sha256(path),
            "produced_by": produced_by,
            "describes": describes,
        }


def write_manifest(path: Path, manifest: dict[str, Any]) -> None:
    path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")


def verify_manifest(path: Path) -> dict[str, Any]:
    """Re-hash every output (and every input still at its recorded path)."""
    manifest_path = Path(path).expanduser().resolve()
    manifest = read_json(manifest_path, "analysis manifest")
    if manifest.get("artifact_type") != "md_analysis_manifest":
        raise AnalysisError("Not an md_analysis_manifest.")
    base = manifest_path.parent
    failures: list[str] = []
    notes: list[str] = []
    for key, record in manifest.get("outputs", {}).items():
        target = base / record.get("path", "")
        if not target.is_file():
            failures.append(f"output {key} is missing: {record.get('path')}")
        elif sha256(target) != record.get("sha256"):
            failures.append(f"output {key} changed since the analysis ran: {record.get('path')}")
    for key, record in manifest.get("inputs", {}).items():
        if not isinstance(record, dict) or "path" not in record:
            continue
        target = Path(record["path"])
        if not target.is_file():
            notes.append(f"input {key} is no longer at its recorded path: {record['path']}")
        elif sha256(target) != record.get("sha256"):
            failures.append(f"input {key} changed since the analysis ran: {record['path']}")
    return {
        "manifest": str(manifest_path),
        "valid": not failures,
        "failures": failures,
        "notes": notes,
        "outputs_checked": len(manifest.get("outputs", {})),
    }


def refuse_stale_outputs(outdir: Path, manifest_name: str, owned: list[str], overwrite: bool) -> None:
    """Never silently reuse results that may belong to another trajectory."""
    outdir = Path(outdir)
    existing = [name for name in [manifest_name, *owned] if (outdir / name).exists()]
    if existing and not overwrite:
        raise AnalysisError(
            f"{outdir} already holds analysis results ({', '.join(existing[:4])}"
            f"{', ...' if len(existing) > 4 else ''}). Use a new --outdir, or pass --overwrite "
            "to recompute everything; results are never reused without a matching manifest."
        )
    for name in existing:
        (outdir / name).unlink()


def xvg_time_axis(path: Path) -> dict[str, Any]:
    """Frame count and time span of a time-series XVG, in ns."""
    unit = "ps"
    times: list[float] = []
    for line in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith("@"):
            if "xaxis" in line and "label" in line and "(ns)" in line:
                unit = "ns"
            continue
        if line.startswith("#") or not line.strip():
            continue
        try:
            times.append(float(line.split()[0]))
        except ValueError:
            continue
    if not times:
        raise AnalysisError(f"No data rows in {path}")
    scale = 1.0 if unit == "ns" else 0.001
    step = (times[1] - times[0]) * scale if len(times) > 1 else 0.0
    return {
        "frames": len(times),
        "start_ns": round(times[0] * scale, 6),
        "end_ns": round(times[-1] * scale, 6),
        "step_ns": round(step, 6),
    }
