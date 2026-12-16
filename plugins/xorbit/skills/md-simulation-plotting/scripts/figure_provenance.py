"""Where a figure came from, written into the figure and beside it.

Every figure XORBIT saves carries a fingerprint of the data it was drawn from
(rule ``xorbit-fp-1``) and a short record: the analysis manifest and, through
it, the trajectory. The same block goes into each file format, the way XSTARS
does it for its figures:

- PNG: text chunks ``xorbit-data-sha256`` and ``xorbit-provenance``, plus
  ``Description`` with both lines
- SVG: ``<dc:description>``
- PDF: ``/Subject`` (and ``/Keywords`` holds the fingerprint alone)
- TIFF: ImageDescription (tag 270)

A ``<prefix>_figure_manifest.json`` beside the figure lists every input with
its SHA256, the plot settings and the SHA256 of every file written.

The fingerprint rule: one line ``<role>\\t<sha256>`` per input file, sorted by
role, joined with newlines, UTF-8, hashed with SHA-256. Settings such as the
smoothing window are in the record but not in the fingerprint, so the same
data always gives the same fingerprint.
"""

from __future__ import annotations

import datetime as dt
import hashlib
import json
import os
import re
from pathlib import Path
from typing import Any

RULE = "xorbit-fp-1"
METADATA_KEY = "xorbit-data-sha256"
PROVENANCE_KEY = "xorbit-provenance"
ANALYSIS_MANIFESTS = (
    "analysis_manifest.json",
    "analysis_fel_manifest.json",
    "analysis_network_manifest.json",
    "analysis_convergence_manifest.json",
)


class ProvenanceError(ValueError):
    pass


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def xorbit_version() -> str:
    """The XORBIT version this script belongs to, as far as it can tell."""
    image = os.environ.get("XORBIT_IMAGE_METADATA")
    candidates = [Path(image)] if image else []
    root = Path(__file__).resolve().parents[3]
    candidates += [root / "plugin-meta.json", root / "package.json"]
    for candidate in candidates:
        try:
            version = json.loads(candidate.read_text(encoding="utf-8")).get("version")
        except (OSError, ValueError, AttributeError):
            continue
        if isinstance(version, str) and version:
            return version
    return "unknown"


def fingerprint(input_hashes: dict[str, str]) -> str:
    text = "\n".join(f"{role}\t{input_hashes[role]}" for role in sorted(input_hashes))
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


class Inputs:
    """The data files of one figure, checked against their analysis manifests."""

    def __init__(self) -> None:
        self.files: dict[str, dict[str, str]] = {}
        self.analysis_manifests: dict[str, dict[str, Any]] = {}
        self.warnings: list[str] = []

    def add(self, role: str, path: Path | str) -> Path:
        resolved = Path(path).expanduser().resolve()
        if not resolved.is_file():
            raise ProvenanceError(f"Input for {role} does not exist: {resolved}")
        digest = sha256(resolved)
        self.files[role] = {"path": str(resolved), "sha256": digest}
        self._check_against_manifest(role, resolved, digest)
        return resolved

    def _check_against_manifest(self, role: str, path: Path, digest: str) -> None:
        for name in ANALYSIS_MANIFESTS:
            manifest_path = path.parent / name
            if not manifest_path.is_file():
                continue
            try:
                manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            except (OSError, ValueError):
                continue
            for record in manifest.get("outputs", {}).values():
                if record.get("path") != path.name:
                    continue
                if record.get("sha256") != digest:
                    raise ProvenanceError(
                        f"{path.name} differs from what {name} recorded; the file changed after the "
                        "analysis ran. Rerun the analysis instead of plotting an unrecorded file."
                    )
                self.analysis_manifests[str(manifest_path)] = {
                    "path": str(manifest_path),
                    "sha256": sha256(manifest_path),
                    "analysis": manifest.get("analysis"),
                    "trajectory": {
                        key: value.get("sha256")
                        for key, value in manifest.get("inputs", {}).items()
                        if isinstance(value, dict)
                    },
                    "md_manifest": (manifest.get("md_manifest") or {}).get("sha256"),
                }
                return
        self.warnings.append(f"{path.name} is not covered by an analysis manifest; its origin is unrecorded.")

    def hashes(self) -> dict[str, str]:
        return {role: record["sha256"] for role, record in self.files.items()}


def build_record(figure: str, inputs: Inputs, parameters: dict[str, Any]) -> dict[str, Any]:
    version = xorbit_version()
    manifests = list(inputs.analysis_manifests.values())
    record: dict[str, Any] = {
        "generator": f"XORBIT {version}",
        "xorbit_version": version,
        "figure": figure,
        "fingerprint_rule": RULE,
        "data_sha256": fingerprint(inputs.hashes()),
        "inputs": inputs.hashes(),
        "parameters": parameters,
    }
    if manifests:
        record["analysis_manifest_sha256"] = sorted(item["sha256"] for item in manifests)
        trajectories = {key: value for item in manifests for key, value in item["trajectory"].items() if value}
        if trajectories:
            record["trajectory_sha256"] = trajectories
    return record


def provenance_json(record: dict[str, Any]) -> str:
    return json.dumps(record, ensure_ascii=True, sort_keys=True, separators=(",", ":"))


def metadata_text(record: dict[str, Any]) -> str:
    """The text block written into files: fingerprint line first, ASCII only."""
    return f"{METADATA_KEY}: {record['data_sha256']}\n{PROVENANCE_KEY}: {provenance_json(record)}"


def parse_metadata_text(text: str) -> dict[str, Any]:
    result: dict[str, Any] = {}
    for line in text.splitlines():
        key, _, value = line.partition(":")
        key, value = key.strip(), value.strip()
        if key == METADATA_KEY:
            result["data_sha256"] = value.lower()
        elif key == PROVENANCE_KEY:
            try:
                result["provenance"] = json.loads(value)
            except ValueError:
                pass
    return result


def savefig_options(record: dict[str, Any], suffix: str) -> dict[str, Any]:
    """``savefig`` keyword arguments that write the record into one file format."""
    text = metadata_text(record)
    creator = record["generator"]
    if suffix == "png":
        return {
            "metadata": {
                "Software": creator,
                "Description": text,
                METADATA_KEY: record["data_sha256"],
                PROVENANCE_KEY: provenance_json(record),
            }
        }
    if suffix == "svg":
        return {"metadata": {"Description": text, "Creator": creator}}
    if suffix == "pdf":
        return {
            "metadata": {
                "Subject": text,
                "Creator": creator,
                "Keywords": f"{METADATA_KEY}={record['data_sha256']}",
            }
        }
    if suffix in ("tif", "tiff"):
        return {"pil_kwargs": {"description": text, "compression": "tiff_lzw"}}
    return {}


def write_figure_manifest(
    prefix: str, record: dict[str, Any], inputs: Inputs, written: list[Path], labels: dict[str, str]
) -> Path:
    path = Path(f"{prefix}_figure_manifest.json").expanduser().resolve()
    manifest = {
        "schema_version": "1.0",
        "artifact_type": "md_figure_manifest",
        "created_at": dt.datetime.now(dt.timezone.utc).isoformat(),
        "figure": record["figure"],
        "generator": record["generator"],
        "fingerprint_rule": RULE,
        "data_sha256": record["data_sha256"],
        "labels": labels,
        "parameters": record["parameters"],
        "inputs": inputs.files,
        "analysis_manifests": list(inputs.analysis_manifests.values()),
        "outputs": {item.suffix.lstrip("."): {"path": item.name, "sha256": sha256(item)} for item in written},
        "warnings": inputs.warnings,
    }
    path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return path


def read_embedded(path: Path) -> dict[str, Any]:
    """The record a saved figure carries, or an empty dict."""
    path = Path(path)
    suffix = path.suffix.lower().lstrip(".")
    try:
        if suffix == "png":
            from PIL import Image

            with Image.open(path) as image:
                return parse_metadata_text(str(image.info.get("Description", "")))
        if suffix in ("tif", "tiff"):
            from PIL import Image

            with Image.open(path) as image:
                value = image.tag_v2.get(270, "")
            return parse_metadata_text(value if isinstance(value, str) else str(value))
        raw = path.read_bytes().decode("latin-1")
    except (OSError, ValueError, ImportError):
        return {}
    match = re.search(rf"{METADATA_KEY}[:=]\s*([0-9a-f]{{64}})", raw)
    return {"data_sha256": match.group(1)} if match else {}


def verify_figure(figure: Path | None, manifest_path: Path | None) -> dict[str, Any]:
    """Check a figure against its manifest, and the manifest against the files."""
    failures: list[str] = []
    notes: list[str] = []
    embedded: dict[str, Any] = {}
    if figure is not None:
        figure = Path(figure).expanduser().resolve()
        if not figure.is_file():
            raise ProvenanceError(f"Figure does not exist: {figure}")
        embedded = read_embedded(figure)
        if not embedded.get("data_sha256"):
            failures.append("the figure carries no XORBIT fingerprint")
        if manifest_path is None:
            candidates = sorted(figure.parent.glob("*_figure_manifest.json"))
            for candidate in candidates:
                try:
                    outputs = json.loads(candidate.read_text(encoding="utf-8")).get("outputs", {})
                except (OSError, ValueError):
                    continue
                if any(item.get("path") == figure.name for item in outputs.values()):
                    manifest_path = candidate
                    break
    if manifest_path is None:
        failures.append("no figure manifest was found beside the figure")
        return {"valid": False, "failures": failures, "notes": notes, "embedded": embedded}
    manifest_path = Path(manifest_path).expanduser().resolve()
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise ProvenanceError(f"Cannot read figure manifest {manifest_path}: {exc}") from exc
    if manifest.get("artifact_type") != "md_figure_manifest":
        raise ProvenanceError("Not an md_figure_manifest.")
    recorded = {role: item.get("sha256") for role, item in manifest.get("inputs", {}).items()}
    if fingerprint(recorded) != manifest.get("data_sha256"):
        failures.append("the manifest fingerprint does not match its own input hashes")
    if embedded.get("data_sha256") and embedded["data_sha256"] != manifest.get("data_sha256"):
        failures.append("the fingerprint inside the figure differs from the manifest")
    for kind, item in manifest.get("outputs", {}).items():
        target = manifest_path.parent / item.get("path", "")
        if not target.is_file():
            notes.append(f"figure file {item.get('path')} is no longer beside the manifest")
        elif sha256(target) != item.get("sha256"):
            failures.append(f"figure file {item.get('path')} changed after it was saved")
    for role, item in manifest.get("inputs", {}).items():
        target = Path(item.get("path", ""))
        if not target.is_file():
            notes.append(f"input {role} is no longer at its recorded path: {item.get('path')}")
        elif sha256(target) != item.get("sha256"):
            failures.append(f"input {role} changed after the figure was drawn: {item.get('path')}")
    for item in manifest.get("analysis_manifests", []):
        target = Path(item.get("path", ""))
        if not target.is_file():
            notes.append(f"analysis manifest is no longer at its recorded path: {item.get('path')}")
        elif sha256(target) != item.get("sha256"):
            failures.append(f"analysis manifest changed after the figure was drawn: {item.get('path')}")
    return {
        "valid": not failures,
        "figure": str(figure) if figure else None,
        "figure_manifest": str(manifest_path),
        "data_sha256": manifest.get("data_sha256"),
        "trajectory_sha256": {
            key: value
            for item in manifest.get("analysis_manifests", [])
            for key, value in item.get("trajectory", {}).items()
        },
        "failures": failures,
        "notes": notes,
    }
