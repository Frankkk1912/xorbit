"""Advanced trajectory analyses, each with its own manifest.

All of them run on GROMACS and numpy only, so they work inside the runtime
image without extra packages. They expect the PBC-corrected trajectory that
the basic pipeline writes (`md_pbc.xtc`).
"""

from __future__ import annotations

import re
import subprocess
from pathlib import Path
from typing import Any

from analysis_common import (
    SCHEMA_VERSION,
    AnalysisError,
    Recorder,
    input_reference,
    now,
    refuse_stale_outputs,
    resolve_gromacs,
    write_manifest,
)

FEL_MANIFEST = "analysis_fel_manifest.json"
NETWORK_MANIFEST = "analysis_network_manifest.json"
NETWORK_CONTACT_CUTOFF_NM = 0.8
NETWORK_MAX_FRAMES = 1000


def _start(tpr_file: str, xtc_file: str, outdir: str, environment_receipt: Path | None):
    tpr = input_reference(Path(tpr_file), "TPR input")
    xtc = input_reference(Path(xtc_file), "XTC input")
    gromacs = resolve_gromacs(environment_receipt)
    out = Path(outdir).expanduser().resolve()
    out.mkdir(parents=True, exist_ok=True)
    return tpr, xtc, gromacs, out


def reference_temperature(gmx: str, tpr: str) -> float | None:
    """The thermostat temperature stored in the TPR (first coupling group)."""
    try:
        result = subprocess.run([gmx, "dump", "-s", tpr], stdin=subprocess.DEVNULL, text=True, capture_output=True, timeout=600, check=False)
    except (OSError, subprocess.SubprocessError):
        return None
    match = re.search(r"^\s*ref-t:\s+([0-9.eE+-]+)", result.stdout, flags=re.MULTILINE)
    try:
        return float(match.group(1)) if match else None
    except ValueError:
        return None


def eigenvalue_fractions(path: Path, count: int = 2) -> list[float]:
    values = []
    for line in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith(("#", "@")) or not line.strip():
            continue
        fields = line.split()
        if len(fields) >= 2:
            values.append(float(fields[1]))
    total = sum(values)
    if not values or total <= 0:
        return []
    return [round(value / total, 6) for value in values[:count]]


def trajectory_frames(gmx: str, xtc: str) -> tuple[int, float] | None:
    """Frame count and frame spacing (ps) as `gmx check` reports them."""
    try:
        result = subprocess.run([gmx, "check", "-f", xtc], stdin=subprocess.DEVNULL, text=True, capture_output=True, timeout=3600, check=False)
    except (OSError, subprocess.SubprocessError):
        return None
    match = re.search(r"^Time\s+(\d+)\s+([0-9.eE+-]+)", result.stdout + "\n" + result.stderr, flags=re.MULTILINE)
    if not match:
        return None
    return int(match.group(1)), float(match.group(2))


def run_advanced_fel(
    tpr_file: str,
    xtc_file: str,
    outdir: str = "analysis_out",
    *,
    environment_receipt: Path | None = None,
    overwrite: bool = False,
) -> Path:
    """Backbone covariance analysis and the projection on the first two PCs."""
    tpr, xtc, gromacs, out = _start(tpr_file, xtc_file, outdir, environment_receipt)
    owned = ["eigenvec.trr", "eigenval.xvg", "pca_2dproj.xvg", "fel_average.pdb", "fel_covar.log"]
    refuse_stale_outputs(out, FEL_MANIFEST, owned, overwrite)
    recorder = Recorder(out, gromacs["path"])
    recorder.run(
        "covar",
        ["covar", "-s", tpr["path"], "-f", xtc["path"], "-v", "eigenvec.trr", "-o", "eigenval.xvg",
         "-av", "fel_average.pdb", "-l", "fel_covar.log"],
        {"eigenvectors": out / "eigenvec.trr", "eigenvalues": out / "eigenval.xvg"},
        stdin="Backbone\nBackbone\n",
        describes="Covariance matrix of backbone positions after a backbone fit",
    )
    recorder.run(
        "projection",
        ["anaeig", "-s", tpr["path"], "-f", xtc["path"], "-v", "eigenvec.trr",
         "-first", "1", "-last", "2", "-2d", "pca_2dproj.xvg"],
        {"pca_projection": out / "pca_2dproj.xvg"},
        stdin="Backbone\nBackbone\n",
        describes="Projection of every frame on principal components 1 and 2 (nm)",
    )
    manifest = {
        "schema_version": SCHEMA_VERSION,
        "artifact_type": "md_analysis_manifest",
        "analysis": "advanced-fel",
        "created_at": now(),
        "inputs": {"tpr": tpr, "xtc": xtc},
        "gromacs": gromacs,
        "parameters": {"fit_group": "Backbone", "analysis_group": "Backbone"},
        "temperature_k": reference_temperature(gromacs["path"], tpr["path"]),
        "variance_fractions": eigenvalue_fractions(out / "eigenval.xvg"),
        "steps": recorder.steps,
        "outputs": recorder.outputs,
        "warnings": [
            "A free-energy landscape from one trajectory shows where this run went, "
            "not a converged free energy. Compare replicate runs before interpreting basins."
        ],
    }
    path = out / FEL_MANIFEST
    write_manifest(path, manifest)
    print(f"PCA complete. Manifest: {path}")
    return path


def run_advanced_network(
    tpr_file: str,
    xtc_file: str,
    outdir: str = "analysis_out",
    *,
    environment_receipt: Path | None = None,
    overwrite: bool = False,
) -> Path:
    """C-alpha dynamic cross-correlation matrix and contact frequency map."""
    import numpy as np

    tpr, xtc, gromacs, out = _start(tpr_file, xtc_file, outdir, environment_receipt)
    owned = ["dccm.csv", "contact.csv", "network_covar.dat", "network_ca_coords.xvg",
             "network_eigenvec.trr", "network_eigenval.xvg", "network_average.pdb", "network_covar.log"]
    refuse_stale_outputs(out, NETWORK_MANIFEST, owned, overwrite)
    recorder = Recorder(out, gromacs["path"])

    # DCCM straight from the GROMACS covariance matrix of fitted C-alpha positions.
    recorder.run(
        "covar_calpha",
        ["covar", "-s", tpr["path"], "-f", xtc["path"], "-ascii", "network_covar.dat",
         "-v", "network_eigenvec.trr", "-o", "network_eigenval.xvg",
         "-av", "network_average.pdb", "-l", "network_covar.log", "-last", "1"],
        {"covariance": out / "network_covar.dat"},
        stdin="C-alpha\nC-alpha\n",
        describes="Covariance matrix of C-alpha positions after a C-alpha fit (3N x 3N, nm^2)",
    )
    covariance = np.loadtxt(out / "network_covar.dat").reshape(-1)
    size = int(round(covariance.size**0.5))
    if size * size != covariance.size or size % 3:
        raise AnalysisError("The covariance matrix written by gmx covar has an unexpected size.")
    covariance = covariance.reshape(size, size)
    residues = size // 3
    blocks = covariance.reshape(residues, 3, residues, 3)
    dot = np.einsum("iaja->ij", blocks)
    scale = np.sqrt(np.diag(dot))
    if np.any(scale <= 0):
        raise AnalysisError("A C-alpha atom has zero positional variance; the trajectory is too short.")
    dccm = dot / np.outer(scale, scale)
    np.savetxt(out / "dccm.csv", dccm, delimiter=",", fmt="%.4f")
    recorder.add_output("dccm", out / "dccm.csv", produced_by="covar_calpha",
                        describes="Dynamic cross-correlation of C-alpha displacements (-1 to 1)")

    # Contact frequency from a thinned set of C-alpha coordinates.
    frames = trajectory_frames(gromacs["path"], xtc["path"])
    arguments = ["traj", "-s", tpr["path"], "-f", xtc["path"], "-ox", "network_ca_coords.xvg"]
    if frames and frames[0] > NETWORK_MAX_FRAMES and frames[1] > 0:
        stride = -(-frames[0] // NETWORK_MAX_FRAMES)
        arguments += ["-dt", f"{stride * frames[1]:g}"]
    recorder.run(
        "calpha_coordinates",
        arguments,
        {"calpha_coordinates": out / "network_ca_coords.xvg"},
        stdin="C-alpha\n",
        describes=f"C-alpha coordinates of at most about {NETWORK_MAX_FRAMES} evenly spaced frames",
    )
    rows = [
        [float(value) for value in line.split()[1:]]
        for line in (out / "network_ca_coords.xvg").read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.startswith(("#", "@"))
    ]
    coordinates = np.asarray(rows, dtype=float)
    if coordinates.ndim != 2 or coordinates.shape[1] != residues * 3:
        raise AnalysisError("C-alpha coordinates do not match the covariance matrix size.")
    coordinates = coordinates.reshape(len(rows), residues, 3)
    counts = np.zeros((residues, residues))
    for frame in coordinates:
        distance = np.linalg.norm(frame[:, None, :] - frame[None, :, :], axis=-1)
        counts += distance < NETWORK_CONTACT_CUTOFF_NM
    np.savetxt(out / "contact.csv", counts / len(coordinates), delimiter=",", fmt="%.4f")
    recorder.add_output(
        "contact", out / "contact.csv", produced_by="calpha_coordinates",
        describes=f"Fraction of frames with a C-alpha distance below {NETWORK_CONTACT_CUTOFF_NM:g} nm",
    )
    manifest: dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "artifact_type": "md_analysis_manifest",
        "analysis": "advanced-network",
        "created_at": now(),
        "inputs": {"tpr": tpr, "xtc": xtc},
        "gromacs": gromacs,
        "parameters": {
            "group": "C-alpha",
            "contact_cutoff_nm": NETWORK_CONTACT_CUTOFF_NM,
            "contact_frames_used": int(len(coordinates)),
            "residues": int(residues),
        },
        "steps": recorder.steps,
        "outputs": recorder.outputs,
        "warnings": [],
    }
    path = out / NETWORK_MANIFEST
    write_manifest(path, manifest)
    print(f"Network analysis complete. Manifest: {path}")
    return path


def run_advanced_mmpbsa(tpr_file: str, xtc_file: str, top_file: str, outdir: str = "analysis_out") -> Path:
    """Write a starting gmx_MMPBSA input. Nothing is computed and nothing is audited here."""
    out = Path(outdir).expanduser().resolve()
    out.mkdir(parents=True, exist_ok=True)
    template = out / "mmpbsa.in"
    if not template.exists():
        template.write_text(
            "&general\nstartframe=1,\ninterval=10,\n/\n&gb\nigb=5, saltcon=0.150,\n/\n"
            "&decomp\nidecomp=2, dec_verbose=0,\n/\n",
            encoding="utf-8",
        )
    print(f"Wrote a starting gmx_MMPBSA input: {template}")
    print(
        "This command only prepares the input. Review the GB model, salt concentration and frame "
        "selection, choose the receptor and ligand index groups, and run gmx_MMPBSA yourself:"
    )
    print(
        f"  gmx_MMPBSA -O -i {template} -cs {tpr_file} -ct {xtc_file} -cp {top_file} "
        "-ci index.ndx -cg <receptor group> <ligand group> -nogui"
    )
    print("MM/GBSA energies from one trajectory are relative estimates, not binding free energies.")
    return template
