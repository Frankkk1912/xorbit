"""Basic trajectory QC with a manifest: PBC, RMSD, RMSF, Rg, SASA, H-bonds, DSSP.

With `--ligand-resname` it also answers the question a docking-to-MD run is
for: does the ligand stay where it was placed (ligand RMSD after a protein
fit, protein-ligand distance and contacts, protein-ligand hydrogen bonds).
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any

from analysis_common import (
    SCHEMA_VERSION,
    AnalysisError,
    Recorder,
    input_reference,
    now,
    read_json,
    refuse_stale_outputs,
    resolve_gromacs,
    write_manifest,
    xvg_time_axis,
)

MANIFEST_NAME = "analysis_manifest.json"
INDEX_NAME = "analysis_index.ndx"
OWNED_OUTPUTS = [
    INDEX_NAME,
    "md_pbc.xtc",
    "reference_frame0.gro",
    "rmsd.xvg",
    "rmsf.xvg",
    "rg.xvg",
    "sasa.xvg",
    "hbonds_protein.xvg",
    "dssp.dat",
    "ligand_rmsd.xvg",
    "ligand_mindist.xvg",
    "ligand_contacts.xvg",
    "hbonds_protein_ligand.xvg",
    # Names written by releases before the manifest existed.
    "md_fit.xtc",
    "hbonds.xvg",
]
CONTACT_CUTOFF_NM = 0.4


def index_selections(ligand_resname: str | None) -> list[str]:
    """Named groups for one index file; every later command uses these names."""
    selections = [
        '"Protein" group "Protein"',
        '"Backbone" group "Backbone"',
        '"C-alpha" group "C-alpha"',
        '"System" group "System"',
    ]
    if ligand_resname:
        selections += [
            f'"Ligand" resname {ligand_resname}',
            f'"Ligand_heavy" resname {ligand_resname} and not name "H*"',
            f'"Protein_Ligand" group "Protein" or resname {ligand_resname}',
        ]
    return selections


def bind_md_manifest(path: Path | None, tpr: dict[str, str], xtc: dict[str, str]) -> dict[str, Any] | None:
    """Check that the trajectory is the one an md_run_manifest recorded."""
    if path is None:
        return None
    reference = input_reference(path, "MD run manifest")
    manifest = read_json(Path(reference["path"]), "MD run manifest")
    if manifest.get("artifact_type") != "md_run_manifest":
        raise AnalysisError("--md-manifest is not an md_run_manifest.")
    for stage, record in manifest.get("stages", {}).items():
        artifacts = record.get("artifacts", {}) if isinstance(record, dict) else {}
        recorded = {kind: artifacts.get(kind, {}).get("sha256") for kind in ("tpr", "xtc")}
        if recorded == {"tpr": tpr["sha256"], "xtc": xtc["sha256"]}:
            if record.get("status") != "completed":
                raise AnalysisError(f"MD stage {stage} is recorded as {record.get('status')}, not completed.")
            return {**reference, "stage": stage, "verified": True}
    raise AnalysisError(
        "The TPR and XTC do not match any completed stage in the MD run manifest; "
        "analyze the files the manifest recorded, or leave out --md-manifest."
    )


def run_basic_pipeline(
    tpr_file: str,
    xtc_file: str,
    outdir: str = "analysis_out",
    *,
    ligand_resname: str | None = None,
    md_manifest: Path | None = None,
    environment_receipt: Path | None = None,
    rmsf_begin_ns: float = 0.0,
    overwrite: bool = False,
) -> Path:
    if ligand_resname is not None and not re.fullmatch(r"[A-Za-z0-9+-]{1,5}", ligand_resname):
        raise AnalysisError("--ligand-resname must be a residue name of at most five characters.")
    if rmsf_begin_ns < 0:
        raise AnalysisError("--rmsf-begin-ns must not be negative.")
    tpr = input_reference(Path(tpr_file), "TPR input")
    xtc = input_reference(Path(xtc_file), "XTC input")
    bound = bind_md_manifest(md_manifest, tpr, xtc)
    gromacs = resolve_gromacs(environment_receipt)
    out = Path(outdir).expanduser().resolve()
    out.mkdir(parents=True, exist_ok=True)
    refuse_stale_outputs(out, MANIFEST_NAME, OWNED_OUTPUTS, overwrite)

    recorder = Recorder(out, gromacs["path"])
    index = out / INDEX_NAME
    pbc = out / "md_pbc.xtc"
    warnings: list[str] = []
    if bound is None:
        warnings.append("The trajectory was not checked against an md_run_manifest (--md-manifest).")
    if gromacs["source"] == "PATH":
        warnings.append("GROMACS was taken from PATH, not from an environment receipt.")

    selections = index_selections(ligand_resname)
    recorder.run(
        "index",
        ["select", "-s", tpr["path"], "-on", INDEX_NAME, "-select", "; ".join(selections)],
        {"index": index},
        describes="Named index groups used by every later step",
    )
    if ligand_resname and not _group_has_atoms(index, "Ligand_heavy"):
        raise AnalysisError(f"No heavy atoms with residue name {ligand_resname} are in the TPR.")

    recorder.run(
        "pbc",
        ["trjconv", "-s", tpr["path"], "-f", xtc["path"], "-n", INDEX_NAME, "-o", pbc.name,
         "-pbc", "mol", "-center", "-ur", "compact"],
        {"trajectory_pbc": pbc},
        stdin="Protein\nSystem\n",
        describes="Molecules made whole, protein centered, compact unit cell (not rotationally fitted)",
    )
    common = ["-s", tpr["path"], "-f", pbc.name, "-n", INDEX_NAME]
    recorder.run(
        "rmsd",
        ["rms", *common, "-o", "rmsd.xvg", "-tu", "ns"],
        {"rmsd": out / "rmsd.xvg"},
        stdin="Backbone\nBackbone\n",
        describes="Backbone RMSD after a backbone fit, against the TPR structure",
    )
    rmsf_arguments = ["rmsf", *common, "-o", "rmsf.xvg", "-res"]
    if rmsf_begin_ns > 0:
        rmsf_arguments += ["-b", f"{rmsf_begin_ns * 1000:g}"]
    recorder.run(
        "rmsf",
        rmsf_arguments,
        {"rmsf": out / "rmsf.xvg"},
        stdin="C-alpha\n",
        describes=f"C-alpha RMSF per residue from {rmsf_begin_ns:g} ns to the end",
    )
    recorder.run(
        "rg",
        ["gyrate", *common, "-o", "rg.xvg"],
        {"rg": out / "rg.xvg"},
        stdin="Protein\n",
        describes="Radius of gyration of the protein",
    )
    recorder.run(
        "sasa",
        ["sasa", *common, "-o", "sasa.xvg", "-surface", 'group "Protein"'],
        {"sasa": out / "sasa.xvg"},
        describes="Solvent accessible surface area of the protein",
    )
    recorder.run(
        "hbonds_protein",
        ["hbond", *common, "-num", "hbonds_protein.xvg"],
        {"hbonds_protein": out / "hbonds_protein.xvg"},
        stdin="Protein\nProtein\n",
        required=False,
        describes="Hydrogen bonds within the protein (Protein to Protein)",
    )
    if not recorder.run(
        "dssp",
        ["dssp", *common, "-o", "dssp.dat", "-sel", 'group "Protein"'],
        {"dssp": out / "dssp.dat"},
        required=False,
        describes="Secondary structure per residue and frame (DSSP 4 states)",
    ):
        warnings.append("DSSP did not finish; no secondary-structure output was written.")

    if ligand_resname:
        _ligand_steps(recorder, tpr, pbc, out, warnings)

    manifest = {
        "schema_version": SCHEMA_VERSION,
        "artifact_type": "md_analysis_manifest",
        "analysis": "basic",
        "created_at": now(),
        "inputs": {"tpr": tpr, "xtc": xtc},
        "md_manifest": bound,
        "gromacs": gromacs,
        "parameters": {
            "ligand_resname": ligand_resname,
            "rmsf_begin_ns": rmsf_begin_ns,
            "contact_cutoff_nm": CONTACT_CUTOFF_NM if ligand_resname else None,
            "index_selections": selections,
        },
        "trajectory": xvg_time_axis(out / "rmsd.xvg"),
        "steps": recorder.steps,
        "outputs": recorder.outputs,
        "warnings": warnings,
    }
    manifest_path = out / MANIFEST_NAME
    write_manifest(manifest_path, manifest)
    print(f"\nBasic analysis complete. Manifest: {manifest_path}")
    print("Next step: pass this folder to md-simulation-plotting (--sys1-dir).")
    return manifest_path


def _ligand_steps(recorder: Recorder, tpr: dict[str, str], pbc: Path, out: Path, warnings: list[str]) -> None:
    # The TPR may hold the ligand in another periodic image than the protein, so
    # the ligand RMSD is measured against frame 0 of the PBC-corrected
    # trajectory: the pose the production run started from.
    recorder.run(
        "reference_frame",
        ["trjconv", "-s", tpr["path"], "-f", pbc.name, "-n", INDEX_NAME, "-o", "reference_frame0.gro",
         "-dump", "0"],
        {"reference_frame": out / "reference_frame0.gro"},
        stdin="System\n",
        describes="Frame 0 of the PBC-corrected trajectory, the reference for the ligand RMSD",
    )
    recorder.run(
        "ligand_rmsd",
        ["rms", "-s", "reference_frame0.gro", "-f", pbc.name, "-n", INDEX_NAME, "-o", "ligand_rmsd.xvg",
         "-tu", "ns", "-mw", "no"],
        {"ligand_rmsd": out / "ligand_rmsd.xvg"},
        stdin="Backbone\nLigand_heavy\n",
        describes="Ligand heavy-atom RMSD after a protein backbone fit, against frame 0 (no ligand fit)",
    )
    recorder.run(
        "ligand_mindist",
        ["mindist", "-s", tpr["path"], "-f", pbc.name, "-n", INDEX_NAME, "-od", "ligand_mindist.xvg",
         "-on", "ligand_contacts.xvg", "-d", f"{CONTACT_CUTOFF_NM:g}", "-tu", "ns"],
        {"ligand_mindist": out / "ligand_mindist.xvg", "ligand_contacts": out / "ligand_contacts.xvg"},
        stdin="Protein\nLigand\n",
        describes=f"Minimum protein-ligand distance and atom contacts within {CONTACT_CUTOFF_NM:g} nm",
    )
    if not recorder.run(
        "hbonds_protein_ligand",
        ["hbond", "-s", tpr["path"], "-f", pbc.name, "-n", INDEX_NAME, "-num", "hbonds_protein_ligand.xvg"],
        {"hbonds_protein_ligand": out / "hbonds_protein_ligand.xvg"},
        stdin="Protein\nLigand\n",
        required=False,
        describes="Hydrogen bonds between protein and ligand",
    ):
        warnings.append(
            "Protein-ligand hydrogen bonds were not computed; a ligand without donors or acceptors "
            "(for example benzene) makes gmx hbond stop. See the step log."
        )


def _group_has_atoms(index: Path, group: str) -> bool:
    inside = False
    for line in index.read_text(encoding="utf-8").splitlines():
        if line.startswith("["):
            inside = line.strip("[] \t") == group
        elif inside and line.strip():
            return True
    return False
