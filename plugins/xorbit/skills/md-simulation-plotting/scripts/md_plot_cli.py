#!/usr/bin/env python3
"""Draw the standard XORBIT MD figures, each with a record of where it came from.

Every figure is saved with a fingerprint of its data inside the file and a
``<prefix>_figure_manifest.json`` beside it. ``verify`` checks a figure
against that manifest and the manifest against the data files.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import figure_provenance
import md_style

QC_FILES = {"rmsd": "rmsd.xvg", "rmsf": "rmsf.xvg", "rg": "rg.xvg", "sasa": "sasa.xvg"}
LIGAND_FILES = {
    "ligand_rmsd": "ligand_rmsd.xvg",
    "ligand_mindist": "ligand_mindist.xvg",
    "ligand_contacts": "ligand_contacts.xvg",
    "hbonds_protein_ligand": "hbonds_protein_ligand.xvg",
}
# Older analysis folders hold `hbonds.xvg`, whose groups were never recorded.
HBOND_FILES = [("hbonds_protein.xvg", "Protein-protein H-bonds"), ("hbonds.xvg", "Hydrogen bonds")]
DSSP_FILES = ["dssp.dat", "dssp.xpm"]


class PlotError(ValueError):
    pass


def read_json(path: Path) -> dict:
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise PlotError(f"Cannot read {path}: {exc}") from exc


def labels_for(args, count: int) -> list[str]:
    return [args.sys1_label, args.sys2_label][:count]


def finish(args, kind: str, suffix: str, fig, parameters: dict, inputs, labels: list[str]) -> dict:
    """Save one figure in every format and write its manifest."""
    prefix = f"{args.output}{suffix}"
    Path(prefix).expanduser().resolve().parent.mkdir(parents=True, exist_ok=True)
    record = figure_provenance.build_record(kind, inputs, parameters)
    written = md_style.save_figure(fig, prefix, record, args.formats, args.stamp)
    manifest = figure_provenance.write_figure_manifest(
        prefix, record, inputs, written, {f"sys{index + 1}": label for index, label in enumerate(labels)}
    )
    return {
        "figure": kind,
        "files": [str(path) for path in written],
        "figure_manifest": str(manifest),
        "data_sha256": record["data_sha256"],
        "warnings": inputs.warnings,
    }


def system_dirs(args) -> list[Path]:
    directories = [Path(args.sys1_dir)] + ([Path(args.sys2_dir)] if args.sys2_dir else [])
    resolved = [directory.expanduser().resolve() for directory in directories]
    for directory in resolved:
        if not directory.is_dir():
            raise PlotError(f"Analysis folder does not exist: {directory}")
    return resolved


def first_existing(directory: Path, names) -> Path | None:
    for name in names:
        if (directory / name).is_file():
            return directory / name
    return None


def run_basic(args) -> list[dict]:
    from plot_basic_dssp import plot_dssp
    from plot_basic_hbonds import plot_hbonds
    from plot_basic_ligand import plot_ligand
    from plot_basic_qc import plot_qc

    directories = system_dirs(args)
    labels = labels_for(args, len(directories))
    results = []

    inputs = figure_provenance.Inputs()
    systems = []
    for number, directory in enumerate(directories, start=1):
        missing = [name for name in QC_FILES.values() if not (directory / name).is_file()]
        if missing:
            raise PlotError(f"{directory} is missing {', '.join(missing)}; run `md-analyze basic` first.")
        systems.append({key: inputs.add(f"sys{number}.{key}", directory / name) for key, name in QC_FILES.items()})
    fig, parameters = plot_qc(
        systems, labels, args.eq_start_ns, args.smooth_frames, args.rmsd_ylabel, args.rmsf_ylabel, args.rmsf_xlabel
    )
    results.append(finish(args, "qc_4panel", "_qc_4panel", fig, parameters, inputs, labels))

    hbond_names = [name for name, _ in HBOND_FILES]
    found = [first_existing(directory, hbond_names) for directory in directories]
    if all(found):
        names = {path.name for path in found}
        if len(names) > 1:
            raise PlotError("The two systems hold different hydrogen-bond files; rerun `md-analyze basic` on both.")
        ylabel = dict(HBOND_FILES)[names.pop()]
        inputs = figure_provenance.Inputs()
        files = [inputs.add(f"sys{number}.hbonds", path) for number, path in enumerate(found, start=1)]
        fig, parameters = plot_hbonds([(ylabel, files)], labels, args.eq_start_ns, args.smooth_frames)
        results.append(finish(args, "hbonds", "_hbonds", fig, parameters, inputs, labels))

    found = [first_existing(directory, DSSP_FILES) for directory in directories]
    if all(found):
        inputs = figure_provenance.Inputs()
        files = [inputs.add(f"sys{number}.dssp", path) for number, path in enumerate(found, start=1)]
        axes = []
        for directory in directories:
            manifest = directory / "analysis_manifest.json"
            axes.append(read_json(manifest).get("trajectory") if manifest.is_file() else None)
        fig, parameters = plot_dssp(files, labels, axes)
        results.append(finish(args, "dssp", "_dssp", fig, parameters, inputs, labels))

    ligand_keys = [key for key, name in LIGAND_FILES.items() if all((d / name).is_file() for d in directories)]
    if ligand_keys:
        inputs = figure_provenance.Inputs()
        systems = [
            {key: inputs.add(f"sys{number}.{key}", directory / LIGAND_FILES[key]) for key in ligand_keys}
            for number, directory in enumerate(directories, start=1)
        ]
        fig, parameters = plot_ligand(systems, labels, args.eq_start_ns, args.smooth_frames)
        results.append(finish(args, "ligand", "_ligand", fig, parameters, inputs, labels))
    return results


def pair(first: str, second: str | None) -> list[str]:
    return [first] + ([second] if second else [])


def fel_facts(path: Path) -> dict:
    manifest = path.parent / "analysis_fel_manifest.json"
    return read_json(manifest) if manifest.is_file() else {}


def run_fel(args) -> list[dict]:
    from plot_advanced_fel import plot_fel

    inputs = figure_provenance.Inputs()
    files = [inputs.add(f"sys{number}.pca_projection", path) for number, path in enumerate(pair(args.sys1_pca, args.sys2_pca), 1)]
    facts = [fel_facts(path) for path in files]
    temperature = args.temp
    if temperature is None:
        recorded = {fact.get("temperature_k") for fact in facts}
        if None in recorded or len(recorded) != 1:
            raise PlotError(
                "The simulation temperature is not recorded beside the projection (or differs between the "
                "two systems). Pass --temp with the reference temperature of the production run in kelvin."
            )
        temperature = float(recorded.pop())
    variance = [fact.get("variance_fractions") for fact in facts]
    labels = labels_for(args, len(files))
    fig, parameters = plot_fel(files, labels, temperature, variance, args.max_level)
    parameters["temperature_source"] = "--temp" if args.temp is not None else "analysis_fel_manifest.json"
    return [finish(args, "fel", "", fig, parameters, inputs, labels)]


def run_network(args) -> list[dict]:
    from plot_advanced_network import plot_network

    contacts, dccms = pair(args.sys1_contact, args.sys2_contact), pair(args.sys1_dccm, args.sys2_dccm)
    if len(contacts) != len(dccms):
        raise PlotError("Give a contact matrix and a DCCM for each system.")
    inputs = figure_provenance.Inputs()
    contact_files = [inputs.add(f"sys{number}.contact", path) for number, path in enumerate(contacts, 1)]
    dccm_files = [inputs.add(f"sys{number}.dccm", path) for number, path in enumerate(dccms, 1)]
    labels = labels_for(args, len(contacts))
    fig, parameters = plot_network(contact_files, dccm_files, labels, args.network_xlabel, args.network_ylabel)
    return [finish(args, "network", "", fig, parameters, inputs, labels)]


def run_geometry(args) -> list[dict]:
    from plot_advanced_geometry import plot_geometry

    inputs = figure_provenance.Inputs()
    files = [inputs.add(f"sys{number}.series", path) for number, path in enumerate(pair(args.sys1_dist, args.sys2_dist), 1)]
    labels = labels_for(args, len(files))
    fig, parameters = plot_geometry(files, labels, args.metric_name, args.unit, args.smooth_frames)
    return [finish(args, "geometry", "", fig, parameters, inputs, labels)]


def run_rdf(args) -> list[dict]:
    from plot_advanced_rdf import plot_rdf

    inputs = figure_provenance.Inputs()
    files = [inputs.add(f"sys{number}.rdf", path) for number, path in enumerate(pair(args.sys1_rdf, args.sys2_rdf), 1)]
    labels = labels_for(args, len(files))
    fig, parameters = plot_rdf(files, labels, args.target_name)
    return [finish(args, "rdf", "", fig, parameters, inputs, labels)]


def run_convergence(args) -> list[dict]:
    from plot_convergence import plot_convergence

    report_path = Path(args.report).expanduser().resolve()
    report = read_json(report_path)
    if report.get("artifact_type") != "md_convergence_report":
        raise PlotError(f"{report_path} is not an md_convergence_report; run `md-analyze convergence` first.")
    inputs = figure_provenance.Inputs()
    inputs.add("sys1.convergence_report", report_path)
    # The series the report judged are hashed into the figure too, so the
    # figure is bound to the same data the verdicts were taken from.
    for name, series in (report.get("trajectories") or [{}])[0].get("series", {}).items():
        inputs.add(f"sys1.{name}", series["source"]["path"])
    fig, parameters = plot_convergence(report, args.sys1_label)
    return [finish(args, "convergence", "", fig, parameters, inputs, [args.sys1_label])]


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument(
        "--style-config",
        help='Flat JSON file that overrides colors or fonts, e.g. {"sys1_color": "#1F77B4"}.',
    )
    commands = parser.add_subparsers(dest="command", required=True)

    def figure_command(name: str, help_text: str) -> argparse.ArgumentParser:
        command = commands.add_parser(name, help=help_text)
        command.add_argument("--sys1-label", default="System 1")
        command.add_argument("--sys2-label", default="System 2")
        command.add_argument("--output", required=True, help="Output path prefix, without an extension.")
        command.add_argument(
            "--formats",
            type=md_style.parse_formats,
            default=md_style.DEFAULT_FORMATS,
            help="Comma-separated: pdf, svg, png, tiff. Default pdf,svg,png; a 600 dpi TIFF only when asked.",
        )
        command.add_argument(
            "--stamp",
            action="store_true",
            help="Print the first 12 characters of the data fingerprint in the corner of the figure.",
        )
        return command

    def smoothing(command: argparse.ArgumentParser) -> None:
        command.add_argument(
            "--smooth-frames",
            type=int,
            default=None,
            help="Moving-average window in frames. Default: about 2%% of the series.",
        )

    basic = figure_command("basic", "QC panels, hydrogen bonds, secondary structure and ligand stability.")
    basic.add_argument("--sys1-dir", required=True, help="Folder written by `md-analyze basic`.")
    basic.add_argument("--sys2-dir", help="A second system to compare, same analysis.")
    basic.add_argument(
        "--eq-start-ns",
        type=float,
        default=None,
        help="Leave the time before this out of the reported averages. Default: the whole run, and the "
        "figure says so. A start beyond the end of the run is an error.",
    )
    basic.add_argument("--rmsd-ylabel", default="Backbone RMSD (nm)")
    basic.add_argument("--rmsf-ylabel", default="Cα RMSF (nm)")
    basic.add_argument("--rmsf-xlabel", default="Residue")
    smoothing(basic)
    basic.set_defaults(run=run_basic)

    fel = figure_command("advanced-fel", "Free-energy landscape on the first two principal components.")
    fel.add_argument("--sys1-pca", required=True, help="pca_2dproj.xvg of system 1.")
    fel.add_argument("--sys2-pca", help="pca_2dproj.xvg of system 2.")
    fel.add_argument(
        "--temp",
        type=float,
        default=None,
        help="Simulation temperature in kelvin. Default: the value `md-analyze advanced-fel` read from "
        "the run input; there is no fallback number.",
    )
    fel.add_argument("--max-level", type=float, default=None, help="Top of the color scale in kcal/mol.")
    fel.set_defaults(run=run_fel)

    network = figure_command("advanced-network", "C-alpha contact frequency and cross-correlation maps.")
    network.add_argument("--sys1-contact", required=True)
    network.add_argument("--sys2-contact")
    network.add_argument("--sys1-dccm", required=True)
    network.add_argument("--sys2-dccm")
    network.add_argument("--network-xlabel", default="Residue position")
    network.add_argument("--network-ylabel", default="Residue position")
    network.set_defaults(run=run_network)

    geometry = figure_command("advanced-geometry", "One distance or angle over time and as a distribution.")
    geometry.add_argument("--sys1-dist", required=True, help="XVG with the series of system 1.")
    geometry.add_argument("--sys2-dist")
    geometry.add_argument("--metric-name", default="Distance")
    geometry.add_argument("--unit", default="nm")
    smoothing(geometry)
    geometry.set_defaults(run=run_geometry)

    rdf = figure_command("advanced-rdf", "Radial distribution function.")
    rdf.add_argument("--sys1-rdf", required=True)
    rdf.add_argument("--sys2-rdf")
    rdf.add_argument("--target-name", default="Target")
    rdf.set_defaults(run=run_rdf)

    convergence = figure_command(
        "convergence", "Drift, block means and effective sample size behind a convergence verdict."
    )
    convergence.add_argument(
        "--report", required=True, help="convergence_report.json written by `md-analyze convergence`."
    )
    convergence.set_defaults(run=run_convergence)

    verify = commands.add_parser("verify", help="Check a saved figure against its manifest and data files.")
    verify.add_argument("--figure", help="A PNG, PDF, SVG or TIFF written by this tool.")
    verify.add_argument("--figure-manifest", help="Its <prefix>_figure_manifest.json.")
    return parser


def main(argv=None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        if args.command == "verify":
            if not args.figure and not args.figure_manifest:
                parser.error("verify needs --figure, --figure-manifest or both.")
            result = figure_provenance.verify_figure(
                Path(args.figure) if args.figure else None,
                Path(args.figure_manifest) if args.figure_manifest else None,
            )
            print(json.dumps(result, indent=2))
            return 0 if result["valid"] else 1
        if args.style_config:
            md_style.load_style_config(args.style_config)
        figures = args.run(args)
    except (ValueError, OSError) as exc:
        print(f"md-plot: {exc}", file=sys.stderr)
        return 2
    print(json.dumps({"figures": figures}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
