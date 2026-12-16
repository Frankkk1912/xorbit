#!/usr/bin/env python3
"""Analyze a GROMACS trajectory and leave a manifest of what was computed."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from advanced_pipeline import run_advanced_fel, run_advanced_mmpbsa, run_advanced_network
from analysis_common import AnalysisError, verify_manifest
from convergence import run_convergence
from basic_pipeline import run_basic_pipeline


def add_common(parser: argparse.ArgumentParser, pbc_fixed: bool) -> None:
    parser.add_argument("--tpr", required=True, help="Input .tpr file")
    parser.add_argument(
        "--xtc",
        required=True,
        help="Input .xtc file "
        + ("(PBC-corrected: md_pbc.xtc from `basic`)" if pbc_fixed else "(raw production output)"),
    )
    parser.add_argument("--outdir", default="analysis_out", help="Output directory")
    parser.add_argument(
        "--environment-receipt",
        type=Path,
        help="Use the gmx this receipt verified and record the receipt; otherwise gmx comes from PATH",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Recompute into a folder that already holds results (they are never reused silently)",
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)

    basic = sub.add_parser(
        "basic",
        help="PBC, RMSD, RMSF, Rg, SASA, H-bonds, DSSP; ligand stability with --ligand-resname",
    )
    add_common(basic, pbc_fixed=False)
    basic.add_argument(
        "--ligand-resname",
        help="Residue name of the ligand (for example MOL or BNZ). Adds ligand RMSD, "
        "protein-ligand distance, contacts and H-bonds",
    )
    basic.add_argument(
        "--md-manifest",
        type=Path,
        help="md_run_manifest.json; the TPR and XTC must be the ones a completed stage recorded",
    )
    basic.add_argument(
        "--rmsf-begin-ns", type=float, default=0.0, help="Leave out the time before this from the RMSF"
    )

    fel = sub.add_parser("advanced-fel", help="Backbone PCA and the projection used for a free-energy landscape")
    add_common(fel, pbc_fixed=True)

    network = sub.add_parser(
        "advanced-network", help="C-alpha cross-correlation (DCCM) and contact frequency map"
    )
    add_common(network, pbc_fixed=True)

    mmpbsa = sub.add_parser(
        "advanced-mmpbsa", help="Write a starting gmx_MMPBSA input (prepares only; runs nothing)"
    )
    mmpbsa.add_argument("--tpr", required=True, help="Input .tpr file")
    mmpbsa.add_argument("--xtc", required=True, help="Input .xtc file (PBC-corrected)")
    mmpbsa.add_argument("--top", required=True, help="Input .top file")
    mmpbsa.add_argument("--outdir", default="analysis_out", help="Output directory")

    convergence = sub.add_parser(
        "convergence",
        help="Drift, block averages, effective sample size, PCA cosine content and replicate agreement",
    )
    convergence.add_argument(
        "--analysis-manifest",
        type=Path,
        action="append",
        required=True,
        metavar="PATH",
        help="analysis_manifest.json from `basic`; repeat the flag once per replicate",
    )
    convergence.add_argument(
        "--fel-manifest",
        type=Path,
        help="analysis_fel_manifest.json from `advanced-fel`, to measure the cosine content of PC1",
    )
    convergence.add_argument(
        "--equilibration-ns",
        type=float,
        default=0.0,
        help="Leave out the time before this from every window",
    )
    convergence.add_argument("--outdir", default="convergence_out", help="Output directory")
    convergence.add_argument(
        "--overwrite",
        action="store_true",
        help="Recompute into a folder that already holds a convergence report",
    )

    verify = sub.add_parser("verify", help="Re-hash the files an analysis manifest recorded")
    verify.add_argument(
        "--manifest", type=Path, required=True, help="analysis_manifest.json (or the fel/network one)"
    )

    args = parser.parse_args()
    try:
        if args.command == "basic":
            path = run_basic_pipeline(
                args.tpr,
                args.xtc,
                args.outdir,
                ligand_resname=args.ligand_resname,
                md_manifest=args.md_manifest,
                environment_receipt=args.environment_receipt,
                rmsf_begin_ns=args.rmsf_begin_ns,
                overwrite=args.overwrite,
            )
        elif args.command == "advanced-fel":
            path = run_advanced_fel(
                args.tpr,
                args.xtc,
                args.outdir,
                environment_receipt=args.environment_receipt,
                overwrite=args.overwrite,
            )
        elif args.command == "advanced-network":
            path = run_advanced_network(
                args.tpr,
                args.xtc,
                args.outdir,
                environment_receipt=args.environment_receipt,
                overwrite=args.overwrite,
            )
        elif args.command == "convergence":
            path = run_convergence(
                args.analysis_manifest,
                args.outdir,
                fel_manifest=args.fel_manifest,
                equilibration_ns=args.equilibration_ns,
                overwrite=args.overwrite,
            )
        elif args.command == "advanced-mmpbsa":
            path = run_advanced_mmpbsa(args.tpr, args.xtc, args.top, args.outdir)
        else:
            report = verify_manifest(args.manifest)
            print(json.dumps(report, indent=2))
            if not report["valid"]:
                raise SystemExit(1)
            return
    except AnalysisError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        raise SystemExit(1) from exc
    print(f"Success! Data written to: {path}")


if __name__ == "__main__":
    main()
