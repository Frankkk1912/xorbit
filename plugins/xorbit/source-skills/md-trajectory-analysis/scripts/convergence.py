#!/usr/bin/env python3
"""Convergence and replicate agreement for an MD production run.

A trajectory analysis that reports a mean without saying how well sampled it is
invites the reader to trust a number the run cannot support. This module reads
the time series an analysis already produced (so it runs no GROMACS of its own)
and says, for each one:

* whether it still drifts over the window being averaged,
* how far the block means move around inside that window,
* how many *independent* samples the window actually holds,
* whether the two halves of the window agree, and
* for the first principal component, how much of it is random diffusion rather
  than a conformational change (Hess's cosine content).

Nothing here turns a short run into a converged one. The point is to make the
limitation explicit in the record, and to refuse the phrase "converged" when
only "no drift was detected in this window" is supported.

References for the two less common measures:
  B. Hess, "Convergence of sampling in protein simulations", Phys. Rev. E 65,
  031910 (2002) - cosine content of principal components.
  W. Janke, "Statistical analysis of simulations: data correlations and error
  estimation" (2002) - integrated autocorrelation time and effective sample
  size.
"""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any

from analysis_common import (
    SCHEMA_VERSION,
    AnalysisError,
    input_reference,
    now,
    read_json,
    refuse_stale_outputs,
    sha256,
    write_manifest,
)

MANIFEST_NAME = "analysis_convergence_manifest.json"
REPORT_NAME = "convergence_report.json"
SUMMARY_NAME = "convergence_summary.md"

# A linear change across the window larger than the series' own standard
# deviation is drift, not noise around a plateau.
DRIFT_SD_LIMIT = 1.0
# Block means that move around by more than twice the scatter inside a block
# mean the window holds more than one state.
BLOCK_SPREAD_LIMIT = 2.0
# Two halves further apart than this many effective standard errors are not
# describing the same ensemble.
HALVES_Z_LIMIT = 2.0
# Below this many independent samples, an average and its error bar are
# decoration.
MIN_EFFECTIVE_SAMPLES = 10
# Hess: a cosine content near 1 means the principal component is random
# diffusion. Half is already too much to read a transition into.
COSINE_CONTENT_LIMIT = 0.5
BLOCKS = 5

# Time series worth judging, and what each one is for. Per-atom and per-residue
# outputs (RMSF, DSSP) are not time series and are left out.
SERIES = {
    "rmsd": "Backbone RMSD to the reference structure",
    "rg": "Radius of gyration",
    "sasa": "Solvent-accessible surface area",
    "hbonds_protein": "Intra-protein hydrogen bonds",
    "ligand_rmsd": "Ligand RMSD to its starting pose",
    "ligand_mindist": "Minimum protein-ligand distance",
    "ligand_contacts": "Protein-ligand contacts within the cutoff",
    "hbonds_protein_ligand": "Protein-ligand hydrogen bonds",
}


def read_xvg_series(path: Path, column: int = 1) -> tuple[list[float], list[float]]:
    """Time (first column) and one data column of an XVG, times in ns.

    GROMACS writes ps on some tools and ns on others, so the unit is taken from
    the axis label rather than assumed.
    """
    unit = "ps"
    times: list[float] = []
    values: list[float] = []
    for line in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith("@"):
            if "xaxis" in line and "label" in line and "(ns)" in line:
                unit = "ns"
            continue
        if line.startswith(("#", "&")) or not line.strip():
            continue
        fields = line.split()
        if len(fields) <= column:
            continue
        try:
            times.append(float(fields[0]))
            values.append(float(fields[column]))
        except ValueError:
            continue
    if not values:
        raise AnalysisError(f"No data rows in {path}")
    scale = 1.0 if unit == "ns" else 0.001
    return [t * scale for t in times], values


def read_ordered_column(path: Path, column: int = 0) -> list[float]:
    """One column of an XVG in row order, for files with no time axis.

    `gmx anaeig -2d` writes the projection on two eigenvectors as x and y with
    no time column; the rows are still in frame order.
    """
    values: list[float] = []
    for line in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith(("@", "#", "&")) or not line.strip():
            continue
        fields = line.split()
        if len(fields) <= column:
            continue
        try:
            values.append(float(fields[column]))
        except ValueError:
            continue
    if not values:
        raise AnalysisError(f"No data rows in {path}")
    return values


def mean(values: list[float]) -> float:
    return sum(values) / len(values)


def stdev(values: list[float]) -> float:
    if len(values) < 2:
        return 0.0
    average = mean(values)
    return math.sqrt(sum((v - average) ** 2 for v in values) / (len(values) - 1))


def block_statistics(values: list[float], blocks: int = BLOCKS) -> dict[str, Any]:
    """Means of consecutive blocks, and how far they move compared to the noise."""
    size = len(values) // blocks
    if size < 2:
        return {
            "blocks": 0,
            "note": f"Fewer than {2 * blocks} frames in the window; blocks were not formed.",
        }
    chunks = [values[i * size : (i + 1) * size] for i in range(blocks)]
    means = [mean(chunk) for chunk in chunks]
    within = mean([stdev(chunk) for chunk in chunks])
    spread = max(means) - min(means)
    return {
        "blocks": blocks,
        "frames_per_block": size,
        "block_means": [round(value, 6) for value in means],
        "block_mean_spread": round(spread, 6),
        "within_block_sd": round(within, 6),
        "spread_over_within_block_sd": round(spread / within, 3) if within > 0 else None,
    }


def linear_drift(times: list[float], values: list[float]) -> dict[str, Any]:
    """Least-squares slope over the window, in units per ns and in sd."""
    count = len(values)
    if count < 3:
        return {"note": "Too few frames to fit a slope."}
    time_mean, value_mean = mean(times), mean(values)
    denominator = sum((t - time_mean) ** 2 for t in times)
    if denominator <= 0:
        return {"note": "The window has no time span."}
    slope = sum((t - time_mean) * (v - value_mean) for t, v in zip(times, values, strict=True)) / denominator
    span = times[-1] - times[0]
    scatter = stdev(values)
    change = slope * span
    return {
        "slope_per_ns": round(slope, 6),
        "change_over_window": round(change, 6),
        "series_sd": round(scatter, 6),
        "change_in_sd": round(abs(change) / scatter, 3) if scatter > 0 else None,
    }


def correlation_time(values: list[float], step_ns: float) -> dict[str, Any]:
    """Integrated autocorrelation time and the independent samples it leaves.

    The sum is truncated at the first non-positive autocorrelation, the usual
    guard against the noisy tail dominating the integral.
    """
    count = len(values)
    if count < 10 or step_ns <= 0:
        return {"note": "Too few frames (or no frame interval) for an autocorrelation."}
    average = mean(values)
    deviations = [v - average for v in values]
    variance = sum(d * d for d in deviations)
    if variance <= 0:
        return {"note": "The series is constant; autocorrelation is undefined."}
    total = 0.0
    lag = 0
    limit = count // 2
    for lag in range(1, limit):
        correlation = sum(
            deviations[i] * deviations[i + lag] for i in range(count - lag)
        ) / variance
        if correlation <= 0:
            break
        total += correlation
    inefficiency = 1 + 2 * total
    effective = count / inefficiency
    return {
        "correlation_time_ns": round(inefficiency * step_ns / 2, 6),
        "statistical_inefficiency": round(inefficiency, 3),
        "frames": count,
        "effective_samples": round(effective, 1),
        "truncated_at_lag": lag,
    }


def halves_agreement(values: list[float], effective_samples: float | None) -> dict[str, Any]:
    """First half against second half, using effective rather than raw counts."""
    if len(values) < 8:
        return {"note": "Too few frames to split the window."}
    middle = len(values) // 2
    first, second = values[:middle], values[middle:]
    per_half = (effective_samples / 2) if effective_samples else None
    difference = mean(second) - mean(first)
    record: dict[str, Any] = {
        "first_half_mean": round(mean(first), 6),
        "second_half_mean": round(mean(second), 6),
        "difference": round(difference, 6),
        "effective_samples_per_half": round(per_half, 1) if per_half else None,
    }
    if per_half and per_half >= 2:
        error = math.sqrt(
            stdev(first) ** 2 / per_half + stdev(second) ** 2 / per_half
        )
        record["standard_error_of_difference"] = round(error, 6)
        record["difference_in_standard_errors"] = (
            round(abs(difference) / error, 3) if error > 0 else None
        )
    else:
        record["note"] = (
            "Fewer than two independent samples per half; the halves cannot be compared."
        )
    return record


def cosine_content(values: list[float], order: int = 1) -> float | None:
    """Hess's cosine content of a principal component.

    A value near 1 means the component looks like the cosine that free
    diffusion produces, so the apparent motion carries no information about a
    conformational transition. Near 0 means the component is not simply
    diffusive.
    """
    count = len(values)
    if count < 10:
        return None
    average = mean(values)
    centered = [v - average for v in values]
    denominator = sum(v * v for v in centered)
    if denominator <= 0:
        return None
    projection = sum(
        math.cos(order * math.pi * index / count) * value
        for index, value in enumerate(centered)
    )
    return round(2 * projection**2 / (count * denominator), 4)


def judge(series: dict[str, Any]) -> dict[str, Any]:
    """Turn the measures into a verdict that claims no more than they support."""
    reasons: list[str] = []
    drift = series.get("drift", {})
    blocks = series.get("blocks", {})
    sampling = series.get("sampling", {})
    halves = series.get("halves", {})

    change_in_sd = drift.get("change_in_sd")
    if isinstance(change_in_sd, (int, float)) and change_in_sd > DRIFT_SD_LIMIT:
        reasons.append(
            f"the window drifts by {change_in_sd} of its own standard deviation"
        )
    ratio = blocks.get("spread_over_within_block_sd")
    if isinstance(ratio, (int, float)) and ratio > BLOCK_SPREAD_LIMIT:
        reasons.append(f"block means move by {ratio} times the within-block scatter")
    z = halves.get("difference_in_standard_errors")
    if isinstance(z, (int, float)) and z > HALVES_Z_LIMIT:
        reasons.append(f"the two halves differ by {z} standard errors")

    effective = sampling.get("effective_samples")
    if effective is None:
        # Too short for an autocorrelation at all, which is itself the answer.
        thin = True
        effective = f"fewer than {MIN_EFFECTIVE_SAMPLES}"
    else:
        thin = effective < MIN_EFFECTIVE_SAMPLES

    if reasons:
        verdict = "not_converged"
        statement = "Still changing across the window: " + "; ".join(reasons) + "."
    elif thin:
        verdict = "undersampled"
        statement = (
            f"No drift was detected, but the window holds about {effective} independent "
            "samples, which is too few to average over."
        )
    else:
        verdict = "no_drift_detected"
        statement = (
            "No drift, block-to-block movement or half-to-half difference was detected "
            "in this window. That is the absence of evidence for change, not evidence "
            "that the full conformational space was sampled."
        )
    if thin and verdict == "not_converged":
        statement += (
            f" The window also holds only about {effective} independent samples."
        )
    return {"verdict": verdict, "statement": statement}


def series_report(
    label: str,
    describes: str,
    path: Path,
    equilibration_ns: float,
) -> dict[str, Any]:
    times, values = read_xvg_series(path)
    kept = [(t, v) for t, v in zip(times, values, strict=True) if t >= equilibration_ns]
    if len(kept) < 8:
        raise AnalysisError(
            f"{label}: only {len(kept)} frames remain after --equilibration-ns "
            f"{equilibration_ns}; there is nothing to judge."
        )
    window_times = [t for t, _ in kept]
    window_values = [v for _, v in kept]
    step = (
        (window_times[-1] - window_times[0]) / (len(window_times) - 1)
        if len(window_times) > 1
        else 0.0
    )
    sampling = correlation_time(window_values, step)
    report: dict[str, Any] = {
        "describes": describes,
        "source": {"path": str(Path(path).resolve()), "sha256": sha256(Path(path))},
        "window": {
            "start_ns": round(window_times[0], 6),
            "end_ns": round(window_times[-1], 6),
            "frames": len(window_values),
            "step_ns": round(step, 6),
        },
        "mean": round(mean(window_values), 6),
        "sd": round(stdev(window_values), 6),
        "drift": linear_drift(window_times, window_values),
        "blocks": block_statistics(window_values),
        "sampling": sampling,
        "halves": halves_agreement(window_values, sampling.get("effective_samples")),
    }
    report.update(judge(report))
    return report


def principal_component_report(fel_manifest: Path, step_ns: float) -> dict[str, Any]:
    """Cosine content of the first two principal components."""
    manifest = read_json(fel_manifest, "FEL analysis manifest")
    if manifest.get("artifact_type") != "md_analysis_manifest" or manifest.get(
        "analysis"
    ) != "advanced-fel":
        raise AnalysisError("--fel-manifest is not an advanced-fel analysis manifest.")
    record = manifest.get("outputs", {}).get("pca_projection")
    if not isinstance(record, dict):
        raise AnalysisError("The FEL manifest records no PCA projection.")
    path = Path(fel_manifest).resolve().parent / record["path"]
    if not path.is_file():
        raise AnalysisError(f"The PCA projection is no longer at {path}.")
    if sha256(path) != record.get("sha256"):
        raise AnalysisError(
            f"The PCA projection changed since the FEL analysis ran: {path}."
        )
    components = {}
    for index, name in ((0, "pc1"), (1, "pc2")):
        values = read_ordered_column(path, index)
        content = cosine_content(values)
        components[name] = {
            "frames": len(values),
            "cosine_content": content,
            "diffusive": None if content is None else content > COSINE_CONTENT_LIMIT,
        }
    first = components["pc1"]["cosine_content"]
    if first is None:
        statement = "Too few frames to measure the cosine content."
    elif first > COSINE_CONTENT_LIMIT:
        statement = (
            f"The cosine content of PC1 is {first}, so most of that component looks like "
            "free diffusion. A free-energy landscape drawn on it shows the random walk, "
            "not a conformational transition. Longer sampling is the only fix."
        )
    else:
        statement = (
            f"The cosine content of PC1 is {first}, below {COSINE_CONTENT_LIMIT}, so the "
            "component is not dominated by free diffusion. That does not by itself make "
            "the landscape converged."
        )
    return {
        "source": {"path": str(path), "sha256": record.get("sha256")},
        "step_ns": step_ns,
        "limit": COSINE_CONTENT_LIMIT,
        "components": components,
        "statement": statement,
        "reference": "Hess, Phys. Rev. E 65, 031910 (2002)",
    }


def replicate_agreement(replicates: list[dict[str, Any]]) -> dict[str, Any]:
    """Whether independent runs of the same system agree on each mean.

    Replicates are the only part of this that samples what one trajectory
    cannot: a single run can look perfectly flat and still be stuck.
    """
    if len(replicates) < 2:
        return {
            "replicates": len(replicates),
            "statement": (
                "One trajectory. A flat single run cannot distinguish a converged "
                "ensemble from a trapped one; run independent replicates to tell them "
                "apart."
            ),
        }
    labels = sorted(
        set.intersection(*[set(r["series"]) for r in replicates]),
        key=list(SERIES).index,
    )
    comparisons: dict[str, Any] = {}
    disagreeing: list[str] = []
    for label in labels:
        means = [r["series"][label]["mean"] for r in replicates]
        errors = []
        for record in replicates:
            series = record["series"][label]
            effective = series.get("sampling", {}).get("effective_samples")
            errors.append(
                series["sd"] / math.sqrt(effective)
                if isinstance(effective, (int, float)) and effective >= 1
                else None
            )
        spread = max(means) - min(means)
        usable = [e for e in errors if e]
        combined = math.sqrt(sum(e**2 for e in usable) / len(usable)) if usable else None
        ratio = round(spread / combined, 3) if combined and combined > 0 else None
        comparisons[label] = {
            "means": [round(value, 6) for value in means],
            "spread": round(spread, 6),
            "within_run_standard_error": round(combined, 6) if combined else None,
            "spread_in_standard_errors": ratio,
        }
        if isinstance(ratio, (int, float)) and ratio > HALVES_Z_LIMIT:
            disagreeing.append(label)
    if disagreeing:
        statement = (
            f"{len(replicates)} replicates disagree on {', '.join(disagreeing)} by more "
            f"than {HALVES_Z_LIMIT} within-run standard errors. Each run is more settled "
            "than the set of runs is, which is the signature of trajectories sampling "
            "different parts of the space."
        )
    else:
        statement = (
            f"{len(replicates)} replicates agree on every shared series within "
            f"{HALVES_Z_LIMIT} within-run standard errors."
        )
    return {
        "replicates": len(replicates),
        "comparisons": comparisons,
        "disagreeing_series": disagreeing,
        "statement": statement,
    }


def analysis_outputs(manifest_path: Path) -> tuple[dict[str, Any], dict[str, Path]]:
    """The time-series files a basic analysis recorded, verified by hash."""
    manifest = read_json(manifest_path, "analysis manifest")
    if manifest.get("artifact_type") != "md_analysis_manifest":
        raise AnalysisError(f"{manifest_path} is not an md_analysis_manifest.")
    if manifest.get("analysis") != "basic":
        raise AnalysisError(
            f"{manifest_path} is a '{manifest.get('analysis')}' manifest; convergence "
            "reads the time series from a `basic` analysis."
        )
    base = Path(manifest_path).resolve().parent
    found: dict[str, Path] = {}
    for label in SERIES:
        record = manifest.get("outputs", {}).get(label)
        if not isinstance(record, dict):
            continue
        path = base / record["path"]
        if not path.is_file():
            raise AnalysisError(f"{label} is no longer at its recorded path: {path}")
        if sha256(path) != record.get("sha256"):
            raise AnalysisError(
                f"{label} changed since the analysis ran: {path}. Rerun the analysis "
                "rather than judging convergence from a file it no longer describes."
            )
        found[label] = path
    if not found:
        raise AnalysisError(
            f"{manifest_path} records none of the time series convergence can read."
        )
    return manifest, found


def summarize(report: dict[str, Any]) -> str:
    lines = ["# Convergence", ""]
    lines.append(f"Equilibration discarded: {report['parameters']['equilibration_ns']} ns")
    lines.append("")
    lines.append("| Series | Window (ns) | Mean | Effective samples | Verdict |")
    lines.append("| --- | --- | --- | --- | --- |")
    for run in report["trajectories"]:
        for label, series in run["series"].items():
            window = series["window"]
            effective = series.get("sampling", {}).get("effective_samples", "-")
            lines.append(
                f"| {label} | {window['start_ns']}-{window['end_ns']} | {series['mean']} "
                f"| {effective} | {series['verdict']} |"
            )
    lines.append("")
    for run in report["trajectories"]:
        for label, series in run["series"].items():
            lines.append(f"- **{label}**: {series['statement']}")
    if report.get("principal_components"):
        lines += ["", f"- **PCA**: {report['principal_components']['statement']}"]
    lines += ["", f"- **Replicates**: {report['replicate_agreement']['statement']}"]
    lines += [
        "",
        "These are statements about the window that was analyzed. None of them is "
        "evidence that the simulation sampled every relevant state.",
        "",
    ]
    return "\n".join(lines)


def run_convergence(
    analysis_manifests: list[Path],
    outdir: str,
    *,
    fel_manifest: Path | None = None,
    equilibration_ns: float = 0.0,
    overwrite: bool = False,
) -> Path:
    if equilibration_ns < 0:
        raise AnalysisError("--equilibration-ns cannot be negative.")
    out = Path(outdir).resolve()
    out.mkdir(parents=True, exist_ok=True)
    refuse_stale_outputs(out, MANIFEST_NAME, [REPORT_NAME, SUMMARY_NAME], overwrite)

    trajectories: list[dict[str, Any]] = []
    inputs: dict[str, Any] = {}
    step_ns = 0.0
    for index, manifest_path in enumerate(analysis_manifests, start=1):
        manifest_path = Path(manifest_path).expanduser().resolve()
        manifest, files = analysis_outputs(manifest_path)
        series = {
            label: series_report(label, SERIES[label], path, equilibration_ns)
            for label, path in files.items()
        }
        step_ns = step_ns or series[next(iter(series))]["window"]["step_ns"]
        trajectories.append(
            {
                "replicate": index,
                "analysis_manifest": input_reference(manifest_path, "analysis manifest"),
                "trajectory": manifest.get("trajectory"),
                "source_trajectory": manifest.get("inputs", {}).get("xtc"),
                "series": series,
            }
        )
        inputs[f"analysis_manifest_{index:02d}"] = input_reference(
            manifest_path, "analysis manifest"
        )

    components = (
        principal_component_report(Path(fel_manifest).expanduser().resolve(), step_ns)
        if fel_manifest
        else None
    )
    if fel_manifest:
        inputs["fel_manifest"] = input_reference(
            Path(fel_manifest).expanduser().resolve(), "FEL analysis manifest"
        )
    agreement = replicate_agreement(trajectories)

    warnings: list[str] = []
    for run in trajectories:
        for label, series in run["series"].items():
            if series["verdict"] != "no_drift_detected":
                warnings.append(
                    f"replicate {run['replicate']} {label}: {series['statement']}"
                )
    if components and components["components"]["pc1"]["diffusive"]:
        warnings.append(components["statement"])
    if agreement.get("disagreeing_series"):
        warnings.append(agreement["statement"])
    if len(trajectories) < 2:
        warnings.append(agreement["statement"])

    report = {
        "schema_version": SCHEMA_VERSION,
        "artifact_type": "md_convergence_report",
        "created_at": now(),
        "parameters": {
            "equilibration_ns": equilibration_ns,
            "blocks": BLOCKS,
            "drift_sd_limit": DRIFT_SD_LIMIT,
            "block_spread_limit": BLOCK_SPREAD_LIMIT,
            "halves_z_limit": HALVES_Z_LIMIT,
            "min_effective_samples": MIN_EFFECTIVE_SAMPLES,
            "cosine_content_limit": COSINE_CONTENT_LIMIT,
        },
        "trajectories": trajectories,
        "principal_components": components,
        "replicate_agreement": agreement,
        "warnings": warnings,
    }
    report_path = out / REPORT_NAME
    write_manifest(report_path, report)
    summary_path = out / SUMMARY_NAME
    summary_path.write_text(summarize(report), encoding="utf-8")

    manifest = {
        "schema_version": SCHEMA_VERSION,
        "artifact_type": "md_analysis_manifest",
        "analysis": "convergence",
        "created_at": now(),
        "inputs": inputs,
        "parameters": report["parameters"],
        "steps": [],
        "outputs": {
            "convergence_report": {
                "path": REPORT_NAME,
                "sha256": sha256(report_path),
                "produced_by": "convergence",
                "describes": "Per-series convergence measures and verdicts",
            },
            "convergence_summary": {
                "path": SUMMARY_NAME,
                "sha256": sha256(summary_path),
                "produced_by": "convergence",
                "describes": "Readable summary of the convergence report",
            },
        },
        "warnings": warnings,
    }
    manifest_path = out / MANIFEST_NAME
    write_manifest(manifest_path, manifest)
    print(f"\nConvergence report: {report_path}")
    for warning in warnings:
        print(f"Warning: {warning}")
    return manifest_path
