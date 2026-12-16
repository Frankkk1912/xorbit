"""What the convergence report found, drawn on the series it judged.

Each panel shows one time series with the three things the verdict rests on:
the window that was averaged, the block means inside it, and the straight line
fitted across it. The note on the right carries the effective sample count and
the verdict, so a reader can see at once whether the average under the curve is
worth anything.
"""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np

import md_style
from plot_common import draw_trace, mark_excluded, time_series, widen_ylim

# Verdicts, in the words the report uses, with how they are shown.
VERDICT_LABEL = {
    "no_drift_detected": "no drift detected",
    "undersampled": "undersampled",
    "not_converged": "still changing",
}
VERDICT_COLOR = {
    "no_drift_detected": md_style.StyleConfig.GRAY_DARK,
    "undersampled": md_style.StyleConfig.SYS2_COLOR,
    "not_converged": md_style.StyleConfig.SYS2_COLOR,
}
# Short axis labels with units, since the report's own descriptions are
# sentences rather than axis labels.
AXIS_LABEL = {
    "rmsd": "Backbone RMSD (nm)",
    "rg": "R$_g$ (nm)",
    "sasa": "SASA (nm$^2$)",
    "hbonds_protein": "Protein H-bonds",
    "ligand_rmsd": "Ligand RMSD (nm)",
    "ligand_mindist": "Min. P-L distance (nm)",
    "ligand_contacts": "P-L contacts",
    "hbonds_protein_ligand": "P-L H-bonds",
}
PANEL_LETTERS = "abcdefgh"
MAX_PANELS = 6


def block_steps(times: np.ndarray, blocks: dict) -> tuple[list[float], list[float]] | None:
    """Block means as a step line across the window they were taken from."""
    size = blocks.get("frames_per_block")
    means = blocks.get("block_means")
    if not size or not means:
        return None
    edges: list[float] = []
    values: list[float] = []
    for index, value in enumerate(means):
        start = index * size
        stop = min((index + 1) * size, len(times)) - 1
        if stop <= start:
            break
        edges += [float(times[start]), float(times[stop])]
        values += [value, value]
    return (edges, values) if edges else None


def draw_series(ax, label: str, series: dict, color: str) -> None:
    times, values, _ = time_series(series["source"]["path"])
    window = series["window"]
    mark_excluded(ax, window["start_ns"])
    draw_trace(ax, times, values, color, 1)

    steps = block_steps(np.asarray(times)[np.asarray(times) >= window["start_ns"]], series["blocks"])
    if steps:
        ax.plot(
            steps[0],
            steps[1],
            color=md_style.StyleConfig.GRAY_DARK,
            lw=1.0,
            ls=(0, (4, 1.5)),
            zorder=4,
            solid_capstyle="butt",
        )
    slope = series.get("drift", {}).get("slope_per_ns")
    if isinstance(slope, (int, float)):
        span = np.array([window["start_ns"], window["end_ns"]])
        middle = (span[0] + span[1]) / 2
        ax.plot(
            span,
            series["mean"] + slope * (span - middle),
            color=md_style.StyleConfig.SYS2_COLOR,
            lw=0.9,
            ls=":",
            zorder=5,
        )
    widen_ylim(ax, [values])
    ax.set_xlim(left=0)
    ax.set_ylabel(AXIS_LABEL.get(label, label))
    effective = series.get("sampling", {}).get("effective_samples")
    verdict = series.get("verdict", "")
    note = VERDICT_LABEL.get(verdict, verdict)
    if isinstance(effective, (int, float)):
        note = f"N$_{{eff}}$ ≈ {effective:g} · {note}"
    ax.set_title(note, loc="right", fontsize=6.5, color=VERDICT_COLOR.get(verdict, md_style.StyleConfig.GRAY_DARK))


def draw_cosine_content(ax, components: dict, limit: float) -> None:
    """Cosine content of the leading principal components against its limit."""
    names = [name for name in ("pc1", "pc2") if components.get(name, {}).get("cosine_content") is not None]
    values = [components[name]["cosine_content"] for name in names]
    colors = [
        md_style.StyleConfig.SYS2_COLOR if value > limit else md_style.StyleConfig.SYS1_COLOR
        for value in values
    ]
    ax.bar(range(len(values)), values, color=colors, width=0.45)
    ax.set_xlim(-0.75, len(values) - 0.25)
    ax.axhline(limit, color=md_style.StyleConfig.GRAY_DARK, lw=0.8, ls="--")
    ax.set_xticks(range(len(values)), [name.upper() for name in names])
    ax.set_ylim(0, 1)
    ax.set_ylabel("Cosine content")
    ax.set_title(f"dashed: {limit} · above it, free diffusion", loc="right", fontsize=6.5,
                 color=md_style.StyleConfig.GRAY_DARK)


def plot_convergence(report: dict, label: str = "System 1"):
    """One panel per judged series, plus the cosine content when it was measured."""
    md_style.set_style()
    trajectories = report.get("trajectories") or []
    if not trajectories:
        raise ValueError("The convergence report holds no trajectories.")
    series = trajectories[0]["series"]
    names = list(series)[:MAX_PANELS]
    components = (report.get("principal_components") or {}).get("components")
    panels = len(names) + (1 if components else 0)
    rows = (panels + 1) // 2
    fig, axes = plt.subplots(rows, 2, figsize=(7.0, 1.9 * rows), layout="constrained", squeeze=False)
    flat = [ax for row in axes for ax in row]
    for index, (name, ax) in enumerate(zip(names, flat, strict=False)):
        draw_series(ax, name, series[name], md_style.StyleConfig.SYS1_COLOR)
        md_style.panel_label(ax, PANEL_LETTERS[index])
        if index >= len(names) - 2:
            ax.set_xlabel("Time (ns)")
    if components:
        ax = flat[len(names)]
        draw_cosine_content(ax, components, (report.get("principal_components") or {}).get("limit", 0.5))
        md_style.panel_label(ax, PANEL_LETTERS[len(names)])
    for ax in flat[panels:]:
        ax.set_axis_off()
    fig.suptitle(
        f"{label} · equilibration discarded: {report['parameters']['equilibration_ns']} ns · "
        "dashed: block means, dotted: fitted drift",
        fontsize=7,
        color=md_style.StyleConfig.GRAY_DARK,
    )
    return fig, {
        "series": names,
        "equilibration_ns": report["parameters"]["equilibration_ns"],
        "blocks": report["parameters"]["blocks"],
        "drift_line": "least-squares fit over the window",
        "cosine_content": bool(components),
        "verdicts": {name: series[name]["verdict"] for name in names},
        "replicate_statement": report["replicate_agreement"]["statement"],
    }
