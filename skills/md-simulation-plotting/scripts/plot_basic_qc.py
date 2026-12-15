"""Four linked stability panels: backbone RMSD, C-alpha RMSF, Rg and SASA."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np

import md_style
import parser_gmx
from plot_common import draw_trace, mark_excluded, stats_note, time_series, widen_ylim


def _rmsf_axis(path):
    series = parser_gmx.read_series(path)
    residues, values = series.x, series.columns[0]
    breaks = [index for index in range(1, len(residues)) if residues[index] <= residues[index - 1]]
    if breaks:
        # Several chains restart their numbering: plot by position, mark the chain ends.
        return np.arange(1, len(values) + 1), values, breaks
    return residues, values, []


def plot_qc(
    systems,
    labels,
    eq_start_ns=None,
    smooth_frames=None,
    rmsd_ylabel="Backbone RMSD (nm)",
    rmsf_ylabel="Cα RMSF (nm)",
    rmsf_xlabel="Residue",
):
    """`systems` is one or two dicts with the keys rmsd, rmsf, rg and sasa (file paths)."""
    md_style.set_style()
    colors = [md_style.StyleConfig.SYS1_COLOR, md_style.StyleConfig.SYS2_COLOR][: len(systems)]
    fig, axes = plt.subplots(2, 2, figsize=(7.0, 4.6), layout="constrained")
    used_windows = []

    time_panels = [
        (axes[0, 0], "a", "rmsd", rmsd_ylabel, "nm", 2, True),
        (axes[1, 0], "c", "rg", "Radius of gyration (nm)", "nm", 2, False),
        (axes[1, 1], "d", "sasa", "SASA (nm$^2$)", "nm$^2$", 1, False),
    ]
    for ax, letter, key, ylabel, unit, digits, floor_zero in time_panels:
        entries, values, window_texts = [], [], []
        for files, color in zip(systems, colors):
            t, y, _ = time_series(files[key])
            window = parser_gmx.smoothing_window(len(y), smooth_frames)
            used_windows.append(window)
            draw_trace(ax, t, y, color, window)
            mean, std, window_text = parser_gmx.window_stats(t, y, eq_start_ns)
            entries.append((mean, std))
            window_texts.append(window_text)
            values.append(y)
        mark_excluded(ax, eq_start_ns)
        widen_ylim(ax, values, floor_zero=floor_zero)
        ax.set_xlim(left=0)
        ax.set_xlabel("Time (ns)")
        ax.set_ylabel(ylabel)
        md_style.panel_label(ax, letter, stats_note(entries, unit, window_texts, digits))

    ax = axes[0, 1]
    chain_breaks = []
    for files, color in zip(systems, colors):
        x, y, chain_breaks = _rmsf_axis(files["rmsf"])
        ax.plot(x, y, color=color, lw=0.9)
    for position in chain_breaks:
        ax.axvline(position + 0.5, color=md_style.StyleConfig.GRAY_LIGHT, lw=0.6, ls="--", zorder=0)
    ax.set_ylim(bottom=0)
    ax.set_xlabel("Residue position (chains in file order)" if chain_breaks else rmsf_xlabel)
    ax.set_ylabel(rmsf_ylabel)
    md_style.panel_label(ax, "b")

    md_style.system_legend(fig, labels[: len(systems)], colors)
    parameters = {
        "eq_start_ns": eq_start_ns,
        "statistics": "mean and standard deviation of the raw series over the stated window",
        "smoothing": "centered moving average",
        "smoothing_window_frames": sorted(set(used_windows)),
    }
    return fig, parameters
