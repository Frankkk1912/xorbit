"""Does the ligand stay where it was placed? RMSD, distance and contacts."""

from __future__ import annotations

import matplotlib.pyplot as plt

import md_style
import parser_gmx
from plot_common import draw_trace, mark_excluded, stats_note, time_series, widen_ylim

PANELS = [
    ("ligand_rmsd", "Ligand heavy-atom RMSD (nm)", "nm", 2, True),
    ("ligand_mindist", "Min. protein-ligand distance (nm)", "nm", 2, True),
    ("ligand_contacts", "Protein-ligand contacts", "", 0, True),
    ("hbonds_protein_ligand", "Protein-ligand H-bonds", "", 1, True),
]


def plot_ligand(systems, labels, eq_start_ns=None, smooth_frames=None):
    """`systems` is one or two dicts of file paths; panels without a file are left out."""
    md_style.set_style()
    panels = [panel for panel in PANELS if all(panel[0] in files for files in systems)]
    if not panels:
        raise ValueError("No ligand series to plot.")
    colors = [md_style.StyleConfig.SYS1_COLOR, md_style.StyleConfig.SYS2_COLOR][: len(systems)]
    columns = 2 if len(panels) > 1 else 1
    rows = -(-len(panels) // columns)
    fig, axes = plt.subplots(
        rows, columns, figsize=(3.5 * columns, 2.3 * rows), layout="constrained", squeeze=False
    )
    flat = axes.ravel()
    windows = []
    for index, (key, ylabel, unit, digits, floor_zero) in enumerate(panels):
        ax = flat[index]
        entries, values, window_texts = [], [], []
        for files, color in zip(systems, colors):
            t, y, _ = time_series(files[key])
            window = parser_gmx.smoothing_window(len(y), smooth_frames)
            windows.append(window)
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
        md_style.panel_label(ax, "abcd"[index], stats_note(entries, unit, window_texts, digits))
    for ax in flat[len(panels) :]:
        ax.set_visible(False)
    md_style.system_legend(fig, labels[: len(systems)], colors)
    return fig, {
        "eq_start_ns": eq_start_ns,
        "ligand_rmsd": "heavy atoms, after a protein backbone fit, against frame 0",
        "smoothing": "centered moving average",
        "smoothing_window_frames": sorted(set(windows)),
    }
