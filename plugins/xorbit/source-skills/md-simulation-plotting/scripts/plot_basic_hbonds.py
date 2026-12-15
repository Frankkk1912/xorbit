"""Hydrogen-bond counts over time."""

from __future__ import annotations

import matplotlib.pyplot as plt

import md_style
import parser_gmx
from plot_common import draw_trace, mark_excluded, stats_note, time_series


def plot_hbonds(panels, labels, eq_start_ns=None, smooth_frames=None):
    """`panels` is a list of (y-axis label, [file per system]); one panel each."""
    md_style.set_style()
    systems = max(len(files) for _, files in panels)
    colors = [md_style.StyleConfig.SYS1_COLOR, md_style.StyleConfig.SYS2_COLOR][:systems]
    fig, axes = plt.subplots(
        1, len(panels), figsize=(3.5 * len(panels), 2.5), layout="constrained", squeeze=False
    )
    windows = []
    for index, (ax, (ylabel, files)) in enumerate(zip(axes[0], panels)):
        entries, window_texts = [], []
        for path, color in zip(files, colors):
            t, y, _ = time_series(path)
            window = parser_gmx.smoothing_window(len(y), smooth_frames)
            windows.append(window)
            draw_trace(ax, t, y, color, window)
            mean, std, window_text = parser_gmx.window_stats(t, y, eq_start_ns)
            entries.append((mean, std))
            window_texts.append(window_text)
        mark_excluded(ax, eq_start_ns)
        ax.set_xlim(left=0)
        ax.set_ylim(bottom=0)
        ax.set_xlabel("Time (ns)")
        ax.set_ylabel(ylabel)
        letter = "abcdef"[index] if len(panels) > 1 else ""
        md_style.panel_label(ax, letter, stats_note(entries, "", window_texts, 1))
    md_style.system_legend(fig, labels[:systems], colors)
    return fig, {
        "eq_start_ns": eq_start_ns,
        "smoothing": "centered moving average",
        "smoothing_window_frames": sorted(set(windows)),
    }
