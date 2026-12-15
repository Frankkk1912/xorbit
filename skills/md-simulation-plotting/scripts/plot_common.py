"""Drawing helpers shared by the time-series figures."""

from __future__ import annotations

import numpy as np

import md_style
import parser_gmx


def draw_trace(ax, t, y, color, window):
    """Raw data as a faint line with its centered moving average on top."""
    ax.plot(t, y, color=color, alpha=0.28, lw=0.5, zorder=2)
    smooth_t, smooth_y = parser_gmx.rolling_mean(t, y, window)
    ax.plot(smooth_t, smooth_y, color=color, lw=1.1, zorder=3)


def mark_excluded(ax, eq_start_ns):
    """Shade the time that the reported averages leave out."""
    if eq_start_ns:
        ax.axvspan(0, eq_start_ns, color=md_style.StyleConfig.GRAY_LIGHT, alpha=0.25, lw=0, zorder=0)


def widen_ylim(ax, values, relative_span=0.04, floor_zero=False):
    """Keep a nearly flat series from being stretched into apparent drift."""
    values = np.concatenate([np.ravel(item) for item in values])
    low, high = float(values.min()), float(values.max())
    middle = (low + high) / 2
    minimum = abs(middle) * relative_span
    if high - low < minimum:
        low, high = middle - minimum / 2, middle + minimum / 2
    margin = (high - low) * 0.06
    if floor_zero and high <= 0:
        ax.set_ylim(0, 1)  # a count that never left zero
        return
    ax.set_ylim(0 if floor_zero else low - margin, high + margin)


def stats_note(entries, unit, window_texts, digits=2):
    """`mean +- SD` for one or two systems, with the window it covers."""
    parts = [f"{mean:.{digits}f} ± {std:.{digits}f}" for mean, std in entries]
    windows = list(dict.fromkeys(window_texts))
    if len(windows) == 1:
        window = windows[0]
    else:
        # Runs of different length share a start but not an end.
        window = f"from {windows[0].split('-')[0]} ns, each to its end"
    return f"{' | '.join(parts)} {unit} ({window})".replace("  ", " ")


def time_series(path, column=0):
    series = parser_gmx.read_series(path)
    return series.time_ns(), series.columns[column], series
