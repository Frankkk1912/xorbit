"""One distance or angle over time and as a distribution."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import gaussian_kde

import md_style
import parser_gmx
from plot_common import draw_trace, time_series


def plot_geometry(files, labels, metric_name="Distance", unit="nm", smooth_frames=None):
    md_style.set_style()
    colors = [md_style.StyleConfig.SYS1_COLOR, md_style.StyleConfig.SYS2_COLOR][: len(files)]
    fig, axes = plt.subplots(
        1, 2, figsize=(7.0, 2.5), layout="constrained", gridspec_kw={"width_ratios": [2, 1]}, sharey=True
    )
    series = [time_series(path)[:2] for path in files]
    low = min(values.min() for _, values in series)
    high = max(values.max() for _, values in series)
    grid = np.linspace(low, high, 400)
    windows = []
    for (t, values), color in zip(series, colors):
        window = parser_gmx.smoothing_window(len(values), smooth_frames)
        windows.append(window)
        draw_trace(axes[0], t, values, color, window)
        if len(values) > 2 and np.ptp(values) > 0:
            density = gaussian_kde(values)(grid)
            axes[1].fill_betweenx(grid, density, color=color, alpha=0.18, lw=0)
            axes[1].plot(density, grid, color=color, lw=1.1)
        axes[1].axhline(values.mean(), color=color, ls="--", lw=0.7)
    axes[0].set_xlim(left=0)
    axes[0].set_xlabel("Time (ns)")
    axes[0].set_ylabel(f"{metric_name} ({unit})")
    axes[1].set_xlim(left=0)
    axes[1].set_xlabel("Probability density")
    md_style.panel_label(axes[0], "a")
    md_style.panel_label(axes[1], "b", "dashed: mean")
    md_style.system_legend(fig, labels[: len(files)], colors)
    return fig, {
        "metric": metric_name,
        "unit": unit,
        "smoothing": "centered moving average",
        "smoothing_window_frames": sorted(set(windows)),
        "density": "Gaussian kernel density estimate (Scott bandwidth)",
    }
