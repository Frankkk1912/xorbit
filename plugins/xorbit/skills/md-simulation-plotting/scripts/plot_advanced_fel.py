"""Free-energy landscape from the projection on two principal components."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import gaussian_filter

import md_style
import parser_gmx

K_B = 0.0019872041  # kcal / (mol K)


def landscape(pc1, pc2, temperature, bins=None, extent=None):
    """-kT ln P on a grid sized to the number of frames, lightly smoothed.

    A histogram with more cells than the trajectory has frames is mostly
    empty; here the grid follows the sample size (about sqrt(n)/1.5 bins per
    axis, between 20 and 80) and counts are smoothed over one cell before the
    logarithm. Cells that stay essentially unsampled are left blank.
    """
    points = len(pc1)
    bins = bins or int(np.clip(np.sqrt(points) / 1.5, 20, 80))
    histogram, x_edges, y_edges = np.histogram2d(pc1, pc2, bins=bins, range=extent)
    density = gaussian_filter(histogram.T, sigma=1.0, mode="constant")
    density[density < 0.05] = np.nan
    energy = -K_B * temperature * np.log(density / np.nansum(density))
    energy -= np.nanmin(energy)
    x = (x_edges[:-1] + x_edges[1:]) / 2
    y = (y_edges[:-1] + y_edges[1:]) / 2
    return x, y, energy, bins


def plot_fel(files, labels, temperature, variance=None, max_level=None):
    """One panel per system on shared axes and one shared color scale."""
    md_style.set_style()
    projections = [parser_gmx.read_xvg(path, [0, 1]) for path in files]
    low = [min(p[axis].min() for p in projections) for axis in (0, 1)]
    high = [max(p[axis].max() for p in projections) for axis in (0, 1)]
    pad = [(high[axis] - low[axis]) * 0.08 for axis in (0, 1)]
    extent = [[low[0] - pad[0], high[0] + pad[0]], [low[1] - pad[1], high[1] + pad[1]]]
    surfaces = [landscape(p[0], p[1], temperature, extent=extent) for p in projections]
    if max_level is None:
        top = max(float(np.nanmax(surface[2])) for surface in surfaces)
        max_level = float(np.clip(np.ceil(top), 2, 6))
    fill_levels = np.linspace(0, max_level, 41)
    line_levels = np.arange(1, max_level, 1.0)

    fig, axes = plt.subplots(
        1, len(files), figsize=(3.3 * len(files) + 0.6, 3.1), layout="constrained", squeeze=False,
        sharex=True, sharey=True,
    )
    filled = None
    for index, (ax, (x, y, energy, _), label) in enumerate(zip(axes[0], surfaces, labels)):
        shown = np.minimum(energy, max_level)
        filled = ax.contourf(x, y, shown, levels=fill_levels, cmap="viridis")
        ax.contour(x, y, shown, levels=line_levels, colors="white", alpha=0.55, linewidths=0.4)
        minimum = np.unravel_index(np.nanargmin(energy), energy.shape)
        ax.plot(x[minimum[1]], y[minimum[0]], marker="o", ms=3.5, mfc="white", mec="black", mew=0.6)
        fraction = variance[index] if variance and index < len(variance) and variance[index] else None
        ax.set_xlabel(f"PC1 (nm){f', {fraction[0]:.0%} of variance' if fraction else ''}")
        if index == 0:
            ax.set_ylabel(f"PC2 (nm){f', {fraction[1]:.0%}' if fraction and len(fraction) > 1 else ''}")
        md_style.panel_label(ax, "ab"[index] if len(files) > 1 else "", label)
    colorbar = fig.colorbar(filled, ax=axes[0].tolist(), shrink=0.85, pad=0.02, ticks=np.arange(0, max_level + 0.5, 1.0))
    colorbar.set_label(f"Free energy (kcal/mol), T = {temperature:g} K")
    colorbar.outline.set_linewidth(0.5)
    return fig, {
        "temperature_k": temperature,
        "bins_per_axis": [surface[3] for surface in surfaces],
        "smoothing": "Gaussian, sigma 1 cell, applied to counts",
        "max_level_kcal_mol": max_level,
        "frames": [len(p[0]) for p in projections],
    }
