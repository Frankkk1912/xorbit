"""Radial distribution function g(r)."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np

import md_style
import parser_gmx


def plot_rdf(files, labels, target_name="Target"):
    md_style.set_style()
    colors = [md_style.StyleConfig.SYS1_COLOR, md_style.StyleConfig.SYS2_COLOR][: len(files)]
    fig, ax = plt.subplots(figsize=(3.5, 2.6), layout="constrained")
    peaks = []
    reach = 0.0
    for path, color in zip(files, colors):
        r, g = parser_gmx.read_xvg(path, [0, 1])
        ax.plot(r, g, color=color, lw=1.1)
        first_third = g[: max(1, len(g) // 3)]
        peak = float(r[int(np.argmax(first_third))])
        peaks.append(peak)
        ax.axvline(peak, color=color, ls=":", lw=0.7)
        reach = max(reach, float(r.max()))
    ax.axhline(1.0, color=md_style.StyleConfig.GRAY_LIGHT, lw=0.6, zorder=0)
    ax.set_xlim(0, reach)
    ax.set_ylim(bottom=0)
    ax.set_xlabel("Distance r (nm)")
    ax.set_ylabel("g(r)")
    md_style.panel_label(ax, "", f"{target_name}; dotted: first peak")
    md_style.system_legend(fig, labels[: len(files)], colors)
    return fig, {"target": target_name, "first_peak_nm": peaks}
