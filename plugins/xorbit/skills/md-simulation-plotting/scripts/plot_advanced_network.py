"""C-alpha contact frequency and dynamic cross-correlation matrices."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np

import md_style


def read_matrix_csv(filepath):
    """Read a comma- or space-separated square matrix."""
    with open(filepath, encoding="utf-8") as handle:
        first = handle.readline()
    matrix = np.loadtxt(filepath, delimiter="," if "," in first else None, comments="#")
    matrix = np.atleast_2d(matrix)
    if matrix.shape[0] != matrix.shape[1]:
        raise ValueError(f"{filepath} is not a square matrix.")
    return matrix


def plot_network(contacts, dccms, labels, xlabel="Residue position", ylabel="Residue position"):
    """Contact maps on the top row (or left), DCCM below (or right)."""
    md_style.set_style()
    systems = len(contacts)
    contact = [read_matrix_csv(path) for path in contacts]
    dccm = [read_matrix_csv(path) for path in dccms]
    if systems == 1:
        fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.1), layout="constrained")
        grid = [[axes[0]], [axes[1]]]
    else:
        fig, axes = plt.subplots(2, 2, figsize=(7.0, 6.0), layout="constrained")
        grid = [list(axes[0]), list(axes[1])]

    letters = iter("abcd")
    rows = [
        (grid[0], contact, "Blues", 0, 1, "Contact frequency"),
        (grid[1], dccm, "RdBu_r", -1, 1, "Cross-correlation"),
    ]
    for row_axes, matrices, cmap, low, high, title in rows:
        image = None
        for ax, matrix, label in zip(row_axes, matrices, labels):
            size = matrix.shape[0]
            image = ax.imshow(
                matrix, cmap=cmap, origin="lower", vmin=low, vmax=high,
                extent=[0.5, size + 0.5, 0.5, size + 0.5], interpolation="none",
            )
            ax.set_xlabel(xlabel)
            ax.set_ylabel(ylabel)
            md_style.panel_label(ax, next(letters), label if systems > 1 else "")
        colorbar = fig.colorbar(image, ax=row_axes, shrink=0.85, pad=0.02)
        colorbar.set_label(title)
        colorbar.outline.set_linewidth(0.5)
    return fig, {"contact_scale": [0, 1], "dccm_scale": [-1, 1]}
