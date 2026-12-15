"""Secondary structure per residue over time."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.patches import Patch

import md_style
import parser_gmx

_DSSP_STATES = {
    "~": ("#F2F2F2", "Coil"),
    "H": ("#D73027", "Alpha helix"),
    "B": ("#4575B4", "Beta bridge"),
    "E": ("#74ADD1", "Beta strand"),
    "G": ("#F46D43", "3-10 helix"),
    "I": ("#A50026", "Pi helix"),
    "T": ("#FDAE61", "Turn"),
    "S": ("#ABDDA4", "Bend"),
    # DSSP 4 / `gmx dssp` additions: polyproline II and chain breaks.
    "P": ("#8073AC", "PPII helix"),
    "=": ("#FFFFFF", "Chain break"),
}


def read_dssp(path, time_axis=None):
    """Read legacy XPM or the GROMACS 2023+ one-character-per-residue DAT.

    Returns the state matrix with one row per residue (row 0 is the first
    residue) and one column per frame, the state colors and names, the frame
    times, the residue numbers and the x-axis label. A DAT file holds no
    times; pass the analysis manifest's `trajectory` record as `time_axis` to
    get nanoseconds instead of frame numbers.
    """
    if str(path).endswith(".xpm"):
        matrix, cmap, time, residues = parser_gmx.read_xpm(path)
        # XPM rows run from the highest y value down; put the first residue in row 0.
        return np.flipud(matrix), cmap, time, residues, "Time (ps)"
    with open(path, encoding="utf-8") as handle:
        rows = [line.strip() for line in handle if line.strip()]
    if not rows or len({len(row) for row in rows}) != 1:
        raise ValueError("DSSP DAT must contain equal-length nonempty state rows.")
    unknown = sorted(set("".join(rows)) - set(_DSSP_STATES))
    if unknown:
        raise ValueError(f"Unsupported DSSP state symbols: {''.join(unknown)}")
    codes = {state: index for index, state in enumerate(_DSSP_STATES)}
    matrix = np.array([[codes[state] for state in row] for row in rows], dtype=int).T
    cmap = {index: _DSSP_STATES[state] for index, state in enumerate(_DSSP_STATES)}
    residues = np.arange(1, len(rows[0]) + 1)
    if time_axis and time_axis.get("frames") == len(rows):
        time = time_axis["start_ns"] + np.arange(len(rows)) * time_axis["step_ns"]
        return matrix, cmap, time, residues, "Time (ns)"
    return matrix, cmap, np.arange(len(rows)), residues, "Frame"


def plot_dssp(files, labels, time_axes=None):
    """One stacked panel per system; `files` holds one or two DSSP files."""
    md_style.set_style()
    time_axes = time_axes or [None] * len(files)
    data = [read_dssp(path, axis) for path, axis in zip(files, time_axes)]
    states = data[0][1]
    for _, cmap, *_ in data[1:]:
        if cmap != states:
            raise ValueError("The two DSSP files use different state tables; plot them separately.")
    colors = [states[index][0] for index in range(len(states))]
    cmap = ListedColormap(colors)
    norm = BoundaryNorm(np.arange(-0.5, len(states) + 0.5, 1), cmap.N)

    fig, axes = plt.subplots(
        len(data), 1, figsize=(7.0, 1.9 * len(data) + 0.3), layout="constrained", squeeze=False
    )
    present = set()
    for index, (ax, (matrix, _, time, residues, x_label), label) in enumerate(zip(axes[:, 0], data, labels)):
        present |= set(np.unique(matrix).tolist())
        ax.imshow(
            matrix,
            aspect="auto",
            cmap=cmap,
            norm=norm,
            origin="lower",
            extent=[time.min(), time.max(), residues.min() - 0.5, residues.max() + 0.5],
            interpolation="none",
        )
        ax.set_ylabel("Residue position")
        ax.set_xlabel(x_label)
        md_style.panel_label(ax, "ab"[index] if len(data) > 1 else "", label)
    handles = [
        Patch(facecolor=states[index][0], edgecolor=md_style.StyleConfig.GRAY_LIGHT, lw=0.4, label=states[index][1])
        for index in sorted(present)
    ]
    fig.legend(handles=handles, loc="outside right center", handlelength=1.0, handleheight=1.0)
    x_labels = sorted({item[4] for item in data})
    return fig, {"states_shown": [states[index][1] for index in sorted(present)], "x_axis": x_labels}
