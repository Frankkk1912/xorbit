"""Readers for GROMACS output files, and the smoothing every time series uses."""

from __future__ import annotations

import re
import sys
from dataclasses import dataclass, field

import numpy as np


@dataclass
class Series:
    """One XVG file: the x column, the data columns and what the header says."""

    x: np.ndarray
    columns: list[np.ndarray]
    x_label: str = ""
    y_label: str = ""
    legends: list[str] = field(default_factory=list)
    path: str = ""

    def time_ns(self) -> np.ndarray:
        """The x column as nanoseconds, from the unit the header states."""
        label = self.x_label.lower()
        if "(ns)" in label:
            return self.x
        if "(ps)" in label:
            return self.x / 1000.0
        if "(fs)" in label:
            return self.x / 1.0e6
        if "(us)" in label or "(\\8m\\4s)" in label:
            return self.x * 1000.0
        print(
            f"Warning: {self.path} states no time unit; assuming ps, the GROMACS default.",
            file=sys.stderr,
        )
        return self.x / 1000.0


def read_series(filepath, sort: bool = False) -> Series:
    """Read an XVG file together with its axis labels and legends."""
    rows = []
    x_label = y_label = ""
    legends: list[str] = []
    with open(filepath, encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            if line.startswith("@"):
                match = re.match(r'@\s*(xaxis|yaxis)\s+label\s+"(.*)"', line)
                if match:
                    if match.group(1) == "xaxis":
                        x_label = match.group(2)
                    else:
                        y_label = match.group(2)
                match = re.match(r'@\s*s\d+\s+legend\s+"(.*)"', line)
                if match:
                    legends.append(match.group(1))
                continue
            values = line.split()
            if values:
                rows.append([float(value) for value in values])
    if not rows:
        raise ValueError(f"No data rows in {filepath}")
    width = min(len(row) for row in rows)
    array = np.array([row[:width] for row in rows], dtype=float)
    if sort:
        array = array[array[:, 0].argsort(kind="stable")]
    return Series(
        x=array[:, 0],
        columns=[array[:, index] for index in range(1, width)],
        x_label=x_label,
        y_label=y_label,
        legends=legends,
        path=str(filepath),
    )


def read_xvg(filepath, cols=None):
    """Plain column access to an XVG file, in file order."""
    series = read_series(filepath)
    array = np.column_stack([series.x, *series.columns])
    if cols is not None:
        return [array[:, column] for column in cols]
    return array


def smoothing_window(points: int, requested: int | None = None) -> int:
    """An odd window of about 2% of the series, or the one that was asked for."""
    window = requested if requested else max(1, points // 50)
    window = max(1, min(int(window), points))
    return window if window % 2 else max(1, window - 1)


def rolling_mean(x, y, window: int):
    """Centered moving average: each value sits at the middle of its window."""
    window = smoothing_window(len(y), window)
    if window <= 1:
        return np.asarray(x), np.asarray(y)
    smooth = np.convolve(y, np.ones(window) / window, mode="valid")
    start = (window - 1) // 2
    return np.asarray(x)[start : start + len(smooth)], smooth


def window_stats(t, y, start_ns: float | None):
    """Mean and standard deviation from ``start_ns`` to the end of the run."""
    t = np.asarray(t)
    y = np.asarray(y)
    if start_ns is None:
        return float(y.mean()), float(y.std()), "whole run"
    mask = t >= start_ns
    if not mask.any():
        raise ValueError(
            f"--eq-start-ns {start_ns:g} is at or beyond the end of the run ({t.max():g} ns); "
            "there is nothing left to average."
        )
    return float(y[mask].mean()), float(y[mask].std()), f"{start_ns:g}-{t.max():g} ns"


def read_xpm(filepath):
    """Parse a GROMACS .xpm matrix (for example from the legacy do_dssp).

    Returns the integer matrix, a mapping of integer to (color, label), and
    the x and y axis values.
    """
    with open(filepath, encoding="utf-8") as handle:
        lines = handle.readlines()

    width = height = num_colors = chars_per_pixel = 0
    color_map = {}
    char_to_int = {}
    matrix_lines = []
    in_data = False
    x_axis = []
    y_axis = []

    for line in lines:
        if line.startswith("/* x-axis:"):
            x_axis.extend(float(value) for value in line.split("/* x-axis:")[1].replace("*/", "").split())
            continue
        if line.startswith("/* y-axis:"):
            y_axis.extend(float(value) for value in line.split("/* y-axis:")[1].replace("*/", "").split())
            continue
        if line.startswith("static char"):
            in_data = True
            continue
        if in_data and line.startswith('"'):
            content = line.strip().strip(",;")[1:-1]
            if width == 0:
                parts = content.split()
                if len(parts) >= 4:
                    width, height, num_colors, chars_per_pixel = (int(part) for part in parts[:4])
                continue
            if len(color_map) < num_colors:
                char_key = content[:chars_per_pixel]
                color_match = re.search(r"c\s+(#[0-9a-fA-F]+|\w+)", content)
                label_match = re.search(r'/\*\s*"(.+?)"\s*\*/', line)
                index = len(color_map)
                color_map[index] = (
                    color_match.group(1) if color_match else "#FFFFFF",
                    label_match.group(1) if label_match else f"Category_{index}",
                )
                char_to_int[char_key] = index
                continue
            matrix_lines.append(content)

    matrix = np.zeros((height, width), dtype=int)
    for row_index, row in enumerate(matrix_lines[:height]):
        chunks = [row[k : k + chars_per_pixel] for k in range(0, len(row), chars_per_pixel)]
        for column_index, chunk in enumerate(chunks[:width]):
            matrix[row_index, column_index] = char_to_int.get(chunk, 0)

    if not x_axis:
        x_axis = np.arange(width)
    if not y_axis:
        y_axis = np.arange(height)
    return matrix, color_map, np.array(x_axis), np.array(y_axis)
