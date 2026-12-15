"""One look for every XORBIT figure, and one way to save them."""

from __future__ import annotations

import json
import os
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt

import figure_provenance

DEFAULT_FORMATS = ("pdf", "svg", "png")
KNOWN_FORMATS = ("pdf", "svg", "png", "tiff")


class StyleConfig:
    SYS1_COLOR = "#3B7DD8"  # system 1 (for example wild type or apo)
    SYS2_COLOR = "#E0563F"  # system 2 (for example mutant or holo)
    GRAY_LIGHT = "#CFCFCF"  # grids, excluded time windows
    GRAY_DARK = "#5A5A5A"  # annotations and secondary labels
    FONT_FAMILY = "sans-serif"
    FONT_SANS_SERIF = ["Arial", "Helvetica", "Liberation Sans", "Arimo", "DejaVu Sans"]


def load_style_config(config_path):
    """Override colors or fonts from a flat JSON file, for example
    ``{"sys1_color": "#1F77B4", "font_sans_serif": ["Inter"]}``."""
    if not config_path or not os.path.exists(config_path):
        raise FileNotFoundError(f"Style config does not exist: {config_path}")
    with open(config_path, encoding="utf-8") as handle:
        custom = json.load(handle)
    unknown = [key for key in custom if not hasattr(StyleConfig, key.upper())]
    if unknown:
        raise ValueError(f"Unknown style keys: {', '.join(sorted(unknown))}")
    for key, value in custom.items():
        setattr(StyleConfig, key.upper(), value)


# Conda-installed fonts (for example in the XORBIT image) do not always reach
# matplotlib's own list; these are the folders worth looking in before giving up
# and falling back to DejaVu Sans, which has different metrics from Arial.
FONT_DIRECTORIES = ("$CONDA_PREFIX/fonts", "/opt/conda/fonts", "/usr/share/fonts")


def register_fonts(directories=FONT_DIRECTORIES) -> list[str]:
    """Add the fonts in those folders to matplotlib; return the names it gained."""
    from matplotlib import font_manager

    known = {font.name for font in font_manager.fontManager.ttflist}
    added: list[str] = []
    for directory in directories:
        folder = Path(os.path.expandvars(directory)).expanduser()
        if "$" in str(folder) or not folder.is_dir():
            continue
        for path in sorted(folder.rglob("*.tt[fc]")):
            try:
                name = font_manager.FontProperties(fname=str(path)).get_name()
            except (OSError, RuntimeError, ValueError):
                continue
            if name in known:
                continue
            try:
                font_manager.fontManager.addfont(str(path))
            except (OSError, RuntimeError, ValueError):
                continue
            known.add(name)
            added.append(name)
    return added


def set_style():
    """Journal-sized type (7-8 pt), thin open axes, editable vector text."""
    register_fonts()
    mpl.rcParams.update(
        {
            "font.family": StyleConfig.FONT_FAMILY,
            "font.sans-serif": StyleConfig.FONT_SANS_SERIF,
            "font.size": 8,
            "axes.titlesize": 8,
            "axes.labelsize": 8,
            "xtick.labelsize": 7,
            "ytick.labelsize": 7,
            "legend.fontsize": 7,
            "legend.title_fontsize": 7,
            "lines.linewidth": 1.1,
            "lines.markersize": 4,
            "axes.linewidth": 0.6,
            "axes.grid": False,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.titlepad": 4,
            "xtick.direction": "out",
            "ytick.direction": "out",
            "xtick.major.width": 0.6,
            "ytick.major.width": 0.6,
            "xtick.major.size": 3,
            "ytick.major.size": 3,
            "legend.frameon": False,
            "svg.fonttype": "none",  # text stays text in SVG
            "pdf.fonttype": 42,  # text stays text in PDF
            "savefig.dpi": 300,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "mathtext.default": "regular",
        }
    )


def panel_label(ax, letter: str, note: str = "") -> None:
    """A bold panel letter on the left and, if given, a quiet note on the right."""
    ax.set_title(letter, loc="left", fontweight="bold", fontsize=9)
    if note:
        ax.set_title(note, loc="right", fontsize=6.5, color=StyleConfig.GRAY_DARK)


def system_legend(fig, labels: list[str], colors: list[str]) -> None:
    """One legend for the whole figure, above the panels, so it never covers data."""
    from matplotlib.lines import Line2D

    handles = [Line2D([0], [0], color=color, lw=1.4, label=label) for label, color in zip(labels, colors)]
    fig.legend(handles=handles, loc="outside upper center", ncols=len(handles), handlelength=1.6)


def parse_formats(text: str | None) -> tuple[str, ...]:
    if not text:
        return DEFAULT_FORMATS
    names = [part.strip().lower() for part in text.split(",") if part.strip()]
    formats = tuple(dict.fromkeys("tiff" if name == "tif" else name for name in names))
    unknown = [item for item in formats if item not in KNOWN_FORMATS]
    if unknown or not formats:
        raise ValueError(f"--formats accepts {', '.join(KNOWN_FORMATS)} (got {text!r}).")
    return formats


def save_figure(fig, prefix: str, record: dict, formats=DEFAULT_FORMATS, stamp: bool = False) -> list[Path]:
    """Save one figure in every requested format with its provenance inside."""
    if stamp:
        fig.text(
            0.995,
            0.004,
            f"{figure_provenance.RULE}:{record['data_sha256'][:12]}",
            ha="right",
            va="bottom",
            fontsize=4.5,
            color=StyleConfig.GRAY_DARK,
        )
    written = []
    for suffix in formats:
        path = Path(f"{prefix}.{suffix}").expanduser()
        options = figure_provenance.savefig_options(record, suffix)
        fig.savefig(path, dpi=600 if suffix == "tiff" else 300, **options)
        written.append(path.resolve())
    plt.close(fig)
    return written
