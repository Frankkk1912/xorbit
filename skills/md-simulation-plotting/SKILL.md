---
name: md-simulation-plotting
description: Draws the standard MD figures from the output of md-trajectory-analysis: QC panels (RMSD, RMSF, Rg, SASA), hydrogen bonds, secondary structure, ligand stability, free-energy landscape, contact and cross-correlation maps, one distance or angle, g(r). Each figure carries a fingerprint of the data it was drawn from, plus a figure manifest beside it, and `verify` checks both.
---

# MD simulation plotting (`md-simulation-plotting`)

## Overview

This skill turns an analysis folder into figures that a journal will take, and
that someone else can trace. Every figure is saved with a fingerprint of its
input data inside the file (rule `xorbit-fp-1`) and a
`<prefix>_figure_manifest.json` beside it listing every input with its SHA256,
every setting used, and the SHA256 of every file written. Input files are
checked against `analysis_manifest.json` as they are read: a data file edited
after the analysis ran stops the figure instead of ending up in a paper.

---

## 1. Basic figures

```bash
uv run /path/to/skills/md-simulation-plotting/scripts/md_plot_cli.py basic \
    --sys1-dir analysis_out/ --sys1-label "Apo WT" --output final_report
```

Two systems side by side:

```bash
uv run .../md_plot_cli.py basic \
    --sys1-dir wt_analysis/ --sys2-dir mutant_analysis/ \
    --sys1-label "WT" --sys2-label "L99A" --output final_compare
```

It writes what the folder holds:

- `*_qc_4panel` — backbone RMSD, C-alpha RMSF, radius of gyration, SASA
- `*_hbonds` — hydrogen bonds, labelled with the groups the analysis used
- `*_dssp` — secondary structure per residue over time, residue 1 at the
  bottom, in nanoseconds when the analysis manifest is beside the data
- `*_ligand` — ligand RMSD, protein–ligand distance, contacts, hydrogen bonds
  (only when the analysis was run with `--ligand-resname`)

Options:

- `--eq-start-ns` leaves the time before it out of the reported mean ± SD. By
  default the whole run is used and the panel says "whole run"; a value past
  the end of the run is an error, not a silent fallback.
- `--smooth-frames` sets the moving-average window. The default is about 2% of
  the series; the average is centered, so the smoothed line sits over the data
  it describes.
- `--rmsd-ylabel`, `--rmsf-ylabel`, `--rmsf-xlabel` for nucleic acids or other
  systems where "backbone" means something else.

## 2. Advanced figures

```bash
uv run .../md_plot_cli.py advanced-fel --sys1-pca fel_out/pca_2dproj.xvg --output fel
uv run .../md_plot_cli.py advanced-network \
    --sys1-contact network_out/contact.csv --sys1-dccm network_out/dccm.csv --output network
uv run .../md_plot_cli.py advanced-geometry \
    --sys1-dist custom_dist.xvg --metric-name "Active-site distance" --unit nm --output geometry
uv run .../md_plot_cli.py advanced-rdf --sys1-rdf rdf.xvg --target-name "Water" --output rdf
```

- `advanced-fel` takes the temperature from `analysis_fel_manifest.json` beside
  the projection — the thermostat temperature of the run. There is no default
  temperature: pass `--temp` only when no manifest is available, and then pass
  the run's own value. `--max-level` sets the top of the color scale.
- Time axes follow the unit the XVG header states, so a file in picoseconds is
  plotted in nanoseconds correctly, and short runs are not forced through a
  fixed smoothing window.

## 3. The convergence figure

```bash
uv run .../md_plot_cli.py convergence \
    --report convergence_out/convergence_report.json --output convergence
```

One panel per series the report judged, each showing the three things the
verdict rests on: the window averaged (the discarded equilibration is shaded),
the block means as a step line, and the fitted drift as a dotted line. The
note on the right carries the effective sample count and the verdict, in red
when the series is still changing. When the report measured the cosine content
of the principal components, a last panel shows it against the 0.5 limit.

The figure hashes both the report and every series file behind it, so `verify`
notices a data file edited after the figure was drawn.

## 4. Formats, fingerprint and verification

- `--formats` takes any of `pdf,svg,png,tiff`. The default is `pdf,svg,png`;
  the 600 dpi TIFF some journals ask for is written only when requested,
  because it is tens of megabytes.
- `--stamp` prints the first 12 characters of the data fingerprint in the
  corner of the figure, for a figure that will travel on its own.
- Text stays text in PDF and SVG, so the figure can be edited in Illustrator
  or Inkscape without the type turning into outlines.

```bash
uv run .../md_plot_cli.py verify --figure final_report_qc_4panel.png
```

`verify` reads the fingerprint inside the figure, compares it with the figure
manifest, and re-hashes every data file and analysis manifest the figure was
drawn from. It exits non-zero and names what changed.

## 4. Styling

`--style-config` takes a flat JSON file of overrides, checked against the
known keys (an unknown key is an error, not a silent no-op):

```json
{
  "sys1_color": "#1F77B4",
  "sys2_color": "#FF7F0E",
  "font_sans_serif": ["Arial", "Liberation Sans", "DejaVu Sans"]
}
```

Figures use journal-sized type (7–8 pt), open axes, one legend per figure
placed outside the panels, and a two-color scheme that stays readable in
grayscale and for the common forms of color blindness.
