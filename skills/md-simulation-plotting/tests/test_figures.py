import hashlib
import json
import sys
import tempfile
import unittest
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import numpy as np  # noqa: E402

SCRIPTS = Path(__file__).parents[1] / "scripts"
sys.path.insert(0, str(SCRIPTS))

import figure_provenance  # noqa: E402
import md_plot_cli  # noqa: E402
import md_style  # noqa: E402
import parser_gmx  # noqa: E402
import plot_basic_dssp  # noqa: E402
from plot_advanced_fel import landscape  # noqa: E402


def write_series(path: Path, unit: str, points: int = 40, scale: float = 1.0) -> Path:
    step = 0.05 if unit == "ns" else 50.0
    rows = "\n".join(f"{index * step:g} {scale * (1 + 0.1 * np.sin(index)):.4f}" for index in range(points))
    path.write_text(f'@ xaxis label "Time ({unit})"\n{rows}\n', encoding="utf-8")
    return path


def analysis_folder(root: Path, name: str = "analysis", ligand: bool = True, points: int = 40) -> Path:
    """A folder shaped like the output of `md-analyze basic`, manifest included."""
    folder = root / name
    folder.mkdir()
    files = {"rmsd": ("rmsd.xvg", "ns"), "rg": ("rg.xvg", "ps"), "sasa": ("sasa.xvg", "ps"),
             "hbonds_protein": ("hbonds_protein.xvg", "ps")}
    if ligand:
        files.update({"ligand_rmsd": ("ligand_rmsd.xvg", "ns"), "ligand_mindist": ("ligand_mindist.xvg", "ns"),
                      "ligand_contacts": ("ligand_contacts.xvg", "ns"),
                      "hbonds_protein_ligand": ("hbonds_protein_ligand.xvg", "ps")})
    for file_name, unit in files.values():
        write_series(folder / file_name, unit, points)
    (folder / "rmsf.xvg").write_text(
        '@ xaxis label "Residue"\n' + "\n".join(f"{index} {0.05 + 0.01 * index:.3f}" for index in range(1, 9)) + "\n",
        encoding="utf-8",
    )
    (folder / "dssp.dat").write_text("~HHHHHE~\n" * points, encoding="utf-8")
    names = {key: value[0] for key, value in files.items()} | {"rmsf": "rmsf.xvg", "dssp": "dssp.dat"}
    manifest = {
        "artifact_type": "md_analysis_manifest",
        "analysis": "basic",
        "inputs": {"tpr": {"path": "/x/md.tpr", "sha256": "a" * 64}, "xtc": {"path": "/x/md.xtc", "sha256": "b" * 64}},
        "md_manifest": None,
        "trajectory": {"frames": points, "start_ns": 0.0, "end_ns": (points - 1) * 0.05, "step_ns": 0.05},
        "outputs": {
            key: {"path": file_name, "sha256": figure_provenance.sha256(folder / file_name)}
            for key, file_name in names.items()
        },
    }
    (folder / "analysis_manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
    return folder


class TimeAxisTests(unittest.TestCase):
    def test_time_is_converted_from_the_unit_the_file_states(self):
        with tempfile.TemporaryDirectory() as tmp:
            ps = parser_gmx.read_series(write_series(Path(tmp) / "ps.xvg", "ps"))
            ns = parser_gmx.read_series(write_series(Path(tmp) / "ns.xvg", "ns"))
        np.testing.assert_allclose(ps.time_ns(), ns.time_ns())
        self.assertAlmostEqual(float(ps.time_ns()[-1]), 39 * 0.05)

    def test_rows_stay_in_file_order(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "projection.xvg"
            path.write_text("0.5 1\n-0.2 2\n0.1 3\n", encoding="utf-8")
            x, y = parser_gmx.read_xvg(path, [0, 1])
        self.assertEqual(x.tolist(), [0.5, -0.2, 0.1])
        self.assertEqual(y.tolist(), [1.0, 2.0, 3.0])


class SmoothingTests(unittest.TestCase):
    def test_the_moving_average_is_centered(self):
        x = np.arange(21, dtype=float)
        smooth_x, smooth_y = parser_gmx.rolling_mean(x, x.copy(), 5)
        # The average of a straight line is the line itself, at the same x.
        np.testing.assert_allclose(smooth_x, smooth_y)
        self.assertEqual((smooth_x[0], smooth_x[-1]), (2.0, 18.0))

    def test_a_short_series_never_crashes(self):
        x = np.arange(4, dtype=float)
        smooth_x, smooth_y = parser_gmx.rolling_mean(x, x.copy(), 50)
        self.assertEqual(len(smooth_x), len(smooth_y))
        self.assertGreaterEqual(len(smooth_x), 1)
        self.assertEqual(parser_gmx.smoothing_window(4, 50) % 2, 1)

    def test_statistics_say_which_window_they_cover(self):
        t = np.linspace(0, 2, 21)
        y = np.where(t < 1, 10.0, 1.0)
        mean, _, text = parser_gmx.window_stats(t, y, None)
        self.assertEqual(text, "whole run")
        mean, std, text = parser_gmx.window_stats(t, y, 1.0)
        self.assertEqual((mean, std, text), (1.0, 0.0, "1-2 ns"))

    def test_an_equilibration_start_beyond_the_run_is_an_error(self):
        t = np.linspace(0, 2, 21)
        with self.assertRaises(ValueError) as caught:
            parser_gmx.window_stats(t, t, 20.0)
        self.assertIn("beyond the end of the run", str(caught.exception))


class DsspOrientationTests(unittest.TestCase):
    def test_the_first_residue_is_at_the_bottom_of_the_axis(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "dssp.dat"
            path.write_text("H~~~\nH~~~\nH~~~\n", encoding="utf-8")  # residue 1 is the helix
            axis = {"frames": 3, "start_ns": 0.0, "end_ns": 1.0, "step_ns": 0.5}
            matrix, _, time, residues, label = plot_basic_dssp.read_dssp(path, axis)
            self.assertEqual(label, "Time (ns)")
            self.assertEqual(time.tolist(), [0.0, 0.5, 1.0])
            self.assertTrue((matrix[0] == 1).all(), "row 0 must hold residue 1")
            fig, _ = plot_basic_dssp.plot_dssp([path], ["demo"], [axis])
        image = fig.axes[0].images[0]
        self.assertEqual(image.origin, "lower")
        self.assertEqual(list(image.get_extent()[2:]), [0.5, 4.5])


class LandscapeTests(unittest.TestCase):
    def test_the_grid_follows_the_number_of_frames(self):
        rng = np.random.default_rng(1)
        small = landscape(rng.normal(size=200), rng.normal(size=200), 310)
        large = landscape(rng.normal(size=40000), rng.normal(size=40000), 310)
        self.assertEqual(small[3], 20)
        self.assertEqual(large[3], 80)
        self.assertEqual(float(np.nanmin(small[2])), 0.0)


class FingerprintTests(unittest.TestCase):
    def test_the_rule_is_the_documented_one(self):
        hashes = {"sys1.rmsd": "a" * 64, "sys1.rg": "b" * 64}
        expected = hashlib.sha256(f"sys1.rg\t{'b' * 64}\nsys1.rmsd\t{'a' * 64}".encode()).hexdigest()
        self.assertEqual(figure_provenance.fingerprint(hashes), expected)
        self.assertEqual(figure_provenance.fingerprint(dict(reversed(list(hashes.items())))), expected)

    def test_a_file_edited_after_the_analysis_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = analysis_folder(Path(tmp))
            inputs = figure_provenance.Inputs()
            inputs.add("sys1.rmsd", folder / "rmsd.xvg")
            self.assertEqual(inputs.warnings, [])
            with (folder / "rg.xvg").open("a", encoding="utf-8") as handle:
                handle.write("99 99\n")
            with self.assertRaises(figure_provenance.ProvenanceError):
                inputs.add("sys1.rg", folder / "rg.xvg")

    def test_a_file_without_a_manifest_is_drawn_with_a_warning(self):
        with tempfile.TemporaryDirectory() as tmp:
            inputs = figure_provenance.Inputs()
            inputs.add("sys1.series", write_series(Path(tmp) / "distance.xvg", "ps"))
            self.assertEqual(len(inputs.warnings), 1)

    def test_formats(self):
        self.assertEqual(md_style.parse_formats(None), ("pdf", "svg", "png"))
        self.assertEqual(md_style.parse_formats("PNG, tif,png"), ("png", "tiff"))
        with self.assertRaises(ValueError):
            md_style.parse_formats("jpg")


class FontTests(unittest.TestCase):
    def test_fonts_in_a_folder_are_offered_to_matplotlib(self):
        from matplotlib import font_manager

        source = next(
            (Path(font.fname) for font in font_manager.fontManager.ttflist if font.fname.endswith(".ttf")),
            None,
        )
        if source is None:
            self.skipTest("no TrueType font to copy")
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp) / "fonts"
            folder.mkdir()
            (folder / source.name).write_bytes(source.read_bytes())
            # Already known, so nothing is added; the point is that it looks and does not raise.
            self.assertEqual(md_style.register_fonts([str(folder)]), [])
            self.assertEqual(md_style.register_fonts(["$NO_SUCH_VARIABLE/fonts", "/no/such/folder"]), [])


class CommandLineTests(unittest.TestCase):
    def run_cli(self, *arguments):
        return md_plot_cli.main([str(argument) for argument in arguments])

    def test_basic_writes_four_figures_that_trace_back_to_the_trajectory(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            folder = analysis_folder(root)
            prefix = root / "figures" / "demo"
            code = self.run_cli("basic", "--sys1-dir", folder, "--output", prefix, "--formats", "png,pdf,svg,tiff")
            self.assertEqual(code, 0)
            for kind in ("qc_4panel", "hbonds", "dssp", "ligand"):
                manifest = json.loads(Path(f"{prefix}_{kind}_figure_manifest.json").read_text(encoding="utf-8"))
                self.assertEqual(manifest["artifact_type"], "md_figure_manifest")
                self.assertEqual(manifest["analysis_manifests"][0]["trajectory"], {"tpr": "a" * 64, "xtc": "b" * 64})
                self.assertEqual(manifest["warnings"], [])
                for suffix in ("png", "pdf", "svg", "tiff"):
                    figure = Path(f"{prefix}_{kind}.{suffix}")
                    embedded = figure_provenance.read_embedded(figure)
                    self.assertEqual(embedded.get("data_sha256"), manifest["data_sha256"], figure.name)
                    self.assertTrue(figure_provenance.verify_figure(figure, None)["valid"], figure.name)
            self.assertEqual(self.run_cli("verify", "--figure", f"{prefix}_ligand.png"), 0)
            qc = json.loads(Path(f"{prefix}_qc_4panel_figure_manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(sorted(qc["inputs"]), ["sys1.rg", "sys1.rmsd", "sys1.rmsf", "sys1.sasa"])
            self.assertIsNone(qc["parameters"]["eq_start_ns"])
            # Editing a data file afterwards is noticed.
            with (folder / "rmsd.xvg").open("a", encoding="utf-8") as handle:
                handle.write("9 9\n")
            self.assertEqual(self.run_cli("verify", "--figure", f"{prefix}_qc_4panel.png"), 1)
            self.assertEqual(self.run_cli("verify", "--figure", f"{prefix}_hbonds.png"), 0)

    def test_default_formats_leave_out_the_tiff(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            folder = analysis_folder(root, ligand=False)
            self.assertEqual(self.run_cli("basic", "--sys1-dir", folder, "--output", root / "demo"), 0)
            written = sorted(path.suffix for path in root.glob("demo_qc_4panel.*"))
            self.assertEqual(written, [".pdf", ".png", ".svg"])
            self.assertFalse((root / "demo_ligand.png").exists())

    def test_two_systems_share_one_figure(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            first, second = analysis_folder(root, "wt"), analysis_folder(root, "mutant")
            code = self.run_cli(
                "basic", "--sys1-dir", first, "--sys2-dir", second, "--sys1-label", "WT", "--sys2-label", "L99A",
                "--eq-start-ns", "0.5", "--output", root / "pair", "--formats", "png",
            )
            self.assertEqual(code, 0)
            manifest = json.loads((root / "pair_qc_4panel_figure_manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(manifest["labels"], {"sys1": "WT", "sys2": "L99A"})
            self.assertEqual(len(manifest["inputs"]), 8)
            self.assertEqual(manifest["parameters"]["eq_start_ns"], 0.5)

    def test_an_equilibration_start_beyond_the_run_fails_instead_of_falling_back(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            folder = analysis_folder(root)
            code = self.run_cli("basic", "--sys1-dir", folder, "--eq-start-ns", "20", "--output", root / "demo")
            self.assertEqual(code, 2)
            self.assertEqual(list(root.glob("demo*")), [])

    def test_geometry_handles_a_short_series_in_picoseconds(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            series = write_series(root / "distance.xvg", "ps", points=12)
            code = self.run_cli("advanced-geometry", "--sys1-dist", series, "--output", root / "geom", "--formats", "png")
            self.assertEqual(code, 0)
            manifest = json.loads((root / "geom_figure_manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(len(manifest["warnings"]), 1)

    def test_geometry_time_axis_is_in_nanoseconds(self):
        from plot_advanced_geometry import plot_geometry

        with tempfile.TemporaryDirectory() as tmp:
            series = write_series(Path(tmp) / "distance.xvg", "ps", points=40)
            fig, _ = plot_geometry([series], ["demo"])
        longest = max(float(line.get_xdata().max()) for line in fig.axes[0].lines)
        self.assertAlmostEqual(longest, 39 * 0.05)

    def test_the_landscape_has_no_default_temperature(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            rng = np.random.default_rng(3)
            projection = root / "pca_2dproj.xvg"
            np.savetxt(projection, rng.normal(size=(300, 2)))
            self.assertEqual(self.run_cli("advanced-fel", "--sys1-pca", projection, "--output", root / "fel"), 2)
            self.assertEqual(list(root.glob("fel*")), [])
            manifest = {
                "artifact_type": "md_analysis_manifest", "analysis": "advanced-fel", "inputs": {},
                "temperature_k": 310.0, "variance_fractions": [0.4, 0.2],
                "outputs": {"pca_projection": {"path": projection.name, "sha256": figure_provenance.sha256(projection)}},
            }
            (root / "analysis_fel_manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
            code = self.run_cli("advanced-fel", "--sys1-pca", projection, "--output", root / "fel", "--formats", "png")
            self.assertEqual(code, 0)
            record = json.loads((root / "fel_figure_manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(record["parameters"]["temperature_k"], 310.0)
            self.assertEqual(record["parameters"]["temperature_source"], "analysis_fel_manifest.json")

    def test_network_and_rdf_are_drawn(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            rng = np.random.default_rng(5)
            matrix = rng.uniform(-1, 1, size=(12, 12))
            np.savetxt(root / "dccm.csv", (matrix + matrix.T) / 2, delimiter=",")
            np.savetxt(root / "contact.csv", np.abs(matrix), delimiter=",")
            code = self.run_cli(
                "advanced-network", "--sys1-contact", root / "contact.csv", "--sys1-dccm", root / "dccm.csv",
                "--output", root / "net", "--formats", "png",
            )
            self.assertEqual(code, 0)
            r = np.linspace(0, 2, 100)
            np.savetxt(root / "rdf.xvg", np.column_stack([r, 1 - np.exp(-3 * r)]))
            code = self.run_cli("advanced-rdf", "--sys1-rdf", root / "rdf.xvg", "--output", root / "rdf", "--formats", "png")
            self.assertEqual(code, 0)

    def test_style_overrides_are_flat_and_checked(self):
        with tempfile.TemporaryDirectory() as tmp:
            good = Path(tmp) / "style.json"
            good.write_text(json.dumps({"sys1_color": "#112233"}), encoding="utf-8")
            original = md_style.StyleConfig.SYS1_COLOR
            try:
                md_style.load_style_config(str(good))
                self.assertEqual(md_style.StyleConfig.SYS1_COLOR, "#112233")
            finally:
                md_style.StyleConfig.SYS1_COLOR = original
            bad = Path(tmp) / "bad.json"
            bad.write_text(json.dumps({"colors": {"sys1": "#112233"}}), encoding="utf-8")
            with self.assertRaises(ValueError):
                md_style.load_style_config(str(bad))


if __name__ == "__main__":
    unittest.main()


def convergence_report(root: Path, series: dict[str, Path], verdict: str = "not_converged") -> Path:
    """A report shaped like the output of `md-analyze convergence`."""
    records = {}
    for name, path in series.items():
        values = [float(line.split()[1]) for line in path.read_text().splitlines() if not line.startswith("@")]
        records[name] = {
            "describes": name,
            "source": {"path": str(path), "sha256": figure_provenance.sha256(path)},
            "window": {"start_ns": 0.0, "end_ns": 1.95, "frames": len(values), "step_ns": 0.05},
            "mean": sum(values) / len(values),
            "sd": 0.1,
            "drift": {"slope_per_ns": 0.01, "change_in_sd": 1.4},
            "blocks": {"blocks": 5, "frames_per_block": len(values) // 5,
                       "block_means": [1.0, 1.1, 1.2, 1.3, 1.4], "within_block_sd": 0.05,
                       "spread_over_within_block_sd": 8.0},
            "sampling": {"effective_samples": 12.0, "statistical_inefficiency": 3.3},
            "halves": {"difference_in_standard_errors": 1.0},
            "verdict": verdict,
            "statement": "test statement",
        }
    report = {
        "schema_version": "1.0",
        "artifact_type": "md_convergence_report",
        "parameters": {"equilibration_ns": 0.0, "blocks": 5},
        "trajectories": [{"replicate": 1, "series": records}],
        "principal_components": {
            "limit": 0.5,
            "components": {"pc1": {"cosine_content": 0.82, "diffusive": True},
                           "pc2": {"cosine_content": 0.04, "diffusive": False}},
            "statement": "test",
        },
        "replicate_agreement": {"replicates": 1, "statement": "One trajectory."},
        "warnings": [],
    }
    path = root / "convergence_report.json"
    path.write_text(json.dumps(report), encoding="utf-8")
    return path


class ConvergenceFigureTests(unittest.TestCase):
    def run_cli(self, *arguments):
        return md_plot_cli.main([str(argument) for argument in arguments])

    def test_the_figure_is_bound_to_every_series_it_judged(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            series = {
                "rmsd": write_series(root / "rmsd.xvg", "ns"),
                "rg": write_series(root / "rg.xvg", "ps", scale=1.2),
            }
            report = convergence_report(root, series)
            prefix = root / "figures" / "conv"
            self.assertEqual(self.run_cli("convergence", "--report", report, "--output", prefix), 0)
            manifest = json.loads(Path(f"{prefix}_figure_manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(
                sorted(manifest["inputs"]),
                ["sys1.convergence_report", "sys1.rg", "sys1.rmsd"],
            )
            self.assertEqual(manifest["parameters"]["verdicts"], {"rmsd": "not_converged", "rg": "not_converged"})
            self.assertTrue(manifest["parameters"]["cosine_content"])
            self.assertTrue(figure_provenance.verify_figure(Path(f"{prefix}.png"), None)["valid"])

    def test_editing_a_series_afterwards_is_noticed(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            series = {"rmsd": write_series(root / "rmsd.xvg", "ns")}
            report = convergence_report(root, series)
            prefix = root / "conv"
            self.assertEqual(self.run_cli("convergence", "--report", report, "--output", prefix), 0)
            with (root / "rmsd.xvg").open("a", encoding="utf-8") as handle:
                handle.write("9 9\n")
            self.assertEqual(self.run_cli("verify", "--figure", f"{prefix}.png"), 1)

    def test_another_artifact_is_not_plotted_as_a_convergence_report(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            wrong = root / "report.json"
            wrong.write_text(json.dumps({"artifact_type": "md_analysis_manifest"}), encoding="utf-8")
            self.assertEqual(self.run_cli("convergence", "--report", wrong, "--output", root / "conv"), 2)
