"""Convergence measures, checked against series whose answer is known.

Each estimator is tested on data with an analytic value: white noise has as
many independent samples as frames, an AR(1) series has a known statistical
inefficiency, a straight ramp drifts by sqrt(12) of its own standard deviation,
and a single cosine has a cosine content of one. The verdict wording is pinned
too, because the whole point of this module is to not say "converged".
"""

import hashlib
import importlib.util
import json
import math
import random
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPTS = Path(__file__).parents[1] / "scripts"
sys.path.insert(0, str(SCRIPTS))
SPEC = importlib.util.spec_from_file_location("convergence", SCRIPTS / "convergence.py")
if SPEC is None or SPEC.loader is None:
    raise RuntimeError("Unable to load convergence test module")
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def write_xvg(path: Path, values: list[float], step_ps: float = 10.0) -> Path:
    lines = [
        '@    title "test"',
        '@    xaxis  label "Time (ps)"',
        "@TYPE xy",
    ]
    lines += [f"{index * step_ps:12.3f}{value:16.6f}" for index, value in enumerate(values)]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def basic_manifest(root: Path, series: dict[str, list[float]]) -> Path:
    outputs = {}
    for label, values in series.items():
        path = write_xvg(root / f"{label}.xvg", values)
        outputs[label] = {
            "path": f"{label}.xvg",
            "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            "produced_by": "test",
            "describes": label,
        }
    manifest = root / "analysis_manifest.json"
    manifest.write_text(
        json.dumps(
            {
                "schema_version": "1.0",
                "artifact_type": "md_analysis_manifest",
                "analysis": "basic",
                "inputs": {"xtc": {"path": str(root / "md.xtc"), "sha256": "0" * 64}},
                "trajectory": {"frames": len(next(iter(series.values())))},
                "outputs": outputs,
            }
        )
        + "\n",
        encoding="utf-8",
    )
    return manifest


def white_noise(count: int, seed: int = 1, scale: float = 1.0, offset: float = 0.0) -> list[float]:
    generator = random.Random(seed)
    return [offset + scale * generator.gauss(0, 1) for _ in range(count)]


class EstimatorTests(unittest.TestCase):
    def test_white_noise_keeps_nearly_every_frame_as_a_sample(self):
        sampling = MODULE.correlation_time(white_noise(2000), 0.01)
        self.assertGreater(sampling["effective_samples"], 1500)
        self.assertLess(sampling["statistical_inefficiency"], 1.5)

    def test_a_correlated_series_loses_samples_by_its_known_factor(self):
        generator = random.Random(2)
        values = [0.0]
        for _ in range(4999):
            values.append(0.9 * values[-1] + generator.gauss(0, 1))
        sampling = MODULE.correlation_time(values, 0.01)
        # An AR(1) process with phi = 0.9 has statistical inefficiency
        # (1 + phi) / (1 - phi) = 19.
        self.assertAlmostEqual(sampling["statistical_inefficiency"], 19, delta=5)

    def test_a_constant_series_has_no_autocorrelation(self):
        self.assertIn("note", MODULE.correlation_time([1.0] * 100, 0.01))

    def test_a_ramp_drifts_by_the_root_twelve_of_its_own_sd(self):
        count = 500
        times = [index * 0.01 for index in range(count)]
        drift = MODULE.linear_drift(times, [index / count for index in range(count)])
        # A straight line's sd is its range / sqrt(12), so the change across the
        # window is always sqrt(12) = 3.464 standard deviations.
        self.assertAlmostEqual(drift["change_in_sd"], math.sqrt(12), delta=0.02)

    def test_noise_around_a_plateau_does_not_drift(self):
        values = white_noise(2000, seed=3)
        times = [index * 0.01 for index in range(len(values))]
        self.assertLess(MODULE.linear_drift(times, values)["change_in_sd"], 0.3)

    def test_cosine_content_is_one_for_a_single_cosine(self):
        count = 2000
        values = [math.cos(math.pi * index / count) for index in range(count)]
        self.assertAlmostEqual(MODULE.cosine_content(values), 1.0, places=3)

    def test_cosine_content_is_near_zero_for_noise(self):
        self.assertLess(MODULE.cosine_content(white_noise(2000, seed=4)), 0.05)

    def test_block_means_of_a_ramp_move_far_more_than_the_noise(self):
        blocks = MODULE.block_statistics([index / 500 for index in range(500)])
        self.assertGreater(blocks["spread_over_within_block_sd"], MODULE.BLOCK_SPREAD_LIMIT)

    def test_blocks_are_not_formed_from_too_few_frames(self):
        self.assertEqual(MODULE.block_statistics([1.0, 2.0, 3.0])["blocks"], 0)


class VerdictTests(unittest.TestCase):
    def report(self, values: list[float], root: Path) -> dict:
        path = write_xvg(root / "series.xvg", values)
        return MODULE.series_report("rmsd", "test series", path, 0.0)

    def test_a_drifting_series_is_called_not_converged(self):
        with tempfile.TemporaryDirectory() as tmp:
            report = self.report([index / 500 for index in range(500)], Path(tmp))
            self.assertEqual(report["verdict"], "not_converged")
            self.assertIn("drifts by", report["statement"])

    def test_a_flat_series_claims_only_that_no_drift_was_detected(self):
        with tempfile.TemporaryDirectory() as tmp:
            report = self.report(white_noise(2000, seed=5, offset=1.0), Path(tmp))
            self.assertEqual(report["verdict"], "no_drift_detected")
            self.assertIn("absence of evidence", report["statement"])
            self.assertNotIn("converged", report["statement"])

    def test_a_short_flat_series_is_called_undersampled(self):
        with tempfile.TemporaryDirectory() as tmp:
            report = self.report([1.0, 1.1, 0.9, 1.05, 0.95, 1.0, 1.02, 0.98], Path(tmp))
            self.assertEqual(report["verdict"], "undersampled")
            self.assertIn("too few to average over", report["statement"])

    def test_the_equilibration_window_is_honoured(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = write_xvg(Path(tmp) / "series.xvg", white_noise(400, seed=6), step_ps=10.0)
            report = MODULE.series_report("rmsd", "test", path, 2.0)
            self.assertEqual(report["window"]["start_ns"], 2.0)
            # 400 frames at 10 ps span 0 to 3.99 ns; half of them are at or
            # after 2 ns.
            self.assertEqual(report["window"]["frames"], 200)

    def test_an_empty_window_is_refused_rather_than_averaged(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = write_xvg(Path(tmp) / "series.xvg", white_noise(50, seed=7))
            with self.assertRaises(MODULE.AnalysisError):
                MODULE.series_report("rmsd", "test", path, 100.0)


class ReplicateAgreementTests(unittest.TestCase):
    def run_record(self, replicate: int, values: list[float], root: Path) -> dict:
        path = write_xvg(root / f"series_{replicate}.xvg", values)
        return {
            "replicate": replicate,
            "series": {"rmsd": MODULE.series_report("rmsd", "test", path, 0.0)},
        }

    def test_one_trajectory_is_told_it_cannot_settle_the_question(self):
        agreement = MODULE.replicate_agreement([{"replicate": 1, "series": {}}])
        self.assertIn("cannot distinguish a converged", agreement["statement"])

    def test_replicates_around_the_same_mean_agree(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = [
                self.run_record(index, white_noise(2000, seed=index, offset=1.0), root)
                for index in (1, 2, 3)
            ]
            agreement = MODULE.replicate_agreement(records)
            self.assertEqual(agreement["disagreeing_series"], [])
            self.assertIn("agree on every shared series", agreement["statement"])

    def test_replicates_around_different_means_disagree(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = [
                self.run_record(1, white_noise(2000, seed=11, scale=0.01, offset=1.0), root),
                self.run_record(2, white_noise(2000, seed=12, scale=0.01, offset=2.0), root),
            ]
            agreement = MODULE.replicate_agreement(records)
            self.assertEqual(agreement["disagreeing_series"], ["rmsd"])
            self.assertIn("sampling different parts", agreement["statement"])


class PipelineTests(unittest.TestCase):
    def test_a_report_and_a_manifest_are_written_and_verify(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            manifest = basic_manifest(
                root, {"rmsd": white_noise(600, seed=8, offset=0.3)}
            )
            out = root / "conv"
            written = MODULE.run_convergence([manifest], str(out))
            report = json.loads((out / MODULE.REPORT_NAME).read_text())
            self.assertEqual(report["artifact_type"], "md_convergence_report")
            self.assertEqual(len(report["trajectories"]), 1)
            self.assertIn("rmsd", report["trajectories"][0]["series"])
            self.assertIn("Replicates", (out / MODULE.SUMMARY_NAME).read_text())
            from analysis_common import verify_manifest

            self.assertTrue(verify_manifest(written)["valid"])

    def test_a_single_trajectory_always_carries_the_replicate_warning(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            manifest = basic_manifest(root, {"rmsd": white_noise(600, seed=9, offset=0.3)})
            MODULE.run_convergence([manifest], str(root / "conv"))
            report = json.loads((root / "conv" / MODULE.REPORT_NAME).read_text())
            self.assertTrue(
                any("independent replicates" in w for w in report["warnings"])
            )

    def test_a_changed_series_is_refused_rather_than_judged(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            manifest = basic_manifest(root, {"rmsd": white_noise(600, seed=10)})
            (root / "rmsd.xvg").write_text("@TYPE xy\n0 1\n10 2\n", encoding="utf-8")
            with self.assertRaises(MODULE.AnalysisError) as caught:
                MODULE.run_convergence([manifest], str(root / "conv"))
            self.assertIn("changed since the analysis ran", str(caught.exception))

    def test_an_advanced_manifest_is_not_mistaken_for_a_basic_one(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            manifest = basic_manifest(root, {"rmsd": white_noise(600, seed=13)})
            data = json.loads(manifest.read_text())
            data["analysis"] = "advanced-network"
            manifest.write_text(json.dumps(data), encoding="utf-8")
            with self.assertRaises(MODULE.AnalysisError) as caught:
                MODULE.run_convergence([manifest], str(root / "conv"))
            self.assertIn("reads the time series from a `basic` analysis", str(caught.exception))

    def test_existing_results_are_not_overwritten_silently(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            manifest = basic_manifest(root, {"rmsd": white_noise(600, seed=14, offset=0.3)})
            out = root / "conv"
            MODULE.run_convergence([manifest], str(out))
            with self.assertRaises(MODULE.AnalysisError):
                MODULE.run_convergence([manifest], str(out))
            MODULE.run_convergence([manifest], str(out), overwrite=True)


if __name__ == "__main__":
    unittest.main()
