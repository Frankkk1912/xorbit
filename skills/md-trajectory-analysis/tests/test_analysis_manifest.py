import json
import os
import stat
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

SCRIPTS = Path(__file__).parents[1] / "scripts"
sys.path.insert(0, str(SCRIPTS))

import advanced_pipeline  # noqa: E402
import analysis_common  # noqa: E402
import basic_pipeline  # noqa: E402

FAKE_GMX = Path(__file__).with_name("fake_gmx.py")


class AnalysisCase(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        bin_dir = self.root / "bin"
        bin_dir.mkdir()
        gmx = bin_dir / "gmx"
        gmx.write_text(f"#!/bin/sh\nexec '{sys.executable}' '{FAKE_GMX}' \"$@\"\n", encoding="utf-8")
        gmx.chmod(gmx.stat().st_mode | stat.S_IXUSR)
        self.log = self.root / "calls.jsonl"
        patcher = mock.patch.dict(
            os.environ,
            {"PATH": f"{bin_dir}{os.pathsep}{os.environ['PATH']}", "FAKE_GMX_LOG": str(self.log)},
        )
        patcher.start()
        self.addCleanup(patcher.stop)
        self.tpr = self.root / "md_prod.tpr"
        self.xtc = self.root / "md_prod.xtc"
        self.tpr.write_bytes(b"tpr-one")
        self.xtc.write_bytes(b"xtc-one")
        self.out = self.root / "analysis"

    def calls(self):
        return [json.loads(line) for line in self.log.read_text(encoding="utf-8").splitlines()]

    def basic(self, **options):
        path = basic_pipeline.run_basic_pipeline(str(self.tpr), str(self.xtc), str(self.out), **options)
        return json.loads(path.read_text(encoding="utf-8"))


class BasicPipelineTests(AnalysisCase):
    def test_every_analysis_command_uses_the_index_it_built(self):
        self.basic(ligand_resname="BNZ")
        analysis = [call for call in self.calls() if call["argv"][0] not in ("--version", "select")]
        self.assertGreaterEqual(len(analysis), 11)
        for call in analysis:
            argv = call["argv"]
            self.assertIn("-n", argv, argv)
            self.assertEqual(argv[argv.index("-n") + 1], "analysis_index.ndx")

    def test_hydrogen_bond_groups_are_what_the_file_names_say(self):
        manifest = self.basic(ligand_resname="BNZ")
        steps = {step["name"]: step for step in manifest["steps"]}
        protein = next(step for step in manifest["steps"] if "hbonds_protein" in step["outputs"])
        ligand = next(step for step in manifest["steps"] if "hbonds_protein_ligand" in step["outputs"])
        self.assertEqual(protein["stdin_selections"], ["Protein", "Protein"])
        self.assertEqual(ligand["stdin_selections"], ["Protein", "Ligand"])
        self.assertEqual(len(steps), len(manifest["steps"]), "step names must be unique")

    def test_manifest_records_inputs_outputs_and_commands(self):
        manifest = self.basic()
        self.assertEqual(manifest["artifact_type"], "md_analysis_manifest")
        self.assertEqual(manifest["inputs"]["xtc"]["sha256"], analysis_common.sha256(self.xtc))
        self.assertEqual(manifest["gromacs"]["version"], "2023.4-fake")
        self.assertEqual(manifest["trajectory"]["frames"], 6)
        self.assertAlmostEqual(manifest["trajectory"]["end_ns"], 0.05)
        for key in ("index", "trajectory_pbc", "rmsd", "rmsf", "rg", "sasa", "hbonds_protein", "dssp"):
            record = manifest["outputs"][key]
            self.assertEqual(record["sha256"], analysis_common.sha256(self.out / record["path"]))
        self.assertNotIn("ligand_rmsd", manifest["outputs"])
        for step in manifest["steps"]:
            self.assertEqual(step["command"][0], "gmx")
            self.assertTrue((self.out / step["log"]["path"]).is_file())
        self.assertTrue(any("md_run_manifest" in warning for warning in manifest["warnings"]))

    def test_ligand_series_are_added_only_when_a_ligand_is_named(self):
        manifest = self.basic(ligand_resname="BNZ")
        for key in ("ligand_rmsd", "ligand_mindist", "ligand_contacts", "hbonds_protein_ligand"):
            self.assertIn(key, manifest["outputs"])
        self.assertEqual(manifest["parameters"]["ligand_resname"], "BNZ")
        self.assertEqual(manifest["parameters"]["contact_cutoff_nm"], 0.4)

    def test_a_ligand_that_is_not_in_the_system_stops_the_run(self):
        with mock.patch.dict(os.environ, {"FAKE_GMX_EMPTY_GROUP": "Ligand_heavy"}):
            with self.assertRaises(analysis_common.AnalysisError) as caught:
                self.basic(ligand_resname="XYZ")
        self.assertIn("XYZ", str(caught.exception))
        self.assertFalse((self.out / "analysis_manifest.json").exists())

    def test_results_of_another_trajectory_are_never_reused(self):
        self.basic()
        first = (self.out / "md_pbc.xtc").read_text(encoding="utf-8")
        self.xtc.write_bytes(b"xtc-two")
        with self.assertRaises(analysis_common.AnalysisError) as caught:
            self.basic()
        self.assertIn("--overwrite", str(caught.exception))
        with mock.patch.dict(os.environ, {"FAKE_GMX_SALT": "second"}):
            manifest = self.basic(overwrite=True)
        self.assertNotEqual((self.out / "md_pbc.xtc").read_text(encoding="utf-8"), first)
        self.assertEqual(manifest["inputs"]["xtc"]["sha256"], analysis_common.sha256(self.xtc))

    def test_a_failed_step_leaves_no_manifest(self):
        with mock.patch.dict(os.environ, {"FAKE_GMX_FAIL": "gyrate"}):
            with self.assertRaises(analysis_common.AnalysisError):
                self.basic()
        self.assertFalse((self.out / "analysis_manifest.json").exists())

    def test_verify_notices_a_changed_output_and_a_changed_input(self):
        self.basic()
        manifest_path = self.out / "analysis_manifest.json"
        self.assertTrue(analysis_common.verify_manifest(manifest_path)["valid"])
        with (self.out / "rmsd.xvg").open("a", encoding="utf-8") as handle:
            handle.write("9 9\n")
        result = analysis_common.verify_manifest(manifest_path)
        self.assertFalse(result["valid"])
        self.assertIn("rmsd", " ".join(result["failures"]))
        self.xtc.write_bytes(b"edited")
        self.assertIn("input xtc", " ".join(analysis_common.verify_manifest(manifest_path)["failures"]))


class MdManifestBindingTests(AnalysisCase):
    def md_manifest(self, xtc_hash, status="completed"):
        path = self.root / "md_run_manifest.json"
        stage = {
            "status": status,
            "artifacts": {
                "tpr": {"path": str(self.tpr), "sha256": analysis_common.sha256(self.tpr)},
                "xtc": {"path": str(self.xtc), "sha256": xtc_hash},
            },
        }
        path.write_text(
            json.dumps({"artifact_type": "md_run_manifest", "stages": {"md_prod": stage}}), encoding="utf-8"
        )
        return path

    def test_a_trajectory_the_md_manifest_recorded_is_bound(self):
        manifest = self.basic(md_manifest=self.md_manifest(analysis_common.sha256(self.xtc)))
        self.assertEqual(manifest["md_manifest"]["stage"], "md_prod")
        self.assertTrue(manifest["md_manifest"]["verified"])
        self.assertFalse(any("md_run_manifest" in warning for warning in manifest["warnings"]))

    def test_a_trajectory_the_md_manifest_does_not_know_is_refused(self):
        with self.assertRaises(analysis_common.AnalysisError):
            self.basic(md_manifest=self.md_manifest("0" * 64))
        self.assertFalse(self.out.exists())

    def test_an_unfinished_stage_is_refused(self):
        with self.assertRaises(analysis_common.AnalysisError):
            self.basic(md_manifest=self.md_manifest(analysis_common.sha256(self.xtc), status="failed"))


class EnvironmentReceiptTests(AnalysisCase):
    def receipt(self, gmx_path):
        path = self.root / "environment_receipt.json"
        tools = {"gmx": {"available": True, "path": str(gmx_path), "version": "2023.4-receipt"}}
        path.write_text(
            json.dumps({"artifact_type": analysis_common.RECEIPT_TYPE, "report": {"tools": tools}}),
            encoding="utf-8",
        )
        return path

    def test_the_receipt_decides_which_gmx_runs(self):
        manifest = self.basic(environment_receipt=self.receipt(self.root / "bin" / "gmx"))
        self.assertEqual(manifest["gromacs"]["source"], "environment_receipt")
        self.assertEqual(manifest["gromacs"]["version"], "2023.4-receipt")
        self.assertEqual(len(manifest["gromacs"]["environment_receipt"]["sha256"]), 64)
        self.assertFalse(any("PATH" in warning for warning in manifest["warnings"]))

    def test_a_receipt_without_a_usable_gmx_is_refused(self):
        with self.assertRaises(analysis_common.AnalysisError):
            self.basic(environment_receipt=self.receipt(self.root / "bin" / "missing-gmx"))


class FreeEnergyLandscapeInputTests(AnalysisCase):
    def test_temperature_comes_from_the_run_input(self):
        path = advanced_pipeline.run_advanced_fel(str(self.tpr), str(self.xtc), str(self.out))
        manifest = json.loads(path.read_text(encoding="utf-8"))
        self.assertEqual(manifest["analysis"], "advanced-fel")
        self.assertEqual(manifest["temperature_k"], 310.0)
        self.assertIn("pca_projection", manifest["outputs"])
        self.assertTrue(any("replicate" in warning for warning in manifest["warnings"]))

    def test_variance_fractions_are_shares_of_the_total(self):
        path = self.root / "eigenval.xvg"
        path.write_text("@ title\n1 6.0\n2 3.0\n3 1.0\n", encoding="utf-8")
        self.assertEqual(advanced_pipeline.eigenvalue_fractions(path), [0.6, 0.3])


class TimeAxisTests(unittest.TestCase):
    def test_picoseconds_and_nanoseconds_give_the_same_axis(self):
        with tempfile.TemporaryDirectory() as tmp:
            ns = Path(tmp) / "ns.xvg"
            ps = Path(tmp) / "ps.xvg"
            ns.write_text('@ xaxis label "Time (ns)"\n0 1\n0.5 1\n1.0 1\n', encoding="utf-8")
            ps.write_text('@ xaxis label "Time (ps)"\n0 1\n500 1\n1000 1\n', encoding="utf-8")
            self.assertEqual(analysis_common.xvg_time_axis(ns), analysis_common.xvg_time_axis(ps))
            self.assertEqual(analysis_common.xvg_time_axis(ns)["step_ns"], 0.5)


if __name__ == "__main__":
    unittest.main()
