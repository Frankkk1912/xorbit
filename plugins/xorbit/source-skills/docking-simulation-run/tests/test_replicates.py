"""Replicate searches and the receptor-preparation binding.

Docking is a stochastic search, so one seed is one sample. These tests cover
what the manifest is allowed to claim from several seeds, and the refusal that
keeps a run from docking into a receptor other than the prepared one.
"""

import hashlib
import importlib.util
import json
import tempfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).parents[1] / "scripts" / "docking_run.py"
SPEC = importlib.util.spec_from_file_location("docking_run", SCRIPT)
if SPEC is None or SPEC.loader is None:
    raise RuntimeError("Unable to load docking_run test module")
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def pose_file(path: Path, coordinates: list[tuple[float, float, float]]) -> Path:
    lines = [
        f"ATOM  {index:5d}  C{index:<2d} LIG A   1    "
        f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           C"
        for index, (x, y, z) in enumerate(coordinates, start=1)
    ]
    path.write_text("MODEL 1\n" + "\n".join(lines) + "\nENDMDL\n", encoding="utf-8")
    return path


def record(
    replicate: int,
    seed: int,
    score: float | None,
    rmsd: float | None,
    status: str = "completed",
) -> dict:
    return {
        "replicate": replicate,
        "seed": seed,
        "status": status,
        "engine": "vina",
        "best_score": score,
        "top_pose_rmsd_to_primary_angstrom": rmsd,
    }


class PoseComparisonTests(unittest.TestCase):
    def test_identical_poses_have_zero_rmsd(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            left = pose_file(root / "a.pdbqt", [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0)])
            right = pose_file(root / "b.pdbqt", [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0)])
            self.assertEqual(MODULE.pose_rmsd(left, right), 0.0)

    def test_rmsd_is_the_root_mean_square_of_the_displacements(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            left = pose_file(root / "a.pdbqt", [(0.0, 0.0, 0.0), (0.0, 0.0, 0.0)])
            right = pose_file(root / "b.pdbqt", [(3.0, 0.0, 0.0), (0.0, 4.0, 0.0)])
            # sqrt((9 + 16) / 2)
            self.assertEqual(MODULE.pose_rmsd(left, right), 3.536)

    def test_mismatched_atom_counts_do_not_invent_a_number(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            left = pose_file(root / "a.pdbqt", [(0.0, 0.0, 0.0)])
            right = pose_file(root / "b.pdbqt", [(0.0, 0.0, 0.0), (1.0, 1.0, 1.0)])
            self.assertIsNone(MODULE.pose_rmsd(left, right))

    def test_missing_pose_gives_no_comparison(self):
        self.assertIsNone(MODULE.pose_rmsd(None, None))


class ReproducibilityTests(unittest.TestCase):
    def test_single_seed_claims_nothing(self):
        summary = MODULE.reproducibility([record(1, 7, -7.4, 0.0)])
        self.assertIn("makes no statement", summary["verdict"])
        warnings = MODULE.reproducibility_warnings(summary)
        self.assertEqual(len(warnings), 1)
        self.assertIn("one seed", warnings[0])

    def test_agreeing_replicates_are_counted_not_asserted(self):
        summary = MODULE.reproducibility(
            [record(1, 7, -7.4, 0.0), record(2, 8, -7.3, 0.6), record(3, 9, -7.5, 0.9)]
        )
        self.assertEqual(summary["completed"], 3)
        self.assertEqual(summary["seeds"], [7, 8, 9])
        self.assertEqual(summary["best_score_range"]["spread"], 0.2)
        self.assertIn("3 of 3 replicates placed the ligand within", summary["verdict"])
        self.assertEqual(MODULE.reproducibility_warnings(summary), [])

    def test_disagreeing_poses_are_warned_about(self):
        summary = MODULE.reproducibility(
            [record(1, 7, -7.4, 0.0), record(2, 8, -7.3, 5.2)]
        )
        self.assertIn("largest deviation 5.2", summary["verdict"])
        warnings = MODULE.reproducibility_warnings(summary)
        self.assertTrue(any("disagree by up to 5.2" in w for w in warnings))

    def test_wide_score_spread_is_warned_about(self):
        summary = MODULE.reproducibility(
            [record(1, 7, -7.4, 0.0), record(2, 8, -4.1, 0.4)]
        )
        warnings = MODULE.reproducibility_warnings(summary)
        self.assertTrue(any("kcal/mol" in w for w in warnings))

    def test_failed_replicates_are_reported_not_hidden(self):
        summary = MODULE.reproducibility(
            [record(1, 7, -7.4, 0.0), record(2, 8, None, None, status="failed")]
        )
        self.assertEqual(summary["completed"], 1)
        self.assertIn("1 of 2 replicates produced poses", summary["verdict"])

    def test_best_score_uses_only_the_engine_ranking_score(self):
        run = {
            "poses": [
                {
                    "scores": {
                        "gnina_vina_affinity_kcal_mol": -7.2,
                        "gnina_cnn_score": 0.81,
                        "gnina_cnn_affinity_kcal_mol": -8.4,
                    }
                }
            ]
        }
        self.assertEqual(MODULE.best_score(run), -7.2)
        self.assertIsNone(MODULE.best_score({"poses": [{"scores": {"gnina_cnn_score": 0.9}}]}))
        self.assertIsNone(MODULE.best_score({"poses": []}))
        self.assertIsNone(MODULE.best_score(None))


class ReceptorPreparationBindingTests(unittest.TestCase):
    def receipt(self, root: Path, receptor: Path, digest: str | None) -> Path:
        prepared: dict = {"path": str(receptor)}
        if digest is not None:
            prepared["sha256"] = digest
        path = root / "receipt.json"
        path.write_text(
            json.dumps(
                {
                    "artifact_type": "receptor_preparation_receipt",
                    "decisions": {
                        "keep_chains": ["A"],
                        "accepted_defects": {"missing_residues": 2},
                    },
                    "outputs": {"docking_receptor": prepared},
                    "warnings": ["All waters were removed."],
                }
            ),
            encoding="utf-8",
        )
        return path

    def test_prepared_receptor_is_recorded_with_its_decisions(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            receptor = root / "receptor.pdbqt"
            receptor.write_text("ATOM\n", encoding="utf-8")
            digest = hashlib.sha256(receptor.read_bytes()).hexdigest()
            reference = MODULE.receptor_preparation(
                str(self.receipt(root, receptor, digest)), receptor
            )
            self.assertEqual(reference["decisions"]["keep_chains"], ["A"])
            self.assertEqual(reference["accepted_defects"], {"missing_residues": 2})
            self.assertEqual(reference["warnings"], ["All waters were removed."])

    def test_a_different_receptor_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            prepared = root / "prepared.pdbqt"
            prepared.write_text("ATOM\n", encoding="utf-8")
            other = root / "other.pdbqt"
            other.write_text("ATOM  something else\n", encoding="utf-8")
            receipt = self.receipt(
                root, prepared, hashlib.sha256(prepared.read_bytes()).hexdigest()
            )
            with self.assertRaises(MODULE.DockingError) as caught:
                MODULE.receptor_preparation(str(receipt), other)
            self.assertIn("not the one the preparation receipt produced", str(caught.exception))

    def test_a_receipt_without_a_hash_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            receptor = root / "receptor.pdbqt"
            receptor.write_text("ATOM\n", encoding="utf-8")
            with self.assertRaises(MODULE.DockingError):
                MODULE.receptor_preparation(
                    str(self.receipt(root, receptor, None)), receptor
                )

    def test_another_artifact_type_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            receptor = root / "receptor.pdbqt"
            receptor.write_text("ATOM\n", encoding="utf-8")
            wrong = root / "wrong.json"
            wrong.write_text(json.dumps({"artifact_type": "docking_manifest"}), encoding="utf-8")
            with self.assertRaises(MODULE.DockingError):
                MODULE.receptor_preparation(str(wrong), receptor)

    def test_no_receipt_means_no_reference(self):
        self.assertIsNone(MODULE.receptor_preparation(None, Path("receptor.pdbqt")))


if __name__ == "__main__":
    unittest.main()
