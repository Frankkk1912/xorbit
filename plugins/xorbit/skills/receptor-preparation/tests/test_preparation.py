"""Receptor preparation: what is seen, what is refused, what is recorded.

The structure is where a docking study's unexamined choices live, so these
tests are mostly about what the tool refuses to do quietly: pick a chain,
drop a cofactor, prepare around a missing loop, or let a receptor change
after its receipt was written.
"""

import argparse
import hashlib
import importlib.util
import json
import tempfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).parents[1] / "scripts" / "receptor_preparation.py"
SPEC = importlib.util.spec_from_file_location("receptor_preparation", SCRIPT)
if SPEC is None or SPEC.loader is None:
    raise RuntimeError("Unable to load receptor_preparation test module")
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def atom(
    serial: int,
    name: str,
    resname: str,
    chain: str,
    resseq: int,
    xyz: tuple[float, float, float],
    *,
    altloc: str = " ",
    occupancy: float = 1.00,
    element: str | None = None,
    hetatm: bool = False,
) -> str:
    record = "HETATM" if hetatm else "ATOM  "
    symbol = element if element is not None else name[0]
    return (
        f"{record}{serial:5d} {name:<4s}{altloc}{resname:>3s} {chain}{resseq:4d}    "
        f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}{occupancy:6.2f}  0.00          {symbol:>2s}"
    )


def structure(root: Path, *, chains: str = "AB", defects: bool = True) -> Path:
    """A small two-chain structure with a water, a glycerol and a zinc."""
    lines = []
    if defects:
        lines += [
            "REMARK 465   M RES C SSSEQI",
            "REMARK 465     GLY A     5",
            "REMARK 470   M RES CSSEQI  ATOMS",
            "REMARK 470     LYS A   7    CD   CE   NZ",
        ]
    lines.append("SSBOND   1 CYS A    3    CYS A    9")
    serial = 1
    for chain in chains:
        for index, resseq in enumerate((1, 2, 3)):
            base = (10.0 + 0.38 * index, 10.0, 10.0 if chain == "A" else 25.0)
            for name in ("N", "CA", "C", "O"):
                lines.append(atom(serial, name, "ALA", chain, resseq, base, element=name[0]))
                serial += 1
        # One residue far away, so chain A also shows a chain break.
        if chain == "A" and defects:
            for name in ("N", "CA", "C", "O"):
                lines.append(atom(serial, name, "ALA", chain, 9, (20.0, 10.0, 10.0), element=name[0]))
                serial += 1
    lines.append(atom(serial, "O", "HOH", "A", 101, (12.0, 11.0, 10.0), element="O", hetatm=True))
    serial += 1
    lines.append(atom(serial, "ZN", "ZN", "A", 201, (11.0, 10.5, 10.0), element="ZN", hetatm=True))
    serial += 1
    for index, name in enumerate(("C1", "C2", "C3")):
        lines.append(atom(serial, name, "GOL", "A", 301, (14.0 + index, 12.0, 10.0), element="C", hetatm=True))
        serial += 1
    lines.append("END")
    path = root / "receptor.pdb"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def environment_receipt(root: Path, *, obabel: str = "/usr/bin/true") -> Path:
    path = root / "environment_receipt.json"
    path.write_text(
        json.dumps(
            {
                "schema_version": "1.1",
                "artifact_type": "molecular_modeling_environment_receipt",
                "ready": True,
                "report": {"tools": {"obabel": {"available": True, "path": obabel}}},
            }
        ),
        encoding="utf-8",
    )
    return path


def plan_args(root: Path, inventory: Path, **overrides) -> argparse.Namespace:
    values = {
        "inventory": inventory,
        "environment_receipt": environment_receipt(root),
        "keep_chains": "A",
        "keep_waters": False,
        "keep_hetero": None,
        "protonation_ph": 7.4,
        "accept_defects_rationale": "Test structure; the defects are away from the pocket.",
    }
    values.update(overrides)
    return argparse.Namespace(**values)


class InventoryTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.addCleanup(self.tmp.cleanup)

    def test_every_chain_and_heteroatom_group_is_named(self):
        inventory = MODULE.build_inventory(structure(self.root))
        self.assertEqual([item["chain"] for item in inventory["chains"]], ["A", "B"])
        groups = {item["residue_name"]: item for item in inventory["heteroatom_groups"]}
        self.assertEqual(groups["HOH"]["kind"], "water")
        self.assertEqual(groups["ZN"]["kind"], "ion")
        self.assertEqual(groups["GOL"]["kind"], "crystallization additive")

    def test_the_header_defects_are_read_rather_than_ignored(self):
        notes = MODULE.build_inventory(structure(self.root))["structure_notes"]
        self.assertEqual(len(notes["missing_residues_in_header"]), 1)
        self.assertEqual(len(notes["residues_with_missing_atoms_in_header"]), 1)
        self.assertEqual(notes["disulfide_records"], 1)

    def test_a_gap_between_alpha_carbons_is_reported_as_a_chain_break(self):
        notes = MODULE.build_inventory(structure(self.root))["structure_notes"]
        self.assertEqual(len(notes["chain_breaks"]), 1)
        self.assertEqual(notes["chain_breaks"][0]["chain"], "A")
        self.assertGreater(notes["chain_breaks"][0]["ca_distance_nm"], MODULE.CHAIN_BREAK_NM)

    def test_a_clean_single_chain_structure_needs_no_chain_decision(self):
        inventory = MODULE.build_inventory(structure(self.root, chains="A", defects=False))
        self.assertEqual(len(inventory["chains"]), 1)
        self.assertEqual(inventory["structure_notes"]["chain_breaks"], [])

    def test_the_decisions_a_person_has_to_make_are_listed(self):
        inventory = MODULE.build_inventory(structure(self.root))
        needed = " ".join(inventory["decisions_required"])
        self.assertIn("2 protein chains", needed)
        self.assertIn("ZN", needed)


class PlanTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.addCleanup(self.tmp.cleanup)
        self.inventory = self.root / "inventory.json"
        MODULE.write(self.inventory, MODULE.build_inventory(structure(self.root)))

    def test_defects_cannot_be_planned_around_without_a_rationale(self):
        with self.assertRaises(MODULE.PreparationError) as caught:
            MODULE.build_plan(plan_args(self.root, self.inventory, accept_defects_rationale=None))
        self.assertIn("--accept-defects-rationale", str(caught.exception))

    def test_an_accepted_defect_is_recorded_with_its_reason(self):
        plan = MODULE.build_plan(plan_args(self.root, self.inventory))
        self.assertEqual(
            plan["decisions"]["accepted_defects"],
            {"missing_residues": 1, "residues_with_missing_atoms": 1, "chain_breaks": 1},
        )
        self.assertIn("away from the pocket", plan["decisions"]["accepted_defects_rationale"])
        self.assertEqual(plan["plan_sha256"], MODULE.payload_hash(plan, "plan_sha256"))

    def test_a_chain_that_is_not_in_the_structure_is_refused(self):
        with self.assertRaises(MODULE.PreparationError) as caught:
            MODULE.build_plan(plan_args(self.root, self.inventory, keep_chains="Z"))
        self.assertIn("Chains not in the structure", str(caught.exception))

    def test_a_cofactor_that_is_not_in_the_structure_is_refused(self):
        with self.assertRaises(MODULE.PreparationError) as caught:
            MODULE.build_plan(plan_args(self.root, self.inventory, keep_hetero="NAD"))
        self.assertIn("NAD", str(caught.exception))

    def test_no_chain_is_chosen_by_default(self):
        with self.assertRaises(MODULE.PreparationError) as caught:
            MODULE.build_plan(plan_args(self.root, self.inventory, keep_chains=""))
        self.assertIn("--keep-chains is required", str(caught.exception))

    def test_an_impossible_ph_is_refused(self):
        with self.assertRaises(MODULE.PreparationError):
            MODULE.build_plan(plan_args(self.root, self.inventory, protonation_ph=15.0))

    def test_an_unverified_obabel_is_refused(self):
        receipt = self.root / "bad_receipt.json"
        receipt.write_text(
            json.dumps(
                {
                    "schema_version": "1.1",
                    "artifact_type": "molecular_modeling_environment_receipt",
                    "ready": True,
                    "report": {"tools": {"obabel": {"available": False}}},
                }
            ),
            encoding="utf-8",
        )
        with self.assertRaises(MODULE.PreparationError):
            MODULE.build_plan(plan_args(self.root, self.inventory, environment_receipt=receipt))

    def test_an_edited_plan_is_not_executable(self):
        plan = MODULE.build_plan(plan_args(self.root, self.inventory))
        path = self.root / "plan.json"
        MODULE.write(path, plan)
        plan["decisions"]["keep_chains"] = ["A", "B"]
        MODULE.write(path, plan)
        with self.assertRaises(MODULE.PreparationError) as caught:
            MODULE.read_plan(path)
        self.assertIn("changed after it was written", str(caught.exception))


class FilterTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.addCleanup(self.tmp.cleanup)
        self.receptor = structure(self.root)
        self.inventory = self.root / "inventory.json"
        MODULE.write(self.inventory, MODULE.build_inventory(self.receptor))

    def filtered(self, **overrides) -> dict:
        plan = MODULE.build_plan(plan_args(self.root, self.inventory, **overrides))
        return MODULE.filter_structure(plan, self.receptor, self.root / "filtered.pdb")

    def test_only_the_chosen_chain_survives(self):
        selection = self.filtered()
        self.assertEqual(selection["chains_kept"], ["A"])
        self.assertGreater(selection["atoms_removed"]["other_chains"], 0)

    def test_waters_go_unless_they_are_asked_for(self):
        self.assertEqual(self.filtered()["atoms_removed"]["waters"], 1)
        self.assertEqual(self.filtered(keep_waters=True)["atoms_removed"]["waters"], 0)

    def test_a_kept_cofactor_is_still_there_afterwards(self):
        selection = self.filtered(keep_hetero="ZN")
        text = (self.root / "filtered.pdb").read_text(encoding="utf-8")
        self.assertIn("ZN", text)
        self.assertNotIn("GOL", text)
        self.assertEqual(selection["heteroatom_groups_kept"], ["ZN"])


class VerifyTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.addCleanup(self.tmp.cleanup)

    def receipt(self) -> Path:
        plan = self.root / "plan.json"
        plan.write_text("{}", encoding="utf-8")
        prepared = self.root / "receptor.pdbqt"
        prepared.write_text("ATOM      1  N   ALA A   1      10.000  10.000  10.000\n", encoding="utf-8")
        path = self.root / "receipt.json"
        path.write_text(
            json.dumps(
                {
                    "schema_version": "1.0",
                    "artifact_type": "receptor_preparation_receipt",
                    "inputs": {},
                    "plan": {"path": str(plan), "sha256": hashlib.sha256(plan.read_bytes()).hexdigest()},
                    "outputs": {
                        "docking_receptor": {
                            "path": str(prepared),
                            "sha256": hashlib.sha256(prepared.read_bytes()).hexdigest(),
                        }
                    },
                }
            ),
            encoding="utf-8",
        )
        return path

    def test_an_untouched_receipt_verifies(self):
        self.assertTrue(MODULE.verify(self.receipt())["valid"])

    def test_a_receptor_edited_after_preparation_does_not(self):
        path = self.receipt()
        with (self.root / "receptor.pdbqt").open("a", encoding="utf-8") as handle:
            handle.write("ATOM      2  CA  ALA A   1      11.000  10.000  10.000\n")
        report = MODULE.verify(path)
        self.assertFalse(report["valid"])
        self.assertTrue(any("docking_receptor" in failure for failure in report["failures"]))


if __name__ == "__main__":
    unittest.main()
