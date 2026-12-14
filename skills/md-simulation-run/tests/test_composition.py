import hashlib
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).parents[1] / "scripts" / "protein_ligand_composition.py"


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def reference(path: Path) -> dict:
    return {"path": str(path.resolve()), "sha256": digest(path)}


class CompositionTests(unittest.TestCase):
    """The composed topology must stand on its own inside the work directory."""

    def build(self, root: Path, molecule: str = "LIG", restraints: bool = True) -> dict:
        protein_dir = root / "protein"
        protein_dir.mkdir()
        protein_gro = protein_dir / "protein.gro"
        protein_gro.write_text(
            "protein\n 2\n"
            "    1  ALA     N    1   1.000   1.000   1.000\n"
            "    1  ALA    CA    2   1.100   1.000   1.000\n"
            "   5.00000   5.00000   5.00000\n"
        )
        # pdb2gmx was run from the parent folder, so the include carries a directory.
        (protein_dir / "posre.itp").write_text("[ position_restraints ]\n1 1 1000 1000 1000\n")
        protein_top = protein_dir / "topol.top"
        protein_top.write_text(
            '#include "amber99sb-ildn.ff/forcefield.itp"\n\n'
            "[ moleculetype ]\nProtein 3\n\n"
            "#ifdef POSRES\n#include \"protein/posre.itp\"\n#endif\n\n"
            "[ system ]\nTest\n\n"
            "[ molecules ]\nProtein 1\n"
        )
        ligand_dir = root / "ligand"
        ligand_dir.mkdir()
        ligand_itp = ligand_dir / f"{molecule}_GMX.itp"
        ligand_itp.write_text(
            "[ atomtypes ]\n ca ca 0.0 0.0 A 1.0 1.0\n\n"
            f"[ moleculetype ]\n {molecule}              3\n\n"
            "[ atoms ]\n 1 ca 1 MOL C1 1 -0.13 12.01\n"
        )
        if restraints:
            (ligand_dir / f"posre_{molecule}.itp").write_text(
                "[ position_restraints ]\n1 1 1000 1000 1000\n"
            )
        ligand_gro = ligand_dir / "ligand.gro"
        ligand_gro.write_text(
            "ligand\n 1\n    1  MOL    C1    1   2.000   2.000   2.000\n   5.00000   5.00000   5.00000\n"
        )
        preparation = root / "protein_preparation.json"
        preparation.write_text(
            json.dumps(
                {
                    "artifact_type": "reviewed_protein_preparation",
                    "status": "reviewed",
                    "protein_topology": reference(protein_top),
                    "protein_coordinates": reference(protein_gro),
                }
            )
        )
        alignment = root / "alignment_report.json"
        alignment.write_text(
            json.dumps({"coordinates": reference(ligand_gro), "heavy_atom_rmsd_nm": 0.001})
        )
        return {
            "preparation": preparation,
            "alignment": alignment,
            "ligand_itp": ligand_itp,
            "out": root / "build",
            "output": root / "composition.json",
        }

    def compose(self, fixture: dict) -> subprocess.CompletedProcess:
        return subprocess.run(
            [
                sys.executable, str(SCRIPT),
                "--protein-preparation", str(fixture["preparation"]),
                "--alignment-report", str(fixture["alignment"]),
                "--ligand-topology", str(fixture["ligand_itp"]),
                "--output-dir", str(fixture["out"]),
                "--output", str(fixture["output"]),
            ],
            text=True,
            capture_output=True,
            check=False,
        )

    def test_the_ligand_name_comes_from_its_topology(self):
        with tempfile.TemporaryDirectory() as tmp:
            fixture = self.build(Path(tmp), molecule="ATP")
            result = self.compose(fixture)
            self.assertEqual(result.returncode, 0, result.stderr)
            top = (fixture["out"] / "topol.top").read_text()
            self.assertIn('#include "ATP_atomtypes.itp"', top)
            self.assertIn('#include "ATP.itp"', top)
            self.assertRegex(top, r"\nATP\s+1\n")
            self.assertTrue((fixture["out"] / "ATP.itp").is_file())

    def test_flattened_includes_are_rewritten_to_the_work_directory(self):
        with tempfile.TemporaryDirectory() as tmp:
            fixture = self.build(Path(tmp))
            result = self.compose(fixture)
            self.assertEqual(result.returncode, 0, result.stderr)
            top = (fixture["out"] / "topol.top").read_text()
            self.assertIn('#include "posre.itp"', top)
            self.assertNotIn('#include "protein/posre.itp"', top)
            self.assertTrue((fixture["out"] / "posre.itp").is_file())

    def test_the_ligand_gets_its_own_restraint_switch(self):
        with tempfile.TemporaryDirectory() as tmp:
            fixture = self.build(Path(tmp))
            result = self.compose(fixture)
            self.assertEqual(result.returncode, 0, result.stderr)
            ligand = (fixture["out"] / "LIG.itp").read_text()
            self.assertIn("#ifdef POSRES_LIG", ligand)
            self.assertIn('#include "posre_LIG.itp"', ligand)
            self.assertTrue((fixture["out"] / "posre_LIG.itp").is_file())

    def test_a_ligand_without_restraints_still_composes(self):
        with tempfile.TemporaryDirectory() as tmp:
            fixture = self.build(Path(tmp), restraints=False)
            result = self.compose(fixture)
            self.assertEqual(result.returncode, 0, result.stderr)
            ligand = (fixture["out"] / "LIG.itp").read_text()
            self.assertNotIn("POSRES_LIG", ligand)

    def test_a_topology_without_a_force_field_include_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fixture = self.build(root)
            top = root / "protein" / "topol.top"
            top.write_text(top.read_text().replace('#include "amber99sb-ildn.ff/forcefield.itp"\n', ""))
            fixture["preparation"].write_text(
                json.dumps(
                    {
                        "artifact_type": "reviewed_protein_preparation",
                        "status": "reviewed",
                        "protein_topology": reference(top),
                        "protein_coordinates": reference(root / "protein" / "protein.gro"),
                    }
                )
            )
            result = self.compose(fixture)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("force-field include", result.stderr)


if __name__ == "__main__":
    unittest.main()
