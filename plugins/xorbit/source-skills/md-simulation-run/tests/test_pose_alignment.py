import importlib.util
import tempfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).parents[1] / "scripts" / "ligand_pose_alignment.py"
SPEC = importlib.util.spec_from_file_location("ligand_pose_alignment", SCRIPT)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MODULE)


class PoseAlignmentTests(unittest.TestCase):
    def test_aligns_complete_gro_ligand_by_named_heavy_atoms(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            pose = root / "pose.pdbqt"
            pose.write_text(
                "ATOM      1  C1  BNZ A 400       1.000   2.000   3.000\n"
                "ATOM      2  C2  BNZ A 400       2.000   2.000   3.000\n"
                "ATOM      3  C3  BNZ A 400       1.000   3.000   3.000\n"
            )
            source = root / "BNZ.gro"
            source.write_text(
                "BNZ\n4\n"
                "    1BNZ     C1    1   0.000   0.000   0.000\n"
                "    1BNZ     C2    2   0.100   0.000   0.000\n"
                "    1BNZ     C3    3   0.000   0.100   0.000\n"
                "    1BNZ      H    4   0.000   0.000   0.100\n"
                "   2.00000   2.00000   2.00000\n"
            )
            output = root / "aligned.gro"
            result = MODULE.align_pose_to_gro(pose, source, output)
            self.assertLess(result["heavy_atom_rmsd_nm"], 1e-9)
            rows = output.read_text().splitlines()
            self.assertIn("0.100", rows[2])
            self.assertIn("0.200", rows[3])
            self.assertIn("0.300", rows[4])

    def write_pair(self, root, gro_points, pose_points, hydrogens=()):
        """Write a GRO (nm) and a pose (Angstrom) with atoms C1..Cn (+ H1..Hm in the GRO)."""
        pose = root / "pose.pdbqt"
        pose.write_text(
            "".join(
                f"ATOM  {index:5d}  C{index:<2} LIG A 400    {x * 10:8.3f}{y * 10:8.3f}{z * 10:8.3f}\n"
                for index, (x, y, z) in enumerate(pose_points, start=1)
            )
        )
        rows = [(f"C{index}", point) for index, point in enumerate(gro_points, start=1)]
        rows += [(f"H{index}", point) for index, point in enumerate(hydrogens, start=1)]
        source = root / "LIG.gro"
        source.write_text(
            f"LIG\n{len(rows)}\n"
            + "".join(
                f"    1LIG  {name:>5}{index:5d}{x:8.3f}{y:8.3f}{z:8.3f}\n"
                for index, (name, (x, y, z)) in enumerate(rows, start=1)
            )
            + "   2.00000   2.00000   2.00000\n"
        )
        return pose, source

    @staticmethod
    def rotate(point, shift=(1.2, -0.4, 0.7)):
        # 90 degrees about z followed by 90 degrees about x: a proper rotation.
        x, y, z = point
        x, y, z = -y, x, z
        x, y, z = x, -z, y
        return (x + shift[0], y + shift[1], z + shift[2])

    def test_every_mapped_heavy_atom_takes_part_in_the_fit(self):
        """One badly placed atom must not decide the orientation of the ligand."""
        ligand = [(0.0, 0.0, 0.0), (0.14, 0.0, 0.0), (0.21, 0.12, 0.0), (0.14, 0.24, 0.02),
                  (0.0, 0.24, 0.05), (-0.07, 0.12, 0.03)]
        target = [self.rotate(point) for point in ligand]
        # The first three atoms are the ones the old three-atom frame was built on.
        target[1] = (target[1][0] + 0.004, target[1][1] - 0.004, target[1][2] + 0.004)
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            pose, source = self.write_pair(root, ligand, target, hydrogens=[(0.3, 0.3, 0.3)])
            result = MODULE.align_pose_to_gro(pose, source, root / "aligned.gro")
        self.assertEqual(len(result["mapped_heavy_atoms"]), 6)
        self.assertLess(result["heavy_atom_rmsd_nm"], 0.004)
        self.assertLess(result["max_heavy_atom_deviation_nm"], 0.007)
        self.assertIn("least-squares", result["method"])

    def test_the_fit_is_a_rotation_not_a_mirror_image(self):
        chiral = [(0.0, 0.0, 0.0), (0.15, 0.0, 0.0), (0.0, 0.15, 0.0), (0.0, 0.0, 0.15)]
        mirrored = [(x, y, -z) for x, y, z in chiral]
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            pose, source = self.write_pair(root, chiral, [self.rotate(point) for point in chiral])
            same = MODULE.align_pose_to_gro(pose, source, root / "same.gro")
            pose, source = self.write_pair(root, chiral, [self.rotate(point) for point in mirrored])
            other = MODULE.align_pose_to_gro(pose, source, root / "other.gro")
        self.assertLess(same["heavy_atom_rmsd_nm"], 1e-3)
        # The mirror image cannot be reached by turning the ligand, so the misfit stays visible.
        self.assertGreater(other["heavy_atom_rmsd_nm"], 0.02)

    def test_a_different_conformation_is_reported_not_hidden(self):
        ligand = [(0.0, 0.0, 0.0), (0.15, 0.0, 0.0), (0.22, 0.13, 0.0), (0.37, 0.13, 0.0), (0.44, 0.26, 0.0)]
        twisted = ligand[:4] + [(0.44, 0.13, 0.13)]  # last torsion turned
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            pose, source = self.write_pair(root, ligand, [self.rotate(point) for point in twisted])
            result = MODULE.align_pose_to_gro(pose, source, root / "aligned.gro")
        self.assertGreater(result["heavy_atom_rmsd_nm"], MODULE.RMSD_LIMIT_NM)

    def test_atoms_on_a_line_do_not_fix_an_orientation(self):
        line = [(0.0, 0.0, 0.0), (0.1, 0.0, 0.0), (0.2, 0.0, 0.0)]
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            pose, source = self.write_pair(root, line, [self.rotate(point) for point in line])
            with self.assertRaises(MODULE.AlignmentError):
                MODULE.align_pose_to_gro(pose, source, root / "aligned.gro")

    def test_heavy_atoms_without_a_partner_are_listed(self):
        ligand = [(0.0, 0.0, 0.0), (0.15, 0.0, 0.0), (0.0, 0.15, 0.0), (0.0, 0.0, 0.15)]
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            pose, source = self.write_pair(root, ligand, [self.rotate(point) for point in ligand[:3]])
            result = MODULE.align_pose_to_gro(pose, source, root / "aligned.gro")
        self.assertEqual(result["unmapped_heavy_atoms"], {"ligand_gro": ["C4"], "pose": []})


if __name__ == "__main__":
    unittest.main()
