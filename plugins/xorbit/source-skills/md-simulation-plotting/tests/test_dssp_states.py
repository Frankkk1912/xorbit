import importlib.util
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPTS = Path(__file__).parents[1] / "scripts"
sys.path.insert(0, str(SCRIPTS))
SPEC = importlib.util.spec_from_file_location("plot_basic_dssp", SCRIPTS / "plot_basic_dssp.py")
if SPEC is None or SPEC.loader is None:
    raise RuntimeError("Unable to load plot_basic_dssp")
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


class DsspStateTests(unittest.TestCase):
    """`gmx dssp` follows DSSP 4, which emits more states than DSSP 2 did."""

    def read(self, text: str):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "dssp.dat"
            path.write_text(text)
            return MODULE.read_dssp(path)

    def test_polyproline_and_chain_break_states_are_known(self):
        matrix, cmap, time, residues, label = self.read("~HPE=\n~HPE=\n")
        self.assertEqual(matrix.shape, (5, 2))
        self.assertEqual(label, "Frame")
        legend = {entry[1] for entry in cmap.values()}
        self.assertIn("PPII helix", legend)
        self.assertIn("Chain break", legend)

    def test_an_unknown_state_is_still_refused(self):
        with self.assertRaises(ValueError) as caught:
            self.read("~HX\n~HX\n")
        self.assertIn("X", str(caught.exception))

    def test_ragged_rows_are_refused(self):
        with self.assertRaises(ValueError):
            self.read("~H\n~HE\n")
