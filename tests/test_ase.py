"""Optional physics checks with synthetic cells and a constant-energy calculator."""

import unittest
from importlib.util import find_spec

if find_spec("ase"):
    from ase import Atoms
    from ase.calculators.calculator import Calculator, all_changes
    from ase_scoring import ReferenceCell, score_pressure

    class ConstantEnergy(Calculator):
        implemented_properties = ["energy"]

        def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
            super().calculate(atoms, properties, system_changes)
            self.results = {"energy": -2.0 * len(atoms)}


@unittest.skipUnless(find_spec("ase"), "Install ASE to test the optional evaluator")
class ASEScoringTests(unittest.TestCase):
    def setUp(self):
        self.cells = {
            label: ReferenceCell(Atoms("MoS2" * n, cell=[3, 5, height], pbc=True), -6 * n)
            for label, n, height in [("2H", 2, 4), ("3R", 3, 6), ("3H_b", 2, 5)]
        }

    def test_per_atom_pv_and_dft_no_double_count(self):
        result = score_pressure("test", ConstantEnergy(), 10, self.cells)
        rows = {r["Phase"]: r for r in result}
        self.assertAlmostEqual(rows["3R"]["dH_eV_atom"], 0)
        self.assertAlmostEqual(rows["3H_b"]["dH_eV_atom"], 10 * 2.5 / 160.21766, places=6)
        self.assertEqual(rows["3H_b"]["DFT_dH_eV_atom"], 0)
        self.assertIsNone(self.cells["2H"].atoms.calc)

    def test_reject_incorrect_stoichiometry(self):
        self.cells["2H"].atoms[0].symbol = "S"
        with self.assertRaises(ValueError):
            score_pressure("test", ConstantEnergy(), 10, self.cells)
