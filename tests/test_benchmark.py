import math
import tempfile
import unittest
from pathlib import Path

from benchmark import FIELDS, PHASES, Point, compare, read_points, write_table

DATA = Path(__file__).resolve().parents[1] / "data" / "relative_enthalpies.tsv"


def point(reference, prediction):
    return Point("trial", 10.0, dict(zip(PHASES, reference)), dict(zip(PHASES, prediction)))


class ScoringTests(unittest.TestCase):
    def test_error_excludes_the_zero_reference(self):
        sample = point([0, -2, 4], [0, 1, 5])
        summary, details = compare([sample])
        self.assertEqual(summary[0]["mae_meV_atom"], 2)
        self.assertEqual(details[0]["outcome"], "miss")
        self.assertEqual(details[0]["model_min"], "2H")

    def test_minimum_is_not_full_ordering(self):
        sample = point([0, -4, 2], [0, -5, -1])
        self.assertEqual(compare([sample])[0][0]["hits"], 1)

    def test_ties_and_threshold(self):
        samples = [point([0, -1, 1], [0, 0, 1]),
                   point([0, 0, 2], [0, -1, 2]),
                   point([0, 0.1, 1], [0, 0.1, 1])]
        summary, details = compare(samples, min_gap=1.0)
        self.assertEqual([x["outcome"] for x in details], ["miss", "excluded", "excluded"])
        self.assertEqual(summary[0]["pressures"], 1)
        self.assertEqual(summary[0]["mae_meV_atom"], 0.5)
        for limit in (-1, 2, math.nan):
            with self.assertRaises(ValueError):
                compare(samples, limit)

    def test_read_and_validate(self):
        rows = [dict(zip(FIELDS, ("trial", 10, phase, value, value)))
                for phase, value in zip(PHASES, [0, -0.003, 0.008])]
        other = [dict(row, Model="other") for row in rows]
        invalid = [
            rows[:-1], rows + rows[:1],
            [dict(rows[0], dH_eV_atom=0.1)] + rows[1:],
            [dict(rows[0], P_GPa="nan")] + rows[1:],
            rows + [dict(row, P_GPa=20) for row in other],
            rows + other[:2] + [dict(other[2], DFT_dH_eV_atom=0.007)],
        ]
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "in.tsv"
            write_table(path, rows)
            self.assertAlmostEqual(read_points(path)[0].reference["3R"], -3.0)
            for case in invalid:
                write_table(path, case)
                with self.assertRaises(ValueError):
                    read_points(path)

    def test_reproduce_reported_results(self):
        points = read_points(DATA)
        self.assertEqual(len(points), 11 * 29)
        for gap, expected in [(0, (24, 14, 29)), (1, (23, 14, 27))]:
            rows, _ = compare(points, gap)
            scores = {r["model"]: r for r in rows}
            xl, ms = scores["PET-OAM-XL"], scores["MatterSim-1M"]
            self.assertEqual((xl["hits"], ms["hits"], xl["pressures"]), expected)
            self.assertLess(ms["mae_meV_atom"], xl["mae_meV_atom"])
            if gap == 0:
                self.assertAlmostEqual(xl["mae_meV_atom"], 14.33, places=2)
                self.assertAlmostEqual(ms["mae_meV_atom"], 12.87, places=2)
