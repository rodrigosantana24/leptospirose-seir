import math
import tempfile
import unittest
from pathlib import Path

from leptospirose_seir import Parameters, simulate, write_csv


class LeptospirosisModelTests(unittest.TestCase):
    def test_human_population_is_conserved_and_state_is_valid(self):
        rows = simulate(days=60, step=0.1)
        population = sum(rows[0][name] for name in ("S", "E", "I", "R"))

        for row in rows:
            self.assertAlmostEqual(
                sum(row[name] for name in ("S", "E", "I", "R")),
                population,
                places=6,
            )
            self.assertTrue(all(math.isfinite(value) and value >= 0 for value in row.values()))

    def test_flood_pulse_increases_cumulative_infections(self):
        flood_rows = simulate(days=120, step=0.25)
        no_flood = Parameters(flood_source_rate=0)
        baseline_rows = simulate(days=120, step=0.25, params=no_flood)

        self.assertGreater(flood_rows[-1]["R"], baseline_rows[-1]["R"])

    def test_simulation_includes_requested_final_day(self):
        rows = simulate(days=1, step=0.3)
        self.assertEqual(rows[-1]["dia"], 1)

    def test_invalid_inputs_are_rejected(self):
        with self.assertRaises(ValueError):
            simulate(days=0)
        with self.assertRaises(ValueError):
            simulate(params=Parameters(flood_duration_days=-1))
        with self.assertRaises(ValueError):
            simulate(params=Parameters(max_exposure_rate=float("nan")))

    def test_csv_has_header_and_all_state_variables(self):
        rows = simulate(days=0.5, step=0.25)
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "results.csv"
            write_csv(rows, output)
            content = output.read_text(encoding="utf-8")

        self.assertEqual(content.splitlines()[0], "dia,S,E,I,R,contaminacao")
        self.assertEqual(len(content.splitlines()), len(rows) + 1)


if __name__ == "__main__":
    unittest.main()
