import csv
import json
import math
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from fluctuation_fields import create_fluctuations
from visualise_fields import load_run, plot_scales, read_window, visualise


class FluctuationFieldsTest(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.run = Path(temporary.name)
        fields = self.run / "fields"
        fields.mkdir()
        (self.run / "summary.txt").write_text("scenario: unidirectional\nagents: 3\n")
        metadata = {
            "schema_version": 1, "fields": ["density", "velocity", "polarisation"],
            "domain_m": [0, 3, 0, 1], "boundary_x": "periodic", "boundary_y": "periodic",
        }
        (fields / "metadata.json").write_text(json.dumps(metadata))
        with (fields / "windows.csv").open("w", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(["file", "time_start_s", "time_end_s"])
            for i, (start, end) in enumerate([(0, 1), (1, 2), (2, 4)]):
                writer.writerow([f"window_{i}.csv", start, end])
        samples = [
            [(1, 1, 100, -100, 1, -1, 0), (1, 1, 100, -100, 1, -1, 0)],
            [(2, 2, 1, 0.5, 1, 1, 0), (0.5, 8, 3, -0.5, 0, 0, 0)],
            [(0, 0, 100, -100, 1, -1, 0), (1.5, 3, 5, 1.5, 0.5, 0, 0.5)],
        ]
        for i, rows in enumerate(samples):
            with (fields / f"window_{i}.csv").open("w", newline="") as stream:
                writer = csv.writer(stream)
                writer.writerow(["ix", "iy", "x_m", "y_m", "cell_width_m", "cell_height_m",
                                 "effective_samples", "rho_per_m2", "sample_count", "u_x_m_per_s",
                                 "u_y_m_per_s", "polarisation", "polarisation_x", "polarisation_y"])
                writer.writerow([0, 0, 0.5, 0.5, 1, 1, 1.3, *rows[0]])
                writer.writerow([1, 0, 2, 0.5, 2, 1, 2.2, *rows[1]])

    def test_weighted_means_and_residuals(self):
        output = create_fluctuations(self.run, start_time_s=0.5)
        metadata, windows = load_run(output)
        self.assertEqual([(w.start, w.end) for w in windows], [(1, 2), (2, 4)])
        self.assertEqual(metadata["field_values"], "fluctuations")
        means = metadata["mean_subtraction"]["means"]
        # Supported cells have area × duration weights 1, 2 and 4.
        self.assertAlmostEqual(means["u_x_m_per_s"], 27 / 7)
        self.assertAlmostEqual(means["u_y_m_per_s"], 5.5 / 7)
        self.assertAlmostEqual(means["polarisation_x"], 1 / 7)
        self.assertAlmostEqual(means["polarisation_y"], 2 / 7)
        self.assertAlmostEqual(means["polarisation"], 3 / 7)
        self.assertEqual(means["rho_per_m2"], 1)

        first, second = [read_window(window.path, metadata["fields"]) for window in windows]
        for rows in (first, second):
            self.assertAlmostEqual(sum(row["rho_per_m2"] * row["cell_width_m"] for row in rows), 0)
        self.assertAlmostEqual(first[0]["u_x_m_per_s"], 1 - 27 / 7)
        self.assertAlmostEqual(second[1]["polarisation"], 0.5 - 3 / 7)
        self.assertAlmostEqual(second[1]["polarisation_y"], 0.5 - 2 / 7)
        self.assertEqual(second[0]["rho_per_m2"], -1)
        self.assertTrue(math.isnan(second[0]["u_x_m_per_s"]))
        self.assertTrue(math.isnan(second[0]["polarisation"]))
        with windows[0].path.open(newline="") as stream:
            self.assertEqual(next(csv.DictReader(stream))["effective_samples"], "1.3")

        colour_limits, arrow_limits = plot_scales(windows, metadata["fields"], fluctuations=True)
        self.assertAlmostEqual(colour_limits["velocity"], 27 / 7 - 1)
        self.assertGreater(arrow_limits["velocity"], colour_limits["velocity"])
        viewer, count = visualise(output)
        self.assertEqual(count, 2)
        self.assertIn("fluctuations", viewer.read_text())
        frame = (viewer.parent / "frame_000000.svg").read_text()
        self.assertIn("Δuₓ (m/s)", frame)
        self.assertIn("ΔP", frame)

    def test_empty_selection(self):
        with self.assertRaisesRegex(ValueError, "no saved window"):
            create_fluctuations(self.run, start_time_s=3)


if __name__ == "__main__":
    unittest.main()
