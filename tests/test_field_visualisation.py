import csv
import json
import math
from pathlib import Path
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from visualise_fields import load_run, plot_scales, read_window, render_svg, visualise


class FieldVisualisationTest(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.run = Path(self.temporary.name)
        fields = self.run / "fields"
        fields.mkdir()
        metadata = {
            "schema_version": 1, "domain_m": [-1, 1.5, -1, 1],
            "fields": ["density", "velocity", "polarisation"],
            "kernel_width_m": 0.5, "boundary_x": "periodic", "boundary_y": "walls",
        }
        (fields / "metadata.json").write_text(json.dumps(metadata))
        with (fields / "windows.csv").open("w", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(["file", "time_start_s", "time_end_s"])
            for index in range(2):
                writer.writerow([f"window_{index:06d}.csv", index, index + 1])
        for index, density in enumerate([1, 9]):
            with (fields / f"window_{index:06d}.csv").open("w", newline="") as stream:
                writer = csv.writer(stream)
                writer.writerow(["ix", "iy", "x_m", "y_m", "cell_width_m", "cell_height_m", "sample_count",
                                 "rho_per_m2", "u_x_m_per_s", "u_y_m_per_s", "polarisation", "polarisation_x", "polarisation_y"])
                writer.writerow([0, 0, -0.5, 0, 1, 2, 1, density, 3, 4, 1, 0, 1])
                writer.writerow([1, 0, 0.75, 0, 1.5, 2, 0, 0, math.nan, math.nan, math.nan, math.nan, math.nan])
        # Stale files outside the index must not affect scales or the rendered series.
        (fields / "window_999999.csv").write_text("stale unrelated output")

    def test_scales_geometry_direction_and_undefined_cells(self):
        metadata, windows = load_run(self.run)
        fields = metadata["fields"]
        maxima, _ = plot_scales(windows, fields)
        self.assertEqual(maxima, {"density": 9, "velocity": 5, "polarisation": 1})
        rows = read_window(windows[0].path, fields)
        root = ET.fromstring(render_svg(rows, windows[0], metadata, fields, maxima, "test <run>", 1))
        namespace = {"svg": "http://www.w3.org/2000/svg"}
        cells = [rect for rect in root.findall(".//svg:rect", namespace) if rect.get("height") == "312.0000"]
        self.assertEqual(len(cells), 6)
        self.assertAlmostEqual(float(cells[1].get("width")) / float(cells[0].get("width")), 1.5)
        self.assertEqual(cells[3].get("fill"), "#e2e8f0", "unsupported velocity is gray")
        self.assertEqual(cells[5].get("fill"), "#e2e8f0", "unsupported polarisation is gray")
        arrows = [line for line in root.findall(".//svg:line", namespace) if line.get("marker-end")]
        self.assertEqual(len(arrows), 2)
        for arrow in arrows:
            self.assertLess(float(arrow.get("y2")), float(arrow.get("y1")), "positive y points upward")
        self.assertGreater(float(arrows[0].get("x2")), float(arrows[0].get("x1")), "positive x points right")

    def test_viewer_field_selection_and_stride(self):
        viewer, count = visualise(self.run, fields=["density"], every=2)
        self.assertEqual(count, 1)
        self.assertTrue(viewer.is_file())
        self.assertIn("frame_000000.svg", viewer.read_text())
        self.assertFalse((viewer.parent / "frame_000001.svg").exists())
        self.assertNotIn("Mean velocity", (viewer.parent / "frame_000000.svg").read_text())
        self.assertIn("<button id=\"play\">", viewer.read_text())

    def test_bad_inputs(self):
        for options in ({"every": 0}, {"arrow_stride": -1}, {"fields": ["unknown"]}):
            with self.subTest(options=options), self.assertRaises(ValueError):
                visualise(self.run, **options)
        metadata, windows = load_run(self.run)
        windows[0].path.write_text("ix,iy\n0,0\n")
        with self.assertRaisesRegex(ValueError, "missing columns"):
            plot_scales(windows, metadata["fields"])


if __name__ == "__main__":
    unittest.main()
