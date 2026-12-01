import base64
import csv
import gzip
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unittest

try:
    import numpy as np
except ModuleNotFoundError:
    np = None

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
sys.path.insert(0, str(SCRIPTS))
if np is not None:
    from correlate_fields import fill_tensor
    from fourier_correlations import FOURIER_AXES
    from visualise_correlations import lag_range, visualise_correlations


@unittest.skipIf(np is None, "NumPy is required for field correlations")
class FieldCorrelationTest(unittest.TestCase):
    def test_fft_matches_direct_space_time_pairs(self):
        nt, ny, nx = 3, 3, 4
        values = np.full((3, nt, ny, nx), np.nan)
        values[0] = np.arange(nt * ny * nx).reshape(nt, ny, nx) * 0.125 - 2.0
        values[1, 0, 1, 3] = -5.0
        values[1, 1, 2, 0] = 4.0
        values[1, 2, 0, 2] = 1.5
        shape = (3, 3, 2 * nt - 1, ny, nx)
        covariance = np.empty(shape)
        counts = np.empty(shape, dtype=np.int64)
        fill_tensor(values, covariance, counts)

        expected = np.full(shape, np.nan)
        expected_counts = np.zeros(shape, dtype=np.int64)
        for a, b, it, iy, ix in np.ndindex(shape):
            lag, dy, dx = it - (nt - 1), iy - ny // 2, ix - nx // 2
            products = []
            for t, y, x in np.ndindex((nt, ny, nx)):
                if 0 <= t + lag < nt:
                    first = values[a, t, y, x]
                    second = values[b, t + lag, (y + dy) % ny, (x + dx) % nx]
                    if np.isfinite(first) and np.isfinite(second):
                        products.append(first * second)
            expected_counts[a, b, it, iy, ix] = len(products)
            if products:
                expected[a, b, it, iy, ix] = np.mean(products)
        np.testing.assert_array_equal(counts, expected_counts)
        np.testing.assert_allclose(covariance, expected, atol=1e-13, equal_nan=True)

    def test_cli_archives_and_excludes_partial_window(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        run = Path(temporary.name)
        fluctuations = run / "fluctuations"
        fields = fluctuations / "fields"
        fields.mkdir(parents=True)
        metadata = {
            "schema_version": 1, "field_values": "fluctuations",
            "fields": ["density", "velocity"], "window_s": 1.0,
            "domain_m": [-1, 1, 0, 1], "boundary_x": "periodic", "boundary_y": "periodic",
        }
        (fields / "metadata.json").write_text(json.dumps(metadata))
        with (fields / "windows.csv").open("w", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(["file", "time_start_s", "time_end_s"])
            for i, (start, end) in enumerate(((2, 3), (3, 4), (4, 4.5))):
                writer.writerow([f"window_{i}.csv", start, end])
        for i, density in enumerate((1.0, -2.0, 1000.0)):
            with (fields / f"window_{i}.csv").open("w", newline="") as stream:
                writer = csv.writer(stream)
                writer.writerow(["ix", "iy", "x_m", "y_m", "cell_width_m", "cell_height_m",
                                 "sample_count", "rho_per_m2", "u_x_m_per_s", "u_y_m_per_s"])
                writer.writerow([0, 0, -0.5, 0.5, 1, 1, 0 if i == 0 else 2, density, 3, -1])
                writer.writerow([1, 0, 0.5, 0.5, 1, 1, 2, -density, -1, 2])

        def run_cli(*args):
            subprocess.run([sys.executable, str(SCRIPTS / "correlate_fields.py"), *map(str, args)],
                           check=True, capture_output=True, text=True)

        run_cli(run)
        with np.load(fluctuations / "correlations_density.npz", allow_pickle=False) as tensor:
            self.assertEqual(tensor["covariance"].shape, (1, 1, 3, 1, 2))
            np.testing.assert_array_equal(tensor["lag_time_s"], [-1, 0, 1])
            np.testing.assert_array_equal(tensor["lag_x_m"], [-1, 0])
            np.testing.assert_allclose(tensor["covariance"][0, 0, :, 0, 1], [-2, 2.5, -2])
            self.assertEqual(tensor["pair_count"][0, 0, 1, 0, 1], 4)
            self.assertTrue(json.loads(tensor["metadata_json"].item())["dropped_final_partial_window"])

        run_cli(fluctuations, "--fields", "all")
        with np.load(fluctuations / "correlations_all.npz", allow_pickle=False) as tensor:
            self.assertEqual(tensor["covariance"].shape, (3, 3, 3, 1, 2))
            self.assertEqual(tensor["components"].tolist(), ["rho_per_m2", "u_x_m_per_s", "u_y_m_per_s"])
            self.assertEqual(tensor["pair_count"][0, 1, 1, 0, 1], 3)
            self.assertEqual(tensor["component_units"].tolist(), ["agents/m^2", "m/s", "m/s"])

        output = run / "component.npz"
        run_cli(run, "--fields", "u_y_m_per_s", "--output", output)
        with np.load(output, allow_pickle=False) as tensor:
            self.assertEqual(tensor["components"].tolist(), ["u_y_m_per_s"])
            self.assertEqual(tensor["pair_count"][0, 0, 1, 0, 1], 3)

        archive = fluctuations / "correlations_all.npz"
        viewer = visualise_correlations(archive, min_lag_s=-1, max_lag_s=0)
        html = viewer.read_text(encoding="utf-8")
        config = json.loads(re.search(r'id="viewer-config">([^<]+)</script>', html)[1])
        self.assertEqual(config["views"][0]["axes"][0]["values"], [-1.0, 0.0])
        payload = re.search(r'id="pair-0-0-1" [^>]*>([^<]+)</script>', html)[1]
        payload = gzip.decompress(base64.b64decode(payload))
        with np.load(archive, allow_pickle=False) as tensor:
            values = tensor["covariance"][0, 1, :2].ravel()
            counts = tensor["pair_count"][0, 1, :2].ravel()
            np.testing.assert_array_equal(np.frombuffer(payload, "<f8", count=4), values)
            np.testing.assert_array_equal(np.frombuffer(payload, "<u8", offset=32), counts)
        self.assertEqual(lag_range(np.arange(4) * 0.2, 0.6, 0.6), slice(3, 4))

    def test_viewer_switches_fourier_archives_and_preserves_complex_field_pairs(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        root = Path(temporary.name)
        lags = ("lag_time_s", "lag_y_m", "lag_x_m")
        space_axes = (lags[0], *FOURIER_AXES[1:])
        time_axes = (FOURIER_AXES[0], *lags[1:])
        cases = [
            ("spatial_spectrum", space_axes, np.array([[[True, False, True]]] * 4).reshape(2, 2, 3)),
            ("temporal_spectrum", time_axes, np.ones((2, 2, 3, 4), dtype=bool)),
            ("space_time_spectral_density", FOURIER_AXES, np.ones((2, 2), dtype=bool)),
        ]
        values = np.arange(-72, 72).reshape(2, 2, 3, 3, 4)
        spectrum = values + 0.5j * (values + 1)
        for key, axes, validity in cases:
            np.savez_compressed(
                root / f"{key}.npz", **{key: spectrum}, valid_transform=validity,
                axis_order=["component_a", "component_b", *axes],
                components=["u_x_m_per_s", "rho_per_m2"], component_units=["m/s", "agents/m^2"],
                **dict(zip(axes, ([-2, 0, 2], [-1, 0, 1], [-2, -1, 0, 1]))),
                metadata_json=json.dumps({"measure_units": "m^2 s", "time_exponent": "-i * omega * lag_time"}),
            )
        subprocess.run(
            [sys.executable, str(SCRIPTS / "visualise_correlations.py"),
             *(str(root / f"{key}.npz") for key, _, _ in cases), "--min-lag-s", "0"],
            check=True, capture_output=True, text=True,
        )
        html = (root / "correlation_explorer.html").read_text(encoding="utf-8")
        config = json.loads(re.search(r'id="viewer-config">([^<]+)</script>', html)[1])
        views = config["views"]
        self.assertEqual([view["mode"] for view in views], [case[0] for case in cases])
        self.assertEqual([view["defaultSliceAxis"] for view in views], [0, 0, 1])
        self.assertEqual(views[0]["axes"][0]["values"], [0, 2])
        self.assertEqual(views[1]["axes"][0]["values"], [-2, 0, 2])
        for index, (_, axes, _) in enumerate(cases):
            view = views[index]
            self.assertEqual([axis["key"] for axis in view["axes"]], list(axes))
            self.assertEqual(view["components"], ["u_x_m_per_s", "rho_per_m2"])
            payload = re.search(rf'id="pair-{index}-0-1" [^>]*>([^<]+)</script>', html)[1]
            real, imaginary = np.split(np.frombuffer(gzip.decompress(base64.b64decode(payload)), "<f8"), 2)
            expected = spectrum[0, 1].copy()
            if index == 0:
                expected = expected[1:]
                expected[0] = complex(np.nan, np.nan)
            np.testing.assert_array_equal(real, expected.real.ravel())
            np.testing.assert_array_equal(imaginary, expected.imag.ravel())


if __name__ == "__main__":
    unittest.main()
