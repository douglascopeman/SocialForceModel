import json
from pathlib import Path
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
    from fourier_correlations import AXIS_ORDER, save_fourier


@unittest.skipIf(np is None, "NumPy is required for Fourier correlations")
class FourierCorrelationTest(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.archive = Path(temporary.name) / "correlations.npz"
        self.dt, self.dy, self.dx = 0.25, 0.6, 0.35
        self.time = np.arange(-2, 3) * self.dt
        self.y = np.arange(-1, 2) * self.dy
        self.x = np.arange(-2, 2) * self.dx
        self.values = np.random.default_rng(123).normal(size=(2, 2, 5, 3, 4))
        self.counts = np.ones(self.values.shape, dtype=np.int64)

    def write_archive(self):
        np.savez_compressed(
            self.archive, covariance=self.values, pair_count=self.counts,
            components=["rho_per_m2", "u_x_m_per_s"], component_units=["agents/m^2", "m/s"],
            axis_order=AXIS_ORDER, lag_time_s=self.time, lag_y_m=self.y, lag_x_m=self.x,
            metadata_json=json.dumps({"source_field_metadata": {
                "window_s": self.dt, "domain_m": [0, 2, 0, 3],
            }}),
        )

    def test_cli_transforms_match_direct_sums(self):
        self.write_archive()
        omega = np.arange(-2, 3) * (2 * np.pi / (5 * self.dt))
        ky = np.arange(-1, 2) * (2 * np.pi / (3 * self.dy))
        kx = np.arange(-2, 2) * (2 * np.pi / (4 * self.dx))
        time_kernel = np.exp(1j * np.outer(omega, self.time)) * self.dt
        y_kernel = np.exp(-1j * np.outer(ky, self.y)) * self.dy
        x_kernel = np.exp(-1j * np.outer(kx, self.x)) * self.dx
        cases = [
            ((), "space_time_spectral_density",
             np.einsum("ft,py,qx,abtyx->abfpq", time_kernel, y_kernel, x_kernel, self.values),
             ("omega_rad_per_s", "k_y_rad_per_m", "k_x_rad_per_m"), (omega, ky, kx)),
            (("--space",), "spatial_spectrum",
             np.einsum("py,qx,abtyx->abtpq", y_kernel, x_kernel, self.values),
             ("lag_time_s", "k_y_rad_per_m", "k_x_rad_per_m"), (self.time, ky, kx)),
            (("--time",), "temporal_spectrum",
             np.einsum("ft,abtyx->abfyx", time_kernel, self.values),
             ("omega_rad_per_s", "lag_y_m", "lag_x_m"), (omega, self.y, self.x)),
        ]
        for flags, quantity, expected, axes, coordinates in cases:
            with self.subTest(quantity=quantity):
                subprocess.run(
                    [sys.executable, str(SCRIPTS / "fourier_correlations.py"), str(self.archive), *flags],
                    check=True, capture_output=True, text=True,
                )
                path = self.archive.with_name(f"correlations_{quantity}.npz")
                with np.load(path, allow_pickle=False) as result:
                    self.assertEqual(result["axis_order"].tolist(), [*AXIS_ORDER[:2], *axes])
                    for name, coordinate in zip(axes, coordinates):
                        np.testing.assert_allclose(result[name], coordinate, atol=1e-13)
                    np.testing.assert_allclose(result[quantity], expected, atol=1e-13)
                    self.assertTrue(result["valid_transform"].all())

    def test_missing_lags_invalidate_only_affected_transforms(self):
        self.counts[0, 1, 0, 1, 2] = 0
        self.values[1, 0, 4, 2, 3] = np.nan
        self.write_archive()
        with np.load(save_fourier(self.archive, time=False), allow_pickle=False) as result:
            valid = np.ones((2, 2, 5), dtype=bool)
            valid[0, 1, 0] = valid[1, 0, 4] = False
            np.testing.assert_array_equal(result["valid_transform"], valid)
            np.testing.assert_array_equal(np.isnan(result["spatial_spectrum"]),
                                          np.broadcast_to(~valid[..., None, None], self.values.shape))
        with np.load(save_fourier(self.archive, space=False), allow_pickle=False) as result:
            valid = np.ones((2, 2, 3, 4), dtype=bool)
            valid[0, 1, 1, 2] = valid[1, 0, 2, 3] = False
            np.testing.assert_array_equal(result["valid_transform"], valid)
            np.testing.assert_array_equal(np.isnan(result["temporal_spectrum"]),
                                          np.broadcast_to(~valid[:, :, None], self.values.shape))
        with np.load(save_fourier(self.archive), allow_pickle=False) as result:
            np.testing.assert_array_equal(result["valid_transform"], [[True, False], [False, True]])
            self.assertTrue(np.isnan(result["space_time_spectral_density"][0, 1]).all())

    def test_singleton_lags_use_physical_spacing_from_metadata(self):
        self.time = self.y = self.x = np.array([0.0])
        self.values = np.full((2, 2, 1, 1, 1), 2.0)
        self.counts = np.ones(self.values.shape, dtype=np.int64)
        self.write_archive()
        with np.load(save_fourier(self.archive), allow_pickle=False) as result:
            for name in ("omega_rad_per_s", "k_y_rad_per_m", "k_x_rad_per_m"):
                np.testing.assert_array_equal(result[name], [0.0])
            np.testing.assert_allclose(result["space_time_spectral_density"], 2 * self.dt * 2 * 3)


if __name__ == "__main__":
    unittest.main()
