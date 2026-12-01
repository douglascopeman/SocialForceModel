#!/usr/bin/env python3
"""Fourier transform saved correlations in space, time, or both."""

import argparse
import json
import math
from pathlib import Path
import tempfile

try:
    import numpy as np
except ModuleNotFoundError:
    raise SystemExit("fourier_correlations.py requires NumPy")

from correlate_fields import AXIS_ORDER


FOURIER_AXES = ("omega_rad_per_s", "k_y_rad_per_m", "k_x_rad_per_m")


def lag_spacing(name, coordinates, source_metadata):
    n = coordinates.size
    if n > 1:
        step = (float(coordinates[-1]) - float(coordinates[0])) / (n - 1)
    elif name == "lag_time_s":
        step = float(source_metadata["window_s"])
    else:
        xmin, xmax, ymin, ymax = source_metadata["domain_m"]
        step = xmax - xmin if name == "lag_x_m" else ymax - ymin
    if not math.isfinite(step) or step <= 0:
        raise ValueError(f"{name} requires a finite positive lag spacing")
    expected = (np.arange(n) - n // 2) * step
    if not np.allclose(coordinates, expected, rtol=1e-9, atol=step * 1e-9):
        raise ValueError(f"{name} must use a uniform grid centred at zero lag")
    return step


def transform_pair(values, counts, steps):
    """Transform selected axes of one array indexed by time lag, y lag and x lag."""
    axes = tuple(steps)
    complete = np.all(np.isfinite(values) & (counts > 0), axis=axes, keepdims=True)
    # Mask whole transforms with missing inputs. The temporary zeros never enter a saved spectrum.
    shifted = np.fft.ifftshift(np.where(complete, values, 0.0), axes=axes)
    if 1 in steps:
        shifted = np.fft.fftn(shifted, axes=(1, 2))
    if 0 in steps:
        # Use the positive time exponent without the usual 1/N inverse-transform factor.
        shifted = np.fft.ifft(shifted, axis=0, norm="forward")
    spectrum = np.fft.fftshift(shifted, axes=axes)
    spectrum *= math.prod(steps.values())
    np.copyto(spectrum, complex(math.nan, math.nan), where=~complete)
    return spectrum, np.squeeze(complete, axis=axes)


def save_fourier(archive, space=True, time=True, output=None):
    if not (space or time):
        raise ValueError("select at least one transform")
    if space and time:
        quantity, measure_units = "space_time_spectral_density", "m^2 s"
    elif space:
        quantity, measure_units = "spatial_spectrum", "m^2"
    else:
        quantity, measure_units = "temporal_spectrum", "s"
    archive = Path(archive)
    if output is None:
        output = archive.with_name(f"{archive.stem}_{quantity}.npz")
    output = Path(output)
    if output.suffix != ".npz" or output.resolve() == archive.resolve():
        raise ValueError("choose a separate .npz file for the output")

    with np.load(archive, allow_pickle=False) as data:
        if tuple(data["axis_order"].tolist()) != AXIS_ORDER:
            raise ValueError("unsupported correlation tensor axis order")
        values, counts = data["covariance"], data["pair_count"]
        components, units = data["components"], data["component_units"]
        if components.ndim != 1 or components.size == 0 or units.shape != components.shape:
            raise ValueError("expected one unit per component")
        lag_axes = [np.asarray(data[name], dtype=np.float64) for name in AXIS_ORDER[2:]]
        expected = (components.size, components.size, *(axis.size for axis in lag_axes))
        if values.shape != expected or counts.shape != expected:
            raise ValueError("covariance and pair_count must match the declared axes")
        if not np.issubdtype(counts.dtype, np.integer) or np.any(counts < 0):
            raise ValueError("pair_count must contain nonnegative integers")
        if any(axis.ndim != 1 or not axis.size or not np.isfinite(axis).all() for axis in lag_axes):
            raise ValueError("lag axes must be finite, nonempty vectors")
        source = json.loads(data["metadata_json"].item())

    axis_order = list(AXIS_ORDER[:2])
    valid_axis_order = axis_order.copy()
    valid_shape = list(values.shape[:2])
    coordinates = {}
    steps = {}
    for i, (enabled, axis) in enumerate(zip((time, space, space), lag_axes)):
        lag_name = AXIS_ORDER[2 + i]
        if enabled:
            step = lag_spacing(lag_name, axis, source.get("source_field_metadata", {}))
            steps[i] = step
            name = FOURIER_AXES[i]
            coordinates[name] = 2.0 * np.pi * np.fft.fftshift(np.fft.fftfreq(axis.size, d=step))
        else:
            name = lag_name
            coordinates[name] = axis
            valid_axis_order.append(name)
            valid_shape.append(axis.size)
        axis_order.append(name)

    metadata = {
        "schema_version": 1,
        "quantity": quantity,
        "source_archive": archive.name,
        "source_correlation_metadata": source,
        "space_exponent": "-i * (k_x * lag_x + k_y * lag_y)" if space else None,
        "time_exponent": "+i * omega * lag_time" if time else None,
        "normalisation": "multiply the discrete sum by the lag spacing on each transformed axis",
        "lag_spacings": {AXIS_ORDER[2 + i]: step for i, step in steps.items()},
        "measure_units": measure_units,
        "missing_lags": "a transform with any nonfinite covariance or zero pair count is undefined",
    }
    valid = np.empty(valid_shape, dtype=bool)
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".fourier-", dir=output.parent) as directory:
        staged = Path(directory)
        spectrum = np.lib.format.open_memmap(
            staged / "spectrum.npy", mode="w+", dtype=np.complex128, shape=values.shape,
        )
        for first, second in np.ndindex(values.shape[:2]):
            spectrum[first, second], valid[first, second] = transform_pair(
                values[first, second], counts[first, second], steps,
            )
        packed = staged / "spectrum.npz"
        np.savez_compressed(
            packed, **{quantity: spectrum}, **coordinates,
            components=components, component_units=units, axis_order=axis_order,
            valid_transform=valid, valid_transform_axis_order=valid_axis_order,
            metadata_json=json.dumps(metadata, allow_nan=False),
        )
        del spectrum
        packed.replace(output)
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help="Correlation tensor saved as .npz")
    parser.add_argument("--space", action="store_true", help="Transform the two spatial lag axes")
    parser.add_argument("--time", action="store_true", help="Transform the time lag axis")
    parser.add_argument("--output", type=Path, help="Output .npz path (default: beside the input)")
    parser.epilog = "With no transform flags, both space and time are transformed."
    args = parser.parse_args()
    both = not (args.space or args.time)
    try:
        output = save_fourier(args.archive, space=args.space or both, time=args.time or both, output=args.output)
    except (OSError, KeyError, ValueError, TypeError) as error:
        parser.exit(1, f"error: {error}\n")
    print(f"Saved {output.resolve()}")


if __name__ == "__main__":
    main()
