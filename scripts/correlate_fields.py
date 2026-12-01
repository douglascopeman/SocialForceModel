#!/usr/bin/env python3
"""Calculate the space and time correlation tensor of saved fluctuation fields."""

import argparse
import json
import math
from pathlib import Path
import tempfile

try:
    import numpy as np
except ModuleNotFoundError:
    raise SystemExit("correlate_fields.py requires NumPy")

from visualise_fields import FIELD_COLUMNS, load_run, read_window


UNITS = {"density": "agents/m^2", "velocity": "m/s", "polarisation": "1"}
COLUMN_UNITS = {column: UNITS[field] for field, columns in FIELD_COLUMNS.items() for column in columns}
AXIS_ORDER = ("component_a", "component_b", "lag_time_s", "lag_y_m", "lag_x_m")
SPACETIME_AXES = (0, 1, 2)


def select_components(available, selection):
    available_columns = {
        column: field for field in available for column in FIELD_COLUMNS[field]
    }
    if tuple(selection) == ("all",):
        return list(available_columns), list(available)

    columns = []
    for name in selection:
        if name in available:
            columns.extend(FIELD_COLUMNS[name])
        elif name in available_columns:
            columns.append(name)
        else:
            raise ValueError(f"{name!r} is unavailable; choose a saved field or component, or use 'all' alone")
    columns = list(dict.fromkeys(columns))
    if not columns:
        raise ValueError("select at least one field")
    return columns, list(dict.fromkeys(available_columns[column] for column in columns))


def complete_windows(windows, width):
    if not math.isfinite(width) or width <= 0:
        raise ValueError("window_s in field metadata must be finite and positive")
    tolerance = max(width * 1e-9, 16 * math.ulp(max(abs(windows[0].start), abs(windows[-1].end))))
    last_duration = windows[-1].end - windows[-1].start
    if last_duration < width - tolerance:
        windows = windows[:-1]
    if not windows:
        raise ValueError("correlations require at least one complete window")

    previous_end = windows[0].start
    for window in windows:
        if (abs(window.end - window.start - width) > tolerance
                or abs(window.start - previous_end) > tolerance):
            raise ValueError("time lags require consecutive windows with the same duration")
        previous_end = window.end
    return windows


def load_values(windows, domain, columns, fields):
    """Load an array indexed by component, window, y cell, and x cell."""
    first_rows = read_window(windows[0].path, fields)
    nx = 1 + max(row["ix"] for row in first_rows)
    ny = 1 + max(row["iy"] for row in first_rows)
    xmin, xmax, ymin, ymax = domain
    dx, dy = (xmax - xmin) / nx, (ymax - ymin) / ny
    x_tolerance = max(dx * 1e-9, 8 * math.ulp(max(abs(xmin), abs(xmax))))
    y_tolerance = max(dy * 1e-9, 8 * math.ulp(max(abs(ymin), abs(ymax))))

    def validate_size(rows, path):
        if len(rows) != nx * ny:
            raise ValueError(f"{path}: expected a complete rectangular grid of {ny} by {nx} cells")

    validate_size(first_rows, windows[0].path)
    values = np.empty((len(columns), len(windows), ny, nx), dtype=np.float64)
    for time, window in enumerate(windows):
        rows = first_rows if time == 0 else read_window(window.path, fields)
        validate_size(rows, window.path)
        for row in rows:
            ix, iy = row["ix"], row["iy"]
            if (ix >= nx or iy >= ny
                    or abs(row["cell_width_m"] - dx) > x_tolerance
                    or abs(row["cell_height_m"] - dy) > y_tolerance
                    or abs(row["x_m"] - (xmin + (ix + 0.5) * dx)) > x_tolerance
                    or abs(row["y_m"] - (ymin + (iy + 0.5) * dy)) > y_tolerance):
                raise ValueError(f"{window.path}: use a uniform grid that tiles the periodic domain")
            values[:, time, iy, ix] = [
                row[column] if row["sample_count"] or column in FIELD_COLUMNS["density"] else np.nan
                for column in columns
            ]
    return values, dx, dy


def lagged_sum(first, second, padded_shape):
    product = np.conjugate(first)
    product *= second
    shifted = np.fft.irfftn(product, s=padded_shape, axes=SPACETIME_AXES)
    # The extra sample at time lag -nt has no overlap and is outside the requested lags.
    return np.fft.fftshift(shifted, axes=SPACETIME_AXES)[1:]


def fill_tensor(values, covariance, pair_count):
    """Calculate pair averages of a(t,y,x) * b(t+lag,y+dy,x+dx)."""
    components, nt, ny, nx = values.shape
    padded_shape = (2 * nt, ny, nx)
    spectra = []
    mask_spectra = []
    for component in values:
        valid = np.isfinite(component)
        spectra.append(np.fft.rfftn(np.where(valid, component, 0.0), s=padded_shape, axes=SPACETIME_AXES))
        mask_spectra.append(None if valid.all() else np.fft.rfftn(valid, s=padded_shape, axes=SPACETIME_AXES))
    complete_spectrum = None
    if any(mask is None for mask in mask_spectra) and any(mask is not None for mask in mask_spectra):
        complete_spectrum = np.fft.rfftn(np.ones((nt, ny, nx), dtype=bool), s=padded_shape, axes=SPACETIME_AXES)

    time_lags = np.arange(1 - nt, nt)
    full_counts = np.broadcast_to(((nt - np.abs(time_lags)) * ny * nx)[:, None, None], (2 * nt - 1, ny, nx))
    # For an even-sized axis the half-box lag is its own inverse.
    opposite_y = (2 * (ny // 2) - np.arange(ny)) % ny
    opposite_x = (2 * (nx // 2) - np.arange(nx)) % nx
    for first in range(components):
        for second in range(first, components):
            sums = lagged_sum(spectra[first], spectra[second], padded_shape)
            first_mask, second_mask = mask_spectra[first], mask_spectra[second]
            if first_mask is None and second_mask is None:
                counts = full_counts
            else:
                if first_mask is None:
                    first_mask = complete_spectrum
                if second_mask is None:
                    second_mask = complete_spectrum
                counts = np.rint(lagged_sum(first_mask, second_mask, padded_shape)).astype(np.int64)
            # Use one per-pair buffer so the full tensor can live on disk.
            average = np.full(sums.shape, np.nan)
            np.divide(sums, counts, out=average, where=counts > 0)
            covariance[first, second] = average
            pair_count[first, second] = counts
            if first != second:
                covariance[second, first] = average[::-1, opposite_y[:, None], opposite_x]
                pair_count[second, first] = counts[::-1, opposite_y[:, None], opposite_x]


def save_tensor(output, values, axes):
    components, nt, ny, nx = values.shape
    shape = (components, components, 2 * nt - 1, ny, nx)
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".correlation-", dir=output.parent) as directory:
        staged = Path(directory)
        covariance = np.lib.format.open_memmap(staged / "covariance.npy", mode="w+", dtype=np.float64, shape=shape)
        pair_count = np.lib.format.open_memmap(staged / "pair_count.npy", mode="w+", dtype=np.int64, shape=shape)
        fill_tensor(values, covariance, pair_count)
        archive = staged / "tensor.npz"
        np.savez_compressed(archive, covariance=covariance, pair_count=pair_count, **axes)
        del covariance, pair_count
        archive.replace(output)
    return shape


def correlate(run_directory, selection=("density",), output=None):
    directory = Path(run_directory)
    if (directory / "fluctuations" / "fields" / "metadata.json").is_file():
        directory = directory / "fluctuations"
    metadata, windows = load_run(directory)
    if metadata.get("field_values") != "fluctuations":
        raise ValueError("generate the fluctuation fields with scripts/fluctuation_fields.py first")
    if metadata["boundary_x"] != "periodic" or metadata["boundary_y"] != "periodic":
        raise ValueError("spatial correlations currently require periodic boundaries on both axes")
    columns, fields = select_components(metadata["fields"], selection)
    window_width = metadata["window_s"]
    used = complete_windows(windows, window_width)
    values, dx, dy = load_values(used, metadata["domain_m"], columns, fields)
    _, nt, ny, nx = values.shape
    description = {
        "schema_version": 1,
        "definition": "mean of a(t,y,x) * b(t+lag_time,y+lag_y,x+lag_x) over valid pairs",
        "first_window_start_s": used[0].start,
        "last_window_end_s": used[-1].end,
        "number_of_windows": nt,
        "dropped_final_partial_window": len(used) != len(windows),
        "source_field_metadata": metadata,
    }
    axes = {
        "components": columns,
        "component_units": [COLUMN_UNITS[column] for column in columns],
        "axis_order": AXIS_ORDER,
        "lag_time_s": np.arange(1 - nt, nt) * window_width,
        "lag_y_m": (np.arange(ny) - ny // 2) * dy,
        "lag_x_m": (np.arange(nx) - nx // 2) * dx,
        "metadata_json": json.dumps(description, allow_nan=False),
    }
    if output is None:
        output = directory / ("correlations_" + "-".join(selection) + ".npz")
    output = Path(output)
    if output.suffix != ".npz":
        raise ValueError("output filename must end in .npz")
    return output, save_tensor(output, values, axes)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_directory", type=Path, help="Simulation run or its fluctuations directory")
    parser.add_argument("--fields", nargs="+", default=["density"],
                        help="Saved field groups, CSV component names, or 'all' (default: density)")
    parser.add_argument("--output", type=Path, help="Override fluctuations/correlations_<fields>.npz")
    args = parser.parse_args()
    try:
        output, shape = correlate(args.run_directory, args.fields, args.output)
    except (OSError, ValueError, KeyError, TypeError) as error:
        parser.exit(1, f"error: {error}\n")
    print(f"Saved correlation tensor {shape} to {output.resolve()}")


if __name__ == "__main__":
    main()
