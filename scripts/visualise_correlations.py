#!/usr/bin/env python3
"""Build an offline explorer from correlation and Fourier correlation archives."""

import argparse
import base64
import gzip
import json
import math
from dataclasses import dataclass
from pathlib import Path
import tempfile

try:
    import numpy as np
except ModuleNotFoundError:
    raise SystemExit("visualise_correlations.py requires NumPy")

from correlate_fields import AXIS_ORDER
from fourier_correlations import FOURIER_AXES
from visualise_fields import PALETTE, SIGNED_PALETTE


TEMPLATE = Path(__file__).with_name("correlation_viewer.html")
SPECTRUM = "space_time_spectral_density"
LAG_AXES = AXIS_ORDER[2:]
MODES = {
    "covariance": ("Lag correlations", LAG_AXES, 0),
    "spatial_spectrum": ("Spatial Fourier", (LAG_AXES[0], *FOURIER_AXES[1:]), 0),
    "temporal_spectrum": ("Temporal Fourier", (FOURIER_AXES[0], *LAG_AXES[1:]), 0),
    SPECTRUM: ("Space time spectral density", FOURIER_AXES, 1),
}
AXIS_LABELS = {
    "lag_time_s": ("Time lag", "τ", "s"),
    "lag_y_m": ("Transverse separation", "Δy", "m"),
    "lag_x_m": ("Streamwise separation", "Δx", "m"),
    "omega_rad_per_s": ("Angular frequency", "ω", "rad/s"),
    "k_y_rad_per_m": ("Transverse wave number", "kᵧ", "rad/m"),
    "k_x_rad_per_m": ("Streamwise wave number", "kₓ", "rad/m"),
}


@dataclass
class View:
    archive: Path
    key: str
    shape: tuple
    time_selection: slice
    config: dict


def lag_axis(data, name, require_zero=False):
    axis = np.asarray(data[name], dtype=np.float64)
    if axis.ndim != 1 or axis.size == 0 or not np.isfinite(axis).all() or np.any(np.diff(axis) <= 0):
        raise ValueError(f"{name} must contain finite, strictly increasing coordinates")
    if require_zero and not np.any(axis == 0):
        raise ValueError(f"{name} must include zero")
    spacing = np.diff(axis)
    if spacing.size and not np.allclose(spacing, spacing[0], rtol=1e-9, atol=0):
        raise ValueError(f"{name} must be uniformly spaced")
    return axis


def lag_range(time, minimum, maximum):
    if any(bound is not None and not math.isfinite(bound) for bound in (minimum, maximum)):
        raise ValueError("lag bounds must be finite")
    if minimum is not None and maximum is not None and minimum > maximum:
        raise ValueError("--min-lag-s must be <= --max-lag-s")
    # Include a requested endpoint such as 0.6 when it was saved as 3 * 0.2.
    tolerance = 4 * math.ulp(float(max(abs(time[0]), abs(time[-1]))))
    start = 0 if minimum is None else np.searchsorted(time, minimum - tolerance)
    stop = time.size if maximum is None else np.searchsorted(time, maximum + tolerance, side="right")
    if start >= stop:
        raise ValueError("no saved time lag falls in the requested range")
    return slice(start, stop)


def encode_pair(values, counts=None):
    valid = np.isfinite(values)
    packed = values.real.astype("<f8", copy=False).tobytes()
    limits = []
    if counts is not None:
        valid &= counts > 0
        packed += counts.astype("<u8", copy=False).tobytes()
    else:
        packed += values.imag.astype("<f8", copy=False).tobytes()
    limits.append(float(np.max(np.abs(values.real[valid]), initial=0.0)))
    if counts is None:
        limits.extend(float(np.max(np.abs(part[valid]), initial=0.0)) for part in (values.imag, values))
    return limits, bool(valid.any()), base64.b64encode(gzip.compress(packed, compresslevel=3, mtime=0)).decode("ascii")


def write_viewer(output, views):
    header, _, footer = TEMPLATE.read_text(encoding="utf-8").partition("<!-- PAIR_DATA -->")
    config = {"views": [view.config for view in views], "signedPalette": SIGNED_PALETTE, "magnitudePalette": PALETTE}
    config_json = json.dumps(config, ensure_ascii=False, allow_nan=False).replace("<", "\\u003c")
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".correlation-viewer-", dir=output.parent) as directory:
        staged = Path(directory) / "viewer.html"
        with staged.open("w", encoding="utf-8") as stream:
            stream.write(header.replace("<!-- VIEWER_CONFIG -->", config_json))
            for index, view in enumerate(views):
                for first, second, values, counts in archive_pairs(view):
                    limits, available, payload = encode_pair(values, counts)
                    maxima = ",".join(str(limit) for limit in limits)
                    stream.write(
                        f'<script type="application/octet-stream" id="pair-{index}-{first}-{second}" '
                        f'data-limits="{maxima}" data-available="{int(available)}">{payload}</script>\n'
                    )
            stream.write(footer)
        staged.replace(output)
    return output


def describe_archive(archive, min_lag_s, max_lag_s):
    """Read labels and coordinates without loading the full tensor."""

    with np.load(archive, allow_pickle=False) as data:
        matches = [key for key in MODES if key in data.files]
        if len(matches) != 1:
            raise ValueError(f"{archive}: expected one correlation or Fourier tensor")
        key = matches[0]
        title, axis_keys, default_slice = MODES[key]
        if data["axis_order"].tolist() != [*AXIS_ORDER[:2], *axis_keys]:
            raise ValueError(f"{archive}: unexpected axis order for {key}")
        components = data["components"].tolist()
        units = data["component_units"].tolist()
        if (not isinstance(components, list) or not components
                or not isinstance(units, list) or len(units) != len(components)):
            raise ValueError("components and component_units must describe the same nonempty axis")
        axes = [lag_axis(data, name, require_zero=name != "lag_time_s") for name in axis_keys]
        metadata = json.loads(data["metadata_json"].item())

    selection = lag_range(axes[0], min_lag_s, max_lag_s) if axis_keys[0] == "lag_time_s" else slice(None)
    shape = (len(components), len(components), *(axis.size for axis in axes))
    correlation_metadata = metadata if key == "covariance" else metadata.get("source_correlation_metadata", {})
    source = correlation_metadata.get("source_field_metadata", {})
    domain = source.get("domain_m")
    fallback = {"lag_y_m": domain[3] - domain[2], "lag_x_m": domain[1] - domain[0]} if domain else {}
    coordinates = []
    for index, (name, axis) in enumerate(zip(axis_keys, axes)):
        label, symbol, unit = AXIS_LABELS[name]
        step = float(axis[1] - axis[0]) if axis.size > 1 else fallback.get(name, 1.0)
        coordinates.append({
            "key": name, "label": label, "symbol": symbol, "unit": unit, "step": step,
            "values": (axis[selection] if index == 0 else axis).tolist(),
        })
    config = {
        "title": title,
        "mode": key,
        "archiveName": archive.name,
        "runName": source.get("source_run"),
        "components": components,
        "units": units,
        "axes": coordinates,
        "defaultSliceAxis": default_slice,
        "measureUnits": metadata.get("measure_units"),
        "estimator": metadata.get("estimator"),
        "timeExponent": metadata.get("time_exponent"),
    }
    return View(archive, key, shape, selection, config)


def archive_pairs(view):
    """Load one archive at a time and yield each pair in its archived axis order."""
    with np.load(view.archive, allow_pickle=False) as data:
        values = data[view.key]
        if values.shape != view.shape:
            raise ValueError(f"{view.archive}: tensor shape does not match its axes")
        if view.key == "covariance":
            counts = data["pair_count"]
            if counts.shape != view.shape or not np.issubdtype(counts.dtype, np.integer) or np.any(counts < 0):
                raise ValueError(f"{view.archive}: expected nonnegative integer counts with the covariance axes")
            for a, b in np.ndindex(view.shape[:2]):
                yield a, b, values[a, b, view.time_selection], counts[a, b, view.time_selection]
        else:
            untransformed = tuple(i for i, axis in enumerate(view.config["axes"]) if axis["key"] in LAG_AXES)
            valid = data["valid_transform"]
            expected = (*view.shape[:2], *(view.shape[i + 2] for i in untransformed))
            if valid.shape != expected:
                raise ValueError(f"{view.archive}: validity mask does not match the untransformed axes")
            mask_shape = tuple(view.shape[i + 2] if i in untransformed else 1 for i in range(3))
            for a, b in np.ndindex(view.shape[:2]):
                masked = np.where(valid[a, b].reshape(mask_shape), values[a, b], complex(np.nan, np.nan))
                yield a, b, masked[view.time_selection], None


def visualise_archives(archives, output=None, min_lag_s=None, max_lag_s=None):
    archives = [Path(path) for path in archives]
    if not archives:
        raise ValueError("provide at least one .npz archive")
    if output is None:
        output = archives[0].with_suffix(".html") if len(archives) == 1 else archives[0].with_name("correlation_explorer.html")
    output = Path(output)
    if output.suffix.lower() != ".html" or output.resolve() in {archive.resolve() for archive in archives}:
        raise ValueError("choose a separate .html file for the output")
    views = [describe_archive(archive, min_lag_s, max_lag_s) for archive in archives]
    if (min_lag_s is not None or max_lag_s is not None) and all(
        view.config["axes"][0]["key"] != "lag_time_s" for view in views
    ):
        raise ValueError("time-lag bounds require at least one archive with a time-lag axis")
    return write_viewer(output, views)


def visualise_correlations(archive, output=None, min_lag_s=None, max_lag_s=None):
    return visualise_archives([archive], output, min_lag_s, max_lag_s)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archives", nargs="+", type=Path, help="One or more correlation or Fourier .npz archives")
    parser.add_argument("--output", type=Path, help="Output path (default: beside the first archive)")
    parser.add_argument("--min-lag-s", type=float, help="First time lag in seconds, inclusive")
    parser.add_argument("--max-lag-s", type=float, help="Last time lag in seconds, inclusive")
    args = parser.parse_args()
    try:
        output = visualise_archives(args.archives, args.output, args.min_lag_s, args.max_lag_s)
    except (OSError, KeyError, ValueError, TypeError) as error:
        parser.exit(1, f"error: {error}\n")
    print(f"Open {output.resolve()} in a browser.")


if __name__ == "__main__":
    main()
