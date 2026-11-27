#!/usr/bin/env python3
"""Build an offline HTML viewer from a saved correlation tensor."""

import argparse
import base64
import gzip
import json
import math
from pathlib import Path
import tempfile

try:
    import numpy as np
except ModuleNotFoundError:
    raise SystemExit("visualise_correlations.py requires NumPy")

from visualise_fields import SIGNED_PALETTE


TEMPLATE = Path(__file__).with_name("correlation_viewer.html")
AXIS_ORDER = ["component_a", "component_b", "lag_time_s", "lag_y_m", "lag_x_m"]


def lag_axis(data, name, require_zero=False):
    axis = np.asarray(data[name], dtype=np.float64)
    if axis.ndim != 1 or axis.size == 0 or not np.isfinite(axis).all() or np.any(np.diff(axis) <= 0):
        raise ValueError(f"{name} must contain finite, strictly increasing coordinates")
    if require_zero:
        if not np.any(axis == 0):
            raise ValueError(f"{name} must include zero for the spatial cuts")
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


def encode_pair(values, counts):
    valid = (counts > 0) & np.isfinite(values)
    limit = float(np.max(np.abs(values[valid]), initial=0.0))
    packed = values.astype("<f8", copy=False).tobytes() + counts.astype("<u8", copy=False).tobytes()
    return limit, base64.b64encode(gzip.compress(packed, compresslevel=3, mtime=0)).decode("ascii")


def visualise_correlations(archive, output=None, min_lag_s=None, max_lag_s=None):
    archive = Path(archive)
    output = archive.with_suffix(".html") if output is None else Path(output)
    if output.suffix.lower() != ".html":
        raise ValueError("output filename must end in .html")
    if archive.resolve() == output.resolve():
        raise ValueError("output must be separate from the input archive")

    with np.load(archive, allow_pickle=False) as data:
        if data["axis_order"].tolist() != AXIS_ORDER:
            raise ValueError("unsupported correlation tensor axis order")
        components = data["components"].tolist()
        units = data["component_units"].tolist()
        if not isinstance(components, list) or not components or len(units) != len(components):
            raise ValueError("components and component_units must describe the same nonempty axis")
        time = lag_axis(data, "lag_time_s")
        x = lag_axis(data, "lag_x_m", require_zero=True)
        y = lag_axis(data, "lag_y_m", require_zero=True)
        selection = lag_range(time, min_lag_s, max_lag_s)
        values, counts = data["covariance"], data["pair_count"]
        shape = (len(components), len(components), time.size, y.size, x.size)
        if values.shape != shape or counts.shape != shape:
            raise ValueError("covariance and pair_count must match the declared axes")
        if not np.issubdtype(counts.dtype, np.integer) or np.any(counts < 0):
            raise ValueError("pair_count must contain nonnegative integers")
        metadata = json.loads(data["metadata_json"].item())

    source = metadata.get("source_field_metadata", {})
    domain = source.get("domain_m")
    dx = float(x[1] - x[0]) if x.size > 1 else (domain[1] - domain[0] if domain else 1.0)
    dy = float(y[1] - y[0]) if y.size > 1 else (domain[3] - domain[2] if domain else 1.0)
    config = {
        "archiveName": archive.name,
        "runName": source.get("source_run"),
        "components": components,
        "units": units,
        "time": time[selection].tolist(),
        "x": x.tolist(),
        "y": y.tolist(),
        "dx": dx,
        "dy": dy,
        "palette": SIGNED_PALETTE,
    }
    header, _, footer = TEMPLATE.read_text(encoding="utf-8").partition("<!-- PAIR_DATA -->")
    config_json = json.dumps(config, ensure_ascii=False, allow_nan=False).replace("<", "\\u003c")
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".correlation-viewer-", dir=output.parent) as directory:
        staged = Path(directory) / "viewer.html"
        with staged.open("w", encoding="utf-8") as stream:
            stream.write(header.replace("<!-- VIEWER_CONFIG -->", config_json))
            for first in range(len(components)):
                for second in range(len(components)):
                    limit, payload = encode_pair(values[first, second, selection], counts[first, second, selection])
                    stream.write(
                        f'<script type="application/octet-stream" id="pair-{first}-{second}" '
                        f'data-limit="{limit}">{payload}</script>\n'
                    )
            stream.write(footer)
        staged.replace(output)
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help="Correlation tensor saved as .npz")
    parser.add_argument("--output", type=Path, help="Output path (default: beside the archive with .html extension)")
    parser.add_argument("--min-lag-s", type=float, help="First time lag in seconds, inclusive")
    parser.add_argument("--max-lag-s", type=float, help="Last time lag in seconds, inclusive")
    args = parser.parse_args()
    try:
        output = visualise_correlations(args.archive, args.output, args.min_lag_s, args.max_lag_s)
    except (OSError, KeyError, ValueError, TypeError) as error:
        parser.exit(1, f"error: {error}\n")
    print(f"Open {output.resolve()} in a browser.")


if __name__ == "__main__":
    main()
