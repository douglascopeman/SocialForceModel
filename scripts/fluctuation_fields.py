#!/usr/bin/env python3
"""Subtract bulk reference means from saved fields and render the fluctuations."""

import argparse
import csv
import json
import math
from pathlib import Path
import tempfile

from visualise_fields import FIELD_COLUMNS, load_run, read_window, visualise


DENSITY_COLUMN = FIELD_COLUMNS["density"][0]


def population(run_directory):
    for line in (run_directory / "summary.txt").read_text().splitlines():
        key, _, value = line.partition(":")
        if key.strip() == "agents":
            count = int(value)
            if count <= 0:
                raise ValueError("agents in summary.txt must be positive")
            return count
    raise ValueError("summary.txt is missing the agents count")


def pooled_means(windows, fields):
    conditional_fields = [field for field in fields if field != "density"]
    columns = [column for field in conditional_fields for column in FIELD_COLUMNS[field]]
    weights = dict.fromkeys(columns, 0.0)
    weighted_offsets = dict.fromkeys(columns, 0.0)
    reference = {}
    if columns:
        for window in windows:
            duration = window.end - window.start
            supported = [
                (row, row["cell_width_m"] * row["cell_height_m"] * duration)
                for row in read_window(window.path, conditional_fields)
                if row["sample_count"] > 0
            ]
            for column in columns:
                contributions = [
                    (row[column], weight) for row, weight in supported
                    if math.isfinite(row[column])
                ]
                if contributions:
                    origin = reference.setdefault(column, contributions[0][0])
                    weights[column] += math.fsum(weight for _, weight in contributions)
                    weighted_offsets[column] += math.fsum(
                        weight * (value - origin) for value, weight in contributions
                    )
    return {
        column: reference[column] + weighted_offsets[column] / weight if weight > 0 else None
        for column, weight in weights.items()
    }


def write_residuals(window, output_path, means):
    with window.path.open(newline="") as source, output_path.open("w", newline="") as target:
        reader = csv.DictReader(source)
        writer = csv.DictWriter(target, fieldnames=reader.fieldnames)
        writer.writeheader()
        for row in reader:
            has_support = float(row["sample_count"]) > 0
            for column, mean in means.items():
                value = float(row[column])
                if mean is not None and math.isfinite(value) and (has_support or column == DENSITY_COLUMN):
                    row[column] = value - mean
                else:
                    row[column] = "nan"
            writer.writerow(row)


def create_fluctuations(run_directory, start_time_s=0.0):
    """Write a field dataset with one global baseline shared by all selected windows."""
    if not math.isfinite(start_time_s) or start_time_s < 0:
        raise ValueError("--start-time-s must be finite and nonnegative")
    run_directory = Path(run_directory).resolve()
    metadata, windows = load_run(run_directory)
    if metadata.get("field_values") == "fluctuations":
        raise ValueError("provide a run directory containing the total fields")
    if metadata["boundary_x"] != "periodic" or metadata["boundary_y"] != "periodic":
        raise ValueError("bulk fluctuation fields currently require periodic boundaries on both axes")
    windows = [
        window for window in windows
        if window.start >= start_time_s
        or math.isclose(window.start, start_time_s, rel_tol=0.0, abs_tol=1e-10)
    ]
    if not windows:
        raise ValueError("no saved window starts at or after --start-time-s")

    fields = metadata["fields"]
    means = pooled_means(windows, fields)
    subtraction = {
        "requested_start_time_s": start_time_s,
        "first_window_start_s": windows[0].start,
        "last_window_end_s": windows[-1].end,
        "window_count": len(windows),
        "conditional_mean_weight": "cell area times window duration over supported finite values",
        "means": means,
    }
    if "density" in fields:
        count = population(run_directory)
        xmin, xmax, ymin, ymax = metadata["domain_m"]
        means[DENSITY_COLUMN] = count / ((xmax - xmin) * (ymax - ymin))
        subtraction["density_mean_method"] = "agent count divided by domain area"
        subtraction["density_agent_count"] = count

    output = run_directory / "fluctuations"
    field_directory = output / "fields"
    field_directory.mkdir(parents=True, exist_ok=True)
    residual_metadata = {
        **metadata,
        "field_values": "fluctuations",
        "source_run": run_directory.name,
        "mean_subtraction": subtraction,
        "empty_cells": "density residual is minus the reference density; NaN conditional fields",
    }
    # Stage the CSVs before publishing the index used by the viewer.
    with tempfile.TemporaryDirectory(prefix=".windows-", dir=field_directory) as temporary:
        staged = Path(temporary)
        filenames = []
        with (staged / "windows.csv").open("w", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(["file", "time_start_s", "time_end_s", "duration_s"])
            for index, window in enumerate(windows):
                filename = f"window_{index:06d}.csv"
                write_residuals(window, staged / filename, means)
                writer.writerow([filename, window.start, window.end, window.end - window.start])
                filenames.append(filename)
        (staged / "metadata.json").write_text(json.dumps(residual_metadata, indent=2, allow_nan=False) + "\n")
        for filename in [*filenames, "metadata.json", "windows.csv"]:
            (staged / filename).replace(field_directory / filename)
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_directory", type=Path)
    parser.add_argument("--start-time-s", type=float, default=0.0,
                        help="Earliest window start to use for both the mean and residuals (default: 0)")
    args = parser.parse_args()
    try:
        output = create_fluctuations(args.run_directory, args.start_time_s)
        viewer, count = visualise(output)
    except (OSError, ValueError, KeyError, TypeError) as error:
        parser.exit(1, f"error: {error}\n")
    print(f"Saved {count} fluctuation windows to {output / 'fields'}.")
    print(f"Open {viewer} in a browser.")


if __name__ == "__main__":
    main()
