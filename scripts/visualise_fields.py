#!/usr/bin/env python3
"""Render coarse-field CSV windows as SVG images and a local HTML time viewer."""

import argparse
import csv
from dataclasses import dataclass
from html import escape
import json
import math
from pathlib import Path
import shutil
import subprocess


FIELD_COLUMNS = {
    "density": ("rho_per_m2",),
    "velocity": ("u_x_m_per_s", "u_y_m_per_s"),
    "polarisation": ("polarisation", "polarisation_x", "polarisation_y"),
}
TITLES = {"density": "Density", "velocity": "Mean velocity", "polarisation": "Polarisation"}
UNITS = {"density": "agents/m²", "velocity": "speed (m/s)", "polarisation": "alignment (0–1)"}
PALETTE = [(68, 1, 84), (59, 82, 139), (33, 145, 140), (94, 201, 98), (253, 231, 37)]


@dataclass
class Window:
    path: Path
    start: float
    end: float


def colour(value, maximum):
    if not math.isfinite(value):
        return "#e2e8f0"
    position = min(1.0, max(0.0, value / maximum)) * (len(PALETTE) - 1)
    index = min(int(position), len(PALETTE) - 2)
    fraction = position - index
    rgb = [round(a + fraction * (b - a)) for a, b in zip(PALETTE[index], PALETTE[index + 1])]
    return "#" + "".join(f"{component:02x}" for component in rgb)


def read_window(path, fields):
    required = {"ix", "iy", "x_m", "y_m", "cell_width_m", "cell_height_m", "sample_count"}
    for field in fields:
        required.update(FIELD_COLUMNS[field])
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream)
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{path}: missing columns {', '.join(sorted(missing))}")
        rows = []
        seen = set()
        for source in reader:
            row = {key: float(source[key]) for key in required}
            for key in ("ix", "iy", "sample_count"):
                if not math.isfinite(row[key]) or row[key] < 0 or not row[key].is_integer():
                    raise ValueError(f"{path}: invalid {key}")
                row[key] = int(row[key])
            geometry = [row[key] for key in ("x_m", "y_m", "cell_width_m", "cell_height_m")]
            if not all(math.isfinite(value) for value in geometry) or min(geometry[2:]) <= 0:
                raise ValueError(f"{path}: invalid cell geometry")
            cell = (row["ix"], row["iy"])
            if cell in seen:
                raise ValueError(f"{path}: duplicate grid cell {cell}")
            seen.add(cell)
            rows.append(row)
    if not rows:
        raise ValueError(f"{path}: empty field window")
    return rows


def scalar(row, field):
    if field == "density":
        return row["rho_per_m2"]
    if row["sample_count"] == 0:
        return math.nan
    if field == "velocity":
        return math.hypot(row["u_x_m_per_s"], row["u_y_m_per_s"])
    return row["polarisation"]


def load_run(run_directory):
    directory = run_directory / "fields"
    metadata = json.loads((directory / "metadata.json").read_text())
    if metadata.get("schema_version") != 1:
        raise ValueError("unsupported field schema version")
    domain = metadata["domain_m"]
    if len(domain) != 4 or not all(math.isfinite(value) for value in domain) or domain[1] <= domain[0] or domain[3] <= domain[2]:
        raise ValueError("invalid domain_m in field metadata")
    windows = []
    with (directory / "windows.csv").open(newline="") as stream:
        for row in csv.DictReader(stream):
            path = (directory / row["file"]).resolve()
            if path.parent != directory.resolve():
                raise ValueError("window index must reference files inside fields/")
            start, end = float(row["time_start_s"]), float(row["time_end_s"])
            if not math.isfinite(start) or not math.isfinite(end) or end <= start:
                raise ValueError("invalid time interval in window index")
            if windows and start < windows[-1].end - 1e-10:
                raise ValueError("window index is not chronological")
            windows.append(Window(path, start, end))
    if not windows:
        raise ValueError("no windows in fields/windows.csv")
    return metadata, windows


def scales(windows, fields):
    """Scan selected windows, keeping memory bounded by one window."""
    maxima = {field: 1.0 if field == "polarisation" else 0.0 for field in fields}
    for window in windows:
        for row in read_window(window.path, fields):
            for field in fields:
                value = scalar(row, field)
                if math.isfinite(value):
                    maxima[field] = max(maxima[field], value)
    return {field: maximum if maximum > 0.0 else 1.0 for field, maximum in maxima.items()}


def render_svg(rows, window, metadata, fields, maxima, run_name, arrow_stride):
    xmin, xmax, ymin, ymax = metadata["domain_m"]
    scale = min(390 / (xmax - xmin), 340 / (ymax - ymin))
    plot_width, plot_height = (xmax - xmin) * scale, (ymax - ymin) * scale
    panel_width, top = 480, 112
    width, height = panel_width * len(fields), top + plot_height + 145
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height:.3f}" '
             f'viewBox="0 0 {width} {height:.3f}">',
             '<defs><marker id="arrow" viewBox="0 0 10 10" refX="9" refY="5" '
             'markerWidth="4" markerHeight="4" orient="auto-start-reverse">'
             '<path d="M 0 0 L 10 5 L 0 10 z" fill="#0f172a"/></marker></defs>',
             '<rect width="100%" height="100%" fill="white"/>',
             '<g font-family="sans-serif" fill="#0f172a">',
             f'<text x="24" y="28" font-size="19">{escape(run_name)} · '
             f'{window.start:g}–{window.end:g} s</text>',
             f'<text x="24" y="51" font-size="12">Window averages · Gaussian h = '
             f'{metadata["kernel_width_m"]:g} m · gray = undefined · colour scales fixed across selected windows</text>']
    for panel, field in enumerate(fields):
        left = panel * panel_width + 65
        maximum = maxima[field]
        parts.append(f'<text x="{left}" y="85" font-size="17">{TITLES[field]}</text>')
        for row in rows:
            x = left + (row["x_m"] - row["cell_width_m"] / 2 - xmin) * scale
            y = top + (ymax - row["y_m"] - row["cell_height_m"] / 2) * scale
            parts.append(f'<rect x="{x:.4f}" y="{y:.4f}" width="{row["cell_width_m"] * scale:.4f}" '
                         f'height="{row["cell_height_m"] * scale:.4f}" shape-rendering="crispEdges" '
                         f'fill="{colour(scalar(row, field), maximum)}"/>')
        if field != "density":
            for row in rows:
                if row["ix"] % arrow_stride or row["iy"] % arrow_stride or not row["sample_count"]:
                    continue
                vx, vy = ((row["u_x_m_per_s"], row["u_y_m_per_s"]) if field == "velocity" else
                          (row["polarisation_x"], row["polarisation_y"]))
                if not all(math.isfinite(value) for value in (vx, vy)) or math.hypot(vx, vy) <= 1e-12:
                    continue
                # Maximum vector length is 75% of a cell, avoiding arrows across joins.
                factor = 0.75 * min(row["cell_width_m"], row["cell_height_m"]) * scale / maximum
                cx, cy = left + (row["x_m"] - xmin) * scale, top + (ymax - row["y_m"]) * scale
                dx, dy = vx * factor, -vy * factor
                parts.append(f'<line x1="{cx - dx / 2:.4f}" y1="{cy - dy / 2:.4f}" '
                             f'x2="{cx + dx / 2:.4f}" y2="{cy + dy / 2:.4f}" stroke="#0f172a" '
                             'stroke-width="1.4" marker-end="url(#arrow)"/>')
        for axis in ("x", "y"):
            dash = ' stroke-dasharray="5 4"' if metadata[f"boundary_{axis}"] == "periodic" else ""
            for offset in (0, plot_width if axis == "x" else plot_height):
                if axis == "x":
                    line = f'x1="{left + offset}" x2="{left + offset}" y1="{top}" y2="{top + plot_height}"'
                else:
                    line = f'x1="{left}" x2="{left + plot_width}" y1="{top + offset}" y2="{top + offset}"'
                parts.append(f'<line {line} stroke="#334155" stroke-width="1"{dash}/>')
        for fraction in (0, 0.5, 1):
            x, y = left + fraction * plot_width, top + (1 - fraction) * plot_height
            parts.append(f'<text x="{x}" y="{top + plot_height + 18}" text-anchor="middle" font-size="11">'
                         f'{xmin + fraction * (xmax - xmin):g}</text>')
            parts.append(f'<text x="{left - 9}" y="{y + 4}" text-anchor="end" font-size="11">'
                         f'{ymin + fraction * (ymax - ymin):g}</text>')
        parts.append(f'<text x="{left + plot_width / 2}" y="{top + plot_height + 37}" '
                     'text-anchor="middle" font-size="12">x (m)</text>')
        parts.append(f'<text x="{left - 43}" y="{top + plot_height / 2}" '
                     'text-anchor="middle" font-size="12">y (m)</text>')
        legend_y = top + plot_height + 52
        for i in range(100):
            parts.append(f'<rect x="{left + i * plot_width / 100:.3f}" y="{legend_y}" '
                         f'width="{plot_width / 100 + 0.01:.3f}" height="11" '
                         f'shape-rendering="crispEdges" fill="{colour(maximum * i / 99, maximum)}"/>')
        parts.append(f'<text x="{left}" y="{legend_y + 27}" font-size="11">0</text>')
        parts.append(f'<text x="{left + plot_width}" y="{legend_y + 27}" text-anchor="end" '
                     f'font-size="11">{maximum:.3g}</text>')
        parts.append(f'<text x="{left + plot_width / 2}" y="{legend_y + 27}" text-anchor="middle" '
                     f'font-size="11">{UNITS[field]}</text>')
        if field != "density":
            parts.append(f'<text x="{left}" y="{legend_y + 49}" font-size="11">'
                         f'Arrows: {"mean velocity" if field == "velocity" else "mean unit-velocity vector"}</text>')
    parts.append('</g></svg>\n')
    return "\n".join(parts)


def write_viewer(directory, frames, run_name):
    # No fetch requests: the viewer works when opened directly from the filesystem.
    data = json.dumps(frames).replace("<", "\\u003c")
    html = '''<!doctype html>
<html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Macroscopic fields</title>
<style>
body{font:16px system-ui,sans-serif;margin:24px;background:#f1f5f9;color:#0f172a}
main{max-width:1600px;margin:auto}nav{display:flex;align-items:center;gap:12px;flex-wrap:wrap}
button{padding:8px 14px;cursor:pointer}input{flex:1;min-width:180px}img{width:100%;margin-top:20px;background:white}
</style><main><h1>RUN_NAME</h1>
<nav><button id="previous">Previous</button><button id="play">Play</button><button id="next">Next</button>
<input id="time" aria-label="Time window" type="range" min="0" max="MAX_FRAME" value="0"><output id="label"></output></nav>
<img id="frame" alt="Macroscopic field maps"><p>Equal spatial scale on both axes. Dashed edges mark periodic joins.
Colours and arrow scales are fixed across these frames. Playback advances one window every 300 ms.</p></main>
<script>
const frames = FRAME_DATA;
const slider = document.getElementById('time');
let timer = null;
function show(index) {
  slider.value = (index + frames.length) % frames.length;
  const frame = frames[Number(slider.value)];
  document.getElementById('frame').src = frame.file;
  document.getElementById('label').textContent = `${Number(slider.value)+1}/${frames.length} · ${frame.start}–${frame.end} s`;
}
document.getElementById('previous').onclick = () => show(Number(slider.value)-1);
document.getElementById('next').onclick = () => show(Number(slider.value)+1);
slider.oninput = () => show(Number(slider.value));
document.getElementById('play').onclick = () => {
  if (timer) {clearInterval(timer); timer = null;} else {timer = setInterval(() => show(Number(slider.value)+1), 300);}
  document.getElementById('play').textContent = timer ? 'Pause' : 'Play';
};
document.addEventListener('keydown', event => {
  if (event.target === slider) return;
  if (event.key === 'ArrowRight' || event.key === 'ArrowLeft') {
    event.preventDefault(); show(Number(slider.value)+(event.key === 'ArrowRight' ? 1 : -1));
  }
});
show(0);
</script></html>
'''
    html = html.replace("RUN_NAME", escape(run_name)).replace("MAX_FRAME", str(len(frames) - 1)).replace("FRAME_DATA", data)
    (directory / "index.html").write_text(html)


def visualise(run_directory, output_directory=None, fields=None, every=1, arrow_stride=2, png=False):
    if every <= 0 or arrow_stride <= 0:
        raise ValueError("--every and --arrow-stride must be positive")
    if png and not shutil.which("rsvg-convert"):
        raise ValueError("--png requires rsvg-convert")
    run_directory = Path(run_directory)
    metadata, windows = load_run(run_directory)
    fields = list(metadata["fields"] if fields is None else fields)
    if not fields or len(set(fields)) != len(fields):
        raise ValueError("choose a nonempty list of unique fields")
    for field in fields:
        if field not in FIELD_COLUMNS or field not in metadata["fields"]:
            raise ValueError(f"field {field!r} is unavailable in this run")
    windows = windows[::every]
    maxima = scales(windows, fields)
    output = Path(output_directory) if output_directory is not None else run_directory / "field_images"
    output.mkdir(parents=True, exist_ok=True)
    frames = []
    for index, window in enumerate(windows):
        rows = read_window(window.path, fields)
        path = output / f"frame_{index:06d}.svg"
        path.write_text(render_svg(rows, window, metadata, fields, maxima, run_directory.name, arrow_stride))
        if png:
            subprocess.run(["rsvg-convert", str(path), "-o", str(path.with_suffix(".png"))], check=True)
        frames.append({"file": path.name, "start": window.start, "end": window.end})
    write_viewer(output, frames, run_directory.name)
    return output / "index.html", len(frames)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_directory", type=Path)
    parser.add_argument("--fields", nargs="+", choices=FIELD_COLUMNS, help="Default: all fields saved in the run")
    parser.add_argument("--output-directory", type=Path, help="Default: RUN_DIRECTORY/field_images")
    parser.add_argument("--every", type=int, default=1, help="Render every Nth window (default: 1)")
    parser.add_argument("--arrow-stride", type=int, default=2, help="Draw vectors every N cells in each axis (default: 2)")
    parser.add_argument("--png", action="store_true", help="Also export PNG images using rsvg-convert")
    args = parser.parse_args()
    try:
        viewer, count = visualise(args.run_directory, args.output_directory, args.fields, args.every, args.arrow_stride, args.png)
    except (OSError, ValueError, KeyError, TypeError, subprocess.CalledProcessError) as error:
        parser.exit(1, f"error: {error}\n")
    print(f"Created {count} field images. Open {viewer.resolve()} in a browser.")


if __name__ == "__main__":
    main()
