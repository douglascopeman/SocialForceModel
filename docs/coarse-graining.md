# Dynamic macroscopic fields

Macroscopic output is opt-in and computed during integration. It does not depend
on trajectory or rendering output intervals. Existing configurations default to
disabled. Run the small example with:

```bash
./build/sfm_sim config/macroscopic_smoke.toml
```

## Configuration

```toml
[coarse_graining]
enabled = true
fields = ["density", "velocity", "polarisation"]
grid_spacing_m = 0.5
kernel = "gaussian"
kernel_width_m = 0.5
kernel_cutoff_sigma = 3.0
window_s = 1.0
boundary_policy = "renormalize"
```

These values are the defaults except `enabled`, which defaults to `false`.
Remove entries from `fields` to omit those observables from output. Any nonempty
subset and order is supported, including velocity or polarisation without
density. Shared normalization and support weights are always accumulated.
Unknown keys in this section, unsupported field names, duplicate fields, malformed
field lists, and invalid enabled settings are errors. Field lists are single-line
arrays of double-quoted strings. Other sections retain the existing minimal
configuration reader behaviour. With output disabled, no estimator or new field
files are created; any files from earlier runs remain on disk.

`grid_spacing_m` specifies square cells anchored at the domain minimum. The
last row and column are shortened when the extent is not an integer multiple
of spacing. Their actual areas are used in density calculations and output.
The grid is limited to one million cells. All scales must be finite and positive;
the cutoff must be at most eight standard deviations and the support radius at
most 1,000 times the smaller domain extent.

## Spatial and temporal estimators

The current kernel is a separable 2-D Gaussian with standard deviation
`kernel_width_m = h` on each axis. It is cut off at `|dx|, |dy| < c*h`, where
`c = kernel_cutoff_sigma`, and normalized over that square support. This cutoff
is rectangular rather than radial. Kernel integrals over cells are evaluated
with Gaussian error functions; fields are **cell averages**, rather than
point samples at cell centres.

For agent `i` and cell `C`, let `q_iC` be the integrated kernel mass assigned to
the cell after boundary treatment. For each integration interval, its final
microscopic state represents that interval (right-endpoint quadrature). With
duration weight `dt`, define `a_iC = dt*q_iC`. Over a window of actual duration
`T` and cell area `A`, the fields are:

- Density: `rho_C = sum a_iC / (T*A)`, in agents per square metre.
- Velocity: `u_C = sum (a_iC*v_i) / sum a_iC`, in metres per second.
- Polarisation vector: `p_C = sum (a_iC*e_i) / sum a_iC`, dimensionless,
  where `e_i = v_i/|v_i|` for speed above `1e-12 m/s`, and zero otherwise.
- Polarisation magnitude: `P_C = |p_C|`, in `[0,1]`.

Velocities are realised microscopic velocities, not preferred velocities or
desired directions. Equal opposing headings cancel in polarisation even when
their speeds differ. Resting agents remain in its denominator and contribute
zero to its numerator, so an occupied stationary cell has `P = 0`. Polarisation
is the magnitude of the window-averaged vector, not the average of instantaneous
magnitudes. Time-varying opposing directions can therefore cancel.

Windows start at time zero, do not overlap, and have width `window_s`. A final
partial window is retained. No instantaneous time-zero field is emitted.
If a simulation step crosses a window boundary, its duration is partitioned
between the windows using that same right-endpoint state. The simulation steps
are unchanged, so enabling output does not change microscopic trajectories.
Windows shorter than a timestep do not add temporal information. Temporal
discretization error still requires timestep refinement.

## Boundary treatment and conservation

Periodic axes wrap positions and sum **all kernel images within the cutoff**,
including when support exceeds one domain length. No kernel mass is lost at a
periodic join. This differs from the single nearest-image approximation used
by the microscopic interaction force.

On nonperiodic axes:

- `renormalize` rescales each included agent's clipped kernel to unit mass within
  the domain. Density integrates to the duration-weighted mean in-domain count,
  up to floating-point roundoff. This changes the kernel shape near boundaries.
- `truncate` discards kernel mass outside the domain without rescaling. Density
  undercounts near physical/open edges; conservation is expected for agents
  whose entire kernel support lies inside those edges.

Membership uses half-open intervals `[min,max)` on both axes. Agents outside a
nonperiodic axis are excluded entirely, including their kernel tails; their
duration-weighted count is reported for every window. This is explicit because
the microscopic soft walls can permit excursions and open-x agents persist
after leaving the domain. Periodic positions are wrapped before this check.

## Outputs and statistical support

The run's `fields/` directory contains:

- `metadata.json`: schema version, selected fields, units, domain geometry,
  smoothing scales, boundary policy, and estimator conventions.
- `windows.csv`: authoritative window/file index, actual start/end/duration,
  temporal sample count, mean included/excluded population, and integrated density.
- `window_000000.csv`, etc.: one row per cell with window bounds, indices,
  cell centre and dimensions, support, and selected observables.

Selected field columns are:

| Field | Columns | Units |
| --- | --- | --- |
| `density` | `rho_per_m2` | agents/m² |
| `velocity` | `u_x_m_per_s`, `u_y_m_per_s` | m/s |
| `polarisation` | `polarisation_x`, `polarisation_y`, `polarisation` | dimensionless |

Support columns are always present. `sample_count` counts agent-time
contributions with nonzero kernel mass. `effective_samples` is the weighted
support measure `(sum a)^2 / sum(a^2)`, or zero without support. It includes
repeated observations of the same agent and does **not** correct for temporal
correlation; it is not an independent sample count or an uncertainty estimate.
Empty cells have zero density and support, and `nan` velocity/polarisation.
No hydrodynamic admissibility label is produced.

Outputs are streamed with memory proportional to grid size, independent of
simulation duration. Rerunning in the same directory rewrites metadata, the
index, and matching window filenames. Use `windows.csv` to select current files;
old windows beyond the new run's end may remain. Distinct experiment output
directories preserve earlier results.

## Viewing the fields

```bash
python3 scripts/visualise_fields.py results/macroscopic-smoke
# Optional PNG exports; requires rsvg-convert:
python3 scripts/visualise_fields.py results/macroscopic-smoke --png
```

This writes one SVG per selected window and `field_images/index.html`, a local
viewer with previous/next buttons, a time slider and playback. No Python plotting
packages or web server are required. By default it renders all fields saved in
the run. Use `--fields density velocity` to choose panels, `--every 5` to render
every fifth window, `--arrow-stride 3` for fewer arrows, or
`--output-directory PATH` to write somewhere else.

Density is a heatmap; velocity shows the magnitude of the mean velocity with
velocity arrows; polarisation shows its magnitude with mean unit-velocity
arrows. Colour and arrow scales are fixed across the selected windows;
polarisation always uses `[0,1]`. The grid retains actual cell dimensions and
equal spatial scale on the axes, with positive y pointing upwards. Dashed
edges identify periodic joins. Undefined conditional fields are gray. Finite
values with low support are displayed without a statistical support threshold.
The viewer labels actual averaging intervals, rather than instantaneous times;
playback advances one window every 300 ms, including any final partial window.
Only files listed in `windows.csv` are read, so stale windows do not enter the
sequence or its colour-scale calculation.

## Bulk fluctuation fields

```bash
python3 scripts/fluctuation_fields.py results/macroscopic-smoke --start-time-s 2
```

This analysis is intended for the unidirectional case with both axes periodic.
Choose `--start-time-s` to select the baseline interval after any initial
transient. The default is zero. The script uses every saved window starting at
or after that time, including a final partial window if present. It calculates
one constant baseline per field component and subtracts it from each selected
window.

Density uses the agent count from `summary.txt` divided by the domain area. The
velocity components, polarisation vector components, and scalar polarisation
each use a mean weighted by cell area and window duration over supported cells
with finite values. Empty cells keep undefined velocity and polarisation. Their
density residual is minus the mean density.

The residual CSVs in `fluctuations/fields/` keep the original field column names,
grid, and support columns. Their `metadata.json` marks the values as fluctuations
and records the reference means and selected time interval. Open
`fluctuations/field_images/index.html` for the viewer. Colours show signed
density, streamwise velocity, and scalar polarisation differences. Arrows show
the two-component vector differences for velocity and polarisation. The viewer
uses symmetric colour scales centred at zero and fixed across windows.

To render a subset or export PNGs, pass the derived directory to the viewer,
for example `python3 scripts/visualise_fields.py results/macroscopic-smoke/fluctuations --png`.

## Space and time correlations

```bash
python3 scripts/correlate_fields.py results/macroscopic-smoke
python3 scripts/correlate_fields.py results/macroscopic-smoke --fields density velocity
python3 scripts/correlate_fields.py results/macroscopic-smoke --fields all
```

The script requires NumPy and saved fluctuation fields. It accepts the run
directory or its `fluctuations/` directory. The default computes density
autocorrelation. Field groups expand to all their saved components. You can
also select individual columns, such as `--fields rho_per_m2 u_x_m_per_s`.
Use `all` to include every saved component.

The estimator averages `a(t,y,x) * b(t+lag_time,y+lag_y,x+lag_x)` over
valid pairs for each ordered component pair and lag. It uses the saved
residuals and returns the mean product in the product of the component units.
Density is defined in empty cells. Velocity and polarisation pairs require a
supported, finite value at each endpoint. A lag with zero valid pairs gives
`nan`.

Both spatial axes must be periodic. Choose a coarse grid spacing that tiles
the domain with uniformly sized cells. Spatial lag axes contain one centred
range of distinct periodic shifts each. The half-box shift on an even grid is
represented by the negative value. Time lags span both signs over consecutive
full windows, with a final partial window excluded. Spatial pairs wrap and
temporal pairs end at the run boundaries.

Each selection writes a compressed `fluctuations/correlations_<fields>.npz`.
Use `--output PATH.npz` to name it directly. The archive uses these keys.

| Key | Contents |
| --- | --- |
| `covariance` | Mean product, indexed by `[a, b, time_lag, y_lag, x_lag]` |
| `pair_count` | Valid pair counts with the same axes |
| `components`, `component_units` | Names and units for both component axes |
| `lag_time_s`, `lag_y_m`, `lag_x_m` | Lag coordinates |
| `axis_order`, `metadata_json` | Axis labels, input metadata, and window range |

```python
import numpy as np

with np.load("results/macroscopic-smoke/fluctuations/correlations_density.npz") as data:
    iy = np.flatnonzero(data["lag_y_m"] == 0)[0]
    ix = np.flatnonzero(data["lag_x_m"] == 0)[0]
    temporal_density = data["covariance"][0, 0, :, iy, ix]
```

The full tensor grows with the square of the number of selected components and
linearly with the product of the three lag dimensions. During computation,
uncompressed covariance and pair count arrays occupy temporary disk space
beside the archive. NumPy loads an entire array when requested from the archive.

### Viewing the spatial correlations

```bash
python3 scripts/visualise_correlations.py results/macroscopic-smoke/fluctuations/correlations_all.npz
```

The HTML file opens directly from disk in a modern browser. Select the ordered
pair of components and the time lag. At each lag the map shows the covariance
across both spatial axes. The streamwise cut holds `Δy = 0` and the transverse
cut holds `Δx = 0`. Hover over a cell to see the signed separations, covariance,
and valid pair count. The colour and line plot scales stay fixed across time
for each component pair.

The viewer embeds the selected lags from the archive. Use `--min-lag-s` and
`--max-lag-s` to restrict the export, or `--output PATH.html` to change its name.

### Space time spectral density

```bash
python3 scripts/fourier_correlations.py results/macroscopic-smoke/fluctuations/correlations_density.npz
```

The default transforms all three lag axes and saves
`correlations_density_space_time_spectral_density.npz`. Use `--space` for
both spatial axes only, `--time` for the time axis only, or both flags for
the joint transform. Use `--output PATH.npz` to choose the file.

The joint transform sums `C_ab(r, τ) * exp(iωτ - ik·r)` over the saved lags,
multiplied by the time and spatial lag spacings `Δτ Δx Δy`. For a single
transform the sum, phase and spacing factor use just the transformed axes.
Angular frequencies and wave numbers are centred at zero, in rad/s and rad/m.
Coefficients retain their real and imaginary parts. The spacing factor adds
units of `m^2 s`, `m^2`, or `s` to the covariance units.

Each archive stores `components`, `component_units`, `axis_order`, coordinate
arrays, and `metadata_json`. The joint array is named
`space_time_spectral_density` and has axes
`[component_a, component_b, omega_rad_per_s, k_y_rad_per_m, k_x_rad_per_m]`.
The arrays for the single transforms are named `spatial_spectrum` and
`temporal_spectrum` and retain the untransformed lag coordinates.

`valid_transform` flags complete inputs on the axes listed by
`valid_transform_axis_order`. A transformed slice with an undefined input lag
has `nan` coefficients. The calculation uses the saved finite lag range with
equal weight per lag. In particular, the time transform uses the saved
overlap-normalised covariance, which can give negative real estimates in an
autocorrelation spectrum at finite sample size.

### Exploring correlation and Fourier axes

Pass one or more `.npz` archives to `scripts/visualise_correlations.py`. With
several inputs it writes `correlation_explorer.html` beside the first one, with
an archive selector. Each view uses the fields, coordinates, and transform
convention recorded in that archive.

| Archive | Default slider | Default map (horizontal, vertical) |
| --- | --- | --- |
| Lag correlations | `τ` | `Δx, Δy` |
| Spatial Fourier | `τ` | `k_x, k_y` |
| Temporal Fourier | `ω` | `Δx, Δy` |
| Space time spectral density | `k_y` | `k_x, ω` |

Choose any of the three axes as the slider. The other two form the map.
Click the map to place the line cuts or choose the position of the vertical
cut from the dropdown. When frequency is vertical, the upper line plot is
the frequency cut and its range can be narrowed around zero.

The field selectors preserve the order of the pair. Fourier archives offer
real, imaginary, and magnitude views, with a diverging colour scale for the
signed parts. Autocorrelation pairs in the joint spectrum report the maximum
imaginary residual relative to the real part. Undefined coefficients appear
in grey. Lag correlations report the number of valid pairs when you hover.

The exporter embeds the supplied archive data. Use the lag bounds to limit
the time axis in archives with `τ`, or select a subset of fields when
generating correlations to make a smaller explorer.

## Extending the field set

`CoarseGrainingConfig` contains the selected `MacroscopicField` values.
`CoarseGrainer` owns shared spatial weighting, temporal moments and support;
`FieldOutput` owns window scheduling, metadata and serialization. To add an
observable, extend the enum/name mapping, its moments and reduction in the
estimator, and the output column descriptor table. Configuration parsing and
the run loop need no new per-field branches. Kernels and alternative temporal
estimators can be added independently of observable selection.

This is the first M3 field set. Momentum density, covariance/stress, and the
M4 admissibility diagnostics remain future work.
