# PV_Moment_Table

## Purpose
The moment of a tracker table about its axis, and its force, over the table's angle: resolved runs of an eight-row
array at 19 angles, the results of every row of every run, and the table of coefficients made from them
(`moment_table.txt`), which `tools/pv_moment_table.py` reads. The table is the first part of a simplified model of
the tables' loading and movement (`docs/pv_arrays.rst`, Moment table of a tracker table): one torsion equation
per table, driven by this table and the wind at each table of a farm run. The solver has no new input.

The coefficients come from STEER's own runs and are compared with no measurement. The chord is eight cells long. The
moment still depends on the cells: it falls from 25 to 30 degrees, either sign, because the cells close a narrower strip
there, not because of the flow. Part of its fall from 45 to 55 degrees has the same cause (Expected Results, Closed
width). Do not take a slope across those pairs.

**The domain.** 160 m x 8 m x 61 m: 0.25 m cells in x, 0.05 m layers to 3 m, then each layer 1.1 times the last
(109 layers, `zlevels.txt`). The array and the inflow do not vary
along the rows, so there are two cells in y (4 m each). Inflow at low x
(a neutral log law, u* = 0.3 m/s over z0 = 0.03 m, 4.25 m/s at 10 m), outflow at high x, periodic in y, a slip lid.
No heat, no buoyancy, no vapour. The closure uses the recommended setting (`docs/turbulence_model.rst`).

**The array.** Eight rows of tracker tables (`pv.mount = tracker`), chord 2 m, length 7.8 m, pitch 6 m, the axis
1.5 m above the ground at the middle of the chord, the first row's axis 30 m from the inflow. Every table of a run
has the same angle (`pv.tracker_angle`).

**The cases.** `p00` is the flat table, `pNN` the angle +NN degrees (the low edge meets the wind) and `mNN` the angle
-NN degrees (the high edge meets it), for NN = 5, 10, 15, 20, 25, 30, 35, 45 and 55. `p45` and `m45` are
at 45.01 degrees: at 45 the table passes through the centres of the cells, and round-off closes other faces in one of the
two cells along the rows than in the other (`collect` refuses such a run). Not in the table: `p25_u015` and
`p25_u040` (25 degrees at u* = 0.15 and 0.4 m/s), `p25_d30` and `p25_d60` (the inflow 30 and 60 degrees off the rows'
normal), and 25 degrees of either sign on three other meshes:

| Mesh | Cells in x | Layers to 3 m | Layers | Cases |
|---|---|---|---|---|
| **table** | **0.25 m** | **0.05 m** | **109** | **every case of the table** |
| layers | 0.25 m | 0.1 m | 72 | `p25_layers`, `m25_layers` |
| coarse | 0.5 m | 0.1 m | 72 | `p25_coarse`, `m25_coarse` |
| fine | 0.125 m | 0.05 m | 109 | `p25_fine`, `m25_fine` |

## Files
- `inputs_base`: the deck; `pv_moment.py` adds the keys a case changes.
- `zlevels.txt`: the level heights of the table's mesh and of `fine`; `zlevels_coarse.txt`: those of `coarse` and
  `layers` (the sweep's).
- `pv_moment.py`: the cases, the runs, the results, the table and its checks (`pv_moment.py --help`).
- `moment_results.csv`: one line per row of tables of every case (columns below).
- `moment_table.txt`: the table, written from the results by `pv_moment.py table`.
- `../../../tools/pv_moment_table.py`: the table's reader, with `tools/test_pv_moment_table.py`.
- `../../../tools/pv_torsion.py`: the twist of each table of a farm run from this table and the wind at every table, with
  `tools/test_pv_torsion.py` (`docs/pv_arrays.rst`, Torsion of the tables). It uses the table's last two columns, `WIDTH` (the
  closed width) and `UN2_RATIO` (`un2 / u_ref^2`; the mean over the interior rows).

Columns of `moment_results.csv` (loads per unit density, as `pv.force_file` writes them):

| Column | Unit | Meaning |
|---|---|---|
| `case`, `angle`, `ustar`, `direction` | -, degrees, m/s, degrees | the case and what it sets |
| `row` | - | the row of tables, 1 the first the wind meets |
| `iterations`, `converged` | -, 0 or 1 | the run's iterations, whether the solver called it steady |
| `residual`, `residual_max` | - | the last residual norm r, and its largest printed value (every 10th iteration) over the last 1000 iterations |
| `width` | m | the closed width of a table (Expected Results), from the angle and the cells |
| `u_ref` | m/s | the inflow's speed at 10 m |
| `un2` | m2/s2 | the mean of \|U\| u_n over the row's slab, low edge to top edge (at least 0.1 chords up from the low edge, reached below 5.7 degrees), its own pitch, as the solver writes it (`pv.table_wind_file`) |
| `fx`, `fy`, `fz` | m4/s2 | the table's force |
| `moment` | m5/s2 | the moment about the axis towards a larger angle (minus `pv.force_file`'s) |
| `cm` | - | `moment` / (1/2 `un2` chord2 length) |
| `cx`, `cz` | - | `fx`, `fz` / (1/2 `un2` chord length) |
| `cm_ref` | - | `moment` / (1/2 `u_ref`2 chord2 length) |
| `xcp` | - | `moment` / (normal force x chord): the centre of pressure's distance from the axis towards the edge at low x, which the inflow meets first (the low edge at a positive angle, the high edge at a negative one), in chords |

## Data and acknowledgements
No external data. Every number comes from the runs of this folder.

## How to run
```bash
cd Tests/Canonical_RANS/PV_Moment_Table
python3 pv_moment.py list
python3 pv_moment.py run --steer ../../../build-rel/steer --np 4 --dir ../../../build-rel/pv_moment_runs
python3 pv_moment.py collect --dir ../../../build-rel/pv_moment_runs --out moment_results.csv
python3 pv_moment.py table moment_results.csv --out moment_table.txt
python3 pv_moment.py reproduce moment_results.csv moment_table.txt
python3 pv_moment.py checks moment_results.csv
python3 ../../../tools/pv_moment_table.py show moment_table.txt
python3 ../../../tools/pv_moment_table.py at moment_table.txt first 25 2.566
```
The last line gives the loads of `p25`'s first row (`un2` = 2.566 m2/s2). A steady case of the table takes 2930 to 4078 iterations, about 25 minutes on 2 ranks of a laptop with four cases at
a time. The five cases that stop at 6000 take
about 40. A case that finished is skipped the next time. `run` without
case names runs all 29 cases; name the cases to run fewer. The two `fine` cases have twice the cells,
run for up to 12000 iterations (both used them all: about 9 hours on 2 ranks,
5.5 on 8) and need more iterations of the
pressure solve at the start (`solver.poisson_max_iter = 2000`, set by the script). `--jobs J` runs J cases at a time, each on `--np` ranks. Keep the run folder outside the source tree (a build
directory, as above): the plotfiles are not for the repository. `same` does not compare the iteration count or
the residuals.

## Expected Results
**Steady state.** The solver calls 16 of the 19 cases of the table steady. The other three (`p15`, `m15`, `m55`) stop
changing with the k equation short of its bound: the scaled k residual stays at 6.9e-4, 8.6e-5 and 1.3e-4 (the bound is
5e-5) to the last of their 6000 iterations, while the others are below theirs. The residual norm r stays below 1e-4.
The table takes a case when the solver calls it steady or when r stayed below 1e-4 over its last 1000 iterations
(`residual_max`; 6.9e-5, 3.7e-5 and 1.8e-5 for the three). r is relative to the start of the run, so this rule says
that the run has stopped changing, not that its k equation meets the bound. Repeated with half the
largest pseudo-time step (`steady.cfl_max = 4`) the three stall at about the same k residual (6.4e-4, 7.2e-5 and 1.1e-4
after 6000 iterations), with the same loads: within 0.003 % at the first row and 0.05 % at every row. Where the k
residual stays is not known. `converged` stays 0 for the
three. The table has all 19 angles and no excluded range.

**The table** (`moment_table.txt`; coefficients on the slab's wind, `un2`):

| Angle | Closed width (m) | C_M first | C_X first | C_Z first | C_M interior | C_X interior | C_Z interior |
|---|---|---|---|---|---|---|---|
| -55 | 1.0 | -0.652 | 10.5 | 5.79 | -2.66 | 18.1 | 6.40 |
| -45.01 | 1.5 | -1.20 | 8.02 | 6.65 | -2.72 | 16.6 | 9.34 |
| -35 | 1.5 | -0.778 | 5.26 | 5.24 | -1.45 | 11.0 | 6.94 |
| -30 | 1.5 | -0.641 | 4.67 | 4.98 | -1.18 | 9.97 | 6.34 |
| -25 | 2.0 | -0.957 | 3.49 | 5.13 | -1.06 | 6.92 | 6.27 |
| -20 | 2.0 | -0.848 | 3.54 | 5.01 | -0.982 | 7.53 | 6.03 |
| -15 | 2.0 | -0.589 | 2.17 | 3.40 | -0.556 | 3.88 | 3.56 |
| -10 | 2.0 | -0.373 | 1.13 | 2.04 | -0.345 | 1.83 | 1.88 |
| -5 | 2.0 | -0.259 | 0.689 | 1.31 | -0.237 | 1.10 | 1.15 |
| 0 | 2.0 | 0.000 | 0.053 | 0.053 | 0.000 | 0.056 | 0.026 |
| 5 | 2.0 | 0.162 | 0.574 | -0.765 | 0.185 | 1.10 | -1.22 |
| 10 | 2.0 | 0.254 | 0.897 | -1.25 | 0.353 | 1.92 | -1.97 |
| 15 | 2.0 | 0.437 | 1.71 | -2.13 | 0.705 | 3.61 | -3.55 |
| 20 | 2.0 | 0.622 | 2.70 | -3.16 | 0.888 | 7.02 | -6.76 |
| 25 | 2.0 | 0.743 | 2.68 | -3.31 | 1.09 | 6.36 | -5.95 |
| 30 | 1.5 | 0.496 | 3.76 | -3.95 | 0.356 | 10.2 | -8.27 |
| 35 | 1.5 | 0.608 | 4.10 | -3.99 | 0.312 | 11.2 | -8.56 |
| 45.01 | 1.5 | 0.905 | 5.86 | -4.63 | -0.238 | 17.3 | -10.8 |
| 55 | 1.0 | 0.499 | 8.10 | -4.35 | -1.39 | 19.6 | -9.22 |

- **Closed width.** A table closes a horizontal face where it cuts the line between the centres of the cells above
  and below, so the strip it closes is a whole number of cells wide: 2.0 m to 25 degrees, 1.5 m from 30 to 45 and
  1.0 m at 55 (`width` in `moment_results.csv`). The table's own width along x is 2 cos(angle): 1.81, 1.73, 1.64, 1.41
  and 1.15 m at 25, 30, 35, 45 and 55 degrees. The outer column on the side the wind meets carries much of the moment.
- **25 to 30 degrees.** The first row's moment falls from 29.7 to 17.1 m5/s2, and from -24.2 to -15.3 at the negative
  angles. The outer columns open there. The pressure on the closed faces gives 17.1 m5/s2 on the outer columns at 25
  degrees and none at 30, while the inner columns' part (9.0 to 13.0) and the vertical faces' (2.9 to 4.7) rise. The
  fall is the cells', not the flow's.
- **45 to 55 degrees.** The moment falls from 25.3 to 12.2 m5/s2, and from -22.4 to -11.5. The closed width narrows by a
  third where the table's own narrows by a fifth. Scaled by the square of the two widths' ratio the moment still falls,
  by 29 and 23 %. A plate's moment can fall at steep angles, so these runs do not give the sign of the slope there.
- **Scaled to the table's own width**, C_M (2 cos(angle) / width)^2, the first row has 0.16, 0.25, 0.41, 0.55, 0.61,
  0.66, 0.72, 0.80 and 0.66 from 5 to 55 degrees and -0.26, -0.36, -0.55, -0.75, -0.79, -0.85, -0.93, -1.07 and -0.86
  from -5 to -55. This is an estimate made after the runs: it keeps the run's pressure and scales the whole moment,
  the vertical faces' part included. The table itself holds the runs' loads unscaled.
- **First row.** Apart from the fall at 25 to 30 degrees, C_M rises with the angle to 45 degrees: the wind's moment
  turns the table further in the direction it is already turned. The flat table's is zero to 3e-4. The centre of pressure is
  0.05 to 0.20 chords from the axis towards the edge that meets the wind.
- **Slope.** A single line's slope is 1.1 to 3.0 per radian for the first row, except -3.6 (-30 to -25 degrees),
  -2.8 (25 to 30), -3.2 (-55 to -45) and -2.3 (45 to 55). The slope the reader returns at an angle is the mean of the two
  lines that meet there, so it is negative at 25, 30, 45 and 55 degrees of either sign. The interior rows' lines go
  from -8.4 (25 to 30 degrees) to 7.3 (-45 to -35): do not use their slope above 20 degrees.
- **The slope is at a fixed `un2`.** The slab changes with the angle, and the first row's `un2` falls from 4.56 m2/s2 at 5
  degrees to 2.57 at 25 and 1.57 at 55. The reader's slope of the moment leaves that out: at 10 degrees it is 1.8 times
  the change of the runs' own moment (99 against 54 m5/s2 per radian). A model that lets the table turn in a given wind
  needs `un2` at each angle, or the slope of `cm_ref`, which is on the inflow's speed.
- **Interpolation.** Leaving one angle out and interpolating from its neighbours misses the first row's C_M by 0.3 to
  9 % of its value at 15, 20 and 35 degrees (either sign), by 14 to 28 % at 5 and 10, and by 22 to 41 % at 25, 30 and
  45. For the interior rows' C_M the miss is 1 to 27 % up to 20 degrees and at the negative angles, and 43, 97, 49 and
  127 % at 25, 30, 35 and 45 degrees.
- **Force direction.** The first row's force is closer to the table's normal at larger angles: its part along the
  chord is 0.4 to 0.6 of the normal part at 5 degrees, 0.2 at 25 and 0.1 at 55. C_X at small angles is mostly not a
  pressure across the table: the pressure on the closed faces is 5.8 of the 20.4 m4/s2 at 5 degrees and 31.6 of 53.6 at 25,
  and the rest is the stress and the momentum flux on the cells' faces.
- **Interior rows.** `un2` is 2 to 10 times smaller than at the first row (1.2 times for the flat table) and the moment 0.2 to 0.5 times the first
  row's to 25 degrees. The coefficients are larger because they are taken on that weak wind. At positive angles
  the interior moment is 0.09 and 0.06 of the first row's at 30 and 35 degrees, changes sign before 45 and is -0.3 of it at
  55. Rows 5 to 8 have C_M 1.08, 1.10, 1.10 and 1.11 at 25 degrees and -1.13, -1.05, -1.01 and -0.82 at -25; at 45
  degrees they do not agree (-0.41, -0.22, -0.09, 0.06).
- **Read back.** The table read by `tools/pv_moment_table.py` gives the first row's moment and force of each of
  the 19 runs, and the interior rows' mean coefficients, to 4.6e-10 (`pv_moment.py reproduce`; the table has 10
  digits).

**Wind speed** (`pv_moment.py checks`). At 25 degrees, u* = 0.15 and 0.4 m/s give the coefficients of 0.3 m/s
within 0.01 % at the first row and 0.1 % in the interior rows.

**Oblique wind.** At 25 degrees, relative to the head-on case:

| Inflow off the normal | C_M first | C_X first | C_Z first | C_M interior | C_X interior | C_Z interior |
|---|---|---|---|---|---|---|
| 30 degrees | 0.75 | 0.77 | 0.75 | 0.47 | 0.48 | 0.48 |
| 60 degrees | 0.36 | 0.44 | 0.36 | 0.18 | 0.24 | 0.22 |

The coefficients divide by `un2`, the mean of |U| u_n, which keeps the wind's speed along the rows; on it the
table does not carry to an oblique wind. The loads themselves, divided by the square of the cosine of the
inflow's angle, are 1.01 (moment), 1.04 (F_x) and 1.01 (F_z) of the head-on first row's at 30 degrees and 1.03,
1.25 and 1.01 at 60 degrees. The interior rows' are 1.02 to 1.07 at 30 degrees and 1.12 to 1.58 at 60.

**Cell size.** The table is not independent of the cells. Ratios to the table's mesh at 25 degrees, either sign:

| Case | Cells x / z (m) | Steady | Closed width (m) | Row class | `un2` | Moment | Moment at the table's width | F_x | F_z | C_M |
|---|---|---|---|---|---|---|---|---|---|---|
| `p25_coarse` | 0.5 / 0.1 | no | 2.0 | first | 0.90 | 0.80 | 0.80 | 1.03 | 0.94 | 0.89 |
| | | | | interior | 0.70 | 0.46 | 0.46 | 1.02 | 0.98 | 0.66 |
| `p25_layers` | 0.25 / 0.1 | no | 2.0 | first | 1.05 | 1.10 | 1.10 | 0.94 | 1.04 | 1.04 |
| | | | | interior | 1.06 | 1.06 | 1.06 | 0.98 | 1.03 | 1.00 |
| `p25_fine` | 0.125 / 0.05 | by r | 1.75 | first | 1.05 | 0.79 | 1.03 | 1.01 | 1.02 | 0.75 |
| | | | | interior | 1.05 | 0.73 | 0.95 | 0.99 | 1.04 | 0.69 |
| `m25_coarse` | 0.5 / 0.1 | yes | 2.0 | first | 0.90 | 0.91 | 0.91 | 1.10 | 0.98 | 1.02 |
| | | | | interior | 0.73 | 0.88 | 0.88 | 1.02 | 0.84 | 1.20 |
| `m25_layers` | 0.25 / 0.1 | yes | 2.0 | first | 1.04 | 1.05 | 1.05 | 0.96 | 1.00 | 1.01 |
| | | | | interior | 1.07 | 1.07 | 1.07 | 0.98 | 1.03 | 0.99 |
| `m25_fine` | 0.125 / 0.05 | by r | 1.75 | first | 1.10 | 0.77 | 1.01 | 1.02 | 0.94 | 0.71 |
| | | | | interior | 1.07 | 0.84 | 1.10 | 0.99 | 0.90 | 0.78 |

- Steady "no": the case stopped at 6000 iterations with r up to 1.4e-2 (`p25_coarse`) and 1.5e-3 (`p25_layers`) over its
  last 1000, so its ratios carry that too. "By r": `p25_fine` and `m25_fine` stopped at 12000 iterations with r at
  7.6e-6 and 5.5e-6 or less over the last 1000 and the k residual at 8.0e-5 and 5.6e-5, still falling (the bound is
  5e-5).
- On cells half as long the forces and `un2` change by 5 % or less at 25 degrees and 10 % or less at -25. The moment
  falls by 21 and 23 % at the first row and by 27 and 16 % in the interior rows (25 and -25 degrees).
  The closed width is 1.75 m there instead of 2.0 m (the tilted chord spans 1.81 m).
  "Moment at the table's width" multiplies the moment by (2.0 / closed width)^2, the scaling of a moment with the
  width it acts on at a fixed pressure; it is then within 3 % of the table's at the first row,
  and 5 % below (25 degrees) and 10 % above it (-25) in the interior rows. The closed width thus accounts for most of
  the fall, except in the interior rows at -25 degrees, where the scaling overshoots.
- The table's moment is thus larger in size than on the finer cells by 27 % (first row) and 37 % (interior rows) at
  25 degrees and by 29 and 19 % at -25. No other angle was run on the finer cells.

**Limits.**
- One array (chord, pitch, axis height), a neutral inflow normal to the rows, flat ground, 0.25 m cells.
- The closed width follows the cells (above). Between 25 and 30 degrees, either sign, the slope has the wrong sign;
  between 45 and 55 its sign is not known.
- The table is of steady flow with all rows at one angle: no damping by the table's motion, no gusts, no row that turns
  alone.
- The moment depends on the cells more than the forces do (19 to 37 % at 25 degrees of either sign
  against at most 10 %, above).
- The moment's size and the centre of pressure have not been compared with measurements at any angle.
- A table 7.8 m long blocks all 8 m of the periodic span, and the coefficients divide by 7.8 m: per metre of table
  they are 2.6 % high.
- The reader's mirror image is for a wind that is reversed, not for a slab wind that is negative in a wake.
- Two row classes. Rows 2 to 4 belong to neither, and their C_M is not bounded by the two (at -55 degrees row 3 has
  -3.61, the first row -0.65 and the interior rows -2.66). The last row's C_M is 0.7 to 0.8 of the interior rows' at
  negative angles and 1.0 to 1.4 times it from 5 to 35 degrees (every row is in `moment_results.csv`).
- Eight rows do not reach a state that repeats from row to row (`../PV_Array_Sweep/README.md`).

## CTest
| Test | Label | What it checks |
|---|---|---|
| `pv_moment_table_reader` | unit | the reader: the file's points exactly, a linear M between them, refusals outside the range and inside an excluded range, the mirror image for a wind onto the back, files that are not tables |
| `pv_moment_selftest` | smoke | the script's arithmetic on made-up fields with closed-form answers |
| `pv_moment_table_current` | smoke | `moment_table.txt` is the table of `moment_results.csv` |
| `pv_moment_table_reproduces_runs` | smoke | the table read back gives each run's moment and force (1e-8) |
| `pv_moment_short_np1`, `_np2`, `_np4` (each with `_rows`), `pv_moment_short_same` | smoke | 30 iterations of `p25` on 1, 2 and 4 ranks: the same rows (1e-6; the 10 digits written agree; `fy`, zero but for round-off, is compared against `fx`) |
| `pv_torsion_selftest` | unit | the torsion tool's closed forms (needs numpy) |
| `pv_torsion_solver_file` | smoke | the torsion tool on the wind file that `pv_moment_short_np4` writes: one table of eight in the first row, a twist of 0.33 degrees (needs numpy) |
| `pv_moment_short_same_detects_change` | smoke | the same comparison against the stored steady rows reports a difference in a load or in the slab's wind |
| `pv_moment_p25`, `pv_moment_m25` (each with `_rows` and `_stored`) | nightly | the two cases to the steady state give the stored rows (1e-4) |

The short runs also write `pv.table_wind_file`, checked by `pv_wind_panels_ranks`, `pv_wind_panels_plotfile` and
`pv_wind_plotfile_detects_change` (smoke; `../PV_Array_Flow/check_pv_wind.py`).

The one-line mutants of the reader and of the script are in `tools/pv_moment_mutants.py` (`docs/testing.rst`).
The other cases are run by hand (How to run).
