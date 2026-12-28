# PV_Moment_Table

## Purpose
The moment of a tracker table about its axis, and its force, over the table's angle: resolved runs of an eight-row
array at 18 angles, the results of every row of every run, and the table of coefficients made from them
(`moment_table.txt`), which `tools/pv_moment_table.py` reads. The table is the first part of a simplified model of
the tables' loading and movement (`docs/pv_arrays.rst`, Moment table of a tracker table): one torsion equation
per table, driven by this table and the wind at each table of a farm run. The solver has no new input.

The coefficients come from STEER's own runs and are compared with no measurement. The chord is two cells long:
the first row's moment has steps in the angle of about 0.13 in C_M, the slope between two neighbouring angles
follows those steps, and the interior rows' moment at positive angles depends on the row (Expected Results,
Limits).

**The domain.** 160 m x 8 m x 62 m, as `../PV_Array_Sweep`: 1 m cells in x and y, 0.1 m layers to 3 m, then each
layer 1.1 times the last (72 layers, `zlevels.txt`). Inflow at low x (a neutral log law, u* = 0.3 m/s over
z0 = 0.03 m, 4.25 m/s at 10 m), outflow at high x, periodic in y, a slip lid. No heat, no buoyancy, no vapour.
The closure uses the recommended setting (`docs/turbulence_model.rst`).

**The array.** Eight rows of tracker tables (`pv.mount = tracker`), chord 2 m, length 7.8 m, pitch 6 m, the axis
1.5 m above the ground at the middle of the chord, the first row's axis 30 m from the inflow. Every table of a run
has the same angle (`pv.tracker_angle`).

**The cases.** `pNN` is the angle +NN degrees (the low edge meets the wind), `mNN` the angle -NN degrees (the high
edge meets it), for NN = 5, 10, 15, 20, 25, 30, 35, 45 and 55. Not in the table: `p25_u015` and `p25_u040`
(25 degrees at u* = 0.15 and 0.4 m/s), `p25_d30` and `p25_d60` (the inflow 30 and 60 degrees off the rows'
normal), `p25_fine` and `m25_fine` (0.5 m cells in x and y). A flat table (0 degrees) is not run: that run does not
reach a steady state.

## Files
- `inputs_base`: the deck; `pv_moment.py` adds the keys a case changes.
- `zlevels.txt`: the level heights (the sweep's).
- `pv_moment.py`: the cases, the runs, the results, the table and its checks (`pv_moment.py --help`).
- `moment_results.csv`: one line per row of tables of every case (columns below).
- `moment_table.txt`: the table, written from the results by `pv_moment.py table`.
- `../../../tools/pv_moment_table.py`: the table's reader, with `tools/test_pv_moment_table.py`.

Columns of `moment_results.csv` (loads per unit density, as `pv.force_file` writes them):

| Column | Unit | Meaning |
|---|---|---|
| `case`, `angle`, `ustar`, `direction` | -, degrees, m/s, degrees | the case and what it sets |
| `row` | - | the row of tables, 1 the first the wind meets |
| `iterations`, `converged`, `residual` | -, 0 or 1, - | the run's iterations, whether it reached the steady state, its last residual norm |
| `u_ref` | m/s | the inflow's speed at 10 m |
| `un2` | m2/s2 | the mean of \|U\| u_n over the row's slab: low edge to top edge, its own pitch |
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
python3 ../../../tools/pv_moment_table.py at moment_table.txt first 25 1.78
```
A steady case of the table takes 3776 to 4831 iterations. A case that finished is skipped the next time. `run`
without case names runs all 24 cases, the two on 0.5 m cells (four times the cells) included; name the cases to
run fewer. `--jobs J` runs J cases at a time, each on `--np` ranks. Keep the run folder outside the source tree
(a build directory, as above): the plotfiles are not for the repository. `collect` and `same` do not compare the
iteration count or the residual.

## Expected Results
**Steady state.** 17 of the 18 cases of the table reach the steady state. `m10` does not: its residual cycles
between 7.7e-3 and 9.0e-3 to the last of its 6000 iterations. The table therefore excludes -15 to 5 degrees (the
flat table and `m10`; `m05` is steady but stands alone between them and is left out) and holds -55 to -15 and
5 to 55 degrees. Of the six cases outside the table, five
reach the steady state (`m25_fine` in 1502 iterations). `p25_fine` does not: its residual stays between 1.1e-2
and 1.9e-2 from iteration 4000 to the last of its 6000.

**The table** (`moment_table.txt`; coefficients on the slab's wind, `un2`):

| Angle | C_M first | C_X first | C_Z first | C_M interior | C_X interior | C_Z interior |
|---|---|---|---|---|---|---|
| -55 | -3.18 | 18.4 | 14.6 | -8.74 | 44.1 | 20.4 |
| -45 | -2.35 | 13.1 | 11.9 | -6.51 | 34.1 | 19.3 |
| -35 | -1.84 | 9.93 | 9.85 | -4.44 | 27.0 | 16.2 |
| -30 | -1.39 | 7.58 | 8.14 | -2.85 | 20.9 | 13.0 |
| -25 | -0.984 | 5.81 | 6.65 | -1.72 | 16.0 | 9.68 |
| -20 | -0.828 | 4.67 | 5.27 | -0.953 | 12.2 | 7.07 |
| -15 | -0.636 | 4.56 | 5.28 | -0.989 | 12.1 | 6.31 |
| 5 | -0.035 | 1.46 | -0.724 | -0.258 | 4.21 | -2.90 |
| 10 | 0.258 | 2.67 | -1.55 | 0.425 | 8.90 | -5.43 |
| 15 | 0.274 | 3.44 | -2.37 | 0.270 | 12.0 | -8.57 |
| 20 | 0.542 | 3.34 | -2.40 | 0.591 | 12.4 | -7.94 |
| 25 | 0.551 | 4.16 | -3.17 | 0.161 | 16.2 | -11.8 |
| 30 | 0.847 | 5.10 | -3.86 | -0.359 | 21.1 | -15.0 |
| 35 | 1.16 | 6.29 | -4.37 | -1.43 | 27.6 | -18.4 |
| 45 | 1.49 | 7.74 | -4.75 | -3.21 | 35.8 | -22.1 |
| 55 | 2.07 | 10.6 | -4.77 | -5.97 | 48.7 | -23.6 |

- **First row.** C_M rises with the angle over the whole table. The centre of pressure is 0.09 to 0.18 chords
  from the axis towards the edge that meets the wind (-0.04 at 5 degrees, where the moment has the other sign).
- **Steps.** On 1 m cells a table blocks two horizontal faces per metre of span, 0.5 m either side of the axis,
  each at the face nearest to the table: 0, 0.1, 0.1, 0.2, 0.2, 0.3, 0.4, 0.5 and 0.7 m from the axis height at
  5, 10, 15, 20, 25, 30, 35, 45 and 55 degrees. These two faces carry most of the moment. So 5 degrees is a
  flat table with its vertical faces, 10 and 15 degrees share their horizontal faces and so do 20 and 25, and
  35 degrees is 1e-4 m from the next face (0.5 tan 35 = 0.3501). The first row's moment at 10 and 15 degrees
  (8.28 and 8.09 m5/s2) and at 20 and 25 (16.29 and 15.30) is nearly equal in pairs.
- **Slope.** The slope the reader returns at the table's angles (the mean of the two lines that meet there) is
  1.6 to 4.9 per radian for the first row. A single line's slope is 0.10 (20 to 25 degrees) to 5.2 (-35 to -30
  degrees) per radian: just either side of 20 degrees the reader returns 3.1 and 0.10. The slope between two
  neighbouring angles follows the steps, not the table's aerodynamics.
- **Interpolation.** Leaving one angle out and interpolating from its neighbours misses the first row's C_M by
  0.10 to 0.16 between 10 and 25 degrees (24 to 54 % of the value) and by 1 to 13 % elsewhere; C_X by up to
  14 % and C_Z by up to 17 %. For the interior rows' C_M the miss is 28 to 99 % between 10 and 30 degrees and
  42 % at -20 degrees, 1 to 15 % elsewhere; C_X up to 15 %, C_Z up to 28 %.
- **Force direction.** The first row's force is not normal to the table: its part along the chord is 1.6 times
  the normal part at 5 degrees, 0.5 at 25 and 0.2 at 55. C_X at small angles is mostly the stress and the
  momentum flux on the cells' faces, not a pressure difference across the table.
- **Interior rows.** `un2` is 4 to 16 times smaller than at the first row. The moment itself is 1.6 times the
  first row's at 5 degrees and 35 times smaller at 25 degrees; the coefficients are larger because they are taken
  on that weak wind. C_M is not monotonic between 5 and 25 degrees and changes sign above 25 degrees. At
  positive angles the interior rows do not agree with each other: rows 5, 6, 7 and 8 have C_M 0.09, 0.16, 0.23
  and 0.28 at 25 degrees and -0.52, -0.35, -0.21 and -0.07 at 30. At -25 degrees their moments agree within 3 %
  (-4.80, -4.71, -4.85, -4.94 m5/s2). The interior force changes little with the angle while `un2` falls, so a
  load from the interior coefficients is as good as the `un2` it is multiplied by matches these runs'.
- **Read back.** The table read by `tools/pv_moment_table.py` gives the first row's moment and force of each of
  the 16 runs, and the interior rows' mean coefficients, to 4.1e-10 (`pv_moment.py reproduce`; the table has 10
  digits).

**Wind speed** (`pv_moment.py checks`). At 25 degrees, u* = 0.15 and 0.4 m/s give the coefficients of 0.3 m/s
within 0.01 % at the first row and 0.3 % in the interior rows.

**Oblique wind.** At 25 degrees, relative to the head-on case:

| Inflow off the normal | C_M first | C_X first | C_Z first | C_M interior | C_X interior | C_Z interior |
|---|---|---|---|---|---|---|
| 30 degrees | 0.67 | 0.74 | 0.72 | 0.04 | 0.36 | 0.36 |
| 60 degrees | 0.28 | 0.45 | 0.32 | -0.28 | 0.17 | 0.15 |

The coefficients divide by `un2`, the mean of |U| u_n, which keeps the wind's speed along the rows; on it the
table does not carry to an oblique wind. The loads themselves, divided by the square of the cosine of the
inflow's angle, are 0.95 (moment), 1.05 (F_x) and 1.01 (F_z) of the head-on first row's at 30 degrees and 0.84,
1.33 and 0.96 at 60 degrees. The interior rows' moment follows neither (row 5: -0.6 and -5.2 times).

**Cell size.** The table is not independent of the cells. 0.5 m cells in x and y against 1 m cells, at 25
degrees either way (`pv_moment.py checks`):

| Case | Steady | Row class | `un2` | Moment | F_x | F_z | C_M | C_X | C_Z |
|---|---|---|---|---|---|---|---|---|---|
| -25 degrees | yes | first | 1.23 | 1.23 | 0.92 | 1.05 | 1.00 | 0.75 | 0.86 |
| -25 degrees | yes | interior | 1.54 | 1.19 | 0.97 | 1.21 | 0.78 | 0.63 | 0.78 |
| 25 degrees | no | first | 1.27 | 1.55 | 0.96 | 1.41 | 1.22 | 0.76 | 1.11 |
| 25 degrees | no | interior | 1.60 | 7.4 | 0.96 | 1.19 | 4.7 | 0.60 | 0.75 |

(ratios, finer over 1 m.) The slab's wind is 23 to 60 % larger on the finer cells and the first row's moment
23 % larger at -25 degrees; that its C_M agrees within 0.3 % there is those two changes cancelling, not a
converged moment. The interior moment at 25 degrees is a small number on 1 m cells (the two parts of the load
nearly cancel) and its ratio says little. The 25 degree case is not steady on the finer cells, and its numbers
are the last iteration's. The table is made from the 1 m runs only.

**Limits.**
- One array (chord, pitch, axis height), a neutral inflow normal to the rows, flat ground, 1 m cells.
- No entry between -15 and 5 degrees, the range of a stowed tracker. A flat table was not run. The line from 5 to 10 degrees joins
  the flat faces to the first step.
- The chord is two cells long (Steps, Slope, Interpolation above). The moment's size and the centre of pressure
  have not been compared with measurements at any angle.
- A table 7.8 m long blocks all 8 m of the periodic span on 1 m cells, and the coefficients divide by 7.8 m:
  per metre of table they are 2.6 % high.
- The reader's mirror image is for a wind that is reversed, not for a slab wind that is negative in a wake.
- Two row classes. Rows 2 to 4 belong to neither, and their C_M is not bounded by the two (at -55 degrees row 3
  has -14.3, the first row -3.18 and the interior rows -8.74). The last row's C_M is 0.6 to 0.7 of the interior rows' at
  negative angles and 0.2 to 1.8 times it at positive angles (both in `moment_results.csv`).
- Eight rows do not reach a state that repeats from row to row (`../PV_Array_Sweep/README.md`).

## CTest
| Test | Label | What it checks |
|---|---|---|
| `pv_moment_table_reader` | unit | the reader: the file's points exactly, a linear M between them, refusals outside the range and inside an excluded range, the mirror image for a wind onto the back, files that are not tables |
| `pv_moment_selftest` | smoke | the script's arithmetic on made-up fields with closed-form answers |
| `pv_moment_table_current` | smoke | `moment_table.txt` is the table of `moment_results.csv` |
| `pv_moment_table_reproduces_runs` | smoke | the table read back gives each run's moment and force (1e-8) |
| `pv_moment_short_np1`, `_np2`, `_np4` (each with `_rows`), `pv_moment_short_same` | smoke | 30 iterations of `p25` on 1, 2 and 4 ranks: the same rows (1e-6; the 10 digits written agree; `fy`, zero but for round-off, is compared against `fx`) |
| `pv_moment_short_same_detects_change` | smoke | the same comparison against the stored steady rows reports a difference in a load or in the slab's wind |
| `pv_moment_p25`, `pv_moment_m25` (each with `_rows` and `_stored`) | nightly | the two cases to the steady state give the stored rows (1e-4) |

The short runs also write `pv.table_wind_file`, checked by `pv_wind_panels_ranks`, `pv_wind_panels_plotfile` and
`pv_wind_plotfile_detects_change` (smoke; `../PV_Array_Flow/check_pv_wind.py`).

The one-line mutants of the reader and of the script are in `tools/pv_moment_mutants.py` (`docs/testing.rst`).
The other cases are run by hand (How to run).
