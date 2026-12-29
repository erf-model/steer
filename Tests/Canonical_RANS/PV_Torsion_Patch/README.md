# PV_Torsion_Patch

## Purpose
Three rows of resolved tracker tables that turn under their own wind load. The solver is run, each table is twisted by
the load it got, the new angles go to `pv.file`, and the solver is run again until the angles stop changing. The
result is compared with the static twist that `tools/pv_torsion.py` gives from the moment table and the wind of the
first run only. The difference holds the error of the one-way model, in which the tables' motion does not act back on the
flow, that of the moment table's classes of rows, and that of the cells. The solver has no new input.

Everything is steady: no swing, no gust, no motion inside a run. The stiffness is made up, and there is no
measurement to compare with.

**The domain.** 120 m x 8 m x 61 m, on the cells, inflow, closure and tables of `../PV_Moment_Table` (its mesh `table`:
0.25 m in x, 0.05 m layers to 3 m). Three rows instead of eight, their axes at x = 30, 36 and 42 m.

**One step.** With M the moment the solver gives a table about its axis (N m, positive towards a larger angle),
K the stiffness (N m/rad) and theta_0 = 10 degrees the commanded angle, the next run has the angle

    theta = theta_0 + M / K,      M = -rho x (the moment of pv.force_file),   rho = 1.225 kg/m3.

Each table has its own angle. A run starts from the inflow profile, not from the last run: a restart onto changed tables
is refused by the solver. The loop ends after at least two runs, when no angle would change by more than 0.05 degrees
and the next angles close the same cell faces as the last ones.

**The cases.**

| Case | u* (m/s) | K (N m/rad) | First angle | Purpose |
|---|---|---|---|---|
| `u030` | 0.3 | 350 | 10 | the loop at the moment table's wind |
| `u035` | 0.35 | 350 | 10 | a wind between the two, added after `u040` had no answer |
| `u040` | 0.4 | 350 | 10 | the loop at a wind 4/3 as strong |
| `u030_from20` | 0.3 | 350 | 20 | does the loop end at the same angles from above? |
| `stiff` | 0.3 | 1e9 | 10 | tables that cannot turn: the second run repeats the first |

The flow is neutral, so at given angles its loads go with u*^2, and the loop depends on rho u*^2 / K only. The three winds
are three values of that one number: `u040` is also the loop at u* = 0.3 m/s with K = 197 N m/rad. They are not an
independent test of the wind speed.

**The pressure solver.** The deck sets `solver.poisson_backend = gmres_fft`. The ground is flat, so it solves the same
equation as the default `gmres_mlmg`. The last run of `u030` repeated with the default gives the same moments, Fx, Fz and winds
at the tables to 1e-7 after the same 2802 iterations, in 12 minutes instead of 10.5.

## Files
- `inputs_patch`: the deck; `pv_patch.py` adds the keys a case changes.
- `pv_patch.py`: the loop, the results and their checks (`pv_patch.py --help`).
- `patch_results.csv`: one line per row of tables of every run of every loop (columns below).
- `../../../tools/pv_torsion.py`: the model the loops are compared with (`docs/pv_arrays.rst`, Torsion of the tables).
- `../../../tools/pv_patch_mutants.py`: one-line changes of `pv_patch.py`, each of which its self-test has to catch.

Columns of `patch_results.csv`:

| Column | Unit | Meaning |
|---|---|---|
| `case`, `step`, `row` | - | the loop, its run (0 the first), the row of tables (1 the first the wind meets) |
| `ustar`, `stiffness` | m/s, N m/rad | what the case sets |
| `angle`, `next_angle` | degrees | the table's angle in this run, and the one its load gives |
| `moment` | N m | the moment about the axis, towards a larger angle (`RHO` = 1.225 kg/m3) |
| `speed`, `direction`, `k`, `un2`, `k_slab` | m/s, degrees, m2/s2 | the wind at the table, as `pv.table_wind_file` writes it |
| `faces_moved` | - | the cell faces closed or opened since the commanded angle, at one place along the rows |
| `closed_x`, `closed_z` | - | the closed faces of the whole run normal to x and z, from the log |
| `iterations`, `run_converged` | -, 0 or 1 | the run's iterations, whether the solver called it steady |
| `residual`, `residual_max` | - | the last residual norm r, and its largest printed value over the last 1000 iterations |
| `loop_status` | - | `converged`; `cycle` (the next angles are those of an earlier run), `left_range` (beyond 55 degrees), `not_converged` (10 runs) |

## Data and acknowledgements
No external data. Every number comes from the runs of this folder and of `../PV_Moment_Table`.

## How to run
```bash
cd Tests/Canonical_RANS/PV_Torsion_Patch
python3 pv_patch.py list
python3 pv_patch.py run --steer ../../../build-rel/steer --np 2 --jobs 2 --dir ../../../build-rel/pv_patch_runs
python3 pv_patch.py collect --dir ../../../build-rel/pv_patch_runs --out patch_results.csv
python3 pv_patch.py compare patch_results.csv
python3 pv_patch.py at u040 19.3 12.5 12.5 --steer ../../../build-rel/steer --np 2 --dir ../../../build-rel/pv_patch_runs
```
A run that finished is not repeated. Keep the run folder outside the source tree: the plotfiles are not for the
repository. `compare` needs numpy. `run` ends with 0 when every loop ends as listed below (`u040` in its cycle). `at` makes one
run at three given angles and prints the angles its loads give.

## Expected Results
Every run is steady. `compare` exits 0. The tolerances for the first row's twist were set before the first run: 15 %
for the tool's curve `turning` (the moments of runs on these cells) and 25 % for its default `own_width_turning`.

**First row, twist in degrees:**

| Case | Resolved | Runs | `turning` | `own_width_turning` |
|---|---|---|---|---|
| `u030` | 3.80 | 3 | 4.24 (+11.5 %) | 3.94 (+3.6 %) |
| `u030_from20` | 4.47 | 3 | 4.24 (-5.3 %) | 3.94 (-12.0 %) |
| `u035` | 6.21 | 5 | 6.17 (-0.6 %) | 5.58 (-10.1 %) |
| `u040` | none found: 8.77 and 9.53 in turn | 6 | 8.66 | 7.62 |

- **One loop does not converge.** At `u040` the loop goes round between 18.77 and 19.53 degrees at the first row (loads 58.2
  and 53.6 N m), with rows 2 and 3 between 12.3 and 14.0. The plan was a loop that converges at both `u030` and `u040`:
  that is not met. The load changes little while the closed faces stay the same, so an answer would have to lie in one
  combination of the rows' faces that gives itself back. The first row's faces change at 17.45, 18.44, 18.97 and 19.80 degrees,
  those of rows 2 and 3 at 13.01 (next 11.31 and 14.42). All eight combinations round the loop were run (three of them by
  the loop, five with `at`), and one more. Every run is steady and none gives itself back:

  | Row 1 | Rows 2, 3 (below or above 13.01) | Angles run | Angles their loads give |
  |---|---|---|---|
  | 18.44 to 18.97 | below, below | 18.77 12.50 12.34 (loop) | 19.53 13.97 13.67 |
  | 18.44 to 18.97 | above, below | 18.53 13.52 12.64 (loop) | 19.28 13.25 13.09 |
  | 18.44 to 18.97 | below, above | 18.7 12.7 13.3 | 19.43 13.84 13.02 |
  | 18.44 to 18.97 | above, above | 18.7 13.3 13.3 | 19.19 13.14 12.53 |
  | 18.97 to 19.80 | below, below | 19.3 12.5 12.5 | 19.06 13.19 13.34 |
  | 18.97 to 19.80 | above, below | 19.1 13.3 12.7 | 18.85 12.58 12.85 |
  | 18.97 to 19.80 | below, above | 19.1 12.7 13.3 | 18.97 13.08 12.75 |
  | 18.97 to 19.80 | above, above | 19.53 13.97 13.67 (loop) | 18.77 12.50 12.34 |
  | 17.45 to 18.44 | above, below | 18.0 13.25 12.6 | 19.04 13.24 13.09 |

  Below 18.97 the first row's load always turns it above. Above, it holds itself only with row 2 below 13.01, and then row 2's
  load turns row 2 above. The other combinations with the first row below 18.44 were not run. `patch_results.csv` holds the
  loops only.
- **`u035` was added after that**, to have a second wind with an answer. It was chosen because the loads of the
  other loops, scaled with u*^2, put its first row near 16.5 degrees. It ended at 16.21, 0.24 above a change of the faces at
  15.97. It was not started from above, so a second answer there is not excluded.
- **Two answers at `u030`.** From 20 degrees the loop ends 0.67, 0.26 and 0.10 degrees higher (rows 1, 2, 3) than from 10.
  The first row's faces change at 14.42 degrees, between the two ends; its load is 23.2 N m at 13.80 degrees and 27.3 at
  14.47. Both ends give themselves back. The upper one lies 0.05 degrees above the change: a load 1.1 % smaller would lose it.
- **What the test can tell.** A table closes whole faces, so its load jumps at certain angles (at 11.31 degrees 32 faces change
  at one place along the rows) and barely changes between them. On these cells the first row's answer is not unique to 0.7
  degrees at `u030`, 18 % of its twist of 3.80. That is more than the difference from the tool, so `u030` and `u035` do not say
  which of its two curves is the better one. At `u040` `turning` lies 0.1 degrees below the range of the loop and the default
  1.1 below; `turning` comes from runs on these same cells, so this says nothing about a real table.
- **The error of the cells is not known here.** Finer cells were not tried. At 25 degrees, cells half as long give the first
  row a moment 21 % smaller (`../PV_Moment_Table`).
- **Rows 2 and 3.** The tool's twist is 33 to 81 % too large (`u030`, `u035`; 27 to 54 % against `u030_from20`). Most of it
  is there in the first run, before any table has turned: its moment is 41 to 45 % (row 2) and 27 to 31 % (row 3) too large. It
  takes the coefficients of the class `interior`, made from rows 5 to 7 of eight, and rows 2 and 3 are neither these nor the
  first. With the turning come another 15 to 25 % at row 2 and 5 to 12 % at row 3 (0 to 6 % against `u030_from20`). `compare`
  gives no verdict on these rows.
- **The change of the wind.** From the first run to the last, `un2` falls by 30 and 33 % at the first row (`u030`,
  `u035`), 39 and 43 % at the second and 37 and 40 % at the third, as all three rows turn. The tool's curves hold a part of it in
  their factor G: 19 and 23 % at the second row for that row's own twist. No run separates the rest. The second row's moment
  changes by +0.1 and -8 % between the first run and the last, the third's by +10 and +5 %.
- **`stiff`**: the second run has the first one's loads, winds and angles (1e-5; 2e-8
  measured for the loads and `un2`, 1.2e-7 for the angles).
- **Free check:** the first runs' moments at `u040` are 16/9 of those at `u030` to 6e-6.

**Cost.** A run takes 2343 to 3324 iterations, 7 to 13 minutes on 2 ranks of a laptop with two loops at a time; a loop
15 minutes (`stiff`, two runs) to 1 h 10 (`u040`).

## CTest
- `pv_patch_selftest`: the loop on made-up moments with closed-form answers, and every refusal.
- `pv_patch_stored_compare`: `compare` on the stored results (with numpy): every loop ends as listed above, `u040` in its
  cycle, and the first row is within the tolerances at `u030`, `u030_from20` and `u035`.
- `pv_patch_stiff`, `_collect`, `_same_loads`: the loop from start to end on 4 ranks with 30 iterations a run; tables too
  stiff to turn keep the first run's loads.
- `pv_patch_rows`, `pv_patch_layouts`: the first run's tables from `pv.layout = rows` have the loads and winds of those
  from `pv.file`.
- `pv_patch_turned_run`, `pv_patch_turned`: tables at 14, 12 and 13.5 degrees close other faces and get other loads.
- Nightly: `pv_patch_u030`, `_collect`, `_stored`: the loop `u030` to its end gives the stored numbers.
