# PV_Geometry

## Purpose
The PV panel geometry (`pv.*`, `docs/pv_arrays.rst`) in a run without a stage. The plotfile holds `pv_area`,
`pv_count`, `pv_nx`, `pv_ny`, `pv_nz`, `pv_offset` and `pv_blocked`. Two closed forms are checked: the cells hold the
tables' area, and each column under a table has exactly one blocked z-face, at the table's height. Fixed rows and
single-axis trackers are both checked. The same tables given as rows and as a `pv.file`, on two box layouts and rank
counts, give the same plotfile. The refusals name their inputs.

## Files
| File | Role |
|---|---|
| `inputs_rows` | 48 x 32 x 40 cells of 1 m x 1 m x 0.1 m, 16 x 16 boxes, periodic in y; three rows of two tables facing 200°, tilted 25°. |
| `inputs_tracker` | The same mesh; three tracker rows with north-south axes 8 m apart, turned 35° to face west, the axes 1.6 m up. |
| `inputs_file` | The same mesh on 8 x 8 boxes with `pv.layout = file`; `pv.file` is given on the command line. |
| `pv_tables.txt` | The six tables of `inputs_rows`, one per line. |
| `pv_tables_tracker.txt` | The three tables of `inputs_tracker`, the clearance 1.6 − 1.1 sin 35° m. |
| `pv_tables_changed.txt` | The same with every clearance 0.1 m higher: the check must fail on it. |
| `pv_tables_bad.txt` | A line with 6 numbers: refused, naming the line. |
| `check_pv.py` | The plotfile against a table file (area sum, blocked z-face per column); the exit code is the verdict. |

## Data and acknowledgements
No external data: the tables are made up for the test.

## How to run
```bash
ctest --test-dir <build> -R "pv_geometry|abort_pv" --output-on-failure
```

## Expected Results
`pv_geometry_check` prints `area: cells 105.6 m^2, tables 105.6 m^2` and `columns under a table: 100`, then `PASS`.
`pv_geometry_tracker_check` prints `area: cells 66 m^2, tables 66 m^2` and `columns under a table: 60`, then `PASS`.
`pv_geometry_file_matches` reports `PLOTFILE AGREE`. The log of each run gives the tables' area, the cells' sum and the
blocked faces in each direction (the x and y counts are for information; they are not checked). The `abort_pv_*`
tests each match the refusal's message.

## CTest
`pv_geometry_clean`, `pv_geometry_rows`, `pv_geometry_check`, `pv_geometry_check_detects_change` (fails on purpose),
`pv_geometry_file`, `pv_geometry_file_matches`, `pv_geometry_tracker`, `pv_geometry_tracker_check`,
`abort_pv_no_stage`, `abort_pv_inputs`, `abort_pv_file_line`, `abort_pv_immersed`, `abort_pv_unsupported`.
