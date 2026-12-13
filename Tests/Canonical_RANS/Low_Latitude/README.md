# Low_Latitude

## Purpose
The low-latitude column (`init.column_low_latitude_cutoff`, default 5 degrees) at Singapore's latitude (1.35 degrees
north) and at the equator. At these latitudes geostrophic forcing f (W - G) is too weak to drive the column:
f = 3.4e-6 1/s at 1.35 degrees, and 0 at the equator. Below the cutoff the column has no Coriolis term and is driven
by its velocity sponge, which relaxes u and v to the top wind (the geostrophic wind) above
`init.column_velocity_sponge_height`. The target-wind search scales the top wind until the wind at 100 m is the target.
The 3-D run keeps Coriolis and geostrophic forcing at the deck's latitude, with the column's top wind, and is driven from
its inflow faces (`bc.inflow_profile = column`).

This is amrTerrain's `lowLatitudeCutoff` with `oneDSolverVelocitySpongeHeight` and `oneDSolverVelocitySpongeTimescale`.
The deck follows the Column_Inflow hill (round Agnesi hill, 100 m high, 400 m half-width, 3.2 km square, 16 x 16 x 32
cells on four boxes, inflow on x-lo and y-lo, z0 = 0.05 m, no gravity) with the target of amrTerrain's Singapore
precursor tests, (12, 2) m/s at 100 m, and the sponge from 600 m at 1/60 s.

## Files
| File | Role |
|---|---|
| `inputs_low_latitude` | 1.35 degrees: the column with the sponge and the target, then the hill. `steady.max_iterations` is given on the command line. Writes `low_latitude_inflow.txt`. |
| `inputs_low_latitude_equator` | The same deck at latitude 0 (geostrophic forcing accepted: the geostrophic wind is the column's top wind). Writes `equator_inflow.txt`. |
| `inputs_low_latitude_equator_restart` | The equator deck for a restart: no `init.*` keys and no `io.column_guess_file`, its own output names. Without `io.restart` it is refused (latitude 0 with no column); with `init.first_guess=column` on the command line it is refused for the missing sponge. |
| `inputs_low_latitude_coriolis` | The column before the cutoff: `init.column_low_latitude_cutoff = 0`, no sponge. Writes `coriolis_inflow.txt`. |
| `Gold/coriolis_column.txt` | That column written by STEER before the cutoff was added (main at 6ef55ee; bit-identical to this branch on Mac/clang). |
| `check_low_latitude.py` | `column`: no veer from the top wind (1e-6 rad), the target at 100 m (2e-3 m/s), the log's no-Coriolis line. `same`: two tables equal value for value. `gold`: a table against a gold to 1e-6 of each column's largest value. |

## Data and acknowledgements
No external data. The target wind and sponge are those of the amrTerrain Singapore precursor tests (SRTM terrain
there; flat or analytic terrain here).

## How to run
From a build directory (`steer` built), in an empty folder:
```bash
mpiexec -n 2 ../steer ../Tests/Canonical_RANS/Low_Latitude/inputs_low_latitude steady.max_iterations=600 > sg.log 2>&1
```
```bash
python3 ../Tests/Canonical_RANS/Low_Latitude/check_low_latitude.py column low_latitude_inflow.txt sg.log 12 2 100 0.05
```
The equator deck runs the same way; `check_low_latitude.py same low_latitude_inflow.txt equator_inflow.txt` compares
the two columns.

## Expected Results
The column (both latitudes): steady after 122 steps in 3 columns, u* 0.640 m/s, top wind (18.5045, 3.08409) m/s after
2 adjustments, along the target to 4e-10 rad; wind at 100 m (11.9994, 1.9999) m/s; U(100 m)/U_top = 0.65. The two
tables are equal value for value (f = 0 in both columns).

The 3-D runs are steady after 97 iterations each (2 ranks, about 3 s). The 1.35-degree and equator fields differ by
at most 0.002 m/s in u and 0.008 m/s in v (fcompare, absolute): over 3.2 km the forcing f (U_top - U) is a few
1e-5 m/s^2.

Without the sponge (`init.column_low_latitude_cutoff = 0`, the column before this option; `rt_low_latitude_coriolis`): the column at
1.35 degrees converges after 762 steps in 14 columns, but the target needs a geostrophic wind of (30.2, -71.3) m/s,
77 m/s at 80 degrees from the target. With the default cutoff that deck stops and names both keys.

Limits:
- The sponge acts on the column only. The 3-D run has no velocity damping aloft; its upper wind comes from the inflow
  faces.
- With `init.column_low_latitude_cutoff = 0` and the sponge (Coriolis kept) the column at 1.35 degrees turns the wind
  by 0.3 degrees below the sponge; that column is not checked by a CTest.
- Only a neutral column is run here. A steady stable column (`init.column_mol` > 0) driven by the sponge does not
  converge and is refused; the marching column with `init.column_finish = hold_theta` converges (see
  docs/initial_conditions.rst, "Low latitudes", for this and the jump at the cutoff latitude).

## CTest
All tests have the labels `regression;smoke` and run on 1 or 2 ranks, about 7 s in all.

| Test | Check |
|---|---|
| `rt_low_latitude_clean` | Makes the run folders. |
| `rt_low_latitude_sg` | 1.35 degrees, 4 iterations; the log says the column has no Coriolis term. |
| `rt_low_latitude_equator` | Latitude 0, 4 iterations. |
| `rt_low_latitude_column` | `column` on the 1.35-degree table: no veer, the target at 100 m. |
| `rt_low_latitude_same` | `same`: the 1.35-degree and equator tables are equal to the last bit. |
| `rt_low_latitude_equator_first`, `rt_low_latitude_equator_restart`, `rt_low_latitude_equator_restart_matches` | Latitude 0: 2 iterations, a restart to 4 (geostrophic forcing at latitude 0 accepted on the restart), equal to the uninterrupted run (fcompare, zero tolerances). |
| `rt_low_latitude_coriolis`, `rt_low_latitude_coriolis_gold` | Old-vs-new: the cutoff-0 column without a sponge matches the gold written before this option (1e-6). |
| `abort_low_latitude_equator_no_column` | Latitude 0 without the column is refused. |
| `abort_low_latitude_no_sponge` | The column below the cutoff without a sponge is refused, naming both keys. |
