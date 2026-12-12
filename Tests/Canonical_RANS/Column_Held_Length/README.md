# Column_Held_Length

## Purpose
A given Obukhov length in the time-marching column first guess (`init.column_stability = mol` with
`init.column_mol` and `init.column_time`), then the held finish (`init.column_finish = hold_theta`). The surface keeps
L at every step (Monin-Obukhov similarity for that L, its flux into the first cell), the column is marched, theta is
held, and u, v and k are solved to steady state with u* from the held wind. This is the unstable step of a two-step
column workflow (a fixed L, a march, theta held); the stable step is the cooling rate found for L
(`Tests/Canonical_RANS/Column_Cooling`).

The column: 128 layers of 3.125 m to 400 m over flat ground, z0 = 0.1 m, f at 45 N, a geostrophic wind of 8 m/s,
theta 300 K to 200 m, a 5 K inversion to 250 m and then 0.003 K/m, a reference theta of 300 K. The surface keeps
L = -200 m for 3 h in 10 s steps; the target wind is 6 m/s along x at 79.6875 m (a cell centre). The 3-D run takes the
column's flux (`bc.surface_stability = heat_flux`) and stops after one iteration: the checks are on the column.

Before this case, the held finish took k production from the wind at the start of each step. Over this inversion it
stalled (the change stopped near 0.1 with steps of 1e5 s); it now takes the step's new wind, as the march does.

## Files
| File | Role |
|---|---|
| `inputs_column_held_length` | L = -200 m, marched, held, with a target wind. |
| `check_column_held_length.py` | Runs the application and checks the column table's header and the log (standard library only). |

## Data and acknowledgements
No external data. The set-up is synthetic; it follows the unstable step of the column workflow of the amrTerrain
column solver (a fixed Obukhov length of -200 m, theta held, a target wind).

## How to run
```bash
ctest --test-dir <build> -R "column_held_length|column_finish_neutral"
```

## Expected Results
- The table header's 1/L is -0.005 1/m to 1e-6 (relative); the header's u* and flux give L back,
  -u*^3 theta0 / (kappa g q) = -200 m to 1e-5; the flux is upward, the first cell is warmer than the second, and the
  heat content above the sounding is 0.6 to 1.1 of q times 3 h (a bound: the march's flux follows u*; the exact
  per-step budget is the unit test `ColumnFixedLength.MarchKeepsTheLength`). Measured (printed, not checked):
  q 0.0233 K m/s, u* 0.397 m/s, heat content 0.78 of q T.
- The log names the held finish (93 held steps, printed, not checked) and the 3-D run taking the column's flux; the
  restart line gives the header's flux.
- The column's wind at 79.6875 m is 6 m/s along x to 1e-3 m/s (7 forcing adjustments, printed, not checked). About
  1 s on a laptop.

## CTest
| Test | Checks |
|---|---|
| `rt_column_held_length` | The given L kept through the march and the held finish, the target wind, the 3-D run taking the flux. |
| `abort_column_finish_neutral` | `hold_theta` with the neutral surface (`mol` and `init.column_mol = 0`) stops the run. |
