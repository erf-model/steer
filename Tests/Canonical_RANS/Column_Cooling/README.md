# Column_Cooling

## Purpose
A cooled surface in the time-marching column first guess (`init.column_stability = surface_cooling`), and the
cooling rate found for an Obukhov length together with a target wind. The column is the GABLS1 set-up: 128 layers of
3.125 m to 400 m over flat ground, z0 = 0.1 m, f = 1.39e-4 1/s (72.6 N), a geostrophic wind of 8 m/s, theta 265 K
to 100 m and then 0.01 K/m, a slip top with that gradient and no Rayleigh layer. The surface starts at 265 K and is
marched for 9 h in 10 s steps.

- `inputs_column_cooling`: the rate is given, -0.25 K/h.
- `inputs_column_cooling_mol`: `init.column_mol = 100` in place of the rate, `init.column_finish = hold_theta`, and
  6 m/s along x at 79.6875 m (a cell centre). The column searches the rate; each try marches, holds theta and solves
  u, v and k to steady state, and adjusts the geostrophic wind to the target. The 3-D run takes the column's flux
  (`bc.surface_stability = heat_flux`).

The 3-D run stops after one iteration: the checks are on the column.

## Files
| File | Role |
|---|---|
| `inputs_column_cooling` | The given rate. |
| `inputs_column_cooling_mol` | The rate found for L = 100 m with a target wind. |
| `check_column_cooling.py` | Runs the application and checks the column table's header and the log (standard library only). |

## Data and acknowledgements
No external data. The set-up follows the GABLS1 intercomparison's case description; no published results are
compared here.

## How to run
```bash
ctest --test-dir <build> -R "column_cooling|column_finish"
```

## Expected Results
- Given rate: the surface theta at 9 h is 265 - 0.25 x 9 = 262.75 K to 1e-6 K; the flux is downward and 1/L > 0.
  Measured: u* 0.301 m/s, q -0.0116 K m/s, L 155 m.
- Found rate: L is 100 m to 2 % (measured 100.7 m after 4 tries, rate -0.2992 K/h); the log names the rate found and
  the held finish; the 3-D run takes the column's flux, and the restart line gives the table header's flux; the
  column's wind at 79.6875 m is 6 m/s along x to 1e-3 m/s. About 4 s on a laptop.

## CTest
| Test | Checks |
|---|---|
| `rt_column_cooling_rate` | The given rate. |
| `rt_column_cooling_mol_target` | The rate found for L = 100 m with the target wind, the 3-D run taking the flux. |
| `abort_column_cooling_steady` | `surface_cooling` without `init.column_time` stops the run. |
| `abort_column_finish_value` | An unknown `init.column_finish` stops the run. |
