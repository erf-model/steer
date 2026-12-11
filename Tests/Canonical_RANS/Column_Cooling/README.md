# Column_Cooling

## Purpose
A cooled surface in the time-marching column first guess (`init.column_stability = surface_cooling`), and the
cooling rate found for an Obukhov length together with a target wind. The column is the GABLS1 set-up of Beare et
al. (2006): 128 layers of 3.125 m to 400 m over flat ground, z0 = 0.1 m, f = 1.39e-4 1/s (72.6 N), a geostrophic
wind of 8 m/s, theta 265 K to 100 m and then 0.01 K/m, a reference theta of 263.5 K and kappa = 0.4, a slip top with
that gradient. Unlike the paper, there is no damping layer above 300 m, and the stable functions take beta = 5 (the
paper recommends 4.8 for momentum and 7.8 for heat). The surface starts at 265 K and is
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
The set-up and the reference ranges are from the GABLS1 large-eddy simulation intercomparison:

- R. J. Beare, M. K. MacVean, A. A. M. Holtslag, J. Cuxart, I. Esau, J.-C. Golaz, M. A. Jimenez, M. Khairoutdinov,
  B. Kosovic, D. Lewellen, T. S. Lund, J. K. Lundquist, A. McCabe, A. F. Moene, Y. Noh, S. Raasch and P. Sullivan,
  "An intercomparison of large-eddy simulations of the stable boundary layer", Boundary-Layer Meteorology 118,
  247-272 (2006), doi:10.1007/s10546-004-2820-6.

We thank the GABLS1 participants for the case and its published results. Only the case description and two ranges
from the text (p. 253: the surface buoyancy flux and the friction velocity after 9 h) are used; no data files are
redistributed, and nothing needs to be downloaded.

## How to run
```bash
ctest --test-dir <build> -R "column_cooling|column_finish"
```

## Expected Results
- Given rate: the surface theta at 9 h is 265 - 0.25 x 9 = 262.75 K to 1e-6 K; the flux is downward and 1/L > 0;
  the surface buoyancy flux g q / 263.5 K is inside the range of the paper's LES, -5.5e-4 to -3.5e-4 m^2 s^-3.
  Measured: -4.25e-4 m^2 s^-3, q -0.0114 K m/s, L 156 m; u* 0.298 m/s, about 6 % above the LES range of 0.24 to
  0.28 m/s (printed, not checked); the jet 9.8 m/s at 208 m (LES about 9.5 m/s at 150-200 m).
- Found rate: L is 100 m to 2 % (measured 100.5 m after 4 tries, rate -0.2927 K/h); the log names the rate found and
  the held finish; the 3-D run takes the column's flux, and the restart line gives the table header's flux; the
  column's wind at 79.6875 m is 6 m/s along x to 1e-3 m/s. About 4 s on a laptop.

## CTest
| Test | Checks |
|---|---|
| `rt_column_cooling_rate` | The given rate, and the GABLS1 buoyancy-flux range. |
| `rt_column_cooling_mol_target` | The rate found for L = 100 m with the target wind, the 3-D run taking the flux. |
| `abort_column_cooling_steady` | `surface_cooling` without `init.column_time` stops the run. |
| `abort_column_finish_value` | An unknown `init.column_finish` stops the run. |
