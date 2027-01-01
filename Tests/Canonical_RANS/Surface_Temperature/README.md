# Surface_Temperature

## Purpose
The ground given its temperature (`bc.surface_stability = surface_temperature`, `docs/boundary_conditions.rst`): with
the ground's potential temperature $\theta_s$ known, $z/L$ of each column follows from the bulk Richardson number of
its first cell, $Ri_b = g d (\theta - \theta_s)/(\theta_0 U^2)$, through $\zeta D_h = Ri_b D_m^2$; then
$u_* = \kappa U/D_m$ and the heat flux is $-u_* \kappa (\theta - \theta_s)/D_h$. Both are checked in every ground
column of a short run, from the wind and θ of the first cell, for one ground temperature (a colder ground) and for a
map that is colder than the air upstream and warmer downstream.

## Files
| File | Role |
|---|---|
| `inputs_temperature` | 24 x 16 x 20 cells of 5 m x 5 m x 1 m, periodic in y, log-law inflow at x = 0, θ solved from 300 K, 40 iterations. The ground's temperature is given on the command line. |
| `check_temperature.py` | `map OUT --slope S --offset O`: writes `x y theta_s` points at the cell centres, $\theta_s = O + S x$. `check PLOT --z0 Z (--theta-s V \| --slope S --offset O)`: $u_*$ and `surface_heat_flux` of the turbulence plotfile against the relations above, with $z/L$ solved in the script by bisection and, on the stable side, also compared with the closed form $Ri_b \ln/(1 - 5 Ri_b)$ (relative 1e-9; `--rtol`). |

## Data and acknowledgements
No external data: the wind and the ground temperatures are made up for the test.

## How to run
```bash
ctest --test-dir <build> -R "surface_temperature|abort_temperature" --output-on-failure
```

## Expected Results
`surface_temperature_check` reports 384 stable columns of 384 and `PASS`; `surface_temperature_map_check` reports
144 stable columns of 384. The largest relative differences of $u_*$ and of the flux are at round-off (1e-13 and
below in double precision). The two `_detects_change` checks, given a ground 0.05 K warmer, fail. In single
precision the checks use `--rtol 1e-3`.

## CTest
| Test | Checks |
|---|---|
| `surface_temperature`, `surface_temperature_map` | The two runs (2 ranks). |
| `surface_temperature_check`, `surface_temperature_map_check` | The relations in every column. |
| `surface_temperature_check_detects_change`, `surface_temperature_map_check_detects_change` | The check fails for another ground temperature. |
| `abort_temperature_column`, `abort_temperature_gravity`, `abort_temperature_shadow`, `abort_temperature_flux_file`, `abort_temperature_convective`, `abort_temperature_file_nests`, `abort_temperature_file_no_stage`, `abort_temperature_range`, `abort_temperature_file_range` | The refusals, each naming its input. |
