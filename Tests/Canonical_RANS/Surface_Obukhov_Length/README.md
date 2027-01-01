# Surface_Obukhov_Length

## Purpose
The ground given its Obukhov length (`bc.surface_stability = obukhov_length`, `docs/boundary_conditions.rst`): with
$1/L$ known, the wall model's $u_*$ is $\kappa U / (\ln((d + z_0)/z_0) - \psi_m(d/L))$ with no iteration, and each
column's heat flux is $-u_*^3\theta_0/(\kappa g L)$. Both closed forms are checked in every ground column of a
short run, from the wind of the first cell, for one value of $1/L$ and for a map that is stable upstream and
unstable downstream.

## Files
| File | Role |
|---|---|
| `inputs_obukhov` | 24 x 16 x 20 cells of 5 m x 5 m x 1 m, periodic in y, log-law inflow at x = 0, θ solved, 40 iterations. $1/L$ is given on the command line. |
| `check_obukhov.py` | `map OUT --slope S --offset O`: writes `x y 1/L` points at the cell centres, $1/L = O + S x$. `check PLOT --z0 Z (--inv-l V \| --slope S --offset O)`: $u_*$ and `surface_heat_flux` of the turbulence plotfile against the closed forms (relative 1e-9; `--rtol`). |

## Data and acknowledgements
No external data: the wind and the values of $1/L$ are made up for the test.

## How to run
```bash
ctest --test-dir <build> -R "surface_obukhov|abort_obukhov" --output-on-failure
```

## Expected Results
`surface_obukhov_length_check` prints `384 columns (384 stable); largest relative difference of u* 3.7e-16, of the
flux 1.1e-15` and `PASS`. `surface_obukhov_length_map_check` reports 192 stable columns of 384. The two
`_detects_change` checks, given another $1/L$, fail (differences of 1e-3 and more). In single precision the checks
use `--rtol 1e-4`.

## CTest
| Test | Checks |
|---|---|
| `surface_obukhov_length`, `surface_obukhov_length_map` | The two runs (2 ranks). |
| `surface_obukhov_length_check`, `surface_obukhov_length_map_check` | The closed forms in every column. |
| `surface_obukhov_length_check_detects_change`, `surface_obukhov_length_map_check_detects_change` | The check fails for another $1/L$. |
| `abort_obukhov_column`, `abort_obukhov_gravity`, `abort_obukhov_shadow`, `abort_obukhov_flux_file`, `abort_obukhov_convective`, `abort_obukhov_file_nests`, `abort_obukhov_file_no_stage` | The refusals, each naming its input. |
