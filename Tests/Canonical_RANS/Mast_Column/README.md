# Mast_Column

## Purpose
The relaxation towards measured wind profiles (`mast.*`, `docs/mast_relaxation.rst`) in a run, against a closed form.
A laminar periodic column has no force of its own. One mast's wind $t(z) = a + b z$ drives it through a rate
$1/\tau$ that is the same everywhere (a radius of 1000 km), and viscosity brings the wind to 0 at the ground:

$$\nu\,U'' = \frac{U - (a + b z)}{\tau}, \qquad U(0) = 0, \qquad U'(H) = 0,$$

$$U = a + b z - a \cosh\frac{z}{\delta} + \frac{a \sinh(H/\delta) - b\,\delta}{\cosh(H/\delta)}\,\sinh\frac{z}{\delta},
\qquad \delta = \sqrt{\nu\tau}.$$

$\nu = 0.01$ m²/s, $\tau = 100$ s, $H = 10$ m, so $\delta = 1$ m. For $u$: $a = 1$ m/s, $b = 0.1$ 1/s. For $v$:
$a = -2$ m/s, $b = 0$. The rate and target at every point over a hill are unit tests (`MastRelaxation.*`).

## Files
| File | Role |
|---|---|
| `inputs_mast_column` | 4 x 4 x 100 cells of 100 m x 100 m x 0.1 m in four boxes, laminar. The first guess is a log law, not the answer. |
| `mast.txt` | The mast: its place, and u and v at 0.01, 4 and 20 m. |
| `far.txt`, `high.txt` | A station outside the domain, and one too high to reach the mesh, for the refusal tests. |
| `check_mast_column.py` | The largest difference from the closed form over all cells. |

## Data and acknowledgements
No external data: the mast's wind is made up for the test. The weight and the time scale follow AMR-Wind's met-mast
forcing (`MetMastForcing`); thanks to its authors.

## How to run
```bash
ctest --test-dir <build> -R mast_ --output-on-failure
```

## Expected Results
Steady after 89 iterations. The largest error is 1.2e-3 m/s for u and 2.3e-3 m/s for v. It is second order in the cell
height: with 200 cells it is 3.0e-4 and 6.0e-4 m/s. The check allows 3e-3 m/s, and fails for a time scale 3 % longer.

## CTest
`mast_column_clean`, `mast_column`, `mast_column_profile`, `mast_column_profile_detects_change` (expected to fail),
`abort_mast_file_missing`, `abort_mast_station_outside`, `abort_mast_no_reach`, `abort_mast_no_files`, `abort_mast_no_stage`,
`abort_mast_ranges`, `abort_mast_unsteady`, `abort_mast_nests`, `abort_mast_hybrid`.
