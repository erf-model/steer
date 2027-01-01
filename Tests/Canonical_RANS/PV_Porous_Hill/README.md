# PV_Porous_Hill

## Purpose
A PV array of 600 tables on the windward slope of a hill, as a porous slab (`pv.type = porous`,
`docs/pv_arrays.rst`), on a mesh a laptop runs in minutes. The cells are 8 m wide, four times a table's chord, so
the tables cannot be resolved; the slab gives the cells the tables' drag and heat per unit volume from a table of
coefficients. The case shows that such a run reaches its steady state, that the cells on the slope hold the
tables' area, and that the numbers do not depend on the number of ranks. It compares with no measurement and with
no resolved run: the comparison with resolved tables is `Tests/Canonical_RANS/PV_Porous_Array`.

**The domain.** 960 m x 480 m, 120 x 60 cells of 8 m, 37 layers (`zlevels.txt`: 0.4 m layers to 4 m, then each
layer 1.2 times the last, top at 331 m). A round hill 40 m high with a half-width of 120 m
(`terrain.type = agnesi`), steepest slope 12.7 degrees. Inflow at low x (a neutral log law, u* = 0.3 m/s over
z0 = 0.03 m, 20 degrees off the x axis), outflow at high x, periodic in y, a slip lid.

**The array.** 30 rows of 20 tables (chord 2 m, length 7.8 m, tilt 25 degrees, pitch 6 m, low edge 0.8 m above
the ground), 9360 m2 of panels on a 180 m x 160 m plan centred 80 m upwind of the hill's top. The slab stands
from 0.8 m to 1.645 m above the sloping ground. The panels' temperature follows from an energy balance in each
ground column (irradiance 800 W/m2); the ground in the tables' shadow gives 0.2 of the sunlit ground's heat flux
(0.1 K m/s); buoyancy is on. The closure uses the recommended setting (`docs/turbulence_model.rst`).

## Files
- `inputs_hill`: the deck. `mesh.zlevels_file`, `pv.porous_table` and `steady.max_iterations` are given on the
  command line.
- `zlevels.txt`: the 38 level heights.
- `check_hill.py`: the checks, from the run's log (standard library only).
- `hill_numbers.csv`: the stored force, heat and panel temperatures of the steady run.
- The table of coefficients is `../PV_Porous_Array/porous_table.txt` (written by
  `../PV_Array_Sweep/pv_porous_table.py`).

## Data and acknowledgements
No external data. The hill is analytic and the table of coefficients comes from this repository's sweep of
resolved runs.

## How to run
```bash
mpiexec -n 4 steer inputs_hill mesh.zlevels_file=zlevels.txt pv.porous_table=../PV_Porous_Array/porous_table.txt steady.max_iterations=6000 > log
```
```bash
python3 check_hill.py steady log
```

## Expected Results
On four ranks (macOS arm64, AppleClang, double precision):

| Quantity | Value |
|---|---|
| Iterations to the steady state | 4273 |
| Panel area in the cells / the tables' area | 9360 m2 / 9360 m2, in 1461 cells |
| Shaded ground | 10 767 m2 |
| Force on the array per unit density (x, y, z) | 21 921, 185, -18 441 m4/s2 |
| Heat from the panels to the air | 2.99 MW of 5.24 MW absorbed less the electrical yield |
| Panel temperatures | 315.1 K to 337.3 K (inflow 300 K) |

- The last residual to fall below the stop's bound (5e-5) is that of w, which is 4.4e-3 after 1000 iterations and
  7.6e-4 after 2000; the residuals of u, k and theta are below 1e-4 after 1000.
- The force and the heat are what the table gives for the wind the run finds in the slab. The table was made
  on flat ground at one inflow (`../PV_Array_Sweep`), with 1 m cells; nothing in this case checks it on a slope.
- The inflow is 20° from the rows' normal, so most of the slab's wind is 60° to 90° from it. With the array turned
  20° to face the inflow (`pv.azimuth = 250`, rows at an angle to the grid) the slab's mean speed is half
  (0.70 against 1.36 m/s), the heat to the air is 1.63 MW and the panels are at 313.8 K to 338.6 K. That run's
  residuals fall at every iteration, but that of w is 9.1e-5 after 6000 iterations, above the stop's bound; the
  relative residual is 2.6e-5. CTest runs its first 300 iterations only.
- The slab's cells are 8 m wide and about 0.4 m thick, so the wind in the slab is that of two layers.

## CTest
- `pv_porous_hill_selftest` (smoke): `check_hill.py selftest`.
- `pv_porous_hill_short_np1`, `_np2`, `_np4` and their `_numbers` (smoke): 20 iterations on 1, 2 and 4 ranks.
- `pv_porous_hill_short_ranks` (smoke): the force, heat and panel temperatures of the three agree to 1e-6.
- `pv_wind_hill_ranks` (smoke): the wind at the 600 tables (`pv.table_wind_file`) of the three agrees to 1e-6.
- `pv_porous_hill_area` (smoke): the cells hold 600 x 15.6 m2.
- `pv_porous_hill_turned`, `pv_porous_hill_turned_residual` (regression, four ranks): 300 iterations with the array
  turned 20° from the grid; the relative residual is then below 0.05 (0.026; 0.16 when the rows' implicit
  coefficient has no cross term).
- `pv_porous_hill`, `pv_porous_hill_steady`, `pv_porous_hill_heat`, `pv_porous_hill_numbers`,
  `pv_porous_hill_stored` (nightly): the run reaches its steady state within `steady.max_iterations`, the array's
  heat lies between zero and the absorbed light less the yield, and the force, heat and panel temperatures are
  those of `hill_numbers.csv` to 1e-4.
