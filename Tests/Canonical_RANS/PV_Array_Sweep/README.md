# PV_Array_Sweep

## Purpose
A small domain around an array of PV tables, run many times with one parameter changed at a time, and the table of
transport coefficients those runs give: the wind and turbulence under, between and above the rows, the drag of the
ground and of the panels, the panels' heat exchange, the exchange of heat and vapour between the air in the array
and the air above, and a ventilation rate. `pv_fit.py` fits each coefficient with a power law in each parameter and
states the fit's error over the runs.

The columns are a generic set with their units in this file. They are meant to be renamed to the variables of
the model that will read them once those are agreed. This case measures what STEER's models give; it compares with
no measurement, and its numbers depend on the grid (Expected Results).

**The domain.** 160 m x 8 m x 62 m; 1 m cells in x and y; layers of 0.1 m up to 3 m, then each layer 1.1 times the
last (72 layers, `zlevels.txt`). Inflow at low x (a neutral log law), outflow at high x, periodic in y, a slip lid.
Eight rows of fixed-tilt tables, chord 2 m, stand across the wind; the first row's centre is 30 m from the inflow.
A table is 7.8 m long in the 8 m wide domain (the solver does not take a table as long as a periodic domain is
wide), so each row has a 0.2 m gap every 8 m.

**The physics on in every case.** The panels act on momentum and exchange heat by an energy balance
(`pv.theta_mode = energy_balance`); the sun stands 30 degrees from the zenith in front of the panels, and the ground in
their shadow gives 0.2 of the sunlit ground's heat and vapour fluxes; buoyancy is on; water vapour is a passive
scalar with a sunlit ground flux of 1e-4 kg/kg m/s. The closure uses the recommended setting
(`docs/turbulence_model.rst`). Panels do not act on k (a stated limit of `docs/pv_arrays.rst`).

**The base case and the sweep.** Base: tilt 25 degrees, pitch 6 m, low edge 0.8 m above the ground, inflow
u* = 0.3 m/s over z0 = 0.03 m (4.25 m/s at 10 m), irradiance 800 W/m2 on the panels, sunlit ground heat flux
0.1 K m/s, no vegetation, wind onto the panels' low edge.

| Parameter | Cases (base in bold) | Deck keys |
|---|---|---|
| tilt (degrees) | 10, **25**, 35 | `pv.tilt` |
| pitch (m) | 4, **6**, 9 | `pv.pitch` |
| clearance (m) | 0.5, **0.8**, 1.5 | `pv.clearance` |
| speed: u* (m/s) | 0.15, **0.3**, 0.4, 0.45 | `bc.inflow_ustar` |
| roughness z0 (m), at the base case's wind at 10 m | 0.01, **0.03**, 0.1 | `bc.surface_z0`, `bc.inflow_z0`, `bc.inflow_ustar` |
| irradiance (W/m2) | 400, **800**, 1000 | `pv.poa_irradiance` |
| direction (degrees from the row normal) | **0**, 30, 60 | `bc.inflow_direction` |
| reversed wind (onto the high edge) | one case | `pv.azimuth`, `pv.sun_azimuth` |
| sunlit ground heat flux (K m/s) | 0, 0.05, **0.1**, 0.2 | `bc.surface_heat_flux`, `pv.shaded_heat_flux` |
| vegetation height (m), leaf area index 2, C_d 0.2 | **0**, 0.3, 0.6 | `canopy.type = map` and its files |
| grid (not fitted) | **1 m**, 0.5 m, 0.25 m cells in x and y | `mesh.n_cell` |

**The table's columns** (`sweep_results.csv`). U_ref and theta_ref are the speed and potential temperature in the
first column of cells at 10 m. A row's unit cell is one pitch long, centred on the row, and as wide as the
domain. The coefficients are means over the unit cells of rows 5, 6 and 7; H_top is the height of the panels' top
edge.

| Column | Meaning | Unit |
|---|---|---|
| `case`, `parameter` | the case's name and the parameter it changes | |
| `tilt` ... `dx` | the case's parameters; `u_ref` is U_ref | degrees, m, m/s, W/m2, K m/s |
| `iterations`, `converged`, `residual` | the flow's iterations, 1 for the steady verdict, the last relative residual | |
| `vapour_converged` | 1 when the vapour solve converged | |
| `speed_under`, `speed_between`, `speed_above` | mean horizontal speed / U_ref: under the panels (below the panel, in its footprint in x; the 0.2 m gap between tables in y counts as under), between the rows (outside the footprints, below H_top), above (H_top to 2 H_top, the whole pitch) | - |
| `tke_under`, `tke_between`, `tke_above` | mean k / U_ref^2 in the same regions | - |
| `cd_ground_under`, `cd_ground_open` | mean u*^2 / U_ref^2 of the ground in the footprints and outside them (no sign) | - |
| `cf_panel_drag`, `cf_panel_lift` | a table's drag (along the mean wind) and lift, per unit density, / (0.5 U_ref^2 A), A the table's area (one face) | - |
| `dtheta_panel` | panel temperature - theta_ref | K |
| `ch_panel` | a table's heat into the air / (rho c_p 2A U_ref (T_panel - theta_ref)): both faces; rho = 1.225 kg/m3 (the default of `pv.air_density`), c_p = 1004.5 J/(kg K) | - |
| `cf_panel_x`, `cf_panel_y` | a table's load along x and along y, per unit density, / (0.5 U_ref^2 A) (signed) | - |
| `slab_speed` | mean speed with w, / U_ref, in the slab: the air between the panels' low edge and H_top, the whole pitch | - |
| `slab_speed_un`, `slab_speed_ut` | mean of speed x u and of speed x v in the slab, / U_ref^2 (signed): the wind's products the porous model's drag uses | - |
| `slab_dtheta` | mean theta in the slab - theta_ref | K |
| `cf_panel_x_edge`, `cf_panel_lift_edge`, `slab_speed_un_edge` | the same for the first row's table and unit cell | - |
| `ce_layer` | ground vapour flux per plan area / (U_ref (q_v,layer - q_v,in)), the layer the air below H_top | - |
| `ch_layer` | (ground + panel heat per plan area) / (U_ref (theta_layer - theta_ref)) | - |
| `ventilation` | mean upward speed through the top of the last layer of cells below H_top (the mean of max(w, 0)) / U_ref | - |
| `speed_under_edge`, `cd_ground_open_edge` | the same as above for the first row | - |
| `row_change_speed_under`, `row_change_dqv_layer` | row 7 / row 5 - 1 of the speed under the panels and of the layer's vapour excess: how far the interior rows are from a state that repeats from row to row | - |

The aerodynamic resistance of an exchange is 1 / (C U_ref) s/m for its coefficient C.

**The fits** (`relationships.csv`, `pv_fit.py`). For a coefficient C > 0,
$C = C_\mathrm{base}\,\exp\big(\sum_p n_p\,\xi_p\big)$, with one exponent $n_p$ per parameter by least squares
through the base case over that parameter's cases. $\xi = \ln(p/p_\mathrm{base})$ for tilt, pitch, clearance,
speed (U_ref), roughness and irradiance (a power law); $\ln\cos(\text{direction})$; $(q - q_\mathrm{base})/|q_\mathrm{base}|$
for the ground heat flux; and the height in m for the vegetation. The reversed wind is one case: its factor is
written as it is. Each coefficient's fit residual is the largest $|C_\mathrm{fit}/C - 1|$ over the fitted
cases, with the rms next to it. The applicability bounds are the swept ranges. No case changes two parameters, so
products of factors are not tested. A unit cell that ends inside a column of cells (the 9 m pitch on 1 m cells)
takes that column by its share. Cases that did not reach the steady verdict and the grid cases are not fitted.
The lift is negative (a downforce) with the wind onto the low edge and positive in the reversed case; it is in
the table and has no fit. The slab columns, the loads along x and y and the first row's columns are in the table for
`pv_porous_table.py` and have no fit.

## Files
| File | Role |
|---|---|
| `inputs_base` | The keys every case shares. |
| `zlevels.txt` | The 73 node heights (`mesh.zlevels_file`). |
| `pv_sweep.py` | The cases (`list`, `args CASE`), the runs (`run`), the table (`collect`, `row`), comparisons of tables (`same`, `compare`) and a self-test of the table's arithmetic on made-up fields (`selftest`). |
| `pv_fit.py` | The fits (`fit`), the stored fits against the stored table (`check`) and a self-test on exact power laws (`selftest`). |
| `sweep_results.csv` | The table of the runs described here. |
| `relationships.csv` | The fits of that table: per coefficient its base value, one exponent with its swept range per parameter, the reversed wind's factor, the largest and rms error, the number of cases. |
| `pv_porous_table.py` | The porous array model's table of coefficients (`pv.porous_table`, `docs/pv_arrays.rst`) from the table's slab columns: `write` (one array's cases: the base geometry's are `base`, `dir30`, `dir60` and `reverse`), `check` (a stored table against the one `write` would make), `list` (every case's coefficients) and `selftest`. `../PV_Porous_Array` uses the table it writes. |

## Data and acknowledgements
No external data. The array, the wind and the fluxes are made up for the sweep.

## How to run
```bash
ctest --test-dir <build> -L smoke -R "pv_sweep" --output-on-failure
```
The steady base case on 1, 2 and 4 ranks (nightly):
```bash
ctest --test-dir <build> -L nightly -R "pv_sweep" --output-on-failure
```
The whole sweep, four ranks a case, resumable. Without case names it runs every case of `list`, the two grid
cases included: about 4 minutes a case on a laptop at 1 m cells, `fine` 4 times and `finer` 16 times the cells.
Name the cases to leave some out. A case that ends without the steady verdict is kept with `converged = 0`.
```bash
python3 pv_sweep.py run --steer <build>/steer --np 4 --dir pv_sweep_runs
```
```bash
python3 pv_sweep.py collect --dir pv_sweep_runs --out pv_sweep_runs/sweep_results.csv
```
```bash
python3 pv_fit.py fit pv_sweep_runs/sweep_results.csv pv_sweep_runs/relationships.csv
```
One case by hand: `python3 pv_sweep.py args base` prints the keys to put after `inputs_base`.

## Expected Results
Run on 4 ranks of a laptop (double precision). Of the 22 cases on 1 m cells, 21 reach the steady state in 1847
to 4618 iterations (mean 3554); the solver's own time is about 4 minutes a case and 91 minutes for the 23 stored
cases. `ustar045` does not converge: the residual of $k$ stays at 3e-3 in the ground cells beside the end of the
second row's table, at 6000 iterations and again at `steady.cfl_max = 4` for 9000. It is in the table with
`converged = 0` and is not fitted; `ustar040` converges.

**The cases** (interior rows 5 to 7; all columns are in `sweep_results.csv`):

| Case | Iterations | Steady | `speed_under` | `speed_between` | `speed_above` | `cf_panel_drag` | `dtheta_panel` (K) | `ch_panel` | `ce_layer` | `ch_layer` | `ventilation` | `row_change_speed_under` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `base` | 3615 | yes | 0.0662 | 0.0702 | 0.406 | 0.149 | 38.0 | 2.36e-04 | 0.0157 | 0.0180 | 9.68e-03 | +17 % |
| `tilt10` | 3194 | yes | 0.127 | 0.138 | 0.442 | 0.101 | 26.9 | 9.18e-04 | 0.0137 | 0.0184 | 5.85e-03 | +5 % |
| `tilt35` | 3516 | yes | 0.0557 | 0.0604 | 0.421 | 0.169 | 39.6 | 1.64e-04 | 0.0169 | 0.0187 | 1.06e-02 | +25 % |
| `pitch4` | 4310 | yes | 0.0233 | 0.027 | 0.383 | 0.112 | 40.3 | 1.44e-04 | 0.0112 | 0.0136 | 6.66e-03 | +51 % |
| `pitch9` | 3264 | yes | 0.113 | 0.112 | 0.43 | 0.193 | 35.8 | 3.36e-04 | 0.0165 | 0.0183 | 9.59e-03 | +5 % |
| `clear05` | 3398 | yes | 0.0584 | 0.0706 | 0.399 | 0.134 | 37.5 | 2.62e-04 | 0.0144 | 0.0167 | 1.04e-02 | +9 % |
| `clear15` | 4618 | yes | 0.071 | 0.0676 | 0.442 | 0.183 | 38.7 | 2.01e-04 | 0.0155 | 0.018 | 9.27e-03 | -4 % |
| `ustar015` | 3529 | yes | 0.0718 | 0.074 | 0.419 | 0.178 | 41.2 | 2.30e-04 | 0.0206 | 0.0222 | 9.78e-03 | +15 % |
| `ustar040` | 3626 | yes | 0.0654 | 0.0696 | 0.405 | 0.145 | 36.1 | 2.37e-04 | 0.0152 | 0.018 | 9.65e-03 | +18 % |
| `ustar045` | 6000 | no | 0.0652 | 0.0695 | 0.404 | 0.145 | 35.3 | 2.38e-04 | 0.015 | 0.0180 | 9.64e-03 | +18 % |
| `z001` | 3451 | yes | 0.0702 | 0.0733 | 0.405 | 0.146 | 38.1 | 2.29e-04 | 0.0156 | 0.0178 | 9.82e-03 | +23 % |
| `z010` | 4086 | yes | 0.056 | 0.0624 | 0.407 | 0.156 | 37.9 | 2.40e-04 | 0.0163 | 0.0187 | 9.18e-03 | +11 % |
| `sun400` | 3612 | yes | 0.066 | 0.0701 | 0.406 | 0.148 | 20.7 | 2.32e-04 | 0.0157 | 0.0170 | 9.67e-03 | +17 % |
| `sun1000` | 3616 | yes | 0.0663 | 0.0703 | 0.406 | 0.149 | 45.8 | 2.37e-04 | 0.0158 | 0.0185 | 9.69e-03 | +17 % |
| `dir30` | 2377 | yes | 0.224 | 0.25 | 0.489 | 0.106 | 22.2 | 1.38e-03 | 0.015 | 0.0202 | 8.93e-03 | +6 % |
| `dir60` | 1847 | yes | 0.316 | 0.415 | 0.633 | 0.0369 | 17.5 | 2.12e-03 | 0.0129 | 0.0179 | 6.02e-03 | +3 % |
| `reverse` | 4488 | yes | 0.0587 | 0.076 | 0.408 | 0.149 | 37.9 | 2.39e-04 | 0.016 | 0.0180 | 7.33e-03 | +21 % |
| `q000` | 3629 | yes | 0.0652 | 0.0695 | 0.404 | 0.144 | 37.4 | 2.42e-04 | 0.0149 | 0.0289 | 9.66e-03 | +18 % |
| `q005` | 3624 | yes | 0.0657 | 0.0698 | 0.405 | 0.146 | 37.7 | 2.39e-04 | 0.0153 | 0.0192 | 9.67e-03 | +17 % |
| `q020` | 3597 | yes | 0.0671 | 0.0708 | 0.408 | 0.153 | 38.5 | 2.32e-04 | 0.0166 | 0.0179 | 9.69e-03 | +17 % |
| `veg03` | 3748 | yes | 0.0552 | 0.0649 | 0.409 | 0.15 | 37.8 | 2.43e-04 | 0.0144 | 0.0167 | 9.64e-03 | +12 % |
| `veg06` | 3486 | yes | 0.0581 | 0.0712 | 0.417 | 0.148 | 37.8 | 2.45e-04 | 0.015 | 0.0175 | 1.04e-02 | +10 % |
| `fine` | 1314 | yes | 0.0954 | 0.102 | 0.443 | 0.137 | 34.2 | 4.16e-04 | 0.0165 | 0.0204 | 1.22e-02 | +12 % |

The last column is the change of `speed_under` from row 5 to row 7. It is 17 % in the base case and between -4 %
and +51 % over the sweep (largest at the 4 m pitch), so eight rows do not reach a repeating state. In the base
case the wind under the panels is lowest at row 4 and rises to the last row, so rows 5 to 7 may also feel the
array's end; the interior means depend on the number of rows. The layer's vapour excess changes by -6 % to +8 %
from row 5 to row 7 (`row_change_dqv_layer`).

**The fits** (`relationships.csv`; exponents of the power laws, `direction` on $\cos$, `heat_flux` and `canopy`
as exponential rates, `reverse` as a factor; the last column is the change of the base value on 0.5 m cells):

| Coefficient | Base | tilt | pitch | clearance | speed | roughness | irradiance | direction | heat_flux | canopy | reverse | largest residual | rms | 0.5 m grid |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `speed_under` | 0.0662 | -0.69 | +1.94 | +0.17 | -0.11 | -0.10 | +0.00 | -2.51 | +0.02 | -0.30 | x0.89 | 58 % | 17 % | +44 % |
| `speed_between` | 0.0702 | -0.71 | +1.75 | -0.04 | -0.07 | -0.07 | +0.00 | -2.82 | +0.01 | -0.03 | x1.08 | 58 % | 17 % | +46 % |
| `speed_above` | 0.406 | -0.07 | +0.14 | +0.10 | -0.04 | +0.00 | +0.00 | -0.67 | +0.00 | +0.04 | x1.00 | 9 % | 3 % | +9 % |
| `tke_under` | 0.0278 | +0.02 | +0.13 | +0.35 | -0.31 | +0.07 | +0.01 | +0.28 | +0.04 | -0.35 | x1.10 | 6 % | 2 % | +10 % |
| `tke_between` | 0.0336 | +0.23 | -0.13 | +0.23 | -0.28 | +0.05 | +0.01 | +0.51 | +0.04 | -0.18 | x0.99 | 5 % | 2 % | +4 % |
| `tke_above` | 0.0738 | +0.34 | -0.28 | +0.32 | -0.22 | +0.02 | +0.00 | +0.94 | +0.03 | +0.00 | x1.01 | 4 % | 2 % | -5 % |
| `cd_ground_under` | 0.00222 | -0.46 | +3.08 | -0.26 | -0.30 | +0.50 | +0.01 | -0.83 | +0.05 | -1.26 | x0.58 | 64 % | 27 % | +42 % |
| `cd_ground_open` | 0.000632 | +0.48 | +2.16 | -0.99 | -0.33 | +0.56 | +0.01 | -3.07 | +0.03 | -0.40 | x0.65 | 107 % | 40 % | +21 % |
| `cf_panel_drag` | 0.149 | +0.42 | +0.67 | +0.29 | -0.23 | +0.03 | +0.01 | +2.03 | +0.03 | -0.01 | x1.00 | 5 % | 2 % | -8 % |
| `dtheta_panel` | 38 | +0.35 | -0.14 | +0.03 | -0.13 | -0.00 | +0.87 | +1.23 | +0.02 | -0.01 | x1.00 | 43 % | 10 % | -10 % |
| `ch_panel` | 0.000236 | -1.43 | +1.04 | -0.24 | +0.03 | +0.02 | +0.02 | -3.54 | -0.02 | +0.07 | x1.01 | 71 % | 18 % | +76 % |
| `ce_layer` | 0.0157 | +0.16 | +0.47 | +0.05 | -0.35 | +0.02 | +0.01 | +0.29 | +0.05 | -0.12 | x1.02 | 16 % | 6 % | +5 % |
| `ch_layer` | 0.0180 | -0.01 | +0.36 | +0.05 | -0.26 | +0.02 | +0.09 | -0.03 | -0.23 | -0.09 | x1.00 | 22 % | 9 % | +13 % |
| `ventilation` | 0.00968 | +0.52 | +0.45 | -0.10 | -0.01 | -0.03 | +0.00 | +0.68 | +0.00 | +0.09 | x0.76 | 21 % | 7 % | +26 % |
| `speed_under_edge` | 0.307 | -0.02 | +0.10 | +0.64 | -0.03 | -0.24 | +0.00 | -0.33 | +0.00 | -0.82 | x0.78 | 11 % | 5 % | +12 % |
| `cd_ground_open_edge` | 0.00503 | +0.30 | -0.73 | +0.61 | -0.23 | +0.11 | +0.00 | +0.26 | +0.03 | -3.07 | x0.92 | 175 % | 41 % | +1 % |

The residual is the fit's misfit at the cases it was fitted to (two or three a parameter), not an uncertainty of
the coefficient: for several columns one halving of the grid changes the base value by more (last column).
Five coefficients are fitted within 10 % at every case: the wind above the rows, $k$ in the three zones and the
drag on a table; the wind under the first row is within 11 %, the layer's exchange coefficients within 16 % and
22 %, the ventilation within 21 %. The wind under and between the interior rows, the ground's friction, the
panel's heat exchange and its temperature excess are not described by one power law per parameter (largest
residuals 43 % to 107 %, 175 % for the ground's friction at the first row); use the table's rows for those.

How to read some columns:
- **Irradiance and heat flux.** The irradiance changes the flow columns by less than 1 %. The ground's heat flux
  changes them by up to 6 % between 0 and 0.2 K m/s (`tke_under`, `cd_ground_under`, `ce_layer`), the mean
  speeds by less than 2 %. The panel's temperature excess follows the irradiance to the power 0.87.
- **Speed.** The roughness lengths and the heat flux are fixed, so a coefficient changes with U_ref through
  buoyancy: the `speed` exponent is a stability effect at 0.1 K m/s (at half the base speed `tke_under` is
  27 % and `ce_layer` 31 % higher, the sign of a larger heat flux).
- **`ch_layer`** adds two sources with different coefficients. With the panel's heat alone (`q000`) it is 0.029;
  the base value is 0.018. Its `heat_flux` and `irradiance` exponents follow from that mix, and the exponential
  in the heat flux misses `q000` by 22 %.
- **`ce_layer` and `ch_layer`** are referred to the inflow, 30 m of heated and moist ground upstream of the first
  row. In the base case the layer's excess is already 0.7 K over the open ground ahead of the array, 1.2 K in
  rows 5 to 7 and 1.4 K behind the array. The coefficients therefore hold the fetch as well as the array; no run
  without panels is in the sweep.
- **`cd_ground_*`** is the mean of u*^2 over U_ref^2: a friction scale without a sign. The flow at the ground
  between the rows is reversed in part (a vortex fills each gap), and where the first cell's speed is under the
  surface law's floor of 0.1 m/s the friction velocity is the floor's (about a quarter of the open cells in the
  base case, most of them at the 4 m pitch). The roughness and pitch exponents hold that floor.
- **`speed_between`** is the mean of the speed's magnitude in a region with reversed flow.
- **`ch_panel` and `dtheta_panel`.** In rows 5 to 7 convection carries about a sixth of the absorbed power
  (1.2 W/(m2 K) a face); the rest leaves as longwave. The model has no free convection, which a 38 K excess
  would drive, so these two columns are indicative only.
- **Vegetation.** The leaf area index is fixed at 2, so the two heights are two leaf area densities and height 0
  is no vegetation; the response is not monotonic (`speed_under` 0.066, 0.055, 0.058).
- **Lift.** Downward (negative) in every case but `reverse` (+0.106); in the table only.
- **Width.** The 0.2 m gap between tables is narrower than a cell, the solver blocks the full width and the flow
  is two-dimensional; the force is normalised by the table's own area (7.8 m by 2 m).

**Grid.** The same base case on 0.5 m cells (`fine`, steady after 1314 iterations) against 1 m cells:

| Coefficient | 1 m | 0.5 m | Change |
|---|---|---|---|
| `speed_under` | 0.0662 | 0.0954 | +44 % |
| `speed_between` | 0.0702 | 0.102 | +46 % |
| `speed_above` | 0.406 | 0.443 | +9 % |
| `tke_under` | 0.0278 | 0.0304 | +10 % |
| `cd_ground_under` | 0.00222 | 0.00316 | +42 % |
| `cd_ground_open` | 0.000632 | 0.000762 | +21 % |
| `cf_panel_drag` | 0.149 | 0.137 | -8 % |
| `dtheta_panel` | 38 | 34.2 | -10 % |
| `ch_panel` | 0.000236 | 0.000416 | +76 % |
| `ce_layer` | 0.0157 | 0.0165 | +5 % |
| `ch_layer` | 0.0180 | 0.0204 | +13 % |
| `ventilation` | 0.00968 | 0.0122 | +26 % |

The 1 m tables are not grid-independent: the wind inside the array, the ground's friction under the panels and
the panel's heat exchange change by 40 % to 80 % with one halving, the drag on a table and the layer's exchange
coefficients by 5 % to 13 %. The 0.25 m case (`finer`) was stopped by hand at 990 iterations with the relative
residual at 6e-3, not steady, and is not in the table; a grid-converged set is a production run.

**Ranks.** The steady base row on 1, 2 and 4 ranks (four, two and one box a rank) agrees to 2.8e-7;
the 30-iteration rows on 3 and 2 ranks agree to 9 digits. Every run has the same four boxes.

## CTest
`pv_sweep_selftest` and `pv_sweep_fit_selftest` (the scripts' closed forms), `pv_sweep_relations` (the stored fits
refitted from the stored table, and every fitted case within its coefficient's stated error), `pv_sweep_clean`,
`pv_sweep_short_np3`, `pv_sweep_short_np2` with their `_row` tests and `pv_sweep_short_same` (the base deck for 30
iterations on 3 and 2 ranks: the keys are accepted, the outputs are read, and the two rows agree),
`pv_sweep_short_same_detects_change` (the 30-iteration row against the stored steady row fails, as it must). Nightly:
`pv_sweep_base_np1`, `pv_sweep_base_np2`, `pv_sweep_base_np4` with their `_row` tests, `pv_sweep_base_ranks` (the
steady base case gives the same row on 1, 2 and 4 ranks) and `pv_sweep_base_stored` (that row is the stored
table's). `pv_porous_table_selftest` and `pv_porous_table_current` (the table script's closed forms, and the table stored in
`../PV_Porous_Array` is the one it writes from the stored sweep table). The one-line mutants of the three scripts
are in `tools/pv_sweep_mutants.py` (`docs/testing.rst`).
