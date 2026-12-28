# PV_Array_Flow

## Purpose
PV panels acting on momentum and exchanging heat (`pv.*` in a stage, `docs/pv_arrays.rst`): blocked faces as fixed
rows, a log-law wall stress on both faces of each panel, each table's load in `pv.force_file`, and with
`pv.theta_mode` each table's temperature and heat into the air. Three closed forms are checked. In a
periodic deck driven by a pressure gradient, with a slip ground and lid, only the panels resist the flow, so the
tables' `Fx` adds up to the gradient times the domain's volume. In rows that span a periodic y, the two tables of
each row carry the same load, and one load is pinned. With `pv.theta_mode = energy_balance`, no buoyancy and no
longwave, each table gives the air the light it absorbs and does not turn into electricity. With the sun given
(`pv.sun_zenith`, `pv.sun_azimuth`, `pv.shaded_heat_flux`) the ground under the tables' shadow takes the shaded flux,
and the shaded area the run sees is the tables' area times $|n \cdot s|/s_z$. A restart with another panel geometry is refused.
With the water vapour scalar (`vapour.type = passive`, `docs/vapour.rst`) the sunlit and the shaded ground give
different vapour fluxes and a grass patch under the row transpires; the ground's total follows from the shaded area.

## Files
| File | Role |
|---|---|
| `inputs_balance` | 24 x 16 x 30 cells of 1 m x 1 m x 0.2 m, 8 x 8 boxes, periodic in x and y, slip ground and lid, `forcing.pressure_gradient = 1.e-3 0 0`; three rows of two tables facing west (270°), 0.55 m up (off the centroid levels, so the six tables block the same faces). `pv.tilt` (25°), `steady.max_iterations`, `init.first_guess`, `pv.force_file`, `io.plot_file` and `io.write_checkpoint` are given on the command line (the balance test and the restart tests set them differently). No length cap, `nut_relax` or upwind blend: the identity holds for any closure, and the deck converges without them. |
| `inputs_rows` | 80 x 16 x 60 cells of 1 m x 1 m x 0.2 m, periodic in y, log-law inflow at x = 0 and outflow at x = 80 m; the same rows, 8 m apart, centred at x = 30 m, tilted 25°, 0.55 m up, `pv.z0 = 1.e-3`; the recommended setting (length cap, `nut_relax`, upwind blend). |
| `inputs_heat` | 40 x 16 x 40 cells of 1 m x 1 m x 0.2 m, periodic in y, log-law inflow at x = 0 and outflow at x = 40 m; one row of two tables (7.7 m long, 2 m chord, 15.4 m² each) centred at x = 15 m, tilted 25°, 0.55 m up, `pv.z0 = 1.e-3`; uniform θ of 300 K; the recommended setting. `pv.theta_mode` and its keys, `forcing.gravity` and `pv.force_file` are given on the command line. |
| `inputs_vapour` | The heat deck's mesh and row without panel heat, `forcing.gravity = 0`, the sun in the west at zenith 30°; `vapour.type = passive` with `vapour.inflow_qv = 0.008`, `vapour.ground_flux = 1.e-4` (sunlit) and `vapour.shaded_ground_flux = 2.e-5` kg/kg m/s; a grass patch (`canopy.type = patches`, `canopy.transpiration = resistance`, `canopy.leaf_theta = 298`); `vapour.budget_file = pv_vapour.csv`. |
| `grass_patch.txt` | The patch of `inputs_vapour`: a disc 12 m across and 0.4 m high centred under the row, LAI 2, $C_d$ 0.2. |
| `check_ground_shadow.py` | `shade PLOT --qsun Q --qshade Q --area A --xc X`: the shaded area recovered from the plotfile's `surface_heat_flux`, (q_sun A_ground − Σ q dA)/(q_sun − q_shade), against `A` (relative 1e-9), and its centroid in x against `X` (0.05 m); `value PLOT --theta T`: the first layer's mean θ (relative 1e-7); `xyz PLOT --out FILE`: the plotfile's flux written as `x y q` points at the cell centres; `same PLOT --other PLOT`: every variable of the two plotfiles equal. The exit code is the verdict. |
| `check_pv_flow.py` | `balance LOADS EXPECTED`: the sum of `Fx` against `EXPECTED` (relative 1e-3) and the sum of `Fy` near 0; `mirror LOADS`: the tables with the same x carry the same `Fx`, `Fz` and moment (1e-8 of the largest `Fx`); `value LOADS TABLE KEY EXPECTED`: one pinned value (relative 1e-3, or `--rtol`); `heat LOADS EXPECTED`: each table's `heat` against `EXPECTED` W (relative 1e-6). The exit code is the verdict. |
| `check_pv_wind.py` | Checks of a `pv.table_wind_file`, which the runs of `PV_Moment_Table`, `PV_Porous_Array` and `PV_Porous_Hill` write. `same WIND OTHER...`: the files agree; `plotfile WIND PLT ...`: every number against the same means taken from the plotfile by the script's own loops (tables facing west on flat ground); `force WIND LOG --area A --kn K`: the porous array's force against 1/2 A K Σ un2; `selftest`. The exit code is the verdict. |

## Data and acknowledgements
No external data: the panels and the wind are made up for the test.

## How to run
```bash
ctest --test-dir <build> -R "pv_flow|abort_pv|abort_heat_flux_file" --output-on-failure
```

## Expected Results
`pv_flow_balance_check` prints `sum Fx = 2.30406097, expected 2.304: relative error 2.646e-05` and `PASS` (932
iterations to r < 1e-4 on 2 ranks); `pv_flow_balance_mirror` reports spreads near 1e-15. `pv_flow_rows` converges in
755 iterations on 4 ranks; the loads per table (m⁴/s²):

| Row (x) | Fx | Fz | moment (m⁵/s²) |
|---|---|---|---|
| front (22 m) | 50.90 | −48.18 | −16.42 |
| middle (30 m) | 29.44 | −25.50 | −3.38 |
| back (38 m) | 30.04 | −28.26 | −2.65 |

The two tables of each row agree to about 1e-14 of the largest load; `pv_flow_rows_value` pins the front table's
`Fz` (−48.1809527, relative 2e-4). The middle row is sheltered by the front row; the back row carries slightly more
than the middle one in this short array. These are values of this deck, not compared with measurements.
`abort_pv_restart_changed` matches the refusal of a restart with `pv.tilt = 26`; `pv_flow_restart_same` restarts
with another `pv.z0` and `pv.force_file`, which the record leaves out.

`pv_flow_heat_absorbed` (`forcing.gravity = 0`, `pv.poa_irradiance = 800`, `pv.absorptance = 0.9`,
`pv.efficiency = 0.2`, `pv.emissivity = 0`, 2 ranks) gives each table 8624.0000 W into the air, (0.9 − 0.2) × 800 ×
15.4 m² (relative error 1e-15), with panels at 340.81 K. This is an identity of the balance solve: without longwave
the temperature is set so that the table's convection carries the absorbed light, at any state of the flow. It checks
each table's area in the cells and the factor (α − η)G; the heat rate itself, its sign and the closed faces are
checked by the unit tests (`test_PvHeat.cpp`). With buoyancy and longwave (`pv_flow_heat_buoyant`,
`forcing.gravity = 9.81`, `pv.emissivity = 0.85`) the panels settle at 322.21877 K and give 4702.3 W each to the air;
the rest leaves as longwave. `pv_flow_heat_buoyant_value` pins the temperature (relative 1e-6), and the two tables
agree to about 1e-11. Both runs converge in about 730 iterations. These are values of this deck, not compared with
measurements.

`pv_flow_shadow` (the heat deck without panel heat, `forcing.gravity = 0`, `bc.surface_stability = heat_flux`,
`bc.surface_heat_flux = 0.1`, the sun in the west at `pv.sun_zenith = 30`, `pv.shaded_heat_flux = 0.02`, 2 ranks)
converges in 729 iterations. `pv_flow_shadow_area` recovers a shaded area of 35.42944187 m², 2 × 7.7 m × 2 m ×
cos(30° − 25°)/cos 30° (relative error about 1e-10), and a centroid at x = 15.5535 m against 15.56154 m, the tables'
x moved east by their centre height times tan 30° (the share of each column sits at its centre).
`pv_flow_heat_flux_file` reads that flux back from an `x y q` file with `terrain.idw_neighbors = 1`;
`pv_flow_heat_flux_file_same` finds 0 values that differ from the shadow run. With `forcing.gravity = 0` the flux
reaches the θ flux through the ground and the ghost fill, not u*, L or k_w; the unit test `EachColumnTakesItsOwnFlux`
checks that path.

`pv_flow_vapour` (`inputs_vapour`, 2 ranks) converges in 661 iterations; the vapour solve then takes 57. The shadow
covers 35.42944187 m² of the 640 m² of ground, so the ground's total is 1e-4 × 604.57055813 + 2e-5 × 35.42944187 =
6.116564465e-2 kg/kg m³/s; `pv_flow_vapour_budget` finds it within 1e-9, the patch's transpiration at 5.9666e-4
kg/kg m³/s (this deck's pinned number, relative 1e-4; the rate formula is pinned in the unit tests) and the net
outflow within 2.1e-6 of their sum. $q_v$ runs from 0.0080 to 0.0128 kg/kg, the largest relative humidity is 0.54.
These are values of this deck, not compared with measurements.

## CTest
`pv_flow_clean`, `pv_flow_balance`, `pv_flow_balance_check`, `pv_flow_balance_check_detects_change` (fails on
purpose), `pv_flow_balance_mirror`, `pv_flow_restart_chk`, `abort_pv_restart_changed`, `pv_flow_restart_same`,
`pv_flow_rows` and `pv_flow_rows_check` and `pv_flow_rows_value` (regression only), `abort_pv_stage_options`,
`abort_pv_with_buildings`, `abort_pv_force_file_unsteady`, `pv_flow_heat_absorbed` and
`pv_flow_heat_absorbed_check` and `pv_flow_heat_absorbed_check_detects_change` (fails on purpose),
`pv_flow_heat_buoyant` and `pv_flow_heat_buoyant_value` and `pv_flow_heat_buoyant_mirror` (regression only),
`abort_pv_heat_inputs`, `abort_pv_heat_no_stage`, `abort_pv_heat_frozen`, `abort_pv_heat_balance_unsteady`,
`pv_flow_shadow`, `pv_flow_shadow_area`, `pv_flow_shadow_area_detects_change` (fails on purpose),
`pv_flow_shadow_value` (regression only), `pv_flow_shadow_xyz`, `pv_flow_heat_flux_file`,
`pv_flow_heat_flux_file_same`, `abort_pv_shadow_inputs`, `abort_pv_shadow_ranges`, `abort_pv_shadow_neutral`,
`abort_pv_shadow_no_stage`, `abort_pv_shadow_with_file`, `abort_heat_flux_file_neutral`,
`abort_heat_flux_file_no_stage`, `abort_heat_flux_file_nests`, `abort_heat_flux_file_column_mol`, `abort_pv_shadow_column_mol`,
`abort_heat_flux_file_missing`. The wind at every table: `pv_wind_selftest`, `pv_wind_file_layout`,
`pv_wind_file_layout_off`, `pv_wind_file_layout_same_flow`, `abort_pv_table_wind_no_stage`,
`abort_pv_table_wind_unsteady`, `abort_pv_table_wind_pitch`, and the `pv_wind_*` tests of `PV_Moment_Table`,
`PV_Porous_Array` and `PV_Porous_Hill`, whose runs write the file. The vapour tests (`pv_flow_vapour`, `pv_flow_vapour_budget`,
`pv_flow_vapour_budget_detects_change`, which fails on purpose, `abort_canopy_transpiration_inputs`,
`abort_canopy_transpiration_name`, `abort_canopy_conductance_off`) use `../Vapour_Plate/check_vapour.py`.
