# PV_Array_Flow

## Purpose
PV panels acting on momentum and exchanging heat (`pv.*` in a stage, `docs/pv_arrays.rst`): blocked faces as fixed
rows, a log-law wall stress on both faces of each panel, each table's load in `pv.force_file`, and with
`pv.theta_mode` each table's temperature and heat into the air. Three closed forms are checked. In a
periodic deck driven by a pressure gradient, with a slip ground and lid, only the panels resist the flow, so the
tables' `Fx` adds up to the gradient times the domain's volume. In rows that span a periodic y, the two tables of
each row carry the same load, and one load is pinned. With `pv.theta_mode = energy_balance`, no buoyancy and no
longwave, each table gives the air the light it absorbs and does not turn into electricity. A restart with another panel geometry is refused.

## Files
| File | Role |
|---|---|
| `inputs_balance` | 24 x 16 x 30 cells of 1 m x 1 m x 0.2 m, 8 x 8 boxes, periodic in x and y, slip ground and lid, `forcing.pressure_gradient = 1.e-3 0 0`; three rows of two tables facing west (270°), 0.55 m up (off the centroid levels, so the six tables block the same faces). `pv.tilt` (25°), `steady.max_iterations`, `init.first_guess`, `pv.force_file`, `io.plot_file` and `io.write_checkpoint` are given on the command line (the balance test and the restart tests set them differently). No length cap, `nut_relax` or upwind blend: the identity holds for any closure, and the deck converges without them. |
| `inputs_rows` | 80 x 16 x 60 cells of 1 m x 1 m x 0.2 m, periodic in y, log-law inflow at x = 0 and outflow at x = 80 m; the same rows, 8 m apart, centred at x = 30 m, tilted 25°, 0.55 m up, `pv.z0 = 1.e-3`; the recommended setting (length cap, `nut_relax`, upwind blend). |
| `inputs_heat` | 40 x 16 x 40 cells of 1 m x 1 m x 0.2 m, periodic in y, log-law inflow at x = 0 and outflow at x = 40 m; one row of two tables (7.7 m long, 2 m chord, 15.4 m² each) centred at x = 15 m, tilted 25°, 0.55 m up, `pv.z0 = 1.e-3`; uniform θ of 300 K; the recommended setting. `pv.theta_mode` and its keys, `forcing.gravity` and `pv.force_file` are given on the command line. |
| `check_pv_flow.py` | `balance LOADS EXPECTED`: the sum of `Fx` against `EXPECTED` (relative 1e-3) and the sum of `Fy` near 0; `mirror LOADS`: the tables with the same x carry the same `Fx`, `Fz` and moment (1e-8 of the largest `Fx`); `value LOADS TABLE KEY EXPECTED`: one pinned value (relative 1e-3, or `--rtol`); `heat LOADS EXPECTED`: each table's `heat` against `EXPECTED` W (relative 1e-6). The exit code is the verdict. |

## Data and acknowledgements
No external data: the panels and the wind are made up for the test.

## How to run
```bash
ctest --test-dir <build> -R "pv_flow|abort_pv" --output-on-failure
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

## CTest
`pv_flow_clean`, `pv_flow_balance`, `pv_flow_balance_check`, `pv_flow_balance_check_detects_change` (fails on
purpose), `pv_flow_balance_mirror`, `pv_flow_restart_chk`, `abort_pv_restart_changed`, `pv_flow_restart_same`,
`pv_flow_rows` and `pv_flow_rows_check` and `pv_flow_rows_value` (regression only), `abort_pv_stage_options`,
`abort_pv_with_buildings`, `abort_pv_force_file_unsteady`, `pv_flow_heat_absorbed` and
`pv_flow_heat_absorbed_check` and `pv_flow_heat_absorbed_check_detects_change` (fails on purpose),
`pv_flow_heat_buoyant` and `pv_flow_heat_buoyant_value` and `pv_flow_heat_buoyant_mirror` (regression only),
`abort_pv_heat_inputs`, `abort_pv_heat_no_stage`, `abort_pv_heat_frozen`, `abort_pv_heat_balance_unsteady`.
