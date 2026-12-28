# PV_Porous_Array

## Purpose
A ten-row PV array run twice: with every table resolved as a thin plate (`pv.type = panels`) and as a porous slab
(`pv.type = porous`, `docs/pv_arrays.rst`) whose coefficients come from the sweep of eight-row resolved runs in
`../PV_Array_Sweep`. The two runs are compared in quantities that do not depend on how the array is represented:
the array's drag and heat, the panels' temperatures, the wind in, below and above the slab, the heat and vapour
held under the panels, and the wake. The porous run is repeated on a mesh with a ninth of the cells, and the pair
is repeated at two other wind directions.

The comparison is between two models of STEER. It compares with no measurement. The table was made from runs of
the same panels at the same inflow, so the case tests the slab's formulation, its interpolation in the wind's
angle, two more rows and a coarser mesh; it does not test another inflow, tilt, pitch or clearance.

**The domain.** 160 m x 8 m x 62 m, as the sweep's: 1 m cells in x and y, 0.1 m layers to 3 m, then each layer
1.1 times the last (72 layers, `zlevels.txt`). Inflow at low x (a neutral log law, u* = 0.3 m/s over
z0 = 0.03 m, 4.25 m/s at 10 m), outflow at high x, periodic in y, a slip lid. The coarse mesh has 2 m cells in x
and y and 0.2 m layers to 3 m, then each layer 1.15 times the last (42 layers, `zlevels_coarse.txt`).

**The array.** Ten rows of tables, chord 2 m, length 7.8 m, tilt 25 degrees, pitch 6 m, low edge 0.8 m above
the ground, the first row's centre 30 m from the inflow. Panel heat by an energy balance (irradiance 800 W/m2,
absorptance 0.9, efficiency 0.2); the sun 30 degrees from the zenith in front of the panels; the ground in their
shadow gives 0.2 of the sunlit ground's heat flux (0.1 K m/s) and vapour flux; buoyancy on; water vapour passive.
The closure uses the recommended setting (`docs/turbulence_model.rst`).

## Files
- `inputs_resolved`: the tables as thin plates.
- `inputs_porous`: the porous slab on the resolved run's mesh.
- `inputs_porous_coarse`: the porous slab on the coarse mesh.
- `zlevels.txt`, `zlevels_coarse.txt`: the level heights.
- `porous_table.txt`: the coefficients, written by `../PV_Array_Sweep/pv_porous_table.py` from the sweep's
  stored table (`../PV_Array_Sweep/sweep_results.csv`; cases `base`, `dir30`, `dir60`, `reverse`).
- `pv_porous_compare.py`: the numbers of a run and the comparison of two runs (standard library only; it reads
  plotfiles with `extern_erf/erf_plotfile.py` through `../PV_Array_Sweep/pv_sweep.py`).
- `resolved_numbers.csv`: the stored numbers of the resolved run.

The decks leave `mesh.zlevels_file`, `pv.porous_table` and `steady.max_iterations` to the command line, and
`bc.inflow_direction` at its default (0).

## Data and acknowledgements
No external data. The coefficients come from this repository's sweep of resolved runs.

## How to run
```bash
mpiexec -n 4 steer inputs_resolved mesh.zlevels_file=zlevels.txt steady.max_iterations=6000 > log
```
```bash
mpiexec -n 4 steer inputs_porous mesh.zlevels_file=zlevels.txt pv.porous_table=porous_table.txt steady.max_iterations=6000 > log
```
```bash
mpiexec -n 4 steer inputs_porous_coarse mesh.zlevels_file=zlevels_coarse.txt pv.porous_table=porous_table.txt steady.max_iterations=6000 > log
```
Each in its own folder (the output names are the same). Then, with the folders `resolved` and `porous`:
```bash
python3 pv_porous_compare.py numbers resolved --zlevels zlevels.txt --out resolved/numbers.csv
```
```bash
python3 pv_porous_compare.py numbers porous --zlevels zlevels.txt --out porous/numbers.csv
```
```bash
python3 pv_porous_compare.py compare resolved/numbers.csv porous/numbers.csv
```
The oblique pairs add `bc.inflow_direction=15` or `bc.inflow_direction=30` to the first two commands. The table
is written again from the sweep's table by
```bash
python3 ../PV_Array_Sweep/pv_porous_table.py write ../PV_Array_Sweep/sweep_results.csv --out porous_table.txt
```

## Expected Results
The quantities (all in `pv_porous_compare.py`'s header): speeds over the speed at 10 m in the first column of
cells, U_ref; the array's drag and lift over 0.5 U_ref^2 times the tables' area; the heat over the absorbed light
less the electrical yield; temperatures as the excess over the inflow's 300 K. Row quantities are means over a
unit cell one pitch wide centred on the row; "mean" is the mean over rows 3 to 10. Runs on four ranks (macOS
arm64, AppleClang, double precision).

**Wind along x (onto the low edges), the stated tolerances.**

| Quantity | Resolved | Porous, same mesh | Porous, coarse mesh | Tolerance |
|---|---|---|---|---|
| Iterations to the steady state | 3618 | 4047 | 4185 | |
| Cells | 92 160 | 92 160 | 13 440 | |
| Array drag | 0.1716 | +1.0 % | +3.0 % | 5 % |
| Array heat | 0.1973 | -6.4 % | -6.4 % | 10 % |
| Coolest panel, excess (K) | 28.89 | -1.7 % | -2.1 % | 5 % |
| Warmest panel, excess (K) | 38.62 | -0.2 % | -0.2 % | 5 % |
| Speed in the slab, mean | 0.0853 | -0.3 % | -0.5 % | 5 % |
| Speed below the slab, mean | 0.0568 | -0.4 % | +0.7 % | 5 % |
| Speed above the slab (to twice the top edge), mean | 0.4066 | -2.3 % | -7.0 % | 5 % (coarse: 10 %) |
| theta excess below the top edge, mean (K) | 1.296 | +4.5 % | +3.2 % | 10 % |
| Vapour excess below the top edge, mean (kg/kg) | 1.103e-3 | +4.4 % | +2.6 % | 10 % |
| Wake speed 12 m behind the last row at 5 m | 0.7001 | +0.3 % | +0.3 % | 5 % |
| Wake speed 30 m behind at 2 m | 0.5675 | -0.4 % | -1.5 % | 5 % |
| Wake speed 30 m behind at 5 m | 0.7409 | -0.1 % | -0.7 % | 5 % |
| Array lift (no tolerance) | -0.1036 | -14 % | -25 % | |
| Ground u*^2 / U_ref^2, mean (no tolerance) | 1.109e-3 | -71 % | -69 % | |

The tolerances are about twice the differences of these runs. They are what the CTests check.

**What has no tolerance, and why.**
- *The first two rows.* The speed in the slab is 36 % low at row 1 and 14 % low at row 2, and within 7 % from
  row 3 on (within 1 % from row 4). The coefficients are those of the sweep's interior rows, and the slab begins
  at the first row's unit cell; the resolved first table meets the open wind. A separate first-row coefficient is
  not in the model.
- *The lift.* 14 % larger downward (25 % on the coarse mesh). The lift coefficient multiplies the slab's wind
  normal to the rows, which the first rows overestimate; the lift acts on the air's vertical momentum only and has
  no tolerance here.
- *The ground's friction.* The mean wind below the slab agrees within 1 %, but the mean of the ground's u*^2 is
  71 % lower. Under each resolved table the air recirculates: at the first cell above the ground the resolved
  run's mean wind along x is 0.08 m/s while its root-mean-square over a unit cell is 0.34 m/s; the porous run has
  0.19 m/s for both. The slab carries the rows' mean wind and not the flow around each table, and it adds no
  turbulence. A ground flux that depends on u* (a surface temperature or a deposition velocity) would be
  underestimated under a porous array. The ground's heat and vapour fluxes of this case are prescribed.

**Other wind directions** (pairs on the fine mesh). The table's angles are 0, 74.5, 83.8 and 180 degrees: the
angle is that of the wind inside the slab, which turns along the rows, so the inflow at 30 degrees gives 74.5
degrees (a row of the table) and the inflow at 15 degrees lies between two rows.

| Quantity | 15 degrees: resolved | porous | 30 degrees: resolved | porous |
|---|---|---|---|---|
| Iterations | 2834 | 2583 | 2358 | 1709 |
| Array drag | 0.1641 | +1.3 % | 0.1413 | +1.4 % |
| Array heat | 0.4254 | -4.3 % | 0.5682 | +0.6 % |
| Coolest panel, excess (K) | 24.96 | +2.4 % | 20.58 | +0.4 % |
| Warmest panel, excess (K) | 30.04 | +4.6 % | 24.02 | +2.5 % |
| Speed in the slab, mean | 0.1701 | +3.0 % | 0.2808 | +6.5 % |
| Speed above the slab, mean | 0.4320 | -2.0 % | 0.4893 | -0.9 % |
| theta excess below the top edge, mean (K) | 1.606 | +1.5 % | 1.851 | +1.7 % |
| Wake speed 30 m behind at 2 m | 0.5849 | -0.3 % | 0.6254 | +0.2 % |
| Array lift | -0.1004 | -13 % | -0.0865 | -13 % |
| Ground u*^2 / U_ref^2, mean | 1.720e-3 | -47 % | 2.685e-3 | -30 % |

The speed in the slab at 30° is beyond the head-on tolerance (5 %) and within 10 %; the other quantities with a
tolerance are within it. The oblique pairs are not CTests.

**Sensitivity of the comparison.** On the coarse mesh with one coefficient of the table lowered by 20 %:

| Table | Array drag | Array heat | Speed in the slab | Beyond its tolerance |
|---|---|---|---|---|
| As stored | +3.0 % | -6.4 % | -0.5 % | none |
| K_n x 0.8 | +0.3 % | +1.9 % | +10.8 % | coolest panel, speed in and below the slab |
| C_h x 0.8 | +2.9 % | -22.5 % | -0.5 % | array heat, coolest panel |

The array's drag hardly changes with K_n: a slab with less resistance lets more wind through, and the drag is
set by the momentum the wind above brings down. The speed in the slab is the quantity that shows K_n.

**The wind at every row** (`pv.table_wind_file`, column `un2`, m2/s2; both runs at their steady state, head-on wind):

| Row | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| Resolved (`inputs_resolved`) | 1.557 | 0.346 | 0.183 | 0.169 | 0.179 | 0.188 | 0.193 | 0.200 | 0.211 | 0.244 |
| Porous (`inputs_porous_coarse`) | 0.516 | 0.178 | 0.130 | 0.136 | 0.149 | 0.156 | 0.160 | 0.165 | 0.172 | 0.215 |
| Difference | -67 % | -49 % | -29 % | -19 % | -17 % | -17 % | -17 % | -18 % | -18 % | -12 % |

**Solver options.** The coarse deck with `steady.sweep = lusgs` and `solver.poisson_backend = mlmg` reaches the
steady state in 4311 iterations (4185 with the deck's z-line sweeps), with the same numbers to 1e-3.

## CTest
- `pv_porous_compare_selftest`, `pv_porous_table_selftest` (smoke): the scripts' arithmetic on made-up fields
  and tables with closed-form answers. Their one-line mutants are in `tools/pv_sweep_mutants.py`
  (`docs/testing.rst`).
- `pv_porous_table_current` (smoke): `porous_table.txt` is the table `pv_porous_table.py` writes from the
  sweep's stored table.
- `pv_porous_short_np1`, `_np2`, `_np4`, their `_numbers`, and `pv_porous_short_ranks` (smoke): 30 iterations of
  the coarse deck on 1, 2 and 4 ranks give the same numbers to 1e-6.
- `pv_wind_porous_ranks`, `pv_wind_porous_plotfile` (smoke) and `pv_wind_porous_force` (regression): the wind at
  every row (`pv.table_wind_file`) that the short runs and the coarse run write (`../PV_Array_Flow/check_pv_wind.py`).
- `pv_porous_compare_detects_change` (smoke, expected to fail): the 30-iteration numbers are not within the
  tolerances of the resolved run's.
- `pv_porous_coarse`, `pv_porous_coarse_numbers`, `pv_porous_coarse_vs_resolved` (regression, about a minute on
  four ranks): the coarse porous run against `resolved_numbers.csv`, within the tolerances (10 % for the speed
  above the slab).
- `pv_porous_resolved`, `pv_porous_fine`, their `_numbers`, `pv_porous_fine_vs_resolved` and
  `pv_porous_resolved_stored` (nightly): both runs on the fine mesh against each other, within the tolerances,
  and the resolved run against its stored numbers to 1e-4.
- `pv_porous_restart_chk`, `pv_porous_restart_same`, `abort_pv_porous_restart_as_panels`,
  `abort_pv_porous_restart_other_pitch` (smoke): a checkpoint after 5 iterations restarts as the same slab and is
  refused as resolved panels or with another pitch.
- `abort_pv_porous_inputs`, `abort_pv_porous_table_unused`, `abort_pv_porous_stage_options`,
  `abort_pv_porous_table_missing`, `abort_pv_porous_table_other_array`, `abort_pv_porous_no_stage`,
  `abort_pv_porous_newton`, `abort_pv_porous_unsteady`, `abort_pv_porous_immersed`,
  `abort_pv_porous_frozen_theta` (smoke): the refusals. Those that change a key of the deck run a copy of the
  coarse deck without that key, written at configure time.
