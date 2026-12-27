# Case_Setup

## Purpose
The Python case set-up tool, `tools/make_steer_case.py`, end to end: a YAML case description becomes a case folder
(decks, `terrain.xyz`, `run.sh`), the decks pass the deck checker (`tools/check_steer_inputs.py`), `run.sh` runs
STEER, and the result meets the closed forms the YAML file asks for. Each YAML file here is also a small example of
the case description (`docs/case_setup.rst`).

## Files
| File | Role |
|---|---|
| `flat_sweep.yaml` | Flat ground, moving lid (`wind.drive: couette`), two directions (240 and 0 degrees): one run folder per direction. |
| `flat_nest.yaml` | Flat ground from 240 degrees with a nested patch at half the cell size; the patch starts from the parent's checkpoint. |
| `column_target.yaml` | `wind.drive: geostrophic_column` at 45 degrees north: STEER's 1-D column finds the geostrophic wind that gives 8 m/s at 10 m from 240 degrees; `run.sh` passes it to the 3-D run. |
| `column_axis.yaml` | `column_target`'s set-up with the 10 m wind along y (from 0 degrees) and along x (from 270 degrees): the geostrophic wind turns with height, so the faces parallel to the 10 m wind are inflow and outflow faces, not slip walls. A third direction, 240 degrees, is off the axes for `library.json`. |
| `hill.yaml` | A Gaussian hill from an ESRI ASCII grid in a projected frame, off the domain centre, on a plane rising to the east. |
| `upstream.yaml` | `wind.upstream_roughness: auto` from 270 degrees over a half-plane regional map (0.03 m west of x = 1200 m, 1 m east), which also sets the ground; `wind.drive: geostrophic_inflow` at 45 degrees north with the recommended lee setting. |
| `gryning.yaml` | `wind.profile: gryning` (the wind profile of the whole boundary layer, Gryning et al. 2007), neutral, over 10 km of flat ground from 270 degrees. |
| `jet.yaml` | `wind.profile: low_level_jet` (a nocturnal jet, Shapiro and Fedorovich 2010), 18 m/s at 200 m, over 10 km of flat ground in air held stable. |
| `wind_grid.yaml` | `wind.speed_grid` and `wind.direction_grid`: a wind linear in x and in y at 10 m, solved. |
| `wind_grid_uniform.yaml` | The same with 8 m/s from 240 degrees in every cell of the grids. |
| `wind_grid_adjust.yaml` | The wind of `wind_grid.yaml` without a solve: the mass-consistent adjustment alone. |
| `fast.yaml` | `solver.mode: mass_consistent` (no solve) on `mesh.preset: coarse`: the hill of `hill.yaml` from 240 degrees, over a domain twice as long as wide. |
| `fast_by_hand.inputs` | The same case as a hand-written deck, which reads the terrain of the `fast` folder. |
| `landscape.yaml` | `surface.landscape` with `trees: canopy`: one landscape file (`.lcp`, 25 m cells) of grass west and forest with clearings east of the centre gives the terrain, the roughness and the canopy. |
| `stability.yaml` | `stability` (the arriving air from the date, the time, the clouds and the wind): 4 m/s on a sunny July afternoon over 10 km of flat ground. |
| `stability_night.yaml` | The same section on a clear summer night, 4.9 m/s. |
| `check_case_setup.py` | Copies a YAML file to the run directory (writes `hill.asc` for `hill` and `fast`, `regional.xyz` for `upstream`, `land.lcp` for `landscape` and `speed.asc` and `direction.asc` for `wind_grid*`), writes the case, runs `run.sh` and checks the result. |

## Data and acknowledgements
No downloaded data. The hill grid, the regional roughness map, the wind grids and the landscape file are written by `check_case_setup.py` from formulas.
The landscape file has the layout of [LANDFIRE](https://landfire.gov) products (U.S. Department of the Interior and USDA
Forest Service, distributed by the USGS) and none of their data. Thanks to the LANDFIRE program for making them public.
Its fuel models are those of Scott and Burgan (2005, RMRS-GTR-153), and the rules from fuels to roughness are WindNinja's
(`docs/case_setup.rst`, Data and acknowledgements).

## How to run
```bash
ctest --test-dir <build> -R "^rt_case_setup_"
```
By hand, from an empty directory:
```bash
python3 <repo>/Tests/Infrastructure/Case_Setup/check_case_setup.py flat_sweep --steer <build>/steer --mpi "mpiexec -n 2"
```

## Expected Results
Every YAML file here but `jet.yaml`, `wind_grid.yaml`, `wind_grid_adjust.yaml` and `landscape.yaml` has a wind of 8 m/s at 10 m over z0 = 0.03 m. The 10 m wind is the planar mean, linear in
ln(z + z0) between the cell centres around 10 m.
- All cases: `make_steer_case.py --strict` exits with 0 (written, the deck checker finds no error or warning) and
  `run.sh` exits with 0.
- `flat_sweep`, `flat_nest` (parent and patch): 8 m/s at 10 m to 3e-4, along the asked direction to 0.05 degrees,
  and STEER's steady verdict. The patch's cells are half the parent's in x and y.
  Measured on 2 ranks: 7.9994 m/s, 0.003 degrees (240); 8.0002 m/s (0); patch 8.0009 m/s, 0.004 degrees.
- `column_target`: the column's table (`column/column_guess.dat`) holds 8 m/s at 10 m to 2e-4 (the column stops at
  |R - 1| < 1e-4) along 240 degrees to 0.05 degrees. The 3-D run, which takes the column's `forcing.ug` and
  `forcing.vg` from `column/log.txt`, has 8 m/s to 1 % and the direction to 0.3 degrees.
  Measured: table 7.9993 m/s, 0.001 degrees; 3-D 7.981 m/s, 0.09 degrees. The 3-D run is a separate solve on its
  own mesh; the column is the 1-D limit of it, so the two differ by the discretisation. In this small domain the
  10 m wind follows the inflow table, so a separate check covers the hand-over: the 3-D run solves its own column
  first guess from the `forcing.ug` and `forcing.vg` that `run.sh` passed, and its wind at the top (printed in
  `log.txt`) matches the table's top row to 1e-4. Measured: equal to the 4 printed decimals.
  `library.json` (written by `run.sh`'s last step, `make_steer_case.py --collect`) holds 8 m/s at 10 m to 2e-4
  along 240 degrees to 0.01 degrees (the stopping rule allows 1e-4 rad, 0.0057 degrees). Its G equals the last
  `forcing.ug` and `forcing.vg` of `column/log.txt` (what `run.sh` passes to the 3-D run), turned clockwise of the
  10 m wind by 10 to 25 degrees: between half the neutral drag law's angle for the column's u* (23.5 degrees) and
  all of it. Measured: 7.99935 m/s, 0.0014 degrees; |G| 15.9089 m/s, turning -18.1405 degrees.
- `column_axis`: no lateral face of either deck is a slip wall, and every cell's wind in the 3-D run is the column
  table's at the cell's height (linear between the table's levels) to 4 % of the table's top wind. Measured on 2
  ranks: 0.61 % (from 0) and 1.97 % (from 270). The largest difference from 270 is in the first cell at the
  x-high, y-low corner: below 10 m the wind is turned the other way (backed), so it enters through the y-low
  outflow face there; the 99th percentile is 1.15 %. The tool before this case made the faces parallel to the
  10 m wind slip walls, which block the flow that crosses them aloft: 72 % (from 270, 197 iterations against 119
  to 129 with the turned faces).
  `library.json`: the same checks as `column_target` from 0, 270 and 240 degrees, and the same |G| and turning
  angle for the three, as the neutral column is rotation-invariant: 1e-6 relative and 1e-4 degrees in double
  precision. A quarter turn is exact in floating point, so 240 degrees is the direction that tests it. With
  `--precision SINGLE` (CTest passes `STEER_PRECISION`) the tolerances are the stopping rule's bound for two
  directions, 2e-4 and 0.0115 degrees. Measured (double, 2 ranks): |G| apart by 2.0e-10 (270) and 1.1e-9 (240),
  turning by 3.4e-8 and 3.7e-8 degrees.
  Mutants: reading the deck's first guess for G gives a turning of -0.0014 degrees (fails the 10 to 25 degree band
  and the log's forcing lines); interpolating linearly in z gives 7.962 m/s (4.6e-3); no `--collect` step in
  `run.sh` fails "library.json written by run.sh".
- `hill`: the ground in STEER's plotfile, from the first cell centre (`z = zeta + h (1 - zeta / top)`), against the
  formula at the cell centres: the crest (after the plane is removed) in the same cell, the relief to 2 % and the
  RMS difference (each field less its mean) below 0.3 % of the relief. Measured: same cell, 0.7 %, 0.12 %. The
  difference is the interpolation from the 20 m grid to the 50 m mesh.
- `upstream`: the 3-D deck's `bc.inflow_z0` and the column deck's `bc.surface_z0` are 0.03 m (the map west of the
  domain; the map has 1 m east of it), STEER's steady verdict, and the 10 m wind (mean over y) more than 4 cells from
  the x faces varies by less than 1 % along x. Measured on 2 ranks: 0.62 % (126 iterations); the last cells at the
  outflow face drop a further 0.8 %, an effect of the outflow face that a uniform roughness gives too (the decks
  are those of `wind.upstream_roughness: 0.03`, comments aside). Mutant: the meteorological direction read as the
  direction the wind blows towards gives 0.715 m in both decks and 11.8 %.
- `gryning`: the wind in the first column is Eq. 8 of Gryning et al. (2007, doi:10.1007/s10546-007-9166-9; `z + z0` in
  the log) to 1 %, and 9 km from the inflow face still to 3 %, at 10, 50, 100, 200, 300 and 600 m. Measured on 2
  ranks: 0.10 % and 2.2 %. Mutants: the boundary layer's height left out of the middle term
  gives 16 % at 600 m in the first column; the ground's k at every height gives 3.5 % at 10 m after 9 km.
- `jet`: STEER's steady verdict; in the first column the largest wind is 18 m/s (1 %) in the cell nearest 200 m (or the
  next), and the wind of the lowest cell over that of the last cell below 20 m is the stable log law's
  (ln((z + z0)/z0) + 5 z/L) to 2 %; 9 km from the inflow face the largest wind is within 2 % and 25 m of the jet's, and
  the 10 m wind within 15 % of the first column's. Measured on 2 ranks: 17.99 m/s, 1.1 %; 18.11 m/s at 209 m, 7.9 %.
- `stability`: STEER's steady verdict, and the heat the air gains between 1 and 8 km from the inflow face (the sum over a
  column of u (theta - 300 K) dz) is the heat flux of the energy balance, 0.188 K m/s, to 5 %. Measured on 2 ranks:
  0.13 %. Mutant: a soil share of 0.25 in place of 0.15 gives 12 %.
- `stability_night`: STEER's steady verdict; below 20 m the first column's wind is the stable log law's with L = 63 m to 2 %;
  its temperature at 15 m is Dyer's (0.01 K), and so is that of the column 9 km further; the wind there at 50 and 100 m is
  within 10 % of the first column's. Measured on 2 ranks: 0.9 %, 0.0004 K, 1.6 % and 4.5 %. The 10 m wind is not checked: it
  rises by 14 %. Mutant: a cloud cover of 0.4 in place of 0 gives a temperature 0.12 K off.
- `wind_grid`: u = 8 + 0.001 x and v = 2 - 0.001 y (m/s, x and y in m) at 10 m. In the solved run's checkpoint, u on the
  west face and v on the south face are the log law of that wind at each point to 1e-5; the east and north faces are
  outflow faces; STEER's steady verdict. Measured on 1, 2 and 4 ranks: 4.8e-12.
- `wind_grid_uniform`: the case is written and run again with `wind.speed` and `wind.direction`; the steady winds of the
  two are the same in every cell to 1e-3 m/s. Measured: 4.5e-7 m/s.
- `wind_grid_adjust`: the wind of `wind_grid.yaml` has no divergence, so the adjustment leaves it as it is: every
  cell's wind is the closed form to 1e-5 of the speed, and k is (kappa S / (Cmu0 ln((10 + z0)/z0) (1 + kappa (z + z0)/100)))^2,
  S the speed at 10 m, to 3e-4. Measured: 4.2e-12 and 7.0e-5 (the square of a linear speed, interpolated from cells
  twice as large).
- `fast`: the plotfile of the tool's run and that of `fast_by_hand.inputs` have the same files with the same bytes. The wind
  turns by 5 to 90 degrees somewhere over the hill, so the plotfile is not the bare profile, and the divergence that
  `log.txt` prints falls by 1e6 or more (1e3 in single precision). Measured on 1 and 2 ranks: 0 files differ (2 ranks:
  7 files, 54 degrees, 2.9e-11). Mutant: `init.alpha_v = 1` in the tool's deck changes 3 of the 7 files.
  `bc.surface_z0` does not enter a run without a solve, so the comparison does not cover it.
- `landscape`: a 25 m file on 100 m cells: grass GR4 (fuel model 104, 2 ft deep) west, and east conifer litter TL8 (188,
  0.3 ft) under trees of 20 m and 60 % cover with GR4 in one point of every 2 x 2; `canopy_lai` 4 and cd 0.2. STEER's z0
  (turbulence plotfile) is 0.1 of the depth, 0.06096 m, and in the forest the geometric mean, 0.01469 m; the canopy drag
  summed over each column is cd LAI = 0.2 x 4 x 0.6 x 0.75 = 0.36 in the forest and 0 over the grass, and ends in the
  cell that holds the trees' top at 20 m; the ground is a plane of 4 m per 100 m; STEER's steady verdict. Measured on 1,
  2 and 4 ranks: 7.3e-8 (the six digits of `roughness.xyz`), 6.1e-16, 3.6e-14 m, 166 iterations. Mutants: the cover left
  out of the leaf area index gives a drag 0.24 off; the elevation read in feet puts the ground 21 m off; the height averaged
  with the clearings ends the drag of all 128 forest columns below 20 m; one point sampled for each block gives z0 38 % off.
- Each tolerance fails on a one-line mutant of the tool: u* from ln(z / z0) in place of ln((z + z0) / z0) gives
  8.0035 m/s (4.4e-4); a DEM read half a cell off gives an RMS of 0.66 %.

## CTest
`rt_case_setup_flat_sweep`, `rt_case_setup_flat_nest`, `rt_case_setup_column_target`, `rt_case_setup_column_axis`,
`rt_case_setup_hill`, `rt_case_setup_upstream`, `rt_case_setup_gryning`, `rt_case_setup_jet`, `rt_case_setup_wind_grid`,
`rt_case_setup_wind_grid_uniform`, `rt_case_setup_wind_grid_adjust`, `rt_case_setup_fast`, `rt_case_setup_landscape`, `rt_case_setup_stability`,
`rt_case_setup_stability_night`
(labels `regression;smoke`; not on Windows, where `run.sh` cannot run). They and `steer_case_selftest` (the tool's
unit tests, `tools/test_steer_case.py`) are registered only when the configure's Python has PyYAML and numpy.
`steer_input_checker_selftest` runs the deck checker's unit tests (standard library only).
