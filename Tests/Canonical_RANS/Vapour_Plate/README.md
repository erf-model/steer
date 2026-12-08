# Vapour_Plate

## Purpose
The water vapour scalar (`vapour.type = passive`, `docs/vapour.rst`) against a closed form. A uniform wind $U$ blows
over a ground that gives vapour at a constant flux $E$ from the inflow face on; the diffusivity $K$ is constant
(laminar run, slip ground and lid, so the flow stays the inflow's). The steady $q_v$ is the constant-flux solution
of $U\,\partial q/\partial x = K\,\partial^2 q/\partial z^2$,

$$q_v(x, z) - q_\mathrm{in} = \frac{2E}{K}\,s\;\mathrm{ierfc}\!\left(\frac{z}{2s}\right),\qquad s = \sqrt{K x / U},
\qquad \mathrm{ierfc}(h) = \frac{e^{-h^2}}{\sqrt{\pi}} - h\,\mathrm{erfc}(h),$$

and the vapour carried through $x$ is $E x$ per unit width. The run's own diffusion along $x$ (left out of the
closed form) is small beyond the first 2 m. The case also checks the ground's total in the vapour budget, a flux
map from a file, and a restart.

## Files
| File | Role |
|---|---|
| `inputs_plate` | 80 x 2 x 100 cells of 0.1 m x 0.05 m x 0.02 m (8 m x 0.1 m x 2 m), periodic in y, inflow at x = 0, outflow at x = 8 m, slip ground and lid, `turb.closure = none` with `turb.nu_molecular = turb.alpha_molecular = 0.01` m²/s, no gravity; `vapour.inflow_qv = 0.005`, `vapour.tolerance = 1.e-8`. The ground's flux, `steady.max_iterations`, `init.first_guess` and the output names are given on the command line (below): the tests vary them, and a key given twice is refused. |
| `inflow_uniform.txt` | The inflow profile `z u v theta k`: 1 m/s, 300 K. |
| `ground_flux_ramp.txt` | A flux map `x y E` at the 160 column centres, $E = 2\times10^{-5}\,(x/8)^2$ kg/kg m/s; its sum over the columns' area is 5.333125e-6 kg/kg m³/s. |
| `ground_flux_large.txt` | One point above the map's limit, for the refusal test. |
| `check_vapour.py` | `plate PLOT --flux E --diffusivity K --wind U --inflow Q`: the profile and the carried vapour against the closed form for x ≥ 2 m (relative 0.01); `budget CSV --ground G [--transpiration T]`: the row of `vapour.budget_file` is converged, its ground total is `G` (relative 1e-9), its transpiration `T`, and the net outflow equals their sum (1e-5); `value CSV KEY EXPECTED`: one pinned number; `same PLOT --other PLOT [--atol A]`: the same $q_v$ at every cell. Used by `PV_Array_Flow`'s vapour tests too. |

## Data and acknowledgements
No external data: the plate, the wind and the flux are made up for the test. The closed form is the textbook
solution of heat conduction into a half-space with a constant surface flux.

## How to run
```bash
ctest --test-dir <build> -R "vapour" --output-on-failure
```
By hand, from this folder (the outputs go to the working directory):
```bash
mpiexec -n 2 <build>/steer inputs_plate bc.inflow_file=inflow_uniform.txt vapour.ground_flux=1.e-5 init.first_guess=profile steady.max_iterations=200 io.plot_file=vapour_plate_plt io.write_checkpoint=0 vapour.budget_file=vapour_plate.csv
```
```bash
python3 check_vapour.py plate vapour_plate_plt --flux 1e-5 --diffusivity 0.01 --wind 1 --inflow 0.005
```

## Expected Results
The flow is declared steady after 51 iterations (it does not change from the inflow's); the vapour solve takes 121
iterations to a residual 7e-9 of its reference. `vapour_plate_profile` reports a largest profile error of 2.4e-3 of
the ground value and 5.5e-3 for the carried vapour (tolerance 0.01); against a flux 2 % larger it fails
(`vapour_plate_profile_detects_change`). These errors are not a pure order-of-accuracy measure: the largest one sits
in the last column before the zero-gradient outflow (1.2e-2, 5.5e-3 and 2.3e-3 at dx = 0.2, 0.1 and 0.05 m, first
order), and away from it the carried vapour is above $E x$ by about 1.7e-3 at 2 m and 8.5e-4 at 4 m on every
grid, the streamwise diffusion the closed form leaves out. `vapour_plate_budget` finds the ground's total 8.0e-6 kg/kg m³/s
($E$ × 8 m × 0.1 m) to round-off and the net outflow within 5e-10 of it. `vapour_plate_map_budget` finds 5.333125e-6
with the map, read with `terrain.idw_neighbors = 1` on 3 ranks. `vapour_plate_restart` continues a checkpoint
written after 20 iterations on another rank count, reports that $q_v$ starts from the checkpoint, and ends on the
uninterrupted run's field (`vapour_plate_restart_same`, 1e-9 kg/kg). That comparison alone would also pass if the
field were not restored (the solve would converge again from the inflow value); the log line and the unit test
`CheckpointRestoresTheField` check the restore itself. `vapour_plate_restart_flux` restarts with a ground flux 1000
times smaller: the solve is measured against the new flux and its budget closes (8.0e-9 kg/kg m³/s).
`vapour_plate_limit` stops at `vapour.max_iterations = 5` with a warning and `converged = 0`.

## CTest
`vapour_clean`, `vapour_plate`, `vapour_plate_profile`, `vapour_plate_profile_detects_change` (fails on purpose),
`vapour_plate_budget`, `vapour_plate_budget_detects_change` (fails on purpose), `vapour_plate_map`,
`vapour_plate_map_budget`, `vapour_plate_chk`, `vapour_plate_restart`, `vapour_plate_restart_same`,
`vapour_plate_restart_budget`, `vapour_plate_restart_flux`, `vapour_plate_restart_flux_budget`,
`vapour_plate_limit`, `vapour_plate_limit_value`, `abort_vapour_ranges`, `abort_vapour_type`, `abort_vapour_none_keys`,
`abort_vapour_no_stage`, `abort_vapour_unsteady`, `abort_vapour_nests`, `abort_vapour_buildings`,
`abort_vapour_hybrid`, `abort_vapour_no_open_face`, `abort_vapour_shadow_no_sun`, `abort_vapour_shadow_inputs`,
`abort_vapour_flux_file_missing`, `abort_vapour_flux_file_range`. The PV row with shaded ground and a transpiring
patch is in `../PV_Array_Flow` (`pv_flow_vapour`).
