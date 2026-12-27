# Immersed_Open_Faces

## Purpose
Flat ground immersed in a flat mesh (`terrain.representation = immersed_forcing`,
[docs](../../../docs/immersed_terrain.rst)) between an inflow face and an outflow face, against the same flow on a
body-fitted mesh. On flat ground the log-law inflow is the solution, so the run should carry it to the outflow
face unchanged, whatever fraction F of its layer the ground fills.

The channel is 2560 m long and 1000 m high above the ground, neutral (uniform θ, no gravity), with z0 = 0.1 m,
`bc.xlo = inflow` (`bc.inflow_profile = log_law`, u* = 0.35 m/s), `bc.xhi = outflow`, periodic in y and a slip
top. The body-fitted mesh has 64 x 4 x 64 cells with layers of 15.625 m. The immersed mesh has the same layers and
three more below the ground: the ground lies in the third layer, at solid fraction F of it.

Three parts of the code are exercised that the periodic cases (`../Immersed_Column`, `../Immersed_Ridge_2D`) do
not reach:

- the inflow face: solid faces carry no flow, and the profile's height is measured from the immersed ground (a
  point in the cut layer takes the centroid of its open part);
- the outflow face and the mass balance between the two faces;
- the pressure solve with solid cells at open faces.

## Files
| File | Role |
|---|---|
| `inputs_body_fitted_flat` | The body-fitted channel. |
| `inputs_immersed_flat` | The immersed channel. `terrain.flat_height` is set by the scripts. |
| `sweep_flat.py` | Runs the body-fitted deck and the immersed deck at each F, and compares the outflow columns. With `--limits` it is the test. |
| `sweep_band.py` | The same on layers with a fine band, the ground placed in a coarse layer, in the transition, in the band and at its top. Not a CTest. |

## Data and acknowledgements
None: the case is analytic.

## How to run
```bash
ctest --test-dir <build> -R "^rt_immersed_open_faces"
```
By hand:
```bash
python3 sweep_flat.py <build>/steer <folder> [--limits DU DK] [--fresh] [key=value ...] [F ...]
python3 sweep_band.py <build>/steer <folder> [key=value ...]
```
`key=value` arguments replace or add deck keys in every run (each run folder holds its deck as `deck`; `key=` with no value removes a key);
`terrain.*` keys go to the immersed runs only. With no F the sweep is 0 to 0.9 in steps of 0.1, 0.99 and 1. A run already in the folder is read, not repeated,
unless `--fresh` is given.

## Expected Results
Every run reaches the steady verdict, and the mass flux through the outflow face equals that through the inflow
face to the printed precision (the test's limit is 1e-6 of the flux). `du` and `dk` are the largest differences of
u and of k from the body-fitted outflow column at equal height above the ground, in percent of the body-fitted
value. The body-fitted column is interpolated in ln(z + z0), u as its ratio to the log law, which is exact between
two layers for a logarithmic profile. `cut` is the cut cell's speed over the log law at its centroid.

Default settings (`turb.shear_stencil = log_law`, `turb.face_mean = logarithmic`, `terrain.small_volfrac = 0.005`;
the body-fitted deck names the first two, whose body-fitted defaults differ). The body-fitted run takes 122 iterations:

| F | iterations | du (%) | dk (%) |
|---|---|---|---|
| 0 | 122 | 0.10 | 0.67 |
| 0.1 | 122 | 0.12 | 1.37 |
| 0.3 | 124 | 0.09 | 1.07 |
| 0.5 | 126 | 0.12 | 0.77 |
| 0.7 | 126 | 0.19 | 0.90 |
| 0.9 | 123 | 0.29 | 1.29 |
| 0.99 | 124 | 0.38 | 1.79 |
| 1 | 122 | 0.01 | 0.02 |

At F = 0.99 the cut cell is 0.16 m thick and its speed is 0.81 of the log law's (0.92 to 0.94 at the other F).

With `terrain.small_volfrac = 0.1`, the default of a hybrid mesh (`rt_immersed_open_faces_merged`). F = 0.89 is the
thinnest cut cell that 0.1 leaves open:

| F | iterations | du (%) | dk (%) |
|---|---|---|---|
| 0.5 | 126 | 0.12 | 0.77 |
| 0.89 | 123 | 0.29 | 1.27 |
| 0.95 (merged into the ground) | 121 | 0.04 | 0.71 |

With the earlier defaults (`turb.shear_stencil = central`, the arithmetic mean, which an immersed ground now refuses)
the differences were up to 1.6 % and 5.0 % for F up to 0.9, and 4.0 % and 22 % at 0.99.

The wall stress on a face is the mean of the rates of its two cells. On the outflow face the outer cell is a ghost
cell, which takes the edge column's rate. With a rate of 0 there the face has half its stress, the cut cell speeds
up, air sinks towards it and the last columns differ: 0.79 % and 4.39 % at F = 0.89.

`sweep_band.py` with the default settings, F = 0 to 0.9 in steps of 0.1, 0.99 and 1; the body-fitted runs take 118 to
124 iterations:

| Ground in | Layer (m) | Iterations, F ≤ 0.9 | du (%), F ≤ 0.9 | dk (%), F ≤ 0.9 | At F = 0.99: iterations, du, dk |
|---|---|---|---|---|---|
| uniform layers | 15.6 | 122 to 128 | up to 0.31 | up to 1.4 | 124, 0.40, 1.8 |
| a coarse layer below the band | 16 | 124 to 152 | up to 0.33 | up to 1.4 | 140, 0.43, 2.0 |
| the transition to the band | 12 | 122 to 137 | up to 0.33 | up to 1.9 | 131, 0.36, 1.3 |
| the band | 4 | 119 to 121 | up to 0.14 | up to 0.25 | 142, 0.18, 0.30 |
| the band's last layer | 4 | 118 to 120 | up to 0.22 | up to 0.38 | 145, 0.27, 0.23 |

The flux through the two faces is equal in all runs. With the arithmetic mean the differences reached 3.3 % and 22 %
for F up to 0.9, and 7.3 % and 39 % at 0.99.

Open-face options with `terrain.small_volfrac = 0.1`, each against the body-fitted channel with the same option (the option CTests):

| Option | Body-fitted iterations | F = 0.5: iterations, du, dk (%) | F = 0.95: iterations, du, dk (%) |
|---|---|---|---|
| sponge, 320 m, 0.05 | 120 | 120, 0.13, 1.21 | 120, 0.04, 1.85 |
| power-law inflow | 125 | 132, 0.24, 2.01 | 125, 0.05, 0.72 |
| side walls moving at 8 m/s | 153 | 153, 2.27, 13.2 | 153, 0.40, 4.72 |
| Rayleigh damping above 700 m, absolute height | 121 | 125, 0.14, 0.72 | 121, 0.04, 0.73 |

The side walls move faster than the wind near the ground, and the column compared is the one beside a wall. Its
profile is not logarithmic, which the logarithmic mean assumes: with the arithmetic mean the same column gives 1.3 %
and 8.9 % with `log_law`, and 1.5 % and 14.6 % with `central` (the earlier defaults).

With the side walls the columns differ across the channel; the script takes the fluxes as means over y, and they
agree to round-off. Under the sponge the solid cells stay at rest (|u| = 0). `bc.outflow_transport =
from_velocity` gave du = 6.9 % at F = 0.5 (the cut cell at 0.71 of the log law and w up to 0.19 m/s in the
outflow column) and is refused with an immersed ground.

## CTest
| Name | Label | What it checks |
|---|---|---|
| `rt_immersed_open_faces` | regression | F = 0, 0.5, 0.9, 0.99 and 1 with the default settings, on one rank: the steady verdict, flux out = flux in within 1e-6, du < 0.6 %, dk < 2.5 %. |
| `rt_immersed_open_faces_merged` | regression | F = 0.5, 0.89 and 0.95 with `terrain.small_volfrac = 0.1`; same checks with du < 0.5 %, dk < 2 %. |
| `rt_immersed_open_faces_sponge` | regression | F = 0.5 and 0.95, `terrain.small_volfrac = 0.1` with `bc.sponge_width = 320`, `bc.sponge_strength = 0.05`; same checks. |
| `rt_immersed_open_faces_power_law` | regression | F = 0.5 and 0.95, `terrain.small_volfrac = 0.1` with `bc.inflow_profile = power_law` (8 m/s at 10 m, alpha 0.143); same checks. |
| `rt_immersed_open_faces_wall_velocity` | regression | F = 0.5 and 0.95, `terrain.small_volfrac = 0.1` with no-slip side walls moving at 8 m/s; same checks with du < 3 %, dk < 15 %. |
| `rt_immersed_open_faces_rayleigh_absolute` | regression | F = 0.5 and 0.95, `terrain.small_volfrac = 0.1` with `bc.rayleigh_zdamp = 700` on u, v, w and k at the absolute height; same checks. |

The option tests stop at 1000 iterations (`steady.max_iterations`); every run takes 120 to 153.

Mutant: with the call that sets solid inflow faces to zero removed (`Source/Sequencing.cpp`, `set_solid_faces`),
`rt_immersed_open_faces_merged` fails: at F = 0.95 the run has no steady verdict in 1000 iterations and the outflow
flux differs from the inflow flux by 7.6e-5 of it. The same change fails the four option tests at F = 0.95: no steady verdict in
1000 iterations, and a flux difference of 7.6e-5 (1.5e-4 with the power-law inflow).

Mutant: with the wall law's rate filled by periodic images alone (`Source/BuildingForcing.cpp`, `update`), so 0 in the
ghost column outside the outflow face, `rt_immersed_open_faces_merged` fails at F = 0.89 (du 0.79 %, dk 4.39 %).
