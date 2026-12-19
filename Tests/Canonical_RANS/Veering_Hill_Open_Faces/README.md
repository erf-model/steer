# Veering_Hill_Open_Faces

## Purpose
Mass inflow/outflow side faces (`bc.* = mass_inflow_outflow`, docs: Boundary conditions) on a wind that turns with
height, against fixed inflow and outflow faces. With Coriolis the wind near the ground points to the left of the
wind aloft. A side face that runs along the mean wind is then an outflow face near the ground and an inflow face
aloft, or the reverse. A fixed `inflow` or `outflow` face has one role over its whole height; a
`mass_inflow_outflow` face takes the role at each point from the inflow profile.

The case has three parts.

- **Laminar Ekman spiral (closed form).** Flat ground, no turbulence model, a constant viscosity, mass
  inflow/outflow on all four sides. The north-south wind changes sign at z = pi d (and again, below 0.02 m/s, at
  2 pi d and 3 pi d), so the south and north faces are mixed. The run is compared with the closed form at every
  cell. This pins the face to an analytic answer. It does not separate the two face types: on flat ground the flow
  is the same everywhere, and a fixed face that carries the closed form is exact too. The run also starts from the
  closed form (`steady.stage = simplec` needs a first guess), so it tests that the faces keep that state.
- **Round hill, neutral column (the wind near the ground is 17 degrees left of the geostrophic wind).** A 200 m
  hill with a 500 m half-width in a 5120 m box. The geostrophic wind is 8 degrees clockwise from x, so the wind
  leaves the north face below about 600 m and enters it above, and the reverse on the south face. Mass
  inflow/outflow on all four sides (`inputs_veering_hill_mio`) and fixed faces (`inputs_veering_hill_io`: west and
  north inflow, east and south outflow) are compared with a periodic run three times wider
  (`inputs_veering_hill_periodic`), which has no open face. The periodic run is a reference that favours neither
  face type. It is not the flow over an isolated hill: the hill's wake re-enters the box (Expected Results).
- **Round hill, a column that turns 32 degrees (`strong_turning.py`).** The same hill with z0 = 0.5 m, a 20 m
  cap on the length scale and the geostrophic wind 16 degrees clockwise from x. Both face types on the 5120 m box
  and on a 20480 m box. A periodic run with this column did not converge (Expected Results), so the reference is
  the 20480 m mass inflow/outflow run; the 20480 m fixed-face run agrees with it in the centre.

## Files
| File | Role |
|---|---|
| `inputs_ekman_laminar_mio` | The laminar Ekman deck: 16 x 16 x 64 cells of 200 m x 200 m x 50 m, nu = 5 m2/s, f = 1e-4 1/s, G = 10 m/s along x, a no-slip ground, mass inflow/outflow on all four sides. Reads `ekman_spiral.txt` from the run folder. |
| `check_ekman_spiral.py` | `table` writes `ekman_spiral.txt` (the closed form every 2.5 m); `check` compares a run with the closed form (standard library only). |
| `inputs_veering_hill_mio` | The hill with mass inflow/outflow on all four sides: 64 x 64 x 32 cells of 80 m x 80 m x 50 m. |
| `inputs_veering_hill_io` | The same deck with fixed faces: west and north `inflow`, east and south `outflow`. |
| `inputs_veering_hill_periodic` | The periodic reference: 192 x 192 x 32 of the same cells. |
| `reference_periodic.csv` | u and v of the periodic run at 50, 100 and 300 m above the ground, every fourth cell of the central 5120 m (768 points), written by `compare_veering_hill.py table`. |
| `compare_veering_hill.py` | `table` writes the reference table; `check` compares a run with it against limits (the CTest); `compare` prints the differences of runs from a reference run over every cell of the central 5120 m. |
| `strong_turning.py` | Runs the four runs of the 32-degree column and prints their comparison. Not a CTest. |

## Data and acknowledgements
No external data. The laminar Ekman spiral is the classical closed-form solution (V. W. Ekman, "On the influence
of the earth's rotation on ocean-currents", Arkiv för Matematik, Astronomi och Fysik 2 (11), 1905). The plotfile
reader is ERF's (`extern_erf/`, BSD 3-clause with the LBNL clause, `extern_erf/LICENSE.md`); thanks to the ERF
developers. Nothing has to be downloaded.

## How to run
```bash
ctest --test-dir <build> -R "^rt_(ekman_mio|veering_hill)"
```
By hand, from an empty run folder (two ranks each; the periodic run takes about 20 minutes, the others under a
minute):
```bash
mkdir -p ekman mio io periodic
python3 <case>/check_ekman_spiral.py table ekman/ekman_spiral.txt
(cd ekman && mpiexec -n 2 <build>/steer <case>/inputs_ekman_laminar_mio > run.log)
python3 <case>/check_ekman_spiral.py check ekman --log ekman/run.log

(cd mio && mpiexec -n 2 <build>/steer <case>/inputs_veering_hill_mio > run.log)
(cd io && mpiexec -n 2 <build>/steer <case>/inputs_veering_hill_io > run.log)
(cd periodic && mpiexec -n 2 <build>/steer <case>/inputs_veering_hill_periodic > run.log)
python3 <case>/compare_veering_hill.py compare periodic mio io
python3 <case>/compare_veering_hill.py table periodic <case>/reference_periodic.csv   # rewrites the stored table

python3 <case>/strong_turning.py <build>/steer strong            # about 25 minutes
```
`<case>` is the absolute path of `Tests/Canonical_RANS/Veering_Hill_Open_Faces` and `<build>` that of the build
folder. Other settings need a copy of the deck (a key in the
deck cannot be given again on the command line).

## Expected Results

### Laminar Ekman spiral
- Steady after 130 iterations.
- Largest difference from the closed form: u 0.062 m/s, v 0.059 m/s (0.6 % of G).
  - The v difference is the vertical discretisation: a one-dimensional finite-volume solution on the same 50 m
    layers differs from the closed form by 0.056 m/s at the first cell centre, and the run's largest value is
    there.
  - The u difference is three times the one-dimensional value (0.021 m/s). It lies at 125 m in a stripe
    downstream of the south face's low-level inflow and is largest next to the east face; columns fed from the
    west face are within 0.002 m/s. The faces hold the closed form while the interior holds the discrete
    solution.
  - In the central 4 x 4 columns: 0.017 and 0.051 m/s.
- v changes sign between the cell centres at 975 and 1025 m (pi d = 993.5 m).
- Below 2 pi d = 1987 m the inflow is on 52 % of the south face and 50 % of the north face.

### Round hill, neutral column
All three runs reach the steady verdict (mass inflow/outflow 94 iterations, fixed faces 88, periodic 957). The
north face of both open runs is inflow on 63 % of its area and on 0 % of it below 500 m.

Differences from the periodic run over the central 5120 m, every cell:

| Height above the ground | Faces | Speed rms (m/s) | Speed max (m/s) | Direction rms (deg) | Direction max (deg) |
|---|---|---|---|---|---|
| 50 m | **mass inflow/outflow** | **0.163** | 0.607 | **0.96** | **5.38** |
| 50 m | fixed | 0.177 | 0.456 | 1.91 | 13.15 |
| 100 m | **mass inflow/outflow** | **0.165** | 0.618 | **0.79** | **4.15** |
| 100 m | fixed | 0.187 | 0.541 | 1.46 | 10.13 |
| 300 m | mass inflow/outflow | 0.139 | 0.484 | 0.77 | 4.88 |
| 300 m | fixed | 0.158 | 0.573 | 0.66 | 3.78 |

- **Direction.** At 50 and 100 m the mass inflow/outflow run has half the direction difference of the fixed
  faces, and still does with 480, 960 or 1280 m next to each face left out (50 m: 0.57 against 0.93, 0.35 against
  0.58, 0.25 against 0.48 degrees). The fixed-face difference is next to the south face, where the low-level wind
  enters through an outflow face (4.9 degrees rms in the southmost 640 m at 50 m). The mass inflow/outflow run has
  a smaller one next to the north face (2.3 degrees rms in the northmost 640 m).
- **Where fixed faces are lower.** At 300 m over every cell the fixed faces have the lower direction difference
  (0.66 against 0.77 degrees); with 480 m next to each face left out the order reverses (0.49 against 0.31). The
  largest speed difference at 50 and 100 m is higher with mass inflow/outflow (0.61 against 0.46 m/s, at the
  north-east corner cell).
- **Speed.** The two face types are equal within 0.02 m/s rms. The speed difference from the periodic run is
  common to both and is not a measure of the faces. The hilltop speed at 50 m is 9.67 m/s in both 5120 m runs,
  9.53 m/s on a 10240 m box (scratch runs, not in this folder) and 9.39 m/s in the periodic run. About half of the
  difference is the box width (the hill and the 1600 m top block about 3 % of the 5120 m box). The other half is
  the periodic run itself: its wake re-enters the box, and the flow 2 km upstream of the summit is 0.1 to 0.16 m/s
  slower than the column. Off the wake line the periodic run is the column to 0.01 m/s. On the 10240 m box the
  speed rms is 0.075 m/s for both face types (direction rms 0.20 degrees with mass inflow/outflow, 0.39 with
  fixed faces).
- **Corners.** Both face types leave a slower patch at the downstream corners: about -0.5 m/s at the east edge of
  the 5120 m runs.
- **At the table's 768 points** (the CTest): mass inflow/outflow 0.152 m/s, 0.80 and 4.55 degrees; fixed faces
  0.175 m/s, 1.47 and 11.75 degrees. The limits are 0.25 m/s, 1.1 and 7 degrees.

### Round hill, a column that turns 32 degrees
| Run | Verdict |
|---|---|
| **mass inflow/outflow, 5120 m** | **steady after 97 iterations** |
| fixed faces, 5120 m | steady after 95 iterations |
| **mass inflow/outflow, 20480 m** | **steady after 180 iterations** |
| fixed faces, 20480 m | steady after 760 iterations (the CFL falls to 0.3 near iteration 280 and recovers) |

The two 20480 m runs agree over the central 5120 m to 0.013 m/s and 0.38 degrees rms at 50 m. Differences of the
5120 m runs from the 20480 m mass inflow/outflow run:

| Height above the ground | Faces | Speed rms (m/s) | Direction rms (deg) | Direction max (deg) | Largest 480 m strip mean (m/s) |
|---|---|---|---|---|---|
| 50 m | **mass inflow/outflow** | **0.137** | **1.11** | **6.09** | north -0.17 |
| 50 m | fixed | 0.232 | 2.88 | 16.89 | south -0.44 |
| 100 m | **mass inflow/outflow** | **0.154** | **0.72** | **3.53** | north -0.20 |
| 100 m | fixed | 0.304 | 2.03 | 12.78 | south -0.61 |
| 300 m | **mass inflow/outflow** | **0.096** | **0.67** | 4.68 | north -0.17 |
| 300 m | fixed | 0.216 | 0.85 | 4.75 | south -0.46 |

Limits of this part:
- The reference is a run with open faces of one of the two types, not a periodic run. Its independence rests on
  the agreement of the two 20480 m runs in the centre. A periodic run of this column on the 15360 m box
  was not steady after 4000 iterations with the default sweep and with the z-line sweep of Neutral_Hill_3D (the
  CFL falls below 0.1 and the residual rises). The cause was not looked into.
- Fixed faces reach the steady verdict in every run of this case. The case shows a lower error and fewer
  iterations with mass inflow/outflow, not a failure of fixed faces.

## CTest
| Test | Label | What it checks |
|---|---|---|
| `rt_veering_hill_clean` | regression, smoke | Clears the run folders of the tests below and writes `ekman_spiral.txt`. |
| `rt_ekman_mio_run` | regression, smoke | The laminar Ekman deck on two ranks reaches the steady verdict. |
| `rt_ekman_mio_closed_form` | regression, smoke | u and v within 0.1 m/s of the closed form at every cell, the sign change of v between the cell centres around pi d, the south and north faces 30 to 70 % inflow below 2 pi d. |
| `rt_veering_hill_mio_run` | regression | `inputs_veering_hill_mio` on two ranks reaches the steady verdict. |
| `rt_veering_hill_mio_reference` | regression | Against `reference_periodic.csv`: speed rms within 0.25 m/s, direction rms within 1.1 degrees, largest direction difference within 7 degrees; the north face's inflow share below 500 m at most 50 % and over the full height 20 to 80 %; the table must hold its 768 points. |

Two ranks each; about 15 s per run. Registered in double-precision builds only (the limits were not measured in
single precision). The speed limit does not separate the face types (fixed faces pass it); the two direction
limits do. Mutants are listed in `docs/testing.rst`.
