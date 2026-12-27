# Slope_Wind

## Purpose
Slope winds driven by the sun (`slope_wind` in the case description, `docs/case_setup.rst`; `init.slope_wind_file`,
`docs/initial_conditions.rst`) end to end: the case tool computes the layer, `run.sh` runs STEER, and the layer joins the
fast wind (no solve) and the checkpoint of a solved run.

## Files
| File | Role |
|---|---|
| `ridge.yaml` | A ridge along y, 200 m high, with straight sides of slope 0.25 (64 x 32 x 24 cells of 50 m), a wind of 2 m/s from the west, at 23:00 on 15 July at 40 degrees north. The solve stops after 20 iterations: the check needs a checkpoint, not a steady wind. |
| `check_slope_wind.py` | Writes `ridge.asc`, makes and runs four cases of `ridge.yaml` (solved at night; fast at night, at 09:00 and without a slope wind) and checks them. |
| `inputs_slope_wind_file` | 16 x 8 x 8 cells over a small hill, no solve: the deck of the tests of the file, the record in the checkpoint and the refusals. |
| `inputs_nest_parent` | A patch whose parent holds a slope wind: STEER stops. |

## Data and acknowledgements
No external data. The ridge is a formula. The method is that of WindNinja's diurnal model, a work of the U.S. government in
the public domain; thanks to its authors at the Missoula Fire Sciences Laboratory.

## How to run
```bash
ctest --test-dir <build> -R slope_wind
```
By hand, from an empty directory:
```bash
python3 <repo>/Tests/Infrastructure/Slope_Wind/check_slope_wind.py --steer <build>/steer --mpi "mpiexec -n 2"
```

## Expected Results
- By night the wind blows down both sides, the mirror image of each other. 325 m from the crest the slope above is found
  in 4 steps of 75 m: 75 m.
- By day it blows up both sides, 1.41 times as fast on the side that faces the morning sun. Its speed there is the closed form
  `(Qh g D / (0.4 rho cp T))^(1/3)` to 0.5 % (measured: 7e-5).
- What the layer adds to the solved wind is what it adds to the first guess, to 1e-3 of the largest change (measured: 1.7e-5; the
  solve stops early and keeps a small divergence, which the adjustment removes too). `theta` and `tke` stay.
- The first cell on the slope holds the layer's velocity times the share of the cell the layer fills, within -30 % and +10 %
  (measured: 0.98 to 0.99; short hills keep less, `docs/case_setup.rst`), and its `w` follows the ground.
- `slope_wind_file_first_guess` logs the layer of `slope.bin`; `slope_wind_file_copy` copies its checkpoint; both
  checkpoints refuse a second slope wind (`abort_slope_wind_file_twice_*`), a solve (`abort_slope_wind_file_then_solve`) and a
  patch (`abort_slope_wind_file_nest_parent`).

These checks hold the formulas and the numerics. They do not compare with measurements.

## CTest
`rt_slope_wind`, `slope_wind_file_make`, `slope_wind_file_first_guess`, `slope_wind_file_copy`,
`abort_slope_wind_file_twice_a`, `abort_slope_wind_file_twice_b`, `abort_slope_wind_file_then_solve`,
`abort_slope_wind_file_nest_parent`, `abort_slope_wind_file_shape`,
`abort_slope_wind_file_no_wind`, `abort_slope_wind_file_solve`, `abort_slope_wind_file_column_inflow`.
