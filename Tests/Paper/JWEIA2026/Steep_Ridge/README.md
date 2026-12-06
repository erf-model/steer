# Steep_Ridge

## Purpose
Not in the paper. The smooth ridge of the paper (Ishihara and Zhou 2025, `../../../Real_Terrain/IshiharaZhou`)
made steeper: the same shape z = h cos²(π (x − 800)/200) for |x − 800| ≤ 100 m, with h = 78.6 m for a steepest
slope of 51°; the paper's ridge (h = 40 m) has 32°. This is the ridge of erf-model/ERF#5507 (h = 80 m there), on
which the first-cell flow of ERF's anelastic terrain-fitted solver grew without bound. The fix of the terrain
Poisson operator that followed (erf-model/ERF#5509 and #5523, AMReX-Codes/amrex#6335 and #6339) is in STEER through
erf-model/steer#3 and #4. These runs check that STEER reaches a steady state on this slope on its
terrain-following mesh, without the sensor, with it and with the limit only.

There are no measurements for this slope: the case tests convergence and reports the lee bubble, not accuracy.

## Files
| File | Role |
|---|---|
| `steep_ridge.py` | `prepare OUTDIR` writes `ridge51.xyz` on the grid of the paper's `ridge.xyz`; `check PLOTFILE` prints the reversed-flow extent on the line 5 m above the local ground (100 m before to 1500 m behind the crest), the lowest u on that line and the largest \|u\| in the field. |

The runs use the paper's smooth-ridge deck (`inputs_iz_smooth`: 600 × 8 × 64 cells, 4 m, 0.5 m first layer, slip
ceiling at 896 m) with the terrain file replaced and H_b = 2.5 h = 196.5 m. They are group X of `../paper_runs.py`,
which is not in its default groups.

## Data and acknowledgements
The inflow is the smooth approach flow of Ishihara, T., Zhou, T. (2025), "Wind tunnel measurement dataset of
turbulent flow over two-dimensional ridges and three-dimensional hills with smooth and rough surfaces", *Data in
Brief* 63, 112260, doi:10.1016/j.dib.2025.112260 (CC BY 4.0), written by
`../../../Real_Terrain/IshiharaZhou/ishihara_zhou.py prepare` from the downloaded spreadsheets (not in the
repository). The ridge shape is theirs, scaled in height. We thank Takeshi Ishihara and Tong Zhou for publishing the
wind-tunnel data openly.

## How to run
```bash
python3 Tests/Paper/JWEIA2026/paper_runs.py prepare --out RUNS --wntools ~/windninja-tools --iz-data IZDIR --rushil-data RUSHILDIR
python3 Tests/Paper/JWEIA2026/paper_runs.py run X --steer build-rel/steer --out RUNS
```
`prepare` writes `RUNS/steep/ridge51.xyz`; `run X` runs the three cases (`X_nosensor_ridge51`,
`X_sensor_ridge51`, `X_caponly_ridge51`) and prints the `check` line of each.

## Expected Results
On `main` after erf-model/steer#4 (8 ranks, 2026-12-06):

| Run | Iterations | Reversed flow 5 m above the ground | Lowest u on the line | Largest \|u\| |
|---|---|---|---|---|
| Without sensor | 2780 | 38 to 242 m behind the crest | −1.93 m/s | 8.21 m/s |
| **With sensor** | **944** | **22 to 596 m** | −2.10 m/s | 6.67 m/s |
| Limit only | 953 | 22 to 606 m | −2.09 m/s | 6.69 m/s |

All three converge. With the sensor the bubble reaches 7.6 ridge heights behind the crest; on the paper's 32°
ridge it reaches 4.3 (42 to 170 m).

A 75° ridge of the same shape (h = 237.6 m) was also tried and did not reach a steady state on this mesh: without
the sensor the residual was still falling at 4000 iterations (r 6.3e-4), and with the sensor or the limit only the
coarsest sequencing level (16 m cells, about 12 cells across the ridge) diverged. It is not in the driver.

## CTest
None: the three runs take about 6 minutes on 8 ranks.
