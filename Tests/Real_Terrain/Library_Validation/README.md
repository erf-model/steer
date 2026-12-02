# Library_Validation

## Purpose
Wind libraries (`tools/make_steer_case.py` sweeps, `tools/make_steer_library.py`, `tools/steer_library/`) for three
measured sites: Askervein, Bolund and Big Southern Butte. Each library has 36 sectors, 10 degrees wide, centred
on 5, 15, ..., 355 degrees. Each case also has a direct run at every measured direction, on the same mesh. The
case checks two things:
- **Blend check.** The library blended at a measured direction against the run made at that direction.
- **Ensemble check.** The ensemble over a spread of directions and speeds about each measured case, against the
  masts: the share of measurements inside the ensemble's range.
It also records the iterations per sector and per library (cost record).

The sectors are centred on 5, 15, ... degrees so that the measured directions fall between sectors: 210 (Askervein),
270 and 90 (Bolund cases 1 and 4) are midway, where the blend is furthest from both sectors; 239 (Bolund case 3)
is 4 degrees and 222 (the Butte) 3 degrees from a sector.

## Files
| File | Role |
|---|---|
| `askervein.yaml` | Askervein: 6 km square, 46.9 m cells (half the `WindNinja2019` deck's resolution), 48 layers from 1 m to 850 m; z0 = 0.03 m; 8.9 m/s at 10 m; 36 sectors and 210 degrees; at most 6000 iterations. |
| `bolund.yaml` | Bolund: 600 m square, 3.125 m cells (the `WindNinja2019` decks' spacing), 48 layers from 0.5 m to 120 m; z0 = 0.01 m; 10.9 m/s at 5 m (cases 3 and 4 are scaled to their measured 8.7 and 7.6 m/s); 36 sectors and 270, 239 and 90 degrees; at most 6000 iterations. |
| `butte.yaml` | Big Southern Butte: 10.24 km square on the summit, 128 m horizontal cells (as `Sites_128m`), 56 geometric layers from 2 m to 3063 m (`Sites_128m` uses a levels file), STF coordinates; z0 = 0.01 m; 8.3 m/s at 3 m; 36 sectors and 222 degrees; at most 8000 iterations. |
| `library_validation.py` | `prepare` (terrain files and masts), `blend` (blend check), `ensemble` (ensemble check), `cost` (cost record). |

All runs are truly neutral, driven by a log-law inflow turned to each direction (`wind.drive = inflow_only`), in
the recommended setting of `make_steer_case.py` (`model.lee_setting = recommended`: `turb.realizability = 0.309`,
`turb.nut_relax = 0.5`, the near-ground upwind blend at 2.5 terrain heights, length cap 100 m). Every run stops at
STEER's steady verdict.

## Data and acknowledgements
Downloaded by the user (not in the repository), as for `Tests/Real_Terrain/WindNinja2019`:
- **windninja-tools** (N. Wagenbrenner, <https://github.com/nwagenbrenner/windninja-tools>):
  `data/observed_data/points.asc` (the Askervein masts), `data/bolund/Bolund_Measurements.zip` and
  `data/bolund/bolund_hill_extended.tif` (the Bolund masts and 0.25 m terrain), `test_cases/big_butte.asc` (the
  Butte, SRTM 30 m). The repository states no licence, so none of its files is copied here.

In the repository:
- `extern_erf/askervein.txt`, the Askervein terrain, copied from ERF (<https://github.com/erf-model/ERF>, BSD
  licence; source and SHA in `extern_erf/EXTRACTED.md`). Heights are stored with y fastest, as ERF and STEER read
  them; `prepare` checks that the summit of the written `askervein.xyz` lies within 100 m of the hill-top mast HT.
- `Tests/Real_Terrain/WindNinja2019/bsb_obs_1700.csv`: the Big Southern Butte surface wind data of N. Wagenbrenner
  (`bsb.sqlite`, Zenodo, doi:10.5281/zenodo.8226638, CC BY 4.0), 10-min means at 17:00 local on 18 July 2010.
- `Tests/Real_Terrain/WindNinja2019/bsb_transects_fig14.csv`, read by `prepare` through `windninja2019.py`:
  digitized from Wagenbrenner et al. (2019), *Atmosphere* 10, 672 (CC BY 4.0).

Thanks to Natalie Wagenbrenner, Jason Forthofer, Bret Butler and the USDA Forest Service Missoula Fire Sciences
Laboratory for the windninja-tools data and the Butte measurements; to DTU Wind Energy (Andreas Bechmann, Jakob Berg
and colleagues) for the Bolund measurements and case description; to P. A. Taylor and H. W. Teunissen for the
Askervein data, and to the ERF developers for the Askervein terrain file. Field campaigns: Askervein (Taylor and
Teunissen 1987, *Boundary-Layer Meteorol.* 39, 15), Bolund (Berg et al. 2011, *Boundary-Layer Meteorol.* 141, 219;
Bechmann et al. 2011, *Boundary-Layer Meteorol.* 141, 245), Big Southern Butte (Butler et al. 2015, *Atmos. Chem.
Phys.* 15, 3785; Forthofer et al. 2014, *Int. J. Wildland Fire* 23, 969).

`prepare` pads `bolund.xyz` with water (z = 0.75 m, the case description's water level) from |y| = 210 m, where the
terrain file ends, to 330 m, so that a square domain fits. Bolund stands in the fjord there.

## How to run
From any folder, with `WORK` the absolute path of a new folder for the runs:
```bash
python3 <repo>/Tests/Real_Terrain/Library_Validation/library_validation.py prepare <windninja-tools> WORK
```
```bash
cd WORK && for y in askervein bolund butte; do python3 <repo>/tools/make_steer_case.py $y.yaml --strict --set run.executable=<build>/steer; done
```
Then run each case's sweep, one at a time. `run.sh` skips a direction that reached the steady verdict; a sector that
ended "not steady" runs again (the seven Butte sectors below take about 25 minutes each on 4 ranks).
```bash
./askervein_library/run.sh
```
Build each library from the 36 sectors only (not the direct runs), at the masts' height:
```bash
python3 <repo>/tools/make_steer_library.py build askervein_library --heights 10 --directions $(seq 5 10 355)
```
```bash
python3 <repo>/tools/make_steer_library.py build bolund_library --heights 5 --directions $(seq 5 10 355)
```
```bash
python3 <repo>/tools/make_steer_library.py build butte_library --heights 3 --directions $(seq 5 10 355)
```
`blend` and `ensemble` refuse a library that holds other sectors (a direct run in it would make the blend at that
direction the run itself). Then:
```bash
python3 <repo>/Tests/Real_Terrain/Library_Validation/library_validation.py blend WORK
```
```bash
python3 <repo>/Tests/Real_Terrain/Library_Validation/library_validation.py ensemble WORK --out WORK
```
```bash
python3 <repo>/Tests/Real_Terrain/Library_Validation/library_validation.py cost WORK
```

## Expected Results
### Targets, set before the runs
- **Blend check.** Both fields are scaled so that the speed at an upstream point (1800 m, 180 m and 3000 m from the
  domain centre towards the wind, for Askervein, Bolund and the Butte) equals the case's inflow speed. Pass: the
  RMS of the speed difference, blend minus direct run, is at most 2 % of the inflow speed at the masts and at most
  2 % over the interior columns (4 columns next to each lateral face left out). The largest difference and the
  counts of columns with |ΔS| above 0.25, 0.5 and 1 m/s are reported, not checked. The mast speeds are the speed
  field interpolated to each mast, in both checks.
- **Ensemble check.** Members: the measured direction −15 to +15 degrees in steps of 5, each at 0.9, 1.0 and 1.1 times
  the inflow speed (scaled at the upstream point of the member's own direction), equal weights. Reported, not
  checked: at each mast the range (lowest to highest member speed), the share of measured speeds inside it, with
  the direction spread alone and with direction and speed, and the RMS error of the central member.
- **Cost record.** Iterations per sector (minimum, median, largest) and for each library, on 4 ranks. The count is
  the verdict line's iterations over the run; the cheaper coarse grid-sequencing levels are inside it.

### Results
Runs of 28 November 2026, 4 ranks on a laptop, STEER at commit 5ad2244 (no solver change in this case). The
Askervein sweep was run again the same day after the terrain order was corrected; each corrected sector b took
the same iterations as sector 90 − b of the first sweep, which had the hill mirrored about y = x.

**Sectors.** All 36 sectors of Askervein and Bolund reach the steady verdict. At the Butte, 29 of 36 do. The seven
others (5, 15, 25, 345, 165, 175 and 195 degrees) end "not steady" at the 8000-iteration limit. The library marks
them `converged: false` and refuses a direction that needs one of them. The measured case (222 degrees) and its
ensemble (207 to 237 degrees) use converged sectors only.

**Blend check** (blend minus direct run, % of the inflow speed):

| Site | Case | Masts | Mast RMS | Mast max | Field RMS | Field max | Columns \|ΔS\| > 0.25 / 0.5 / 1 m/s | Verdict |
|---|---|---|---|---|---|---|---|---|
| Askervein | 210 | 40 | 0.09 | 0.33 | 0.39 | 2.98 | 19 / 0 / 0 of 14400 | pass |
| Bolund | 270 | 4 | 0.55 | 1.05 | 0.57 | 3.16 | 320 / 0 / 0 of 33856 | pass |
| Bolund | 239 | 5 | 0.08 | 0.13 | 1.09 | 9.52 | 1242 / 279 / 0 of 33856 | pass |
| Bolund | 90 | 4 | 1.92 | 3.84 | 2.61 | 28.95 | 1344 / 929 / 414 of 33856 | fail (field) |
| Butte | 222 | 37 | 6.72 | 19.69 | 5.23 | 34.11 | 902 / 601 / 266 of 5184 | fail |

Three masts of the Butte data lie outside the 10.24 km domain and are left out.

- **Bolund 90.** Wind from the east crosses the hill towards its near-vertical escarpment. The differences sit
  behind the hill, where the blend of the sectors 85 and 95 differs from the direct run by up to 29 % of the inflow
  speed; the mast RMS (1.92 %) is inside the target. Bolund is a small, sharp-edged island hill (12 m high, with a
  near-vertical escarpment) on 3 m cells, not landscape-scale terrain; the case is a hard test of the blend, kept
  as a fail.
- **Butte 222.** The three runs involved (215, 222 and 225 degrees) are all steady. The differences lie in the lee,
  north-east of the summit. Against the direct run at 222 the 3 m wind differs by 1.15 m/s RMS over the interior
  for sector 215, 0.50 m/s for sector 225 alone (3 degrees away) and 0.43 m/s for the blend. At the masts sector 225
  alone (6.30 %) is closer than the blend. The lee at 3 m does not vary smoothly between the sectors: the columns
  with reversed flow number 200, 261, 205, 248, 250, 188 and 253 at 195, 205, 215, 222, 225, 235 and 245 degrees.
  In 283 of the 601 columns with |ΔS| > 0.5 m/s the direct run lies outside the range of sectors 215 and 225, so no
  blend weight reaches it (the best leaves 0.39 m/s). The runs on disk do not tell whether the lee changes on a
  scale finer than 10 degrees or neighbouring runs settle in different separation states; a run at 220 degrees, or
  215 restarted from the 225 solution, would.
- **The Butte upstream point.** The point 3000 m upwind, set before the runs, lies in the Butte's upwind slowdown
  (3 m speed 6.5 m/s there, 7.9 m/s at 4500 m), so the Butte fields are scaled by 1.27 and the point sits where the
  speed changes quickly with position. The percentages of the Butte row include that factor.

**Ensemble check** (share of the measured speeds inside the ensemble's range):

| Site | Case | Masts | Central RMS (m/s) | Inside, speed only | Inside, direction only | Inside, direction and speed | Mean width, direction only / direction and speed (m/s) |
|---|---|---|---|---|---|---|---|
| Askervein | 210 | 40 | 0.76 | 90 % | 32 % | 95 % | 0.75 / 2.92 |
| Bolund | 270 | 4 | 1.20 | 75 % | 0 % | 75 % | 0.65 / 2.64 |
| Bolund | 239 | 5 | 0.65 | 60 % | 40 % | 80 % | 0.90 / 2.44 |
| Bolund | 90 | 4 | 1.16 | 75 % | 25 % | 75 % | 0.73 / 2.01 |
| Butte | 222 | 37 | 3.14 | 16 % | 35 % | 54 % | 2.79 / 4.29 |

"Speed only" is the band 0.9 to 1.1 times the central member. The spreads (±15 degrees, ±10 %) and the equal
weights are chosen, not derived from measured variability: the share inside the range is not a calibrated
probability. The Butte data are 10-minute means at 17:00 local on 18 July, a summer afternoon; the stability is
not known and likely not neutral, so the Butte central RMS includes any stability effect.

**Cost record** (iterations per sector):

| Site | Sectors | Min | Median | Max | Total |
|---|---|---|---|---|---|
| Askervein | 36 | 161 | 172 | 271 | 6948 |
| Bolund | 36 | 376 | 494 | 995 | 19991 |
| Butte | 36 | 1274 | 1971 | 8000 | 114547 |

`cost` also prints the wall time from each run's log. It is not a timing here: the laptop ran other work and slept
for part of the Bolund sweep.

### The seven Butte sectors that do not converge
The seven sectors are the winds from about north and south, side-on to the Butte's long axis (113 degrees, about
1.4 times its width, from the outline at a quarter of the hill's height). Every Butte run prints mesh warnings:
the ground steps by up to 112 first layers between neighbouring columns (above the 64 tested in
`Tests/Canonical_RANS/Rampart_2D`), the STF smoothing stops at 46 of 56 levels, the lowest first-cell centre is
0.76 m above the ground, and the largest ground slope is 47.5 degrees.

None of the seven comes near the steady verdict (r < 1e-4). Over the last 4000 iterations, sectors 5, 15 and 25
swing with periods of 74 to 134 iterations (median r 0.013 to 0.030); sectors 165, 175, 195 and 345 sit nearly flat
at r = 0.03 to 0.15 with no clear period. No probes were recorded for those four, so their mechanism is not shown.

Probes at the cells 10 to 20 m above the ground (the 15-degree case on the hybrid mesh, iterations 6000 to 8000)
show one mechanism: the edge of the lee recirculation moves back and forth with a period of about 90 iterations.
The wind speed swings by up to 4.7 m/s, by more than 1 m/s over about 1.8 km by 2.6 km south-west of the summit,
and by more than 0.01 m/s at 44 % of the probes, down to the outflow face (0.6 m/s there). Of the probes with
reversed flow, 144 stay reversed and 20 switch. A run on the terrain-following mesh with the same probes showed the
same switching; its probe file was not kept.

None of the following, tried on the 15-degree case, converged:

| Setting | Result |
|---|---|
| First cell 4 m (`mesh.dz0 = 4`; ground step 58 first layers) | not steady after 8000 iterations; also at 5 and 25 degrees |
| `steady.cfl_max = 8`, first cell 2 m | still swinging at 6140 iterations (stopped) |
| `steady.cfl_max = 8`, first cell 4 m | not steady after 8000 iterations (r flat at 0.063) |
| Terrain flattened over 680 m at the four domain faces | not steady after 8000 iterations; same swing |
| Hybrid mesh (`terrain.hybrid_half_width = 256`; ground step 38) | not steady after 8000 iterations (r down to 1.05e-3); lee swing up to 4.7 m/s |

The swing reaches the outflow face, but flattening the faces did not change it, and bringing the ground step
below 64 (first cell 4 m, hybrid mesh) did not either. These seven directions are a limit of the library at this
mesh; for six of them a setting that converges is not yet found (see below).

`../Butte_Side_On` runs the seven again with one, two or three grid levels, with van Albada in place of van Leer
for some, and as unsteady runs. Sector 175 reaches the steady verdict with no grid sequencing; the other six do
not converge with the settings tried. In time, sectors 165 and 345 nearly settle, 5 and 195 oscillate about a mean
that the two halves of the run agree on (the swing of 195 still grows), 175 oscillates, and 15 and 25 change
slowly over thousands of seconds.

### Limits
- The runs are truly neutral and driven by a log-law inflow. Scaling a sector by the speed then holds apart from
  molecular viscosity, the damping layers' rates (fixed in 1/s) and the wall law's 0.1 m/s minimum wind
  (`docs/case_setup.rst`). Where more than one steady state exists, the scaled field is still a solution, but a run
  at another speed may not land on it.
- Stratified flows are not in the library: mountain waves, downslope windstorms, flows under a capping inversion
  (Froude-number dependence) and thermally driven slope flows at low wind. Their pattern depends on the speed and
  the stability, not on the direction alone.
- A geostrophic drive would turn the wind with height (the Ekman spiral). The turning changes weakly with speed,
  and the boundary-layer depth in proportion to it, so a library of that kind holds only at the speed it was run at
  (`tools/steer_library/query.py`).
- Bolund uses one z0 (0.01 m) over water and land, not the map of the case description (water 0.0003 m, land
  0.015 m, as in `Tests/Real_Terrain/WindNinja2019`).
- At Askervein two physical masts appear twice in the data (A0 and B0 at HT, AA0 and B405 at CP), so they count
  twice in the mast RMS and in the shares inside the ensemble range.
- The Butte masts are at 3 m on a 2 m first layer: in most columns the 3 m value is interpolated linearly between
  the wall-law cell (centre 0.8 to 1.2 m) and the second cell (2.3 to 3.8 m), which reads a log profile about 3 %
  low where the cells are compressed.
- The blend is linear between sectors 10 degrees apart. Where the lee changes between sectors (Bolund 90, the
  Butte at 3 m) the blend misses it. The blend is of the wind vector, renormalised at the reference point only: in
  a recirculation where the two sectors' winds differ by more than 90 degrees (142 Butte lee columns between 215
  and 225) the blended speed can be lower than both (more than 0.25 m/s lower in 102 columns).

## CTest
None: the sweeps take hours on a laptop. `library_validation.py` reads finished runs only.
