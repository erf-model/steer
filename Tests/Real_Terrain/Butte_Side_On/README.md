# Butte_Side_On

## Purpose
Seven sectors of the Big Southern Butte library in `../Library_Validation` (5, 15, 25, 165, 175, 195 and 345
degrees) end "not steady" at the 8000-iteration limit. They are the winds from about north and south, side-on to
the Butte's long axis. This case runs them again on the same 128 m mesh and domain, to separate three causes:
- **the grid hierarchy**: `make_steer_case.py` picks up to three levels by default, so the library started each
  run on a 512 m level (20 by 20 cells);
- **the limiter**: van Leer (the default) against van Albada;
- **the flow itself**: an unsteady RANS run of each sector shows whether the lee settles in physical time.

The Butte rises about 780 m above a flat plain, so in these directions it acts as a bluff body: the lee holds
separation bubbles a few kilometres long.

## Files
| File | Role |
|---|---|
| `butte_side_on.py` | `decks` (the steady or unsteady deck of each sector, with a 20 by 20 probe grid at 3 m), `steady` (verdict and residuals of every steady run), `unsteady` (spread of the 3 m speed in every unsteady run and its time mean against the steady runs of the same sector). Every mean speed is the speed of the mean wind vector, as a steady RANS field gives it; the standard deviation is of the speed. |

The decks come from `../Library_Validation/butte.yaml` through `tools/make_steer_case.py`: 128 m horizontal cells
on a 10.24 km square centred on the summit, 56 geometric layers from 2 m to 3063 m, STF coordinates, a truly
neutral log-law inflow of 8.3 m/s at 3 m, z0 = 0.01 m and the recommended lee setting (`turb.realizability =
0.309`, `turb.nut_relax = 0.5`, length cap 100 m, the near-ground upwind blend below 1947.25 m). `decks` changes
only the number of grid levels, the limiter, the cell size and the iteration limit (2000), and adds the probes.
The unsteady deck drops the near-ground blend, which an unsteady run refuses.

## Data and acknowledgements
The terrain is `test_cases/big_butte.asc` (SRTM 30 m) of windninja-tools (N. Wagenbrenner,
<https://github.com/nwagenbrenner/windninja-tools>), downloaded by the user and turned into `bsb.xyz` by
`../Library_Validation/library_validation.py prepare`. The repository states no licence, so no terrain file is
copied here. Thanks to Natalie Wagenbrenner, Jason Forthofer, Bret Butler and the USDA Forest Service Missoula Fire
Sciences Laboratory for the windninja-tools data, and to NASA and the USGS for SRTM (public domain). The Butte campaign: Butler et al. (2015), *Atmos. Chem. Phys.* 15,
3785; Forthofer et al. (2014), *Int. J. Wildland Fire* 23, 969. No measurements are used in this case.

## How to run
With `WORK` the folder made by `../Library_Validation/library_validation.py prepare` (it holds `butte.yaml` and
`bsb.xyz`) and `B` the STEER build folder:
```bash
python3 <repo>/Tests/Real_Terrain/Butte_Side_On/butte_side_on.py decks WORK --executable B/steer
```
writes `s<DDD>_van_leer_l1` for the seven sectors (no grid sequencing). The other settings of the results:
```bash
python3 <repo>/Tests/Real_Terrain/Butte_Side_On/butte_side_on.py decks WORK --executable B/steer --sectors 15 25 165 345 --levels 2
```
```bash
python3 <repo>/Tests/Real_Terrain/Butte_Side_On/butte_side_on.py decks WORK --executable B/steer --sectors 5 175 --limiter van_albada
```
```bash
python3 <repo>/Tests/Real_Terrain/Butte_Side_On/butte_side_on.py decks WORK --executable B/steer --sectors 175 --limiter van_albada --levels 2
```
```bash
python3 <repo>/Tests/Real_Terrain/Butte_Side_On/butte_side_on.py decks WORK --executable B/steer --sectors 175 --limiter van_albada --levels 3
```
```bash
python3 <repo>/Tests/Real_Terrain/Butte_Side_On/butte_side_on.py decks WORK --executable B/steer --sectors 5 --cell-size 256
```
```bash
python3 <repo>/Tests/Real_Terrain/Butte_Side_On/butte_side_on.py decks WORK --executable B/steer --sectors 5 --cell-size 256 --limiter van_albada
```
```bash
python3 <repo>/Tests/Real_Terrain/Butte_Side_On/butte_side_on.py decks WORK --executable B/steer --sectors 5 --cell-size 64
```
```bash
python3 <repo>/Tests/Real_Terrain/Butte_Side_On/butte_side_on.py decks WORK --executable B/steer --sectors 5 --cell-size 64 --limiter van_albada
```
```bash
python3 <repo>/Tests/Real_Terrain/Butte_Side_On/butte_side_on.py decks WORK --executable B/steer --sectors 5 --cell-size 64 --limiter van_albada --levels 3
```
```bash
python3 <repo>/Tests/Real_Terrain/Butte_Side_On/butte_side_on.py decks WORK --executable B/steer --limiter van_albada --unsteady
```
Run each folder on its own, for example `MPI="mpiexec -n 4" WORK/s015_van_leer_l1/run.sh`; the unsteady runs used
6 ranks. The decks run to 2000 iterations: the stop rule below was applied by watching the log and stopping the run
by hand (`steady` then prints "stopped"). Then:
```bash
python3 <repo>/Tests/Real_Terrain/Butte_Side_On/butte_side_on.py steady WORK
```
```bash
python3 <repo>/Tests/Real_Terrain/Butte_Side_On/butte_side_on.py unsteady WORK
```
An unsteady run stopped part way continues from its last checkpoint: copy `log.txt` and `inputs` aside (`run.sh`
deletes `log.txt`), delete the `init.*` lines of the deck, add `io.restart = chk<N>` and run `run.sh` again in the
same folder. STEER keeps the probe rows up to the checkpoint's time.

## Expected Results
### Rule, set before the runs
A steady run that has r above 1e-3 at iteration 1000 of the 128 m level is stopped there. r is STEER's combined
residual, the largest residual over its reference. The steady verdict needs every scaled residual below 5e-5 and 4
orders below its reference (r <= 1e-4). Two runs went on to 2000 iterations on purpose: sector 5 with van Albada,
to see whether the verdict at 2000 agrees, and sector 175 with two levels.

### Results
Runs of 28 and 29 November 2026 on a laptop (2 to 6 ranks; several runs at once), STEER at commit 425ed7a. The
unsteady run of sector 25 was restarted from its checkpoint at 4200 s after the machine restarted; the restart
repeats the first run's inner residuals step for step. The runs were made with decks that `decks` reproduces apart
from comment lines and the order of the keys, except the two 64 m runs sequenced from 256 m, which had
`steady.max_iterations = 500` and `io.write_checkpoint = 1` by hand (and, in one of them, `steady.cfl_max = 4`).

**Steady runs at 128 m** (r at iteration 1000 of the 128 m level; the smallest and largest r over its iterations
600 to 1000 in brackets):

| Sector | 3 levels, van Leer (the library) | 2 levels | 1 level, van Leer | 1 level, van Albada |
|---|---|---|---|---|
| 5 | not steady after 8000 | | 4.4e-3 (4.3e-3, 1.3e-2) | 3.8e-3 (3.2e-3, 6.9e-3); not steady after 2000 |
| 15 | not steady after 8000 | 5.2e-3 (5.0e-3, 6.0e-2) | 5.8e-3 (2.5e-3, 3.0e-2) | |
| 25 | not steady after 8000 | 1.3e-2 (1.0e-2, 9.6e-2) | 3.4e-2 (5.3e-3, 5.0e-2) | |
| 165 | not steady after 8000 | stopped at iteration 14 | 8.6e-3 (7.6e-3, 9.5e-3) | |
| 175 | not steady after 8000; van Albada: 1.2e-1 (1.2e-1, 1.6e-1) | van Albada: not steady after 2000, r 3.8e-5 | **steady after 1602** | **steady after 1757** |
| 195 | not steady after 8000 | | 4.9e-2 (4.5e-2, 6.6e-2) | |
| 345 | not steady after 8000 | 1.2e-1 (1.1e-1, 2.2e-1) | 4.0e-2 (3.5e-2, 6.1e-2) | |

Empty cells were not run. The 2-level runs of 15, 25 and 345 used van Leer; the 2-level run of 165 was stopped by
hand at iteration 14 and has no result. The 3-level library runs are those of `../Library_Validation`. In the 2-
and 3-level runs the references of r are carried from the coarsest level, so r there is not on the scale of the
1-level columns: at 345 the u residual at iteration 1000 is 0.112 with one level and 0.134 with two, while r reads
4.0e-2 and 1.2e-1.

- **Sector 175 converges with no coarser level.** It reaches the steady verdict with one level (both limiters) and
  r = 3.8e-5 with two levels (one scaled residual, w, 5.9e-5, just above 5e-5, and still falling). With three levels
  and van Albada, r stays between 0.10 and 0.15 from iteration 100 to 1000. This is consistent with the 512 m level
  handing down a lee that the 128 m level does not leave; the prolonged fields were not compared, and each setting
  was run once.
- **The other six do not converge at 128 m with the settings tried.** 5, 15 and 25 swing; 165, 195 and 345 sit
  nearly flat at r = 8e-3 to 5e-2. 165 and 195 were run with one level and van Leer only. Two levels in place of
  three do not help 15, 25 and 345 (the others were not run with two levels).
- **At sectors 5 and 175 the limiter does not change the verdict** (the only sectors tried with both). At 175 the
  two converged fields differ by 0.13 m/s RMS at the probes; at 5 both swing.
- A steady run of sector 5 with van Leer and no near-ground blend was stopped at iteration 210 (r = 7.6e-3).

**Unsteady runs at 128 m** (van Albada, backward Euler, 10 s steps to 6000 s, means from 2000 s, no near-ground
blend; 3 m speed at the 400 probes; a mean speed is the speed of the mean wind vector):

| Sector | Largest std (m/s) | Probes with std > 0.25 m/s | Largest swing, last 1000 s (m/s) | Mean 2000-4000 s minus mean 4000-6000 s, RMS (largest) (m/s) | Steady run against the mean, RMS (m/s); probes > 1 m/s |
|---|---|---|---|---|---|
| 5 | 0.92 | 15 | 2.1 | 0.09 (0.72) | van Albada, mean of the last 500 iterations: 0.09; 0 (last iteration: 0.09; 0) |
| 15 | 1.85 | 21 | 3.7 | 0.37 (3.53) | van Leer, mean of the last 500: 0.14; 1 (last: 0.16; 2) |
| 25 | 2.07 | 45 | 4.2 | 0.65 (4.45) | van Leer, mean of the last 500: 0.39; 18 (last: 0.37; 16) |
| 165 | 0.13 | 0 | 0.05 | 0.01 (0.16) | van Leer, last iteration: 0.16; 2 |
| 175 | 2.17 | 38 | 5.7 | 0.36 (2.31) | van Albada, steady after 1757: 0.24; 5 |
| 195 | 1.05 | 10 | 3.9 | 0.07 (0.72) | van Leer, mean of the last 500: 0.16; 0 (last: 0.32; 13) |
| 345 | 0.60 | 10 | 0.11 | 0.11 (1.05) | van Leer, mean of the last 500: 0.53; 21 (last: 0.55; 23) |

The std of 345 measures the change from 2000 to about 4500 s, not an oscillation. The mean of the last 500 steady
iterations is a mean over pseudo-time, not over time. Four kinds of behaviour; the periods and the places below
were read from plots of the probe series and from the plotfiles, which `butte_side_on.py` does not make:
- **Nearly settles in time (165, 345).** The largest swing of the 3 m speed over 1000 s falls to 0.05 m/s at 165
  (from 4500 s) and to 0.11 m/s at 345 (0.29, 0.18, 0.11 m/s from 4000, 4500 and 5000 s; still falling). Marching
  in time with van Albada and no blend reaches a nearly steady flow; whether the steady iteration with the same
  settings holds it was not tested. At 345 the stalled steady run is 0.53 m/s RMS from it (21 probes off by more
  than 1 m/s), against the 2000-6000 s mean or the state at 6000 s alike.
- **Oscillates about a mean the two halves agree on (5, 195).** The means of the halves differ by 0.09 and
  0.07 m/s RMS. At 5 the largest swing is at (0.26, -2.30) km, on the flat lee floor about 2.3 km south of the
  summit: the speed falls from 5.2 to 1.9 m/s between 2000 and 3800 s, then oscillates with a period of about
  1500 s (two cycles to 6000 s). At 195 the period is about 450 s and the swing still grows at 6000 s (2.3 to
  3.9 m/s over 1000 s). The mean of the last 500 steady iterations is within 0.16 m/s RMS of the unsteady mean,
  with no probe off by more than 1 m/s; at 195 the last steady iteration is 0.32 m/s RMS away.
- **Oscillates, with a converged steady run (175).** The lee of the north slope swings by up to 5.7 m/s with a
  period of about 850 s, although the steady iteration converges. The converged steady field is 0.24 m/s RMS from
  the unsteady mean, with 5 probes off by more than 1 m/s; the mean is not settled at 6000 s (halves 0.36 m/s RMS).
  The steady run has the near-ground blend and the unsteady run does not, so the blend may be what lets the steady
  run converge.
- **Slow change (15, 25).** The wind 2 to 4 km south to south-south-west of the summit holds at 7 to 8 m/s until
  about 3000 to 4000 s, then drops to 2 to 3 m/s and partly recovers. This may be a drift or an oscillation longer
  than 2000 s; 6000 s cannot tell them apart. The halves differ by 0.37 and 0.65 m/s RMS: 6000 s is too short for a
  mean.

The cost: the unsteady runs take 9358 to 20645 inner iterations, against at most 2000 for a steady run.

**Sector 5, other cell sizes.** At 256 m (no sequencing) both limiters nearly converge: r < 1e-4 (5.2e-5 and
6.8e-5 at 2000 iterations) with w still above 5e-5 (7.5e-5 and 1.0e-4). The 256 m field is 0.73 to 0.74 m/s RMS
from the 128 m unsteady mean (33 to 43 probes off by more than 1 m/s) and 0.72 m/s RMS from the 128 m van Albada
steady run; the probes fall in other cells and on other terrain samples at 256 m. At 64 m the runs were stopped at
r = 9e-3 to 1.2e-2 (about 550 iterations, both limiters), and sequenced from 256 m at r = 0.14 (280 iterations;
r = 0.11 at 140 iterations with `steady.cfl_max = 4`, after its 128 m level stopped at
`steady.max_iterations = 500` before the loose stop).

### Limits
- One mesh and one domain (the library's). With H = 779 m, the summit height in the terrain file, the summit
  is 6.6 H from every face; from the edge of ground higher than 0.2 H to the outflow face it is 4.8 H for north
  winds and 3.3 H for south winds. The domain size was not varied here.
- The probes take the value of the cell holding each point (centre 3.0 to 3.1 m above the ground, 64 m in x and y
  from the point at 128 m), not an interpolation; the RMS values compare cell values on the same mesh, except the
  256 m and 64 m runs.
- The unsteady runs are first order in time with 10 s steps; a smaller step was not tried. For a linear
  oscillation, backward Euler at 10 s keeps 78 % of the amplitude per period at 850 s, 64 % at 450 s and 88 % at
  1500 s. The swings are probably larger with a smaller step, and a weak oscillation at 165 or 345 could be damped
  out.
- Each physical step runs to 3 orders below its first residual or to 50 inner iterations (`unsteady.max_inner`).
  50 to 78 of the 600 steps of each run stopped at the 50, all before 2000 s; none in the averaging window.
- All steady runs use the near-ground blend and the unsteady runs do not; the steady runs of 15, 25, 165, 195 and
  345 also use van Leer. The comparison mixes the time mean with these setting changes.

## CTest
None: a steady run takes up to 2000 iterations and an unsteady run 9358 to 20645 inner iterations on the 128 m mesh
(358,400 cells). `butte_side_on.py steady` and `unsteady` read finished runs only.
