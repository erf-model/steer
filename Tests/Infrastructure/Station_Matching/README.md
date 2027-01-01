# Station_Matching

## Purpose
Runs started from weather stations and matched to them (`tools/make_station_run.py`, `tools/steer_library/station_runs.py`).
The stations' winds come from a run of a known driving wind, so the wind that the matching has to find is known. One
station, `lee`, is held out: it enters neither the start nor the matching. The method is described in `docs/case_setup.rst`,
"A run from weather stations".

## Files
| File | Role |
|---|---|
| `station_matching.yaml` | A Gaussian hill (150 m high, 300 m wide) off the centre of a 2.4 km domain, 75 m cells, neutral log law over z0 = 0.03 m. |
| `check_station_matching.py` | Writes `hill.asc`, makes the known run, reads the winds at four stations from its plotfile with its own interpolation, writes and matches the runs and checks them. |

## Data and acknowledgements
No downloaded data. The hill grid is written by `check_station_matching.py` from a formula.

## How to run
```bash
ctest --test-dir <build> -R "^rt_station_matching_"
```
By hand, from an empty directory, with `one`, `fast`, `spread` or `uniform`:
```bash
python3 <repo>/Tests/Infrastructure/Station_Matching/check_station_matching.py one --steer <build>/steer --mpi "mpiexec -n 2"
```

## Expected Results
Double precision; the printed values are the same on 1, 2 and 4 ranks. Single precision is not measured.

| Part | Check | Measured | Limit |
|---|---|---|---|
| `one` | runs; speed; direction | 2; 0.07 %; 0.09 degrees | 4; 0.5 %; 0.5 degrees |
| `one` | rms misfit; held-out misfit, over 8 m/s | 0.20 %; 0.13 % | 1 % |
| `fast` (no solve) | runs; speed; direction | 2; 0.38 %; 0.28 degrees | 4; 0.5 %; 0.5 degrees |
| `fast` | rms misfit; held-out misfit, over 8 m/s | 0.69 %; 0.61 % | 1 % |
| `one`, `fast` | held-out misfit over that of the start | 0.9 %; 3.3 % | 10 % |
| `spread` | runs; factor; turn | 3; 0.04 %; 0.00 degrees | 4; 1 %; 0.5 degrees |
| `spread` | held-out misfit over 8 m/s | 0.02 % | 1 % |
| `uniform` | the spread start against the run of one wind, over 8 m/s | 0.08 % | 1 % |

The matching stops when the next driving wind is within 0.5 % and 0.5 degrees of a run already made, which is where the
limits come from.

## CTest
`rt_station_matching_one`, `rt_station_matching_fast`, `rt_station_matching_spread`, `rt_station_matching_uniform` (label
`regression`, 2 processors; not on Windows, where `run.sh` cannot run). They and `steer_station_runs_selftest` are
registered only when the configure's Python has PyYAML and numpy.
