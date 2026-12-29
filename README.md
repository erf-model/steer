# STEER

[![CI](https://github.com/erf-model/steer/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/erf-model/steer/actions/workflows/ci.yml)
[![Docs](https://github.com/erf-model/steer/actions/workflows/docs.yml/badge.svg?branch=main)](https://github.com/erf-model/steer/actions/workflows/docs.yml)

**STEER** (Steady Terrain-following and Embedded RANS) computes steady wind fields over complex terrain. It is a
steady Reynolds-averaged Navier–Stokes (RANS) solver for the atmospheric boundary layer, built on
[AMReX](https://github.com/AMReX-Codes/amrex), and one code base builds for CPUs and GPUs (CUDA, HIP, SYCL).
The same code also runs unsteady RANS, for flows that have no steady state.

Documentation of the STEER theory and implementation is available [here](https://erf-model.github.io/steer/)
(also as one [PDF](https://erf-model.github.io/steer/steer.pdf)).

## What it does

- **Two answers from one input file.** A mass-consistent wind in seconds (stop after the initializer), or the
  converged steady RANS solution in minutes.
- **Steady solver.** SIMPLEC pressure–velocity coupling with implicit vertical line relaxation (line LU-SGS),
  local pseudo-time stepping with switched-evolution relaxation, and grid sequencing over coarser horizontal
  levels. An optional Jacobian-free Newton–Krylov stage (`steady.stage = simplec_newton`) finishes to tight
  tolerances.
- **Unsteady solver.** `steady.stage = unsteady` marches physical time in backward-Euler (BDF1) steps by dual
  time stepping: each step is converged by the same SIMPLEC pseudo-time iteration. It keeps running means and
  variances, writes probe time series, and restarts from a steady or an unsteady checkpoint.
- **Physics.** The Axell–Liungman k–L turbulence closure (or laminar flow), a Monin–Obukhov surface layer,
  buoyancy, Coriolis, and inflow from a log law or a measured profile.
- **Forest canopies and buildings.** Canopy drag, turbulence and heat from a leaf-area-density field. Buildings
  from a height map by immersed forcing with a wall law, and the force on them.
- **Nests.** Finer meshes (refinement 2 2 1) inside the domain, named in the same input file by their corners.
  One-way by default; four two-way options feed the nests back to the outer domain.
- **Terrain.** A terrain-following mesh from an elevation file (`x y z` points or ERF's grid format), with
  stretched vertical layers for thin near-ground cells. The pressure equation uses a terrain-aware multigrid
  solver that handles high cell aspect ratios. An immersed ground on a flat mesh
  (`terrain.representation = immersed_forcing`) is described in the documentation.
- **A clear definition of steady.** Residuals must fall by a set number of orders and the monitored quantities
  must settle; the run says why it stopped. Restarts continue bit for bit on the same ranks and box layout.

STEER reuses components of [ERF](https://github.com/erf-model/ERF) (the k–L closure, the terrain-following mesh and
Poisson operator, the surface layer), and its initializer builds on
[FastWindTerrain](https://github.com/hgopalan/FastWindTerrain). It was called ablsteady before October 2026 and GUST
until December 2026 (repository `erf-model/gust-abl`). Version 1.0.0 is the first release named STEER; "GUST
v1.0.0" in the documentation and tests means the last release under the old name (October 2026).

## Quick start

```bash
git clone --recursive https://github.com/erf-model/steer.git
cd steer
cmake -S . -B build-rel -DCMAKE_BUILD_TYPE=Release
cmake --build build-rel -j 8
ctest --test-dir build-rel -L unit --output-on-failure
mpirun -n 2 build-rel/steer Tests/Infrastructure/Smoke_Restart/inputs_smoke
```

[Getting started](https://erf-model.github.io/steer/getting_started.html) takes you to a first picture of the wind. The
[walkthroughs](https://erf-model.github.io/steer/walkthroughs/index.html) have one worked example per capability:
complex terrain, solar panels, HRRR and other weather models, forests, buildings, nests, wind libraries, stable air,
unsteady flow and immersed terrain.

## Case set-up tools

Python scripts in [`tools/`](tools/) set up and check a case without editing decks by hand
(`pip install numpy pyyaml`; the window also needs `PySide6`, and `matplotlib` for its plots):

| Script | What it does |
|---|---|
| `make_steer_case.py case.yaml` | writes a case folder (decks, terrain, `run.sh`) from one short YAML description |
| `make_hrrr_case.py --lat .. --lon .. --valid .. --out DIR --run` | sets up, runs and compares a 125 m patch inside one HRRR forecast hour ([walkthrough](https://erf-model.github.io/steer/walkthroughs/weather_model.html)) |
| `make_hrrr_hours.py --lat .. --lon .. --first .. --hours N --out DIR --run` | the same for several hours, with a table of the hours: first a mass-consistent wind for every hour, then the steady solves, which replace it where they converge ([walkthrough](https://erf-model.github.io/steer/walkthroughs/weather_model.html#several-hours)) |
| `make_steer_library.py build CASE_DIR` | turns a sweep's finished runs into a wind library; `query` blends it for any direction and speed and writes ASCII grids, GeoTIFF, JSON, a shapefile or a KMZ, with u, v and turbulence grids on request; `atm` writes a FARSITE/FlamMap atmosphere file; `fit` finds the direction and speed closest to weather stations; `forecast` does so for each forecast hour of HRRR, RAP, NAM, GFS, NBM or your own WRF files |
| `make_forecast_runs.py write CASE.yaml --model .. --hours ..` | sets up one run for each forecast hour, started from the model's 10 m wind over the domain; `collect` brings each run closest to the model's wind with one factor and writes one FARSITE/FlamMap atmosphere file of them |
| `make_station_run.py write CASE.yaml --stations stations.csv` | starts one run from the winds of weather stations; `match` changes the speed and direction of the driving wind, one solve at a time, until the run is closest to them |
| `check_steer_inputs.py inputs` | checks a deck: unknown keys, ranges, settings that do not go together |
| `fetch_terrain.py case.yaml` | downloads SRTM-based elevation tiles (AWS Terrain Tiles) for the case's domain |
| `steer_gui.py` | the STEER window: your projects, a site by name or coordinates with its terrain and land cover downloaded, a wind, a quick estimate or the full solution, and the wind on a map with GIS and Google Earth exports |

```bash
python3 tools/steer_gui.py
```

The [case set-up page](https://erf-model.github.io/steer/case_setup.html) describes the YAML keys, the window
and the terrain data and its acknowledgements.

`tools/steer_plot.py` draws slices that follow the terrain, vertical slices and line plots of a plotfile with numpy
and matplotlib, from the command line, a Jupyter notebook or a marimo notebook
([plotting page](https://erf-model.github.io/steer/plotting.html)):

```bash
python3 tools/steer_plot.py xy RUN --var speed --height 80 -o speed_80m.png
```

## Platforms

| Platform | Status in CI |
|---|---|
| Linux CPU (GCC and Clang Release, GCC Debug nightly; MPI) | built, unit and smoke tests run |
| Windows CPU (MSVC, serial) | built, unit and smoke tests run; an unsigned test installer (`docs/packaging.rst`) |
| Single precision (Linux) | compiled |
| NVIDIA CUDA sm_90 (Linux, Windows) | compiled |
| AMD HIP gfx90a (Linux) | compiled |
| Intel SYCL (Linux) | compiled |

Hosted CI runners have no GPUs, so the GPU builds are compiled but not yet run (see the
[CI page](https://erf-model.github.io/steer/ci.html)).

## Performance

Seconds per iteration on a Kestrel CPU node (104 Intel Xeon Sapphire Rapids cores) and on a Kestrel GPU node
(4 × NVIDIA H100), the 3-D hill on power-of-2 meshes (STEER 12a81339f). The analysis, the minimum cells per rank
and per GPU and the full tables are in the [scaling page](https://erf-model.github.io/steer/scaling.html) of
the documentation.

![CPU seconds per iteration](docs/figures/scaling/cpu_seconds_per_iter.png)

![GPU seconds per iteration](docs/figures/scaling/gpu_seconds_per_iter.png)

## Documentation

The full documentation is at <https://erf-model.github.io/steer/>: building and running, every input with its
range, the governing equations, discretization and solution algorithm (steady and unsteady), canopies, buildings
and nests, test cases and results. The sources are
in [`docs/`](docs/), and the same pages as one PDF at <https://erf-model.github.io/steer/steer.pdf>. To
build them locally:

```bash
python3 -m pip install -r docs/requirements.txt
make -C docs html     # output in docs/_build/html
```

## Contributing

Issues and pull requests are welcome. The development rules (tests, input checks, review) are in
[`docs/development.rst`](docs/development.rst).

## Licence

BSD 3-Clause ([`LICENSE`](LICENSE)), copyright © 2026 Alliance for Energy Innovation, LLC. Parts of this code were
generated with artificial intelligence; see [`DISCLAIMER.md`](DISCLAIMER.md). Code copied from ERF keeps ERF's
licence; see [`docs/extraction.rst`](docs/extraction.rst).
