# Sites_128m

## Purpose
Four real terrains on one mesh recipe, each with a different inflow option of STEER:

| Folder | Site | Inflow | Domain | Relief on the 128 m mesh | Steepest slope (128 m) |
|---|---|---|---|---|---|
| `BigSouthernButte_LogLaw` | Big Southern Butte, Idaho (43.396 N, 113.022 W) | log law (`bc.inflow_profile = log_law`) through xlo | 80 x 80 cells, 10.24 km | 771 m | 46° |
| `AltamontPass_PowerLaw` | Altamont Pass, California (37.740 N, 121.660 W) | power law (`power_law`) through xlo | 64 x 64 cells, 8.19 km | 423 m | 28° |
| `Perdigao_TargetWind` | Perdigão, Portugal (39.713 N, 7.737 W) | a target wind of 10 m/s at 100 m from the south-west (the velocity points 45° from x): STEER's column finds the geostrophic wind that gives it (`init.column_target_u`, `_v`, `_height`) and writes a table, which enters through xlo and ylo (`abl.drive = geostrophic_inflow`); the 3-D first guess is the column on one roughness under the map (`init.column_z0`) | 96 x 96 cells, 12.29 km | 434 m | 38° |
| `Flatirons_InflowFile` | The Flatirons, Colorado (39.925 N, 105.285 W) | a table (`file`) through xlo and ylo: STEER's column for a geostrophic wind, kept in balance by Coriolis (`abl.drive = geostrophic_inflow`) | 64 x 64 cells, 8.19 km | 1037 m | 55° |

The mesh is the same for all four:
- 128 m x 128 m cells, terrain-following with the smoothed coordinate surfaces aloft (`terrain.smoothing = 1`, STF,
  the default). Without smoothing (BTF, as in the `WindNinja2019` Butte deck) the Butte stalls on the 128 m level
  at a relative residual near 8e-2;
- 56 layers (`zlevels_128m.txt`): 10 layers of 2 m, then layers that grow by 1.15 until they reach 128 m, then
  128 m layers to 3063 m;
- grid sequencing (`mesh.hierarchy_levels = 3`, `steady.sequencing = 1`): the run starts on 512 m and 256 m levels
  and finishes on the 128 m level.

The solver settings are those of the converged `WindNinja2019` Butte deck: SIMPLEC with LU-SGS
(`steady.zline_sweeps = 2`), `steady.cfl_max = 16`, `simplec.w_vnn_cap = 16` for the thin first cells (aspect ratio 64)
and `turb.max_geom_lscale = 100`.

Each case uses the roughness map of its site (`bc.surface_z0_file`) and the recommended setting of
`docs/turbulence_model.rst`: `turb.realizability = 0.309`, `turb.nut_relax = 0.5` and the blend towards
first-order upwind below 2.5 terrain heights. The flow is truly neutral: 300 K, no buoyancy. Only the two
geostrophic cases have Coriolis.

Each case also has a hybrid-mesh deck (`inputs_*_hybrid`, `terrain.representation = hybrid`,
`docs/immersed_terrain.rst`): the mesh follows the terrain's lower envelope (`terrain.hybrid_half_width = 256 m`)
and the ground is immersed in it, with its cut cells on the form 7 wall law. The hybrid decks keep the inflow, the
faces, the roughness map and the solver settings of their terrain-following deck, and differ in:
- one level (no grid sequencing);
- the closure defaults of an immersed ground (`docs/immersed_terrain.rst`, Default settings): `turb.shear_stencil =
  log_law`, which the decks also name, `turb.face_mean = logarithmic` and `terrain.small_volfrac = 0.1`;
- Perdigão starts from the inflow profile (`init.first_guess = profile`): the column first guess is refused on an
  immersed ground;
- the levels: Butte, Perdigão and the Flatirons use `zlevels_128m.txt` with `terrain.flat_height = 2` (the first
  layer); Altamont uses `zlevels_128m_hybrid.txt` (127 layers: 88 of 4 m to 352 m, then the same stretch) with
  `terrain.flat_height = 4`. Each converges on its own levels only (Expected Results).

The decks do not name their files. The terrain, the roughness map, the levels and, for the Flatirons and Perdigão, the
inflow table are given on the command line, as in the other terrain CTests.

## Files
| File | Role |
|---|---|
| `zlevels_128m.txt` | The 57 level heights of the four terrain-following decks and of the Butte, Perdigão and Flatirons hybrid decks (`mesh.zlevels_file`). |
| `zlevels_128m_hybrid.txt` | The 128 level heights of the Altamont hybrid deck: 4 m layers to 352 m, above the largest gap of the four sites at the default width. |
| `prepare_sites.py` | Writes `terrain.xyz`, `terrain.sources.txt` and `roughness.xyz` of each site (needs numpy, PyYAML, rasterio and network access). |
| `<case>/inputs_*` | The terrain-following deck of each case. |
| `<case>/inputs_*_hybrid` | The hybrid-mesh deck of each case. |
| `<case>/terrain.xyz` | `x y z` points (m) at the spacing of the tiles (about 45 to 49 m) over the domain and 256 m beyond it. UTM zone of the site centre, origin at the centre, heights above the lowest point kept. Perdigão has a flat border at the mean level (768 m flat, 1536 m slope), so its inflow faces are flat like the column of its table. |
| `<case>/terrain.sources.txt` | The data sources of the terrain tiles, as the download recorded them. |
| `<case>/roughness.xyz` | `x y z0` points (m) every 64 m, two per 128 m cell (below). |
| `Flatirons_InflowFile/inputs_flatirons_column` | The flat, doubly periodic column run that writes `flatirons_inflow.txt`. |
| `Flatirons_InflowFile/flatirons_inflow.txt` | The inflow table (`z u v theta k`). |
| `Perdigao_TargetWind/inputs_perdigao_column` | The flat, doubly periodic column run with the target wind that writes `perdigao_inflow.txt`. |
| `Perdigao_TargetWind/perdigao_inflow.txt` | The inflow table (`z u v theta k`). |
| `check_column_table.py` | Compares a table that a column run just wrote with the committed one (`--committed`). |

### Roughness maps
`prepare_sites.py` reads the ESA WorldCover 2021 land cover (10 m pixels). It gives each class a roughness length,
using the class of the updated Davenport classification (Wieringa 1992) that the cover describes. Trees, built-up
land, water and bare ground take the values of the ESA CCI table in `tools/steer_case/roughness.py`. The 10 m values
are then averaged in ln z0 over 64 m squares.

| WorldCover class | z0 (m) |
|---|---|
| 10 tree cover | 1.0 |
| 20 shrubland | 0.25 |
| 30 grassland | 0.03 |
| 40 cropland | 0.1 |
| 50 built-up | 0.8 |
| 60 bare or sparse vegetation | 0.005 |
| 70 snow and ice | 0.001 |
| 80 permanent water | 1e-4 |
| 90 herbaceous wetland | 0.2 |
| 95 mangroves | 1.0 |
| 100 moss and lichen | 0.03 |

The inflow roughness of each case is a geometric mean of the map near its inflow faces. `python3 prepare_sites.py --faces` prints the means from the committed files (no network). The Butte, Altamont and the Flatirons use the points of the first 128 m cell inside xlo. Perdigão uses the points within 64 m on either side of xlo and ylo (0.398 m; the first cell inside gives 0.417 m). The Flatirons table enters through xlo and ylo, but its z0 is that of xlo alone (ylo gives 0.206 m, both faces 0.286 m).

| Case | z0 range of the map (m) | Geometric mean (m) | Inflow z0 (m) |
|---|---|---|---|
| Butte | 0.005–1 | 0.032 | 0.0301 (xlo) |
| Altamont | 1e-4–1 | 0.033 | 0.0591 (xlo) |
| Perdigão | 1e-4–1 | 0.519 | 0.398 (xlo and ylo) |
| Flatirons | 1e-4–1 | 0.243 | 0.404 (xlo) |

## Data and acknowledgements
- **Terrain:** the Terrain Tiles on the AWS Open Data Registry (https://registry.opendata.aws/terrain-tiles/),
  made by Mapzen and Tilezen (joerd), accessed 2026-11-23. The three US sites are from the United States 3DEP
  (formerly NED) and SRTM data, courtesy of the U.S. Geological Survey. Perdigão is from the EU-DEM layers,
  produced using Copernicus data and information funded by the European Union. `terrain.sources.txt` in each
  folder lists every source the tiles merge (https://github.com/tilezen/joerd/blob/master/docs/attribution.md).
  Thanks to the USGS, the Copernicus programme, and Mapzen, Tilezen and AWS for the tiles.
- **Land cover:** ESA WorldCover 10 m 2021 v200. D. Zanaga, R. Van De Kerchove, D. Daems, W. De Keersmaecker,
  C. Brockmann, G. Kirches, J. Wevers, O. Cartus, M. Santoro, S. Fritz, M. Lesiv, M. Herold, N.-E. Tsendbazar,
  P. Xu, F. Ramoino and O. Arino (2022), doi:10.5281/zenodo.7254221, licence CC BY 4.0. Read from the
  cloud-optimized GeoTIFFs on the AWS Open Data Registry (https://registry.opendata.aws/esa-worldcover-vito/).
  Thanks to ESA and the WorldCover consortium.
- **Roughness classes:** J. Wieringa (1992), "Updating the Davenport roughness classification", J. Wind Eng. Ind.
  Aerodyn. 41, 357–368, doi:10.1016/0167-6105(92)90434-C.

The repository holds the derived point files: terrain heights at the spacing of the tiles and 64 m roughness lengths, about 6 MB. Both
licences allow this with attribution. Nothing has to be downloaded to run the cases. `prepare_sites.py` downloads
the sources again to remake the files.

## How to run
From a case folder, for example the Butte:
```bash
mpirun -np 4 <build>/steer inputs_butte_log_law terrain.file=terrain.xyz bc.surface_z0_file=roughness.xyz mesh.zlevels_file=../zlevels_128m.txt
```
The Flatirons and Perdigão cases read their committed tables (each case README shows how to remake the table in
another folder, so the committed file is not overwritten):
```bash
mpirun -np 4 <build>/steer inputs_flatirons_inflow_file terrain.file=terrain.xyz bc.surface_z0_file=roughness.xyz bc.inflow_file=flatirons_inflow.txt mesh.zlevels_file=../zlevels_128m.txt
```
```bash
mpirun -np 4 <build>/steer inputs_perdigao_target_wind terrain.file=terrain.xyz bc.surface_z0_file=roughness.xyz bc.inflow_file=perdigao_inflow.txt mesh.zlevels_file=../zlevels_128m.txt
```
A hybrid deck runs the same way with its own levels file, for example:
```bash
mpirun -np 4 <build>/steer inputs_butte_log_law_hybrid terrain.file=terrain.xyz bc.surface_z0_file=roughness.xyz mesh.zlevels_file=../zlevels_128m.txt
```
```bash
mpirun -np 4 <build>/steer inputs_altamont_power_law_hybrid terrain.file=terrain.xyz bc.surface_z0_file=roughness.xyz mesh.zlevels_file=../zlevels_128m_hybrid.txt
```
Remake the point files (network access):
```bash
python3 prepare_sites.py
```

## Expected Results
Runs on 2 MPI ranks (Apple M-series, Release build), 2026-11-23; the nightly tests use 4 ranks, where the counts
can differ slightly. Each run stops when the relative residual r is
below 1e-4 and every scaled residual is below 5e-5 (`steady.residual_tol`) and 4 orders below its reference. On all
four the last residual to reach its floor is w.

| Case | Inflow | 512 m level | 256 m level | 128 m level | Total | Final r | Final w-res |
|---|---|---|---|---|---|---|---|
| Altamont | power law | 46 | 56 | 515 | **617** | 4.2e-5 | 4.98e-5 |
| Butte | log law | 209 | 130 | 5772 | **6111** | 4.6e-5 | 5.00e-5 |
| Perdigão | target wind | 69 | 200 | 3984 | **4253** | 5.5e-5 | 5.00e-5 |
| Flatirons | inflow table | 258 | 388 | 6629 | **7275** | 8.8e-5 | 5.00e-5 |

The coarse levels stop at 2 orders (the loose stop of grid sequencing). Two set-ups did not reach a steady state
and are not committed:
- the Butte with BTF coordinates (`terrain.smoothing = 0`): r near 8e-2 on the 128 m level after 2150
  iterations. Nearly all of each residual sat in the first 20 m on slopes of 15° or more; with STF those residuals
  are 140 to 60 000 times smaller;
- Perdigão doubly periodic with a geostrophic wind of 10 m/s along x: on the 256 m level r stayed between 0.07
  and 0.2 for 1000 iterations, and on the 128 m level near 0.15. The ridges' wake came back through the periodic
  faces. Most of the residual sat in the first 20 m on steep upper flanks, not in the valley air. With open faces
  (the committed deck) the 256 m level stops after 200 iterations.

Choosing the column first guess (`init.first_guess = column`, `init.column_z0`) for Perdigão instead of the
profile first guess (`init.first_guess = profile`) gives the same iterations (4253), since both start from the
same table.

### Hybrid mesh
The hybrid decks on 2 ranks, same machine and stop, one level (the nightly CTests run on 4 ranks, where the
iteration counts can differ). On all four the last residual to reach its floor is k.

| Case | Levels | Iterations | Final r | Final k-res | Terrain-following iterations |
|---|---|---|---|---|---|
| Altamont | `zlevels_128m_hybrid.txt` | **358** | 7.0e-6 | 4.96e-5 | 617 |
| Butte | `zlevels_128m.txt` | **333** | 6.5e-7 | 4.92e-5 | 6111 |
| Perdigão | `zlevels_128m.txt` | **205** | 8.4e-6 | 4.99e-5 | 4253 |
| Flatirons | `zlevels_128m.txt` | **217** | 5.7e-6 | 4.93e-5 | 7275 |

The hybrid runs of this table have the present defaults (2026-12-26); the terrain-following totals are those of the first
table (2026-11-23). The level choices and the `zjacobi`
runs below are from 2026-11-23, with `turb.face_mean = arithmetic`, and were not repeated.

`terrain.lee_turn = 0.25` keeps all four from a steady state (`docs/immersed_terrain.rst`, Lee turn): r stayed near 0.4
at Altamont after 350 iterations, between 0.2 and 0.4 on the Butte after 120 and near 0.2 on the Flatirons after 190,
where the runs were stopped; Perdigão stopped in the pressure solve. The option is off by default.

The levels were chosen per site from these runs:
- `zlevels_128m_hybrid.txt` follows the advice of `docs/immersed_terrain.rst` (uniform layers to above the largest
  gap). Altamont converges on it. The Butte had r = 2.4e-4 after 1850 iterations, Perdigão stalled near 5e-3
  after 500, and the Flatirons swung between 0.04 and 3 (also with `steady.cfl_max = 4`). On the Flatirons half of
  the yhi outflow face's fluid cells drew air in, at up to 14 m/s;
- `zlevels_128m.txt` (2 m layers to 20 m, then stretched): the Butte, Perdigão and the Flatirons converge;
  Altamont diverged within 7 iterations.

With `steady.sweep = zjacobi` (the sweep immersed grounds needed before), the four hybrid decks on
`zlevels_128m_hybrid.txt` were stopped before the steady verdict: Altamont r = 0.13 after 350 iterations, the Butte
0.17 after 260, Perdigão 0.17 after 150 and the Flatirons 0.017 after 440. Only Altamont is a like-for-like
comparison with the LU-SGS runs above (359 iterations on the same levels).

**Recommendation: keep the terrain-following decks on these sites.** The hybrid runs need fewer iterations, but their
wind near the ground differs from the terrain-following one by 9 to 40 % (rms at 10 m, above the partly solid cells). These sites have no
measurements here, so the comparison does not show which run is right; on `Immersed_Terrain_Cases/inputs_butte_222_*`,
a similar mesh with measurements, the terrain-following run is closer. The runs of 2026-12-27 (4 ranks, both with
`turb.face_mean = logarithmic`, which the terrain-following decks do not set) are compared column by column at equal
height above the ground, without the four cells next to each side face:

| Case | Mean difference at 10 m | 40 m | 200 m | 1000 m | rms at 10 m, all columns | rms at 10 m, above the partly solid cells (share of the columns) | rms at 40 m | Columns at 10 m with \|ΔS\| > 1 m/s |
|---|---|---|---|---|---|---|---|---|
| Altamont | -2.64 m/s | -1.51 | -0.19 | +0.09 | 45 % | 40 % (55 %) | 21 % | 2795 of 3136 |
| Butte | -0.57 m/s | -0.25 | -0.11 | +0.04 | 22 % | 9.1 % (84 %) | 16 % | 1121 of 5184 |
| Perdigão | -0.67 m/s | -0.49 | -0.30 | +0.04 | 23 % | 15 % (68 %) | 12 % | 1841 of 7744 |
| Flatirons | -0.62 m/s | -0.41 | -0.11 | +0.31 | 42 % | 35 % (37 %) | 32 % | 1037 of 3136 |

The differences are hybrid minus terrain-following; the rms is in per cent of the mean terrain-following speed at that
height. The terrain-following runs took 669, 6172, 4184 and 6871 iterations on the 128 m level (without the coarse
levels), the hybrid runs the counts of the table above. The largest local difference is 13 m/s, on the Butte 500 m above
the ground.

- On the Butte the difference grows with the gap between the mesh's lower face and the ground: the hybrid speed at 10 m is
  0.99 of the terrain-following one where the gap is below 5 m and 0.85 where it is 40 to 80 m, above the partly solid cells
  (`docs/immersed_terrain.rst`, Hybrid mesh, has all sites).
- Altamont is slow nearly everywhere; its median gap is 45 m. Its two runs have different levels (56 layers
  terrain-following, 127 hybrid). In the runs of 2026-11-23 the terrain-following Altamont deck on the 127 levels
  was within 0.03 m/s of its 56-level answer on average at 10 m, so the levels do not explain the difference.
- `tools/hybrid_width.py` reports for each of the four sites that no width meets both of its rules.

The cause has not been tested. The steps that the ground makes from column to column and, on the stretched levels, the
thicker layers at the ground where the gap is large are possible ones. The pairs also differ in `turb.shear_stencil`
(hybrid `log_law`, terrain-following `central`); its effect was not separated.

## CTest
| Test | Ranks | Labels | What it checks |
|---|---|---|---|
| `rt_sites128_butte_log_law`, `rt_sites128_altamont_power_law`, `rt_sites128_perdigao_target_wind`, `rt_sites128_flatirons_inflow_file` | 4 | `nightly` | The deck reaches "steer: steady after" (`Supporting_Files/expect_abort.py --success`, timeout 3600 s). |
| `rt_sites128_butte_log_law_hybrid`, `rt_sites128_altamont_power_law_hybrid`, `rt_sites128_perdigao_target_wind_hybrid`, `rt_sites128_flatirons_inflow_file_hybrid` | 4 | `nightly` | The hybrid deck, with the levels file of the table above, reaches "steer: steady after" (timeout 3600 s). |
| `rt_sites128_flatirons_clean`, `rt_sites128_perdigao_clean`, `rt_sites128_perdigao_column_z0_clean` | – | `regression`, `smoke` | Delete the table of an earlier run, so it cannot pass the table test. |
| `rt_sites128_flatirons_column`, `rt_sites128_perdigao_column` | 1 | `regression`, `smoke` | The column deck runs and writes its table. |
| `rt_sites128_flatirons_table`, `rt_sites128_perdigao_table` | – | `regression`, `smoke` | `check_column_table.py` compares the new table with the committed one (heights to 1e-9 m; u, v, k and u* to a relative 1e-4; theta to 1e-3 K). A target height of 101 m instead of 100 m fails it (u differs by 2.8e-3). |
| `rt_sites128_perdigao_column_z0`, `rt_sites128_perdigao_column_z0_table` | 1 | `regression`, `smoke` | The Perdigão column deck with the roughness map and `init.column_z0 = 0.398` in place of `bc.surface_z0` writes the committed table (`init.column_z0 = 0.40` fails it). |
| `rt_sites128_column_z0_needed` | 1 | `regression`, `smoke` | The same deck without `init.column_z0` aborts. |
