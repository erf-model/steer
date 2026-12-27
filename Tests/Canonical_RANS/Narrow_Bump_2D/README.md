# Narrow_Bump_2D

## Purpose
When the steady iteration on a terrain-following mesh diverges while a hybrid mesh
(`terrain.representation = hybrid`, `docs/immersed_terrain.rst`) on the same levels reaches the steady verdict. A 2-D bump 16 m wide at the base,

z = a cos²(π (x − 800) / 16) for |x − 800| ≤ 8 m,

stands on flat ground at heights a = 2, 4, 8, 16, 32 and 64 m (steepest slope of the profile π a / 16: 21° to
85°; between the 4 m nodes the mesh report gives 14° to 83°). The bump is
four cells of 4 m wide, so the terrain-following mesh bends every layer up and down within two columns on each side
of the crest. The hybrid mesh's lower envelope at the default half-width (`terrain.hybrid_half_width`, two cells,
8 m) is flat under a bump this
narrow: its mesh stays flat and the whole bump is immersed in it.

2400 m × 32 m × 896 m (600 × 8 × 75 cells, y periodic), 35 layers of 2 m to 70 m and then stretched to the top
(`zlevels_narrow_bump.txt`), so every cut cell of the hybrid mesh lies in a 2 m layer. A log law on xlo (u* = 0.4 m/s,
z0 = 0.01 m), outflow on xhi, the surface layer on the ground, a slip ceiling; truly neutral, no Coriolis. One grid
level and no sequencing (the hybrid mesh needs one level). The recommended closure setting (`turb.realizability =
0.309`, `turb.nut_relax = 0.5`, the near-ground blend with `convection.hybrid_height` = 2.5 a) and the steep-terrain
solver setting (line LU-SGS, two sweeps, CFL cap 16, `simplec.w_vnn_cap = 16`). The hybrid runs also
name `terrain.small_volfrac = 0.1` and `turb.shear_stencil = log_law`, which are defaults of a hybrid mesh, as is
`turb.face_mean = logarithmic` (`docs/immersed_terrain.rst`, Default settings).

## Files
| File | Role |
|---|---|
| `inputs_narrow_bump` | The deck. The terrain file, the levels file, the stage and its keys, and the hybrid keys come on the command line. |
| `zlevels_narrow_bump.txt` | The 76 level heights (`mesh.zlevels_file`). |
| `narrow_bump.py` | `prepare` writes `bump<a>.xyz`; `run` runs the sweep; `table` prints the table below from the logs (the text after it is written by hand); `plot` writes the two figures of `docs/figures/immersed/`. |
| `check_narrow_bump.py` | The CTests. |

## Data and acknowledgements
None: the terrain is analytic.

## How to run
```bash
python3 Tests/Canonical_RANS/Narrow_Bump_2D/narrow_bump.py run out -- mpirun -np 4 $PWD/build-rel/steer
python3 Tests/Canonical_RANS/Narrow_Bump_2D/narrow_bump.py table out
python3 Tests/Canonical_RANS/Narrow_Bump_2D/narrow_bump.py plot out docs/figures/immersed
```
`run` makes the 16 runs one after the other, each in `out/<run>/` (`tf_a<a>`, `hy_a<a>`, `tfu_a64` and the controls `tf_a32_*`), and skips a
run whose log has a verdict (an unfinished run's folder is emptied and run again). The stage times of the 13 runs
of the table add up to about 50 min on 4 ranks, the controls another 20 min, measured on a shared machine.

## Expected Results
Measured on 4 ranks; iterations to the steady verdict (3 orders below the reference and 5e-5), at most 6000. The
ground step is the mesh report's (`docs/terrain_coordinates.rst`): the largest rise of the ground between two
neighbouring node columns, in first layers.

| a | Steepest slope (profile) | Ground step (first layers) | Terrain-following | Hybrid |
|---|---|---|---|---|
| 2 m | 21.4° | 0.5 | steady after 453 | steady after 2033 |
| 4 m | 38.1° | 1.0 | steady after 505 | steady after 520 |
| 8 m | 57.5° | 2.0 | steady after 513 | steady after 589 |
| 16 m | 72.3° | 4.1 | steady after 620 | steady after 711 |
| 32 m | 81.0° | 8.3 | **diverged after 463** | steady after 944 |
| 64 m | 85.5° | 17.2 | **diverged after 216** | steady after 1904 |

The hybrid column was measured on 2 ranks on 2026-12-26 with the defaults of a hybrid mesh. With
`turb.face_mean = arithmetic` it was 461, 522, 596, 718, 1428 and 1897 on 4 ranks. At 2 m every residual is below 5e-5
after 290 iterations; the count is set by the 3 orders asked of the v residual, which never exceeds
3e-5 here, as the flow is 2-D.

- **Terrain-following:** up to a = 16 m the run reaches the verdict in about as many iterations as on the lowest
  bump. At 32 and 64 m the residual grows from the first iterations, the CFL ramp cuts the step without a lower
  bound, and the residual overflows ("steer: diverged after ... iterations"). The pressure grows as the step
  shrinks (about 1e154 at the end), so the velocity field stops changing after a few tens of iterations; the
  plotted terrain-following field (`docs/figures/immersed/narrow_bump_mesh.png`) is that frozen field, with u
  changing sign from column to column next to the crest.
- **Controls at a = 32 m** (`tf_a32_*`, at most 3000 iterations), to tell the mesh from the CFL ramp:

  | Setting | r at iteration 20 | Verdict |
  |---|---|---|
  | fixed CFL 0.25 (`steady.ser_exponent = 0`, `steady.cfl0 = 0.25`) | 3.7e4 | diverged after 544 |
  | fixed CFL 0.1 | 6.5e5 | diverged after 450 |
  | `simplec.alpha_p = 0.5`, default ramp | 1.4 | not steady after 3000 (r between 0.1 and 14 after iteration 100) |

  At a fixed step the residual grows by about two orders every ten iterations from the start, and faster at the
  smaller step. The divergence is therefore not caused by the CFL ramp: the pseudo-time iteration grows on this
  mesh at a fixed step. Under-relaxing the pressure keeps it bounded but not converging.
- **Unsteady stage** (`tfu_a64`: the terrain-following mesh at a = 64 m, `steady.stage = unsteady`, BDF1,
  `unsteady.cfl = 1`, without the near-ground blend, which the unsteady stage refuses): the inner iteration of the
  first physical step grows the same way (inner residual 7e32 after 50 iterations); the following steps start from
  that field, their step shrinks, and a residual overflows in step 5 at t = 0.019 s. The inner loop is the same
  pseudo-time iteration, so this is not an independent test of smaller physical steps.
- **Hybrid:** every height reaches the verdict. From 4 m on the count grows with the height of the immersed bump (520 to 1904). The lengths and
  the cost below and the two figures are from the runs with `turb.face_mean = arithmetic`.
  The lee reversal at the first open cell ends 334 m (10.4 a) behind the crest at a = 32 m and 726 m (11.3 a) at
  64 m, a plausible steady RANS wake behind a 2-D fence. The hybrid mesh holds the bump as a cut-cell fence two to
  four cells wide (above 0.85 a it is narrower than one cell), so its verdict is that of this body, not of a
  resolved bump; a real flow behind such a fence sheds vortices. An iteration costs about 2 to 3 times a
  terrain-following one at a = 4 to 64 m (the immersed geometry and the pressure solve), from stage times on a
  shared machine.
- **Ground step.** The terrain-following runs diverge at ground steps of 8.3 and 17.2. The report warns above 64,
  and the monotone cliff of `Rampart_2D` reaches the verdict at 255 (in 15383 iterations, on another mesh and
  setting). The ground step does not predict the failure here. What sets it was not isolated: the slope changes
  sign within two columns at the crest at every height, including the heights that converge, and an earlier run
  with the same largest ground step converged (last item).
- **Accuracy is not tested.** The case tests the steady verdict only; how close the hybrid wind is to a resolved
  bump was not measured.
- An earlier sweep wrote the terrain with rows every 16 m in y, so the inverse-distance weights gave the node rows
  between them a lower crest (about 23 m at a = 32 m; the rows on the data kept the full crest and the same largest
  ground step, 8.3). The terrain-following mesh then reached the verdict at 32 m (5225 iterations) and diverged only
  at 64 m. `prepare` now writes a row at every node y, so every node has the bump's own height.

## CTest
- `rt_narrow_bump_a32` (label `regression`, 4 ranks, about 9 min): a = 32 m; the terrain-following run has no
  steady verdict within 1000 iterations and the hybrid run is steady within 2500.
- `rt_narrow_bump_a64` (label `nightly`, 4 ranks, about 14 min): a = 64 m; the terrain-following run has no
  steady verdict within 600 iterations and the hybrid run is steady within 3000.

The terrain-following run passes with "diverged" or "not steady", so a change that only stops the divergence (a
floor on the step, for example) still passes; if it reaches the steady verdict the test fails, a change of the
solver's behaviour on this mesh to be reviewed and recorded here. A steady run must also exit with code 0. The
terrain-following runs drop `amrex.fpe_trap_invalid=1` from the test flags, so that their overflow ends in STEER's
verdict and not in the trap.
