# Neutral_Hill_2D

## Purpose
ERF's Neutral_Hill_2D run to steady: 128 x 1 x 64, the Witch of Agnesi of height 100 m and half-width 500 m,
the flat deck's sounding and forcing, Rayleigh damping of w and theta from 700 m. Three decks run the same case
with different solver settings and first guesses.

## Files
| File | Role |
|---|---|
| `inputs_steady_hill2d` | Jacobi sweeps (16 sweeps, CFL cap 4), log-law first guess. |
| `inputs_steady_hill2d_lusgs` | Line LU-SGS sweeps (two symmetric sweeps, CFL cap 16). |
| `inputs_steady_hill2d_column` | The LU-SGS deck started from the converged column (`init.first_guess = column`). |
| `inputs_steady_hill2d_restart` | The Jacobi deck for the restart chain (iterations and first guess on the command line). |
| `inputs_steady_hill2d_newton` | The hill coarsened to 32 x 1 x 16 and driven by a pressure gradient, with `steady.stage = simplec_newton` (`rt_steady_hill2d_newton`). |
| `check_steady_probes.py` | `steady.probes_file` on the restart deck: ten iterations straight, and five then a restart to ten (`rt_steady_hill2d_probes`). |
| `check_plot_interval.py` | `steady.plot_interval` on the restart deck: the plotfiles written on the way, and the run byte for byte the run without the key (`rt_steady_hill2d_plot_interval`). |
| `check_column_guess.py` | Compares the Driver histories of the LU-SGS profile run and the column run. |

The three runs use `Supporting_Files/check_steady_hill.py --erf-check check_hill.py --orders 2` (shared with
`Neutral_Hill_3D`): the verdict, a two-order drop of the u residual, then ERF's `check_hill.py --physics`.

## Data and acknowledgements
No measured data. The case is ERF's Neutral_Hill_2D and its check script is ERF's `check_hill.py`
(`extern_erf/`, recorded in `extern_erf/EXTRACTED.md`; BSD 3-clause with the LBNL clause,
`extern_erf/LICENSE.md`). Thanks to the ERF developers. Nothing has to be downloaded.

## CTest
`rt_steady_hill2d`, `rt_steady_hill2d_lusgs`, `rt_steady_hill2d_column`, `rt_column_guess_spinup` (label
`regression`, double precision only). The LU-SGS and column runs share `<build>/Tests/run/rt_steady_hill2d_column`
so the spin-up check can read both histories. `rt_steady_hill2d_restart_first`, `rt_steady_hill2d_restart_continued`,
`rt_steady_hill2d_restart_straight`, `rt_steady_hill2d_restart_matches` (label `regression;smoke`): 5 iterations
continued to 10 from the checkpoint against 10 straight, bit for bit (8.5e-4 without the ghost fill before the first
step, 1.5e-12 with a fill that is not a fixed point). `rt_coriolis_repeat_first`, `rt_coriolis_repeat_second`,
`rt_coriolis_repeat_plt_matches`, `rt_coriolis_repeat_turb_matches` (label `regression;smoke`):
`inputs_steady_hill2d_restart` (Coriolis on) for 40 iterations, twice on the same two ranks, the plotfiles and turbulence plotfiles identical at zero
tolerance. It guards the fixed-order Coriolis level mean (#60) on GPUs, where it runs in the nightly H100 job: with
the pre-#60 atomic sum, 5 of 5 pairs differed on the H100s.

`rt_steady_hill2d_newton` (labels `regression;smoke`, 2 ranks): `inputs_steady_hill2d_newton` switches to the Newton
stage once and ends steady there. `rt_steady_hill2d_probes` (labels `regression;smoke`, 2 ranks, double precision
only) runs `check_steady_probes.py`. Refusals on `inputs_steady_hill2d_restart` (labels `regression;smoke`):
`abort_steady_probes_missing`, `abort_steady_probes_empty` and `abort_unsteady_key_without_stage`.
`abort_simplec_theta_newton` also runs a deck of this folder. `rt_steady_hill2d_plot_interval` (labels
`regression;smoke`, 2 ranks) runs `check_plot_interval.py`; its refusals on `inputs_steady_hill2d_restart` are
`abort_steady_plot_interval_negative`, `abort_steady_plot_interval_no_plotfile` and
`abort_steady_plot_interval_sequencing`.

## Expected Results
- ERF's checks: the wall distance against the exact distance to the ridge, finite fields, k >= 0, the length-scale
  bound, the wall cell's k balance, the crest speed-up in the three lowest cells within 0.2-0.8 (Jackson and Hunt's
  0.4), the speed-up positive in the lowest ten, the upstream u* within 0.25-0.55 m/s, the upstream log law in the
  lowest three cells within 15 %.
- Jacobi: 4576 iterations (49 s on two ranks), speed-up 0.59 / 0.50 / 0.43, u* = 0.354 m/s.
- LU-SGS: 3048 iterations (23 s on two ranks).
- Column first guess: 1237 iterations; at iteration 300 the u and v residuals at most half the profile run's
  (measured 0.084 and 0.060).

## How to run
```bash
ctest --test-dir <build> -R "rt_steady_hill2d|rt_column_guess_spinup"
```
