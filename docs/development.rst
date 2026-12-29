Development
===========

Pull requests
-------------

``CLAUDE.md`` at the top of the repository holds the rules. In short:

- one worktree and one build directory per pull request;
- every new input has a range check that stops the run and names the input, and a row in :doc:`inputs`;
- every test is shown to fail on a mutant before it is committed;
- three reviews before a pull request is ready: user-facing and maintainer, implementation, and numerics and
  physics;
- the description follows a fixed layout (Summary, Theory, Changes, Results, Tests, Not in this PR) in a neutral,
  factual tone;
- the documentation builds without warnings.

Notes on floating-point traps
-----------------------------

The CI runs with ``amrex.fpe_trap_invalid = 1``. Two places need care:

- **Closure kernels.** A compiler evaluates both arms of a select, so a square root meant for the other branch can
  raise the invalid trap on a value that is never used. The kernels take their branch decisions once and feed every
  arm a valid argument, written as :math:`\tfrac12(x \pm |x|)`. The results stay bit-identical to ERF's.
- **AMReX** ``MLTerrainPoisson`` **(not fixed here).** Its fused CPU red-black smoother is vectorized over a
  stride-2 loop and reads scratch lanes that are never written, which can raise the invalid trap on wide boxes. The
  multigrid back end therefore switches the trap off around the solve and checks the solution for non-finite values.
  Zeroing the scratch array in AMReX would remove the need.
- **gcc's trapping math.** Since AMReX-Codes/amrex#6309 an optimized gcc build gets ``-fno-trapping-math`` from AMReX,
  which lets gcc vectorize guarded divisions as clang does; with the trap on, those can then stop a run on a lane
  that is never used. The gcc CI job configures with ``-DAMReX_TESTING=ON`` (as ``STEER_TESTING`` does), which keeps
  gcc's ``-ftrapping-math``; the clang job builds with ``-ffp-exception-behavior=maytrap``. Production builds keep
  AMReX's default.

Layout
------

.. code-block:: text

   Source/          application and steer_refavg: inputs, mesh, state and I/O, the steady
                    stages (SIMPLEC, Newton) and the unsteady time driver, closure,
                    canopy, buildings, nests, immersed terrain, reference archives
   Tests/           one folder per test case (Tests/README.md), the GoogleTest suite
                    (Tests/Unit_Tests/) and shared check scripts (Tests/Supporting_Files/)
   docs/            this documentation (Sphinx)
   extern_erf/      files copied from ERF, listed in EXTRACTED.md
   tools/           case set-up (make_steer_case.py, make_hrrr_case.py, make_hrrr_hours.py,
                    check_steer_inputs.py, fetch_terrain.py, steer_gui.py), input reference, drift check, VERSIONS check,
                    Kestrel scripts (tools/kestrel/)
   external/        AMReX and GoogleTest submodules

Name and history
----------------

STEER stands for Steady Terrain-following and Embedded RANS: the terrain enters either through a terrain-following
mesh or embedded (immersed) in a flat or hybrid mesh. The code was called ablsteady until October 2026 and GUST until
December 2026. It moved from `erf-model/gust-abl <https://github.com/erf-model/gust-abl>`__ to
`erf-model/steer <https://github.com/erf-model/steer>`__ with its full history. Pull request and issue numbers before
the move (``#1`` to ``#168`` in these pages and in commit messages) refer to erf-model/gust-abl. Version 1.0.0 is the
first release named STEER; "GUST v1.0.0" in these pages means the last release under the old name (October 2026).
