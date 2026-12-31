HRRR and other weather models
=============================

A weather model such as NOAA's High-Resolution Rapid Refresh (HRRR) forecasts the wind on a 3 km grid. It knows the
weather aloft but not the ridge and the gully below it. STEER can take the model's wind on its side faces and aloft,
and solve the wind near the ground over finer terrain.

**You will** do this twice over: first with a small run that anyone can repeat, where a coarse STEER run plays the
part of the weather model; then with a real HRRR hour, set up by one command.

**You need** 2 MPI ranks and about 10 seconds for the first half.

.. important::

   The first half of this page needs no weather data. The second half uses ``tools/make_hrrr_case.py`` and, for several
   hours, ``tools/make_hrrr_hours.py``, which download HRRR and terrain data for you.

How it works
------------

::

   weather model     wind, temperature, turbulence; boundary-layer depth; ground heat flux
        |
   parent run        a coarse STEER checkpoint that holds the model's fields
        |
   patch             a finer mesh inside the parent
                       side faces and first guess: the parent's
                       temperature:                held to the parent's
                       wind above the boundary layer: held to the parent's
                       wind below it:              solved over the patch's own terrain

Aloft the patch is the parent's wind, and can be no better than it. Below, it is STEER's.

A patch you can run now
-----------------------

The parent is a 60 m hill on 50 m cells. The patch has 25 m cells and a hill twice as tall, so it sees terrain the
parent does not, as a fine patch in a weather model does.

.. code-block:: bash

   mkdir -p $REPO/runs/patch && cd $REPO/runs/patch
   export NEST=$REPO/Tests/Canonical_RANS/Nest_Faces

   # 1. The parent
   mpirun -n 2 $STEER $NEST/inputs_hill_parent \
       "bc.theta_profile_z=0. 400. 800." "bc.theta_profile=300. 300. 304." \
       io.plot_file=parent_plt io.chk_file=parent_chk

   # 2. The patch: a mesh and its terrain, plus the lines that tie it to the parent
   cp $REPO/docs/walkthroughs/files/zi.xyz .
   cat $NEST/inputs_hill_patch_held $REPO/docs/walkthroughs/files/held_patch.txt > inputs_patch
   mpirun -n 1 $STEER inputs_patch

Both are steady in about 90 iterations, a few seconds each. The patch is a single box, so it uses one rank. These are the lines that tie the patch to its parent:

.. tab-set::

   .. tab-item:: Faces and start

      .. code-block:: text

         bc.xlo = nest                       # all four side faces read the parent
         bc.xhi = nest
         bc.ylo = nest
         bc.yhi = nest
         bc.nest_parent   = parent_chk00084  # the parent's checkpoint
         init.first_guess = nest             # start from the parent's wind

   .. tab-item:: Temperature

      .. code-block:: text

         simplec.theta = frozen_buoyant      # hold the parent's temperature, keep its buoyancy

      ``frozen`` holds the temperature and drops the buoyancy force. ``solve`` computes it.

   .. tab-item:: Wind aloft

      .. code-block:: text

         bc.rayleigh_reference = parent        # hold the wind to the parent's ...
         bc.rayleigh_fields    = u v w tke
         bc.rayleigh_zi_file   = zi.xyz        # ... above the boundary layer of each column
         bc.rayleigh_height    = above_ground
         bc.rayleigh_zdamp     = 600.          # and, growing with height, above 600 m
         bc.rayleigh_dampcoef  = 0.2
         bc.rayleigh_parent_w  = zero          # the vertical wind aloft is drawn towards zero

   .. tab-item:: Daytime mixing

      .. code-block:: text

         bc.surface_stability    = heat_flux
         bc.surface_heat_flux    = 0.1         # K m/s, warm ground
         turb.convective         = zi_balance  # mixing set by the boundary-layer depth
         turb.convective_zi_file = zi.xyz

``zi.xyz`` is a map of the boundary-layer depth: one ``x y depth`` line per point, in metres, with at least six points
(``terrain.idw_neighbors``).

.. figure:: ../figures/walkthroughs/weather_patch.png
   :width: 100%

   Speed 10 m above the ground. The patch resolves a taller hill than the parent. "Free aloft" holds the
   temperature without its buoyancy (``frozen``) and has no held wind, ground heat flux or added mixing; the
   commands above do not run it.

.. list-table::
   :header-rows: 1
   :widths: 34 33 33

   * - Run
     - Mean speed at 10 m (m/s)
     - Largest speed at 10 m (m/s)
   * - Parent, over the patch's area
     - 4.57
     - 5.78
   * - Patch, free aloft
     - 5.21
     - 8.08
   * - Patch, held aloft
     - 5.30
     - 8.10

A real HRRR hour
----------------

``tools/make_hrrr_case.py`` does all of it for one place and one hour in the contiguous United States. It downloads the
hour and the terrain, writes the three runs below, runs them and compares the result with HRRR.

**You need** numpy, scipy and PyYAML; herbie-data and cfgrib for the download (``pip install herbie-data cfgrib``); a
double-precision STEER with MPI; and Linux or macOS for ``--run``. The HRRR files of one hour are about 0.5 GB. They are
deleted after the part around the site is cut out, unless ``--grib-dir`` names a folder to keep them in.

.. code-block:: bash

   python3 $REPO/tools/make_hrrr_case.py --lat 35.87 --lon -100.90 --valid "2024-02-27 21:00" \
       --out plains --steer $STEER --run

Without ``--run`` it only writes the case. ``STEER=... plains/run.sh`` then runs it. A run that was stopped goes on from
the last finished step. A step whose ``inputs`` or terrain you have changed is run again, with every step after it.

.. list-table:: The three runs. All have the same layers: 10 m at the ground, growing by 1.08, up to the relief plus 3000 m, or plus 1.5 times the boundary-layer height where that is more
   :header-rows: 1
   :widths: 14 14 16 56

   * - Folder
     - Cells
     - Width
     - What it is for
   * - ``p0``
     - 1 km
     - 56 km
     - A mesh. HRRR's wind, temperature and turbulence are written into its checkpoint, by height above the ground
   * - ``p1``
     - 500 m
     - 50 km
     - The parent of the patch
   * - ``patch``
     - 125 m
     - 25 km
     - The result: the wind solved over fine terrain

.. list-table:: What the patch takes from HRRR
   :header-rows: 1
   :widths: 32 36 32

   * - From HRRR
     - Goes to
     - Use
   * - Wind, potential temperature and turbulence in 3-D
     - The parent checkpoint (``bc.nest_parent``)
     - Side faces and first guess; the temperature is held everywhere, and its buoyancy acts on the wind
   * - Boundary-layer height
     - ``hrrr_zi.xyq``: ``turb.convective_zi_file``. ``hrrr_zi_hold.xyq``, the same height but at least
       ``--hold-floor``: ``bc.rayleigh_zi_file``
     - It sets the daytime mixing. Above the second map's height, u, v and the turbulence are held and w is drawn to
       zero (:ref:`below <hrrr-hold-floor>`)
   * - Sensible and latent heat flux
     - ``hrrr_flux.xyq``: ``bc.surface_heat_flux_file``
     - Stability of the surface layer (its drag) and daytime mixing. It does not change the held temperature
   * - Ground temperature, in an hour whose ground cools
     - ``hrrr_thetas.xyq``: ``bc.surface_temperature_file``
     - Stability of the surface layer in place of the heat flux (:ref:`below <hrrr-stable-surface>`)
   * - Roughness length
     - ``hrrr_z0.xyq``: ``bc.surface_z0_file``
     - Drag of the ground
   * - Pressure, only with ``--pressure-gradient``
     - ``hrrr_force.bin``: ``forcing.pressure_gradient_file``
     - HRRR's pressure-gradient force. Below 200 m above the ground it keeps its value at 200 m

Wind, temperature and force are placed by height above the ground. Where the patch's ground is higher than HRRR's, they
come from that much lower in HRRR's air. The heights of HRRR's levels are computed from its pressures: its own height
field puts the first level about 2 m higher than its 10 m wind implies.

.. list-table:: Options
   :header-rows: 1
   :widths: 32 16 52

   * - Option
     - Default
     - Effect
   * - ``--lat``, ``--lon``, ``--valid``, ``--out``
     - (needed)
     - The centre in degrees (20 to 55 north, -135 to -60 east), the hour in UTC, and a new folder
   * - ``--lead``
     - 1
     - Age of the forecast in hours, 1 to 18. The analysis (0) is refused: its vertical wind is close to zero
   * - ``--long-tail``
     - 150
     - ``turb.long_tail_length``, a whole number of metres, 0 or more: mixing in stable air. 0 is off
   * - ``--hold-floor``
     - 300
     - The least height above the ground (m) from which the wind and turbulence are held to HRRR's: a whole number,
       0 to 2000. The hold starts at HRRR's boundary-layer height where that is higher. 0 starts it at HRRR's height
       everywhere, as before this option (:ref:`below <hrrr-hold-floor>`)
   * - ``--stable-surface``
     - ``temperature``
     - ``temperature`` or ``heat_flux``: what the surface layer takes from HRRR in an hour whose ground cools
       (:ref:`below <hrrr-stable-surface>`). ``heat_flux`` is the deck of before this option
   * - ``--pressure-gradient``
     - (off)
     - Drives the patch with HRRR's pressure-gradient force and sets ``simplec.theta = frozen``. The default,
       ``frozen_buoyant``, gets the same thermal forcing from the held temperature; both together would count it twice
       (:doc:`../governing_equations`)
   * - ``--max-iterations``
     - 4000
     - ``steady.max_iterations`` of the patch, at least 1. For an existing case change it in ``patch/inputs``
   * - ``--hrrr``
     - (download)
     - A cut-out from an earlier case (``hrrr.npz``), with no download. Its hour is not checked
   * - ``--grib-dir``
     - (deleted)
     - Keeps HRRR's files in this folder and uses those already there
   * - ``--ranks``, ``--steer``
     - 4, ``$STEER``
     - How to run STEER
   * - ``--case``, ``--run``, ``--compare``
     -
     - An existing case; run what is left of it; print the comparison again

Set-up options are refused with ``--case``: change ``patch/inputs`` and use ``--run`` again. ``compare.txt`` holds the comparison: the 10 m wind, and
the wind by height above each model's ground, 2.5 km or more inside the patch's sides.

A patch that STEER does not declare steady is stopped by the tool when its residual no longer falls, and its wind
is kept where it has stopped moving (:ref:`below <hrrr-kept-wind>`). A patch that diverged is refused, though STEER
ends such a run with status 0.

.. list-table:: Two hours run with the command above and ``--hold-floor 0`` (4 ranks)
   :header-rows: 1
   :widths: 34 33 33

   * -
     - Plains, Texas (35.87, -100.90), 2024-02-27 21 UTC
     - Coastal mountains, California (34.07, -118.54), 2025-01-07 19 UTC
   * - Relief in the patch
     - 192 m
     - 856 m
   * - Steady after
     - 187 iterations, 30 min
     - 442 iterations, 41 min
   * - Mean 10 m wind, STEER and HRRR
     - 13.95 and 14.80 m/s
     - 8.05 and 10.19 m/s
   * - 10 m wind: mean difference, rms
     - -0.86, 1.17 m/s
     - -2.14, 3.97 m/s
   * - rms at 100 m and 900 m
     - 0.80, 0.25 m/s
     - 4.73, 0.94 m/s
   * - Wind added at the sides of ``p1``
     - +0.39 m/s
     - +0.10 m/s

The times are from a laptop that was busy with other work. Over the mountains the two winds differ by 4 to 5 m/s (rms)
up to 400 m, where the patch has slopes that HRRR's 3 km grid does not.

These compare two models. They are not errors against measurements. Both hours were run before ``--hold-floor``
existed, with the hold from HRRR's boundary-layer height everywhere, and were not run again.

The long tail is 150 m here. That value was chosen by the wind up to 300 m in one night hour over flat ground in
Oklahoma. In a column test against large-eddy simulations it cooled the ground too fast, and 30 m or none was closer
(:doc:`../turbulence_model`). Try smaller values if the wind near the ground is too well mixed.

.. _hrrr-kept-wind:

A patch that is not declared steady
-----------------------------------

STEER declares a run steady when every residual norm is below its limit (:doc:`../solution_algorithm`). Two kinds of
patch do not get there although their wind no longer changes:

- **Frozen.** The residual :math:`r` is below :math:`10^{-4}` and no longer falls, but one norm stays above its own
  limit (``steady.residual_tol``, 5e-5). STEER then iterates to ``steady.max_iterations`` on a field that does not
  move.
- **Stalled.** :math:`r` stays above :math:`10^{-4}` because a small number of cells keep changing.

The tool handles both in the same way. While the patch runs, STEER writes a plotfile every 200 iterations
(``steady.plot_interval``, given on the command line; the deck is not changed), and the tool looks at the log at
each of them. The STEER of ``--steer`` must know that key: one built before it existed is refused with a message
that says so.

.. list-table:: When the tool stops a patch (each value is a median over rows of the log, so one row does not decide)
   :header-rows: 1
   :widths: 14 86

   * - Stop
     - Rule, at iteration :math:`n`, a multiple of 200
   * - frozen
     - :math:`r \le 10^{-4}` over the last 200 iterations and over the 200 iterations that ended 400 iterations
       earlier, and :math:`r` has fallen by less than a tenth between the two
   * - stalled
     - :math:`n \ge 1200`, :math:`r > 10^{-4}` over the last 200 iterations, and the largest of the three velocity
       residuals over the last 200 iterations is above 0.7 of its value over the 200 iterations that ended 600
       iterations earlier

A run is stopped only once a later row is in the log, so the plotfile of iteration :math:`n` is whole, and not when
STEER's own verdict is already in the log.

For a patch that was stopped, and for one that reached ``steady.max_iterations``, the tool then compares the last
three states (the stop's and the two before it, 200 iterations apart; four states when the run ended by itself
between two of them, so that they span 400 iterations or more). At every cell it takes the largest change of the
horizontal wind, as a vector, between any two of the states, and in every column the largest over the levels. It
counts the columns in which that is above 0.25, 0.5 and 1 m/s. A wind that turns at one speed is counted.

.. list-table:: The three verdicts
   :header-rows: 1
   :widths: 22 78

   * - Verdict
     - Meaning
   * - ``steady``
     - STEER's own verdict
   * - ``steady with care``
     - Not declared steady by STEER; at most 1 % of the columns changed by more than 0.25 m/s over the three
       states. The wind of the last state is kept and compared with HRRR
   * - ``not steady``
     - More than 1 % of the columns did, or the states could not be compared (a run of fewer than 401
       iterations, a plotfile that cannot be read). ``make_hrrr_case.py`` exits with status 2 for a stopped patch;
       in ``make_hrrr_hours.py`` the hour keeps its mass-consistent wind

``patch/outcome.json`` holds the verdict, the iteration, the reason and the counts, and the first line of
``compare.txt`` repeats them. The plotfiles of the earlier states are deleted once they have been compared. The
last state of a stopped patch that is not steady stays in ``patch/`` to be looked at; ``--compare`` refuses it.

What the counts say, and what they do not:

- They say that the wind has stopped changing, between three states of one run. They do not say that it is right, and
  a residual that is not small means the equations are not satisfied everywhere.
- **Cycles.** Three states 200 iterations apart do not see every cycle. One whose period is 200 iterations or a
  whole fraction of it (100, 67, 50, ...) is not seen at all. One of 400, 133 or 80 iterations is seen at some
  phases and not at others. A cycle of 430 iterations, the period seen in one night hour over a ridge, shows
  between 22 % and 99 % of its range, 70 % on average. Cycles longer than about 1200 iterations show less than half.
- **Slow drift.** A column that drifts by up to 0.25 m/s in 400 iterations is counted as still. If that drift decayed
  at the rates of the stop rules (a tenth in 400 iterations, three tenths in 600), the wind there could still be 1 to
  2 m/s from its end state. A flat :math:`r` does not rule a drift out: it is a norm over all cells.
- **The share ignores the size.** Up to 1 % of the columns (400 of 40,000) may still move by any amount. The largest
  change and its height are in the note and in ``outcome.json``; read them.
- **A stop can come too early.** A patch whose residual falls slowly, or falls again after a flat stretch, may be
  stopped although STEER would have declared it steady later within ``steady.max_iterations``: for the stalled
  rule, a fall slower than three tenths in 600 iterations at iteration 1200 or later; for the frozen rule, slower
  than a tenth in 400 iterations once :math:`r \le 10^{-4}`. Before, a patch with :math:`r \le 10^{-4}` was never
  stopped. Such a patch now ends earlier, as steady with care or not steady, where it ended as steady or as not steady
  at the last iteration. Rows with much scatter make an early stop more likely: each value is a median over 20
  rows.
- **A stop can be missed.** A patch whose :math:`r` stays above :math:`10^{-4}` because of the turbulence or
  temperature norm, while the velocity residuals fall, runs to ``steady.max_iterations``. Only time is lost: its
  states are compared at the end.
- The limits (0.25 m/s, 1 % of columns, the 0.9 and 0.7 of the stop rules) are fixed in the tool
  (``MOVING``, ``MOST`` and ``ended`` in ``tools/steer_case/hrrr_case.py``); they are not options.
- A stopped run leaves no checkpoint and no turbulence plotfile. A patch with the blend cannot be restarted in any
  case (``convection.hybrid_sigma_max`` is refused with ``io.restart``).
- The plotfiles cost disk space while a patch runs: up to five at a time, about 150 MB each on the patch's mesh.
- The stall rule acted at any iteration from 1200 on before; it now acts at a multiple of 200. A patch that would
  have been stopped at iteration 1350 is stopped at 1400.

.. list-table:: Two hours over the Jemez Mountains (35.85° N, 106.28° W, 5 September 2023; 4 ranks). Before: the patch run to its last iteration or stopped as stalled, with no wind kept.
   :header-rows: 1
   :widths: 18 41 41

   * - Hour (UTC)
     - Before
     - With the stop and the comparison
   * - 02 (night)
     - :math:`r` = 1.3e-5 from iteration 500 on, the turbulence-energy norm 9.7e-5; on its way to
       ``steady.max_iterations`` (4000), ended by hand at 1560
     - Stopped at iteration 1000, frozen; 0 of 40,000 columns above 0.25 m/s (largest change below 0.001 m/s);
       steady with care
   * - 01 (evening)
     - Stopped at iteration 1200, stalled (:math:`r` 1.0e-3 to 1.2e-3); no wind
     - Stopped at iteration 1200, stalled; 0 of 40,000 columns above 0.25 m/s (largest change 0.16 m/s, 5 m above
       ground); steady with care; 10 m wind 4.51 m/s against HRRR's 5.75

.. _hrrr-hold-floor:

Where the hold starts
---------------------

Above HRRR's boundary-layer height :math:`z_i` the patch's wind and turbulence are relaxed to HRRR's, and its vertical
wind to zero (:ref:`a base per column <nest-rayleigh-column>`). The relaxation starts at the base and is at full
strength at twice the base, so the floor also deepens the ramp: a column with :math:`z_i` = 40 m is held at full
strength from 80 m without the floor, and at half strength from 450 m and full strength from 600 m with it. ``--hold-floor`` (300 m by default) keeps the base at least that far above the ground:

.. math::

   z_\mathrm{hold}(x, y) = \max\bigl(z_i(x, y),\ z_\mathrm{floor}\bigr)

- :math:`z_i`: HRRR's boundary-layer height at one of HRRR's points (``hrrr_zi.xyq``). The floor is applied at
  those points, and STEER interpolates the result to its columns.
- :math:`z_\mathrm{floor}`: ``--hold-floor``.
- :math:`z_\mathrm{hold}`: the base of the hold (``hrrr_zi_hold.xyq``, ``bc.rayleigh_zi_file``).

The daytime mixing (``turb.convective_zi_file``) and the height of the layers keep :math:`z_i`. The set-up prints the
share of HRRR's points over the patch at which the floor acts. With ``--hold-floor 0`` the deck is the one of before
the option. The largest floor, 2000 m, is below the height from which every column is held in any case (0.7 of the top of the
layers, 2129 m or more).
The floor of an existing case is in its map, not in ``patch/inputs``: write the case again to change it.

**Why.** In four night hours over steep ground (below), a patch held from HRRR's height did not become steady, and
did with the floor. In those hours HRRR's boundary layer was 137 to 170 m deep in the median over the patch and 45
to 56 m at its lowest. Two candidate reasons:

- The patch's finer ground lifts the air, and the hold draws the vertical wind to zero from :math:`z_i` on.
- HRRR's turbulence is close to zero above its shallow layer. STEER's closure, with its long tail in stable air
  (``--long-tail``), still mixes there. The hold then sets a turbulence that the patch's own closure does not produce.

The runs do not show that either is the cause. Taking w alone, or the turbulence alone, out of the held fields did
not give a steady run; both together were not tried, and nor was a hold without u and v. A shallow layer alone does
not give the stall: the ten shallow hours over flat ground below were steady without the floor.

**Steep ground, one night.** The Columbia River gorge near Wasco, Oregon (45.59, -120.67), 5 September 2016, 677 m of
relief in the patch. All hours ran on 4 ranks with the ground's temperature (:ref:`below <hrrr-stable-surface>`). "Stopped at 1200" gives the tool's
stall number: the median over the last 200 iterations of the largest of the three velocity residuals. The other
residuals in the two tables are ranges of the log's residual :math:`r`.

.. list-table:: Ten night hours at Wasco, hold from HRRR's height and with a floor of 300 m. Bias and rms are the 10 m wind against HRRR
   :header-rows: 1
   :widths: 14 28 28 30

   * - Hour (UTC)
     - Hold from HRRR's height
     - Floor of 300 m
     - Bias, rms with the floor (m/s)
   * - 02
     - steady, 274 iterations
     - steady, 274
     - +0.15, 0.81
   * - 04
     - steady, 180
     - steady, 180
     - +1.71, 1.92
   * - 05
     - steady, 197
     - steady, 197
     - +1.39, 1.78
   * - 06
     - steady, 239
     - steady, 249
     - +1.53, 1.77
   * - 07
     - steady, 222
     - steady, 221
     - +1.30, 1.57
   * - 08
     - steady, 173
     - steady, 171
     - +1.31, 1.58
   * - 09
     - stopped at 1200, residual 7.5e-4
     - steady, 177
     - +1.03, 1.31
   * - 11
     - stopped at 1200, 4.9e-3
     - steady, 181
     - +0.81, 1.09
   * - 12
     - stopped at 1200, 4.4e-3
     - steady, 212
     - +0.94, 1.19
   * - 14
     - stopped at 1200, 6.6e-3
     - not steady after 1200, :math:`r` 3e-3 to 1.8e-2
     - +0.78, 1.04

- In the six hours that were steady before, the mean 10 m wind changes by 0.00 to 0.04 m/s with the floor.
- 14 UTC ends in a cycle of about 430 iterations. Between iterations 910 and 1200, two thirds of a cycle apart, the
  wind changes by more than 0.25 m/s in 13 columns of 40 000 (by more than 0.02 m/s in 132), in the lowest 25 m, on
  slopes of 10 to 74 m per cell. The rms change of the wind at 14 m is 0.007 m/s. The tool reports the hour as not
  steady.
- At 12 UTC the run held from HRRR's height (a repeat, at iteration 400) and the floored run differ by 0.63 m/s (rms) at 14 m above the ground, 0.69 m/s at 60 m,
  0.45 m/s at 141 m and 0.29 m/s at 290 m. The patch means agree within 0.11 m/s. Between two and three times
  :math:`z_i`, in steep columns with a shallow layer, the rms vertical wind is about 0.2 m/s under the hold and
  0.4 to 0.5 m/s with the floor, and the turbulent kinetic energy 0.005 to 0.009 and 0.05 to 0.06 m²/s² (the ranges
  are for two choices of the columns).

.. list-table:: 12 UTC at Wasco with the hold from HRRR's height and one other change each
   :header-rows: 1
   :widths: 50 50

   * - Change
     - Result
   * - None
     - Stopped at 1200, :math:`r` 6.3e-3 to 1.8e-2
   * - First layer of 2 m in place of 10 m (66 layers)
     - :math:`r` 2.5e-3 to 4.1e-3 up to iteration 1180, stopped by hand
   * - w not held (and not damped in the top layer)
     - :math:`r` 8.7e-3 to 8.2e-2 from iteration 300 to 720, stopped by hand
   * - Turbulence not held
     - Not steady after 1200, :math:`r` 5.9e-3 to 1.8e-2
   * - Floor of 300 m
     - Steady after 212 iterations

**Flat ground, two nights.** Northern Oklahoma (36.362, -97.405), 19 stable hours of 3 April and 24 August 2023. Every
hour was steady with the hold from HRRR's height, and is steady with the floor.

.. list-table:: The 10 m wind against HRRR, hold from HRRR's height → floor of 300 m. The last two columns compare the two STEER runs at 14 m above the ground
   :header-rows: 1
   :widths: 16 14 14 16 16 12 12

   * - Hours (UTC)
     - Median :math:`z_i` (m)
     - Iterations
     - Bias (m/s)
     - rms (m/s)
     - rms between the runs (m/s)
     - Columns more than 0.5 m/s apart
   * - 3 April 02 to 05, 24 August 02
     - 259 to 328
     - 152–163 → 153–161
     - +0.83 to +2.15 → +0.75 to +2.19
     - 0.94 to 2.45 → 0.87 to 2.47
     - 0.08 to 0.21
     - 0 to 4 %
   * - 3 April 06 to 08, 24 August 01
     - above 300 over the patch
     - 154–213, the same
     - the same
     - the same
     - 0
     - 0
   * - 24 August 03
     - 86
     - 117 → 160
     - +1.24 → +0.84
     - 1.31 → 0.92
     - 0.61
     - 36 %
   * - 24 August 04
     - 80
     - 115 → 164
     - +0.47 → +0.73
     - 0.71 → 0.86
     - 0.63
     - 45 %
   * - 24 August 05
     - 77
     - 112 → 172
     - +0.46 → +1.05
     - 1.06 → 1.18
     - 0.84
     - 54 %
   * - 24 August 06
     - 60
     - 111 → 175
     - +1.02 → +1.18
     - 1.18 → 1.25
     - 0.61
     - 42 %
   * - 24 August 07
     - 52
     - 106 → 172
     - +0.86 → +1.37
     - 1.00 → 1.47
     - 0.71
     - 47 %
   * - 24 August 08
     - 53
     - 107 → 170
     - +1.39 → +1.82
     - 1.49 → 1.97
     - 0.79
     - 48 %
   * - 24 August 09
     - 55
     - 114 → 166
     - +1.95 → +2.23
     - 2.06 → 2.34
     - 0.70
     - 45 %
   * - 24 August 10
     - 53
     - 109 → 162
     - +2.25 → +2.40
     - 2.44 → 2.53
     - 0.75
     - 47 %
   * - 24 August 11
     - 79
     - 127 → 163
     - +0.50 → +1.36
     - 0.75 → 1.55
     - 1.09
     - 65 %
   * - 24 August 12
     - 96
     - 138 → 175
     - +1.61 → +1.55
     - 1.75 → 1.67
     - 0.49
     - 27 %

What the floor costs:

- Where HRRR's boundary layer is shallow, the floor frees the wind between :math:`z_i` and 300 m from HRRR's, and
  holds it only in part up to 600 m. Over
  the flat site the 10 m wind then rises in 8 of the 10 shallow hours, by 0.2 to 0.9 m/s in the mean, and STEER's
  excess over HRRR grows. One hour moves towards HRRR (03 UTC) and one stays level (12 UTC).
- The shallow hours take about half as many iterations again.
- With the floor an hour's result is expected to depend less on HRRR and more on STEER's own stable mixing
  (``--long-tail``). No run varied the long tail with the floor.

What is not known:

- 300 m was the first value tried. Other values were not run.
- One steep site and one night show the stall and its end. Whether the floor is needed, or enough, at another steep
  site is not known. One hour there is still not steady.
- All numbers above compare STEER with HRRR. None is an error against a measurement.
- A floor that depends on the terrain (none over flat ground) was not tried.

The default is one setting for every site and hour: 300 m. For a flat site whose hours are steady without it,
``--hold-floor 0`` kept the 10 m wind closer to HRRR's in 8 of the 10 shallow hours above.

.. _hrrr-stable-surface:

The ground of a stable hour
---------------------------

In an hour whose ground cools (the median of HRRR's heat flux over the patch is downward), the surface layer takes
the ground's temperature from HRRR, not its heat flux:

.. code-block:: text

   bc.surface_stability        = surface_temperature
   bc.surface_temperature_file = ../hrrr_thetas.xyq
   bc.surface_stable_functions = qnse
   bc.surface_ustar_min        = 1.e-4

.. math::

   \theta_s = T_s \left(\frac{10^5}{p_s}\right)^{\kappa} (1 + 0.61\, q_2)

- :math:`T_s`, :math:`p_s`: HRRR's ground temperature (K) and surface pressure (Pa). :math:`q_2`: its specific
  humidity at 2 m. :math:`\kappa` = 0.2857.
- :math:`\theta_s`: the map's value, a virtual potential temperature as the held air temperature is.

A given downward heat flux has no friction velocity where the wind is light. With a given ground temperature and
these stability functions the surface layer has one for every wind, a bound where the air is very stable
(:doc:`../boundary_conditions`). The solver needs the heat flux map for the daytime mixing, which does not act where
the flux is downward; a column whose flux is upward in such an hour still gets it. The lower limit on the friction
velocity is a guard: with these functions the friction velocity does not fall that low. Other hours keep the heat flux. ``--stable-surface heat_flux`` writes the heat flux in
stable hours too, as before the option; the tool then warns.

The heat flux the surface layer then computes is not HRRR's. With HRRR's own wind and temperature, the relation
gives a downward flux about 1.6 times HRRR's in four night hours at Wasco (the roughness length for heat is that for
momentum here; HRRR's is smaller), and the patch applies HRRR's lowest-level temperature, 8 m up, at its own first
cell centre at 5 m. The temperature of the air is held, so the flux acts only on the friction velocity and the
turbulence at the ground: the friction velocity of that check is within 10 % of HRRR's.

An hour counts as stable when the median flux is below zero. HRRR's fluxes are whole W/m², so an hour in which more
than half the points have a flux of exactly zero keeps the heat flux, whatever the ground's temperature. No such hour
was met.

The download takes the ground temperature with the other fields (GRIB ``TMP:surface``). No hour has been downloaded
with this version yet: the runs here took that field in a separate step. The field's name was checked on GRIB
messages made for the purpose. A cut-out made before it did (``--hrrr``,
``--hrrr-dir``) has none: a stable hour from such a cut-out is refused, naming ``--stable-surface heat_flux``. A
download that lacks a field stops the tool.

The night hours :ref:`above <hrrr-hold-floor>` were run before the tool wrote these lines and the floored map: both
were put into ``patch/inputs`` by hand. For 12 UTC at Wasco the tool's deck was compared with the one that was run:
the same keys and values but ``steady.max_iterations``, the same floored map, and :math:`\theta_s` within 0.01 K. The
daytime hours at that site were run with a map of the Obukhov length made by hand, which the tool does not write.

.. _hrrr-hours:

Several hours
-------------

``tools/make_hrrr_hours.py`` sets up and runs a row of hours at one place. Each hour is a case of ``make_hrrr_case.py``
in its own folder, named by its valid time (``20240227_21``), and is a steady run of its own, started from that hour's
HRRR. No hour starts from the hour before it.

The run has two stages, so that a first wind for every hour is there early:

#. **A first wind for every hour.** The parents of each hour and its mass-consistent wind (below), hour by hour. This
   needs no solve: about 5 s per hour in the check below (6 ranks), against 1 to 7 minutes for a solve there. The
   table then has a wind for every hour, which a fire projection can start from.
#. **The steady solve of every hour**, in order. Where a patch becomes steady, or is steady with care
   (:ref:`above <hrrr-kept-wind>`), its wind takes the place of the first one in the table. Where it does not, the
   hour keeps the mass-consistent wind.

.. code-block:: bash

   # six hours, each from the forecast made one hour before it
   python3 $REPO/tools/make_hrrr_hours.py --lat 35.87 --lon -100.90 --first "2024-02-27 18:00" --hours 6 \
       --out day --steer $STEER --run

   # one forecast: its hours 1 to 12
   python3 $REPO/tools/make_hrrr_hours.py --lat 35.87 --lon -100.90 --cycle "2024-02-27 12:00" --hours 12 \
       --out forecast --steer $STEER --run

All hours have one mesh, that of the deepest boundary layer among them, and share one terrain file. An hour that fails
or does not become steady does not stop the other hours.

**The table.** ``hours.csv`` has one row per hour that has been run, and is written again, whole, after every step of
either stage. While an hour is run again its row is left out; the rows of the other hours stay.

.. list-table::
   :header-rows: 1
   :widths: 22 78

   * - Column
     - Content
   * - ``valid_utc``, ``lead``
     - The hour and the age of its forecast
   * - ``verdict``
     - Of the patch. ``pending``: not solved yet; ``steady``; ``steady with care`` and ``not steady``
       (:ref:`A patch that is not declared steady <hrrr-kept-wind>`); ``aborted`` (a run failed)
   * - ``iterations``
     - Of the patch; empty while pending and for an aborted hour
   * - ``wind``
     - Which wind the row holds now. ``mass_consistent``: the first wind. ``solve``: the patch, steady or steady with
       care. ``none``: the hour has no wind
   * - ``steer_10m``, ``hrrr_10m``, ``bias``, ``rms``
     - The 10 m wind of that row's ``wind`` and of HRRR (m/s), as in ``compare.txt`` or ``compare_fast.txt``
   * - ``fast_10m``
     - The 10 m wind of the mass-consistent wind (m/s). It stays when the solve takes the row over, so the two can be
       compared. Empty when that run or its comparison failed
   * - ``moving``
     - For a patch that STEER did not declare steady: the percentage of columns whose wind speed changed by more
       than 0.25 m/s over its last three states. Empty for a steady patch and where there were no states to compare
   * - ``seconds``, ``note``
     - Time of the hour's runs; why an hour is steady with care, not steady or was aborted, with the counts (an error that is not a refusal of the tool
       keeps its Python type), and the divergence of a mass-consistent wind before and after its adjustment

**The mass-consistent wind.** The first stage runs each hour's ``fast`` folder: the patch's mesh
and terrain, with ``steady.stage = none``. That run lays the parent's wind over the fine terrain, level by level,
and changes it as little as possible to conserve mass (``init.projection``, :doc:`../initial_conditions`). This is the
first guess of the patch as the tool wrote it, so it costs one projection (a later change of ``patch/inputs`` is not
copied to ``fast/inputs``). The result is ``fast/plt00000``, and ``compare_fast.txt`` holds
its comparison with HRRR. An hour whose parent runs failed has neither wind (``wind`` is ``none``) and is not solved.
An hour whose mass-consistent run alone failed has no first wind but is still solved.
The wind of a patch that is not steady is not used: its hour keeps the mass-consistent one. That of a patch that is
steady with care is used. A patch that diverged is aborted.

What this wind is not:

- It has no wakes, no separation, no drag of the fine terrain and no buoyancy. The wind steers round the terrain and
  speeds up over it, and that is all.
- It does not show shelter. In the check below its 10 m wind is higher than the solved one in 71 % of the columns: by
  0.03 m/s on the steepest tenth of the windward slopes, by 0.66 m/s on the steepest tenth of the lee slopes and by
  0.61 m/s over the lowest tenth of the ground (one convective hour, 189 m of relief). The direction differs by 0.6°
  (rms).
- The adjustment is the neutral one (``init.alpha_h = init.alpha_v = 1``). In stable air and in downslope winds it gives
  the same speed-up on both sides of a crest, with no blocking, no drainage and no stronger wind in the lee. Those are
  hours in which a patch is more likely to end unsteady, so this wind stays in the table where it fits least.
- It keeps the parent's vertical wind through the top of the domain, so its divergence is not zero. In the check below
  the mean vertical wind at the top is 0.15 m/s, which leaves a uniform divergence of 3e-5 1/s. The log's number, which
  the row's ``note`` repeats, is the 2-norm of the divergence over all cells (1/s): it falls from 8.9 to 0.043, and
  0.043 divided by the square root of the cell count is 3.1e-5 1/s. It grows with the cell count, so it does not
  compare between meshes. The 10 m wind changes by about 3e-4 m/s
  from this. Do not use the vertical wind of this result aloft. (In a solved patch the iteration removes it.)
- An aborted patch keeps it too, whatever the reason: a deck you edited wrongly gives the same row as a physical failure.
  Read the ``note``.
- A table that mixes ``solve`` and ``mass_consistent`` rows is not a continuous series: the wind steps where the kind
  changes.

.. list-table:: Options. ``--lat``, ``--lon``, ``--out``, ``--long-tail``, ``--hold-floor``, ``--stable-surface``, ``--pressure-gradient``, ``--max-iterations``, ``--grib-dir``, ``--ranks`` and ``--steer`` are those of ``make_hrrr_case.py`` and act on every hour
   :header-rows: 1
   :widths: 32 16 52

   * - Option
     - Default
     - Effect
   * - ``--first``, ``--hours``
     - (needed)
     - The first hour in UTC and the number of hours, 1 to 48. Each hour comes from the cycle ``--lead`` hours before it
   * - ``--cycle``, ``--hours``
     - (in place of ``--first``)
     - The start of one forecast in UTC, and its hours 1 to ``--hours`` (at most 18). ``--lead`` is refused
   * - ``--lead``
     - 1
     - With ``--first``: age of every hour's forecast, 1 to 18
   * - ``--hrrr-dir``
     - (download)
     - A folder of cut-outs made earlier, one per hour, named by valid time (``20240227_21.npz``), with no download.
       Refused with ``--grib-dir``
   * - ``--case``, ``--run``, ``--table``
     -
     - Hours written earlier; run what is left of them; print the table again
   * - ``--retry``
     - (off)
     - With ``--run``: run again the hours that have no wind, were aborted, whose patch was stopped, or whose steady
       patch could not be compared. It repeats the same start with the same decks, so it is for failures from outside
       (a stopped run, a full disk). A patch that was stopped and is not steady is run again too, and will most likely
       end in the same way; one that is steady with care is not run again

Hours written before ``--hold-floor`` and ``--stable-surface`` existed have no floor and the heat flux in stable
hours: a set-up of theirs that stopped goes on with ``--hold-floor 0 --stable-surface heat_flux``, and with other
values the folder is refused.

A run that was stopped goes on where it stopped: hours with a first wind are not given one again, and hours whose solve
is pending are solved (a solve that was stopped starts again). An hour is given a new row when one of its decks or
terrain files has changed, or when its parents were run from its own folder with ``make_hrrr_case.py --case``: to give an
hour that reached ``steady.max_iterations`` more iterations, change ``patch/inputs`` of that hour and use ``--run``. Such
an hour starts again from its first wind, and the comparison files of its earlier run are deleted first. ``--table`` writes
``hours.csv`` again from the rows. The exit status is 0 when every hour has a wind, 1 when an hour has none, and 2
when the request is refused or another process is running one of the hours. An hour that another process is running
keeps its files and its row. An hour folder with a missing deck or a damaged ``case.json`` is refused before any hour is
run.

.. list-table:: A check of both winds: the Plains hour above given as two hours, 6 ranks, with ``--hold-floor 0`` and ``--max-iterations 30`` to make both patches end unsteady; then the first hour's deck given 4000 iterations and ``--run`` again
   :header-rows: 1
   :widths: 30 20 25 25

   * - Patch
     - ``wind``
     - 10 m wind, STEER and HRRR (m/s)
     - Mean difference, rms (m/s)
   * - Steady after 187 iterations
     - ``solve``
     - 13.95 and 14.80
     - -0.86, 1.17
   * - Not steady after 30 iterations
     - ``mass_consistent``
     - 14.20 and 14.80
     - -0.61, 0.83

Of the 0.86 m/s by which the solved wind is below HRRR's, 0.61 is already in the mass-consistent wind, which has no
solve. About 0.5 of that 0.61 comes from the interpolation of HRRR's levels to the mesh and not from the terrain:
HRRR's lowest two levels are near 9 m and 34 m here, the tool interpolates between them linearly in height, and the
mesh's second cell, at 15 m, gets 15.2 m/s where a logarithmic profile gives 15.8. On flat ground, with no terrain and
no adjustment, the same comparison gives 14.28 m/s against the diagnostic's 14.8. A solved patch gets the same wind on
its faces. The solve adds 0.25 m/s, and the rms of 0.83 and 1.17 includes these mean differences. Between the two results the wind at the first level differs by 0.56 m/s (rms) and by up to 2.6 m/s. That the
mass-consistent wind is closer to HRRR is not a measure of accuracy. No row of real, different hours has been run with
this tool yet, and no steep site.

An hour in a row can differ slightly from the same hour run alone: the row's mesh is that of its deepest boundary layer,
so a shallow hour gets a higher top (4901 m in place of 3570 m for boundary layers of 2900 m and 900 m over 300 m of
relief), and with it a higher start of the layer held everywhere (3431 m in place of 2499 m). For an hour whose
boundary layer is below half the top, the damping above its own boundary layer is the stronger one at every height on
both meshes, so only the position of the top and the number of layers differ. The size of the difference in the wind
has not been measured.

Another weather model
---------------------

If you have a wind library of the site, ``make_steer_library.py forecast`` fits it to the 10 m wind of HRRR, RAP, the NAM
nest, GFS, NBM or your own WRF files, hour by hour, and writes a fire-behaviour file of the whole forecast (:ref:`Forecast hours of a weather model <library-forecast>`). It is
neutral and makes no new runs. ``make_forecast_runs.py`` makes one neutral run for each hour instead, from the model's
10 m wind as it varies over the domain, and scales each run with one factor (:ref:`One run for each forecast hour <hourly-runs>`).

``make_hrrr_case.py`` reads HRRR only. For a patch inside another model, write the same files with your own tools:

#. Make the parent mesh: a STEER run with ``steady.stage = none`` on coarse cells and the layers of the last patch. Every
   patch must have exactly its parent's layers.
#. Replace ``u``, ``v`` and ``w`` (on the cell faces) and ``theta`` and ``tke`` (cell centres) in the checkpoint's
   ``Level_0`` folder, in AMReX's MultiFab format (:doc:`../output`). Interpolate by height above the ground, and turn
   the winds to your map's east and north. ``fill_parent`` in ``tools/steer_case/hrrr.py`` does this for HRRR.
#. Write the maps of the table above as ``x y value`` lines, and the force as :ref:`pressure-gradient-file` describes.

What to expect: over one daytime hour at a flat site in Oklahoma, the patch's wind differed from the forecast that
drove it by 0.39 m/s (rms) without a convective option and 0.21 m/s with ``zi_balance`` (:doc:`../turbulence_model`).
Those runs used ``simplec.theta = frozen`` and damped only the vertical wind aloft.

Limits
------

- One hour at a time, taken as steady. The patch does not follow the weather as it changes. ``make_hrrr_hours.py`` runs
  a row of hours, each steady and each from its own start; nothing is carried from one hour to the next.
- The mass-consistent wind of ``make_hrrr_hours.py`` is a first wind with less physics, not an estimate of the steady
  wind. Whether an hour that does not become steady has a steady wind at all is not known.
- Dry air. Choose hours without low cloud or rain.
- STEER's top is a wall, but HRRR's air rises or sinks through that height. In a solved run the mass this leaves over is taken out evenly
  at the four sides: by 0.07 to 0.43 m/s at every height of ``p1`` in six cases. ``compare.txt`` gives the value.
- Stable nights are harder: a run may end without STEER's steady verdict. Its wind is kept only where it has stopped
  moving (:ref:`A patch that is not declared steady <hrrr-kept-wind>`); read the counts before you use it. With the
  heat flux at the ground (``--stable-surface heat_flux``), one night hour over mountains stopped in the surface
  layer, where no friction velocity fits the heat flux in one column. With the ground's temperature, the default,
  25 of 29 night hours at two sites were steady, and 28 with the floor as well
  (:ref:`Where the hold starts <hrrr-hold-floor>`).
- Where HRRR's boundary layer is shallower than ``--hold-floor``, the wind below the floor is STEER's own. In ten such
  hours over flat ground it differed from the run without the floor by 0.5 to 1.1 m/s (rms at 14 m).
- With a held temperature the patch does not make its own lee waves, and air is not blocked by terrain that the parent
  does not resolve. A held temperature that falls with height drives updrafts that do not die out. The temperature is
  taken layer by layer, not by altitude (:doc:`../solution_algorithm`, prescribed potential temperature).
- Strong downslope windstorms are set by waves above the mountain. The patch takes the parent's wind there and does
  not make such a storm by itself.
- The maps of boundary-layer depth need terrain-following ground, not an immersed one.
- A patch with a held temperature cannot run unsteady.

Data and acknowledgements
-------------------------

HRRR is developed and run by NOAA, whose open archive makes its files public. Thanks to NOAA and the model's
developers. The tool downloads it with `Herbie <https://github.com/blaylockbk/Herbie>`__ by Brian Blaylock. The terrain is
from AWS Terrain Tiles (:doc:`../case_setup`, terrain data); ``dem.sources.txt`` in the case names its sources. No HRRR
or terrain data is in this repository.

Where next
----------

- :ref:`the held layer <nest-rayleigh-parent>` and :ref:`its base per column <nest-rayleigh-column>`: the equations of the held layer, and related work.
- :ref:`convective-length`: the daytime mixing.
- :doc:`nests`: a nest inside one STEER run, with no weather model.
