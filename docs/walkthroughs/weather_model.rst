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
     - ``hrrr_zi.xyq``: ``bc.rayleigh_zi_file``, ``turb.convective_zi_file``
     - Above it, u, v and the turbulence are held and w is drawn to zero; it also sets the daytime mixing
   * - Sensible and latent heat flux
     - ``hrrr_flux.xyq``: ``bc.surface_heat_flux_file``
     - Stability of the surface layer (its drag) and daytime mixing. It does not change the held temperature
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

After 1200 iterations, a patch whose residual has fallen by less than 30 % in 600 iterations is stopped, unless
:math:`r \le 10^{-4}` already. The tool then says so, exits with status 2 and leaves no wind
(in ``make_hrrr_hours.py``, :ref:`below <hrrr-hours>`, the hour then keeps its mass-consistent wind). A patch that reaches
``steady.max_iterations`` without a steady verdict does leave a wind, with a warning. A patch that diverged is refused,
though STEER ends such a run with status 0.

.. list-table:: Two hours run with the command above and default options (4 ranks)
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

These compare two models. They are not errors against measurements.

The long tail is 150 m here. That value was chosen by the wind up to 300 m in one night hour over flat ground in
Oklahoma. In a column test against large-eddy simulations it cooled the ground too fast, and 30 m or none was closer
(:doc:`../turbulence_model`). Try smaller values if the wind near the ground is too well mixed.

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
#. **The steady solve of every hour**, in order. Where a patch becomes steady, its wind takes the place of the first
   one in the table. Where it does not, the hour keeps the mass-consistent wind.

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
     - Of the patch. ``pending``: not solved yet; ``steady``; ``not steady`` (stopped as stalled, or
       ``steady.max_iterations`` reached); ``aborted`` (a run failed)
   * - ``iterations``
     - Of the patch; empty while pending and for an aborted hour
   * - ``wind``
     - Which wind the row holds now. ``mass_consistent``: the first wind. ``solve``: the steady patch. ``none``: the hour
       has no wind
   * - ``steer_10m``, ``hrrr_10m``, ``bias``, ``rms``
     - The 10 m wind of that row's ``wind`` and of HRRR (m/s), as in ``compare.txt`` or ``compare_fast.txt``
   * - ``fast_10m``
     - The 10 m wind of the mass-consistent wind (m/s). It stays when the solve takes the row over, so the two can be
       compared. Empty when that run or its comparison failed
   * - ``seconds``, ``note``
     - Time of the hour's runs; why an hour is not steady or was aborted (an error that is not a refusal of the tool
       keeps its Python type), and the divergence of a mass-consistent wind before and after its adjustment

**The mass-consistent wind.** The first stage runs each hour's ``fast`` folder: the patch's mesh
and terrain, with ``steady.stage = none``. That run lays the parent's wind over the fine terrain, level by level,
and changes it as little as possible to conserve mass (``init.projection``, :doc:`../initial_conditions`). This is the
first guess of the patch as the tool wrote it, so it costs one projection (a later change of ``patch/inputs`` is not
copied to ``fast/inputs``). The result is ``fast/plt00000``, and ``compare_fast.txt`` holds
its comparison with HRRR. An hour whose parent runs failed has neither wind (``wind`` is ``none``) and is not solved.
An hour whose mass-consistent run alone failed has no first wind but is still solved.
The wind of a patch that is not steady is not used: its hour keeps the mass-consistent one. A patch that diverged is
aborted.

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

.. list-table:: Options. ``--lat``, ``--lon``, ``--out``, ``--long-tail``, ``--pressure-gradient``, ``--max-iterations``, ``--grib-dir``, ``--ranks`` and ``--steer`` are those of ``make_hrrr_case.py`` and act on every hour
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
       (a stopped run, a full disk). A stalled patch is run again too, and will most likely stall again

A run that was stopped goes on where it stopped: hours with a first wind are not given one again, and hours whose solve
is pending are solved (a solve that was stopped starts again). An hour is given a new row when one of its decks or
terrain files has changed, or when its parents were run from its own folder with ``make_hrrr_case.py --case``: to give an
hour that reached ``steady.max_iterations`` more iterations, change ``patch/inputs`` of that hour and use ``--run``. Such
an hour starts again from its first wind, and the comparison files of its earlier run are deleted first. ``--table`` writes
``hours.csv`` again from the rows. The exit status is 0 when every hour has a wind, 1 when an hour has none, and 2
when the request is refused or another process is running one of the hours. An hour that another process is running
keeps its files and its row. An hour folder with a missing deck or a damaged ``case.json`` is refused before any hour is
run.

.. list-table:: A check of both winds: the Plains hour above given as two hours, 6 ranks, with ``--max-iterations 30`` to make both patches end unsteady; then the first hour's deck given 4000 iterations and ``--run`` again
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
- Stable nights are harder: a run may stop without a steady verdict. Read the log before you use the wind. The one
  night hour tried over mountains with these nested runs stopped in the surface layer, where no friction velocity
  fits the heat flux in one column. The tool warns when the ground cools.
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
