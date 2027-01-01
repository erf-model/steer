Case set-up from a YAML file
============================

``tools/make_steer_case.py`` writes a STEER case folder from a short YAML case description: the deck (or decks), the
terrain and roughness files STEER reads, a run script and a summary. It then checks every deck it wrote with the deck
checker, ``tools/check_steer_inputs.py``, which can also be run on any deck by hand. The workflow follows the YAML
case set-up of amrTerrain (a private case set-up tool written for AMR-Wind), with STEER's own
inputs, cleaner key names and the capabilities STEER has that amrTerrain does not set up (named drives, a column
first guess, nested patches, canopy and buildings).

.. contents:: On this page
   :local:
   :depth: 1

Requirements
------------

Python 3.8 or later with PyYAML and numpy. rasterio is optional: without it, GeoTIFF files go through a built-in
reader (little-endian, the first band, strips with no compression or LZW, integer or float samples, ``GDAL_NODATA`` and
pixel-is-point); with it, any GeoTIFF that rasterio reads. A landscape GeoTIFF
(``surface.landscape``) needs rasterio; an ``.lcp`` file does not. Latitude and longitude go to UTM through a built-in
conversion (Karney's series, below 1 mm within a zone); pyproj is not needed. The deck checker needs only the
standard library.
The terrain download (``tools/fetch_terrain.py``) needs PyYAML, numpy and an internet connection. The STEER window
(``tools/steer_gui.py``) also needs PySide6 and, for its plots, matplotlib (``pip install PySide6 numpy pyyaml matplotlib``).

A first case
------------

.. code-block:: bash

   python3 tools/make_steer_case.py --example > case.yaml
   python3 tools/make_steer_case.py case.yaml
   cd flat_west && STEER=../build-rel/steer ./run.sh

``--example`` prints a starter case: wind from the west, 8 m/s at 10 m, over 4 km of flat ground. Add a
``terrain.file`` and a ``domain.center`` to move it onto real terrain:

.. code-block:: yaml

   case:
     name: butte_222
   domain:
     center: [9345., 10080.]   # in the terrain file's frame (m)
     half_width: 4000.         # m from the centre to each face
     top: 2800.                # m above the lowest point kept
   terrain:
     file: dem.tif
   mesh:
     cell_size: 50.
     layers: 40
     first_layer: 4.
   wind:
     speed: 8.
     height: 10.
     direction: 222.           # the direction the wind comes from, clockwise from north
   surface:
     roughness: 0.01

The folder ``Tests/Infrastructure/Case_Setup`` holds six more examples, each run and checked by CTest: a sweep of
directions, a nested patch, a geostrophic wind from the column (along a diagonal, and along x and y), a hill from
an ESRI ASCII grid and an upstream roughness from a regional map.

What the tool does
------------------

- **Domain and mesh.** The domain is a box around ``domain.center``. The cell counts are the nearest multiples of 8
  to the asked cell size (so the hierarchy coarsens), and ``mesh.hierarchy_levels = auto`` takes up to three levels
  as the counts allow. With ``mesh.first_layer`` the layers stretch geometrically to reach ``domain.top``.
- **Terrain.** The elevation data are cut to the domain plus a margin, thinned to no finer than half a cell,
  shifted so that the lowest point kept is z = 0 (``terrain.zero_level``) and written as ``terrain.xyz``. A
  geographic file is projected to UTM. ``terrain.border`` blends the ground to a flat band inside the lateral faces.
- **Wind.** The meteorological direction becomes ``bc.inflow_direction`` (towards, counter-clockwise from x:
  :math:`270^\circ - \text{from}`). The faces the wind enters through are ``inflow``, those it leaves through are
  ``outflow``; a face parallel to the wind is ``wind.side_faces``. With a geostrophic drive the wind turns with
  height, so the faces are chosen from the middle of the turn: the wind asked for, turned by half the drag law's
  angle :math:`\alpha = \operatorname{atan2}(B,\ \ln(u_*/(|f| z_0)) - A)` towards the geostrophic wind (clockwise
  in the northern hemisphere; :math:`A`, :math:`B` and :math:`f` below). With ``atmosphere.geostrophic_wind`` given,
  the middle is that wind's direction turned back by :math:`\alpha/2`, :math:`u_*` from the drag law, and
  ``wind.direction`` does not set the faces. No face is then a slip wall: a face parallel to the wind near the ground
  takes the flow that crosses it aloft. The faces also differ from those of the wind asked for when it is within
  :math:`\alpha/2` of an axis (11.8 degrees for 8 m/s at 10 m over :math:`z_0 = 0.03` m at 45 degrees north), where
  the wind crosses a face one way near the ground and the other way aloft. ``wind.side_faces`` has no effect and is
  refused. :math:`\alpha/2` is a rule of thumb, not the direction of the mass flux: over a 1.5 to 3 km top at 45
  degrees north the height-integrated flux turns 0.8 to 0.9 :math:`\alpha`, and at 10 degrees north, where the
  boundary layer is deeper than the domain, 6.8 degrees against :math:`\alpha/2 = 11`. A face nearly parallel to the
  wind carries little of the flow either way: from 265 degrees the 3-D run is 2.03 % off the column with the turned
  faces and 1.93 % with those of the wind asked for. Below about 15 degrees of latitude, check the faces against the
  column's table. From 270 degrees in that case, slip walls left the 3-D run up to 72 % of the top wind off the column's;
  the turned faces leave 2.0 % (``rt_case_setup_column_axis``). The log law gives
  :math:`u_* = \kappa U_\mathrm{ref} / \ln((z_\mathrm{ref} + z_0)/z_0)`, :math:`\kappa = 0.41`.
  ``wind.profile = gryning`` extends the log law to the top of the boundary layer (`Wind profile of the whole
  boundary layer`_). ``wind.profile = low_level_jet`` is a nocturnal jet (`Low-level jet`_).
  ``wind.speed_grid`` and ``wind.direction_grid`` give a wind that varies over the domain (`A wind that varies over the
  domain`_).
- **Units.** Every length is in m and every speed in m/s. A key whose unit is m or m/s also takes a number with a unit:
  ``height: 20 ft``, ``speed: 15 mph``. The units are ``m`` and ``ft`` (0.3048 m); ``m/s`` or ``mps``, ``mph``, ``km/h`` or
  ``kph``, and ``kts`` (1852 m per hour). ``case_resolved.yaml`` and the decks hold the value in m or m/s. On the command line
  ``--height``, ``--speed``, ``--top``, ``--cell-size`` and ``--roughness`` take the same (``--height 20ft``).
- **Points without data.** A domain that holds a point of the elevation raster without data is refused.
  ``terrain.fill_voids`` fills those at most that far from a point with data (`Points without data and runs that fail`_).
- **Runs that fail.** ``terrain.smooth_retries`` runs a failed run again on smoother ground (the same section).
- **Drive** (``abl.drive``, :doc:`howto`). ``inflow_only`` and ``couette`` (a moving lid at the log law's speed at
  the top) need no rotation. ``geostrophic_column`` writes a 1-D column run first: with ``atmosphere.geostrophic_wind``
  not given, the column turns and scales the geostrophic wind until the wind at ``wind.height`` is ``wind.speed``
  from ``wind.direction``. It starts from the neutral drag law,

  .. math::

     G = \frac{u_*}{\kappa}\sqrt{\left(\ln\frac{u_*}{|f|\,z_0} - A\right)^2 + B^2},
     \qquad A = 1.8,\quad B = 4.5,

  with :math:`f = 2\Omega\sin\phi` the Coriolis parameter at latitude :math:`\phi`. ``run.sh`` reads the adjusted
  ``forcing.ug`` and ``forcing.vg`` from the column's log and gives them to the 3-D run, which starts from the
  column (``init.first_guess = column``). ``geostrophic_inflow`` uses the same column for the inflow faces.
- **Potential temperature** (``abl.theta``): ``neutral``, ``capped`` (an inversion and lapse rate, solved),
  ``frozen`` (a sounding held fixed) or ``surface_flux``. ``atmosphere.inversion.shape = smooth`` rounds the corners
  of the inversion (`Mixed layer with a smooth inversion`_).
- **Roughness.** One ``surface.roughness``, or a map: ``x y z0`` points or a land-cover raster with a class table
  (ESA CCI by default, or your own mapping). The ESA CCI table is amrTerrain's with five classes moved to the
  updated Davenport classes of Wieringa (1992, *J. Wind Eng. Ind. Aerodyn.* 41, 357–368): no data (0) is refused
  or takes ``surface.roughness_map.default``; tree or shrub cover in cropland (12) is 0.25 m; flooded tree cover
  (160, 170) is 1.0 m, as the other trees; bare areas (200–202) are 0.005 m. The class codes are those of the ESA
  Climate Change Initiative Land Cover maps; thanks to ESA and the Land Cover CCI team for making them public.
  A landscape file of fuels and canopy gives the roughness, and the forest if asked (`Fuels and canopy from a
  landscape file`_).
  The inflow profile takes ``wind.upstream_roughness`` (default ``surface.roughness``), or with ``auto`` a value per
  direction from a regional map (`Upstream roughness of each direction`_).
- **Closure.** ``model.lee_setting = recommended`` writes the recommended lee setting of
  :doc:`turbulence_model` (section Recommended setting): ``turb.realizability = 0.309``, ``turb.nut_relax = 0.5``
  and the convection blend below ``model.blend_height``.
- **Nests.** Each ``nests`` entry becomes a folder ``nest_<name>`` with a patch deck at half the parent's cell size
  (refinement 2 2 1), its faces moved to the parent's nearest cell faces and at least two parent cells inside the
  parent's faces. ``run.sh`` runs the parent, then each patch with ``bc.nest_parent`` set to the parent's last
  checkpoint.
- **Sweeps.** ``wind.directions`` (a list, or ``start``, ``stop``, ``step``) writes one folder ``dir_<deg>`` per
  direction with its own deck; ``run.sh`` runs them in turn and skips those that already hold their answer
  (`Stopping and going on`_).
- **North.** Directions are from grid north, the :math:`y` axis of the case, unless ``wind.direction_north = true``.
  Those of ``wind.direction`` and ``wind.directions`` are then from true north, as station and forecast winds are
  reported, and are turned to grid north by the one angle between the two at ``domain.center_lat_lon``
  (`Latitude, longitude and true north`_). The folders of a sweep keep the directions as given (``dir_270``), and the
  tool prints the turned ones. A wind from 270 true is not along the :math:`x` axis unless the centre is on the
  central meridian, so its deck has two inflow and two outflow faces. The key is refused without
  ``domain.center_lat_lon``, with ``atmosphere.geostrophic_wind`` and ``wind.profile = table`` (their components are
  along the case's axes), and with ``wind.direction_grid``, which has ``wind.grid_north``.
- **Anything else.** ``steer_inputs`` writes STEER inputs as they are, after everything else: a key the tool also
  writes is replaced, and ``null`` removes it. They go to the 3-D decks (the run folder's and each patch's), not to
  ``column/inputs``, the 1-D column run, which has its own mesh and keys.

Every key is checked before anything is written: an unknown key, a value out of range or a combination STEER would
refuse stops the tool with a message that names the key. Nothing is written then (exit status 2).

The case folder
---------------

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - File
     - Content
   * - ``inputs``
     - The deck (``dir_<deg>/inputs`` for a sweep). Change the YAML file and write the case again, rather than this
       file.
   * - ``column/inputs``
     - The column run of a geostrophic drive.
   * - ``wind_grid/inputs``, ``wind_grid.npy``
     - With ``wind.speed_grid``: the run that writes the profile, and the factors that scale its columns to the grids.
   * - ``nest_<name>/inputs``
     - The deck of a nested patch.
   * - ``terrain.xyz``, ``roughness.xyz``
     - The ground and the roughness map, in the case frame.
   * - ``inputs_smooth<N>``, ``terrain_smooth<N>.xyz``
     - With ``terrain.smooth_retries``: the deck and the ground of each retry. ``failed_try<N>/`` holds the log of a failed try
       and the plotfiles and checkpoints that it wrote.
   * - ``slope_wind.bin``, ``inputs_slope_wind``
     - With ``slope_wind.time``: the slope wind's layer, and the deck that adds it to a solved run (:ref:`slope-winds`). That run
       writes ``slope_wind_plt*`` and ``log_slope_wind.txt``.
   * - ``vegetation.xyz``, ``canopy_height.xyz``, ``canopy_lai.xyz``
     - With ``surface.landscape``: the vegetation's height and displacement height (``x y h d``) behind
       ``roughness.xyz``, and with ``trees: canopy`` the forest's height and leaf area index.
   * - ``run.sh``
     - Runs everything in order. ``STEER=/path/to/steer`` and ``MPI="srun -n 64"`` change the executable and the
       launcher (``MPI=`` runs without one); ``./run.sh key=value ...`` passes more inputs to the 3-D runs (for
       example ``steady.max_iterations=1``). A key the deck already holds stops STEER (a key given twice); change it
       in the YAML file, with ``--set``, or with ``steer_inputs``. A direction that already holds its answer is
       skipped (below); ``RESUME=0 ./run.sh`` runs every direction. A geostrophic drive and ``wind.speed_grid`` call
       this tool from it: ``STEER_CASE_TOOL=/path/to/make_steer_case.py`` and ``PYTHON=python3`` change the path and
       the Python.
   * - ``case_summary.txt``
     - Domain, mesh, wind, notes and the deck checker's findings. With a geostrophic drive, ``run.sh`` adds a
       section "Library" after the runs (below).
   * - ``library.json``
     - Written by ``run.sh`` after the runs of a geostrophic drive (``make_steer_case.py --collect``): for each
       direction the geostrophic wind :math:`G` the column run found, the turning angle, the column's wind at
       ``wind.height``, its :math:`u_*`, and, for a neutral column, the neutral drag law's :math:`G` and angle for
       that :math:`u_*` (below).
   * - ``wind_library/``
     - Written by ``tools/make_steer_library.py build`` after the runs of a sweep: each direction's wind at heights
       above the ground, for the blend between directions (below).
   * - ``case_resolved.yaml``
     - The case description with every default filled in.

Stopping and going on
---------------------

A sweep of many directions can be stopped (a laptop closed, a job out of time) and started again: ``run.sh`` and
the window's **Run** skip each direction that already holds its answer (``run.resume = true``, the default), and
print a line for each. A direction holds its answer when

- its record ``.steer_ran`` (in ``dir_<deg>/``, or in the case folder for one direction) equals its decks now (the
  run's, ``column/inputs``, ``wind_grid/inputs``, ``inputs_slope_wind`` and each ``nest_<name>/inputs``, byte for byte), the case's data list
  ``.steer_case_data`` (the SHA-256 of each data file the tool wrote: ``terrain.xyz``, ``roughness.xyz``, the patch
  terrains, ``wind_grid.npy``, ``slope_wind.bin`` and the copied files) and the ``key=value`` arguments given to ``run.sh`` now (the window gives none); and
- the run's ``log.txt`` and each patch's end in STEER's steady verdict (``steer: steady after N iterations``) followed
  by a plotfile ``<io.plot_file><step>`` that is still there with its ``Header``; with ``slope_wind.time``, the plotfile that
  ``log_slope_wind.txt`` names is there too.

Everything else runs again: a run that stopped at ``steady.max_iterations`` (``not steady``), diverged, was stopped
or crashed; a direction whose plotfile was removed; a case written again with other settings or other terrain,
roughness or canopy files; other arguments. A case written again with the same settings and files keeps its decks
and data list byte for byte, so its finished directions stay skipped.
The whole direction runs again, its column run and patches included. When a direction starts, its old logs are
removed and then its record is written, so a direction stopped part-way never counts as finished.

``run.resume = false`` keeps the earlier behaviour, every direction run each time; ``RESUME=0 ./run.sh`` does the
same for one call (and ``RESUME=1`` skips with ``run.resume = false``); another value of ``RESUME`` stops
``run.sh``. The skip line reads ``run.sh: wind from 260 degrees: finished earlier with these decks, data files and
arguments, skipped``.

The test does not see:

- another STEER executable (``STEER=``, ``run.executable`` or a rebuild) or a data file edited by hand after the case
  was written: use ``RESUME=0`` (or ``run.resume = false``) to run again;
- an ``io.plot_file`` given as a ``run.sh`` argument, a run that writes no plotfile (``io.write_plotfile = 0``)
  an unsteady run (``steer: unsteady run ended``) and a run without a solve (``steady.stage = none``): these always
  run again.

A case folder written while the solver was called GUST (until December 2026) holds ``.gust_ran`` records and logs
with the ``gust:`` prefix, which the test does not read: its directions run again. ``--overwrite`` on such a folder
removes the files its ``.gust_case_files`` manifest lists and its ``.gust_ran`` and ``.gust_case_data`` records, as
for a folder written under the new name. A case file that names the ``gust_inputs`` section (``--set gust_inputs.*``
too) is read as ``steer_inputs``; the default case name is now ``steer_case``. Downloaded terrain tiles are kept in
``STEER_DEM_CACHE`` (else ``GUST_DEM_CACHE``), else ``~/.cache/steer/terrain_tiles``, or
``~/.cache/gust/terrain_tiles`` when only that folder exists.

A joint run's verdict (``steer: joint run: <name> steady after N joint iterations``) counts like the run's own. The
check is per direction: a patch that stopped part-way runs the direction's column and terrain runs again too.

A steady verdict is what STEER itself accepts: every residual below ``steady.residual_tol`` and four orders below
its reference, and the monitors settled, or the confidence stop when ``steady.confidence`` is set.

Starting a direction from the converged neighbouring direction was measured and is not offered. On the hill of
``Tests/Infrastructure/Library_Hill`` (2 ranks, no convection blend), 260 degrees started with ``io.restart`` from
the 265 degree checkpoint (the same inflow and outflow faces) took 128 level-0 iterations; from the usual first
guess it took 45 iterations on the coarse level and 148 on level 0, about 160 level-0 iterations of work. The
restart saved about 20 % of the work and reached the same answer: the two differ by at most
:math:`4\times10^{-5}` m/s, which is the iteration error at :math:`r = 10^{-4}` (both are within
:math:`4\times10^{-5}` m/s of the same run taken to :math:`r < 10^{-6}`). STEER refuses ``io.restart`` with the
convection blend of the recommended lee setting (``convection.hybrid_sigma_max``), and the blend moves the wind by
about 0.8 % of the reference speed at 10 m (1 % in the first cell), so the restart cannot give the recommended
setting's answer. Where the faces differ (for example 265 to 270 degrees, where the y faces change from inflow and
outflow to slip walls), the flow would first have to turn to the new faces; that case was not measured.

The geostrophic wind of each direction
--------------------------------------

A geostrophic drive runs a 1-D column for every direction before its 3-D run; each column finds the geostrophic
wind :math:`G` that gives ``wind.speed`` at ``wind.height`` from that direction. The last step of ``run.sh`` reads
what the columns left and writes ``library.json`` and a table at the end of ``case_summary.txt``
(``tools/make_steer_case.py --collect <case folder>`` does the same by hand; a second collect replaces the table).

- ``run.sh`` removes ``library.json`` before its first run, and ``--overwrite`` removes it too, so a file left
  from earlier runs never stays beside new ones.
- A failed collect does not fail ``run.sh``: the runs are done, and ``run.sh`` prints why ``library.json`` was not
  written and how to collect again.
- The collect step needs the case tool's Python packages (PyYAML and numpy). ``STEER_CASE_TOOL`` names another
  ``make_steer_case.py`` (the path written into ``run.sh`` is that of the tool that wrote it) and ``PYTHON``
  another interpreter.
- ``--collect`` reads a written case folder only; it is refused with a case file or any other option but
  ``--quiet``. Exit status: 0 written, 2 refused (nothing written).

``library.json`` holds ``format_version`` (1), ``case``, ``drive``, ``reference_wind`` (``speed``, ``height``:
the wind asked for, null when ``atmosphere.geostrophic_wind`` is given), ``conventions`` and one entry per
direction:

.. list-table::
   :header-rows: 1
   :widths: 28 72

   * - Field
     - Meaning
   * - ``direction``, ``folder``
     - The direction asked for (degrees from grid north; with ``atmosphere.geostrophic_wind``, ``wind.direction``;
       with ``wind.direction_north = true``, the turned one) and its run folder, named after the direction as given (``dir_<deg>``, or ``.`` without a sweep).
   * - ``geostrophic_wind``
     - :math:`G`: ``ug`` and ``vg`` (east and north, m/s), ``speed``, ``direction`` (degrees, from) and
       ``adjusted_by_column``. With a wind asked for, the column log's last lines ``forcing.ug = ...`` and
       ``forcing.vg = ...`` (9 digits, the values ``run.sh`` passes to the 3-D run), read only after the line
       "target wind reached" (a log without it is refused). With ``atmosphere.geostrophic_wind``, that wind, from
       the column deck.
   * - ``wind_at_height``
     - ``height`` (m), ``u``, ``v``, ``speed`` (m/s) and ``direction`` (degrees, from): the column table's wind at
       ``wind.height``, computed as STEER's column computes it to meet its target (``wind_at`` in
       ``Source/ColumnGuess.cpp``): linear in :math:`\ln(z + z_0)` between the two cell centres around the height;
       below the first centre the log law along the first centre's wind (a stratified column is refused there,
       as its profile needs :math:`\psi_m`). It must match the wind asked for to :math:`10^{-3}` and 0.06 degrees
       (STEER stops at :math:`|R - 1| < 10^{-4}`), or the table is refused as one from another run. It is the
       reference wind of the upstream flat column, not a point on the terrain. Null without a wind asked for.
   * - ``turning_deg``
     - The angle from ``wind_at_height`` to :math:`G` (degrees, counter-clockwise positive): negative in the
       northern hemisphere, where :math:`G` is turned clockwise from the wind near the ground. Null without a
       wind asked for.
   * - ``turning_from_stress_deg``
     - The angle from the wind at the first cell centre (the direction of the surface stress) to :math:`G`.
   * - ``wind_at_top``
     - The table's top level: ``height``, ``u``, ``v``. Not :math:`G`: the column's wind aloft can be
       supergeostrophic and turned from it.
   * - ``ustar``, ``inv_L``, ``surface_heat_flux``
     - From the table's header: :math:`u_*` (m/s), :math:`1/L` (1/m) and the kinematic heat flux (K m/s).
   * - ``roughness``, ``latitude``
     - The column deck's ``bc.surface_z0`` (m) and ``forcing.latitude`` (degrees): the values the column ran with,
       also when the latitude came from ``domain.center_lat_lon``.
   * - ``drag_law``
     - For a neutral column (:math:`1/L = 0` and no heat flux), the neutral drag law's ``speed`` and
       ``turning_deg`` for the column's :math:`u_*`, with ``A`` and ``B``:

       .. math::

          G = \frac{u_*}{\kappa}\sqrt{\left(\ln\frac{u_*}{|f| z_0} - A\right)^2 + B^2}, \qquad
          \alpha = \mathrm{atan2}\left(B,\ \ln\frac{u_*}{|f| z_0} - A\right),

       :math:`\kappa = 0.41`, :math:`f = 2\Omega \sin\varphi` (:math:`\Omega = 2\pi/86400` s\ :sup:`-1`,
       :math:`\varphi` the latitude), ``turning_deg`` :math:`= -\alpha` in the north and :math:`+\alpha` in the
       south. :math:`\alpha` is the angle from the surface stress, so compare it with
       ``turning_from_stress_deg``. Null for a stratified column.

A column and the drag law need not agree: the drag law's constants are empirical, and the column's turning depends
on its turbulence model, its length-scale cap (``turb.max_geom_lscale``) and its top. For 8 m/s at 10 m over
:math:`z_0 = 0.03` m at 45 degrees north (``rt_case_setup_column_axis``) the column gives :math:`|G| = 15.909` m/s
and turns 18.36 degrees from the stress; the drag law gives 15.944 m/s and 23.51 degrees.

Directions are those the wind comes from, clockwise from grid north. The neutral
column is rotation-invariant (it is solved for :math:`u + iv`), so :math:`|G|` and the turning angle are the same
in every direction to round-off; ``rt_case_setup_column_axis`` checks this from 0, 270 and 240 degrees.

Wind profile of the whole boundary layer
----------------------------------------

The log law holds in the lowest 50 to 80 m. ``wind.profile = gryning`` extends it to the top of the boundary layer
with the profile of Gryning et al. (2007), whose data are two tall masts (160 and 250 m) over flat ground. The tool
writes it as a table, ``gryning_table.dat`` in each run folder, which STEER reads as ``bc.inflow_profile = file``.

.. math::

   U(z) = \frac{u_*}{\kappa}\left[\ln\frac{z + z_0}{z_0} + s(z) + \frac{z}{M} - \frac{z^2}{2 M z_i}\right]
   \quad (z \le z_i), \qquad U(z) = U(z_i) \quad (z > z_i),

.. math::

   s = 0 \ \text{(neutral)}, \qquad
   s = \frac{5z}{L}\left(1 - \frac{z}{2z_i}\right) \ (L > 0), \qquad
   s = -\psi\!\left(\frac{z}{L}\right) \ (L < 0),

.. math::

   \psi = \frac{3}{2}\ln\frac{1 + x + x^2}{3} - \sqrt{3}\arctan\frac{1 + 2x}{\sqrt{3}} + \frac{\pi}{\sqrt{3}},
   \qquad x = \left(1 - \frac{12z}{L}\right)^{1/3}.

- :math:`u_*`: friction velocity at the ground, found so that :math:`U` is ``wind.speed`` at ``wind.height``;
  :math:`z_0`: ``wind.upstream_roughness``; :math:`\kappa = 0.41`.
- :math:`z_i`: ``wind.boundary_layer_height``. ``auto`` is the paper's :math:`0.1\,u_*/|f|`, :math:`f` the Coriolis
  parameter; the paper fits it to its neutral cases and recommends a measured height where there is one. In unstable
  air it is low: about 300 m where the paper applies 500 m.
- :math:`M`: ``wind.middle_length``. ``auto`` is the paper's fit,
  :math:`u_*/(|f| M) = [55 - 2\ln(u_*/(|f| z_0))]\,e^{-y^2/400}` with :math:`y = u_*/(|f| L)`; ``none`` is infinite.
  The paper's neutral data give about 150 m. The fit scatters: by up to a factor of about 3 for unstable air,
  usually shorter than the measured value. ``auto`` needs a latitude at least 5 degrees from the equator.
- :math:`L`: the Obukhov length. Neutral by default. With ``atmosphere.theta = frozen`` it is ``wind.obukhov_length``
  (stable only, over a sounding that rises from the ground; the wall law of the ground stays neutral);
  with ``surface_flux`` it follows from ``atmosphere.surface_heat_flux`` :math:`q` and the ground's :math:`\theta_0`,
  :math:`L = -u_*^3\theta_0/(\kappa g q)`. Where two :math:`u_*` meet the wind over a cooled surface, the larger is
  taken.
- **Turbulence.** The table holds :math:`k = u_*^2 (1 - z/z_i)^2/C_{\mu 0}^2`, the closure's equilibrium for the
  paper's friction velocity, which falls linearly to 0 at :math:`z_i`. It has no part from buoyancy.
- **Differences from the paper.** :math:`\ln((z + z_0)/z_0)`, STEER's log law, for :math:`\ln(z/z_0)`; 5 for the
  stable constant, which the paper writes as :math:`b` without a value (Dyer 1974, and STEER's wall law).
- **Refused:** :math:`L` between -50 and 10 m (outside the paper's data), an Obukhov length with ``neutral`` or
  ``capped`` air, an unstable one with ``frozen`` (nothing keeps the profile: the 10 m wind fell by 16 % in 9 km),
  ``steer_inputs`` that change a value the table was written with (``turb.Cmu0``, ``turb.kappa`` and, with a heat
  flux, the flux, gravity and ``forcing.theta0``), a geostrophic or ``couette`` drive, and ``auto`` without a latitude. Below 3 m/s at
  10 m, the paper's lowest wind, the summary says so.

**How long the profile lasts.** Change of the wind from the inflow profile, 9 km from the inflow face, over flat
ground: 8 m/s at 10 m, :math:`z_0 = 0.03` m, 100 m cells, first layer 4 m, top 1000 m, no driving force. Neutral:
:math:`z_i = 600` m, :math:`M = 150` m. Stable: :math:`L = 200` m, :math:`z_i = 300` m, :math:`M = 250` m, 1 K per
100 m held below 300 m and 0.3 K per 100 m above. Cooled: :math:`q = -0.02` K m/s, the stable case's heights. Heated: :math:`q = 0.05` K m/s,
:math:`z_i = 800` m, :math:`M = 500` m. Only the first row is in CTest (``rt_case_setup_gryning``).

.. list-table::
   :header-rows: 1
   :widths: 40 15 15 15 15

   * - Case
     - 10 m
     - 50 m
     - 100 m
     - 300 m
   * - **Neutral, gryning**
     - **0.8 %**
     - **-0.5 %**
     - **-1.4 %**
     - **-1.9 %**
   * - Neutral, gryning without the :math:`k` column
     - 3.3 %
     - 1.9 %
     - 0.9 %
     - -1.3 %
   * - Neutral, log law
     - -8.0 %
     - -6.4 %
     - -4.5 %
     - 0.0 %
   * - Stable, gryning
     - -3.7 %
     - -9.0 %
     - -9.2 %
     - 1.3 %
   * - Stable air, neutral log law
     - -26.7 %
     - -20.3 %
     - -9.8 %
     - 2.1 %
   * - Cooled, gryning
     - -0.9 %
     - -2.7 %
     - -4.0 %
     - -1.9 %
   * - Heated, gryning
     - -6.1 %
     - -4.8 %
     - -3.7 %
     - -0.7 %
   * - Heated, neutral log law
     - -2.4 %
     - -3.8 %
     - -4.0 %
     - -0.8 %

Over heated ground the log law's 10 m wind changed less than this profile's in this case.

Low-level jet
-------------

``wind.profile = low_level_jet`` is a nocturnal jet whose maximum is ``wind.speed`` at ``wind.height``. The tool writes
it as ``jet_table.dat`` in each run folder. Above a surface layer of depth :math:`z_m`, a tenth of the jet's height
:math:`z_x`, it is the solution of Shapiro and Fedorovich (2010) for the wind after the eddy viscosity drops at sunset
from :math:`K_0` to :math:`\varepsilon K_0`:

.. math::

   \frac{u + iv}{G} = 1 + (1 - W)\,\Phi(Z, T), \qquad Z = (z - z_m)\sqrt{|f|/K_0}, \quad T = |f| t,

.. math::

   \Phi = \sum_{n=0}^{\infty}\frac{I_n}{n!}\left[\varepsilon^n e^{-i(1-\varepsilon)T - in\pi/2} - e^{-in\pi/2}\right]
   - e^{-(1+i)Z/\sqrt{2} - i(1-\varepsilon)T},

.. math::

   I_0 = \operatorname{erfc}(x), \qquad
   I_n = \frac{1}{2n-1}\left[\frac{Z\,T^{n-1/2}}{\sqrt{\pi\varepsilon}}\,e^{-x^2}
   - \frac{Z^2}{2\varepsilon}\,I_{n-1}\right], \qquad x = \frac{Z}{2\sqrt{\varepsilon T}} .

Below :math:`z_m` it is STEER's wall law,

.. math::

   U(z) = \frac{u_*}{\kappa}\left[\ln\frac{z + z_0}{z_0} + \frac{5z}{L}\right].

- :math:`G`: the geostrophic wind, and :math:`K_0`: found so that the maximum is ``wind.speed`` at ``wind.height``;
  :math:`f`: the Coriolis parameter; :math:`t`: the time since sunset.
- :math:`W`: the wind at :math:`z_m` over :math:`G`, along the shear there. The paper has :math:`W = 0` at the ground and no
  surface layer; its equations are linear, so a constant :math:`W` gives a solution too, for a
  day before with the same wind at :math:`z_m`. :math:`|W|` and :math:`u_*` follow from the same speed and shear on both
  sides of :math:`z_m`. The stress is not matched there: above :math:`z_m` it is a third of the ground's for 18 m/s at
  200 m with :math:`L = 50` m, and less in a neutral surface layer.
- :math:`\varepsilon`: ``wind.jet_mixing_ratio``, 0.0001 to 0.1 (the paper's range). The default, 0.1, is the closest to
  the measured shape below.
- :math:`T`: 2.5 by default, near the strongest jet. ``wind.jet_hours`` gives :math:`t` in its place; it needs a latitude,
  and :math:`T` must be between 0.5 and :math:`\pi`, half an inertial period (the paper's range from 0; before 0.5 there is
  hardly a jet).
- :math:`L`: ``wind.obukhov_length``, with ``atmosphere.theta = frozen``. It must be at least a tenth of
  the jet's height: the wall law is not used beyond :math:`z_m/L = 1`. Without it the surface layer is neutral, which
  the summary notes. :math:`z_0`: ``wind.upstream_roughness``.
- **Direction.** The wind has one direction at all heights. The solution above turns by about 20 degrees between
  :math:`z_m` and the jet, which the table leaves out: Banta et al. (2006) found little turning on their nights with
  strong jets, and a constant eddy viscosity turns the wind more than is measured (the paper says so of unstable and
  near-neutral layers).
- **Turbulence.** :math:`k = (u_*/C_{\mu 0})^2 (1 - 0.6\,z/z_x)^2` up to the jet and a constant above: the closure's value at
  the ground, with the fall that Banta et al. measured in their least stable profiles, a quarter of all
  (:math:`\sigma_u/U_x = 0.05 - 0.03\,z/z_x`). Their value at the ground, :math:`(0.05\,U_x)^2`, is not used: the table's is
  0.6 of it for 18 m/s at 200 m with :math:`L = 50` m, 1.5 with :math:`L = 200` m and about 2 in a neutral surface layer.
  With theirs the wind after 9 km differed by less than 1 % in the first row below.
- **Refused:** a jet at or above ``domain.top`` or below 100 :math:`z_0`, a jet soon after sunset with
  very little mixing (for example :math:`\varepsilon = 0.0001` with :math:`T = 0.5`: it would be almost uniform above
  :math:`z_m`), ``surface_flux`` air, a geostrophic or ``couette``
  drive, ``wind.upstream_roughness = auto``, and ``steer_inputs`` that set ``turb.Cmu0`` or ``turb.kappa``.

**Against measurements.** With :math:`L = 40` m and :math:`z_0 = 0.03` m, :math:`U/U_x` is 0.10 (RMS) from the mean
profile of six nights of Banta et al. (their Fig. 7c, read by eye). It is fuller in the middle of the layer below the
jet: 0.86 against 0.71 at 0.47 :math:`z_x`. With a neutral surface layer the difference is larger: about 0.17 (RMS).

**How long the jet lasts.** A jet is not a steady state, and nothing drives it inside the domain. Change of the wind
from the inflow profile, 9 km from the inflow face, over flat ground: :math:`z_0 = 0.03` m, 100 m cells, first layer 4 m,
top 1200 m, a stable sounding held. Only the first row is in CTest (``rt_case_setup_jet``).

.. list-table::
   :header-rows: 1
   :widths: 40 12 12 12 24

   * - Inflow
     - 10 m
     - 50 m
     - 100 m
     - Largest wind after 9 km
   * - **18 m/s at 200 m, L = 50 m**
     - **8 %**
     - **-13 %**
     - **-13 %**
     - **18.1 m/s at 209 m**
   * - 18 m/s at 200 m, L = 200 m
     - 2 %
     - -8 %
     - -12 %
     - 18.1 m/s at 245 m
   * - 10 m/s at 120 m, L = 30 m
     - -17 %
     - -25 %
     - -5 %
     - 10.1 m/s at 136 m
   * - Neutral log law, the first row's 10 m wind and sounding
     - -45 %
     - -25 %
     - 0 %
     - no jet

In the first row the 10 m wind is 19 % above the inflow's after 4.5 km. The jet itself keeps its speed.

Mixed layer with a smooth inversion
-----------------------------------

``atmosphere.inversion`` is made of straight lines by default. With ``shape: smooth`` it is the profile of Rampanelli and
Zardi (2004) for a convective boundary layer, from the same keys:

.. math::

   \theta(z) = \theta_m + a\,\frac{\tanh\eta + 1}{2} + b\,\frac{\ln(2\cosh\eta) + \eta}{2}, \qquad
   \eta = \frac{z - h_0 - \Delta h/2}{\Delta h/3},

.. math::

   a = \Delta\theta - \tfrac{1}{2}\gamma\,\Delta h, \qquad b = \tfrac{1}{3}\gamma\,\Delta h .

- :math:`\theta_m`: ``atmosphere.reference_temperature``; :math:`h_0`, :math:`\Delta h` and :math:`\Delta\theta`: the inversion's
  ``base``, ``thickness`` and ``strength``; :math:`\gamma`: ``atmosphere.lapse_rate``.
- Away from the inversion it is on the straight profile's lines. The curve starts below the base and ends above the
  top, by five sixths of the thickness each.
- :math:`b` is the paper's Eq. 8, which gives :math:`d\theta/dz = \gamma` aloft; its Eq. 14 differs from it by a factor of 1.5, and with
  Eq. 8 the rise is :math:`a + \tfrac{3}{2}b`, not the :math:`a + b` of its Eq. 17.
- **Refused:** :math:`a < 0` (a strength below half the lapse rate times the thickness), a thickness below 1 m, and a curve that ends above
  ``domain.top``.

It has no warm layer at the ground, as the paper's has none.

Points without data and runs that fail
--------------------------------------

Both keys are off by default. They change the ground the wind is computed over, and the case summary says so.

**Points without data** (``terrain.fill_voids``, m). An elevation raster can have holes: voids of a radar survey, lakes, a
mosaic's seams. By default a domain that holds one is refused. With ``terrain.fill_voids: 300`` each point at most 300 m from
a point with data gets an elevation, and one farther away is still refused, with the number of such points. The filled
elevation :math:`z` solves Laplace's equation over the void,

.. math::

   \frac{\partial^2 z}{\partial x^2} + \frac{\partial^2 z}{\partial y^2} = 0,

with the data's elevation on its rim, on the raster's own points before they are thinned. A slope of constant steepness is
filled exactly, and no filled value is above or below the elevations on the rim: a summit or a gully inside the void is
not recovered. The distance limit is there for that reason. A void that crosses the edge of the domain is filled with the
data around the whole of it, as far as the file has them. A void of a million points takes about 20 s. A nested patch gets its parent's values. For rasters only
(``geotiff``, ``esri_ascii``, ``lcp``); the roughness and landscape files have their own rules.

**Runs that fail** (``terrain.smooth_retries``, 0 to 3). With ``terrain.smooth_retries: 2`` the case folder holds two more decks,
the same but for smoother ground. When the run fails, ``run.sh`` moves its log and the output it names to
``failed_try1/`` and run the next deck, and so on; the last failure ends the run as before. A run fails when STEER ends with an error, such as a mesh
with inverted cells, or when its verdict is ``diverged``. ``not steady`` is not a failure, and a run that is stopped (Ctrl-C, Stop) or killed is not
tried again. Any other error (a key STEER refuses, a full disk) is tried again too, and fails again.

The smoothing is that of WindNinja's momentum solver (``ninjafoam.cpp``, the master branch of firelab/windninja as read on 26
December 2026): each retry takes the mean of the ground before it over a square of 3, 3 and 5 mesh cells for the first, second
and third retry. The mean is over the raster's own points, before they are thinned; a square is rounded to whole points and is
never less than 3 of them across, so a raster coarser than the mesh is smoothed more. WindNinja does three retries by
default; here none are done unless asked for, since summits are lower and valleys shallower in the answer. The case summary
gives the height of the highest point for each retry. For a Gaussian hill of standard deviation 400 m on 250 m cells and a
raster of 10 to 30 m the three retries leave about 75, 61 and 39 % of its height. The border and the zero level stay at the first
ground's. Beside a sharp border the smoothed ground can be higher than the first; every ground is checked against
``domain.top`` and ``atmosphere.damping.start``.

The key is for a raster, one wind direction and no nests: the directions of a sweep would stand on different ground, and a library
needs one mesh. ``wind.speed_grid`` is refused too. Other ways to cure a mesh that folds are a higher ``domain.top`` and
``terrain.smoothing: btf`` or ``stf`` (:doc:`terrain_coordinates`).

A wind that varies over the domain
----------------------------------

``wind.speed_grid`` and ``wind.direction_grid`` take the place of ``wind.speed`` and ``wind.direction``: two rasters with
the wind's speed and the direction it comes from at ``wind.height``, as WindNinja's ``griddedInitialization`` reads
them and as ``make_steer_library.py`` writes them (`A wind library from a sweep`_). The wind starts the run and holds at the faces it
enters through.

.. code-block:: yaml

   wind:
     height: 10.                 # m: the height of the two grids
     speed_grid: speed.asc
     direction_grid: direction.asc
     grid_units: mph             # mps (the default), mph, kph or kts

**The grids.** GeoTIFF or ESRI ASCII, in the projection of the terrain or in latitude and longitude
(``wind.grid_coordinates``; degrees need ``domain.center_lat_lon``). The two have the same cells, and the cells cover
the domain. A cell in the domain without data, a speed outside 0 to 150 m/s, a direction outside 0 to 360 degrees and
a wind that is 0 everywhere are refused. ``wind.grid_north`` says which north the directions are measured from: true north for a
grid in degrees and the projection's north for the rest, unless given. A direction from true north is turned by the
angle between the two at each point, which needs ``domain.center_lat_lon``.

**The wind at a point.** With the speed :math:`S` and the direction :math:`\varphi` of a raster cell,

.. math::

   u = -S \sin\varphi, \qquad v = -S \cos\varphi,

and :math:`u` and :math:`v` are interpolated linearly in :math:`x` and :math:`y` between the cells' centres. Between 350 and 10 degrees
the wind is from the north. The interpolated speed is below the mean of the two speeds when the directions differ. In
the outer half of the raster's outer cells the value of the centre holds.

**In height.** Each column has the profile of a run with one wind (``log_law`` or ``power_law``), scaled to the wind of its point:

.. math::

   (u, v)(x, y, h) = (u, v)(x, y)\,\frac{P(h)}{P(h_\mathrm{ref})}, \qquad
   k(x, y, h) = k_P(h)\,\frac{(u^2 + v^2)(x, y)}{P(h_\mathrm{ref})^2},

with :math:`h` the height above the ground, :math:`P` STEER's profile, :math:`k_P` its turbulent kinetic energy and
:math:`h_\mathrm{ref}` ``wind.height``.

**The runs.** ``run.sh`` runs ``wind_grid/`` first: STEER writes the profile over the terrain on cells twice as large,
without a solve. ``make_steer_case.py --fill-wind`` then scales each column of its checkpoint, and the terrain run
reads the wind from there (``init.first_guess = nest``, ``bc.nest_parent``; :doc:`boundary_conditions`). ``run.sh``
needs Python with PyYAML and numpy for that step (``PYTHON=...``).

**The faces.** A face the wind leaves through at every point is an outflow face. The other faces hold the grids' wind
(``nest``). So two uniform grids and a wind oblique to the faces give the faces of the run with one wind. Along an axis the two side
faces hold the wind in place of a slip wall.

The grids' wind need not bring in as much air as it takes out. With an outflow face, that face takes what comes in, and the
wind there is not the grids'. The notes of ``case_summary.txt`` give the difference when it is above 10 % of the inflow. In one trial, with
:math:`u` falling from 8 to 4 m/s across the domain, the solved wind left at 8 m/s. Without an outflow face, STEER changes
the wind through every face by one value for all heights, which matters most near the ground, where the wind is
lightest. The notes estimate it at ``wind.height`` over flat ground, ``log.txt`` has the value STEER used, and the case is refused when the estimate is above 25 % of the
faces' mean speed.

**Without a solve.** ``solver.mode: mass_consistent`` (`Fast wind without a solve`_) stops after the mass-consistent
adjustment. All four faces are then outflow faces, through which the adjustment may change the flow.
``Tests/Infrastructure/Case_Setup/wind_grid_adjust.yaml`` reaches the same deck through ``steer_inputs``, with each key
that STEER refuses without a solve removed by hand.

**Limits.**

- Neutral air, ``wind.drive = inflow_only``, one ``wind.upstream_roughness`` for the profile, and
  ``model.length_scale_cap`` 100 m. Buildings, ``solver.grid_sequencing``, ``mesh.hierarchy_levels`` and
  ``mesh.hierarchy_ratio`` are refused: the run has one level, and starts slower than a sequenced one. A nested patch
  (``nests``) works: it starts from the terrain run's checkpoint.
- ``steer_inputs`` go to the terrain run and its patches, not to ``wind_grid/``. The keys ``bc.inflow_*`` are refused.
- The grids give the faces' wind, not a force in the domain: inside, the solve finds the steady flow that goes with the faces
  and the ground, and may move away from the grids.
- A calm patch of the grids on a face the wind enters through may have no steady state.
- A wind that turns around a point inside the domain may have no steady state. One such trial (4 m/s across a
  vortex of 4.5 m/s per km, 2.4 km wide) stayed at a residual of 5e-4. ``log.txt`` says ``not steady``.

Measured on 48 × 48 × 24 cells over a 137 m hill (8 m/s from 240 degrees at 10 m), two uniform grids against the run with one
wind:

.. list-table::
   :header-rows: 1

   * - Case
     - Largest difference (m/s)
     - RMS (m/s)
     - Iterations (one wind, grids)
   * - Flat, log law
     - 6e-7
     - 1e-8
     - 126, 145
   * - Flat, power law
     - 5e-7
     - 1e-8
     - 128, 126
   * - Hill
     - 0.005
     - 0.0006
     - 109, 124
   * - Hill without a solve, :math:`u` and :math:`v`
     - 0.008
     - 0.001
     - none

From 270 degrees, along an axis, the largest differences are 0.03 m/s (flat) and 0.09 m/s (a 100 m hill), as the side
faces are not slip walls.

The hill's difference is that of the wind interpolated from cells twice as large. Without a solve, :math:`w` in the lowest
layer of the plotfile also differs (up to 0.36 m/s): the two starts fill the layer below the ground in different
ways, which enters :math:`w` on the ground, not the flow through it.

.. _hourly-runs:

One run for each forecast hour
------------------------------

``tools/make_forecast_runs.py`` starts one run from each hour of a weather forecast, with the model's 10 m wind as it
varies over the domain (`A wind that varies over the domain`_), and writes one ``.atm`` file of the hours. The models are
those of ``make_steer_library.py forecast``, your own WRF files among them
(:ref:`Forecast hours of a weather model <library-forecast>`).

.. code-block:: bash

   python3 tools/make_forecast_runs.py write site.yaml --model hrrr --cycle 2026-08-14T12 --hours 6 18
   STEER=/path/to/steer MPI="mpiexec -n 8" ./site_hrrr_20260814T12Z/run.sh
   python3 tools/make_forecast_runs.py collect site_hrrr_20260814T12Z --utc-offset -6 \
       --grids fire --height 6.096 --speed-units mph --report hours.csv

``site.yaml`` is a case description of ``make_steer_case.py``, placed by ``domain.center_lat_lon``. Its ``wind.speed``,
``wind.direction``, ``wind.directions`` and ``wind.direction_north`` are not used, and a note says so. ``wind.height`` is 10 m, the height of the
models' wind; another value is refused. The refusals of a gridded wind hold here too: neutral air,
``wind.drive: inflow_only``, no buildings. Nested patches are refused.

.. list-table::
   :header-rows: 1
   :widths: 30 20 50

   * - Option of ``write``
     - Default
     - Effect
   * - ``--model``, ``--cycle``, ``--hours``, ``--wrf-files``, ``--grib-dir``
     - as for ``forecast``
     - The hours, as for ``make_steer_library.py forecast``.
   * - ``--out DIR``
     - ``<case>_<model>_<cycle>`` in ``case.output_dir``
     - The folder of the runs.
   * - ``--set section.key=value``
     - none
     - Any key of the case description, as for ``make_steer_case.py``; repeatable.
   * - ``--overwrite``
     - off
     - Writes into a folder that is not empty. Folders of hours that are no longer asked for stay there unused, and a note
       names them.
   * - ``--skip-refused``
     - off
     - Leaves out the hours whose wind is refused, and names them. Without it, one such hour refuses all.

.. list-table::
   :header-rows: 1
   :widths: 30 20 50

   * - Option of ``collect``
     - Default
     - Effect
   * - ``--utc-offset`` or ``--time-zone``
     - one is required
     - The local clock, as for ``forecast``.
   * - ``--grids DIR``, ``--height``, ``--speed-units``, ``--prefix``, ``--prj``, ``--cloud-cover``
     - none
     - The ``.atm`` file and its grids, as for ``forecast``. No library is needed: the runs are read at ``--height``.
   * - ``--report FILE.csv``
     - none
     - The printed table: the times, the run's status and iterations, the number of the model's points; at 10 m, the
       model's mean speed, the speed and direction of its mean wind vector, those of the run over the same cells before the factor, and the
       rms misfit; then the factor and the misfit with it (m/s; degrees from grid north).
   * - ``--no-scale``
     - off
     - Takes the wind as the runs gave it, and adds ``_unscaled`` to the default file names. Without it, each hour's wind is multiplied by the one factor that brings it closest
       to the model's 10 m wind.
   * - ``--skip-refused``
     - off
     - Leaves out the hours that are not finished, not steady or without a factor, and names them. Without it, one such hour refuses all.

*What is written.* The folder holds ``hour_006/`` and so on, one case folder each (``hour_002h45/`` for an output between
two hours); ``winds/``, the two rasters of each hour and the model's points; ``run.sh``, which runs the hours one after
the other and skips those that are steady already (an hour without a solve is run again); and ``forecast.json``, the list of the hours. The case is checked before the
model's files are read, and every hour's wind before a folder is written.

*From the model's points to the rasters.* The wind is turned to grid north and interpolated linearly between the four
points of the model's grid around each raster cell. The raster's cells are an eighth of the model's spacing, or one cell
of the mesh when that is larger. When the model's points are closer than that, a raster cell has the mean of several such
values at even places in it, at most one spacing of the model apart. A domain that the model's points do not cover is refused.

*Which of the two routes.* The library makes its runs once and then serves any forecast in seconds, with one regional
wind per hour. This route makes a run for every hour and holds the model's wind at the faces the air enters through. Use
it when that wind differs from one side of the domain to the other. It need not be closer to the model inside the domain.
The library fits its speed and direction to the model's wind over the whole domain. A run of this route is held to it only at the
faces the air enters through, and the solve then finds its own wind over the ground. One factor on the speed is fitted afterwards.

*One factor per hour.* ``collect`` multiplies the wind of each hour by one factor, at every point and height:

.. math::

   f = \frac{\sum_i \mathbf{m}_i \cdot \mathbf{r}_i}{\sum_i \mathbf{r}_i \cdot \mathbf{r}_i}

- :math:`\mathbf{m}_i`: the model's 10 m wind at its point :math:`i`; :math:`\mathbf{r}_i`: the run's mean 10 m wind over that
  point's cell. This :math:`f` gives the least rms misfit. It changes the speed and not the direction.
- The run is neutral and driven by its inflow alone, so its wind is proportional to the inflow's. No new run is needed: for the
  HRRR foothills and storm hours below, runs with the inflow times :math:`f` differ from the scaled runs by at most 0.008 m/s at 10 m.
- The table and the report give the factor and the misfit with it, next to the run's own wind and misfit. A note names an hour
  whose factor is above 1.5 or below 1/1.5.
- The factor is fitted to the points the misfit is taken at. A lower misfit is closer to the model, not to a measurement.
- ``--no-scale`` writes the wind as the run gave it, in files whose default names end in ``_unscaled``. Without it, two kinds
  of hour are refused: a run that is calm or more than about 60 degrees from the model's wind, and a run with a force that
  does not grow with the wind. ``steer_inputs`` or an argument of ``run.sh`` can add one: ``forcing.gravity``,
  ``forcing.coriolis``, ``forcing.geostrophic``, ``forcing.pressure_gradient`` or its file, ``abl.theta`` other than
  ``neutral``, ``abl.drive`` other than ``inflow_only``.

.. list-table:: One hour each: 9.6 by 8 km, 200 m cells, 10 m wind in m/s, rms misfit to the model
   :header-rows: 1
   :widths: 30 13 13 11 9 12 12

   * - Hour
     - Model, mean vector
     - This route, mean vector
     - Misfit
     - Factor
     - Misfit, scaled
     - Library, misfit
   * - HRRR, plain, strong wind
     - 14.7
     - 13.4
     - 1.35
     - 1.093
     - 0.52
     - 0.65
   * - HRRR, foothills, spring afternoon
     - 12.7
     - 10.6
     - 2.63
     - 1.184
     - 1.75
     - 1.84
   * - The same, without a solve
     - 12.7
     - 12.3
     - 1.39
     - 1.028
     - 1.34
     - 1.84
   * - HRRR, downslope windstorm
     - 21.7
     - 16.1
     - 6.67
     - 1.322
     - 4.14
     - 2.12
   * - WRF with 111 m cells, the same storm
     - 16.6
     - 13.9
     - 6.95
     - 1.066
     - 6.88
     - 5.47

The library leaves out the outer half cells of the domain, so the two routes compare a few points more or less. The wind of the WRF
domain scatters by 4.9 m/s about its own mean vector: there, one constant wind is closer to the model than either route. A
factor does not help where the pattern differs and not the speed, as in that hour.

*Why the solved runs are slower.* Before the factor they were 9 to 26 % slower than the model inside the domain. The three
HRRR hours were run again with three changes, each on top of the one before. The foothills and storm hours were also run on flat
ground, where they lost only 2 to 3 points less, so the terrain is not the main cause.

.. list-table:: The run's mean wind below the model's, in % of the model's, and what each change gave back
   :header-rows: 1
   :widths: 52 16 16 16

   * - Change
     - Plain
     - Foothills
     - Storm
   * - 1. The model's wind held at the outflow faces too, its net outflow removed
     - -0.5
     - 8.2
     - 8.8
   * - 2. ``turb.max_geom_lscale`` 3000 m, not 100 m, in the run and in the inflow's k
     - 6.5
     - 5.6
     - 6.7
   * - 3. The 10 m wind read along a logarithm
     - 3.7
     - 3.6
     - 3.5
   * - Left
     - -1.1
     - -1.0
     - 6.8
   * - Total, before the changes
     - 8.6
     - 16.3
     - 25.8

- *The outflow faces.* In the foothills and the storm the model's 10 m wind takes 7 % more air out of the domain than it brings
  in; on the plain, 1 % less. The run applies that wind's pattern at every height and keeps its mass, so an outflow face lets
  out only what comes in, and the wind slows. In the storm it is about 5 to 10 % below the pattern at 1000 to 2000 m too. Holding all four faces makes STEER
  take the net outflow out evenly, which brings 3 to 4 % more air in: that alone gives 5.3 of the 8.2 points and 3.7 of the 8.8.
- *Behind the inflow face.* The inflow is a logarithmic profile, and nothing drives the flow inside the domain. The profile
  keeps its shape only if the mixing length grows with height all the way up. ``turb.max_geom_lscale`` holds it at 100 m, so the
  air above gives the ground less momentum than friction takes. Over flat ground a uniform wind falls from 0.95 of the
  inflow's in the first sixth of the domain to 0.87 in the last, over 9.6 km. With 3000 m it stays at 0.97, which is the
  reading alone. Such a value is a test and not a recommendation: it changes the mixing of the whole boundary layer. The runs of
  a wind library lose the same share; its fit takes it up in the speed.
- *The reading.* The cell centres are at 5 and 15 m in these meshes, and the wind follows a logarithm between them. A thinner
  ``mesh.first_layer`` makes this smaller: about 1 point with 5 m. It grows with the roughness, which is 0.05 m here.
- What is left in the storm was not separated.

These three changes are not options of the tool. The first one makes the storm's scaled misfit larger, 5.5 m/s in place of 4.1.

In the WRF hour the mean speed rises from 10 m/s in the west to 19 m/s in the middle of the domain, which a neutral run that is
held at the faces does not follow. ``solver.mode: mass_consistent`` stops after the mass-consistent adjustment and stays
closer to the model (`Fast wind without a solve`_); the table then says ``no solve``.

*Limits.*

- Each hour is a steady run of its own, in neutral air. The limits of ``forecast`` hold here too.
- The factor corrects the speed, not the pattern. Read the misfit with it before you use the wind.
- Where the two patterns differ, the factor of least misfit leaves the mean wind below the model's: 14.8 of 16.6 m/s in the WRF
  hour, 21.3 of 21.7 m/s in the HRRR storm.
- One factor holds for all heights. It is fitted at 10 m.
- The scaled misfit says little with few points: the HRRR hours above have 6 to 9. With one point (fewer than four in the
  domain) it is 0 whatever the run's speed was, and shows the direction only.
- An hour may have no steady state. In the second output of the WRF storm, 45 minutes later, the residual swung between 1.4e-4 and
  1.2e-3 until the run was stopped after 4900 iterations. Such a run goes on to ``solver.max_iterations``; a lower value saves time.
- When no face is an outflow face, an hour with much more air in than out, or out than in, is refused
  (`A wind that varies over the domain`_). So is a calm hour.
- Each hour's folder holds its own copy of the terrain.

.. _station-runs:

A run from weather stations
---------------------------

``tools/make_station_run.py`` starts a run from the winds of weather stations and, when asked, changes the driving wind
until the run is as close to them as one speed factor and one turn can bring it. Each step is a full solve.

.. code-block:: bash

   python3 tools/make_station_run.py write site.yaml --stations stations.csv --station-time 2026-08-14T21:00 \
       --hold-out RIDGE --set run.executable=/path/to/steer
   python3 tools/make_station_run.py match site_stations --report stations_out.csv

``site.yaml`` is a case description of ``make_steer_case.py``. Its ``wind.speed``, ``wind.direction``,
``wind.directions``, ``wind.direction_north`` and ``wind.side_faces`` are not used, and a note says so. ``wind.height`` is 10 m when it is left out. The station
file is that of :ref:`make_steer_library.py fit <library-stations>`; a station may be at any height from the first cell
centre up, with no list of heights to keep.

``make_steer_library.py fit`` finds one wind from a finished library in seconds. Use it first. This tool is for a case
without a library, or for stations whose winds differ from one side of the domain to the other.

.. list-table::
   :header-rows: 1
   :widths: 30 20 50

   * - Option of ``write``
     - Default
     - Effect
   * - ``--stations``, ``--station-time``, ``--max-gap``, ``--station-units``
     - as for ``fit``
     - The reports and the time they are taken at.
   * - ``--drive``
     - ``spread``
     - ``spread``: the stations' winds spread over the domain, through ``wind.speed_grid``. ``one``: their mean, as
       ``wind.speed`` and ``wind.direction``.
   * - ``--distance-power P``
     - 2
     - The weights of ``spread`` are :math:`1 / d^P` of the distance (above 0, at most 10). Refused with ``--drive one``.
   * - ``--hold-out NAME ...``
     - none
     - Stations that are only compared: they enter neither the start nor the matching.
   * - ``--out DIR``
     - ``<case>_stations`` in ``case.output_dir``
     - The folder of the runs.
   * - ``--set section.key=value``
     - none
     - Any key of the case description, as for ``make_steer_case.py``; repeatable.
   * - ``--overwrite``
     - off
     - Writes into a folder that is not empty.

.. list-table::
   :header-rows: 1
   :widths: 30 20 50

   * - Option of ``match``
     - Default
     - Effect
   * - ``--max-runs N``
     - 6
     - The most runs, those already made among them (1 to 20).
   * - ``--no-run``
     - off
     - Writes the next step and stops. Run its ``run.sh`` (on a cluster, say), then ``match`` again.
   * - ``--report FILE.csv``
     - none
     - The station table of the closest run (m/s; degrees from grid north). Also an option of ``compare``.

``compare`` prints the misfit of the finished runs and runs nothing. The exit status is 0 when done, 1 when ``match`` has not
settled or a step waits for its run, and 2 when something is refused.

*What is written.* ``step_00/`` is a case folder that starts from the stations, usable without ``match``. ``match`` runs it
as ``make_steer_case.py --run`` does, with the case's ``run.executable``, ``run.ranks`` and ``run.mpi_launcher``, and adds
``step_01/`` and so on. A finished step is not run again. ``winds/`` holds the rasters, ``case.yaml`` the
case description and ``station_run.json`` the stations and the driving wind of each step.

*The start.* The wind of a station at the height :math:`h` is multiplied by :math:`P(z_r) / P(h)`:

.. math::

   P(z) = \ln\frac{z + z_0}{z_0} \;\text{(log law)}, \qquad P(z) = z^{\alpha} \;\text{(power law)}

- :math:`z_r`: ``wind.height``; :math:`z_0`: the upstream roughness; :math:`\alpha`: ``wind.power_law_exponent``, or 0.14.
- With ``spread``, :math:`u` and :math:`v` at a point are the mean of the stations' with the weights :math:`1 / d^P`. A site
  keeps its own wind. The rasters have the mesh's cell size.
- Sensors within 1 m of each other in plan (a mast) are averaged into one site.
- This step knows nothing of the ground: a station on a ridge raises the wind around it. The solve then finds its own
  wind inside the domain, which is what the matching corrects for.

*The matching.* The driving wind is multiplied by a factor :math:`c` and turned clockwise by :math:`T`, the same everywhere.
Neutral air driven by its inflow alone has, at the stations and with winds written as :math:`u + i v`,

.. math::

   \mathbf{r} = c\, e^{-iT}\, \mathbf{G}(T)

- :math:`\mathbf{r}`: the run's winds at the stations; :math:`\mathbf{G}`: those of a run with :math:`c = 1`, turned back by
  its :math:`T`. Over flat ground it does not change with :math:`T`.
- After one run :math:`\mathbf{G}` is taken as constant, after more as linear in :math:`T` through the closest run and its
  nearest neighbour. The next step is the :math:`c` and :math:`T` with the least sum of squared vector differences
  over the stations used, with :math:`T` within 90 degrees of the first run. Later it stays within 30 degrees of the closest
  run, or within five times the turn between the two runs when that is less (at least 5 degrees).
- It has settled when that step is within 0.5 degrees and 0.5 % of a run already made that is the closest, or is behind it by at
  most 1 % of the stations' rms wind. A step that would repeat a worse run goes halfway back to the closest. The answer
  is the closest run made.
- The scaling with :math:`c` is exact without a solve. A solve's damping layer near the top has a fixed rate, so
  :math:`\mathbf{G}` changes by 0.1 % for half or twice the wind and by 0.4 % for a fifth of it, over the hill below.
- With ``--drive one`` the side faces are walls for a wind exactly along x or y, and open a little off it. The wind at a
  station can then jump by up to 2 %, and so can the match near those directions.
- Every station counts the same, at its own height.

.. list-table:: Winds at four stations sampled from a known run, one held out: a 150 m hill, 75 m cells, 8 m/s
   :header-rows: 1
   :widths: 40 10 25 25

   * - Case
     - Runs
     - Driving wind, off by
     - Held-out misfit, of 8 m/s
   * - One wind
     - 2
     - 0.07 %, 0.09 degrees
     - 0.13 %
   * - One wind, ``solver.mode: mass_consistent``
     - 2
     - 0.38 %, 0.28 degrees
     - 0.61 %
   * - A spread wind, 0.8 of the start and turned by 15 degrees
     - 3
     - 0.04 %, 0.00 degrees
     - 0.02 %

These stations have no error, and the runs that made them are the model itself. The table shows that the search finds the
wind, not how close a run comes to real stations. No comparison with measured stations has been made with this tool.

*Limits.*

- Two numbers are fitted, not the pattern: stations that differ because of the weather or of a valley the mesh does not
  hold keep their misfit. The solution is not nudged at the stations.
- The search is local. Where a valley turns every wind along itself the stations barely fix the driving direction: ``match``
  may settle on a wind that is not the closest of all directions, or not settle. For such a site
  use a library, which looks at every direction.
- The misfit of the stations used does not test the run. Hold one out. One station alone is met by the two
  numbers, whatever the run.
- Neutral air, ``wind.profile`` ``log_law`` or ``power_law``, ``wind.drive: inflow_only`` and a numeric
  ``wind.upstream_roughness``. Refused: ``nests``, ``slope_wind``, ``stability``, ``terrain.smooth_retries``, ``wind.height_above: vegetation``,
  wind grids of the case's own, and ``steer_inputs`` of the namespaces ``abl``, ``bc``, ``forcing``, ``mesh`` and ``terrain``
  (an immersed ground among them). A step run by hand with an argument of ``run.sh`` that can change the wind is refused too.
- A station below the first cell centre or above the last is refused before anything is solved; with
  ``terrain.smoothing`` ``stf`` or ``sullivan`` this shows only after the first run, and a note says so. A station outside the domain is left
  out and named. The reports are not checked for quality, and nothing is downloaded.
- For ``.atm`` files and grids, run a sweep of the matched wind, or build a library.

Mesh presets
------------

``mesh.preset`` takes the place of ``mesh.cell_size``. It asks for a number of horizontal cells, so the same word fits a small and a
large domain. The numbers and the rule are those of WindNinja's mass-conserving solver (``src/ninja/mesh.cpp`` of `firelab/windninja
<https://github.com/firelab/windninja>`_; we thank its authors at the USDA Forest Service):

.. math::

   \Delta x = \frac{X + Y}{2\sqrt{N}},

with :math:`X` and :math:`Y` the lengths of the domain and :math:`N` the number of cells asked for. The counts then go to the nearest
multiples of 8, as for ``mesh.cell_size``.

.. list-table::
   :header-rows: 1

   * - ``mesh.preset``
     - :math:`N`
     - Cells of a square domain
     - Largest growth of the layers
   * - ``coarse``
     - 4000
     - 64 × 64
     - 1.2
   * - ``medium``
     - 10000
     - 104 × 104
     - 1.15
   * - ``fine``
     - 20000
     - 144 × 144
     - 1.1

A long domain gets fewer cells, :math:`4XY/(X+Y)^2` of these: 3520 with ``coarse`` when it is twice as long as wide, 960 (120 × 8) when it
is 20 times as long. Below 24 cells on a side a note says so.

The layers are STEER's own choice, not WindNinja's: the first is 4 m thick and each is thicker than the one below by at most the factor
in the table. With ``mesh.layers`` alone given, that number of layers grows from 4 m to the top, by
whatever factor that takes. With ``mesh.first_layer`` or ``mesh.stretch_ratio`` given, the preset sets the horizontal cells alone, and the
vertical keys mean what they mean without a preset. ``domain.top`` is at least 40 m with the preset's layers.

A preset fixes the number of cells, not the accuracy. Over a 16 km domain ``coarse`` has 250 m cells, which smooth out any hill narrower
than about 1 km. For a result to rely on, choose ``mesh.cell_size`` from the terrain and compare two sizes.

Fast wind without a solve
-------------------------

``solver.mode: mass_consistent`` stops after the mass-consistent adjustment: the inflow profile is laid over the terrain and changed
as little as possible to conserve mass (``init.projection``), like WindNinja's mass-conserving solver. The deck has
``steady.stage = none``. The result is the plotfile ``fast_plt00000``; no iterations
follow.

.. code-block:: bash

   python3 tools/make_steer_case.py case.yaml --fast --mesh-preset coarse --name butte_fast

The steady solve of the same case starts from the same wind when it has no grid sequencing. (Two exceptions: with a gridded wind all
four faces are outflow faces here, and the turbulence energy always takes the 100 m length cap, whatever ``model.length_scale_cap`` is.) It has no wakes, no separation and no pressure or friction forces, so the lee of a hill is where it differs
most from the solve.

Measured over Big Southern Butte (Idaho): 16 km square, a relief of 785 m, 8.3 m/s at 3 m from 222 degrees, z0 = 0.01 m, the wind at
10 m above the mesh's ground more than 2 km from the faces. The lee is 500 to 3000 m behind the highest cell and 2.4 km wide, and the
upwind area is its mirror image. "Weight 1" is ``solver.initial_blend: [1, 1]``. The case has ``domain.center: [9345., 10080.]`` in the
frame of the 30 m elevation file, ``half_width: 8000.``, ``top: 2800.`` and defaults elsewhere; the winds are interpolated in the logarithm
of the height. With 250 m cells they depend on where the cells fall on the hill, so another centre gives other values: 23.2 and 14.9 m/s at
the highest cell, without and with a solve, in one trial.

.. list-table::
   :header-rows: 1

   * - Wind at 10 m (m/s)
     - Upwind mean
     - Highest cell
     - Lee mean
     - RMS from the solve
   * - ``coarse``, no solve
     - 8.0
     - 21.9
     - 8.3
     - 1.9
   * - ``coarse``, no solve, weight 1
     - 9.1
     - 17.7
     - 9.4
     - 2.0
   * - ``coarse``, solved
     - 8.3
     - 16.0
     - 3.1
     -
   * - ``medium``, no solve
     - 8.2
     - 23.6
     - 7.9
     - 2.1
   * - ``medium``, no solve, weight 1
     - 9.2
     - 19.2
     - 9.1
     - 2.1
   * - ``medium``, solved
     - 8.3
     - 15.8
     - 3.1
     -

The lee is where the missing solve matters: the wind there is more than twice the solve's with either weight. On the summit much of the
excess comes from the weight. The meshes differ less: 0.5 m/s RMS between ``coarse`` and ``fine`` without a solve, and 0.6 m/s between
``coarse`` and ``medium`` solved. These numbers compare two STEER runs, not a run with measurements.

- **Not WindNinja's numbers.** ``solver.initial_blend`` is 1 in the horizontal and 0.5 in the vertical, STEER's default for the start of a
  solve; WindNinja's neutral air has 1 in both (``solver.initial_blend: [1, 1]``), and 0.5 is within its slightly stable range. WindNinja also gives each column the roughness of its own ground. Here
  the profile has one roughness, ``wind.upstream_roughness`` (default ``surface.roughness``), and a ``surface.roughness_map`` does not
  change the wind.
- **One file for both.** Keys that act in the solve alone (``model``, ``solver``, ``atmosphere.damping``, ``mesh.hierarchy_levels``,
  ``output.turbulence_plotfile``) stay out of the deck. The ones the file gives are listed in ``case_summary.txt``.
  ``model.tke_floor`` still acts in the table of ``wind.profile: gryning`` or ``low_level_jet``.
  The checks on their values stay: a value refused in a steady case is refused here too.
- **Output names.** The run writes ``fast_plt00000`` (and ``fast_chk00000`` with ``output.checkpoint``), and running it again
  replaces them. A solved run's plotfiles in the same folder stay; ``tools/steer_plot.py`` then asks for the plotfile to draw.
- **Refused**, since the result would be another flow: ``wind.drive`` other than ``inflow_only``, ``atmosphere.theta`` other than
  ``neutral`` (so also the stable forms of ``wind.profile``), ``surface.canopy``, ``surface.buildings``, ``nests``, and ``steady.stage``,
  ``init.projection`` and ``init.first_guess`` in ``steer_inputs``.
- **High terrain.** The ground may come closer to ``domain.top`` than in a solved run, which has a damping layer there. Above 70 % of the
  top a note says so: the wind over the summit is then too fast, or the adjustment does not converge and STEER stops.
- **Other ``steer_inputs``** go to the deck as they are. STEER refuses the ones that need a solve, and the deck checker names them.
- **No verdict.** ``log.txt`` has no ``steady`` line, as nothing is iterated. ``run.sh`` therefore runs every direction again instead of
  skipping the finished ones, and ``make_steer_library.py build`` refuses the folder: a wind library, with its ensembles and
  WindNinja-format grids, needs solved runs.
- **Ranks.** STEER gives each rank whole boxes of up to ``mesh.max_grid_size`` cells a side. ``coarse`` over a square is one box of 64 ×
  64, so a second rank has nothing to do; set ``mesh.max_grid_size: 32`` for up to four.

.. _stability-from-time:

Stable or unstable air from the date and the clouds
---------------------------------------------------

The air is warmed by sunlit ground and cooled by the ground at night. Without further keys STEER's air is neutral at any hour.
``stability.time`` sets the temperature of the arriving air, and at night the shape of its wind profile, for one moment.

.. code-block:: yaml

   domain:
     center_lat_lon: [40., -105.]
   wind: {speed: 4., height: 10., direction: 270.}
   stability:
     time: 2026-07-15 14:00      # local time
     utc_offset: -6              # local time less UTC, hours
     air_temperature: 26.        # degrees C, near the ground
     cloud_cover: 0.3            # optional

``case_summary.txt`` gives the sun's height, the class, the heat flux, and each key the tool set.

**Method.** All of it is in ``tools/steer_case/stability.py``, on level ground at the domain's centre.

#. *Kind of air.* The Pasquill class follows from the sunlight :math:`Q_s` on the ground (the formula of :ref:`slope-winds`), the
   cloud cover and the wind at 10 m. That wind follows from ``wind.speed`` by the neutral log law while the sun is up, and by the
   log law of stable air at night. The table is WindNinja's:

   .. list-table::
      :header-rows: 1

      * - Sunlight, W/m²
        - Class, and the 10 m wind (m/s) from which it holds
      * - over 600
        - A; AB from 2; B from 3; C from 5
      * - over 350, up to 600
        - AB; B from 2; BC from 3; CD from 5; D from 6
      * - over 0, up to 350
        - B; C from 2; D from 5
      * - none, cloud over 0.5
        - E; D from 3
      * - none, cloud up to 0.5
        - F; E from 3; D from 5

   A to CD are unstable air, D is neutral, E and F are stable.
#. *Strength.* The ground's heat flux :math:`Q_h` is that of :ref:`slope-winds`, for level ground. At night the same equations give
   the Obukhov length :math:`L`; here they take the wind as it is given, without a least value.
#. *Keys.* The tool sets keys the case description already has. A case that gives them by hand has the same deck.

   .. list-table::
      :header-rows: 1

      * - Air
        - Keys the tool sets
      * - neutral
        - none
      * - unstable
        - ``atmosphere.theta: surface_flux`` and ``atmosphere.surface_heat_flux`` :math:`= Q_h/(\rho c_p)`. The wind profile stays the
          log law, or ``gryning`` where the case asks for it and the wind is strong enough (:math:`L` of -50 m or further from 0;
          6.4 m/s at 10 m in the example above).
      * - stable
        - ``wind.profile: gryning``, ``wind.obukhov_length`` :math:`= L`, ``atmosphere.theta: frozen`` and ``atmosphere.sounding``: the
          surface layer's temperature up to :math:`z = L`, then 0.01 K/m up to 1000 m and 0.0033 K/m above.

Around sunrise and sunset the sun is up while the ground still cools the air; the class and the heat flux then disagree. The air is then
neutral, and the summary says so. The same holds over ground that reflects most of the sunlight, such as snow, and on a warm cloudy night.

A nested patch (``nests``) holds the temperature of its parent, or has the same heat flux.

**Limits.**

- *Stable air: the wind near the ground does not keep its profile.* It grows on its way from the inflow face, as the closure mixes
  more than the profile's stability allows. Over flat ground, with z0 = 0.03 m, 100 m cells and a first layer of 4 m:

  .. list-table::
     :header-rows: 1

     * - ``wind.speed`` at 10 m
       - :math:`L`
       - 10 m wind after 2, 6 and 9 km
       - Change after 9 km at 10, 50 and 100 m
     * - 3 m/s
       - 13 m
       - 4.7, 5.2, 5.0 m/s
       - +65 %, -1 %, -12 %
     * - 4 m/s
       - 33 m
       - 4.9, 5.6, 5.6 m/s
       - +39 %, +9 %, -5 %
     * - 4.9 m/s
       - 63 m
       - 5.3, 5.7, 5.6 m/s
       - +14 %, +2 %, -4 %

  A wall law with the ground's cooling, with the temperature held or solved, gave rises of 15 to 66 %. Read the wind near the ground
  of such a run as an upper estimate over open ground.
- *Stable air: no buoyancy force.* The temperature is held at each height above the ground. It weakens the turbulence and does not push
  the wind: no air blocked by or led around a hill, no lee waves, and no cold air that drains down a slope. Over a smooth hill 200 m
  high, 3 to 4.9 m/s became steady in about 160 iterations. Over a plateau of 300 m with an edge of 8.5 degrees, 4 m/s did not in 1500.
- On a clear night with little wind :math:`L` is shorter than 10 m, where the data of the wind profile end. The case is then not
  written. ``stability.very_stable: limit`` takes the air of 10 m, and the summary gives both lengths. Over z0 = 0.03 m under a clear sky at
  20 °C this is so for 2.5 m/s at 10 m, and not for 4 m/s. The message names the least wind. With the wind given at 100 m or
  higher, the profile itself needs more wind than :math:`L` does (12.1 m/s at 200 m). With 2 m/s given at 50 m or higher, ``limit``
  may be refused too; the message then leaves it out.
- Stable air needs ``mesh.hierarchy_levels`` of 2 or more, as any ``atmosphere.theta: frozen`` does.
- With less than 2 m/s at 10 m the run may not become steady, and the summary says so. Over a hill 200 m high, with 100 m cells, a heat
  flux of 0.18 K m/s gave steady runs with 2 m/s and more, and none with 0.5, 1 or 1.5 m/s in over 3000 iterations.
- The air's density is that of sea level, as in WindNinja. At 1600 m the kinematic heat flux is about 18 % too small, at 3000 m 31 %.
- The heat flux does not change over the ground: no sunny and shaded slopes, and one albedo, Bowen ratio and soil share. The
  temperature of the arriving air has no history of the day, and no inversion over the heated layer.
- A strong wind by day in weaker sun (class D) is run as neutral air, though its heat flux may be over 100 W/m².
- WindNinja takes the class from the wind at the height it is given at and from the sun on each cell's slope, and turns it into a weight of its
  mass-consistent adjustment. This tool uses the wind at 10 m and level ground, and gives the solver a temperature. The two programs
  therefore share the table and not the result.
- The method has not been compared with measurements.
- It is not used together with ``slope_wind.time``, ``solver.mode: mass_consistent``, a geostrophic or couette drive, a gridded wind or
  ``wind.upstream_roughness: auto``. The wind of
  a library made from such a case does not scale with the speed unless the air is neutral: ``fit`` and ``forecast`` of
  ``make_steer_library.py`` refuse it, the other commands do not look.

.. _slope-winds:

Slope winds from the sun
------------------------

On a sunny day air rises along warm slopes; at night it runs down cooling ones. STEER's neutral run has neither. ``slope_wind.time``
adds this wind for one moment, as a thin layer on the ground, to the fast wind or to a finished steady run. The method is the
diurnal model of WindNinja, in the public domain.

.. code-block:: yaml

   domain:
     center_lat_lon: [40., -105.]
   slope_wind:
     time: 2026-07-15 14:00      # local time
     utc_offset: -6              # local time less UTC, hours
     air_temperature: 27.        # degrees C, near the ground
     cloud_cover: 0.2            # optional

``case_summary.txt`` gives the sun's position, the range of the heat flux, and how fast and how deep the layer is.

**Method.** All of it is in ``tools/steer_case/slope_wind.py``, on the columns of the mesh.

#. *Sun.* The sun's position follows from the time and the centre's latitude and longitude. A column is shaded when the terrain inside
   the domain hides the sun, and every column is shaded at night.
#. *Heat flux.* With :math:`s` the sunlight on the slope as a fraction of 1353 W/m² (0 in the shade), :math:`C` the cloud cover,
   :math:`a` the albedo, :math:`T` the air temperature (K), :math:`B` the Bowen ratio and :math:`c_g` the soil's share, the ground gives
   the air the sensible heat flux :math:`Q_h` (W/m²)

   .. math::

      Q_h = \frac{B}{1 + B}\,(1 - c_g)\,
      \frac{(1 - a)\,Q_s + 5.31\cdot 10^{-13}\,T^6 - 5.67\cdot 10^{-8}\,T^4 + 60\,C}{1.12}, \qquad
      Q_s = \max\bigl(0,\ (990\,s - 30)(1 - 0.75\,C^{3.4})\bigr) .

   Where this is negative the ground cools the air, and :math:`Q_h` comes from the wind instead: the log law of stable air at
   ``wind.height`` with ``wind.speed`` (at least 1.788 m/s) over the column's roughness, and a temperature scale that depends on the
   friction velocity and the clouds.
#. *Slope.* From each column the ground is followed along the fall line in steps of 1.5 cells: downhill where the air is warmed, uphill
   where it is cooled. The search ends where the ground stops falling (rising), where the light changes, or at the domain's edge. It
   gives the height :math:`D` and the length :math:`X` of the slope the air has come along.
#. *Speed.* With :math:`g` gravity, :math:`\rho c_p` the air's heat capacity, :math:`\alpha` the smaller of the slope's mean and local
   angles and :math:`L_e = 0.05\,D/0.0101`, the speed :math:`S` along the slope is

   .. math::

      S_\mathrm{up} = \Bigl(\frac{Q_h\,g\,D}{0.4\,\rho c_p T}\Bigr)^{1/3}, \qquad
      S_\mathrm{down} = \Bigl(\frac{-Q_h\,g\,X \sin\alpha}{0.0101\,\rho c_p T}\Bigr)^{1/3}
      \bigl(1 - e^{-X/L_e}\bigr)^{1/3} .

   It fills a layer :math:`0.05\,D` deep.

The layer goes to ``slope_wind.bin``, which STEER reads as ``init.slope_wind_file`` (:ref:`slope-wind-file`). It depends on the speed of the wind and
not on its direction, so the directions of a sweep share it.

**The two ways it runs.**

- ``solver.mode: mass_consistent``: the layer joins the first guess and the adjustment follows. The result is ``fast_plt00000``.
- With a solve: ``inputs`` solves the wind as without the option and writes a checkpoint. Then ``run.sh`` (or the window) runs
  ``inputs_slope_wind``, which adds the layer to that checkpoint and adjusts it once. The solved wind stays in ``plt*``; the wind with the
  layer is ``slope_wind_plt*``, its log ``log_slope_wind.txt``. A new time of day needs the case written again, and ``run.sh`` then
  solves again. Of its arguments, ``run.sh`` passes to this second run those of AMReX (``amrex.*``, ``fabarray.*``), the mesh, the ground, the faces and the
  pressure solver (``mesh.*``, ``terrain.*``, ``bc.*``, ``solver.*``), and all of them to the solve.

**What it leaves out.**

- It is slope wind alone: no wind along valleys, no pools of cold air, no history of the day. The air temperature is one number.
- The wind it joins does not feel it, and stays neutral. WindNinja also changes the profile of its wind with the surface's stability,
  so the two programs give different winds with the same formulas for the layer.
- The albedo, the Bowen ratio and the soil's share are one number each. WindNinja has values per vegetation (its albedo is 0.1 for trees). The
  roughness follows ``surface.roughness_map`` or ``surface.landscape``. The displacement height does not enter.
- The adjustment takes part of the layer, more on short hills and thick cells. On rows of hills with slopes of up to 27 degrees, 50 m
  cells and a first layer of 5 m, the first cell kept 91 % of the layer's share at a wavelength of 1600 m, 81 % at 800 m and 60 % at
  400 m; at 800 m it was 86 % with a first layer of 2 m and 61 % with 20 m. On the long straight side of the test below it is 98 %.
- WindNinja gives the layer's full speed to its nodes inside the layer and nothing to a layer below its first node. STEER gives
  each cell the share the layer fills.
- On very rough ground (z0 near 1 m and more) with the wind given at 30 m or higher, the night's heat flux can jump by about a factor of two between nearly equal
  columns: the stable log law has two solutions there. With 5 m/s at 50 m it is -23 W/m² for z0 = 2.00 m and -41 W/m² for 2.03 m.
- With ``terrain.border`` the banks along the faces have no slope wind, but a slope is followed onto them.
- Terrain outside the domain casts no shadow, and a slope ends at the domain's edge. Leave a margin around the area of interest.
- The height of the slope is found in steps of 1.5 cells, so it is known to about that: on the 800 m ridge of the test below, 118.75 m
  for the 118.75 m under the column in question, and 75 m of its 81.25 m to the crest.
- The layer is often thinner than the first cells. The added velocity is then spread over the first cell, and the plotted wind is lower than the
  speed of the layer. A note in ``case_summary.txt`` says when this is so in most columns.
- ``make_steer_library.py`` and the exports built on it read the solved wind, ``plt*``, without the layer. ``tools/steer_plot.py`` asks for the
  plotfile to draw, as the folder holds two.
- The tests hold the formulas and an idealised ridge (``Tests/Infrastructure/Slope_Wind``). The option has not been compared with measurements or
  with a WindNinja run.
- **Refused**: ``atmosphere.theta`` other than ``neutral``, ``nests``, ``terrain.smooth_retries``, a canopy, buildings, a case without
  ``terrain.file``, ``domain.center_lat_lon``, ``wind.speed`` or ``wind.height`` (so also ``wind.speed_grid``, ``wind.profile: table`` and
  ``atmosphere.geostrophic_wind``, which take no ``wind.speed``), and the ``steer_inputs`` the tool sets itself.

Upstream roughness of each direction
------------------------------------

The inflow profile of a direction (the :math:`u_*` of the log law or of ``gryning``, ``bc.inflow_z0``, and the column's
``bc.surface_z0`` with a geostrophic drive) needs the roughness of the ground the wind crossed before it reached
the domain. ``wind.upstream_roughness = auto`` takes it from a regional roughness map,
``surface.regional_roughness_map`` (the same formats as ``surface.roughness_map``: ``x y z0`` points or a land-cover
raster), which reaches beyond the domain on the sides the wind comes from. ``surface.roughness`` or
``surface.roughness_map`` still sets the ground inside the domain.

The method is empirical: a weighted mean of the upwind roughness, not a model of the flow over the regional map.
For a wind from a direction, transects start on the faces it enters through and run upwind (towards the side the
wind comes from). Along each, :math:`\ln z_0` is averaged with the weight :math:`e^{-x/L}`:

.. math::

   \ln z_{0,\mathrm{up}} = \frac{\sum_k w_k \ln z_0(x_k)}{\sum_k w_k}, \qquad
   w_k = e^{-x_k/L} - e^{-x_{k+1}/L},

with :math:`x` the distance upwind of the face, :math:`L` ``wind.fetch_length``, segments
:math:`[x_k, x_{k+1}]` out to :math:`5L` (the weight beyond is :math:`e^{-5}`, 0.7 %) and :math:`\ln z_0` taken at
each segment's middle. The transects are spread along the inflow faces and weighted by the flow through them (face
length times the wind's component normal to the face), so the direction's value is the flux-weighted mean over its
inflow faces. The faces are those the deck uses: with a geostrophic drive the deck turns the wind and may add
side faces, so the transects then start on those faces, run along the wind near the ground, and are weighted by the
turned wind. The turning depends on :math:`z_0`, so the faces and :math:`z_{0,\mathrm{up}}` are found together
(at most five passes; the summary gives the turning).

- **Default** ``wind.fetch_length`` = 100 ``wind.height`` (1 km for a 10 m wind), an empirical choice. :math:`L`
  is an e-folding length: a wind at the reference height feels a change of surface from about 10-20 heights
  upwind and is fully adjusted only after a few hundred, so 100 heights lies in that range. Give
  ``wind.fetch_length`` to change it; it is required when ``wind.height`` is not given (for example with
  ``atmosphere.geostrophic_wind``).
- **Geometric mean.** The average is of :math:`\ln z_0`. An average matched to the surface drag would lean towards
  the rough value: half 0.3 m and half 0.03 m gives about 0.13 m against the geometric 0.095 m.
- **Coverage.** A segment outside the map is left out of both sums. Below 95 % of the weight covered, the
  summary says so; below :math:`1 - e^{-1}` (63 %, the map reaches less than one :math:`L` on average) the case is
  refused. The map is binned on a square grid of its point spacing (exact for a regular raster), and two passes
  fill an empty bin from its neighbours.
- **Mismatch.** ``case_summary.txt`` lists each direction's :math:`z_0`, the covered share and :math:`u_*`, and for
  each inflow face the upwind :math:`z_0`, the ground's :math:`z_0` along the face and
  :math:`\ln(z_{0,\mathrm{up}}/z_{0,\mathrm{ground}})`. A large mismatch starts an internal boundary layer at the
  face; put the face where the two agree, or far enough upwind of the area of interest.
- **Refused:** ``auto`` without ``surface.regional_roughness_map.file``, with ``wind.drive = couette`` (one lid
  speed for all directions), with ``wind.profile = table`` or ``power_law`` (the profile's wind is the same for
  every direction), and the regional map or ``wind.fetch_length`` without ``auto``.
- A geostrophic drive runs each direction's column with that direction's :math:`z_0`. With
  ``surface.roughness_map``, ``geostrophic_column`` writes ``init.column_z0`` (that :math:`z_0`) into the 3-D deck:
  the column first guess runs on it and the 3-D run keeps the map.

``rt_case_setup_upstream`` checks the set-up on 2 ranks: a half-plane map (0.03 m west of the domain, 1 m east)
also sets the ground; from 270 degrees both decks take 0.03 m and the 10 m wind more than 4 cells from the x faces
varies by 0.62 % along x. Reading the direction as the one the wind blows towards gives 0.715 m and 11.8 %.

**Sensitivity to** :math:`L`. The same domain (2 km wide, ``geostrophic_inflow`` at 45 degrees north, 8 m/s at
10 m, ground 0.1 m) with 0.3 m for 450 m upwind of the inflow face and 0.03 m beyond (a map bin edge at the step),
on 2 ranks. These runs are not in CTest:

.. list-table::
   :header-rows: 1
   :widths: 25 25 25 25

   * - ``wind.fetch_length`` (m)
     - :math:`z_{0,\mathrm{up}}` (m)
     - 10 m wind at the centre (m/s)
     - 10 m wind, max - min along x
   * - 500
     - 0.1187
     - 8.106
     - 1.2 %
   * - **1000 (default)**
     - **0.0695**
     - **7.834**
     - **3.7 %**
   * - 2000
     - 0.0479
     - 7.665
     - 6.2 %

:math:`z_{0,\mathrm{up}}` is the closed form of the step to the four digits shown. Halving or doubling
:math:`L` moves the 10 m wind at the centre by +3.5 % and -2.2 %; the wind then adjusts to the 0.1 m ground
across the domain.

Fuels and canopy from a landscape file
--------------------------------------

``surface.landscape.file`` takes the vegetation maps that fire models use: a FARSITE landscape file (``.lcp``), or the
GeoTIFF that `LANDFIRE <https://landfire.gov>`_ delivers now, with the bands in the same order (elevation, slope,
aspect, fuel model, canopy cover in %, canopy height in m times 10). The ``.lcp`` reader needs nothing beyond numpy;
the GeoTIFF needs rasterio.

.. code-block:: yaml

   terrain:
     file: landscape.lcp           # the elevation band: the same file can be the terrain
   wind:
     upstream_roughness: 0.06      # m: the ground upwind of the domain
   surface:
     landscape:
       file: landscape.lcp
       trees: canopy               # or roughness, the default
       canopy_lai: 4.              # leaf area index of a closed canopy
     canopy:
       cd: 0.2

Each point of the file gets a vegetation height :math:`h`, then the roughness length and the displacement height

.. math::

   z_0 = 0.1\,h, \qquad d = 0.75\,h .

The rules for :math:`h` are those of WindNinja (``computeSurfPropForCell`` in its ``ninja.cpp``, commit 3b87bdbc), in
this order:

.. list-table::
   :header-rows: 1
   :widths: 60 40

   * - Point
     - :math:`h`
   * - Canopy cover of at least 5 % and a canopy height above 0
     - the canopy height
   * - Bare ground (fuel models 90 and 99)
     - 0.00230769 m
   * - Urban (91)
     - 5 m
   * - Snow or ice (92)
     - 0.00076923 m
   * - Agriculture (93)
     - 1 m
   * - Water (98)
     - 0.00153846 m
   * - Fuel models 1–13 (Anderson 1982) and 101–204 (Scott and Burgan 2005)
     - the model's fuel bed depth, 0.2 to 6 ft
   * - No data for the fuel, or a model in no table, but a canopy height above 0 (under 5 % cover)
     - the canopy height
   * - Anything else
     - refused, or ``default_height``

A point with no cover or no canopy height counts as treeless. ``fuel_heights`` replaces or adds entries, for example
``fuel_heights: {93: 0.3, 250: 1.5}``. What differs from WindNinja:

- model 99 is bare ground, as in Scott and Burgan's set; WindNinja has 90 for bare ground and treats 99 as no fuel
  model (the canopy height if there is one, else its rangeland value);
- a point with no data or an unknown fuel model takes WindNinja's rangeland value only when asked
  (``default_height: 0.384615``);
- where a GeoTIFF has no canopy height, WindNinja takes 1.5 m; and an ``.lcp`` file without crown fuels, which
  WindNinja reads with trees of 15 m, is refused;
- the codes of the canopy height's unit in an ``.lcp`` file are GDAL's (1 metres, 2 feet, 3 and 4 ten times these);
  WindNinja's reader has 0 for metres and 1 for feet. Both read code 3, metres times 10, alike.

**Averages.** The tool writes points at about ``terrain.point_spacing`` (half a cell when it is not given), as for the
terrain. Fuels and trees change from one 30 m point to the next, so a finer file is averaged over blocks of its
points, not sampled: :math:`\ln z_0` over all of them (:math:`h` in ``vegetation.xyz`` is then :math:`10\,z_0`), the
leaf area index over all of them, and the canopy height over those with trees. A block a quarter covered by 20 m trees
has a 20 m canopy with a quarter of the leaf area. The summary gives both spacings. STEER then interpolates between
the points (``terrain.idw_neighbors``). Treeless points up to three away from the forest carry its height with a leaf
area index of 0, so that the interpolation thins the forest's edge and does not lower it (:doc:`canopy`, Forest
edges).

**The trees.** ``trees: roughness`` is WindNinja's treatment: a 20 m forest is ground with :math:`z_0 = 2` m.
``trees: canopy`` gives the points of the first row STEER's canopy drag (``canopy.type = map``, :doc:`canopy`) with
their canopy height and a leaf area index of ``canopy_lai`` times the cover, and the ground under them the roughness
of its fuel. A landscape file has no leaf area index, so ``canopy_lai`` is required; ``surface.canopy.cd`` or
``cd_file`` gives the drag coefficient and ``surface.canopy.profile`` the shape. Use the canopy where the layers near
the ground resolve the trees; a forest inside the first cell is better taken as roughness. An urban point (91)
under trees keeps :math:`z_0 = 0.5` m, which counts its roughness beside the drag, and STEER warns of it;
``fuel_heights: {91: 0.5}`` lowers it. A forest that reaches an inflow face meets a profile that has not felt its
drag, and STEER warns of that too: put the face over open ground where you can.

**Heights over trees taken as roughness.** STEER's wall law, :math:`\ln((z + z_0)/z_0)`, has no displacement height,
and its ground is the file's elevation. The displacement height is written to ``vegetation.xyz`` for reading the
results and does not enter the run. WindNinja's law at a height :math:`z_v` above the top of the vegetation is
:math:`\ln((z_v + h - d)/z_0)`, so the same point of the profile is at

.. math::

   z = z_v + h - d - z_0 = z_v + 0.15\,h

above STEER's ground, which is 1.5 :math:`z_0` more: 13 m for 10 m above a 20 m forest, and 10.015 m above grass of
:math:`z_0 = 0.01` m. With ``trees: canopy`` heights are above the ground, and 10 m above the trees is
:math:`z = h + 10` m. The heights of STEER's tools are above its ground by default. Two options take them above the
vegetation instead and apply this conversion; the solver and its wall law are the same with either.

.. list-table::
   :header-rows: 1
   :widths: 34 14 52

   * - Option
     - Default
     - Effect
   * - ``wind.height_above``
     - ``ground``
     - ``vegetation``: ``wind.height`` is above the vegetation upwind. The run takes
       ``wind.height`` + 1.5 ``wind.upstream_roughness`` (``surface.roughness`` when that is not given). The summary gives
       both heights, and ``case_resolved.yaml`` holds the converted one with ``height_above: ground``, so it is
       not raised twice.
   * - ``--heights-above`` (``make_steer_library.py build``)
     - ``ground``
     - ``vegetation``: the library's heights are above the vegetation of each column
       (`A wind library from a sweep`_).

For 8 m/s at 10 m above 20 m trees (:math:`z_0 = 2` m), :math:`u_* = 0.41 \times 8 / \ln(15/2) = 1.63` m/s, as from WindNinja's
law; with the height above the ground it is :math:`0.41 \times 8 / \ln(12/2) = 1.83` m/s, 12 % more. Over grass of
:math:`z_0 = 0.01` m the two differ by 0.02 %, and at :math:`z_0 = 0.18` m by 0.7 %.

The conversion is exact for the neutral log law, WindNinja's neutral profile. With ``profile: gryning`` or ``power_law``,
and for the target height of the geostrophic column, it is a shift of ``wind.height`` by the same amount; in unstable air over tall trees the
Gryning profile then differs from one displaced by :math:`d` (by about 5 % for :math:`z_0 = 2` m and an Obukhov length of -50 m, less over lower
vegetation). ``stability.time`` takes its class from the wind at 10 m above STEER's ground: with 5.5 m/s at 10 m above
20 m trees that is 4.9 m/s.

``height_above: vegetation`` is refused with ``wind.upstream_roughness: auto`` (each direction would have another
height), with ``wind.speed_grid`` (the vegetation differs from cell to cell), with ``wind.profile: low_level_jet`` (the
height is the jet's), without ``wind.height``, and with a canopy file when ``wind.upstream_roughness`` is not given
(``surface.roughness`` is then that of the ground under the trees). ``tools/make_forecast_runs.py`` refuses it too: the
model's 10 m wind is taken above the ground.

The trees upwind count as roughness here, also when those inside the domain are a canopy: the inflow profile has no
canopy. The two options then have different planes: with :math:`z_0 = 2` m upwind and a canopy of 20 m trees,
``wind.height_above: vegetation`` puts the wind at 13 m above the ground, and a library reads 10 m above the
trees at 30 m, where the inflow profile has 38 % more. Where a canopy reaches the inflow face, give ``wind.height`` above
the ground instead (30 m here).

The summary gives the share of points with trees, the range of :math:`z_0` and :math:`d`, the points that took
``default_height`` or had no canopy data, and the points where the centre of the first cell, over the
highest ground, is below :math:`1.72\,z_0` (there :math:`(z + z_0)/z_0 < e`): with tall trees as roughness, take a thicker
``mesh.first_layer`` or the canopy.

**Getting a file.** LANDFIRE covers the United States at 30 m. Its `product service <https://lfps.usgs.gov>`_ asks for
an email address and delivers the chosen layers as one GeoTIFF, in the order they were asked for: ask for elevation,
slope, aspect, fuel model (FBFM40 or FBFM13), canopy cover and canopy height, then any others. Ask for the output
projection of the case, the UTM zone of ``domain.center_lat_lon`` (EPSG:32611 for zone 11); with
``domain.center_lat_lon`` another projection, such as LANDFIRE's own Albers, is refused with the case's code in the
message. The tool does not download the file. An ``.lcp`` file holds no projection code: it must be in the case's
projected frame, and one from elsewhere is refused only when it misses the domain.

**Refused:** a file beside ``surface.roughness``, ``surface.roughness_map`` or a canopy file (the vegetation would act
twice); ``wind.drive = couette``; a missing ``wind.upstream_roughness``; a canopy cover outside 0–100 % or a canopy
height outside 0–120 m, which shows a wrong unit or band order (a height in m in place of m times 10 is ten
times too small and passes: check the canopy height in the summary); canopy cover in classes; units the reader does not
know. ``wind.upstream_roughness = auto`` still takes its map from ``surface.regional_roughness_map``.

``rt_case_setup_landscape`` runs a 25 m landscape of grass and of forest with clearings on 100 m cells, on 2 ranks:
STEER's :math:`z_0`, its canopy drag summed over each column, the height the drag reaches and the slope of the ground
are the values worked by hand. No LANDFIRE file is read in the tests.

A wind library from a sweep
---------------------------

A sweep (``wind.directions``) runs one direction per folder. ``tools/make_steer_library.py`` turns the finished
runs into a wind library: each direction's wind at fixed heights above the ground, and the wind for any direction
in between, blended from the two directions either side. It needs PyYAML and numpy.

.. code-block:: bash

   tools/make_steer_library.py build CASE_DIR --heights 10 50 [--heights-above ground|vegetation]
       [--reference-point X Y] [--directions D ...]
   tools/make_steer_library.py query CASE_DIR --direction 272 --speed 6 --height 10 [--point X Y] [--out wind.npz]

``build`` reads each ``dir_<deg>/`` run of the case folder and writes ``CASE_DIR/wind_library/``. It is not the
``library.json`` of a geostrophic drive (above), which holds the columns' geostrophic winds. Every run is read
before anything is written; the new library is written beside the old one and replaces it whole, so a refused
build leaves the previous library as it was and a build of fewer directions leaves no stale sector files.

Positions (``--reference-point``, ``--point``, and ``x``, ``y`` in the files) are in the case frame, STEER's mesh
coordinates: :math:`x` and :math:`y` measured from ``domain.center``, heights shifted by ``terrain.zero_level``.
With ``--point-coordinates lat_lon`` the two options take a latitude and a longitude instead
(`Latitude, longitude and true north`_).

.. list-table::
   :header-rows: 1
   :widths: 28 14 58

   * - Option
     - Default
     - Effect
   * - ``--heights H ...``
     - 10
     - Heights above the ground (m), or above the vegetation with the next option. Each must be at or above the
       first cell centre and at or below the last in every column, and given once; otherwise refused.
   * - ``--heights-above``
     - ``ground``
     - ``vegetation``: the heights are above the top of the vegetation of each column, WindNinja's convention (below).
   * - ``--reference-point X Y``
     - domain centre
     - Where the reference speed is taken, at the first height (m, case frame). Refused outside the outermost
       column centres.
   * - ``--point-coordinates``
     - ``case``
     - ``lat_lon``: ``--reference-point`` is a latitude and a longitude (degrees). Refused without it.
   * - ``--directions D ...``
     - all
     - A subset of the sweep's directions, as the case gives them (from true north for a case with
       ``wind.direction_north = true``); a direction not in the sweep, or one given twice, is refused.
   * - ``--quiet``
     - off
     - Print nothing when the build succeeds.

For each run the tool reads ``log.txt`` (STEER's verdict, the iterations, the last relative residual :math:`r`)
and the last plotfile ``<io.plot_file><step>`` written after the verdict (cell fields ``u``, ``v``, ``w``,
``tke``, ``z`` and the node heights ``Level_0/z_phys_nd``; the prefix is the deck's, so an ``io.plot_file`` given on
the command line is not seen). Refused, with the run folder named: a run with no ``inputs``, no verdict, or no
plotfile after the verdict (``io.write_plotfile = 1`` writes one); an unsteady run; a two-way joint run
(``nest.names``); a mesh with fewer than 2 cells in a direction; a sampled field that is not finite; no wind at
the reference point. A run that ended "not steady" or "diverged" is kept, marked ``"converged": false``, and the
query refuses it. All runs must share one mesh.

**Heights above the ground.** The ground under a column is the mean of its four bottom node heights, and a cell
centre's height above the ground is :math:`h = z_c - z_g`. Between two cell centres a field is linear in
:math:`h`. Below the first centre the profile depends on the wall law, so the library does not extrapolate there. Over the
log layer, linear sampling between centres reads low: 0.5 to 0.7 % at 10 m on the test hill below.

**Heights above the vegetation.** With ``--heights-above vegetation`` a height :math:`z_v` is read in each column at
:math:`h = z_v + t`, where :math:`t` is the top of its vegetation as a height of STEER's:

- vegetation that acts as roughness: :math:`t = 1.5\,z_0`, the conversion of `Fuels and canopy from a landscape file`_,
  with :math:`z_0` the run's ``bc.surface_z0`` or ``bc.surface_z0_file``;
- trees that act as a canopy (``canopy.type = map``): the canopy's height in the columns under trees, or
  :math:`1.5\,z_0` where that is higher. The interpolation gives every column near a tree a little leaf area; a column
  counts as under trees when points with leaves hold at least half of its interpolation weight. Trees that cover less are
  read as open ground, and the height jumps by the trees' height at a forest's edge. ``build`` prints the share of
  the columns under trees. A drag coefficient of 0 is not looked at.

The points of a file are interpolated to the column centres as the solver does it (inverse distance, of
:math:`\ln z_0` for the roughness, with the run's ``terrain.idw_neighbors`` and ``terrain.idw_power``). Refused: a run with canopy patches
(``canopy.type = patches``), a run with no roughness in its deck, and runs whose vegetation differs. The heights'
range is then checked above the vegetation: over tall trees the first cell can be used for a lower height than
over grass, and the lowest height is set by the column with the least vegetation. ``index.json`` holds ``heights_above``
(``ground`` or ``vegetation``; a library without it is above the ground), ``format_version`` 2 in place of 1, which
earlier copies of the tool refuse, and ``canopy_share`` in each direction's entry; ``grid.npz`` holds the top :math:`t`,
``vegetation_top``. ``query``, ``fit``, ``atm``, ``forecast`` and ``ensemble`` take the library's convention: all but ``atm``
say it in what they print, and their default file names have ``_veg`` in place of ``_agl``; the ``.npz`` of ``--out`` does not hold it. ``--speed`` is then the speed above the
vegetation of the reference point.

**What is stored.** Let :math:`S_i` be the horizontal wind speed of run :math:`i` at the reference point and the
first height (bilinear between column centres). The library stores

.. math::

   \hat u_i = u_i / S_i, \quad \hat v_i = v_i / S_i, \quad \hat w_i = w_i / S_i, \quad \hat k_i = k_i / S_i^2

at each height, in the case frame (:math:`u` towards :math:`+x`, east; :math:`v` towards :math:`+y`, north).
``wind_library/`` holds ``index.json``, ``grid.npz`` (the column centres ``x``, ``y`` and the ``ground``) and one
``sector_<deg>.npz`` per direction (``u``, ``v``, ``w``, ``k``, each of shape (heights, nx, ny)).

``index.json`` holds ``format_version`` (1), ``case``, ``heights``, ``heights_above``, ``reference_point``, ``reference_height`` (the
first height), ``grid``, ``frame``, ``stored`` and one entry per direction, sorted by direction:

.. list-table::
   :header-rows: 1
   :widths: 28 72

   * - Field
     - Meaning
   * - ``direction``, ``folder``, ``file``
     - The sweep's direction (degrees the wind comes from, clockwise from grid north), its run folder and its ``.npz``.
   * - ``status``, ``converged``, ``iterations``, ``last_r``
     - STEER's verdict (``steady``, ``not steady``, ``diverged``), whether it is ``steady``, the iterations and
       the last :math:`r` of the iteration table before the verdict (``null`` when the log has none).
   * - ``plotfile``
     - The plotfile read, relative to the case folder.
   * - ``reference_speed``, ``reference_direction``
     - :math:`S_i` (m/s) and the direction of the wind at the reference point (degrees, from). Over terrain this
       differs from ``direction`` where the ground turns the flow.
   * - ``surface_z0``, ``inflow_z0``
     - The deck's ``bc.surface_z0`` and ``bc.inflow_z0`` (m); ``null`` when the deck does not set them.

**The blend.** For a direction :math:`\theta` between the stored directions :math:`\theta_a` and
:math:`\theta_b` (clockwise, across north when needed), with :math:`\Delta = (\theta_b - \theta_a) \bmod 360`
and :math:`t = ((\theta - \theta_a) \bmod 360) / \Delta`, and a speed :math:`S` asked for. :math:`\theta` is
the sweep's inflow direction (the weights use the sweep's directions, not ``reference_direction``), and
:math:`S` is the local horizontal wind speed at the reference point and first height, not the inflow speed (over
a crest the two differ):

.. math::

   \mathbf{u}(\theta, S) = \frac{S}{L}\left[(1 - t)\,\hat{\mathbf{u}}_a + t\,\hat{\mathbf{u}}_b\right], \qquad
   k(\theta, S) = S^2\left[(1 - t)\,\hat k_a + t\,\hat k_b\right],

   L = \left|(1 - t)\,\mathbf{e}_a + t\,\mathbf{e}_b\right|,

where :math:`\mathbf{e}_a` and :math:`\mathbf{e}_b` are the unit vectors of the two reference winds
(``reference_direction``). Each sector's reference wind has length 1, so the blend at the reference point has
length :math:`L` before the division and :math:`S` after it. Without the division the blend midway would be
:math:`\cos(\Delta/2)` short: 0.4 % for 10 degree sectors and 1.5 % for 20 degree ones. That shortfall comes
from the two directions partly cancelling, not from a weaker flow, so :math:`k`, a scalar, is scaled by
:math:`S^2` only (dividing it by :math:`L^2` as well puts it 3 % high at 270 degrees on the test hill). The
blended wind at the reference point points within 0.04 degrees of :math:`\theta` for 20 degree sectors (the
vector blend is on the bisector only midway). A direction within :math:`10^{-6}` degrees of a stored one takes
that sector alone.

Refused by the query (the message names ``--height``, ``--speed`` or ``--direction``): a height the library did not
store; a speed, direction or height that is not a finite number (``bool`` included); a speed that is not above 0; a
library of another ``format_version`` or a sector file of the wrong shape; a direction between two
stored directions 180 degrees or more apart; any direction but its own for a library of one direction; a sector
marked ``"converged": false`` when its weight is not zero (the message names its folder).

``query`` prints the weights and ``u``, ``v``, ``w``, the speed, the direction and ``k`` at ``--point`` (default
the reference point); ``--out`` writes the fields at the height (``u``, ``v``, ``w``, ``k``, ``x``, ``y``,
``ground``) to a ``.npz`` file. The same is available from Python:

.. code-block:: python

   from steer_library import Library        # tools/ on sys.path
   w = Library("CASE_DIR").wind(272.0, 6.0, 10.0)   # direction from, speed at the reference point, height
   w["u"], w["v"], w["k"]                            # arrays (nx, ny)

Exit status of ``make_steer_library.py``: 0 done; 2 refused, with the option or run folder named.

**Ensemble statistics.** ``ensemble`` gives statistics of the wind over a distribution of directions and speeds,
from the library alone (no new runs):

.. code-block:: bash

   tools/make_steer_library.py ensemble CASE_DIR --height 10 --members members.txt [--percentiles 10 50 90]
       [--thresholds 10 15] [--grids DIR] [--points points.txt] [--out stats.npz]
   tools/make_steer_library.py ensemble CASE_DIR --height 10 --directions 240 270 300 --direction-weights 1 2 1
       --speeds 5 10 --speed-weights 3 1

A member is a direction (degrees the wind comes from, the sweep's inflow direction), a speed :math:`S` at the
reference point and first height (as in ``query``) and a weight. ``--members`` reads one member per line,
``direction speed [weight]`` (from grid north unless ``--direction-north true``; weight 1 when left out; spaces or commas; ``#`` starts a comment). Otherwise every
``--directions`` is taken with every ``--speeds``, weighted by the product of ``--direction-weights`` and
``--speed-weights`` (independent distributions; equal weights when left out). The weights :math:`w_i` are divided
by their sum. Each member's wind is the query's, :math:`\mathbf{u}_i = \mathbf{u}(\theta_i, S_i)`, with local speed
:math:`s_i = |\mathbf{u}_i|` (horizontal). Per column, at the height:

.. math::

   \bar s = \sum_i w_i s_i, \qquad
   \sigma_s = \Big(\sum_i w_i (s_i - \bar s)^2\Big)^{1/2}, \qquad
   \bar{\mathbf{u}} = \sum_i w_i \mathbf{u}_i,

   s_P = \min\Big\{ s_j : w_j > 0,\ \sum_{i:\, s_i \le s_j} w_i \ge P/100 \Big\}, \qquad
   p_T = \sum_{i:\, s_i > T} w_i, \qquad
   p_\mathrm{rev} = \sum_{i:\, \mathbf{u}_i \cdot \mathbf{e}_i < 0} w_i,

where :math:`\mathbf{e}_i` is the unit vector towards which a wind from :math:`\theta_i` blows. :math:`s_P` is a
weighted percentile without interpolation between members; a member of weight 0 is never a percentile, and the
cumulative weight counts as reaching :math:`P/100` within :math:`\max(10^{-12}, 4 n \epsilon)` for :math:`n`
members (the rounding of a sum of :math:`n` weights). :math:`p_T` is the probability of a speed above
:math:`T`, and :math:`p_\mathrm{rev}` the probability of a reversal: the local wind blows against the member's own
inflow direction, as in a recirculation. The direction of the vector mean :math:`\bar{\mathbf{u}}` is the mean
direction (no data where :math:`|\bar{\mathbf{u}}| \le 10^{-12}\,\bar s`, directions that cancel). The statistics hold only as far as the members' winds do:
each member is a blend and scaling of the library's runs, with the limits below.

.. list-table::
   :header-rows: 1
   :widths: 30 14 56

   * - Option
     - Default
     - Effect
   * - ``--members FILE``
     - none
     - The members, one per line. Refused together with ``--directions``/``--speeds``.
   * - ``--directions D ...``, ``--speeds S ...``
     - none
     - Every direction with every speed. Each speed must be above 0 m/s.
   * - ``--direction-weights W ...``, ``--speed-weights W ...``
     - equal
     - One weight per direction (per speed); each finite and 0 or more, with a sum above 0.
   * - ``--percentiles P ...``
     - 10 50 90
     - Weighted percentiles of the speed, each in (0, 100], each once (kept to 12 digits in the names).
       ``--percentiles`` with no values gives none.
   * - ``--thresholds T ...``
     - none
     - Speeds (m/s, 0 or more, each once) for the probability of a speed above each.
   * - ``--out FILE``
     - none
     - The statistics (``mean_speed``, ``std_speed``, ``mean_u``, ``mean_v``, ``mean_direction``, ``p<P>``,
       ``pexceed_<T>``, ``preversal``, ``x``, ``y``) as a ``.npz`` file; a ``.`` in :math:`P` or :math:`T` is
       written ``p`` (``pexceed_7p5``). ``mean_u`` and ``mean_v`` are in this file and the CSV, and
       with ``--uv`` are the grids ``<prefix>_u`` and ``<prefix>_v``.

A weight, speed or direction that is not a finite number, a negative weight, weights that sum to 0, and a
percentile or threshold out of range are refused, with the option named (exit status 2). A member whose
direction the library cannot give (a neighbouring run without STEER's steady verdict) is refused with the member's
number and direction. The weights of ``--members`` need not sum to 1. The columns are taken a few rows at a time,
so the memory does not grow with the number of members times the columns.

**WindNinja-format output.** ``query`` and ``ensemble`` write the wind at the height as WindNinja writes its
output grids, for fire models and GIS:

.. list-table::
   :header-rows: 1
   :widths: 30 14 56

   * - Option
     - Default
     - Effect
   * - ``--grids DIR``
     - none
     - ESRI ASCII grids in ``DIR``: ``<prefix>_vel.asc`` (speed) and ``<prefix>_ang.asc`` (the direction the wind
       comes from, degrees clockwise from north), each with a ``.prj``. For ``ensemble``, ``_vel`` is the mean
       speed :math:`\bar s`, ``_ang`` the direction of the vector mean, and each other statistic gets
       ``<prefix>_<name>.asc`` (``std_speed``, ``p50``, ``pexceed_10``, ``preversal``, ...).
   * - ``--points FILE``
     - none
     - A CSV ``<prefix>_points.csv`` (in ``DIR``, or the current folder) of the values at the points of ``FILE``:
       one point per line, ``x y [name]`` (m, case frame; or latitude and longitude, below). Columns: ``name``, ``x``, ``y``, ``easting``,
       ``northing`` (the case frame's origin added), ``height``, then ``u``, ``v``, ``w``, ``k``, ``speed``,
       ``direction`` (``query``) or the statistics (``ensemble``). Speeds in m/s. For ``ensemble`` the statistics
       at a point are those of the members' winds at the point, not interpolated from the column statistics.
   * - ``--prefix TEXT``
     - from the case
     - The start of the file names; by default ``<case>_<D>deg_<S>mps_<H>m_agl`` (``query``) or
       ``<case>_ensemble_<H>m_agl`` (``_veg`` for a library of heights above the vegetation).
   * - ``--speed-units``
     - ``mps``
     - The units of every speed grid: ``_vel``, ``_u``, ``_v``, ``_velfluct`` and ``_velfluct_max``, and for
       ``ensemble`` also ``std_speed`` and ``p<P>``: ``mps``, ``mph``, ``kph`` or ``kts``. Probabilities and directions have no units; the CSV stays in m/s. WindNinja writes m/s
       by default; some fire models read mph or km/h.
   * - ``--prj FILE``
     - none
     - A projection file copied beside each grid, in place of the one written from ``domain.center_lat_lon``. It
       is read once before any grid is written, so it may be one of the outputs. An empty file is refused, and
       so is ``--prj`` with only ``kmz`` or ``pdf`` in ``--formats``: the KMZ takes its place from
       ``domain.center_lat_lon`` and the PDF holds no projection.
   * - ``--uv``
     - off
     - Two more grids, ``<prefix>_u`` and ``<prefix>_v``: the wind's components towards the east and the north, in
       ``--speed-units``; for ``ensemble`` those of the vector mean. Refused without ``asc``, ``tif`` or ``json``.
   * - ``--turbulence`` (``query``, ``fit``)
     - off
     - One more grid, ``<prefix>_velfluct``: the velocity fluctuation :math:`\sqrt{2k/3}`, in ``--speed-units``. Refused
       without ``--grids`` and ``asc``, ``tif`` or ``json``.
   * - ``--turbulence-column H`` (``query``, ``fit``)
     - none
     - One more grid, ``<prefix>_velfluct_max``: the largest velocity fluctuation at the library's heights up to ``H`` (m
       above the ground, one of those heights). Refused as ``--turbulence``. See below for what it misses.
   * - ``--formats F [F ...]``
     - ``asc``
     - The files of ``--grids``, one or more of ``asc`` (the ESRI ASCII grids), ``tif`` (the same grids as
       GeoTIFF), ``json`` (the same grids as JSON), ``shp`` (a point shapefile of the wind), ``kmz`` (arrows for Google Earth) and ``pdf`` (a map on one
       page), each once.
       ``kmz`` needs a case whose centre is given as ``domain.center_lat_lon``.
   * - ``--resolution M``
     - the columns
     - The cell size of the files of ``--grids`` in m, above 0. At least 2 cells must fit each way and at most
       100 million in all. Refused with ``--vector-resolution`` when none of ``asc``, ``tif`` and ``json`` is written, and with
       ``pdf`` alone.
   * - ``--vector-resolution M``
     - ``--resolution``; ``pdf``: about 45 arrows
     - The cell size of the arrows of the shapefile, the KMZ and the PDF in m, above 0, for fewer arrows than grid
       cells. Only with ``shp``, ``kmz`` or ``pdf``. The first two hold at most 500 000 points and the PDF 40 000; a finer
       set is refused.
   * - ``--clip P``
     - 0
     - Percent of the extent left out on each side of every file of ``--grids``, 0 or more and below 50; at
       least 2 cells must be left each way.
   * - ``--kmz-max-speed S``
     - the field's largest speed
     - The top of the KMZ's and the PDF's colour scale, a number in ``--speed-units``, 0.05 or more (the legend has two
       decimals). Give the same value to several runs to compare them. Only with ``kmz`` or ``pdf``.

``--prj``, ``--formats``, ``--uv``, ``--resolution``, ``--vector-resolution``, ``--clip``, ``--kmz-max-speed`` and
``--speed-units`` other than ``mps`` without ``--grids``, ``--prefix`` without ``--grids`` or
``--points``, a ``--prj`` file that does not exist and a ``--grids`` that is a file are refused before anything
is read. Everything else ``--grids`` and ``--points`` can refuse (the columns, the points file) is checked before
the first file is written.

The grids' cells are the library's columns: ``cellsize`` is the mesh cell, the corner (``xllcorner``,
``yllcorner``) is half a cell beyond the first column centre, the first row written is the north row, and the
no-data value is -9999. An ASCII grid has square cells: for a mesh with :math:`\Delta x \ne \Delta y` the fields
are resampled bilinearly onto square cells of :math:`h = \min(\Delta x, \Delta y)` from the domain's south-west
corner (the value at the outermost column centre beyond it), and the tool prints how. The direction is taken from
the resampled components. Columns of uneven spacing are refused. The corner is
placed on the map from the case folder's ``case_resolved.yaml``: the case frame's origin (the domain centre, or
its south-west corner with ``domain.origin``) in UTM for a centre given as ``domain.center_lat_lon``, and then the
``.prj`` is the ESRI text of WGS 84 / UTM in that zone; or in the projected frame of ``domain.center``, whose
projection the tool does not know, so no ``.prj`` is written unless ``--prj`` gives one. Without
``case_resolved.yaml`` (a ``wind_library/`` folder copied alone) the corner is in the case frame. Directions are
relative to the grid's north (the projection's northing), as in WindNinja's projected grids, and so are the
members' directions; station winds are reported from true north. The options below give either from true north.

.. _library-true-north:

Latitude, longitude and true north
""""""""""""""""""""""""""""""""""

These options need a case placed by ``domain.center_lat_lon``. All default to the case frame and grid north, which
leaves every output as it was.

.. list-table::
   :header-rows: 1
   :widths: 30 14 56

   * - Option
     - Default
     - Effect
   * - ``--point-coordinates`` (``build``, ``query``, ``fit``, ``ensemble``)
     - ``case``
     - ``lat_lon``: ``--reference-point``, ``--point`` and the lines of ``--points`` are ``latitude longitude``
       (degrees, WGS 84; longitude in [-180, 180]), read in the case's UTM zone. The CSV gains the columns
       ``latitude`` and ``longitude`` after ``northing``. Refused when no point is given.
   * - ``--direction-north`` (``query``, ``atm``, ``ensemble``)
     - ``grid``
     - ``true``: ``--direction``, the schedule's directions, ``--directions`` and those of ``--members`` are from
       true north. They are turned to grid north by one angle, the one at ``domain.center_lat_lon``, which is
       printed. The default name of a query's files is then ``<case>_<D>deg_true_<S>mps_<H>m_agl``; the files of
       ``atm`` are named after the turned direction (``..._46p3951deg_6mps_vel.asc``). For the library of a case with
       ``wind.direction_north = true`` a note says when the directions given are taken from grid north.
   * - ``--output-north`` (``query``, ``fit``, ``ensemble``)
     - ``grid``
     - ``true``: the directions written and printed for the wind are from true north, each turned at its own cell or
       point: the printed one of ``--point``, ``_ang``, the CSV's ``direction`` or ``mean_direction``, and ``dir`` of
       the shapefile. The grids ``_u`` and ``_v`` are turned with them. The file names are the same for both; the tool prints which it wrote. ``AM_dir`` and ``QGIS_dir`` of the shapefile turn an arrow on the map and stay on the map's
       north. Refused with ``--atm``.
   * - ``--grid-coordinates`` (``query``, ``fit``, ``ensemble``)
     - ``projected``
     - ``geographic``: the ``asc``, ``tif`` and ``json`` grids are in latitude and longitude (EPSG:4326), in place of the
       projected ones, and every direction the command writes or prints is from true north. The names end in ``-4326``
       (``<prefix>_vel-4326.asc``), as WindNinja's do. Refused with ``--prj``, ``--atm``, ``--cloud-cover``,
       ``--output-north grid``, without ``asc``, ``tif`` or ``json``, and for a domain across the 180 degree meridian.

.. code-block:: bash

   tools/make_steer_library.py query CASE_DIR --direction 240 --direction-north true --speed 8 --height 10
       --point 43.41 -113.02 --point-coordinates lat_lon --grids DIR --formats asc tif --grid-coordinates geographic

*The angle.* The bearing of grid north from true north at latitude :math:`\phi` and longitude :math:`\lambda` is

.. math::

   \gamma = \arctan\big(\tan(\lambda - \lambda_0)\,\sin\phi\big), \qquad
   \theta_\mathrm{grid} = \theta_\mathrm{true} - \gamma,

with :math:`\lambda_0` the zone's central meridian and :math:`\theta` the direction the wind comes from. It is 0 on
the central meridian, 0.75 degree at 100 km east of it at 40 degrees latitude, up to about 2 degrees at the edge of
the zone there, and more with a ``domain.utm_zone`` other than the centre's own. South of the equator the sign
changes. The formula is the sphere's, within 0.001 degree of the ellipsoid's inside a zone.

*One angle in, many out.* A library direction is that of a whole run, so a direction given is turned by the angle at
``domain.center_lat_lon``; WindNinja does the same at the centre of its elevation grid. At a place :math:`\Delta x` east of the
centre the angle differs by about :math:`\Delta\lambda \sin\phi`: 0.08 degree at 10 km and 40 degrees latitude,
0.8 degree at 50 km and 60 degrees. A
direction written is turned at its own cell. WindNinja adds the centre's angle to every cell of its ``-4326`` grids,
so the two differ by that much away from the centre.

*The geographic cells.* They are square in degrees. The side is the projected cell's size (``--resolution`` when given)
divided by the length of a degree of latitude, so a cell is as tall as the projected one and narrower by
:math:`\cos\phi`: there are more columns. The grid covers what is left after ``--clip``, and a cell whose centre is
outside that has no data, so the edges, which are not along the meridians, show steps of no data. The value is
bilinear between the library's columns at the cell's centre, with the nearest column's value in the outer half
column, and the direction is taken from the components there.

The fields of ``--out`` stay in the case frame, and so do ``u`` and ``v`` of the CSV and those printed for ``--point``. The misfit tables of
``fit`` and ``forecast`` and their ``--report`` stay from grid north. The KMZ is in latitude and longitude, with
``Angle`` from true north, whatever these options are.

**Turbulence, u and v, and JSON.** These grids are off by default. WindNinja can write u and v and JSON grids too; of the
turbulence it draws the column maximum, in its KMZ, and writes no grid.

.. code-block:: bash

   tools/make_steer_library.py build CASE_DIR --heights 10 25 50 100 200
   tools/make_steer_library.py query CASE_DIR --direction 240 --speed 8 --height 10 --grids DIR --formats asc json
       --uv --turbulence --turbulence-column 200

*The velocity fluctuation* is the root mean square of one component of the turbulent velocity when the three are equal,

.. math::

   u' = \sqrt{\tfrac{2}{3}\,k},

with :math:`k` the turbulence kinetic energy per unit mass (m\ :sup:`2`/s\ :sup:`2`) of the blend at the height. It is
the quantity WindNinja's momentum solver computes. It is not the turbulence intensity, which is divided by the wind speed. It scales with
the speed asked for, as the wind does.

*The column maximum* is the largest :math:`u'` at the heights the library holds, from its lowest up to ``H``; the tool prints
them. The :math:`k` of each height is blended between the directions first, and the maximum is taken after. The library does not
hold the 3-D field, so a peak between two of its heights, or below the lowest, is not seen and the grid is at or below
the maximum of the 3-D field. Build the library with heights close enough for the layer of interest: in neutral air over flat
ground :math:`k` is largest near the ground, and behind a hill the peak is about as high as the crest. WindNinja looks at every layer
of its mesh from the ground up, to 457.2 m (1500 ft) unless told otherwise.

*u and v* are the components the direction of ``_ang`` is taken from, from the same north: with ``--output-north true`` or
geographic grids they are turned with it. For ``query`` on the library's own columns their length is the speed of ``_vel``. On other cells
``_vel`` is resampled on its own and can be above it, as said below; WindNinja computes its u and v from the speed and the direction.
For ``ensemble`` they are the vector mean, whose length is not the mean speed.

*JSON.* One object per grid with the names and the order of WindNinja's ``AsciiGrid::write_json_Grid``: ``ncols``, ``nrows``,
``xllcorner``, ``yllcorner``, ``cellsize``, ``NODATA_value`` (-9999), ``WKT`` (the text of the ``.prj``, empty when the projection is
not known) and ``data``, one flat list with the north row first, west to east. WindNinja's file lacks the commas after five of
the header's lines and has one after the last value, so a strict JSON reader refuses it; the file here is valid JSON. The
values have 9 significant digits where WindNinja writes 2 decimals (whole degrees for the direction). It is not GeoJSON.

What is said here of WindNinja is from its source (``ninjafoam.cpp``, ``ninja.cpp``, ``ascii_grid.cpp``; the master branch as
read on 28 December 2026); no WindNinja output file was compared.

**GeoTIFF, shapefile, KMZ and PDF.** ``--formats`` adds the formats WindNinja writes for GIS and Google Earth, and a map. They
are written by the tool itself (the standard library and numpy; GDAL is not needed). What is said here of
WindNinja is from its source (``ninja.cpp``, ``ascii_grid.cpp``, ``ShapeVector.cpp``, ``KmlVector.cpp``; the
master branch of firelab/windninja as read on 9 December 2026); no WindNinja output file was compared.

.. code-block:: bash

   tools/make_steer_library.py query CASE_DIR --direction 240 --speed 8 --height 10 --grids DIR
       --formats asc tif shp kmz pdf [--speed-units mph] [--clip 10] [--resolution 100] [--vector-resolution 300]
       [--kmz-max-speed 40]

.. list-table::
   :header-rows: 1
   :widths: 14 30 56

   * - Format
     - Files
     - Content
   * - ``tif``
     - ``<prefix>_vel.tif``, ``<prefix>_ang.tif``, and for ``ensemble`` one per statistic
     - The cells and values of the ``.asc`` grids as 64-bit floats, the north row first, no data -9999. The
       tags follow WindNinja's ``AsciiGrid::exportToTiff``: the corner and cell size, pixel-is-area, the band's
       description (``Wind Speed``, ``Wind Direction``, ``Wind U Component``, ``Velocity Fluctuation``, ...) and ``UNITS``. The projection is the EPSG code of
       WGS 84 / UTM (326zz north, 327zz south) for a centre given in latitude and longitude. With ``--prj`` the
       file has no code and the text goes to ``<name>.tif.aux.xml``, the sidecar GDAL and ArcGIS read. WindNinja
       compresses the band (LZW, tiled); here it is one uncompressed strip, so the bytes differ and the content
       does not.
   * - ``shp``
     - ``<prefix>.shp``, ``.shx``, ``.dbf``, ``.prj``
     - One point per cell centre, the south row first, with WindNinja's attributes (``ShapeVector``):
       ``speed`` (one decimal, in the speed units), ``dir`` (the direction the wind comes from), ``AM_dir`` (the
       rotation for ArcMap's arithmetic style) and ``QGIS_dir`` (where the wind goes), whole degrees rounded as
       WindNinja rounds them, so 360 can appear for a value just below it. A calm cell has a speed and empty
       direction attributes. The ``.prj`` is written when the grids have one.
   * - ``kmz``
     - ``<prefix>.kmz`` (``doc.kml`` and ``legend.png``)
     - One arrow per cell in WindNinja's five classes and default colours (blue, green, yellow, orange, red),
       of equal width from 0 to the top speed, and a legend image of the classes' bounds. An arrow is longer in
       a faster class (0.4, 0.6, 0.8, 1 and 1 of the cell); a calm cell is a small square. Each arrow carries
       its ``Speed`` and its ``Angle``.
   * - ``pdf``
     - ``<prefix>.pdf``
     - A map on one page (US Letter, upright or on its side): the arrows of the KMZ over the shaded relief of the
       library's own ground, lit from the north-west, with the legend, a scale bar, grid north and the coordinates of two
       corners. About 45 arrows along the longer side, never closer than the columns; ``--vector-resolution`` sets their cells
       (at most 40 000) and ``--resolution`` does not. ``--kmz-max-speed`` and ``--clip`` apply. It needs no
       ``domain.center_lat_lon`` and it is a picture: it holds no map projection and no roads or place names. For those,
       open the ``tif`` in a GIS.

The arrows of the KMZ are drawn in the UTM frame and their corners are taken to longitude and latitude
(WGS 84), so they point along the wind on the globe. ``Angle`` is the direction the wind comes from clockwise
from true north: the grid direction plus the meridian convergence at the cell. The grids and the shapefile keep
directions from grid north unless ``--output-north true`` is given. By default the top of the colour scale is the largest speed of the field,
as in WindNinja, so the colours of two runs do not compare; ``--kmz-max-speed`` fixes it, and a speed above it
is drawn in the top class, whose legend line then reads ``> bound``. A speed on a bound is in the class below
it, as in WindNinja; the legend prints each upper bound 0.01 lower. A field whose largest speed is below 0.05
has no scale of its own and is refused unless ``--kmz-max-speed`` is given.

``--clip`` and ``--resolution`` apply to every format. The clip is WindNinja's output buffer clipping: the
number of cells left out on each side is the percent of the cell count, rounded to the nearest whole cell. Cells
of the resolution are then laid from the south-west corner of what is left, as many as fit, so a strip narrower
than one cell can remain uncovered on the east and north. The value of a cell is bilinear between the column
centres at the cell's centre, a point value and not a mean over the cell (WindNinja takes the nearest cell's
value), and the direction is taken from the components at that point. A resolution coarser than the columns
therefore samples the field; it does not average it: for a feature shorter than about four output cells the
sampled value can differ from the cell's mean by more than a tenth of the feature's amplitude. The speed is
resampled on its own, so where the wind turns between two columns it is above the magnitude of the resampled
components, by :math:`1/\cos` of half the turn; at an exact reversal sampled midway the components cancel and
the cell is written as calm with its speed.

Limits: the files have been read with GDAL (through rasterio), pyshp and pyproj, and not yet opened in ArcGIS
Pro, QGIS or Google Earth. The shapefile and the KMZ hold one record per cell: 250 000 arrows take about 11 s
and 105 MB of KML (14 MB as KMZ), so for a large domain give ``--vector-resolution``; more than 500 000 are
refused. The shapefile and the KMZ hold the wind only, for ``ensemble`` the mean wind and no other statistic.
The KMZ has no date and time overlay; the legend's text is drawn with a small built-in font. With columns that
are not square, the cells of a resolution are laid on the extent of the square cells, which can be up to one
cell short of the domain. A ``.prj`` or ``.tif.aux.xml`` of the same name left by an earlier export is removed
when the new export writes none, since a reader would take it for the new file's. ``--atm`` and ``--cloud-cover``
name the ``.asc`` grids, so ``asc`` must be among the formats, and a cloud grid is not written with ``--clip``
or ``--resolution``.

**Fire-behaviour files.** FARSITE and FlamMap read gridded winds through an atmosphere file (``.atm``): a text
file that names a speed grid and a direction grid for each time. ``query --atm`` writes one beside the grids of
``--grids``, and the ``atm`` command writes one for a schedule of winds:

.. code-block:: bash

   tools/make_steer_library.py query CASE_DIR --direction 240 --speed 8 --height 6.096 --grids DIR
       --speed-units mph --atm [--time 2026-08-04T15:00] [--cloud-cover 20]
   tools/make_steer_library.py atm CASE_DIR --height 10 --schedule schedule.txt --grids DIR --speed-units kph
       [--direction-north true] [--cloud-cover 20] [--prefix TEXT] [--prj FILE]

The file follows the one WindNinja writes (``farsiteAtm.cpp``); the FlamMap 6.2 help describes the same form. It
has a keyword line ``WINDS``, a units line, and one line per time, ``MM DD HHMM`` (local time) and the two grids:

.. code-block:: text

   WINDS
   ENGLISH
   08 04 1500 butte_240deg_8mps_6p096m_agl_vel.asc butte_240deg_8mps_6p096m_agl_ang.asc

WindNinja removed the cloud cover from its outputs on 29 May 2026 (commit ``dda8ea40``, firelab/windninja issue
628, where the FlamMap developers say the cloud grids are not used). Before that commit WindNinja wrote the
keyword ``WINDS_AND_CLOUDS`` and a third grid on each line, the cloud cover in percent. That earlier form is
written here when a cloud cover is given, and only then, for a reader that still asks for it. WindNinja writes
one file per run for runs with a given wind, and one file for all times of a weather-model run; ``atm`` writes
the second kind. The units line is ``ENGLISH`` for mph at 20 ft (6.096 m) or ``METRIC`` for km/h at 10 m;
as in WindNinja, any other pair of units and height is refused, so the library is built with that height
(``build --heights 6.096 10``). WindNinja's heights are above the vegetation; the library's are too when it is built with
``--heights-above vegetation``, and above the ground otherwise.
The file holds no year and no folders: the grids are named without their paths and stand beside it, which
FlamMap requires, and all have the same cells. The times are written as given (WindNinja writes local time).

.. list-table::
   :header-rows: 1
   :widths: 30 14 56

   * - Option
     - Default
     - Effect
   * - ``--atm`` (``query``)
     - off
     - ``<prefix>.atm`` in ``DIR``, with one line for the wind of the query. Needs ``--grids`` and either
       ``--speed-units mph`` with ``--height 6.096`` or ``--speed-units kph`` with ``--height 10``, a height
       the library holds.
   * - ``--time`` (``query``)
     - none
     - The local time of that line, ``YYYY-MM-DDTHH:MM`` (every field at its full width, no seconds; the year
       checks the date and is not written). Without it the line is ``01 01 1200``, as WindNinja writes a run with no date. Refused without
       ``--atm``.
   * - ``--cloud-cover P`` (``query``, ``atm``)
     - none
     - A cloud cover in percent, 0 to 100: a grid ``<prefix>_cld.asc`` (``query``) or ``<prefix>_<P>pct_cld.asc``
       (``atm``) holding that one value in every cell, with the other grids' header and ``.prj``, and the
       ``WINDS_AND_CLOUDS`` form of the ``.atm``. The library holds no cloud field. Needs ``--grids``; with
       ``query`` it can be given without ``--atm`` and then writes the grid alone.
   * - ``--schedule FILE`` (``atm``)
     - required
     - One line per time: ``time direction speed [cloud]`` (spaces or commas; ``#`` starts a comment; UTF-8, with
       or without a byte-order mark): the local
       time ``YYYY-MM-DDTHH:MM``, the direction the wind comes from (degrees), the speed at the reference point
       and first height (m/s, above 0; as in ``query``) and optionally a cloud cover (percent). The times
       increase, and the last is less than 365 days after the first.
   * - ``--grids DIR``, ``--speed-units`` (``atm``)
     - required
     - The folder of the ``.atm`` and its grids, and ``mph`` or ``kph`` (``mps`` is not a choice).
   * - ``--height`` (``atm``)
     - required
     - 6.096 with ``mph``, 10 with ``kph``; one of the library's heights.
   * - ``--prefix TEXT`` (``atm``)
     - ``<case>_<H>m_agl`` (``_veg`` above the vegetation)
     - The file is ``<prefix>.atm`` and each wind's grids ``<prefix>_<D>deg_<S>mps_vel.asc`` and ``_ang.asc``. A
       prefix with white space, a character outside ASCII or a folder in it is refused (also for ``query`` with
       ``--atm`` or ``--cloud-cover``; a case name outside ASCII then needs ``--prefix``).

``atm`` writes the grids of each wind once: a wind that comes back at a later time (the same direction modulo
360, to :math:`10^{-9}` degree, and the same speed) is named again (the FlamMap help says a grid can be used on
more than one line). Two winds, or two cloud covers, that differ but would share a file name (the names keep six
digits) are refused. A cloud cover comes either from every line of the schedule or from
``--cloud-cover``, not both, and not from some lines only. Each wind is the query's, with its limits; a sector
without STEER's steady verdict is refused as there. Everything is checked, and every wind computed, before the
first file is written; ``atm.export_series`` makes the same checks on a schedule given from Python. Files of an
earlier run in ``DIR`` are left as they are. ``steer_library.atm.read_atm(path)`` reads an atmosphere file back
with this module's own checks, taken from the two descriptions above: the keyword, the units line, the date and
time and the number of grids on each line, and that the grids stand beside the file with one header. It has not
been compared with FARSITE's or FlamMap's own reader.

Limits. The files have not been loaded in FARSITE or FlamMap. FlamMap asks for wind grids with the cell size,
extent, datum and projection of the landscape file; the grids here are on the library's columns, so the case
is to be set up on the landscape's cells or the grids resampled in a GIS. The first line of the file is to be at
or before the first burn period. Where the wind is calm the direction grid holds the no-data value. The grids'
numbers are written with nine digits and spaces, where WindNinja writes fixed decimals and tabs. The cloud grid is
uniform. The wind at 20 ft is sampled at 6.096 m above the ground, or above the vegetation when the library is built
so; the runs of `One run for each forecast hour`_ are sampled above the ground only. The file does not hold the time
zone. The GeoTIFF grids the FlamMap help also lists are not written.

The grids are also available from Python (and the atmosphere file through ``steer_library.atm``):

.. code-block:: python

   from steer_library import Library, ensemble, grids
   lib = Library("CASE_DIR")
   st = ensemble.ensemble(lib, ensemble.parse(["240 5 1", "270 10 2"]), 10.0, percentiles=(50,), thresholds=(8,))
   grids.export_grids(lib, "out", "mycase", st, ("mean_speed", "mean_u", "mean_v"), ["p50", "preversal"],
                      speed_names=ensemble.speed_names((50,)))

``Tests/Infrastructure/Library_Ensemble`` (CTest ``rt_library_ensemble``, 4 ranks) checks the statistics against
the runs and the grids' corner against the map.

.. _library-stations:

**The wind from weather stations.** ``fit`` finds the one direction and speed whose wind is closest to the reports
of weather stations, with no new runs, and then gives that wind as ``query`` does:

.. code-block:: bash

   tools/make_steer_library.py fit CASE_DIR --stations stations.csv --station-time 2026-08-14T21:00
       [--max-gap 120] [--station-units mph] [--report report.csv] [--height 10] [--grids DIR ...]

The station file is a CSV with a header line:

.. code-block:: text

   station,time,lat,lon,height,speed,direction
   RIDGE,2026-08-14T20:52,39.912,-105.241,6.096,14,265
   RIDGE,2026-08-14T21:52,39.912,-105.241,6.096,17,270
   VALLEY,2026-08-14T21:00,39.905,-105.201,10,6,240

.. list-table::
   :header-rows: 1
   :widths: 24 76

   * - Column
     - Meaning
   * - ``station``
     - The name; one position and one height per name (give each sensor of a mast its own).
   * - ``height``
     - The sensor's height above the ground (m, above 0), or above the vegetation for a library built with
       ``--heights-above vegetation``. The library must hold it, within 0.01 m (``build --heights
       6.096 10`` for 20 ft and 10 m stations): the wind is not moved between heights.
   * - ``speed``
     - 0 to 150 m/s, given in ``--station-units``. Blank: a missing report. Use the mean wind, not the gust.
   * - ``direction``
     - Degrees the wind comes from, 0 to 360, clockwise from true north. It can be blank when the speed is 0.
   * - ``lat``, ``lon`` or ``x``, ``y``
     - Degrees (WGS 84), for a case placed by ``domain.center_lat_lon``; or m in the case frame.
   * - ``time``
     - Optional: ``YYYY-MM-DDTHH:MM``, all rows on one clock.

The columns can be in any order; another column, a second report of a station at one time, or a value out of range
is refused with its line. Lines that start with ``#`` are comments; a spreadsheet's empty rows and empty last
columns are skipped. The file is UTF-8, with or without a byte-order mark.

.. list-table::
   :header-rows: 1
   :widths: 30 14 56

   * - Option of ``fit``
     - Default
     - Effect
   * - ``--stations FILE.csv``
     - required
     - The station reports.
   * - ``--station-time``
     - none
     - The time to fit, ``YYYY-MM-DDTHH:MM`` on the file's clock. Needed when the file has a ``time`` column and
       refused when it has none. The wind of each station is linear in time, component by component, between the
       reports either side, so the speed drops midway through a turn (10 m/s reports 90 degrees apart give 7.1
       halfway). ``--time`` is a different option: the local time written in the ``.atm`` file.
   * - ``--max-gap MIN``
     - 120
     - The longest time between those two reports (minutes, above 0 and at most 1440). A station with a longer gap,
       or with no report on one side, is left out and named. A report at the time itself is taken alone. Refused
       without ``--station-time``.
   * - ``--station-units``
     - ``mps``
     - ``mps``, ``mph``, ``kph`` or ``kts``: the units of the file's speeds. The printed table and the report are in m/s.
   * - ``--report FILE.csv``
     - none
     - The station table: position, height, measured wind, the fit's wind, and the wind from a fit to the other
       sites, each with its misfit (m/s; directions from grid north). Its folder must be there; the station file
       itself is refused.
   * - ``--station-kml FILE.kml``
     - none
     - The stations for Google Earth: a placemark at each, with its height, the measured speed and direction and the fit's.
       Speeds are in ``--station-units``, directions from true north. Stations left out of the fit are not in it. Needs
       ``domain.center_lat_lon``.
   * - ``--height``
     - the library's first
     - The height of the output, one of the library's.

``fit`` takes the output options of ``query`` (``--point``, ``--out``, ``--grids``, ``--points``, ``--atm`` and
the options that go with them).

*The fit.* Let :math:`\mathbf{o}` hold the measured :math:`u` and :math:`v` of every station, and :math:`\mathbf{A}`
and :math:`\mathbf{B}` the winds there of two neighbouring sectors for a reference speed of 1 m/s. In the blend
above, the wind at the stations is :math:`c\,[(1-t)\mathbf{A} + t\mathbf{B}]` with :math:`c = S / L`. With
:math:`\mathbf{D} = \mathbf{B} - \mathbf{A}` and

.. math::

   p = \mathbf{A}\cdot\mathbf{o}, \quad q = \mathbf{D}\cdot\mathbf{o}, \quad r = \mathbf{A}\cdot\mathbf{A}, \quad
   s = \mathbf{A}\cdot\mathbf{D}, \quad m = \mathbf{D}\cdot\mathbf{D},

the sum of squared differences is least over :math:`c` at :math:`c = (p + q t) / (r + 2 s t + m t^2)`, where it is
:math:`|\mathbf{o}|^2 - (p + q t)^2 / (r + 2 s t + m t^2)`. Its one stationary point in :math:`t` with
:math:`c \neq 0` is

.. math::

   t = \frac{p s - q r}{q s - p m}.

``fit`` compares every sector and every such point between two neighbours and takes the least, so the answer is the
least-squares one for this library, with no search step. A wind that would need :math:`c \le 0` is not a solution.
Every station counts the same. Two numbers are fitted and not a weight per sector, because a few stations cannot fix
many weights. A sector without STEER's steady verdict is not used, nor a blend with it.

*What it prints.* For each station the measured wind, the fit's wind and the length of the vector difference
(misfit), and the same for a fit to the other sites. The stations used in a fit are not a test of it; the
left-out misfit is the number to look at. Sensors within 1 m of each other in plan (a mast) are one site and are left
out together, though each counts in the fit. With one site there is no such check, and one station meets the two
unknowns with two numbers. It also prints the speed of the library's own runs at the reference point, and the range
of directions (looked at every degree) that fit almost as well, with an rms misfit within 0.25 m/s of the best. A
wide range means that the stations do not fix the direction, as for one station in a valley that turns every wind
along its axis. The margin is a fixed speed and not a confidence interval: the range narrows as the wind rises, and
a narrow one does not show that the direction is right. A note is printed when the fit is at the edge of the
directions the library can give (a sweep that does not go round, or an unconverged neighbour).

*North.* Reports are from true north and the library's directions from grid north. For a case with a UTM zone the
measured directions are turned by the meridian convergence at the station, :math:`\gamma = \arctan(\tan(\lambda -
\lambda_0)\sin\phi)`; the printed line gives the angle. Without a zone they are taken as from grid north, and the
line says so.

*Limits.* The library must be neutral: ``fit`` refuses one run with ``atmosphere.theta`` other than ``neutral``,
because it scales the wind with the speed. With a geostrophic drive, or ``profile: gryning`` with
``boundary_layer_height`` or ``middle_length`` left at ``auto``, it goes on and prints a note, as the wind then
scales only near the speed it was run at (compare the fitted speed with the runs'). Slope winds, cold pools and stable nights are not in a neutral library, so
a fit to them is a neutral wind that happens to be near the reports. One regional wind is fitted: stations that
differ because of the weather keep their misfit, and scattered directions lower the fitted speed (by 5 % for a
scatter of 20 degrees in a uniform wind). A calm counts as a wind of 0 with full weight and lowers the speed too;
where a station reports a calm below its starting speed, leave the speed blank to leave it out. The wind at a station is bilinear between column centres; a station
in a narrow lee or valley the mesh does not resolve can pull the fit. The reports are not checked for quality. A
station outside the domain is left out and named. The tool downloads nothing.

From Python:

.. code-block:: python

   from steer_library import Library, stations
   lib = Library("CASE_DIR")
   winds, left_out = stations.at_time(stations.read_stations("stations.csv", "mph"), when)
   placed, outside, note = stations.place(lib, winds)
   stations.check_case(lib)                                # refuses a library that is not neutral
   best = stations.fit(lib, placed)                        # best.direction, best.speed, best.rms
   w = lib.wind(best.direction, best.speed, 10.0)

.. _library-forecast:

**Forecast hours of a weather model.** ``forecast`` downloads the 10 m wind of a weather model for a range of forecast
hours, finds for each hour the direction and speed of the library closest to it, and writes one ``.atm`` file with the
hours in local time. It makes no new runs. The library must hold the wind at 10 m, whatever height the grids are for, its
case must be placed by ``domain.center_lat_lon``, and it must be neutral, as for ``fit``.

.. code-block:: bash

   python3 tools/make_steer_library.py build CASE_DIR --heights 6.096 10
   python3 tools/make_steer_library.py forecast CASE_DIR --model hrrr --cycle 2026-08-14T12 --hours 6 18 \
       --utc-offset -6 --grids fire --height 6.096 --speed-units mph --report hours.csv

.. list-table::
   :header-rows: 1
   :widths: 12 26 26 36

   * - ``--model``
     - Model and grid
     - Cycles (UTC)
     - Forecast hours
   * - ``hrrr``
     - HRRR, 3 km
     - every hour
     - 0 to 18; to 48 from 00, 06, 12 and 18
   * - ``rap``
     - RAP, 13 km
     - every hour
     - 0 to 21; to 51 from 03, 09, 15 and 21
   * - ``nam``
     - NAM CONUS nest, 3 km
     - 00, 06, 12, 18
     - 0 to 60. The open archive ends with 2 November 2026
   * - ``gfs``
     - GFS, 0.25 degree, the whole globe
     - 00, 06, 12, 18
     - 0 to 384: every hour to 120, every third after
   * - ``nbm``
     - NBM (a blend of models), 2.5 km
     - every hour
     - 1 to 264, not hourly to the end; where the step changes depends on the cycle

   * - ``wrf``
     - Your own WRF run
     - ``--wrf-files``; the files give the start
     - The output times of the files

All but GFS and WRF cover the contiguous United States. If the archives lack an hour, or an hour does not arrive within 180 s, the
command names it and stops before it writes any wind. A file that arrives damaged is asked for once more. The download needs
``pip install herbie-data eccodes`` and takes a few MB an hour at most.

.. list-table::
   :header-rows: 1
   :widths: 30 14 56

   * - Option of ``forecast``
     - Default
     - Effect
   * - ``--model``
     - required
     - ``hrrr``, ``rap``, ``nam``, ``gfs``, ``nbm`` or ``wrf``.
   * - ``--wrf-files FILE ...``
     - none
     - With ``--model wrf``, and needed there: the ``wrfout`` files of one domain (*WRF files* below).
   * - ``--cycle``
     - required
     - The start of the forecast, ``YYYY-MM-DDTHH`` in UTC; one of the model's cycles. Refused with ``wrf``.
   * - ``--hours``
     - required; every output time with ``wrf``
     - ``FIRST``, ``FIRST LAST`` or ``FIRST LAST STEP``: whole hours after the cycle, in the model's range. ``STEP`` is
       1 when left out, and goes from ``FIRST`` to ``LAST`` in whole steps.
   * - ``--utc-offset``
     - this or ``--time-zone`` is required
     - Local time less UTC, in hours: -12 to 14, in quarters (-7 for mountain standard time, -6 for daylight time). One
       value for the whole forecast.
   * - ``--time-zone``
     - none
     - The region's clock by its name in the IANA database, such as ``America/Denver``: summer and winter time follow the
       date of each hour. Not with ``--utc-offset``. When the clock changes during the hours, a local time comes twice or is left
       out. An ``.atm`` file and a ``--schedule`` hold local times only and would not show it, so they are refused, and
       ``--utc-offset`` gives one clock for all (``--report`` alone is written: it also has the UTC time). Needs Python 3.9; Windows needs the ``tzdata`` package.
   * - ``--grids DIR``
     - none
     - The folder of the ``.atm`` file and its grids. Needs ``--height`` and ``--speed-units``.
   * - ``--height``, ``--speed-units``
     - none
     - 6.096 with ``mph`` or 10 with ``kph``, as for ``atm``. The library must hold this height too.
   * - ``--prefix``, ``--prj``, ``--cloud-cover``
     - ``<case>_<model>_<cycle>_<H>m_agl`` (``_veg`` above the vegetation); none; none
     - As for ``atm``. The cloud cover is yours; it is not read from the model.
   * - ``--schedule FILE``
     - none
     - The hours' winds as the text file that ``atm --schedule`` reads.
   * - ``--report FILE.csv``
     - none
     - The printed table (m/s; directions from grid north): the times, the forecast hour and the number of points; at 10 m,
       the model's mean speed (``model_speed``), the speed and direction of its mean wind vector, the speed of the
       library's mean vector over the same cells, and the rms misfit; then ``direction`` and ``speed``, as ``query``
       takes them. That ``speed`` is at the reference point and the library's first height, so do not compare it with the
       model's.
   * - ``--grib-dir DIR``
     - none
     - Keeps the model's files in this folder. An hour whose file is there is read from it, with no network. Without the
       option they are deleted. Refused with ``wrf``.

*WRF files.* ``--model wrf --wrf-files wrfout_d02_*`` reads ``U10`` and ``V10`` from WRF's own history files (netCDF; needs
``pip install netCDF4``). A file may hold several times. The hours count from the start of the simulation, which a
restart does not change. Without ``--hours`` every output time is used, also those between two hours. Times are rounded
to the minute; of output every few seconds the time nearest each minute is used. Give the files of one domain of one run, and choose the domain whose cells suit the site. A time that two
files hold is used once if their winds are the same, and refused if not. The first output of many runs has no 10 m wind
yet, and is then refused as calm.

WRF gives the wind along its own grid. ``COSALPHA`` and ``SINALPHA`` turn it to true north:

.. math::

   u = U_{10} \cos\alpha - V_{10} \sin\alpha, \qquad v = V_{10} \cos\alpha + U_{10} \sin\alpha .

When a file has been cut down and lacks them, the angle comes from the map projection,
:math:`\alpha = -n\,(\lambda - \lambda_0)`, with :math:`\lambda` the longitude, :math:`\lambda_0` ``STAND_LON`` and :math:`n` the
constant of the map's cone: 0 on a Mercator map, :math:`\pm 1` on a polar stereographic one (the sign of ``TRUELAT1``), and
on a Lambert map with the true latitudes :math:`\phi_1` and :math:`\phi_2`

.. math::

   n = \frac{\ln(\cos\phi_1 / \cos\phi_2)}{\ln\left[\tan(\pi/4 - \phi_1/2) / \tan(\pi/4 - \phi_2/2)\right]},
   \qquad n = \sin\phi_1 \ \text{when}\ \phi_1 = \phi_2 .

In one file with both, the two angles agreed to 0.1 degree. Other maps without the two fields, and idealized runs, are
refused.

A WRF domain with cells of about 100 m holds single gusts. Its 10 m wind is then one moment of a turbulent flow and not a
mean. Prefer a coarser domain of the same run.

*How an hour is fitted.* The fit is the one of ``fit``, with the model's grid points in place of the stations; every
point counts the same. A point of the model stands for a cell of 2.5 to 28 km, so it is compared with the library's
**mean** wind over that cell (the part inside the domain), and not with one column, which may be a ridge the model does
not have. The cell is taken along the case's axes; the model's grid is turned from them by up to 18 degrees, which changes
the mean by about 1 % of the speed. With fewer than four points in the domain, the model's wind is interpolated to the
domain's centre and counts as one point. The result then does not depend on where the few points happen to lie.

*North.* HRRR, RAP and the NAM nest give the wind along their own Lambert grid. It is turned to true north by
:math:`\sin(\phi_1)\,(\lambda - \lambda_v)`, with :math:`\phi_1` the grid's standard parallel and :math:`\lambda_v` its
central meridian: 15 degrees near the west coast for HRRR. All five are then turned to grid north, as the stations are.

*What to look at.* The misfit is the rms difference between the model's points and the library's cell means. It is large
when the model's wind changes over the domain in a way that one regional wind cannot follow, such as a front or a sea
breeze. With one point the two fitted numbers meet the two measured ones, so the misfit says nothing, unless the direction
is outside those the library holds. A note names the hours at that edge; their speed is too low as well. An hour more than
about 30 degrees outside (a misfit above half the model's wind) is refused.

The fit follows the mean wind *vector*. Where the model's directions scatter over the domain, that is slower than its mean
speed, and the ``.atm`` wind is slower too. Compare ``model_speed`` with ``model_vector_speed``. In four HRRR hours
of one October day, over 21 km boxes in the western United States, the median ratio was 0.97 by day and 0.83 at night, and
it was below 0.5 in a tenth of the night boxes.

*Limits.*

- Each hour is a steady wind of its own. The air does not remember the hour before.
- The library is neutral. A stable night, a slope wind or a cold pool gets the neutral wind closest to the model's. So does
  a sunny afternoon, when the air mixes more and follows the terrain and the height differently.
- The 3 km models have some of the terrain in their 10 m wind already. Over a large hill the library adds its own
  speed-up to a wind that holds part of it. The cell mean reduces this and does not remove it, as a model resolves only
  features several cells wide.
- NBM is a calibrated blend of models with speed and direction made separately. It is not the mean wind of a cell.
- RAP and GFS often have fewer than four points over a fire-size domain. Their wind then says little about the site.
- The wind is the model's at the hour, not an hourly mean and not a gust.
- The model's roughness is not the library's. The fit matches the 10 m wind, so the winds aloft may differ.
- An error of the forecast stays in the result.
- An hour in which the model is calm at every point is refused.

For a wind that varies over the domain, see :ref:`One run for each forecast hour <hourly-runs>`.

From Python:

.. code-block:: python

   from steer_library import Library, forecast, nwp, wrf
   site = forecast.Site(Library("CASE_DIR"))
   cycle = nwp.parse_cycle("2026-08-14T12")
   leads = nwp.check_request("hrrr", cycle, [6, 18])
   hours = nwp.load("hrrr", cycle, leads, site.site, site.reach, "grib")
   # or: run = wrf.open_run(files); hours = wrf.load(run, wrf.select(run, None), site.site, site.reach)
   rows = forecast.fit_hours(site, hours)                  # fit_direction, fit_speed, rms, ... of each hour

*Data.* HRRR, RAP, NAM, GFS and NBM are forecasts of the United States National Oceanic and Atmospheric Administration
(NOAA), National Centers for Environmental Prediction and National Weather Service, in the public domain. We thank NOAA
and the providers of its open-data archives (`NOAA Open Data Dissemination
<https://www.noaa.gov/information-technology/open-data-dissemination>`__). The files are found and downloaded with
`Herbie <https://github.com/blaylockbk/Herbie>`__ by Brian Blaylock and read with `ecCodes
<https://github.com/ecmwf/eccodes>`__ by ECMWF.

**Accuracy and limits.** ``Tests/Infrastructure/Library_Hill`` (CTest ``rt_library_hill``, 2 ranks) blends a
library at 270 degrees and compares it with the 270 degree run, over a 60 m Gaussian hill with 50 m cells. The
horizontal-wind differences, as a percentage of :math:`S`, 4 cells or more from the lateral faces:

.. list-table::
   :header-rows: 1
   :widths: 30 14 28 28

   * - Library
     - Height
     - Largest difference, 4 cells or more from the faces
     - RMS, same cells
   * - 260/280 (20 degrees)
     - 10 m
     - 0.67 % of :math:`S`
     - 0.20 %
   * - 260/280 (20 degrees)
     - 50 m
     - 0.44 %
     - 0.11 %
   * - **265/275 (10 degrees)**
     - 10 m
     - **0.23 %**
     - 0.10 %
   * - 265/275 (10 degrees)
     - 50 m
     - 0.19 %
     - 0.09 %

The largest difference falls by about 2.9 from 20 to 10 degree sectors; the 10 degree values are close to the
runs' own convergence level (the 260 and 280 runs mirror each other to 0.3 % at :math:`r = 10^{-4}`), so this is not
a measured order of accuracy. The 260/280 library queried at 265 and 275 is within 0.51 % of those runs. The
interior mean of :math:`k` at 270 is 0.1 % (10 m) and 0.3 % (50 m) above the run's for the 260/280 library. Next to
the lateral faces the differences are larger (1.2 to 1.6 %), where a face is an inflow face for one direction and
a slip wall for the other. These numbers are for double precision; single precision is not measured.

- The blend is linear: a feature present in one direction and not the next, such as a lee recirculation, is
  smeared between them. Narrow sectors over steep terrain reduce this.
- Scaling by the speed holds for a neutral flow over rough ground driven by an inflow profile: the solution then
  does not depend on the speed, apart from molecular viscosity, the damping layers' rates (fixed in 1/s) and the
  wall law's 0.1 m/s minimum wind, together 0.02 % at half the run's speed. With a geostrophic drive the turning with height
  depends on the speed (Rossby number), so such a library holds at the speed its runs used.
- The fields are those of the final plotfile; a library does not read checkpoints or nested patches.

**Measured sites.** ``Tests/Real_Terrain/Library_Validation`` builds 36-sector libraries for Askervein, Bolund and
Big Southern Butte and checks them against a run at each measured direction and against the masts (not run by
CTest; its ``README.md`` gives the steps and the results). The blend meets its target (2 % of the inflow speed) at
Askervein and at Bolund from 270 and 239 degrees. Bolund from 90 degrees misses it over the field (the masts pass),
and the Butte at 3 m misses it at the masts and over the field: there the lee does not vary smoothly between
sectors 10 degrees apart. Seven Butte sectors, the winds side-on to the hill, do not reach a steady state on the
128 m mesh; for one of them, probes on the hybrid mesh show the edge of the lee recirculation moving with a period
of about 90 iterations, and four of the seven stall at a high residual with no clear period.
``Tests/Real_Terrain/Butte_Side_On`` runs the seven again: one of them (175 degrees) reaches the steady verdict
when the run starts on the 128 m mesh with no coarser level, and unsteady runs show which of the others nearly
settle in time, oscillate about a mean or change slowly (its ``README.md``).

Command-line options
--------------------

A few keys can be changed on the command line without editing the YAML file; each replaces the file's value.

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Option
     - Key
   * - ``--name``, ``--output-dir``
     - ``case.name``, ``case.output_dir``
   * - ``--speed``, ``--height``, ``--direction``, ``--drive``
     - ``wind.speed``, ``wind.height``, ``wind.direction``, ``wind.drive``
   * - ``--directions DEG [DEG ...]``
     - ``wind.directions`` (replaces ``wind.direction``)
   * - ``--cell-size``, ``--layers``, ``--top``
     - ``mesh.cell_size`` (removes ``mesh.preset`` and with it the preset's layers: give ``--layers`` if the file has none), ``mesh.layers``, ``domain.top``
   * - ``--mesh-preset coarse|medium|fine``
     - ``mesh.preset`` (removes ``mesh.cell_size``, ``layers``, ``first_layer`` and ``stretch_ratio``)
   * - ``--fast``
     - ``solver.mode = mass_consistent``
   * - ``--terrain FILE``, ``--roughness``
     - ``terrain.file``, ``surface.roughness``
   * - ``--max-iterations``, ``--ranks``, ``--executable``
     - ``solver.max_iterations``, ``run.ranks``, ``run.executable``
   * - ``--set section.key=value``
     - Any key (the value read as YAML); ``--set steer_inputs.steady.cfl_max=8`` sets one STEER input.

``--run`` writes the case and runs it, the steps of ``run.sh`` without bash (:doc:`packaging`).
``--dry-run`` checks the case and prints the summary and the decks without writing; ``--overwrite`` writes into a
folder that exists; ``--no-check`` skips the deck checker; ``--strict`` makes a checker warning count as a failure;
``--list-keys`` prints the key table below. Exit status: 0 written, 1 written but the deck checker found an error (or
a warning with ``--strict``), 2 refused, 3 written but a step of ``--run`` failed or did not start.

.. code-block:: bash

   python3 tools/make_steer_case.py case.yaml --direction 240 --name from_240
   python3 tools/make_steer_case.py case.yaml --directions 0 90 180 270 --set mesh.layers=48

Checking a deck before a run
----------------------------

``tools/check_steer_inputs.py`` reads a deck the way STEER does and reports, without running STEER, what would stop the
run and what is likely not what was meant. It follows the design of ERF's ``check_erf_inputs.py``: a deck parser,
derived facts of the run, and independent checkers, each reporting findings of four levels.

.. list-table::
   :header-rows: 1
   :widths: 15 85

   * - Level
     - Meaning
   * - ERROR
     - STEER would stop at start-up (unknown or repeated key, value out of range, a key with no effect, a missing
       file, a combination the named set-ups refuse).
   * - WARNING
     - STEER starts, but the setting is very likely not what was meant (for example an inflow face the wind leaves
       through).
   * - ADVICE
     - A setting that could be chosen better (boxes per rank, the sweep for the build).
   * - INFO
     - Derived numbers: cell sizes, layers, the stretch ratio, boxes, the wind direction.

.. code-block:: bash

   python3 tools/check_steer_inputs.py inputs
   python3 tools/check_steer_inputs.py inputs io.plot_file=test_plt       # command-line keys, as for steer
   python3 tools/check_steer_inputs.py --ranks 16 --min-severity WARNING --strict Tests/*/*/inputs*

A command-line key the deck already holds is an ERROR, as in STEER: the decks this tool writes hold
``steady.max_iterations``, so change it in the YAML file instead. Files named in a deck are looked up from the current
directory, as STEER does: run the checker from the folder STEER will run in (``run.sh`` runs each deck from its own
folder). ``FILE = name`` lines are read in place from that folder, as AMReX does; a file that cannot be
opened, or that includes itself, is an ERROR.

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Option
     - Effect
   * - ``--ranks N``
     - The MPI ranks of the run; adds the boxes-per-rank advice.
   * - ``--gpu``
     - The run uses a GPU build: the default sweep and the box-size advice for a GPU.
   * - ``--min-severity LEVEL``
     - Hide findings below ``INFO``, ``ADVICE``, ``WARNING`` or ``ERROR``.
   * - ``--strict``
     - Exit 1 on a WARNING too.
   * - ``--json``
     - Print the findings as JSON.
   * - ``--only NAME``
     - Run only the named checker (repeatable); ``--list-checkers`` lists them.
   * - ``--reference PATH``
     - Another ``inputs_reference`` (default ``Tests/inputs_reference``).
   * - ``--made-by-run PATH``
     - A file or checkpoint an earlier step of the run writes (repeatable).
   * - ``--self-test``
     - Run the checker's own table of cases and exit.

The exit status is 0 when no deck has an ERROR (and, with ``--strict``, no WARNING), 1 otherwise, and 2 for a
command-line error.

The ranges and defaults come from ``Tests/inputs_reference``, which is generated from :doc:`inputs`, so the checker
follows the readers. ``--made-by-run PATH`` names a file or checkpoint an earlier step of the run writes (the case
tool passes the column table and the parent checkpoint this way). The checker reads the deck only; a deck it passes
can still stop in STEER on something only the run knows, such as the terrain file's coverage at every node.

Downloading terrain
-------------------

``tools/fetch_terrain.py`` downloads the elevation for a case's domain and its margin and writes it as an ESRI ASCII
grid in longitude and latitude, which the builder reads without rasterio:

.. code-block:: bash

   python3 tools/fetch_terrain.py case.yaml                        # dem.asc beside case.yaml
   python3 tools/fetch_terrain.py case.yaml --out terrain/dem.asc --sea-floor keep
   python3 tools/fetch_terrain.py --box 57.15 57.23 -7.45 -7.30 --out askervein.asc

The case file needs ``domain.center_lat_lon`` (the download box comes from it); then give the grid as
``terrain.file``. The tiles are the SRTM-format ("skadi") set of the AWS Terrain Tiles: one 1° × 1° tile per file,
1 arc-second (about 30 m) where SRTM covers the ground, heights in metres above the EGM96 geoid. No key or account
is needed.

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Option
     - Effect
   * - ``--out PATH``
     - The grid to write (``.asc``); default ``dem.asc`` beside the case file, or in the current folder with
       ``--box``.
   * - ``--sea-floor zero|keep``
     - Over the sea the tiles hold the sea floor (below 0 m). ``zero`` (default) sets points below 0 m to 0 m;
       ``keep`` leaves them, for land below sea level.
   * - ``--cache DIR``
     - Where the raw tiles are kept (default ``STEER_DEM_CACHE`` or ``~/.cache/steer/terrain_tiles``); a cached tile
       is not fetched again.
   * - ``--box S N W E``
     - A box in degrees instead of a case file.

A download of more than 16 tiles (4° × 4°) or one that crosses the antimeridian is refused, and so is a tile the
server does not have (its address is named). Voids are written as the grid's no-data value, not filled; the
download reports their number and the builder refuses a domain that holds one. Beside the grid,
``<name>.sources.txt`` records the tiles, the date and the attribution below.

The STEER window
----------------

``tools/steer_gui.py`` opens on your projects, takes a site and a wind, runs steer and shows the wind over the site:

.. code-block:: bash

   python3 tools/steer_gui.py

**Projects.** The first start asks for a working folder. Each project is a folder in it. The list shows how each run
ended and what to do next. A folder without a ``steer_project.json`` is left out; one whose file cannot be read is
listed with the reason and is not changed.

.. list-table::
   :header-rows: 1
   :widths: 28 72

   * - In the project's folder
     - What it holds
   * - ``steer_project.json``
     - The settings of the pages and how the last run ended
   * - ``case.yaml``
     - The case description of this page, written at each run: ``make_steer_case.py case.yaml --overwrite`` writes the run folder from it again, and ``run/run.sh`` runs that without the window
   * - ``data/``
     - The elevation, the land cover and the trees the case reads, with a ``.sources.txt`` beside each download
   * - ``run/``
     - The case folder: the deck, ``log.txt`` and the plotfiles. A new run replaces the last one's
   * - ``export/``
     - The pictures, grids and Google Earth files

**Start page.** Six kinds of project are shown. **Steady flow** has its pages; the others say what they will need and
cannot be started yet. Their capabilities are available from a case description or a deck.

**Steady flow** has four steps.

- **Site.** A place name or a latitude and longitude, the size of the area from west to east (X) and from south to north (Y), and what covers the ground: the NLCD land
  cover map with the roughness lengths of the US EPA for the season, one value for the site, or your own roughness map.
  The elevation downloads (as above), or comes from your own file. Forest needs a file of tree heights.
- **Wind.** First how the wind is given, then only what that way needs (the table below). The page also shows the roughness
  length the wind arrives over: with the land cover map it is worked out from the ground upwind of the site and follows the
  direction.
- **Run.** A quick estimate (``solver.mode: mass_consistent``) or the full solution, and the detail (``mesh.preset``).
  **Stop** ends the run. A run that reached its limit of iterations can be run again from the start with twice as many: the
  solver does not restart a run over hills with the convection scheme the case uses.
- **Results.** The wind speed and, with the full solution, the turbulence intensity
  :math:`100 \sqrt{2k/3}/|\mathbf{u}|` at 10, 40, 80 and 120 m above the ground, where :math:`k` is the turbulent kinetic
  energy and :math:`|\mathbf{u}|` the horizontal wind speed at that height. It is left blank below 0.5 m/s, and the
  scale ends at the value that 98 % of the area is under. A click reads a point. The map exports as a picture, as ASCII and
  GeoTIFF grids, and as a KMZ.

Beside the pages are three tabs.

- **Map.** The ground, the area and the wind; on the Results page the wind speed or the turbulence.
- **Slices and lines.** X–Y, X–Z and Y–Z slices, a profile with height, and lines along x and y of the wind speed, its three
  components, the direction and, with the full solution, the turbulent kinetic energy and the potential temperature
  (the same everywhere in neutral air). They are the plots of
  ``tools/steer_plot.py`` (:doc:`plotting`), along the axes of the UTM grid. **Axes** names the places by latitude and longitude (the
  default), by the distance from the centre of the site, or in UTM; the window remembers the choice. The slices stay along the UTM grid, up to 3° off the meridians, so a tick
  of latitude or longitude stands where that parallel or meridian meets the line the axis is drawn along. The slices and lines go through the point clicked on
  the map, or the one typed. **Save this plot** writes a PNG to ``export/``. This tab and the curves of the next need matplotlib.
- **Residuals.** Above, the residuals and :math:`r` on a log scale against the iterations; below, the rows steer prints. Both
  are drawn as the run goes, and show the last run when a project is opened again.

**The wind** is given in one of three ways.

.. list-table::
   :header-rows: 1
   :widths: 22 30 48

   * - Way
     - What it needs
     - What arrives at the site
   * - Speed, direction and shape
     - Speed, its height, direction, and the shape with height
     - The log law in neutral air (windy or cloudy), or the profile of Gryning et al. (2007) in stable air (a clear, calm night) or unstable air (a sunny day).
       The air can also follow from the date, the time and the clouds (below)
   * - From a file
     - The file
     - The wind of the file at each height (``wind.profile: table``). Between two heights it is linear in
       :math:`\ln(z + z_0)`; below the lowest it follows the log law over the roughness upwind; above the highest the wind
       stays as it is there, and the temperature of stable air rises by 3.3 K/km, as in the standard atmosphere. Its turbulence is that of the log law through the lowest height, not of the
       shear in the file; in stable air that is more than such air has. The air is stable when the file has a potential temperature
       that rises below the domain's top, which is then held fixed, else neutral. Nothing holds a turning with height over the site, as the
       Earth's rotation is not in the run: on flat ground 15° of it was half gone within 1.3 km
   * - Column model
     - Speed, its height, direction
     - The wind of a column of neutral air with the Earth's rotation (``wind.drive: geostrophic_inflow``), which STEER solves
       first. It finds the wind aloft that gives the speed and direction asked for, and how the wind grows and turns with
       height. The rotation then acts over the site too. Not with the quick estimate

**How stable or unstable** the air of a described wind is comes from the Obukhov length :math:`L` or from the heat flux at the ground :math:`Q`:

.. math::

   Q = -\frac{u_*^3\,\theta_0}{\kappa g L},

where :math:`u_*` is the friction velocity of the arriving wind, :math:`\theta_0` the potential temperature at the ground, :math:`\kappa = 0.41` and
:math:`g = 9.81` m/s². :math:`Q` is in K m/s and positive when the ground heats the air; 1 K m/s is about 1200 W/m². The page starts from 100 m or -0.02 K m/s in stable
air, and from -100 m or 0.1 K m/s in unstable air. These values are a choice, not a forecast. The page shows what the value comes to over the ground upwind. It describes the
air that arrives: the run has no heat flux at the ground of the site.

**From the date, time and clouds** works the air out in place of a strength. It asks for the local date and time, the local time less UTC, the air
temperature and the cloud cover, and guesses none of them: all four start empty. The air temperature serves the heat balance of the ground only; the
temperature of the run starts from 300 K, as for any other automatic profile. The method, with its table and its limits, is that of
:ref:`stability-from-time`; the albedo, the Bowen ratio and the soil's share keep their defaults there. Once the roughness upwind is known the page shows the kind of
air, the Pasquill class, the height of the sun, the heat flux of the ground and, in stable air, the Obukhov length. In stable air the case takes only :math:`L` from this
balance: the profile that arrives has a friction velocity, and so a heat flux, of its own. In trials the two fluxes differed by up to 23 % for a wind given at 10 m and air of 20 °C, the most near 20° latitude over rough ground (12 % at 40°
over a roughness length of 0.5 m, 23 % at 20° over 1.5 m), and by more for a wind given high up (6.2 m/s at 100 m over a roughness length of 0.9 m: 0.012 K m/s on the page, 0.006 in the profile) or in very cold air. The balance is that of land; over water, which warms and cools the air much less, the page
says so. What ``case.yaml`` then holds depends on the air:

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Air
     - In the case
   * - Unstable or neutral
     - The ``stability`` section as it is. In unstable air the wind arrives with the log law and the ground of the site heats the air. This is not the *Sunny day* of the page, which
       holds a temperature and has no heat flux at the ground
   * - Stable, *hold it fixed*
     - The ``stability`` section as it is
   * - Stable, *solve it with the wind* (the default)
     - The case the window writes for a stable night with this Obukhov length typed by hand: ``wind.profile: table`` and ``atmosphere.theta: capped``, over the height of the rim. The
       section itself always holds the temperature, so it is not in the case; the description of the case names the time and the class

With the land cover map the case has the roughness upwind as a number, as the ``stability`` section needs. The question about the temperature shows when the air is stable. With a map it shows for
any time without sunlight on the ground, as the air can only be stable then; a windy night over a map may turn out neutral, and the answer then changes nothing in the case, though it marks an earlier result as changed and
an area too narrow to hold a temperature is still refused. The inversion of the page is not used. A night too calm for the wind profile (:math:`L` below 10 m) is refused beside the time, or beside the roughness upwind with
a map, with the least wind that is accepted. ``stability.very_stable: limit`` is not on the page; add it to a case description run without the window.

The **temperature with height** is automatic, or given. Automatic neutral air has one potential temperature, 300 K. In stable and unstable air the temperature follows from
the strength, with the functions of Dyer (1974) of the wall law and :math:`\theta_* = -Q/u_*`:

.. math::

   \frac{d\theta}{dz} = \frac{5\,\theta_*}{\kappa L} \ (L > 0,\ z \le L), \qquad
   \theta = \theta_0 + \frac{\theta_*}{\kappa}\left[\ln\frac{z}{z_0} - \psi_h\!\left(\frac{z}{L}\right) + \psi_h\!\left(\frac{z_0}{L}\right)\right] \ (L < 0),

.. math::

   \psi_h(\zeta) = 2\ln\frac{1 + \sqrt{1 - 16\zeta}}{2}.

The stable part leaves out the term in :math:`\ln z`. Above :math:`L` stable air rises by 0.01 K/m up to 1000 m above the ground it arrives over, and by 3.3 K/km, as in the standard atmosphere, higher up. Unstable air is constant above the top of its layer,
:math:`0.1 u_*/|f|`, with :math:`f` the Coriolis parameter. *Give an inversion* asks for the temperature at the ground, the height above the ground at which an inversion
starts, its width, its strength and the lapse rate of the potential temperature above it. Below the inversion the air keeps the temperature of the
automatic choice; a layer that would reach higher ends at the inversion. It starts from 300 K, 1000 m, 200 m, 5 K and 3 K/km. The solver's cells grow with
height by 10 to 20 % each, so at 1000 m they are 100 to 200 m high and at 5000 m 500 to 1000 m: an inversion thinner than a cell is spread over it. The domain is made high enough for the inversion to end below 0.7 of its height, as the
air above is damped. A higher domain has more cells.

In stable air, and in neutral air with an inversion, the page also asks what to do with the **temperature**. *Solve it with the wind*
(``atmosphere.theta: capped``, the default) lets the wind carry the potential temperature over the hills, with the buoyancy force; the ground
neither heats nor cools the air. *Hold it fixed* (``atmosphere.theta: frozen``) keeps that of the arriving air at each height above the
ground. It weakens the turbulence, and puts no buoyancy force on the wind.
Over the steep sides of Big Southern Butte, stable air of 4 m/s at 10 m became steady with the temperature solved, and did not with it held.
A project saved while holding was the default keeps it.
The temperature of
unstable air is always held, and it does not keep the wind's profile: over 9 km of flat ground the wind at 10 m fell by 16 %, towards that of neutral air. With the heat flux at the ground the runs tried over Big Southern Butte did not become steady.
In neutral air of one temperature nothing is asked. A wind file whose temperature rises only above the domain's top is asked about too, as the
page does not know the top yet; its case is neutral.

A wind file is text (``.txt``, ``.csv``, ``.dat``). Each line has the height above the ground (m), the speed (m/s), the direction
the wind comes from (degrees from true north) and, if wanted, the potential temperature (K), parted by spaces, commas or
semicolons, with a point for decimals. One line of titles without numbers may come first, and ``#`` starts a comment:

.. code-block:: text

   height, speed, direction
   10, 6.0, 230
   80, 9.5, 236
   200, 12.0, 245

**What a value may be.** The window refuses a value outside these ranges beside its field, and never changes it. The
same checks run again before a run, so a value typed into ``steer_project.json`` by hand is refused too.

.. list-table::
   :header-rows: 1
   :widths: 30 26 44

   * - Setting
     - Range
     - Notes
   * - Case name
     - 1 to 60 characters
     - Letters, digits, ``-``, ``_``, ``.``; not a name in the folder already, in any case; not a name Windows reserves
   * - Latitude, longitude
     - −80 to 84, −180 to 180
     - Swapped numbers and a missing minus sign are pointed out
   * - Elevation file
     - −12000 to 9000 m
     - It must reach the whole site; a value that stands for no data must be named in the file
   * - Area
     - 2 to 20 km along X, 2 to 20 km along Y
     - A project saved before the two sizes were apart opens as a square; its result with stable air counts as changed, as the temperature with height is another now. A project saved before the date and time could be given opens as it was, with its result; an older window does not open a project saved by this one
   * - Roughness length
     - 0.0001 to 1.5 m
     - One value, or every point of your own map
   * - Tree height
     - 0 to 120 m
     - The file must reach the whole site and hold at least one tree
   * - Wind speed
     - 0.5 to 60 m/s
     -
   * - Height of the wind
     - 2 to 200 m
     - At least 5 roughness lengths of the site's one value, or of the ground upwind on a map
   * - Direction
     - 0 to 360°
     - From true north; the slider moves in steps of 5°, the field takes any value
   * - Wind file
     - 2 to 10000 heights that rise by 0.1 % or more, the lowest at 1 to 200 m, the highest at most 20000 m; 0.5 to 100 m/s; 0 to 360°, turning by at
       most 45° in all; 200 to 500 K
     - The lowest height must be at least 5 roughness lengths of the ground upwind. The potential temperature may not fall
       with height
   * - Temperature of stable air
     - solve it (default), hold it fixed
     - To be solved, the temperature of a wind file must still rise at the top of the domain
   * - Column model
     - 20° or more from the equator
     - Nearer to it the layer the ground slows is over 3 km deep. It is about 2 km deep at 40° too, above the top of a domain with
       low relief: with a top at 1000 m the wind of the column was within 0.01 m/s of that with a top at 6000 m up to 120 m above the ground,
       and 0.17 m/s and 4.5° off at 900 m
   * - Slices and lines
     - x and y inside the area, heights inside the domain
     - The limits are named beside the plot
   * - Stable air
     - 20° or more from the equator; :math:`L` 10 to 10000 m, or :math:`Q` -0.048 to -0.001 K m/s
     - :math:`Q` may not pass -0.048 K m/s with a given :math:`L` either: with 100 m over a roughness length of 0.1 m that is 4.9 m/s at 10 m. The temperature may rise by at most 0.2 K/m, which limits the wind at the shortest lengths (3.4 m/s at 10 m for :math:`L` = 10 m
       over the same ground). A wind too weak for its height or its heat flux is refused too, with the least that is accepted. Not with the quick estimate; nor is forest
   * - Air of a date and time
     - Year-month-day hour:minute, 1950 to 2050; UTC offset -12 to 14 h; -60 to 60 °C; cloud cover 0 to 1
     - A UTC offset more than 4 h from the sun's own time at the place gets a warning. Stable air needs a place 20° or more from the equator (the case tool alone: 5°). The heat flux of the night is not held to the
       -0.048 K m/s above: over rough ground it reaches -0.07 K m/s. Not with the quick estimate
   * - Unstable air
     - 20° or more from the equator; :math:`L` -10000 to -50 m, or :math:`Q` 0.001 to 0.5 K m/s
     - :math:`Q` may not pass 0.5 K m/s with a given :math:`L` either. Not with the quick estimate
   * - Temperature with height, when given
     - 230 to 330 K at the ground; an inversion from 50 to 5000 m, 10 to 2000 m wide, 0 to 30 K strong; 0 to 20 K/km above it
     - The inversion rises by at most 0.2 K/m, and the whole by at most 60 K up to the domain's top; the second is checked again with the
       height of the terrain. The temperature may not be the same at every height, and to be solved it needs a lapse rate above 0. Not with the quick estimate
   * - NLCD land cover
     - contiguous United States
     - Elsewhere, choose one value or your own map
   * - Processors
     - 1 to those of the computer
     - More than 1 needs a solver built with MPI; the log's rank count is checked

**What the window sets.** The window adds a rim around the area: 4 % of the domain's width flat and 8 % blended to the
ground, so 4 km of map is 5.26 km of domain. With two sizes the rim is that of their mean and alike on every side, and so is the cell size of the detail chosen. At coarse detail an area of 2 km by 13 km or longer has too few cells across
to hold a temperature, and is refused. The map, the readings and the exports leave the rim out. The flat rim is at the mean
elevation of the ground outside the area on the sides the wind enters. Where that ground is itself steep, a slope to the flat rim
remains and the wind near that edge of the map is affected by it. The top is 4 times the
relief, at least 1000 m. Neutral air of one temperature has no buoyancy. The least heat flux of a clear night, -0.048 K m/s, is 58 W/m² taken from the ground, about the most such a night
gives. With 300 K at the ground it is a friction velocity of 0.4 m/s at an Obukhov length of 100 m; with more wind the air is
neutral on any night (Pasquill's stability classes, as in the EPA's *Meteorological Monitoring Guidance for Regulatory Modeling
Applications*, EPA-454/R-99-005, 2000), so the window refuses the two together. Towards the equator the depth of the layer whose wind is known,
:math:`0.1 u_*/|f|`, has no limit, hence the limit on the latitude.
With the land cover map the arriving wind takes the roughness of the ground upwind (``wind.upstream_roughness: auto`` with
``wind.fetch_length`` 1000 m); with your own map it takes the mean of :math:`\ln z_0` over the site. The trees have a drag coefficient of
0.2 and a leaf area index of 1, 3 or 5. Where the land cover is forest and a tree file is given, the ground under
the trees has the roughness of grass; one value or your own map must be that of the ground under the trees. The wind given
is that of open ground before the forest. A run stops at 6000 iterations if it is not steady before. Every other key keeps the
default of this page; change ``case.yaml`` and run it with ``make_steer_case.py`` for more.

**Solver settings** names the solver, the processors and the MPI command. An empty name uses the steer beside a frozen
window, else the one on ``PATH``. With more than one processor steer starts through the MPI command, ``mpiexec -n {ranks}``, where
the window puts the number of processors for ``{ranks}``. One processor is the default; the full solution at medium detail can take over half
an hour on one.

**Limits.** The land cover classes are for ground without airports and outside arid regions, with no snow. Points of a tree
or roughness file are longitude and latitude, or metres in the site's UTM zone. A place search sends the words
typed to OpenStreetMap's Nominatim when **Find** or Return is pressed; nothing else is sent.

On Windows, the installer of :doc:`packaging` gives the window, these tools and ``steer.exe`` with no Python to install.
By hand, PyInstaller freezes the window and the command-line tools into one folder (``tools/steer_gui.spec``, rasterio left
out):

.. code-block:: bash

   cd tools
   pyinstaller --noconfirm steer_gui.spec              # dist/steer_gui/steer_gui.exe, make_steer_case.exe, ...

Put the CPU ``steer.exe`` in ``dist/steer_gui/`` beside ``steer_gui.exe``. ``steer_gui --run-and-close PROJECT_FOLDER`` tests an installed window: it opens the
project, runs it, saves two pictures of the result in its folder and closes with exit status 0 when the run ended steady and was drawn. The frozen window runs the solver named in
**Solver settings**, else the one beside it. It reads GeoTIFF terrain with its built-in reader only.

Data and acknowledgements
-------------------------

The terrain download uses the `Terrain Tiles <https://registry.opendata.aws/terrain-tiles/>`_ on the Registry of
Open Data on AWS, made by Mapzen and maintained by the Tilezen project (`tilezen/joerd
<https://github.com/tilezen/joerd>`_). We thank Mapzen, Tilezen and Amazon Web Services for making them free to use
with the attribution below. The tiles merge several sources; their attribution, which a product made from them must
carry, is listed in `joerd's attribution file <https://github.com/tilezen/joerd/blob/master/docs/attribution.md>`_.
It includes SRTM (NASA and USGS), GMTED2010 (USGS), the 3D Elevation Program (USGS), ETOPO1 (NOAA), and national
models of several countries. No tile is redistributed in this repository; the download fetches them to the user's
cache.

The download follows FastWindTerrain's ``cases/casegen.py`` (the same tiles, a cache of raw tiles and no partial
file left behind) and the tile layout used by massconsistent_amr's ``terrain_reader_srtm.py`` and by amrTerrain.
No code is copied from them.

The window's land cover is the National Land Cover Database (NLCD) 2021 of the U.S. Geological Survey (Dewitz, J., 2023,
*National Land Cover Database (NLCD) 2021 Products*, U.S. Geological Survey data release,
https://doi.org/10.5066/P9JZ7AO3), served by the `Multi-Resolution Land Characteristics Consortium <https://www.mrlc.gov>`_.
It is in the public domain. Its roughness lengths are those of Table 6-6 of the *User's Guide for the AERSURFACE Tool* of the
U.S. Environmental Protection Agency (EPA-454/B-26-007, 2026). Place names come from `OpenStreetMap
<https://www.openstreetmap.org/copyright>`_ through its Nominatim service; the data are © OpenStreetMap contributors under the
Open Database License. We thank the USGS, the MRLC Consortium, the EPA and the OpenStreetMap contributors. No land
cover map and no place names are redistributed here; the window fetches them for the site.

``surface.landscape`` reads the products of `LANDFIRE <https://landfire.gov>`_, the Landscape Fire and Resource
Management Planning Tools of the U.S. Department of the Interior and the U.S. Department of Agriculture Forest Service,
distributed by the U.S. Geological Survey. We thank the LANDFIRE program for making them public. No LANDFIRE data are
redistributed here. The fuel bed depths are those of Anderson (1982, *Aids to determining fuel models for estimating
fire behavior*, USDA Forest Service General Technical Report INT-122) and of Scott and Burgan (2005, *Standard fire
behavior fuel models: a comprehensive set for use with Rothermel's surface fire spread model*, RMRS-GTR-153), as
WindNinja tabulates them. The rules that turn fuels and canopy into roughness are those of `WindNinja
<https://github.com/firelab/windninja>`_, a work of the U.S. government in the public domain; we thank its authors at
the Missoula Fire Sciences Laboratory. ``slope_wind`` follows WindNinja's diurnal model in the same way
(``src/ninja/cellDiurnal.cpp``, ``solar.cpp``, ``Shade.cpp``); its formulas are written again here and no code is copied. ``stability`` uses the class table of
its ``stability.cpp`` and the same heat flux. The sun's
position uses the low-precision formulas of the Astronomical Almanac, as NREL's SOLPOS does; its tests use the examples published
with SOLPOS and with NREL's Solar Position Algorithm (Reda and Andreas, NREL/TP-560-34302). We thank their authors.

Case keys
---------

``Tests/inputs_yaml_reference`` holds the same keys as a commented YAML file to copy lines from: remove the leading
``# `` of the lines needed and what is left is a case file, with each key's meaning still a comment. It is written by
``tools/make_steer_case.py --write-yaml-reference Tests/inputs_yaml_reference``; the CTest ``steer_case_selftest``
fails when the file differs from what the tool writes, when the uncommented file is not YAML, or when a key or a
default in it differs from the table below. ``Tests/inputs_reference`` is its counterpart for STEER's own deck
inputs (:doc:`inputs`).

.. include:: case_setup_keys.inc

Limits
------

- Lateral faces are inflow, outflow, slip or periodic; one wind direction per run folder.
- The tool writes the column first guess for the geostrophic drives only; the other drives start from the profile.
- Nested patches are one level deep (a patch inside the parent, not inside another patch) and one-way: each
  patch is its own deck with ``nest`` faces. The tool does not write the nests of one run (``nest.names``) or a
  two-way option (``nest.feedback``).
- The tool writes steady decks (``steady.stage = simplec``). For the Newton stage or an unsteady run, change the
  stage through ``steer_inputs`` and set ``model.lee_setting: none``, since both stages refuse the upwind blend of
  the recommended setting; an unsteady deck also needs the ``unsteady.*`` keys and no steady-stop keys
  (:doc:`howto`). ``tools/check_steer_inputs.py`` checks decks of every stage and with nests.
- A land-cover raster (``surface.roughness_map``) finer than ``terrain.point_spacing`` is sampled, one point of the
  raster for each point kept, not averaged as ``surface.landscape`` is.
- A nested patch takes the roughness and canopy points of its parent, at the parent's spacing.
- With ``surface.landscape`` and ``trees: roughness`` the displacement height is written to ``vegetation.xyz`` and does
  not enter the run (`Fuels and canopy from a landscape file`_).
- ``forecast`` compares the model's 10 m wind with the library's at 10 m in the library's convention. Over forest taken as roughness (:math:`z_0 = 2` m)
  a library of heights above the vegetation gives an 11 % lower wind than one above the ground; the tool prints a note.
- Heights above the vegetation (``wind.height_above``, ``--heights-above``) take the displacement height as 0.75 and :math:`z_0` as 0.1 of the
  vegetation's height everywhere, also where :math:`z_0` comes from a land-cover map or stands for something else than
  plants, such as buildings. The STEER window has no control for either option.
- A terrain file must cover the domain and its margin; gaps are refused unless ``terrain.fill_voids`` is given.
