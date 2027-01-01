Limitations
===========

What STEER does not do, by topic, with a link to the page that has the detail. A deck that asks for a combination
STEER cannot run stops at the start with a message that names the input. ``tools/check_steer_inputs.py`` finds most of
these before the run.

The flow
--------

- **Steady first.** The main solver looks for one steady state. Some flows have none: bluff bodies that shed vortices,
  light wind under a strong inversion. The run then ends "not steady". :doc:`walkthroughs/unsteady` follows such a
  flow in time, first order in time.
- **RANS.** Turbulence is modelled, not resolved. There are no gusts in the answer, only the mean wind and the
  turbulent kinetic energy.
- **Separation behind hills** depends on the closure's setting. The recommended one reaches the measured lee on some
  benchmarks and not on others (:doc:`turbulence_model`, Recommended setting; :doc:`results`).
- **Dry air.** Water vapour is a passive scalar. No cloud, rain, fog, latent heat or radiation (:doc:`vapour`).
- **Constant density** apart from buoyancy.

Terrain and mesh
----------------

- Terrain-following cells get skewed on very steep ground. :doc:`terrain_coordinates` describes the mesh checks, and
  :doc:`walkthroughs/immersed` the alternative.
- An immersed or hybrid ground is for neutral, steady runs on one mesh level (:doc:`immersed_terrain`, Limits).
- On steep terrain with cells of 128 to 137 m the hybrid mesh's wind at 10 m differs by 7 to 40 % (rms, above the partly solid cells)
  from the terrain-following mesh's and is mostly slower. Keep the terrain-following mesh there (:ref:`where not to use it <hybrid-coarse-terrain>`).
- Nests in one run refine by two, in x and y only (:ref:`nests-one-run`). A separate patch takes 2, 4, 8 or 16.

Weather models
--------------

- ``tools/make_hrrr_case.py`` sets up HRRR hours in the contiguous United States. For another weather model you write
  the parent checkpoint and the maps yourself (:doc:`walkthroughs/weather_model`).
- ``make_steer_library.py forecast`` reads the 10 m wind of HRRR, RAP, the NAM nest, GFS, NBM and your own WRF files, and
  fits one neutral library wind to each hour (:ref:`Forecast hours of a weather model <library-forecast>`).
- ``make_forecast_runs.py`` starts one neutral run from each hour's 10 m wind. The run holds that wind at the faces, and
  ``collect`` corrects its speed with one factor, not its pattern (:ref:`One run for each forecast hour <hourly-runs>`).
- ``make_station_run.py`` matches one speed factor and one turn of the driving wind to weather stations, in neutral air. It has
  not been compared with measured stations (:ref:`A run from weather stations <station-runs>`).
- One hour at a time, taken as steady. In the patches of ``make_hrrr_case.py`` the wind aloft is the parent's:
  above HRRR's boundary-layer height, and no lower than 300 m above the ground (``--hold-floor``).
- ``make_hrrr_hours.py`` runs several HRRR hours, each a steady run from its own start. Every hour first gets the
  mass-consistent wind over the fine terrain, and keeps it, marked in the table, where its patch does not become steady; it has no wakes, separation,
  buoyancy or drag of that terrain, and it keeps the parent's vertical wind through the top (:ref:`Several hours <hrrr-hours>`).
- ``mast.profile_files`` relaxes the solved wind towards measured profiles near their stations. It has been compared
  with towers at one site on one day, and it hides a model error near a station, it does not explain it (:doc:`mast_relaxation`).

Forests, buildings and solar arrays
-----------------------------------

- **Forests** are drag on the air and heat from the leaves, with no trunks and no gaps (:doc:`canopy`).
- **Buildings** need at least a few cells across. One mesh level (:doc:`buildings`, Limits).
- **Solar panels** have no turbulence source of their own, and their loads change with the cell size. They have not been
  compared with measurements (:doc:`pv_arrays`, Limits).

Wind libraries and files for other programs
-------------------------------------------

- A library scales one run per direction to any speed. That holds in neutral air without the Coriolis force (:doc:`case_setup`, A wind
  library from a sweep).
- GIS and fire-model files were checked with file readers, not inside those programs.

What works with what
--------------------

"—" means STEER refuses the pair. Three pairs have conditions:

- a frozen temperature *needs* coarse levels, unless the run is a patch of a parent;
- a forest on hybrid terrain cannot heat the air (``canopy.heat``);
- panels in an unsteady run cannot use ``pv.theta_mode = energy_balance``, ``pv.force_file`` or
  ``pv.table_wind_file``.

.. list-table::
   :header-rows: 1
   :widths: 28 12 12 12 12 12 12

   * -
     - Coarse levels
     - Nests in the run
     - Hybrid terrain
     - Newton stage
     - Unsteady
     - Lee blend
   * - Forest
     - yes
     - yes
     - yes
     - yes
     - yes
     - yes
   * - Buildings
     - —
     - —
     - —
     - —
     - yes
     - yes
   * - Panels
     - —
     - —
     - —
     - —
     - yes
     - yes
   * - Porous array
     - —
     - —
     - —
     - —
     - —
     - yes
   * - Water vapour
     - yes
     - —
     - —
     - yes
     - —
     - yes
   * - Frozen temperature
     - yes
     - yes
     - —
     - —
     - —
     - yes

The "lee blend" is ``convection.hybrid_sigma_max``, part of the recommended setting for separated lees. The unsteady
and Newton stages refuse it, so leave it out with them.

Solvers and machines
--------------------

- The steady verdict needs double precision. Single precision compiles but is not used for results.
- CI compiles the CUDA, HIP and SYCL builds and does not run them (:doc:`ci`). :doc:`scaling` has GPU runs on NVIDIA
  H100.
- MPI and GPUs, no OpenMP. Windows builds run on one rank (:doc:`building`).
- Nonlinear multigrid is not implemented. The coarse levels only give the fine mesh a better start
  (:doc:`grid_hierarchy`).
