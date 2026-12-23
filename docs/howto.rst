How-to guides
=============

Short recipes for common tasks. Each assumes you have run :doc:`tutorial_column` and know how an input file looks.
The full list of inputs is in :doc:`inputs`.

.. contents:: On this page
   :local:
   :depth: 1

Change an input from the command line
-------------------------------------

Add ``key=value`` after the input file:

.. code-block:: bash

   mpirun -n 4 build-rel/steer inputs steady.max_iterations=500 io.plot_file=test_plt

Use this for keys that the input file does not set: a key given twice is refused. To change a key the file sets,
edit the file (or a copy of it).

Restart a run
-------------

Every run writes a checkpoint at the end, ``<io.chk_file>NNNNN``. To continue from it, for example with more
iterations:

#. Copy the input file. In the copy, remove every ``init.*`` key (a restart takes its state from the checkpoint)
   and raise ``steady.max_iterations`` if needed.
#. Give the checkpoint directory on the command line:

   .. code-block:: bash

      mpirun -n 4 build-rel/steer inputs_restart io.restart=steady_chk01000

- The mesh and terrain inputs and the floating-point precision must match the checkpoint. The number of ranks and
  ``mesh.max_grid_size`` may change.
- ``steady.max_iterations`` counts the iterations of the whole run, restarts included.
- The run stops if it would overwrite the checkpoint it read. Change ``io.chk_file`` if needed.
- A restarted run reproduces the uninterrupted run bit for bit on the same ranks and box layout, over flat ground and
  over terrain. A checkpoint written before #57 (October 2026) restarts too; over terrain the continued run then
  follows the current wall model (:doc:`boundary_conditions`), so it is not the run the checkpoint came from. The
  same holds for a checkpoint written before #60: its residual reference counts box-seam and periodic
  faces twice. A driver history of format 1 to 3 does not record its norm (main wrote format 3 both before and
  after #60), and the restart says so in the log; format 4 records it.

Use your own terrain
--------------------

**From a point cloud.** Write the terrain as ``x y z`` lines (metres, one point per line) and set

.. code-block:: text

   terrain.type = xyz
   terrain.file = my_terrain.xyz
   terrain.idw_neighbors = 6     # points used for each mesh node
   terrain.idw_power     = 2     # inverse-distance weight exponent

Each mesh node gets the inverse-distance-weighted height of its nearest points. The points should cover the whole
domain, including a margin beyond its edges.

**From an ERF terrain file.** Set ``terrain.type = erf_grid`` and ``terrain.file`` to ERF's structured terrain file,
as in :doc:`walkthroughs/terrain`.

**Check the mesh first.** Run with ``steady.stage = none`` (the default): STEER builds the mesh, prints its
quality report, writes a plotfile and a checkpoint, and stops. Look at the largest slope and the smallest layer thickness. If STF
smoothing reports capped levels, lower ``terrain.gamma_m`` or raise the domain top.

Set the wind direction with inflow and outflow
----------------------------------------------

``bc.inflow_direction`` is the direction the wind blows *towards*, in degrees from the x axis, counter-clockwise.
Make the faces the wind enters through ``inflow`` and the faces it leaves through ``outflow``:

.. list-table::
   :header-rows: 1
   :widths: 30 25 45

   * - Wind from
     - ``bc.inflow_direction``
     - Faces
   * - West
     - 0
     - ``bc.xlo = inflow``, ``bc.xhi = outflow``, ``ylo``/``yhi`` slip or periodic
   * - South-west
     - 45
     - ``bc.xlo = bc.ylo = inflow``, ``bc.xhi = bc.yhi = outflow``
   * - North
     - 270
     - ``bc.yhi = inflow``, ``bc.ylo = outflow``, ``xlo``/``xhi`` slip or periodic

A periodic direction needs ``mesh.is_periodic = 1`` in that direction and ``periodic`` on both of its faces. A
non-periodic direction needs ``mesh.is_periodic = 0``.

Choose the vertical grid
------------------------

- **Uniform layers:** set nothing; the layer thickness is the domain height divided by ``mesh.n_cell`` z.
- **Stretched layers to a fixed top:** set ``mesh.dz0`` (the first layer); the stretching ratio is computed so the
  layers reach ``mesh.prob_hi`` z.
- **Stretched layers with a fixed ratio:** also set ``mesh.stretch_ratio``; the top is wherever the layers end.
- **Your own levels:** list the ``mesh.n_cell`` z + 1 heights, starting at 0, in a file and set
  ``mesh.zlevels_file``.

Put a few cells inside the surface layer: a first cell of a few metres for typical terrain studies.

Add stratification and a damping layer
--------------------------------------

Give the potential-temperature sounding as heights and values:

.. code-block:: text

   bc.theta_profile_z = 0.   700.  1000.
   bc.theta_profile   = 300. 300.  309.
   bc.zhi_theta_grad  = 0.03          # K/m through the top
   forcing.gravity    = 9.81          # the default; 0 switches buoyancy off

In stable air, hills launch gravity waves. Absorb them with a Rayleigh layer near the top, on :math:`w` and
:math:`\theta` together:

.. code-block:: text

   bc.rayleigh_zdamp    = 700.        # start height (m)
   bc.rayleigh_dampcoef = 0.2         # strength (1/s)
   bc.rayleigh_fields   = w theta

With inflow and outflow faces, a sponge layer (``bc.sponge_width``, ``bc.sponge_strength``) damps reflections at the
sides.

Add Coriolis forcing and a geostrophic wind
-------------------------------------------

.. code-block:: text

   forcing.coriolis    = 1
   forcing.latitude    = 45.
   forcing.geostrophic = 1
   forcing.ug          = 10.
   forcing.vg          = 0.

Start such cases from the single-column profile, ``init.first_guess = column`` (:doc:`initial_conditions`). It
removes the slow inertial adjustment and typically halves the iterations.

.. _named-setups:

Name the boundary-layer set-up
------------------------------

``abl.drive`` says what pushes the flow and ``abl.theta`` how :math:`\theta` is treated. Neither adds physics. A name
gives the keys below a default when the deck leaves them out, then checks the deck's final inputs. A key that
contradicts the name stops the run, naming the name and the key. A named run matches the same deck with the keys written out, bit
for bit. Other values, such as ``forcing.latitude``, ``forcing.ug`` and ``bc.inflow_ustar``, stay in the deck.

.. list-table::
   :header-rows: 1
   :widths: 20 26 30 24

   * - ``abl.drive``
     - Defaults it sets
     - The deck must have
     - Use and limit
   * - ``inflow_only``
     - none
     - An inflow face; no Coriolis, no pressure gradient
     - Short domains. The profile decays with fetch.
   * - ``couette``
     - ``bc.inflow_tke_length = unbounded``, ``turb.max_geom_lscale = 1e6``
     - Log-law inflow, a surface layer with a uniform ``bc.surface_z0`` equal to ``bc.inflow_z0``, ``bc.zhi = no_slip_wall``
       with a ``bc.zhi_wall_velocity`` along ``bc.inflow_direction``; no Coriolis,
       no pressure gradient; ``abl.theta = neutral``
     - A constant-stress layer with little drift. The lid is artificial, and its speed is not checked against the log law.
   * - ``pressure_driven``
     - none
     - A horizontal ``forcing.pressure_gradient``, ``bc.zhi = slip_wall``; no Coriolis. Over a uniform :math:`\theta`, no
       Rayleigh layer on :math:`u, v`; over a stratified one, a Rayleigh layer on :math:`u, v` (above an inversion the
       wind has no steady state without it, and :math:`u_*^2 = F H` then does not hold)
     - Shallow domains, :math:`u_*^2 = F H`. The wind does not turn with height.
   * - ``geostrophic_column``
     - ``forcing.coriolis = 1``, ``forcing.geostrophic = 1``
     - ``forcing.ug``, ``forcing.vg`` or ``init.column_target_*``; ``init.first_guess = column`` or a restart; inflow
       faces take ``bc.inflow_profile = column`` (the run's own column; needed with a target wind) or ``file``; no
       pressure gradient
     - Deep domains (top near 1.5 km or higher). With ``file``, the table comes from an earlier periodic run's
       ``io.column_guess_file``.
   * - ``geostrophic_inflow``
     - ``forcing.coriolis = 1``, ``forcing.geostrophic = 1``
     - ``forcing.ug`` or ``forcing.vg``; an inflow face; no pressure gradient
     - Rotation with a given inflow, such as a measured one. An inflow that is not in balance turns over the fetch.

.. list-table::
   :header-rows: 1
   :widths: 20 26 54

   * - ``abl.theta``
     - Defaults it sets
     - The deck must have
   * - ``neutral``
     - none
     - Uniform ``bc.theta_profile`` (and table), a neutral surface, a neutral column first guess, no ``bc.zhi_theta_grad``, ``simplec.theta = solve``, no ``canopy.heat``
   * - ``capped``
     - ``bc.rayleigh_fields = w theta``
     - A sounding (or table) that rises and never falls, a neutral column first guess, ``bc.zhi_theta_grad`` > 0 and a Rayleigh layer on :math:`w` and
       :math:`\theta` (the heat through the top needs a sink), a neutral surface, ``simplec.theta = solve``
   * - ``frozen``
     - ``simplec.theta = frozen``
     - A stratified ``bc.theta_profile`` or table (``geostrophic_column``: a table), a neutral surface and column. The
       limits of ``simplec.theta = frozen`` apply: grid sequencing or a patch of a parent run, no restart, no Newton
       stage. A patch with ``nest`` faces on its four sides holds the parent's :math:`\theta`: the deck still needs
       ``bc.theta_profile``, which is then not used.
   * - ``surface_flux``
     - ``bc.surface_stability = heat_flux``
     - A surface layer with a non-zero ``bc.surface_heat_flux`` or ``init.column_mol``; a heat sink, an outflow face,
       a Rayleigh layer on :math:`\theta` or a marching column (``init.column_time`` > 0); ``simplec.theta = solve``.
       A column first guess also needs the ``init.column_stability`` that :doc:`initial_conditions` gives.

With ``bc.inflow_profile = file`` the air's :math:`\theta` is the table's, and ``bc.theta_profile`` is the reference
only. ``capped``, ``frozen`` and ``surface_flux`` refuse ``forcing.gravity = 0``. The two keys can be used alone; every pair
is allowed except ``couette`` with anything but ``neutral``. The named set-ups do not cover a geostrophic wind that
varies with height. Coriolis without a geostrophic wind, and Coriolis with a pressure gradient, have no name: the
former has nothing to balance the Coriolis force and the latter duplicates geostrophic forcing.

.. _converge-faster:

Converge faster
---------------

On a CPU build the defaults are line LU-SGS with two sweeps and a CFL cap of 8, the setting with the fewest
iterations on Askervein (:ref:`askervein-erf-mesh`). A GPU build keeps z-line
Jacobi; give the same settings there explicitly. The hill cases were measured at a cap of 16:

.. code-block:: text

   steady.sweep        = lusgs        # the CPU default
   steady.zline_sweeps = 2            # the default
   steady.cfl_max      = 8.           # the default with lusgs; 16 on the 2-D hill LU-SGS decks
   steady.residual_ref_iterations = 5 # the default; a longer reference window holds the CFL at cfl0
   init.first_guess    = column       # with Coriolis forcing; otherwise profile

Then, depending on the case:

- **Larger terrain meshes:** add grid sequencing. It needs ``mesh.n_cell`` and ``mesh.max_grid_size`` in x and y
  divisible by :math:`q^{L-1}` (:math:`q` = ``mesh.hierarchy_ratio``, default 2):

  .. code-block:: text

     mesh.hierarchy_levels = 3
     steady.sequencing     = 1

  For two levels at refinement 4 4 1 instead of three at 2 2 1 (``n_cell`` and ``max_grid_size`` in x and y
  divisible by 4):

  .. code-block:: text

     mesh.hierarchy_levels = 2
     mesh.hierarchy_ratio  = 4
     steady.sequencing     = 1

- **The geostrophic wind has u and v of opposite sign:** add ``steady.line_alternate = 1``.
- **Thin first cells (aspect ratio far above 10) on flat or gentle terrain:** add ``simplec.w_vnn_cap = 16``. Over
  steep terrain the default slope margin (``simplec.w_vnn_cap_slope_margin = 4``) lowers the cap where needed; see
  :ref:`Slope margin <slope-margin>` in :doc:`results`.
- **Many small boxes:** the LU-SGS sweeps lag the coupling across box faces, so very small boxes
  (``mesh.max_grid_size``) cost extra iterations.

Fix a run that does not converge
--------------------------------

Look at the log first: which residual stays high, and does the CFL number keep dropping back?

- **Residuals grow after the CFL reaches its cap:** lower ``steady.cfl_max`` (for example 16 → 8, or 4 → 2 with
  z-line Jacobi).
- **Oscillation in stratified flow:** add a Rayleigh layer on ``w theta``; keep ``simplec.pressure_reltol`` at
  1e-3 or tighter.
- **The θ residual levels off well below its start:** a boundary layer under an inversion warms slowly without end.
  Lower ``steady.residual_drop_orders`` (for example to 2) and rely on ``steady.residual_tol``, as in
  :doc:`tutorial_flat_abl`.
- **Very slow decay of w on thin cells:** see the vertical-velocity cap above.

A run that stops at ``steady.max_iterations`` still writes its plotfile and checkpoint, so you can inspect it and
restart. If the flow itself may be unsteady, see the next recipe.

Run unsteady RANS
-----------------

Use this when a steady run reaches no verdict and the flow may have no steady state (a wake that sheds vortices),
or when the time history is wanted. Take the steady deck and change the stage:

.. code-block:: text

   steady.stage           = unsteady
   unsteady.stop_time     = 4800.     # s; required
   unsteady.dt            = 2.        # s; or unsteady.cfl = 1. for a step from the convective CFL number
   unsteady.average_start = 2400.     # s; means and variances are taken after this time
   unsteady.probes_file   = probes.txt   # optional: one "x y h" per line, h the height above the ground

- **Remove the keys of the steady stop.** ``steady.max_iterations``, ``steady.residual_drop_orders``,
  ``steady.monitor_rel_tol``, ``steady.monitor_window``, ``steady.confidence``, ``steady.confidence_height`` and
  ``io.iteration_log`` have no effect in an unsteady run and are refused. ``steady.residual_tol`` stays: it is the
  floor of each step's inner stop.
  ``steady.probes_file`` is refused too: ``unsteady.probes_file`` names the probes of an unsteady run.
- **Not supported.** Grid sequencing (``steady.sequencing = 1``), the near-ground upwind blend
  (``convection.hybrid_sigma_max`` > 0), a relaxation of :math:`\nu_t` that ends with the residual
  (``turb.nut_relax_end`` > 0), nests (``nest.names``) and an immersed ground
  (``terrain.representation = immersed_forcing`` or ``hybrid``). The run stops with a message that names the key.
- **Start from the steady run.** Give the checkpoint of a ``steady.stage = simplec`` run as ``io.restart`` (and
  remove the ``init.*`` keys). The time starts at 0 from that state, which shortens the transient. A
  ``simplec_newton`` checkpoint cannot be used. A deck that sets the upwind blend or
  ``simplec.theta = frozen`` is refused with ``io.restart``. The unsteady deck sets neither, so by these checks it
  reads the checkpoint of such a steady run and continues without them (the blend is not in the checkpoint); no
  test covers this start.
- **Choose the step.** Backward Euler is first order and damps oscillations: resolve a shedding period with many
  steps, and halve the step to see how much the amplitude changes (:doc:`buildings`, Validation, has the cylinder's
  numbers).
- **Each step** is converged by at most ``unsteady.max_inner`` inner iterations (50) to
  ``unsteady.inner_drop_orders`` orders (3). The log has one line per step; the summary counts the steps that
  reached the limit.
- **Outputs.** Every plotfile holds the running means and variances (``u_mean`` … ``tke_var``). The probe values
  go to ``<io.plot_file>_probes.csv``. ``unsteady.plot_interval`` and ``unsteady.checkpoint_interval`` write
  plotfiles and checkpoints every so many steps. A later run continues from an unsteady checkpoint with the same
  ``unsteady.average_start`` and a later ``unsteady.stop_time``.
- **Reading the result.** Move the averaging window later (``unsteady.average_start``). A variance that falls
  comes from the start-up; one that stays marks a flow that is unsteady. :doc:`results` (Time mean of the unsteady
  run against the steady run) compares the two solvers in three runs on two cases.

The method is in :ref:`physical-time-term` and :ref:`time-driver`, the outputs in :ref:`unsteady-outputs`, and
the inputs in :doc:`inputs` (``unsteady``).

Add a forest, buildings or a nest
---------------------------------

- **Forest canopy.** ``canopy.type = patches`` (ERF's forest file) or ``map`` (height and leaf-area files);
  :doc:`canopy` gives the files and the drag, turbulence and heat options.
- **Buildings.** ``buildings.type = immersed_forcing`` with a height map (``buildings.file``); :doc:`buildings`
  gives the formats and what the run refuses (line LU-SGS sweeps, the Newton stage, coarse levels).
- **A nest.** Name it and give its two horizontal corners; it takes everything else from the outer deck
  (:ref:`nests-one-run`):

  .. code-block:: text

     nest.names   = hill
     nest.hill.lo = 400 300      # x y (m)
     nest.hill.hi = 1200 900

  The corners lie on cell faces of the outer mesh, at least two outer cells inside a face that is not periodic.
  The deck needs ``steady.stage = simplec`` or ``simplec_newton`` and ``io.write_checkpoint = 1``, and the nests
  run only if the outer domain reaches its steady verdict. ``nest.feedback`` chooses a two-way option
  (:ref:`two-way-nests`).

View and check the results
--------------------------

- **Visualization.** Open the plotfile directory in ParaView ("AMReX/BoxLib Grid Reader"), VisIt or yt.
- **Profiles in Python.** ``extern_erf/erf_plotfile.py`` reads plotfiles with the Python standard library only; see
  :doc:`tutorial_column`.
- **ERF's checks.** Set ``io.turb_plot_file``. ERF's scripts ``extern_erf/check_neutral.py``, ``check_hill.py`` and
  ``check_hill3d.py`` then read the turbulence plotfile directly.
- **Compare two runs.** AMReX's ``amrex_fcompare`` compares two plotfiles field by field.

Run on GPUs and on Kestrel
--------------------------

Build with CUDA for an NVIDIA H100:

.. code-block:: bash

   cmake -S . -B build-gpu -DCMAKE_BUILD_TYPE=Release -DSTEER_GPU_BACKEND=CUDA -DAMReX_CUDA_ARCH=9.0
   cmake --build build-gpu -j 8

Run one MPI rank per GPU. On a GPU, ``steady.line_order = diagonal`` lets the LU-SGS sweeps run one column per thread.

On NLR Kestrel, ``tools/kestrel/build_kestrel.sh cpu`` or ``gpu`` builds with the right modules (:doc:`building`).
