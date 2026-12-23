HRRR and other weather models
=============================

A weather model such as NOAA's High-Resolution Rapid Refresh (HRRR) forecasts the wind on a 3 km grid. It knows the
weather aloft but not the ridge and the gully below it. STEER can take the model's wind on its side faces and aloft,
and solve the wind near the ground over finer terrain.

**You will** do this twice over: first with a small run that anyone can repeat, where a coarse STEER run plays the
part of the weather model; then with the list of what a real HRRR hour has to supply.

**You need** 2 MPI ranks and about 10 seconds.

.. important::

   The repository has no script that turns HRRR files into STEER files. You make the parent checkpoint and the maps
   described below with your own tools. The first half of this page needs no weather data.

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

What a real HRRR hour has to supply
-----------------------------------

.. list-table::
   :header-rows: 1
   :widths: 32 36 32

   * - From the weather model
     - Goes to
     - Needed?
   * - Wind, potential temperature and turbulence in 3-D
     - The parent checkpoint (``bc.nest_parent``)
     - Yes
   * - Boundary-layer height
     - ``turb.convective_zi_file``, and ``bc.rayleigh_zi_file`` to hold the wind above it
     - By day. Without the second, the wind is held above ``bc.rayleigh_zdamp`` only
   * - Surface heat flux
     - ``bc.surface_heat_flux_file``, or one value in ``bc.surface_heat_flux``
     - Yes. Positive by day, negative at night; without it the ground layer is neutral
   * - Roughness length
     - ``bc.surface_z0_file``
     - If it varies over the patch
   * - Pressure gradient
     - ``forcing.pressure_gradient_file``
     - Optional; read its limits first (:ref:`pressure-gradient-file`)

The steps below, and the settings after them, come from trial runs with HRRR whose decks are not in the repository. Take
them as a starting point; no test covers them.

#. **Make the parent mesh.** Run STEER on the weather model's terrain with 1 km cells over about 50 km, and any simple
   wind. ``steady.stage = none`` is enough: you only want a checkpoint with the right layout.
   Give it the layers you want in the last patch (top, first layer, stretching: table below). Every patch must have
   exactly its parent's layers.
#. **Put the model's fields into that checkpoint.** Interpolate them by height above the ground, not by height above
   sea level, since the two terrains differ. Turn the winds from the model's grid to your map's east and north.
   The fields to replace are ``u``, ``v`` and ``w`` (on the cell faces) and ``theta`` and ``tke`` (cell centres) in the
   checkpoint's ``Level_0`` folder, in AMReX's MultiFab format (:doc:`../output`).
#. **Step down in size.** An intermediate patch of 500 m cells, then a patch of 125 m cells over 25 km (``bc.nest_ratio``
   2, then 4). Each patch lies on its parent's cell faces, at least two parent cells inside its sides.
#. **Blend the terrain** near the patch's faces to the parent's (``terrain.nest_blend_width``, about 1 km), so the
   wind does not hit a step there. A log warning about the net flux usually means the patch's ground differs from the
   parent's at the faces.
#. **Use a forecast hour** (f01 or later) rather than the analysis (f00), whose vertical wind is close to zero.

.. list-table:: Recommended settings for a patch of 125 m cells
   :header-rows: 1
   :widths: 46 54

   * - Setting
     - Start from
   * - Domain top
     - The relief plus 3000 m
   * - First layer and stretching
     - 10 m, ratio 1.08
   * - ``bc.rayleigh_zdamp``
     - 0.7 × the top
   * - ``turb.convective``
     - ``zi_balance`` by day
   * - ``turb.long_tail_length``
     - Off. About 30 m if the turbulence dies out at night; larger values mix too much (:doc:`../turbulence_model`)
   * - ``turb.realizability``, ``turb.nut_relax``
     - 0.309, 0.5
   * - ``forcing.coriolis``, ``forcing.latitude``
     - 1, the site's latitude

What to expect: over one daytime hour at a flat site in Oklahoma, the patch's wind differed from the forecast that
drove it by 0.39 m/s (rms) without a convective option and 0.21 m/s with ``zi_balance`` (:doc:`../turbulence_model`).
Those runs used ``simplec.theta = frozen`` and damped only the vertical wind aloft.
That compares two models. It is not an error against measurements.

Limits
------

- One hour at a time, taken as steady. The patch does not follow the weather as it changes.
- Dry air. Choose hours without low cloud or rain.
- Stable nights are harder: a run may stop without a steady verdict. Read the log before you use the wind.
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
developers. No HRRR data is in this repository.

Where next
----------

- :ref:`the held layer <nest-rayleigh-parent>` and :ref:`its base per column <nest-rayleigh-column>`: the equations of the held layer, and related work.
- :ref:`convective-length`: the daytime mixing.
- :doc:`nests`: a nest inside one STEER run, with no weather model.
