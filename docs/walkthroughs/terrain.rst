Wind over complex terrain
=========================

**You will** pick a site by latitude and longitude, download its elevation, and compute the steady wind over it. Then
you will run Askervein Hill from a hand-written deck.

**You need** 2 MPI ranks (one for the butte), about 2 minutes and an internet connection for the elevation tiles.

.. figure:: ../figures/walkthroughs/terrain_butte.png
   :width: 100%

   Big Southern Butte, Idaho, in an 8 m/s wind from the south-west. Left: the speed 10 m above the ground, with
   terrain contours. The wind is fastest on the ridges and slow in the long wake to the north-east. Right: a vertical
   slice.

Describe the site
-----------------

One YAML file holds the whole case:

.. literalinclude:: files/butte.yaml
   :language: yaml

``wind.direction`` is where the wind comes *from*, clockwise from north, as in a weather report. ``border`` blends the
terrain to flat ground near the faces, so the wind enters and leaves over level ground.

Run it
------

.. code-block:: bash

   mkdir -p $REPO/runs/terrain && cd $REPO/runs/terrain
   cp $REPO/docs/walkthroughs/files/butte.yaml .
   python3 $REPO/tools/fetch_terrain.py butte.yaml
   python3 $REPO/tools/make_steer_case.py butte.yaml
   cd butte && MPI="mpirun -n 1" ./run.sh
   grep "steady after" log.txt

#. ``fetch_terrain.py`` downloads the elevation tiles once, keeps them in a cache, and writes ``dem.asc``, a
   grid in longitude and latitude. The case tool converts it to metres east and north.
#. ``make_steer_case.py`` writes the case folder ``butte``. It prints the mesh (64 × 64 × 37 cells) and the relief
   (776 m), and runs the deck checker.
#. ``run.sh`` runs STEER. It solves two coarser meshes first, then the full one:

.. code-block:: text

   steer: steady after 378 iterations (378 over the run)

Look at the wind
----------------

.. code-block:: bash

   python3 $REPO/tools/steer_plot.py xy plt00378 --var speed --height 10 -o speed_10m.png
   python3 $REPO/tools/steer_plot.py xz plt00378 --var speed --y 0 -o slice.png
   python3 $REPO/tools/steer_plot.py profile plt00378 --var speed --x 0 --y 0 -o profile.png

``x`` and ``y`` are metres east and north of ``domain.center_lat_lon``.

Use your own site
-----------------

.. tab-set::

   .. tab-item:: Another place

      In your copy of ``butte.yaml`` change ``name``, ``center_lat_lon`` and ``half_width``, and delete the old
      ``dem.asc``. Then run ``fetch_terrain.py``, ``make_steer_case.py`` and ``run.sh`` again, without the ``cp`` line. Leave a
      few kilometres between the terrain you care about and the faces.

   .. tab-item:: Your own elevation file

      Give ``terrain.file`` an ESRI ASCII grid or a GeoTIFF, and ``domain.center`` in the file's own coordinates in
      place of ``center_lat_lon``. No download is needed (:doc:`../case_setup`).

   .. tab-item:: A roughness map

      ``surface.roughness_map`` takes the place of the single ``roughness`` where land cover varies
      (:doc:`../case_setup`).

   .. tab-item:: Several directions

      ``wind.directions: [180, 225, 270]`` runs one folder per direction. :doc:`library` turns them into a wind
      library.

Recommended settings
~~~~~~~~~~~~~~~~~~~~

The case tool already writes the first three rows.

.. list-table::
   :header-rows: 1
   :widths: 34 32 34

   * - Setting
     - Start from
     - Why
   * - Lee setting (``turb.realizability``, ``turb.nut_relax``, ``convection.hybrid_*``)
     - 0.309, 0.5, 0.1 and 2.5 × the relief
     - Lets the flow separate behind steep hills (:doc:`../turbulence_model`)
   * - ``turb.max_geom_lscale``
     - 100 m
     - Caps the size of the turbulent eddies
   * - Coarse levels first (``mesh.hierarchy_levels``)
     - 3
     - Fewer iterations on the full mesh
   * - ``mesh.first_layer``
     - 4 to 10 m
     - The wind at 10 m is then inside the mesh, not below the first cell centre
   * - ``mesh.cell_size``
     - As fine as you can afford; 200 m here for speed
     - Ridges and lees need several cells across them
   * - ``domain.top``
     - About four times the relief, as here
     - A low lid squeezes the flow over the summit

Askervein Hill, from a deck
---------------------------

The case tool writes a deck for you. This case shows a deck written by hand. Askervein is a 116 m hill on South Uist,
Scotland, where a field campaign measured the wind in 1982–83.

.. code-block:: bash

   mkdir -p $REPO/runs/askervein && cd $REPO/runs/askervein
   mpirun -n 2 $STEER $REPO/Tests/Real_Terrain/Askervein/inputs_steady_askervein \
       terrain.file=$REPO/extern_erf/askervein.txt

It takes a few seconds:

.. code-block:: text

   steer: steady after 89 iterations (89 over the run)

.. tab-set::

   .. tab-item:: Mesh and terrain

      .. code-block:: text

         # 6 km x 6 km, 30 x 30 x 18 cells; 20 m first layer stretched by 1.08
         mesh.n_cell        = 30 30 18
         mesh.prob_lo       = -3000. -3000. 0.
         mesh.prob_hi       =  3000.  3000. 440.
         mesh.dz0           = 20.
         mesh.stretch_ratio = 1.08

         terrain.type      = erf_grid      # ERF's terrain file; xyz reads "x y z" points
         terrain.smoothing = 0

   .. tab-item:: Wind and boundaries

      .. code-block:: text

         bc.xlo = inflow                   # the wind enters from the west ...
         bc.xhi = outflow                  # ... and leaves to the east
         bc.ylo = slip_wall
         bc.yhi = slip_wall
         bc.zlo = surface_layer
         bc.zhi = slip_wall
         bc.surface_z0       = 0.03
         bc.inflow_profile   = log_law
         bc.inflow_ustar     = 0.6
         bc.inflow_z0        = 0.03
         bc.inflow_direction = 0.          # where the wind blows to, from the x axis

   .. tab-item:: Air and first guess

      .. code-block:: text

         bc.theta_profile_z  = 0.          # neutral air: one temperature, no gravity
         bc.theta_profile    = 300.
         forcing.gravity     = 0.

         init.first_guess = profile        # a mass-consistent wind to start from
         init.alpha_h     = 1.0
         init.alpha_v     = 0.5            # lets it pass around the hill as well as over it

A deck measures ``bc.inflow_direction`` the mathematical way: 0 blows towards +x and the angle grows
counter-clockwise. The YAML file uses compass directions and converts them.

This mesh has 200 m cells, too coarse to compare with the masts. :doc:`../results` has the comparison on finer meshes.

Limits
------

- One steady wind per run. A weather change through the day is a set of runs, not one run.
- With the wind set by an inflow profile, as here, the air is neutral and there is no Coriolis force unless you add
  them (:doc:`stability`, :doc:`../howto`).
- Steep, sharp ground (a cliff, a mesa edge) stretches the terrain-following cells. If a run does not settle, see
  "Fix a run that does not converge" in :doc:`../howto`, or :doc:`immersed`.
- The elevation tiles have a spacing of about 30 m, and trees and roofs can be part of the surface they give.

Data and acknowledgements
-------------------------

The elevation comes from the `AWS Terrain Tiles <https://registry.opendata.aws/terrain-tiles/>`__, gathered and
hosted by Mapzen and the Tilezen project from public sources that include NASA's SRTM and USGS data. Thanks to all of
them. The tiles are downloaded, not redistributed here; :doc:`../case_setup` has the full acknowledgement.

Where next
----------

- :doc:`library`: many winds from a few runs.
- :doc:`nests`: finer cells over the part that matters.
- :doc:`../terrain_coordinates` and :doc:`../initial_conditions`: how the mesh and the first guess are made.
