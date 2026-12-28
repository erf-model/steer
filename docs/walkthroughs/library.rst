A wind library and GIS files
============================

**You will** run five wind directions once, then ask for the wind of any direction and speed between them in under a
second, and write it for a GIS or a fire-behaviour model.

**You need** 1 MPI rank and about a minute.

.. figure:: ../figures/walkthroughs/library_directions.png
   :width: 100%

   Three of the five runs: speed 10 m above the ground for a wind from 260°, 270° and 280°. The slow lee turns with
   the wind.

In neutral air driven by an inflow profile, the wind pattern of one direction keeps its shape as the wind gets stronger. So one run per direction
is enough: the library scales it to any speed and blends neighbouring directions.

Run the sweep
-------------

``wind.directions`` is a list, so the case has one folder per direction:

.. literalinclude:: files/hill_library.yaml
   :language: yaml

.. code-block:: bash

   mkdir -p $REPO/runs/library && cd $REPO/runs/library
   cp $REPO/docs/walkthroughs/files/hill* .
   python3 hill.py
   python3 $REPO/tools/make_steer_case.py hill_library.yaml
   cd hill_library && ./run.sh
   grep "steady after" dir_*/log.txt

If you stop the sweep, ``./run.sh`` goes on where it left off.

Build the library
-----------------

.. code-block:: bash

   python3 $REPO/tools/make_steer_library.py build . --heights 10 50 6.096

The first height is the *reference*: a speed you ask for later is the speed at that height, over the domain's centre
unless you give ``--reference-point``. Here the centre is the hilltop, so "6 m/s" is the wind on the top, not the wind
arriving at the hill. 6.096 m is 20 ft, the height fire models use.

Ask for a wind
--------------

.. tab-set::

   .. tab-item:: At a point

      .. code-block:: bash

         python3 $REPO/tools/make_steer_library.py query . --direction 267 --speed 6 --height 10 --point 0 0

      .. code-block:: text

         blend: 265 degrees x 0.6, 270 degrees x 0.4
         at (0, 0) m, 10 m above the ground: u 5.99174  v 0.314686  w 0.0333974 m/s; speed 6 m/s from 266.9936 degrees; k 0.351889 m^2/s^2

   .. tab-item:: For a GIS

      .. code-block:: bash

         python3 $REPO/tools/make_steer_library.py query . --direction 267 --speed 6 --height 10 \
             --grids gis --formats asc tif shp

      This writes speed and direction as ASCII grids and GeoTIFFs, and a shapefile of points. ``kmz`` adds a file for
      Google Earth when the case has a latitude and longitude.

      ``json`` writes the same grids as JSON. ``--uv`` adds the wind's components and ``--turbulence`` the velocity
      fluctuation, a measure of gustiness; ``--turbulence-column 50`` adds its largest value at the library's heights up to 50 m.

   .. tab-item:: For a fire model

      .. code-block:: bash

         python3 $REPO/tools/make_steer_library.py query . --direction 267 --speed 6 --height 6.096 \
             --grids fire --speed-units mph --atm --time 2026-08-04T15:00

      This writes the grids and an ``.atm`` file that names them, for FARSITE and FlamMap. The units go with the
      height: mph with 20 ft (6.096 m), km/h with 10 m. ``--speed`` is still the speed at the reference height, so
      the wind at 20 ft over the centre is a little lower (5.63 m/s).

   .. tab-item:: For an uncertain wind

      .. code-block:: bash

         python3 $REPO/tools/make_steer_library.py ensemble . --height 10 --directions 262 267 274 \
             --direction-weights 1 2 1 --speeds 6 8 --speed-weights 1 1 --thresholds 8 --grids ens

      This writes the mean, the spread, the 10th, 50th and 90th percentiles the chance of more than 8 m/s and the
      chance that the wind reverses, from six members and no new run.

The hill uses made-up coordinates, so the tool says the map projection is not known. A site given by latitude and
longitude gets a ``.prj`` file by itself. Otherwise pass ``--prj``.

Use it for your own site
------------------------

.. list-table:: Recommended settings
   :header-rows: 1
   :widths: 34 66

   * - Setting
     - Start from
   * - ``wind.directions``
     - Every 10° for a full rose (36 runs). Closer directions smooth moving wakes less. Behind steep terrain some directions
       may reach no steady state
   * - First height of ``build``
     - The height of your wind measurement or forecast
   * - ``--reference-point``
     - The place of that measurement, in metres from the domain's centre

Limits
------

- Neutral air without the Coriolis force. The pattern of a stratified wind, or of one driven by a geostrophic wind,
  changes with its speed, so one run per direction no longer covers all speeds.
- Ask only for directions inside the range you ran. A gap of 180° or more is refused; a smaller one is blended, however
  wide. A direction whose run did not reach its steady verdict is refused.
- Blending two directions smooths a wake that moves between them. Closer directions reduce this.
- The files have been checked with file readers, not inside a GIS program or a fire model.

Where next
----------

- :doc:`../case_setup`: every option of the library, the ensemble and the file formats, and what each file holds.
- :doc:`terrain`: a real site to sweep.
