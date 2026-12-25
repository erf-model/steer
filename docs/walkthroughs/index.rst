Walkthroughs
============

Each page takes one capability from an empty folder to a result you can check. The commands run as written, and every
number and picture on the pages comes from running them. Then the page says how to change the example into your own
case, which settings to start from, and where the capability stops.

**Before you start,** build STEER and set the two shell variables of :doc:`../getting_started`, from the repository's
top folder:

.. code-block:: bash

   export REPO=$PWD
   export STEER=$REPO/build-rel/steer

The pages are independent. :doc:`terrain` is a good first one. Times are wall times on a laptop.

.. list-table::
   :header-rows: 1
   :widths: 26 50 12 12

   * - Page
     - What you do
     - Ranks
     - Run time
   * - :doc:`terrain`
     - Download the terrain of a real butte and compute the wind over it; then Askervein Hill from a deck
     - 2
     - 2 min
   * - :doc:`solar`
     - Load on each panel table, panel temperature, and a ten-row array as a porous slab
     - 4
     - 1 min each
   * - :doc:`weather_model`
     - Drive a fine patch from a larger run and hold the wind aloft; then set up a real HRRR hour
     - 2; 4 for HRRR
     - 10 s; HRRR 30 to 40 min
   * - :doc:`forest`
     - A stand of trees on a ridge
     - 2
     - 30 s
   * - :doc:`buildings`
     - A block on a slope and the force on it
     - 2
     - 15 s
   * - :doc:`nests`
     - A finer mesh over a hill, in the same run
     - 2
     - 5 s
   * - :doc:`library`
     - Five wind directions, then any wind in between, as GIS and fire-model files
     - 1
     - 1 min
   * - :doc:`stability`
     - An inversion above a hill, and nine hours of night-time cooling in a column
     - 1
     - 2 min
   * - :doc:`unsteady`
     - Ten minutes of flow over a hill, in time
     - 2
     - 10 s
   * - :doc:`immersed`
     - The hill cut out of a smoother mesh
     - 1
     - 2 min

.. toctree::
   :hidden:

   terrain
   solar
   weather_model
   forest
   buildings
   nests
   library
   stability
   unsteady
   immersed
