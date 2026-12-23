Buildings
=========

**You will** place a block, 30 m square and 20 m high, on the slope of a ridge, look at the flow around it and read the force on it.

**You need** 2 MPI ranks and about 15 seconds.

.. figure:: ../figures/walkthroughs/building_ridge.png
   :width: 100%

   Wind from the left. The block follows the slope at its foot and its roof. The air slows in front, speeds up over the
   roof and is slow behind.

Run it
------

.. code-block:: bash

   mkdir -p $REPO/runs/block && cd $REPO/runs/block
   mpirun -n 2 $STEER $REPO/Tests/Canonical_RANS/Building_Hill/inputs_block_hill \
       buildings.file=$REPO/Tests/Canonical_RANS/Building_Hill/block.txt \
       buildings.force_file=forces.csv
   cat forces.csv

.. tab-set::

   .. tab-item:: Lines in the deck

      .. code-block:: text

         buildings.type = immersed_forcing
         buildings.z0   = 0.1               # roughness of the walls (m)

         steady.sweep        = zjacobi      # buildings need this sweep
         steady.zline_sweeps = 3

   .. tab-item:: block.txt

      .. literalinclude:: ../../Tests/Canonical_RANS/Building_Hill/block.txt
         :language: text

      The number of x and y values, the x values, the y values, then the heights above the ground. Each value owns a
      tile that reaches halfway to its neighbours, so the walls stand halfway between the 0 and the 20.

The run is steady after 151 iterations. The force along the wind is 12 749 m⁴/s² per unit air density.
Multiply by 1.2 kg/m³ for newtons: about 15 kN. ``Fz`` in the file is not the lift of a building that stands on the
ground (:doc:`../buildings`, Force on the buildings).

.. code-block:: bash

   python3 $REPO/tools/steer_plot.py xz block_hill_plt00151 --var u --y 80 -o block.png

Use it for your own buildings
-----------------------------

#. Write the heights on a grid of points, in the layout above or as ``x y height`` lines
   (``buildings.format = xyz``). A fourth column lifts a building off the ground, for a bridge or a canopy roof.
#. Heights are above the local ground, so the same file works on flat ground and on terrain.
#. Keep every building a few cells away from the side faces.

.. list-table:: Recommended settings
   :header-rows: 1
   :widths: 34 66

   * - Setting
     - Start from
   * - Cell size
     - Ten or more cells across a building where the flow next to it matters. The validation cases have 10 and 20, this
       example six
   * - Walls
     - On cell faces where you can
   * - ``steady.cfl_max``
     - 8
   * - ``buildings.wall_k_bound``, ``buildings.wall_speed``
     - Their defaults

If the wake sheds vortices the run finds no steady state. :doc:`unsteady` is then the way.

Limits
------

- One mesh level: no coarse levels, no nests in the same deck, no immersed terrain, no Newton stage.
- Buildings thinner than a cell carry no wall. The log warns of them.
- On single cubes and a cube array the wind was compared with wind-tunnel data. :doc:`../buildings` (Validation) gives
  the differences.
- Walls exchange heat at one temperature for all buildings, with no free convection.

Where next
----------

- :doc:`../buildings`: the wall law, every option and the validation.
- :doc:`unsteady`: flows that never settle.
