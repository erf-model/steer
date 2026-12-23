Forests
=========

**You will** put a round stand of 20 m trees on a ridge and compare the wind with the bare ridge.

**You need** 2 MPI ranks and about 30 seconds for both runs.

.. figure:: ../figures/walkthroughs/forest_ridge.png
   :width: 100%

   Wind from the left over a 30 m ridge. The trees slow the wind among them and leave a slow layer that reaches past
   the crest.

Run it
------

The deck starts from a ridge that is already in the repository. Its building lines are removed, two lines add the
trees, and two set the output:

.. code-block:: bash

   mkdir -p $REPO/runs/forest && cd $REPO/runs/forest
   grep -v '^buildings\|^io\.' $REPO/Tests/Canonical_RANS/Building_Hill/inputs_block_hill > inputs_bare
   cp $REPO/docs/walkthroughs/files/forest.txt .
   cat inputs_bare $REPO/docs/walkthroughs/files/forest_additions.txt > inputs_forest
   mpirun -n 2 $STEER inputs_bare io.plot_file=bare_plt io.write_checkpoint=0
   mpirun -n 2 $STEER inputs_forest

.. tab-set::

   .. tab-item:: Lines in the deck

      .. literalinclude:: files/forest_additions.txt
         :language: text

   .. tab-item:: forest.txt

      .. literalinclude:: files/forest.txt
         :language: text

      One line per stand: type 2 puts most of the leaves at ``laimax`` × the height (here 0.7), type 1 spreads them
      evenly. ``cd`` is the drag coefficient of the leaves and ``lai`` the leaf area per area of ground.

The bare ridge is steady after 119 iterations and the forested one after 164.

Compare the two
---------------

.. code-block:: bash

   python3 $REPO/tools/steer_plot.py line bare_plt00119 forest_plt00164 --var speed --along x --y 80 --height 10 -o forest.png

.. list-table::
   :header-rows: 1
   :widths: 40 30 30

   * - Speed 10 m above the ground (m/s)
     - Bare
     - Forest
   * - In the stand (x = 150 m)
     - 5.32
     - 2.03
   * - Crest (x = 240 m)
     - 7.02
     - 3.88
   * - Lee (x = 350 m)
     - 4.31
     - 2.28

Use it for your own forest
--------------------------

.. tab-set::

   .. tab-item:: Stands

      Add a line per stand to ``forest.txt``. Overlapping stands add up.

   .. tab-item:: Maps

      ``canopy.type = map`` reads the canopy height and the leaf area from files of ``x y value`` points, for forests
      of any shape (:doc:`../canopy`).

   .. tab-item:: From the case tool

      The YAML file has a canopy section, so a site from :doc:`terrain` can carry its trees (:doc:`../case_setup`).

.. list-table:: Recommended settings
   :header-rows: 1
   :widths: 34 66

   * - Setting
     - Start from
   * - Layers inside the trees
     - Four or five at least, as a rule of thumb
   * - ``cd``
     - 0.2
   * - ``canopy.tke``
     - Its default; :doc:`../canopy` compares the options
   * - Leaves in the sun, evaporation
     - Off. Add ``canopy.heat`` and ``vapour.*`` once the wind looks right

Trees as a canopy, or as a large roughness length? Use the canopy when you need the wind inside or just behind the
trees. Use ``surface.roughness`` when the forest is large and even and you look well above it.

Limits
------

- Trees are drag and leaves, not trunks and gaps. A stand is uniform within its patch.
- The heat of the leaves is refused on immersed terrain.
- :doc:`../canopy` compares forest-edge and flume cases with published data and says where they differ.

Where next
----------

- :doc:`../canopy`: the equations, and the turbulence and heat options.
- :doc:`buildings`: solid obstacles.
