Nests
=====

**You will** put a finer mesh over a hill, inside a coarser domain, in one run.

**You need** 2 MPI ranks and about 5 seconds.

.. figure:: ../figures/walkthroughs/nest_hill.png
   :width: 100%

   Speed 10 m above the ground. Left: the outer domain with 50 m cells; the red box is the nest. Right: the nest with
   25 m cells.

Run it
------

A nest needs a name and two corners. Everything else comes from the outer deck:

.. code-block:: bash

   mkdir -p $REPO/runs/nests && cd $REPO/runs/nests
   mpirun -n 2 $STEER $REPO/Tests/Canonical_RANS/Nests_One_Process/inputs_outer \
       nest.names=hill "nest.hill.lo=400 300" "nest.hill.hi=1200 900"

In your own deck the same lines read:

.. code-block:: text

   nest.names   = hill
   nest.hill.lo = 400 300       # x y of the lower-left corner (m)
   nest.hill.hi = 1200 900      # x y of the upper-right corner

The outer domain is steady after 84 iterations. Then the nest starts from its solution and takes 96 more. Each has its
own plotfile:

.. code-block:: bash

   python3 $REPO/tools/steer_plot.py xy outer_plt00084 --var speed --height 10 -o outer.png
   python3 $REPO/tools/steer_plot.py xy outer_plt_hill00096 --var speed --height 10 -o nest.png

Which kind of nest
------------------

.. list-table::
   :header-rows: 1
   :widths: 30 38 32

   * - Kind
     - What it does
     - Use it when
   * - One-way, ``nest.names`` (this page)
     - The outer domain runs, then each nest. The outer wind does not change
     - **The usual choice**
   * - Two-way, ``nest.feedback``
     - The nests also correct the outer domain, in a joint run
     - The nest changes the wind outside it, as steep terrain can (:ref:`two-way-nests`)
   * - A separate patch, ``bc.nest_parent``
     - A deck of its own that reads a finished run
     - The patch needs other terrain, temperature or buildings (:doc:`weather_model`)

The case tool writes separate patches from a ``nests`` list in the YAML file (:doc:`../case_setup`).

Recommended settings
~~~~~~~~~~~~~~~~~~~~

- Put corners on the outer mesh's cell faces. STEER refuses a corner closer than two outer cells to a side face.
- Keep each nest face at least one hill half-width beyond the area you will use (:doc:`../boundary_conditions`, Where to
  put the nest faces).
- Let the faces of a nest cross gentle ground, not a cliff or a separated wake. ``tools/nest_placement.py`` suggests
  a place.
- Over terrain set ``terrain.smoothing`` to 0 or 2.
- Keep ``io.write_checkpoint = 1`` (the default). The nest reads the outer checkpoint.

Limits
------

- Nests refine by two in x and y. The layers are the outer domain's.
- If the outer domain does not reach a steady verdict, no nest runs.
- No buildings, panels or immersed terrain in a deck with ``nest.names``.
- No nests in an unsteady run.

Where next
----------

- :ref:`nests-one-run`: exactly what a nest takes from the outer deck.
- :ref:`two-way-nests`: the two-way options and their costs.
