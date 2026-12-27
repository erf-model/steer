Immersed terrain
================

STEER's usual mesh bends with the ground. On a steep or sharp slope its cells get very skewed. An *immersed* ground
is cut out of a flatter mesh instead. The **hybrid** mesh does a little of both: it follows a smooth surface just
below the terrain, and the terrain is cut out of its lowest layers.

**You will** run the hill of :doc:`../getting_started` on both kinds of mesh and compare them.

**You need** 1 MPI rank and about two minutes.

.. figure:: ../figures/walkthroughs/immersed_hybrid.png
   :width: 100%

   The same hill on the two meshes. In the lower picture the dark cells are solid: grey is what lies below the mesh,
   dark is terrain cut out of it.

When to use it
--------------

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - Ground
     - Use
   * - Hills and mountains the mesh can follow
     - **The usual mesh** (``body_fitted``). It is the default and has every capability
   * - Steep real terrain on cells of about 100 m or more
     - **The usual mesh**. On five such cases the hybrid wind near the ground differed from it by 7 to 40 % rms (Limits)
   * - Slopes on which the usual mesh does not converge, or a narrow sharp feature
     - ``hybrid``. Compare it with a measurement or the usual mesh where you can (Limits)
   * - A flat mesh for its own sake
     - ``immersed_forcing``. The log recommends ``hybrid`` over terrain

Run it
------

.. code-block:: bash

   mkdir -p $REPO/runs/immersed && cd $REPO/runs/immersed
   cp $REPO/docs/walkthroughs/files/hill* .
   python3 hill.py
   python3 $REPO/tools/make_steer_case.py hill_neutral.yaml
   python3 $REPO/tools/make_steer_case.py hill_hybrid.yaml
   (cd hill_neutral && ./run.sh)
   (cd hill_hybrid && ./run.sh)

Two things differ in the YAML file: one mesh level, and the kind of terrain.

.. literalinclude:: files/hill_hybrid.yaml
   :language: yaml
   :start-at: mesh:
   :end-before: wind:

.. literalinclude:: files/hill_hybrid.yaml
   :language: yaml
   :start-at: steer_inputs:

The hybrid run is steady after 134 iterations (the usual mesh takes 158, after its coarse levels). It takes longer in
time, about 75 s against 45 s, because it has no coarse levels to start from. Its log describes
the cut:

.. code-block:: text

   steer: hybrid mesh (terrain.hybrid_half_width = 93.75 m: 2 x 2 nodes): the mesh follows the terrain's lower envelope; ...

It also warns that the gap between the mesh and the hilltop, 26 m, is more than a fifth of the hill's height.
`Settings`_ below explains the warning.

Compare them
------------

.. list-table::
   :header-rows: 1
   :widths: 40 30 30

   * - Speed 10 m above the ground (m/s)
     - Usual mesh
     - Hybrid
   * - Upwind (x = −600 m)
     - 7.27
     - 7.20
   * - Hilltop
     - 10.14
     - 9.85
   * - Behind the hill (x = 200 m)
     - 7.14
     - 6.46
   * - Behind the hill (x = 300 m)
     - 6.01
     - 4.98
   * - Behind the hill (x = 400 m)
     - 5.92
     - 5.02

The two agree within 1 % in front and 3 % on top. Behind the hill, near the ground, the hybrid wind is up to 17 % slower.
At 50 m and above they agree within 1 %.

.. important::

   With an immersed ground, ``tools/steer_plot.py`` and the wind library measure heights from the bottom of the
   *mesh*, not from the terrain. The terrain also sits higher in the mesh by ``terrain.flat_height`` (with
   ``hybrid``, the first layer's thickness unless you set it: 5 m here). For a height above the ground, sample at the terrain's height plus
   that offset plus the height you want, with ``--absolute``. The table above was made this way. ``--blank-solid`` leaves the solid cells out of a plot.

Settings
--------

``terrain.hybrid_half_width`` sets how smooth the mesh is. This tool reads the deck and the terrain and gives a range:

.. code-block:: bash

   cd hill_hybrid && python3 $REPO/tools/hybrid_width.py --deck inputs --terrain-file terrain.xyz

For this gentle hill it suggests 0, and says that the usual mesh should converge: this hill does not need the hybrid
mesh. It is here because it is quick to run on both.

.. list-table:: Recommended settings
   :header-rows: 1
   :widths: 40 60

   * - Setting
     - Start from
   * - ``terrain.representation``
     - ``hybrid``
   * - ``terrain.hybrid_half_width``
     - What the tool suggests; 2 cells by default
   * - ``turb.shear_stencil``
     - Leave it out: ``log_law`` is the default here, for the turbulence next to the cut ground
       (:doc:`../immersed_terrain`)
   * - Cell size
     - Fine enough that the ground rises by no more than a few metres from one column to the next near the crest

Limits
------

- Neutral air, one mesh level, steady runs.
- No buildings, panels, nests, water vapour, column first guess or Newton stage. A forest and a roughness map work.
- The wind near the ground in a lee is slower than on the usual mesh. :doc:`../immersed_terrain` compares both with
  measurements. Hybrid is closer behind the Bolund cliff and on two ridges. It is further on Askervein, on two other
  Bolund directions and on Big Southern Butte, where the wind 100 m above the summit is 17.7 m/s against 19.8 m/s
  on the usual mesh.
- On steep terrain with cells of 128 to 137 m the two meshes differ by 7 to 40 % (rms, above the partly solid cells) at 10 m above the ground, and hybrid is mostly the
  slower one (:ref:`where not to use it <hybrid-coarse-terrain>`). Only one of these five cases has
  measurements, and they favour the usual mesh. Keep it there.

Where next
----------

- :doc:`../immersed_terrain`: how the cut cells work, and every comparison.
