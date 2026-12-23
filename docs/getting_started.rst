Getting started
===============

This page takes you from nothing to a picture of the wind over a hill. It takes about ten minutes, most of it the
build.

You need CMake 3.25 or newer, a C++20 compiler, MPI, FFTW and Python 3 with ``numpy``, ``matplotlib`` and ``pyyaml``.
:doc:`building` covers Windows, GPUs, clusters and a build without MPI.

Clone
-----

.. code-block:: bash

   git clone --recursive https://github.com/erf-model/steer.git
   cd steer

Build
-----

.. code-block:: bash

   cmake -S . -B build-rel -DCMAKE_BUILD_TYPE=Release
   cmake --build build-rel -j 8

Two shell variables keep the commands in these pages short. Set them from the repository's top folder, in every new
terminal:

.. code-block:: bash

   export REPO=$PWD
   export STEER=$REPO/build-rel/steer

Run a case
----------

A case starts from a short YAML file. This one is a 60 m hill in an 8 m/s west wind:

.. literalinclude:: walkthroughs/files/hill_neutral.yaml
   :language: yaml

The first two commands copy the file and write the hill's elevation. The third turns the YAML file into a case folder
and checks it. The last one runs it:

.. code-block:: bash

   mkdir -p $REPO/runs/first && cd $REPO/runs/first
   cp $REPO/docs/walkthroughs/files/hill* .
   python3 hill.py
   python3 $REPO/tools/make_steer_case.py hill_neutral.yaml
   cd hill_neutral && ./run.sh

The run takes under a minute on a laptop. It uses one MPI rank (``run.ranks``), because its 64 × 64 cells make a
single box. A larger mesh is split into boxes of at most ``mesh.max_grid_size`` cells a side (64 by default), and can
use up to one rank per box. The end of the log says why the run stopped:

.. code-block:: bash

   grep "steady after" log.txt

.. code-block:: text

   steer: steady after 158 iterations (158 over the run)

"Steady" is a verdict: every residual has fallen far enough and the monitored winds have settled
(:doc:`solution_algorithm`). A run that stops without it says "not steady".

To write the same case again after a change, add ``--overwrite`` to the ``make_steer_case.py`` line.

Look at the output
------------------

.. code-block:: bash

   python3 $REPO/tools/steer_plot.py xy plt00158 --var speed --height 10 -o speed_10m.png
   python3 $REPO/tools/steer_plot.py xz plt00158 --var speed --y 0 -o slice.png

The first picture is the wind speed 10 m above the ground, seen from above. The second is a vertical slice through the
hill. The wind is fastest over the top and slowest behind it.

.. list-table::
   :header-rows: 1
   :widths: 32 68

   * - In the case folder
     - What it is
   * - ``case_summary.txt``
     - The mesh, the wind and the terrain, in words
   * - ``inputs``
     - The deck: the input file STEER reads, with comments
   * - ``log.txt``
     - The iterations, the verdict and any warning
   * - ``plt00158``
     - The solution: wind, pressure, temperature and turbulence in every cell. ParaView, VisIt and yt also open it
   * - ``turb00158``
     - The turbulence model's fields
   * - ``plt_level1_…``, ``plt_level2_…``
     - The coarse meshes the run started on: cell heights and volumes, no wind

:doc:`output` describes every file and :doc:`plotting` every kind of picture.

Prefer a window?
----------------

.. code-block:: bash

   PATH=$REPO/build-rel:$PATH python3 $REPO/tools/steer_gui.py hill_neutral.yaml

This opens the same YAML file as a form with a map, the checker's findings and a Run button. Run it from
``runs/first``. It also needs ``PySide6`` and ``pyqtgraph``. The Run button looks for
``steer`` on ``PATH``, or takes the full path from ``run.executable``.

Next steps
----------

- **Your own site:** :doc:`walkthroughs/terrain` starts from a latitude and longitude.
- **Something else on the ground or in the air:** pick a page from the :doc:`walkthroughs/index`.
- **How a deck works, line by line:** :doc:`tutorial_column`, :doc:`tutorial_flat_abl` and :doc:`tutorial_hill` build
  up the inputs by hand.
