Plotting with Python
====================

``tools/steer_plot.py`` draws slices and line plots of a plotfile (:doc:`output`) with numpy and matplotlib 3.5 or
later (``pip install numpy matplotlib``). It is meant for the runs that fit in the memory of a desktop: the whole
plotfile is read. The same functions are used from the command line, from a Jupyter notebook
(``tools/notebooks/steer_plot.ipynb``) and from a marimo notebook (``tools/notebooks/steer_plot_marimo.py``).
yt, ParaView and VisIt read the plotfiles too.

.. figure:: figures/plotting/hill_xy_speed.png
   :width: 70%

   ``xy``: the speed 40 m above the ground with the ground's contours (``Tests/Canonical_RANS/Neutral_Hill_3D``).

.. figure:: figures/plotting/hill_xz_speed.png
   :width: 90%

   ``xz``: the speed in the row of cells through the hilltop, on the cells' own heights.

.. figure:: figures/plotting/hill_yz_w.png
   :width: 90%

   ``yz``: the vertical velocity 280 m downstream of the hilltop, with ``--cmap PuOr``.

.. figure:: figures/plotting/hill_lines.png
   :width: 100%

   ``profile`` at the hilltop and ``line`` along x at 40 m above the ground.

What it draws
-------------

.. list-table::
   :header-rows: 1
   :widths: 14 86

   * - Plot
     - Meaning
   * - ``xy``
     - A horizontal slice. With ``--height H`` it is H metres above the ground, so it follows the terrain. With
       ``--absolute`` the height is above the datum, and the columns whose ground is higher are blank. With
       ``--level K`` it is model level K (0 the lowest). The value is linear between the cell centres of each
       column, and blank below the lowest and above the highest centre: a height inside the lowest half cell is
       blank as well, with either kind of height. Terrain contours are drawn over it.
   * - ``xz``, ``yz``
     - A vertical slice: the row of cells that holds ``--y`` (``xz``) or ``--x`` (``yz``). The cells are drawn on
       their own heights, and the ground is filled in.
   * - ``profile``
     - A variable against the height above the ground (or the absolute height) in the column that holds
       (``--x``, ``--y``). Several plotfiles give one line each.
   * - ``line``
     - A variable along x (at ``--y``) or along y (at ``--x``) on the surface of an ``xy`` slice. Several
       plotfiles give one line each.
   * - ``info``
     - No picture: the domain, the cells, the range of the ground and the variables.

Variables: every cell variable of the plotfile, and four derived ones.

.. list-table::
   :header-rows: 1
   :widths: 14 86

   * - Variable
     - Meaning
   * - ``speed``
     - The horizontal speed :math:`\sqrt{u^2 + v^2}` (m/s).
   * - ``direction``
     - The direction the wind comes from, in degrees clockwise from +y: 270 for a wind along +x. +y is the case
       frame's north, which for a case on real terrain is grid north (:doc:`case_setup`). On a slice it is formed
       from the interpolated :math:`u` and :math:`v`, not from interpolated angles; ``speed`` is interpolated as
       the cells' speed.
   * - ``agl``
     - The height of the cell centre above the ground (m).
   * - ``terrain``
     - The ground height (m); ``xy`` and ``line`` only.

The mesh is taken from the plotfile's ``z`` and ``detJ``: the thickness of a cell is ``detJ`` times the uniform
:math:`\Delta\zeta`, and the ground is half a thickness below the lowest cell centre. A turbulence diagnostics
plotfile has no ``detJ``; give the solution plotfile with ``--mesh``.

Command line
------------

.. code-block:: bash

   python3 tools/steer_plot.py info    RUN
   python3 tools/steer_plot.py xy      RUN --var speed --height 80 -o speed_80m.png
   python3 tools/steer_plot.py xy      RUN --var w --height 500 --absolute --cmap PuOr --vmin -1 --vmax 1
   python3 tools/steer_plot.py xz      RUN --var speed --y 0 --zmax 2000 -o xz.png
   python3 tools/steer_plot.py yz      RUN --var theta --x 500
   python3 tools/steer_plot.py profile RUN_A RUN_B --var speed --x 0 --y 0 --label A --label B
   python3 tools/steer_plot.py line    RUN_A RUN_B --var speed --along x --y 0 --height 80
   python3 tools/steer_plot.py xy      RUN/turb00100 --mesh RUN --var Kmv --height 80

``RUN`` is a plotfile or a run folder. In a folder the plotfile with the highest step among those that hold ``u``
is taken; with nests (``plt``, ``plt_<name>``) it is the outer domain's, and a nest is given by its own path.
Without ``-o`` a window opens.

.. list-table::
   :header-rows: 1
   :widths: 26 20 54

   * - Option
     - Default
     - Meaning
   * - ``--var NAME``
     - (required)
     - The variable.
   * - ``--height H``
     - (none)
     - ``xy``, ``line``: metres above the ground, at least 0; above the datum with ``--absolute``. One of
       ``--height`` and ``--level`` is required, except for ``terrain``. A height at which no column has a value
       is refused, with the range that has one.
   * - ``--absolute``
     - off
     - ``xy``, ``line``: ``--height`` is above the datum. ``profile``: the height axis is the absolute height.
   * - ``--level K``
     - (none)
     - ``xy``, ``line``: a model level, 0 to nz − 1.
   * - ``--x X``, ``--y Y``
     - (required)
     - Where a section, a profile or a line is taken (m, inside the domain). The cell that holds the point is
       used.
   * - ``--along x|y``
     - (required)
     - ``line``: the direction of the line; ``--along x`` takes ``--y`` and ``--along y`` takes ``--x``.
   * - ``--cmap NAME``
     - by variable
     - Slices: a matplotlib colormap. The default is ``viridis``; ``RdBu_r`` for a velocity component, ``p`` or
       a residual whose drawn values change sign; ``twilight`` (cyclic) for ``direction``; ``cividis`` for
       ``terrain``.
   * - ``--vmin A``, ``--vmax B``
     - from the data
     - Slices: the colour limits, A < B. The default is the range of the values drawn (in a vertical slice, of
       the cells below ``--zmax``); symmetric about zero where ``RdBu_r`` is the default; 0 to 360 for
       ``direction`` (a narrow range of directions needs ``--vmin`` and ``--vmax`` to show). One limit alone must
       leave the other, taken from the data, on its right side.
   * - ``--zmax Z``
     - the domain top
     - ``xz``, ``yz``, ``profile``: the top of the picture (m), above the lowest ground or cell centre.
   * - ``--blank-solid``
     - off
     - Every plot: leave out the cells inside an immersed ground (:doc:`immersed_terrain`) or a building, those
       whose ``building_beta`` is 1. A value interpolated from such a cell is blank too (a weight up to 0.001 is
       taken as round-off of the height). The cut cells (``building_beta`` below 1) stay, and ``terrain`` is never
       blanked. The ground-only variables of the turbulence plotfile (``ustar``, ``z0``, ``surface_heat_flux``) lie
       on level 0, which an immersed ground can fill with solid cells: draw them without the option. In a vertical slice the solid cells take the ground's colour. The
       variable is read from the plotfile, or else from ``--mesh``; without it the plot is drawn as it is, with a
       note.
   * - ``--no-terrain-contours``
     - off
     - ``xy``: no ground contours.
   * - ``--label NAME``
     - folder and plotfile
     - ``profile``, ``line``: a legend name, given once per plotfile.
   * - ``--mesh PLOTFILE``
     - the plotfile itself
     - The plotfile, or run folder, that holds ``z`` and ``detJ``; it must be the same domain. ``info`` takes it
       too.
   * - ``--title TEXT``
     - written from the request
     - The title.
   * - ``-o FILE`` (``--output``), ``--dpi N``
     - a window; 150
     - The picture to write (png, pdf, svg) and its resolution.

A request the plotfile cannot answer stops with a message that names the option: a point outside the domain, a
level that does not exist, limits in the wrong order, an unknown variable or colormap, a folder that is not a
plotfile. Nothing is clamped.

From Python
-----------

.. code-block:: python

   import sys
   sys.path.insert(0, "tools")
   import steer_plot

   run = steer_plot.Run("path/to/run")
   fig, ax, values = steer_plot.plot_xy(run, "speed", height=80.0, cmap="magma", vmin=4.0, vmax=12.0)
   fig, ax, values = steer_plot.plot_section(run, "w", "xz", 0.0, zmax=2000.0)
   fig, ax, lines = steer_plot.plot_profile([run, steer_plot.Run("other", label="other")], "speed", 0.0, 0.0)
   fig, ax, lines = steer_plot.plot_line(run, "speed", "x", 0.0, height=80.0)
   fig.savefig("line.png", dpi=200)

Each function returns the figure, the axes and the values it drew, and takes ``ax=`` to draw into a panel of an
existing figure. ``steer_plot.Run("path/to/run", blank_solid=True)`` is ``--blank-solid``. ``Run.at_height``, ``Run.column`` and ``Run.section`` return the values without a picture;
``Run.field(name)`` is the whole variable as an array ``[nx, ny, nz]``.

Notebooks
---------

.. code-block:: bash

   cd tools/notebooks
   STEER_PLOTFILE=path/to/run jupyter lab steer_plot.ipynb
   STEER_PLOTFILE=path/to/run marimo edit steer_plot_marimo.py      # pip install marimo

The Jupyter notebook walks through the calls above, one picture per cell. The marimo notebook has controls (the
variable, the colormap and its limits, the height or level, the position of the vertical slice, more runs for
the line plots) and redraws when one changes; ``marimo run`` shows it as an app. It was written against marimo
0.26.

Limits
------

- One level. A nest is its own plotfile (:doc:`output`) and is drawn on its own.
- Cell-centred data; the plotfile's ``u``, ``v`` and ``w`` are the cell means of the face values. A point given
  with ``--x`` and ``--y`` takes the cell that holds it; nothing is interpolated in x and y.
- "Above the ground" is above the mesh's ground, the mean of the cell's four ground nodes. It equals the mesh's
  ground at the cell centre; the terrain inside a cell differs from it (on a real-terrain run with 128 m cells: up
  to 35 m from the terrain file at the cell centre, rms 3 m).
- Linear interpolation between cell centres reads low under a logarithmic profile. With first cells 2.5 to 5 m
  thick and :math:`z_0` = 0.05 m: 0.05 m/s at 10 m and 0.002 m/s at 80 m for a 10 m/s wind. Thicker first cells
  give more.
- ``speed`` is the horizontal speed. On steep slopes the speed with :math:`w` is larger (on the same run at 80 m:
  0.3 m/s at most, 0.02 m/s rms).
- Cells inside an immersed ground or a building are drawn as the solver wrote them unless ``--blank-solid`` is
  given. It blanks whole cells, so the edge is a staircase, and:

  - A cut cell that is more than half solid is drawn although its centre is below the ground.
  - In an open cell beside a solid one the velocity is the mean of an open face and a face at rest, so it reads low.
  - A slice at a height is also blank within half a cell of a roof or of a raised building's underside.
  - Heights above the ground are still measured from the mesh's ground, which the black line of a vertical slice
    shows, not from the immersed one. :doc:`walkthroughs/immersed` gives the ``--absolute`` height to use.
- The cell faces come from ``z`` and ``detJ``, which give the means of each face's four nodes exactly. In a
  vertical slice the corner between two columns is the mean of their faces, not the node heights of
  ``Level_0/z_phys_nd``: the same where the ground is planar across the cells, and up to 26 m apart (rms 2 m) on
  the steepest slopes of that run. The values drawn are not affected.
