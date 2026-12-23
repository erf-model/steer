Solar panels
============

**You will** compute the wind load on each table of a small array, then the temperature of its panels in the sun, then
run a ten-row array as a porous slab, the form that scales to a whole plant.

**You need** 4 MPI ranks and about a minute for each run.

.. figure:: ../figures/walkthroughs/solar_rows.png
   :width: 100%

   Three rows of tables tilted at 25°, wind from the left. The first row takes the full wind; the rows behind stand in
   its wake.

Which form to use
-----------------

.. list-table::
   :header-rows: 1
   :widths: 22 39 39

   * -
     - ``pv.type = panels``
     - ``pv.type = porous``
   * - What is modelled
     - Each table is a thin tilted plate. No air passes through it
     - Rows become a slab of air that takes up momentum and gives off heat
   * - Cell size
     - About 1 m or less, 0.2 m layers near the ground
     - 2 m here, and up to several tables wide
   * - You get
     - Force and moment on every table
     - The array's effect on the wind and temperature around it
   * - Needs
     - The layout and the tilt
     - The same, and a table of coefficients from a resolved run of the same array

Wind loads on three rows
------------------------

.. code-block:: bash

   mkdir -p $REPO/runs/solar && cd $REPO/runs/solar
   mpirun -n 4 $STEER $REPO/Tests/Canonical_RANS/PV_Array_Flow/inputs_rows
   cat pv_loads.csv

The array is described in about a dozen lines:

.. tab-set::

   .. tab-item:: Array

      .. code-block:: text

         pv.type         = panels
         pv.rows         = 3
         pv.pitch        = 8          # m from row to row
         pv.chord        = 2.         # m, the panel's length along the slope
         pv.table_length = 7.7        # m along the row
         pv.tables       = 2          # tables in a row
         pv.table_gap    = 0.3
         pv.azimuth      = 270        # the panels face west, into the wind
         pv.tilt         = 25         # degrees
         pv.clearance    = 0.55       # m from the ground to the low edge
         pv.center       = 30 8       # the array's centre, x y
         pv.z0           = 1.e-3      # roughness of the panel faces (m)
         pv.force_file   = pv_loads.csv

   .. tab-item:: Mesh

      .. code-block:: text

         # 1 m x 1 m x 0.2 m cells, periodic along the rows
         mesh.n_cell        = 80 16 60
         mesh.prob_lo       = 0. 0. 0.
         mesh.prob_hi       = 80. 16. 12.
         mesh.is_periodic   = 0 1 0

   .. tab-item:: Solver

      .. code-block:: text

         steady.stage          = simplec
         steady.sweep          = zjacobi     # the sweep the panels need
         steady.zline_sweeps   = 3
         steady.cfl_max        = 8

The run is steady after 755 iterations. ``pv_loads.csv`` has one line per table, per unit air density. Multiply by the
density (about 1.2 kg/m³) for newtons:

.. list-table::
   :header-rows: 1
   :widths: 28 24 24 24

   * - Each table of the
     - :math:`F_x` (m⁴/s²)
     - :math:`F_z` (m⁴/s²)
     - :math:`F_x` at 1.2 kg/m³ (N)
   * - front row
     - 50.9
     - −48.2
     - 61
   * - middle row
     - 29.4
     - −25.5
     - 35
   * - back row
     - 30.0
     - −28.3
     - 36

:math:`F_z` is negative: this wind meets the panels' front and presses them down. The rows behind carry about 60 % of
the front row's drag.

To see the flow of the figure:

.. code-block:: bash

   python3 $REPO/tools/steer_plot.py xz pv_flow_plt00755 --var u --y 4 -o rows.png

Panels in the sun
-----------------

With ``pv.theta_mode = energy_balance`` each table finds the temperature at which the sunlight it absorbs equals the
electricity, the radiation and the heat it gives to the air. This deck has one row:

.. code-block:: bash

   mpirun -n 2 $STEER $REPO/Tests/Canonical_RANS/PV_Array_Flow/inputs_heat \
       pv.theta_mode=energy_balance pv.poa_irradiance=800 pv.absorptance=0.9 \
       pv.efficiency=0.2 pv.emissivity=0.85 pv.force_file=pv_heat.csv

The log gives 322.2 K for the panels in 300 K air, and 4702 W from each table to the air.

- ``pv.poa_irradiance`` is the sunlight on the plane of the panels (W/m²).
- Keep a real emissivity (about 0.85 for glass). It is what limits the temperature when the wind is weak.
- The shadow on the ground and the heat of the ground are separate inputs (``pv.sun_zenith``, ``pv.sun_azimuth``,
  ``pv.shaded_heat_flux``; :doc:`../pv_arrays`).

A whole array as a porous slab
------------------------------

.. code-block:: bash

   mkdir -p $REPO/runs/solar_porous && cd $REPO/runs/solar_porous
   export PV=$REPO/Tests/Canonical_RANS/PV_Porous_Array
   mpirun -n 4 $STEER $PV/inputs_porous_coarse mesh.zlevels_file=$PV/zlevels_coarse.txt \
       pv.porous_table=$PV/porous_table.txt steady.max_iterations=6000

.. figure:: ../figures/walkthroughs/solar_porous.png
   :width: 100%

   The air warms through the ten rows (x = 27 to 87 m) and the warm layer deepens downwind.

The run is steady after 4185 iterations. The end of the log has the array's budget:

.. code-block:: text

   steer: pv: force on the porous array (per unit density) 249.204406 ... -182.016152 m^4/s^2
   steer: pv: the porous array gives 16133.6063 W to the air (negative: it cools it); panel temperatures 328.27126 to 338.547068 K

The deck also carries water vapour from the ground (``vapour.type = passive``; :doc:`../vapour`). ``vapour.csv`` holds
its budget.

Use it for your own array
-------------------------

#. Copy ``inputs_rows`` and change the array's lines. Keep whole tables across a periodic direction.
#. Trackers: set ``pv.mount = tracker``, ``pv.tracker_angle`` and ``pv.axis_height`` in place of the tilt and the
   clearance.
#. For a plant, run about eight rows resolved, take their coefficients into a ``pv.porous_table``, and run the plant as a
   slab. :doc:`../pv_arrays` (Porous array) gives the steps. A table holds for the layout it was made from, and STEER
   checks this.
#. For terrain under the array, add the ``terrain.*`` lines of :doc:`terrain`. Over terrain the ground must be the
   mesh's own (``body_fitted``).

.. list-table:: Recommended settings
   :header-rows: 1
   :widths: 40 60

   * - Setting
     - Start from
   * - Horizontal cells, ``panels``
     - 1 m (half a chord)
   * - Layers to the top of the panels
     - 0.1 to 0.2 m
   * - ``steady.sweep``
     - ``zjacobi``: required with ``panels``
   * - ``turb.realizability``, ``turb.nut_relax``
     - 0.309, 0.5
   * - ``convection.hybrid_sigma_max``, ``convection.hybrid_height``
     - 0.1, and a height above the panels (30 m in the resolved decks, 6 m in the porous one)

Limits
------

- The loads depend on the cell size. With the wind on the back of the panels (−25°), 0.5 m cells change the first row's
  moment by +23 % and its force coefficients by −14 to −25 %. With the wind on the front, as here, the run on 0.5 m
  cells did not become steady. The loads have not been compared with measurements.
- The panels do not add turbulence of their own to the flow yet.
- One temperature per table, and no free convection in still air.
- Buildings, nests, coarse levels and immersed terrain cannot share a run with panels.
- In the ten-row comparison the wind in the porous slab is 36 % low at the first row, 14 % low at the second and within
  6 % from the third on. The slab's lift is 13 to 25 % too large. It underestimates the friction on the ground below it.

:doc:`../pv_arrays` lists every limit with its numbers.

Where next
----------

- :doc:`../pv_arrays`: the equations, tracker moment tables and array sweeps.
- :doc:`weather_model`: the wind of a real hour as the boundary of a small domain.
