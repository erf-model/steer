Measured wind profiles
======================

With ``mast.profile_files`` (:ref:`inputs <inputs-mast>`) the solved wind relaxes towards profiles measured by masts or
lidars, near their stations. The weight :math:`\exp(-r^2/4)` and the time scale follow AMR-Wind's met-mast forcing
(``MetMastForcing``); thanks to its authors.

**Status.** Off by default. The method has been checked against a closed form in a column, and its rate and target at
every point over a hill. It has been compared with towers at one site on one day (`Los Alamos`_, below).

Formula
-------

Station :math:`s` stands at :math:`(x_s, y_s)` and has the wind at the heights :math:`z_1 < \dots < z_N` above the
ground. At a point at the horizontal distance :math:`r_s` from it and at the height :math:`h` above the point's own
ground, its weight is

.. math::

   w_s = \exp\left[-\frac{1}{4}\left(\frac{r_s^2}{R_h^2} + \frac{d_s^2}{R_z^2}\right)\right],
   \qquad d_s = \max(z_1 - h,\ h - z_N,\ 0),

and 0 where the inner bracket is above 36. The momentum equations of :math:`u` and :math:`v` gain, on the side of the
forces,

.. math::

   S = -c\,(u - \bar t), \qquad c = \frac{\min(1, \sum_s w_s)}{\tau}, \qquad
   \bar t = \frac{\sum_s w_s t_s}{\sum_s w_s}.

- :math:`r_s`: in a periodic direction, the distance to the nearest image of the station.
- :math:`t_s`: the station's :math:`u` (or :math:`v`) at :math:`h`, linear between its heights and equal to the end
  value outside them.
- :math:`\tau`: ``mast.time_scale``; :math:`R_h` and :math:`R_z`: ``mast.horizontal_radius`` and
  ``mast.vertical_radius``.

:math:`w`, :math:`\theta` and :math:`k` are not relaxed. The rate :math:`c` does not depend on the wind, so it goes on
the implicit diagonal as it is. The points do not move, so :math:`c` and :math:`\bar t` are computed once for each
mesh level.

AMR-Wind's forcing relaxes u, v and w towards the wind at one height of one mast. Here each station has a profile, several
stations share a weighted mean, and w is left to the solver.

Where the Rayleigh layer, the lateral sponge or a nest's relaxation zone overlaps a station's surroundings, the rates
add. Those terms alone would bring the wind to the mean of their targets, weighted by their rates.

A station's file
----------------

.. code-block:: text

   # x y (m, the run's coordinates)
   1250 -380
   # z (m above ground), u, v (m/s)
   10   3.1  0.4
   50   5.4  0.9
   90   6.2  1.3

``u`` and ``v`` are along the run's x and y axes: turn a measured speed and direction into them first.

.. code-block:: text

   mast.profile_files     = north.txt ridge.txt
   mast.horizontal_radius = 2000

Choosing the inputs
-------------------

- The relaxation competes with the flow that crosses the station's surroundings. Air that arrives at speed :math:`U` has
  passed through a weight of :math:`\sqrt{\pi} R_h` upstream of the station, so about
  :math:`1 - \exp[-1.77 R_h / (U \tau)]` of its difference from the measured wind is removed there, when nothing else
  acts on it: 83 % at :math:`\tau = R_h / U`, 30 % at :math:`\tau = 5 R_h / U`.
- Cells wider than :math:`R_h` may miss the station's surroundings. The log prints each station's largest weight on each
  mesh level. The run stops when a station has none on the finest level.
- Give the profile from a height near the ground. Below :math:`z_1` the target is the wind at :math:`z_1`, which is above
  the wind near the ground. In a neutral column with the mast's wind taken from the column's own solution and
  :math:`\tau` = 30 s, the wind at 7.8 m was 24 % higher with a lowest height of 40 m and 1.6 % higher with 10 m. The log
  has a note when :math:`z_1` is more than twice the height of the mesh's lowest points. A smaller :math:`R_z` weakens the
  effect.

Limits
------

- The term is a force without a physical source. It hides an error of the model near the station; it does not explain
  it. Do not use the momentum budget or the drag of the area around a station.
- A station that is used cannot be used to judge the result. Keep others for that.
- Every point within reach is pulled to the station's wind at the same height above its own ground, whatever the terrain
  between them.
- With an inflow face the mass flux through the domain is given. The relaxation then moves the flow about but does not
  raise it: a faster wind near a mast is a slower one elsewhere. When the whole profile is off, change the inflow.
- Steady stages on a terrain-following mesh only, and no nests in the same run. A separate patch
  (``init.first_guess = nest``) may use it.

.. _Los Alamos:

Comparison with towers: Los Alamos
----------------------------------

Every hour of 5 September 2023 (UTC), 25 km x 25 km around the mesas of Los Alamos, New Mexico: a steady patch of
200 x 200 x 53 cells (125 m wide) for each hour, driven by NOAA's HRRR one-hour forecast and made with
``tools/make_hrrr_hours.py`` (:ref:`hrrr-hours`); the ``mast.*`` keys were added to each patch's deck. Two towers of Los Alamos National Laboratory (TA-6 and TA-54, heights
from 12 m up) were given to ``mast.profile_files``, with ``mast.time_scale = 100``, ``mast.horizontal_radius = 5000`` and
``mast.vertical_radius = 100``. Six other stations of the laboratory judge the result; no run was given their data.

Errors at 10 to 12 m, in m/s: the bias and the rms of the speed, and the rms of the wind vector's difference. "HRRR and
the two masts" is HRRR's wind plus the two masts' measured difference from it, without a STEER run.

.. list-table::
   :header-rows: 1
   :widths: 30 24 24 22

   * - Wind
     - 01 to 14 UTC (night)
     - 17 to 23 and 00 UTC (day)
     - 15 and 16 UTC
   * - HRRR
     - -0.06, 1.31, 2.65
     - +1.47, 2.31, 3.78
     - +0.37, 0.82, 3.05
   * - HRRR and the two masts
     - +0.05, 1.19, **1.50**
     - +0.75, 2.05, 2.70
     - -0.39, 0.82, 2.40
   * - STEER without ``mast.*``
     - +2.20, 3.10, 5.06
     - +0.81, 1.87, 3.39
     - not steady
   * - STEER with ``mast.*``
     - +0.14, 1.22, 2.31
     - +0.88, 1.86, **2.36**
     - -0.68, 0.98, **2.14**

- At night STEER without the masts was too fast by 2.2 m/s; with them the bias is 0.14 m/s. All 24 hours became steady.
- The vector error is lower than without the masts in 14 of 14 night hours and 7 of 8 day hours.
- At night HRRR corrected with the same two masts has a lower vector error than STEER with them, mostly from 08 to
  14 UTC. In the day STEER's is lower in 5 of 8 hours.
- With ``mast.time_scale = 30`` the vector error at 09 and 13 UTC fell from 3.23 to 1.87 and from 3.23 to 2.00 m/s; at
  22 UTC it stayed (3.83 and 3.78 m/s). These three hours were judged by the same six stations.
- It is one day at one site, and the radii were not varied. The result does not say what the settings should be
  elsewhere.

The tower data were obtained from Los Alamos National Laboratory's meteorology programme, which we thank. They are not
part of this repository: no licence to redistribute them was found. HRRR is a product of NOAA, whom we also thank.
