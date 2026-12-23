Stable air and inversions
=========================

**You will** put an inversion just above a hill and compare the wind with neutral air. Then you will cool the ground
for nine hours in a one-dimensional column and read the night-time wind profile.

**You need** 4 MPI ranks and about two minutes; the column takes under a second.

.. figure:: ../figures/walkthroughs/stability_inversion.png
   :width: 100%

   Potential temperature in a west–east slice, wind from the left. The inversion between 200 and 250 m rises
   over the hill and settles back behind it.

An inversion above a hill
-------------------------

This is the hill of :doc:`../getting_started` with an ``atmosphere`` section:

.. literalinclude:: files/hill_stratified.yaml
   :language: yaml
   :start-at: atmosphere:
   :end-before: surface:

.. code-block:: bash

   mkdir -p $REPO/runs/stability && cd $REPO/runs/stability
   cp $REPO/docs/walkthroughs/files/hill* .
   python3 hill.py
   python3 $REPO/tools/make_steer_case.py hill_neutral.yaml
   python3 $REPO/tools/make_steer_case.py hill_stratified.yaml
   (cd hill_neutral && ./run.sh)
   (cd hill_stratified && ./run.sh)
   python3 $REPO/tools/steer_plot.py line hill_neutral/plt00158 hill_stratified/plt00159 \
       --var speed --along x --y 0 --height 10 -o compare.png

.. list-table::
   :header-rows: 1
   :widths: 40 30 30

   * - Speed 10 m above the ground (m/s)
     - Neutral
     - Inversion
   * - Upwind (x = −600 m)
     - 7.27
     - 7.20
   * - Hilltop
     - 10.14
     - 9.98
   * - Lee (x = 300 m)
     - 6.01
     - 6.03

The wind at the top is 1.6 % slower: the inversion rises over the hill, so the air below it has a little more room. The
change is small because this wind is fast for the inversion. A rough guide is the Froude number

.. math::

   Fr = \frac{U}{\sqrt{g\,\Delta\theta\,h/\theta_0}},

with :math:`U` the wind under the inversion, :math:`\Delta\theta` its strength, :math:`h` its height and
:math:`\theta_0` the air's potential temperature. Here :math:`Fr` is about 2.

.. warning::

   Near :math:`Fr = 1` and below, the flow over a hill can form waves and jumps, and a steady state may not exist. The
   same case with a 3 m/s wind (:math:`Fr` about 0.7) did not converge: its residual stopped falling on the second
   of its two coarse levels. Look for "steady after" in the log before you use a stratified result.

What the case tool set for you
------------------------------

.. tab-set::

   .. tab-item:: In the deck

      .. code-block:: text

         bc.theta_profile_z   = 0. 200. 250. 1500.     # the sounding
         bc.theta_profile     = 300. 300. 306. 309.75
         bc.zhi_theta_grad    = 0.003                  # K/m at the top
         bc.rayleigh_zdamp    = 1050.                  # absorbs waves near the top
         bc.rayleigh_dampcoef = 0.2
         bc.rayleigh_fields   = w theta
         abl.theta            = capped                 # STEER checks the lines above against this name

   .. tab-item:: Other choices of ``theta``

      ``neutral`` switches buoyancy off. ``capped`` solves for the temperature under an inversion or a lapse rate.
      ``frozen`` holds your sounding and leaves out its buoyancy force. ``surface_flux`` heats or cools the air from
      the ground.

   .. tab-item:: A measured sounding

      .. code-block:: yaml

         atmosphere:
           theta: capped
           sounding:
             heights: [0., 200., 600., 1500.]
             theta:   [300., 300., 304., 308.]

A cooling night in a column
---------------------------

Over flat ground the wind changes with height only, so one column of cells is enough. This one is the set-up of the
GABLS1 study (Beare et al. 2006): the ground cools by 0.25 K an hour for nine hours under an 8 m/s wind aloft.

.. code-block:: bash

   mkdir -p $REPO/runs/night && cd $REPO/runs/night
   $STEER $REPO/Tests/Canonical_RANS/Column_Cooling/inputs_column_cooling
   head -1 column_cooling_table.dat

.. code-block:: text

   # the column at t = 32400 s ...; u* 2.982159e-01 m/s, 3240 steps; surface heat flux -1.142703e-02 K m/s, ... surface theta 262.750000 K ...

The table lists height, wind, temperature and turbulence. The run ends "not steady" because its deck asks for one
iteration of the 3-D solver: the column is the result here. The lines that matter:

.. code-block:: text

   init.first_guess          = column
   init.column_stability     = surface_cooling
   init.column_surface_theta = 265.        # K at the start
   init.column_cooling_rate  = -0.25       # K an hour
   init.column_time          = 32400.      # 9 h

A 3-D run can start from such a column and take it as its inflow (``bc.inflow_profile = column``;
:doc:`../boundary_conditions`).

.. list-table:: Recommended settings
   :header-rows: 1
   :widths: 40 60

   * - Situation
     - Start from
   * - Inversion or lapse rate over terrain
     - ``theta: capped``; the top well above the inversion
   * - Light wind under a strong inversion
     - ``theta: frozen``, which keeps the weaker mixing but makes no waves and no blocking
   * - Night over flat ground
     - The column with ``surface_cooling``
   * - Very stable air whose turbulence dies out
     - ``turb.long_tail_length``, off by default; about 30 m (:doc:`../turbulence_model`)
   * - Daytime
     - ``surface_flux``; with a boundary-layer depth from a weather model, :doc:`weather_model`

Limits
------

- Dry air. No cloud, fog or latent heat.
- A cooling night has no steady state of its own. The column stops at the time you choose.
- Cold air that drains into valleys and pools there changes for hours, and a steady run does not follow it.

Where next
----------

- :ref:`named-setups`: the names ``capped``, ``frozen`` and ``surface_flux`` and what each needs.
- :doc:`../initial_conditions`: the column's options and its comparison with published results.
