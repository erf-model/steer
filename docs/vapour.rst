Water vapour
============

Bare soil and low vegetation under a PV array give water vapour to the air; shaded ground gives less. With
``vapour.type = passive`` STEER carries the specific humidity :math:`q_v` (kg of vapour per kg of air) as a passive
scalar: the wind and the turbulence move it, and it does not act back on them. The ground's flux is an input (one
value, a map, or a sunlit and a shaded value under PV tables), and the leaves of a canopy can transpire. This page
describes the equation, the sources, the solve and its limits (``vapour.*`` inputs, :ref:`inputs <inputs-vapour>`).

**Status.** Off by default: with ``vapour.type = none`` a run is bit for bit as before. ``passive`` needs
``steady.stage`` (``simplec`` or ``simplec_newton``) and is refused with ``steady.stage = unsteady``, nests
(``nest.names``), ``buildings.type`` and immersed or hybrid terrain (``terrain.representation``).

Equation
--------

.. math::

   \nabla\cdot(\mathbf{U} q_v) - \nabla\cdot(\Gamma\,\nabla q_v) = S_q,

- :math:`q_v`: the specific humidity (kg/kg);
- :math:`\mathbf{U}`: the run's wind (m/s);
- :math:`\Gamma`: the diffusivity of :math:`\theta` (m²/s), molecular plus turbulent, so the turbulent Schmidt number
  of :math:`q_v` equals the turbulent Prandtl number of the closure;
- :math:`S_q`: the leaves' transpiration (kg/kg/s), zero outside a transpiring canopy.

The density is constant (Boussinesq), and :math:`q_v` enters neither the buoyancy nor the closure. For a given flow
the equation is linear in :math:`q_v`, except for the cut-off of the transpiration at saturated air (below).

The operators are those of :math:`\theta`: the same convection scheme and limiter (``convection.*``, with the blend
towards upwind where the run uses one), the same face means of the diffusivity, the same metric terms on terrain. No
vapour diffuses through a PV panel's blocked faces, and none is convected through them (the panels' face fluxes are
zero); the panels themselves exchange no vapour.

Boundary values
---------------

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Face
     - :math:`q_v`
   * - Inflow
     - ``vapour.inflow_qv`` (one value on every inflow face)
   * - Outflow, walls, the top
     - Zero gradient: no diffusive flux; the outflow convects :math:`q_v` out
   * - The ground (``bc.zlo``)
     - The ground's flux :math:`E` in place of the diffusive flux
   * - Periodic
     - Periodic

Ground flux
-----------

:math:`E` is the kinematic vapour flux of the ground (kg/kg m/s, upward positive): the mass flux of vapour divided
by the air's density. With :math:`\rho = 1.2` kg/m³, :math:`E = 10^{-5}` is 1.2 × 10⁻⁵ kg/(m² s), about 1 mm of
water per day. On a slope the flux is per unit area of the ground, so a column's ground gives
:math:`E\,\Delta x\,\Delta y\,\sqrt{1 + z_x^2 + z_y^2}`. Three ways to give it:

- ``vapour.ground_flux``: one value for all the ground (default 0).
- ``vapour.ground_flux_file``: a point file ``x y E`` interpolated to the columns by inverse-distance weighting with
  ``terrain.idw_neighbors`` and ``terrain.idw_power``, as the ground's heat-flux map
  (:ref:`Heat-flux map <heat-flux-map>`). Every value must be finite with :math:`|E| \le 10^{-3}`.
  ``vapour.ground_flux`` is then refused.
- ``vapour.shaded_ground_flux`` with PV tables and the sun's position (``pv.sun_zenith``, ``pv.sun_azimuth``): each
  column takes

  .. math::

     E = f\,E_\mathrm{shaded} + (1 - f)\,E_\mathrm{sunlit},

  with :math:`f` the column's shaded share (:doc:`pv_arrays`, Ground under the array),
  :math:`E_\mathrm{sunlit}` = ``vapour.ground_flux`` and :math:`E_\mathrm{shaded}` = ``vapour.shaded_ground_flux``.
  The sun's two keys are then enough: ``pv.shaded_heat_flux`` (the same shadow for the ground's heat) is optional.

A negative :math:`E` (dew) is accepted; where it takes more than the air holds, :math:`q_v` goes negative and the
run warns.

Transpiration
-------------

With ``canopy.transpiration = resistance`` (:doc:`canopy`) the leaves give vapour to the air through the leaf
boundary layer and the stomata in series. This is the vapour term of ERF's fixed-leaf-temperature canopy biophysics
(``Source/SourceTerms/ERF_CanopyBiophysics.H`` in ERF, erf-model/ERF#3897), which the leaf heat of :doc:`canopy`
left out:

.. math::

   S_q = \frac{a\,\max\!\big(q_\mathrm{sat}(T_l, p) - q_v,\ 0\big)}{1.075\,r_b + r_s},

.. math::

   q_\mathrm{sat} = \frac{\varepsilon\,e_s}{\max\!\big(p - (1 - \varepsilon)\,e_s,\ 1\big)},\qquad
   e_s = 611.2\,\exp\!\left(\frac{17.67\,T_c}{T_c + 243.5}\right),\qquad
   r_s = \frac{p}{\max(g_s R\,T,\ 10^{-20})},

- :math:`a`: the leaf area density (1/m), the same field as the leaf heat's;
- :math:`T_l = \Pi\,\theta_l`: the leaves' temperature (K), from ``canopy.leaf_theta``; :math:`T_c = T_l - 273.15`;
- :math:`\Pi = (p / 10^5\,\mathrm{Pa})^{R_d/c_p}`: the Exner function at ``vapour.pressure``, with ERF's
  :math:`R_d` = 287 and :math:`c_p` = 1004.5 J/(kg K); :math:`T = \Pi\,\theta` for the air as well;
- :math:`p`: ``vapour.pressure`` (Pa), one value for the domain;
- :math:`\varepsilon = 287/461.505`, the ratio of the gas constants of dry air and vapour;
- :math:`e_s`: the saturation vapour pressure (Pa);
- :math:`r_b`: the leaf boundary-layer resistance for heat (s/m, :doc:`canopy`, Canopy heat); the factor 1.075 is
  ERF's ratio of the vapour's to the heat's resistance;
- :math:`r_s`: the stomatal resistance (s/m), from the conductance :math:`g_s` = ``canopy.stomatal_conductance``
  (mol/(m² s)), the molar gas constant :math:`R` = 8.314 J/(mol K) and the air's temperature :math:`T`.

The one pressure of the run turns potential temperatures into temperatures, for the leaves, for the air in
:math:`r_s` and for the relative humidity the run reports; ERF uses its local Exner function at this point. The
conversion matters: at 850 hPa, :math:`e_s` at :math:`\theta` = 298 K is 2.3 times :math:`e_s` at the temperature
:math:`\Pi\theta`. The pressure does not change with height inside the domain (Limits). The factor 1.075 is placed
as in ERF, on the boundary-layer resistance; with ERF's conductance of 0.01 mol/(m² s) the stomatal resistance (about 4000 s/m)
is far above :math:`r_b` (about 16 s/m at 2 m/s), so the placement changes the rate by less than 0.1 %. The leaves
take no vapour from the air: the source is cut at zero where the air is above the leaves' saturation. The leaves'
latent heat does not cool them or the air (Limits).

Solve
-----

:math:`q_v` does not act on the flow, so it is solved once, on the final flow, after the stage's iterations end
(whether they converged or reached ``steady.max_iterations``). Each iteration is the defect correction of
:math:`\theta`:

.. math::

   \left(\frac{1}{\Delta\tau} + A_1\right)\delta q = -R(q_v),\qquad q_v \leftarrow q_v + \delta q,

- :math:`R`: the residual of the equation above with the run's convection scheme;
- :math:`A_1`: the first-order upwind and diffusion operator, plus the transpiration's diagonal where it is active;
- :math:`\Delta\tau`: the run's local pseudo-time step (``steady.cfl_max``, ``steady.dtau_floor``).

The correction is found by the run's line sweeps (``steady.sweep``, ``steady.zline_sweeps``). The iterations stop
when the rms of :math:`R` is at most ``vapour.tolerance`` times its reference, or when a step no longer changes
:math:`q_v` above round-off (4 machine epsilons of its largest value): the log then says that the solve ended at
round-off and gives the residual it reached. After ``vapour.max_iterations`` they stop with a warning and
``converged`` = 0. In single precision the residual's floor is about 10⁻⁴ of the reference, above the default
tolerance, so a single-precision run ends at round-off; its budget closes to about 10⁻³, not 10⁻⁵, and a ground
flux that adds less than about 10⁻⁴ of the inflow value is not resolved. The reference is
the rms residual of the uniform field at ``vapour.inflow_qv`` on the same flow with the same inputs, found at the
start of every solve, so a restart with other fluxes is measured against its own sources. A residual that is not
finite aborts.

If the flow's iterations ended without a steady state, :math:`q_v` is still solved on the flow as it is, with a
warning: a flow that does not conserve mass adds :math:`q_v\,\nabla\cdot\mathbf{U}` to the budget. If the flow
diverged, :math:`q_v` is not solved.

A ground flux needs a way out. With no inflow or outflow face (periodic sides, a closed top) the vapour would grow
without bound, so ``vapour.ground_flux`` other than 0, ``vapour.ground_flux_file`` and
``vapour.shaded_ground_flux`` are refused there. Transpiration alone has a steady state (the air at the leaves'
saturation) and is accepted.

Budget
------

At the end the log gives, and ``vapour.budget_file`` writes as one CSV row:

.. list-table::
   :header-rows: 1
   :widths: 22 78

   * - Column
     - Meaning
   * - ``iterations``, ``converged``
     - The iterations of the vapour solve, and 1 when it met the tolerance or ended at round-off
   * - ``residual``, ``reference``
     - The rms residual and its reference (kg/kg/s)
   * - ``ground``
     - The ground's flux summed over its area (kg/kg m³/s)
   * - ``transpiration``
     - The leaves' source summed over the cells' volume (kg/kg m³/s)
   * - ``outflow``
     - The net flux of :math:`q_v` out of the domain through its other faces (kg/kg m³/s)
   * - ``imbalance``
     - ``outflow`` − ``ground`` − ``transpiration``: zero for a converged solve
   * - ``qv_min``, ``qv_max``
     - The range of :math:`q_v` (kg/kg)
   * - ``rh_max``
     - The largest :math:`q_v / q_\mathrm{sat}(\Pi\theta, p)`

Multiply the three totals by the air's density for kg/s. The run warns when ``rh_max`` is above 1 (STEER does not
condense vapour) and when :math:`q_v` is negative somewhere.

Output and restart
------------------

The plotfile holds :math:`q_v` as ``qv``. A checkpoint holds a file ``Vapour`` (the record's version) and the
field ``Level_0/vapour_qv``. A restart starts :math:`q_v` from the checkpoint's field, on any box layout; a
checkpoint without the record (a run made with ``vapour.type = none``) starts it from ``vapour.inflow_qv``. A
record of another version, or one without its field, stops the restart with a message that names ``io.restart``.
All the ``vapour.*`` inputs and the transpiration's may change on a restart: the solve then converges to the new
inputs' answer. A restart that takes no flow iteration solves :math:`q_v` without the stage's blend towards upwind
(the blend is set during an iteration), so its answer can differ slightly from the uninterrupted run's.

Checks
------

- **Constant-flux plate** (``Tests/Canonical_RANS/Vapour_Plate``). Uniform wind :math:`U`, constant diffusivity
  :math:`K`, ground flux :math:`E` from the inflow face. The closed form is

  .. math::

     q_v - q_\mathrm{in} = \frac{2E}{K}\,s\;\mathrm{ierfc}\!\left(\frac{z}{2s}\right),\qquad
     s = \sqrt{\frac{K x}{U}},\qquad \mathrm{ierfc}(h) = \frac{e^{-h^2}}{\sqrt{\pi}} - h\,\mathrm{erfc}(h),

  and the vapour carried through :math:`x` is :math:`E x` per unit width. On 80 × 100 cells the largest error of
  the profile is 0.24 % of the ground value and that of the carried vapour 0.55 %, both in the last column before
  the outflow; the ground's total is :math:`E` times its area to round-off.
- **Shaded ground and a grass patch** (``Tests/Canonical_RANS/PV_Array_Flow/inputs_vapour``). Sunlit ground
  10⁻⁴, shaded 2 × 10⁻⁵ kg/kg m/s under two tables whose shadow is 35.429 m² of the 640 m² of ground: the ground's
  total is :math:`10^{-4} \times 604.571 + 2\times10^{-5} \times 35.429 = 6.11656 \times 10^{-2}` kg/kg m³/s, which
  the run gives to 10 digits. The patch transpires 5.97 × 10⁻⁴ kg/kg m³/s. The net outflow equals the ground's total plus the patch's transpiration within
  2 × 10⁻⁶ of it.
- **Unit tests**: the saturation formulas and the transpiration rate against hand-computed numbers; a column with a
  uniform canopy and no wind against its closed form (a hyperbolic cosine); a uniform field (zero residual); a
  sloped ground (the flux per unit area of the ground); blocked faces; the ghost fill; the checkpoint; a second
  solve with another flux.

Limits
------

- Passive: no buoyancy of moist air, no effect on the closure or on the surface-layer stability.
- No latent heat: transpiration and the ground's flux do not cool the leaves, the ground or the air. Give the
  leaves' and the ground's temperatures and fluxes with that in mind.
- No condensation or cloud: :math:`q_v` above saturation only raises a warning.
- One pressure for the domain: the saturation humidity and the temperature :math:`\Pi\theta` do not follow the
  fall of pressure with height (about 1 % of :math:`q_\mathrm{sat}` per 100 m at a fixed temperature, more through
  :math:`\Pi`). The model is meant for the lowest tens of metres, with ``vapour.pressure`` the site's pressure.
- One inflow value for the domain; no inflow profile of :math:`q_v`.
- The leaf temperature is an input (``canopy.leaf_theta``), not the result of a leaf energy balance.
- Steady runs on body-fitted terrain only: no unsteady stage, nests, buildings, or immersed and hybrid terrain.
- PV panels exchange no vapour (no dew on the panels).
