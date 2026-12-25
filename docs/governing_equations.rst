Governing equations
===================

STEER models the atmosphere as an incompressible fluid under the Boussinesq approximation. Density changes
enter only through buoyancy. The unknowns are the mean velocity :math:`\mathbf u = (u, v, w)`, the kinematic
perturbation pressure :math:`p`, the potential temperature :math:`\theta` and the turbulent kinetic energy (TKE)
:math:`k`. This page gives the equations in Cartesian form; :doc:`terrain_coordinates` gives their form on the
terrain-following mesh.

Conservation equations
----------------------

The steady RANS equations are

.. math::
   :label: rans

   \nabla\cdot\mathbf u &= 0,\\
   \nabla\cdot(\mathbf u\,u_i) &= -\frac{\partial p}{\partial x_i} + \frac{\partial \tau_{ij}}{\partial x_j} + S_i,\\
   \nabla\cdot(\mathbf u\,\theta) &= \nabla\cdot(\gamma_\theta\nabla\theta),\\
   \nabla\cdot(\mathbf u\,k) &= \nabla\cdot(\gamma_k\nabla k) + P_s + P_b - \varepsilon,

with the viscous and turbulent stress

.. math::

   \tau_{ij} = \nu\left(\frac{\partial u_i}{\partial x_j} + \frac{\partial u_j}{\partial x_i}\right),
   \qquad \nu = \nu_\mathrm{mol} + \nu_t .

- :math:`p = (p_\mathrm{tot} - p_\mathrm{ref}(z))/\rho_0`: the total pressure :math:`p_\mathrm{tot}` relative to a
  hydrostatic reference, divided by the constant reference density :math:`\rho_0`.
- :math:`\nu_\mathrm{mol}`, :math:`\nu_t`: molecular and turbulent viscosity.
- :math:`\gamma_\theta = \alpha_\mathrm{mol} + \nu_t'`: diffusivity of :math:`\theta`, with :math:`\alpha_\mathrm{mol}`
  the molecular and :math:`\nu_t'` the turbulent heat diffusivity.
- :math:`\gamma_k = \nu_\mathrm{mol} + \nu_t/\sigma_k`: diffusivity of :math:`k`, with the Schmidt number
  :math:`\sigma_k` (``turb.sigma_k``, 1).
- :math:`S_i`: momentum sources (below). A forest canopy adds drag, sources of :math:`k` and heat
  (:doc:`canopy`); buildings add their wall stress and block the cells they fill (:doc:`buildings`).
- :math:`P_s`, :math:`P_b`, :math:`\varepsilon`: shear production, buoyancy production and dissipation of :math:`k`
  (:doc:`turbulence_model`).

Momentum sources
----------------

.. math::

   S_u &= f_c\,(v\sin\varphi - w\cos\varphi) - f_c\,v_g\sin\varphi + F_x,\\
   S_v &= -f_c\,u\sin\varphi + f_c\,u_g\sin\varphi + F_y,\\
   S_w &= f_c\,u\cos\varphi + g\,\frac{\theta - \theta_\mathrm{ref}(z)}{\theta_0} + F_z .

- :math:`f_c = 4\pi/T`: twice the Earth's rotation rate, with rotation period :math:`T` (86 400 s).
- :math:`\varphi`: latitude. The :math:`\cos\varphi` terms can be switched off (``forcing.coriolis_3d``).
- :math:`(u_g, v_g)`: geostrophic wind. It requires Coriolis forcing and :math:`\varphi \ne 0`.
- :math:`\mathbf F`: a constant pressure-gradient force, as ERF's ``abl_pressure_grad``, and, with
  ``forcing.pressure_gradient_file``, a horizontal force given in every cell (below).
- :math:`g`: gravitational acceleration.
- :math:`\theta_\mathrm{ref}(z)`: the reference sounding ``bc.theta_profile``, read at each cell's mesh height
  (``bc.theta_ref_height = absolute``, the default) or at its height above its column's ground (``above_ground``).
- :math:`\theta_0`: the Boussinesq reference temperature (300 K).

The reference pressure :math:`p_\mathrm{ref}` balances gravity and the buoyancy of :math:`\theta_\mathrm{ref}` in
each column. With ``bc.theta_ref_height = absolute`` (the default), :math:`\theta_\mathrm{ref}` is a function of
height alone, and a fluid at rest with :math:`\theta = \theta_\mathrm{ref}` and :math:`p = 0` is in exact balance on
any terrain.

With ``above_ground``, :math:`\theta_\mathrm{ref}` follows the ground as the inflow profile does. Over sloping ground
:math:`p_\mathrm{ref}` then varies in x and y, and that horizontal gradient is not in the equations. For a sounding
:math:`\Theta` and a ground height :math:`h`, the momentum equation gains the vertical force

.. math::

   \beta = \frac{g}{\theta_0}\bigl[\Theta(z) - \Theta(z - h)\bigr] \approx N^2 h ,

where :math:`N^2 = (g/\theta_0)\,\mathrm{d}\Theta/\mathrm{d}z`.

**What it does.** Air lifted over a hill keeps its θ and meets a reference lifted with it, so it feels no restoring
buoyancy. Mountain waves, blocking, downslope winds and slope flows lose the force that drives them. A resting
stratified atmosphere over a slope of angle :math:`\alpha` is pushed by about :math:`(g/\theta_0)\,
(\mathrm{d}\Theta/\mathrm{d}z)\,\tan\alpha` per metre of depth: 0.001–0.2 m/s² for lapse rates of 0.003–0.01 K/m,
slopes of 0.05–0.3 and depths of 0.1–2 km. ``above_ground`` is an option for testing an inflow profile that is
terrain-following by construction, not a physical model.

The forcing inputs are in the ``forcing`` namespace (:doc:`inputs`).

.. _pressure-gradient-file:

A pressure-gradient force from a file
-------------------------------------

``forcing.pressure_gradient_file`` names a file of

.. math::

   (F_x, F_y) = -\frac{1}{\rho}\,\nabla_h\, p_\mathrm{large}

at every cell centre of the mesh, with :math:`p_\mathrm{large}` the pressure of a larger-scale model and
:math:`\nabla_h` its gradient at constant height. The force at a :math:`u` face is the mean of :math:`F_x` in the
two cells of the face, and at a :math:`v` face the mean of :math:`F_y`; past a domain face the nearest cell stands
for the missing one, and a periodic direction wraps. A file with one value in every cell gives the run of
``forcing.pressure_gradient`` with that value to the last bit. The file is made outside STEER, on the mesh of the
run that reads it (:doc:`inputs` gives its layout).

*Use.* A patch that holds a weather model's :math:`\theta` and its wind aloft
(:ref:`the layer held to a parent <nest-rayleigh-parent>`) has no large-scale pressure gradient of its own below the held layer: the wind there is
driven from the faces and from above. The file gives it the model's gradient. Draxl et al. (2021) drive a periodic
large-eddy simulation with a mesoscale model's pressure-gradient and advection terms in the same way; here the force
varies in :math:`x` and :math:`y` as well as with height, and there is no advection term.

*Limits.*

- Over the weather model's own terrain, the gradient at constant height near the ground holds the pressure of the
  model's slope-following cold or warm air. In the model that part is balanced by its buoyancy and drag, on its
  terrain. In the runs made so far it was 0.01 to 0.1 m/s², ten to a hundred times the gradient aloft, and the patch, on finer terrain, has no force
  that balances it.
- With buoyancy in the momentum equation (:math:`\theta` solved, or held with ``simplec.theta = frozen_buoyant``;
  ``forcing.gravity`` > 0), the hydrostatic part of
  the same gradient is already in the patch's own pressure. The file then counts it twice. Use the file with
  ``simplec.theta = frozen``.
- The force is fixed during the run: it does not respond to the patch's flow.
- The column first guess and the inflow column do not carry it (both are refused).
- With ``forcing.geostrophic = 1`` the run has two large-scale gradients: the geostrophic term and the file. This is
  not refused; give one of the two.
- A named set-up (``abl.drive``) owns the run's drive, and the file is refused with it.
- Every rank reads the whole file, 16 bytes a cell, and holds it during the read.

Steady-state problem
--------------------

Each equation of :eq:`rans` is written as a residual: the left side minus the right side, per unit volume. With the
state :math:`q = (\mathbf u, p, \theta, k)`, a steady solution satisfies

.. math::

   R(q) = 0 .

The solver drives :math:`R` to zero (:doc:`solution_algorithm`). The convergence criteria are given in
:ref:`convergence-criteria`.

Unsteady problem
----------------

With ``steady.stage = unsteady`` the transported equations of :eq:`rans` keep their time derivative,

.. math::

   \frac{\partial q}{\partial t} + R_q(q) = 0, \qquad q = u, v, w, \theta, k,

where :math:`t` is the physical time and :math:`R_q` the steady residual of equation :math:`q` above. Continuity
has no time term: :math:`\nabla\cdot\mathbf u = 0` holds at every time. The closure, the sources and the boundary
conditions are those of the steady problem, so this is unsteady RANS with the same k–L model. Time is advanced by
backward Euler, first order in the step :math:`\Delta t` (:ref:`physical-time-term`, :ref:`time-driver`). A flow
with a stable steady state settles on it. A flow without one, such as a wake that sheds vortices, is followed in
time, and its running mean and variance are kept (:ref:`unsteady-outputs`). Backward Euler damps oscillations, so
the amplitude of an unsteady flow depends on the step.
