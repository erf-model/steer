PV arrays
=========

Rows of solar (PV) panels change the wind and the exchange of heat and moisture under and between them. STEER
represents each panel table as a thin tilted plate on the terrain-following mesh, thinner than a cell. This page
describes the geometry, how the panels act on momentum and exchange heat, and the loads on each table (``pv.*`` inputs,
:ref:`inputs <inputs-pv>`).

**Status.** Without ``steady.stage`` the panels are built on the mesh and written to the plotfile. With
``steady.stage = simplec`` or ``unsteady`` they act on momentum: no flow through a panel, and a wall stress on both of
its faces. With ``pv.theta_mode`` they also exchange heat with the air (Heat), and with the sun given
(``pv.sun_zenith``) the ground in their shadow takes another heat flux (Ground under the array). ``pv.force_file`` writes each table's
load (and its heat) at the end of a steady run. The panels do not act on :math:`k` yet (Limits). In a stage the run refuses ``buildings.type``, ``steady.stage =
simplec_newton``, a ``steady.sweep`` other than ``zjacobi`` and ``solver.poisson_backend = mlmg``. It always refuses
immersed and hybrid terrain (``terrain.representation``), ``mesh.hierarchy_levels`` above 1 and ``nest.names``.

Tables
------

A table is a flat rectangle. Its position is given by its centre ``(x, y)``, the compass direction it faces
(``pv.azimuth``, clockwise from north, 180 = south; x is east and y north), its angle from the horizontal, its
length along the row axis, its chord across it and the height of its low edge. The low edge is on the side the
panel faces. A negative angle puts the low edge on the far side: the panel then faces the opposite direction.

Heights are measured from the local ground. A table is flat in the coordinates :math:`(x, y, \eta)`, where
:math:`\eta = z - h(x, y)` is the height above the ground :math:`h`. A table on a slope therefore keeps its clearance
everywhere and follows the ground. On flat ground this is an ordinary flat plate.

Two layouts (``pv.layout``):

- ``rows``: ``pv.rows`` rows ``pv.pitch`` apart along the facing direction, centred on ``pv.center``. Each row holds
  ``pv.tables`` tables of length ``pv.table_length`` along its axis, ``pv.table_gap`` apart, each of chord
  ``pv.chord``. Two mounts (``pv.mount``):

  - ``fixed``: the panels are at angle ``pv.tilt``, their low edge ``pv.clearance`` above the ground.
  - ``tracker``: a single-axis tracker. The panels turn by ``pv.tracker_angle`` about the row axis (a positive
    angle faces ``pv.azimuth``, as a tilt does). The axis runs through the middle of the chord,
    ``pv.axis_height`` above the ground, so the low edge is at
    :math:`\texttt{pv.axis\_height} - \tfrac{1}{2}\,\texttt{pv.chord}\,|\sin(\texttt{pv.tracker\_angle})|`.

- ``file``: one table per line of ``pv.file``: ``x y azimuth tilt length chord clearance`` (the centre in m, the
  angles in degrees, the lengths in m, the clearance the low edge's height in m), comma or white-space separated,
  ``#`` comments allowed. Each line is checked as the ``rows`` inputs are; an error names the file and the line. A
  relative path is taken from the directory the run starts in. Tables that overlap are not checked line against
  line; two tables close enough to put more than a face's area in one dual volume stop the run (below).

A table must stay at least one cell from a non-periodic lateral face of the domain and below the top layer. In a
periodic direction a table may cross the seam; it may not be wider than the domain.

Faces and cells
---------------

A plate thinner than a cell blocks faces, not cells. STEER keeps two descriptions of each face, for two different
uses. Every coordinate below is in :math:`(x, y, \eta)`. A node's :math:`\eta` is its height minus the height of its
column's ground node; a cell's centroid, an edge or a cell's bound takes the mean of its nodes.

**Blocked faces.** A face is blocked (1, else 0) when a panel cuts the segment between the centroids of the face's two
cells. A path through the fluid from one side of a panel to the other passes from centroid to centroid. Where it
crosses the panel inside its edges, it crosses a blocked face. A panel therefore leaves no open path through itself,
at any tilt or azimuth. The test is half open: the ends' signed distances :math:`d` to the panel's plane are compared
as :math:`d \ge 0` against :math:`d < 0`, so a panel through a row of centroids blocks exactly one of the two segments
that meet there. Each centroid's distance to a panel's plane is computed once, from the table's own position, so
this holds at a periodic seam too. Faces on a non-periodic domain face are never blocked.

These faces carry the no-penetration condition of the panels (Momentum, below). A partly blocked face would let the open part of
its flux through: a 25° panel on 1 m × 0.1 m cells covers only about 0.21 of each horizontal face it crosses, so
fractions alone would let the flow pass through the panel.

**Face fractions.** The dual volume of a face normal to :math:`d` reaches from the centroid of one of its cells to the
centroid of the other along :math:`d`, and spans the face across. The fraction of the face is the panels' area inside
its dual volume, projected along :math:`d`, over the face's area:

.. math::

   f_d = \frac{1}{A_f} \sum_{p} \left| \int_{S_p \cap V_f} n_{p,d} \, \mathrm{d}S \right|,

where :math:`S_p` is panel :math:`p`, :math:`n_{p,d}` the component :math:`d` of its unit normal, :math:`V_f` the dual
volume of face :math:`f` and :math:`A_f` the face's area, all in :math:`(x, y, \eta)`. The dual volumes of the faces
normal to :math:`d` tile the region below the top layer (:math:`\eta` increases with :math:`k` in every column), so

.. math::

   \sum_f f_d \, A_f = \sum_p A_p \, |n_{p,d}|

exactly, :math:`A_p` the area of panel :math:`p`. These fractions are the panels' area for loads and for the wall
stress on the panels. The panel is clipped to each dual volume (Sutherland–Hodgman, with the low planes closed and
the high planes open, so a panel lying in the boundary between two dual volumes counts once). Two panels whose areas in
one dual volume add to more than its face stop the run.

**Cells.** Each cell holds the panels' area inside it, the number of panels there, and the unit normal (upper face,
:math:`n_z > 0`) and the signed distance from the cell's centroid to the plane of the panel with the largest area in
it. These are the data of the panels' wall law (below).

Momentum
--------

**No flow through a panel.** Each blocked face is a fixed row of its velocity component, :math:`u_d = 0`, as the
faces of buildings (:doc:`buildings`): the residual there is :math:`R = u_d`, the implicit row is the identity, and the
SIMPLEC correction leaves it alone. Its mass flux is closed, so the pressure correction sees no flux through a panel.
The Poisson solve is the masked GMRES of the buildings (``gmres_mlmg`` or ``gmres_fft``); ``mlmg`` has no closed faces
in its operator and is refused.

**No shear across a panel.** The viscous flux of a velocity component through a blocked face normal to another
direction (for example of :math:`u` through a blocked horizontal face) is closed, in the residual and in the implicit
couplings. Where only one of the two cells of the component's row has the blocked face, half of the flux stays. The
panel's wall stress replaces it.

**Wall stress.** Each cell that a panel passes through takes the stress of the panel's two faces. With :math:`\mathbf{U}`
the cell's velocity, :math:`\mathbf{n}` the unit normal of the panel with the largest area in the cell, and
:math:`A` the panels' area in the cell,

.. math::

   \mathbf{u}_t = \mathbf{U} - (\mathbf{n} \cdot \mathbf{U})\,\mathbf{n}, \qquad
   u_* = \frac{\kappa\,|\mathbf{u}_t|}{\ln(d / z_0)}, \qquad
   d = \max\!\left(\tfrac{1}{2}\Delta_n,\ 10\,z_0\right),

.. math::

   \mathbf{S} = -r\,\mathbf{u}_t, \qquad r = \frac{2\,A\,u_*^2}{V\,|\mathbf{u}_t|}.

Here :math:`\kappa = 0.41`, :math:`z_0` is ``pv.z0``, :math:`V = J\,\Delta x\,\Delta y\,\Delta\zeta` the cell's volume,
and :math:`\Delta_n = |n_x|\Delta x + |n_y|\Delta y + |n_z| J\Delta\zeta` the cell's thickness along :math:`\mathbf{n}`.
:math:`d` is the distance at which the cell's speed is read: half that thickness, the distance from a panel in the
middle of the cell to the cell's faces along the normal. The factor 2 counts the panel's two faces, which share the cell's one velocity. Each component
of :math:`\mathbf{U}` is the mean of its two faces, a blocked face left out (its value is the fixed row's 0, not the
air's speed), and the ground's :math:`w` left out (a boundary row). The stress acts on the tangential speed only; the normal part is held by the blocked faces.

Each cell gives its stress to its faces of component :math:`c` with their weights :math:`h` in the cell's mean: 1/2
with both faces open, 1 when the other face is blocked, 0 on a blocked face and on the ground's :math:`w`. The faces
that move therefore take the cell's whole stress. A face's row is

.. math::

   S_c = -\sum_{\text{its two cells}} r\,h\,(u_c - n_c\,\mathbf{n} \cdot \mathbf{U}),

with :math:`u_c` the row's own value. The implicit diagonal gains its derivative with :math:`r` and :math:`\mathbf{n}`
held fixed, :math:`\sum r\,h\,(1 - n_c^2 h) \ge 0`. The rate does not enter the local pseudo-time step.
Below :math:`|\mathbf{u}_t| = 10^{-3}` m/s the speed in :math:`r`'s denominator is held there; :math:`u_*^2 / |\mathbf{u}_t|`
is finite at rest.

**Why a floor at 10** :math:`z_0`. The log law needs :math:`d \gg z_0`. A cell thinner along the normal than
:math:`20\,z_0` reads its speed as at :math:`10\,z_0`; the log names the number of such cells. With the default
``pv.z0 = 1.e-4`` m that is a cell thinner than 2 mm.

Heat
----

``pv.theta_mode`` sets how the panels exchange heat with the air. The default, ``none``, leaves :math:`\theta` as it
was: runs without the key are unchanged bit for bit. With ``ambient``, ``fixed`` or ``energy_balance`` each panel cell
exchanges heat with the panel's two faces by the same log law as the stress, for a given panel temperature
:math:`\theta_p` (the form 7 heat of the buildings, :doc:`buildings`, neutral):

.. math::

   R_\theta \mathrel{+}= \lambda\,(\theta - \theta_p),\qquad
   \lambda = \frac{2\,A\,\kappa^2 \max(|\mathbf{u}_t|, u_{\min})}{V \ln^2(d / z_0)},

with :math:`A`, :math:`V`, :math:`\mathbf{u}_t` and :math:`d` (floored at :math:`10\,z_0`) as in the wall stress above,
:math:`z_0` = ``pv.z0`` for momentum and heat alike, and :math:`u_{\min} = 10^{-3}` m/s. :math:`\lambda` is the kinematic
heat flux :math:`u_*\theta_*` of both faces, :math:`\theta_* = \kappa(\theta - \theta_p) / \ln(d / z_0)`, per unit
volume. The floor on the speed keeps an exchange at rest; there is no free convection in the law. The
:math:`\theta` rows' diagonal gains :math:`\lambda`. The diffusive flux of :math:`\theta` through a blocked face is closed,
in the residual and in the implicit couplings: no heat is conducted through a panel.

The panel temperature:

- ``ambient``: the reference profile (``bc.theta_profile``) at the cell's height: a relaxation of :math:`\theta`
  towards the profile at the panels, without solar heating (a night or overcast limit). A state at that profile
  exchanges nothing.
- ``fixed``: ``pv.theta_panel`` on every panel.
- ``energy_balance``: one temperature :math:`T` per table, the root of its steady balance

  .. math::

     (\alpha - \eta)\,G\,A_t = \rho c_p \sum_{\text{cells}} \lambda V\,(T - \theta) + 2\,\varepsilon\,\sigma A_t\,(T^4 - T_a^4),

  where :math:`G` = ``pv.poa_irradiance`` is the irradiance on the front face, :math:`\alpha` = ``pv.absorptance``,
  :math:`\eta` = ``pv.efficiency`` (the electrical yield leaves the panel as electricity), :math:`\varepsilon` =
  ``pv.emissivity`` on both faces, :math:`\sigma` the Stefan–Boltzmann constant, :math:`A_t` the table's area in the
  cells, :math:`T_a` the area-weighted mean :math:`\theta` of its cells (the longwave exchange is with the air around
  the table), :math:`\rho` = ``pv.air_density`` and :math:`c_p` = 1004.5 J/(kg K) (ERF's ``Cp_d``). Each cell counts
  for the table with the largest area in it. :math:`\theta` is taken as the temperature: the Exner function near the
  ground is close to 1 at sites near sea level (at 850 hPa it is 0.955, and the longwave term is then about 17 %
  too large). The right side increases with :math:`T` and is convex, so the root is unique. Newton's
  method finds it to round-off, from the smaller of the roots with convection alone and with longwave alone (at most 6
  steps over the unit test's sweep). :math:`T` is set at every residual from the state and held fixed in the
  implicit rows.

The heat into the air of a table is :math:`H = \rho c_p \sum \lambda V (\theta_p - \theta)` (W). The log gives the sum
over the tables and the range of their panel temperatures; ``pv.force_file`` adds the columns ``theta_panel`` (the
table's area-weighted mean :math:`\theta_p`, its :math:`T` with ``energy_balance``) and ``heat``. The per-table sums use
atomic additions: their last bits can differ between rank counts.

**Check.** Without buoyancy and longwave (``forcing.gravity = 0``, ``pv.emissivity = 0``) each table's heat into the
air is the light it absorbs and does not turn into electricity, :math:`(\alpha - \eta)\,G\,A_t`
(``Tests/Canonical_RANS/PV_Array_Flow``, ``inputs_heat``).

``pv.theta_mode`` is refused without ``steady.stage``, any value other than ``none`` with
``simplec.theta = frozen``, and ``energy_balance`` with ``steady.stage = unsteady`` (the panels have no heat capacity
in time). A table whose cells all belong to other tables has no balance of its own: its ``theta_panel`` is ``nan``
in the file and the log leaves it out. The log warns when a table's panel temperature is above 400 K.

Ground under the array
----------------------

The tables shade the ground, and the shaded ground heats the air less. With ``pv.sun_zenith``, ``pv.sun_azimuth`` and
``pv.shaded_heat_flux`` (all three, with ``bc.surface_stability = heat_flux``), each ground column takes its own
kinematic heat flux:

.. math::

   q = f\,q_\mathrm{shaded} + (1 - f)\,q_\mathrm{sunlit},

- :math:`q_\mathrm{sunlit}`: ``bc.surface_heat_flux`` (K m/s, upward positive; 0 when it is left out);
- :math:`q_\mathrm{shaded}`: ``pv.shaded_heat_flux`` (K m/s);
- :math:`f \in [0, 1]`: the column's shaded share, the area of the shadows inside the column divided by the
  column's area.

The shadow of a table is its panel cast along the sun's rays. A corner at height :math:`\eta` above the ground moves
by

.. math::

   (\Delta x, \Delta y) = -\eta \tan Z\,(\sin A, \cos A),

- :math:`Z`: ``pv.sun_zenith`` (degrees from the vertical, 0 to 85);
- :math:`A`: ``pv.sun_azimuth`` (degrees clockwise from north, the direction of the sun; :math:`x` is east and
  :math:`y` north).

The shadow is a parallelogram of area :math:`L w\,|\mathbf{n} \cdot \mathbf{s}| / s_z`, with :math:`L` and
:math:`w` the table's length and chord, :math:`\mathbf{n}` its normal and :math:`\mathbf{s}` the unit vector to the
sun. Each shadow is clipped to each column exactly. Where shadows overlap (low sun, close rows) the column takes the
area of their union, found by vertical strips between the x of every corner and edge crossing, in which the union's
height is linear in :math:`x`. In a periodic direction a shadow that leaves the domain enters it from the other side.
The ground flux then acts as described under :ref:`Heat-flux map <heat-flux-map>`: the MOST :math:`u_*` and :math:`L`, :math:`k_w`, the
:math:`\theta` flux through the ground and the ghost fill. ``bc.surface_heat_flux`` stays the inflow's and the column
first guess's flux. A column first guess with ``init.column_stability = mol`` would replace it by the column's flux, so
that combination is refused.

The log gives the shaded area, the sunlit and shaded fluxes, and the range and mean of the ground flux; the turbulence plotfile
(``io.turb_plot_file``) holds the flux as ``surface_heat_flux`` on the first cells. The shadow is refused without
``steady.stage``, without a ``heat_flux`` surface and with ``bc.surface_heat_flux_file``.

The same shaded share splits the ground's vapour flux: with ``vapour.shaded_ground_flux`` the sunlit ground gives
``vapour.ground_flux`` and the shaded ground ``vapour.shaded_ground_flux`` (:doc:`vapour`). The sun's two keys are
then enough; ``pv.shaded_heat_flux`` and the ``heat_flux`` surface are needed only for the heat's shadow.

**Check.** On the heat deck's row facing the sun (tilt 25°, sun at 30° in the west) the shaded area is
:math:`2 \times 7.7 \times 2 \times \cos 5° / \cos 30° = 35.429` m², centred 0.56 m east of the tables; the same
map read from a file gives the same answer at every cell (``Tests/Canonical_RANS/PV_Array_Flow``, :doc:`testing`).

Loads
-----

``pv.force_file`` writes each table's load at the end of a steady run, summed as the buildings' force
(:doc:`buildings`, Force on the buildings):

.. math::

   F_c(t) = -\sum_{f \in B_c(t)} R_c(f)\,V_f + \sum_{f} S_c(f)\,V_f,

where :math:`B_c(t)` are the blocked :math:`c`-faces that the panel of table :math:`t` cuts, :math:`R_c` the residual of
momentum component :math:`c` per unit volume with the panels' rows and stress left out, :math:`V_f` the face's control
volume (the mean of its two cells' :math:`J`, times :math:`\Delta x\,\Delta y\,\Delta\zeta`) and :math:`S_c(f)` the wall
stress on the face (each cell's part, as in the row above, to the table with the largest area in that cell; 0 on a
blocked face and on the ground's :math:`w`, so the load counts the stress the solve applies). The first sum is the
force that holds the blocked faces at rest: the pressure jump across the panel and the shear left in the face's control
volume. The second is the stress the panels take from the air around them. :math:`F` is per unit density
(m⁴/s²). A face shared by two boxes or by a periodic seam counts once. The sums use atomic additions and per-rank
partial sums, so the last bits can differ between rank counts (and between runs on a GPU).

The moment about the table's axis (the row axis :math:`\mathbf{a}` through the table's centre :math:`\mathbf{b}`, in
:math:`(x, y, \eta)`) is

.. math::

   M(t) = \sum_f \mathbf{a} \cdot \big((\mathbf{x}_f - \mathbf{b}) \times \mathbf{F}_f\big),

over the same faces, :math:`\mathbf{x}_f` the face's centre, :math:`\mathbf{x}_f - \mathbf{b}` taken to the nearest periodic
image. The file has the header ``table,x,y,Fx,Fy,Fz,drag,lift,moment`` and one row per table, numbered from 1 in the
order of the inputs: the table's centre (m), the force, the drag (the horizontal force along the run's mean wind, the
mean of :math:`u` over the x-faces and of :math:`v` over the y-faces), the lift (:math:`F_z`) and the moment
(m⁵/s², positive by the right hand along :math:`\mathbf{a}`). The log gives the sum over the tables and the drag
along the mean wind. The file is written with its header before the solve, so a path that cannot be written stops
the run there; the tables' rows follow at the end of a steady run that did not diverge.

**Check.** In a periodic deck with a slip ground and lid, driven by a constant pressure gradient :math:`F`, only the
panels resist the flow; at the steady state the tables' :math:`F_x` adds up to :math:`F` times the domain's volume
(``Tests/Canonical_RANS/PV_Array_Flow``, :doc:`testing`).

Restart
-------

A checkpoint holds a file ``PvArray`` with the SHA-256 of the panels' geometry: the layout's inputs (the contents of
``pv.file`` with ``pv.layout = file``). A restart with another geometry, with panels added (also onto a checkpoint
written before this record) or with panels removed, is refused. ``pv.z0`` and the heat inputs (``pv.theta_mode`` and
its keys) and the shadow's (``pv.sun_zenith``, ``pv.sun_azimuth``, ``pv.shaded_heat_flux``) are model coefficients and may change on a restart, as other coefficients may; ``pv.force_file`` is output
and may change too. The panels' temperature with ``energy_balance`` is set from the state, so a checkpoint needs no
record of it.

.. _pv-array-sweep:

Array sweeps and transport coefficients
---------------------------------------

``Tests/Canonical_RANS/PV_Array_Sweep`` holds a small domain around an array, a script that runs it with one
parameter changed at a time, and the table of transport coefficients the runs give. No input is new: the case uses
the panels' momentum and heat, the ground's shadow, the canopy and the vapour scalar as they are.

**Domain.** Eight rows of fixed-tilt tables across the wind, periodic along the rows, an inflow face (a neutral log
law) 30 m upstream of the first row and an outflow face behind the last; 1 m cells in the horizontal and 0.1 m layers
up to 3 m, stretched by 1.1 above. Periodic unit cells in the wind's direction are not used: an empty periodic domain
kept a slow mode of the whole column in earlier tests, and the inflow and outflow faces converge.

**Coefficients.** With :math:`U_\mathrm{ref}` and :math:`\theta_\mathrm{ref}` the inflow's speed and potential
temperature at 10 m, and means over the unit cells (one pitch long) of rows 5 to 7:

.. math::

   C_{D,g} = \frac{u_*^2}{U_\mathrm{ref}^2},\qquad
   C_F = \frac{F}{\tfrac{1}{2} U_\mathrm{ref}^2 A},\qquad
   C_{H,p} = \frac{H}{\rho c_p\,2A\,U_\mathrm{ref}\,(T_p - \theta_\mathrm{ref})},\qquad
   C_{E,l} = \frac{\overline{E}}{U_\mathrm{ref}\,(\overline{q_v}^{\,l} - q_{v,\mathrm{in}})},\qquad
   C_{H,l} = \frac{\overline{q} + H / (\rho c_p P L_y)}{U_\mathrm{ref}\,(\overline{\theta}^{\,l} - \theta_\mathrm{ref})},

- :math:`u_*`: the ground's friction velocity, under the panels' footprints and outside them;
- :math:`F`: a table's drag or lift per unit density (``pv.force_file``), :math:`A` its area (one face);
- :math:`H`: a table's heat into the air (W), :math:`T_p` its temperature, :math:`\rho` = 1.2 kg/m³ and
  :math:`c_p` = 1004.5 J/(kg K);
- :math:`\overline{E}`, :math:`\overline{q}`: the ground's vapour and heat fluxes per unit plan area (sunlit and
  shaded shares); :math:`P` the pitch and :math:`L_y` the domain's width;
- :math:`\overline{\,\cdot\,}^{\,l}`: the mean over the air below the panels' top edge (the layer).

The table also holds the mean speed and :math:`k` under the panels, between the rows and above them (over
:math:`U_\mathrm{ref}` and :math:`U_\mathrm{ref}^2`), the mean upward speed through the layer's top (a ventilation
rate), the first row's values, and the change from row 5 to row 7. An exchange's aerodynamic resistance is
:math:`1/(C\,U_\mathrm{ref})`. The case's ``README.md`` defines every column.

**Fits.** ``pv_fit.py`` fits each positive coefficient as
:math:`C = C_\mathrm{base}\exp(\sum_p n_p\,\xi_p)`, one exponent per parameter by least squares through the base
case, with :math:`\xi = \ln(p/p_\mathrm{base})` for tilt, pitch, clearance, speed, roughness and irradiance (a power
law), :math:`\ln\cos` of the wind's angle from the row normal, the relative change of the ground's heat flux, and
the vegetation's height. The residual stated for a coefficient is the largest relative error of its fit over the
fitted cases (two or three a parameter): a misfit, not an uncertainty. The swept ranges are its applicability
bounds.

**What the runs give** (the README has the tables). Of the 22 cases on 1 m cells, 21 reach the steady state in
1847 to 4618 iterations, about 4 minutes of solver time each on 4 ranks of a laptop; the case at
:math:`u_* = 0.45` m/s does not converge (the residual of :math:`k` stays at 3e-3 beside a table's end) and is
listed but not fitted. In the base case the wind under the interior rows is 0.066 of the reference wind at 10 m,
against 0.31 under the first row; the drag coefficient of a table is 0.15 and the panel is 38 K warmer than the
inflow. The fits hold within 10 % for the wind above the rows, :math:`k` in the three zones and the drag on a
table, and within 22 % for the ventilation and the layer's exchange coefficients. The wind under and between the
interior rows, the ground's friction, the panel's heat exchange and its temperature excess are not described by
one power law per parameter (largest residuals 43 % to 107 %); the table's rows are the result for those. The
irradiance changes the flow by less than 1 %, the ground's heat flux by up to 6 % between 0 and 0.2 K m/s.

**Limits.** The coefficients are STEER's answer on this mesh, compared with no measurement.

* They depend on the grid: on 0.5 m cells the base case gives a wind under the panels 44 % higher, a panel
  heat-exchange coefficient 76 % higher, a table drag 8 % lower and layer exchange coefficients 5 % and 13 %
  higher than on 1 m cells; a 0.25 m run was not taken to the steady state. For several columns this change is
  larger than the fit's residual.
* The interior rows are not a repeating state with eight rows: the wind under the panels still changes by 17 %
  from row 5 to row 7 in the base case (-4 % to 51 % over the sweep) and rises to the last row, so the interior
  means depend on the number of rows.
* The layer's exchange coefficients are referred to the inflow, 30 m upstream of the first row over the same
  heated and moist ground, so they hold that fetch as well as the array; no run without panels is in the sweep.
  The heat coefficient adds the ground's and the panels' heat, which have different coefficients.
* The ground's friction coefficient is the mean of :math:`u_*^2`, without a sign: the flow at the ground between
  the rows is reversed in part, and where the first cell's speed is under the surface law's floor the friction
  velocity is the floor's.
* The roughness lengths and the heat flux are fixed, so the speed exponent is a stability effect.
* The panels do not act on :math:`k` and their heat exchange has no free convection: in the interior rows
  convection carries about a sixth of the absorbed power, so the panel's temperature excess and heat-exchange
  coefficient are indicative only. The vegetation's transpiration is off in the sweep, and its two heights have
  one leaf area index.
* No case changes two parameters, so a product of two factors is not tested.
* The columns are a generic set, to be renamed to the variables of the model that reads them.

Output
------

The plotfile of a run without ``steady.stage``, and the stage's plotfile, hold:

.. list-table::
   :header-rows: 1
   :widths: 20 80

   * - Field
     - Meaning
   * - ``pv_area``
     - The panels' area in the cell (m²), in :math:`(x, y, \eta)`
   * - ``pv_count``
     - The number of panels in the cell
   * - ``pv_nx``, ``pv_ny``, ``pv_nz``
     - The unit normal of the panel with the largest area in the cell
   * - ``pv_offset``
     - The signed distance from the cell's centroid to that panel's plane, along its normal (m)
   * - ``pv_blocked``
     - The cell's blocked faces as bits: low x 1, high x 2, low y 4, high y 8, low z 16, high z 32

The log gives the tables' area from the inputs, the area the cells hold, and the number of blocked faces in each
direction.

Limits
------

- On a slope, the areas and normals are those of :math:`(x, y, \eta)`, not of physical space; they agree on flat
  ground.
- A panel below the first cell centroid blocks no face: there is no segment below it. The log gives that area.
- The faces and the cells are built once, on level 0.
- :math:`k` does not see the panels yet (no wall value of :math:`k`): its convective flux through a panel is 0 with
  the mass flux; its diffusive flux still crosses it. With ``pv.theta_mode = none``, :math:`\theta` behaves the same.
- The heat exchange is neutral (no stability functions, no free convection at rest) and uses the momentum law's
  roughness. With ``energy_balance`` a table has one temperature (no gradient along the panel, no conduction, no heat
  capacity in time), the irradiance falls on the front face only, the longwave is exchanged with the air around the
  table rather than with a sky or ground temperature (a clear sky is colder, so the panels lose more), the longwave
  leaves the domain rather than warming the air, and the efficiency does not change with temperature.
- The log law carries little heat when the wind at a panel is near rest (no free convection). With
  ``pv.emissivity = 0`` the panel temperature then has no bound: a table in still air can reach thousands of kelvin.
  Use a realistic emissivity (about 0.85 for glass).
- The shadow is cast on flat ground from each corner's height above its own ground. On ground rising at slope
  :math:`s` along the shadow a corner lands :math:`\eta\tan Z/(1 + s\tan Z)` away instead of :math:`\eta\tan Z`, an
  error of about :math:`s\,\eta\tan^2 Z` (0.26 m for :math:`\eta` = 1 m, :math:`s` = 0.1 and :math:`Z` = 60°, 2 m
  at 80°); on ground falling away from a low sun (:math:`1 + s\tan Z` near 0) the true shadow is far longer. The
  range :math:`|q| \le 1` K m/s is a bound on input errors, not a physical range: stable ground fluxes are rarely
  below −0.1 K m/s, and a strongly stable column at low wind can fail the surface layer's :math:`u_*` solve. The shaded and sunlit fluxes are given, not computed from the irradiance
  and a ground energy balance, and diffuse light (which also reaches the shaded ground) is in the given shaded flux.
  The shadow does not move with the sun during a run, and the panels' own heat is set separately
  (``pv.theta_mode``, with its own irradiance).
- The stress is a log law at the cell's speed, the same on both faces; it does not resolve the boundary layer on
  the panel. Published plate data are not compared in this version.
- The panels' rows and stress do not enter the Newton stage, and buildings and panels cannot share a run.
- A panel whose low edge lies exactly on a line of cell centroids makes the blocked-face test a floating-point tie
  (Faces and cells): two tables that are the same under a periodic shift can then block different faces. Keep the
  clearance off the centroid levels where such a symmetry matters.
