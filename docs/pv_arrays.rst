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
load (and its heat) at the end of a steady run, and ``pv.table_wind_file`` the wind at each table, resolved or
porous (:ref:`pv-table-wind`). The panels do not act on :math:`k` yet (Limits). In a stage the run refuses ``buildings.type``, ``steady.stage =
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

.. _pv-table-wind:

Wind at every table
-------------------

``pv.table_wind_file`` writes the wind and :math:`k` at every table at the end of a steady run, with resolved panels
beside the loads and with the porous array (:ref:`pv-porous`), whose tables are those of ``pv.layout = rows``. The
file has the header ``table,x,y,speed,direction,k,un2,k_slab`` and one row per table, in the order of the inputs. It
holds two references, because a table's wind has two uses.

**At the axis**: ``speed`` (horizontal, m/s), ``direction`` and ``k`` (m²/s²) at the table's centre and the height of
its axis above the local ground. Each value is linear in the height between the cell centres of a column, and then
linear in x and y between the four columns around the point. The direction is where the wind blows to, in degrees
counter-clockwise from x, as ``bc.inflow_direction``. An axis below the first cell centre takes the first cell's
values, and the log says how many tables that holds for; a centre within half a cell of a side of the domain that is
not periodic takes the last cell's.

**Over the slab**: ``un2`` and ``k_slab``, the means of :math:`|U|u_n` and :math:`k` (m²/s²) over the slab the table
stands in,

.. math::

   \overline{|U|u_n}(t) = \frac{\sum_c w_c(t)\,|U|_c\,u_{n,c}}{\sum_c w_c(t)},

- :math:`w_c(t)`: the volume of cell :math:`c` inside the slab of table :math:`t`: from its low edge to its top edge
  above the local ground (at least 0.1 chords up from the low edge, reached below 5.7°), ``pv.pitch`` along the facing direction and the
  table's length along its axis, both centred on the table;
- :math:`|U|_c`: the size of the cell's three-component velocity;
- :math:`u_{n,c}`: its horizontal component against the direction of ``pv.azimuth``, whatever the sign of the angle:
  positive for a wind that meets the low edge at a positive angle and the high edge at a negative one. (The porous
  array's :math:`u_n` is counted from the low edge, so at a negative angle it has the other sign.)

``un2`` is the reference wind of the moment table (:ref:`pv-moment-table`): a table's loads follow from it and the
table's coefficients with ``tools/pv_moment_table.py``, which also handles a wind onto the back (``un2`` < 0). The
table's own runs take ``un2`` from this file. One difference remains:

- A porous array spreads the rows' resistance over its slab, so ``un2`` is lower than with resolved tables. In the
  ten-row comparison of :ref:`pv-porous` (the porous run on 2 m cells, the resolved run on 1 m cells) it is 67 % lower
  at the first row, 49 % at the second and 12 % to 29 % at the others. Loads from a porous run's ``un2`` and the
  moment table's coefficients are low by the same amounts; the first two rows' should not be used.

**Which to use.** With resolved panels the axis lies on the panel itself: the axis values are those of the air at rest
or in the wake next to it, and ``un2`` is the wind that loads the table. With the porous array both are smooth, and the
axis values are the slab's wind at that height. Neither is the wind a free-standing mast would see: the array's own
resistance is in it.

A periodic side wraps the point and the slab. The part of a slab beyond a side that is not periodic is left out of its
mean, and the log says so. ``pv.pitch`` is required, also for one row and for ``pv.layout = file``, where it sets
nothing else. The file is written with its header before the solve and its rows follow at the end of a steady run that
did not diverge, as ``pv.force_file``; a run that stops at ``steady.max_iterations`` writes them too, and the log
warns that the state is not steady. The flow, the plotfile and the checkpoint do not depend on it.

Restart
-------

A checkpoint holds a file ``PvArray`` with the SHA-256 of the panels' geometry: the layout's inputs (the contents of
``pv.file`` with ``pv.layout = file``). A restart with another geometry, with panels added (also onto a checkpoint
written before this record) or with panels removed, is refused. ``pv.z0`` and the heat inputs (``pv.theta_mode`` and
its keys) and the shadow's (``pv.sun_zenith``, ``pv.sun_azimuth``, ``pv.shaded_heat_flux``) are model coefficients and may change on a restart, as other coefficients may; ``pv.force_file``
and ``pv.table_wind_file`` are output and may change too, with the ``pv.pitch`` that only the latter uses. The panels' temperature with ``energy_balance`` is set from the state, so a checkpoint needs no
record of it. A porous array (``pv.type = porous``) writes the same record, with the type in it: a restart that
changes the type or the slab's geometry is refused, and the table's coefficients may change.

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
- :math:`H`: a table's heat into the air (W), :math:`T_p` its temperature, :math:`\rho` = 1.225 kg/m³
  (the default of ``pv.air_density``) and :math:`c_p` = 1004.5 J/(kg K);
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

.. _pv-porous:

Porous array
------------

A utility-scale array holds thousands of tables. Resolving each as a plate needs cells of a metre or less over the
whole array. ``pv.type = porous`` replaces the tables of ``pv.layout = rows`` by a slab of air in which the air
loses the momentum and gains the heat the tables would give it, per unit volume. No face is blocked and the panels
take no volume, so the cells can be several tables wide. The coefficients come from a resolved run of a few rows of
the same array (``pv.porous_table``).

**The slab.** In :math:`(x, y, \eta)`, with :math:`\beta` the panels' angle (``pv.tilt`` or ``pv.tracker_angle``),
:math:`c` the chord, :math:`h_c` the low edge's height, :math:`P` the pitch, :math:`N_r` rows of :math:`N_t` tables
of length :math:`L` a gap :math:`g` apart:

- plan: the rectangle :math:`N_r P` across the rows by :math:`N_t (L + g)` along them (:math:`L` for one table a
  row), centred on ``pv.center`` and turned with ``pv.azimuth``;
- height: from :math:`h_c` to :math:`h_c + \max(c\,|\sin\beta|,\ 0.1\,c)` above the local ground (flat panels have
  no height of their own);
- panel area density: :math:`\alpha_0 = N_r N_t\,c\,L / V_\mathrm{slab}`, the tables' area (one face) per unit
  volume of the slab (1/m).

A cell holds :math:`\alpha = \alpha_0` times the share of its plan in the rectangle (the exact overlap, with the
periodic images) times the share of its height in the slab (from the mean heights of its bottom and top nodes above
the ground). The sum of :math:`\alpha V` over the cells is the tables' area; the run stops when it is not, which
happens when the footprint leaves the domain or the slab reaches above the mesh. ``pv.rows`` must be at least 2.

**Momentum.** Let :math:`\mathbf{e}_n` be the horizontal unit vector of a wind onto the panels' front (their low
edge; opposite to the direction they face), :math:`\mathbf{e}_t = \mathbf{e}_z \times \mathbf{e}_n` along the rows,
:math:`u_n = \mathbf{u}\cdot\mathbf{e}_n`, :math:`u_t = \mathbf{u}\cdot\mathbf{e}_t` and :math:`|\mathbf{u}|` the
speed with :math:`w`. The force on the air per unit volume and unit density is

.. math::

   \mathbf{f} = -\tfrac{1}{2}\,\alpha\,|\mathbf{u}|\,\bigl(K_n\,u_n\,\mathbf{e}_n + K_t\,u_t\,\mathbf{e}_t
                 + K_z\,u_n\,\mathbf{e}_z\bigr),

with the coefficients :math:`K_n`, :math:`K_t` (both :math:`\ge 0`) and :math:`K_z` read from the table at the local
wind angle :math:`\varphi = \operatorname{atan2}(|u_t|, u_n)`: 0° onto the low edge, 90° along the rows, 180° onto
the high edge. Between two angles of the table the coefficients are linear in :math:`\cos\varphi`, the share of the wind
that crosses the rows; below the first and above the last they keep the end value, and the log counts the faces
where that happened. :math:`K_z` is negative for panels whose front is their low edge: a wind onto the low edge
pushes the panels down and the air up, a wind onto the high edge the reverse, and the force vanishes with
:math:`u_n` for a wind along the rows. The slab does not resist vertical motion.

Each velocity face takes the term at its own point, as the canopy's drag does (:doc:`canopy`): :math:`\alpha` is the
mean of the two cells' (for a :math:`w` face the mean by volume; the faces at the ground and the top hold a boundary
value and take none, and the first face inside takes the boundary cell's area whole), the face's own component is
exact and the other two are the four-point means of their faces. A slab in the cells beside a side of the domain
that is not periodic is refused: keep the footprint one cell from the inflow and outflow faces. The whole term is in the residual. The rows' diagonal gains

.. math::

   d_x = \alpha\,|\mathbf{u}|\,\bigl(K_n n_x^2 + K_t n_y^2 + |K_n - K_t|\,|n_x n_y|\bigr)

in the x rows (:math:`n_x`, :math:`n_y` the components of :math:`\mathbf{e}_n`) and its counterpart with
:math:`n_x` and :math:`n_y` exchanged in the y rows: twice the coefficient of the face's own component, which is
the derivative of :math:`|\mathbf{u}|u` along the wind, plus the size of the cross term, which stays explicit. It
sets the path of the iteration, not the steady state. With the own coefficient alone an array turned from the grid
does not converge once :math:`\tfrac{1}{2}\alpha|\mathbf{u}|K_n\,\Delta\tau > 2`: the 600-table array of
``Tests/Canonical_RANS/PV_Porous_Hill``, turned 20° from the grid, then stays at a relative residual of 0.16 (0.026 after 300 iterations with the cross term). The
vertical force is explicit (the bound :math:`|K_z| \le 10^4` of the table is a bound on input errors, not a
stability bound), and the sink does not enter the local pseudo-time step.

**Heat.** With ``pv.theta_mode = fixed`` or ``energy_balance`` each cell of the slab exchanges

.. math::

   R_\theta \mathrel{+}= \lambda\,(\theta - \theta_p),\qquad
   \lambda = 2\,\alpha\,C_h \max(|\mathbf{u}|, u_{\min}),

the 2 for the panels' two faces, :math:`C_h` from the table at the cell's wind angle, :math:`u_{\min} = 10^{-3}`
m/s. The :math:`\theta` rows' diagonal gains :math:`\lambda`. With ``energy_balance`` each ground column of the slab
has its own panel temperature, the root of the resolved tables' balance (Heat) written for the column's cells:
the absorbed light less the electrical yield on the column's panel area equals the convective heat plus the
longwave of both faces. Along the array the panel temperature therefore follows the local wind and air
temperature. ``pv.theta_mode = ambient`` is not offered with the porous type yet.

**Ground.** With the sun given (``pv.sun_zenith``), the ground's heat flux (and the vapour's, :doc:`vapour`) uses
the shadow of the tables themselves, placed as ``pv.layout = rows`` places them: a column's shaded share is exact
at any cell size, and a cell much wider than a table takes the array's mean shaded share.

**The table** (``pv.porous_table``). A text file; ``#`` starts a comment, values are separated by blanks or commas:

.. code-block:: text

   geometry 25 6 2 0.8        # tilt (degrees), pitch, chord, low edge above the ground (m)
   0      15.9  0.021  -10.4  0.0028    # wind angle (degrees), K_n, K_t, K_z, C_h
   74.5    5.79 0.021   -3.85 0.0052
   83.8    2.84 0.020   -1.60 0.0051
   180    15.1  0.020  -10.7  0.0028

The angles ascend in [0, 180]; :math:`K_n`, :math:`K_t` and :math:`C_h` are in [0, 10⁴] and :math:`|K_z| \le 10^4`.
The geometry line is checked against the inputs (``pv.tilt`` or ``pv.tracker_angle``, ``pv.pitch``, ``pv.chord``,
the low edge's height): a table made for another array stops the run. A table with one angle applies its
coefficients to every wind. With ``energy_balance`` and ``pv.emissivity = 0`` every angle needs :math:`C_h > 0`
(the panels must have a way to lose their heat). The coefficients are model coefficients: they are not in a
checkpoint and may change on a restart, as ``pv.z0`` may; the slab's geometry and the type may not (Restart).

**Where the coefficients come from.** ``Tests/Canonical_RANS/PV_Array_Sweep/pv_porous_table.py`` writes the table
from the sweep's resolved runs (Array sweeps and transport coefficients). For the interior rows of a resolved run it
equates the slab's sums with the tables' loads and heat:

.. math::

   K_n = \frac{F_n}{\tfrac{1}{2} A\,\overline{|\mathbf{u}|u_n}},\qquad
   K_t = \frac{F_t}{\tfrac{1}{2} A\,\overline{|\mathbf{u}|u_t}},\qquad
   K_z = \frac{F_z}{\tfrac{1}{2} A\,\overline{|\mathbf{u}|u_n}},\qquad
   C_h = \frac{H}{\rho c_p\,2A\,\overline{|\mathbf{u}|}\,(T_p - \overline{\theta})},

:math:`F` a table's load per unit density, :math:`H` its heat, :math:`A` its area and the overbars means over the
slab of the table's unit cell. The table's angle is the slab's own mean wind angle,
:math:`\operatorname{atan2}(|\overline{|\mathbf{u}|u_t}|, \overline{|\mathbf{u}|u_n})`, which differs from the wind's
direction above the array: the rows turn the wind in the slab along themselves. The script writes tables for
fixed-tilt arrays (the sweep's); for a tracker the geometry line holds the tracker angle and the low edge's height,
``pv.axis_height`` less half the chord's rise, which the inputs must match to 1e-6.

**Against resolved tables.** ``Tests/Canonical_RANS/PV_Porous_Array`` runs ten rows both ways, with the table made
from the sweep's eight-row runs of the same panels at the same inflow. Differences of the porous run from the
resolved one (speeds over the 10 m inflow speed; means over rows 3 to 10):

.. list-table::
   :header-rows: 1
   :widths: 40 15 15 15 15

   * - Quantity
     - Same mesh (1 m cells)
     - 2 m cells, a ninth of the cells
     - Wind 15° off the normal
     - Wind 30° off
   * - Array drag
     - +1.0 %
     - +3.0 %
     - +1.3 %
     - +1.4 %
   * - Array heat
     - −6.4 %
     - −6.4 %
     - −4.3 %
     - +0.6 %
   * - Panel temperature excess, coolest and warmest
     - −1.7 %, −0.2 %
     - −2.1 %, −0.2 %
     - +2.4 %, +4.6 %
     - +0.4 %, +2.5 %
   * - Speed in the slab
     - −0.3 %
     - −0.5 %
     - +3.0 %
     - +6.5 %
   * - Speed above the slab
     - −2.3 %
     - −7.0 %
     - −2.0 %
     - −0.9 %
   * - :math:`\theta` excess below the top edge
     - +4.5 %
     - +3.2 %
     - +1.5 %
     - +1.7 %
   * - Wake speed 30 m behind the array at 2 m
     - −0.4 %
     - −1.5 %
     - −0.3 %
     - +0.2 %
   * - Array lift
     - −14 %
     - −25 %
     - −13 %
     - −13 %
   * - Mean of the ground's :math:`u_*^2`
     - −71 %
     - −69 %
     - −47 %
     - −30 %

The case's README has the values, the tolerances its tests check (5 % to 10 %; none for the last two rows of this
table) and the rows one by one. The wind at 15° lies between two angles of the table. The resolved and porous runs
take about the same number of iterations; the gain is in the cells.

The run refuses ``pv.z0``, ``pv.force_file`` and ``pv.layout = file`` with the porous type, and
``pv.porous_table`` with ``pv.type = panels``. It needs ``steady.stage = simplec`` and refuses ``buildings.type``,
immersed and hybrid terrain, ``mesh.hierarchy_levels`` above 1 and ``nest.names``. Either sweep (``steady.sweep``)
and any Poisson backend can be used: the slab closes no face. An array is resolved or porous, not both.

.. _pv-moment-table:

Moment table of a tracker table
-------------------------------

``Tests/Canonical_RANS/PV_Moment_Table`` holds resolved runs of an eight-row array of tracker tables at 19 angles and
the table of moment and force coefficients they give, and ``tools/pv_moment_table.py`` reads that table. It is the
first part of a simplified model of the tables' loading and movement: one torsion equation per table, driven by this
table and the wind at each table of a farm run (:ref:`pv-torsion`). The runs have 0.25 m cells along x and 0.05 m layers. The first row's
moment falls between 25° and 30°, either sign, because the cells close a narrower strip there, not because of the
flow, and part of its fall between 45° and 55° has the same cause: do not take a slope across those pairs (Results,
Limits). The solver has no new input;
the runs use ``pv.mount = tracker``, ``pv.force_file`` and ``pv.table_wind_file`` as they are.

**Coefficients.** For a table of chord :math:`c` and length :math:`L` at the angle :math:`\beta`
(``pv.tracker_angle``),

.. math::

   C_M = \frac{M_\beta}{\tfrac{1}{2}\,\overline{|U|u_n}\,c^2 L},\qquad
   C_X = \frac{F_x}{\tfrac{1}{2}\,\overline{|U|u_n}\,c L},\qquad
   C_Z = \frac{F_z}{\tfrac{1}{2}\,\overline{|U|u_n}\,c L},

- :math:`M_\beta = -M`: the moment about the table's axis that turns it towards a larger angle; :math:`M` is the
  moment of ``pv.force_file`` (Loads, above), positive by the right hand along the row axis :math:`\mathbf{a}`, and
  a larger angle turns the table about :math:`-\mathbf{a}`. All loads are per unit density;
- :math:`F_x`, :math:`F_z`: the table's force along the rows' horizontal normal and upwards;
- :math:`\overline{|U|u_n}`: the mean of the speed times the wind along the rows' normal over the slab the table
  stands in, from its low edge to its top edge (:math:`h_a \mp \tfrac{1}{2}c\,|\sin\beta|`, :math:`h_a` =
  ``pv.axis_height``; at least 0.1 chords up from the low edge, reached below 5.7°) and over its own pitch. This is the reference the porous array uses (:ref:`pv-porous`), so a
  farm run gives it at every table (``un2`` of ``pv.table_wind_file``, with the differences of a porous run given
  there, :ref:`pv-table-wind`);
- :math:`\beta > 0`: the table's low edge meets the wind.

The dimensional loads of a table in air of density :math:`\rho` are
:math:`M_\beta = \tfrac{1}{2}\rho\,\overline{|U|u_n}\,c^2 L\,C_M` and likewise for the force. For a wind onto the back
(:math:`\overline{|U|u_n} < 0`) the reader takes the mirror image: the coefficients of :math:`-\beta`, with
:math:`M_\beta` and :math:`F_x` reversed.

**The table.** The file has a ``geometry`` line (chord, pitch, axis height and table length, m), ``excluded``
lines, and for each row class (``first``: the row the wind meets first; ``interior``: the mean of rows 5 to 7 of 8)
one line ``angle C_M C_X C_Z WIDTH UN2_RATIO`` per angle. The last two columns are optional, on every line or on none:
the closed width (m) and the run's :math:`\overline{|U|u_n}` over the square of its inflow's speed at 10 m. The loads
do not use them; the torsion tool does (:ref:`pv-torsion`). Between two angles the reader interpolates linearly in the angle and
returns the file's values at its angles; the slope :math:`\partial M_\beta/\partial\beta` is that of the line (the
mean of the two lines that meet at an angle of the file). An angle outside its row class's range, or inside an
``excluded`` range, is refused with the file's name and the angle; for a wind onto the back the mirrored angle is
the one checked, so with an excluded range that is not symmetric an angle can be usable for one wind sense only.
The reader does not know the array it is used for: its caller compares the geometry line with the array. A range is excluded where no steady run stands
behind a line between its two ends. The stored table has none: every angle was run and passes the rule below.

**Results.** The runs are neutral: :math:`u_*` = 0.3 m/s over :math:`z_0` = 0.03 m, chord 2 m, pitch 6 m and the axis
1.5 m above the ground, on 0.25 m cells along x, two cells along the rows (the array and the
inflow do not vary along them) and 0.05 m layers
to 3 m. The solver calls 16 of the 19 runs steady (2930 to 4078 iterations). At 15°, −15° and −55° the run stops
changing with the k equation short of its bound: the scaled k residual stays at 6.9 × 10⁻⁴, 8.6 × 10⁻⁵ and 1.3 × 10⁻⁴
(the bound is 5 × 10⁻⁵) to the last of 6000 iterations. The table takes a run when the solver calls it steady or when the
residual norm :math:`r` stayed below 10⁻⁴ over its last 1000 iterations, as in these three. Repeated with half the
largest pseudo-time step the three stall at about the same k residual, with loads within 0.003 % at the first row and
0.05 % at every row; where the residual stays is not known. The table holds
−55° to 55° with no excluded range. The runs at ±45° are at ±45.01°: at 45° the table passes through the centres of the
cells, and round-off decides which faces it closes. The case's README and ``moment_table.txt`` have the angles left out
here.

.. list-table::
   :header-rows: 1
   :widths: 10 14 12 12 12 14 13 13

   * - Angle (°)
     - Closed width (m)
     - :math:`C_M`, first
     - :math:`C_X`, first
     - :math:`C_Z`, first
     - :math:`C_M`, interior
     - :math:`C_X`, interior
     - :math:`C_Z`, interior
   * - −55
     - 1.0
     - −0.652
     - 10.5
     - 5.79
     - −2.66
     - 18.1
     - 6.40
   * - −45.01
     - 1.5
     - −1.20
     - 8.02
     - 6.65
     - −2.72
     - 16.6
     - 9.34
   * - −30
     - 1.5
     - −0.641
     - 4.67
     - 4.98
     - −1.18
     - 9.97
     - 6.34
   * - −25
     - 2.0
     - −0.957
     - 3.49
     - 5.13
     - −1.06
     - 6.92
     - 6.27
   * - −15
     - 2.0
     - −0.589
     - 2.17
     - 3.40
     - −0.556
     - 3.88
     - 3.56
   * - −5
     - 2.0
     - −0.259
     - 0.689
     - 1.31
     - −0.237
     - 1.10
     - 1.15
   * - 0
     - 2.0
     - 0.000
     - 0.053
     - 0.053
     - 0.000
     - 0.056
     - 0.026
   * - 5
     - 2.0
     - 0.162
     - 0.574
     - −0.765
     - 0.185
     - 1.10
     - −1.22
   * - 15
     - 2.0
     - 0.437
     - 1.71
     - −2.13
     - 0.705
     - 3.61
     - −3.55
   * - 25
     - 2.0
     - 0.743
     - 2.68
     - −3.31
     - 1.09
     - 6.36
     - −5.95
   * - 30
     - 1.5
     - 0.496
     - 3.76
     - −3.95
     - 0.356
     - 10.2
     - −8.27
   * - 45.01
     - 1.5
     - 0.905
     - 5.86
     - −4.63
     - −0.238
     - 17.3
     - −10.8
   * - 55
     - 1.0
     - 0.499
     - 8.10
     - −4.35
     - −1.39
     - 19.6
     - −9.22

- **Closed width.** A table closes a horizontal face where it cuts the line between the centres of the cells above and
  below, so the strip it closes is a whole number of cells wide: 2.0 m to 25°, 1.5 m from 30° to 45° and 1.0 m at 55°.
  The table's own width :math:`c\cos\beta` is 1.81 m at 25°, 1.73 m at 30°, 1.41 m at 45° and 1.15 m at 55°.
  ``moment_results.csv`` holds the closed width; the table holds the runs' loads unscaled.
- **25° to 30°.** The first row's moment falls by 42 % (37 % at the negative angles). The outer columns of cells open
  there: the pressure on them gives 17.1 of the 29.7 m⁵/s² at 25° and none at 30°, while the other parts rise. The fall is
  the cells', not the flow's.
- **45° to 55°.** The moment falls by 52 % (48 %). Scaled by the square of the ratio of the table's own width to the
  closed one it still falls, by 29 % (23 %). A plate's moment can fall at steep angles, so these runs do not give the
  sign of the slope there.
- **First row.** Apart from the fall at 25° to 30°, :math:`C_M` rises with the angle to 45°: the wind's moment turns the
  table further in the direction it is already turned. The flat table's is zero to 3 × 10⁻⁴.
- **Slope.** A single line's slope is 1.1 to 3.0 per radian, except −3.6 (−30° to −25°), −2.8 (25° to 30°), −3.2 (−55°
  to −45°) and −2.3 (45° to 55°). The slope the reader returns at an angle is the mean of the two lines that meet there:
  it is negative at 25°, 30°, 45° and 55°, either sign. The interior rows' lines go from −8.4 (25° to 30°) to 7.3 (−45° to
  −35°). Leaving one angle out and interpolating from its neighbours misses the first row's :math:`C_M` by 0.3 to 9 % at
  15°, 20° and 35°, 14 to 28 % at 5° and 10°, and 22 to 41 % at 25°, 30° and 45°; the interior rows' by 43 to 127 % from
  25° to 45°.
- **The slope is at a fixed** :math:`\overline{|U|u_n}`. The first row's falls from 4.56 m²/s² at 5° to 2.57 at 25° and
  1.57 at 55°, as the slab changes with the angle. The reader's :math:`\partial M_\beta/\partial\beta` leaves that out: at
  10° it is 1.8 times the change of the runs' own moment. A model that lets a table turn in a given wind needs
  :math:`\overline{|U|u_n}` at each angle, or the slope of ``cm_ref`` in ``moment_results.csv`` (on the inflow's speed).
- **Force direction.** :math:`C_X` at small angles is mostly the stress and the momentum flux on the cells' faces: the
  pressure on the closed faces is 28 % of :math:`F_x` at 5° and 59 % at 25°.
- **Interior rows.** :math:`\overline{|U|u_n}` in the slab is 2 to 10 times smaller than at the first row (1.2 times for
  the flat table) and the moment 0.2 to 0.5 times the first row's to 25°. The coefficients are larger because they are
  taken on that weak wind. At positive angles the interior moment is 0.09 and 0.06 of the first row's at 30° and 35°,
  changes sign before 45° and is −0.3 of it at 55°. At 45° rows 5 to 8 do not agree (:math:`C_M` −0.41, −0.22, −0.09 and
  0.06).
- **Wind speed.** At 25°, :math:`u_*` = 0.15 and 0.4 m/s give the coefficients of 0.3 m/s within 0.1 % in both
  row classes: the table does not depend on the speed in a neutral run.
- **Oblique wind.** At 25° with the inflow 30° and 60° off the rows' normal, the first row's :math:`C_M` is 0.75 and
  0.36 times the head-on value and the interior rows' 0.47 and 0.18 times it: :math:`\overline{|U|u_n}` keeps the speed
  along the rows. The first row's loads divided by the squared cosine of the inflow's angle are 1.01 (moment), 1.04
  (:math:`F_x`) and 1.01 (:math:`F_z`) of the head-on ones at 30°, and 1.03, 1.25 and 1.01 at 60°; the interior rows'
  are 1.02 to 1.07 at 30° and 1.12 to 1.58 at 60°.
- **Cell size.** The table is not independent of the cells. On cells half as long (0.125 m) the forces
  and :math:`\overline{|U|u_n}` change by 5 % or less at 25° and 10 % or less at −25°. The moment is 0.79 (first row) and
  0.73 (interior rows) times the table's at 25°, and 0.77 and 0.84 times it at −25°. The closed width
  is 1.75 m there instead of 2.0 m (the tilted chord spans 1.81 m). Scaled by the square of the width, the moments are
  1.03 and 0.95 times the table's at 25° and 1.01 and 1.10 times it at −25°, so the width accounts for most of the
  change except in the interior rows at −25°. These two runs stopped at 12000 iterations with the residual norm at 4.4e-6 and 3.0e-6 and
  the k residual at 8.0e-5 and 5.6e-5, still falling. The README of the case
  folder has the ratios for two coarser meshes too.

The script ``pv_moment.py`` of the case folder runs the cases, collects ``moment_results.csv`` (every row of every
case, with the coefficients on the inflow's speed at 10 m and the centre of pressure as well), writes the table and
checks that the table read back gives each run's moment and force.

.. _pv-torsion:

Torsion of the tables
---------------------

``tools/pv_torsion.py`` gives each table of a farm run one torsion equation. It reads the wind at every table
(:ref:`pv-table-wind`) and the moment table (:ref:`pv-moment-table`), and writes one line per table: the static twist,
the margin to static divergence, the damping with the wind's part, and the peak angle and moment under gusts. It is a
Python tool (numpy) run after the farm run: the solver has no new input, and the tables' motion does not act back on
the flow.

.. code-block:: bash

   python3 tools/pv_torsion.py wind.csv Tests/Canonical_RANS/PV_Moment_Table/moment_table.txt --out torsion.csv \
       --geometry 2 6 1.5 7.8 --azimuth 270 --angle 15 \
       --inertia 60 --stiffness 6000 --damping-ratio 0.05 --arm 0.25 --capacity 800 \
       --gust factor --sigma-ratio 1 --peak-factor 3

The numbers after ``--inertia`` are made up to show the call. They describe no product and no site.

**Equation.** For a table at the angle :math:`\theta`, positive when its low edge meets the wind,

.. math::

   I\,\ddot\theta + c\,\dot\theta + K\,(\theta - \theta_0) = M(\theta_\mathrm{eff}, U),\qquad
   c = 2\zeta\sqrt{K I},\qquad
   M(\theta, U) = \tfrac{1}{2}\rho\,U^2 c_h^2 L\,\frac{F(\theta)}{G(\theta_0)},

- :math:`I`, :math:`K`, :math:`\zeta`: the inertia about the axis (kg m²), the torsion stiffness (N m/rad) and the
  damping ratio of one table; :math:`\theta_0`: the commanded angle, at which the farm run was made;
- :math:`c_h`, :math:`L`: the chord and the length of a table; :math:`\rho`: the air's density;
- :math:`U = |\overline{|U|u_n}|^{1/2}`, from ``un2``. For ``un2`` < 0 the mirror image is taken;
- :math:`F`, :math:`G`: from the moment table, below.

**The moment's curve.** ``--moment-curve`` sets :math:`F`. :math:`C_M s` and :math:`G` are linear between the table's
angles, and their product is taken as linear on pieces of 0.1°:

.. math::

   F(\theta) = C_M(\theta)\,s(\theta)\,G(\theta),\qquad
   s = \left(\frac{c_h\cos\theta}{b(\theta)}\right)^2,\qquad
   G = \frac{\overline{|U|u_n}}{U_{10}^2},

with :math:`b` the width of the strip of cells the table closed in the run and :math:`U_{10}` the inflow's speed at 10 m
in that run (columns ``WIDTH`` and ``UN2_RATIO`` of the table's file).

.. list-table::
   :header-rows: 1
   :widths: 24 12 12 52

   * - ``--moment-curve``
     - :math:`s`
     - :math:`G`
     - Meaning
   * - ``own_width_turning`` (default)
     - as above
     - as above
     - The moment on the panel's own width, and the slab wind changing with the angle as in the runs
   * - ``own_width``
     - as above
     - 1
     - The slab wind stays as the farm run gives it
   * - ``turning``
     - 1
     - as above
     - The runs' own moments, with the fall at 25° to 30° that the cells cause
   * - ``stored``
     - 1
     - 1
     - The coefficients as ``tools/pv_moment_table.py`` returns them

At the commanded angle the first two give the same moment, and so do the last two. They differ in the slope. The
runs turn every row at once, so the change of :math:`G` holds the other rows' turning too: a table that twists alone
keeps more of its wind. The default therefore usually has the smaller slope and stays inside its limits to a higher
speed: at the whole angles from −54° to 54°, with six stiffnesses each, ``limit_factor`` (below) with ``own_width`` is
0.25 to 1.0 times that with the default, never above it.
**Run** ``own_width`` **as well where the margin matters, and use the lower of the two.** The largest slope of the
lines that meet at the angle, per metre of table and per m²/s² of ``un2`` (:math:`\rho` = 1.225 kg/m³, first row), is
the stiffness below which the table diverges:

.. list-table::
   :header-rows: 1
   :widths: 16 28 28 28

   * - Angle (°)
     - Moment (N m)
     - Slope, ``own_width_turning`` (N m/rad)
     - Slope, ``own_width`` (N m/rad)
   * - −45
     - −2.62
     - −1.3
     - 2.0
   * - −35
     - −2.27
     - 0.8
     - 2.1
   * - −25
     - −1.93
     - 1.1
     - 1.9
   * - −15
     - −1.35
     - 2.3
     - 5.6
   * - −5
     - −0.63
     - 1.6
     - 7.2
   * - 0
     - 0.00
     - 7.1
     - 7.2
   * - 5
     - 0.39
     - 1.9
     - 4.5
   * - 15
     - 1.00
     - 1.8
     - 4.5
   * - 25
     - 1.50
     - 2.2
     - 1.7
   * - 35
     - 1.78
     - 1.0
     - 1.8
   * - 45
     - 1.97
     - −1.0
     - 1.1

The slope of ``own_width`` is the smaller one between 20° and 25°, either sign, and for the interior rows above 41°.

**Motion.** The plate's own motion turns the wind it meets (quasi-steady theory). At the distance
:math:`r` from the axis towards the edge that meets the wind (``--arm`` times the chord) the plate moves with
:math:`r\dot\theta`, and to first order in :math:`r\dot\theta/U`

.. math::

   M(\theta_\mathrm{eff}, U) = M(\theta, U) - c_a\,\dot\theta,\qquad
   c_a = \frac{r}{U}\left(M'\cos\theta + 2M\sin\theta\right),

the first part from the angle and the second from the speed of the relative wind. :math:`M'` is the slope at a fixed
slab wind, whatever the curve: a table's motion does not move the other rows. The sign of :math:`c_a` follows that of
:math:`r`, and theory does not settle :math:`r` for a separated flow, so ``--arm`` has no default and the output gives
the damping for the same arm on the other side too. ``--arm 0`` leaves the wind's damping out.

**Static twist and margins.** The static angle is the first one the table meets as the wind rises from rest, solved
exactly on each line of the curve. A table without a moment at its commanded angle stays there up to the wind in which
the slope of its steeper side reaches :math:`K`; ``limit_factor`` ends there with ``jump``.

- ``stiffness_margin``: :math:`1 - M'_s/K` at the static angle, :math:`M'_s` the slope of the chosen curve; the
  steeper line where two meet. ``divergence_factor``: :math:`\sqrt{K/M'_s}`, the factor on the wind's speed at which that
  slope reaches :math:`K`; infinite where the moment does not rise.
- ``limit_factor``, ``limit``: the factor on the wind's speed up to which the static angle moves without a jump inside
  the table's angles, and what ends it: ``jump``, ``range`` (the last angle of the table or an excluded range) or
  ``none``. A moment that rises along its curve usually takes the table to ``range`` before the slope alone reaches
  :math:`K`.
- ``damping_ratio``: :math:`\zeta + c_a/(2\sqrt{K I})` at the static angle, the smaller value where two lines meet.
  Below 0 a small motion grows. ``damping_ratio_other_edge``: with :math:`-r`.

**Gusts.** ``--gust none`` is the default. The tool holds no gust constants: no source for them is given here, so each
one is required with the gust type that uses it and refused with the others.

- ``factor``: the peak wind is :math:`U + g\,\sigma_u`, :math:`\sigma_u = a\sqrt{k}`, with :math:`k` the slab's mean
  (``k_slab``), :math:`a` = ``--sigma-ratio`` and :math:`g` = ``--peak-factor``. The peak angle is the static one
  in that wind: the table's own swing is not in it.
- ``random``: :math:`U(t) = U + \sigma_u n(t)`, :math:`n` a series of variance 1 whose correlation falls as
  :math:`e^{-t/T}` (``--time-scale``), its own for each table (from ``--seed`` and the table's number). The equation is
  marched by a fourth-order Runge–Kutta method from the static angle at rest.

.. list-table::
   :header-rows: 1
   :widths: 26 16 58

   * - Input
     - Default
     - Range and meaning
   * - ``--geometry``
     - required
     - Chord, pitch, axis height, table length, > 0 (m); the first three within 1 % of the moment table's
   * - ``--azimuth``
     - required
     - ``pv.azimuth`` of the farm run, in [0, 360) degrees
   * - ``--angle``
     - required
     - The commanded angle (``pv.tracker_angle`` of the farm run), in (−90, 90) degrees and inside the moment table
   * - ``--inertia``, ``--stiffness``
     - required
     - Of one table, > 0 (kg m², N m/rad)
   * - ``--damping-ratio``
     - required
     - Of the structure, in [0, 1)
   * - ``--arm``
     - required
     - :math:`r` in chords, in [−0.5, 0.5]; positive towards the edge that meets the wind
   * - ``--capacity``
     - not checked
     - The moment the tube can carry, > 0 (N m)
   * - ``--air-density``
     - 1.225
     - > 0 (kg/m³)
   * - ``--moment-curve``
     - ``own_width_turning``
     - The four of the table above; all but ``stored`` need the columns ``WIDTH`` and ``UN2_RATIO``
   * - ``--first-tables``
     - ``auto``
     - The tables of the row class ``first``, the others being ``interior``. ``auto``: those with no table more than half a pitch
       upwind whose centre is less than a table's length to the side (tables that stand end to end do not shelter each other). ``none``, or a list such as ``1-40,81``
   * - ``--tables-file``
     - none
     - A CSV with the column ``table`` and any of ``row``, ``angle``, ``inertia``, ``stiffness``, ``damping_ratio``,
       ``capacity``: values of single tables, with the same ranges; an empty entry keeps the command line's
   * - ``--gust``
     - ``none``
     - ``none``, ``factor`` or ``random``
   * - ``--sigma-ratio``
     - none
     - ``factor`` and ``random``: :math:`\sigma_u/\sqrt{k}`, in (0, 2]
   * - ``--peak-factor``
     - none
     - ``factor``: in (0, 10]
   * - ``--time-scale``
     - none
     - ``random``: > 0 (s)
   * - ``--time-step``
     - none
     - ``random``: at most 1/5 of the time scale and, for each table between the angles and in the winds it meets,
       1/20 of its period and one over its rate of damping, both with the wind's part (s). Checked again after the run,
       which is refused with the step it needs
   * - ``--duration``
     - none
     - ``random``: at least the time scale, at most 2 000 000 time steps (s)
   * - ``--seed``
     - none
     - ``random``: a whole number ≥ 0

**Output.** One line per table, in the wind file's order: ``table``, ``x``, ``y``, ``row``, ``un2``; ``off_normal``,
the angle between the wind at the axis and the rows' normal (degrees); ``commanded_angle``, ``angle``, ``twist``
(degrees); ``moment``, :math:`K(\theta - \theta_0)` at the static angle (N m); the margins and damping ratios above;
``gust_factor``, the peak wind over the mean one (``factor`` only); ``peak_angle``, the angle farthest from the
commanded one (degrees); ``peak_moment``, the largest moment in the tube, :math:`K(\theta - \theta_0) + c\,\dot\theta`
(N m); ``utilisation``, its size over the capacity; ``status``. An entry without a value is empty. The status is ``ok``
or one or more of these, joined by ``+``:

- ``no_equilibrium``: no static angle inside the table's angles in the mean wind; ``gust_no_equilibrium``: none in the
  peak wind;
- ``past_jump``: ``limit_factor`` < 1 while a static angle exists: the mean wind is above a jump, and the angle is the
  one behind it; ``gust_past_jump``: the peak wind of ``--gust factor`` is above a jump that the mean wind is not;
- ``negative_damping``: ``damping_ratio`` < 0;
- ``left_range``: the marched angle left the moment table's angles, so there is no peak;
- ``over_capacity``: ``utilisation`` > 1.

The tool ends normally with any status; the log counts them, and warns about tables whose wind is more than 10° off the
rows' normal and about ``un2`` < 0. A farm of 1000 tables takes less than a second without a series and about 15 s with
300 s at steps of 0.01 s (on one core of a cloud machine).

.. _pv-patch:

Resolved tables that turn
-------------------------

``Tests/Canonical_RANS/PV_Torsion_Patch`` compares the static twist of ``tools/pv_torsion.py`` with resolved tables that turn.
Three rows of the moment table's trackers (chord 2 m, pitch 6 m, axis at 1.5 m, 0.25 m × 0.05 m cells) stand at 10° in a neutral
wind. The solver runs; each table is given the angle

.. math::

   \theta^{\,n+1} = \theta_0 + \frac{\rho\,M(\theta^{\,n})}{K},

with :math:`M` the moment about its axis, per unit density and positive towards a larger angle (minus the one in ``pv.force_file``), and
:math:`K` = 350 N m/rad (made up); the solver runs again with the new angles in ``pv.file``, until none would change by
more than 0.05° and the next angles close the same faces. Each run is steady and starts anew, so this is the tables'
position at rest, not their motion. ``pv_patch.py`` in that folder runs the loop. The solver has no new input.

The tool gets the wind of the first run only. The twist of the first row, in degrees:

.. list-table::
   :header-rows: 1
   :widths: 30 24 23 23

   * - Inflow :math:`u_*` (m/s)
     - Resolved
     - ``turning``
     - ``own_width_turning``
   * - 0.30
     - 3.80 from 10°, 4.47 from 20°
     - 4.24
     - 3.94
   * - 0.35
     - 6.21
     - 6.17
     - 5.58
   * - 0.40
     - none found (8.77 and 9.53 in turn)
     - 8.66
     - 7.62

- At 0.30 and 0.35 m/s the first row agrees within 12 %, inside the tolerances set before the runs (15 % for ``turning``, 25 %
  for the default).
- **On these cells the answer is not unique.** A table closes whole faces, so its load jumps at certain angles. At 0.30 m/s
  the first row's load rises at 14.42° and the loop ends on either side of it, 0.67° (18 % of the twist) apart, depending on
  where it starts. The runs at these two winds therefore do not tell the two curves apart.
- At 0.40 m/s no answer was found: the loop goes round between 18.77° and 19.53°. The first row's faces change at 18.97° and those
  of rows 2 and 3 at 13.01°. All eight combinations of the faces on either side of these angles were run, and none gives its
  own angles back (the case's README lists them). There ``turning`` lies 0.1° and the default 1.1° below the loop's range.
- The error of the cells themselves is not known here. At 25° cells half as long give a first-row moment 21 % smaller
  (:ref:`pv-moment-table`).
- For rows 2 and 3 the tool's twist is 27 to 81 % too large at 0.30 and 0.35 m/s. Most of this is there before any table
  has turned: their moments are 27 to 45 % too large with the coefficients of the class ``interior``, which come from rows 5 to 7.
- :math:`\overline{|U|u_n}` at the second row falls by about 40 % as the three rows turn. About half of that is in the tool's
  factor :math:`G` for the row's own twist. The tool needs the wind of a run at the **commanded** angle: with that of
  turned tables, the default and ``turning`` curves count the fall twice.
- In a neutral flow the loads go with :math:`u_*^2`: the three winds are three values of :math:`\rho u_*^2/K`, not a test of
  the wind speed by itself.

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

With ``pv.type = porous`` the stage's plotfile holds instead:

.. list-table::
   :header-rows: 1
   :widths: 20 80

   * - Field
     - Meaning
   * - ``pv_porous_area``
     - The panels' area per unit volume of the cell, :math:`\alpha` (1/m)
   * - ``pv_porous_theta``
     - The panel temperature of the cell's ground column (K); 0 outside the slab and with ``pv.theta_mode = none``

The log gives the slab's extent, the panel area the cells hold and the tables', and at the end of the run the force
on the array per unit density (m⁴/s²), its heat into the air (W), the range of panel temperatures and, when some
faces of the slab meet a wind angle outside the table's, their number.

Limits
------

- The moment table (:ref:`pv-moment-table`) holds for the array it was made from (chord, pitch, axis height), a
  neutral inflow normal to the rows on flat ground, and 0.25 m cells. At ±25° its moment is
  19 to 37 % larger than on 0.125 m cells, and its forces are within 10 %.
  The moment's size and the centre of pressure have not been compared with measurements at any angle.
- The strip of cells a table closes narrows in whole cells as it tilts. Between 25° and 30°, either sign, the moment
  table's slope has the wrong sign for that reason; between 45° and 55° its sign is not known.
- The moment table is of steady flow with all rows at one angle: no damping by a table's motion, no gusts, no row that
  turns alone. Its slope is at a fixed :math:`\overline{|U|u_n}`.
- The torsion tool (:ref:`pv-torsion`) is a quasi-steady model on that table and inherits its limits:

  - Quasi-steady theory does not hold vortex shedding, lock-in or the delay of the flow behind a fast motion, so a speed
    at which the damping vanishes is an estimate. Its sign depends on ``--arm``, which no measurement here sets.
  - A table is one rigid body with one angle: no bending, no stresses, no twist along a tube that several tables share.
  - A gust is a change of the speed along the mean wind, the same over the whole table. Up- and downward gusts are left
    out: a table at 0° has no moment and so no gust response here, though its margin to divergence is given.
  - The scaling to the panel's own width removes most of the first row's false fall at 25° to 30°. It does not repair
    the interior rows: from 25° up their :math:`C_M s` falls (negative damping for a positive arm), and with the default
    curve the load falls between 15° and 20° too, for reasons that include the cells, the rows' differences and the weak
    slab wind. Do not use the interior rows' margins or damping there.
  - Rows 2 to 4 take the class ``interior`` and the lee row too, unless ``--tables-file`` says otherwise.
  - The farm run and the moment table must be of the same array. The stored porous table (low edge at 0.8 m) and the stored
    moment table (axis at 1.5 m) are not: a farm of porous rows needs a porous table for its own geometry. The first two
    rows' ``un2`` of a porous run is 67 % and 49 % low (:ref:`pv-table-wind`), so their twist is too small.
  - Nothing here has been compared with measurements. The static twist of three rows has been compared with resolved
    tables (:ref:`pv-patch`) on 0.25 m cells: where the loop settles the first row agrees within 12 %, with two answers 18 %
    apart at one wind; rows 2 and 3 are 27 to 81 % too large. The damping, the gusts and the margins have not been compared.
- An interior load is as good as the slab wind it is multiplied by matches the runs': the interior force changes little
  with the angle while the slab wind falls.
- A table 7.8 m long blocks all 8 m of the periodic span; the coefficients divide by 7.8 m and are 2.6 % high per metre
  of table.
- The moment table's coefficients on :math:`\overline{|U|u_n}` do not carry to an oblique wind: at 30° off the
  normal the first row's moment is 0.75 of what the table gives, at 60° 0.36. The first row's loads follow the squared
  cosine within 4 % at 30°, and at 60° within 3 % (moment, :math:`F_z`) and 25 % (:math:`F_x`); the interior rows' within
  7 % at 30° and 58 % at 60°. The mirror image is for a reversed wind, not for a slab wind that is negative in a wake.
- The moment table's row classes are the first row and the mean of rows 5 to 7. Rows 2 to 4 belong to neither, and
  their :math:`C_M` is not bounded by the two (at −55° row 3 has −3.61, the first row −0.65, the interior rows −2.66;
  every row is in ``moment_results.csv``). The last row's :math:`C_M` is 0.7 to 0.8 of the interior rows' at negative
  angles and 1.0 to 1.4 times it from 5° to 35°.
- The porous array's coefficients hold for the array they were made from (the table's geometry line is checked)
  and were made at one inflow on flat ground with 1 m cells; their dependence on the inflow, the stability and the
  slope is not in the table. ``Tests/Canonical_RANS/PV_Array_Sweep`` reports how the resolved coefficients move
  with those parameters.
- The porous slab uses the interior rows' coefficients from its first row on: the wind in the slab is 36 % low at
  the first row and 14 % low at the second in the ten-row comparison, and within 6 % from the third.
- The porous slab carries the rows' mean wind, not the flow around each table, and adds no turbulence. The mean
  wind below the slab agrees with the resolved run's within 1 %, but the ground's :math:`u_*^2` is 30 % to 71 %
  lower, because the recirculation under each resolved table is absent. A ground flux that depends on
  :math:`u_*` is underestimated under a porous array; prescribed fluxes are not affected.
- The table's angle is that of the slab's mean wind, while the solver reads the table at each face's own angle.
  Summed over a resolved run's slab with the local angles, the normal force is 1.00 times the table's head-on and
  1.08 to 1.10 times it at inflows 30° and 15° off the normal, where the angle varies by 8° to 14° within the slab.
- Between the head-on wind and the next angle of the sweep's table (74.5°) there is no resolved case: at 60.6° (the
  inflow 15° off) the interpolation in :math:`\cos\varphi` gives a :math:`K_n` 8.5 % below the resolved run's
  (21 % below with an interpolation linear in the angle).
- The porous array's lift is 13 % to 25 % larger in magnitude than the resolved tables' in the comparison.
- The porous slab is no source or sink of :math:`k` and exchanges no vapour with the air (the ground's vapour flux
  under it uses the tables' shadow).
- A porous slab must stay one cell from a side of the domain that is not periodic.
- With the porous type the tables' own shadow is used for the ground, but the loads are not per table
  (``pv.force_file``): the log gives the array's force, heat and the range of panel temperatures. The wind at each
  table is available (``pv.table_wind_file``, :ref:`pv-table-wind`).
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
