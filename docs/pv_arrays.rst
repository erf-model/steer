PV arrays
=========

Rows of solar (PV) panels change the wind and the exchange of heat and moisture under and between them. STEER
represents each panel table as a thin tilted plate on the terrain-following mesh, thinner than a cell. This page
describes the geometry (``pv.*`` inputs, :ref:`inputs <inputs-pv>`).

**Status.** Geometry only. The panels are built on the mesh and written to the plotfile; they do not act on the flow
yet, so a deck with ``pv.type = panels`` is refused with ``steady.stage``. The run refuses immersed and hybrid
terrain (``terrain.representation``), ``mesh.hierarchy_levels`` above 1 and ``nest.names``.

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

These faces will carry the no-penetration condition of the panels. A partly blocked face would let the open part of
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
it. These are the data a wall law on the panels needs.

Output
------

The plotfile of a run without ``steady.stage`` holds:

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
