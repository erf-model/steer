STEER
=====

**STEER** (Steady Terrain-following and Embedded RANS) computes the steady wind over complex terrain, with forests,
buildings and solar arrays where they matter. It solves the Reynolds-averaged Navier–Stokes (RANS) equations directly
for the steady state, so a wind field takes seconds to minutes of computing, without stepping through hours of simulated time. It is built on
`AMReX <https://github.com/AMReX-Codes/amrex>`__ and one code base builds for CPUs and GPUs.

.. grid:: 1 2 2 2
   :gutter: 3

   .. grid-item-card:: Getting started
      :link: getting_started
      :link-type: doc

      Clone, build, run a first case and look at the wind.

   .. grid-item-card:: Walkthroughs
      :link: walkthroughs/index
      :link-type: doc

      One worked example for each capability, with commands that run as written.

   .. grid-item-card:: Set up your own case
      :link: case_setup
      :link-type: doc

      One short YAML file writes and checks the whole case; a window does it from a place and a wind.

   .. grid-item-card:: Limitations
      :link: limitations
      :link-type: doc

      What STEER does not do, and which options do not go together.

.. rubric:: Walkthroughs

.. grid:: 1 2 3 3
   :gutter: 2

   .. grid-item-card:: Complex terrain
      :link: walkthroughs/terrain
      :link-type: doc

      From a latitude and longitude to the wind over a real hill.

   .. grid-item-card:: Solar panels
      :link: walkthroughs/solar
      :link-type: doc

      Wind loads, panel temperature, and a whole array as a porous slab.

   .. grid-item-card:: HRRR and other weather models
      :link: walkthroughs/weather_model
      :link-type: doc

      A fine patch driven by a larger model's wind.

   .. grid-item-card:: Forests
      :link: walkthroughs/forest
      :link-type: doc

      A stand of trees on a ridge, compared with the bare ridge.

   .. grid-item-card:: Buildings
      :link: walkthroughs/buildings
      :link-type: doc

      A block on a slope and the force on it.

   .. grid-item-card:: Nests
      :link: walkthroughs/nests
      :link-type: doc

      A finer mesh where you need it, in the same run.

   .. grid-item-card:: Wind library and GIS files
      :link: walkthroughs/library
      :link-type: doc

      Run a few directions once, then ask for any wind.

   .. grid-item-card:: Stable air and inversions
      :link: walkthroughs/stability
      :link-type: doc

      An inversion above a hill, and a cooling night in a column.

   .. grid-item-card:: Unsteady flow
      :link: walkthroughs/unsteady
      :link-type: doc

      Follow the flow in time when it has no steady state.

   .. grid-item-card:: Immersed terrain
      :link: walkthroughs/immersed
      :link-type: doc

      Terrain cut out of a flatter mesh instead of bending it.

.. rubric:: Look something up

- Every input, with its default and range: :doc:`inputs`. Every key of the YAML file: :doc:`case_setup`.
- Short recipes (restart, boundary faces, faster convergence): :doc:`howto`.
- The equations: :doc:`governing_equations` and :doc:`turbulence_model`. The solver: :doc:`solution_algorithm`.
- Accuracy and speed: :doc:`results` and :doc:`scaling`.

STEER reuses parts of `ERF <https://github.com/erf-model/ERF>`__ (the Axell–Liungman k–L closure, the stretched
terrain-following mesh, the terrain Poisson solver and the Monin–Obukhov surface layer). Its first guess is a
mass-consistent wind in the style of WindNinja, which follows
`FastWindTerrain <https://github.com/hgopalan/FastWindTerrain>`__. STEER was called ablsteady and then GUST before
December 2026 (:doc:`development`).

.. only:: html

   This documentation is also available as a single PDF: `steer.pdf <steer.pdf>`__.

.. toctree::
   :hidden:
   :maxdepth: 2
   :caption: Start here

   getting_started
   walkthroughs/index
   limitations

.. toctree::
   :hidden:
   :maxdepth: 1
   :caption: First steps, by hand

   tutorial_column
   tutorial_flat_abl
   tutorial_hill

.. toctree::
   :hidden:
   :maxdepth: 1
   :caption: Guides and reference

   building
   packaging
   running
   case_setup
   howto
   inputs
   output
   plotting

.. toctree::
   :hidden:
   :maxdepth: 1
   :caption: Mathematical model

   governing_equations
   turbulence_model
   terrain_coordinates
   boundary_conditions
   canopy
   buildings
   pv_arrays
   vapour
   mast_relaxation
   immersed_terrain

.. toctree::
   :hidden:
   :maxdepth: 1
   :caption: Numerical method

   discretization
   solution_algorithm
   initial_conditions
   grid_hierarchy

.. toctree::
   :hidden:
   :maxdepth: 1
   :caption: Verification and validation

   test_cases
   results
   scaling
   references
   bibliography

.. toctree::
   :hidden:
   :maxdepth: 1
   :caption: Development

   testing
   ci
   extraction
   development
