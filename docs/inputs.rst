Input reference
===============

This page lists every input of STEER. The first table is a quick reference; the sections after it give the
allowed range and meaning of each input, grouped by namespace.

The same keys, with their defaults and the text of the detailed tables, are in ``Tests/inputs_reference``: a
commented file to copy lines from into a deck. It is generated from this page (``tools/input_reference.py
--write``); the CTest ``input_reference_current`` fails when the two differ, or when this page and the keys read in
``Source/`` disagree.

Input file format
-----------------

An input file has one input per line, ``namespace.key = value``. Lists are separated by spaces, and ``#`` starts a
comment:

.. code-block:: text

   mesh.n_cell  = 64 64 32     # cells in x, y, z
   bc.zlo       = surface_layer

Inputs can also be given on the command line after the input file (:doc:`running`).

The run stops before doing any work, naming the input, when:

- a key is misspelled or not used by this version;
- a key's namespace is unknown (the AMReX namespaces ``amrex``, ``fab``, ``fabarray``, ``vismf``, ``tiny_profiler``,
  ``DistributionMapping``, ``device`` and ``hypre`` are allowed);
- a key is given twice, or a single-value key is given several values;
- a value is outside its range;
- a key has no effect with the other inputs (for example ``terrain.hill_height`` with ``terrain.type = flat``).

All errors are reported together.

Quick reference
---------------

.. list-table::
   :header-rows: 1
   :widths: 34 20 46

   * - Input
     - Default
     - Description
   * - **Mesh** (`mesh`_)
     -
     -
   * - ``mesh.n_cell``
     - required
     - Number of cells in x, y, z
   * - ``mesh.prob_lo``
     - ``0 0 0``
     - Low corner of the domain (m)
   * - ``mesh.prob_hi``
     - required
     - High corner of the domain (m)
   * - ``mesh.is_periodic``
     - ``0 0 0``
     - Periodic directions
   * - ``mesh.max_grid_size``
     - ``64``
     - Largest box size in x and y
   * - ``mesh.dz0``
     - ``0``
     - First layer thickness of a stretched grid (m)
   * - ``mesh.stretch_ratio``
     - none
     - Fixed ratio between successive layers
   * - ``mesh.zlevels_file``
     - none
     - File with the vertical levels
   * - ``mesh.hierarchy_levels``
     - ``1``
     - Number of grid-hierarchy levels
   * - ``mesh.hierarchy_ratio``
     - ``2``
     - Coarsening between hierarchy levels (2 or 4)
   * - **Terrain** (`terrain`_)
     -
     -
   * - ``terrain.type``
     - ``flat``
     - Terrain source
   * - ``terrain.file``
     - none
     - Terrain file
   * - ``terrain.smoothing``
     - ``1``
     - Terrain-following mapping (0 BTF, 1 STF, 2 Sullivan)
   * - ``terrain.gamma_m``
     - ``0.5``
     - Smallest layer thickness under STF, relative to flat
   * - ``terrain.nest_blend_width``
     - ``0``
     - Width (m) over which a patch's ground blends to the parent's at ``nest`` faces
   * - ``terrain.hill_height``
     - required for ``agnesi``
     - Hill height (m)
   * - ``terrain.hill_half_width``
     - required for ``agnesi``
     - Hill half-width (m)
   * - ``terrain.hill_shape``
     - ``ridge_x``
     - Ridge or round hill
   * - ``terrain.idw_neighbors``
     - ``6``
     - Points used per height for ``xyz`` terrain
   * - ``terrain.idw_power``
     - ``2``
     - Inverse-distance weight exponent
   * - ``terrain.hierarchy_passes``
     - ``1``
     - Terrain smoothing on coarse hierarchy levels
   * - ``terrain.representation``
     - ``body_fitted``
     - The mesh follows the ground, the ground is immersed in a flat mesh, or in a mesh that follows its lower envelope
   * - ``terrain.flat_height``
     - required for ``immersed_forcing``; ``hybrid``: the first layer's thickness
     - Height of the immersed terrain's zero level above the mesh's lower face (m)
   * - ``terrain.hybrid_half_width``
     - two cells (2 max(dx, dy))
     - Half-width of the square of the hybrid mesh's lower envelope (m)
   * - ``terrain.small_volfrac``
     - ``0.005``; ``0.1`` with ``hybrid``
     - Solid fractions this close to 0 or 1 are rounded (immersed ground)
   * - ``terrain.lee_turn``
     - ``0`` (off)
     - Turns the flow down with the ground in the lee cut cells of an immersed ground (:math:`C_0`)
   * - ``terrain.lee_turn_ramp``
     - ``0.05``
     - Width of the ramp that brings the lee turn in where the ground turns from windward to lee (:math:`\epsilon`)
   * - **Initial conditions** (`init`_)
     -
     -
   * - ``init.first_guess``
     - ``none``
     - Initial profile: ``none``, ``profile``, ``column`` or ``nest``
   * - ``init.projection``
     - ``1``
     - Mass-consistent adjustment on or off
   * - ``init.alpha_h``, ``init.alpha_v``
     - ``1``, ``1``
     - Horizontal and vertical transmissivity
   * - ``init.z_agl_min``
     - ``0``
     - Lowest height at which the profile is evaluated (m)
   * - ``init.k_decay_height``
     - ``0``
     - Height above which the initial TKE decays (m)
   * - ``init.obrien``
     - ``0``
     - O'Brien vertical-velocity correction
   * - ``init.slope_wind_file``
     - none
     - Slope wind added to the first guess or a checkpoint
   * - ``init.column_tol``
     - ``1e-8``
     - Convergence tolerance of the single-column solve
   * - ``init.column_max_iterations``
     - ``5000``
     - Step limit of the single-column solve
   * - ``init.column_stability``, ``column_mol``, ``column_surface_theta``
     - ``mol``, ``0``, ``0``
     - The column's surface: Obukhov length (0: neutral, θ held), heat flux, surface θ or a cooled surface θ
   * - ``init.column_cooling_rate``
     - none
     - The cooled surface's rate of change of θ (K/h; ``surface_cooling``)
   * - ``init.column_finish``
     - ``none``
     - The time-marching column's end: as marched, or θ held and u, v, k steady
   * - ``init.column_stop_theta``
     - none
     - First-cell θ (K) at which the unstable held column's march ends, before ``init.column_time``
   * - ``init.column_target_u``, ``column_target_v``, ``column_target_height``
     - ``0``, ``0``, ``0``
     - Target wind of the column: the forcing is adjusted to reach it (0: off)
   * - ``init.column_rib_max``, ``column_rib_min``
     - ``4``, ``-4``
     - Bounds of the bulk Richardson number at the stratified column's surface
   * - ``init.column_time``, ``column_dt``
     - ``0``, ``1``
     - The time-marching column: end time and step (s; 0: the steady column)
   * - ``init.column_wall_k``
     - ``fixed``
     - The time-marching column's first-cell k: the wall value or solved
   * - ``init.column_z0``
     - none
     - The column's roughness when ``bc.surface_z0_file`` gives the 3-D run a map (m)
   * - ``init.column_low_latitude_cutoff``
     - ``5``
     - Below this absolute latitude (degrees) the column has no Coriolis term and is driven by its sponge
   * - ``init.column_velocity_sponge_height``, ``init.column_velocity_sponge_timescale``
     - none, ``60``
     - The column's velocity sponge: u, v relax to the geostrophic wind above the height (m, s)
   * - **Boundary conditions** (`bc`_)
     -
     -
   * - ``bc.xlo`` … ``bc.yhi``
     - ``periodic``
     - Side boundary types
   * - ``bc.zlo``
     - ``surface_layer``
     - Ground boundary type
   * - ``bc.zhi``
     - ``slip_wall``
     - Top boundary type
   * - ``bc.<face>_wall_velocity``
     - ``0 0 0``
     - Velocity of a no-slip wall (m/s)
   * - ``bc.inflow_profile``
     - ``log_law``
     - Inflow profile type (``column``: the run's own column)
   * - ``bc.inflow_ustar``, ``bc.inflow_z0``
     - 0.4 m/s, 0.1 m
     - Log-law friction velocity and roughness
   * - ``bc.inflow_speed``, ``bc.inflow_zref``, ``bc.inflow_alpha``
     - 10 m/s, 10 m, 0.14
     - Power-law speed, reference height and exponent
   * - ``bc.inflow_direction``
     - ``0``
     - Wind direction (degrees from the x axis)
   * - ``bc.inflow_file``
     - none
     - Tabulated inflow profile
   * - ``bc.inflow_tke_length``
     - ``closure``
     - Length of the inflow profile's equilibrium :math:`k` and :math:`\nu_t`
   * - ``bc.theta_profile_z``, ``bc.theta_profile``
     - ``0``, ``300``
     - Potential-temperature sounding (m, K)
   * - ``bc.theta_ref_height``
     - ``absolute``
     - Height at which the buoyancy reference :math:`\theta_\mathrm{ref}` reads the sounding
   * - ``bc.zhi_theta_grad``
     - ``0``
     - θ gradient through the top (K/m)
   * - ``bc.rayleigh_zdamp``, ``bc.rayleigh_dampcoef``
     - ``0``, ``0``
     - Rayleigh layer start height (m) and strength (1/s)
   * - ``bc.rayleigh_fields``
     - ``u v w theta tke``
     - Fields the Rayleigh layer damps
   * - ``bc.rayleigh_height``
     - ``absolute``
     - Height used by the Rayleigh layer
   * - ``bc.rayleigh_reference``
     - ``profile``
     - What the Rayleigh layer relaxes towards: the profile or, in a patch, the parent run
   * - ``bc.rayleigh_zi_file``
     - none
     - Map of the boundary-layer height (m): the parent's layer also starts at that height in each column
   * - ``bc.rayleigh_zi_factor``, ``bc.rayleigh_zi_depth``
     - ``1``, ``1``
     - The columns' layer starts at factor × z_i and is at full strength depth × z_i higher
   * - ``bc.rayleigh_parent_w``
     - ``parent``
     - ``zero``: the parent's layer relaxes w to 0, not to the parent's w
   * - ``bc.sponge_width``, ``bc.sponge_strength``
     - ``0``, ``0``
     - Side sponge width (m) and strength (1/s)
   * - ``bc.outflow_transport``
     - ``mirror``
     - Transport fluxes of the ghost cells outside outflow faces
   * - ``bc.mio_inflow_angle``
     - 6°
     - Where a ``mass_inflow_outflow`` face fixes the normal velocity
   * - ``bc.surface_z0``
     - 0.1 m
     - Ground roughness length
   * - ``bc.surface_z0_file``
     - none
     - Ground roughness map, ``x y z0`` points (instead of ``bc.surface_z0``)
   * - ``bc.surface_zref``
     - ``0``
     - Wall-model reference height (0: first cell centre)
   * - ``bc.surface_stability``
     - ``neutral``
     - ``neutral``, ``heat_flux``, ``obukhov_length`` or ``surface_temperature``
   * - ``bc.surface_heat_flux``
     - ``0``
     - Kinematic surface heat flux (K m/s)
   * - ``bc.surface_heat_flux_file``
     - none
     - Ground heat-flux map, ``x y q`` points (K m/s)
   * - ``bc.surface_inv_obukhov_length``
     - ``0``
     - :math:`1/L` of the ground (1/m), ``obukhov_length`` only
   * - ``bc.surface_inv_obukhov_length_file``
     - none
     - Map of :math:`1/L`, ``x y 1/L`` points (1/m)
   * - ``bc.surface_temperature``
     - none
     - Potential temperature of the ground (K), ``surface_temperature`` only
   * - ``bc.surface_temperature_file``
     - none
     - Map of the ground's potential temperature, ``x y theta_s`` points (K)
   * - ``bc.surface_wall_k``
     - ``dirichlet``
     - Wall treatment of the TKE
   * - ``bc.surface_denominator_floor``
     - ``log_law``
     - Floor of the MOST denominator
   * - ``bc.surface_stable_functions``
     - ``businger_dyer``
     - Stable-side MOST functions: ``businger_dyer`` or ``qnse``
   * - ``bc.surface_qnse_am``, ``_bm``, ``_ah``, ``_bh``
     - ``2.5``, ``0.2``, ``2.5``, ``0.2``
     - QNSE coefficients
   * - ``bc.surface_ustar_min``
     - ``0``
     - Lower limit on the wall model's :math:`u_*` (m/s)
   * - ``bc.surface_stable_limit``
     - ``none``
     - Bound on a downward heat flux: ``none`` or ``fold``
   * - ``bc.nest_parent``
     - none
     - Parent run's checkpoint for ``init.first_guess = nest`` and ``nest`` faces
   * - ``bc.nest_relax_width``, ``bc.nest_relax_factor``
     - ``0``, ``1``
     - Relaxation zone inside ``nest`` faces: width (cells) and rate factor
   * - ``bc.nest_ratio``
     - ``2``
     - Refinement of the parent in x and y: 2, 4, 8 or 16
   * - **Forest canopy** (`canopy`_)
     -
     -
   * - ``canopy.type``
     - ``none``
     - ``none``, ``patches`` (ERF's patch file) or ``map`` (point maps)
   * - ``canopy.file``
     - required for ``patches``
     - Patch file, ``type x y height diameter cd lai laimax`` per line
   * - ``canopy.height_file``, ``canopy.lai_file``
     - required for ``map``
     - Canopy height (m) and leaf area index, ``x y value`` points
   * - ``canopy.cd``, ``canopy.cd_file``
     - one required for ``map``
     - Drag coefficient: one value or ``x y value`` points
   * - ``canopy.profile``
     - ``uniform``
     - Leaf area density shape: ``uniform`` or ``lalic_mihailovic``
   * - ``canopy.laimax``
     - ``0.8``
     - Height of the largest leaf area density, as a fraction of the canopy height
   * - ``canopy.drag_diagonal``
     - ``derivative``
     - Implicit drag term on the momentum diagonal: ``derivative``, ``picard`` or ``none``
   * - ``canopy.tke``
     - ``on``
     - Canopy terms of the k–L closure: wake production, short-circuit sink, length cap
   * - ``canopy.beta_p``, ``canopy.beta_d``, ``canopy.length_alpha``
     - ``1``, ``4``, ``0.04``
     - Wake production fraction, short-circuit coefficient, length cap :math:`L \le \alpha/f`
   * - ``canopy.heat``
     - ``off``
     - Leaf heat exchange at a fixed leaf temperature: ``off`` or ``fixed``
   * - ``canopy.leaf_theta``
     - required for ``fixed``
     - Leaves' potential temperature (K)
   * - ``canopy.heat_frozen``
     - ``skip``
     - Leaf heat with ``simplec.theta = frozen``: ``skip`` or ``blend``
   * - ``canopy.transpiration``
     - ``off``
     - Leaf transpiration into :math:`q_v`: ``off`` or ``resistance``
   * - ``canopy.stomatal_conductance``
     - ``0.01``
     - Stomatal conductance (mol/(m² s))
   * - **Buildings** (`buildings`_)
     -
     -
   * - ``buildings.type``
     - ``none``
     - ``none`` or ``immersed_forcing``
   * - ``buildings.file``
     - required when on
     - Height map, heights above the local ground (m)
   * - ``buildings.format``
     - ``erf``
     - ``erf`` (ERF's text layout) or ``xyz`` (``x y height [zstart]`` lines)
   * - ``buildings.force_file``
     - none
     - CSV of the force on the buildings per unit density (m⁴/s²)
   * - ``buildings.small_volfrac``
     - ``0.005``
     - Solid fractions within this of 0 or 1 become 0 or 1; also the smallest face-fraction difference that makes a wall cell
   * - ``buildings.z0``
     - ``0.1``
     - Roughness of the wall law on buildings and, with ``buildings.wall_tke = on``, of the closure's length beside their walls (m)
   * - ``buildings.wall_form``
     - ``fraction_stress``
     - ``fraction_stress`` (form 7 wall law on every wall), ``roof_stress`` (on roofs and undersides alone) or ``drag`` (fixed rows alone)
   * - ``buildings.wall_speed``
     - ``open_faces`` with ``fraction_stress``, ``all_faces`` with ``roof_stress``
     - The wall law's speed in a cell from its faces that are not fixed rows (``open_faces``) or from every face (``all_faces``)
   * - ``buildings.wall_tke``
     - ``on`` with ``fraction_stress``, else ``off``
     - The closure sees the buildings: wall value of k, solid cells at the floor, distance to buildings in the length scale
   * - ``buildings.wall_k_bound``
     - ``none``
     - ``impinging``: the wall value of k is no lower than the k the flow carries onto the wall
   * - ``buildings.wall_k_speed``
     - ``law``
     - ``cell_mean``: the wall value of k in an edge or corner cell reads the cell's root-mean-square speed
   * - ``buildings.theta_mode``
     - ``ambient`` with ``fraction_stress``, else ``none``
     - How theta meets a building: no terms, or walls at the reference profile's or a given temperature
   * - ``buildings.theta_surface``
     - none
     - The walls' temperature with ``buildings.theta_mode = fixed`` (K)
   * - ``buildings.limiter_zone``
     - ``3``
     - Zone around each building where ``turb.realizability`` and the upwind blend fade out (building heights)
   * - **PV arrays** (`pv`_)
     -
     -
   * - ``pv.type``
     - ``none``
     - ``none``, ``panels`` (each table a thin plate) or ``porous`` (the array as a porous slab)
   * - ``pv.layout``
     - ``rows``
     - ``rows`` (rows from the inputs) or ``file`` (one table per line of ``pv.file``)
   * - ``pv.mount``
     - ``fixed``
     - ``fixed`` or ``tracker``
   * - ``pv.file``
     - required for ``file``
     - Tables: ``x y azimuth tilt length chord clearance``
   * - ``pv.rows``, ``pv.pitch``
     - required; ``pitch`` with ``rows`` > 1 or ``table_wind_file``
     - Number of rows and their spacing along the facing direction (m)
   * - ``pv.chord``, ``pv.table_length``
     - required
     - Each table's chord and length (m)
   * - ``pv.tables``, ``pv.table_gap``
     - ``1``, ``0``
     - Tables per row and the gap between them (m)
   * - ``pv.center``
     - required
     - Centre of the array, x y (m)
   * - ``pv.azimuth``
     - ``180``
     - Direction the panels face, clockwise from north (degrees)
   * - ``pv.tilt``, ``pv.clearance``
     - required for ``fixed``
     - Angle from the horizontal (degrees) and the low edge's height above the ground (m)
   * - ``pv.tracker_angle``, ``pv.axis_height``
     - required for ``tracker``
     - Rotation about the row axis (degrees) and the axis' height above the ground (m)
   * - ``pv.z0``
     - ``1.e-4``
     - The panels' roughness length in their wall law (m)
   * - ``pv.force_file``
     - none
     - CSV of each table's load per unit density (m⁴/s²) and moment (m⁵/s²)
   * - ``pv.table_wind_file``
     - none
     - CSV of the wind and :math:`k` at each table, resolved or porous
   * - ``pv.porous_table``
     - required for ``porous``
     - File of the porous slab's coefficients per wind angle
   * - ``pv.theta_mode``
     - ``none``
     - How the panels exchange heat with the air: ``none``, ``ambient``, ``fixed`` or ``energy_balance``
   * - ``pv.theta_panel``
     - required for ``fixed``
     - The panels' temperature (K)
   * - ``pv.poa_irradiance``, ``pv.absorptance``, ``pv.efficiency``, ``pv.emissivity``
     - required for ``energy_balance``
     - Irradiance on the front face (W/m²), and the panels' absorptance, electrical efficiency and emissivity
   * - ``pv.air_density``
     - ``1.225``
     - The air's density in the panels' heat (kg/m³)
   * - ``pv.sun_zenith``, ``pv.sun_azimuth``, ``pv.shaded_heat_flux``
     - none
     - The sun's position (degrees) and the shaded ground's heat flux (K m/s): the tables' shadow on the ground
   * - **Water vapour** (`vapour`_)
     -
     -
   * - ``vapour.type``
     - ``none``
     - ``none`` or ``passive``: :math:`q_v` as a passive scalar on the final flow
   * - ``vapour.inflow_qv``
     - ``0``
     - :math:`q_v` on the inflow faces (kg/kg)
   * - ``vapour.pressure``
     - ``101325``
     - The air's pressure in the saturation formulas (Pa)
   * - ``vapour.ground_flux``, ``vapour.shaded_ground_flux``
     - ``0``, none
     - The ground's vapour flux (kg/kg m/s), and that of ground shaded by PV tables
   * - ``vapour.ground_flux_file``
     - none
     - A point file ``x y E``: the ground's vapour flux as a map
   * - ``vapour.max_iterations``, ``vapour.tolerance``
     - ``2000``, ``1e-6``
     - The vapour solve's iteration limit and residual tolerance
   * - ``vapour.budget_file``
     - none
     - CSV of the vapour budget at the end of the run
   * - **Measured wind profiles** (`mast`_)
     -
     -
   * - ``mast.profile_files``
     - none
     - Files with the wind measured at a station: u and v relax towards it near the station
   * - ``mast.time_scale``
     - ``30``
     - Relaxation time at a station (s)
   * - ``mast.horizontal_radius``, ``mast.vertical_radius``
     - ``500``, ``25``
     - Reach around a station, and above and below its measured heights (m)
   * - **Named set-ups** (`abl`_)
     -
     -
   * - ``abl.drive``
     - none
     - What pushes the flow: a name that sets defaults and checks the deck
   * - ``abl.theta``
     - none
     - How θ is treated: a name that sets defaults and checks the deck
   * - **Forcing** (`forcing`_)
     -
     -
   * - ``forcing.gravity``
     - ``9.81``
     - Gravitational acceleration (m/s²)
   * - ``forcing.theta0``
     - ``300``
     - Boussinesq reference temperature (K)
   * - ``forcing.coriolis``
     - ``0``
     - Coriolis force on or off
   * - ``forcing.latitude``
     - ``0``
     - Latitude (degrees)
   * - ``forcing.rotation_period``
     - ``86400``
     - Earth's rotation period (s)
   * - ``forcing.coriolis_3d``
     - ``1``
     - Include the cos(latitude) Coriolis terms
   * - ``forcing.geostrophic``
     - ``0``
     - Geostrophic forcing on or off
   * - ``forcing.ug``, ``forcing.vg``
     - ``0``, ``0``
     - Geostrophic wind (m/s)
   * - ``forcing.pressure_gradient``
     - ``0 0 0``
     - Constant pressure-gradient force (m/s²)
   * - ``forcing.pressure_gradient_file``
     - (none)
     - File of a horizontal pressure-gradient force in every cell (m/s²)
   * - **Turbulence model** (`turb`_)
     -
     -
   * - ``turb.closure``
     - ``kl``
     - ``kl`` (the k-L closure) or ``none`` (laminar)
   * - ``turb.Cmu0``
     - ``0.5562``
     - Model constant :math:`C_{\mu 0}`
   * - ``turb.Cb``
     - ``0.35``
     - Model constant :math:`C_b`
   * - ``turb.Rt_crit``, ``turb.Rt_min``
     - ``-1``, ``-3``
     - Richardson-number smoothing limits
   * - ``turb.max_geom_lscale``
     - 100 m
     - Cap on the geometric length scale
   * - ``turb.tke_floor``
     - ``0``
     - Lower bound on k (0: machine epsilon)
   * - ``turb.sigma_k``
     - ``1``
     - TKE diffusion Schmidt number
   * - ``turb.nu_molecular``, ``turb.alpha_molecular``
     - ``0``, ``0``
     - Molecular viscosity and heat diffusivity (m²/s); ``nu_molecular`` > 0 with ``turb.closure = none``
   * - ``turb.kappa``
     - ``0.41``
     - von Kármán constant
   * - ``turb.nut_relax``
     - ``1``
     - Under-relaxation of :math:`\nu_t`
   * - ``turb.nut_relax_end``
     - ``0``
     - Relative residual below which ``turb.nut_relax`` stops (0: never; not part of the recommended setting)
   * - ``turb.frozen_switch``
     - ``1``
     - Freeze the k-floor decisions in the Newton stage
   * - ``turb.ri_gate``
     - ``0``
     - Stratification gate :math:`Ri_0` (0: off)
   * - ``turb.realizability``
     - ``0``
     - Eddy-viscosity cap :math:`\nu_t \le C_r k/S` (0: off; recommended 0.309 for the lee)
   * - ``turb.realizability_low``
     - ``0``
     - Lower constant of the cap where production far exceeds dissipation (0: off; not part of the recommended setting)
   * - ``turb.realizability_ramp_start``
     - ``1.5``
     - :math:`P/\varepsilon` where the constant starts to fall from ``turb.realizability``
   * - ``turb.realizability_ramp_end``
     - ``2.5``
     - :math:`P/\varepsilon` where the constant reaches ``turb.realizability_low``
   * - ``turb.long_tail_length``
     - ``0``
     - Long-tail stable mixing: asymptotic length :math:`\lambda` (m; 0: off)
   * - ``turb.long_tail_ri_onset``
     - ``0.01``
     - Richardson number over which the long-tail floor ramps in from 0 (0: no ramp)
   * - ``turb.convective``
     - ``none``; ``zi_balance`` with ``turb.convective_zi_file``
     - Mixing length of a convective layer of given depth, θ held: ``none``, ``zi_fraction`` or ``zi_balance``
   * - ``turb.convective_zi_file``
     - (none)
     - Map of the layer's depth :math:`z_i`: ``x y zi`` points (m)
   * - ``turb.convective_fraction``
     - ``0.18``
     - ``zi_fraction``: the length cap is this share of :math:`z_i`
   * - ``turb.convective_cmu``
     - ``0.88``
     - ``zi_balance``: the closure's :math:`c_\mu` in the convective layer
   * - ``turb.convective_c1``
     - ``0``
     - ``zi_balance``: :math:`c_1` of the velocity scale :math:`w_s^3 = c_1 w_*^3` (0: :math:`7\epsilon\kappa`)
   * - ``turb.face_mean``
     - ``arithmetic``; ``logarithmic`` with an immersed ground
     - Face average of the diffusivities
   * - ``turb.wall_distance``
     - ``terrain_height``
     - Wall-distance method
   * - ``turb.shear_stencil``
     - ``central``; ``log_law`` with an immersed ground
     - Vertical shear in the production of k (``log_law``: exact for a log profile)
   * - **Convection** (`convection`_)
     -
     -
   * - ``convection.limiter``
     - ``van_leer``
     - Slope limiter for momentum and θ
   * - ``convection.smooth_eps_velocity``, ``convection.smooth_eps_theta``
     - ``1e-5``, ``1e-5``
     - Smoothing constants of ``van_albada``
   * - ``convection.hybrid_sigma_max``, ``hybrid_height``, ``hybrid_relax``, ``hybrid_freeze``
     - ``0``, —, ``0.1``, ``1e-2``
     - Blend towards upwind near the ground where the :math:`\nu_t` cap is active (0: off)
   * - **Steady solver** (`steady`_)
     -
     -
   * - ``steady.stage``
     - ``none``
     - ``none`` (build and stop), ``simplec``, ``simplec_newton`` (SIMPLEC, then Newton), or ``unsteady`` (physical
       time steps, `unsteady`_)
   * - ``steady.max_iterations``
     - ``10000``
     - Iteration limit
   * - ``steady.residual_tol``
     - ``5e-5``
     - Scaled residual tolerance
   * - ``steady.residual_drop_orders``
     - ``4``
     - Required residual drop (orders of magnitude)
   * - ``steady.residual_ref_iterations``
     - ``5``
     - Iterations over which the reference residual is taken
   * - ``steady.confidence``, ``steady.confidence_height``
     - ``0``, ``0``
     - Confidence-percentage stop: share of converged cells (0: off), height limit of the others (0: anywhere)
   * - ``steady.monitor_rel_tol``, ``steady.monitor_window``
     - ``1e-3``, ``50``
     - Monitor tolerance and window
   * - ``steady.cfl0``, ``steady.cfl_max``
     - ``1``, ``8`` (``lusgs``) or ``10`` (``zjacobi``)
     - Initial and largest CFL number
   * - ``steady.ser_exponent``, ``steady.ser_max_growth``
     - ``1``, ``2``
     - CFL ramp exponent and largest growth per iteration
   * - ``steady.dtau_floor``
     - ``0.1``
     - Local step floor: a cell steps at most as the level's fastest cell does, 1/``dtau_floor`` times (0: off)
   * - ``steady.probes_file``
     - —
     - File of probe points ``x y h`` (h above the ground); one CSV row per iteration
   * - ``steady.plot_interval``
     - ``0``
     - A plotfile of the state every so many iterations, besides the last one (0: the last one only)
   * - ``steady.switch_window``, ``steady.switch_residual``, ``steady.switch_back_growth``
     - ``20``, ``1e-4``, ``10``
     - Stage-switching rules (``simplec_newton`` only)
   * - ``steady.switch_monitor_tol``, ``steady.newton_fallback_failures``
     - ``1e-2``, ``2``
     - Monitors settled before the switch to Newton; failed Newton steps before the fallback
   * - ``steady.newton_cfl_max``
     - ``128``
     - The Newton stage's CFL cap
   * - ``steady.sweep``
     - ``lusgs`` (CPU build), ``zjacobi`` (GPU build)
     - Line solver: ``zjacobi`` or ``lusgs``
   * - ``steady.zline_sweeps``
     - ``2``
     - Sweeps per iteration
   * - ``steady.line_ghosts``, ``steady.line_overlap``
     - ``lagged``, ``0``
     - LU-SGS coupling across box faces
   * - ``steady.line_order``
     - ``sequential``
     - LU-SGS visiting order
   * - ``steady.line_alternate``
     - ``0``
     - Alternate the LU-SGS sweep direction
   * - ``steady.sequencing``
     - ``0``
     - Grid sequencing, coarse to fine
   * - ``steady.sequencing_drop_orders``
     - ``2``
     - Residual drop for the loose stop of a coarse level
   * - ``steady.sequencing_monitor_tol``
     - ``0``
     - Optional monitor test of the loose stop (0: off)
   * - ``steady.sequencing_hold``
     - ``0``
     - Keep the reference hold on the seeded levels
   * - ``steady.sequencing_cfl_start``
     - ``cfl0``
     - CFL of a seeded level's first iteration
   * - ``steady.machine``, ``steady.nodes``
     - ``local``, ``1``
     - Machine and node count for the allocation accounting
   * - ``steady.newton_*``
     - see `steady`_
     - Newton–Krylov inputs (``simplec_newton`` only)
   * - ``steady.newton_preconditioner``
     - ``simplec``
     - Newton preconditioner: ``identity`` or ``simplec``
   * - **Unsteady runs** (`unsteady`_)
     -
     -
   * - ``unsteady.stop_time``
     - —
     - Physical time the run ends at (s); required with ``steady.stage = unsteady``
   * - ``unsteady.dt``, ``unsteady.cfl``
     - —, ``0``
     - Fixed physical step (s), or a target convective CFL for a global step
   * - ``unsteady.inner_drop_orders``, ``unsteady.max_inner``
     - ``3``, ``50``
     - Inner stop of each physical step: residual drop (orders) and iteration limit
   * - ``unsteady.average_start``
     - ``0``
     - Physical time the running averages and variances start at (s)
   * - ``unsteady.plot_interval``, ``unsteady.checkpoint_interval``
     - ``0``, ``0``
     - A plotfile, a checkpoint every so many physical steps (0: at the end only)
   * - ``unsteady.probes_file``
     - —
     - File of probe points ``x y h`` (h above the ground); one CSV row per step
   * - **SIMPLEC** (`simplec`_)
     -
     -
   * - ``simplec.pressure_reltol``
     - ``1e-3``
     - Tolerance of the pressure-correction solve
   * - ``simplec.alpha_p``
     - ``1``
     - Pressure under-relaxation
   * - ``simplec.rotation_relax``
     - ``0.3``
     - Point-implicit rotation step
   * - ``simplec.w_vnn_cap``
     - ``0``
     - Vertical-velocity cap (0: off)
   * - ``simplec.w_vnn_cap_slope_margin``
     - ``4``
     - The cap's safety margin on sloping ground (0: off)
   * - ``simplec.theta``
     - ``solve``
     - ``frozen``: θ prescribed (the inflow profile's, or a parent run's in a patch), buoyancy in the closure only;
       ``frozen_buoyant``: the same in a patch, with the buoyancy force of the held θ
   * - **Poisson solver** (`solver`_)
     -
     -
   * - ``solver.poisson_backend``
     - ``gmres_mlmg``
     - Poisson solver
   * - ``solver.poisson_reltol``, ``solver.poisson_abstol``
     - ``1e-10`` (``1e-5`` single), ``0``
     - Relative and absolute tolerance
   * - ``solver.poisson_max_iter``
     - ``200``
     - Iteration limit
   * - ``solver.poisson_restart``
     - ``50``
     - GMRES restart length
   * - ``solver.poisson_precond``
     - ``fft``
     - Preconditioner of ``gmres_fft``
   * - ``solver.poisson_verbose``
     - ``0``
     - Output level
   * - **Input/output** (`io`_)
     -
     -
   * - ``io.plot_file``, ``io.chk_file``
     - ``plt``, ``chk``
     - Plotfile and checkpoint prefixes
   * - ``io.write_plotfile``, ``io.write_checkpoint``
     - ``1``, ``1``
     - Write the plotfile and checkpoint
   * - ``io.turb_plot_file``
     - none
     - Prefix of the turbulence plotfile
   * - ``io.iteration_log``
     - ``table``
     - Layout of the per-iteration log
   * - ``io.column_guess_file``
     - ``column_guess.dat``
     - File of the converged column's table
   * - ``io.restart``
     - none
     - Checkpoint to restart from

``mesh``
--------

.. list-table::
   :header-rows: 1
   :widths: 24 12 64

   * - Input
     - Default
     - Range and meaning
   * - ``mesh.n_cell``
     - required
     - Three integers ≥ 1: cells in x, y and z.
   * - ``mesh.prob_lo``
     - ``0 0 0``
     - Three finite values: the low corner of the domain (m). The z value must be 0.
   * - ``mesh.prob_hi``
     - required
     - Three finite values, each greater than ``prob_lo``: the high corner of the domain (m).
   * - ``mesh.is_periodic``
     - ``0 0 0``
     - Three values, each 0 or 1. z must be 0.
   * - ``mesh.max_grid_size``
     - ``64``
     - One or two integers ≥ 1: the largest box size in x and y. Boxes are never split in z.
   * - ``mesh.dz0``
     - ``0``
     - Finite, ≥ 0 (m). First layer thickness of a stretched grid; 0 gives uniform layers. Without
       ``mesh.stretch_ratio`` it must not exceed ``prob_hi`` z / ``n_cell`` z (:doc:`terrain_coordinates`).
   * - ``mesh.stretch_ratio``
     - none
     - Finite, ≥ 1; needs ``mesh.dz0`` > 0. A fixed ratio between successive layers; the top is then where the
       layers end, and ``prob_hi`` z only sets the computational spacing.
   * - ``mesh.zlevels_file``
     - none
     - A file of ``n_cell`` z + 1 increasing heights starting at 0. Not together with ``mesh.dz0``.
   * - ``mesh.hierarchy_levels``
     - ``1``
     - Integer from 1 to 10: the levels :math:`L` of the grid hierarchy (:doc:`grid_hierarchy`). With
       :math:`L > 1`, ``n_cell`` and ``max_grid_size`` in x and y must be divisible by :math:`q^{L-1}`
       (:math:`q` = ``mesh.hierarchy_ratio``), and the coarsest level must be larger than 1 × 1 cells. The box layout of level 0 can then differ from :math:`L = 1`,
       which changes results in the last bits. The solver uses the coarse levels only with ``steady.sequencing =
       1``. May change across a restart.
   * - ``mesh.hierarchy_ratio``
     - ``2``
     - 2 or 4; only with ``mesh.hierarchy_levels`` > 1. The coarsening :math:`q` from one hierarchy level to the
       next in x and y: level :math:`l` has :math:`q^l` times fewer cells in x and y (:doc:`grid_hierarchy`).
       ``mesh.hierarchy_levels = 2`` with 4 gives two levels at refinement 4 4 1 instead of three at 2 2 1. May
       change across a restart.

``terrain``
-----------

.. list-table::
   :header-rows: 1
   :widths: 26 12 62

   * - Input
     - Default
     - Range and meaning
   * - ``terrain.type``
     - ``flat``
     - ``flat``, ``agnesi`` (analytic hill), ``xyz`` (point cloud) or ``erf_grid`` (ERF's terrain file)
       (:doc:`terrain_coordinates`).
   * - ``terrain.file``
     - required for ``xyz``, ``erf_grid``
     - The point file (``x y z`` per line) or ERF's structured terrain file.
   * - ``terrain.smoothing``
     - ``1``
     - 0 (BTF), 1 (STF) or 2 (Sullivan). 1 is refused with ``nest.names`` over terrain other than ``flat``.
   * - ``terrain.gamma_m``
     - ``0.5``
     - > 0 and < 1; STF only. Smallest layer thickness as a fraction of the flat layer.
   * - ``terrain.hill_height``
     - required for ``agnesi``
     - Finite, > 0 (m).
   * - ``terrain.hill_half_width``
     - required for ``agnesi``
     - Finite, > 0 (m). Distance from the crest at which the hill is half as high. The hill is centred on the
       domain; in a patch (``bc.nest_parent``) and a nest, on the parent's domain.
   * - ``terrain.hill_shape``
     - ``ridge_x``
     - ``ridge_x`` (a ridge along y, varying in x), ``ridge_y`` or ``round``; ``agnesi`` only.
   * - ``terrain.idw_neighbors``
     - ``6``
     - ≥ 1; ``xyz``, ``bc.surface_z0_file``, ``bc.surface_heat_flux_file``, ``bc.surface_inv_obukhov_length_file``, ``bc.surface_temperature_file``, ``bc.rayleigh_zi_file``,
       ``turb.convective_zi_file``, ``vapour.ground_flux_file`` or ``canopy.type = map`` only. Points used for each height (and each column's :math:`z_0`, :math:`q` or
       :math:`E` of the ground maps, and the canopy's maps).
   * - ``terrain.idw_power``
     - ``2``
     - Finite, > 0; ``xyz``, ``bc.surface_z0_file``, ``bc.surface_heat_flux_file``, ``bc.surface_inv_obukhov_length_file``, ``bc.surface_temperature_file``, ``bc.rayleigh_zi_file``,
       ``turb.convective_zi_file``, ``vapour.ground_flux_file`` or ``canopy.type = map`` only.
       Weight exponent :math:`p` in
       :math:`d^{-p}`.
   * - ``terrain.hierarchy_passes``
     - ``1``
     - Integer from 0 to 64; only with ``mesh.hierarchy_levels`` > 1. The ground of level :math:`l` is smoothed by
       this number times :math:`(q^l - 1)` passes (:math:`q` = ``mesh.hierarchy_ratio``) (:doc:`grid_hierarchy`).
   * - ``terrain.nest_blend_width``
     - ``0``
     - Finite, ≥ 0 (m), below half the patch's width across its ``nest`` faces; 0: off. Refused without a ``nest``
       face. The patch's ground becomes the parent's on the ``nest`` faces and its own from this distance inwards,
       with a smoothstep between (:doc:`boundary_conditions`).
   * - ``terrain.representation``
     - ``body_fitted``
     - ``body_fitted`` (the mesh follows the ground), ``immersed_forcing`` (the mesh is flat and the ground is an
       immersed surface with the form 7 wall law, :doc:`immersed_terrain`) or ``hybrid`` (the mesh follows a
       smoothed lower envelope of the ground and the ground is immersed in it, :doc:`immersed_terrain`, Hybrid
       mesh). ``hybrid`` has the refusals of ``immersed_forcing`` except ``terrain.smoothing`` and
       ``terrain.gamma_m``, which shape its mesh aloft as on a body-fitted mesh. ``immersed_forcing`` over
       terrain that is not flat prints a warning that recommends ``hybrid`` on a fresh start (not on a
       restart). ``immersed_forcing`` needs
       ``mesh.hierarchy_levels = 1``,
       ``bc.zlo = surface_layer``, ``bc.surface_stability = neutral``, ``bc.surface_wall_k = dirichlet``,
       and ``turb.closure = kl``; both sweeps (``steady.sweep``) apply. It refuses
       ``bc.surface_zref``, ``bc.surface_denominator_floor``, a non-uniform ``bc.theta_profile``,
       ``buildings.type``, ``canopy.heat = fixed``, nests, ``init.first_guess = column``, ``steady.probes_file``,
       ``steady.stage = simplec_newton`` and ``unsteady``, ``solver.poisson_backend = mlmg`` (in a stage), and
       ``terrain.smoothing``, ``terrain.gamma_m``, ``terrain.hierarchy_passes`` and ``terrain.nest_blend_width``
       when given. The refusals apply to a run with no stage too. May not change across a restart.
   * - ``terrain.flat_height``
     - required for ``immersed_forcing``; ``hybrid``: the first layer's thickness
     - Finite (m); ``immersed_forcing``: between the top of the mesh's first layer and the bottom of its top layer;
       ``hybrid``: ≥ 0 and at most the bottom of its top layer. ``immersed_forcing`` and ``hybrid`` only. The height of the terrain's zero level above the mesh's lower face
       (z = 0): the ground is ``terrain.flat_height`` plus the height ``terrain.type`` gives (the ground itself with
       ``flat``), and the whole ground must lie between the same two levels. Cells below it are solid. With
       ``hybrid`` the mesh's lower face follows the envelope, so the gap between it and the ground is at least
       ``terrain.flat_height``, and the ground must lie at or below the bottom of each column's top layer. With
       ``hybrid`` and 0 the lower face is the ground where the envelope meets the terrain, and the surface layer acts
       there (:doc:`immersed_terrain`, Hybrid mesh). With ``hybrid`` and the key not given, the thickness of the
       mesh's first layer (its first z-level). May not change across a restart.
   * - ``terrain.hybrid_half_width``
     - two cells (2 max(dx, dy))
     - Finite, ≥ 0 and at most the domain's larger lateral length (m); ``hybrid`` only (refused when given
       otherwise). The mesh's lower face is the running minimum of the terrain's height over a square of this
       half-width, then the running mean of that over the same square, never above the terrain. The square is
       ``floor(width / dx)`` nodes in x and ``floor(width / dy)`` in y, cut at faces that are not periodic. 0: the
       mesh follows the terrain itself, with the ground ``terrain.flat_height`` above its lower face. A larger
       width gives a smoother mesh and a larger gap (:doc:`immersed_terrain`, Hybrid mesh). Not given: twice the
       larger of dx and dy, counting only a direction with more than one cell (``tools/hybrid_width.py`` suggests a
       range for a terrain). May not change across a restart.
   * - ``terrain.small_volfrac``
     - ``0.005``; ``0.1`` with ``hybrid``
     - ≥ 1e-4 and < 0.5; ``immersed_forcing`` and ``hybrid`` only. A solid fraction below it becomes 0 and one within it of 1 becomes
       1, as with ``buildings.small_volfrac``, so it still decides which cells are solid. Unlike
       ``buildings.small_volfrac`` it is not a tolerance of the wall-cell test: every cell that is not solid and whose
       low z face is more blocked than its high one is a wall cell. May not change across a restart.
   * - ``terrain.lee_turn``
     - ``0`` (off)
     - 0 (off) or in (0, 0.25], finite; ``immersed_forcing`` and ``hybrid`` only (refused when given otherwise).
       :math:`C_0` of the lee turn: in a cut cell where the ground falls away along the wind, :math:`w` is relaxed
       towards the ground's slope times the wind of the first fully fluid cell above, at the rate
       :math:`C_0 n^2 |U_r| / \Delta z` (:doc:`immersed_terrain`, Lee turn). 0.25 is the value chosen there on a
       gentle ridge; steep terrain did not become steady with it. The bound is set there because 0.3 did not reach a
       steady state on 50 m cells. A value > 0 is refused with ``terrain.type = flat``, which has no lee. May change
       across a restart.
   * - ``terrain.lee_turn_ramp``
     - ``0.05``
     - In (0, 1], finite; refused when given with ``terrain.lee_turn = 0``. :math:`\epsilon` of the lee turn's
       weight :math:`f = \min(1, -w_t / (\epsilon |U_r|))`, which brings the term in from 0 where the ground turns
       from windward to lee, so the rate does not switch on and off between iterations. May change across a restart.

``init``
--------

See :doc:`initial_conditions`. The keys other than ``init.first_guess`` are refused with ``init.first_guess = none``.
A restart cannot be combined with ``init.*`` keys. The exception to both is ``init.slope_wind_file`` on a restart, with
``init.alpha_h``, ``init.alpha_v`` and ``init.projection``.

.. list-table::
   :header-rows: 1
   :widths: 30 14 56

   * - Input
     - Default
     - Range and meaning
   * - ``init.first_guess``
     - ``none``
     - ``none`` (fluid at rest), ``profile`` (the inflow profile by height above the ground) or ``column`` (the
       steady single-column profile; needs a horizontal forcing and ``steady.stage = simplec`` or ``simplec_newton``, and
       with a canopy flat terrain and a canopy that is the same in every column; see :doc:`initial_conditions` for
       the full list) or ``nest`` (a parent run's checkpoint, ``bc.nest_parent``, interpolated at r r 1, r = ``bc.nest_ratio``; not with
       ``steady.sequencing = 1``; see :doc:`initial_conditions`).
   * - ``init.projection``
     - ``1``
     - 0 or 1: the mass-consistent adjustment. With 0, ``init.alpha_h`` and ``init.alpha_v`` are refused.
   * - ``init.alpha_h``
     - ``1``
     - Finite, > 0. Horizontal transmissivity :math:`\alpha_h`.
   * - ``init.alpha_v``
     - ``1``
     - Finite, > 0. Vertical transmissivity :math:`\alpha_v`. Only :math:`\alpha_v/\alpha_h` matters. Ratios below
       0.1 need more than the default ``solver.poisson_max_iter``. With :math:`\alpha_v \ne \alpha_h` the
       adjustment uses the ``gmres_fft`` back end.
   * - ``init.z_agl_min``
     - ``0``
     - Finite, ≥ 0 (m). Lowest height above the ground at which the profile is evaluated. Not with ``nest``.
   * - ``init.k_decay_height``
     - ``0``
     - Finite, ≥ 0 (m). Height :math:`z_i` above which the initial :math:`k` decays; 0: no decay. Not with
       ``column`` or ``nest``.
   * - ``init.obrien``
     - ``0``
     - 0 or 1. The O'Brien correction of the vertical velocity before the adjustment. Not with ``nest``.
   * - ``init.slope_wind_file``
     - none
     - A file: a layer of slope wind, its depth (0 to 10000 m) and horizontal velocity (each component at most 50 m/s in
       size) in every column of the mesh, added to the first guess (``profile`` or ``column``) before the adjustment, or to the wind of
       ``io.restart``, which is then adjusted once more; :doc:`initial_conditions` has the format. On a restart ``init.alpha_h`` and
       ``init.alpha_v`` are read too, with the ``bc.*`` types of the faces and ``solver.*``. Needs ``steady.stage = none`` and
       ``init.projection = 1``. Not with ``init.first_guess = nest``, a nest face, an immersed ground, buildings, a canopy or PV
       panels, nor on a checkpoint that already holds a slope wind. A checkpoint that holds one is refused by a solve and as
       ``bc.nest_parent``.
   * - ``init.column_tol``
     - ``1e-8``
     - Finite, > 0; ``column`` only. Convergence tolerance of the single-column solve: the largest relative change
       of :math:`u, v, k` (and of θ where the column solves it) over a step. Raised to at least 100 machine epsilon
       (1.2e-5 single, 2.2e-14 double). With ``init.column_time`` > 0 only with ``init.column_finish = hold_theta``
       (the held finish's steady solve).
   * - ``init.column_max_iterations``
     - ``5000``
     - ≥ 1; ``column`` only. The run stops if a column has not converged after this many steps. The limit applies
       to each column solved: the surface search and the target wind solve several (the log gives the total). With
       ``init.column_time`` > 0 only with ``init.column_finish = hold_theta`` (each held finish).
   * - ``init.column_stability``
     - ``mol``
     - ``mol``, ``heat_flux``, ``surface_temperature`` or ``surface_cooling``; ``column`` only. How the column's
       surface sets θ (:ref:`stratified column <column-stability>`). ``heat_flux`` takes ``bc.surface_heat_flux`` and
       needs ``bc.surface_stability = heat_flux``. ``surface_cooling`` (``init.column_time`` > 0 only): the surface θ
       changes from ``init.column_surface_theta`` at ``init.column_cooling_rate``, or at the rate found for
       ``init.column_mol`` (:ref:`cooled surface <column-cooling>`); with ``bc.surface_stability = heat_flux`` the 3-D
       run takes the column's flux and needs ``init.column_finish = hold_theta``. Any non-neutral surface needs
       ``forcing.gravity`` > 0 and, in the steady column, a Rayleigh layer on θ (``bc.rayleigh_zdamp`` > 0, ``theta``
       in ``bc.rayleigh_fields``). ``mol`` with a non-zero ``init.column_mol`` and ``init.column_time`` > 0: the
       marched surface keeps that Obukhov length (:ref:`time-marching column <column-marching>`).
   * - ``init.column_mol``
     - ``0``
     - 0 (neutral: θ held at the sounding, the column before this input) or finite with \|L\| ≥ 1 (m); ``mol`` and
       ``surface_cooling`` only. The Obukhov length L (> 0 stable, < 0 unstable). With ``bc.surface_stability =
       heat_flux`` the 3-D run takes the column's flux (``bc.surface_heat_flux`` is then refused). With
       ``surface_cooling``: > 0, in place of ``init.column_cooling_rate`` (one of the two), with
       ``init.column_finish = hold_theta``: the cooling rate is found so that the held column ends at L within 2 %.
       With ``mol`` and ``init.column_time`` > 0 the marched surface keeps this L at every step (MOST for a given L,
       :ref:`time-marching column <column-marching>`); with ``init.column_finish = hold_theta`` also through the
       held finish, which a 3-D run with ``bc.surface_stability = heat_flux`` needs (it takes the held column's
       flux).
   * - ``init.column_surface_theta``
     - ``0``
     - Finite, ≥ 0; > 0 (K) and required with ``surface_temperature`` and ``surface_cooling``, and given only there:
       the surface potential temperature (``surface_cooling``: at t = 0).
   * - ``init.column_cooling_rate``
     - none
     - Finite, non-zero (K/h; negative cools); ``surface_cooling`` only, and required there unless
       ``init.column_mol`` is given (one of the two). The surface θ is ``init.column_surface_theta`` + rate t / 3600.
   * - ``init.column_target_u``, ``init.column_target_v``
     - ``0``, ``0``
     - Finite (m/s); ``column`` only. A target wind at ``init.column_target_height``: the geostrophic wind and the
       column's Rayleigh reference wind are turned and scaled by the ratio of the target to the column's wind there,
       the pressure gradient by that ratio times its magnitude, until they agree to 1e-4; the run then uses that
       forcing. Both 0: off (giving them as 0 is refused). Refused with what would hold the 3-D wind to the deck's
       inflow profile: a Rayleigh layer on u and v, a sponge or an inflow face (the sponge and the inflow face are
       accepted with ``bc.inflow_profile = column``, which makes them take the target column); and with a stratified column unless
       ``bc.surface_stability = heat_flux``. With ``init.column_time`` > 0 only with ``init.column_finish = hold_theta``
       and a surface the 3-D run shares (``surface_cooling`` or ``mol``, whose flux it takes, or ``heat_flux``): each
       adjustment marches again from t = 0.
   * - ``init.column_target_height``
     - ``0``
     - Finite, > 0 (m) with a target wind, and only then: its height above the ground, at most the top cell centre.
       Below the first cell centre the wind is MOST's profile; above, linear in :math:`\ln(z + z_0)` between centres.
   * - ``init.column_rib_max``
     - ``4``
     - Finite, > 0; a stratified column only. The upper bound of the bulk Richardson number of the column's surface
       solve (ERF's value). With Businger–Dyer's stable functions the bound used is min(``init.column_rib_max``, 0.19),
       below their 0.2 limit (:ref:`stratified column <column-stability>`). Refused with ``init.column_time`` > 0 and
       ``heat_flux`` or ``mol`` (no bulk Richardson number is solved).
   * - ``init.column_rib_min``
     - ``-4``
     - Finite, < 0; a stratified column only. The lower bound (ERF's value). Both bounds are refused with
       ``init.column_time`` > 0 and ``heat_flux`` or ``mol`` (the flux or L is given; no bulk Richardson number is
       solved).
   * - ``init.column_time``
     - ``0``
     - Finite, ≥ 0 (s); ``column`` only. 0: the steady column. > 0: the time-marching column
       (:ref:`time-marching column <column-marching>`), backward Euler steps of ``init.column_dt`` in physical time
       to this time; the table is the column at that time. Refused with ``init.column_tol``,
       ``init.column_max_iterations`` and a target wind unless ``init.column_finish = hold_theta``. Required by
       ``surface_cooling``.
   * - ``init.column_dt``
     - ``1``
     - Finite, > 0 (s); with ``init.column_time`` > 0 only. The step; the last step ends at ``init.column_time``.
       ``init.column_time / init.column_dt`` must be at most 1e7 steps.
   * - ``init.column_wall_k``
     - ``fixed``
     - ``fixed`` or ``solved``; with ``init.column_time`` > 0 only. ``fixed``: the first cell's k is the surface
       layer's wall value, as in the steady column and the 3-D run. ``solved``: the first cell's k is solved with
       the k equation of the other cells and no k flux through the ground (:ref:`time-marching column
       <column-marching>`).
   * - ``init.column_finish``
     - ``none``
     - ``none`` or ``hold_theta``; with ``init.column_time`` > 0 only. ``none``: the table is the column at
       ``init.column_time``. ``hold_theta``: then θ and the surface θ are held and u, v, k solved to steady state
       (:ref:`held finish <column-cooling>`); with ``mol`` (a non-zero ``init.column_mol``) and ``heat_flux`` the
       surface keeps its L or flux. Needs a non-neutral surface (refused with ``mol`` and ``init.column_mol = 0``)
       and ``init.column_wall_k = fixed``.
   * - ``init.column_stop_theta``
     - none
     - Finite, > 0 (K); ``column`` with ``init.column_time`` > 0 only. Needs ``init.column_stability = mol`` with
       ``init.column_mol`` < 0 and ``init.column_finish = hold_theta``. The march ends at the start of the first step
       whose first-cell θ is at or above this value; θ is then held there. ``init.column_time`` is the longest march:
       a first cell already at the value at t = 0, or still below it at ``init.column_time``, stops the run. With a
       target wind the stop is found by bisection on the march's length, each length with its own target solve (:ref:`stop at a
       first-cell θ <column-stop-theta>`).
   * - ``init.column_z0``
     - none
     - Finite, > 0 (m); ``column`` only. The roughness length of the column when ``bc.surface_z0_file`` gives the
       3-D run a roughness map: required then, since the column has one surface. Refused without
       ``bc.surface_z0_file`` (the column then takes ``bc.surface_z0``). The 3-D run keeps the map; the column only
       seeds the first guess (and, with ``init.column_target_u``/``_v``, the adjusted forcing). A value near the
       map's upstream roughness keeps the first guess close to the flow that arrives at the domain.
   * - ``init.column_low_latitude_cutoff``
     - ``5``
     - Finite, ≥ 0 and ≤ 30 (degrees); ``column`` only. When ``forcing.coriolis = 1`` and the
       absolute value of ``forcing.latitude`` is below it, the column has no Coriolis and no geostrophic term
       and is driven by its velocity sponge towards the geostrophic wind (:ref:`low-latitude column
       <column-low-latitude>`). Below it the column needs ``forcing.geostrophic = 1`` and
       ``init.column_velocity_sponge_height``; the run stops otherwise, naming both keys. 0: Coriolis in the column
       at every latitude (the behaviour before this key). Refused without ``forcing.coriolis = 1``. The 3-D run keeps
       Coriolis at the deck's latitude.
   * - ``init.column_velocity_sponge_height``
     - none
     - Finite, > 0 (m above the ground); ``column`` only; at or below the column's top cell centre (checked when
       the column is solved). At and above it the column's u and v relax to the geostrophic wind
       (``forcing.ug``, ``forcing.vg``, adjusted by a target wind) at 1/``init.column_velocity_sponge_timescale``.
       Needs ``forcing.geostrophic = 1``. The column only: the 3-D run is not damped by it.
   * - ``init.column_velocity_sponge_timescale``
     - ``60``
     - Finite, > 0 (s); ``column`` only, with ``init.column_velocity_sponge_height``. The sponge's relaxation time.

``bc``
------

See :doc:`boundary_conditions`. Read when ``init.first_guess`` is not ``none`` or with the SIMPLEC stage; refused
otherwise. A key that has no effect for the chosen boundary types is refused. The initial field uses the boundary
types, the inflow profile and the sounding; the other keys act in the SIMPLEC stage.

.. list-table::
   :header-rows: 1
   :widths: 26 12 62

   * - Input
     - Default
     - Range and meaning
   * - ``bc.xlo``, ``bc.xhi``, ``bc.ylo``, ``bc.yhi``
     - ``periodic``
     - ``periodic`` exactly when ``mesh.is_periodic`` is 1 in that direction; otherwise ``inflow``, ``outflow``,
       ``mass_inflow_outflow`` (inflow where the inflow profile enters, outflow where it leaves, point by point,
       :doc:`boundary_conditions`), ``slip_wall``, ``no_slip_wall`` or ``nest`` (the parent run's field on the face
       of a nested patch, :doc:`boundary_conditions`). ``mass_inflow_outflow`` needs the inflow profile's keys, as
       ``inflow`` does; it is refused with a nest face, with ``nest.names``, with ``vapour.type = passive``, and with
       ``solver.poisson_backend = mlmg`` unless ``bc.mio_inflow_angle = 90``. ``nest`` needs ``bc.nest_parent`` and ``init.first_guess = nest`` or
       ``io.restart``; it is refused with ``steady.sequencing = 1``, with a ``slip_wall`` or ``no_slip_wall`` lateral
       face, with buildings, and with an ``inflow`` face unless there is an ``outflow`` face too.
   * - ``bc.zlo``
     - ``surface_layer``
     - ``surface_layer``, ``slip_wall`` or ``no_slip_wall`` (``nest`` is for the lateral faces only).
   * - ``bc.zhi``
     - ``slip_wall``
     - ``slip_wall``, ``no_slip_wall`` or ``geostrophic`` (needs Coriolis with geostrophic forcing).
   * - ``bc.<face>_wall_velocity``
     - ``0 0 0``
     - Three finite values (m/s): the velocity of a ``no_slip_wall`` face (``<face>`` is ``xlo`` … ``zhi``). The
       normal component must be 0.
   * - ``bc.inflow_profile``
     - ``log_law``
     - ``log_law``, ``power_law``, ``file`` or ``column``. The inflow keys need an inflow face, a damping layer,
       ``init.first_guess = profile`` or ``column``, or a restart. ``column``: the inflow faces, the side sponge
       and the :math:`\theta` Rayleigh layer take the run's own converged column (``init.first_guess = column``), and the run keeps the forcing of
       its target wind (:ref:`the run's own column <inflow-column>`). It needs ``init.first_guess = column`` (or ``io.restart``: the
       checkpoint holds the column and its forcing) and an inflow face. Refused with ``bc.inflow_z0`` (the faces take
       the column's roughness: ``init.column_z0`` under a map, else ``bc.surface_z0``), ``bc.inflow_tke_length``
       (the column has :math:`k`), ``bc.inflow_direction``, ``bc.inflow_file``, the other analytic keys, a Rayleigh
       layer on ``u``, ``v`` or ``tke``, and ``nest.names``. Accepted with ``abl.drive = geostrophic_column`` and
       ``abl.theta = frozen``. A restart refuses a checkpoint written with another kind, and the other kinds refuse
       a checkpoint written with ``column``. On a restart, the record's forcing replaces the deck's when the column
       had a target wind; otherwise the deck's ``forcing.ug``, ``forcing.vg`` and ``forcing.pressure_gradient``
       must equal the record's. The restart deck must also keep ``forcing.coriolis``, ``forcing.latitude``,
       ``forcing.rotation_period`` and ``bc.surface_z0`` (or a ``bc.surface_z0_file`` when the column ran under a
       map); each difference aborts, naming the key. ``abl.drive = pressure_driven`` with a stratified
       :math:`\theta` is refused with ``column``: that drive needs a Rayleigh layer on ``u`` and ``v``.
   * - ``bc.inflow_ustar``
     - 0.4 m/s
     - Finite, > 0; ``log_law`` only.
   * - ``bc.inflow_z0``
     - 0.1 m
     - Finite, > 0. Roughness of the log law, and of the equilibrium :math:`k` of every profile type. Normally equal
       to ``bc.surface_z0``.
   * - ``bc.inflow_speed``, ``bc.inflow_zref``, ``bc.inflow_alpha``
     - 10 m/s, 10 m, 0.14
     - ``power_law`` only. Speed finite and ≥ 0; height and exponent finite and > 0.
   * - ``bc.inflow_direction``
     - ``0``
     - Finite (degrees). The direction the wind blows towards, counter-clockwise from the x axis. ``log_law`` and
       ``power_law`` only; refused with ``file``, whose profile gives u and v itself.
   * - ``bc.inflow_file``
     - none
     - Required with ``file``: rows of ``z u v theta [k]`` (4 or 5 columns, at least 2 rows), z increasing from
       0, θ > 0, k ≥ 0. ``#`` starts a comment. Every token must be a complete number with nothing attached (``300.0K``,
       ``1.0D+00`` or ``1,2`` stops the run with the file and line named); a UTF-8 byte-order mark is skipped. Read on the I/O rank and broadcast.
   * - ``bc.inflow_tke_length``
     - ``closure``
     - ``closure`` or ``unbounded``: the length :math:`l` of the equilibrium :math:`k` and :math:`\nu_t`
       (:doc:`boundary_conditions`). ``closure``: the turbulence model's :math:`\kappa(z + z_0)` capped by
       ``turb.max_geom_lscale``. ``unbounded``: :math:`\kappa(z + z_0)`, the form before this input (for the log law,
       :math:`k = u_*^2/C_{\mu 0}^2` at every height). Refused with a ``k`` column in ``bc.inflow_file`` (no effect).
       A checkpoint written before this input continues unchanged only with ``unbounded``: the inflow
       :math:`k` is not stored in the checkpoint.
   * - ``bc.theta_profile_z``, ``bc.theta_profile``
     - ``0``, ``300``
     - Lists of equal length: finite, strictly increasing heights (m) and θ > 0 (K). The reference sounding.
   * - ``bc.theta_ref_height``
     - ``absolute``
     - ``absolute`` or ``above_ground``: the height at which the buoyancy reference :math:`\theta_\mathrm{ref}` and
       the first guess's θ read ``bc.theta_profile`` (and the ``ambient`` walls of ``buildings.theta_mode`` and
       ``pv.theta_mode``). ``absolute`` is the cell's mesh height, the exact Boussinesq reference: a resting
       stratified atmosphere is in balance on any terrain (:doc:`governing_equations`). ``above_ground`` is each
       cell's height above its column's ground, as the inflow profile and frozen θ are measured. **It removes the
       restoring buoyancy over terrain**: air lifted by :math:`h` keeps its θ and meets a reference lifted with it,
       so the :math:`-N^2 h` that drives mountain waves, blocking, downslope winds and slope flows is gone, and a
       resting stratified atmosphere over a slope is driven. Use it only to test an inflow profile that is
       terrain-following by construction. Every box must span the z column. Refused as a key with no effect when
       ``bc.theta_profile`` is uniform.
   * - ``bc.zhi_theta_grad``
     - ``0``
     - Finite (K/m): θ gradient through a ``slip_wall`` or ``geostrophic`` top.
   * - ``bc.rayleigh_zdamp``
     - ``0`` (off)
     - In [0, top level): start height of the Rayleigh layer (m); > 0 needs ``bc.rayleigh_dampcoef`` > 0. The top
       level is ``mesh.prob_hi`` z, or where the layers end with ``mesh.stretch_ratio`` or ``mesh.zlevels_file``.
       With ``terrain.representation = immersed_forcing`` or ``hybrid`` and absolute heights the limit is the top level
       minus ``terrain.flat_height``, since heights are measured from the terrain's zero.
   * - ``bc.rayleigh_dampcoef``
     - ``0``
     - Finite, ≥ 0 (1/s); needs ``bc.rayleigh_zdamp`` > 0.
   * - ``bc.rayleigh_fields``
     - ``u v w theta tke``
     - One or more of ``u v w theta tke``; needs ``bc.rayleigh_zdamp`` > 0. With a ``nest`` face and no ``inflow``
       face only ``w`` and ``theta`` (u, v and k relax towards the ``bc.inflow_*`` profile, not the parent) unless
       ``bc.rayleigh_reference = parent``. The
       nests of ``nest.names`` damp ``w`` and ``theta`` only unless ``nest.damping = outer``, which keeps this list
       in the nests too.
   * - ``bc.rayleigh_height``
     - ``absolute``
     - ``absolute`` or ``above_ground``: the height used for the layer's coefficient and for θ's reference
       (:math:`u, v, k` always use the height above the ground). ``absolute`` is measured from the terrain's zero:
       on an immersed ground (``terrain.representation = immersed_forcing`` or ``hybrid``) that is
       ``terrain.flat_height`` above the mesh's lower face.
   * - ``bc.rayleigh_reference``
     - ``profile``
     - ``profile`` or ``parent``; needs ``bc.rayleigh_zdamp`` > 0. ``profile``: :math:`u, v` and :math:`k` relax
       towards the ``bc.inflow_*`` profile, :math:`\theta` towards the sounding and :math:`w` to 0. ``parent``: every
       field of ``bc.rayleigh_fields`` relaxes towards the parent run's field at the same point
       (``bc.nest_parent``; :math:`w` towards the parent's :math:`w`), so a patch keeps the parent's wind aloft
       (:ref:`the parent's wind held aloft <nest-rayleigh-parent>`). ``parent`` needs a ``nest`` face; with it :math:`u, v` and :math:`k` are
       allowed in ``bc.rayleigh_fields`` with a ``nest`` face and no ``inflow`` face. Not available to the nests of
       ``nest.names`` (the outer deck has no parent).
   * - ``bc.rayleigh_zi_file``
     - none
     - A file of ``x y zi`` points (m; ``#`` starts a comment), the boundary-layer height :math:`z_i` of the parent,
       interpolated to the columns as the roughness map is (``terrain.idw_neighbors``, ``terrain.idw_power``). Needs
       ``bc.rayleigh_reference = parent``. The layer then also starts at ``bc.rayleigh_zi_factor`` :math:`z_i` above
       the ground of each column and reaches ``bc.rayleigh_dampcoef`` at ``bc.rayleigh_zi_depth`` :math:`z_i`
       higher; the layer of ``bc.rayleigh_zdamp`` stays, and the rate is the larger of the two
       (:ref:`a base per column <nest-rayleigh-column>`). Every point's :math:`z_i` must be finite and in
       [1, 20000] m; the file needs at least ``terrain.idw_neighbors`` points. Refused with
       ``terrain.representation = immersed_forcing`` or ``hybrid`` (the height above the ground is measured from the
       mesh's lower face). The run prints the least and the largest :math:`z_i` on each level. Read again on a
       restart; not in the checkpoint, and a restart with another map is not refused.
   * - ``bc.rayleigh_zi_factor``
     - ``1``
     - Finite, > 0; needs ``bc.rayleigh_zi_file``. The base of a column's layer in units of its :math:`z_i`. Not in
       the checkpoint: a restart with another value is not refused.
   * - ``bc.rayleigh_zi_depth``
     - ``1``
     - Finite, > 0; needs ``bc.rayleigh_zi_file``. The height over which a column's layer grows from 0 to
       ``bc.rayleigh_dampcoef``, in units of its :math:`z_i`. Not in the checkpoint, as the factor.
   * - ``bc.rayleigh_parent_w``
     - ``parent``
     - ``parent`` or ``zero``; needs ``bc.rayleigh_reference = parent`` and ``w`` in ``bc.rayleigh_fields``.
       ``zero``: the layer relaxes :math:`w` towards 0 and the other fields towards the parent's. For a patch on
       finer terrain than the parent's: the parent's :math:`w` belongs to the parent's ground. The run prints a line
       when ``zero`` is set. Not in the checkpoint: a restart with the other value is not refused.
   * - ``bc.sponge_width``
     - ``0`` (off)
     - Finite, ≥ 0 (m); > 0 needs an inflow or outflow face and ``bc.sponge_strength`` > 0. Refused with a ``nest``
       face and no ``inflow`` face.
   * - ``bc.sponge_strength``
     - ``0``
     - Finite, ≥ 0 (1/s); needs ``bc.sponge_width`` > 0.
   * - ``bc.mio_inflow_angle``
     - ``6``
     - Degrees, in [0, 90]; needs a ``mass_inflow_outflow`` face. Where the inflow profile enters such a face at a
       steeper angle than this (its inward normal component above :math:`\sin` of the angle times its speed, at
       the face point's height above the ground) the normal velocity is fixed to the profile; at the other points
       it is free and :math:`p' = 0`. 0 fixes every point where the profile enters; 90 fixes none.
   * - ``bc.outflow_transport``
     - ``mirror``
     - ``mirror`` or ``from_velocity``; needs an ``outflow`` or ``mass_inflow_outflow`` face. ``mirror``: each ghost cell outside an outflow face
       has the transport fluxes of the cell inside it, mirrored through the face (the normal flux continued linearly
       through its face value), so it has that cell's divergence. ``from_velocity``: the fluxes are computed from the
       ghost cells' copied velocities and their own geometry, the only choice up to GUST v1.0.0. The velocity ghosts are
       the same either way (:doc:`boundary_conditions`). ``from_velocity`` is refused with ``terrain.representation = immersed_forcing``.
   * - ``bc.surface_z0``
     - 0.1 m
     - Finite, > 0. Roughness length of the wall model. The ``bc.surface_*`` keys need ``bc.zlo = surface_layer``.
   * - ``bc.surface_z0_file``
     - none (``bc.surface_z0``)
     - A file of ``x y z0`` points (``terrain.file``'s format), interpolated to the ground columns in
       :math:`\ln z_0` with ``terrain.idw_neighbors`` and ``terrain.idw_power``
       (:ref:`roughness map <roughness-map>`). Not with ``bc.surface_z0`` (both given aborts). With
       ``init.first_guess = column`` it needs ``init.column_z0``, the column's one roughness. Every value finite and > 0, at least ``terrain.idw_neighbors`` points, and
       the file readable, or the run aborts naming the key. ``bc.inflow_z0`` stays the inflow's roughness.
   * - ``bc.surface_zref``
     - ``0``
     - Finite. ≤ 0: each column's first cell centre. Otherwise a height between the first and last cell-centre
       heights of every column (m).
   * - ``bc.surface_stability``
     - ``neutral``
     - ``neutral``, ``heat_flux``, ``obukhov_length`` or ``surface_temperature``. ``heat_flux``: the ground's heat flux is given and
       :math:`u_*` and :math:`L` are solved together. ``obukhov_length``: :math:`1/L` is given
       (``bc.surface_inv_obukhov_length`` or its map), :math:`u_*` follows in closed form and the column's heat flux is
       :math:`-u_*^3\theta_0/(\kappa g L)` (:ref:`given Obukhov length <obukhov-length>`). ``obukhov_length`` is
       refused with ``forcing.gravity = 0``, with an immersed or hybrid ground, with ``pv.sun_zenith``, with ``bc.surface_stable_limit = fold``, with
       any ``abl.theta`` and with a stratified column first guess (``init.column_stability``).
       ``surface_temperature``: the ground's potential temperature is given (``bc.surface_temperature`` or its map);
       :math:`z/L` follows from the bulk Richardson number of the reference point and the column's heat flux is
       :math:`-u_*\theta_*` (:ref:`given ground temperature <surface-temperature>`). Refused in the same cases as
       ``obukhov_length``.
   * - ``bc.surface_heat_flux``
     - ``0``
     - Finite (K m/s); ``heat_flux`` only. With a heat-flux map (``bc.surface_heat_flux_file`` or the PV tables'
       shadow) it is the flux of the column first guess and of the inflow, and with the shadow the sunlit ground's.
   * - ``bc.surface_heat_flux_file``
     - none
     - ``heat_flux``, or ``obukhov_length`` or ``surface_temperature`` with ``turb.convective`` (the convective
       layer's flux; required then).
       A file of ``x y q`` points (K m/s), interpolated to the ground columns with
       ``terrain.idw_neighbors`` and ``terrain.idw_power`` (:ref:`heat-flux map <heat-flux-map>`). Every value finite
       with :math:`|q| \le 1` K m/s, at least ``terrain.idw_neighbors`` points, and the file readable, or the run
       aborts naming the key. Refused without ``steady.stage``, with nests, with ``pv.sun_zenith`` and with
       ``init.column_stability = mol`` and a non-zero ``init.column_mol``. Not checkpointed: a restart reads the file
       again.
   * - ``bc.surface_inv_obukhov_length``
     - ``0``
     - In [−1, 1] 1/m; ``obukhov_length`` only (a non-zero value with another ``bc.surface_stability`` stops the run).
       :math:`1/L` of every ground column: > 0 stable, < 0 unstable, 0 neutral. :math:`z/L` of the wall model is
       bounded at ±100. ``bc.surface_heat_flux`` is then refused (the flux follows from :math:`1/L` and :math:`u_*`).
       Not given together with ``bc.surface_inv_obukhov_length_file``; one of the two is required with
       ``obukhov_length``. Not stored in a checkpoint: a restart uses the deck's value.
   * - ``bc.surface_inv_obukhov_length_file``
     - none
     - ``obukhov_length`` only. A file of ``x y 1/L`` points (1/m), interpolated to the ground columns with
       ``terrain.idw_neighbors`` and ``terrain.idw_power`` as the heat-flux map is. Every value finite and in
       [−1, 1] 1/m, at least ``terrain.idw_neighbors`` points, and the file readable, or the run aborts naming the
       key. Refused without ``steady.stage`` and with nests. With ``turb.convective`` the convective layer still
       takes its flux from ``bc.surface_heat_flux_file``, which is then required (and refused without
       ``turb.convective``). Not checkpointed: a restart reads the file again.
   * - ``bc.surface_temperature``
     - none
     - In [150, 400] K; ``surface_temperature`` only (given with another ``bc.surface_stability`` it stops the run).
       The potential temperature :math:`\theta_s` of every ground column, in the same sense as the run's θ (virtual
       where θ is). The roughness of heat is that of momentum. ``bc.surface_heat_flux`` is then refused (the flux
       follows from :math:`\theta - \theta_s`). Not given together with ``bc.surface_temperature_file``; one of the
       two is required with ``surface_temperature``. Not stored in a checkpoint: a restart uses the deck's value.
   * - ``bc.surface_temperature_file``
     - none
     - ``surface_temperature`` only. A file of ``x y theta_s`` points (K), interpolated to the ground columns with
       ``terrain.idw_neighbors`` and ``terrain.idw_power`` as the heat-flux map is. Every value finite and in
       [150, 400] K, at least ``terrain.idw_neighbors`` points, and the file readable, or the run aborts naming the
       key. Refused without ``steady.stage`` and with nests. With ``turb.convective`` the convective layer still
       takes its flux from ``bc.surface_heat_flux_file``, which is then required (and refused without
       ``turb.convective``). Not checkpointed: a restart reads the file again.
   * - ``bc.surface_wall_k``
     - ``dirichlet``
     - ``dirichlet`` or ``source``.
   * - ``bc.surface_denominator_floor``
     - ``log_law``
     - ``log_law`` (:math:`m = \min(\ln((d + z_0)/z_0), 1)`) or ``one`` (:math:`m = 1`): the floor of the MOST
       denominator. They differ only where :math:`\ln((d + z_0)/z_0) < 1`.
   * - ``bc.surface_stable_functions``
     - ``businger_dyer``
     - ``businger_dyer`` or ``qnse``: the stable side (:math:`z/L > 0`) of :math:`\phi_m, \phi_h, \psi_m, \psi_h`
       (:ref:`stable functions <stable-functions>`), for the wall model and the column. ``qnse`` needs
       a ``bc.surface_stability`` other than ``neutral``, or a stratified column (``init.column_stability``),
       otherwise the run stops.
   * - ``bc.surface_qnse_am``, ``bc.surface_qnse_bm``
     - ``2.5``, ``0.2``
     - :math:`a_m, b_m` of :math:`\phi_m = (1 + a_m\zeta)/(1 + b_m\zeta)`: :math:`b_m > 0`, :math:`a_m \ge b_m`,
       finite; with ``bc.surface_stability = surface_temperature`` also :math:`a_m \le 2 a_h`. ``qnse`` only (otherwise the run stops).
   * - ``bc.surface_qnse_ah``, ``bc.surface_qnse_bh``
     - ``2.5``, ``0.2``
     - :math:`a_h, b_h` of :math:`\phi_h`, as :math:`a_m, b_m`. ``qnse`` only.
   * - ``bc.surface_ustar_min``
     - ``0``
     - 0 to 1 m/s; 0: no limit. A lower limit on the wall model's :math:`u_*`, applied after the solve, with any
       ``bc.surface_stability``; :math:`1/L`, the stress and the wall value of k use the limited :math:`u_*`. For a
       downward heat flux there is a largest flux a given wind carries (Businger-Dyer:
       :math:`\tfrac{4}{27}\,\theta_0\kappa^2U^3/(5\,g\,d\,\ln^2((d+z_0)/z_0))`); above it :math:`u_*` falls to its
       value at :math:`z/L = 100`, less than a hundredth of the neutral one, unless this limit holds it. WRF's MM5 surface
       layer uses 0.1 m/s over land and its revised scheme 0.001 m/s (Jiménez et al. 2012;
       :ref:`lower limit <ustar-floor>`). Not applied to the column guess or the inflow profile; refused with an
       immersed or hybrid ground (no effect).
   * - ``bc.surface_stable_limit``
     - ``none``
     - ``none`` or ``fold``; ``bc.surface_stability = heat_flux`` only (with ``neutral``, ``obukhov_length`` or
       ``surface_temperature`` the run stops: no effect).
       ``none``: :math:`z/L` of the wall model is bounded at 100. ``fold``: it is bounded at the fold, the
       :math:`z/L` of the largest downward flux the column's wind carries (:ref:`lower limit <ustar-floor>`); a
       column whose given flux is larger keeps the fold's :math:`u_*` (two thirds of the neutral one with
       Businger–Dyer) and the flux that wind carries, which the θ equation, the ghost cells and the turbulence
       plotfile's ``surface_heat_flux`` then use. Columns below the fold, and upward fluxes, are unchanged bit for
       bit. As ERF's prescribed-flux kernels. Not applied to the column guess or the inflow profile.
   * - ``bc.nest_parent``
     - none
     - A checkpoint directory of the parent run, written by this version (checkpoint format 2, which holds the
       z-levels); required with ``init.first_guess = nest`` or a ``nest`` face and refused without both (no effect). The patch must refine
       the parent by ``bc.nest_ratio`` in x and y and 1 in z, lie on the parent's cell faces (to :math:`10^{-4}` of a parent cell), keep 2 parent cells
       from every non-periodic face of the parent (it may reach a periodic face), span the full width of a direction in
       which it is periodic (``mesh.prob_lo`` and ``mesh.prob_hi`` equal to the parent's there), and have the parent's
       z-levels bit for bit (``mesh.n_cell`` z, ``mesh.prob_lo`` z, ``mesh.prob_hi`` z, ``mesh.dz0``,
       ``mesh.stretch_ratio``, ``mesh.zlevels_file``). Any other placement, a directory without a checkpoint ``Header`` or a
       format-1 checkpoint stops the run, naming this key (:doc:`initial_conditions`).
   * - ``bc.nest_relax_width``
     - ``0``
     - Integer ≥ 0 (cells), below half the patch's cells across its ``nest`` faces; 0: no zone. Refused without a
       ``nest`` face. The number of cells inside each ``nest`` face over which u, v, w, θ and k are relaxed towards
       the parent's field where the parent's flow enters. A robustness setting: it holds the patch to the parent's
       coarser solution over the zone (:doc:`boundary_conditions`).
   * - ``bc.nest_relax_factor``
     - ``1``
     - Finite, > 0. Multiplies the zone's rate; with 1 the rate at the face is the parent's inward velocity over the
       zone's width. About :math:`e^{-f/2}` of a difference from the parent passes the zone (61 % with 1, 0.7 % with
       10). Refused without ``bc.nest_relax_width`` > 0.
   * - ``bc.nest_ratio``
     - ``2``
     - 2, 4, 8 or 16 (any other value stops the run, naming this key). The patch's refinement of the parent in x and
       y: its ``mesh.n_cell`` x and y are this many times the parent cells it spans, so its cells are the parent's
       divided by it; z is not refined. Refused without ``bc.nest_parent`` (no effect). A larger ratio in one step
       and a chain of ratio-2 patches give close results (:doc:`boundary_conditions`).

The wall model and the inflow profile's equilibrium :math:`k` and :math:`\nu_t` use the turbulence model's
``turb.Cmu0`` and ``turb.kappa``, and the inflow profile its ``turb.max_geom_lscale``. Without the SIMPLEC stage
(``turb.*`` is then refused) they use the defaults, 0.5562, 0.41 and 100 m.

``canopy``
----------

See :doc:`canopy`. The canopy's drag field is built in every run (with or without ``steady.stage``) and written to the
plotfile as ``canopy_drag``; its drag acts on the momentum equations and, with ``canopy.tke``, on the k–L closure. A
key that has no effect with the chosen ``canopy.type``, ``canopy.profile`` or ``canopy.tke`` is refused. A restart
refuses a canopy geometry other than that of the run it continues (``canopy.type`` and the keys that build the drag
field); ``canopy.drag_diagonal``, the closure's canopy terms (``canopy.tke``, ``canopy.beta_p``,
``canopy.beta_d``, ``canopy.length_alpha``) and the leaf heat (``canopy.heat``, ``canopy.leaf_theta``; ``canopy.heat_frozen`` needs frozen θ, which does
not restart) and transpiration (``canopy.transpiration``, ``canopy.stomatal_conductance``) may change across a restart, as the ``turb.*`` inputs may (the closure's
inputs then change the answer, not only the path; a checkpoint of fully frozen closure decisions keeps
``canopy.length_alpha``, :doc:`canopy`).

.. list-table::
   :header-rows: 1
   :widths: 26 12 62

   * - Input
     - Default
     - Range and meaning
   * - ``canopy.type``
     - ``none``
     - ``none``, ``patches`` (round patches from ERF's forest file) or ``map`` (point maps of height, LAI and
       optionally :math:`C_d`, interpolated with ``terrain.idw_neighbors`` and ``terrain.idw_power``).
   * - ``canopy.file``
     - required for ``patches``
     - A readable file of patches, one per line, ``type x y height diameter cd lai laimax`` (ERF's
       ``erf.forest_file``); ``#`` starts a comment. type 1 or 2 (uniform or Lalic–Mihailovic), height and diameter
       finite and > 0 (m), cd and lai finite and ≥ 0, laimax in [0, 1) on a type 2 line and finite on a type 1 line.
       Any other line stops the run, naming the file and the line. A patch wider than a periodic direction of the
       domain is refused.
   * - ``canopy.height_file``
     - required for ``map``
     - A readable file of ``x y h`` points (``terrain.file``'s xyz format): the canopy height (m), every value finite
       and ≥ 0, at least ``terrain.idw_neighbors`` points.
   * - ``canopy.lai_file``
     - required for ``map``
     - A readable file of ``x y LAI`` points: the leaf area index, every value finite and ≥ 0, at least
       ``terrain.idw_neighbors`` points.
   * - ``canopy.cd``
     - none
     - Finite, > 0; ``map`` only. The drag coefficient of every column. ``map`` needs this or ``canopy.cd_file``, not
       both (no default, as in ERF). 0 is refused: without a canopy, set ``canopy.type = none``. The maps, by
       contrast, may hold 0 where there is no forest.
   * - ``canopy.cd_file``
     - none
     - ``map`` only. A readable file of ``x y cd`` points, every value finite and ≥ 0, at least
       ``terrain.idw_neighbors`` points.
   * - ``canopy.profile``
     - ``uniform``
     - ``uniform`` or ``lalic_mihailovic``; ``map`` only. The shape of the leaf area density over the canopy height.
   * - ``canopy.laimax``
     - ``0.8``
     - Finite, in [0, 1); ``map`` with ``lalic_mihailovic`` only. The height of the largest leaf area density as a
       fraction of the canopy height (ERF's ``erf.forest_laimax``).
   * - ``canopy.drag_diagonal``
     - ``derivative``
     - ``derivative``, ``picard`` or ``none``; ``patches`` or ``map``. The drag's term on the diagonal of the
       momentum rows: the exact derivative :math:`f_c(|U| + u_c^2/|U|)`, :math:`f_c|U|` with :math:`|U|` frozen,
       or nothing (the drag explicit, as in ERF). The converged answer does not depend on it; the iterations do. May
       change across a restart.
   * - ``canopy.tke``
     - ``on``
     - ``on`` or ``off``; ``patches`` or ``map``. The canopy terms of the k–L closure (:doc:`canopy`): the wake
       production :math:`\beta_p f |U|^3`, the short-circuit sink :math:`\beta_d f |U| k` and the length cap
       :math:`L \le \alpha/f`. ``off`` keeps the drag only.
   * - ``canopy.beta_p``
     - ``1``
     - Finite, in [0, 1]; ``canopy.tke = on`` only. The fraction of the drag work :math:`f|U|^3` that becomes
       :math:`k` (ERF's ``erf.forest_canopy_beta_p``).
   * - ``canopy.beta_d``
     - ``4``
     - Finite, ≥ 0; ``canopy.tke = on`` only. The short-circuit coefficient of the sink :math:`\beta_d f |U| k`
       (ERF's ``erf.forest_canopy_beta_d``).
   * - ``canopy.length_alpha``
     - ``0.04``
     - Finite, in [0, 1]; ``canopy.tke = on`` only. The cap :math:`L \le \alpha/f` on the turbulent length; 0 turns
       the cap off and keeps the sources (ERF's ``erf.forest_canopy_length_alpha``). ``canopy.beta_p``,
       ``canopy.beta_d`` and ``canopy.length_alpha`` all 0 with ``canopy.tke = on`` is refused (it changes
       nothing).
   * - ``canopy.heat``
     - ``off``
     - ``off`` or ``fixed``; ``patches`` or ``map``. The leaves' sensible heat exchange with the air at a fixed leaf
       temperature (:doc:`canopy`): :math:`\theta` gains :math:`\lambda(\theta_l - \theta)`,
       :math:`\lambda = 2a/r_b`. ``off`` leaves :math:`\theta` as without it, bit for bit. ``fixed`` is refused
       with ``terrain.representation = immersed_forcing`` or ``hybrid``.
   * - ``canopy.leaf_theta``
     - none
     - In [150, 400] (K: a value in °C is refused); required with ``canopy.heat = fixed`` or
       ``canopy.transpiration = resistance`` and refused otherwise. The leaves' potential temperature
       :math:`\theta_l` (ERF's ``erf.forest_leaf_theta_fixed``); "fixed" names this fixed leaf temperature.
   * - ``canopy.heat_frozen``
     - ``skip``
     - ``skip`` or ``blend``; ``canopy.heat = fixed`` with ``simplec.theta = frozen`` only (refused otherwise).
       ``skip``: the leaf heat is left out, with a warning. ``blend``: in the canopy :math:`\theta` is set each
       iteration to :math:`\theta_f + w(\theta_l - \theta_f)`, :math:`w = \lambda k/(\varepsilon + \lambda k)`, from
       the frozen :math:`\theta_f` (:doc:`canopy`). ``blend`` is refused with ``nest.names`` and with ``init.first_guess = nest``: a
       nest or a patch would blend the outer domain's or the parent run's :math:`\theta` again.
   * - ``canopy.transpiration``
     - ``off``
     - ``off`` or ``resistance``; ``patches`` or ``map``. The leaves give vapour to :math:`q_v` through the leaf
       boundary layer and the stomata, at the leaf temperature ``canopy.leaf_theta`` (:doc:`vapour`,
       Transpiration). ``resistance`` needs ``vapour.type = passive``. No latent heat is taken from the leaves or
       the air.
   * - ``canopy.stomatal_conductance``
     - ``0.01``
     - In (0, 10] (mol/(m² s)); ``canopy.transpiration = resistance`` only (refused otherwise). The stomatal
       conductance :math:`g_s` of the stomatal resistance :math:`r_s = p/(g_s R T)`.

``buildings``
-------------

See :doc:`buildings`. The geometry is built in a run without ``steady.stage`` and written to the plotfile as
``building_beta`` and ``building_wall``. With a stage it acts on momentum: SIMPLEC, z-line sweeps, one level, and
``solver.poisson_backend`` other than ``mlmg``; others are refused. It acts on the closure too (``buildings.wall_tke``) and on theta (``buildings.theta_mode``). A key that has no effect with ``buildings.type = none`` is refused. A restart
refuses buildings other than those of the run it continues.

.. list-table::
   :header-rows: 1
   :widths: 26 12 62

   * - Input
     - Default
     - Meaning and range
   * - ``buildings.type``
     - ``none``
     - ``none`` or ``immersed_forcing``. Refused with ``nest.names``; a patch with ``nest`` faces keeps its buildings clear of them.
   * - ``buildings.file``
     - required when on
     - The height map, readable. Heights above the local ground (m), finite and ≥ 0. At least one building in the domain, none reaching the top layer, and in a periodic direction the map no wider than the domain.
   * - ``buildings.format``
     - ``erf``
     - ``erf``: ``nx``, ``ny``, the x values, the y values, the heights with x the slow index. ``xyz``: ``x y height`` or ``x y height zstart`` lines holding each point of a rectangular grid once, in any order; solid from ``zstart`` (≥ 0, and below ``height`` where ``height`` > 0; default 0) to ``height``.
   * - ``buildings.force_file``
     - none
     - A file name, not empty: the CSV ``t,Fx,Fy,Fz`` of the force on the buildings per unit density (m⁴/s²), from the momentum residual over their blocked faces (:doc:`buildings`, Force on the buildings). One row after a steady solve; with ``steady.stage = unsteady`` one at the start and one per step, and a restart keeps the rows up to the checkpoint's time. Needs ``steady.stage``.
   * - ``buildings.small_volfrac``
     - ``0.005``
     - In [0, 0.5). Below it a fraction is 0, within it of 1 the fraction is 1. At 0, round-off alone is clipped. A cell is a wall cell only where the blocked parts of two opposite faces differ by more than it.
   * - ``buildings.z0``
     - ``0.1``
     - Finite and > 0 (m). Refused with ``buildings.wall_form = drag``. The law reads distances below ``10 z0`` as ``10 z0`` (:doc:`buildings`, Limits). With ``buildings.wall_tke = on`` it is also the roughness in the closure's length beside a wall (:doc:`buildings`, Length scale).
   * - ``buildings.wall_form``
     - ``fraction_stress``
     - ``fraction_stress``: the form 7 wall law on roofs, undersides and sides, with the fixed rows. ``roof_stress``: the law on roofs and undersides alone, the sides with their fixed rows. ``drag``: the fixed rows alone.
   * - ``buildings.wall_speed``
     - ``open_faces`` with ``buildings.wall_form = fraction_stress``, ``all_faces`` with ``roof_stress``
     - ``open_faces`` or ``all_faces``. ``open_faces``: each velocity component of a wall cell's speed is the mean of its two faces that are not fixed rows, so an edge or corner cell takes the open face's value. ``all_faces``: the mean of both faces, the form before. Either may be given with ``roof_stress``. Refused with ``buildings.wall_form = drag`` (no wall law). A restart from a checkpoint written before this key needs ``all_faces``.
   * - ``buildings.wall_tke``
     - ``on`` with ``buildings.wall_form = fraction_stress``, else ``off``
     - ``on`` or ``off``. ``on``: solid cells hold k at ``turb.tke_floor``, wall cells relax k to ``u*^2 / Cmu0^2`` of the wall law, k does not diffuse through blocked faces, and the closure's length takes the nearer of the ground and the nearest building wall, each with its own roughness. ``off``: the closure does not see the buildings. ``on`` is refused unless ``buildings.wall_form = fraction_stress``.
   * - ``buildings.wall_k_bound``
     - ``none``
     - ``none`` or ``impinging``. ``none``: the wall value of k is the wall law's, ``max(u*^2 / Cmu0^2, turb.tke_floor)``. ``impinging``: it is no lower than, for each of the cell's walls, the k of the next cell out along the wall's normal times the share of that cell's kinetic energy that moves towards the wall (0 where the flow leaves the wall or runs along it); see :doc:`buildings`, Turbulence. Refused when given without ``buildings.wall_tke = on``. A restart with another value is refused; a checkpoint written before this key continues with ``none``.
   * - ``buildings.wall_k_speed``
     - ``law``
     - ``law`` or ``cell_mean``. ``law``: the wall value of k reads the wall law's ``u*^2`` (``buildings.wall_speed``). ``cell_mean``: it reads the law at the cell's root-mean-square speed, where a component with one fixed face has a third of the open face's square; the stress is unchanged, and so are cells with no fixed face. Refused when given without ``buildings.wall_tke = on``, and ``cell_mean`` is refused unless ``buildings.wall_speed = open_faces``. A restart with another value is refused; a checkpoint written before this key continues with ``law``.
   * - ``buildings.theta_mode``
     - ``ambient`` with ``buildings.wall_form = fraction_stress``, else ``none``
     - ``none``, ``ambient`` or ``fixed``. ``ambient`` and ``fixed``: solid cells hold theta at the walls' temperature, each wall exchanges heat with its cell by the form 7 law for a given surface temperature (neutral, with the wall law's u*), and theta does not diffuse through blocked faces. ``ambient``: the walls are at the reference profile (``bc.theta_profile``) at their height. ``fixed``: at ``buildings.theta_surface``. ``none``: theta does not see the buildings. ``ambient`` and ``fixed`` are refused unless ``buildings.wall_form = fraction_stress``, and with ``simplec.theta = frozen`` when given.
   * - ``buildings.theta_surface``
     - none
     - Finite and > 0 (K). Required with ``buildings.theta_mode = fixed``; refused otherwise.
   * - ``buildings.limiter_zone``
     - ``3``
     - 0 (off) or finite, ≥ 0.5 and ≤ 20 (building heights). With ``turb.realizability`` > 0, the eddy-viscosity cap is lifted within half the zone of a building and fades back in to its edge, measured by the distance to the nearest building wall in heights of that wall's building; the upwind blend, which follows the cap, fades with it. When given, refused without ``buildings.wall_tke = on`` or without ``turb.realizability`` > 0; the default acts only with both.

.. _inputs-pv:

``pv``
------

See :doc:`pv_arrays`. Without ``steady.stage`` the panels are built and written to the plotfile (``pv_area``,
``pv_count``, ``pv_nx``, ``pv_ny``, ``pv_nz``, ``pv_offset``, ``pv_blocked``), and ``io.write_plotfile`` must be 1. With
``steady.stage`` they act on the flow: their blocked faces are fixed rows and each panel cell takes a wall law on both
faces; the stage's plotfile adds the same fields. In a stage ``pv.type = panels`` is refused with ``buildings.type``,
``steady.stage = simplec_newton``, a ``steady.sweep`` other than ``zjacobi`` and ``solver.poisson_backend = mlmg``. Always
refused with ``terrain.representation`` other than ``body_fitted``, ``mesh.hierarchy_levels`` above 1 and
``nest.names``. A restart refuses another panel geometry than the checkpoint's (``pv.z0``, the heat inputs,
``pv.force_file`` and ``pv.table_wind_file`` may change). With ``pv.type = porous`` the rows are a porous slab (:ref:`pv-porous`): it needs
``steady.stage = simplec`` (either ``steady.sweep``, any ``solver.poisson_backend``) and ``pv.layout = rows``, and is
refused with ``buildings.type``, ``terrain.representation`` other than ``body_fitted``, ``mesh.hierarchy_levels``
above 1 and ``nest.names``; a restart refuses a change between ``panels`` and ``porous``. A key that has no effect with the chosen
type, layout, mount or count is refused. A table must stay at least one cell from a non-periodic lateral domain face and
below the top layer.

.. list-table::
   :header-rows: 1
   :widths: 26 12 62

   * - Input
     - Default
     - Meaning and range
   * - ``pv.type``
     - ``none``
     - ``none``, ``panels`` or ``porous``. ``panels``: each table is a thin plate. ``porous``: the rows of ``pv.layout = rows`` are a porous slab with the coefficients of ``pv.porous_table`` (:ref:`pv-porous`); it refuses ``pv.layout = file``, ``pv.z0``, ``pv.force_file`` and ``pv.theta_mode = ambient``, and needs ``pv.rows`` ≥ 2.
   * - ``pv.layout``
     - ``rows``
     - ``rows`` or ``file``. With ``file`` the keys below that describe rows are refused; each line of ``pv.file`` gives its table.
   * - ``pv.file``
     - required with ``file``
     - A readable file, not empty: one table per line, ``x y azimuth tilt length chord clearance``, comma or white-space separated, ``#`` comments. x and y finite (m), azimuth in [0, 360), tilt in (−90, 90) (degrees), length, chord and clearance finite and > 0 (m). At least one table, at most 100000. A relative path is taken from the directory the run starts in. Refused with ``rows``.
   * - ``pv.mount``
     - ``fixed``
     - ``fixed`` or ``tracker``. ``fixed`` reads ``pv.tilt`` and ``pv.clearance`` and refuses ``pv.tracker_angle`` and ``pv.axis_height``; ``tracker`` the reverse.
   * - ``pv.rows``
     - required with ``rows``
     - An integer from 1 to 10000.
   * - ``pv.pitch``
     - required with ``pv.rows`` > 1 or ``pv.table_wind_file``
     - Finite, > 0 and larger than the panels' horizontal run, ``pv.chord`` cos(angle) (m), the angle ``pv.tilt`` or ``pv.tracker_angle``: the distance between neighbouring rows along the facing direction. With ``pv.table_wind_file`` it is also the extent of the slab each table's ``un2`` and ``k_slab`` are taken over, so it is required and allowed with ``pv.rows = 1`` and ``pv.layout = file`` too, where it is only that: there it must exceed every table's own run, chord cos(tilt), and it may change on a restart. With ``pv.table_wind_file`` it must not exceed the domain's longer horizontal side. Refused with ``pv.rows = 1`` and ``pv.layout = file`` without ``pv.table_wind_file``.
   * - ``pv.chord``
     - required with ``rows``
     - Finite and > 0 (m): the panels' width across the row axis.
   * - ``pv.table_length``
     - required with ``rows``
     - Finite and > 0 (m): each table's length along the row axis.
   * - ``pv.tables``
     - ``1``
     - An integer from 1 to 10000: tables per row.
   * - ``pv.table_gap``
     - ``0``
     - Finite and ≥ 0 (m): the gap between neighbouring tables of a row. Refused with ``pv.tables = 1``.
   * - ``pv.center``
     - required with ``rows``
     - Two finite numbers (m): the centre of the array.
   * - ``pv.azimuth``
     - ``180``
     - In [0, 360) degrees: the compass direction the panels face, clockwise from north (y); x is east.
   * - ``pv.tilt``
     - required with ``fixed``
     - In (−90, 90) degrees from the horizontal; the low edge is on the side the panels face. A negative tilt puts the low edge on the far side, so the panels face ``pv.azimuth`` + 180.
   * - ``pv.clearance``
     - required with ``fixed``
     - Finite and > 0 (m): the low edge's height above the local ground.
   * - ``pv.tracker_angle``
     - required with ``tracker``
     - In (−90, 90) degrees: the rotation about the row axis; a positive angle faces ``pv.azimuth``.
   * - ``pv.axis_height``
     - required with ``tracker``
     - Finite and above the low edge's drop, 0.5 ``pv.chord`` \|sin(``pv.tracker_angle``)\| (m): the axis' height above the local ground, at the middle of the chord.
   * - ``pv.z0``
     - ``1.e-4``
     - Finite, > 0 and ≤ 0.1 (m): the roughness length of the panels' log law on both faces (:doc:`pv_arrays`, Wall stress). Refused without ``steady.stage``.
   * - ``pv.force_file``
     - none
     - A file name, not empty and not that of ``pv.file``: the CSV ``table,x,y,Fx,Fy,Fz,drag,lift,moment``, one row per table at the end of a steady run: the table's centre (m), its force per unit density (m⁴/s²), the drag along the run's mean horizontal wind, the lift (``Fz``) and the moment about the table's axis (m⁵/s²) (:doc:`pv_arrays`, Loads). With ``pv.theta_mode`` other than ``none`` two columns follow, ``theta_panel,heat``: the table's mean panel temperature (K) and its heat into the air (W). Refused without ``steady.stage`` and with ``steady.stage = unsteady``.
   * - ``pv.table_wind_file``
     - none
     - A file name, not empty and not that of ``pv.force_file``, ``pv.file``, ``pv.porous_table`` or ``vapour.budget_file``: the CSV ``table,x,y,speed,direction,k,un2,k_slab``, one row per table at the end of a steady run (:ref:`pv-table-wind`): the table's centre (m); the horizontal wind speed (m/s), the direction it blows to (degrees counter-clockwise from x, in (−180, 180], as ``bc.inflow_direction``) and :math:`k` (m²/s²) at the table's axis; and the means of :math:`|U|u_n` and :math:`k` (m²/s²) over the slab the table stands in. With ``pv.type`` ``panels`` or ``porous`` and either ``pv.layout``; needs ``pv.pitch``. Refused without ``steady.stage`` and with ``steady.stage = unsteady``.
   * - ``pv.porous_table``
     - required with ``porous``
     - A readable file (:ref:`pv-porous`): one line ``geometry tilt pitch chord clearance`` (degrees, m), which must agree with the inputs to 1e-6 (``pv.tilt`` or ``pv.tracker_angle``, ``pv.pitch``, ``pv.chord`` and the low edge's height), and one line ``angle K_n K_t K_z C_h`` per wind angle; comma or white-space separated, ``#`` comments. The angles ascend in [0, 180] degrees; :math:`K_n`, :math:`K_t` and :math:`C_h` in [0, 10⁴], :math:`|K_z|` ≤ 10⁴. At least one angle. With ``pv.theta_mode = energy_balance`` and ``pv.emissivity = 0`` every angle needs :math:`C_h` > 0. A relative path is taken from the directory the run starts in. The coefficients are not in a checkpoint and may change on a restart; the geometry may not. Refused unless ``pv.type = porous``.
   * - ``pv.theta_mode``
     - ``none``
     - ``none``, ``ambient``, ``fixed`` or ``energy_balance`` (:doc:`pv_arrays`, Heat). ``none``: :math:`\theta` does not see the panels. Otherwise each panel cell exchanges heat with the panel's two faces by the log law of the stress, and :math:`\theta` does not diffuse through blocked faces: ``ambient`` with panels at the reference profile at their height, ``fixed`` at ``pv.theta_panel``, ``energy_balance`` at each table's temperature from its energy balance. With ``pv.type = porous`` the rate is the table's :math:`C_h` in the slab's cells, ``energy_balance`` gives each ground column of the slab its own panel temperature, and ``ambient`` is refused. Refused without ``steady.stage``, with ``simplec.theta = frozen``, and ``energy_balance`` with ``steady.stage = unsteady``.
   * - ``pv.theta_panel``
     - none
     - Finite and > 0 (K). Required with ``pv.theta_mode = fixed``; refused otherwise.
   * - ``pv.poa_irradiance``
     - none
     - Finite, ≥ 0 and ≤ 2000 (W/m²): the irradiance on the panels' front face (plane of array). Required with ``pv.theta_mode = energy_balance``; refused otherwise.
   * - ``pv.absorptance``
     - none
     - In (0, 1]: the share of the irradiance the panel absorbs. Required with ``pv.theta_mode = energy_balance``; refused otherwise.
   * - ``pv.efficiency``
     - none
     - In [0, 1) and below ``pv.absorptance``: the share of the irradiance turned into electricity. Required with ``pv.theta_mode = energy_balance``; refused otherwise.
   * - ``pv.emissivity``
     - none
     - In [0, 1]: the longwave emissivity of both faces. Required with ``pv.theta_mode = energy_balance``; refused otherwise.
   * - ``pv.air_density``
     - ``1.225``
     - Finite, ≥ 0.3 and ≤ 1.5 (kg/m³): :math:`\rho` in :math:`\rho c_p` of the panels' heat (the energy balance and the heat in W). The default is the sea-level standard atmosphere. Refused with ``pv.theta_mode = none``.
   * - ``pv.sun_zenith``
     - none
     - In [0, 85] (degrees from the vertical): the sun's zenith angle of the tables' shadow on the ground (:doc:`pv_arrays`, Ground under the array). The three shadow keys go together: any one requires the other two, except that with ``vapour.shaded_ground_flux`` (:doc:`vapour`) the sun's two keys are enough. Needs ``steady.stage``; with ``pv.shaded_heat_flux`` also ``bc.zlo = surface_layer`` and ``bc.surface_stability = heat_flux``, and it is then refused with ``bc.surface_heat_flux_file`` and with ``init.column_stability = mol`` and a non-zero ``init.column_mol``.
   * - ``pv.sun_azimuth``
     - none
     - In [0, 360) (degrees clockwise from north): the direction of the sun. Required with ``pv.sun_zenith``.
   * - ``pv.shaded_heat_flux``
     - none
     - Finite with :math:`|q| \le 1` (K m/s): the kinematic heat flux of fully shaded ground; sunlit ground takes ``bc.surface_heat_flux``. Required with ``pv.sun_zenith`` unless ``vapour.shaded_ground_flux`` is given.

.. _inputs-vapour:

``vapour``
----------

See :doc:`vapour`. The specific humidity :math:`q_v` is a passive scalar solved on the final flow of a steady stage
and written to the plotfile as ``qv``. Any ``vapour.*`` key other than ``vapour.type`` is refused with
``vapour.type = none``. All of them may change on a restart.

.. list-table::
   :header-rows: 1
   :widths: 26 12 62

   * - Input
     - Default
     - Range and meaning
   * - ``vapour.type``
     - ``none``
     - ``none`` or ``passive``. ``none``: no vapour, the run is bit for bit as without the key. ``passive``:
       :math:`q_v` (kg/kg) is convected and diffused by the final flow, with the diffusivity of :math:`\theta`.
       Needs ``steady.stage``; refused with ``steady.stage = unsteady``, ``nest.names`` (and a run with ``nest``
       faces), ``buildings.type`` and ``terrain.representation = immersed_forcing`` or ``hybrid``.
   * - ``vapour.inflow_qv``
     - ``0``
     - In [0, 0.1] (kg/kg): :math:`q_v` on every inflow face, and the starting field.
   * - ``vapour.pressure``
     - ``101325``
     - In [30000, 110000] (Pa): the air's pressure in the saturation specific humidity (the leaves' and the reported
       relative humidity), in the stomatal resistance and in the Exner function that turns :math:`\theta` and
       ``canopy.leaf_theta`` into temperatures. One value for the domain: give the site's pressure.
   * - ``vapour.ground_flux``
     - ``0``
     - Finite with :math:`|E| \le 10^{-3}` (kg/kg m/s, upward positive): the ground's kinematic vapour flux, per unit
       area of the ground. :math:`10^{-5}` is about 1 mm of water per day. With ``vapour.shaded_ground_flux`` it is
       the sunlit ground's flux. Refused with ``vapour.ground_flux_file``. A ground flux (this key other than 0, the
       map or the shaded flux) is refused in a domain with no inflow or outflow face: the vapour would have no way
       out.
   * - ``vapour.ground_flux_file``
     - none
     - A point file ``x y E`` (m, m, kg/kg m/s): the ground's flux as a map, interpolated to the columns with
       ``terrain.idw_neighbors`` and ``terrain.idw_power``. Every value finite with :math:`|E| \le 10^{-3}`, at
       least ``terrain.idw_neighbors`` points, and the file readable, or the run aborts naming the key. Refused
       with ``vapour.shaded_ground_flux``.
   * - ``vapour.shaded_ground_flux``
     - none
     - Finite with :math:`|E| \le 10^{-3}` (kg/kg m/s): the flux of ground fully shaded by PV tables; each column
       takes the mean of the two fluxes weighted by its shaded share. Needs ``pv.type = panels`` or ``porous`` with
       ``pv.sun_zenith`` and ``pv.sun_azimuth``.
   * - ``vapour.max_iterations``
     - ``2000``
     - An integer from 1 to 1000000: the most iterations of the vapour solve. Reaching it gives a warning, and
       ``converged`` = 0 in ``vapour.budget_file``.
   * - ``vapour.tolerance``
     - ``1e-6``
     - In [1e-12, 1): the solve stops when the rms residual of :math:`q_v` is at most this times its reference (the
       residual of the uniform field at ``vapour.inflow_qv`` under the same flow and inputs).
   * - ``vapour.budget_file``
     - none
     - A file name, not empty: one CSV row at the end of the run,
       ``iterations,converged,residual,reference,ground,transpiration,outflow,imbalance,qv_min,qv_max,rh_max``
       (:doc:`vapour`, Budget). The file is opened before the flow's iterations: a path that cannot be written
       stops the run there.

.. _inputs-mast:

``mast``
--------

See :doc:`mast_relaxation`. The solved u and v relax towards wind profiles measured at stations. Read with a steady
stage only. Without ``mast.profile_files`` the term is absent, and the other ``mast.*`` keys are refused. All of them
may change on a restart.

.. list-table::
   :header-rows: 1
   :widths: 26 12 62

   * - Input
     - Default
     - Range and meaning
   * - ``mast.profile_files``
     - none
     - 1 to 100 different file names, one per station. A file holds ``x y`` (m, the run's coordinates), then one line
       ``z u v`` per height (m above ground, m/s), lowest first; ``#`` starts a comment. Heights above 0 and at most
       5000 m, u and v from -150 to 150 m/s, the station inside the domain and no two at one place. The run stops when a
       station reaches no point of the mesh. Refused with ``steady.stage = none`` or
       ``unsteady``, with ``nest.names`` and with ``terrain.representation = immersed_forcing`` or ``hybrid``.
   * - ``mast.time_scale``
     - ``30``
     - From 1 to 1e6 (s): the relaxation time :math:`\tau` where the stations' weights add up to 1 or more.
   * - ``mast.horizontal_radius``
     - ``500``
     - From 1 to 1e6 (m): :math:`R_h`. The weight is 0.78 at this distance from the station and 0.37 at twice it.
   * - ``mast.vertical_radius``
     - ``25``
     - From 1 to 1e4 (m): :math:`R_z`, the same below the lowest and above the highest measured height.

``abl``
-------

See :ref:`named-setups`. Read with the SIMPLEC stage only; refused otherwise. Without these keys nothing is checked
and no default changes. A name that the deck's other inputs contradict stops the run.

.. list-table::
   :header-rows: 1
   :widths: 30 14 56

   * - Input
     - Default
     - Range and meaning
   * - ``abl.drive``
     - none
     - ``inflow_only``, ``couette``, ``pressure_driven``, ``geostrophic_column`` or ``geostrophic_inflow``.
   * - ``abl.theta``
     - none
     - ``neutral``, ``capped``, ``frozen`` or ``surface_flux``. ``abl.drive = couette`` needs ``neutral``.

``forcing``
-----------

See :doc:`governing_equations`. Read with the SIMPLEC stage only.

.. list-table::
   :header-rows: 1
   :widths: 30 14 56

   * - Input
     - Default
     - Range and meaning
   * - ``forcing.gravity``
     - ``9.81``
     - Finite, ≥ 0 (m/s²). 0 switches buoyancy off.
   * - ``forcing.theta0``
     - ``300``
     - Finite, > 0 (K). Boussinesq reference temperature. Refused with ``forcing.gravity = 0``.
   * - ``forcing.coriolis``
     - ``0``
     - 0 or 1: the Coriolis force.
   * - ``forcing.latitude``
     - ``0``
     - In [−90, 90] (degrees). With ``coriolis = 1`` only.
   * - ``forcing.rotation_period``
     - ``86400``
     - Finite, > 0 (s); :math:`f = 4\pi\sin\varphi/T`. With ``coriolis = 1`` only. The default is the solar day (ERF's
       value); the sidereal day, 86164 s, gives an f 0.27 % larger.
   * - ``forcing.coriolis_3d``
     - ``1``
     - 0 or 1: the :math:`\cos\varphi` terms on :math:`u` and :math:`w`. With ``coriolis = 1`` only.
   * - ``forcing.geostrophic``
     - ``0``
     - 0 or 1: geostrophic forcing. Needs ``coriolis = 1`` and a non-zero latitude, except where the geostrophic
       wind is the top wind of the :ref:`low-latitude column <column-low-latitude>` (``init.first_guess = column``
       below ``init.column_low_latitude_cutoff``, or a restart of such a run with ``bc.inflow_profile = column``), with an
       inflow face and without ``nest.names``.
   * - ``forcing.ug``, ``forcing.vg``
     - ``0``
     - Finite (m/s): the geostrophic wind. With ``geostrophic = 1`` only.
   * - ``forcing.pressure_gradient``
     - ``0 0 0``
     - Three finite values (m/s²): a constant pressure-gradient force on :math:`u, v, w`.
   * - ``forcing.pressure_gradient_file``
     - (none)
     - A binary file of the horizontal pressure-gradient force :math:`(F_x, F_y)` (m/s², finite) at every cell
       centre of the run's mesh, each at most 1 m/s² in size, added to the :math:`u` and :math:`v` equations on top of
       ``forcing.pressure_gradient`` (:ref:`pressure-gradient-file`). Little-endian: 3 int32 ``nx ny nz`` (equal
       to ``mesh.n_cell``), then ``nx ny nz`` float64 of :math:`F_x` with :math:`k` outermost and :math:`i`
       innermost, then the same of :math:`F_y`. The run aborts on a file that cannot be opened, is for another
       mesh, is too short or too long, or holds a value that is not finite or above 1 m/s². Read at every start,
       restarts included (it is not in the checkpoint); every rank reads the whole file (16 ``nx ny nz`` bytes
       held during the read). Refused with ``mesh.hierarchy_levels`` > 1,
       ``nest.names``, ``init.first_guess = column``, ``bc.inflow_profile = column``, an immersed ground
       (``terrain.representation = immersed_forcing`` or ``hybrid``), ``buildings.type`` and ``abl.drive``.

``turb``
--------

See :doc:`turbulence_model`. Read with the SIMPLEC stage only.

.. list-table::
   :header-rows: 1
   :widths: 26 12 62

   * - Input
     - Default
     - Range and meaning
   * - ``turb.closure``
     - ``kl``
     - ``kl`` or ``none``. ``kl``: the k-L closure (:doc:`turbulence_model`). ``none``: laminar flow; the viscosity is ``turb.nu_molecular`` (then required > 0), the heat diffusivity ``turb.alpha_molecular``, :math:`\nu_t` and every closure source are 0, and :math:`k` is a passive scalar diffusing with ``turb.nu_molecular``. With ``none`` only ``turb.nu_molecular``, ``turb.alpha_molecular`` and ``turb.tke_floor`` may be given (``turb.face_mean`` has no effect on constant diffusivities), and a canopy, ``bc.zlo = surface_layer``, ``init.first_guess = column``, ``steady.stage = simplec_newton``, ``buildings.wall_form`` other than ``drag`` and ``buildings.wall_tke = on`` are refused. May change across a restart, as the other ``turb.*`` inputs: ``kl`` to ``none`` leaves the checkpoint's :math:`\nu_t` history unused, ``none`` to ``kl`` starts the closure without one, and an unsteady restart's running averages then hold both models.
   * - ``turb.Cmu0``
     - ``0.5562``
     - Finite, > 0: :math:`C_{\mu 0}`; also used by the wall k and the inflow profile's equilibrium :math:`k`.
   * - ``turb.Cb``
     - ``0.35``
     - Finite, > 0: :math:`C_b` of the stable and unstable length scales.
   * - ``turb.Rt_crit``
     - ``-1``
     - Finite, ≤ 0: :math:`R_t` is smoothed below this value.
   * - ``turb.Rt_min``
     - ``-3``
     - Finite, < ``turb.Rt_crit`` and > −3.598: the smoothed :math:`R_t` stays above it. :math:`c_\mu` has its pole at
       −3.5987 and grows without bound as ``turb.Rt_min`` approaches it (:doc:`turbulence_model`).
   * - ``turb.max_geom_lscale``
     - 100 m
     - Finite, > 0: the harmonic cap of :math:`l_g`, approached aloft (:math:`l_g` is half of it where
       :math:`\kappa (d + z_0)` equals it, 244 m above the ground for 100 m). Read as
       :math:`\kappa \times 0.1\delta`, the :math:`l_g` at the top of the surface layer of a boundary layer of depth
       :math:`\delta`, 100 m corresponds to :math:`\delta` of about 2.4 km and 30 m to 0.7 km.
       Also the cap of the inflow profile's length with ``bc.inflow_tke_length = closure``. The default was 30 m
       (ERF's default) before November 2026; set ``turb.max_geom_lscale = 30`` for the earlier answers. The cap is
       not stored in a checkpoint: a restart reads it from the deck, so a run started with the earlier default
       needs ``turb.max_geom_lscale = 30`` in its deck to continue the same problem. With 100 m a neutral
       geostrophic column without an inversion has a boundary layer about 2 km deep (10 m/s, f = 1e-4 1/s):
       use a domain of 3 km or more, a capping inversion or ``bc.zhi = geostrophic``.
   * - ``turb.tke_floor``
     - ``0``
     - 0 (machine epsilon) or ≥ machine epsilon (m²/s²): lower bound on :math:`k`.
   * - ``turb.sigma_k``
     - ``1``
     - Finite, > 0: :math:`\gamma_k = \nu_\mathrm{mol} + \nu_t/\sigma_k`.
   * - ``turb.nu_molecular``, ``turb.alpha_molecular``
     - ``0``, ``0``
     - Finite, ≥ 0 (m²/s): molecular viscosity and heat diffusivity. ``turb.nu_molecular`` > 0 with ``turb.closure = none``.
   * - ``turb.kappa``
     - ``0.41``
     - Finite, > 0: von Kármán constant; also used by the wall law and the inflow profile's :math:`\nu_t`.
   * - ``turb.nut_relax``
     - ``1``
     - In (0, 1]: under-relaxation of :math:`\nu_t` (1: none).
   * - ``turb.nut_relax_end``
     - ``0``
     - 0 (off) or finite, > 0 and < 1: on each grid-sequencing level, the relaxation of ``turb.nut_relax`` ends the
       first time the relative residual :math:`r` of a SIMPLEC iteration falls below this value; from the next
       iteration :math:`\nu_t` is not relaxed (:ref:`nut-relax-end`). It aborts as a key with no effect with
       ``turb.nut_relax = 1``, and with ``steady.stage = unsteady``.
   * - ``turb.frozen_switch``
     - ``1``
     - 0 or 1: freeze the k-floor decisions of the closure from the switch to Newton to the end of the Newton stage
       (:doc:`solution_algorithm`). Without ``steady.stage = simplec_newton`` it aborts as a key with no effect.
   * - ``turb.ri_gate``
     - ``0``
     - 0 (off) or finite, ≥ 1e-6 and ≤ 1: :math:`Ri_0` of the stratification gate
       :math:`N^2 \to N^2\,Ri^2/(Ri^2 + Ri_0^2)` in the closure (:doc:`turbulence_model`).
   * - ``turb.realizability``
     - ``0``
     - 0 (off) or finite, ≥ 0.01 and ≤ 10: :math:`C_r` of the cap :math:`\nu_t \le C_r k/S`, applied to the new
       :math:`\nu_t` before ``turb.nut_relax`` (:ref:`nut-cap`). 0.309 is about :math:`C_{\mu 0}^2` (the log-layer
       value) for the default ``turb.Cmu0``.
   * - ``turb.realizability_low``
     - ``0``
     - 0 (off) or finite, ≥ 0.01 and < ``turb.realizability``: the cap's constant falls smoothly from
       ``turb.realizability`` to this value where the closure's uncapped :math:`P/\varepsilon` rises from
       ``turb.realizability_ramp_start`` to ``turb.realizability_ramp_end`` (:ref:`cap-ramp`). Refused as a key with
       no effect without ``turb.realizability`` > 0.
   * - ``turb.realizability_ramp_start``
     - ``1.5``
     - Finite, ≥ 1 and ≤ 100: :math:`P/\varepsilon` up to which the cap is that of ``turb.realizability``, bit for bit.
       Refused as a key with no effect without ``turb.realizability_low`` > 0.
   * - ``turb.realizability_ramp_end``
     - ``2.5``
     - Finite, > ``turb.realizability_ramp_start`` and ≤ 100. With the two constants the ramp must keep
       :math:`C_r(x)\sqrt{x} > C_{\mu 0}^2` from its start on (so the start must exceed 1.0023 with 0.309), or it
       changes the steady state of neutral flat ground and the run aborts (:ref:`cap-ramp`). Refused as a key with no effect without ``turb.realizability_low`` > 0.
   * - ``turb.long_tail_length``
     - ``0``
     - 0 (off) or finite and > 0 (m): the asymptotic length :math:`\lambda` of the ECMWF long-tail functions. In
       stable cells :math:`\nu_t \ge K_m` and :math:`\nu_t' \ge K_h`, after the cap of ``turb.realizability`` and
       before ``turb.nut_relax``, in the 3-D closure and in the column first guess (:ref:`long-tail`). With
       ``turb.closure = none`` it aborts as a key with no effect.
   * - ``turb.long_tail_ri_onset``
     - ``0.01``
     - 0 or in [1e-6, 1]: :math:`Ri_0`, a STEER regulariser (not part of the ECMWF scheme). :math:`K_m` and :math:`K_h` are scaled by :math:`\min(1, Ri/Ri_0)`, so
       the long-tail floor starts at 0 in a neutral cell instead of jumping to :math:`l^2 S` at :math:`Ri = 0^+`
       (:ref:`long-tail`). 0 is the ECMWF functions as they are, with that step (the behaviour before this input).
       Refused as a key with no effect without ``turb.long_tail_length`` > 0.
   * - ``turb.convective``
     - ``none``; ``zi_balance`` when ``turb.convective_zi_file`` is given
     - ``none``, ``zi_fraction`` or ``zi_balance`` (:ref:`convective-length`): the cap of the closure's geometric
       length in the columns where the ground's heat flux is upward, from the depth :math:`z_i` of
       ``turb.convective_zi_file``. ``none``: ``turb.max_geom_lscale`` everywhere. ``zi_fraction``: the cap is
       :math:`\max(` ``turb.max_geom_lscale`` :math:`, f z_i)` at every height of the column. ``zi_balance``: below
       :math:`z_i` the length is that of a convective layer's eddy viscosity with :math:`k` in balance with the
       buoyant production, and that production is added to the :math:`k` equation. ``zi_fraction`` and
       ``zi_balance`` abort without ``turb.convective_zi_file``, without ``bc.zlo = surface_layer`` and
       ``bc.surface_stability = heat_flux``, without ``simplec.theta = frozen`` (or ``frozen_buoyant``) and with ``forcing.gravity = 0``.
   * - ``turb.convective_zi_file``
     - (none)
     - A text file of ``x y zi`` points (m; :math:`z_i` above the ground, finite and at most 20 000 m in size), read
       like ``bc.surface_heat_flux_file`` (``terrain.idw_neighbors``, ``terrain.idw_power``). Columns with
       :math:`z_i \le 0` are left as they are. Refused as a key with no effect with ``turb.convective = none``.
   * - ``turb.convective_fraction``
     - ``0.18``
     - Finite, > 0 and ≤ 1: :math:`f` of ``turb.convective = zi_fraction``. Refused as a key with no effect with
       any other ``turb.convective``.
   * - ``turb.convective_cmu``
     - ``0.88``
     - Finite, ≥ ``turb.Cmu0`` (with ``zi_balance``; > 0 otherwise) and ≤ 2: :math:`c`, the closure's :math:`c_\mu`
       in the convective layer, of ``turb.convective = zi_balance`` (:ref:`convective-length`). Refused as a key with no effect with any other
       ``turb.convective``.
   * - ``turb.convective_c1``
     - ``0``
     - 0, or finite, ≥ 0.05 and ≤ 1: :math:`c_1` of the convective velocity scale :math:`w_s^3 = c_1 w_*^3` of
       ``turb.convective = zi_balance``. 0 is :math:`7\epsilon\kappa` with :math:`\epsilon` = 0.1 (Troen and Mahrt
       1986), 0.287 for the default ``turb.kappa``; Holtslag and Boville (1993) give 0.6. Refused as a key with no
       effect with any other ``turb.convective``.
   * - ``turb.face_mean``
     - ``arithmetic``; ``logarithmic`` with an immersed ground
     - ``arithmetic`` or ``logarithmic`` (:doc:`discretization`). With ``terrain.representation = immersed_forcing``
       or ``hybrid`` the default is ``logarithmic`` and ``arithmetic`` stops the run (:doc:`immersed_terrain`,
       Default settings).
   * - ``turb.wall_distance``
     - ``terrain_height``
     - ``terrain_height`` or ``tucker``.
   * - ``turb.shear_stencil``
     - ``central``; ``log_law`` with an immersed ground
     - ``central`` or ``log_law``. With ``terrain.representation = immersed_forcing`` or ``hybrid`` the default is
       ``log_law``, or ``central`` when ``turb.wall_distance = tucker`` is given. The vertical gradients of u and v in :math:`S^2`. ``central`` is the central
       difference, which over-estimates the gradient of a log profile in the cells next to the wall cell.
       ``log_law`` takes :math:`(u_{k+1} - u_{k-1}) / [(d_k + z_0) \ln((d_{k+1} + z_0)/(d_{k-1} + z_0))]` in every
       cell above the wall cell, with :math:`d` the height above the ground (:ref:`log-shear`); with an immersed
       ground it takes the place of that ground's shear formula (:doc:`immersed_terrain`). It needs
       ``bc.zlo = surface_layer`` (``bc.surface_z0`` or ``bc.surface_z0_file``) and
       ``turb.wall_distance = terrain_height``, and stops with ``buildings.type = immersed_forcing``. Refused with
       ``turb.closure = none``.

``convection``
--------------

See :doc:`discretization`. Read with the SIMPLEC stage only. :math:`k` always uses first-order upwinding.

.. list-table::
   :header-rows: 1
   :widths: 34 14 52

   * - Input
     - Default
     - Range and meaning
   * - ``convection.limiter``
     - ``van_leer``
     - ``van_leer``, ``van_albada`` or ``upwind``, for momentum and θ.
   * - ``convection.smooth_eps_velocity``
     - ``1e-5``
     - > 0 (m/s), with a finite square: the :math:`\epsilon` of ``van_albada`` for momentum.
   * - ``convection.smooth_eps_theta``
     - ``1e-5``
     - The same for θ (K).
   * - ``convection.hybrid_sigma_max``
     - ``0``
     - 0 (off) or finite, > 0 and ≤ 1: the largest blend :math:`\sigma` of the momentum and θ convection towards
       first-order upwind (:ref:`hybrid-convection`). Needs ``turb.realizability`` > 0; not with
       ``convection.limiter = upwind``, ``steady.stage = simplec_newton`` or ``io.restart``.
   * - ``convection.hybrid_height``
     - none
     - Finite, > 0 (m), required with ``hybrid_sigma_max`` > 0: the blend acts below this height above the ground
       and tapers to 0 at 1.5 times it (recommended: 2.5 terrain heights).
   * - ``convection.hybrid_relax``
     - ``0.1``
     - In (0, 1]: under-relaxation of :math:`\sigma` per iteration. Refused unless ``hybrid_sigma_max`` > 0.
   * - ``convection.hybrid_freeze``
     - ``1e-2``
     - 0 (never) or in (0, 1): :math:`\sigma` is frozen once the relative residual falls below it. Refused unless
       ``hybrid_sigma_max`` > 0.

``steady``
----------

See :doc:`solution_algorithm`. With ``steady.stage = none`` the application builds the mesh and initial field,
writes them and stops; the other ``steady.*`` keys are then refused.

.. list-table::
   :header-rows: 1
   :widths: 34 12 54

   * - Input
     - Default
     - Range and meaning
   * - ``steady.stage``
     - ``none``
     - ``none``, ``simplec``, ``simplec_newton`` or ``unsteady``. ``simplec_newton``: SIMPLEC, then the Newton stage
       once the switch rules allow it, with the fallback to SIMPLEC (:doc:`solution_algorithm`). ``unsteady``:
       backward-Euler physical steps, each converged by SIMPLEC pseudo-time iterations (`unsteady`_).
   * - ``steady.max_iterations``
     - ``10000``
     - ≥ 1. Iteration limit over the whole run, restarts included. With grid sequencing it applies to each level.
   * - ``steady.residual_tol``
     - ``5e-5``
     - Finite, > 0. Every scaled residual must be below it. The scales divide by the depth of the layers, not
       ``mesh.prob_hi`` z (:ref:`convergence-criteria`). In a joint run with ``nest.feedback = defect`` the outer
       domain's value also sets the size below which the source's change counts absolutely (:doc:`boundary_conditions`,
       Two-way nests).
   * - ``steady.residual_drop_orders``
     - ``4``
     - ≥ 0 and ≤ the largest decimal exponent of the precision (308 double, 38 single). Every residual must also
       drop this many orders below its reference. Round-off limits the reachable drop to about 15 orders in double
       and 6 to 7 in single; a larger value runs to ``steady.max_iterations``.
   * - ``steady.residual_ref_iterations``
     - ``5``
     - ≥ 1. The reference is the largest residual over this many first iterations. During them the CFL stays at
       ``steady.cfl0`` (for grid sequencing see ``steady.sequencing_hold``).
   * - ``steady.monitor_rel_tol``
     - ``1e-3``
     - Finite, > 0. Relative tolerance of the monitors. The outer domain's value is also the joint run's tolerance on
       the feedback's change over ``steady.monitor_window`` exchanges (``nest.feedback`` other than ``none``,
       :doc:`boundary_conditions`, Two-way nests).
   * - ``steady.monitor_window``
     - ``50``
     - ≥ 2. Monitor window (iterations; in a joint run, also the outer domain's window of exchanges for the
       feedback test).
   * - ``steady.confidence``
     - ``0``
     - 0 (off) or finite, > 0 and ≤ 1: the run is also steady when this share of the cells meet the residual
       criterion cell by cell and every monitor criterion is met (:ref:`confidence stop <confidence-stop>`). SIMPLEC stage only.
   * - ``steady.confidence_height``
     - ``0``
     - 0 (anywhere) or finite, > 0 (m), only with ``steady.confidence`` > 0: every cell that does not meet the
       criterion must also lie within this height above the ground.
   * - ``steady.cfl0``
     - ``1``
     - Finite, > 0. CFL number of the first iterations.
   * - ``steady.cfl_max``
     - ``8`` with ``lusgs``, ``10`` with ``zjacobi``
     - Finite, ≥ ``steady.cfl0``. Largest CFL number. The default depends on ``steady.sweep`` (the sweep and
       CFL-cap study on Askervein, :doc:`results`); a given value is used with either sweep. With the step floor off
       (``steady.dtau_floor = 0``) a dense canopy needs a lower cap (:doc:`canopy`, steep terrain and the boundaries).
   * - ``steady.ser_exponent``
     - ``1``
     - Finite, ≥ 0. Exponent :math:`p` of the CFL ramp; 0 holds the CFL at ``cfl0``.
   * - ``steady.ser_max_growth``
     - ``2``
     - Finite, ≥ 1. Largest CFL growth factor per iteration.
   * - ``steady.dtau_floor``
     - ``0.1``
     - Finite, ≥ 0. The local pseudo-time rate is kept at or above this fraction of the level's fastest convective
       rate, :math:`U_{\max} / \min(\Delta x, \Delta y)`, so a cell at rest steps at most ``1/dtau_floor`` times
       as the fastest cell does (:doc:`solution_algorithm`, local time step). 0 is the plain local step, the form
       before the floor (a cell at rest then steps ``cfl`` / 1e-12 s).
   * - ``steady.probes_file``
     - —
     - A file of probe points, in the format of ``unsteady.probes_file`` (one ``x y h`` per line, m, :math:`h` > 0
       the height above the ground; the same choice of cell and the same aborts). The values of
       :math:`u, v, w, \theta, k` before the first iteration and after every iteration of level 0 go to
       ``<io.plot_file>_steady_probes.csv``, whose first column is the run's iteration count; a restart keeps its
       rows up to the checkpoint's iteration. The coarse levels of grid sequencing write no rows. A deck with the
       blend (``convection.hybrid_sigma_max``) cannot restart, so it cannot continue its file either. A row holds five
       numbers of 17 digits per probe (about 110 bytes), so 2500 probes over 1500 iterations make about 0.4 GB. Aborts with
       ``steady.stage = unsteady`` (``unsteady.probes_file`` is that stage's key) and without a stage. The name
       must not be empty.
   * - ``steady.plot_interval``
     - ``0``
     - 0 (off) or ≥ 1. A plotfile (``io.plot_file`` with the iteration number) after every iteration whose number in
       the run's count is a multiple of this value, besides the plotfile at the end of the run; a last iteration
       that is such a multiple is written once. The count goes on across a restart. The iteration does not read the
       key: the last plotfile and the checkpoint are byte for byte those of the run without it. No checkpoint and
       no turbulence plotfile are written at these iterations, so a run stopped from outside leaves the state of
       the last multiple and cannot be restarted from it. The files are not deleted: one of a
       200 × 200 × 53 mesh is about 150 MB. Needs ``io.write_plotfile = 1``. Aborts with grid sequencing
       (``steady.sequencing = 1``), with ``nest.names`` (a joint run), with ``steady.stage = unsteady``
       (``unsteady.plot_interval`` is that stage's key) and without a stage. A one-way patch
       (``bc.nest_parent``) takes it.
   * - ``steady.switch_window``
     - ``20``
     - ≥ 1. Iterations below ``switch_residual`` before a switch to the next stage; no other switch within this many
       iterations of the last one (hysteresis), except the Newton stage's own hand-back.
   * - ``steady.switch_residual``
     - ``1e-4``
     - > 0 and ≤ 1. Relative residual at which the Newton stage starts.
   * - ``steady.switch_back_growth``
     - ``10``
     - Finite, > 1. Residual growth over a window that returns the run to the previous stage.
   * - ``steady.switch_monitor_tol``
     - ``1e-2``
     - 0 (off), or > 0 and < 1. The switch to Newton also needs every monitor to have changed by at most this fraction
       of max(\|value\|, scale) over the window.
   * - ``steady.newton_fallback_failures``
     - ``2``
     - Integer, ≥ 1. Consecutive failed Newton steps (every retry used) after which the run goes back to SIMPLEC.
       After three such fallbacks the run stays in SIMPLEC.
   * - ``steady.newton_cfl_max``
     - ``128``
     - Finite, ≥ ``steady.cfl_max`` (with ``simplec_newton``). The Newton stage's CFL cap: from ``steady.cfl_max`` the
       CFL is multiplied by ``steady.ser_max_growth`` per accepted step up to this cap, then (with
       ``steady.newton_dtau_inf_at_cap = 1``) :math:`\Delta\tau` is infinite. The preconditioner of an infinite
       :math:`\Delta\tau` uses this CFL.
   * - ``steady.sweep``
     - ``lusgs`` (CPU build), ``zjacobi`` (GPU build)
     - ``zjacobi`` (z-line Jacobi) or ``lusgs`` (line LU-SGS). The default depends on the build (the sweep and
       CFL-cap study on Askervein, :doc:`results`): a GPU build keeps ``zjacobi`` until the sweeps are measured on H100.
       ``zjacobi`` reproduces the solver used before line LU-SGS became the CPU default. A restart takes the current default, not the sweep of the run
       that wrote the checkpoint: give ``steady.sweep = zjacobi`` to continue a run that used the old default. The
       ``steady.line_*`` keys need ``lusgs``, so a deck that gives them should also give ``steady.sweep``.
   * - ``steady.zline_sweeps``
     - ``2``
     - Sweeps per iteration: 2 to 100 with ``zjacobi``, 1 to 100 with ``lusgs``. With ``zjacobi`` the stable CFL
       grows with the sweeps: 0.9 with 2 (the default), 2.4 with 4, 3.7 with 8, 6.1 with 16 (a Fourier analysis,
       :doc:`results`). The ``zjacobi`` default cap of 10 is above the 2-sweep value; see :doc:`results` for the
       runs that set it.
   * - ``steady.line_ghosts``
     - ``lagged``
     - ``lagged`` or ``zero``; ``lusgs`` only. ``lagged``: neighbours across a box face take the previous pass's
       values. ``zero``: each box sweeps on its own, without communication.
   * - ``steady.line_overlap``
     - ``0``
     - Integer from 0 to 8, and at most the narrowest box width (on every hierarchy level with grid sequencing);
       > 0 only with ``line_ghosts = zero``. Columns by which each box's swept region is grown.
   * - ``steady.line_order``
     - ``sequential``
     - ``sequential`` or ``diagonal``; ``lusgs`` only. ``diagonal`` runs one column per GPU thread with the same
       result.
   * - ``steady.line_alternate``
     - ``0``
     - 0 or 1; ``lusgs`` only, with ``zline_sweeps`` ≥ 2. 1 reverses the y direction on every second sweep.
   * - ``steady.sequencing``
     - ``0``
     - 0 or 1. 1: grid sequencing over the ``mesh.hierarchy_levels`` levels (:doc:`solution_algorithm`). Needs
       ``mesh.hierarchy_levels`` ≥ 2 and at least 2 cells in x and y on the coarsest level. ``init.*`` then acts on
       the coarsest level only, and ``steady.max_iterations`` applies to each level. On a restart the coarse levels
       are skipped and the ``steady.sequencing*`` keys have no effect (the log says so).
   * - ``steady.sequencing_drop_orders``
     - ``2``
     - Finite, > 0 and ≤ ``steady.residual_drop_orders``; with ``sequencing = 1`` only. A coarse level stops once
       every residual is this many orders below its reference, or below ``steady.residual_tol``.
   * - ``steady.sequencing_monitor_tol``
     - ``0`` (off)
     - 0, or finite, > 0 and < 1; with ``sequencing = 1`` only. A coarse level also stops once every monitor changed
       by at most this fraction over ``steady.monitor_window`` iterations.
   * - ``steady.sequencing_hold``
     - ``0``
     - 0 or 1; with ``sequencing = 1`` only. 0: the seeded levels (all but the coarsest) skip the reference hold and
       ramp the CFL from their first iteration. 1: every level holds the CFL at ``steady.cfl0`` for its first
       ``steady.residual_ref_iterations`` iterations. A restart keeps the setting of the checkpoint.
   * - ``steady.sequencing_cfl_start``
     - ``cfl0``
     - ``cfl0`` or ``previous``; with ``sequencing = 1`` only. The CFL of a seeded level's first iteration:
       ``steady.cfl0``, or the CFL the previous level reached (at least ``steady.cfl0``). ``previous`` needs
       ``steady.sequencing_hold = 0``.
   * - ``steady.machine``
     - ``local``
     - ``local``, ``kestrel-cpu`` or ``kestrel-gpu``: allocation-unit rate (0, 10, 100 AU per node-hour).
   * - ``steady.nodes``
     - ``1``
     - ≥ 1. Nodes of the run, for the allocation units.
   * - ``steady.newton_gmres_restart``
     - ``30``
     - Integer from 5 to 200. GMRES restart length of the Newton step.
   * - ``steady.newton_fd_eps_scale``
     - :math:`\sqrt{\epsilon_\mathrm{mach}}`
     - ≥ :math:`\epsilon_\mathrm{mach}^{3/4}` and ≤ 1e-2. Relative step of the Jacobian–vector product.
   * - ``steady.newton_krylov_rtol``
     - ``1e-2``
     - > 0 and < 1. GMRES tolerance in each Newton step.
   * - ``steady.newton_mem_budget_gb``
     - ``70``
     - > 0 and ≤ 80. Krylov memory per rank (GB); the run stops if the estimate exceeds it.
   * - ``steady.newton_gmres_max_iters``
     - ``2000``
     - Integer, ≥ 1. GMRES iteration limit of one Newton step (all restarts). A solve that reaches it is unconverged;
       its update goes through the usual usability rule.
   * - ``steady.newton_preconditioner``
     - ``simplec``
     - ``identity`` or ``simplec``; any other value aborts and names the key. The preconditioner of each GMRES
       solve of the Newton step (:doc:`solution_algorithm`). ``simplec``: one SIMPLEC iteration with
       ``steady.sweep`` and ``steady.zline_sweeps``. ``identity``: none.
   * - ``steady.newton_armijo_c``
     - ``1e-4``
     - > 0 and < 0.5. Armijo constant :math:`c` of the continuation's line search.
   * - ``steady.newton_backtrack``
     - ``0.5``
     - > 0 and < 1. Backtracking factor :math:`\beta`: :math:`\lambda = 1, \beta, \beta^2, \ldots`
   * - ``steady.newton_lambda_min``
     - ``1e-2``
     - > 0 and < 1. The smallest :math:`\lambda` tried; below it the attempt is rejected.
   * - ``steady.newton_cfl_cut``
     - ``0.25``
     - > 0 and < 1. A rejected or skipped attempt multiplies the CFL by this factor (from infinite
       :math:`\Delta\tau`: ``steady.newton_cfl_max`` times it) and retries.
   * - ``steady.newton_max_retries``
     - ``4``
     - Integer, ≥ 1. Retries of one continuation step; after the last the step returns *failed*.
   * - ``steady.newton_dtau_inf_at_cap``
     - ``1``
     - 0 or 1. 1: once the CFL reaches ``steady.newton_cfl_max``, the next steps run without a pseudo-time term
       (:math:`D = 0`, plain Newton) until an attempt fails. 0: the CFL stays at the cap.
   * - ``steady.newton_ptc_growth``
     - ``1``
     - Finite, ≥ 1. At a finite :math:`\Delta\tau`, when no :math:`\lambda` meets the Armijo condition, accept the
       full step if :math:`|R|` grows by at most this factor. 1: off. Not used at infinite :math:`\Delta\tau`.

The ``steady.newton_*`` and ``steady.switch_*`` keys are read with ``steady.stage = simplec_newton``; with
``simplec`` they abort as keys with no effect. Their defaults are provisional. The last seven rows are the pseudo-transient
continuation of :doc:`solution_algorithm`. In the Newton stage its CFL ramps from ``steady.cfl_max`` to
``steady.newton_cfl_max`` with the SER keys; the SER law's residual term takes ``steady.newton_cfl_max`` as its
starting CFL, so ``steady.ser_exponent`` rarely limits the ramp there.

``unsteady``
------------

See :ref:`time-driver`. Read with ``steady.stage = unsteady``; without it every ``unsteady.*`` key aborts as a key
with no effect. In an unsteady run the steady stop does not apply, so ``steady.max_iterations``,
``steady.residual_drop_orders``, ``steady.monitor_rel_tol``, ``steady.monitor_window``, ``steady.confidence``,
``steady.confidence_height`` and ``io.iteration_log`` abort as keys with no effect; ``steady.residual_tol`` is the
floor of the inner stop. ``steady.residual_ref_iterations`` sets how many inner iterations, counted over the run,
hold the CFL at ``steady.cfl0``; the other ``steady.*`` keys of the SIMPLEC stage act as in a steady run.
``steady.sequencing = 1``, ``convection.hybrid_sigma_max`` > 0, ``turb.nut_relax_end`` > 0 and an immersed ground
(``terrain.representation = immersed_forcing`` or ``hybrid``) are not supported yet and abort.
A run may start from a steady checkpoint (``io.restart``): its physical time starts at 0 and the driver's history
(CFL, residual reference, hold) continues from the checkpoint (:ref:`time-driver`). From a checkpoint of an unsteady
run it continues that run: its time, step count and averages. The outputs (averages, probes, plotfiles and checkpoints
during the run) and the restart are described in :ref:`unsteady-outputs`.

.. list-table::
   :header-rows: 1
   :widths: 34 12 54

   * - Input
     - Default
     - Range and meaning
   * - ``unsteady.stop_time``
     - —
     - Required; finite and > 0 (s). The physical time the run ends at; the last step is shortened to end there.
   * - ``unsteady.dt``
     - —
     - Finite and > 0 with a finite 1/dt (s). The physical step. Required unless ``unsteady.cfl`` > 0; refused with it.
       The last step takes the time left when that is within 0.1 % of dt.
   * - ``unsteady.cfl``
     - ``0``
     - 0 (use ``unsteady.dt``) or finite and > 0. The target convective CFL: each step's :math:`\Delta t` is this
       times the inverse of the largest convective rate over the cells. A field at rest has no such rate and stops
       the run at the first step.
   * - ``unsteady.inner_drop_orders``
     - ``3``
     - Finite, > 0 and ≤ 15. A step ends when every scaled residual is at or below :math:`10^{-d}` times its value at
       the step's start, or below ``steady.residual_tol``. 3 keeps the algebraic error below the time error when the
       inner iteration converges slowly; 1 does not (:ref:`time-driver`).
   * - ``unsteady.max_inner``
     - ``50``
     - ≥ 1. Inner iterations of a step at most; a step that reaches it is reported and the run goes on (it does not
       fail the run).
   * - ``unsteady.average_start``
     - ``0``
     - Finite, ≥ 0 and < ``unsteady.stop_time`` (s). The running mean and variance of :math:`u, v, w, \theta, k`
       (cell-centred) are taken over the time after it, each step weighted by its part after this time. They are in
       every plotfile as ``u_mean`` … ``tke_mean`` and ``u_var`` … ``tke_var`` (0 before any time is averaged). A
       restart must give the checkpoint's value.
   * - ``unsteady.plot_interval``
     - ``0``
     - ≥ 0. A plotfile after every so many physical steps, counted from the run's start (a restart counts on), and
       the final one at the end. 0: the final one only. Needs ``io.write_plotfile = 1``. The plotfiles are numbered
       by the total of inner iterations, as the final one.
   * - ``unsteady.checkpoint_interval``
     - ``0``
     - ≥ 0. A checkpoint after every so many physical steps, as ``unsteady.plot_interval``, and the final one at the
       end. Needs ``io.write_checkpoint = 1``. A run that diverges writes no final checkpoint.
   * - ``unsteady.probes_file``
     - —
     - A file of probe points, one ``x y h`` per line (m; ``#`` starts a comment), :math:`h` > 0 the height above the
       ground. Each probe takes the cell of its column whose centre is nearest :math:`h` (the lower one on a tie);
       a point outside the domain or above the column's top aborts. The values of :math:`u, v, w, \theta, k` at the
       start and after each step go to ``<io.plot_file>_probes.csv``; a restart keeps its rows up to the
       checkpoint's time.

``simplec``
-----------

See :doc:`solution_algorithm`. Read with ``steady.stage = simplec`` or ``simplec_newton``.

.. list-table::
   :header-rows: 1
   :widths: 34 14 52

   * - Input
     - Default
     - Range and meaning
   * - ``simplec.pressure_reltol``
     - ``1e-3``
     - ≥ 10 machine epsilon and < 1: relative tolerance of the pressure-correction solve. Looser values can be
       unstable in stratified flow.
   * - ``simplec.alpha_p``
     - ``1``
     - > 0 and ≤ 1: pressure under-relaxation.
   * - ``simplec.rotation_relax``
     - ``0.3``
     - > 0 and ≤ 1: step of the point-implicit rotation, in inertial times. 1 often converges faster (the hill
       cases use it).
   * - ``simplec.w_vnn_cap``
     - ``0`` (off)
     - 0, or finite and ≥ 16: the cap :math:`V` on the vertical VNN number of the :math:`w` rows. Changes the path,
       not the answer. May change across a restart.
   * - ``simplec.w_vnn_cap_slope_margin``
     - ``4``
     - 0 (off), or finite and ≥ 1; refused unless ``simplec.w_vnn_cap`` > 0. The safety factor :math:`s` that lowers the
       cap on sloping ground so the pressure operator stays definite (:doc:`solution_algorithm`). 0 is the cap of
       #32, which can stall where thin cells meet steep slopes; the run then warns over terrain when the mesh
       aspect ratio is above the tested 50.78. Changes the path, not the answer. May change across a restart.
   * - ``simplec.theta``
     - ``solve``
     - ``solve``, ``frozen`` or ``frozen_buoyant``. ``frozen``: θ is the inflow profile's θ by height above the ground on every sequenced
       level (the steady column's θ with ``init.first_guess = column`` and a non-neutral ``init.column_stability``)
       and is not solved (in a canopy with ``canopy.heat_frozen = blend``, blended towards the leaves' θ,
       :doc:`canopy`); the momentum equations carry no buoyancy force, the closure keeps :math:`N^2`
       (:doc:`solution_algorithm`, prescribed potential temperature). Needs grid sequencing (``steady.sequencing = 1``,
       ``mesh.hierarchy_levels`` > 1) or ``init.first_guess = nest``. A patch (``init.first_guess = nest``) holds the
       θ of its parent run (``bc.nest_parent``), interpolated, whether the parent solved θ or held it; a nest of
       ``nest.names`` holds the θ it starts from (the outer domain's, interpolated). Refused with
       ``steady.stage = simplec_newton``, with ``io.restart``, and in a patch with ``steady.stage = unsteady``.
       With ``frozen``, ``theta`` in ``bc.rayleigh_fields`` and ``bc.zhi_theta_grad`` have no effect, and in a
       patch with ``nest`` faces on its four sides ``bc.theta_profile`` is not used.
       ``frozen_buoyant``: θ is held as with ``frozen``, and the :math:`w` equation keeps the buoyancy force of the
       held field, :math:`g(\theta - \theta_\mathrm{ref})/\theta_0` (:doc:`solution_algorithm`, prescribed potential
       temperature). Needs ``init.first_guess = nest`` (a patch that holds its parent's θ) and
       ``forcing.gravity`` > 0; refused elsewhere (the nests of ``nest.names`` included), with the ``abl.*``
       presets and with ``bc.theta_ref_height = above_ground``. Every limit of ``frozen`` holds. The run prints a
       line when the force is kept.
       :math:`\theta_\mathrm{ref}` is ``bc.theta_profile`` (``bc.theta_ref_height``), which this option does use in
       a patch with four ``nest`` faces: give the patch the parent's mean sounding.

``solver``
----------

See :doc:`solution_algorithm`. Read when ``init.first_guess`` is not ``none`` or with the SIMPLEC stage; refused
otherwise.

.. list-table::
   :header-rows: 1
   :widths: 30 14 56

   * - Input
     - Default
     - Range and meaning
   * - ``solver.poisson_backend``
     - ``gmres_mlmg``
     - ``gmres_mlmg`` (GMRES with multigrid), ``mlmg`` (multigrid alone) or ``gmres_fft`` (ERF's operator with an
       FFT preconditioner).
   * - ``solver.poisson_reltol``
     - ``1e-10`` (``1e-5`` single)
     - ≥ 10 machine epsilon and < 1. Converged when the residual is below this fraction of the initial one. In
       single precision the rounding floor of the residual is about :math:`\varepsilon N_z^2/2`
       (:math:`\varepsilon` the machine epsilon, :math:`N_z` the vertical cells; 2e-4 on 64 layers), so the default
       1e-5 lies below it once :math:`N_z` > 13; use about :math:`4\varepsilon N_z^2` there.
   * - ``solver.poisson_abstol``
     - ``0``
     - Finite, ≥ 0. Converged when the residual is below this value.
   * - ``solver.poisson_max_iter``
     - ``200``
     - ≥ 1. GMRES iterations, or multigrid cycles with ``mlmg``; the run stops when it is reached.
   * - ``solver.poisson_restart``
     - ``50``
     - ≥ 1. GMRES restart length; not with ``mlmg``.
   * - ``solver.poisson_precond``
     - ``fft``
     - ``fft`` or ``none``; only with ``gmres_fft``.
   * - ``solver.poisson_verbose``
     - ``0``
     - ≥ 0. 1 prints each solve; 2 also prints the residual at each GMRES restart.

``io``
------

.. list-table::
   :header-rows: 1
   :widths: 24 12 64

   * - Input
     - Default
     - Range and meaning
   * - ``io.plot_file``
     - ``plt``
     - Plotfile prefix; not empty.
   * - ``io.chk_file``
     - ``chk``
     - Checkpoint prefix; not empty.
   * - ``io.write_plotfile``
     - ``1``
     - 0 or 1: write the plotfile at the end of the run.
   * - ``io.write_checkpoint``
     - ``1``
     - 0 or 1: write the checkpoint at the end of the run (and, in an unsteady run, every
       ``unsteady.checkpoint_interval`` steps).
   * - ``io.turb_plot_file``
     - none
     - Prefix of the turbulence plotfile with ERF's variable names (:doc:`output`). Needs the SIMPLEC stage.
   * - ``io.iteration_log``
     - ``table``
     - ``table`` or ``full``: the per-iteration log (:doc:`output`). ``table``: aligned columns (iteration, CFL,
       line solver, the u, v, w, tke, theta and p residuals, r). ``full``: one ``steer: it`` line per row with
       every diagnostic (the log before this input).
   * - ``io.column_guess_file``
     - ``column_guess.dat``
     - Not empty. The file the converged column's table (``z u v theta k``, full precision) is written to, on the
       I/O rank; it reads back as a ``bc.inflow_file``. A table that cannot be written gives a warning, not a stop.
       Refused without ``init.first_guess = column`` (no effect).
   * - ``io.restart``
     - none
     - Checkpoint directory to restart from (:doc:`running`). A run that would write a checkpoint into this
       directory (``io.chk_file`` and the step give the same directory, however the paths are spelled) stops.

``nest``
--------

Nests: finer meshes inside the domain, run in the same process after the outer domain (:doc:`initial_conditions`).
A nest has no deck of its own: it takes every other key from the outer deck. Its derived settings are refinement
2 2 1, the outer z-levels and ``mesh.max_grid_size``, one grid level, the four lateral faces ``nest`` with the outer
run's final checkpoint as ``bc.nest_parent`` (``periodic`` across a periodic outer direction the nest spans whole),
``init.first_guess = nest`` (of the other ``init.*`` keys only ``init.projection``, ``init.alpha_h`` and ``init.alpha_v`` apply), no grid sequencing, no sponge, the outer
Rayleigh layer without u, v and k, no ``steady.probes_file``, and ``io.plot_file``, ``io.chk_file`` and
``io.turb_plot_file`` with ``_<name>`` appended. An Agnesi hill stays at the outer domain's centre, and the forcing is
the outer run's final forcing.

.. list-table::
   :header-rows: 1
   :widths: 26 12 62

   * - Input
     - Default
     - Range and meaning
   * - ``nest.names``
     - none
     - Names of the nests, each once: a letter, then letters, digits or ``_``; not ``names``, ``feedback``, ``feedback_factor``, ``feedback_flux`` or ``damping``. With nests the outer
       deck needs ``steady.stage = simplec`` or ``simplec_newton`` and ``io.write_checkpoint = 1``; buildings are
       refused, and so is ``terrain.smoothing = 1`` over terrain other than ``flat``.
       The nests run only if the outer domain reaches steady; STEER stops with an error after the nests if one did
       not (with ``nest.feedback`` other than ``none``, after the joint run).
   * - ``nest.<name>.lo``
     - required
     - Two finite values ``x y`` (m): the nest's low corner, on the outer cell faces, at least 2 outer cells inside
       each non-periodic outer face (within 1e-4 cells; moved onto the face). Nests may touch, not overlap; a nest
       may not cover the whole outer domain in x and y.
   * - ``nest.<name>.hi``
     - required
     - Two finite values ``x y`` (m): the high corner, above ``nest.<name>.lo``, on the outer cell faces, at least
       2 outer cells inside each non-periodic outer face.
   * - ``nest.feedback``
     - ``none``
     - ``none``, ``defect``, ``relax``, ``relax_consistent`` or ``inject``. ``none``: one way, the nests after the
       outer domain.
       ``defect``: after the one-way runs, the outer domain and every nest iterate together in memory, the nests'
       faces taking the outer field and the outer domain taking the nests' solution over their footprints through
       a defect source (:ref:`two-way-nests`). ``relax``: the same joint run, with a relaxation of the outer domain
       towards the nests' solution over their footprints in place of the defect source (:ref:`two-way-relax`).
       ``relax_consistent``: ``relax`` with :math:`w\,R_c(q^*)` subtracted, the outer residual of the restricted
       nests weighted by the relaxation's weight, so that the restricted nests' state satisfies the outer rows
       pointwise where the weight is 1 (:ref:`two-way-relax-consistent`).
       ``inject``: the same joint run, with the outer state moved towards the restricted nests over their
       footprints at each exchange and held there as data through the outer iteration (:ref:`two-way-inject`).
       Given only with ``nest.names`` (any value). ``defect``, ``relax``, ``relax_consistent`` and ``inject`` are
       refused with
       ``steady.stage = simplec_newton``, with ``u``, ``v`` or ``tke`` in
       ``bc.rayleigh_fields`` (unless ``nest.damping = outer``), and when an odd ``mesh.max_grid_size`` splits a nest into boxes with an odd number of
       cells in x or y, or when a nest spans fewer than 5 outer cells in a non-periodic x or y (the source keeps 2
       cells from each face). ``inject`` is also refused with ``solver.poisson_backend = mlmg`` (its operator has no
       held cells) and with a nest across a periodic x or y (the held region would cut the outer fluid in two).
       With ``bc.sponge_width`` > 0 the run prints a note: the nests have no side sponge.
       With ``defect`` the one-way nest runs already use the joint run's coordinate surfaces, so they differ from
       a ``none`` run's (the same holds for ``relax``, ``relax_consistent`` and ``inject``). ``steady.max_iterations`` also caps the joint exchanges,
       counted over the run; ``io.restart`` with a joint run's checkpoint continues the joint run
       (:ref:`two-way-nests`, Restart). The joint run is steady when every domain is steady and the feedback has
       settled over the outer domain's ``steady.monitor_window`` exchanges to its ``steady.monitor_rel_tol``;
       otherwise it stops with an error.
   * - ``nest.feedback_factor``
     - 0.5 (1 with ``relax_consistent``)
     - Dimensionless; given only with ``nest.feedback = relax``, ``relax_consistent`` or ``inject``, once. With
       ``relax`` and ``relax_consistent``: finite, > 0,
       the relaxation's rate over the advection rate, :math:`f` in :math:`c = w(s)\, f\, U / \Delta x`, :math:`U`
       the nest's mean horizontal speed and :math:`\Delta x` the smaller of the outer :math:`\Delta x, \Delta y`
       (:ref:`two-way-relax`). With ``relax`` a larger factor holds the outer domain closer to the nest under it, but
       does not by itself bring either domain closer to a fine run (:ref:`two-way-relax`, Results); its default was 1
       in earlier versions, and ``nest.feedback_factor = 1`` keeps that answer. With
       ``relax_consistent`` the restricted nests satisfy the outer rows where the weight is 1 at any factor; the factor
       sets the rate on the margin and the iteration (:ref:`two-way-relax-consistent`). With ``inject``: finite,
       > 0 and <= 1, the fraction :math:`\omega` of the way the outer state moves towards the restricted nests at
       each exchange (:ref:`two-way-inject`); 1 replaces it fully. A smaller factor takes more exchanges to the same
       state; 0.75 and 1 did not reach steady on the canonical hill (:ref:`two-way-inject`, Results).

       For all three, the joint record holds the value. A restart uses the deck's value or the default; where that
       differs from the record's, the joint stop test's window fills again and the log gives both values
       (:ref:`two-way-nests`, Restart).
   * - ``nest.feedback_flux``
     - ``outer``
     - ``outer`` or ``nest``. ``outer``: the outer row just outside each nest's source region keeps the outer
       scheme's flux of the restricted nest state through the region's lateral faces. ``nest``: that row takes the
       nests' own fluxes through those faces, summed over the nest faces (the conservative variant,
       :ref:`Conservative faces <conservative-faces>`); it costs one more nest residual per exchange. Given only with
       ``nest.feedback = defect``, once.
   * - ``nest.damping``
     - ``w_theta``
     - ``w_theta`` or ``outer``. ``w_theta``: the nests' Rayleigh layer damps w and θ only, whatever
       ``bc.rayleigh_fields`` names. ``outer``: the nests keep the outer deck's ``bc.rayleigh_fields``, so the layer
       damps u, v and k towards the ``bc.inflow_*`` profile in the nests as in the outer domain over their footprints
       (a flat, horizontally uniform ABL with a column table, ``Tests/Canonical_RANS/Nests_Flat_ABL``). Given only
       with ``nest.names``, once, with one value; ``outer`` is refused without a layer on u, v or tke
       (``bc.rayleigh_zdamp`` > 0, ``bc.rayleigh_dampcoef`` > 0 and ``u``, ``v`` or ``tke`` in
       ``bc.rayleigh_fields``). Tested on flat ground only.

``refavg`` (reference-averaging tool)
-------------------------------------

The separate tool ``steer_refavg`` (:doc:`references`) reads only the ``refavg`` namespace.

.. list-table::
   :header-rows: 1
   :widths: 26 12 62

   * - Input
     - Default
     - Range and meaning
   * - ``refavg.plotfiles``
     - required
     - At least 3 single-level plotfiles with the same variables, domain and box layout, in increasing time.
   * - ``refavg.output``
     - required
     - Archive directory to create; must not exist.
   * - ``refavg.case``
     - required
     - Case name, one word.
   * - ``refavg.erf_sha``
     - required
     - Full 40-character ERF commit, lower-case hexadecimal.
   * - ``refavg.machine``
     - ``local``
     - ``kestrel-cpu``, ``kestrel-gpu`` or ``local``.
   * - ``refavg.nodes``
     - ``1``
     - ≥ 1.
   * - ``refavg.ranks``
     - ``1``
     - ≥ 1. MPI ranks (CPU) or GPUs of the run.
   * - ``refavg.wall_seconds``
     - ``0``
     - Finite, ≥ 0.
   * - ``refavg.inputs_files``
     - none
     - Files to copy into the archive; each must exist, with distinct names.
   * - ``refavg.verify``
     - none
     - Instead of building, check this archive and print its metadata. The other keys are then refused.
