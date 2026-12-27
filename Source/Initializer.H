#ifndef STEER_INITIALIZER_H_
#define STEER_INITIALIZER_H_

// The mass-consistent initializer, WindNinja-style, with
// FastWindTerrain's semantics for the anisotropy: a first guess u0 from the
// inflow profile by height above the ground (w_0 = 0, no flux through the ground), made divergence-free by a
// variational correction
//
//   div(Sigma grad lambda) = div(u0),   Sigma = diag(alpha_h^2, alpha_h^2, alpha_v^2),
//   u = u0 - Sigma grad lambda,
//
// solved by the Poisson layer (Poisson.H) with lambda = 0 on the inflow and
// outflow faces (FastWindTerrain's "flowthrough" choice: the open faces take
// the correction's normal component), zero flux through the ground, the
// walls and the top, and periodic where the geometry is. The first guess has
// w_0 = 0 except on the ground faces, which carry no flux (Omega_0 = 0 there,
// w_0 = u_0 dz/dx + v_0 dz/dy): the correction's ground flux is zero, so the
// no-penetration constraint of Sherman's problem enters through u_0. alpha is a transmissivity, not a penalty:
// a smaller alpha_v means less vertical adjustment, so the flow goes around
// steep terrain rather than over it. With alpha_h = alpha_v = 1 the
// correction is the plain projection of the Poisson layer, bit for bit.
//
// The rest of the state: theta = theta_ref(z) (bc.theta_profile, the
// sounding, by absolute height); k the profile's equilibrium value at the
// height above the ground, decaying as exp(-(h - z_i)/z_i) above z_i =
// init.k_decay_height (none when 0); p' = 0 (theta is the reference itself,
// so the hydrostatic p' = -int_z^top g (theta - theta_ref)/theta_0 dz vanishes).
//
// Optional O'Brien (1970) column correction, applied to u0 before the
// projection as FastWindTerrain does: Omega from the column continuity of
// (a_x u0, a_y v0) from the ground up, the top residual E removed with the
// weight (height above the ground / column depth)^2 (FastWindTerrain weights
// by the face index, the same on its uniform layers), so w0 vanishes at the top exactly and the
// near-ground w0 is the kinematic one; the projection then starts from a
// field whose divergence is only the removed residual.
//
// Inputs (init.*):
//   first_guess     none | profile | column | nest (none: the state stays at rest; column: ColumnGuess.H;
//                   nest: the parent's field, Nests.H)
//   z_agl_min       floor on the height above the ground the profile is evaluated at (m, >= 0; 0)
//   alpha_h         horizontal transmissivity (> 0; 1)
//   alpha_v         vertical transmissivity (> 0; 1)
//   k_decay_height  z_i of the k decay (m, >= 0; 0: no decay)
//   obrien          0 | 1 (0)
//   projection      0 | 1 (1): the mass-consistent correction of the first guess
//   column_*        the 1-D column of first_guess = column (InitOptions below, ColumnGuess.H)
// The profile and the sounding are bc.inflow_* and bc.theta_profile
// (BoundaryConditions.H), the solver controls solver.poisson_*; the keys
// other than first_guess have no effect with first_guess = none and are
// refused then, as are the column_* keys without first_guess = column and
// z_agl_min, k_decay_height and obrien with first_guess = nest.

#include "BoundaryConditions.H"
#include "InflowProfile.H"
#include "Mesh.H"
#include "Poisson.H"
#include "State.H"

#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>

#include <string>
#include <vector>

namespace steer {

struct InitOptions
{
    //! nest: the parent run of a nested patch (bc.nest_parent, NestParent.H),
    //! interpolated at r r 1 (bc.nest_ratio), then the correction below.
    enum class FirstGuess { none, profile, column, nest };
    //! init.column_stability: how the column's surface sets theta (ColumnGuess.H): a Monin-Obukhov length
    //! (mol, the default; init.column_mol = 0 is neutral, theta held at the sounding), the surface heat
    //! flux (heat_flux: bc.surface_heat_flux), a surface temperature (surface_temperature) or a surface temperature
    //! that changes at a rate from init.column_surface_theta (surface_cooling, time-marching only). Forms of
    //! amrTerrain's 1-D column solver.
    enum class ColumnStability { mol, heat_flux, surface_temperature, surface_cooling };
    //! init.column_wall_k: the first cell's k in the time-marching column (ColumnGuess.H): held at the surface
    //! layer's wall value (fixed, the default; the steady column and the 3-D wall model always do this), or solved
    //! with the k equation of the other cells and no k flux through the ground (solved, init.column_time > 0 only).
    enum class ColumnWallK { fixed, solved };
    //! init.column_finish: what the time-marching column does at init.column_time (ColumnGuess.H): nothing (none,
    //! the default: the table is the state at that time), or hold theta and the surface temperature there and solve
    //! u, v and k to steady state (hold_theta).
    enum class ColumnFinish { none, hold_theta };
    FirstGuess first_guess{FirstGuess::none};
    //! init.projection (0 or 1): the mass-consistent correction of the first
    //! guess; 0 keeps the first guess as it is (the stage's own pressure
    //! correction then removes the divergence).
    bool projection{true};
    //! init.first_guess = column: the 1-D column's convergence tolerance
    //! (the largest scaled change over one backward Euler step, > 0) and its
    //! iteration limit (>= 1); ColumnGuess.H.
    amrex::Real column_tol{amrex::Real(1.0e-8)};
    int column_max_iterations{5000};
    ColumnStability column_stability{ColumnStability::mol};
    amrex::Real column_mol{0};             //!< init.column_mol (m): 0 neutral, else |L| >= 1
    amrex::Real column_surface_theta{0};   //!< init.column_surface_theta (K, > 0), surface_temperature and surface_cooling
    //! init.column_cooling_rate (K/h, finite, non-zero; negative cools): surface_cooling's rate of change of the
    //! surface temperature from init.column_surface_theta. 0: not given (found from init.column_mol instead).
    amrex::Real column_cooling_rate{0};
    //! init.column_target_u, _v (m/s; both 0: off) at init.column_target_height (m, > 0 when on): the forcing is
    //! adjusted until the column's wind there is this one (ColumnGuess.H).
    amrex::Real column_target_u{0}, column_target_v{0}, column_target_height{0};
    //! init.column_rib_max (> 0), init.column_rib_min (< 0): the bounds of the bulk Richardson number of the
    //! stratified column's surface solve (ERF's +-4, ERF_MOSTStress.H); Businger-Dyer's stable side is further
    //! capped at 0.19, below its 0.2 limit (ColumnSurface.H column_surface_most).
    amrex::Real column_rib_max{4}, column_rib_min{-4};
    //! init.column_time (s, >= 0; 0: the steady column, the default) and init.column_dt (s, > 0): the column's
    //! time-marching mode, backward Euler steps of column_dt in physical time to column_time (ColumnGuess.H), the
    //! form of ERF's near-1-D column for a stratified column that has no steady state.
    amrex::Real column_time{0}, column_dt{1};
    //! init.column_stop_theta (K, > 0 when given; 0: not given): the unstable time-marching column (mol with
    //! init.column_mol < 0, init.column_finish = hold_theta) ends its march at the first step whose first-cell theta (the air
    //! nearest the ground) reaches this value, before init.column_time, which is then the longest march (ColumnGuess.H).
    amrex::Real column_stop_theta{0};
    ColumnWallK column_wall_k{ColumnWallK::fixed};
    ColumnFinish column_finish{ColumnFinish::none};
    //! init.column_z0 (m, > 0 when given): the column's roughness when bc.surface_z0_file gives the 3-D run a map
    //! (ColumnGuess.H); required then, refused without a map (the column takes bc.surface_z0). 0: not given.
    amrex::Real column_z0{0};
    //! init.column_low_latitude_cutoff (degrees, 0 to 30, default 5): below it in |forcing.latitude| the column has
    //! no Coriolis term and is driven by its velocity sponge (ColumnSponge.H); 0: Coriolis at every latitude.
    amrex::Real column_low_latitude_cutoff{5};
    //! init.column_velocity_sponge_height (m above the ground, > 0 when given; 0: no sponge) and
    //! init.column_velocity_sponge_timescale (s, > 0, default 60): at and above the height the column's u and v relax
    //! to the geostrophic wind at 1/timescale (ColumnSponge.H).
    amrex::Real column_velocity_sponge_height{0}, column_velocity_sponge_timescale{60};
    amrex::Real z_agl_min{0};
    amrex::Real alpha_h{1};
    amrex::Real alpha_v{1};
    amrex::Real k_decay_height{0};
    bool obrien{false};
    //! init.slope_wind_file: a slope wind added to the first guess, or to a checkpoint's wind, before the
    //! adjustment ("": none); SlopeWind.H.
    std::string slope_wind_file;
    //! The init.* keys given.
    std::vector<std::string> given;
};

//! Read init.*; aborts, naming the key, on a bad value.
InitOptions read_init_options ();
//! Range and consistency checks, each message naming init.<key>.
std::vector<std::string> check_init_options (const InitOptions& opt);

//! The Poisson boundary types of the correction for these face types:
//! Dirichlet (lambda = 0) on inflow and outflow faces, Neumann elsewhere,
//! periodic where the geometry is.
PoissonBC initializer_poisson_bc (const BoundaryInputs& in, const amrex::Geometry& geom);

struct InitResult
{
    PoissonResult poisson;
    //! The back end the projection used: solver.poisson_backend, or gmres_fft
    //! when the split coefficient (alpha_v != alpha_h) needs it.
    std::string poisson_backend;
    bool backend_fallback{false};   //!< true when gmres_fft replaced solver.poisson_backend
    amrex::Real divergence_before{0};   //!< 2-norms of velocity_divergence (1/s)
    amrex::Real divergence_after{0};
    amrex::Real obrien_top_residual{0}; //!< max |Omega_top| the O'Brien pass removed (m/s)
};

//! The Poisson controls of the projection: popt, with backend gmres_fft when
//! alpha_v != alpha_h (back end B has no split z-face coefficient).
PoissonOptions initializer_poisson_options (const InitOptions& opt, const PoissonOptions& popt);

//! w on the ground faces set so that the flux through the ground is zero
//! (Omega = 0 there), from u and v with their ghost row below the ground as
//! they are; w elsewhere goes through Omega and back. The correction keeps the
//! ground flux fixed (Neumann), so the first guess must carry u.n = 0 there:
//! first_guess_state calls it, and init.first_guess = nest after the
//! parent's interpolation (whose zero-gradient ghost row below the ground is
//! not the parent's).
void zero_ground_flux (State& q, const Mesh& mesh, const amrex::Geometry& geom);

//! Steps 1-3 alone: the first guess (u0, v0, w0 = 0 or O'Brien), theta, k
//! and p' of q (defined on the mesh's layout, z_phys_nd built); returns the
//! O'Brien top residual (0 without O'Brien). Nothing with first_guess = none.
//! column, when given (first_guess = column), replaces the inflow profile for
//! u, v and k; theta stays the sounding at the absolute height, or with
//! column_theta (a stratified column whose surface the run shares,
//! ColumnGuess.H column_sets_theta) is the column's by height above the ground.
amrex::Real first_guess_state (const InitOptions& opt, const BoundaryInputs& bc, const Mesh& mesh,
                               const amrex::Geometry& geom, State& q, const CoriolisOptions& coriolis = CoriolisOptions{},
                               const InflowProfile* column = nullptr, bool column_theta = false);

//! Fill q (defined on the mesh's layout, z_phys_nd built) with the initial
//! field: the first guess, theta, k and p' as above, then the correction.
//! bc must be valid for geom (BoundaryConditions checks it); popt are the
//! solver controls. lambda, when given, receives the potential (cell-centred,
//! one ghost cell, defined here if empty). The state's ghost cells are not
//! filled (BoundaryConditions::fill_ghosts does that for the solver).
//! Nothing happens with first_guess = none; with opt.projection = 0 the
//! correction is skipped (the divergence of the first guess is reported as
//! both before and after). column: as for first_guess_state.
InitResult initialize_state (const InitOptions& opt, const BoundaryInputs& bc, const PoissonOptions& popt, const Mesh& mesh,
                             const amrex::Geometry& geom, State& q, amrex::MultiFab* lambda = nullptr,
                             const CoriolisOptions& coriolis = CoriolisOptions{}, const InflowProfile* column = nullptr,
                             bool column_theta = false);

//! Step 4 alone, on the first guess already in q (u, v, w at valid points
//! and u, v with one ghost cell for the divergence; theta, k, p' as they
//! are): the correction with opt's alpha_h and alpha_v, or none with
//! opt.projection = 0 (the divergence reported as before and after).
//! initialize_state calls it after first_guess_state; init.first_guess =
//! nest after the parent's interpolation (NestParent.H). lambda: as for
//! initialize_state.
InitResult correct_initial_state (const InitOptions& opt, const BoundaryInputs& bc, const PoissonOptions& popt,
                                  const Mesh& mesh, const amrex::Geometry& geom, State& q, amrex::MultiFab* lambda = nullptr);

//! The O'Brien pass alone (for its test): Omega on the z-faces of q's layout
//! from the column continuity of (u, v) with the top residual removed with
//! (height above the ground / column depth)^2, the heights the node means of
//! z_nd; returns max |Omega_top| before the removal. omega: z-face field, no
//! ghosts needed (defined here if empty). Every box must span the column.
amrex::Real obrien_omega (const amrex::MultiFab& u, const amrex::MultiFab& v, const amrex::MultiFab& z_nd, const Mesh& mesh,
                          const amrex::Geometry& geom, amrex::MultiFab& omega);

} // namespace steer

#endif
