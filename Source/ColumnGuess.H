#ifndef STEER_COLUMNGUESS_H_
#define STEER_COLUMNGUESS_H_

// The converged-column first guess (init.first_guess =
// column): the deck's horizontally uniform column is solved as a 1-D
// problem on the deck's vertical grid and its converged u, v, theta and k
// profiles are returned as a table by height above the ground. The
// application turns the table into an InflowProfile and hands it to the
// initializer in place of the inflow profile, so the terrain case starts
// from a field that is in Ekman balance with the closure (the inflow
// profile is not: u along the geostrophic wind, v = 0, and the stage then
// spends the inertial adjustment in pseudo-time). The mass-consistent
// projection (init.projection) is a separate switch and applies to the
// broadcast field as to the profile.
//
// The 1-D column (run on every rank, host code in double precision, the
// same result on every rank): the cells of the deck's vertical grid (its
// nodal heights from Mesh::build on a flat column); u + i v, theta and k at
// the cell centres; backward Euler steps of growing size with
//   d(u + iv)/dt = d/dz(nu d(u + iv)/dz) - i f ((u + iv) - (u_g + i v_g)) + F_x + i F_y
//                  - c_r(z) ((u + iv) - (u_p + i v_p)),
//   dk/dt        = d/dz(gamma_k dk/dz) + P_s + P_b - eps - c_r(z) (k - k_p),
//   dtheta/dt    = d/dz(gamma_theta dtheta/dz) - c_r(z) (theta - theta_p)   (with a non-neutral surface),
// theta held at the sounding with the neutral surface (init.column_stability = mol, init.column_mol = 0, the
// default; a column with an inversion warms without end, docs/results.rst), so N^2 is then the sounding's;
// the diffusion, the Coriolis term (implicit through the complex unknown),
// the wall drag, the surface heat flux and the Rayleigh layer implicit, the k sinks point-implicit
// (Patankar), the closure's point kernels (Closure_K.H: the same algebra as
// the 3-D closure, with N^2 and S^2 from the cell's two faces) lagged one
// step. Ground: the neutral wall law (u* = kappa |U_1| / ln((d_1 + z0)/z0),
// the stress u*^2 along U_1 as an implicit drag, k_1 = u*^2/Cmu0^2 as the
// wall-k Dirichlet row, no heat flux), or with a non-neutral surface MOST for a surface temperature theta_s
// (ERF's Businger-Dyer psi_m, psi_h, or QNSE's stable side, bc.surface_stable_functions; zeta = d_1 / L as the
// 3-D wall model's; u* = kappa U_1 / (ln - psi_m), q = -kappa u* (theta_1 - theta_s) / (ln - psi_h) implicit in
// theta_1, k_1 = (u*^3 + kappa B d_1)^(2/3)/Cmu0^2 with B = g q / theta0 for an upward flux only, as the surface
// layer's). theta_s is init.column_surface_theta (surface_temperature), or found by the secant method so that
// 1/L is init.column_mol's (mol) or the flux is bc.surface_heat_flux (heat_flux). The heat budget: at steady state
// the surface flux is returned by the Rayleigh layer on theta, the column's only heat source or sink (required);
// the most stable column it allows (the smallest L, the largest downward flux) depends on that layer and the wind,
// and a request beyond it stops the run, naming it.
// The velocity sponge and the low-latitude column (ColumnSponge.H): above init.column_velocity_sponge_height u and v
// relax to the geostrophic wind, -c_s (W - W_g); below init.column_low_latitude_cutoff the column has f = 0 and is
// driven by the sponge alone.
// Target wind (init.column_target_u, _v at init.column_target_height; amrTerrain's met-mast forcing): the
// geostrophic wind and the Rayleigh layer's reference are multiplied by R = U_target / U(z_t) (U(z_t) from MOST's
// profile below the first centre, linear in ln(z + z0) above), the pressure gradient by R |R|, and the column
// solved again, until |R - 1| < 1e-4; the application then runs with that
// forcing. Top: slip (zero flux; theta's flux
// gamma_theta bc.zhi_theta_grad), geostrophic (u, v held at u_g, v_g) or no
// slip (u = v = 0). The Rayleigh layer of the deck (bc.rayleigh_*) relaxes
// the fields bc.rayleigh_fields selects: u and v (together) towards the
// inflow profile, k towards its k, theta towards the sounding (with a non-neutral surface).
// The column takes nu_t relaxed by a half between steps (turb.nut_relax is
// the stage's) and the arithmetic face mean of the diffusivities
// (turb.face_mean is the stage's). Converged when the largest change of u, v
// (scaled by the largest of the geostrophic speed, 1e3 times the pressure
// gradient and the first-cell speed), k (its maximum) and, when theta evolves,
// theta (its spread over the column, at least 0.1 K) over one step is below
// init.column_tol (lifted to 100 epsilon of Real, since the closure's point
// kernels run in Real), or aborts after init.column_max_iterations. The column
// needs the surface layer with the Dirichlet wall k (neutral, or the column's stability), a
// horizontal forcing (geostrophic, or a pressure gradient) and the stage;
// check_column_guess names the key that is missing. Seconds for 64 levels.
//
// The time-marching column (init.column_time > 0, the form of ERF's near-1-D column): the
// same equations and closure in physical time, init.column_dt per backward Euler step (the last step ends at
// init.column_time), nu_t not relaxed between steps, the shear and buoyancy production of k from the step's new wind
// and theta, no convergence test and no Rayleigh layer on theta needed (a stratified column need not be steady: the
// table is its state at init.column_time). Its surface is the neutral
// wall law (init.column_mol = 0), init.column_surface_theta (surface_temperature), a surface temperature changing at
// init.column_cooling_rate K/h from init.column_surface_theta (surface_cooling: theta_s = theta_s0 + rate t / 3600 at
// the end of each step), bc.surface_heat_flux itself (heat_flux: an explicit flux q into the first cell, MOST from
// column_surface_most_flux, no search for theta_s), or a fixed Obukhov length (mol with a non-zero init.column_mol:
// MOST for that L, column_surface_most_length, its flux explicit as heat_flux's), so with a slip top,
// bc.zhi_theta_grad = 0 and no Rayleigh layer on theta the column's heat content sum(theta dz) grows by the time
// integral of q to round-off.
// init.column_finish = hold_theta (a non-neutral surface, wall-value k) ends the march with a steady solve of u, v, k
// with theta held, and theta_s, the flux or L kept (init.column_tol, init.column_max_iterations). With a surface the
// 3-D run shares (surface_cooling or mol, whose flux it takes, or heat_flux) it allows a target wind; with
// surface_cooling also an init.column_mol > 0 in place of the rate:
// find_cooling_rate (ColumnCooling.H) searches the rate, each try from the deck's forcing, marching from t = 0 and
// running the target-wind adjustments (each also from t = 0); a try that stalls, does not converge, produces a NaN or
// has no Monin-Obukhov solution is a collapse for the search.
// init.column_stop_theta (mol with init.column_mol < 0 and the held finish) ends the march early: at the start
// of the first step whose first-cell theta is at or above the value; the held finish then starts from that state. The
// first cell's theta follows the heat put into the column (the surface temperature of a fixed L, theta_1 plus an
// offset with u*^2, dips while the wind turns). With a target wind the stop is a crossing of the value by g(s), the
// first cell's theta of a run to step s with the target reached for that run, found by bisection on s.
// init.column_time is the longest march: a first cell still below the value at init.column_time, or already at it at
// t = 0, stops the run, naming the inputs.
// init.column_wall_k = solved (time-marching only) solves the first cell's k with the others' equation and no k flux
// through the ground, in place of the wall-k Dirichlet row (fixed, the default).
//
// The forest canopy (Canopy.H), when the run has one, is in the column as the layer profile f_k of the level's drag
// field (ColumnCanopy, from Canopy::column_profile): the momentum equation gains the drag -f_k |W| W, linearised
// along the wind about the step's start, -f |W_n| W_n - 2 f |W_n| (W - W_n) (the derivative diagonal of the 3-D
// rows, CanopyDrag.H: at the column's large steps a lagged |W| would hand the balance speed back and forth, the
// map W -> G / (f |W|), while the derivative form is Newton's method on it), and with canopy.tke the k
// equation gains ERF's canopy pair (CanopyTke.H), P_c = beta_p f |W|^3 as a source and D_c = beta_d f |W| k on the
// Patankar diagonal, and the closure's length cap L <= alpha / f (Closure_K.H), the same terms as the 3-D stage's
// on a flat column, so the first guess and the inflow column carry the forest. The column is horizontally uniform,
// so the canopy must be: column_canopy stops the run, naming init.first_guess, when f differs between columns.

#include "BoundaryConditions.H"
#include "Canopy.H"
#include "ColumnSurface.H"
#include "Closure.H"
#include "Driver.H"
#include "Forcing.H"
#include "Initializer.H"
#include "Inputs.H"
#include "SurfaceLayer.H"

#include <AMReX_REAL.H>
#include <AMReX_Vector.H>

#include <string>
#include <vector>

namespace steer {

struct ColumnGuessResult
{
    bool steady{false};
    int iterations{0};   //!< the backward Euler steps of all the columns solved
    int march_steps{0};  //!< the time-marching column's steps to init.column_time (the last march; 0 when steady)
    int columns{0};      //!< the columns solved (the surface search and the target wind solve several)
    double wall_seconds{0};
    double tol{0};   //!< the tolerance used: init.column_tol lifted to 100 epsilon of Real
    amrex::Real ustar{0};   //!< the wall law's friction velocity at the end (m/s)
    amrex::Real heat_flux{0};   //!< the surface heat flux at the end (K m/s, upward > 0; 0 when theta is held)
    amrex::Real inv_L{0};       //!< 1/L at the end (1/m; 0 neutral)
    amrex::Real theta_surface{0};   //!< the surface temperature at the end (K; theta at the first cell when held)
    //! The forcing the column ran with (adjusted by the target wind when init.column_target_* are given).
    amrex::Real ug{0}, vg{0}, pressure_gradient_x{0}, pressure_gradient_y{0};
    int target_iterations{0};   //!< the target-wind checks (the forcing adjustments plus one; 0 without a target)
    int flux_iterations{0};     //!< the surface-temperature adjustments of the flux modes (0 otherwise)
    //! the time-marching column's end time (s): init.column_time, or the time its first cell reached
    //! init.column_stop_theta; 0 for the steady column
    double time{0};
    double theta_first_cell_stop{0};   //!< the first cell's theta where the march ended (K; init.column_stop_theta only)
    int stop_passes{0};   //!< the stop with a target wind: the target solves of its bisection (0 otherwise)
    int hold_steps{0};          //!< the steps of the held finish (init.column_finish = hold_theta), 0 without it
    double cooling_rate{0};     //!< surface_cooling: the rate of the column (K/h; found with init.column_mol), else 0
    int cooling_tries{0};       //!< the cooling-rate search's tries (init.column_mol with surface_cooling), else 0
    //! The table: the ground row (z = 0: u = v = 0, the first cell's theta and
    //! k) then the cell-centre heights above the ground.
    amrex::Vector<amrex::Real> z, u, v, theta, tke;
};

//! Whether the column evolves theta (any surface but the neutral one: init.column_mol = 0 holds theta at the
//! sounding, the neutral column).
bool column_theta_evolves (const InitOptions& iopt, const SurfaceLayerOptions& surf);

//! Whether the 3-D first guess takes theta from the column: a stratified column (column_theta_evolves) whose surface
//! the 3-D run shares (bc.surface_stability = heat_flux). Otherwise theta is the sounding.
bool column_sets_theta (const InitOptions& iopt, const SurfaceLayerOptions& surf);

//! bc.surface_stable_functions = qnse with nothing for it to act on (a neutral surface and no stratified
//! column): one message naming the key, else empty.
std::vector<std::string> check_stable_functions (const InitOptions& iopt, const SurfaceLayerOptions& surf, bool surface_layer);

//! The canopy as the column sees it (above): f per layer of the column's grid (the deck's layers), and the k terms'
//! options. Empty f: no canopy.
struct ColumnCanopy
{
    std::vector<double> f;
    CanopyTkeOptions tke;
};

//! The column's canopy from the level's field (Canopy::column_profile; collective). Aborts, naming
//! init.first_guess, unless the terrain is flat (flat_terrain: terrain.type = flat; on a terrain-following mesh
//! even a canopy of uniform height gives each column its own layer profile, and the column sits on the flat levels)
//! and the canopy is horizontally uniform: a relative spread of f over the columns above kColumnCanopySpread in any
//! layer is refused, naming canopy.type too.
ColumnCanopy column_canopy (const Canopy& canopy, const amrex::Geometry& geom, bool flat_terrain);

//! The relative spread of f over the columns the column guess accepts as uniform (a map's inverse-distance
//! weights of a uniform table reproduce it to rounding).
constexpr double kColumnCanopySpread = 1.0e-6;

//! The nodal heights of the deck's vertical grid over flat ground (the column's levels, nz + 1 values): the mesh of a
//! 4 x 4 column, read from its box and shared with every rank; ztop receives the top level.
std::vector<double> column_flat_levels (const Inputs& in, double& ztop);

//! Why the column cannot be formed from these inputs (empty: it can), each
//! message naming init.first_guess.
std::vector<std::string> check_column_guess (const InitOptions& iopt, const SteadyOptions& sopt, const ForcingOptions& fopt,
                                             const BoundaryInputs& bin, const SurfaceLayerOptions& surf, bool surface_layer);

//! Solve the column (above) and return its profiles; aborts if it does not
//! converge within init.column_max_iterations. table_file, when not empty,
//! receives the table (z u v theta k, one row per line) on the I/O rank.
//! canopy: the column's canopy (column_canopy), or none (an empty f).
ColumnGuessResult run_column_guess (const Inputs& in, const InitOptions& iopt, const SteadyOptions& sopt,
                                    const BoundaryInputs& bin, const SurfaceLayerOptions& surf, bool surface_layer,
                                    const ClosureOptions& copt, const ForcingOptions& fopt,
                                    const std::string& table_file = std::string(), const ColumnCanopy& canopy = ColumnCanopy());

} // namespace steer

#endif
