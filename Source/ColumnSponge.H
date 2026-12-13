#ifndef STEER_COLUMNSPONGE_H_
#define STEER_COLUMNSPONGE_H_

// The column's velocity sponge and the low-latitude column (init.first_guess = column, ColumnGuess.H).
//
// Geostrophic forcing f (W - G) vanishes at the equator (f = 2 Omega sin(latitude)): there the column has no steady
// state, and its spin-up time 1/f is days (3.4 days at 1.35 degrees). Below init.column_low_latitude_cutoff (|latitude|
// in degrees, default 5) the column runs with f = 0, so with no Coriolis and no geostrophic term, and is driven by
// its velocity sponge alone: at and above init.column_velocity_sponge_height (m above the ground) u and v relax to
// the geostrophic wind (forcing.ug, forcing.vg, the top wind U_top) at 1/init.column_velocity_sponge_timescale,
//   d(u + iv)/dt = ... - c_s(z) ((u + iv) - (u_g + i v_g)),   c_s = 1/tau for z >= z_s, 0 below.
// Below the sponge the steady column is Couette-like: constant stress u*^2 and no veer (the wind is along G at every
// height). With init.column_target_* the target-wind loop scales G, so the sponge's U_top, until the wind at the
// target height is the target (ColumnGuess.H). The 3-D run keeps Coriolis and geostrophic forcing at the deck's
// latitude, with G the column's U_top (at 1.35 degrees a forcing f (U_top - U) of a few 1e-5 m/s^2); it is driven
// from its inflow faces (bc.inflow_profile = column). This is amrTerrain's lowLatitudeCutoff with
// oneDSolverVelocitySpongeHeight and oneDSolverVelocitySpongeTimescale (the sponge acts on the column only, as there
// on the 1-D column and not on the terrain deck).
//
// The sponge may also be given above the cutoff: there the column keeps f and relaxes towards G above z_s as well.
// Cutoff 0 keeps Coriolis in the column at every latitude (the behaviour before this option).
//
// Latitude 0: forcing.geostrophic = 1 at forcing.latitude = 0 is refused (f = 0: it would not drive the flow) except
// where the geostrophic wind is the low-latitude column's top wind: init.first_guess = column below the cutoff, or a
// restart that continues such a run's column (bc.inflow_profile = column).

#include "BoundaryConditions.H"
#include "Forcing.H"
#include "Initializer.H"

#include <string>
#include <vector>

namespace steer {

//! Whether the column runs without Coriolis, driven by its velocity sponge: init.first_guess = column, Coriolis on
//! (forcing.coriolis = 1) and |forcing.latitude| < init.column_low_latitude_cutoff.
bool column_sponge_driven (const InitOptions& iopt, const ForcingOptions& fopt);

//! Why the velocity sponge, the cutoff or a geostrophic wind at latitude 0 cannot be used with these inputs (empty:
//! they can), each message naming the keys. restart: io.restart is given.
std::vector<std::string> check_column_sponge (const InitOptions& iopt, const ForcingOptions& fopt, const BoundaryInputs& bin,
                                              bool restart);

//! The sponge's rate c_s at the column's cell centres zc (m above the ground): 1/init.column_velocity_sponge_timescale
//! at and above init.column_velocity_sponge_height, 0 below; all 0 without a sponge. Aborts, naming the key, when the
//! height is not below the top cell centre (no cell would be relaxed).
std::vector<double> column_sponge_rates (const InitOptions& iopt, const std::vector<double>& zc);

} // namespace steer

#endif
