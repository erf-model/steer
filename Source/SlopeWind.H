#ifndef STEER_SLOPE_WIND_H_
#define STEER_SLOPE_WIND_H_

// init.slope_wind_file: a thermally driven slope wind added to a finished wind field, then one mass-consistent
// adjustment. The file gives, for every column of the run's mesh, the depth d of a layer on the ground and the
// horizontal velocity (u_s, v_s) of the air in it. It is added
//
//   - to the first guess, before its adjustment (init.first_guess = profile or column), or
//   - to the state of a checkpoint (io.restart), followed by the same adjustment (Initializer.H
//     correct_initial_state, init.alpha_h and init.alpha_v),
//
// both with steady.stage = none: the layer comes from outside the momentum equations, which hold no buoyancy force
// for it, so a solve would remove it. theta, k and p' stay as they are. The approach is WindNinja's (a work of the US
// government, in the public domain), whose slope wind joins the wind before the adjustment, and a momentum
// solution after it. tools/steer_case/slope_wind.py computes the layer from the sun, the shading and the terrain.
//
// At a u or v point the added velocity is the mean over its two columns of u_s f, with f the share of the point's
// layer of cells that lies below d (heights above the ground): the layer's volume flux u_s d is then kept whatever
// the cells' thickness, also when d is thinner than the first cell. The added w is the one that carries no flux
// through the coordinate surfaces (MassFlux_K.H no_flux_w): the added air follows the ground.
//
// The file (binary, little-endian):
//   2 int32: nx ny, the horizontal cell counts of the run's mesh (mesh.n_cell)
//   nx ny float64: d (m, >= 0), j outermost and i innermost
//   nx ny float64: u_s (m/s), then v_s (m/s), in the same order

#include "BoundaryConditions.H"
#include "Initializer.H"
#include "Mesh.H"
#include "Poisson.H"
#include "State.H"

#include <AMReX_Geometry.H>

#include <string>
#include <vector>

namespace steer {

//! The largest depth (m) and speed component (m/s) a file may hold.
inline constexpr double kMaxSlopeWindDepth = 1.0e4;
inline constexpr double kMaxSlopeWindSpeed = 50.0;

//! What the rest of the deck says, for check_slope_wind.
struct SlopeWindFacts
{
    bool given{false};           //!< init.slope_wind_file is in the deck
    std::string file;            //!< its value
    bool first_guess{false};     //!< init.first_guess is profile or column
    bool nest_guess{false};      //!< init.first_guess = nest
    bool restart{false};         //!< io.restart is given
    bool solve{false};           //!< steady.stage is not none
    bool projection{true};       //!< init.projection
    bool nest_faces{false};      //!< a lateral face is a nest face
    bool column_inflow{false};   //!< bc.inflow_profile = column
    bool immersed_ground{false}; //!< terrain.representation = immersed_forcing or hybrid
    bool buildings{false};       //!< buildings.type is not none
    bool canopy{false};          //!< canopy.type is not none
    bool pv{false};              //!< pv.type is not none
};

//! The refusals, one message per problem, each naming init.slope_wind_file.
std::vector<std::string> check_slope_wind (const SlopeWindFacts& f);

//! Read the file for a mesh of domain's columns into values (d, u_s, v_s: 3 nx ny numbers in the file's order).
//! Returns "" or the problem: the file cannot be opened, its header is not this mesh's column counts, it is too short
//! or too long, a value is not finite, a depth is negative or above kMaxSlopeWindDepth, a component is above
//! kMaxSlopeWindSpeed in size. Aborts on a big-endian host.
std::string read_slope_wind_file (const std::string& file, const amrex::Box& domain, std::vector<double>& values);

//! Add the layer of values (as read_slope_wind_file returns them) to q's u, v and w. u and v change at their valid
//! points and one ghost layer: the row below the ground takes the first layer's addition, a point past a lateral face
//! the nearest column's, a periodic direction wraps. Omega is unchanged at every z-face. Nothing is added to the normal
//! velocity on a lateral face that faces (initializer_poisson_bc) makes neumann, a wall: the adjustment keeps that
//! velocity, so the layer would blow through the wall.
void add_slope_wind (const std::vector<double>& values, const amrex::Geometry& geom, const PoissonBC& faces, State& q);

//! Read init.slope_wind_file, add it and adjust: q is the first guess (first_guess_state), or with restart the
//! checkpoint's state, whose u and v ghost cells are set first (zero gradient past the domain's faces). With no
//! layer the checkpoint's wind, w on the ground faces included, stays to the solver's tolerance.
//! Prints the layer's range; aborts, naming the key and the file, on a problem with the file.
InitResult apply_slope_wind (const InitOptions& opt, const BoundaryInputs& bc, const PoissonOptions& popt, const Mesh& mesh,
                             const amrex::Geometry& geom, bool restart, State& q);

//! The checkpoint's record that its wind holds a slope wind: the file SlopeWind in the checkpoint's folder.
void write_slope_wind_checkpoint (const std::string& dir, bool added);
//! true when the checkpoint dir holds the record (every rank).
bool has_slope_wind (const std::string& dir);

} // namespace steer

#endif
