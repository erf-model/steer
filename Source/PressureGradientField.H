#ifndef STEER_PRESSURE_GRADIENT_FIELD_H_
#define STEER_PRESSURE_GRADIENT_FIELD_H_

// forcing.pressure_gradient_file: a horizontal kinematic pressure-gradient force that varies in space,
//
//   F = -(1 / rho_0) grad_h p_large   (m/s^2),
//
// given at every cell centre of the run's mesh and added to the u and v equations. It is the field form of
// forcing.pressure_gradient (Forcing.H), for a large-scale pressure gradient taken from a weather model, as Draxl
// et al. (2021) drive a periodic large-eddy simulation with a mesoscale model's pressure-gradient term. The file is
// made outside STEER, on the mesh of the run that reads it; it is read again at every start (nothing of it is in the
// checkpoint).
//
// The file (binary, little-endian):
//   3 int32: nx ny nz, the cell counts of the run's mesh (mesh.n_cell)
//   nx ny nz float64: F_x at the cell centres, k outermost and i innermost
//   nx ny nz float64: F_y, in the same order
//
// The force at an x-face is the mean of F_x in its two cells; at a y-face the mean of F_y in its two cells. Past a
// domain face the nearest cell stands for the missing one, and a periodic direction wraps.

#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>

#include <string>
#include <vector>

namespace steer {

//! The largest |F_x| or |F_y| a file may hold (m/s^2): a hundred times a strong large-scale gradient.
inline constexpr double kMaxPressureGradientForce = 1.0;

//! What the rest of the deck says, for check_pressure_gradient_file.
struct PressureGradientFileFacts
{
    std::string file;               //!< forcing.pressure_gradient_file ("" when not given)
    bool given{false};              //!< the key is in the deck
    int hierarchy_levels{1};        //!< mesh.hierarchy_levels
    bool nests{false};              //!< nest.names is given
    bool column_guess{false};       //!< init.first_guess = column
    bool column_inflow{false};      //!< bc.inflow_profile = column
    bool immersed_ground{false};    //!< terrain.representation = immersed_forcing or hybrid
    bool buildings{false};          //!< buildings.type is not none
    bool abl_drive{false};          //!< abl.drive is given (a named set-up owns the run's drive)
};

//! The refusals, one message per problem, each naming forcing.pressure_gradient_file.
std::vector<std::string> check_pressure_gradient_file (const PressureGradientFileFacts& f);

//! Read the file for a mesh of domain's cells into values (F_x then F_y, 2 nx ny nz numbers in the file's order).
//! Returns "" or the problem: the file cannot be opened, its header is not this mesh's cell counts, it is too short
//! or too long, or a value is not finite or above kMaxPressureGradientForce in size. Aborts on a big-endian host
//! (the file is little-endian and read as it is).
std::string read_pressure_gradient_file (const std::string& file, const amrex::Box& domain, std::vector<double>& values);

//! F (2 components, 1 ghost cell, defined here) from values as read_pressure_gradient_file returns them: the ghost
//! cells of a box take the file's values, the nearest cell past a domain face, and the wrapped cell in a periodic
//! direction.
void fill_pressure_gradient_field (const std::vector<double>& values, const amrex::Geometry& geom, const amrex::BoxArray& ba,
                                   const amrex::DistributionMapping& dm, amrex::MultiFab& F);

//! read_pressure_gradient_file and fill_pressure_gradient_field; aborts, naming the key and the file, on a problem.
//! Every rank reads the file (16 nx ny nz bytes held during the call).
void read_pressure_gradient_field (const std::string& file, const amrex::Geometry& geom, const amrex::BoxArray& ba,
                                   const amrex::DistributionMapping& dm, amrex::MultiFab& F);

//! Ru -= the mean of F_x in the two cells of each valid x-face; Rv -= the mean of F_y in the two cells of each
//! valid y-face. Does nothing for a null F.
void subtract_pressure_gradient_field (const amrex::MultiFab* F, amrex::MultiFab& Ru, amrex::MultiFab& Rv);

} // namespace steer

#endif
