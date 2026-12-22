#ifndef STEER_RAYLEIGH_COLUMN_H
#define STEER_RAYLEIGH_COLUMN_H
// A Rayleigh layer whose base differs from column to column (bc.rayleigh_zi_file).
//
// A patch that holds a weather model's state (bc.rayleigh_reference = parent, BoundaryConditions.H) relaxes its
// fields towards the parent above bc.rayleigh_zdamp, one height for the whole patch. With a map of the
// boundary-layer height z_i(x, y) the layer also starts at f z_i above the ground of each column and reaches the
// full rate d z_i higher:
//
//   c_col(h) = c sin^2( pi/2 min( (h - f z_i) / (d z_i), 1 ) )  for h > f z_i,  0 below,
//   c(x, y, z) = max( c_fixed(z), c_col(h) ),
//
// c = bc.rayleigh_dampcoef, f = bc.rayleigh_zi_factor, d = bc.rayleigh_zi_depth, h the height above the column's
// ground and c_fixed the layer of bc.rayleigh_zdamp, which stays. The map is "x y z_i" points (m), read as the
// roughness and heat-flux maps are (terrain.idw_neighbors, terrain.idw_power); z_i at a u or v point is the mean of
// its two columns.
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>

#include <cmath>
#include <string>

namespace steer {

namespace rayleigh_column {

//! The map's values must lie in [kMinZi, kMaxZi] (m): the layer's depth d z_i divides.
inline constexpr double kMinZi = 1.0;
inline constexpr double kMaxZi = 2.0e4;

//! c_col(h) (1/s): the column's rate at the height h above its ground. zi > 0, depth > 0.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real rate (amrex::Real rc, amrex::Real zi, amrex::Real factor, amrex::Real depth, amrex::Real h) noexcept
{
    const amrex::Real base = factor * zi;
    if (!(h > base)) { return amrex::Real(0); }
    const amrex::Real x = amrex::min((h - base) / (depth * zi), amrex::Real(1));
    const amrex::Real s = std::sin(amrex::Real(0.5) * amrex::Real(3.14159265358979323846) * x);
    return rc * s * s;
}

} // namespace rayleigh_column

//! The map of bc.rayleigh_zi_file on the ground slab of cell_ba (one slab per box, at the box's lowest k; one
//! lateral ghost ring, imaged at the domain's faces), with terrain.idw_neighbors k and terrain.idw_power. Aborts,
//! naming the key, on a file without points, a value that is not finite or outside [kMinZi, kMaxZi], or fewer
//! points than k.
void read_rayleigh_zi_map (const std::string& file, int k, double power, const amrex::Geometry& geom,
                           const amrex::BoxArray& cell_ba, const amrex::DistributionMapping& dm, amrex::MultiFab& zi);

//! "min a, max b m" over the valid columns (every rank).
std::string rayleigh_zi_summary (const amrex::MultiFab& zi);

} // namespace steer

#endif
