#ifndef STEER_GROUND_HEAT_FLUX_H_
#define STEER_GROUND_HEAT_FLUX_H_

// The ground's kinematic heat flux q (K m/s, upward > 0) per column (docs/pv_arrays.rst, docs/boundary_conditions):
// one value (bc.surface_heat_flux), a map read from a file (bc.surface_heat_flux_file), or the shadow of the PV
// tables for a sun position (pv.sun_zenith, pv.sun_azimuth, pv.shaded_heat_flux).
//
// The map is one value per ground column, on the layout of the roughness map (SurfaceRoughness.H): the ground slab
// of the level's cell BoxArray with one ghost column in x and y. The surface layer copies it into its state
// (SurfaceState::qflux), which the wall model's u*, k_w, the theta flux through the ground and the ghost fill's
// theta gradient read. Without a map every column holds bc.surface_heat_flux (0 when neutral).
//
// File: "x y q" points (terrain.file's xyz format). Each ground cell centre takes the inverse-distance weighted mean
// of q over the terrain.idw_neighbors nearest points, weight d^-terrain.idw_power (the flux is additive: the mean of
// q itself, not of its logarithm as for z0). A coarse level of grid sequencing interpolates the file at its own
// cell centres (its answer only seeds level 0).
//
// Shadow: each table's panel, a rectangle in (x, y, eta) with eta the height above the local ground (PvArray_K.H),
// is cast along the sun's rays onto the ground beneath it: a corner at height eta moves by eta tan(zenith) away
// from the sun, (dx, dy) = -eta tan(zenith) (sin azimuth, cos azimuth), azimuth clockwise from north (x east,
// y north). The shadow is a parallelogram. Every column takes its shaded share f, the area of the union of the
// shadows inside the column divided by the column's area (exact: each shadow clipped to the column, the union by
// vertical slabs between the x of every vertex and edge crossing, in which the union's height is linear in x), and
//     q = f q_shaded + (1 - f) q_sunlit,  q_sunlit = bc.surface_heat_flux, q_shaded = pv.shaded_heat_flux.
// The projection takes each corner's height above its own ground and casts it on flat ground: exact where the ground
// under a table and its shadow is level. On ground rising at slope s along the shadow a corner lands eta tan Z /
// (1 + s tan Z) away instead of eta tan Z, an error of about s eta tan^2 Z (unbounded as 1 + s tan Z goes to 0 on
// ground falling away from a low sun).
// In a periodic direction a shadow that leaves the domain enters it from the other side. Level 0 only (the panels
// need mesh.hierarchy_levels = 1).

#include "PvArray_K.H"

#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>

#include <array>
#include <limits>
#include <string>
#include <vector>

namespace steer {

//! The largest |q| (K m/s) of pv.shaded_heat_flux and of a bc.surface_heat_flux_file value: about 1200 W/m^2,
//! above the ground's net radiation at noon.
inline constexpr double kMaxGroundHeatFlux = 1.0;
//! The largest pv.sun_zenith (deg): the shadow is 11 times the panel's height there.
inline constexpr double kMaxSunZenith = 85.0;

//! A point of the ground plane (x, y).
using GroundPoint = std::array<double, 2>;
//! A convex polygon of the ground plane, counter-clockwise or clockwise.
using GroundPolygon = std::vector<GroundPoint>;

//! The shadow of a panel on flat ground: its four corners cast along the sun's rays (see above). zenith and azimuth
//! in degrees.
GroundPolygon pv_shadow (const PvPanel& s, double zenith_deg, double azimuth_deg);

//! The polygon p (convex) clipped to the rectangle [x0, x1] x [y0, y1] (Sutherland-Hodgman); empty when they do not
//! overlap.
GroundPolygon clip_to_rectangle (const GroundPolygon& p, double x0, double y0, double x1, double y1);

//! The area of a polygon (shoelace, >= 0).
double polygon_area (const GroundPolygon& p);

//! The area of the union of convex polygons: vertical slabs between the x of every vertex and of every crossing of
//! two edges of different polygons; in a slab each polygon covers one y-interval whose ends are linear in x and do
//! not cross, so the union's height is linear and the slab's area is its width times the height at its middle.
double union_area (const std::vector<GroundPolygon>& polys);

//! Each column's shaded share f in [0, 1] of the ground slab of cell_ba (one ghost column in x and y, the
//! roughness map's layout and ghost columns), from the shadows of panels at the sun position.
void shaded_fraction (const std::vector<PvPanel>& panels, double zenith_deg, double azimuth_deg,
                      const amrex::Geometry& geom, const amrex::BoxArray& cell_ba, const amrex::DistributionMapping& dm,
                      amrex::MultiFab& f);

//! q = f q_shaded + (1 - f) q_sunlit on f's layout (ghost columns included): a sunlit column holds q_sunlit and a
//! shaded one q_shaded exactly.
void shadow_heat_flux (const amrex::MultiFab& f, amrex::Real q_sunlit, amrex::Real q_shaded, amrex::MultiFab& q);

//! A level's map from file (key names the input in messages) on the ground slab of cell_ba, with
//! terrain.idw_neighbors k and terrain.idw_power. Aborts, naming key, on a file without points, a value that is not
//! finite or above kMaxGroundHeatFlux in size, or fewer points than k.
void read_heat_flux_map (const std::string& file, const std::string& key, int k, double power,
                         const amrex::Geometry& geom, const amrex::BoxArray& cell_ba,
                         const amrex::DistributionMapping& dm, amrex::MultiFab& q);

//! The same reader for any ground flux given as "x y value" points: values above limit in size abort, the message
//! naming the value as symbol with its unit (the ground's vapour flux, Vapour.H). Values below lower abort too (the
//! ground's temperature; no lower bound by default).
void read_ground_flux_map (const std::string& file, const std::string& key, int k, double power, double limit,
                           const std::string& symbol, const std::string& unit, const amrex::Geometry& geom,
                           const amrex::BoxArray& cell_ba, const amrex::DistributionMapping& dm, amrex::MultiFab& q,
                           double lower = -std::numeric_limits<double>::infinity());

//! "min a, max b, mean c K m/s" over the valid columns (every rank); unit replaces "K m/s" for another ground map.
std::string heat_flux_summary (const amrex::MultiFab& q, const char* unit = "K m/s");

//! The sum of f times the columns' area (m^2): the shaded ground (every rank).
double shaded_area (const amrex::MultiFab& f, const amrex::Geometry& geom);

//! What the run's other inputs say about the ground's heat flux, for its refusals (check_ground_heat_flux).
struct GroundHeatFluxSetting
{
    bool shadow = false;              //!< pv.sun_zenith with pv.type = panels
    bool file = false;                //!< bc.surface_heat_flux_file
    bool solve = false;               //!< steady.stage other than none
    bool heat_flux_surface = false;   //!< bc.zlo = surface_layer with bc.surface_stability = heat_flux
    bool nests = false;               //!< nest.names, or a run inside a nest
    bool column_flux = false;         //!< init.first_guess = column with mol (init.column_mol != 0) or surface_cooling
};

//! The refusals of the shadow and the file, each naming its input (empty: none). Immersed and hybrid grounds are
//! neutral (ImmersedTerrain.H), so they refuse both through bc.surface_stability.
std::vector<std::string> check_ground_heat_flux (const GroundHeatFluxSetting& g);

} // namespace steer

#endif
