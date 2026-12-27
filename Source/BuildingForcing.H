#ifndef STEER_BUILDING_FORCING_H_
#define STEER_BUILDING_FORCING_H_

// How buildings act on momentum (Buildings.H has the geometry; docs/buildings.rst):
//
// - a blocked face (fraction 1) is a fixed row, u = 0: R = u and the identity in the
//   implicit rows, no 1/dtau, d = 0 in SIMPLEC, the steady limit of ERF's
//   if_implicit_projection, with no drag coefficient; w on the ground stays the
//   boundary conditions' row, as they set it from the slope;
// - partial faces carry the open part of the mass flux (Mesh::set_open_faces);
// - buildings.wall_form = fraction_stress: every wall of a building takes the form 7
//   wall law (ERF erf.if_wall_form = fraction_stress, Kynema-SGF wall_form 7), neutral:
//     u*^2 = (1 - beta) u*_own^2 + beta u*_ref^2,  u*_x = kappa U_x / ln(d_x / z0),
//   with both distances floored at 10 z0 (Kynema-SGF 996cdc9e) and u*^2 = u*_own^2 where
//   there is no reference cell (d2 = 0). U is the speed
//   parallel to the wall, at the cell centre: (u, v) at a roof or underside, (v, w) at a
//   side normal to x, (u, w) at one normal to y. Each component is the mean of the cell's
//   two faces that are not fixed rows (buildings.wall_speed = open_faces, the default with
//   this form), in the cell and in its reference cell: in an edge or corner cell one face
//   can lie on the other wall, and the mean with its zero would halve the speed. all_faces
//   takes both faces. A wall is a sink on the two velocity
//   components parallel to it,
//     S = -r u_t,  r = f u*^2 / (Delta_n |U_own|),
//   f the wall's part of its face's area (wall_area_fraction: the blocked part of the face in
//   a fluid cell, the difference of the two opposite faces' in a partly solid one), Delta_n
//   the cell's size along the normal
//   (the layer's height, dx or dy). A cell with several walls (an edge: roof and side;
//   a corner: two sides) takes the sum of its walls' rates on each component, so the
//   component along an edge feels both walls. The viscous flux of a parallel component
//   through the blocked part of a wall's face is closed, in the residual and in the
//   implicit rows. r stays out of the local pseudo-time step and goes into a_P
//   (its derivative with r frozen; the fixed point does not depend on it).
// - an immersed ground (terrain.representation = immersed_forcing or hybrid, ImmersedTerrain.H): the law at the
//   exact distances, in ln((d + z0) / z0) with no floor (form7_ustar2_exact); the viscous flux
//   of u and v across the top face of a roof cell spans the distance between the two cells' fluid
//   centroids, d2 - d1, not the cell-centre spacing: G *= s, s = spacing / (d2 - d1) >= 1, in the
//   residual and in the implicit couplings (a_P gains the same, so a_P = sum a_nb holds). With the
//   cell-centre spacing the cut cell read too slow and the cell above too fast, by up to 5 % of the
//   log law in the Neutral_Column (docs/immersed_terrain.rst). Buildings keep the cell-centre spacing.
// - buildings.wall_form = roof_stress: the law on roofs and undersides alone, the sides
//   with their fixed rows and viscous fluxes to the zero velocity.
// - buildings.wall_form = drag: the fixed rows alone (Kynema-SGF's laminar pathway).
//
// - buildings.wall_k_speed = cell_mean: the wall value of k (BuildingTke.H) reads the law at the cell's
//   root-mean-square speed, not at the speed above. They differ where a face of a parallel component is
//   a fixed row (an edge or corner cell): that component falls from the open face's value u_o to 0 at
//   the other wall, so its mean square over the cell is u_o^2 / 3 (cell_mean_square), where the open
//   faces' speed has u_o^2. The stress keeps the speed above. Needs buildings.wall_speed = open_faces.
//
// k at buildings: BuildingTke.H. theta: BuildingTheta.H. On a slope a roof's speed is horizontal: its
// tilt is not taken out. A side is vertical, so (v, w) and (u, w) are parallel to it.

#include "Buildings.H"
#include "ImmersedLeeTurn.H"
#include "SurfaceRoughness.H"
#include "ImplicitOperator.H"

#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>

#include <array>
#include <cmath>

namespace steer {

//! The wall law of one cell: u*^2 of the own and reference speeds.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real form7_ustar2 (amrex::Real u_own, amrex::Real u_ref, amrex::Real beta, amrex::Real d1, amrex::Real d2,
                          amrex::Real z0, amrex::Real kappa) noexcept
{
    const amrex::Real floor = amrex::Real(10) * z0;
    const amrex::Real own = kappa * u_own / std::log(amrex::max(d1, floor) / z0);
    if (d2 <= amrex::Real(0)) { return own * own; }
    const amrex::Real ref = kappa * u_ref / std::log(amrex::max(d2, floor) / z0);
    return (amrex::Real(1) - beta) * own * own + beta * ref * ref;
}

//! The wall law of one cell of an immersed ground (terrain.representation = immersed_forcing or hybrid): the
//! MOST form at the exact distances, neutral (psi_m = 0), as the body-fitted surface layer has it
//! (SurfaceLayer.cpp, ln((d + z0) / z0)):
//!   u*_x = kappa U_x / ln((d_x + z0) / z0),  u*^2 = (1 - beta) u*_own^2 + beta u*_ref^2,
//! with no floor on d1 or d2: ln((d + z0) / z0) > 0 for every d > 0, and the cut cell's d1 >= the
//! smallest open fraction times Delta_n / 2 (terrain.small_volfrac).
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real form7_ustar2_exact (amrex::Real u_own, amrex::Real u_ref, amrex::Real beta, amrex::Real d1, amrex::Real d2,
                                amrex::Real z0, amrex::Real kappa) noexcept
{
    const amrex::Real own = kappa * u_own / std::log((d1 + z0) / z0);
    if (d2 <= amrex::Real(0)) { return own * own; }
    const amrex::Real ref = kappa * u_ref / std::log((d2 + z0) / z0);
    return (amrex::Real(1) - beta) * own * own + beta * ref * ref;
}

//! The component of BuildingForcing::rate() after the three rates: the largest u*^2 of the
//! cell's walls (m^2/s^2), which the closure's wall value of k reads (BuildingTke.H).
inline constexpr int kBuildingUstar2 = 3;
//! The heat exchange of the cell's walls with the law (1/s; BuildingTheta.H): the sum over
//! the walls of the coefficient on the cell's own theta - theta_b, and, in a partly solid
//! cell, the coefficient on the reference cell's theta - theta_b for its wall along x, y, z
//! (such a cell has one wall along a direction at most; the reference cell is the next one
//! out from that wall).
inline constexpr int kBuildingHeatOwn = 4, kBuildingHeatRefX = 5, kBuildingHeatRefY = 6, kBuildingHeatRefZ = 7;
//! buildings.wall_k_speed = cell_mean: the largest u*^2 of the cell's walls at the cell's root-mean-square
//! speeds (cell_mean_square), which the wall value of k then reads in the place of kBuildingUstar2. 0 otherwise.
inline constexpr int kBuildingUstar2K = 8;
//! buildings.wall_k_bound = impinging: for the cell's walls along x, y and z, the share of the reference
//! cell's kinetic energy that moves towards the wall along its normal (0 to 1; 0 where it moves away, in a
//! cell at rest and otherwise). The wall value of k reads it (BuildingTke.H).
inline constexpr int kBuildingTowardsX = 9, kBuildingTowardsY = 10, kBuildingTowardsZ = 11;
inline constexpr int kNumBuildingRates = 12;

//! The heat transfer velocities (m/s) of one wall under the form 7 law with a given surface
//! temperature, neutral (ERF ib_wall::wall_state, surface_temp, psi_h = 0):
//!   q = u* theta*,  theta* = (1 - beta) kappa (theta - theta_b) / ln(d1 / z0)
//!                          +      beta  kappa (theta_ref - theta_b) / ln(d2 / z0),
//! q the kinematic heat flux from the air to the wall (K m/s), with the momentum law's u*
//! (us2 = u*^2), its floor of 10 z0 on both distances, and the own term alone where there is
//! no reference cell (d2 = 0). own multiplies theta - theta_b, ref multiplies
//! theta_ref - theta_b. Both are 0 at rest.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void form7_heat_velocities (amrex::Real us2, amrex::Real beta, amrex::Real d1, amrex::Real d2, amrex::Real z0, amrex::Real kappa,
                            amrex::Real& own, amrex::Real& ref) noexcept
{
    const amrex::Real floor = amrex::Real(10) * z0;
    const amrex::Real c = kappa * std::sqrt(us2);
    own = c / std::log(amrex::max(d1, floor) / z0);
    ref = 0;
    if (d2 <= amrex::Real(0)) { return; }
    // beta = 0 (a fluid cell, which can have a wall on both sides of a direction) gives ref = 0
    // exactly: BuildingTheta reads no reference cell there.
    own *= amrex::Real(1) - beta;
    ref = beta * c / std::log(amrex::max(d2, floor) / z0);
}

//! form7_heat_velocities at the exact distances of an immersed ground (form7_ustar2_exact).
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void form7_heat_velocities_exact (amrex::Real us2, amrex::Real beta, amrex::Real d1, amrex::Real d2, amrex::Real z0,
                                  amrex::Real kappa, amrex::Real& own, amrex::Real& ref) noexcept
{
    const amrex::Real c = kappa * std::sqrt(us2);
    own = c / std::log((d1 + z0) / z0);
    ref = 0;
    if (d2 <= amrex::Real(0)) { return; }
    own *= amrex::Real(1) - beta;
    ref = beta * c / std::log((d2 + z0) / z0);
}

//! The mean of a velocity component over a cell's two faces, with the faces' weights (1, or 0 on
//! a fixed row with buildings.wall_speed = open_faces): an edge or corner cell then takes the open
//! face's value, not half of it. Both weights 1 give (a + b) / 2; both 0 give 0.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real open_face_mean (amrex::Real a, amrex::Real b, amrex::Real wa, amrex::Real wb) noexcept
{
    return (wa * a + wb * b) / amrex::max(wa + wb, amrex::Real(1));
}

//! The mean over a cell of the square of a velocity component, from its two faces and their weights
//! (open_face_mean), for buildings.wall_k_speed = cell_mean. Both faces open: the square of their mean,
//! as the law's speed. One face a fixed row (the wall the component is normal to): the component falls
//! from the open face's value u_o to 0 at that wall, linearly to leading order (it is the normal velocity
//! at an impermeable wall), and the mean of its square is u_o^2 / 3. Both fixed: 0.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real cell_mean_square (amrex::Real a, amrex::Real b, amrex::Real wa, amrex::Real wb) noexcept
{
    const amrex::Real s = open_face_mean(a, b, wa, wb);
    return (wa + wb > amrex::Real(1.5)) ? s * s : s * s / amrex::Real(3);
}

//! The part of a cell's face area that a wall takes: in a fluid cell (beta = 0) the blocked part
//! f_wall of the face the wall lies on; in a partly solid cell the difference from the opposite
//! face's blocked part, which is the area facing that way (Buildings_K.H: wall_on_low_side; for an
//! immersed ground's roof, ground_roof). On a slope the solid fraction of a roof's cells changes a
//! little from column to column, so they carry a side bit with a small such area; the whole face's
//! fraction would count the building's own cross-section as a wall.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real wall_area_fraction (amrex::Real f_wall, amrex::Real f_opposite, amrex::Real beta) noexcept
{
    return beta > amrex::Real(0) ? amrex::max(f_wall - f_opposite, amrex::Real(0)) : f_wall;
}

//! Speeds below this do not divide the rate (m/s): u*^2 / U stays finite at rest.
inline constexpr amrex::Real kBuildingMinSpeed = amrex::Real(1.0e-3);

//! The share of a cell's kinetic energy in its velocity towards a wall: n the component along the wall's
//! normal, positive towards the wall, t1 and t2 the other two. kBuildingMinSpeed squared in the denominator
//! lets the share fade to 0 in a cell near rest, where the direction of the velocity is round-off, and keeps
//! the division defined at rest with no select around it (a compiler may evaluate 0/0 on the side it
//! discards and raise the invalid trap: the note in BoundaryConditions.cpp).
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real towards_wall_share (amrex::Real n, amrex::Real t1, amrex::Real t2) noexcept
{
    const amrex::Real towards = amrex::max(n, amrex::Real(0));
    return towards * towards / (n * n + t1 * t1 + t2 * t2 + kBuildingMinSpeed * kBuildingMinSpeed);
}

//! The momentum terms of one level's buildings.
class BuildingForcing
{
public:
    void build (const Buildings& b, const BuildingsOptions& opt, const amrex::Geometry& geom, const amrex::MultiFab& detJ);

    [[nodiscard]] bool wall_law () const { return m_wall_form != BuildingWallForm::drag; }
    //! The law on the sides as well as on roofs and undersides.
    [[nodiscard]] bool side_law () const { return m_wall_form == BuildingWallForm::fraction_stress; }
    //! The rates at the cells (one ghost layer: beyond an open side the edge column's) from the last update:
    //! component c < 3 is the rate on velocity component c, the sum over the cell's walls parallel to it; component
    //! kBuildingUstar2 is the largest u*^2 of the cell's walls; kBuildingHeatOwn and the three
    //! after it are the walls' heat exchange coefficients; kBuildingUstar2K is the u*^2 of the wall
    //! value of k with buildings.wall_k_speed = cell_mean, and kBuildingTowardsX and the two after it the
    //! shares of buildings.wall_k_bound = impinging.
    [[nodiscard]] const amrex::MultiFab& rate () const { return m_rate; }
    //! The component the wall value of k reads.
    [[nodiscard]] int wall_k_component () const { return m_k_cell_mean ? kBuildingUstar2K : kBuildingUstar2; }
    //! buildings.wall_k_bound = impinging acts: the shares are filled by update. Like buildings.wall_k_speed =
    //! cell_mean, it is off with an immersed ground and without the law on the sides.
    [[nodiscard]] bool wall_k_impinging () const { return m_k_towards; }

    //! The wall cells with a wall under the law, and those among them whose fluid centroid is
    //! within 10 z0 of such a wall, where the law reads the speed as at 10 z0 (all ranks). Both are 0
    //! with an immersed ground, whose law has no floor.
    [[nodiscard]] amrex::Long wall_cells () const { return m_wall_cells; }
    [[nodiscard]] amrex::Long cells_below_floor () const { return m_below_floor; }

    //! The rates at the state (u, v, w on their faces). Roofs and undersides read valid
    //! points; the sides read one ghost cell of each component, at their reference cells.
    void update (const amrex::MultiFab& u, const amrex::MultiFab& v, const amrex::MultiFab& w);
    //! R_c += r_c q_c with the rates of update, a row taking the mean of its two cells.
    void add_sink (const amrex::MultiFab& u, const amrex::MultiFab& v, const amrex::MultiFab& w, amrex::MultiFab& Ru,
                   amrex::MultiFab& Rv, amrex::MultiFab& Rw) const;
    //! G[c][d], the viscous flux of component c through its control volumes' d-faces: times
    //! the open part of that face, for each wall normal d with the law and c parallel to it.
    //! open[d]: Mesh::open_fraction(d), one ghost layer.
    void close_viscous_fluxes (const amrex::Array<const amrex::MultiFab*, AMREX_SPACEDIM>& open,
                               amrex::Array<amrex::Array<amrex::MultiFab, AMREX_SPACEDIM>, AMREX_SPACEDIM>& G) const;
    //! R_c = q_c on the blocked faces (last: they replace every other row).
    void apply_rows (const amrex::MultiFab& u, const amrex::MultiFab& v, const amrex::MultiFab& w, amrex::MultiFab& Ru,
                     amrex::MultiFab& Rv, amrex::MultiFab& Rw) const;
    //! Component c's rows: a_P gains r_c, the couplings through the closed parts of the
    //! wall faces go, and the blocked faces become identity rows.
    void add_to_implicit (int c, const amrex::Array<const amrex::MultiFab*, AMREX_SPACEDIM>& open, amrex::MultiFab& A) const;
    //! mask = 1 on the blocked faces of component c as well.
    void add_fixed_rows (int c, amrex::MultiFab& mask) const;
    //! An immersed ground (BuildingsOptions::immersed_ground): the residual's body forces act on the open
    //! part of each face (Residual.cpp), and u, v diffuse across a roof cell's top face over the distance
    //! between the fluid centroids (centroid_spacing()).
    [[nodiscard]] bool immersed_ground () const { return m_immersed_ground; }
    //! An immersed ground with bc.surface_z0_file: the roughness map of this level (SurfaceRoughness.H: on the
    //! ground slab of the cells, one ghost column in x and y), read by update, where each cut cell takes its
    //! column's z0. It must outlive this object. Aborts unless the ground is immersed and the map is on the
    //! rates' layout.
    void set_ground_roughness (const amrex::MultiFab& map);
    //! The roughness the immersed ground's law reads: the map, or the uniform z0.
    [[nodiscard]] Roughness ground_roughness () const { return Roughness(m_z0, m_z0_map); }
    //! The buildings' geometry of the last build (null before).
    [[nodiscard]] const Buildings* geometry () const { return m_b; }
    //! s = (cell-centre spacing) / (d2 - d1) at the roof cells, 1 elsewhere (one ghost layer); empty
    //! without an immersed ground.
    [[nodiscard]] const amrex::MultiFab& centroid_spacing () const { return m_spacing; }
    //! Fills centroid_spacing(). Public because it launches device kernels.
    void make_centroid_spacing ();
    //! The lee turn of an immersed ground (terrain.lee_turn, ImmersedLeeTurn.H): update, add_sink and
    //! add_to_implicit (w rows) call it; it is off unless the ground is immersed and lee_turn > 0.
    [[nodiscard]] const ImmersedLeeTurn& lee_turn () const { return m_lee; }

private:
    const Buildings* m_b{nullptr};
    amrex::Geometry m_geom;
    const amrex::MultiFab* m_detJ{nullptr};
    amrex::MultiFab m_rate;
    std::array<amrex::MultiFab, 3> m_weight;   //!< the faces' weights in a cell's speed (one ghost layer)
    amrex::Long m_wall_cells{0}, m_below_floor{0};
    amrex::Real m_z0{0.1};
    const amrex::MultiFab* m_z0_map{nullptr};   //!< an immersed ground's roughness map (set_ground_roughness)
    bool m_needs_z0_map{false};                 //!< BuildingsOptions::ground_z0_map: update needs the map
    BuildingWallForm m_wall_form{BuildingWallForm::fraction_stress};
    bool m_k_cell_mean{false};   //!< buildings.wall_k_speed = cell_mean
    bool m_k_towards{false};   //!< buildings.wall_k_bound = impinging: kBuildingTowardsX..Z are filled
    bool m_immersed_ground{false};
    amrex::MultiFab m_spacing;
    ImmersedLeeTurn m_lee;
};

//! How many fluid cells have no open path to the largest-index region. Aborts are
//! the caller's. A sealed pocket has its own null vector in the pressure correction.
amrex::Long count_sealed_fluid_cells (const Buildings& b, const amrex::Geometry& geom);

//! The label count_sealed_fluid_cells starts a fluid cell with: its index in the domain, x fastest. amrex::Long:
//! above 2^31 cells the index does not fit an int.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Long sealed_cell_label (int i, int j, int k, const amrex::Dim3& lo, const amrex::Dim3& len) noexcept
{
    return amrex::Long(i - lo.x) + amrex::Long(len.x) * (amrex::Long(j - lo.y) + amrex::Long(len.y) * amrex::Long(k - lo.z));
}

} // namespace steer

#endif
