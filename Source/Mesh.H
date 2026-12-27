#ifndef STEER_MESH_H_
#define STEER_MESH_H_

#include "Inputs.H"

#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_Vector.H>

#include <array>
#include <functional>
#include <limits>
#include <string>

namespace steer {

//! The largest MeshQuality::max_ground_step_layers of the cliff runs of
//! Tests/Canonical_RANS/Rampart_2D that reached the steady verdict quickly
//! (the steep rampart with 8 m first layers, 2570 iterations; the same rampart
//! at 255 needed 15383): above it the report warns. It is the range of that
//! case, not a limit: gentler ground converges at larger values.
inline constexpr amrex::Real kGroundStepTested = 64;

//! What the mesh-quality report says about a terrain-following mesh.
struct MeshQuality
{
    //! Smallest cell thickness (from detJ, a four-column mean) as a fraction
    //! of its flat-mesh layer, and the same at single node columns (the
    //! quantity terrain.gamma_m bounds in STF).
    amrex::Real min_thickness_ratio{0};
    amrex::Real min_nodal_thickness_ratio{0};
    //! Highest ground node (m).
    amrex::Real max_ground_height{0};
    //! Largest distance of a top node from the flat top level (m); non-zero
    //! when the terrain imprint reaches the top (STF with z_H above it, BTF
    //! rounding).
    amrex::Real max_top_displacement{0};
    //! The flat top level z_nz (m).
    amrex::Real top_level{0};
    //! Steepest slope of the ground, and of any coordinate surface, in degrees:
    //! atan(|grad z|), with one-sided differences at each node.
    amrex::Real max_ground_slope_deg{0};
    amrex::Real max_surface_slope_deg{0};
    //! Largest horizontal-to-vertical cell size ratio, max(dx, dy) / thickness.
    amrex::Real max_aspect_ratio{0};
    //! Largest step of the ground between two neighbouring node columns (in x
    //! or in y), in units of the thinner of their two first layers: how many
    //! first layers the ground rises or falls from one column to the next.
    amrex::Real max_ground_step_layers{0};
    //! Lowest height of a first-layer cell centre above the ground (m).
    amrex::Real min_first_centre_height{0};
    //! STF only: levels at which the minimum layer thickness stopped the smoothing.
    int stf_capped_levels{0};
    int nz{0};
};

//! How far a checkpoint's node height may lie from this build's for a
//! restart (m): 64 ulp of the height H of the top level (Mesh::zlevels().back()). A compiler that contracts
//! the mesh build's multiply-adds differently moves a node by up to 1.5 ulp of
//! H (measured: BTF, STF with capping, Sullivan, Askervein, a 5.3 km deep
//! domain); a changed mesh or terrain input moves it by orders more (1e-9 m
//! of hill height is refused). An STF cap that flips on a rounded value would
//! move nodes beyond it, so acceptance across builds is likely, not certain.
inline amrex::Real restart_height_tolerance (amrex::Real H)
{
    return 64 * std::numeric_limits<amrex::Real>::epsilon() * H;
}

//! The terrain-following mesh: node heights z_phys_nd (held
//! by the State, which checkpoints them) and the metric terms derived from
//! them with ERF's kernels (extern_erf/ERF_TerrainMetrics.cpp):
//!   detJ  cell volume factor, (cell volume) / (dx dy dzeta);
//!   ax, ay, az  face area factors of the x-, y- and z-faces;
//!   z_cc  height of each cell centre.
//! The terrain slopes dz/dx, dz/dy at faces come from ERF's inline helpers
//! in ERF_TerrainMetrics.H (Compute_h_xi_*, Compute_h_eta_*) where needed.
class Mesh
{
public:
    //! Allocate the metric fields on the cell-centred BoxArray ba.
    void define (const amrex::BoxArray& ba, const amrex::DistributionMapping& dm);

    //! Build z_phys_nd from the inputs: z-levels (make_zlevels), the ground
    //! (fill_terrain_surface) and ERF's terrain-fitted coordinates with
    //! terrain.smoothing; then the metrics. ground_edit, when given, is
    //! called on z_phys_nd between the ground and the coordinates (the k = 0
    //! slab holds the ground, ghost nodes included; a nested patch's ground
    //! blend, NestFaces.H). levels_edit, when given, is called with z_phys_nd
    //! and the z-levels right after the terrain-fitted coordinates, before the
    //! ghost nodes are refilled and the metrics computed (a joint run's nest:
    //! follow_parent_levels, NestFaces.H).
    using GroundEdit = std::function<void(amrex::MultiFab&)>;
    using LevelsEdit = std::function<void(amrex::MultiFab&, const amrex::Vector<amrex::Real>&)>;
    void build (const Inputs& in, const amrex::Geometry& geom, amrex::MultiFab& z_phys_nd,
                const GroundEdit& ground_edit = nullptr, const LevelsEdit& levels_edit = nullptr);

    //! As build, for a ground already written into the k = 0 slab of
    //! z_phys_nd (ghost nodes in x and y included); terrain.type is not used.
    void build_from_ground (const Inputs& in, const amrex::Geometry& geom, amrex::MultiFab& z_phys_nd,
                            const LevelsEdit& levels_edit = nullptr);

    //! After a restart: rebuild the nodes and the metrics from the inputs,
    //! check the rebuilt nodes are within restart_height_tolerance of the
    //! checkpoint's z_phys_nd on every valid node (abort, naming io.restart,
    //! if the mesh or terrain inputs changed; say so in the log when the nodes
    //! differ within it), and leave the rebuilt nodes, ghosts included, in
    //! z_phys_nd.
    void check_restart (const Inputs& in, const amrex::Geometry& geom,
                        amrex::MultiFab& z_phys_nd, const GroundEdit& ground_edit = nullptr,
                        const LevelsEdit& levels_edit = nullptr);

    //! For node heights built by another Mesh (from) and copied onto this
    //! mesh's layout, ghost nodes included (a hierarchy level gathered onto
    //! one box with ParallelCopy): take from's z-levels and STF count, then
    //! compute the metrics and the quality report from z_phys_nd.
    void adopt (const Mesh& from, const amrex::Geometry& geom, amrex::MultiFab& z_phys_nd);

    [[nodiscard]] const amrex::Vector<amrex::Real>& zlevels () const { return m_zlevels; }
    [[nodiscard]] const MeshQuality& quality () const { return m_quality; }
    //! The smallest detJ over the valid cells (detJ.min(0)), kept when the
    //! metrics are made: the mesh does not change during a run, and the
    //! pressure correction reads it every iteration.
    [[nodiscard]] amrex::Real min_detJ () const { return m_min_detJ; }

    //! The report as printed: one "name = value" line per entry, and a
    //! warning line when STF smoothing was capped.
    [[nodiscard]] std::string quality_report () const;

    //! Fill quality() from the mesh. Public because it launches device
    //! kernels (CUDA does not allow them in private member functions).
    void make_quality (const amrex::Geometry& geom, const amrex::MultiFab& z_phys_nd);

    //! Close the faces that buildings block (docs/buildings.rst): from now on
    //! the mass fluxes and the pressure correction use flux_area(d) = a_d (1 - beta_face[d])
    //! and fluid() masks the solid cells. The metric ax, ay, az stay as they are: the
    //! pressure gradient and the slopes read them. Call it after the wall distance
    //! and the first guess, whose Poisson solves know nothing of the buildings.
    void set_open_faces (const amrex::MultiFab& beta_x, const amrex::MultiFab& beta_y, const amrex::MultiFab& beta_z,
                         const amrex::MultiFab& beta_cell, const amrex::Geometry& geom);
    [[nodiscard]] bool has_open_faces () const { return m_has_open; }
    //! The area of the mass flux through the d-faces: the metric without buildings.
    [[nodiscard]] const amrex::MultiFab& flux_area (int d) const
    {
        const amrex::MultiFab& a = (d == 0) ? ax : (d == 1) ? ay : az;
        return m_has_open ? m_flux_area[static_cast<std::size_t>(d)] : a;
    }
    //! 1 - beta_face[d], with the ghost layers of the areas: periodic images, else the nearest domain column's
    //! (1 below and above the mesh).
    [[nodiscard]] const amrex::MultiFab& open_fraction (int d) const { return m_open[static_cast<std::size_t>(d)]; }
    //! 1 in a cell with fluid, 0 in a solid one (no ghost cells).
    [[nodiscard]] const amrex::MultiFab& fluid () const { return m_fluid; }

    amrex::MultiFab detJ;
    amrex::MultiFab ax, ay, az;
    amrex::MultiFab z_cc;

private:
    void make_metrics (const amrex::Geometry& geom, amrex::MultiFab& z_phys_nd);

    amrex::Vector<amrex::Real> m_zlevels;
    MeshQuality m_quality;
    amrex::Real m_min_detJ{0};
    bool m_has_open{false};
    std::array<amrex::MultiFab, 3> m_open, m_flux_area;
    amrex::MultiFab m_fluid;
};

//! Free-stream residual of the metric terms: for a uniform physical velocity
//! (U, V, 0) the discrete divergence through each cell's six faces,
//!   (U (ax(i+1) - ax(i)) / dx + V (ay(j+1) - ay(j)) / dy
//!    - [U (zx(k+1) - zx(k)) + V (zy(k+1) - zy(k))] / dzeta) / detJ,
//! with zx, zy the coordinate-surface slopes at z-faces (ERF's
//! Compute_h_xi_AtKface / Compute_h_eta_AtKface). Zero for metrics that
//! satisfy the geometric conservation law. Returns the largest |value| over
//! the valid cells.
amrex::Real free_stream_divergence (const Mesh& mesh, const amrex::Geometry& geom,
                                    const amrex::MultiFab& z_phys_nd, amrex::Real U, amrex::Real V);

//! The height H of the residual scales (U^2/H, U/H, ...): the depth of the
//! layers, zlevels().back() - zlevels().front(). With mesh.stretch_ratio or
//! mesh.zlevels_file the top level is not prob_hi z, which then sets only the
//! computational spacing. Where the two agree to 1000 machine epsilons (a uniform
//! mesh, whose top nz dz can differ from prob_hi z in the last bits) it is
//! prob_hi z - prob_lo z, so uniform meshes keep their scales bit for bit.
//! Aborts on a mesh without levels.
amrex::Real residual_scale_height (const Mesh& mesh, const amrex::Geometry& geom);

} // namespace steer

#endif
