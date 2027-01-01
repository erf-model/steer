#ifndef STEER_BOUNDARYCONDITIONS_H_
#define STEER_BOUNDARYCONDITIONS_H_

// Domain boundary conditions: one type per domain face, the
// ghost-cell fills that express it, the rows of the residual and of the
// implicit side it replaces, the pressure boundary types the Poisson layer
// needs, and the optional Rayleigh and sponge layers.
//
// Face types (ERF's names in parentheses, which get_fft_bc reads):
//   periodic       (Periodic)      the geometry's periodic directions, and only those
//   inflow         (Inflow)        every field takes the inflow profile (InflowProfile.H)
//                                  at its height above the ground; p' zero gradient
//   outflow        (Outflow)       zero gradient; p' = 0 on the face; the ghost cells'
//                                  transport fluxes mirror the cells inside
//                                  (bc.outflow_transport = mirror, outflow_transport)
//   slip_wall      (SlipWall)      normal velocity 0; tangential velocity, theta and
//                                  k zero gradient (at the top theta's gradient is
//                                  bc.zhi_theta_grad instead); p' zero gradient
//   no_slip_wall   (NoSlipWall)    velocity 0 on the face; theta, k, p' zero gradient
//   surface_layer  (surface_layer) the ground with the wall model (SurfaceLayer.H):
//                                  w = 0; u, v and theta continued below the ground
//                                  with the wall law's gradient at the first cell
//                                  centre; k and p' zero gradient
//   geostrophic    (SlipWall)      the top held at the geostrophic wind (u_g, v_g of
//                                  the Coriolis options), w = 0; theta as slip_wall
//   nest           (Inflow)        a lateral face of a nested patch (NestFaces.H): the
//                                  normal velocity on the face and u, v, w, theta and k
//                                  in the ghost cells are the parent run's
//                                  (bc.nest_parent); p' zero gradient
//   mass_inflow_outflow (Outflow)  a lateral face that is inflow where the inflow profile
//                                  enters the domain and outflow where it leaves, point
//                                  by point at each ghost point's height above the
//                                  ground (fixed for the run: the profile decides, not
//                                  the solution). p = 0 on the whole face. Where the
//                                  profile enters more steeply than
//                                  bc.mio_inflow_angle the normal velocity is fixed to
//                                  the profile and carries no p' flux; elsewhere it is
//                                  free (zero gradient) with p' = 0, so its flux comes
//                                  from the pressure correction (at angle 90, OpenFOAM's
//                                  inletOutlet with a fixed pressure); where the profile
//                                  enters, the
//                                  tangential velocity, theta and k ghosts take the
//                                  profile (w: 0), elsewhere zero gradient. The
//                                  transport mirror (bc.outflow_transport = mirror)
//                                  acts where the profile leaves.
// On the ground and the top the normal velocity's value is the one with no
// flux through the face, Omega = 0: w = z_x u_f + z_y v_f (MassFlux_K.H), 0
// over flat ground; the initializer's first guess uses the same
// (Initializer.H).
//
// Ghost fills (two layers, the state's ngrow_state). Along the face normal
// with interior values c0, c1 (first and second inside) and ghosts g1, g2:
//   zero gradient  g1 = c0,  g2 = c1
//   odd            g1 = -c0, g2 = -c1           (the value is 0 on the face)
//   value V        g1 = 2V - c0, g2 = 2V - c1   (the value is V on the face)
//   profile        g = P(h)  at each ghost point's own height h above the ground
//   gradient G     g1 = c1 - (z1 - z_g1) G,  g2 = g1 - (z_g1 - z_g2) G
//                  (the centred difference at c0 equals G; z are the points' heights)
// A face-normal velocity has a valid point on the face: a value V is set
// there and the ghosts mirror the interior about it. The directions are
// filled x, then y, then z, each over the ghosts the earlier ones filled, so
// every corner ghost gets a value (the Poisson layer's fill_bc_ghosts does
// the same). A homogeneous fill (for a perturbation vector, jvp) uses V = 0,
// P = 0, G = 0.
//
// Residual rows: the face points of a Dirichlet normal velocity (inflow,
// the walls, the ground, the top) are R = q - V, and the implicit side gets
// the identity row there. The first interior row along a face folds its
// coupling to the ghost: into the diagonal, +a_g for a value or odd ghost
// (g = 2V - c0, -c0) and -a_g for zero gradient (g = c0); onto the opposite
// neighbour for a gradient fill (g1 = c1 + ...) and for a normal velocity's
// even mirror about its face point (outflow, g1 = n1). The ground's own
// diffusive coupling is the wall model's (SurfaceLayer.H) and is already gone.
//
// Pressure: the Poisson boundary types follow ERF's get_fft_bc exactly:
// periodic where the geometry is, odd (Dirichlet p' = 0) for outflow and
// mass_inflow_outflow, even (Neumann) for every other type.
//
// A nest face's fills, rows and relaxation zone are NestFaces'; this class
// calls them (the fills after each direction's own, the rows after its own,
// the zone with the damping).
//
// Damping, off by default (ERF's rayleigh_zdamp, rayleigh_dampcoef and
// sponge_strength):
//   Rayleigh  R += c(z) (q - q_ref) above z_damp,  c = coef sin^2(pi/2 (z - z_damp)/(z_top - z_damp))
//   sponge    R += c(s) (q - q_ref) within `width` of an inflow or outflow face, s the
//             distance to it,  c = strength (1 - s/width)^2
// with q_ref the inflow profile's wind, theta and k, and 0 for w. With
// bc.rayleigh_reference = parent the Rayleigh layer's q_ref is the parent
// run's field at the point, w included (a patch: the wind aloft stays the
// parent's while the patch's own ground shapes the flow below). Both are
// sources inside residual() (jvp sees them) and c is on the implicit
// diagonal (the line solves see it).

#include "Forcing.H"
#include "InflowProfile.H"
#include "Mesh.H"
#include "Poisson.H"
#include "Residual.H"
#include "State.H"
#include "SurfaceLayer.H"

#include <AMReX_Array.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>

#include <array>
#include <string>
#include <vector>

namespace steer {

enum class FaceType { periodic, inflow, outflow, slip_wall, no_slip_wall, surface_layer, geostrophic, nest,
                      mass_inflow_outflow };

//! Whether the inflow profile reaches the domain through this lateral face type: inflow, or mass_inflow_outflow
//! (where the profile enters).
inline bool takes_profile (FaceType t) { return t == FaceType::inflow || t == FaceType::mass_inflow_outflow; }
//! Whether this face type fixes p' = 0 (outflow, mass_inflow_outflow): the pressure level and a sink for the flux.
inline bool fixes_pressure (FaceType t) { return t == FaceType::outflow || t == FaceType::mass_inflow_outflow; }

class MastRelaxation;
class NestFaces;

//! The face type's name in the inputs (bc.xlo etc.), and ERF's name for it.
const char* face_type_name (FaceType t);
const char* erf_bc_name (FaceType t);
//! The type for an inputs name; aborts, naming the key, on an unknown name.
FaceType face_type_from_name (const std::string& name, const std::string& key);

struct BoundaryInputs
{
    //! Indexed by amrex::Orientation (xlo, ylo, zlo, xhi, yhi, zhi).
    std::array<FaceType, 6> face{FaceType::periodic, FaceType::periodic, FaceType::surface_layer,
                                 FaceType::periodic, FaceType::periodic, FaceType::slip_wall};
    InflowProfileOptions inflow;
    //! theta_ref(z) (K at heights in m), the hydrostatic reference and the
    //! inflow's theta; default 300 K. theta_ref is read at the absolute height
    //! unless bc.theta_ref_height = above_ground (ReferenceProfile::above_ground).
    ReferenceProfile theta_ref{amrex::Vector<amrex::Real>{0}, amrex::Vector<amrex::Real>{300}, false};
    //! d theta / dz imposed through the top (K/m), slip_wall and geostrophic tops.
    amrex::Real zhi_theta_grad{0};
    //! The velocity of a no_slip_wall face (m/s; bc.<face>_wall_velocity = u v w,
    //! the normal component 0): a moving wall (the lid of a cavity). Indexed
    //! like face.
    std::array<amrex::Array<amrex::Real, 3>, 6> wall_velocity{};
    //! Rayleigh layer: start height (m, > 0 enables) and coefficient (1/s, >= 0).
    amrex::Real rayleigh_zdamp{0};
    amrex::Real rayleigh_dampcoef{0};
    //! The fields the Rayleigh layer damps (bc.rayleigh_fields, names among
    //! u v w theta tke; default all; ERF's hill decks damp w alone). The
    //! sponge damps every field.
    std::array<bool, 5> rayleigh_fields{true, true, true, true, true};
    //! bc.rayleigh_height: the height the layer's coefficient and theta
    //! reference use (u, v and k relax towards the inflow profile at the
    //! height above the ground, as the inflow itself),
    //! absolute (ERF) or above the local ground (a layer that follows a
    //! tall ridge).
    bool rayleigh_above_ground{false};
    //! bc.rayleigh_reference = parent: the layer relaxes every field of
    //! bc.rayleigh_fields towards the parent run's field at the same point
    //! (NestFaces::parent_fields; a patch with bc.nest_parent), not towards
    //! the bc.inflow_* profile, the sounding and 0 for w (profile, the default).
    bool rayleigh_parent{false};
    //! bc.rayleigh_zi_file ("x y zi" points, m; RayleighColumn.H): with bc.rayleigh_reference = parent the layer
    //! also starts at bc.rayleigh_zi_factor zi above the ground of each column and reaches the full rate
    //! bc.rayleigh_zi_depth zi higher. The layer of bc.rayleigh_zdamp stays: the rate is the larger of the two.
    std::string rayleigh_zi_file;
    amrex::Real rayleigh_zi_factor{1};
    amrex::Real rayleigh_zi_depth{1};
    //! bc.rayleigh_parent_w = zero: with bc.rayleigh_reference = parent, w relaxes towards 0, not towards the
    //! parent's w (parent, the default).
    bool rayleigh_parent_w_zero{false};
    //! The height of the terrain's zero in the mesh's frame (m), from which absolute heights
    //! (bc.rayleigh_zdamp with bc.rayleigh_height = absolute) are measured: terrain.flat_height on an
    //! immersed ground (terrain.representation = immersed_forcing or hybrid), whose mesh is shifted that far below
    //! the terrain's zero; 0 on a mesh that follows the terrain. Not a key.
    amrex::Real height_origin{0};
    //! bc.outflow_transport: the transport fluxes of the ghost cells outside
    //! an outflow face are the mirror image of the edge cells' (mirror, the
    //! default; outflow_transport), or computed from the ghosts' own
    //! velocities and flat geometry (from_velocity).
    bool outflow_mirror_transport{true};
    //! bc.mio_inflow_angle (degrees, [0, 90]): on a mass_inflow_outflow face the normal velocity is fixed to the
    //! profile where the profile enters at a steeper angle than this (profile_fixes), free elsewhere; 0 fixes
    //! every entering point, 90 none.
    amrex::Real mio_inflow_angle{6};
    //! Sponge: width (m, > 0 enables) and strength (1/s, >= 0).
    amrex::Real sponge_width{0};
    amrex::Real sponge_strength{0};
    //! The bc.* keys given (a key with no effect for the face types is an error).
    std::vector<std::string> given;
    //! Set by the caller when the inflow profile is used without an inflow
    //! face (the initializer's first guess on a periodic domain): the
    //! bc.inflow_* keys are then checked and not refused.
    bool profile_needed{false};
    //! bc.nest_parent: the checkpoint directory of the parent run of a nested
    //! patch (NestParent.H); empty: none. Read with init.first_guess = nest,
    //! which it requires and which requires it.
    std::string nest_parent;
    //! bc.nest_relax_width: the relaxation zone inside each nest face, in
    //! cells (NestFaces.H; 0: none), and bc.nest_relax_factor: its rate as a
    //! multiple of the parent's inward speed over the zone's width.
    int nest_relax_width{0};
    amrex::Real nest_relax_factor{1};
    //! bc.nest_ratio: the patch's refinement of the parent in x and y
    //! (NestParent.H; 2, 4, 8 or 16; z: 1). Checked by check_nest_run.
    int nest_ratio{2};
    //! A nest of nest.names (apply_nest_boundary_inputs): its Rayleigh layer is
    //! the outer deck's, which damps the parent the same way over the
    //! footprint, so u, v and k may be damped with nest faces (towards the
    //! bc.inflow_* profile both share). Not an input.
    bool rayleigh_from_outer{false};
};

//! Whether a lateral face is a nest face.
bool has_nest_face (const BoundaryInputs& in);

//! Give the wall model and the inflow profile's equilibrium k and nu_t the
//! closure's constants (turb.Cmu0, turb.kappa, and the length cap
//! turb.max_geom_lscale for the inflow), so the log law, the wall k, the
//! inflow k and the closure agree when either is changed.
void use_closure_constants (BoundaryInputs& bin, SurfaceLayerOptions& surf, amrex::Real Cmu0, amrex::Real kappa,
                            amrex::Real max_geom_lscale);

//! Read the bc.* keys (no range checks).
BoundaryInputs read_boundary_inputs ();

//! Range and consistency checks, one message per problem naming the key:
//! periodic faces exactly where the geometry is periodic; inflow and outflow
//! on lateral faces only; the ground surface_layer, slip_wall or
//! no_slip_wall; the top slip_wall, no_slip_wall or geostrophic (which needs
//! Coriolis with geostrophic forcing); damping values in range; keys that
//! have no effect for the chosen types. ztop is the mesh's top level
//! (Mesh::zlevels().back()), where the Rayleigh layer ends: with
//! mesh.stretch_ratio or mesh.zlevels_file it differs from prob_hi z.
std::vector<std::string> check_boundary_inputs (const BoundaryInputs& in, const amrex::Geometry& geom,
                                                const CoriolisOptions& coriolis, amrex::Real ztop);
//! The same for a mesh whose top level is prob_hi z (uniform layers, or
//! mesh.dz0 without mesh.stretch_ratio).
std::vector<std::string> check_boundary_inputs (const BoundaryInputs& in, const amrex::Geometry& geom,
                                                const CoriolisOptions& coriolis);

//! The Poisson layer's boundary types for these faces, as ERF's get_fft_bc.
PoissonBC poisson_bc_from_faces (const BoundaryInputs& in, const amrex::Geometry& geom);

//! The boundary conditions of one run.
class BoundaryConditions
{
public:
    //! Aborts, naming the key, on invalid inputs for this geometry.
    BoundaryConditions (const BoundaryInputs& in, const amrex::Geometry& geom, const Mesh& mesh,
                        const CoriolisOptions& coriolis);

    //! Fill every ghost cell of the state's u, v, w, p, theta and tke (two
    //! layers) and set the Dirichlet face points: periodic images, then the
    //! x faces, the y faces and the z faces. With a surface_layer ground the
    //! surface state is computed from q (after the lateral fills, which it
    //! reads) with the given options, and returned in surface_out if asked.
    //! homogeneous: the fill for a perturbation vector (values, profiles and
    //! gradients 0; no surface state is needed).
    void fill_ghosts (State& q, const SurfaceLayerOptions* surface_opt, const BuoyancyOptions& buoyancy,
                      bool homogeneous = false, SurfaceState* surface_out = nullptr) const;

    //! bc.outflow_transport = mirror: overwrite the ghost faces of the
    //! transport fluxes F (MassFlux.H transport_fluxes: a_x u, a_y v and Omega
    //! = w - z_x u - z_y v, one ghost layer) outside each outflow face (and
    //! each mass_inflow_outflow face where the profile leaves) so that
    //! each ghost cell is the mirror image of the cell inside it: the
    //! tangential fluxes and Omega mirror the cells inside, and the normal
    //! flux continues linearly through its value on the boundary face f,
    //! F(f + m) = 2 F(f) - F(f - m), m counted outwards. A ghost cell then
    //! has the edge cell's divergence (in index space), and the
    //! face point's control volume (half in the ghost cell) the edge cell's
    //! net flux. The ghost node columns take the face node's height (Mesh.H),
    //! so the fluxes computed from the copied velocities in a ghost cell over
    //! a sloping face have a vertical flux of about z_x u that the domain does
    //! not have. x faces first, then y faces (the corners). Nothing with
    //! bc.outflow_transport = from_velocity. Call after transport_fluxes.
    //! z_nd: the state's node heights (the heights of the mass_inflow_outflow points).
    void outflow_transport (amrex::Array<amrex::MultiFab, AMREX_SPACEDIM>& F, const amrex::MultiFab& z_nd) const;

    //! The Dirichlet rows of the residual: R = q - V on the face points of
    //! the normal velocities (V = 0 when homogeneous).
    void apply_rows (const State& q, ResidualFields& R, bool homogeneous = false) const;

    //! The implicit-side coefficients A (ImplicitOperator.H) of equation eq at
    //! loc: the damping coefficient on the diagonal, identity rows on the
    //! Dirichlet face points, and the ghost couplings of the first interior
    //! rows folded into the diagonal. After apply_wall_to_implicit (the wall
    //! model's rows are folded first; Residual.cpp keeps the order).
    void apply_to_implicit (Equation eq, Loc loc, const amrex::MultiFab& z_nd, amrex::MultiFab& A) const;

    //! The Dirichlet face points of equation eq at loc (the identity rows of
    //! apply_to_implicit): mask = 1 there, 0 elsewhere. mask: one component at
    //! loc on the mesh's layout, no ghosts needed (defined here if empty).
    //! z_nd: the node heights (mass_inflow_outflow's rows depend on the profile at each face point's height).
    void dirichlet_rows (Equation eq, Loc loc, const Mesh& mesh, const amrex::MultiFab& z_nd, amrex::MultiFab& mask) const;

    //! The damping sources (nothing when both layers are off). Before
    //! apply_rows, which overwrites the Dirichlet face points it touches.
    void add_damping (const State& q, ResidualFields& R) const;
    //! Its diagonal, c(x, y, z), added to the implicit side (apply_to_implicit calls it).
    void add_damping_to_implicit (Equation eq, Loc loc, const amrex::MultiFab& z_nd, amrex::MultiFab& A) const;
    //! bc.rayleigh_reference = parent: the Rayleigh layer's source c(z) (q - q_parent) for the fields of
    //! bc.rayleigh_fields, q_parent the nest faces' parent fields (set_nest_faces first; aborts otherwise), 0 for w
    //! with bc.rayleigh_parent_w = zero; c also has the columns' layer with bc.rayleigh_zi_file (set_rayleigh_zi).
    //! Public for the device kernel; add_damping calls it.
    void add_rayleigh_to_parent (const State& q, ResidualFields& R) const;

    //! The canopy cells (f > 0 in the drag field f, cell-centred on the mesh's
    //! layout; valid cells of every rank) in the first cell column inside an
    //! inflow face, and inside a damping layer at the cell centre (the sponge,
    //! or the Rayleigh layer when it damps u, v, theta or k: bc.rayleigh_fields).
    //! z_nd: the mesh's nodes. The inflow profile and the damping targets
    //! ignore the drag there.
    struct CanopyZoneCounts
    {
        amrex::Long inflow{0};
        amrex::Long damping{0};
    };
    [[nodiscard]] CanopyZoneCounts canopy_in_boundary_zones (const amrex::MultiFab& f, const amrex::MultiFab& z_nd) const;

    [[nodiscard]] const BoundaryInputs& inputs () const { return m_in; }
    [[nodiscard]] const InflowProfile& profile () const { return m_profile; }
    [[nodiscard]] bool damping_on () const { return m_in.rayleigh_zdamp > 0 || m_in.sponge_width > 0; }

    //! simplec.theta = frozen: fill theta's two ground ghost layers by the
    //! linear extension of the column's first two cells (below a ground face
    //! of the domain), in place of the wall law's gradient, so the first cell's
    //! centred d theta/dz (the closure's N^2) is the prescribed profile's
    //! between the first two cells. Off by default; not in homogeneous fills.
    void set_theta_ground_extension (bool on) { m_theta_ground_extension = on; }

    //! The nest faces' values, rows and relaxation zone (NestFaces.H), which
    //! must outlive this object and its copies. Needed before the first fill
    //! when a face is nest (fill_ghosts aborts without it).
    void set_nest_faces (const NestFaces* nest) { m_nest = nest; }
    //! The map of bc.rayleigh_zi_file on this level (read_rayleigh_zi_map: the ground slab of the cells' boxes,
    //! one lateral ghost ring), which must outlive this object and its copies. Needed before the first residual
    //! when the file is given (add_damping aborts without it).
    void set_rayleigh_zi (const amrex::MultiFab* zi) { m_zi = zi; }

    //! The relaxation towards measured profiles (mast.*, MastRelaxation.H) on this level, which must outlive this
    //! object and its copies; null: none. add_damping adds its source, apply_to_implicit its diagonal.
    void set_mast (const MastRelaxation* mast) { m_mast = mast; }

    //! The solid fractions of the x and y faces of an immersed ground (Buildings::beta_face; buildings decks pass none),
    //! which must outlive this object and its copies; null: none. An inflow face's normal velocity is then 0
    //! where the face is solid (fraction 1), not the profile's value: the solid rows of the momentum residual
    //! (BuildingForcing::apply_rows) ask for 0 there, and a cell made solid by buildings.small_volfrac still
    //! has a height above the ground, so the profile alone would give it a wind.
    void set_solid_faces (const amrex::MultiFab* fx, const amrex::MultiFab* fy) { m_solid_face = {fx, fy}; }

    //! The slabs outside the domain of one layout, each with the box that
    //! owns it (the ghost-copy exchange at the end of fill_ghosts).
    struct GhostSlabs
    {
        amrex::BoxArray ba;               //!< the field's layout (index type included)
        amrex::DistributionMapping dm;
        amrex::BoxArray slabs;
        amrex::DistributionMapping slab_dm;
        amrex::Vector<int> owner;         //!< the box of ba each slab belongs to
    };

private:
    [[nodiscard]] const GhostSlabs& ghost_slabs (const amrex::MultiFab& mf) const;
    void sync_ghost_copies (amrex::MultiFab& mf) const;

    BoundaryInputs m_in;
    amrex::Geometry m_geom;
    const Mesh& m_mesh;   //!< the run's mesh; it outlives this object and its copies
    CoriolisOptions m_coriolis;
    InflowProfile m_profile;
    bool m_theta_ground_extension{false};   //!< set_theta_ground_extension
    const NestFaces* m_nest{nullptr};       //!< set_nest_faces
    const amrex::MultiFab* m_zi{nullptr};   //!< set_rayleigh_zi
    const MastRelaxation* m_mast{nullptr};  //!< set_mast
    std::array<const amrex::MultiFab*, 2> m_solid_face{nullptr, nullptr};   //!< set_solid_faces
    //! Built once per layout: a new BoxArray per fill would rebuild AMReX's
    //! copy pattern every time. The cache holds its layouts (no id reuse).
    mutable std::vector<GhostSlabs> m_ghost_slabs;
};

} // namespace steer

#endif
