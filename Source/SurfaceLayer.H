#ifndef STEER_SURFACELAYER_H_
#define STEER_SURFACELAYER_H_

// Surface layer and wall treatment.
//
// Each ground column gets a friction velocity u* from Monin-Obukhov
// similarity (MOST) at a reference height above the ground:
//
//   u* = kappa U / max(ln((d + z0) / z0) - psi_m(d / L), m),   1/L = -kappa g q / (u*^3 theta_0),
//
// - U = max(|U_t|, 0.1 m/s), U_t the wind parallel to the ground at the
//   reference height (ERF's 0.1 m/s floor);
// - d = h / |A| the distance normal to the ground of a point at vertical
//   height h above it, |A| = sqrt(1 + z_x^2 + z_y^2) from the column's ground
//   slopes; the log law in d + z0 matches the closure's l_g = kappa (d + z0)
//   (Closure.H) and ERF's neutral check, u = (u*/kappa) ln((z + z0)/z0);
// - z0 the roughness, per column from a map with bc.surface_z0_file
//   (SurfaceRoughness.H); q the kinematic surface heat flux (K m/s, upward > 0),
//   per column from bc.surface_heat_flux_file or the PV tables' shadow
//   (GroundHeatFlux.H), else bc.surface_heat_flux;
//   g and theta_0 the buoyancy options' (Forcing.H), psi_m the Businger-Dyer
//   function of ERF (extern_erf/ERF_MOSTUtils.H, unchanged), z/L clamped to
//   [-100, 100] and the denominator kept >= m (strong convection at low wind
//   would otherwise give u* < 0). bc.surface_denominator_floor sets m:
//   log_law (default) m = min(ln((d + z0)/z0), 1), so the neutral u* is the
//   log law's at every height, as in the inflow profile and the column guess;
//   one, m = 1: the neutral u* is then below the log law's
//   when the reference point is below (e - 1) z0 = 1.72 z0. Both are the same
//   where ln((d + z0)/z0) >= 1. Below that, with either floor, an unstable
//   psi_m > 0 meets the floor at once and u* stays at its floor value, and
//   on the stable side m = 1 also bound weakly stable cases that log_law
//   leaves to the MOST relation;
// - neutral: the log law; heat_flux: solved by Newton's method to round-off
//   (so the residual is a smooth function of the state, as jvp needs), from
//   the neutral value, u* >= 0.001 m/s in L; obukhov_length: 1/L given, u*
//   in closed form; surface_temperature: the ground's theta given, z/L from
//   the bulk Richardson number of the reference point (SurfaceTemperature.H).
// A column whose solve fails, or gives u* <= 0, stops the run.
//
// The reference height: the default is each column's first cell centre.
// Otherwise the wind is found on the column at the given vertical height, in
// the interval [h_k, h_{k+1}) of the cell-centre heights above the ground
// (half-open: a height on a centre belongs to the interval above it, as in
// ERF#3982), interpolated linearly in ln(d + z0): exact for the neutral log
// law, within 0.7 % unstable and 0.5-7 % stable (L = 100-20 m, dz = 2-20 m) for
// MOST profiles. The ground under a column is the mean of its four nodes.
//
// What crosses the ground then:
//  * momentum: the kinematic wall stress u*^2 U_t / U per unit ground area,
//    along the ground wind, times |A| per unit horizontal area, as the ground
//    flux of the u and v control volumes (the mean of the two columns that
//    share the edge). Its component across the ground is zero; its vertical
//    component acts on the half control volume of w at the ground, a
//    boundary row, and is dropped (as in ERF, whose MOST stress enters only
//    the u and v rows; ERF leaves out |A| unless most.terrain_rotate is set);
//  * theta: the flux -q |A| (zero for neutral);
//  * k: no flux through the ground, and in the first cell the wall value
//      k_w = (u*^3 + kappa B d_0)^(2/3) / Cmu0^2,  B = g q / theta_0 if q > 0, else 0
//    (Axell and Liungman 2001, Eq. 16, as ERF, with d_0 the first centre's
//    normal distance), held as a Dirichlet row R_k = a (k - k_w) or added as
//    a relaxation source a (k - k_w), a = max(u*, 0.01) / d_0. The source is
//    weak (a is close to the natural production rate); Dirichlet is the
//    default, as ERF's dirichlet_k.
// The wall eddy viscosity consistent with this log law is kappa u* (d + z0).
//
// The wall model replaces only the ground faces' diffusive fluxes. MUSCL
// convection and the cross-metric and transposed-stress terms of the first
// cells still read the ghost cells below the ground, which the boundary
// conditions (BoundaryConditions.H) fill. The state's z-column must be whole in
// every box (the mesh's BoxArray), with the ground at the domain's low z.

#include "CVFluxes.H"
#include "Forcing.H"
#include "Mesh.H"
#include "StabilityFunctions.H"
#include "State.H"
#include "SurfaceRoughness.H"
#include "SurfaceTemperature.H"

#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>

#include <string>
#include <vector>

namespace steer {

//! MOST's gradient functions phi_m and phi_h of zeta = d/L (Businger-Dyer, as
//! ERF's similarity_funs::calc_phi_m/calc_phi_h, which
//! SimilarityFunctions.MatchTheReferenceTable pins). Written without a select
//! on the sign of zeta, and with the clamps as arithmetic (|zeta| forms), not
//! as min/max: the compiler evaluates both arms of a select, moves a select
//! past a sqrt or a division (they cannot fail in its model), and drops a
//! clamp inside an arm where it knows the sign; the sqrt of 1 - 16 zeta for a
//! stable zeta > 1/16 then raises the invalid-operation trap although its
//! value is unused. Here the argument of the sqrt is
//! 1 + 8 (|zeta| - zeta) >= 1 for every zeta, in every form.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void most_phi (amrex::Real zeta, amrex::Real& phi_m, amrex::Real& phi_h) noexcept
{
    most_phi(zeta, StableCoefficients{}, phi_m, phi_h);   // Businger-Dyer, Dyer 1974's 5 and 16 (ERF's values)
}

struct SurfaceLayerOptions
{
    enum class Stability { neutral, heat_flux, obukhov_length, surface_temperature };
    enum class WallK { dirichlet, source };
    //! The floor m of the MOST denominator: log_law m = min(ln((d + z0)/z0), 1),
    //! one m = 1.
    enum class DenominatorFloor { log_law, one };

    //! Roughness length z0 (m, > 0): bc.surface_z0, every column's when z0_map is null.
    amrex::Real z0{amrex::Real(0.1)};
    //! bc.surface_z0_file: a file of "x y z0" points (empty: the uniform z0).
    std::string z0_file;
    //! The level's roughness map from z0_file (SurfaceRoughness.H; null: the
    //! uniform z0). The level that owns the map sets it (LevelSolver); every
    //! reader of these options on that level then takes z0 per column.
    const amrex::MultiFab* z0_map{nullptr};
    //! A hybrid mesh (terrain.representation = hybrid; HybridTerrain.H: hybrid_immersed_columns): 1 in the
    //! columns whose lower face lies inside the terrain (the first cell is cut or solid, and the immersed
    //! ground's wall law acts above it), 0 where the lower face is the ground. In the columns of 1 the
    //! surface layer puts no stress on the lower face (tau and drag are 0: the solid faces hold no slip)
    //! and no wall row on k (the solid cells hold the k floor, the cut cell the immersed ground's row).
    //! Null: every column's lower face is the ground. On the surface state's layout, with its ghost
    //! columns; the level that owns the mask sets it (LevelSolver).
    const amrex::MultiFab* immersed_columns{nullptr};
    //! Reference height above the ground, vertical (m); <= 0 means each
    //! column's first cell centre. Otherwise it must lie between the first
    //! and last cell-centre heights of every column.
    amrex::Real zref{0};
    Stability stability{Stability::neutral};
    //! Kinematic surface heat flux q (K m/s, positive upward), heat_flux only: every column's when heat_flux_map is
    //! null; with a map, the value of the column guess and the inflow (the ground upstream of the map).
    amrex::Real heat_flux{0};
    //! bc.surface_heat_flux_file: a file of "x y q" points (empty: no map; GroundHeatFlux.H), heat_flux only.
    std::string heat_flux_file;
    //! The level's heat-flux map (GroundHeatFlux.H: from heat_flux_file, or the PV tables' shadow on level 0; null:
    //! the uniform heat_flux). The level that owns the map sets it (LevelSolver); on the roughness map's layout.
    const amrex::MultiFab* heat_flux_map{nullptr};
    //! bc.surface_inv_obukhov_length: 1/L (1/m; > 0 stable, < 0 unstable), obukhov_length only: every column's when
    //! inv_L_map is null. z/L is then given, u* follows in closed form and the column's flux (SurfaceState::qflux)
    //! is the one that u* carries, -u*^3 theta_0 / (kappa g L).
    amrex::Real inv_L{0};
    //! bc.surface_inv_obukhov_length_file: a file of "x y 1/L" points (empty: no map), obukhov_length only.
    std::string inv_L_file;
    //! The level's 1/L map (read by the level that owns it, as heat_flux_map; null: the uniform inv_L).
    const amrex::MultiFab* inv_L_map{nullptr};
    //! The largest |1/L| (1/m) of the value and of a map.
    static constexpr double kMaxInvL = 1.0;
    //! bc.surface_temperature: the ground's potential temperature theta_s (K), surface_temperature only: every
    //! column's when temperature_map is null; 0: not given. z/L then follows from the bulk Richardson number of the
    //! reference point (SurfaceTemperature.H) and the column's flux (SurfaceState::qflux) is -u* theta*.
    amrex::Real temperature{0};
    //! bc.surface_temperature_file: a file of "x y theta_s" points (empty: no map), surface_temperature only.
    std::string temperature_file;
    //! The level's theta_s map (read by the level that owns it, as heat_flux_map; null: the uniform temperature).
    const amrex::MultiFab* temperature_map{nullptr};
    //! The range of theta_s (K), of the value and of a map.
    static constexpr double kMinTemperature = 150.0, kMaxTemperature = 400.0;
    WallK wall_k{WallK::dirichlet};
    DenominatorFloor denominator_floor{DenominatorFloor::log_law};
    //! Axell's Cmu0 (> 0), ERF's default.
    amrex::Real Cmu0{amrex::Real(0.5562)};
    //! von Karman constant (> 0), ERF's KAPPA.
    amrex::Real kappa{amrex::Real(0.41)};
    //! bc.surface_stable_limit (heat_flux only). none (default): z/L is bounded at 100; above the largest downward
    //! flux a wind carries u* falls to its value at that bound. fold: z/L is bounded at the fold
    //! (most_zeta_fold, StabilityFunctions.H), as ERF's prescribed-flux kernels (ERF#4866): u* stays at the fold's
    //! value and the column's flux (SurfaceState::qflux) is reduced to the one that wind carries.
    enum class StableLimit { none, fold };
    StableLimit stable_limit{StableLimit::none};
    //! bc.surface_ustar_min: a lower limit on the wall model's u* (m/s), 0 to 1; 0 (the default): none. As the
    //! 0.1 m/s over land of WRF's MM5 surface layer (0.001 m/s in the revised scheme, Jimenez et al. 2012). With a
    //! downward heat flux above the largest one the wind carries, u* otherwise falls to the value at z/L = 100.
    amrex::Real ustar_min{0};
    //! The stable side of the stability functions (StabilityFunctions.H): Businger-Dyer or QNSE.
    enum class StableFunctions { businger_dyer, qnse };
    StableFunctions stable_functions{StableFunctions::businger_dyer};
    //! QNSE's coefficients (qnse only): b > 0, a >= b; ERF's defaults.
    amrex::Real qnse_am{amrex::Real(2.5)}, qnse_bm{amrex::Real(0.2)};
    amrex::Real qnse_ah{amrex::Real(2.5)}, qnse_bh{amrex::Real(0.2)};
    //! The coefficients of the selected stable side.
    StableCoefficients stable_coefficients () const noexcept
    {
        if (stable_functions == StableFunctions::qnse) { return {qnse_am, qnse_bm, qnse_ah, qnse_bh}; }
        return {};
    }
};

//! Problems with the options, one message per problem, naming the option.
std::vector<std::string> check_surface_layer_options (const SurfaceLayerOptions& opt);

//! The roughness the closure takes from the ground: the options' map or
//! uniform z0; 0 without a surface layer (as ERF).
inline Roughness ground_roughness (const SurfaceLayerOptions* opt)
{
    if (opt == nullptr) { return Roughness(amrex::Real(0)); }
    return Roughness(opt->z0, opt->z0_map);
}

//! Read the ground's keys, bc.surface_z0 or bc.surface_z0_file (not both), bc.surface_zref,
//! bc.surface_stability (neutral | heat_flux | obukhov_length | surface_temperature), bc.surface_heat_flux,
//! bc.surface_inv_obukhov_length or bc.surface_inv_obukhov_length_file (not both; one is needed with obukhov_length),
//! bc.surface_temperature or bc.surface_temperature_file (not both; one is needed with surface_temperature) and
//! bc.surface_wall_k (dirichlet | source), bc.surface_denominator_floor
//! (log_law | one), bc.surface_stable_functions (businger_dyer | qnse) and
//! bc.surface_qnse_am, _bm, _ah, _bh, bc.surface_ustar_min, bc.surface_stable_limit (none | fold), and range-check them; aborts
//! naming the key. Cmu0 and kappa stay the closure's (Closure.H).
SurfaceLayerOptions read_surface_layer_options ();

//! The surface layer of every ground column, on a one-cell-thick BoxArray
//! (the ground slab of the mesh's boxes) with one ghost cell in x and y.
//! It is computed from the state each time (nothing to checkpoint).
struct SurfaceState
{
    amrex::MultiFab ustar;   //!< u* (m/s)
    amrex::MultiFab speed;   //!< U = max(|U_t|, 0.1) at the reference height (m/s)
    amrex::MultiFab zref;    //!< reference height above the ground, vertical (m)
    amrex::MultiFab d0;      //!< normal distance of the first cell centre (m)
    amrex::MultiFab inv_L;   //!< 1/L (1/m)
    amrex::MultiFab tau;     //!< 3 comps: ground momentum flux per unit horizontal area, u*^2 U_t/U |A|
    amrex::MultiFab drag;    //!< u*^2 |A| / U (m/s): tau = drag U_t
    amrex::MultiFab kwall;   //!< k_w (m^2/s^2)
    amrex::MultiFab area;    //!< |A| = sqrt(1 + z_x^2 + z_y^2)
    //! q, the kinematic heat flux of each column (K m/s, upward > 0): the options' map, else their heat_flux (0 when
    //! neutral). The wall model's u* and k_w, the theta flux and the ghost fill's theta gradient read it.
    amrex::MultiFab qflux;
    //! qflux came from a map (SurfaceLayerOptions::heat_flux_map): the turbulence plotfile writes it.
    bool heat_flux_map{false};
    //! Some column's reference interval ends at the top cell, so the state
    //! read the top w face (a z_ref between the last two cell centres, or a
    //! mesh of two layers). The ghost fill writes that face after the wall
    //! model, so then the fill's state need not be that of the filled state
    //! (residual() computes its own; Residual.H). The same on every rank.
    bool reads_top_face{false};
};

//! Compute the surface layer from the state's velocity (one ghost cell
//! filled; the ghost cells in x and y give the state's ghost columns), and
//! with bc.surface_stability = surface_temperature from its theta too (the
//! same ghost columns, at the reference interval's cells).
//! Aborts, naming the option, on invalid options, a z_ref outside a column,
//! or a column whose u* is not positive and finite.
void compute_surface_state (const State& q, const SurfaceLayerOptions& opt, const BuoyancyOptions& buoyancy,
                            const Mesh& mesh, const amrex::Geometry& geom, SurfaceState& s);

//! The interval [h_k, h_{k+1}) of the increasing heights h[0..n-1] that holds
//! z (k in [0, n-2]; z == h[n-1] gives n-2; z below h[0] gives -1 and above
//! h[n-1] gives n-1, both refused by the callers).
template <class H>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
int reference_interval (const H& h, int n, amrex::Real z) noexcept
{
    if (z < h(0)) { return -1; }
    if (z > h(n - 1)) { return n - 1; }
    int k = 0;
    while (k < n - 2 && !(z < h(k + 1))) { ++k; }
    return k;
}

//! The wall eddy viscosity of this log law, kappa u* (d + z0) (m^2/s).
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real wall_eddy_viscosity (amrex::Real kappa, amrex::Real ustar, amrex::Real d, amrex::Real z0) noexcept
{
    return kappa * ustar * (d + z0);
}

//! The ground fluxes of the wall model into the flux MultiFabs of the
//! diffusion operators (Diffusion.H), on their ground faces: Gu, Gv the
//! z-fluxes of the u and v control volumes (xz- and yz-edges; the mean of the
//! two columns that share the edge), Gtheta and Gtke the z-fluxes of the
//! cells.
void set_ground_fluxes (const SurfaceState& s, const SurfaceLayerOptions& opt, amrex::MultiFab& Gu,
                        amrex::MultiFab& Gv, amrex::MultiFab& Gtheta, amrex::MultiFab& Gtke);

//! The wall-k rows of R_k on the first cells: replaced by a (k - k_w)
//! (dirichlet) or that added (source).
void apply_wall_k (const SurfaceState& s, const SurfaceLayerOptions& opt, const amrex::MultiFab& tke,
                   amrex::MultiFab& Rk);

//! The first cells' rows of the implicit-side coefficients A (ImplicitOperator.H)
//! of a field at loc (u, v or a cell field) with the wall model: the ground
//! neighbour's weight is removed from the row (the ground flux no longer
//! depends on the ghost cell), and for u and v the wall stress's Picard
//! coefficient drag dzeta^-1 / J is added to the diagonal.
void apply_wall_to_implicit (const SurfaceState& s, Loc loc, const Mesh& mesh, const amrex::Geometry& geom,
                             amrex::MultiFab& A);

//! The wall-k rows of the implicit-side coefficients A (ImplicitOperator.H,
//! cell-centred) on the first cells, after apply_wall_to_implicit: for
//! dirichlet the row is the diagonal a = max(u*, u*_min) / d0 alone (every
//! neighbour 0); for source a is added to the diagonal. The rows apply_wall_k
//! gives the residual.
void apply_wall_k_to_implicit (const SurfaceState& s, const SurfaceLayerOptions& opt, amrex::MultiFab& A);

} // namespace steer

#endif
