#ifndef STEER_CLOSURE_H_
#define STEER_CLOSURE_H_

// The Axell–Liungman (2001) k–L closure: the eddy viscosity
// and diffusivities from the state, and the sources of k. The point relations
// are in Closure_K.H (ERF's AL01 relations, extern_erf/ERF_RANSClosure.H).
//
// At every cell (the lateral ghost cells included, from the state's filled
// ghosts; the vertical ghosts take the first and last cell's values):
//   N^2 = (g/theta_0) dtheta/dz,  S^2 = 2 S_ij S_ij   (physical gradients, Stencil_K.H)
//   l_g = kappa (d + z0) capped harmonically at max_geom_lscale, d the wall distance
//   L, eps, Rt, cmu, cmu', nu_t, nu_t', P_s, P_b     (Closure_K.H)
//   nu          = nu_molecular + nu_t
//   gamma_theta = alpha_molecular + nu_t'  (= nu_t cmu'/cmu: Pr_t(Rt) = cmu/cmu', 1 when neutral)
//   gamma_tke   = nu_molecular + nu_t / sigma_k
//   S_k = P_s + P_b - eps enters R_k as -S_k (Residual.H); dSdk = (eps + max(-P_b, 0))/k
//   is the point-implicit (Patankar) diagonal the line solves add; dSdk_exact
//   is the kernel's derivative (dual numbers) for Newton.
//
// nu_t relaxation: with nut_relax < 1 the evaluated nu_t is blended with the
// one stored by the last accept(), nu_t = w nu_t,new + (1 - w) nu_t,stored,
// before the diffusivities and the sources are formed; the residual stays a
// function of the state and of that stored field, which is checkpointed.
//
// Frozen switches: freeze_switches() records every point's branch decisions
// (Closure_K.H Switches) for the state given; while frozen, evaluate() uses
// them instead of re-deciding, so a Jacobian by differences sees the smooth
// function within the branches. thaw() returns to deciding from the state.
// The Newton stage keeps them frozen from the switch to Newton to its end
// (Smoothness.H, turb.frozen_switch); changed_switches() counts the cells
// whose decisions have moved since.
//
// Stratification gate (turb.ri_gate = Ri_0 > 0): the
// length scale and Rt (and through Rt c_mu, c_mu' and the heat diffusivity)
// take
//   N^2_eff = N^2 Ri^2 / (Ri^2 + Ri_0^2) = N^2 N^4 / (N^4 + Ri_0^2 S^4),   Ri = N^2 / S^2,
// which keeps the sign of N^2 and is infinitely differentiable wherever
// S^2 > 0 (at N^2 = S^2 = 0 it is continuous, 0, but not differentiable).
// Where the shear dominates (|Ri| << Ri_0: N^2 of round-off size, or the
// noise of a nearly neutral layer under an inversion) the stratification
// is suppressed by (Ri/Ri_0)^2; in the inversion itself (|Ri| >> Ri_0) it
// is kept to within (Ri_0/Ri)^2. P_b = -nu_t' N^2 keeps the ungated N^2, so
// the k budget's buoyancy sink stays that of the heat flux nu_t' dtheta/dz.
// A smooth, local form of Kynema-SGF's KLAxell neutral switch
// (lengthscale_switch: the neutral length and Rt = 0 below a height when the
// deck's surface flux is below 1e-5), which jumps in value and depends on a
// global input. N^2 = 0 is unchanged, so a neutral run is bit-identical with
// the gate on. The momentum equation's buoyancy is not gated.
//
// Wall distance: the caller supplies a cell-centred distance with one ghost
// cell: height_above_ground() (the vertical height of the cell centre above
// its column's ground, ERF's terrain_height) or the Tucker distance of
// WallDistance.H; turb.wall_distance names the choice for the driver.
//
// Inputs (turb.*, read by read_closure_options; the application and the
// regression tool read them):
//   Cmu0 0.5562 (> 0)   Cb 0.35 (> 0)   Rt_crit -1 (<= 0)   Rt_min -3 (< Rt_crit, > -3.598)
//   max_geom_lscale 100 m (> 0)  tke_floor 0 (0: machine epsilon; else >= machine epsilon)
//   sigma_k 1 (> 0)   nu_molecular 0 (>= 0, m^2/s)   alpha_molecular 0 (>= 0, m^2/s)
//   kappa 0.41 (> 0)   nut_relax 1 ((0, 1])   frozen_switch 1 (0 | 1: freeze the floor during the Newton stage, Smoothness.H)
//   nut_relax_end 0 (0: off, else in (0, 1) and needs nut_relax < 1: the driver's relative residual below which a
//     level's SIMPLEC stage ends the relaxation, end_relaxation())
//   ri_gate 0 (0: off, or in [1e-6, 1]: the stratification gate below)
//   face_mean arithmetic | logarithmic (Diffusion_K.H)   wall_distance terrain_height | tucker
//   shear_stencil central | log_law (LogShear.H)   realizability 0 (0: off, or in [0.01, 10]: the cap of ClosureWake.H)
//   realizability_low 0 (0: off, or in [0.01, realizability)), realizability_ramp_start 1.5, realizability_ramp_end 2.5
//     (1 <= start < end <= 100): the cap's constant falls with P / eps (CapRamp.H)
//   closure kl | none (kl). none is a laminar run: nu = nu_molecular, gamma_theta =
//   alpha_molecular, gamma_tke = nu_molecular, nu_t = 0 and no k sources (Closure::evaluate
//   sets the fields, no kernel of the k–L closure runs). k is then a passive scalar: it is
//   transported with nu_molecular and acts on nothing. none needs nu_molecular > 0, and
//   refuses the keys of the k–L closure (each has no effect); tke_floor, nu_molecular
//   and alpha_molecular stay.

#include "Closure_K.H"
#include "Diffusion_K.H"
#include "Forcing.H"
#include "Mesh.H"
#include "State.H"
#include "SurfaceRoughness.H"

#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_iMultiFab.H>

#include <string>
#include <utility>
#include <vector>

namespace steer {

enum class WallDistanceKind { terrain_height, tucker };
//! turb.shear_stencil: the vertical gradients of u and v in S2 (central: the closure's central difference;
//! log_law: exact for a logarithmic profile over the ground, LogShear.H).
enum class ShearStencil { central, log_law };

//! turb.convective (ConvectiveLength.H).
enum class ConvectiveMode { none, zi_fraction, zi_balance };

//! turb.closure: the k–L closure, or none (laminar: the molecular diffusivities alone).
enum class ClosureKind { kl, none };

//! What freeze_switches records: every decision (all), or the k floor's
//! alone (floor: the branch and the Rt smoothings are still decided from
//! the state; the length scale and Rt are C1 across them, Smoothness.H).
enum class FreezeScope { all, floor };

struct ClosureOptions
{
    amrex::Real Cmu0{amrex::Real(0.5562)};
    amrex::Real Cb{amrex::Real(0.35)};
    amrex::Real Rt_crit{-1};
    amrex::Real Rt_min{-3};
    amrex::Real max_geom_lscale{100};
    amrex::Real tke_floor{0};
    amrex::Real sigma_k{1};
    amrex::Real nu_molecular{0};
    amrex::Real alpha_molecular{0};
    amrex::Real kappa{amrex::Real(0.41)};
    amrex::Real nut_relax{1};
    //! turb.nut_relax_end (0: off, else in (0, 1)): once the driver's relative residual r falls below it, the
    //! level's SIMPLEC stage calls end_relaxation(), and nu_t is the new value (w = 1) from then on. With
    //! nut_relax < 1 the iteration can settle in a period-2 cycle that w = 1 does not have (docs/turbulence_model.rst).
    amrex::Real nut_relax_end{0};
    bool frozen_switch{true};
    //! turb.ri_gate, Ri_0 of the stratification gate (0: off, else finite
    //! and in [1e-6, 1]): N^2 -> N^2 Ri^2 / (Ri^2 + Ri_0^2), Ri = N^2 / S^2,
    //! in the length and Rt (gate_stratification); P_b keeps N^2.
    amrex::Real ri_gate{0};
    FaceMean face_mean{FaceMean::arithmetic};
    WallDistanceKind wall_distance{WallDistanceKind::terrain_height};
    ShearStencil shear_stencil{ShearStencil::central};
    //! turb.realizability = C_r (0: off, or in [0.01, 10]): nu_t <= C_r k / S
    //! (ClosureWake.H), applied to the new nu_t before the nu_t relaxation.
    amrex::Real realizability{0};
    //! turb.realizability_low = C_low (0: off, the default; or in [0.01, turb.realizability)): the cap's constant
    //! falls from C_r to C_low where the uncapped P / eps rises from realizability_ramp_start to
    //! realizability_ramp_end (CapRamp.H).
    amrex::Real realizability_low{0};
    amrex::Real realizability_ramp_start{amrex::Real(1.5)};
    amrex::Real realizability_ramp_end{amrex::Real(2.5)};
    //! turb.long_tail_length = lambda (m; 0: off, the default): in stable cells nu_t >= K_m and
    //! nu_t' >= K_h, the ECMWF long-tail functions (LongTail.H), after the realizability cap and
    //! before the nu_t relaxation; the k equation's production takes the raised values.
    amrex::Real long_tail_length{0};
    //! turb.long_tail_ri_onset = Ri_0 (0.01; 0: the ECMWF functions' step at Ri = 0+, or in (0, 1]):
    //! K_m and K_h scaled by min(1, Ri / Ri_0), so the floor starts at 0 in a neutral cell (LongTail.H).
    amrex::Real long_tail_ri_onset{amrex::Real(0.01)};
    //! turb.convective (ConvectiveLength.H): the length cap, and with zi_balance the production of k, of a
    //! convective layer whose depth is the map turb.convective_zi_file. Without the file: none. With the file
    //! the default is zi_balance.
    ConvectiveMode convective{ConvectiveMode::none};
    std::string convective_name;   //!< as given ("": not given)
    std::string convective_zi_file;
    //! turb.convective_fraction = f (zi_fraction): the cap is max(max_geom_lscale, f zi). In (0, 1].
    amrex::Real convective_fraction{amrex::Real(0.18)};
    //! turb.convective_cmu = c (zi_balance): the closure's c_mu in the convective layer, K = c sqrt(k) L. In
    //! [Cmu0, 2].
    amrex::Real convective_cmu{amrex::Real(0.88)};
    //! turb.convective_c1 = c_1 (zi_balance): w_s^3 = c_1 w_*^3. 0 (the default): 7 epsilon kappa with epsilon =
    //! 0.1 (Troen and Mahrt 1986), 0.287 for kappa = 0.41; or in [0.05, 1].
    amrex::Real convective_c1{0};
    //! turb.closure (kl): none is a laminar run (the molecular diffusivities, nu_t = 0, no k sources).
    ClosureKind kind{ClosureKind::kl};
    std::vector<std::string> given;   //!< the turb.* keys given (read_closure_options)
};

//! Problems with the options, one message per problem, each naming turb.<key>.
std::vector<std::string> check_closure_options (const ClosureOptions& opt);
//! Read turb.*; aborts, naming the key, on a bad value or an unknown name.
ClosureOptions read_closure_options ();
//! The kernels' constants for these options.
ClosureConstants closure_constants (const ClosureOptions& opt);

//! What the closure gives on the cells. nu, gamma_theta, gamma_tke and nut
//! carry one ghost cell (filled); the diagnostics are valid cells only.
struct ClosureFields
{
    amrex::MultiFab nu, gamma_theta, gamma_tke, nut;
    amrex::MultiFab length, Rt, Ps, Pb, eps, dSdk;
    //! nu_t,new / cap (ClosureWake.H, CapRamp.H; 0 without turb.realizability), on the closure's cells: where it is
    //! >= 1 the cap holds nu_t (HybridConvection.H reads it).
    amrex::MultiFab cap_ratio;
    //! The exact d S_k / d k of the kernel (dual numbers, the relaxation
    //! weight on nu_t) and d nu_t / d k, for a Newton diagonal
    //! (max(dSdk, -dSdk_exact) keeps the sign).
    amrex::MultiFab dSdk_exact, dnutdk;
    //! The canopy's k terms (CanopyTke.H), with Closure::set_canopy: the wake
    //! production P_c and the short-circuit sink D_c (both >= 0; S_k gains
    //! P_c - D_c). Defined on the first evaluation with a canopy; canopy says
    //! whether the last evaluation had one.
    amrex::MultiFab Pc, Dc;
    bool canopy{false};
    void define (const amrex::BoxArray& ba, const amrex::DistributionMapping& dm);
    [[nodiscard]] bool empty () const { return nu.empty(); }
};

//! Scratch fields of Closure::evaluate (defined on first use; a caller that
//! evaluates often keeps one per layout, ResidualWorkspace in Residual.H).
struct ClosureScratch
{
    amrex::MultiFab N2, S2, N2g, cap;
    amrex::iMultiFab dec;
};

//! The vertical height of every cell centre above its column's ground (the
//! node-mean height minus the node-mean ground), on the valid cells and one
//! ghost cell, from the mesh's nodes (one ghost node). dist: cell-centred,
//! one ghost cell, on the nodes' layout (defined here if empty).
void height_above_ground (const amrex::MultiFab& z_nd, amrex::MultiFab& dist);

//! A correction of the strain invariant S2 = 2 S_ij S_ij where a wall model knows the near-wall
//! gradients better than the central difference (ImmersedStrain.H). Applied to S2 right after it is
//! computed, before the gate, the cap and the length read it.
class StrainCorrection
{
public:
    virtual ~StrainCorrection () = default;
    virtual void apply (const State& q, const amrex::Geometry& geom, amrex::MultiFab& S2) const = 0;
};

class Closure
{
public:
    //! Aborts, naming the key, on invalid options.
    explicit Closure (const ClosureOptions& opt);

    //! The fields at the state q (ghosts filled, two layers) with the wall
    //! distance dist (cell-centred, one ghost cell) and the roughness z0 of
    //! the ground (0 without a surface layer; a Real is a uniform z0, a
    //! Roughness with a map gives each column its own, SurfaceRoughness.H).
    //! f is defined here if empty. scratch (null: local fields) holds the
    //! intermediate fields; it must be empty or on q's layout.
    void evaluate (const State& q, const amrex::MultiFab& dist, const Roughness& z0, const BuoyancyOptions& buoyancy,
                   const Mesh& mesh, const amrex::Geometry& geom, ClosureFields& f,
                   ClosureScratch* scratch = nullptr) const;

    //! Abort unless dist + z0 > 0 at every cell, the ghost cell included
    //! (l_g = kappa (d + z0) divides). Once per level, where the wall
    //! distance is made: evaluate() repeats it in debug builds only
    //! (STEER_DEBUG_CHECKS, Reductions.H).
    void check_wall_distance (const amrex::MultiFab& dist, const Roughness& z0) const;

    //! Store f.nut as the relaxation history (nut_relax < 1 blends with it).
    void accept (const ClosureFields& f);
    [[nodiscard]] bool has_history () const { return !m_nut_prev.empty(); }
    //! turb.nut_relax_end: from now on evaluate() takes w = 1 (the history is still stored and checkpointed).
    //! Not undone; a new Closure starts relaxing again (each level of grid sequencing has its own).
    void end_relaxation () { m_relax_ended = true; }
    [[nodiscard]] bool relaxation_ended () const { return m_relax_ended; }
    //! true when evaluate() blends with the history: a history, turb.nut_relax < 1, and the relaxation not ended.
    [[nodiscard]] bool relaxing () const { return has_history() && m_opt.nut_relax < 1 && !m_relax_ended; }
    //! The stored history (the relaxed nu_t of the last accepted fields;
    //! empty without one).
    [[nodiscard]] const amrex::MultiFab& history () const { return m_nut_prev; }
    //! The stored history to and from a checkpoint directory
    //! (<dir>/Level_0/closure_nut, with its ghost ring); read defines it on
    //! the given layout. Nothing is written or read when there is no history.
    //! The frozen switches are written by NewtonSmoothness (Smoothness.H), not here.
    void write_checkpoint (const std::string& dir) const;
    void read_checkpoint (const std::string& dir, const amrex::BoxArray& ba, const amrex::DistributionMapping& dm,
                          const amrex::Geometry& geom);

    //! Record the branch decisions at q and use them until thaw(). A frozen
    //! evaluation is meant for Jacobian perturbations of that state: the
    //! smoothing is clamped at Rt_crit where the state has moved past it.
    //! scope: which decisions are held (the others are taken from the state
    //! at every evaluation).
    void freeze_switches (const State& q, const amrex::MultiFab& dist, const Roughness& z0, const BuoyancyOptions& buoyancy,
                          const Mesh& mesh, const amrex::Geometry& geom, FreezeScope scope = FreezeScope::all);
    void thaw () { m_switches.clear(); }
    [[nodiscard]] FreezeScope freeze_scope () const { return m_scope; }
    [[nodiscard]] bool frozen () const { return !m_switches.empty(); }
    //! The valid cells (all ranks) whose held decisions at q differ from the
    //! frozen ones (every rank gets the same count); aborts when not frozen.
    //! 0 means the frozen and thawed evaluations at q agree on every valid
    //! cell (the lateral ghosts outside the domain are not counted).
    [[nodiscard]] amrex::Long changed_switches (const State& q, const amrex::MultiFab& dist, const Roughness& z0,
                                                const BuoyancyOptions& buoyancy, const Mesh& mesh,
                                                const amrex::Geometry& geom) const;
    //! The frozen decisions, encoded (one ghost cell; empty when not frozen),
    //! and their restoration from a copy on any layout of the same domain
    //! (valid cells and the ghost ring, as read_checkpoint restores nu_t),
    //! for a checkpoint (Smoothness.H).
    [[nodiscard]] const amrex::iMultiFab& frozen_switches () const { return m_switches; }
    void restore_switches (const amrex::iMultiFab& src, FreezeScope scope, const amrex::BoxArray& ba,
                           const amrex::DistributionMapping& dm, const amrex::Geometry& geom);

    //! The forest canopy's terms of the closure (docs/canopy.rst): drag the
    //! level's drag field f = Cd a (Canopy.H, one ghost column in x and y, on the
    //! level's cells; null: none). The length cap L <= alpha / f (a switch, frozen
    //! with the others) and the k sources beta_p f |U|^3 - beta_d f |U| k. The
    //! field must outlive the closure's use of it.
    void set_canopy (const amrex::MultiFab* drag, amrex::Real beta_p, amrex::Real beta_d, amrex::Real alpha);
    [[nodiscard]] bool has_canopy () const { return m_canopy_f != nullptr; }
    //! The canopy's length cap alpha (0 without a canopy or a cap): the frozen
    //! decisions hold whether a cell is capped, so a restart of frozen
    //! decisions needs the same alpha (Smoothness.cpp).
    [[nodiscard]] amrex::Real canopy_alpha () const { return (m_canopy_f != nullptr) ? m_alpha : amrex::Real(0); }

    //! A weight w in [0, 1] of the realizability cap (ClosureWake.H), on the level's cells with one
    //! lateral ghost ring (null: none, the cap as it is): the cap becomes C_r k / (S w), so w = 1 keeps
    //! it bit for bit and w = 0 lifts it. The buildings' zone (BuildingTke::limiter_zone) is one. The
    //! field must outlive the closure's use of it.
    void set_cap_weight (const amrex::MultiFab* w) { m_cap_weight = w; }

    //! turb.convective (ConvectiveLength.H): a per-cell cap of the geometric length (one lateral ghost ring;
    //! null: turb.max_geom_lscale in every cell) and an added production of k (valid cells; null: none). Both
    //! must outlive the closure's use of them.
    void set_convective (const amrex::MultiFab* cap, const amrex::MultiFab* production) { m_lmax = cap; m_conv_prod = production; }

    //! The strain correction (null: none). It must outlive the closure's use of it.
    void set_strain_correction (const StrainCorrection* c) { m_strain_fix = c; }

    [[nodiscard]] const ClosureOptions& options () const { return m_opt; }
    //! turb.closure = none: a laminar run.
    [[nodiscard]] bool laminar () const { return m_opt.kind == ClosureKind::none; }
    [[nodiscard]] const ClosureConstants& constants () const { return m_c; }

private:
    ClosureOptions m_opt;
    ClosureConstants m_c;
    const amrex::MultiFab* m_lmax{nullptr};
    const amrex::MultiFab* m_conv_prod{nullptr};
    //! turb.max_geom_lscale on the level's cells, for the kernels without turb.convective (length_cap).
    mutable amrex::MultiFab m_cap_uniform;
    amrex::MultiFab m_nut_prev;      //!< relaxation history (one ghost cell)
    bool m_relax_ended{false};       //!< end_relaxation() was called
    amrex::iMultiFab m_switches;     //!< frozen decisions, encoded (one ghost cell)
    //! With a roughness map: d + z0 for the geometric length, built on the first call with a (dist, map) pair
    //! and kept for later calls with the same pair (both are fixed over a level's run; a caller that changes
    //! either in place must pass another MultiFab).
    mutable amrex::MultiFab m_dz;
    mutable std::pair<const amrex::MultiFab*, const amrex::MultiFab*> m_dz_of{nullptr, nullptr};
    FreezeScope m_scope{FreezeScope::all};
    const amrex::MultiFab* m_canopy_f{nullptr};
    const amrex::MultiFab* m_cap_weight{nullptr};
    const StrainCorrection* m_strain_fix{nullptr};
    //! turb.closure = none: the molecular diffusivities on f, nu_t and every source 0.
    void evaluate_laminar (const State& q, ClosureFields& f) const;
    //! The cap of the geometric length on dist's layout: turb.convective's field, or turb.max_geom_lscale.
    [[nodiscard]] const amrex::MultiFab& length_cap (const amrex::MultiFab& dist) const;
    //! Abort unless the drag field (when set) is on q's cells.
    void check_canopy_layout (const char* op, const State& q) const;
    amrex::Real m_beta_p{1}, m_beta_d{4}, m_alpha{0};
    //! The drag field, or (no canopy) dummy, which the kernels then do not read for a value that matters.
    [[nodiscard]] const amrex::MultiFab& canopy_field (const amrex::MultiFab& dummy) const
    {
        return (m_canopy_f != nullptr) ? *m_canopy_f : dummy;
    }
    //! The decisions evaluate() uses at q (N2: gated when turb.ri_gate > 0),
    //! encoded on q's layout: the state's own, the frozen ones (all), or the
    //! state's with the floor held (floor). One kernel per case.
    void decide (const State& q, const amrex::MultiFab& N2, const amrex::MultiFab& dist, amrex::Real z0,
                 amrex::iMultiFab& out) const;
    //! N^2 and S^2 at q, N^2 gated when turb.ri_gate > 0.
    void stratification (const State& q, const BuoyancyOptions& buoyancy, const amrex::Geometry& geom,
                         amrex::MultiFab& N2, amrex::MultiFab& S2) const;
};

//! N^2 and S^2 at the cells (one ghost cell laterally, from the state's two).
void stratification_and_strain (const State& q, const BuoyancyOptions& buoyancy, const amrex::Geometry& geom,
                                amrex::MultiFab& N2, amrex::MultiFab& S2);

//! N2 <- N2 N2^2 / (N2^2 + ri0^2 S2^2) on every point of N2 (ghosts
//! included); ri0 > 0. 0 where N2 = 0 (S2 = 0 included).
void gate_stratification (amrex::MultiFab& N2, const amrex::MultiFab& S2, amrex::Real ri0);

} // namespace steer

#endif
