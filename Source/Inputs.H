#ifndef STEER_INPUTS_H_
#define STEER_INPUTS_H_

#include <AMReX_Array.H>
#include <AMReX_IntVect.H>
#include <AMReX_REAL.H>

#include <array>
#include <limits>
#include <string>
#include <vector>

namespace steer {

//! The input namespaces STEER owns. Every key in one of them must be read
//! by this version of the code, or the run aborts (see unknown_inputs).
inline const std::vector<std::string>& owned_namespaces ()
{
    static const std::vector<std::string> ns{
        "mesh", "terrain", "init", "turb", "bc", "steady", "solver", "io", "forcing", "convection", "simplec", "canopy", "buildings", "abl", "unsteady", "nest", "pv", "vapour", "mast"};
    return ns;
}

//! Prefixes read by AMReX itself. Keys under these are left to AMReX.
inline const std::vector<std::string>& amrex_namespaces ()
{
    static const std::vector<std::string> ns{
        "amrex", "fab", "fabarray", "vismf", "tiny_profiler",
        "DistributionMapping", "device", "hypre"};
    return ns;
}

struct MeshInputs
{
    //! Cells in x, y, z. Boxes always span the full z column.
    amrex::IntVect n_cell{0, 0, 0};
    amrex::Array<amrex::Real, 3> prob_lo{0, 0, 0};
    amrex::Array<amrex::Real, 3> prob_hi{0, 0, 0};
    //! Periodicity in x and y (z must be 0: ground and top are not periodic).
    amrex::Array<int, 3> is_periodic{0, 0, 0};
    //! Largest box size in x and y; z is never split.
    amrex::Array<int, 2> max_grid_size{64, 64};
    //! prob_hi z is the computational top: it sets the uniform computational
    //! spacing dzeta = prob_hi z / nz. The physical top is the last of the
    //! levels below, which equals prob_hi z unless stretch_ratio or
    //! zlevels_file place it elsewhere.
    //!
    //! First layer thickness of a geometrically stretched vertical grid; 0
    //! means uniform layers. Without stretch_ratio the ratio is solved so the
    //! top node is at prob_hi z.
    amrex::Real dz0{0};
    //! With dz0: a fixed ratio between successive layers; the top node is then
    //! wherever the layers end (ERF's grid_stretching_ratio + initial_dz).
    amrex::Real stretch_ratio{0};
    //! stretch_ratio appeared in the inputs (an explicit 0 is an error).
    bool stretch_ratio_given{false};
    //! File of nz+1 increasing node heights, the first 0, instead of dz0.
    std::string zlevels_file;
    //! Levels of the x/y grid hierarchy (MeshHierarchy.H): 1 is the mesh
    //! alone; level l has hierarchy_ratio^l times fewer cells in x and y, the
    //! same z-levels.
    int hierarchy_levels{1};
    //! Coarsening between successive hierarchy levels in x and y (2 or 4).
    int hierarchy_ratio{2};
    //! hierarchy_ratio appeared in the inputs.
    bool hierarchy_ratio_given{false};
};

//! The ground surface and how the mesh follows it.
struct TerrainInputs
{
    //! flat, agnesi (Witch of Agnesi hill, as ERF's WoA), xyz (point cloud,
    //! inverse-distance weighting) or erf_grid (ERF's structured terrain file,
    //! bilinear as in ERF).
    std::string type{"flat"};
    std::string file;
    //! 0 basic terrain following (BTF), 1 smoothed (STF, Klemp 2011), 2 Sullivan.
    int smoothing{1};
    //! STF: smallest layer thickness as a fraction of the flat layer.
    amrex::Real gamma_m{amrex::Real(0.5)};
    //! agnesi: h = hill_height / (1 + (r / hill_half_width)^2), centred in the domain.
    amrex::Real hill_height{0};
    amrex::Real hill_half_width{0};
    //! agnesi: the hill's centre (x, y, m) when it is not this domain's centre. Not an input: a nested patch
    //! (bc.nest_parent, nest.names) sets it to its parent's domain centre, so the hill stays where the parent
    //! has it. NaN: the centre of this domain.
    std::array<amrex::Real, 2> hill_centre{std::numeric_limits<amrex::Real>::quiet_NaN(),
                                           std::numeric_limits<amrex::Real>::quiet_NaN()};
    //! agnesi: ridge_x (varies in x), ridge_y, or round (radial).
    std::string hill_shape{"ridge_x"};
    //! xyz: nearest points used and the weight power (FastWindTerrain's defaults).
    int idw_neighbors{6};
    amrex::Real idw_power{2};
    //! bc.surface_z0_file or bc.surface_heat_flux_file is given: the map is interpolated with idw_neighbors and
    //! idw_power too.
    bool idw_for_z0_map{false};
    //! canopy.type = map: its maps are interpolated with idw_neighbors and idw_power too (Canopy.H).
    bool idw_for_canopy_map{false};
    //! Grid hierarchy: level l's ground is smoothed by hierarchy_passes (q^l - 1)
    //! passes, q = mesh.hierarchy_ratio (MeshHierarchy.H).
    int hierarchy_passes{1};
    //! A nested patch (NestFaces.H): the width (m) over which the ground goes
    //! from the parent's on a nest face to the patch's own; 0: no blend.
    amrex::Real nest_blend_width{0};
    //! body_fitted (the mesh follows the ground), immersed_forcing (a flat mesh with the ground
    //! immersed in it, at flat_height plus the terrain's height: ImmersedTerrain.H,
    //! docs/immersed_terrain.rst) or hybrid (the mesh follows a smoothed lower envelope of the ground,
    //! HybridTerrain.H, and the ground is immersed in it at flat_height above the envelope's zero).
    std::string representation{"body_fitted"};
    //! hybrid: the half-width (m) of the square over which the envelope takes its running minimum and
    //! then its running mean (HybridTerrain.H); 0: the mesh follows the ground. Finite, >= 0 and at most
    //! the domain's larger lateral length. Not given: 2 cells (apply_hybrid_defaults).
    amrex::Real hybrid_half_width{0};
    //! immersed_forcing and hybrid: the height above the mesh bottom (m) of the terrain's zero level (the
    //! ground itself with terrain.type = flat), > 0 and below the top; with hybrid the mesh bottom is the
    //! envelope, so the ground lies at least this far above it, and 0 is allowed. hybrid without the key:
    //! the first layer's thickness (apply_hybrid_defaults).
    amrex::Real flat_height{0};
    //! immersed_forcing and hybrid: solid fractions below it are fluid and above 1 - it solid, in [1e-4, 0.5).
    amrex::Real small_volfrac{amrex::Real(0.005)};
    //! immersed_forcing and hybrid: C_0 of the lee turn (ImmersedLeeTurn.H), w in a lee cut cell relaxed
    //! towards the ground's slope times the wind above at rate C_0 n^2 |U_r| / dz. 0: off; else finite and in
    //! (0, 10].
    amrex::Real lee_turn{0};
    //! immersed_forcing and hybrid with lee_turn > 0: epsilon of the lee turn's ramp, which brings the term in
    //! from 0 where the ground turns from windward to lee: min(1, -w_t / (epsilon |U_r|)). Finite, in (0, 1].
    amrex::Real lee_turn_ramp{amrex::Real(0.05)};
    //! Keys given in the inputs (a key with no effect for the chosen type is an error).
    std::vector<std::string> given;
    //! The ground is immersed in the mesh: terrain.representation = immersed_forcing or hybrid.
    [[nodiscard]] bool ground_immersed () const { return representation == "immersed_forcing" || representation == "hybrid"; }
};

struct IOInputs
{
    std::string plot_file{"plt"};
    std::string chk_file{"chk"};
    //! Checkpoint directory to restart from; empty for a fresh start.
    std::string restart;
    int write_plotfile{1};
    int write_checkpoint{1};
    //! Prefix of the turbulence diagnostics plotfile with ERF's variable
    //! names (TurbulenceOutput.H); empty: none. Needs a stage (steady.stage
    //! other than none).
    std::string turb_plot_file;
    //! The per-iteration log: "table" (aligned columns: iteration, CFL, line
    //! solver, the residuals, r) or "full" (one "steer: it" line with every
    //! diagnostic).
    std::string iteration_log{"table"};
    //! The converged column's table (init.first_guess = column), written on
    //! the I/O rank; a bc.inflow_file for a later run. Not empty.
    std::string column_guess_file{"column_guess.dat"};
};

struct Inputs
{
    MeshInputs mesh;
    TerrainInputs terrain;
    IOInputs io;
    //! Value-count errors found while parsing; validate() reports them.
    std::vector<std::string> parse_errors;
};

//! Read the mesh.*, terrain.* and io.* keys from ParmParse. No range checks.
Inputs parse_inputs ();

//! Range checks. Returns one message per violation, each naming the input.
std::vector<std::string> validate (const Inputs& in);

//! One ParmParse entry: its full name and whether anything has read it.
struct InputEntry
{
    std::string name;
    bool used{false};
};

//! Keys nobody will read: unread keys in an owned namespace, keys in a
//! namespace that is neither owned nor AMReX's, and keys without a
//! namespace. Returns one message per key, naming it.
std::vector<std::string> unknown_inputs (const std::vector<InputEntry>& entries);

//! The same check for a program that owns other namespaces (a tool such as
//! steer_refavg owns only "refavg").
std::vector<std::string> unknown_inputs (const std::vector<InputEntry>& entries,
                                         const std::vector<std::string>& owned);

//! The Newton–Krylov keys of read_newton_options (Newton.H), without the
//! "steady." prefix. The application reads them with steady.stage =
//! simplec_newton; unknown_inputs says so for these keys only.
inline constexpr const char* kNewtonInputKeys[] = {"newton_gmres_restart", "newton_gmres_max_iters",
                                                   "newton_fd_eps_scale", "newton_krylov_rtol",
                                                   "newton_mem_budget_gb"};

//! The pseudo-transient continuation keys of read_continuation_options
//! (Continuation.H), without the "steady." prefix; read as
//! kNewtonInputKeys.
inline constexpr const char* kContinuationInputKeys[] = {"newton_armijo_c", "newton_backtrack", "newton_lambda_min",
                                                         "newton_cfl_cut", "newton_max_retries",
                                                         "newton_dtau_inf_at_cap", "newton_ptc_growth"};

//! The current ParmParse table as InputEntry records.
std::vector<InputEntry> parmparse_entries ();

} // namespace steer

#endif
