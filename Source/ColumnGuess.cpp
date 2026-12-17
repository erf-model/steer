#include "ColumnGuess.H"
#include "ColumnSponge.H"

#include "Closure_K.H"
#include "LongTail.H"
#include "ColumnCooling.H"
#include "InflowProfile.H"
#include "Mesh.H"
#include "StabilityFunctions.H"
#include "State.H"

#include <AMReX_MultiFab.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Print.H>
#include <AMReX_Utility.H>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <limits>
#include <utility>
#include <vector>

namespace steer {

bool column_theta_evolves (const InitOptions& iopt, const SurfaceLayerOptions& surf)
{
    using CS = InitOptions::ColumnStability;
    switch (iopt.column_stability) {
    case CS::mol: return iopt.column_mol != 0;
    case CS::heat_flux: return surf.stability == SurfaceLayerOptions::Stability::heat_flux;
    case CS::surface_temperature: return true;
    case CS::surface_cooling: return true;
    }
    return false;
}

bool column_sets_theta (const InitOptions& iopt, const SurfaceLayerOptions& surf)
{
    return iopt.first_guess == InitOptions::FirstGuess::column && column_theta_evolves(iopt, surf)
           && surf.stability == SurfaceLayerOptions::Stability::heat_flux;
}

std::vector<std::string> check_stable_functions (const InitOptions& iopt, const SurfaceLayerOptions& surf, bool surface_layer)
{
    std::vector<std::string> err;
    if (!surface_layer || surf.stable_functions != SurfaceLayerOptions::StableFunctions::qnse) { return err; }
    const bool column = iopt.first_guess == InitOptions::FirstGuess::column && column_theta_evolves(iopt, surf);
    if (surf.stability != SurfaceLayerOptions::Stability::heat_flux && !column) {
        err.emplace_back("bc.surface_stable_functions = qnse has no effect: the surface is neutral (bc.surface_stability) "
                         "and there is no stratified column (init.first_guess = column, init.column_stability)");
    }
    return err;
}

std::vector<std::string> check_column_guess (const InitOptions& iopt, const SteadyOptions& sopt, const ForcingOptions& fopt,
                                             const BoundaryInputs& bin, const SurfaceLayerOptions& surf, bool surface_layer)
{
    std::vector<std::string> err;
    if (iopt.first_guess != InitOptions::FirstGuess::column) { return err; }
    if (sopt.stage == StageKind::none) {
        err.emplace_back("init.first_guess = column needs steady.stage = simplec, simplec_newton or unsteady (the column uses the stage's "
                         "closure and forcing)");
    }
    const bool driven = (fopt.coriolis.enabled && fopt.coriolis.geostrophic)
                        || fopt.pressure_gradient[0] != 0 || fopt.pressure_gradient[1] != 0;
    if (!driven) {
        err.emplace_back("init.first_guess = column needs a horizontal forcing (forcing.geostrophic = 1 or a non-zero "
                         "forcing.pressure_gradient): the column has no inflow to drive it");
    }
    if (!surface_layer) {
        err.emplace_back("init.first_guess = column needs bc.zlo = surface_layer (the column's wall law)");
    } else {
        using CS = InitOptions::ColumnStability;
        const bool flux_mode = iopt.column_stability == CS::heat_flux;
        const bool mol_flux = iopt.column_stability == CS::mol && iopt.column_mol != 0;
        // surface_cooling: the 3-D run takes the held column's flux (init.column_finish = hold_theta), as with mol
        const bool cooling = iopt.column_stability == CS::surface_cooling;
        const bool held = iopt.column_finish == InitOptions::ColumnFinish::hold_theta;
        const bool flux_given = std::find(bin.given.begin(), bin.given.end(), "surface_heat_flux") != bin.given.end();
        const bool z0_given = std::find(iopt.given.begin(), iopt.given.end(), "column_z0") != iopt.given.end();
        if (!surf.z0_file.empty() && !z0_given) {
            err.emplace_back("init.first_guess = column with bc.surface_z0_file needs init.column_z0: the column takes one "
                             "roughness, the 3-D run keeps the map");
        }
        if (surf.z0_file.empty() && z0_given) {
            err.emplace_back("init.column_z0 has no effect without bc.surface_z0_file (the column takes bc.surface_z0)");
        }
        if (surf.stability == SurfaceLayerOptions::Stability::heat_flux && !flux_mode && !mol_flux && !cooling) {
            err.emplace_back("init.first_guess = column with bc.surface_stability = heat_flux needs init.column_stability = heat_flux "
                             "(the column takes the deck's bc.surface_heat_flux), mol with init.column_mol or surface_cooling (the "
                             "run takes the column's flux)");
        }
        if (surf.stability == SurfaceLayerOptions::Stability::heat_flux && (mol_flux || cooling) && flux_given) {
            err.emplace_back(std::string("bc.surface_heat_flux with init.column_stability = ") + (cooling ? "surface_cooling" : "mol")
                             + ": the 3-D run takes the column's flux; leave bc.surface_heat_flux out");
        }
        if (surf.stability == SurfaceLayerOptions::Stability::heat_flux && cooling && !held) {
            err.emplace_back("init.column_stability = surface_cooling with bc.surface_stability = heat_flux needs init.column_finish = "
                             "hold_theta: the 3-D run takes the flux of the held, steady column");
        }
        // a marched fixed L: the flux at init.column_time follows a wind still in its inertial oscillation
        if (surf.stability == SurfaceLayerOptions::Stability::heat_flux && mol_flux && iopt.column_time > 0 && !held) {
            err.emplace_back("init.column_mol with init.column_time > 0 and bc.surface_stability = heat_flux needs init.column_finish = "
                             "hold_theta: the 3-D run takes the flux of the held, steady column");
        }
        if (flux_mode && surf.stability != SurfaceLayerOptions::Stability::heat_flux) {
            err.emplace_back("init.column_stability = heat_flux needs bc.surface_stability = heat_flux (the column takes "
                             "bc.surface_heat_flux)");
        }
        if (surf.wall_k != SurfaceLayerOptions::WallK::dirichlet) {
            err.emplace_back("init.first_guess = column supports bc.surface_wall_k = dirichlet only");
        }
        if (surf.zref > 0) {
            err.emplace_back("init.first_guess = column takes the wall law at the first cell centre (bc.surface_zref is not supported)");
        }
    }
    const bool evolve = column_theta_evolves(iopt, surf);
    if (evolve && !(fopt.buoyancy.gravity > 0)) {
        err.emplace_back("init.column_stability with a non-neutral surface needs buoyancy (forcing.gravity > 0)");
    }
    for (const char* k : {"column_rib_max", "column_rib_min"}) {
        const bool k_given = std::find(iopt.given.begin(), iopt.given.end(), k) != iopt.given.end();
        if (!evolve && k_given) {
            err.emplace_back(std::string("init.") + k + " has no effect: the column's surface is neutral (init.column_stability)");
        }
        const bool given_surface = iopt.column_stability == InitOptions::ColumnStability::heat_flux
                                   || iopt.column_stability == InitOptions::ColumnStability::mol;
        if (evolve && k_given && iopt.column_time > 0 && given_surface) {
            err.emplace_back(std::string("init.") + k + " has no effect with init.column_time > 0 and init.column_stability = "
                             + (iopt.column_stability == InitOptions::ColumnStability::mol ? "mol (the Obukhov length is given"
                                                                                            : "heat_flux (the flux is given")
                             + "; no bulk Richardson number is solved)");
        }
    }
    // The column's heat budget: at steady state the surface flux leaves (or enters) the column through the Rayleigh
    // layer on theta, its only heat source or sink (the top flux is the deck's gradient times a floored diffusivity).
    const bool marching = iopt.column_time > 0;
    if (evolve && !marching && !(bin.rayleigh_zdamp > 0 && bin.rayleigh_fields[3])) {
        err.emplace_back("init.column_stability with a non-neutral surface needs a Rayleigh layer on theta (bc.rayleigh_zdamp > 0, "
                         "theta in bc.rayleigh_fields): it returns the heat the surface takes or gives, so the column can be steady");
    }
    if (iopt.column_target_u != 0 || iopt.column_target_v != 0) {
        // The 3-D run must reach the target with the adjusted forcing alone: what relaxes towards the deck's inflow
        // profile there (which the target does not change) would hold the wind elsewhere.
        if (bin.rayleigh_zdamp > 0 && bin.rayleigh_fields[0]) {
            err.emplace_back("init.column_target_u, init.column_target_v with a Rayleigh layer on u and v: the 3-D layer relaxes "
                             "towards the deck's inflow profile, which the target does not change; leave u and v out of "
                             "bc.rayleigh_fields");
        }
        // bc.inflow_profile = column: the faces and the sponge take the target column itself (InflowColumn.H).
        const bool own_column = bin.inflow.kind == InflowProfileOptions::Kind::column;
        if (bin.sponge_width > 0 && !own_column) {
            err.emplace_back("init.column_target_u, init.column_target_v with a sponge (bc.sponge_width): the 3-D sponge relaxes "
                             "towards the deck's inflow profile, which the target does not change; set bc.inflow_profile = column");
        }
        for (int o = 0; o < 6 && !own_column; ++o) {
            if (bin.face[o] == FaceType::inflow) {
                err.emplace_back("init.column_target_u, init.column_target_v with an inflow face: the face keeps the deck's inflow "
                                 "profile; set bc.inflow_profile = column (the faces take the target column)");
                break;
            }
        }
        if (evolve && surf.stability != SurfaceLayerOptions::Stability::heat_flux) {
            err.emplace_back("init.column_target_u, init.column_target_v with a stratified column need the same surface in the "
                             "3-D run: bc.surface_stability = heat_flux (with init.column_stability = mol or surface_cooling "
                             "the run takes the column's flux)");
        }
    }
    const FaceType top = bin.face[amrex::Orientation(2, amrex::Orientation::high)];
    if (top != FaceType::slip_wall && top != FaceType::geostrophic && top != FaceType::no_slip_wall) {
        err.emplace_back("init.first_guess = column needs a slip_wall, geostrophic or no_slip_wall top");
    }
    if (bin.rayleigh_zdamp > 0 && bin.rayleigh_fields[0] != bin.rayleigh_fields[1]) {
        err.emplace_back("init.first_guess = column needs bc.rayleigh_fields to hold u and v together or neither "
                         "(the column solves u + i v as one unknown)");
    }
    // A pressure gradient without Coriolis under a stable sounding has no
    // steady column: the stress F (H - z) above the inversion falls on a
    // layer whose k sits at the floor, and u grows without bound. Allowed
    // with a neutral sounding or a Rayleigh layer on u, v.
    const bool coriolis_driven = fopt.coriolis.enabled && fopt.coriolis.geostrophic;
    bool neutral = true;
    for (std::size_t i = 1; i < static_cast<std::size_t>(bin.theta_ref.theta.size()); ++i) {
        neutral = neutral && (bin.theta_ref.theta[i] == bin.theta_ref.theta[0]);
    }
    const bool held = bin.rayleigh_zdamp > 0 && bin.rayleigh_fields[0] && bin.rayleigh_fields[1];
    const bool steady_end = !marching || iopt.column_finish == InitOptions::ColumnFinish::hold_theta;
    if (driven && !coriolis_driven && !neutral && !held && steady_end) {
        err.emplace_back("init.first_guess = column with forcing.pressure_gradient alone needs a neutral bc.theta_profile or a "
                         "Rayleigh layer holding u and v (bc.rayleigh_fields): above an inversion the column has no steady state");
    }
    return err;
}

namespace {

using cplx = std::complex<double>;

//! Thomas algorithm for a tridiagonal system (lower, diag, upper, rhs) in place.
template <class T>
void thomas (std::vector<double>& lower, std::vector<T>& diag, std::vector<double>& upper, std::vector<T>& rhs)
{
    const int n = static_cast<int>(diag.size());
    for (int k = 1; k < n; ++k) {
        const T m = T(lower[k]) / diag[k - 1];
        diag[k] -= m * T(upper[k - 1]);
        rhs[k] -= m * rhs[k - 1];
    }
    rhs[n - 1] /= diag[n - 1];
    for (int k = n - 2; k >= 0; --k) { rhs[k] = (rhs[k] - T(upper[k]) * rhs[k + 1]) / diag[k]; }
}

} // namespace

std::vector<double> column_flat_levels (const Inputs& in, double& ztop)
{
    Inputs cin_in = in;
    const int nx = in.mesh.n_cell[0], ny = in.mesh.n_cell[1];
    const amrex::Real dx = (in.mesh.prob_hi[0] - in.mesh.prob_lo[0]) / static_cast<amrex::Real>(nx);
    const amrex::Real dy = (in.mesh.prob_hi[1] - in.mesh.prob_lo[1]) / static_cast<amrex::Real>(ny);
    cin_in.mesh.n_cell = amrex::IntVect(4, 4, in.mesh.n_cell[2]);
    cin_in.mesh.prob_lo[0] = 0; cin_in.mesh.prob_lo[1] = 0;
    cin_in.mesh.prob_hi[0] = 4 * dx; cin_in.mesh.prob_hi[1] = 4 * dy;
    cin_in.mesh.is_periodic = {1, 1, 0};
    cin_in.mesh.max_grid_size = {4, 4};
    cin_in.terrain = TerrainInputs{};
    cin_in.terrain.type = "flat";
    cin_in.io.restart.clear();
    const amrex::Geometry geom = make_geometry(cin_in.mesh);
    const amrex::BoxArray ba = make_box_array(cin_in.mesh);
    const amrex::DistributionMapping dm(ba);
    State state;
    state.define(ba, dm);
    Mesh mesh;
    mesh.define(ba, dm);
    mesh.build(cin_in, geom, state.z_phys_nd);
    const int nz = in.mesh.n_cell[2];
    std::vector<double> zn(nz + 1, 0.0);
    for (amrex::MFIter mfi(state.z_phys_nd, false); mfi.isValid(); ++mfi) {
        const amrex::Box b = mfi.validbox();
        amrex::FArrayBox h(b, 1, amrex::The_Pinned_Arena());
        h.copy<amrex::RunOn::Device>(state.z_phys_nd[mfi], b);
        amrex::Gpu::streamSynchronize();
        for (int k = 0; k <= nz; ++k) { zn[k] = h(amrex::IntVect(b.smallEnd(0), b.smallEnd(1), k)); }
    }
    amrex::ParallelDescriptor::ReduceRealMax(zn.data(), nz + 1);   // one rank holds the box; flat: every column alike
    ztop = zn[nz];
    return zn;
}


ColumnCanopy column_canopy (const Canopy& canopy, const amrex::Geometry& geom, bool flat_terrain)
{
    if (!flat_terrain) {
        amrex::Abort("steer: column guess: init.first_guess = column with a canopy needs flat terrain (terrain.type = flat): "
                     "the column sits on the flat levels, and on a terrain-following mesh each column has its own layer "
                     "profile of the canopy; use init.first_guess = profile, or an inflow table");
    }
    ColumnCanopy c;
    double spread = 0;
    c.f = canopy.column_profile(geom, spread);
    c.tke = canopy.tke();
    if (spread > kColumnCanopySpread) {
        char msg[320];
        std::snprintf(msg, sizeof(msg), "steer: column guess: init.first_guess = column needs a horizontally uniform canopy, and "
                      "this one (canopy.type) differs between columns by %.3g of its largest layer mean; use "
                      "init.first_guess = profile, or a canopy that covers every column alike", spread);
        amrex::Abort(msg);
    }
    return c;
}

ColumnGuessResult run_column_guess (const Inputs& in, const InitOptions& iopt, const SteadyOptions& sopt,
                                    const BoundaryInputs& bin, const SurfaceLayerOptions& surf, bool surface_layer,
                                    const ClosureOptions& copt, const ForcingOptions& fopt, const std::string& table_file,
                                    const ColumnCanopy& canopy)
{
    {
        auto err = check_column_guess(iopt, sopt, fopt, bin, surf, surface_layer);
        // the sponge and the cutoff (the restart and inflow-face rules of latitude 0 are the application's)
        for (auto& e : check_column_sponge(iopt, fopt, bin, true)) {
            if (e.find("needs an inflow face") == std::string::npos) { err.push_back(std::move(e)); }
        }
        if (!err.empty()) { amrex::Abort("steer: column guess: " + err.front()); }
    }
    const double t0 = amrex::second();
    double ztop = 0;
    const std::vector<double> zn = column_flat_levels(in, ztop);
    const int nz = static_cast<int>(zn.size()) - 1;
    // The canopy (the header): f per layer, the k terms and the length cap when canopy.tke is on.
    const bool has_canopy = !canopy.f.empty();
    if (has_canopy && static_cast<int>(canopy.f.size()) != nz) {
        amrex::Abort("steer: column guess: the canopy's column profile is not one value per layer of the column");
    }
    const bool canopy_k = has_canopy && canopy.tke.on;
    const double beta_p = canopy_k ? canopy.tke.beta_p : 0.0, beta_d = canopy_k ? canopy.tke.beta_d : 0.0;
    const amrex::Real alpha = canopy_k ? static_cast<amrex::Real>(canopy.tke.length_alpha) : amrex::Real(0);
    auto f_at = [&] (int k) { return has_canopy ? canopy.f[static_cast<std::size_t>(k)] : 0.0; };
    std::vector<double> zc(nz), dzc(nz);
    for (int k = 0; k < nz; ++k) { zc[k] = 0.5 * (zn[k] + zn[k + 1]); dzc[k] = zn[k + 1] - zn[k]; }
    // Face k + 1/2 between cells k and k + 1 (interior faces 0..nz-2): its spacing.
    std::vector<double> dzf(nz - 1);
    for (int k = 0; k < nz - 1; ++k) { dzf[k] = zc[k + 1] - zc[k]; }

    // The physics.
    const ClosureConstants cc = closure_constants(copt);
    const bool use_long_tail = (copt.long_tail_length > 0);
    // The column's roughness: init.column_z0 under a map (bc.surface_z0_file, check_column_guess), else bc.surface_z0.
    const double kappa = cc.kappa;
    const double z0 = surf.z0_file.empty() ? static_cast<double>(surf.z0) : static_cast<double>(iopt.column_z0);
    // The wall law's denominator floor (SurfaceLayer.H): 1 with
    // bc.surface_denominator_floor = one; none otherwise (min(lz, 1) <= lz).
    const double den_floor = (surf.denominator_floor == SurfaceLayerOptions::DenominatorFloor::one) ? 1.0 : 0.0;
    // The stable side of the stability functions (bc.surface_stable_functions).
    const bool qnse = surf.stable_functions == SurfaceLayerOptions::StableFunctions::qnse;
    const StableCoefficients sc = surf.stable_coefficients();
    // Below init.column_low_latitude_cutoff the column has no Coriolis term (f = 0) and is driven by its velocity
    // sponge towards the geostrophic wind (ColumnSponge.H).
    const bool sponge_driven = column_sponge_driven(iopt, fopt);
    const double f = (fopt.coriolis.enabled && !sponge_driven) ? static_cast<double>(coriolis_parameter(fopt.coriolis)) : 0.0;
    const bool geo = fopt.coriolis.enabled && fopt.coriolis.geostrophic;
    // The forcing (scaled and turned by the target wind, init.column_target_*, below).
    cplx Wg(geo ? fopt.coriolis.ug : 0.0, geo ? fopt.coriolis.vg : 0.0);
    cplx F(fopt.pressure_gradient[0], fopt.pressure_gradient[1]);
    const double g_over_theta0 = (fopt.buoyancy.gravity > 0) ? static_cast<double>(fopt.buoyancy.gravity / fopt.buoyancy.theta0) : 0.0;
    // The start (u, v, k) and the Rayleigh layer's reference: the deck's inflow profile; with bc.inflow_profile =
    // column (the column being solved) the analytic defaults, as a periodic deck without bc.inflow_* keys has them
    // (InflowColumn.H; its checks refuse the layer on u, v and k there).
    InflowProfileOptions start = bin.inflow;
    if (start.kind == InflowProfileOptions::Kind::column) {
        const InflowProfileOptions defaults;
        start.kind = defaults.kind;
        start.ustar = defaults.ustar;
        start.z0 = defaults.z0;
        start.direction = defaults.direction;
        start.table = InflowTable{};
    }
    const InflowProfile prof(start, bin.theta_ref);
    const auto pv = prof.host_view();
    auto profile_at = [&] (double z, double& u, double& v, double& th, double& k) {
        amrex::Real pu, pw, pt, pk, pn;
        pv.eval(static_cast<amrex::Real>(z), pu, pw, pt, pk, pn);
        u = pu; v = pw; th = pt; k = pk;
    };
    const FaceType top = bin.face[amrex::Orientation(2, amrex::Orientation::high)];
    auto rayleigh = [&] (double z) {
        if (!(bin.rayleigh_zdamp > 0) || !(z > bin.rayleigh_zdamp)) { return 0.0; }
        const double pi = 3.14159265358979323846;
        const double s = std::sin(0.5 * pi * (z - bin.rayleigh_zdamp) / (ztop - bin.rayleigh_zdamp));
        return static_cast<double>(bin.rayleigh_dampcoef) * s * s;
    };

    // The state from the inflow profile (u, v, k) and the sounding (theta).
    std::vector<cplx> W(nz);
    std::vector<double> th(nz), tk(nz), thref(nz), uref(nz), vref(nz), kref(nz), cr(nz);
    // The Rayleigh layer damps the fields bc.rayleigh_fields selects (u with v; k).
    const bool damp_uv = bin.rayleigh_fields[0], damp_k = bin.rayleigh_fields[4];
    for (int k = 0; k < nz; ++k) {
        double u, v, t, kk;
        profile_at(zc[k], u, v, t, kk);
        W[k] = cplx(u, v);
        th[k] = t; thref[k] = t; uref[k] = u; vref[k] = v; kref[k] = std::max(kk, static_cast<double>(cc.tke_floor));
        tk[k] = kref[k];
        cr[k] = rayleigh(zc[k]);
    }
    // The velocity sponge (init.column_velocity_sponge_*): u, v relax to the geostrophic wind Wg (scaled by the target).
    const std::vector<double> csp = column_sponge_rates(iopt, zc);
    if (sponge_driven) {
        amrex::Print() << "steer: column guess: |forcing.latitude| < init.column_low_latitude_cutoff: no Coriolis term; driven by "
                          "the velocity sponge above " << iopt.column_velocity_sponge_height << " m towards the geostrophic wind\n";
    }
    // Closure fields per cell (lagged one step).
    std::vector<double> nu(nz), gk(nz), Ps(nz), Pb(nz), eps(nz), pat(nz), nut_prev(nz, 0.0), gth(nz), rpr(nz), kpt(nz);
    // The surface of theta (init.column_stability): theta evolves for any surface but the neutral one.
    using CS = InitOptions::ColumnStability;
    const bool evolve = column_theta_evolves(iopt, surf);
    const double grav = static_cast<double>(fopt.buoyancy.gravity), theta0 = static_cast<double>(fopt.buoyancy.theta0);
    const bool damp_th = bin.rayleigh_fields[3];
    // The surface temperature theta_s sets the surface (an implicit MOST flux). The other modes (mol, heat_flux)
    // find the theta_s that gives their 1/L or flux (below): an implicit surface keeps each column well posed, and
    // the search can tell a requested stability the column cannot reach. At steady state the surface flux is
    // balanced by the Rayleigh layer on theta (check_column_guess requires it).
    double qs = 0, invL = 0, ch = 0;
    const bool cooling = iopt.column_stability == CS::surface_cooling;
    double theta_s = (iopt.column_stability == CS::surface_temperature || cooling) ? static_cast<double>(iopt.column_surface_theta)
                                                                                   : th[0];
    // surface_cooling: theta_s = init.column_surface_theta + rate t / 3600 at the end of each step (rate in K/h), the
    // rate init.column_cooling_rate or the search's (init.column_mol, below).
    const double theta_s0 = theta_s;
    double rate = cooling ? static_cast<double>(iopt.column_cooling_rate) : 0.0;
    // The time-marching column (init.column_time > 0): fixed steps of init.column_dt to init.column_time, one column;
    // with heat_flux the surface takes bc.surface_heat_flux itself (an explicit flux, column_surface_most_flux), no
    // search for theta_s.
    const bool marching = iopt.column_time > 0;
    // init.column_finish = hold_theta: after the march theta and theta_s are held and u, v, k solved to steady state
    // (solve() with holding set: the steady column's steps, theta not updated, the surface's MOST from theta_1 and the
    // held theta_s).
    const bool hold_finish = marching && iopt.column_finish == InitOptions::ColumnFinish::hold_theta;
    bool holding = false;
    // The search for the cooling rate (surface_cooling with init.column_mol): a column without a MOST solution or that
    // stalls is returned to the search as a collapse instead of stopping the run.
    const bool search = cooling && iopt.column_mol != 0;
    const bool solved_k1 = marching && iopt.column_wall_k == InitOptions::ColumnWallK::solved;
    const bool fixed_flux = marching && evolve && iopt.column_stability == CS::heat_flux;
    const double q_fixed = fixed_flux ? static_cast<double>(surf.heat_flux) : 0.0;
    // mol with init.column_mol != 0 in the time-marching column: MOST for that Obukhov length at every step
    // (column_surface_most_length), the flux q into the first cell explicit as with heat_flux.
    const bool fixed_L = marching && evolve && iopt.column_stability == CS::mol;
    const double invL_fixed = fixed_L ? 1.0 / static_cast<double>(iopt.column_mol) : 0.0;
    const double t_end = static_cast<double>(iopt.column_time), dt_fixed = static_cast<double>(iopt.column_dt);
    // The steps: ceil(T / dt) less a slack for the rounding of T / dt (in Real: T, dt are inputs), at least one; the
    // last step is then T - (n - 1) dt, in (0, dt (1 + slack)].
    int n_steps = 0;
    if (marching) {
        const double r = t_end / dt_fixed;
        const double slack = std::max(1.0e-9, 64.0 * static_cast<double>(std::numeric_limits<amrex::Real>::epsilon()) * r);
        n_steps = std::max(1, static_cast<int>(std::ceil(r - slack)));
        if (!(t_end - static_cast<double>(n_steps - 1) * dt_fixed > 0)) {
            amrex::Abort("steer: column guess: init.column_time / init.column_dt leaves no last step (rounding); change "
                         "init.column_dt");
        }
    }
    // The surface temperature of a given flux qs at u* and 1/L: theta_1 - theta* (ln - psi_h) / kappa with theta* = -qs / u*,
    // the denominator floored as the wall law's. The report of heat_flux and a fixed L.
    auto theta_s_of = [&] (double q, double us, double il) {
        const double lz = std::log((zc[0] + z0) / z0), mfloor = (den_floor > 0) ? 1.0 : std::min(lz, 1.0);
        const auto zeta = static_cast<amrex::Real>(std::max(std::min(zc[0] * il, 100.0), -100.0));
        const double psih = static_cast<double>(qnse ? most_psi_h<true>(zeta, sc) : most_psi_h<false>(zeta, sc));
        return th[0] + q / us * std::max(lz - psih, mfloor) / kappa;
    };
    // init.column_stop_theta (an unstable fixed L, marched, held; check_init_options): the march ends at the start of
    // the first step (t = it dt) whose first-cell theta, the air nearest the ground, has reached this value; the held
    // finish follows from that state. The first cell's theta follows the heat the surface has put into the column
    // (the surface temperature of a fixed L also carries an offset that goes with u*^2 and dips while the wind turns);
    // with a target wind the stop is found by bisection below. init.column_time is then the longest march: not reached by it, the
    // run stops.
    const double theta_stop = static_cast<double>(iopt.column_stop_theta);
    const bool stop_at_theta = fixed_L && theta_stop > 0;
    double t_march = t_end;      // the end of the last march (t_end, or the time the first cell reached theta_stop)
    double theta_1_march = 0;    // the first cell's theta there (stop_at_theta only)
    // stop_step < 0: the march looks for the stop (above); >= 0: it ends at the start of that step (t = stop_step dt,
    // or t_end for n_steps), the length found earlier, so the target wind's adjustments march alike (below).
    int stop_step = -1, found_step = -1;
    const bool flux_mode = evolve && iopt.column_stability != CS::surface_temperature && !marching;
    // The closure's point kernels run in Real, so the change cannot fall
    // below a few multiples of Real's epsilon: init.column_tol is lifted to
    // 100 epsilon (1.2e-5 in single precision, 2.2e-14 in double) and the
    // tolerance used is reported.
    const double tol_floor = 100.0 * static_cast<double>(std::numeric_limits<amrex::Real>::epsilon());
    const double tol = std::max(static_cast<double>(iopt.column_tol), tol_floor);
    ColumnGuessResult res;
    res.tol = tol;
    double ustar = 0;
    // solve(): one converged column. A stall, or a converged column without a MOST solution at its surface, is
    // returned in a flux mode (the search backs off) and aborts otherwise; the iteration limit always aborts.
    enum class Outcome { ok, stall, no_most };
    int steps_last = 0;   // the steps of the last solve()
    auto solve = [&] () -> Outcome {
    const bool m = marching && !holding;   // this solve marches (else: the steady column, or the held finish)
    double dt = m ? dt_fixed : 10.0;
    // The held finish caps its step at 1e4 s: with S^2 from the step's new wind (below) the steps of up to 1e5 s
    // left strongly stable held columns in a cycle near a change of 1e-4.
    const double dt_max = holding ? 1.0e4 : 1.0e5;
    bool converged = false;
    double last_change = 0, best_change = std::numeric_limits<double>::infinity();
    int best_at = 0;
    bool most_ok = true;
    int steps = 0;
    res.columns += 1;
    const int max_steps = m ? n_steps : iopt.column_max_iterations;
    if (m) { t_march = t_end; found_step = n_steps; }
    for (int it = 0; it < max_steps; ++it) {
        // init.column_stop_theta: the march ends at this step's start once the first cell has reached it, or at the
        // step found before
        if (m && stop_at_theta && stop_step >= 0) {
            if (it == stop_step) {
                t_march = static_cast<double>(it) * dt_fixed;
                found_step = it;
                converged = true;
                break;
            }
        } else if (m && stop_at_theta && th[0] >= theta_stop) {
            if (it == 0) {
                char msg[320];
                std::snprintf(msg, sizeof(msg), "steer: column guess: init.column_stop_theta = %.6g K is reached at t = 0 (the first "
                              "cell's theta there is %.6g K): a warmer stop", theta_stop, th[0]);
                amrex::Abort(msg);
            }
            t_march = static_cast<double>(it) * dt_fixed;
            found_step = it;
            converged = true;
            break;
        }
        // the last step of the time-marching column ends at init.column_time
        if (m && it == n_steps - 1) { dt = t_end - static_cast<double>(n_steps - 1) * dt_fixed; }
        // surface_cooling: the surface temperature at the end of this step (backward Euler)
        if (m && cooling) {
            const double t_new = (it == n_steps - 1) ? t_end : static_cast<double>(it + 1) * dt_fixed;
            theta_s = theta_s0 + rate * t_new / 3600.0;
        }
        // 1. the wall law from the first cell (neutral, or MOST with the column's surface)
        const double U1 = std::max(std::abs(W[0]), 1.0e-12);
        double thstar = 0;
        if (!evolve) {
            ustar = kappa * U1 / std::max(std::log((zc[0] + z0) / z0), den_floor);
        } else if (fixed_flux) {
            qs = q_fixed;
            ch = 0;
            most_ok = column_surface_most_flux(kappa, z0, zc[0], U1, qs, grav, theta0, den_floor, qnse, sc, ustar, thstar,
                                               invL);
            if (!most_ok) {
                char msg[320];
                std::snprintf(msg, sizeof(msg), "steer: column guess: at t = %.6g s the surface flux %.4e K m/s "
                              "(bc.surface_heat_flux) has no Monin-Obukhov solution for the first cell's wind %.4g m/s: a "
                              "smaller flux (downward or upward) or a stronger wind", static_cast<double>(it) * dt_fixed, qs, U1);
                amrex::Abort(msg);
            }
        } else if (fixed_L) {
            ch = 0;
            invL = invL_fixed;
            most_ok = column_surface_most_length(kappa, z0, zc[0], U1, invL, grav, theta0, den_floor, qnse, sc, ustar, thstar,
                                                 qs);
            if (!most_ok) {
                char msg[320];
                std::snprintf(msg, sizeof(msg), "steer: column guess: init.column_mol = %.6g m puts the first cell centre (%.4g m) at "
                              "|z/L| >= 100, beyond Monin-Obukhov theory: a larger |init.column_mol| or a finer first cell",
                              static_cast<double>(iopt.column_mol), zc[0]);
                amrex::Abort(msg);
            }
        } else {
            most_ok = column_surface_most(kappa, z0, zc[0], U1, th[0], theta_s, grav, theta0, den_floor, qnse, sc,
                                          static_cast<double>(iopt.column_rib_min), static_cast<double>(iopt.column_rib_max),
                                          ustar, thstar, qs, invL, ch);
            if (m && !most_ok) {   // the time-marching column stops at the first step without a MOST solution
                if (search) { return Outcome::no_most; }
                char msg[384];
                std::snprintf(msg, sizeof(msg), "steer: column guess: in the step from t = %.6g s the surface (%s, theta_s = %.4f K) "
                              "has no Monin-Obukhov solution for the first cell's wind %.4g m/s: a warmer "
                              "surface, %sor a stronger wind", static_cast<double>(it) * dt_fixed,
                              cooling ? "init.column_surface_theta and init.column_cooling_rate" : "init.column_surface_theta",
                              theta_s, U1, cooling ? "a weaker cooling rate " : "");
                amrex::Abort(msg);
            }
        }
        const double drag = ustar * ustar / U1;   // the ground stress per unit speed (m/s)
        // 2. the closure at every cell: N^2 and S^2 from the cell's two faces
        std::vector<double> dWdz2(nz + 1, 0.0), dthdz(nz + 1, 0.0);   // at faces 0..nz
        dWdz2[0] = std::pow(ustar / (kappa * (zc[0] + z0)), 2);        // the wall law's gradient
        dthdz[0] = 0;
        if (evolve) {
            double dUdz = 0;
            column_wall_gradients(ustar, thstar, invL, zc[0], z0, kappa, dUdz, dthdz[0], sc);
            dWdz2[0] = dUdz * dUdz;
        }
        for (int k = 0; k < nz - 1; ++k) {
            dWdz2[k + 1] = std::norm((W[k + 1] - W[k]) / dzf[k]);
            dthdz[k + 1] = (th[k + 1] - th[k]) / dzf[k];
        }
        dWdz2[nz] = 0;
        dthdz[nz] = static_cast<double>(bin.zhi_theta_grad);
        for (int k = 0; k < nz; ++k) {
            const amrex::Real N2 = static_cast<amrex::Real>(g_over_theta0 * 0.5 * (dthdz[k] + dthdz[k + 1]));
            const amrex::Real S2 = static_cast<amrex::Real>(0.5 * (dWdz2[k] + dWdz2[k + 1]));
            const amrex::Real lg = closure::geom_length(static_cast<amrex::Real>(kappa * (zc[k] + z0)), static_cast<amrex::Real>(copt.max_geom_lscale));
            // The canopy's length cap as the 3-D closure applies it (Closure.cpp): the decision with f and alpha,
            // the capped length alpha / f (ERF's divisor, never zero) where the decision capped the cell.
            const auto fk = static_cast<amrex::Real>(f_at(k));
            const Switches sw = closure::switches_for(static_cast<amrex::Real>(tk[k]), N2, lg, cc, fk, alpha);
            const amrex::Real L_cap = alpha / (amrex::max(fk, amrex::Real(0)) + std::numeric_limits<amrex::Real>::min());
            const closure::Point<amrex::Real> p = closure::closure_point<amrex::Real>(static_cast<amrex::Real>(tk[k]), N2, S2, lg, cc, sw, L_cap);
            // nu_t relaxed against the previous step's (the lagged closure
            // of a fixed-point iteration cycles at large steps otherwise)
            // (the time-marching column takes the closure's nu_t as it is: time accuracy, as ERF's)
            // turb.long_tail_length: nu_t >= K_m and nu_t' >= K_h in stable cells (LongTail.H), z = the cell's
            // height above the ground plus z0 (the distance of l_g), as the 3-D closure (Closure.cpp) applies it.
            amrex::Real nut_k = p.nut, ratio_k = p.nut_prime / p.nut;
            if (use_long_tail) {
                const long_tail::Raised r = long_tail::raise(p.nut, ratio_k, long_tail::diffusivities(
                    copt.long_tail_length, static_cast<amrex::Real>(kappa), static_cast<amrex::Real>(zc[k] + z0), N2, S2,
                    copt.long_tail_ri_onset));
                nut_k = r.nut;
                ratio_k = r.ratio;
            }
            // With the long tail the steady column relaxes by 0.3: K_m and K_h grow faster than S
            // (d ln K / d ln S up to 2.3 and 4), so a lagged pass contracts only for a weight below about
            // 2 / (1 + 4) = 0.4, and 0.5 cycled at lambda 5 to 10 m (docs/turbulence_model.rst).
            const double nut = (it == 0 || m) ? static_cast<double>(nut_k)
                             : use_long_tail ? nut_prev[k] + 0.3 * (static_cast<double>(nut_k) - nut_prev[k])
                                             : 0.5 * (nut_prev[k] + static_cast<double>(nut_k));
            nut_prev[k] = nut;
            nu[k] = copt.nu_molecular + nut;
            gk[k] = copt.nu_molecular + nut / copt.sigma_k;
            gth[k] = copt.alpha_molecular + static_cast<double>(ratio_k) * nut;
            Ps[k] = nut * S2; Pb[k] = -static_cast<double>(ratio_k) * nut * N2; eps[k] = p.eps;
            rpr[k] = static_cast<double>(ratio_k);   // nu_t' / nu_t and the k of the point, for the
            kpt[k] = static_cast<double>(p.k);                    // march's buoyancy terms from the new theta (below)
            pat[k] = (eps[k] + std::max(-Pb[k], 0.0)) / static_cast<double>(p.k);
            // The canopy's short-circuit sink D_c = beta_d f |W| k on the Patankar diagonal (CanopyTke.H).
            pat[k] += beta_d * f_at(k) * std::abs(W[k]);
        }
        // 3. the implicit steps: diffusion with the arithmetic face mean
        auto faces = [&] (const std::vector<double>& g, std::vector<double>& lower, std::vector<double>& upper, std::vector<double>& diag_add) {
            lower.assign(nz, 0.0); upper.assign(nz, 0.0); diag_add.assign(nz, 0.0);
            for (int k = 0; k < nz - 1; ++k) {
                const double gf = 0.5 * (g[k] + g[k + 1]) / dzf[k];
                upper[k] = -gf / dzc[k];          // coupling of cell k to k + 1
                lower[k + 1] = -gf / dzc[k + 1];  // of cell k + 1 to k
                diag_add[k] += gf / dzc[k];
                diag_add[k + 1] += gf / dzc[k + 1];
            }
        };
        std::vector<double> lo, up, da;
        // momentum: W
        faces(nu, lo, up, da);
        std::vector<cplx> dW(nz), rW(nz);
        for (int k = 0; k < nz; ++k) {
            const double cuv = damp_uv ? cr[k] : 0.0;
            dW[k] = cplx(1.0 / dt + da[k] + cuv + csp[k], f);
            rW[k] = W[k] / dt + cplx(0.0, f) * Wg + F + cuv * cplx(uref[k], vref[k]) + csp[k] * Wg;
        }
        dW[0] += drag / dzc[0];   // the ground stress -u*^2 U_1/|U_1|
        // The canopy's drag -f |W| W, linearised along the wind (the header): -f |W_n| W_n - 2 f |W_n| (W - W_n).
        for (int k = 0; k < nz; ++k) {
            const double fw = f_at(k) * std::abs(W[k]);
            dW[k] += 2.0 * fw;
            rW[k] += fw * W[k];
        }
        if (top == FaceType::geostrophic || top == FaceType::no_slip_wall) {
            // the top face value: a half-cell Dirichlet coupling
            const cplx Wt = (top == FaceType::geostrophic) ? Wg : cplx(0.0, 0.0);
            const double gf = nu[nz - 1] / (0.5 * dzc[nz - 1]) / dzc[nz - 1];
            dW[nz - 1] += gf;
            rW[nz - 1] += gf * Wt;
        }
        thomas(lo, dW, up, rW);
        // The time-marching column's shear production from the step's new wind: P_s = nu_t S^2 with S^2 from W at the
        // end of the step (the faces as above: the wall law's gradient at the ground, none at the top), nu_t the
        // step's. The implicit momentum step removes a wind jump within the step (the edge of the turbulent layer);
        // S^2 from the wind before the step gives k production for shear that is gone: with that S^2, steps of
        // 180 s or more on a weakly stable column grew the layer without bound. The held finish takes it too: its
        // steps grow to 1e4 s, and over an inversion the old S^2 fed k at the inversion's edge after the shear had moved
        // (the change stalled near 0.1). The steady column keeps S^2 from the start of the step (the same at
        // convergence).
        if (m || holding) {
            for (int k = 0; k < nz; ++k) {
                const double s_lo = (k == 0) ? dWdz2[0] : std::norm((rW[k] - rW[k - 1]) / dzf[k - 1]);
                const double s_hi = (k == nz - 1) ? 0.0 : std::norm((rW[k + 1] - rW[k]) / dzf[k]);
                Ps[k] = nut_prev[k] * 0.5 * (s_lo + s_hi);   // nut_prev: this step's nu_t (relaxed in the held finish, not when marching)
            }
        }
        // theta: held at the sounding with the neutral surface (the first guess takes theta from it, and a
        // column with an inversion warms without end: the entrainment drift of docs/results.rst); otherwise
        // the surface flux q at the ground (or the implicit flux of the surface temperature), the deck's gradient
        // bc.zhi_theta_grad at the top, and the Rayleigh layer when it damps theta; the flux modes search
        // theta_s (converge_flux, below).
        std::vector<double> th_new = th;
        if (evolve && !holding) {
            faces(gth, lo, up, da);
            std::vector<double> dT(nz), rT(nz);
            for (int k = 0; k < nz; ++k) {
                const double ct = damp_th ? cr[k] : 0.0;
                dT[k] = 1.0 / dt + da[k] + ct;
                rT[k] = th[k] / dt + ct * thref[k];
            }
            dT[0] += ch / dzc[0];   // q = -ch (theta_1 - theta_s), implicit (ch = 0 with the fixed flux)
            rT[0] += ch * theta_s / dzc[0];
            if (fixed_flux) { rT[0] += q_fixed / dzc[0]; }   // the fixed flux q, explicit
            if (fixed_L) { rT[0] += qs / dzc[0]; }           // the flux of the fixed Obukhov length, explicit
            rT[nz - 1] += gth[nz - 1] * static_cast<double>(bin.zhi_theta_grad) / dzc[nz - 1];
            thomas(lo, dT, up, rT);
            th_new = rT;
        }
        // The time-marching column's buoyancy terms from the step's new theta, for the same reason as the shear
        // production above: P_b = -(nu_t'/nu_t) nu_t N^2 with N^2 from theta at the end of the step (the faces as in
        // the closure: the wall gradient at the ground, bc.zhi_theta_grad at the top), its positive part a source and
        // its negative part on the Patankar diagonal. The implicit theta step removes an unstable gradient within the
        // step; N^2 from theta before the step gave a convective column k production for that gradient after it was gone.
        if (m && evolve) {
            std::vector<double> dtn(nz + 1);
            dtn[0] = dthdz[0];
            for (int k = 0; k < nz - 1; ++k) { dtn[k + 1] = (th_new[k + 1] - th_new[k]) / dzf[k]; }
            dtn[nz] = dthdz[nz];
            for (int k = 0; k < nz; ++k) {
                const double N2 = g_over_theta0 * 0.5 * (dtn[k] + dtn[k + 1]);
                Pb[k] = -rpr[k] * nut_prev[k] * N2;
                pat[k] = (eps[k] + std::max(-Pb[k], 0.0)) / kpt[k] + beta_d * f_at(k) * std::abs(W[k]);
            }
        }
        // k: the wall-k Dirichlet row (init.column_wall_k = fixed), the Patankar sinks
        faces(gk, lo, up, da);
        std::vector<double> dK(nz), rK(nz);
        for (int k = 0; k < nz; ++k) {
            const double ck = damp_k ? cr[k] : 0.0;
            dK[k] = 1.0 / dt + da[k] + pat[k] + ck;
            rK[k] = tk[k] / dt + Ps[k] + std::max(Pb[k], 0.0) + ck * kref[k];
            // The canopy's wake production P_c = beta_p f |W|^3 (CanopyTke.H).
            rK[k] += beta_p * f_at(k) * std::pow(std::abs(W[k]), 3);
        }
        double kw = ustar * ustar / (cc.Cmu0 * cc.Cmu0);
        if (evolve) {   // the surface layer's wall k with a heat flux (Axell and Liungman 2001, Eq. 16; SurfaceLayer.H):
                        // (u*^3 + kappa B d)^(2/3) / Cmu0^2, B = g q / theta0 for an upward flux only
            kw = std::pow(ustar * ustar * ustar + kappa * std::max(grav / theta0 * qs, 0.0) * zc[0], 2.0 / 3.0)
               / (cc.Cmu0 * cc.Cmu0);
        }
        // init.column_wall_k = solved (time-marching only): the first cell keeps its k equation, with no k flux
        // through the ground (faces() gives the ground face none) and the shear of the wall law at face 0 in S^2
        if (!(solved_k1 && m)) { dK[0] = 1.0; up[0] = 0.0; rK[0] = kw; }
        thomas(lo, dK, up, rK);
        // 4. the change, the update, the step
        const double uscale = std::max(std::abs(Wg), std::max(std::abs(F) * 1.0e3, U1));
        double kmax = 0;
        for (int k = 0; k < nz; ++k) { kmax = std::max(kmax, tk[k]); }
        double change = 0;
        if (evolve && !holding) {   // theta's change over the step, against its spread over the column (at least 0.1 K)
            double t_lo = th_new[0], t_hi = th_new[0];
            for (double t : th_new) { t_lo = std::min(t_lo, t); t_hi = std::max(t_hi, t); }
            const double tscale = std::max(t_hi - t_lo, 0.1);
            for (int k = 0; k < nz; ++k) { change = std::max(change, std::abs(th_new[k] - th[k]) / tscale); }
            th = th_new;
        }
        for (int k = 0; k < nz; ++k) {
            const double knew = std::max(rK[k], static_cast<double>(cc.tke_floor));   // the floor first: a floored cell has not changed
            change = std::max(change, std::abs(rW[k] - W[k]) / uscale);
            change = std::max(change, std::abs(knew - tk[k]) / std::max(kmax, static_cast<double>(cc.tke_floor)));
            W[k] = rW[k];
            tk[k] = knew;
        }
        res.iterations += 1;
        steps = it + 1;
        last_change = change;
        if (!(change == change)) {
            if (search) { return Outcome::stall; }   // a try of the cooling-rate search: a collapse
            amrex::Abort(m ? "steer: column guess: the time-marching column produced a NaN (init.column_dt, the deck's forcing)"
                                  : "steer: column guess: the column produced a NaN (init.column_tol, the deck's forcing)");
        }
        if (m) {
            if (it == n_steps - 1) { converged = true; }
            continue;
        }
        if (change < tol) { converged = true; break; }
        // A stall: the change has not improved for 200 steps once the step is
        // at its cap (the asymptotic contraction is about 0.88 per step).
        if (change < best_change) { best_change = change; best_at = it; }
        else if (dt >= dt_max && it - best_at > 200) {
            char msg[256];
            std::snprintf(msg, sizeof(msg), "steer: column guess: the column is not converging (the change %.3e has not decreased "
                          "over 200 steps): the deck's forcing has no steady column", change);
            if (flux_mode || search) { return Outcome::stall; }
            amrex::Abort(msg);
        }
        dt = std::min(dt * 1.3, dt_max);
    }
    if (m && stop_at_theta) {
        theta_1_march = th[0];
        if (stop_step < 0 && found_step == n_steps && !(th[0] >= theta_stop)) {
            char msg[384];
            std::snprintf(msg, sizeof(msg), "steer: column guess: the first cell's theta %.6g K at t = %.6g s (init.column_time) is "
                          "below init.column_stop_theta = %.6g K: a longer init.column_time, a cooler stop or a smaller "
                          "|init.column_mol|", th[0], t_end, theta_stop);
            amrex::Abort(msg);
        }
    }
    res.steady = converged && !m;
    steps_last = steps;
    if (!converged) {
        if (search) { return Outcome::stall; }   // a try of the cooling-rate search: a collapse
        char msg[256];
        std::snprintf(msg, sizeof(msg), "steer: column guess: the column did not converge to the tolerance %.3e (init.column_tol) in %d "
                      "iterations (the last step's scaled change %.3e; init.column_max_iterations, per column)", tol, steps,
                      last_change);
        amrex::Abort(msg);
    }
    if (!most_ok) {
        if (flux_mode || search) { return Outcome::no_most; }
        amrex::Abort("steer: column guess: the surface has no Monin-Obukhov solution (the first cell's bulk Richardson number is "
                     "beyond the stable functions' limit): a warmer init.column_surface_theta or a stronger wind");
    }
    return Outcome::ok;
    };
    // The target wind (init.column_target_u, _v at init.column_target_height; amrTerrain's met-mast forcing):
    // after each converged column, the forcing (geostrophic wind and pressure gradient) and the Rayleigh layer's
    // reference wind are turned and scaled by the ratio R of the target to the column's wind there (the
    // geostrophic wind and the reference by R, the pressure gradient by R |R|: the stress goes with the square of
    // the speed), and the column is solved again from its last state, until |R - 1| < 1e-4.
    const cplx Wtarget(static_cast<double>(iopt.column_target_u), static_cast<double>(iopt.column_target_v));
    const bool target = std::abs(Wtarget) > 0;
    // The wind at height z: below the first centre MOST's profile, (ln((z + z0)/z0) - psi_m(z/L)) over its value at
    // the centre, along the first cell's wind; above, linear in ln(z + z0) between centres (exact for the log law).
    auto psi_m_at = [&] (double z) {
        const auto zeta = static_cast<amrex::Real>(std::max(std::min(z * invL, 100.0), -100.0));
        return static_cast<double>(qnse ? most_psi_m<true>(zeta, sc) : most_psi_m<false>(zeta, sc));
    };
    auto wind_at = [&] (double z) {
        if (z <= zc[0]) {
            return W[0] * ((std::log((z + z0) / z0) - psi_m_at(z)) / (std::log((zc[0] + z0) / z0) - psi_m_at(zc[0])));
        }
        for (int k = 0; k < nz - 1; ++k) {
            if (z <= zc[k + 1]) {
                const double la = std::log(zc[k] + z0);
                const double t = (std::log(z + z0) - la) / (std::log(zc[k + 1] + z0) - la);
                return (1 - t) * W[k] + t * W[k + 1];
            }
        }
        return W[nz - 1];
    };
    if (target && iopt.column_target_height > zc[nz - 1]) {
        char msg[256];
        std::snprintf(msg, sizeof(msg), "steer: column guess: init.column_target_height = %g m is above the column's top cell centre "
                      "(%g m)", static_cast<double>(iopt.column_target_height), zc[nz - 1]);
        amrex::Abort(msg);
    }
    // The search for theta_s (mol, heat_flux): the residual r(theta_s), relative, is (1/L - 1/L_t)/|1/L_t| for mol and
    // (q - q_t)/max(|q_t|, 1e-4) for heat_flux. A colder surface raises 1/L and lowers q, so dr/dtheta_s < 0 for mol
    // and > 0 for heat_flux, until a stable column passes its extreme (the smallest L or the largest downward flux,
    // which the Rayleigh layer on theta and the wind set). Secant steps of at most 5 K, the first with the surface's
    // own slope (dq/dtheta_s about ch/2, since the column's theta follows theta_s). A step that passes the extreme,
    // stalls or leaves the surface without a MOST solution is undone and halved; after 6 halvings in a row the
    // requested stability is beyond the column's. The search stops at |r| <= max(1e-6, 10 init.column_tol): the
    // column's own convergence bounds how well r is known (Real's epsilon in single precision).
    const bool mol_mode = iopt.column_stability == CS::mol;
    const double invL_t = (mol_mode && iopt.column_mol != 0) ? 1.0 / static_cast<double>(iopt.column_mol) : 0.0;
    const double q_t = static_cast<double>(surf.heat_flux);
    const bool stable_target = mol_mode ? invL_t > 0 : q_t < 0;
    const double sgn = mol_mode ? -1.0 : 1.0;
    const double r_tol = std::max(1.0e-6, 10.0 * tol);
    auto residual = [&] () { return mol_mode ? (invL - invL_t) / std::abs(invL_t) : (qs - q_t) / std::max(std::abs(q_t), 1.0e-4); };
    double ts_prev = 0, r_prev = 0;
    bool have_prev = false;
    int halvings = 0;
    double extreme = 0;   // the most stable column reached: the largest 1/L (mol) or the most negative q (heat_flux)
    auto too_stable = [&] () {
        char msg[640];
        if (mol_mode) {
            std::snprintf(msg, sizeof(msg), "steer: column guess: init.column_mol = %.4g m is more stable than this column reaches: "
                          "its smallest Obukhov length is about %.4g m (set by the wind, the Rayleigh layer on theta, "
                          "bc.rayleigh_zdamp and bc.rayleigh_dampcoef, the length cap turb.max_geom_lscale, and the surface's bulk "
                          "Richardson number bound, init.column_rib_max); a larger L or a stronger wind",
                          static_cast<double>(iopt.column_mol), extreme > 0 ? 1.0 / extreme : 0.0);
        } else {
            std::snprintf(msg, sizeof(msg), "steer: column guess: the surface flux %.4e K m/s (bc.surface_heat_flux) is beyond the largest "
                          "downward flux this column carries, about %.4e K m/s (set by the wind and the Rayleigh layer on theta, "
                          "bc.rayleigh_zdamp and bc.rayleigh_dampcoef)", q_t, extreme);
        }
        amrex::Abort(msg);
    };
    auto no_column = [&] () {
        char msg[384];
        std::snprintf(msg, sizeof(msg), "steer: column guess: no steady column for the surface (init.column_stability) at a surface "
                      "theta of %.4f K (it stalls or has no Monin-Obukhov solution): a weaker stability, a stronger wind or a "
                      "deeper Rayleigh layer on theta (bc.rayleigh_zdamp)", theta_s);
        amrex::Abort(msg);
    };
    std::vector<cplx> W_ok = W;
    std::vector<double> tk_ok = tk, th_ok = th, nut_ok = nut_prev;
    // The search for the current forcing: columns until the residual is within r_tol (one column when theta_s is
    // given or held).
    auto converge_flux = [&] () {
        have_prev = false;
        halvings = 0;
        for (int pass = 0;; ++pass) {
            auto back_off = [&] () {
                W = W_ok; tk = tk_ok; th = th_ok; nut_prev = nut_ok;
                if (++halvings > 6) { if (stable_target) { too_stable(); } no_column(); }
                theta_s = 0.5 * (theta_s + ts_prev);
            };
            if (solve() != Outcome::ok) {
                if (!have_prev) { no_column(); }
                back_off();
                continue;
            }
            if (!flux_mode) { return; }
            res.flux_iterations += 1;
            const double r = residual();
            if (have_prev && theta_s != ts_prev && stable_target) {
                // Past the extreme: r turns back (beyond the search's resolution r_tol).
                const double dr = r - r_prev;
                if (sgn * dr / (theta_s - ts_prev) <= 0 && std::abs(dr) > r_tol) { back_off(); continue; }
            }
            W_ok = W; tk_ok = tk; th_ok = th; nut_ok = nut_prev;
            halvings = 0;
            extreme = mol_mode ? std::max(extreme, invL) : std::min(extreme, qs);
            if (std::abs(r) <= r_tol) { return; }
            // The first slope from the surface's own: dq/dtheta_s = ch/2; for mol d(1/L)/dtheta_s = -kappa g (ch/2)/(u*^3 theta0).
            double slope = mol_mode ? -kappa * grav * 0.5 * ch / (ustar * ustar * ustar * theta0) / std::abs(invL_t)
                                    : 0.5 * ch / std::max(std::abs(q_t), 1.0e-4);
            if (have_prev && theta_s != ts_prev && r != r_prev) { slope = (r - r_prev) / (theta_s - ts_prev); }
            const double step = std::max(std::min(-r / slope, 5.0), -5.0);
            ts_prev = theta_s; r_prev = r; have_prev = true;
            theta_s += step;
            if (pass >= 99) {
                amrex::Abort("steer: column guess: the surface (init.column_stability) is not reached in 100 columns");
            }
        }
    };
    // One column for the current forcing. The steady column: the surface search (converge_flux). The time-marching
    // column: a march from the initial state (each adjustment of the target wind and each try of the cooling-rate
    // search marches again from t = 0), then the held finish (init.column_finish = hold_theta).
    std::vector<cplx> W_start = W;
    const std::vector<double> th_start = th, tk_start = tk;
    auto one_column = [&] () -> Outcome {
        if (!marching) { converge_flux(); return Outcome::ok; }
        W = W_start; th = th_start; tk = tk_start;
        nut_prev.assign(static_cast<std::size_t>(nz), 0.0);
        theta_s = theta_s0; invL = 0; qs = 0; ch = 0;
        holding = false;
        Outcome o = solve();
        res.march_steps = steps_last;
        if (o == Outcome::ok && hold_finish) {
            holding = true;
            o = solve();
            res.hold_steps = steps_last;
        }
        return o;
    };
    // The target wind's adjustments of the forcing (init.column_target_*), each from the column of the last forcing.
    auto target_loop = [&] () -> Outcome {
    for (int outer = 0;; ++outer) {
        const Outcome o = one_column();
        if (o != Outcome::ok) { return o; }
        if (!target) { break; }
        const cplx Wz = wind_at(static_cast<double>(iopt.column_target_height));
        if (!(std::abs(Wz) > 1.0e-6) || !std::isfinite(std::abs(Wz))) {
            amrex::Abort("steer: column guess: the column's wind at init.column_target_height is zero or not finite: the target "
                         "cannot scale it");
        }
        const cplx R = Wtarget / Wz;
        res.target_iterations = outer + 1;
        if (std::abs(R - 1.0) < 1.0e-4) { break; }
        if (outer >= 49) {
            amrex::Abort("steer: column guess: the target wind (init.column_target_u, init.column_target_v) is not reached in 50 "
                         "adjustments of the forcing");
        }
        Wg *= R;
        F *= R * std::abs(R);
        for (int k = 0; k < nz; ++k) {
            const cplx ref = R * cplx(uref[k], vref[k]);
            uref[k] = ref.real(); vref[k] = ref.imag();
            W[k] *= R;
            W_start[k] *= R;
        }
    }
    return Outcome::ok;
    };
    if (search) {
        // surface_cooling with init.column_mol: the cooling rate whose held column ends at that Obukhov length
        // (ColumnCooling.H); each try runs the target wind's adjustments, so the accepted column has both.
        const double L_t = static_cast<double>(iopt.column_mol);
        // Each try starts from the deck's forcing, so the accepted column is the one a run with its rate gives.
        const cplx Wg0 = Wg, F0 = F;
        const std::vector<double> uref0 = uref, vref0 = vref;
        const std::vector<cplx> W_start0 = W_start;
        auto L_of_rate = [&] (double r) {
            r = static_cast<double>(static_cast<amrex::Real>(r));   // a rate an input can give (single precision)
            rate = r;
            Wg = Wg0; F = F0; uref = uref0; vref = vref0; W_start = W_start0;
            CoolingTry t;
            if (target_loop() != Outcome::ok) {
                t.collapsed = true;
                amrex::Print() << "steer: column guess: cooling rate " << r << " K/h: no steady held column or no Monin-Obukhov "
                                  "solution (a collapse; init.column_mol = " << L_t << " m)\n";
                return t;
            }
            t.L = invL != 0 ? 1.0 / invL : std::numeric_limits<double>::infinity();
            amrex::Print() << "steer: column guess: cooling rate " << r << " K/h: L " << t.L << " m (init.column_mol = " << L_t
                           << " m)\n";
            return t;
        };
        const CoolingSearch cs = find_cooling_rate(L_of_rate, L_t);
        res.cooling_tries = cs.tries;
        if (!cs.ok) { amrex::Abort("steer: column guess: init.column_mol with init.column_stability = surface_cooling: " + cs.message); }
    } else if (stop_at_theta && target) {
        // The stop with a target wind. The forcing that reaches the target depends on the march's length, and the
        // first cell's theta on the forcing, so the stop is taken on the column a run to that time gives: g(s), the
        // first cell's theta after a march of s steps (t = s dt, or init.column_time for s = n_steps) with the target
        // wind reached for that march, each from the deck's forcing. g(0) is the sounding's (below the value, checked
        // above), g(n_steps) must reach it; bisection on s then keeps g(lo) < value <= g(hi) and ends at hi = lo + 1,
        // a crossing in about log2(n_steps) target solves. The kept column is that of hi: its first cell is at or above
        // the value, and it is the column of a run to t(hi) without the stop. With strong instability g need not be
        // monotone (the forcing turns the wind and changes u*), so a crossing, not always the first, is found.
        const cplx Wg0 = Wg, F0 = F;
        const std::vector<double> uref0 = uref, vref0 = vref;
        const std::vector<cplx> W_start0 = W_start;
        auto time_of = [&] (int st) { return st >= n_steps ? t_end : static_cast<double>(st) * dt_fixed; };
        auto g_of = [&] (int st) {
            Wg = Wg0; F = F0; uref = uref0; vref = vref0; W_start = W_start0;
            stop_step = st;
            if (target_loop() != Outcome::ok) {
                amrex::Abort("steer: column guess: the column has no steady state or no Monin-Obukhov solution at its surface");
            }
            res.stop_passes += 1;
            return theta_1_march;
        };
        if (th_start[0] >= theta_stop) {   // g(0), the sounding's first cell, with any forcing
            char msg[320];
            std::snprintf(msg, sizeof(msg), "steer: column guess: init.column_stop_theta = %.6g K is reached at t = 0 (the first "
                          "cell's theta there is %.6g K): a warmer stop", theta_stop, th_start[0]);
            amrex::Abort(msg);
        }
        int lo = 0, hi = n_steps;
        const double g_end = g_of(hi);
        if (!(g_end >= theta_stop)) {
            char msg[400];
            std::snprintf(msg, sizeof(msg), "steer: column guess: with the target wind the first cell's theta %.6g K at t = %.6g s "
                          "(init.column_time) is below init.column_stop_theta = %.6g K: a longer init.column_time, a cooler "
                          "stop or a smaller |init.column_mol|", g_end, t_end, theta_stop);
            amrex::Abort(msg);
        }
        bool at_hi = true;   // the state holds the column of hi
        while (hi - lo > 1) {
            const int mid = lo + (hi - lo) / 2;
            if (g_of(mid) >= theta_stop) { hi = mid; at_hi = true; } else { lo = mid; at_hi = false; }
        }
        if (!at_hi) { (void)g_of(hi); }
        if (hi == 1) {
            amrex::Print() << "steer: column guess: the first cell passes init.column_stop_theta in the first step (" << theta_1_march
                           << " K at t = " << time_of(1) << " s): a smaller init.column_dt places the stop closer to the value\n";
        }
    } else if (target_loop() != Outcome::ok) {
        amrex::Abort("steer: column guess: the column has no steady state or no Monin-Obukhov solution at its surface");
    }
    res.cooling_rate = rate;
    if (marching) {   // the surface of the final state (the loop's is the state before the last step)
        const double U1 = std::max(std::abs(W[0]), 1.0e-12);
        double thstar = 0;
        if (!evolve) {
            ustar = kappa * U1 / std::max(std::log((zc[0] + z0) / z0), den_floor);
        } else {
            // the final state's surface has a MOST solution too (the last step's may not carry over to it)
            const bool ok = fixed_L
                ? column_surface_most_length(kappa, z0, zc[0], U1, invL, grav, theta0, den_floor, qnse, sc, ustar, thstar, qs)
                : fixed_flux
                ? column_surface_most_flux(kappa, z0, zc[0], U1, qs, grav, theta0, den_floor, qnse, sc, ustar, thstar, invL)
                : column_surface_most(kappa, z0, zc[0], U1, th[0], theta_s, grav, theta0, den_floor, qnse, sc,
                                      static_cast<double>(iopt.column_rib_min), static_cast<double>(iopt.column_rib_max),
                                      ustar, thstar, qs, invL, ch);
            if (!ok) {
                char msg[320];
                std::snprintf(msg, sizeof(msg), "steer: column guess: at t = %.6g s (the end) the first cell's wind %.4g m/s has "
                              "no Monin-Obukhov solution for the surface (%s): a smaller init.column_dt, or a smaller flux "
                              "or a stronger wind", t_march, U1, fixed_L ? "init.column_mol" : fixed_flux ? "bc.surface_heat_flux" : "init.column_surface_theta");
                amrex::Abort(msg);
            }
        }
    }
    // heat_flux or a fixed L: the surface temperature MOST gives the flux, for the report: theta_1 - theta* (ln - psi_h) / kappa
    if (fixed_flux || fixed_L) { theta_s = theta_s_of(qs, ustar, invL); }
    res.time = marching ? t_march : 0.0;
    res.theta_first_cell_stop = stop_at_theta ? theta_1_march : 0.0;
    res.ug = static_cast<amrex::Real>(Wg.real()); res.vg = static_cast<amrex::Real>(Wg.imag());
    res.pressure_gradient_x = static_cast<amrex::Real>(F.real()); res.pressure_gradient_y = static_cast<amrex::Real>(F.imag());
    res.ustar = static_cast<amrex::Real>(ustar);
    res.heat_flux = static_cast<amrex::Real>(evolve ? qs : 0.0);
    res.inv_L = static_cast<amrex::Real>(evolve ? invL : 0.0);
    res.theta_surface = static_cast<amrex::Real>(evolve ? theta_s : th[0]);
    res.z.push_back(0);
    res.u.push_back(0);
    res.v.push_back(0);
    res.theta.push_back(static_cast<amrex::Real>(th[0]));
    res.tke.push_back(static_cast<amrex::Real>(tk[0]));
    for (int k = 0; k < nz; ++k) {
        res.z.push_back(static_cast<amrex::Real>(zc[k]));
        res.u.push_back(static_cast<amrex::Real>(W[k].real()));
        res.v.push_back(static_cast<amrex::Real>(W[k].imag()));
        res.theta.push_back(static_cast<amrex::Real>(th[k]));
        res.tke.push_back(static_cast<amrex::Real>(tk[k]));
    }
    res.wall_seconds = amrex::second() - t0;
    // The table, for inspection, when asked for.
    if (!table_file.empty() && amrex::ParallelDescriptor::IOProcessor()) {
        // %.17g: the table reads back as bc.inflow_file to the last bit (double and single).
        std::FILE* fh = std::fopen(table_file.c_str(), "w");
        bool ok = fh != nullptr;
        if (ok) {
            if (marching) {
                std::fprintf(fh, "# the column at t = %.6g s (init.first_guess = column, init.column_time%s%s): z u v theta k; "
                             "u* %.6e m/s, %d steps; surface heat flux %.6e K m/s, 1/L %.6e 1/m, surface theta %.6f K",
                             res.time, solved_k1 ? ", init.column_wall_k = solved" : "",
                             hold_finish ? ", init.column_finish = hold_theta" : "", static_cast<double>(res.ustar), res.march_steps,
                             static_cast<double>(res.heat_flux), static_cast<double>(res.inv_L),
                             static_cast<double>(res.theta_surface));
                if (cooling) { std::fprintf(fh, "; surface cooling rate %.17g K/h", res.cooling_rate); }
                if (stop_at_theta) {
                    std::fprintf(fh, "; the march stopped at first-cell theta %.6f K (init.column_stop_theta = %.6g K)",
                                 res.theta_first_cell_stop, theta_stop);
                }
                std::fprintf(fh, "\n");
            } else {
                std::fprintf(fh, "# the converged column (init.first_guess = column): z u v theta k; u* %.6e m/s, %d steps; "
                             "surface heat flux %.6e K m/s, 1/L %.6e 1/m, surface theta %.6f K\n",
                             static_cast<double>(res.ustar), res.iterations, static_cast<double>(res.heat_flux),
                             static_cast<double>(res.inv_L), static_cast<double>(res.theta_surface));
            }
            for (amrex::Long i = 0; i < res.z.size(); ++i) {
                std::fprintf(fh, "%.17g %.17g %.17g %.17g %.17g\n", static_cast<double>(res.z[i]), static_cast<double>(res.u[i]),
                             static_cast<double>(res.v[i]), static_cast<double>(res.theta[i]), static_cast<double>(res.tke[i]));
            }
            ok = std::ferror(fh) == 0;
            ok = (std::fclose(fh) == 0) && ok;
        }
        if (!ok) {
            amrex::Print() << "WARNING: io.column_guess_file = " << table_file
                           << ": the column table could not be written; the run goes on without it\n";
        }
    }
    return res;
}

} // namespace steer
