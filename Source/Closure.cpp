#include "Closure.H"

#include "CVFluxes.H"
#include "CanopyTke.H"
#include "CapRamp.H"
#include "ClosureWake.H"
#include "LongTail.H"
#include "Reductions.H"
#include "Stencil_K.H"

#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Reduce.H>
#include <AMReX_VisMF.H>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <string>
#include <utility>

namespace steer {

namespace {

const char* const kKeys[] = {"Cmu0", "Cb", "Rt_crit", "Rt_min", "max_geom_lscale", "tke_floor", "sigma_k",
                             "nu_molecular", "alpha_molecular", "kappa", "nut_relax", "nut_relax_end", "frozen_switch", "face_mean",
                             "wall_distance", "ri_gate", "realizability", "realizability_low",
                             "realizability_ramp_start", "realizability_ramp_end", "closure", "shear_stencil", "long_tail_length",
                             "long_tail_ri_onset", "convective", "convective_zi_file", "convective_fraction", "convective_cmu", "convective_c1"};

//! The keys turb.closure = none keeps: every other key belongs to the k–L closure. turb.face_mean is not
//! kept: with constant diffusivities every face mean gives the same face value.
bool laminar_key (const std::string& key)
{
    return key == "closure" || key == "nu_molecular" || key == "alpha_molecular" || key == "tke_floor";
}

//! A value as %g (a short form that keeps the sign and the exponent of a small value).
std::string short_value (double x)
{
    char buf[32];
    std::snprintf(buf, sizeof(buf), "%g", x);
    return buf;
}

//! The bits of encode() that FreezeScope holds.
constexpr int kFloorBit = 16;
constexpr int kAllBits = 63;
int scope_mask (FreezeScope scope) { return scope == FreezeScope::floor ? kFloorBit : kAllBits; }

//! Encode and decode the switches of one point.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE int encode (const Switches& s) noexcept
{
    return s.branch | (s.smooth_Rt_g ? 4 : 0) | (s.smooth_Rt ? 8 : 0) | (s.floored ? 16 : 0) | (s.canopy_capped ? 32 : 0);
}
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Switches decode (int code) noexcept
{
    Switches s;
    s.branch = code & 3;
    s.smooth_Rt_g = (code & 4) != 0;
    s.smooth_Rt = (code & 8) != 0;
    s.floored = (code & 16) != 0;
    s.canopy_capped = (code & 32) != 0;
    return s;
}

//! The valid box grown by one cell in x and y only (the closure's cells).
amrex::Box lateral_grown (const amrex::Box& vb) { return amrex::grow(vb, amrex::IntVect(1, 1, 0)); }

//! The distance the geometric length reads, d + z0: with a roughness map
//! (SurfaceRoughness.H) dist + z0(i, j) on every cell of out, ghost layers
//! included, and z0 = 0 for the kernels (d + 0 is d + z0 exactly: the sum is
//! the one the kernels form); without, dist and the uniform z0. out is kept
//! for the next call with the same dist and map (cache: the pair it holds).
const amrex::MultiFab& length_distance (const char* op, const amrex::MultiFab& dist, const Roughness& rough,
                                        amrex::MultiFab& out,
                                        std::pair<const amrex::MultiFab*, const amrex::MultiFab*>& cache,
                                        amrex::Real& z0)
{
    if (rough.map == nullptr) {
        z0 = rough.z0;
        return dist;
    }
    check_roughness_map(op, *rough.map, dist);
    if (dist.nGrowVect()[0] > rough.map->nGrowVect()[0] || dist.nGrowVect()[1] > rough.map->nGrowVect()[1]) {
        amrex::Abort(std::string("steer: ") + op + ": the wall distance has more lateral ghost columns than the roughness map");
    }
    z0 = 0;
    if (cache.first == &dist && cache.second == rough.map && out.boxArray() == dist.boxArray()
        && out.DistributionMap() == dist.DistributionMap()) {
        return out;
    }
    out.clear();
    out.define(dist.boxArray(), dist.DistributionMap(), 1, dist.nGrowVect());
    for (amrex::MFIter mfi(out, false); mfi.isValid(); ++mfi) {
        const auto o = out.array(mfi);
        const auto d = dist.const_array(mfi);
        const MapZ0 zf = MapZ0::of(rough, mfi);
        amrex::ParallelFor(mfi.fabbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            o(i, j, k) = d(i, j, k) + zf(i, j);
        });
    }
    cache = {&dist, rough.map};
    return out;
}

//! l_g = kappa (d + z0) must be positive everywhere the kernels run (1/l_g^2):
//! dist as length_distance returns it, z0 the uniform part.
void require_length_distance (const char* op, const amrex::MultiFab& dist, amrex::Real z0)
{
    const amrex::Real lo = dist.min(0, 1);   // collective: every rank aborts together
    if (!(lo + z0 > 0)) {
        amrex::Abort(std::string("steer: ") + op + ": the wall distance plus z0 must be > 0 at every cell (min "
                     + std::to_string(lo) + " + " + std::to_string(z0) + ")");
    }
}

//! The decisions at the state, encoded, on the closure's cells: out(k, N2),
//! with the canopy's length cap (fd the drag field, alpha 0: no cap; fd is
//! then any cell field on the layout and is not read for a decision).
void live_decisions (const amrex::MultiFab& tke, const amrex::MultiFab& N2, const amrex::MultiFab& dist, amrex::Real z0,
                     const ClosureConstants& c, const amrex::MultiFab& fd, amrex::Real alpha, amrex::iMultiFab& out,
                     const amrex::MultiFab& lmax)
{
    for (amrex::MFIter mfi(out, false); mfi.isValid(); ++mfi) {
        const amrex::Box bx = lateral_grown(mfi.validbox());
        const auto o = out.array(mfi);
        const auto kk = tke.const_array(mfi);
        const auto n2 = N2.const_array(mfi);
        const auto d = dist.const_array(mfi);
        const auto f = fd.const_array(mfi);
        const auto lm = lmax.const_array(mfi);
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const amrex::Real l_g = closure::geom_length(c.kappa * (d(i, j, k) + z0), lm(i, j, k));
            o(i, j, k) = encode(closure::switches_for(kk(i, j, k), n2(i, j, k), l_g, c, f(i, j, k), alpha));
        });
    }
}

//! The decisions with the floor held (FreezeScope::floor): a cell frozen as
//! floored is decided at k = floor, so its branch and both Rt smoothings are
//! those of the k the point kernel uses; any other cell from its own k,
//! which floors it if k has fallen to the floor or below (no k <= 0 reaches
//! the kernel).
void floor_held_decisions (const amrex::MultiFab& tke, const amrex::MultiFab& N2, const amrex::MultiFab& dist,
                           amrex::Real z0, const ClosureConstants& c, const amrex::MultiFab& fd, amrex::Real alpha,
                           const amrex::iMultiFab& frozen, amrex::iMultiFab& out, const amrex::MultiFab& lmax)
{
    for (amrex::MFIter mfi(out, false); mfi.isValid(); ++mfi) {
        const amrex::Box bx = lateral_grown(mfi.validbox());
        const auto o = out.array(mfi);
        const auto sw = frozen.const_array(mfi);
        const auto kk = tke.const_array(mfi);
        const auto n2 = N2.const_array(mfi);
        const auto d = dist.const_array(mfi);
        const auto f = fd.const_array(mfi);
        const auto lm = lmax.const_array(mfi);
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const amrex::Real l_g = closure::geom_length(c.kappa * (d(i, j, k) + z0), lm(i, j, k));
            const amrex::Real k_in = ((sw(i, j, k) & kFloorBit) != 0) ? c.tke_floor : kk(i, j, k);
            o(i, j, k) = encode(closure::switches_for(k_in, n2(i, j, k), l_g, c, f(i, j, k), alpha));
        });
    }
}

//! The vertical ghost layers of a cell field take the adjacent cell's values
//! (zero gradient), over the whole lateral extent of each box.
void copy_vertical_ghosts (amrex::MultiFab& mf)
{
    for (amrex::MFIter mfi(mf, false); mfi.isValid(); ++mfi) {
        const amrex::Box vb = mfi.validbox(), fb = mfi.fabbox();
        const auto a = mf.array(mfi);
        const int klo = vb.smallEnd(2), khi = vb.bigEnd(2);
        amrex::Box slab = fb;
        slab.setRange(2, klo - 1, 1);
        amrex::ParallelFor(slab, mf.nComp(), [=] AMREX_GPU_DEVICE (int i, int j, int k, int n) noexcept {
            a(i, j, k, n) = a(i, j, klo, n);
        });
        slab.setRange(2, khi + 1, 1);
        amrex::ParallelFor(slab, mf.nComp(), [=] AMREX_GPU_DEVICE (int i, int j, int k, int n) noexcept {
            a(i, j, k, n) = a(i, j, khi, n);
        });
    }
}

//! The options after the checks (every message, each naming its key); the
//! constants are formed from checked options only (1/Cb^2 of a bad Cb is not
//! taken).
const ClosureOptions& checked (const ClosureOptions& opt)
{
    const auto err = check_closure_options(opt);
    if (!err.empty()) {
        std::string all = "steer: invalid closure options:";
        for (const auto& e : err) { all += "\n  " + e; }
        amrex::Abort(all);
    }
    return opt;
}

//! The problems of turb.realizability_low and its ramp (CapRamp.H). isnan first everywhere: an ordered comparison
//! traps on NaN under fpe_trap_invalid.
void check_cap_ramp (const ClosureOptions& opt, std::vector<std::string>& err)
{
    const amrex::Real cr = opt.realizability, low = opt.realizability_low;
    const amrex::Real x1 = opt.realizability_ramp_start, x2 = opt.realizability_ramp_end;
    if (!std::isfinite(cr)) { return; }   // reported by the check of turb.realizability
    if (std::isnan(low) || !(low == 0 || (low >= amrex::Real(0.01) && low <= 10))) {
        err.emplace_back("turb.realizability_low = " + short_value(low) + ": must be 0 (off) or finite, >= 0.01 and < "
                         "turb.realizability");
        return;
    }
    if (low == 0) {
        for (const char* key : {"realizability_ramp_start", "realizability_ramp_end"}) {
            if (std::find(opt.given.begin(), opt.given.end(), key) != opt.given.end()) {
                err.emplace_back(std::string("turb.") + key + " has no effect without turb.realizability_low > 0");
            }
        }
        return;
    }
    if (!(cr > 0)) {
        err.emplace_back("turb.realizability_low has no effect without turb.realizability > 0 (it lowers that cap's constant)");
        return;
    }
    if (!(low < cr)) {
        err.emplace_back("turb.realizability_low = " + short_value(low) + ": must be < turb.realizability = " + short_value(cr));
        return;
    }
    if (std::isnan(x1) || !(x1 >= 1 && x1 <= 100)) {
        err.emplace_back("turb.realizability_ramp_start = " + short_value(x1) + ": must be finite, >= 1 and <= 100");
        return;
    }
    if (std::isnan(x2) || !(x2 > x1 && x2 <= 100)) {
        err.emplace_back("turb.realizability_ramp_end = " + short_value(x2) + ": must be finite, > turb.realizability_ramp_start = "
                         + short_value(x1) + " and <= 100");
        return;
    }
    if (!std::isfinite(opt.Cmu0)) { return; }   // reported by its own check
    const double least = cap_ramp::least_equilibrium(cr, low, x1, x2);
    const double need = double(opt.Cmu0) * double(opt.Cmu0);
    if (!(least > need)) {
        err.emplace_back("turb.realizability_ramp_start = " + short_value(x1) + " and turb.realizability_ramp_end = " + short_value(x2)
                         + " change the steady state of neutral flat ground: a second one, or its only one on the ramp (the least C_r(x) sqrt(x) on the ramp is "
                         + short_value(least) + ", it must be > turb.Cmu0^2 = " + short_value(need)
                         + "): raise them, or raise turb.realizability_low");
    }
}

} // namespace

std::vector<std::string> check_closure_options (const ClosureOptions& opt)
{
    std::vector<std::string> err;
    // isnan first, and the ordered comparison only afterwards (inside the
    // predicate): gcc's ordered comparisons trap on NaN under fpe_trap_invalid.
    auto bad = [&] (amrex::Real x, const char* key, const char* range, auto ok) {
        if (std::isnan(x) || !std::isfinite(x) || !ok()) {
            err.emplace_back(std::string("turb.") + key + " = " + std::to_string(x) + ": must be " + range);
        }
    };
    bad(opt.Cmu0, "Cmu0", "finite and > 0", [&] { return opt.Cmu0 > 0; });
    bad(opt.Cb, "Cb", "finite and > 0", [&] { return opt.Cb > 0; });
    bad(opt.Rt_crit, "Rt_crit", "finite and <= 0", [&] { return opt.Rt_crit <= 0; });
    // c_mu = (Cmu0 + 0.108 Rt) / (1 + 0.308 Rt + 0.00837 Rt^2) has its pole at
    // Rt = -3.5987, c_mu' = Cmu0 / (1 + 0.277 Rt) at -3.6101; the smoothed Rt
    // tends to Rt_min, so Rt_min must lie above the first (ERF's -3.6 bound,
    // extern_erf/ERF_RANSClosure.H, lies between the two).
    bad(opt.Rt_min, "Rt_min", "finite, < turb.Rt_crit and > -3.598 (c_mu has its pole at -3.5987)",
        [&] { return !std::isnan(opt.Rt_crit) && opt.Rt_min < opt.Rt_crit && opt.Rt_min > amrex::Real(-3.598); });
    bad(opt.max_geom_lscale, "max_geom_lscale", "finite and > 0 (m)", [&] { return opt.max_geom_lscale > 0; });
    bad(opt.tke_floor, "tke_floor", "0 (machine epsilon) or >= machine epsilon (m^2/s^2)",
        [&] { return opt.tke_floor == 0 || opt.tke_floor >= std::numeric_limits<amrex::Real>::epsilon(); });
    bad(opt.sigma_k, "sigma_k", "finite and > 0", [&] { return opt.sigma_k > 0; });
    bad(opt.nu_molecular, "nu_molecular", "finite and >= 0 (m^2/s)", [&] { return opt.nu_molecular >= 0; });
    bad(opt.alpha_molecular, "alpha_molecular", "finite and >= 0 (m^2/s)", [&] { return opt.alpha_molecular >= 0; });
    bad(opt.kappa, "kappa", "finite and > 0", [&] { return opt.kappa > 0; });
    bad(opt.nut_relax, "nut_relax", "finite, > 0 and <= 1", [&] { return opt.nut_relax > 0 && opt.nut_relax <= 1; });
    bad(opt.nut_relax_end, "nut_relax_end", "0 (off) or finite, > 0 and < 1",
        [&] { return opt.nut_relax_end == 0 || (opt.nut_relax_end > 0 && opt.nut_relax_end < 1); });
    // isnan first: the ordered comparison traps on NaN (bad() above reports it).
    if (!std::isnan(opt.nut_relax_end) && !std::isnan(opt.nut_relax) && opt.nut_relax_end > 0 && !(opt.nut_relax < 1)) {
        err.emplace_back("turb.nut_relax_end = " + short_value(opt.nut_relax_end)
                         + " has no effect with turb.nut_relax = " + short_value(opt.nut_relax)
                         + " (it needs turb.nut_relax < 1: nu_t is not relaxed)");
    }
    bad(opt.ri_gate, "ri_gate", "0 (off) or finite, >= 1e-6 and <= 1",
        [&] { return opt.ri_gate == 0 || (opt.ri_gate >= amrex::Real(1e-6) && opt.ri_gate <= 1); });
    if (opt.kind == ClosureKind::none) {
        // isnan first: the ordered comparison traps on NaN (bad() above reports the NaN).
        if (!std::isnan(opt.nu_molecular) && !(opt.nu_molecular > 0)) {
            err.emplace_back("turb.nu_molecular = " + short_value(opt.nu_molecular)
                             + ": must be > 0 with turb.closure = none (a laminar run has no other viscosity)");
        }
        for (const auto& key : opt.given) {
            if (!laminar_key(key)) {
                err.emplace_back("turb." + key + " has no effect with turb.closure = none (it belongs to the k-L closure)");
            }
        }
    }
    bad(opt.realizability, "realizability", "0 (off) or finite, >= 0.01 and <= 10",
        [&] { return opt.realizability == 0 || (opt.realizability >= amrex::Real(0.01) && opt.realizability <= 10); });
    check_cap_ramp(opt, err);
    bad(opt.long_tail_length, "long_tail_length", "0 (off) or finite and > 0 (m)", [&] { return opt.long_tail_length >= 0; });
    bad(opt.long_tail_ri_onset, "long_tail_ri_onset", "0 (no ramp) or in [1e-6, 1]",
        [&] { return opt.long_tail_ri_onset == 0
                     || (opt.long_tail_ri_onset >= amrex::Real(1e-6) && opt.long_tail_ri_onset <= 1); });
    // isnan first: the ordered comparison traps on NaN (bad() above reports the NaN).
    if (!std::isnan(opt.long_tail_length) && !(opt.long_tail_length > 0)
        && std::find(opt.given.begin(), opt.given.end(), "long_tail_ri_onset") != opt.given.end()) {
        err.emplace_back("turb.long_tail_ri_onset has no effect without turb.long_tail_length > 0");
    }
    // turb.convective (ConvectiveLength.H).
    const auto given = [&] (const char* key) { return std::find(opt.given.begin(), opt.given.end(), key) != opt.given.end(); };
    bad(opt.convective_fraction, "convective_fraction", "finite, > 0 and <= 1", [&] { return opt.convective_fraction > 0 && opt.convective_fraction <= 1; });
    // The lower bound is turb.Cmu0 where the number is used (zi_balance): a deck without the option is not held to it.
    if (opt.convective == ConvectiveMode::zi_balance) {
        bad(opt.convective_cmu, "convective_cmu", "finite, >= turb.Cmu0 and <= 2",
            [&] { return !std::isnan(opt.Cmu0) && opt.convective_cmu >= opt.Cmu0 && opt.convective_cmu <= 2; });
    } else {
        bad(opt.convective_cmu, "convective_cmu", "finite, > 0 and <= 2", [&] { return opt.convective_cmu > 0 && opt.convective_cmu <= 2; });
    }
    if (opt.convective != ConvectiveMode::none && opt.convective_zi_file.empty()) {
        err.emplace_back("turb.convective = " + opt.convective_name + " needs turb.convective_zi_file (the map of the layer's depth)");
    }
    if (opt.convective == ConvectiveMode::none && !opt.convective_zi_file.empty()) {
        err.emplace_back("turb.convective_zi_file has no effect with turb.convective = none");
    }
    if (opt.convective != ConvectiveMode::zi_fraction && given("convective_fraction")) {
        err.emplace_back("turb.convective_fraction has no effect unless turb.convective = zi_fraction");
    }
    bad(opt.convective_c1, "convective_c1", "0 (7 epsilon kappa) or finite, >= 0.05 and <= 1",
        [&] { return opt.convective_c1 == 0 || (opt.convective_c1 >= amrex::Real(0.05) && opt.convective_c1 <= 1); });
    if (opt.convective != ConvectiveMode::zi_balance && given("convective_c1")) {
        err.emplace_back("turb.convective_c1 has no effect unless turb.convective = zi_balance");
    }
    if (opt.convective != ConvectiveMode::zi_balance && given("convective_cmu")) {
        err.emplace_back("turb.convective_cmu has no effect unless turb.convective = zi_balance");
    }
    return err;
}

ClosureOptions read_closure_options ()
{
    ClosureOptions opt;
    amrex::ParmParse pp("turb");
    for (const char* key : kKeys) {
        if (pp.countname(key) > 1) { amrex::Abort(std::string("steer: turb.") + key + " is given more than once"); }
        if (pp.contains(key) && pp.countval(key) != 1) {
            amrex::Abort(std::string("steer: turb.") + key + " takes exactly one value");
        }
    }
    pp.query("Cmu0", opt.Cmu0);
    pp.query("Cb", opt.Cb);
    pp.query("Rt_crit", opt.Rt_crit);
    pp.query("Rt_min", opt.Rt_min);
    pp.query("max_geom_lscale", opt.max_geom_lscale);
    pp.query("tke_floor", opt.tke_floor);
    pp.query("sigma_k", opt.sigma_k);
    pp.query("nu_molecular", opt.nu_molecular);
    pp.query("alpha_molecular", opt.alpha_molecular);
    pp.query("kappa", opt.kappa);
    pp.query("nut_relax", opt.nut_relax);
    pp.query("nut_relax_end", opt.nut_relax_end);
    pp.query("ri_gate", opt.ri_gate);
    pp.query("realizability", opt.realizability);
    pp.query("realizability_low", opt.realizability_low);
    pp.query("realizability_ramp_start", opt.realizability_ramp_start);
    pp.query("realizability_ramp_end", opt.realizability_ramp_end);
    pp.query("long_tail_length", opt.long_tail_length);
    pp.query("long_tail_ri_onset", opt.long_tail_ri_onset);
    pp.query("convective", opt.convective_name);
    pp.query("convective_zi_file", opt.convective_zi_file);
    pp.query("convective_fraction", opt.convective_fraction);
    pp.query("convective_cmu", opt.convective_cmu);
    pp.query("convective_c1", opt.convective_c1);
    // With the map and no turb.convective the mode is zi_balance (the layer's production as well as its length).
    if (opt.convective_name == "zi_fraction") { opt.convective = ConvectiveMode::zi_fraction; }
    else if (opt.convective_name == "zi_balance" || (opt.convective_name.empty() && !opt.convective_zi_file.empty())) {
        opt.convective = ConvectiveMode::zi_balance;
    }
    else if (!opt.convective_name.empty() && opt.convective_name != "none") {
        amrex::Abort("steer: turb.convective = " + opt.convective_name + ": must be none, zi_fraction or zi_balance");
    }
    for (const char* key : kKeys) {
        if (pp.contains(key)) { opt.given.emplace_back(key); }
    }
    std::string kind = "kl";
    pp.query("closure", kind);
    if (kind == "kl") { opt.kind = ClosureKind::kl; }
    else if (kind == "none") { opt.kind = ClosureKind::none; }
    else { amrex::Abort("steer: turb.closure = " + kind + ": must be kl or none"); }
    int frozen = opt.frozen_switch ? 1 : 0;
    pp.query("frozen_switch", frozen);
    if (frozen != 0 && frozen != 1) { amrex::Abort("steer: turb.frozen_switch must be 0 or 1"); }
    opt.frozen_switch = (frozen == 1);
    std::string fm = "arithmetic", wd = "terrain_height";
    pp.query("face_mean", fm);
    pp.query("wall_distance", wd);
    if (fm == "arithmetic") { opt.face_mean = FaceMean::arithmetic; }
    else if (fm == "logarithmic") { opt.face_mean = FaceMean::logarithmic; }
    else { amrex::Abort("steer: turb.face_mean = " + fm + ": must be arithmetic or logarithmic"); }
    if (wd == "terrain_height") { opt.wall_distance = WallDistanceKind::terrain_height; }
    else if (wd == "tucker") { opt.wall_distance = WallDistanceKind::tucker; }
    else { amrex::Abort("steer: turb.wall_distance = " + wd + ": must be terrain_height or tucker"); }
    std::string ss = "central";
    pp.query("shear_stencil", ss);
    if (ss == "central") { opt.shear_stencil = ShearStencil::central; }
    else if (ss == "log_law") { opt.shear_stencil = ShearStencil::log_law; }
    else { amrex::Abort("steer: turb.shear_stencil = " + ss + ": must be central or log_law"); }
    return checked(opt);
}

ClosureConstants closure_constants (const ClosureOptions& opt)
{
    ClosureConstants c;
    c.kappa = opt.kappa;
    c.Cmu0 = opt.Cmu0;
    c.Cmu0_pow3 = opt.Cmu0 * opt.Cmu0 * opt.Cmu0;
    c.inv_Cb_sq = amrex::Real(1) / (opt.Cb * opt.Cb);
    c.Rt_crit = opt.Rt_crit;
    c.Rt_min = opt.Rt_min;
    c.l_g_max = opt.max_geom_lscale;
    // ERF: the floor is erf.tke_floor if set, otherwise machine epsilon.
    c.tke_floor = amrex::max(opt.tke_floor, std::numeric_limits<amrex::Real>::epsilon());
    c.n2_eps = std::numeric_limits<amrex::Real>::epsilon();
    return c;
}

void ClosureFields::define (const amrex::BoxArray& ba, const amrex::DistributionMapping& dm)
{
    for (auto* mf : {&nu, &gamma_theta, &gamma_tke, &nut}) { mf->define(ba, dm, 1, 1); }
    for (auto* mf : {&length, &Rt, &Ps, &Pb, &eps, &dSdk, &dSdk_exact, &dnutdk, &cap_ratio}) { mf->define(ba, dm, 1, 0); }
    // The canopy terms are defined on their first evaluation (CanopyTke.cpp), on this layout.
    Pc.clear();
    Dc.clear();
    canopy = false;
}

void height_above_ground (const amrex::MultiFab& z_nd, amrex::MultiFab& dist)
{
    const amrex::BoxArray cba = amrex::convert(z_nd.boxArray(), amrex::IntVect::TheZeroVector());
    if (dist.empty()) { dist.define(cba, z_nd.DistributionMap(), 1, 1); }
    if (dist.boxArray() != cba || dist.DistributionMap() != z_nd.DistributionMap() || dist.nGrow() < 1) {
        amrex::Abort("steer: height_above_ground: dist must be cell-centred on the nodes' layout with one ghost cell");
    }
    // Every box spans the column (State.cpp's layout): the ground is each
    // box's first layer and the vertical ghosts are outside the domain.
    const amrex::Box dom = cba.minimalBox();
    for (int n = 0; n < cba.size(); ++n) {
        if (cba[n].smallEnd(2) != dom.smallEnd(2) || cba[n].bigEnd(2) != dom.bigEnd(2)) {
            amrex::Abort("steer: height_above_ground: every box must span the whole z column");
        }
    }
    for (amrex::MFIter mfi(dist, false); mfi.isValid(); ++mfi) {
        const amrex::Box bx = lateral_grown(mfi.validbox());
        const int klo = mfi.validbox().smallEnd(2);   // the ground layer (boxes span the column)
        const auto d = dist.array(mfi);
        const auto z = z_nd.const_array(mfi);
        // The ground: the mesh's lowest nodes, or the immersed ground's component (State.H).
        const int gc = z_nd.nComp() - 1;
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            amrex::Real zc = 0, zg = 0;
            for (int a = 0; a < 2; ++a) {
                for (int b = 0; b < 2; ++b) {
                    zg += z(i + a, j + b, klo, gc);
                    zc += z(i + a, j + b, k) + z(i + a, j + b, k + 1);
                }
            }
            d(i, j, k) = amrex::Real(0.125) * zc - amrex::Real(0.25) * zg;
        });
    }
    copy_vertical_ghosts(dist);
}

void stratification_and_strain (const State& q, const BuoyancyOptions& buoyancy, const amrex::Geometry& geom,
                                amrex::MultiFab& N2, amrex::MultiFab& S2)
{
    using namespace stencil;
    const auto dxinv = geom.InvCellSizeArray();
    const amrex::Real g_over_theta0 = buoyancy.gravity / buoyancy.theta0;
    if (N2.empty()) { N2.define(q.p.boxArray(), q.p.DistributionMap(), 1, 1); }
    if (S2.empty()) { S2.define(q.p.boxArray(), q.p.DistributionMap(), 1, 1); }
    for (amrex::MFIter mfi(N2, false); mfi.isValid(); ++mfi) {
        const amrex::Box bx = lateral_grown(mfi.validbox());
        const auto n2 = N2.array(mfi);
        const auto s2 = S2.array(mfi);
        const auto th = q.theta.const_array(mfi);
        const auto u = q.u.const_array(mfi);
        const auto v = q.v.const_array(mfi);
        const auto w = q.w.const_array(mfi);
        const auto z = q.z_phys_nd.const_array(mfi);
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const Metric m = metric_at<CC>(z, i, j, k, dxinv);
            const auto gt = grad_at<CC, CC>(th, i, j, k, m, dxinv);
            n2(i, j, k) = g_over_theta0 * gt[2];
            const auto gu = grad_at<XF, CC>(u, i, j, k, m, dxinv);
            const auto gv = grad_at<YF, CC>(v, i, j, k, m, dxinv);
            const auto gw = grad_at<ZF, CC>(w, i, j, k, m, dxinv);
            // 2 S_ij S_ij = 1/2 sum_ij (d_j u_i + d_i u_j)^2
            const amrex::Real G[3][3] = {{gu[0], gu[1], gu[2]}, {gv[0], gv[1], gv[2]}, {gw[0], gw[1], gw[2]}};
            amrex::Real s = 0;
            for (int a = 0; a < 3; ++a) {
                for (int b = 0; b < 3; ++b) {
                    const amrex::Real e = G[a][b] + G[b][a];
                    s += e * e;
                }
            }
            s2(i, j, k) = amrex::Real(0.5) * s;
        });
    }
    copy_vertical_ghosts(N2);
    copy_vertical_ghosts(S2);
}

void gate_stratification (amrex::MultiFab& N2, const amrex::MultiFab& S2, amrex::Real ri0)
{
    if (std::isnan(ri0) || !(ri0 > 0 && std::isfinite(ri0))) {
        amrex::Abort("steer: gate_stratification: ri0 = " + std::to_string(ri0) + " must be finite and > 0");
    }
    const amrex::Real r2 = ri0 * ri0;
    // N2^2 / (N2^2 + r2 S2^2) with a denominator floor: 0/tiny = 0 where both vanish.
    const amrex::Real tiny = std::numeric_limits<amrex::Real>::min();
    for (amrex::MFIter mfi(N2, false); mfi.isValid(); ++mfi) {
        const auto n2 = N2.array(mfi);
        const auto s2 = S2.const_array(mfi);
        amrex::ParallelFor(mfi.fabbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const amrex::Real a = n2(i, j, k) * n2(i, j, k), b = s2(i, j, k) * s2(i, j, k);
            n2(i, j, k) *= a / (a + r2 * b + tiny);
        });
    }
}

Closure::Closure (const ClosureOptions& opt) : m_opt(checked(opt)), m_c(closure_constants(m_opt)) {}

void Closure::stratification (const State& q, const BuoyancyOptions& buoyancy, const amrex::Geometry& geom,
                              amrex::MultiFab& N2, amrex::MultiFab& S2) const
{
    stratification_and_strain(q, buoyancy, geom, N2, S2);
    if (m_strain_fix != nullptr) { m_strain_fix->apply(q, geom, S2); }
    if (m_opt.ri_gate > 0) { gate_stratification(N2, S2, m_opt.ri_gate); }
}

void Closure::check_wall_distance (const amrex::MultiFab& dist_in, const Roughness& rough) const
{
    const char* op = "Closure::check_wall_distance";
    amrex::Real z0 = 0;
    const amrex::MultiFab& dist = length_distance(op, dist_in, rough, m_dz, m_dz_of, z0);
    require_length_distance(op, dist, z0);
}

namespace {

//! The arrays of Closure::evaluate's kernel on one box.
struct EvalArrays
{
    amrex::Box vb;   //!< the valid box (the diagnostics are written there only)
    amrex::Array4<amrex::Real const> kk, n2, n2r, s2, d, cp, prev, fa, lm;
    amrex::Array4<int const> dc;
    amrex::Array4<amrex::Real> cr, nu, gth, gk, nut, Lf, Rtf, Psf, Pbf, epsf, dsf, dse, dnf;
};

//! Its scalars.
struct EvalParams
{
    ClosureConstants c;
    amrex::Real z0{0}, alpha{0}, nu_mol{0}, alpha_mol{0}, inv_sigma{1}, w{1}, lt_length{0}, lt_onset{0};
    amrex::Real ramp_drop{0}, ramp_x1{0}, ramp_inv_dx{0};
};

//! The closure at one cell. LongTail (turb.long_tail_length > 0): nu_t and nu_t' raised to the
//! long-tail K_m and K_h (LongTail.H) after the cap and before the relaxation; each value of
//! LongTail is its own kernel, and LongTail = false is the k-L closure's arithmetic unchanged. Ramp
//! (turb.realizability_low > 0): the cap's constant falls with the uncapped P / eps (CapRamp.H), a kernel
//! of its own in the same way.
template <bool LongTail, bool Ramp>
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
void evaluate_point (int i, int j, int k, const EvalArrays& a, const EvalParams& pm) noexcept
{
    const ClosureConstants& c = pm.c;
    const amrex::Real w = pm.w;
    const amrex::Real cap_none = std::numeric_limits<amrex::Real>::max();
    const amrex::Real l_g = closure::geom_length(c.kappa * (a.d(i, j, k) + pm.z0), a.lm(i, j, k));
    const Switches s = decode(a.dc(i, j, k));
    // The canopy's length alpha / f where the decision capped it, with the divisor of ERF's
    // limited_length (never zero; the value is used only where the decision capped the cell).
    const amrex::Real L_cap = pm.alpha / (amrex::max(a.fa(i, j, k), amrex::Real(0)) + std::numeric_limits<amrex::Real>::min());
    const auto p = closure::closure_point<amrex::Real>(a.kk(i, j, k), a.n2(i, j, k), a.s2(i, j, k), l_g, c, s, L_cap);
    const amrex::Real ratio_kl = p.cmu_prime / p.cmu;   // 1/Pr_t(Rt)
    // The cap acts on the new nu_t before the relaxation, so turb.nut_relax < 1 also damps
    // its changes between iterations; with w = 1 this is min(nu_t, cap).
    // With Ramp the cap's constant is C_r(x), x = P / eps of the uncapped closure (eps > 0: k is floored). A lifted
    // cap (the largest Real) stays lifted.
    amrex::Real cap = a.cp(i, j, k);
    cap_ramp::Factor rf{1, 0};
    if (Ramp && cap < cap_none) {
        rf = cap_ramp::factor(p.Ps / p.eps, pm.ramp_drop, pm.ramp_x1, pm.ramp_inv_dx);
        cap *= rf.f;
    }
    const amrex::Real nut_c = amrex::min(p.nut, cap);
    // The long-tail floor (N^2 as the theta equation sees it, not gated; z = d + z0, the distance of l_g,
    // with z0 the map's where there is one: then d holds d + z0 and pm.z0 = 0).
    long_tail::Raised lt{nut_c, ratio_kl, false, false};
    if (LongTail) {
        lt = long_tail::raise(nut_c, ratio_kl, long_tail::diffusivities(pm.lt_length, c.kappa, a.d(i, j, k) + pm.z0,
                                                                         a.n2r(i, j, k), a.s2(i, j, k), pm.lt_onset));
    }
    const amrex::Real ratio = LongTail ? lt.ratio : ratio_kl;
    const amrex::Real nt = w * (LongTail ? lt.nut : nut_c) + (1 - w) * a.prev(i, j, k);
    a.nut(i, j, k) = nt;
    a.nu(i, j, k) = pm.nu_mol + nt;
    a.gth(i, j, k) = pm.alpha_mol + ratio * nt;
    a.gk(i, j, k) = pm.nu_mol + nt * pm.inv_sigma;
    if (a.vb.contains(amrex::IntVect(i, j, k))) {
        a.cr(i, j, k) = (cap < cap_none) ? p.nut / cap : amrex::Real(0);
        // The sources with the relaxed nu_t: P_s = nu_t S^2, P_b = -nu_t' N^2
        // (N^2 not gated: the sink of the heat flux nu_t' dtheta/dz).
        const amrex::Real Ps = nt * a.s2(i, j, k), Pb = -ratio * nt * a.n2r(i, j, k);
        a.Lf(i, j, k) = p.L;
        a.Rtf(i, j, k) = p.Rt;
        a.Psf(i, j, k) = Ps;
        a.Pbf(i, j, k) = Pb;
        a.epsf(i, j, k) = p.eps;
        closure::Point<amrex::Real> pr = p;   // the relaxed sources for the diagonal
        pr.Ps = Ps;
        pr.Pb = Pb;
        a.dsf(i, j, k) = closure::patankar_diagonal(pr);
        // The exact derivative on dual numbers: nu_t relaxed by w, eps as is.
        const auto pd = closure::closure_point<Dual>(Dual{a.kk(i, j, k), 1}, a.n2(i, j, k), a.s2(i, j, k), l_g, c, s, L_cap);
        // d min(nu_t, cap)/dk: where the cap holds, cap = C_r max(k, floor)/S gives cap/k (0 at the floor).
        // Only there: a lifted cap is the largest Real, and cap/k would overflow.
        amrex::Real dnut_c = pd.nut.d;
        if (p.nut > cap) {
            dnut_c = (a.kk(i, j, k) > c.tke_floor) ? cap / a.kk(i, j, k) : amrex::Real(0);
            // With Ramp the constant depends on k through x: + (C_r k / S) f'(x) dx/dk (dx/dk = 0 at the floor).
            if (Ramp && rf.dfdx < 0) { dnut_c += a.cp(i, j, k) * rf.dfdx * (pd.Ps / pd.eps).d; }
        }
        // P_b = -(cmu'/cmu) nu_t N^2: the ratio depends on k through Rt (stratified), so both
        // factors are differentiated.
        const Dual rd = pd.cmu_prime / pd.cmu;
        if (LongTail) {
            // K_m and K_h do not depend on k: where K_m sets nu_t its derivative is 0, and where K_h
            // sets nu_t' the ratio is K_h / nu_t. g = nu_t' before the relaxation, ratio = g / nu_t.
            const amrex::Real dnut_new = lt.km ? amrex::Real(0) : dnut_c;
            const amrex::Real dg = lt.kh ? amrex::Real(0) : (rd.d * nut_c + ratio_kl * dnut_c);
            const amrex::Real g = lt.ratio * lt.nut;
            // Where neither K sets a value, the k-L closure's derivative (rd.d), bit for bit.
            const amrex::Real dratio = (lt.km || lt.kh)
                ? (dg * lt.nut - g * dnut_new) / amrex::max(lt.nut * lt.nut, std::numeric_limits<amrex::Real>::min())
                : rd.d;
            const amrex::Real dnut = w * dnut_new;
            a.dnf(i, j, k) = dnut;
            a.dse(i, j, k) = dnut * a.s2(i, j, k) - (dratio * nt + ratio * dnut) * a.n2r(i, j, k) - pd.eps.d;
        } else {
            const amrex::Real dnut = w * dnut_c;
            a.dnf(i, j, k) = dnut;
            a.dse(i, j, k) = dnut * a.s2(i, j, k) - (rd.d * nt + ratio * dnut) * a.n2r(i, j, k) - pd.eps.d;
        }
    }
}

} // namespace

void Closure::evaluate (const State& q, const amrex::MultiFab& dist_in, const Roughness& rough,
                        const BuoyancyOptions& buoyancy, const Mesh& mesh, const amrex::Geometry& geom,
                        ClosureFields& f, ClosureScratch* scratch) const
{
    const char* op = "Closure::evaluate";
    if (laminar()) {
        evaluate_laminar(q, f);
        return;
    }
    check_canopy_layout(op, q);
    check_operator_field(op, "tke", q.tke, Loc::cell, mesh, 2);
    check_operator_field(op, "theta", q.theta, Loc::cell, mesh, 2);
    check_operator_field(op, "dist", dist_in, Loc::cell, mesh, 1);
    amrex::Real z0 = 0;
    const amrex::MultiFab& dist = length_distance(op, dist_in, rough, m_dz, m_dz_of, z0);
    if (std::isnan(z0) || !(z0 >= 0 && std::isfinite(z0))) {
        amrex::Abort(std::string("steer: ") + op + ": z0 = " + std::to_string(z0) + " must be finite and >= 0");
    }
    for (const auto& e : check_buoyancy_options(buoyancy)) { amrex::Abort(std::string("steer: ") + op + ": " + e); }
#ifdef STEER_DEBUG_CHECKS
    // Checked once per level where the distance is made (check_wall_distance).
    require_length_distance(op, dist, z0);
#endif
    if (f.empty()) { f.define(q.p.boxArray(), q.p.DistributionMap()); }
    check_operator_field(op, "nu", f.nu, Loc::cell, mesh, 1);
    if (has_history()) { check_operator_field(op, "history", m_nut_prev, Loc::cell, mesh, 1); }
    if (frozen() && (m_switches.boxArray() != q.p.boxArray() || m_switches.DistributionMap() != q.p.DistributionMap()
                     || m_switches.nGrow() < 1)) {
        amrex::Abort(std::string("steer: ") + op + ": the frozen switches are not on this layout");
    }

    // N^2 as the theta equation sees it (P_b, the heat flux's buoyancy sink)
    // and, gated, as the length and Rt see it (the same field without the gate).
    ClosureScratch local;
    ClosureScratch& sc = (scratch != nullptr) ? *scratch : local;
    amrex::MultiFab& N2 = sc.N2;
    amrex::MultiFab& S2 = sc.S2;
    amrex::MultiFab& N2g = sc.N2g;
    if (!N2.empty() && (N2.boxArray() != q.p.boxArray() || N2.DistributionMap() != q.p.DistributionMap())) {
        amrex::Abort(std::string("steer: ") + op + ": the scratch fields are not on q's layout");
    }
    stratification_and_strain(q, buoyancy, geom, N2, S2);
    if (m_strain_fix != nullptr) { m_strain_fix->apply(q, geom, S2); }
    if (m_opt.ri_gate > 0) {
        if (N2g.empty()) { N2g.define(N2.boxArray(), N2.DistributionMap(), 1, N2.nGrow()); }
        amrex::MultiFab::Copy(N2g, N2, 0, 0, 1, N2.nGrow());
        gate_stratification(N2g, S2, m_opt.ri_gate);
    }
    const amrex::MultiFab& N2c = (m_opt.ri_gate > 0) ? N2g : N2;
    // The nu_t cap (ClosureWake.H): the largest Real without turb.realizability, so min(nu_t, cap) = nu_t.
    amrex::MultiFab& cap = sc.cap;
    nut_cap_field(q, S2, m_opt, m_c, cap, m_cap_weight);
    amrex::iMultiFab& dec = sc.dec;
    decide(q, N2c, dist, z0, dec);
    const ClosureConstants c = m_c;
    const amrex::MultiFab& fd = canopy_field(dist);
    const amrex::Real alpha = canopy_alpha();
    const amrex::Real nu_mol = m_opt.nu_molecular, alpha_mol = m_opt.alpha_molecular, inv_sigma = 1 / m_opt.sigma_k;
    const bool has = has_history();
    // turb.nut_relax_end: after end_relaxation() w = 1 and the history is not blended in.
    const bool blend = has && !m_relax_ended;
    const amrex::Real w = blend ? m_opt.nut_relax : amrex::Real(1);
    EvalParams pm;
    pm.c = c;
    pm.z0 = z0;
    pm.alpha = alpha;
    pm.nu_mol = nu_mol;
    pm.alpha_mol = alpha_mol;
    pm.inv_sigma = inv_sigma;
    pm.w = w;
    pm.lt_length = m_opt.long_tail_length;
    pm.lt_onset = m_opt.long_tail_ri_onset;
    const bool use_long_tail = (m_opt.long_tail_length > 0);
    const bool use_ramp = (m_opt.realizability > 0 && m_opt.realizability_low > 0);
    if (use_ramp) {
        pm.ramp_drop = 1 - m_opt.realizability_low / m_opt.realizability;
        pm.ramp_x1 = m_opt.realizability_ramp_start;
        pm.ramp_inv_dx = 1 / (m_opt.realizability_ramp_end - m_opt.realizability_ramp_start);
    }
    const amrex::MultiFab& lcap = length_cap(dist);
    for (amrex::MFIter mfi(f.nu, false); mfi.isValid(); ++mfi) {
        const amrex::Box bx = lateral_grown(mfi.validbox());
        EvalArrays a;
        a.vb = mfi.validbox();
        a.kk = q.tke.const_array(mfi);
        a.n2 = N2c.const_array(mfi);
        a.n2r = N2.const_array(mfi);
        a.s2 = S2.const_array(mfi);
        a.d = dist.const_array(mfi);
        a.lm = lcap.const_array(mfi);
        a.cp = cap.const_array(mfi);
        a.cr = f.cap_ratio.array(mfi);
        // A valid, finite array in every case: the history while it is blended
        // in, else k itself with the weight 1 - w = 0 (0 times a finite value
        // is 0 exactly; a fresh field could hold signalling NaNs). After
        // turb.nut_relax_end the history is not read, so the unrelaxed nu_t
        // does not depend on its ghost cells.
        a.prev = blend ? m_nut_prev.const_array(mfi) : q.tke.const_array(mfi);
        a.dc = dec.const_array(mfi);
        a.fa = fd.const_array(mfi);
        a.nu = f.nu.array(mfi);
        a.gth = f.gamma_theta.array(mfi);
        a.gk = f.gamma_tke.array(mfi);
        a.nut = f.nut.array(mfi);
        a.Lf = f.length.array(mfi);
        a.Rtf = f.Rt.array(mfi);
        a.Psf = f.Ps.array(mfi);
        a.Pbf = f.Pb.array(mfi);
        a.epsf = f.eps.array(mfi);
        a.dsf = f.dSdk.array(mfi);
        a.dse = f.dSdk_exact.array(mfi);
        a.dnf = f.dnutdk.array(mfi);
        // turb.long_tail_length (LongTail.H) and turb.realizability_low (CapRamp.H): their own kernels; without them
        // the kernel is the k-L closure alone.
        if (use_long_tail && use_ramp) {
            amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept { evaluate_point<true, true>(i, j, k, a, pm); });
        } else if (use_long_tail) {
            amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept { evaluate_point<true, false>(i, j, k, a, pm); });
        } else if (use_ramp) {
            amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept { evaluate_point<false, true>(i, j, k, a, pm); });
        } else {
            amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept { evaluate_point<false, false>(i, j, k, a, pm); });
        }
    }
    for (auto* mf : {&f.nu, &f.gamma_theta, &f.gamma_tke, &f.nut}) { copy_vertical_ghosts(*mf); }
    // turb.convective = zi_balance: the convective production of k (ConvectiveLength.H). It does not depend on k
    // and is positive, so the source's k derivative and the Patankar diagonal are unchanged.
    if (m_conv_prod != nullptr) { amrex::MultiFab::Add(f.Pb, *m_conv_prod, 0, 0, 1, 0); }
    // The canopy's wake production and short-circuit sink of k (CanopyTke.H), with the
    // sink on the Patankar and exact diagonals.
    f.canopy = (m_canopy_f != nullptr);
    if (f.canopy) { add_canopy_tke(q, *m_canopy_f, m_beta_p, m_beta_d, c.tke_floor, f); }
}

const amrex::MultiFab& Closure::length_cap (const amrex::MultiFab& dist) const
{
    if (m_lmax != nullptr) {
        if (m_lmax->boxArray() != dist.boxArray() || m_lmax->DistributionMap() != dist.DistributionMap() || m_lmax->nGrow() < 1
            || (m_conv_prod != nullptr && (m_conv_prod->boxArray() != dist.boxArray()
                                           || m_conv_prod->DistributionMap() != dist.DistributionMap()))) {
            amrex::Abort("steer: Closure: the fields of turb.convective (set_convective) are not on the wall distance's "
                         "layout, or the cap has no ghost cell");
        }
        return *m_lmax;
    }
    // Without turb.convective the cap is turb.max_geom_lscale in every cell: the kernels read one field either way.
    if (m_cap_uniform.empty() || m_cap_uniform.boxArray() != dist.boxArray()
        || m_cap_uniform.DistributionMap() != dist.DistributionMap()) {
        m_cap_uniform.clear();
        m_cap_uniform.define(dist.boxArray(), dist.DistributionMap(), 1, 1);
        m_cap_uniform.setVal(m_c.l_g_max);
    }
    return m_cap_uniform;
}

void Closure::evaluate_laminar (const State& q, ClosureFields& f) const
{
    if (m_canopy_f != nullptr) { amrex::Abort("steer: Closure::evaluate: a canopy needs turb.closure = kl"); }
    if (f.empty()) { f.define(q.p.boxArray(), q.p.DistributionMap()); }
    // Constant fields, ghost cells included: no kernel of the k-L closure runs.
    f.nu.setVal(m_opt.nu_molecular, 0, 1, f.nu.nGrow());
    f.gamma_theta.setVal(m_opt.alpha_molecular, 0, 1, f.gamma_theta.nGrow());
    f.gamma_tke.setVal(m_opt.nu_molecular, 0, 1, f.gamma_tke.nGrow());
    f.nut.setVal(0.0, 0, 1, f.nut.nGrow());
    for (auto* mf : {&f.length, &f.Rt, &f.Ps, &f.Pb, &f.eps, &f.dSdk, &f.dSdk_exact, &f.dnutdk, &f.cap_ratio}) { mf->setVal(0.0); }
    f.canopy = false;
}

void Closure::check_canopy_layout (const char* op, const State& q) const
{
    if (m_canopy_f != nullptr && (m_canopy_f->boxArray() != q.p.boxArray() || m_canopy_f->DistributionMap() != q.p.DistributionMap())) {
        amrex::Abort(std::string("steer: ") + op + ": the canopy's drag field is not on the state's cells");
    }
}

void Closure::set_canopy (const amrex::MultiFab* drag, amrex::Real beta_p, amrex::Real beta_d, amrex::Real alpha)
{
    if (drag != nullptr && (drag->nGrowVect()[0] < 1 || drag->nGrowVect()[1] < 1)) {
        amrex::Abort("steer: Closure::set_canopy: the drag field needs one ghost column in x and y");
    }
    m_canopy_f = drag;
    m_beta_p = beta_p;
    m_beta_d = beta_d;
    m_alpha = alpha;
}

void Closure::accept (const ClosureFields& f)
{
    if (f.empty()) { amrex::Abort("steer: Closure::accept: the fields are not defined"); }
    if (m_nut_prev.empty() || m_nut_prev.boxArray() != f.nut.boxArray() || m_nut_prev.DistributionMap() != f.nut.DistributionMap()) {
        m_nut_prev.clear();
        m_nut_prev.define(f.nut.boxArray(), f.nut.DistributionMap(), 1, 1);
    }
    amrex::MultiFab::Copy(m_nut_prev, f.nut, 0, 0, 1, 1);
}

void Closure::write_checkpoint (const std::string& dir) const
{
    if (!has_history()) { return; }
    amrex::VisMF::Write(m_nut_prev, dir + "/Level_0/closure_nut");
}

void Closure::read_checkpoint (const std::string& dir, const amrex::BoxArray& ba, const amrex::DistributionMapping& dm,
                               const amrex::Geometry& geom)
{
    const std::string name = dir + "/Level_0/closure_nut";
    // One decision for every rank (the file system may show the directory late).
    int present = amrex::ParallelDescriptor::IOProcessor() ? (amrex::FileExists(name + "_H") ? 1 : 0) : 0;
    amrex::ParallelDescriptor::Bcast(&present, 1, amrex::ParallelDescriptor::IOProcessorNumber());
    if (present == 0) {
        m_nut_prev.clear();
        return;
    }
    amrex::MultiFab src;
    amrex::VisMF::Read(src, name);   // defined on the checkpoint's own layout, ghosts included
    m_nut_prev.clear();
    m_nut_prev.define(ba, dm, 1, 1);
    // Valid cells and the ghost ring (VisMF wrote both): a ghost outside the
    // domain is the same value in every box that holds that index (all
    // computed from the state's filled ghosts), so copying ghosts from a
    // checkpoint on other boxes restores it exactly. Ghosts first, valid
    // data last, as the state's restart does.
    m_nut_prev.ParallelCopy(src, 0, 0, 1, amrex::IntVect(1), amrex::IntVect(1), geom.periodicity());
    m_nut_prev.ParallelCopy(src, 0, 0, 1, amrex::IntVect(0), amrex::IntVect(0), geom.periodicity());
}

void Closure::freeze_switches (const State& q, const amrex::MultiFab& dist_in, const Roughness& rough,
                               const BuoyancyOptions& buoyancy, const Mesh& mesh, const amrex::Geometry& geom,
                               FreezeScope scope)
{
    check_operator_field("Closure::freeze_switches", "dist", dist_in, Loc::cell, mesh, 1);
    check_canopy_layout("Closure::freeze_switches", q);
    amrex::Real z0 = 0;
    const amrex::MultiFab& dist = length_distance("Closure::freeze_switches", dist_in, rough, m_dz, m_dz_of, z0);
    amrex::MultiFab N2, S2;
    stratification(q, buoyancy, geom, N2, S2);
    m_scope = scope;
    m_switches.clear();
    m_switches.define(q.p.boxArray(), q.p.DistributionMap(), 1, 1);
    m_switches.setVal(0);
    live_decisions(q.tke, N2, dist, z0, m_c, canopy_field(dist), canopy_alpha(), m_switches, length_cap(dist));
}

void Closure::decide (const State& q, const amrex::MultiFab& N2, const amrex::MultiFab& dist, amrex::Real z0,
                      amrex::iMultiFab& out) const
{
    if (out.empty() || out.boxArray() != q.p.boxArray() || out.DistributionMap() != q.p.DistributionMap()
        || out.nComp() != 1 || out.nGrow() != 1) {
        out.clear();
        out.define(q.p.boxArray(), q.p.DistributionMap(), 1, 1);
    }
    out.setVal(0);
    if (!frozen()) {
        live_decisions(q.tke, N2, dist, z0, m_c, canopy_field(dist), canopy_alpha(), out, length_cap(dist));
    } else if (m_scope == FreezeScope::all) {
        amrex::iMultiFab::Copy(out, m_switches, 0, 0, 1, 1);
    } else {
        floor_held_decisions(q.tke, N2, dist, z0, m_c, canopy_field(dist), canopy_alpha(), m_switches, out, length_cap(dist));
    }
}

amrex::Long Closure::changed_switches (const State& q, const amrex::MultiFab& dist_in, const Roughness& rough,
                                       const BuoyancyOptions& buoyancy, const Mesh& mesh, const amrex::Geometry& geom) const
{
    const char* op = "Closure::changed_switches";
    if (!frozen()) { amrex::Abort(std::string("steer: ") + op + ": the switches are not frozen"); }
    check_canopy_layout(op, q);
    check_operator_field(op, "dist", dist_in, Loc::cell, mesh, 1);
    amrex::Real z0 = 0;
    const amrex::MultiFab& dist = length_distance(op, dist_in, rough, m_dz, m_dz_of, z0);
    if (m_switches.boxArray() != q.p.boxArray() || m_switches.DistributionMap() != q.p.DistributionMap()) {
        amrex::Abort(std::string("steer: ") + op + ": the frozen switches are not on this layout");
    }
    amrex::MultiFab N2, S2;
    stratification(q, buoyancy, geom, N2, S2);
    const ClosureConstants c = m_c;
    const amrex::MultiFab& fd = canopy_field(dist);
    const amrex::Real alpha = canopy_alpha();
    const int fm = scope_mask(m_scope);
    amrex::ReduceOps<amrex::ReduceOpSum> rop;
    amrex::ReduceData<amrex::Long> data(rop);
    const amrex::MultiFab& lcap = length_cap(dist);
    for (amrex::MFIter mfi(m_switches, false); mfi.isValid(); ++mfi) {
        const amrex::Box vb = mfi.validbox();
        const auto sw = m_switches.const_array(mfi);
        const auto kk = q.tke.const_array(mfi);
        const auto n2 = N2.const_array(mfi);
        const auto d = dist.const_array(mfi);
        const auto f = fd.const_array(mfi);
        const auto lm = lcap.const_array(mfi);
        rop.eval(vb, data, [=] AMREX_GPU_DEVICE (int i, int j, int k) -> amrex::GpuTuple<amrex::Long>
        {
            const amrex::Real l_g = closure::geom_length(c.kappa * (d(i, j, k) + z0), lm(i, j, k));
            const int now = encode(closure::switches_for(kk(i, j, k), n2(i, j, k), l_g, c, f(i, j, k), alpha));
            return {(now & fm) != (sw(i, j, k) & fm) ? amrex::Long(1) : amrex::Long(0)};
        });
    }
    amrex::Long n = amrex::get<0>(data.value(rop));
    amrex::ParallelDescriptor::ReduceLongSum(n);
    return n;
}

void Closure::restore_switches (const amrex::iMultiFab& src, FreezeScope scope, const amrex::BoxArray& ba,
                                const amrex::DistributionMapping& dm, const amrex::Geometry& geom)
{
    if (src.nComp() != 1 || src.nGrow() < 1 || amrex::convert(src.boxArray(), amrex::IntVect(0)).minimalBox() != geom.Domain()
        || !src.boxArray().ixType().cellCentered()) {
        amrex::Abort("steer: Closure::restore_switches: the switches must be one cell-centred component with one ghost "
                     "cell on this domain");
    }
    m_scope = scope;
    m_switches.clear();
    m_switches.define(ba, dm, 1, 1);
    // Ghosts first, valid data last (Closure::read_checkpoint).
    m_switches.ParallelCopy(src, 0, 0, 1, amrex::IntVect(1), amrex::IntVect(1), geom.periodicity());
    m_switches.ParallelCopy(src, 0, 0, 1, amrex::IntVect(0), amrex::IntVect(0), geom.periodicity());
}

} // namespace steer
