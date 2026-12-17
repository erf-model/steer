// Long-tail stable mixing (turb.long_tail_length, LongTail.H): the ECMWF functions against published
// values and their limits; the 3-D closure's fields against those closed forms where K_m and K_h set
// nu_t and nu_t', and bit for bit the closure's own where they do not; the exact k derivative against
// finite differences; the inputs; and the column, which applies the same floor.
#include "AblSetup.H"
#include "BoundaryConditions.H"
#include "Closure.H"
#include "ColumnGuess.H"
#include "InflowProfile.H"
#include "Initializer.H"
#include "LongTail.H"
#include "SurfaceLayer.H"
#include "TransportTestHelpers.H"

#include <AMReX_ParmParse.H>

#include <gtest/gtest.h>

#include <algorithm>
#include <cfenv>
#include <cmath>
#include <complex>
#include <fstream>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

using steer::ClosureOptions;
using steer::Loc;
using steer::PoissonFace;
using steer::ptest::PCase;
using steer::trtest::tol;
namespace lt = steer::long_tail;

// The ECMWF functions written out again (IFS documentation Cy48r1 Part IV, Eqs. 3.50, 3.52 and 3.53; b = 5, d = 1).
void ecmwf (double lambda, double kappa, double z, double N2, double S2, double& Km, double& Kh)
{
    const double Ri = N2 / S2;
    const double l = 1.0 / (1.0 / (kappa * z) + 1.0 / lambda);
    const double fm = 1.0 / (1.0 + 10.0 * Ri / std::sqrt(1.0 + Ri));
    const double fh = 1.0 / (1.0 + 10.0 * Ri * std::sqrt(1.0 + Ri));
    Km = l * l * std::sqrt(S2) * fm;
    Kh = l * l * std::sqrt(S2) * fh;
}

PCase flat_mesh ()
{
    steer::ptest::Manufactured ms;
    ms.Lx = 1000;
    ms.Ly = 800;
    ms.H0 = 0;
    PCase c = steer::ptest::make_case(8, 8, 8, PoissonFace::periodic, PoissonFace::periodic, ms, 0, false);
    steer::trtest::smooth_vertical_ghost_nodes(c);
    return c;
}

// u = a z, v = w = 0, theta = 300 + gamma z, k uniform: N^2 = g gamma / theta0 and S^2 = a^2 in every cell.
void fill (steer::State& q, const PCase& c, double a, double gamma, double k)
{
    q.define(c.ba, c.dm);
    amrex::MultiFab::Copy(q.z_phys_nd, c.z, 0, 0, 1, c.z.nGrow());
    steer::trtest::fill_loc(q.u, Loc::xface, c, [&] (double, double, double z) { return a * z; });
    q.v.setVal(0.0);
    q.w.setVal(0.0);
    q.p.setVal(0.0);
    steer::trtest::fill_loc(q.theta, Loc::cell, c, [&] (double, double, double z) { return 300 + gamma * z; });
    q.tke.setVal(static_cast<amrex::Real>(k));
}

amrex::FArrayBox host_copy (const amrex::MultiFab& mf, const amrex::MFIter& mfi)
{
    amrex::FArrayBox f(mf[mfi].box(), mf.nComp(), amrex::The_Pinned_Arena());
    f.copy<amrex::RunOn::Device>(mf[mfi], mf[mfi].box());
    amrex::Gpu::streamSynchronize();
    return f;
}

steer::ClosureFields evaluate (const ClosureOptions& opt, const PCase& c, double a, double gamma, double k, amrex::MultiFab& dist)
{
    steer::State q;
    fill(q, c, a, gamma, k);
    steer::height_above_ground(q.z_phys_nd, dist);
    const steer::Closure closure(opt);
    steer::ClosureFields f;
    closure.evaluate(q, dist, amrex::Real(0.1), steer::BuoyancyOptions{}, c.mesh, c.geom, f);
    return f;
}

bool mentions (const std::vector<std::string>& err, const std::string& what)
{
    for (const auto& e : err) { if (e.find(what) != std::string::npos) { return true; } }
    return false;
}

} // namespace

// Ri = 0.25, lambda = 30 m, z = 500 m, S = 0.02 1/s: l = 26.1702 m, f_m = 1/(1 + 2.5/sqrt(1.25)) = 0.309017,
// f_h = 1/(1 + 2.5 sqrt(1.25)) = 0.263519 (the values of kynema-sgf's KLAxellLongTail unit test); l tends to
// kappa z near the wall and to lambda far from it; f_m ~ Ri^(-1/2), f_h ~ Ri^(-3/2); K_h <= K_m; zero when off,
// unstable, without shear or at the wall.
TEST(LongTail, PublishedValues)
{
    const auto K = lt::diffusivities(30, amrex::Real(0.41), 500, amrex::Real(1e-4), amrex::Real(4e-4), 0);
    EXPECT_NEAR(static_cast<double>(K.Km), 4.232791405974268, tol(1e-12, 1e-6) * 4.23);
    EXPECT_NEAR(static_cast<double>(K.Kh), 3.6093001410566976, tol(1e-12, 1e-6) * 3.61);
    double Km = 0, Kh = 0;
    for (const double z : {0.5, 3.0, 40.0, 500.0, 1e5}) {
        for (const double Ri : {1e-6, 0.01, 0.25, 1.0, 30.0}) {
            ecmwf(30, 0.41, z, Ri * 4e-4, 4e-4, Km, Kh);
            const auto k = lt::diffusivities(30, amrex::Real(0.41), static_cast<amrex::Real>(z), static_cast<amrex::Real>(Ri * 4e-4),
                                             amrex::Real(4e-4), 0);
            EXPECT_NEAR(static_cast<double>(k.Km), Km, tol(1e-13, 1e-6) * Km) << z << " " << Ri;
            EXPECT_NEAR(static_cast<double>(k.Kh), Kh, tol(1e-13, 1e-6) * Kh) << z << " " << Ri;
            EXPECT_LE(k.Kh, k.Km);
        }
    }
    // the length: kappa z at the wall, lambda far above it
    const double l500 = 1.0 / (1.0 / (0.41 * 500) + 1.0 / 30);
    const auto near = lt::diffusivities(30, amrex::Real(0.41), amrex::Real(1e-3), amrex::Real(1e-4), amrex::Real(4e-4), 0);
    // l = kappa z / (1 + kappa z / lambda): kappa z to 1.4e-5 at 1 mm, so K_m to 2.7e-5
    EXPECT_NEAR(static_cast<double>(near.Km / K.Km), std::pow(0.41e-3 / l500, 2), 1e-4 * std::pow(0.41e-3 / l500, 2));
    const auto far = lt::diffusivities(30, amrex::Real(0.41), amrex::Real(1e7), amrex::Real(1e-4), amrex::Real(4e-4), 0);
    EXPECT_NEAR(static_cast<double>(far.Km / K.Km), std::pow(30 / l500, 2), 1e-4);
    // the tails: Ri 400 -> 1600 halves f_m and divides f_h by 8
    const auto a = lt::diffusivities(30, amrex::Real(0.41), 500, amrex::Real(0.16), amrex::Real(4e-4), 0);
    const auto b = lt::diffusivities(30, amrex::Real(0.41), 500, amrex::Real(0.64), amrex::Real(4e-4), 0);
    EXPECT_NEAR(static_cast<double>(b.Km / a.Km), 0.5, 2e-3);
    EXPECT_NEAR(static_cast<double>(b.Kh / a.Kh), 0.125, 2e-3);
    // a vanishing shear: N2 / S2 overflows, and the bound on Ri keeps inf / inf (an invalid operation) out
    std::feclearexcept(FE_ALL_EXCEPT);
    const auto tiny = lt::diffusivities(30, amrex::Real(0.41), 500, amrex::Real(1e-4), std::numeric_limits<amrex::Real>::denorm_min(), 0);
    EXPECT_EQ(std::fetestexcept(FE_INVALID | FE_DIVBYZERO), 0);
    EXPECT_TRUE(std::isfinite(tiny.Km) && std::isfinite(tiny.Kh));
    EXPECT_GE(tiny.Km, 0);
    std::feclearexcept(FE_ALL_EXCEPT);
    for (const auto& k : {lt::diffusivities(0, amrex::Real(0.41), 500, amrex::Real(1e-4), amrex::Real(4e-4), 0),
                          lt::diffusivities(30, amrex::Real(0.41), 500, amrex::Real(-1e-4), amrex::Real(4e-4), 0),
                          lt::diffusivities(30, amrex::Real(0.41), 500, amrex::Real(1e-4), 0, 0),
                          lt::diffusivities(30, amrex::Real(0.41), 0, amrex::Real(1e-4), amrex::Real(4e-4), 0)}) {
        EXPECT_EQ(k.Km, 0);
        EXPECT_EQ(k.Kh, 0);
    }
}

// raise(): the closure's pair where it is larger (bit for bit), K_m and K_h where they are larger, and the
// ratio nu_t' / nu_t of whichever values were taken.
TEST(LongTail, RaiseTakesTheLargerOfEach)
{
    const amrex::Real nut = amrex::Real(2.5), ratio = amrex::Real(0.7);
    const auto keep = lt::raise(nut, ratio, lt::Diffusivities{amrex::Real(1), amrex::Real(0.5)});
    EXPECT_FALSE(keep.km || keep.kh);
    EXPECT_EQ(keep.nut, nut);
    EXPECT_EQ(keep.ratio, ratio);
    const auto both = lt::raise(nut, ratio, lt::Diffusivities{amrex::Real(4), amrex::Real(3)});
    EXPECT_TRUE(both.km && both.kh);
    EXPECT_EQ(both.nut, amrex::Real(4));
    EXPECT_NEAR(static_cast<double>(both.ratio * both.nut), 3.0, tol(1e-15, 1e-6));
    // K_h above nu_t' = 1.75 but K_m below nu_t: nu_t kept, nu_t' = K_h
    const auto heat = lt::raise(nut, ratio, lt::Diffusivities{amrex::Real(2), amrex::Real(1.9)});
    EXPECT_FALSE(heat.km);
    EXPECT_TRUE(heat.kh);
    EXPECT_EQ(heat.nut, nut);
    EXPECT_NEAR(static_cast<double>(heat.ratio * heat.nut), 1.9, tol(1e-15, 1e-6));
    // K_m above nu_t, K_h below nu_t': nu_t = K_m and nu_t' kept
    const auto mom = lt::raise(nut, ratio, lt::Diffusivities{amrex::Real(3), amrex::Real(1)});
    EXPECT_TRUE(mom.km);
    EXPECT_FALSE(mom.kh);
    EXPECT_NEAR(static_cast<double>(mom.ratio * mom.nut), 1.75, tol(1e-15, 1e-6));
    // Below both K the pair is the closure's bit for bit at any value ((ratio nu_t) / nu_t is not ratio in general).
    std::mt19937 gen(7);
    std::uniform_real_distribution<double> u(-6, 2);
    int differ = 0;
    for (int n = 0; n < 20000; ++n) {
        const auto x = static_cast<amrex::Real>(std::pow(10.0, u(gen))), rr = static_cast<amrex::Real>(std::pow(10.0, u(gen) / 8));
        const auto r = lt::raise(x, rr, lt::Diffusivities{amrex::Real(0.5) * x, amrex::Real(0.5) * rr * x});
        if (r.nut != x || r.ratio != rr) { ++differ; }
    }
    EXPECT_EQ(differ, 0);
}

// The 3-D closure on a flat periodic mesh, u = a z, theta = 300 + gamma z (stable): with k at a small value the
// k-L closure's nu_t is far below K_m, so nu_t = K_m(d, N^2, a^2), gamma_theta - alpha = K_h, P_s = K_m a^2,
// P_b = -K_h N^2 and d nu_t / dk = 0 in every cell; with a large k the closure's own values are larger and every
// field equals the run without the long tail bit for bit, as it does in an unstable layer.
TEST(LongTail, FieldsMatchClosedForms)
{
    const PCase c = flat_mesh();
    const double a = 0.02, gamma = 0.004, lambda = 40;
    ClosureOptions off;
    off.alpha_molecular = amrex::Real(2e-5);
    off.max_geom_lscale = 30;
    ClosureOptions on = off;
    on.long_tail_length = static_cast<amrex::Real>(lambda);
    const steer::BuoyancyOptions buoy;
    const double kappa = static_cast<double>(off.kappa);
    const auto prev_fpe = amrex::disableFPExcept(amrex::FPExcept::invalid);
    // Ri = 0.33 (above the default turb.long_tail_ri_onset = 0.01) and Ri = 0.0033 (on the ramp: K times Ri / 0.01).
    // The second takes ten times the shear rather than gamma / 100: theta = 300 + gamma z would then change by
    // 1e-3 K across the first half cell, and the difference would lose 5e-11 (double) or 2 % (single) of N^2.
    for (const double sh : {a, 10 * a}) {
        const double N2 = static_cast<double>(buoy.gravity / buoy.theta0) * gamma;
        const double ramp = std::min(1.0, N2 / (sh * sh) / static_cast<double>(on.long_tail_ri_onset));
        amrex::MultiFab dist;
        const auto f = evaluate(on, c, sh, gamma, 1e-6, dist);
        const auto foff = evaluate(off, c, sh, gamma, 1e-6, dist);
        int cells = 0, bad = 0;
        for (amrex::MFIter mfi(f.nu, false); mfi.isValid(); ++mfi) {
            const auto nt = host_copy(f.nut, mfi), gt = host_copy(f.gamma_theta, mfi), Ps = host_copy(f.Ps, mfi),
                       Pb = host_copy(f.Pb, mfi), dn = host_copy(f.dnutdk, mfi), dh = host_copy(dist, mfi), nto = host_copy(foff.nut, mfi);
            amrex::LoopOnCpu(mfi.validbox(), [&] (int i, int j, int k) {
                const amrex::IntVect iv(i, j, k);
                double Km = 0, Kh = 0;
                // z = d + z0, the distance of the closure's geometric length (z0 = 0.1 m in evaluate())
                ecmwf(lambda, kappa, static_cast<double>(dh(iv)) + 0.1, N2, sh * sh, Km, Kh);
                Km *= ramp;
                Kh *= ramp;
                const double tm = tol(1e-12, 1e-5), th = tol(1e-11, 1e-5);
                // counted, not EXPECTed per cell: an EXPECT on another rank would not fail the test
                const bool ok = nto(iv) < 1e-3 * Km && std::abs(nt(iv) - Km) <= tm * Km
                                && std::abs(gt(iv) - 2e-5 - Kh) <= th * Kh && std::abs(Ps(iv) - Km * sh * sh) <= tm * Km * sh * sh
                                && std::abs(Pb(iv) + Kh * N2) <= th * Kh * N2 && dn(iv) == 0;
                if (!ok) { ++bad; }
                ++cells;
            });
        }
        amrex::ParallelDescriptor::ReduceIntSum(cells);   // a rank may own no box
        amrex::ParallelDescriptor::ReduceIntSum(bad);
        EXPECT_EQ(cells, 512);
        EXPECT_EQ(bad, 0) << sh;
    }
    for (const auto& [g, k] : {std::pair<double, double>{gamma, 5.0}, std::pair<double, double>{-gamma, 1e-6}}) {
        amrex::MultiFab dist;
        const auto f = evaluate(on, c, a, g, k, dist);
        const auto foff = evaluate(off, c, a, g, k, dist);
        int differ = 0;
        for (amrex::MFIter mfi(f.nu, false); mfi.isValid(); ++mfi) {
            for (const auto& [x, y] : {std::make_pair(&f.nu, &foff.nu), std::make_pair(&f.gamma_theta, &foff.gamma_theta),
                                       std::make_pair(&f.gamma_tke, &foff.gamma_tke), std::make_pair(&f.Ps, &foff.Ps),
                                       std::make_pair(&f.Pb, &foff.Pb), std::make_pair(&f.dSdk, &foff.dSdk),
                                       std::make_pair(&f.dSdk_exact, &foff.dSdk_exact), std::make_pair(&f.dnutdk, &foff.dnutdk)}) {
                const auto hx = host_copy(*x, mfi), hy = host_copy(*y, mfi);
                amrex::LoopOnCpu(mfi.validbox(), [&] (int i, int j, int kk) {
                    if (hx(amrex::IntVect(i, j, kk)) != hy(amrex::IntVect(i, j, kk))) { ++differ; }
                });
            }
        }
        amrex::ParallelDescriptor::ReduceIntSum(differ);
        EXPECT_EQ(differ, 0) << g << " " << k;
    }
    std::feclearexcept(FE_ALL_EXCEPT);
    amrex::setFPExcept(prev_fpe);
}

// The order of the operations, with turb.realizability = 0.309 and turb.nut_relax = 0.5 and a history (the nu_t of a
// first evaluation at k = 5, accepted): at k = 1e-6 the cap C_r k / S lies far below K_m, and
//   nu_t = w max(min(nu_t^new, C_r k/S), K_m) + (1 - w) nu_t^old,   nu_t' / nu_t = K_h / K_m,
// so the floor comes after the cap (before it, the cap would remove it) and before the relaxation (after it, the
// history's half would be lifted to K_m).
TEST(LongTail, FloorAfterTheCapBeforeTheRelaxation)
{
    const PCase c = flat_mesh();
    const double a = 0.02, gamma = 0.004, lambda = 40;
    ClosureOptions opt;
    opt.max_geom_lscale = 30;
    opt.realizability = amrex::Real(0.309);
    opt.nut_relax = amrex::Real(0.5);
    opt.long_tail_length = static_cast<amrex::Real>(lambda);
    steer::Closure closure(opt);
    const steer::BuoyancyOptions buoy;
    const double N2 = static_cast<double>(buoy.gravity / buoy.theta0) * gamma;
    const double kappa = static_cast<double>(opt.kappa);
    const auto prev_fpe = amrex::disableFPExcept(amrex::FPExcept::invalid);
    steer::State qa, qb;
    fill(qa, c, a, gamma, 5.0);
    fill(qb, c, a, gamma, 1e-6);
    amrex::MultiFab dist;
    steer::height_above_ground(qa.z_phys_nd, dist);
    steer::ClosureFields fa, fb;
    closure.evaluate(qa, dist, amrex::Real(0.1), buoy, c.mesh, c.geom, fa);   // no history yet: w = 1
    closure.accept(fa);
    closure.evaluate(qb, dist, amrex::Real(0.1), buoy, c.mesh, c.geom, fb);
    int cells = 0, bad = 0;
    for (amrex::MFIter mfi(fb.nu, false); mfi.isValid(); ++mfi) {
        const auto old = host_copy(fa.nut, mfi), nt = host_copy(fb.nut, mfi), gt = host_copy(fb.gamma_theta, mfi),
                   dh = host_copy(dist, mfi);
        amrex::LoopOnCpu(mfi.validbox(), [&] (int i, int j, int k) {
            const amrex::IntVect iv(i, j, k);
            double Km = 0, Kh = 0;
            ecmwf(lambda, kappa, static_cast<double>(dh(iv)) + 0.1, N2, a * a, Km, Kh);
            const double cap = 0.309 * 1e-6 / a;
            const double want = 0.5 * std::max(cap, Km) + 0.5 * static_cast<double>(old(iv));
            const double t = tol(1e-12, 1e-5);
            if (!(cap < 1e-3 * Km && std::abs(nt(iv) - want) <= t * want && std::abs(gt(iv) - Kh / Km * want) <= 10 * t * want)) { ++bad; }
            ++cells;
        });
    }
    amrex::ParallelDescriptor::ReduceIntSum(cells);
    amrex::ParallelDescriptor::ReduceIntSum(bad);
    EXPECT_EQ(cells, 512);
    EXPECT_EQ(bad, 0);
    std::feclearexcept(FE_ALL_EXCEPT);
    amrex::setFPExcept(prev_fpe);
}

// The exact d S_k / dk of the long-tail kernel against central differences of S_k = P_s + P_b - eps, at values of k
// where K_m sets nu_t, where only K_h sets nu_t', and where the closure sets both (cells where a switch changes
// inside the difference's step are skipped: the derivative jumps there).
TEST(LongTail, SourceDerivativeMatchesFiniteDifferences)
{
    if (sizeof(amrex::Real) != 8) { GTEST_SKIP() << "finite differences need double precision"; }
    const PCase c = flat_mesh();
    const double a = 0.02, gamma = 0.004;
    ClosureOptions on;
    on.max_geom_lscale = 30;
    on.long_tail_length = 40;
    const auto prev_fpe = amrex::disableFPExcept(amrex::FPExcept::invalid);
    int checked = 0, bad = 0;
    for (const double k0 : {1e-5, 1e-3, 3e-2, 0.3, 3.0}) {
        const double h = 1e-5 * k0;
        amrex::MultiFab dist;
        const auto f0 = evaluate(on, c, a, gamma, k0, dist);
        const auto fp = evaluate(on, c, a, gamma, k0 + h, dist);
        const auto fm = evaluate(on, c, a, gamma, k0 - h, dist);
        for (amrex::MFIter mfi(f0.nu, false); mfi.isValid(); ++mfi) {
            const auto d0 = host_copy(f0.dSdk_exact, mfi);
            const auto P0 = host_copy(f0.Ps, mfi), B0 = host_copy(f0.Pb, mfi), E0 = host_copy(f0.eps, mfi);
            const auto Pp = host_copy(fp.Ps, mfi), Bp = host_copy(fp.Pb, mfi), Ep = host_copy(fp.eps, mfi);
            const auto Pm = host_copy(fm.Ps, mfi), Bm = host_copy(fm.Pb, mfi), Em = host_copy(fm.eps, mfi);
            amrex::LoopOnCpu(mfi.validbox(), [&] (int i, int j, int k) {
                const amrex::IntVect iv(i, j, k);
                const double s0 = P0(iv) + B0(iv) - E0(iv), sp = Pp(iv) + Bp(iv) - Ep(iv), sm = Pm(iv) + Bm(iv) - Em(iv);
                const double fwd = (sp - s0) / h, bwd = (s0 - sm) / h, cen = (sp - sm) / (2 * h);
                const double scale = std::abs(cen) + std::abs(s0) / k0 + 1e-30;
                if (std::abs(fwd - bwd) > 1e-3 * scale) { return; }   // a switch inside the step
                if (!(std::abs(d0(iv) - cen) <= 1e-5 * scale)) { ++bad; }   // counted over ranks below
                ++checked;
            });
        }
    }
    amrex::ParallelDescriptor::ReduceIntSum(checked);
    amrex::ParallelDescriptor::ReduceIntSum(bad);
    EXPECT_GT(checked, 2000);
    EXPECT_EQ(bad, 0);
    std::feclearexcept(FE_ALL_EXCEPT);
    amrex::setFPExcept(prev_fpe);
}

// turb.long_tail_length: 0 or finite and > 0, the message naming the key; refused with turb.closure = none.
TEST(LongTail, InputsAreChecked)
{
    for (const double v : {-1.0, std::nan(""), std::numeric_limits<double>::infinity()}) {
        ClosureOptions o;
        o.long_tail_length = static_cast<amrex::Real>(v);
        o.given = {"long_tail_ri_onset"};   // the NaN also reaches the no-effect check of turb.long_tail_ri_onset
        EXPECT_TRUE(mentions(steer::check_closure_options(o), "turb.long_tail_length")) << v;
    }
    for (const double v : {0.0, 1e-3, 150.0}) {
        ClosureOptions o;
        o.long_tail_length = static_cast<amrex::Real>(v);
        EXPECT_FALSE(mentions(steer::check_closure_options(o), "turb.long_tail_length")) << v;
    }
    ClosureOptions lam;
    lam.kind = steer::ClosureKind::none;
    lam.nu_molecular = amrex::Real(1e-5);
    lam.long_tail_length = 30;
    lam.given = {"long_tail_length"};
    EXPECT_TRUE(mentions(steer::check_closure_options(lam), "turb.long_tail_length has no effect with turb.closure = none"));
}

// turb.long_tail_ri_onset = Ri_0: K_m and K_h times min(1, Ri / Ri_0). At and above Ri_0 the ECMWF values bit
// for bit; below it the ramp's closed form, so the floor starts at 0 in a neutral cell: at the noise level of a
// neutral layer (Ri = 1e-6) it is 1e-4 of l^2 S with Ri_0 = 0.01, where without the ramp it is the whole of it.
TEST(LongTail, OnsetRampStartsTheFloorAtZero)
{
    const amrex::Real lam(30), kap(0.41), z(50), S2(4e-4);
    for (const double Ri : {1e-6, 1e-3, 0.005, 0.01, 0.25, 30.0}) {
        const auto off = lt::diffusivities(lam, kap, z, static_cast<amrex::Real>(Ri * 4e-4), S2, 0);
        const auto on = lt::diffusivities(lam, kap, z, static_cast<amrex::Real>(Ri * 4e-4), S2, amrex::Real(0.01));
        const double r = std::min(1.0, Ri / 0.01);
        EXPECT_NEAR(static_cast<double>(on.Km), r * static_cast<double>(off.Km), tol(1e-13, 1e-6) * static_cast<double>(off.Km)) << Ri;
        EXPECT_NEAR(static_cast<double>(on.Kh), r * static_cast<double>(off.Kh), tol(1e-13, 1e-6) * static_cast<double>(off.Kh)) << Ri;
        if (Ri >= 0.01) { EXPECT_EQ(on.Km, off.Km) << Ri; }
    }
    // the step without the ramp and its absence with it, at Ri = 1e-6
    const double l = 1.0 / (1.0 / (0.41 * 50) + 1.0 / 30), l2S = l * l * 0.02;
    const auto off = lt::diffusivities(lam, kap, z, amrex::Real(4e-10), S2, 0);
    const auto on = lt::diffusivities(lam, kap, z, amrex::Real(4e-10), S2, amrex::Real(0.01));
    EXPECT_NEAR(static_cast<double>(off.Km), l2S, 1e-4 * l2S);
    EXPECT_NEAR(static_cast<double>(on.Km), 1e-4 * l2S, 1e-8 * l2S);
    // the default and the range: 0 or [1e-6, 1] (Ri <= 1/eps, so Ri / Ri_0 stays finite in single precision);
    // the key has no effect without the long tail
    EXPECT_EQ(ClosureOptions{}.long_tail_ri_onset, amrex::Real(0.01));
    for (const double v : {-0.1, 1e-7, 1.5, std::nan(""), std::numeric_limits<double>::infinity()}) {
        ClosureOptions o;
        o.long_tail_length = 30;
        o.long_tail_ri_onset = static_cast<amrex::Real>(v);
        EXPECT_TRUE(mentions(steer::check_closure_options(o), "turb.long_tail_ri_onset")) << v;
    }
    for (const double v : {0.0, 1e-6, 1e-4, 1.0}) {
        ClosureOptions o;
        o.long_tail_length = 30;
        o.long_tail_ri_onset = static_cast<amrex::Real>(v);
        EXPECT_FALSE(mentions(steer::check_closure_options(o), "turb.long_tail_ri_onset")) << v;
    }
    ClosureOptions none;
    none.long_tail_ri_onset = amrex::Real(0.02);
    none.given = {"long_tail_ri_onset"};
    EXPECT_TRUE(mentions(steer::check_closure_options(none), "turb.long_tail_ri_onset has no effect without turb.long_tail_length > 0"));
    none.given.clear();   // the default alone is not an error
    EXPECT_FALSE(mentions(steer::check_closure_options(none), "turb.long_tail_ri_onset"));
    // the reader
    {
        amrex::ParmParse pp("turb");
        auto clear = [&] { for (const char* k : {"long_tail_length", "long_tail_ri_onset"}) { while (pp.remove(k) > 0) {} } };
        clear();
        pp.add("long_tail_length", amrex::Real(30));
        EXPECT_EQ(steer::read_closure_options().long_tail_ri_onset, amrex::Real(0.01));
        pp.add("long_tail_ri_onset", amrex::Real(0.05));
        const ClosureOptions r = steer::read_closure_options();
        EXPECT_EQ(r.long_tail_ri_onset, amrex::Real(0.05));
        EXPECT_NE(std::find(r.given.begin(), r.given.end(), "long_tail_ri_onset"), r.given.end());
        clear();
    }
}

namespace {

// The force-driven column of ColumnStability (64 x 1 m layers, z0 = 0.1 m, a Rayleigh layer above 48 m) with the
// surface held below the 300 K sounding: a stable column.
struct Column
{
    steer::Inputs in;
    steer::InitOptions io;
    steer::SteadyOptions so;
    steer::BoundaryInputs bin;
    steer::SurfaceLayerOptions surf;
    ClosureOptions copt;
    steer::ForcingOptions fopt;
    Column ()
    {
        in.mesh.n_cell = amrex::IntVect(4, 4, 64);
        in.mesh.prob_lo = {0, 0, 0};
        in.mesh.prob_hi = {256, 256, 64};
        in.mesh.is_periodic = {1, 1, 0};
        in.mesh.max_grid_size = {4, 4};
        in.terrain.type = "flat";
        io.first_guess = steer::InitOptions::FirstGuess::column;
        io.column_stability = steer::InitOptions::ColumnStability::surface_temperature;
        io.column_surface_theta = 297;
        io.column_tol = amrex::Real(1e-10);
        copt.max_geom_lscale = 30;
        bin.inflow.l_max = 30;
        so.stage = steer::StageKind::simplec;
        bin.face = {steer::FaceType::periodic, steer::FaceType::periodic, steer::FaceType::surface_layer,
                    steer::FaceType::periodic, steer::FaceType::periodic, steer::FaceType::slip_wall};
        bin.inflow.kind = steer::InflowProfileOptions::Kind::log_law;
        bin.inflow.ustar = amrex::Real(0.4);
        bin.inflow.z0 = amrex::Real(0.1);
        bin.theta_ref.z = {0};
        bin.theta_ref.theta = {300};
        bin.rayleigh_zdamp = 48;
        bin.rayleigh_dampcoef = amrex::Real(0.05);
        bin.rayleigh_fields = {true, true, true, true, true};
        surf.z0 = amrex::Real(0.1);
        fopt.pressure_gradient = {amrex::Real(2.5e-3), 0, 0};
        fopt.buoyancy.gravity = amrex::Real(9.81);
        fopt.buoyancy.theta0 = 300;
    }
    [[nodiscard]] steer::ColumnGuessResult run () const { return steer::run_column_guess(in, io, so, bin, surf, true, copt, fopt); }
};

} // namespace

// The steady stable column carries the same heat flux through every face below the Rayleigh layer:
//   q = -gamma_f (theta_{k+1} - theta_k) / dz,   gamma_f = (gamma_k + gamma_{k+1}) / 2,
// with gamma = nu_t' rebuilt here from the table by the closure's point kernels and the long-tail floor (N^2 and S^2
// the means of the cell's two faces, as the column's). With turb.long_tail_length = 40 m the floor sets nu_t' in the
// upper cells, and the budget closes only with it; without the floor the rebuilt flux is off there.
TEST(LongTail, ColumnHeatBudgetTakesTheFloor)
{
    Column c;
    c.copt.long_tail_length = 40;
    const auto r = c.run();
    ASSERT_TRUE(r.steady);
    const steer::ClosureConstants cc = steer::closure_constants(c.copt);
    const double q = static_cast<double>(r.heat_flux);
    ASSERT_LT(q, 0);
    const double g0 = 9.81 / 300, kap = static_cast<double>(c.copt.kappa), z0 = 0.1;
    auto W = [&] (int i) { return std::complex<double>(static_cast<double>(r.u[i]), static_cast<double>(r.v[i])); };
    auto th = [&] (int i) { return static_cast<double>(r.theta[i]); };
    // gamma at table row i (cell i - 1, centre r.z[i]); rows 2.. have two interior faces
    auto gamma = [&] (int i, bool floor, bool& set) {
        const double S2 = 0.5 * (std::norm(W(i) - W(i - 1)) + std::norm(W(i + 1) - W(i)));
        const double N2 = g0 * 0.5 * ((th(i) - th(i - 1)) + (th(i + 1) - th(i)));
        const double z = static_cast<double>(r.z[i]);
        const auto k = r.tke[i];
        const amrex::Real lg = steer::closure::geom_length(static_cast<amrex::Real>(kap * (z + z0)), cc.l_g_max);
        const auto sw = steer::closure::switches_for(k, static_cast<amrex::Real>(N2), lg, cc);
        const auto p = steer::closure::closure_point<amrex::Real>(k, static_cast<amrex::Real>(N2), static_cast<amrex::Real>(S2), lg, cc, sw);
        double nutp = static_cast<double>(p.nut_prime);
        set = false;
        if (floor) {
            double Km = 0, Kh = 0;
            ecmwf(40, kap, z + z0, N2, S2, Km, Kh);   // z = d + z0, as l_g's
            // turb.long_tail_ri_onset (the default 0.01): K times min(1, Ri / Ri_0)
            const double onset = static_cast<double>(c.copt.long_tail_ri_onset);
            if (onset > 0 && N2 > 0 && S2 > 0) { const double rr = std::min(1.0, N2 / S2 / onset); Km *= rr; Kh *= rr; }
            set = Kh > nutp;
            nutp = std::max(nutp, Kh);
        }
        return nutp;
    };
    int floored = 0;
    double worst_with = 0, worst_without = 0;
    for (int i = 2; i <= 44; ++i) {
        bool s1 = false, s2 = false, d1 = false, d2 = false;
        const double gw = 0.5 * (gamma(i, true, s1) + gamma(i + 1, true, s2));
        const double go = 0.5 * (gamma(i, false, d1) + gamma(i + 1, false, d2));
        const double dth = th(i + 1) - th(i);   // 1 m layers
        worst_with = std::max(worst_with, std::abs(-gw * dth - q) / std::abs(q));
        worst_without = std::max(worst_without, std::abs(-go * dth - q) / std::abs(q));
        if (s1) { ++floored; }
    }
    EXPECT_GT(floored, 5);
    // single precision: theta near 300 K is stored to about 3e-5 K against layer differences of 1e-2 K
    EXPECT_LT(worst_with, tol(1e-6, 5e-3));
    EXPECT_GT(worst_without, 0.05);
    // and the floor changes the column: the run without it differs
    Column o;
    const auto ro = o.run();
    ASSERT_TRUE(ro.steady);
    EXPECT_GT(std::abs(static_cast<double>(ro.heat_flux) - q), 1e-3 * std::abs(q));
}

// The steady column's relaxation with the long tail: K_m and K_h grow faster than S (d ln K / d ln S up to 2.3 and 4),
// so a lagged pass with weight w contracts only for w below about 2 / (1 + 4) = 0.4. With the 0.5 of the plain closure
// the column cycled at lambda = 5 to 10 m; with 0.3 it reaches the steady state at every surface temperature here.
TEST(LongTail, ColumnConvergesAtShortLengths)
{
    int steady = 0, runs = 0;
    for (const double lam : {5.0, 10.0}) {
        for (const double ts : {297.0, 294.0, 290.0}) {
            Column c;
            c.copt.long_tail_length = static_cast<amrex::Real>(lam);
            c.io.column_surface_theta = static_cast<amrex::Real>(ts);
            try {   // a column that does not converge aborts (an exception under the unit tests)
                const auto r = c.run();
                if (r.steady && r.heat_flux < 0) { ++steady; }
            } catch (const std::exception& e) {
                ADD_FAILURE() << "lambda " << lam << " m, surface " << ts << " K: " << e.what();
            }
            ++runs;
        }
    }
    EXPECT_EQ(steady, runs);
}
