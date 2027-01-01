// The wall model with a given ground temperature (bc.surface_stability = surface_temperature,
// SurfaceTemperature.H): z/L from the bulk Richardson number in closed form and against an independent solve,
// the critical Richardson number, the flux, a map, a reference height and the keys.
#include "ERF_MOSTUtils.H"
#include "SurfaceLayer.H"
#include "SurfaceTemperature.H"
#include "TestHelpers.H"
#include "TransportTestHelpers.H"

#include <AMReX_ParmParse.H>

#include <gtest/gtest.h>

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using steer::SurfaceLayerOptions;
using steer::ptest::PCase;
using steer::trtest::tol;

const steer::BuoyancyOptions kBuoyancy{};
const double kKappa = 0.41;

// A flat mesh, nx x nx columns of nz layers (dz0 at the ground, ratio 1.1), periodic sides, boxes of max_grid
// columns (0: one box).
PCase flat_column (int nz, int nx, double dz0, int max_grid = 0)
{
    PCase c;
    c.in.mesh.n_cell = amrex::IntVect(nx, nx, nz);
    c.in.mesh.prob_hi = {400, 400, 1000};
    c.in.mesh.is_periodic = {1, 1, 0};
    c.in.mesh.max_grid_size = {max_grid > 0 ? max_grid : nx, max_grid > 0 ? max_grid : nx};
    c.in.mesh.dz0 = static_cast<amrex::Real>(dz0);
    c.in.mesh.stretch_ratio = amrex::Real(1.1);
    c.in.mesh.stretch_ratio_given = true;
    c.in.terrain.smoothing = 0;
    c.make([] (double, double) { return 0.0; });
    return c;
}

void define_state (steer::State& q, const PCase& c, double U, double theta)
{
    q.define(c.ba, c.dm);
    amrex::MultiFab::Copy(q.z_phys_nd, c.z, 0, 0, 1, c.z.nGrow());
    q.u.setVal(static_cast<amrex::Real>(U));
    q.v.setVal(0.0);
    q.w.setVal(0.0);
    q.theta.setVal(static_cast<amrex::Real>(theta));
}

// A surface-state field at column (i, j), over the ranks.
double at (const amrex::MultiFab& mf, int i, int j)
{
    double v = 0;
    for (amrex::MFIter mfi(mf, false); mfi.isValid(); ++mfi) {
        if (mfi.validbox().contains(amrex::IntVect(i, j, 0))) { v = mf[mfi](amrex::IntVect(i, j, 0)); }
    }
    amrex::ParallelDescriptor::ReduceRealSum(v);
    return v;
}

// The stability functions written out here: Businger-Dyer (Dyer 1974: -5 zeta stable; the unstable forms with 16),
// QNSE's stable side -((a - b)/b) ln(1 + b zeta).
double psi_m_ref (double zeta, bool qnse, double a = 2.5, double b = 0.2)
{
    if (zeta > 0) { return qnse ? -((a - b) / b) * std::log(1 + b * zeta) : -5.0 * zeta; }
    const double x = std::pow(1 - 16 * zeta, 0.25);
    return 2 * std::log(0.5 * (1 + x)) + std::log(0.5 * (1 + x * x)) - 2 * std::atan(x) + 2 * std::atan(1.0);
}
double psi_h_ref (double zeta, bool qnse, double a = 2.5, double b = 0.2)
{
    if (zeta > 0) { return qnse ? -((a - b) / b) * std::log(1 + b * zeta) : -5.0 * zeta; }
    return 2 * std::log(0.5 * (1 + std::sqrt(1 - 16 * zeta)));
}

// The independent solve: u* and theta* by the fixed point of their definitions, with 1/L from them,
//   u* = kappa U / (lz - psi_m), theta* = kappa dtheta / (lz - psi_h), zeta = kappa g d theta* / (theta0 u*^2),
// under-relaxed in zeta (no Richardson number and no bisection: another route to the same root). Valid where the
// floors and the bound on z/L do not bind (the callers' cases).
struct Ref { double zeta, ustar, tstar; };
Ref reference (double U, double dtheta, double d, double z0, bool qnse, double ah = 2.5, double bh = 0.2)
{
    const double lz = std::log((d + z0) / z0), gth = 9.81 / 300.0;
    Ref r{0, 0, 0};
    for (int n = 0; n < 20000; ++n) {
        r.ustar = kKappa * U / (lz - psi_m_ref(r.zeta, qnse));
        r.tstar = kKappa * dtheta / (lz - psi_h_ref(r.zeta, qnse, ah, bh));
        const double z = kKappa * gth * d * r.tstar / (r.ustar * r.ustar);
        r.zeta += 0.05 * (z - r.zeta);
    }
    return r;
}

SurfaceLayerOptions skin_options (double z0, double theta_s, bool qnse = false)
{
    SurfaceLayerOptions opt;
    opt.z0 = static_cast<amrex::Real>(z0);
    opt.stability = SurfaceLayerOptions::Stability::surface_temperature;
    opt.temperature = static_cast<amrex::Real>(theta_s);
    if (qnse) { opt.stable_functions = SurfaceLayerOptions::StableFunctions::qnse; }
    return opt;
}

} // namespace

// z/L of the bulk relation. Businger-Dyer's stable side has the closed form zeta = Ri_b lz / (1 - 5 Ri_b) below
// the critical Ri_b = 0.2 and the bound 100 at and above it; 0 at Ri_b = 0; the sign of Ri_b; and every root
// satisfies zeta D_h = Ri_b D_m^2 with the functions written out here, on both sides and for both function sets.
TEST(SurfaceTemperature, ZetaOfTheBulkRichardsonNumber)
{
    const steer::StableCoefficients bd{};
    const steer::StableCoefficients qn{amrex::Real(2.5), amrex::Real(0.2), amrex::Real(4.0), amrex::Real(0.5)};
    const double rt = tol(1e-13, 2e-5);
    for (const double lz : {0.4, 1.8, 4.0, 9.0}) {
        const amrex::Real m = static_cast<amrex::Real>(std::min(lz, 1.0));
        EXPECT_EQ(steer::most_zeta_bulk<false>(amrex::Real(0), static_cast<amrex::Real>(lz), m, bd), amrex::Real(0));
        for (const double rib : {1e-4, 0.01, 0.05, 0.12, 0.19}) {
            const double z = steer::most_zeta_bulk<false>(static_cast<amrex::Real>(rib), static_cast<amrex::Real>(lz), m, bd);
            // The floor m = min(lz, 1) never binds on the stable side: lz + 5 zeta >= lz >= m.
            EXPECT_NEAR(z, std::min(rib * lz / (1 - 5 * rib), 100.0), 10 * rt * std::max(z, 1.0)) << lz << " " << rib;
        }
        for (const double rib : {0.2, 0.25, 1.0, 50.0}) {
            EXPECT_EQ(steer::most_zeta_bulk<false>(static_cast<amrex::Real>(rib), static_cast<amrex::Real>(lz), m, bd), amrex::Real(100))
                << lz << " " << rib;
        }
        for (const bool qnse : {false, true}) {
            for (const double rib : {-20.0, -2.0, -0.3, -0.01, 0.003, 0.08, 0.5, 3.0}) {
                if (!qnse && rib >= 0.2) { continue; }
                const double z = qnse ? steer::most_zeta_bulk<true>(static_cast<amrex::Real>(rib), static_cast<amrex::Real>(lz), m, qn)
                                      : steer::most_zeta_bulk<false>(static_cast<amrex::Real>(rib), static_cast<amrex::Real>(lz), m, bd);
                EXPECT_EQ(z > 0, rib > 0) << lz << " " << rib;
                EXPECT_LE(std::abs(z), 100.0);
                if (std::abs(z) >= 100.0) { continue; }   // the bound: no root before it
                const double dm = std::max(lz - psi_m_ref(z, qnse), static_cast<double>(m));
                const double dh = std::max(lz - psi_h_ref(z, qnse, 4.0, 0.5), static_cast<double>(m));
                EXPECT_NEAR(z * dh, rib * dm * dm, tol(1e-11, 2e-4) * std::abs(rib) * dm * dm) << lz << " " << rib << " " << qnse;
            }
        }
    }
    // QNSE has a root well past Businger-Dyer's critical Richardson number (its psi grows as a logarithm).
    const double zq = steer::most_zeta_bulk<true>(amrex::Real(0.5), amrex::Real(4.0), amrex::Real(1), steer::StableCoefficients{amrex::Real(2.5), amrex::Real(0.2), amrex::Real(2.5), amrex::Real(0.2)});
    EXPECT_GT(zq, 2.0);
    EXPECT_LT(zq, 100.0);
}

// The kernel on a flat column: u*, 1/L and the flux against the closed form (stable Businger-Dyer), the neutral log
// law when the ground is as warm as the air, the independent solve (QNSE stable with a_h != a_m, and unstable, where
// psi_h is not psi_m), and the heat-flux kernel given the column's flux.
TEST(SurfaceTemperature, FrictionVelocityAndFlux)
{
    PCase c = flat_column(24, 4, 1.0);
    const double d = 0.5, z0 = 0.1, U = 3.0, th = 300.0;
    const double lz = std::log((d + z0) / z0), gth = 9.81 / 300.0;
    steer::State q;
    define_state(q, c, U, th);
    const double rt = tol(1e-12, 2e-5);

    // The ground as warm as the air: neutral, no flux.
    {
        steer::SurfaceState s;
        const SurfaceLayerOptions o = skin_options(z0, th);
        EXPECT_TRUE(steer::check_surface_layer_options(o).empty());
        steer::compute_surface_state(q, o, kBuoyancy, c.mesh, c.geom, s);
        EXPECT_NEAR(at(s.ustar, 0, 0), kKappa * U / lz, rt);
        EXPECT_EQ(at(s.qflux, 0, 0), 0.0);
        EXPECT_EQ(at(s.inv_L, 0, 0), 0.0);
        EXPECT_TRUE(s.heat_flux_map);   // the plotfile shows the columns' flux
    }
    // A colder ground, Businger-Dyer: the closed form.
    {
        const double dth = 2.0, rib = gth * dth * d / (U * U);
        ASSERT_LT(rib, 0.2);
        const double zeta = rib * lz / (1 - 5 * rib), us = kKappa * U / (lz + 5 * zeta), ts = kKappa * dth / (lz + 5 * zeta);
        steer::SurfaceState s;
        const SurfaceLayerOptions o = skin_options(z0, th - dth);
        steer::compute_surface_state(q, o, kBuoyancy, c.mesh, c.geom, s);
        EXPECT_NEAR(at(s.ustar, 0, 0), us, 10 * rt * us);
        EXPECT_NEAR(at(s.inv_L, 0, 0), zeta / d, 10 * rt * zeta / d);
        EXPECT_NEAR(at(s.qflux, 0, 0), -us * ts, 10 * rt * us * ts);
        EXPECT_LT(at(s.qflux, 0, 0), 0.0);   // downward
        EXPECT_NEAR(at(s.drag, 0, 0), us * us / U, 10 * rt);
        EXPECT_NEAR(at(s.kwall, 0, 0), us * us / (o.Cmu0 * o.Cmu0), 100 * rt);   // a downward flux does not raise k_w
        // 1/L is the one its u* and flux give.
        EXPECT_NEAR(at(s.inv_L, 0, 0), -kKappa * gth * at(s.qflux, 0, 0) / std::pow(at(s.ustar, 0, 0), 3), tol(1e-10, 1e-4));
    }
    // The independent solve: QNSE stable with a_h, b_h unlike a_m, b_m; unstable with both function sets.
    struct Case { double dth; bool qnse; };
    for (const Case k : {Case{2.5, true}, Case{0.8, true}, Case{-1.5, false}, Case{-4.0, false}, Case{-1.5, true}}) {
        SurfaceLayerOptions o = skin_options(z0, th - k.dth, k.qnse);
        if (k.qnse) { o.qnse_ah = amrex::Real(4.0); o.qnse_bh = amrex::Real(0.5); }
        ASSERT_TRUE(steer::check_surface_layer_options(o).empty());
        steer::SurfaceState s;
        steer::compute_surface_state(q, o, kBuoyancy, c.mesh, c.geom, s);
        const Ref r = reference(U, k.dth, d, z0, k.qnse, 4.0, 0.5);
        const double rr = tol(1e-9, 2e-4);
        EXPECT_NEAR(at(s.ustar, 0, 0), r.ustar, rr * r.ustar) << k.dth << " " << k.qnse;
        EXPECT_NEAR(at(s.inv_L, 0, 0), r.zeta / d, rr * std::abs(r.zeta) / d) << k.dth << " " << k.qnse;
        EXPECT_NEAR(at(s.qflux, 0, 0), -r.ustar * r.tstar, rr * std::abs(r.ustar * r.tstar)) << k.dth << " " << k.qnse;
        EXPECT_EQ(at(s.qflux, 0, 0) > 0, k.dth < 0);
        if (k.dth < 0) {
            // A warmer ground: u* above the neutral one, k_w above u*^2 / Cmu0^2 (Axell and Liungman 2001).
            EXPECT_GT(at(s.ustar, 0, 0), kKappa * U / lz);
            const double us = at(s.ustar, 0, 0);
            const double kw = std::pow(us * us * us + kKappa * gth * at(s.qflux, 0, 0) * d, 2.0 / 3.0) / (o.Cmu0 * o.Cmu0);
            EXPECT_NEAR(at(s.kwall, 0, 0), kw, tol(1e-10, 1e-4) * kw);
            EXPECT_GT(at(s.kwall, 0, 0), 1.002 * us * us / (o.Cmu0 * o.Cmu0));
        }
        // The heat-flux kernel given this column's flux has the same u* and 1/L (default QNSE heat coefficients
        // do not enter psi_m).
        SurfaceLayerOptions f;
        f.z0 = o.z0;
        f.stability = SurfaceLayerOptions::Stability::heat_flux;
        f.heat_flux = static_cast<amrex::Real>(at(s.qflux, 0, 0));
        f.stable_functions = o.stable_functions;
        steer::SurfaceState sf;
        steer::compute_surface_state(q, f, kBuoyancy, c.mesh, c.geom, sf);
        EXPECT_NEAR(at(sf.ustar, 0, 0), at(s.ustar, 0, 0), tol(1e-8, 2e-4) * at(s.ustar, 0, 0)) << k.dth << " " << k.qnse;
        EXPECT_NEAR(at(sf.inv_L, 0, 0), at(s.inv_L, 0, 0), tol(1e-7, 2e-3) * std::abs(at(s.inv_L, 0, 0))) << k.dth << " " << k.qnse;
    }
}

// As the wind falls under a fixed temperature difference, u* and the downward flux fall with it and every column
// has an answer (a given flux has none below the wind that carries it). Businger-Dyer: at and above the critical
// Ri_b = 0.2 the column takes z/L = 100, u* = kappa U / (lz + 500). QNSE keeps a root to a larger Ri_b. The u*
// floor applies.
TEST(SurfaceTemperature, LowWindUnderAColdGround)
{
    PCase c = flat_column(24, 4, 10.0);
    const double d = 5.0, z0 = 0.1, th = 300.0, dth = 3.0;
    const double lz = std::log((d + z0) / z0), gth = 9.81 / 300.0;
    const double rt = tol(1e-12, 2e-5);
    for (const bool qnse : {false, true}) {
        double prev_us = 1e9, prev_q = 1e9;
        for (const double U : {12.0, 6.0, 3.0, 1.5, 0.8, 0.4, 0.2}) {
            steer::State q;
            define_state(q, c, U, th);
            steer::SurfaceState s;
            steer::compute_surface_state(q, skin_options(z0, th - dth, qnse), kBuoyancy, c.mesh, c.geom, s);
            const double us = at(s.ustar, 0, 0), qf = at(s.qflux, 0, 0), rib = gth * dth * d / (U * U);
            EXPECT_GT(us, 0.0);
            EXPECT_LT(us, prev_us) << U;             // monotone in the wind
            EXPECT_LE(qf, 0.0);
            EXPECT_LT(-qf, prev_q) << U;             // the downward flux falls with the wind
            if (!qnse && rib >= 0.2) {
                EXPECT_NEAR(at(s.inv_L, 0, 0), 100.0 / d, 10 * rt * 100.0 / d) << U;
                EXPECT_NEAR(us, kKappa * U / (lz + 500.0), 10 * rt * us) << U;
            }
            // QNSE's root is past Businger-Dyer's critical value: below the bound up to Ri_b = 0.77 here (0.8 m/s),
            // at the bound from Ri_b = 3.1 (0.4 m/s).
            if (qnse && U >= 0.8) {
                EXPECT_GT(rib, 0.2 * (U < 1.0 ? 1.0 : 0.0));
                EXPECT_LT(at(s.inv_L, 0, 0) * d, 100.0) << U;
            }
            if (qnse && U <= 0.4) { EXPECT_NEAR(at(s.inv_L, 0, 0) * d, 100.0, 1e3 * rt) << U; }
            prev_us = us;
            prev_q = -qf;
        }
    }
    // The floor on u*: the flux is the one the limited u* carries.
    steer::State q;
    define_state(q, c, 0.5, th);
    SurfaceLayerOptions o = skin_options(z0, th - dth);
    o.ustar_min = amrex::Real(0.05);
    steer::SurfaceState s;
    steer::compute_surface_state(q, o, kBuoyancy, c.mesh, c.geom, s);
    EXPECT_EQ(at(s.ustar, 0, 0), static_cast<double>(amrex::Real(0.05)));
    EXPECT_NEAR(at(s.qflux, 0, 0), -0.05 * kKappa * dth / (lz + 500.0), tol(1e-12, 1e-6));
    // and 1/L is the one the limited u* and that flux carry, not the solve's bound of 100/d.
    {
        const double inv_l = kKappa * gth * (kKappa * dth / (lz + 500.0)) / (0.05 * 0.05);
        EXPECT_NEAR(at(s.inv_L, 0, 0), inv_l, tol(1e-10, 1e-4) * inv_l);
        EXPECT_LT(at(s.inv_L, 0, 0), 1.0);
    }
    // An air theta that is not a number is reported: the bisection gives a finite u* for it, and the wall k,
    // which takes the flux, is not a number.
    {
        const steer::test::ScopedNoInvalidTrap no_trap;   // NaN arithmetic and gcc's ordered compares raise FE_INVALID
        q.theta.setVal(std::numeric_limits<amrex::Real>::quiet_NaN());
        steer::SurfaceState sn;
        EXPECT_THROW(steer::compute_surface_state(q, o, kBuoyancy, c.mesh, c.geom, sn), std::runtime_error);
    }
}

// A map of the ground's temperature over several boxes, a wind and an air temperature that differ by column, and a
// reference height between two cell centres: each column, ghost columns included through the periodic seam, has the
// closed form of its own data, with the air's theta interpolated in ln(d + z0) as the wind is.
TEST(SurfaceTemperature, MapAndReferenceHeightOverSeveralBoxes)
{
    const int nx = 8;
    PCase c = flat_column(12, nx, 4.0, 4);   // four boxes
    const double z0 = 0.05, zref = 5.0;      // between the centres at 2 m and 6.2 m
    const double h0 = 2.0, h1 = 4.0 + 0.5 * 4.4, gth = 9.81 / 300.0;
    const double f = (std::log(zref + z0) - std::log(h0 + z0)) / (std::log(h1 + z0) - std::log(h0 + z0));
    const double lz = std::log((zref + z0) / z0);
    steer::State q;
    define_state(q, c, 0.0, 0.0);
    amrex::MultiFab map(steer::ground_slab(c.ba), c.dm, 1, amrex::IntVect(1, 1, 0));
    auto wind = [] (int i, int j) { return 3.0 + 0.5 * i + 0.25 * j; };
    auto air = [] (int i, int j, int k) { return 300.0 + 0.3 * i - 0.2 * j + 0.5 * k; };   // warmer aloft
    auto ground = [] (int i, int j) { return 299.0 + 0.4 * ((i + 2 * j) % 5); };
    for (amrex::MFIter mfi(q.theta, false); mfi.isValid(); ++mfi) {
        const amrex::Box bx = mfi.validbox();
        auto th = q.theta[mfi].array();
        auto u = q.u[mfi].array();
        auto m = map[mfi].array();
        const amrex::Box ub = amrex::convert(bx, amrex::IntVect(1, 0, 0));
        for (int k = bx.smallEnd(2); k <= bx.bigEnd(2); ++k) {
            for (int j = bx.smallEnd(1); j <= bx.bigEnd(1); ++j) {
                for (int i = bx.smallEnd(0); i <= bx.bigEnd(0); ++i) {
                    th(i, j, k) = static_cast<amrex::Real>(air(i, j, k));
                    if (k == 0) { m(i, j, 0) = static_cast<amrex::Real>(ground(i, j)); }
                }
                for (int i = ub.smallEnd(0); i <= ub.bigEnd(0); ++i) {
                    // A face wind whose cell-centre mean is wind(i, j) away from the periodic seam.
                    u(i, j, k) = static_cast<amrex::Real>(3.0 + 0.5 * (i - 0.5) + 0.25 * j);
                }
            }
        }
    }
    q.theta.FillBoundary(c.geom.periodicity());
    q.u.FillBoundary(c.geom.periodicity());
    map.FillBoundary(c.geom.periodicity());
    SurfaceLayerOptions o = skin_options(z0, 0.0);
    o.temperature = 0;
    o.temperature_map = &map;
    o.zref = static_cast<amrex::Real>(zref);
    ASSERT_TRUE(steer::check_surface_layer_options(o).empty());
    steer::SurfaceState s;
    steer::compute_surface_state(q, o, kBuoyancy, c.mesh, c.geom, s);
    int stable = 0, unstable = 0;
    // Columns away from the seam in x (the face wind above is not periodic there).
    for (int j = 0; j < nx; ++j) {
        for (int i = 1; i < nx - 1; ++i) {
            const double U = wind(i, j);
            const double theta_a = air(i, j, 0) + f * (air(i, j, 1) - air(i, j, 0));
            const double dth = theta_a - ground(i, j), rib = gth * dth * zref / (U * U);
            EXPECT_NEAR(at(s.speed, i, j), U, tol(1e-12, 1e-5) * U) << i << " " << j;
            if (dth > 0) {
                ASSERT_LT(rib, 0.2);
                const double zeta = rib * lz / (1 - 5 * rib), us = kKappa * U / (lz + 5 * zeta);
                EXPECT_NEAR(at(s.ustar, i, j), us, tol(1e-11, 1e-4) * us) << i << " " << j;
                EXPECT_NEAR(at(s.qflux, i, j), -us * kKappa * dth / (lz + 5 * zeta), tol(1e-11, 1e-4)) << i << " " << j;
                ++stable;
            } else {
                const Ref r = reference(U, dth, zref, z0, false);
                EXPECT_NEAR(at(s.ustar, i, j), r.ustar, tol(1e-9, 2e-4) * r.ustar) << i << " " << j;
                EXPECT_GT(at(s.qflux, i, j), 0.0);
                ++unstable;
            }
        }
    }
    EXPECT_GT(stable, 10);
    EXPECT_GT(unstable, 3);
}

// The checks and the keys: a temperature without the option, the option without a temperature, both a value and a
// file, the range, a heat flux beside it, the fold, and the reader's messages.
TEST(SurfaceTemperature, OptionsAndKeys)
{
    SurfaceLayerOptions o;
    o.temperature = amrex::Real(290);
    ASSERT_FALSE(steer::check_surface_layer_options(o).empty());
    EXPECT_NE(steer::check_surface_layer_options(o).at(0).find("temperature is set but the stability is not surface_temperature"),
              std::string::npos);
    o.stability = SurfaceLayerOptions::Stability::surface_temperature;
    EXPECT_TRUE(steer::check_surface_layer_options(o).empty());
    for (const double bad : {149.0, 401.0, -5.0}) {
        o.temperature = static_cast<amrex::Real>(bad);
        ASSERT_FALSE(steer::check_surface_layer_options(o).empty()) << bad;
        EXPECT_NE(steer::check_surface_layer_options(o).at(0).find("must be from 150 to 400 K"), std::string::npos) << bad;
    }
    o.temperature = std::numeric_limits<amrex::Real>::quiet_NaN();
    EXPECT_FALSE(steer::check_surface_layer_options(o).empty());
    o.temperature = 0;
    ASSERT_FALSE(steer::check_surface_layer_options(o).empty());
    EXPECT_NE(steer::check_surface_layer_options(o).at(0).find("temperature or temperature_file is needed"), std::string::npos);
    o.temperature_file = "map.xyq";
    EXPECT_TRUE(steer::check_surface_layer_options(o).empty());
    o.temperature = amrex::Real(290);
    EXPECT_FALSE(steer::check_surface_layer_options(o).empty());   // a value and a file
    o.temperature_file.clear();
    o.heat_flux = amrex::Real(-0.02);
    EXPECT_FALSE(steer::check_surface_layer_options(o).empty());
    o.heat_flux = 0;
    {
        // QNSE with a_m > 2 a_h: the bulk relation can have several roots; refused, naming the coefficient.
        SurfaceLayerOptions oq = o;
        oq.stable_functions = SurfaceLayerOptions::StableFunctions::qnse;
        EXPECT_TRUE(steer::check_surface_layer_options(oq).empty());
        oq.qnse_am = amrex::Real(6);
        const auto e = steer::check_surface_layer_options(oq);
        ASSERT_EQ(e.size(), 1u);
        EXPECT_NE(e[0].find("qnse_am"), std::string::npos);
        EXPECT_NE(e[0].find("must be <= 2 qnse_ah"), std::string::npos);
        oq.stability = SurfaceLayerOptions::Stability::heat_flux;
        oq.temperature = 0;
        oq.heat_flux = amrex::Real(-0.01);
        EXPECT_TRUE(steer::check_surface_layer_options(oq).empty());
    }
    o.stable_limit = SurfaceLayerOptions::StableLimit::fold;
    EXPECT_FALSE(steer::check_surface_layer_options(o).empty());   // the fold is the heat flux's
    o.stable_limit = SurfaceLayerOptions::StableLimit::none;
    o.stability = SurfaceLayerOptions::Stability::neutral;
    o.temperature = 0;
    o.temperature_file = "map.xyq";
    EXPECT_FALSE(steer::check_surface_layer_options(o).empty());   // a file without the option

    amrex::ParmParse pp("bc");
    auto message = [] () {
        try { (void) steer::read_surface_layer_options(); } catch (const std::runtime_error& e) { return std::string(e.what()); }
        return std::string();
    };
    pp.add("surface_stability", std::string("surface_temperature"));
    EXPECT_NE(message().find("bc.surface_stability = surface_temperature needs bc.surface_temperature or bc.surface_temperature_file"), std::string::npos);
    pp.add("surface_temperature", amrex::Real(288.5));
    const SurfaceLayerOptions r = steer::read_surface_layer_options();
    EXPECT_TRUE(r.stability == SurfaceLayerOptions::Stability::surface_temperature);
    EXPECT_EQ(r.temperature, amrex::Real(288.5));
    pp.add("surface_temperature_file", std::string("no_such_file.xyq"));
    EXPECT_NE(message().find("bc.surface_temperature and bc.surface_temperature_file cannot both be given"), std::string::npos);
    while (pp.remove("surface_temperature") > 0) {}
    EXPECT_NE(message().find("bc.surface_temperature_file = no_such_file.xyq: cannot be read"), std::string::npos);
    while (pp.remove("surface_temperature_file") > 0) {}
    pp.add("surface_temperature", amrex::Real(0));
    EXPECT_NE(message().find("bc.surface_temperature = 0: must be from 150 to 400 K"), std::string::npos);
    while (pp.remove("surface_temperature") > 0) {}
    pp.add("surface_temperature", amrex::Real(500));
    EXPECT_NE(message().find("bc.surface_temperature = 500"), std::string::npos);
    while (pp.remove("surface_temperature") > 0) {}
    while (pp.remove("surface_stability") > 0) {}
    pp.add("surface_temperature", amrex::Real(290));
    EXPECT_NE(message().find("bc.surface_temperature is set but the stability is not surface_temperature"), std::string::npos);
    while (pp.remove("surface_temperature") > 0) {}
    pp.add("surface_stability", std::string("skin"));
    EXPECT_NE(message().find("must be neutral, heat_flux, obukhov_length or surface_temperature"), std::string::npos);
    while (pp.remove("surface_stability") > 0) {}
}

// Without gravity the bulk Richardson number is not defined: the computation refuses, naming the option.
TEST(SurfaceTemperature, NeedsGravity)
{
    PCase c = flat_column(8, 4, 4.0);
    steer::State q;
    define_state(q, c, 3.0, 300.0);
    steer::BuoyancyOptions b;
    b.gravity = 0;
    steer::SurfaceState s;
    try {
        steer::compute_surface_state(q, skin_options(0.1, 298.0), b, c.mesh, c.geom, s);
        FAIL() << "no refusal";
    } catch (const std::runtime_error& e) {
        EXPECT_NE(std::string(e.what()).find("surface_temperature needs forcing.gravity > 0"), std::string::npos);
    }
}
