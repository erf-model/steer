// The time-marching column with a given Obukhov length (init.column_stability = mol, init.column_mol != 0,
// init.column_time > 0) and the held finish with a given L or heat flux (init.column_finish = hold_theta), ColumnGuess.H:
// MOST for that L at every step (column_surface_most_length, ColumnSurface.H), its flux into the first cell. The column of
// test_ColumnMarching.cpp: 64 x 1 m layers over flat ground (z0 = 0.1 m), g = 9.81, theta0 = 300 K, a neutral sounding of
// 300 K, a slip top with zero theta gradient, a Rayleigh layer on u, v and k (not theta) above 48 m.

#include "BoundaryConditions.H"
#include "ColumnGuess.H"
#include "ColumnSurface.H"
#include "ERF_MOSTUtils.H"
#include "Initializer.H"
#include "InflowProfile.H"
#include "SurfaceLayer.H"
#include "TestHelpers.H"
#include "TransportTestHelpers.H"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

using steer::BoundaryInputs;
using steer::FaceType;
using steer::InitOptions;
using CS = steer::InitOptions::ColumnStability;
using steer::trtest::tol;

struct Column
{
    steer::Inputs in;
    InitOptions io;
    steer::SteadyOptions so;
    BoundaryInputs bin;
    steer::SurfaceLayerOptions surf;
    steer::ClosureOptions copt;
    steer::ForcingOptions fopt;
    Column ()
    {
        in.mesh.n_cell = amrex::IntVect(4, 4, 64);
        in.mesh.prob_lo = {0, 0, 0};
        in.mesh.prob_hi = {256, 256, 64};
        in.mesh.is_periodic = {1, 1, 0};
        in.mesh.max_grid_size = {4, 4};
        in.terrain.type = "flat";
        io.first_guess = InitOptions::FirstGuess::column;
        so.stage = steer::StageKind::simplec;
        bin.face = {FaceType::periodic, FaceType::periodic, FaceType::surface_layer, FaceType::periodic,
                    FaceType::periodic, FaceType::slip_wall};
        bin.inflow.kind = steer::InflowProfileOptions::Kind::log_law;
        bin.inflow.ustar = amrex::Real(0.4);
        bin.inflow.z0 = amrex::Real(0.1);
        bin.theta_ref.z = {0};
        bin.theta_ref.theta = {300};
        bin.rayleigh_zdamp = 48;
        bin.rayleigh_dampcoef = amrex::Real(0.05);
        bin.rayleigh_fields = {true, true, true, false, true};
        surf.z0 = amrex::Real(0.1);
        fopt.pressure_gradient = {amrex::Real(2.5e-3), 0, 0};
        fopt.buoyancy.gravity = amrex::Real(9.81);
        fopt.buoyancy.theta0 = 300;
    }
    void length (double L, double t, double dt)
    {
        io.column_stability = CS::mol;
        io.column_mol = static_cast<amrex::Real>(L);
        io.column_time = static_cast<amrex::Real>(t);
        io.column_dt = static_cast<amrex::Real>(dt);
    }
    steer::ColumnGuessResult run () const { return steer::run_column_guess(in, io, so, bin, surf, true, copt, fopt); }
};

bool mentions (const std::vector<std::string>& err, const std::string& what)
{
    for (const auto& e : err) { if (e.find(what) != std::string::npos) { return true; } }
    return false;
}

constexpr double kappa = 0.41, g = 9.81, theta0 = 300;

// The column's heat content above the sounding, sum((theta - 300) dz) over the 1 m layers (the table's centres).
double heat_content (const steer::ColumnGuessResult& r)
{
    double h = 0;
    for (std::size_t i = 1; i < static_cast<std::size_t>(r.theta.size()); ++i) { h += static_cast<double>(r.theta[i]) - 300.0; }
    return h;
}

// The Obukhov length of a result's surface, -u*^3 theta0 / (kappa g q).
double length_of (const steer::ColumnGuessResult& r)
{
    const double us = static_cast<double>(r.ustar);
    return -us * us * us * theta0 / (kappa * g * static_cast<double>(r.heat_flux));
}

} // namespace

// MOST for a given L against the closed form: u* = kappa U1 / (ln - psi_m(z1/L)) with ERF's psi_m, and the flux gives L
// back, L = -u*^3 theta0 / (kappa g q); the flux surface (column_surface_most_flux) solved for that flux finds the same
// 1/L. |z1/L| >= 100 is refused.
TEST(ColumnSurface, LengthMatchesTheClosedForm)
{
    const double z1 = 7.8, z0 = 0.1, U1 = 4, lz = std::log((z1 + z0) / z0);
    for (const double L : {-500.0, -50.0, -5.0, 30.0, 300.0}) {
        double us = 0, ts = 0, q = 0;
        ASSERT_TRUE(steer::column_surface_most_length(kappa, z0, z1, U1, 1.0 / L, g, theta0, 0, false, {}, us, ts, q)) << L;
        const double pm = static_cast<double>(similarity_funs{}.calc_psi_m(static_cast<amrex::Real>(z1 / L)));
        EXPECT_NEAR(us, kappa * U1 / (lz - pm), tol(1e-12, 1e-6) * us) << L;
        EXPECT_NEAR(ts, -q / us, 1e-15) << L;
        EXPECT_NEAR(-us * us * us * theta0 / (kappa * g * q), L, 1e-12 * std::abs(L)) << L;
        EXPECT_EQ(q > 0, L < 0) << L;   // unstable: upward flux
        double us2 = 0, ts2 = 0, il2 = 0;
        ASSERT_TRUE(steer::column_surface_most_flux(kappa, z0, z1, U1, q, g, theta0, 0, false, {}, us2, ts2, il2)) << L;
        EXPECT_NEAR(1.0 / il2, L, tol(1e-7, 1e-4) * std::abs(L)) << L;
    }
    double us = 0, ts = 0, q = 0;
    EXPECT_FALSE(steer::column_surface_most_length(kappa, z0, z1, U1, 1.0 / 0.078, g, theta0, 0, false, {}, us, ts, q));
    EXPECT_FALSE(steer::column_surface_most_length(kappa, z0, z1, U1, -1.0 / 0.078, g, theta0, 0, false, {}, us, ts, q));
    EXPECT_TRUE(steer::column_surface_most_length(kappa, z0, z1, U1, 1.0 / 0.079, g, theta0, 0, false, {}, us, ts, q));
}

// The march keeps L: the final 1/L is the input's, the final flux and u* give L back, and the column warms (L < 0, the
// first cell warmer than the second) or cools (L > 0). One step of 10 s from the log-law start (u* = 0.4 m/s, so the
// first cell's wind is U1 = 0.4/kappa ln((0.5 + 0.1)/0.1)): the heat content is q dt with q the closed form's for that
// U1 and L, to round-off (the flux enters the first cell as given; the implicit diffusion conserves sum(theta dz)).
TEST(ColumnFixedLength, MarchKeepsTheLength)
{
    for (const double L : {-50.0, 100.0}) {
        Column c;
        c.length(L, 3600, 10);
        ASSERT_TRUE(steer::check_init_options(c.io).empty());
        ASSERT_TRUE(steer::check_column_guess(c.io, c.so, c.fopt, c.bin, c.surf, true).empty());
        const auto r = c.run();
        EXPECT_FALSE(r.steady);
        EXPECT_EQ(r.iterations, 360);
        EXPECT_EQ(r.inv_L, static_cast<amrex::Real>(1.0 / L));
        EXPECT_NEAR(length_of(r), L, tol(1e-9, 1e-4) * std::abs(L)) << L;
        const double h = heat_content(r);
        if (L < 0) {
            EXPECT_GT(r.heat_flux, 0);
            EXPECT_GT(r.theta[1], r.theta[2]);
            EXPECT_GT(h, 0);
        } else {
            EXPECT_LT(r.heat_flux, 0);
            EXPECT_LT(r.theta[1], r.theta[2]);
            EXPECT_LT(h, 0);
        }
        Column o = c;
        o.io.column_time = 10;
        const auto r1 = o.run();
        EXPECT_EQ(r1.iterations, 1);
        const double z1 = 0.5, z0 = 0.1, U1 = 0.4 / kappa * std::log((z1 + z0) / z0);
        double us = 0, ts = 0, q = 0;
        ASSERT_TRUE(steer::column_surface_most_length(kappa, z0, z1, U1, 1.0 / L, g, theta0, 0, false, {}, us, ts, q));
        EXPECT_NEAR(heat_content(r1), q * 10, tol(1e-9 * std::abs(q * 10), 1e-3)) << L;
    }
}

// The held finish with a given L, and with a given flux: theta is the marched theta (bit for bit, as with
// surface_cooling), the wind moves on to a steady state, and the surface keeps L (or the flux) with u* from the held
// column's wind.
TEST(ColumnFixedLength, HoldKeepsThetaAndTheSurface)
{
    Column a;
    a.length(-50, 600, 10);   // 10 min: the wind is still adjusting when theta is held
    const auto ra = a.run();
    Column b = a;
    b.io.column_finish = InitOptions::ColumnFinish::hold_theta;
    ASSERT_TRUE(steer::check_init_options(b.io).empty());
    const auto rb = b.run();
    EXPECT_TRUE(rb.steady);
    EXPECT_GT(rb.hold_steps, 0);
    EXPECT_EQ(rb.iterations, ra.iterations + rb.hold_steps);
    ASSERT_EQ(rb.theta.size(), ra.theta.size());
    double du = 0;
    for (std::size_t i = 1; i < static_cast<std::size_t>(ra.theta.size()); ++i) {
        EXPECT_EQ(rb.theta[i], ra.theta[i]) << i;
        du = std::max(du, std::abs(static_cast<double>(rb.u[i] - ra.u[i])));
    }
    EXPECT_GT(du, 1e-3);
    EXPECT_EQ(rb.inv_L, ra.inv_L);
    EXPECT_NEAR(length_of(rb), -50, tol(1e-9, 1e-4) * 50);
    const double z1 = 0.5, z0 = 0.1, lz = std::log((z1 + z0) / z0);
    const double pm = static_cast<double>(similarity_funs{}.calc_psi_m(static_cast<amrex::Real>(z1 / -50.0)));
    const double U1 = std::hypot(static_cast<double>(rb.u[1]), static_cast<double>(rb.v[1]));
    EXPECT_NEAR(static_cast<double>(rb.ustar), kappa * U1 / (lz - pm), tol(1e-9, 1e-4) * static_cast<double>(rb.ustar));
    // the given flux
    Column f;
    f.io.column_stability = CS::heat_flux;
    f.surf.stability = steer::SurfaceLayerOptions::Stability::heat_flux;
    f.surf.heat_flux = amrex::Real(0.05);
    f.io.column_time = 3600;
    f.io.column_dt = 10;
    const auto rf = f.run();
    Column h = f;
    h.io.column_finish = InitOptions::ColumnFinish::hold_theta;
    ASSERT_TRUE(steer::check_init_options(h.io).empty());
    const auto rh = h.run();
    EXPECT_TRUE(rh.steady);
    EXPECT_GT(rh.hold_steps, 0);
    for (std::size_t i = 1; i < static_cast<std::size_t>(rf.theta.size()); ++i) { EXPECT_EQ(rh.theta[i], rf.theta[i]) << i; }
    EXPECT_NEAR(static_cast<double>(rh.heat_flux), 0.05, tol(1e-15, 1e-9));
}

// amrTerrain's unstable step: L = -200 m marched for an hour and held, with a target wind and the 3-D surface taking
// the column's flux. A Coriolis-driven column (f at 45 N, G = 8 m/s, no Rayleigh layer on u and v): the held column
// keeps L and has 5 m/s along x at 40.5 m (a cell centre) to 1e-4.
TEST(ColumnFixedLength, HeldLengthWithATargetWind)
{
    Column c;
    c.bin.rayleigh_fields = {false, false, false, false, true};
    c.fopt.pressure_gradient = {0, 0, 0};
    c.fopt.coriolis.enabled = true;
    c.fopt.coriolis.latitude = 45;
    c.fopt.coriolis.geostrophic = true;
    c.fopt.coriolis.ug = 8;
    c.surf.stability = steer::SurfaceLayerOptions::Stability::heat_flux;
    c.length(-200, 3600, 10);
    c.io.column_finish = InitOptions::ColumnFinish::hold_theta;
    c.io.column_target_u = 5;
    c.io.column_target_height = amrex::Real(40.5);
    ASSERT_TRUE(steer::check_init_options(c.io).empty());
    ASSERT_TRUE(steer::check_column_guess(c.io, c.so, c.fopt, c.bin, c.surf, true).empty());
    const auto r = c.run();
    EXPECT_TRUE(r.steady);
    EXPECT_GT(r.target_iterations, 1);
    EXPECT_EQ(r.inv_L, static_cast<amrex::Real>(1.0 / -200.0));
    EXPECT_NEAR(length_of(r), -200, tol(1e-9, 1e-4) * 200);
    EXPECT_GT(r.heat_flux, 0);
    ASSERT_NEAR(static_cast<double>(r.z[41]), 40.5, 1e-12);
    EXPECT_NEAR(static_cast<double>(r.u[41]), 5.0, tol(5e-4, 1e-3));
    EXPECT_NEAR(static_cast<double>(r.v[41]), 0.0, tol(5e-4, 1e-3));
}

// The inputs: a marched fixed L is accepted, its bulk Richardson bounds have no effect, and a 3-D run with
// bc.surface_stability = heat_flux needs the held finish. An L that puts the first
// cell centre beyond |z/L| = 100 stops the run at the first step, naming init.column_mol: the input check already
// refuses |L| < 1 m, so a deck meets this only with a first cell centre above 100 m; the test calls the column directly
// (0.5 m, L = 0.004 m).
TEST(ColumnFixedLength, InputChecks)
{
    Column c;
    c.length(-50, 600, 10);
    c.io.given = {"column_rib_max"};
    EXPECT_TRUE(mentions(steer::check_column_guess(c.io, c.so, c.fopt, c.bin, c.surf, true),
                         "init.column_rib_max has no effect with init.column_time > 0 and init.column_stability = mol"));
    c.io.given = {};
    // a 3-D run on the column's flux takes it from the held column only
    c.surf.stability = steer::SurfaceLayerOptions::Stability::heat_flux;
    EXPECT_TRUE(mentions(steer::check_column_guess(c.io, c.so, c.fopt, c.bin, c.surf, true),
                         "init.column_mol with init.column_time > 0 and bc.surface_stability = heat_flux needs init.column_finish"));
    c.io.column_finish = InitOptions::ColumnFinish::hold_theta;
    EXPECT_FALSE(mentions(steer::check_column_guess(c.io, c.so, c.fopt, c.bin, c.surf, true), "init.column_finish"));
    c.io.column_finish = InitOptions::ColumnFinish::none;
    c.surf.stability = steer::SurfaceLayerOptions::Stability::neutral;
    c.io.column_mol = amrex::Real(0.004);
    std::string m = "no abort";
    try { (void)c.run(); } catch (const std::exception& e) { m = e.what(); }
    EXPECT_NE(m.find("init.column_mol = 0.004 m puts the first cell centre"), std::string::npos) << m;
    c.io.column_mol = amrex::Real(0.006);
    EXPECT_NO_THROW((void)c.run());
}

// The held finish over an inversion: 128 layers of 3.125 m to 400 m, f at 45 N and G = 8 m/s (no Rayleigh layer),
// theta 300 K to 200 m, 305 K at 250 m and then 0.003 K/m; the surface warmed (L = -200 m) or at a surface temperature
// 2 K above the sounding, marched for 3 h and held. The held steps grow to 1e5 s; with k production from the wind at
// the start of each step both stalled at the inversion (the change near 0.1). Both now reach the stop tolerance, and
// theta stays the marched theta.
TEST(ColumnFixedLength, HoldOverAnInversion)
{
    for (const bool given_L : {true, false}) {
        Column c;
        c.in.mesh.n_cell = amrex::IntVect(4, 4, 128);
        c.in.mesh.prob_hi = {50, 50, 400};
        c.bin.rayleigh_dampcoef = 0;
        c.bin.rayleigh_fields = {false, false, false, false, false};
        c.bin.theta_ref.z = {0, 200, 250, 400};
        c.bin.theta_ref.theta = {300, 300, 305, amrex::Real(305.45)};
        c.bin.zhi_theta_grad = amrex::Real(0.003);
        c.fopt.pressure_gradient = {0, 0, 0};
        c.fopt.coriolis.enabled = true;
        c.fopt.coriolis.latitude = 45;
        c.fopt.coriolis.geostrophic = true;
        c.fopt.coriolis.ug = 8;
        if (given_L) {
            c.length(-200, 10800, 10);
        } else {
            c.io.column_stability = CS::surface_temperature;
            c.io.column_surface_theta = 302;
            c.io.column_time = 10800;
            c.io.column_dt = 10;
        }
        const auto ra = c.run();
        c.io.column_finish = InitOptions::ColumnFinish::hold_theta;
        ASSERT_TRUE(steer::check_init_options(c.io).empty());
        ASSERT_TRUE(steer::check_column_guess(c.io, c.so, c.fopt, c.bin, c.surf, true).empty());
        steer::ColumnGuessResult rb;
        std::string m = "no abort";
        try { rb = c.run(); } catch (const std::exception& e) { m = e.what(); }
        ASSERT_EQ(m, "no abort") << given_L;
        EXPECT_TRUE(rb.steady) << given_L;
        EXPECT_GT(rb.hold_steps, 0) << given_L;
        for (std::size_t i = 1; i < static_cast<std::size_t>(ra.theta.size()); ++i) { EXPECT_EQ(rb.theta[i], ra.theta[i]) << i; }
    }
}

// The held finish on a strongly cooled surface: the GABLS1 column of Tests/Canonical_RANS/Column_Cooling with the
// surface cooled at -2 K/h for 1 h (L about 70 m) and at -0.5 K/h for 9 h, then held. With S^2 from the step's new wind
// and held steps of up to 1e5 s both cycled near a change of 1e-4 and stopped; with the held step capped at 1e4 s they
// converge. theta stays the marched theta.
TEST(ColumnFixedLength, HoldOnAStronglyCooledSurface)
{
    for (const auto& [rate, t] : {std::pair<double, double>{-2.0, 3600.0}, std::pair<double, double>{-0.5, 32400.0}}) {
        Column c;
        c.in.mesh.n_cell = amrex::IntVect(4, 4, 128);
        c.in.mesh.prob_hi = {50, 50, 400};
        c.bin.theta_ref.z = {0, 100, 400};
        c.bin.theta_ref.theta = {265, 265, 268};
        c.bin.zhi_theta_grad = amrex::Real(0.01);
        c.bin.rayleigh_zdamp = 0;
        c.bin.rayleigh_dampcoef = 0;
        c.bin.rayleigh_fields = {false, false, false, false, false};
        c.bin.inflow.kappa = amrex::Real(0.4);
        c.surf.kappa = amrex::Real(0.4);
        c.copt.kappa = amrex::Real(0.4);
        c.fopt.pressure_gradient = {0, 0, 0};
        c.fopt.buoyancy.theta0 = amrex::Real(263.5);
        c.fopt.coriolis.enabled = true;
        c.fopt.coriolis.latitude = amrex::Real(72.6);
        c.fopt.coriolis.geostrophic = true;
        c.fopt.coriolis.ug = 8;
        c.io.column_stability = CS::surface_cooling;
        c.io.column_surface_theta = 265;
        c.io.column_cooling_rate = static_cast<amrex::Real>(rate);
        c.io.column_time = static_cast<amrex::Real>(t);
        c.io.column_dt = 10;
        const auto ra = c.run();
        c.io.column_finish = InitOptions::ColumnFinish::hold_theta;
        steer::ColumnGuessResult rb;
        std::string m = "no abort";
        try { rb = c.run(); } catch (const std::exception& e) { m = e.what(); }
        ASSERT_EQ(m, "no abort") << rate;
        EXPECT_TRUE(rb.steady) << rate;
        EXPECT_GT(rb.inv_L, 0) << rate;
        for (std::size_t i = 1; i < static_cast<std::size_t>(ra.theta.size()); ++i) { EXPECT_EQ(rb.theta[i], ra.theta[i]) << i; }
    }
}
