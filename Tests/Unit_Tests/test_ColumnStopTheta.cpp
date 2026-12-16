// The stop of the unstable time-marching column at a first-cell theta (init.column_stop_theta, ColumnGuess.H): a fixed
// Obukhov length L < 0 (init.column_stability = mol), marched in steps of init.column_dt, the march ending at the start
// of the first step whose first-cell theta has reached the value, then theta held and u, v, k solved to steady state
// (init.column_finish = hold_theta). The column of test_ColumnFixedLength.cpp: 64 x 1 m layers over flat ground
// (z0 = 0.1 m), g = 9.81, theta0 = 300 K, a neutral sounding of 300 K, a slip top with zero theta gradient.

#include "BoundaryConditions.H"
#include "ColumnGuess.H"
#include "Initializer.H"
#include "InflowProfile.H"
#include "SurfaceLayer.H"
#include "TestHelpers.H"
#include "TransportTestHelpers.H"

#include <gtest/gtest.h>

#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <string>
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
        // the unstable held column the stop is for: L = -50 m, at most an hour in 10 s steps
        io.column_stability = CS::mol;
        io.column_mol = -50;
        io.column_time = 3600;
        io.column_dt = 10;
        io.column_finish = InitOptions::ColumnFinish::hold_theta;
    }
    // f at 45 N and G = 8 m/s along x, no Rayleigh layer on u and v, the 3-D surface on the column's flux
    // (test_ColumnFixedLength.cpp's target-wind column)
    void coriolis ()
    {
        bin.rayleigh_fields = {false, false, false, false, true};
        fopt.pressure_gradient = {0, 0, 0};
        fopt.coriolis.enabled = true;
        fopt.coriolis.latitude = 45;
        fopt.coriolis.geostrophic = true;
        fopt.coriolis.ug = 8;
        surf.stability = steer::SurfaceLayerOptions::Stability::heat_flux;   // the 3-D run takes the column's flux
    }
    void stop (double theta)
    {
        io.column_stop_theta = static_cast<amrex::Real>(theta);
        io.given = {"column_stop_theta"};
    }
    steer::ColumnGuessResult run () const { return steer::run_column_guess(in, io, so, bin, surf, true, copt, fopt); }
};

bool mentions (const std::vector<std::string>& err, const std::string& what)
{
    for (const auto& e : err) { if (e.find(what) != std::string::npos) { return true; } }
    return false;
}

std::string abort_of (const Column& c)
{
    std::string m = "no abort";
    try { (void)c.run(); } catch (const std::exception& e) { m = e.what(); }
    return m;
}

} // namespace

// The input: finite and > 0, with first_guess = column, a march (init.column_time > 0), an unstable fixed L
// (mol, init.column_mol < 0) and the held finish; each missing condition is named.
TEST(ColumnStopTheta, InputChecks)
{
    Column c;
    c.stop(300.5);
    EXPECT_TRUE(steer::check_init_options(c.io).empty());
    for (const double bad : {0.0, -1.0, std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity()}) {
        Column b;
        b.stop(bad);
        EXPECT_TRUE(mentions(steer::check_init_options(b.io), "init.column_stop_theta = ")) << bad;
    }
    const std::string needs_unstable = "init.column_stop_theta needs init.column_stability = mol with init.column_mol < 0";
    for (const double L : {100.0, 0.0}) {
        Column b;
        b.stop(300.5);
        b.io.column_mol = static_cast<amrex::Real>(L);
        EXPECT_TRUE(mentions(steer::check_init_options(b.io), needs_unstable)) << L;
    }
    {
        Column b;
        b.stop(300.5);
        b.io.column_stability = CS::heat_flux;
        b.io.column_mol = 0;
        EXPECT_TRUE(mentions(steer::check_init_options(b.io), needs_unstable));
    }
    {
        Column b;
        b.stop(300.5);
        b.io.column_finish = InitOptions::ColumnFinish::none;
        EXPECT_TRUE(mentions(steer::check_init_options(b.io), "init.column_stop_theta needs init.column_finish = hold_theta"));
    }
    {
        Column b;
        b.stop(300.5);
        b.io.column_time = 0;
        b.io.column_finish = InitOptions::ColumnFinish::none;
        EXPECT_TRUE(mentions(steer::check_init_options(b.io), "init.column_stop_theta has no effect without init.column_time > 0"));
    }
    {
        Column b;
        b.stop(300.5);
        b.io.first_guess = InitOptions::FirstGuess::profile;
        EXPECT_TRUE(mentions(steer::check_init_options(b.io), "init.column_stop_theta has no effect without init.first_guess = column"));
    }
}

// The stop is the first step at the value: the march ends at T, the start of the first step whose first-cell theta is
// at or above it. The column is then that of a run to init.column_time = T without the stop, value for value (the same
// steps and the same held finish), and a run to T - dt has its first cell below the value. The value is 60 % of the
// first cell's warming over 600 s.
TEST(ColumnStopTheta, StopIsTheFirstStepAtTheValue)
{
    Column p;
    p.io.column_time = 600;
    const auto r600 = p.run();
    const double stop = 300.0 + 0.6 * (static_cast<double>(r600.theta[1]) - 300.0);
    ASSERT_GT(stop, 300.0);

    Column c;
    c.stop(stop);
    ASSERT_TRUE(steer::check_init_options(c.io).empty());
    ASSERT_TRUE(steer::check_column_guess(c.io, c.so, c.fopt, c.bin, c.surf, true).empty());
    const auto r = c.run();
    EXPECT_TRUE(r.steady);
    EXPECT_GT(r.hold_steps, 0);
    EXPECT_GT(r.time, 0.0);
    EXPECT_LT(r.time, 600.0);
    EXPECT_EQ(r.march_steps * 10.0, r.time);
    EXPECT_GE(r.theta_first_cell_stop, stop);
    EXPECT_EQ(r.theta[1], static_cast<amrex::Real>(r.theta_first_cell_stop));   // the held theta is the marched theta

    Column a;
    a.io.column_time = static_cast<amrex::Real>(r.time);
    const auto ra = a.run();
    ASSERT_EQ(ra.z.size(), r.z.size());
    for (int i = 0; i < static_cast<int>(r.z.size()); ++i) {
        EXPECT_EQ(ra.u[i], r.u[i]) << i;
        EXPECT_EQ(ra.v[i], r.v[i]) << i;
        EXPECT_EQ(ra.theta[i], r.theta[i]) << i;
        EXPECT_EQ(ra.tke[i], r.tke[i]) << i;
    }
    EXPECT_EQ(ra.ustar, r.ustar);
    EXPECT_EQ(ra.heat_flux, r.heat_flux);

    Column b;
    b.io.column_time = static_cast<amrex::Real>(r.time - 10.0);
    const auto rb = b.run();
    EXPECT_LT(static_cast<double>(rb.theta[1]), stop);
}

// With a target wind (at 40.5 m, a cell centre, the column's own wind there after 1200 s; f at 45 N, G = 8 m/s): the forcing that reaches the
// target depends on the march's length, so the stop is found by bisection on the length, each length with its own
// target solve from the deck's forcing. The value is half the first cell's warming over 1200 s without the
// target (the deck's forcing; each adjustment scales the start's wind with the forcing, so the target's columns warm
// faster). The held column has the target wind to 1e-4, its first cell at or above the value, and a stop inside the
// march (here 0 < t_stop < 1200 s, printed); it is the column of a run to that time with the target (bit for bit, forcing included), and a run one step
// shorter has its first cell below the value.
TEST(ColumnStopTheta, StopWithATargetWind)
{
    Column p;
    p.coriolis();
    p.io.column_mol = -200;
    p.io.column_time = 1200;
    const auto r1200 = p.run();
    ASSERT_NEAR(static_cast<double>(r1200.z[41]), 40.5, 1e-12);
    p.io.column_target_u = r1200.u[41];   // the column's own wind at 40.5 m after 1200 s: a moderate forcing change
    p.io.column_target_v = r1200.v[41];
    p.io.column_target_height = amrex::Real(40.5);

    // Three stops (30, 50 and 70 % of the first cell's warming over 1200 s without the target), so that the bisection's
    // last try is below the value for some (the kept column is then marched again).
    for (const double frac : {0.3, 0.5, 0.7}) {
        const double stop = 300.0 + frac * (static_cast<double>(r1200.theta[1]) - 300.0);
        Column c = p;
        c.io.column_time = 3600;
        c.stop(stop);
        ASSERT_TRUE(steer::check_init_options(c.io).empty());
        ASSERT_TRUE(steer::check_column_guess(c.io, c.so, c.fopt, c.bin, c.surf, true).empty());
        const auto r = c.run();
        std::printf("StopWithATargetWind: t_stop %g s, first cell %.6f K (stop %.6f K), %d target solves\n", r.time,
                    r.theta_first_cell_stop, stop, r.stop_passes);
        EXPECT_TRUE(r.steady) << frac;
        EXPECT_GE(r.stop_passes, 2) << frac;
        EXPECT_GT(r.time, 10.0) << frac;
        EXPECT_LT(r.time, 3600.0) << frac;
        EXPECT_GE(r.theta_first_cell_stop, stop) << frac;
        EXPECT_EQ(r.theta[1], static_cast<amrex::Real>(r.theta_first_cell_stop)) << frac;
        ASSERT_NEAR(static_cast<double>(r.z[41]), 40.5, 1e-12);
        EXPECT_NEAR(static_cast<double>(r.u[41]), static_cast<double>(r1200.u[41]), tol(5e-4, 1e-3)) << frac;
        EXPECT_NEAR(static_cast<double>(r.v[41]), static_cast<double>(r1200.v[41]), tol(5e-4, 1e-3)) << frac;

        // the bisection's bracket: the kept column is a run to t_stop with the target and no stop, value for value,
        // and a run to t_stop - dt with the target has its first cell below the value
        Column a = p;
        a.io.column_time = static_cast<amrex::Real>(r.time);
        const auto ra = a.run();
        ASSERT_EQ(ra.z.size(), r.z.size());
        for (int i = 0; i < static_cast<int>(r.z.size()); ++i) {
            EXPECT_EQ(ra.u[i], r.u[i]) << frac << " " << i;
            EXPECT_EQ(ra.v[i], r.v[i]) << frac << " " << i;
            EXPECT_EQ(ra.theta[i], r.theta[i]) << frac << " " << i;
            EXPECT_EQ(ra.tke[i], r.tke[i]) << frac << " " << i;
        }
        EXPECT_EQ(ra.ug, r.ug) << frac;
        EXPECT_EQ(ra.vg, r.vg) << frac;
        Column b = p;
        b.io.column_time = static_cast<amrex::Real>(r.time - 10.0);
        const auto rb = b.run();
        EXPECT_LT(static_cast<double>(rb.theta[1]), stop) << frac;
    }
}

// A value the column has at t = 0 (the sounding's 300 K) or does not reach by init.column_time stops the run, naming
// init.column_stop_theta.
TEST(ColumnStopTheta, ValuesOutsideTheMarchStop)
{
    Column c;
    c.stop(300.0);
    EXPECT_NE(abort_of(c).find("init.column_stop_theta = 300 K is reached at t = 0"), std::string::npos) << abort_of(c);
    c.stop(400.0);
    const std::string m = abort_of(c);
    EXPECT_NE(m.find("at t = 3600 s (init.column_time) is below init.column_stop_theta = 400 K"), std::string::npos) << m;
}
