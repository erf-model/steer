// The cooled surface of the time-marching column (init.column_stability = surface_cooling, ColumnGuess.H), the held
// finish (init.column_finish = hold_theta) and the search for the cooling rate that gives an Obukhov length
// (init.column_mol, ColumnCooling.H), alone and with a target wind.

#include "BoundaryConditions.H"
#include "ColumnCooling.H"
#include "ColumnGuess.H"
#include "ERF_MOSTUtils.H"
#include "Initializer.H"
#include "InflowProfile.H"
#include "SurfaceLayer.H"
#include "TestHelpers.H"
#include "TransportTestHelpers.H"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <string>
#include <utility>
#include <vector>

namespace {

using steer::BoundaryInputs;
using steer::FaceType;
using steer::InitOptions;
using CS = steer::InitOptions::ColumnStability;
using steer::trtest::tol;

// The force-driven column of test_ColumnMarching.cpp: 64 x 1 m layers over flat ground (z0 = 0.1 m), buoyancy on
// (g = 9.81, theta0 = 300 K), a neutral sounding of 300 K, a slip top with zero theta gradient and a Rayleigh layer on
// u, v and k (not theta) above 48 m.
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
    //! surface_cooling at rate (K/h) from 300 K, marched to t in steps of dt
    void cooling (double rate, double t, double dt)
    {
        io.column_stability = CS::surface_cooling;
        io.column_surface_theta = 300;
        io.column_cooling_rate = static_cast<amrex::Real>(rate);
        io.given = {"column_cooling_rate"};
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

constexpr double kappa = 0.41;

// A stand-in for the held column's L(rate) (amrTerrain's test model): a power of the rate that collapses steeply near
// 0.62 K/h, as a stable column does (-0.25 K/h: 329 m, -0.46 K/h: 194 m, -0.82 K/h: 10 m).
double model_L (double rate)
{
    const double a = -rate;
    return 329.0 * std::pow(0.25 / a, 0.85) / (1.0 + std::exp((a - 0.62) / 0.025));
}

struct Recorder
{
    std::vector<std::pair<double, steer::CoolingTry>> calls;
    double collapse_at = std::numeric_limits<double>::infinity();   // |rate| beyond which a try collapses
    steer::CoolingTry operator() (double rate)
    {
        steer::CoolingTry t;
        if (-rate > collapse_at) { t.collapsed = true; } else { t.L = model_L(rate); }
        calls.emplace_back(rate, t);
        return t;
    }
};

} // namespace

// The search reaches the length within 2 %, the accepted try is the last one run, and once both signs of ln(L / L_t)
// are seen every try lies inside the bracket (regula falsi in ln(-rate)). The tries are bounded by this search's
// (3, 4, 10, 9): bisection in the bracket takes 6, 5, 10, 11, regula falsi without the Illinois halving 3, 4, 19, 11,
// and fixed ln 1.25 steps before the bracket 3, 4, 7, 10.
TEST(FindCoolingRate, ReachesTheLengthInsideTheBracket)
{
    const std::pair<double, int> cases[] = {{400.0, 3}, {250.0, 4}, {100.0, 10}, {30.0, 9}};
    for (const auto& [target, max_tries] : cases) {
        Recorder rec;
        const auto s = steer::find_cooling_rate([&] (double r) { return rec(r); }, target);
        ASSERT_TRUE(s.ok) << target << " " << s.message;
        EXPECT_LT(s.rate, 0);
        EXPECT_LT(std::abs(s.L / target - 1), 0.02) << target;
        EXPECT_EQ(rec.calls.back().first, s.rate);
        EXPECT_EQ(rec.calls.back().second.L, s.L);
        EXPECT_EQ(s.tries, static_cast<int>(rec.calls.size()));
        EXPECT_LE(s.tries, max_tries) << target;
        std::vector<double> xs, fs;
        for (const auto& [r, t] : rec.calls) { xs.push_back(std::log(-r)); fs.push_back(std::log(t.L / target)); }
        for (std::size_t k = 2; k < xs.size(); ++k) {
            double pos = -1e300, neg = 1e300;
            bool have_pos = false, have_neg = false;
            for (std::size_t j = 0; j < k; ++j) {
                if (fs[j] > 0) { pos = std::max(pos, xs[j]); have_pos = true; }
                else { neg = std::min(neg, xs[j]); have_neg = true; }
            }
            if (have_pos && have_neg) {
                EXPECT_GE(xs[k], pos) << target << " try " << k;
                EXPECT_LE(xs[k], neg) << target << " try " << k;
            }
        }
    }
}

// A try past the collapse (no MOST solution) is a short end of the bracket with no value: the search bisects towards
// it and still reaches a length just above the collapse (15 m: about 0.73 K/h, collapse beyond 0.75 K/h).
TEST(FindCoolingRate, BisectsTowardsACollapse)
{
    Recorder rec;
    rec.collapse_at = 0.75;
    const auto s = steer::find_cooling_rate([&] (double r) { return rec(r); }, 15.0);
    ASSERT_TRUE(s.ok) << s.message;
    EXPECT_LT(std::abs(s.L / 15.0 - 1), 0.02);
    EXPECT_FALSE(rec.calls.back().second.collapsed);
    bool any_collapse = false;
    for (const auto& c : rec.calls) { any_collapse = any_collapse || c.second.collapsed; }
    EXPECT_TRUE(any_collapse);
    // a length below what the column reaches before it collapses (L >= 181 m below 0.5 K/h): the search names the
    // smallest L it reached
    Recorder floor;
    floor.collapse_at = 0.5;
    const auto f = steer::find_cooling_rate([&] (double r) { return floor(r); }, 100.0);
    EXPECT_FALSE(f.ok);
    EXPECT_NE(f.message.find("more stable than this column reaches: its smallest L is about 18"), std::string::npos)
        << f.message;
    EXPECT_LE(f.tries, 25);
    // collapsed everywhere: the rate weakens by halves until it leaves the range
    const auto all = steer::find_cooling_rate([] (double) { steer::CoolingTry t; t.collapsed = true; return t; }, 100.0);
    EXPECT_FALSE(all.ok);
    EXPECT_NE(all.message.find("outside"), std::string::npos) << all.message;
}

// A length that falls steeply and then levels off towards 50 m (ln L convex in ln(-rate)): regula falsi keeps landing
// on the short side, and the Illinois halving of the long end's f is what moves it. 6 tries for 52, 53 and 56 m; 16,
// 18 and 16 without the halving.
TEST(FindCoolingRate, IllinoisOnAConvexLength)
{
    auto L = [] (double r) { const double d = std::log(-r / 0.25); return 50.0 + 250.0 * std::exp(-10.0 * d); };
    for (const double target : {52.0, 53.0, 56.0}) {
        const auto s = steer::find_cooling_rate([&] (double r) { steer::CoolingTry t; t.L = L(r); return t; }, target);
        ASSERT_TRUE(s.ok) << target << ": " << s.message;
        EXPECT_LT(std::abs(s.L / target - 1.0), 0.02) << target;
        EXPECT_LE(s.tries, 7) << target;
    }
}

// A try that is neutral or unstable (the surface not yet cooler than the air) means cool more: below 0.5 K/h the model
// column is unstable, above it L = 40 / (a - 0.5) m. L = 100 m is at 0.9 K/h.
TEST(FindCoolingRate, CoolsMoreAfterAnUnstableTry)
{
    auto L = [] (double r) { const double a = -r; return a > 0.5 ? 40.0 / (a - 0.5) : -100.0; };
    const auto s = steer::find_cooling_rate([&] (double r) { steer::CoolingTry t; t.L = L(r); return t; }, 100.0);
    ASSERT_TRUE(s.ok) << s.message;
    EXPECT_NEAR(s.rate, -0.9, 0.9 * 0.02);
    const auto neutral = steer::find_cooling_rate([] (double r) {
        steer::CoolingTry t; t.L = -r > 1.0 ? 60.0 : std::numeric_limits<double>::infinity(); return t; }, 60.0);
    ASSERT_TRUE(neutral.ok) << neutral.message;
    EXPECT_LT(neutral.rate, -1.0);
}

// A length whose rate is just inside the range, 0.0012 K/h with L = 300 (0.25 / a)^0.7 m: the step down from the
// first tries passes 0.001 K/h, and the search tries the limit itself before giving up. Every try stays in the range.
TEST(FindCoolingRate, TriesTheRangeLimit)
{
    auto L = [] (double r) { return 300.0 * std::pow(0.25 / -r, 0.7); };
    const double target = L(-0.0012);
    double lo = 1e9, hi = 0;
    const auto s = steer::find_cooling_rate([&] (double r) {
        lo = std::min(lo, -r); hi = std::max(hi, -r); steer::CoolingTry t; t.L = L(r); return t; }, target);
    ASSERT_TRUE(s.ok) << s.message;
    EXPECT_NEAR(s.rate, -0.0012, 0.0012 * 0.03);
    EXPECT_GE(lo, 1e-3 * (1 - 1e-12));
    EXPECT_LE(hi, 10.0 * (1 + 1e-12));
}

// The failures: a length that needs a rate below 0.001 K/h, a column that is not stable at any rate (it cools to the
// 10 K/h limit), a column that goes from unstable straight to a collapse, the try limit.
TEST(FindCoolingRate, Failures)
{
    const auto far = steer::find_cooling_rate([] (double r) { steer::CoolingTry t; t.L = model_L(r); return t; }, 1e7);
    EXPECT_FALSE(far.ok);
    EXPECT_NE(far.message.find("outside"), std::string::npos) << far.message;
    const auto unstable = steer::find_cooling_rate([] (double) { steer::CoolingTry t; t.L = -50; return t; }, 100.0);
    EXPECT_FALSE(unstable.ok);
    EXPECT_NE(unstable.message.find("outside"), std::string::npos) << unstable.message;
    const auto gap = steer::find_cooling_rate([] (double r) {
        steer::CoolingTry t; if (-r > 0.6) { t.collapsed = true; } else { t.L = -50; } return t; }, 100.0);
    EXPECT_FALSE(gap.ok);
    EXPECT_NE(gap.message.find("no cooling rate gives a stable column"), std::string::npos) << gap.message;
    const auto few = steer::find_cooling_rate([] (double r) { steer::CoolingTry t; t.L = model_L(r); return t; }, 30.0, 0.02, 2);
    EXPECT_FALSE(few.ok);
    EXPECT_NE(few.message.find("in 2 tries"), std::string::npos) << few.message;
}

// surface_cooling: the surface temperature at the end is init.column_surface_theta + rate T / 3600 (rate in K/h), the
// flux is downward and the column cooled from below; the reported rate is the input's. MOST at the end:
// theta_1 - theta_s = theta* (ln - psi_h) / kappa with theta* = -q/u*.
TEST(ColumnCooling, SurfaceTemperatureFollowsTheRate)
{
    Column c;
    c.cooling(-2.0, 1800, 5);
    const auto r = c.run();
    EXPECT_FALSE(r.steady);
    EXPECT_EQ(r.iterations, 360);
    EXPECT_EQ(r.hold_steps, 0);
    EXPECT_EQ(r.cooling_tries, 0);
    EXPECT_EQ(r.cooling_rate, -2.0);
    EXPECT_NEAR(static_cast<double>(r.theta_surface), 299.0, tol(1e-12, 3e-5));
    EXPECT_LT(r.heat_flux, 0);
    EXPECT_LT(r.theta[1], r.theta[2]);
    EXPECT_GT(r.inv_L, 0);
    const double z1 = 0.5, z0 = 0.1, lz = std::log((z1 + z0) / z0), il = static_cast<double>(r.inv_L);
    const double ph = static_cast<double>(similarity_funs{}.calc_psi_h(static_cast<amrex::Real>(z1 * il)));
    EXPECT_NEAR(static_cast<double>(r.theta[1]) - static_cast<double>(r.theta_surface),
                -static_cast<double>(r.heat_flux) / static_cast<double>(r.ustar) / kappa * (lz - ph), tol(1e-6, 1e-3));
    // a warming rate warms the column from below
    Column w;
    w.cooling(2.0, 1800, 5);
    const auto rw = w.run();
    EXPECT_NEAR(static_cast<double>(rw.theta_surface), 301.0, tol(1e-12, 3e-5));
    EXPECT_GT(rw.heat_flux, 0);
    EXPECT_LT(rw.inv_L, 0);
}

// init.column_finish = hold_theta: theta and the surface temperature stay at the marched state (bit for bit), u, v and
// k are solved to steady state, and the surface is MOST's for the held theta_s at the end:
// u* = kappa U_1 / (ln - psi_m), theta_1 - theta_s = theta* (ln - psi_h) / kappa.
TEST(ColumnCooling, HoldThetaKeepsTheMarchedTheta)
{
    Column a;
    a.cooling(-2.0, 3600, 10);
    const auto ra = a.run();
    Column b = a;
    b.io.column_finish = InitOptions::ColumnFinish::hold_theta;
    const auto rb = b.run();
    EXPECT_TRUE(rb.steady);
    EXPECT_GT(rb.hold_steps, 0);
    EXPECT_EQ(rb.iterations, ra.iterations + rb.hold_steps);
    EXPECT_EQ(rb.theta_surface, ra.theta_surface);
    ASSERT_EQ(rb.theta.size(), ra.theta.size());
    double du = 0;
    for (std::size_t i = 1; i < static_cast<std::size_t>(ra.theta.size()); ++i) {
        EXPECT_EQ(rb.theta[i], ra.theta[i]) << i;
        du = std::max(du, std::abs(static_cast<double>(rb.u[i] - ra.u[i])));
    }
    EXPECT_GT(du, 1e-3);   // the wind has moved on from the marched state
    const double z1 = 0.5, z0 = 0.1, lz = std::log((z1 + z0) / z0), il = static_cast<double>(rb.inv_L);
    const double pm = static_cast<double>(similarity_funs{}.calc_psi_m(static_cast<amrex::Real>(z1 * il)));
    const double ph = static_cast<double>(similarity_funs{}.calc_psi_h(static_cast<amrex::Real>(z1 * il)));
    const double U1 = std::hypot(static_cast<double>(rb.u[1]), static_cast<double>(rb.v[1]));
    EXPECT_NEAR(static_cast<double>(rb.ustar), kappa * U1 / (lz - pm), tol(1e-9, 1e-4) * static_cast<double>(rb.ustar));
    EXPECT_NEAR(static_cast<double>(rb.theta[1]) - static_cast<double>(rb.theta_surface),
                -static_cast<double>(rb.heat_flux) / static_cast<double>(rb.ustar) / kappa * (lz - ph), tol(1e-6, 1e-3));
}

// init.column_mol with surface_cooling: the search finds a rate whose held column ends within 2 % of L = 100 m, and the
// accepted column is that rate's (the same deck with init.column_cooling_rate set to it gives the same table).
TEST(ColumnCooling, SearchReachesTheObukhovLength)
{
    Column c;
    c.cooling(-1.0, 3600, 10);
    c.io.column_cooling_rate = 0;
    c.io.given = {};
    c.io.column_mol = 100;
    c.io.column_finish = InitOptions::ColumnFinish::hold_theta;
    ASSERT_TRUE(steer::check_init_options(c.io).empty());
    const auto r = c.run();
    ASSERT_GT(r.inv_L, 0);
    EXPECT_LT(std::abs(1.0 / static_cast<double>(r.inv_L) / 100.0 - 1), 0.02) << 1.0 / static_cast<double>(r.inv_L);
    EXPECT_GE(r.cooling_tries, 2);
    EXPECT_LT(r.cooling_rate, 0);
    Column d;
    d.cooling(r.cooling_rate, 3600, 10);
    d.io.column_finish = InitOptions::ColumnFinish::hold_theta;
    const auto rd = d.run();
    EXPECT_EQ(rd.inv_L, r.inv_L);
    for (std::size_t i = 0; i < static_cast<std::size_t>(r.u.size()); ++i) {
        EXPECT_EQ(rd.u[i], r.u[i]) << i;
        EXPECT_EQ(rd.theta[i], r.theta[i]) << i;
    }
}

// The Obukhov length and a target wind together: a Coriolis-driven column (f at 45 N, G = 8 m/s, no Rayleigh layer on
// u and v) with the 3-D surface's flux taken from the column. Both are reached by the accepted column: L = 300 m within 2 %
// (this column's smallest L with the target is about 223 m),
// the wind at 40.5 m (a cell centre) within 1e-4 of 5 m/s along x.
TEST(ColumnCooling, ObukhovLengthAndTargetWindTogether)
{
    Column c;
    c.bin.rayleigh_fields = {false, false, false, false, true};
    c.fopt.pressure_gradient = {0, 0, 0};
    c.fopt.coriolis.enabled = true;
    c.fopt.coriolis.latitude = 45;
    c.fopt.coriolis.geostrophic = true;
    c.fopt.coriolis.ug = 8;
    c.surf.stability = steer::SurfaceLayerOptions::Stability::heat_flux;
    c.cooling(-1.0, 3600, 10);
    c.io.column_cooling_rate = 0;
    c.io.given = {};
    c.io.column_mol = 300;
    c.io.column_finish = InitOptions::ColumnFinish::hold_theta;
    c.io.column_target_u = 5;
    c.io.column_target_height = amrex::Real(40.5);
    ASSERT_TRUE(steer::check_init_options(c.io).empty());
    ASSERT_TRUE(steer::check_column_guess(c.io, c.so, c.fopt, c.bin, c.surf, true).empty());
    const auto r = c.run();
    EXPECT_LT(std::abs(1.0 / static_cast<double>(r.inv_L) / 300.0 - 1), 0.02) << 1.0 / static_cast<double>(r.inv_L);
    EXPECT_GT(r.target_iterations, 1);
    // the table's row 41 is the cell centre 40.5 m (row 0 is the ground)
    ASSERT_NEAR(static_cast<double>(r.z[41]), 40.5, 1e-12);
    EXPECT_NEAR(static_cast<double>(r.u[41]), 5.0, tol(5e-4, 1e-3));
    EXPECT_NEAR(static_cast<double>(r.v[41]), 0.0, tol(5e-4, 1e-3));
    EXPECT_LT(r.heat_flux, 0);
    // Each try starts from the deck's forcing: a run with the rate found and the same target gives the same column.
    Column d;
    d.bin = c.bin; d.fopt = c.fopt; d.surf = c.surf;
    d.cooling(r.cooling_rate, 3600, 10);
    d.io.column_finish = InitOptions::ColumnFinish::hold_theta;
    d.io.column_target_u = 5;
    d.io.column_target_height = amrex::Real(40.5);
    const auto rd = d.run();
    EXPECT_EQ(rd.inv_L, r.inv_L);
    EXPECT_EQ(rd.heat_flux, r.heat_flux);
    for (std::size_t i = 0; i < static_cast<std::size_t>(r.u.size()); ++i) {
        EXPECT_EQ(rd.u[i], r.u[i]) << i;
        EXPECT_EQ(rd.v[i], r.v[i]) << i;
    }
}

// The inputs.
TEST(ColumnCooling, InputChecks)
{
    InitOptions io;
    io.first_guess = InitOptions::FirstGuess::column;
    io.column_stability = CS::surface_cooling;
    io.column_surface_theta = 300;
    io.column_cooling_rate = -1;
    io.given = {"column_cooling_rate"};
    io.column_time = 3600;
    EXPECT_TRUE(steer::check_init_options(io).empty());
    // the rate: finite and non-zero when given
    io.column_cooling_rate = 0;
    EXPECT_TRUE(mentions(steer::check_init_options(io), "init.column_cooling_rate = 0"));
    {
        const steer::test::ScopedNoInvalidTrap no_trap;
        io.column_cooling_rate = std::numeric_limits<amrex::Real>::quiet_NaN();
        EXPECT_TRUE(mentions(steer::check_init_options(io), "init.column_cooling_rate"));
    }
    io.column_cooling_rate = -1;
    // marching only
    io.column_time = 0;
    EXPECT_TRUE(mentions(steer::check_init_options(io), "surface_cooling needs init.column_time > 0"));
    io.column_time = 3600;
    // a starting surface temperature
    io.column_surface_theta = 0;
    EXPECT_TRUE(mentions(steer::check_init_options(io), "surface_cooling needs init.column_surface_theta > 0"));
    io.column_surface_theta = 300;
    // one of the rate and the length
    io.column_mol = 50;
    EXPECT_TRUE(mentions(steer::check_init_options(io), "needs one of init.column_cooling_rate"));
    io.given = {};
    io.column_cooling_rate = 0;
    io.column_mol = 0;
    EXPECT_TRUE(mentions(steer::check_init_options(io), "needs one of init.column_cooling_rate"));
    // the length: stable, with the held finish
    io.column_mol = -50;
    io.column_finish = InitOptions::ColumnFinish::hold_theta;
    EXPECT_TRUE(mentions(steer::check_init_options(io), "must be > 0 (stable)"));
    io.column_mol = 50;
    EXPECT_TRUE(steer::check_init_options(io).empty());
    io.column_finish = InitOptions::ColumnFinish::none;
    EXPECT_TRUE(mentions(steer::check_init_options(io), "init.column_mol with init.column_stability = surface_cooling needs"));
    // the held finish: tolerance, limit and target wind allowed; a temperature surface; the wall k fixed
    io.column_finish = InitOptions::ColumnFinish::hold_theta;
    io.given = {"column_tol", "column_max_iterations"};
    io.column_target_u = 5;
    io.column_target_height = 10;
    EXPECT_TRUE(steer::check_init_options(io).empty());
    io.column_finish = InitOptions::ColumnFinish::none;
    io.column_mol = 0;
    io.column_cooling_rate = -1;
    io.given = {"column_cooling_rate", "column_tol"};
    const auto e = steer::check_init_options(io);
    EXPECT_TRUE(mentions(e, "init.column_tol has no effect with init.column_time > 0"));
    EXPECT_TRUE(mentions(e, "need init.column_finish = hold_theta"));
    io.column_target_u = 0;
    io.column_target_height = 0;
    io.given = {"column_cooling_rate"};
    io.column_finish = InitOptions::ColumnFinish::hold_theta;
    io.column_wall_k = InitOptions::ColumnWallK::solved;
    EXPECT_TRUE(mentions(steer::check_init_options(io), "init.column_wall_k = solved with init.column_finish = hold_theta"));
    io.column_wall_k = InitOptions::ColumnWallK::fixed;
    InitOptions h;
    h.first_guess = InitOptions::FirstGuess::column;
    h.column_time = 3600;
    h.column_finish = InitOptions::ColumnFinish::hold_theta;
    // the held finish needs a non-neutral surface: the neutral mol is refused, a fixed L or a flux accepted
    EXPECT_TRUE(mentions(steer::check_init_options(h), "init.column_finish = hold_theta with the neutral surface"));
    h.column_mol = -200;
    EXPECT_FALSE(mentions(steer::check_init_options(h), "init.column_finish"));
    h.column_mol = 0;
    h.column_stability = InitOptions::ColumnStability::heat_flux;
    EXPECT_FALSE(mentions(steer::check_init_options(h), "init.column_finish"));
    h.column_stability = InitOptions::ColumnStability::mol;
    h.column_time = 0;
    h.given = {"column_finish"};
    EXPECT_TRUE(mentions(steer::check_init_options(h), "init.column_finish has no effect without init.column_time > 0"));
    // the rate with another surface
    InitOptions o;
    o.first_guess = InitOptions::FirstGuess::column;
    o.column_cooling_rate = -1;
    o.given = {"column_cooling_rate"};
    EXPECT_TRUE(mentions(steer::check_init_options(o), "init.column_cooling_rate has no effect with this init.column_stability"));
    o.first_guess = InitOptions::FirstGuess::profile;
    EXPECT_TRUE(mentions(steer::check_init_options(o), "init.column_cooling_rate has no effect without init.first_guess = column"));

    // the 3-D surface: the column's flux, with the held finish and without bc.surface_heat_flux
    Column c;
    c.cooling(-1.0, 3600, 10);
    c.surf.stability = steer::SurfaceLayerOptions::Stability::heat_flux;
    EXPECT_TRUE(mentions(steer::check_column_guess(c.io, c.so, c.fopt, c.bin, c.surf, true), "needs init.column_finish = hold_theta"));
    c.io.column_finish = InitOptions::ColumnFinish::hold_theta;
    EXPECT_TRUE(steer::check_column_guess(c.io, c.so, c.fopt, c.bin, c.surf, true).empty());
    c.bin.given = {"surface_heat_flux"};
    EXPECT_TRUE(mentions(steer::check_column_guess(c.io, c.so, c.fopt, c.bin, c.surf, true),
                         "bc.surface_heat_flux with init.column_stability = surface_cooling"));
}
