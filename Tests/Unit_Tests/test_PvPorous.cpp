// The porous PV array (PvPorous.H) on the PvTestHelpers.H mesh (16 x 8 x 20 cells of 1 m x 1 m x 0.1 m, periodic in x
// and y, one box or 4 x 4 cell boxes). The array: 2 rows 2.5 m apart of one table 2.8 m long, chord 1.2 m, tilt 30
// degrees, low edge at 0.53 m, facing west (azimuth 270: a wind along +x blows onto the low edge), centred on (8, 4):
// the slab is x in 5.5..10.5, y in 2.6..5.4, eta in 0.53..1.13 and holds 6.72 m^2 of panels, 0.8 m^2 per m^3.
//   - the table: its coefficients at the tabulated angles, linear between them and held outside them; the parser's
//     errors and the check of its geometry line against the inputs;
//   - the slab of the inputs: fixed, flat, turned, negative tilt, tracker;
//   - the cells' panel area against the closed form (plan share times height share), on flat and on sloping ground,
//     across the periodic seam, and the abort when the footprint leaves the domain;
//   - the sink: in a uniform wind the array's force is 1/2 A |U| (K_n u_n e_n + K_t u_t e_t, K_z |u_n|) with the
//     table's coefficients at the wind's angle, at tabulated angles and between them, for a turned array too; in a
//     sheared wind each face's term and its a_P coefficient against the closed form with the four-point means;
//   - heat: fixed, R_theta gains 2 alpha C_h max(|U|, 1e-3) (theta - theta_p) and the rows' a_P the rate;
//     energy_balance, each column's temperature is the root of its balance summed here, the same on one box and on
//     4 x 4 cell boxes, and without longwave the heat into the air is the absorbed light;
//   - the residual and implicit_rows carry the terms.
#include "ImplicitOperator.H"
#include "PvPorous.H"
#include "MassFlux.H"
#include "PvTestHelpers.H"
#include "TestHelpers.H"

#include <AMReX_ParallelDescriptor.H>

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <random>
#include <string>
#include <vector>

using namespace steer::pvtest;

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kRhoCp = 1.225 * 1004.5;
constexpr double kSigma = 5.670374419e-8;
constexpr double kArea = 6.72, kAlpha0 = 0.8;

bool has_error (const std::vector<std::string>& err, const std::string& what)
{
    return std::any_of(err.begin(), err.end(), [&] (const std::string& e) { return e.find(what) != std::string::npos; });
}

std::string abort_message (const std::function<void()>& f)
{
    try {
        f();
    } catch (const std::exception& e) {
        return e.what();
    }
    return {};
}

steer::PvOptions array_options (const std::string& mode = "none")
{
    steer::PvOptions o;
    o.type = steer::PvType::porous;
    o.type_name = "porous";
    o.rows = 2;
    o.pitch = 2.5;
    o.chord = 1.2;
    o.table_length = 2.8;
    o.tilt = 30;
    o.clearance = 0.53;
    o.azimuth = 270;
    o.center = {8, 4};
    o.porous_table = "table.txt";
    o.theta_mode_name = mode;
    o.theta_panel = 315;
    o.poa_irradiance = 800;
    o.absorptance = 0.9;
    o.efficiency = 0.2;
    o.emissivity = 0.85;
    o.given = {"type", "rows", "pitch", "chord", "table_length", "tilt", "clearance", "center", "azimuth", "porous_table"};
    return o;
}

// Three angles: K_n, K_t, K_z, C_h.
steer::PvPorousTable test_table ()
{
    steer::PvPorousTable t;
    t.tilt = 30; t.pitch = 2.5; t.chord = 1.2; t.clearance = 0.53;
    t.rows = {20, 4.0, 0.5, -2.0, 0.004,
              60, 1.0, 0.2, -0.5, 0.010,
              150, 3.0, 0.3, 1.5, 0.006};
    return t;
}

steer::PvPorousCoeff expected_coeff (double angle)
{
    const auto t = test_table().rows;
    auto row = [&] (int r) { return steer::PvPorousCoeff{static_cast<amrex::Real>(t[r * 5 + 1]), static_cast<amrex::Real>(t[r * 5 + 2]), static_cast<amrex::Real>(t[r * 5 + 3]), static_cast<amrex::Real>(t[r * 5 + 4])}; };
    if (angle <= 20) { return row(0); }
    if (angle >= 150) { return row(2); }
    const int a = angle < 60 ? 0 : 1;
    // linear in the cosine of the angle
    auto cs = [] (double deg) { return std::cos(deg * kPi / 180); };
    const double s = (cs(t[a * 5]) - cs(angle)) / (cs(t[a * 5]) - cs(t[(a + 1) * 5]));
    const auto lo = row(a), hi = row(a + 1);
    auto mix = [&] (amrex::Real x, amrex::Real y) { return static_cast<amrex::Real>(x + s * (y - x)); };
    return {mix(lo.kn, hi.kn), mix(lo.kt, hi.kt), mix(lo.kz, hi.kz), mix(lo.ch, hi.ch)};
}

// The slab's share of the cell (i, j, k) of the test mesh for a slab x0..x1, y in 2.6..5.4, eta in 0.53..1.13,
// periodic in x over 16 m.
double cell_alpha (int i, int j, int k, double x0 = 5.5, double x1 = 10.5, double zb = -1, double zt = -1)
{
    if (zb < 0) { zb = 0.1 * k; zt = 0.1 * (k + 1); }
    double ox = 0;
    for (const double s : {-16.0, 0.0, 16.0}) { ox += overlap(i, i + 1, x0 + s, x1 + s); }
    return kAlpha0 * ox * overlap(j, j + 1, 2.6, 5.4) * overlap(zb, zt, 0.53, 1.13) / (zt - zb);
}

struct Case
{
    PCase c;
    steer::PvPorous p;
    steer::State q;
    explicit Case (int mgs, const steer::PvOptions& opt = array_options(), const std::function<double(double, double)>& ground = {})
        : c(steer::lamtest::flat_case(16, 8, 20, 16, 8, 2, true, true, mgs, ground))
    {
        p.build(opt, test_table(), c.geom, c.z, c.mesh.detJ, c.ba, c.dm);
        steer::lamtest::define_state(q, c);
        for (amrex::MultiFab* mf : {&q.u, &q.v, &q.w, &q.p, &q.tke}) { mf->setVal(0); }
        q.theta.setVal(300);
    }
    steer::ResidualFields sink ()
    {
        steer::ResidualFields R;
        R.define(c.ba, c.dm);
        for (amrex::MultiFab* mf : {&R.u, &R.v, &R.w, &R.theta}) { mf->setVal(0); }
        p.add_sink(q.u, q.v, q.w, R.u, R.v, R.w);
        return R;
    }
};

// The sink's three terms and the two coefficients at a velocity, from the formulas of PvPorous_K.H.
struct Expected { double s[3], d[2]; };
Expected expected_sink (double alpha, double nx, double ny, double u, double v, double w)
{
    const double un = u * nx + v * ny, ut = v * nx - u * ny, sp = std::sqrt(u * u + v * v + w * w);
    const double phi = (un == 0 && ut == 0) ? 0.0 : std::atan2(std::abs(ut), un) * 180 / kPi;
    const steer::PvPorousCoeff c = expected_coeff(phi);
    const double h = 0.5 * alpha * sp, fn = h * c.kn * un, ft = h * c.kt * ut;
    const double cross = std::abs(c.kn - c.kt) * std::abs(nx * ny);
    return {{fn * nx - ft * ny, fn * ny + ft * nx, h * c.kz * un},
            {2 * h * (c.kn * nx * nx + c.kt * ny * ny + cross), 2 * h * (c.kn * ny * ny + c.kt * nx * nx + cross)}};
}

} // namespace

TEST (PvPorous, TableGivesItsRowsAndInterpolatesBetweenThem)
{
    const steer::PvPorousTable t = test_table();
    std::vector<amrex::Real> tab(t.rows.begin(), t.rows.end());
    const int n = t.size();
    ASSERT_EQ(n, 3);
    // At the tabulated angles: the rows themselves.
    for (int r = 0; r < n; ++r) {
        const auto c = steer::pv_porous_coeff(tab.data(), n, tab[r * 5]);
        EXPECT_EQ(c.kn, tab[r * 5 + 1]);
        EXPECT_EQ(c.kt, tab[r * 5 + 2]);
        EXPECT_EQ(c.kz, tab[r * 5 + 3]);
        EXPECT_EQ(c.ch, tab[r * 5 + 4]);
    }
    // Between: linear in the cosine of the angle. At 40 degrees the share from 20 to 60 is
    // (cos 20 - cos 40) / (cos 20 - cos 60) = 0.3949; at 90 from 60 to 150 it is 0.5 / (0.5 + cos 30) = 0.3660.
    {
        auto cs = [] (double deg) { return std::cos(deg * kPi / 180); };
        const double s = (cs(20) - cs(40)) / (cs(20) - 0.5), q = 0.5 / (0.5 + std::sqrt(3.0) / 2);
        EXPECT_NEAR(s, 0.3949, 1e-4);
        EXPECT_NEAR(q, 0.3660, 1e-4);
        const auto c = steer::pv_porous_coeff(tab.data(), n, 40);
        EXPECT_NEAR(c.kn, 4.0 - 3.0 * s, rtol * 4);
        EXPECT_NEAR(c.kt, 0.5 - 0.3 * s, rtol);
        EXPECT_NEAR(c.kz, -2.0 + 1.5 * s, rtol * 2);
        EXPECT_NEAR(c.ch, 0.004 + 0.006 * s, rtol);
        const auto d = steer::pv_porous_coeff(tab.data(), n, 90);
        EXPECT_NEAR(d.kn, 1.0 + 2.0 * q, rtol * 2);
        EXPECT_NEAR(d.kt, 0.2 + 0.1 * q, rtol);
        EXPECT_NEAR(d.kz, -0.5 + 2.0 * q, rtol);
        EXPECT_NEAR(d.ch, 0.010 - 0.004 * q, rtol);
    }
    // Outside: the end rows.
    EXPECT_EQ(steer::pv_porous_coeff(tab.data(), n, 0).kn, tab[1]);
    EXPECT_EQ(steer::pv_porous_coeff(tab.data(), n, 5).kz, tab[3]);
    EXPECT_EQ(steer::pv_porous_coeff(tab.data(), n, 180).kn, tab[11]);
    EXPECT_EQ(steer::pv_porous_coeff(tab.data(), n, 151).ch, tab[14]);
    // One row: every angle takes it.
    for (const double a : {0.0, 20.0, 90.0, 180.0}) { EXPECT_EQ(steer::pv_porous_coeff(tab.data(), 1, static_cast<amrex::Real>(a)).kt, tab[2]); }

    // The wind's angle: 0 onto the front, 90 along the rows either way, 180 onto the back.
    const amrex::Real nx = static_cast<amrex::Real>(std::cos(0.3)), ny = static_cast<amrex::Real>(std::sin(0.3));
    const double tol = kDouble ? 1e-12 : 1e-4;
    EXPECT_NEAR(steer::pv_porous_angle(nx, ny, 2 * nx, 2 * ny), 0, tol);
    EXPECT_NEAR(steer::pv_porous_angle(nx, ny, -ny, nx), 90, tol * 90);
    EXPECT_NEAR(steer::pv_porous_angle(nx, ny, ny, -nx), 90, tol * 90);
    EXPECT_NEAR(steer::pv_porous_angle(nx, ny, -3 * nx, -3 * ny), 180, tol * 180);
    EXPECT_NEAR(steer::pv_porous_angle(1, 0, static_cast<amrex::Real>(std::cos(0.7)), static_cast<amrex::Real>(-std::sin(0.7))), 0.7 * 180 / kPi, tol * 90);
    EXPECT_EQ(steer::pv_porous_angle(nx, ny, 0, 0), 0);
}

TEST (PvPorous, TableFileIsParsedAndCheckedAgainstTheInputs)
{
    std::vector<std::string> err;
    const steer::PvPorousTable t = steer::parse_pv_porous_table(
        "# made by a script\ngeometry 30 2.5 1.2 0.53\n0, 4.0, 0.5, -2.0, 0.004   # head on\n\n60 1 0.2 -0.5 1e-2\n180 3 0.3 1.5 0.006\n", "t.txt", err);
    ASSERT_TRUE(err.empty()) << err[0];
    ASSERT_EQ(t.size(), 3);
    EXPECT_EQ(t.tilt, 30);
    EXPECT_EQ(t.pitch, 2.5);
    EXPECT_EQ(t.chord, 1.2);
    EXPECT_EQ(t.clearance, 0.53);
    EXPECT_EQ(t.rows[0], 0);
    EXPECT_EQ(t.rows[3], -2.0);
    EXPECT_EQ(t.rows[9], 0.01);
    EXPECT_EQ(t.rows[10], 180);

    auto errors = [] (const std::string& text) {
        std::vector<std::string> e;
        steer::parse_pv_porous_table(text, "t.txt", e);
        return e;
    };
    const std::string g = "geometry 30 2.5 1.2 0.53\n";
    EXPECT_TRUE(has_error(errors("0 4 0.5 -2 0.004\n"), "pv.porous_table = t.txt: no geometry line"));
    EXPECT_TRUE(has_error(errors(g), "pv.porous_table = t.txt: no angle in the file"));
    EXPECT_TRUE(has_error(errors(g + g + "0 4 0.5 -2 0.004\n"), "line 2: a second geometry line"));
    EXPECT_TRUE(has_error(errors("geometry 30 2.5 1.2\n"), "line 1: needs geometry and 4 numbers"));
    EXPECT_TRUE(has_error(errors("geometry 90 2.5 1.2 0.53\n"), "line 1: the tilt must be in (-90, 90) degrees"));
    EXPECT_TRUE(has_error(errors("geometry 30 0 1.2 0.53\n"), "line 1: the tilt must be in"));
    EXPECT_TRUE(has_error(errors(g + "0 4 0.5 -2\n"), "line 2: needs 5 numbers: angle K_n K_t K_z C_h"));
    EXPECT_TRUE(has_error(errors(g + "0 4 0.5 -2 x\n"), "line 2: needs 5 numbers"));
    EXPECT_TRUE(has_error(errors(g + "0 4 0.5 -2 nan\n"), "line 2: needs 5 numbers"));
    EXPECT_TRUE(has_error(errors(g + "-1 4 0.5 -2 0.004\n"), "line 2: the angle must be in [0, 180] degrees"));
    EXPECT_TRUE(has_error(errors(g + "181 4 0.5 -2 0.004\n"), "line 2: the angle must be in [0, 180] degrees"));
    EXPECT_TRUE(has_error(errors(g + "30 4 0.5 -2 0.004\n30 4 0.5 -2 0.004\n"), "line 3: the angles must ascend"));
    EXPECT_TRUE(has_error(errors(g + "30 4 0.5 -2 0.004\n20 4 0.5 -2 0.004\n"), "line 3: the angles must ascend"));
    EXPECT_TRUE(has_error(errors(g + "0 -4 0.5 -2 0.004\n"), "line 2: K_n must be in [0, 10000]"));
    EXPECT_TRUE(has_error(errors(g + "0 4 -0.5 -2 0.004\n"), "line 2: K_t must be in [0, 10000]"));
    EXPECT_TRUE(has_error(errors(g + "0 4 0.5 -20000 0.004\n"), "line 2: |K_z| must be at most 10000"));
    EXPECT_TRUE(has_error(errors(g + "0 4 0.5 -2 -0.004\n"), "line 2: C_h must be in [0, 10000]"));
    EXPECT_EQ(errors(g + "0 -4 0.5 -2 0.004\n30 4 0.5\n").size(), 2U);   // one message per bad line

    // The geometry line against the inputs.
    EXPECT_TRUE(steer::check_pv_porous_table(test_table(), array_options()).empty());
    auto mismatch = [] (const std::function<void(steer::PvOptions&)>& f) {
        steer::PvOptions o = array_options();
        f(o);
        return steer::check_pv_porous_table(test_table(), o);
    };
    EXPECT_TRUE(has_error(mismatch([] (auto& o) { o.tilt = 25; }), "was made for another array: its tilt (pv.tilt) is 30, the inputs give 25"));
    EXPECT_TRUE(has_error(mismatch([] (auto& o) { o.pitch = 3; }), "its pitch (pv.pitch) is 2.5, the inputs give 3"));
    EXPECT_TRUE(has_error(mismatch([] (auto& o) { o.chord = 2; }), "its chord (pv.chord) is 1.2, the inputs give 2"));
    EXPECT_TRUE(has_error(mismatch([] (auto& o) { o.clearance = 0.8; }), "its clearance (pv.clearance) is 0.53, the inputs give 0.8"));
    EXPECT_EQ(mismatch([] (auto& o) { o.tilt = 25; o.pitch = 3; }).size(), 2U);
    // A tracker: its angle, and its low edge from the axis height.
    {
        steer::PvOptions o = array_options();
        o.mount = "tracker";
        o.tracker_angle = 30;
        o.axis_height = 0.53 + 0.6 * 0.5;
        EXPECT_TRUE(steer::check_pv_porous_table(test_table(), o).empty());
        o.tracker_angle = -30;
        EXPECT_TRUE(has_error(steer::check_pv_porous_table(test_table(), o), "its tilt (pv.tracker_angle) is 30, the inputs give -30"));
    }
    // An energy balance needs a way out for the heat at every angle: C_h > 0 or longwave.
    {
        steer::PvPorousTable t = test_table();
        t.rows[1 * 5 + 4] = 0;
        steer::PvOptions o = array_options("energy_balance");
        EXPECT_TRUE(steer::check_pv_porous_table(t, o).empty());        // pv.emissivity = 0.85
        o.emissivity = 0;
        EXPECT_TRUE(has_error(steer::check_pv_porous_table(t, o), "C_h is 0 at 60 deg; with pv.theta_mode = energy_balance and pv.emissivity = 0"));
        EXPECT_TRUE(steer::check_pv_porous_table(test_table(), o).empty());
        o.theta_mode_name = "fixed";
        EXPECT_TRUE(steer::check_pv_porous_table(t, o).empty());
    }
}

TEST (PvPorous, OptionsOfThePorousType)
{
    EXPECT_TRUE(steer::check_pv_options(array_options()).empty());
    auto err = [] (const std::function<void(steer::PvOptions&)>& f) {
        steer::PvOptions o = array_options();
        f(o);
        return steer::check_pv_options(o);
    };
    EXPECT_TRUE(has_error(err([] (auto& o) { o.given.pop_back(); o.porous_table.clear(); }), "pv.porous_table"));
    EXPECT_TRUE(has_error(err([] (auto& o) { o.porous_table.clear(); }), "pv.porous_table must not be empty"));
    EXPECT_TRUE(has_error(err([] (auto& o) { o.given.emplace_back("z0"); }), "pv.z0 has no effect with pv.type = porous"));
    EXPECT_TRUE(has_error(err([] (auto& o) { o.given.emplace_back("force_file"); o.force_file = "f.csv"; }),
                          "pv.force_file has no effect with pv.type = porous"));
    EXPECT_TRUE(has_error(err([] (auto& o) { o.theta_mode_name = "ambient"; o.given.emplace_back("theta_mode"); }),
                          "pv.theta_mode = ambient is not supported with pv.type = porous yet"));
    EXPECT_TRUE(has_error(err([] (auto& o) { o.layout = "file"; o.given.emplace_back("layout"); }),
                          "pv.layout = file is not supported with pv.type = porous yet"));
    EXPECT_TRUE(has_error(err([] (auto& o) { o.rows = 1; }), "pv.rows must be at least 2 with pv.type = porous"));
    // The resolved panels refuse the table.
    EXPECT_TRUE(has_error(err([] (auto& o) { o.type = steer::PvType::panels; o.type_name = "panels"; }),
                          "pv.porous_table has no effect unless pv.type = porous"));
}

TEST (PvPorous, SlabOfTheInputs)
{
    const double tol = 1e-13;
    {
        const steer::PvPorousLayer s = steer::make_pv_porous_layer(array_options());
        EXPECT_NEAR(s.lo, 0.53, tol);
        EXPECT_NEAR(s.hi, 1.13, tol);
        EXPECT_NEAR(s.panel_area, kArea, tol * kArea);
        EXPECT_NEAR(s.alpha0, kAlpha0, tol);
        EXPECT_NEAR(s.front[0], 1, tol);    // facing west: a wind along +x blows onto the front
        EXPECT_NEAR(s.front[1], 0, tol);
        EXPECT_NEAR(s.plan.chord, 5.0, tol);
        EXPECT_NEAR(s.plan.length, 2.8, tol);
        EXPECT_EQ(s.plan.tilt, 0);
        EXPECT_EQ(s.tables.size(), 2U);
    }
    {
        // Three tables per row with gaps, facing south-east, flat: the slab is a tenth of the chord thick.
        steer::PvOptions o = array_options();
        o.tables = 3;
        o.table_gap = 0.2;
        o.azimuth = 135;
        o.tilt = 0;
        const steer::PvPorousLayer s = steer::make_pv_porous_layer(o);
        EXPECT_NEAR(s.hi - s.lo, 0.12, tol);
        EXPECT_NEAR(s.plan.length, 9.0, tol);
        EXPECT_NEAR(s.panel_area, 2 * 3 * 1.2 * 2.8, tol * 20);
        EXPECT_NEAR(s.alpha0, 2 * 3 * 1.2 * 2.8 / (5.0 * 9.0 * 0.12), tol * 4);
        EXPECT_NEAR(s.front[0], -std::sqrt(0.5), tol);   // facing south-east: a wind towards the north-west
        EXPECT_NEAR(s.front[1], std::sqrt(0.5), tol);
    }
    {
        // A negative tilt faces the other way.
        steer::PvOptions o = array_options();
        o.tilt = -30;
        const steer::PvPorousLayer s = steer::make_pv_porous_layer(o);
        EXPECT_NEAR(s.front[0], -1, tol);
        EXPECT_NEAR(s.hi, 1.13, tol);
    }
    {
        // A tracker: the slab from the low edge, half the chord's rise below the axis.
        steer::PvOptions o = array_options();
        o.mount = "tracker";
        o.tracker_angle = -30;
        o.axis_height = 1.5;
        const steer::PvPorousLayer s = steer::make_pv_porous_layer(o);
        EXPECT_NEAR(s.lo, 1.2, tol);
        EXPECT_NEAR(s.hi, 1.8, tol);
    }
    EXPECT_NEAR(steer::pv_porous_overlap(0.5, 0.6, 0.53, 1.13), 0.7, 1e-12);
    EXPECT_NEAR(steer::pv_porous_overlap(1.1, 1.2, 0.53, 1.13), 0.3, 1e-12);
    EXPECT_EQ(steer::pv_porous_overlap(0.6, 0.7, 0.53, 1.13), 1.0);
    EXPECT_EQ(steer::pv_porous_overlap(0.4, 0.5, 0.53, 1.13), 0.0);
    EXPECT_NEAR(steer::pv_porous_overlap(0.0, 2.0, 0.53, 1.13), 0.3, 1e-12);
}

TEST (PvPorous, CellsHoldThePanelsAreaInTheSlab)
{
    const double tol = kDouble ? 1e-12 : 2e-5;
    for (const int mgs : {16, 4}) {
        // Flat ground, and a ground that slopes both ways: the slab follows it.
        for (const bool slope : {false, true}) {
            Case cs(mgs, array_options(),
                    slope ? std::function<double(double, double)>([] (double x, double y) { return 0.3 * std::sin(kPi * x / 8) + 0.1 * std::cos(kPi * y / 4); })
                          : std::function<double(double, double)>());
            const Gathered a = gather(cs.p.area(), cs.c.geom), zn = gather(cs.c.z, cs.c.geom), J = gather(cs.c.mesh.detJ, cs.c.geom);
            // The cells' share of the slab's height: flat, 0.1 m layers; on the slope, from the bottom's and top's
            // heights above the ground (the means of their four nodes: the layers thin over the high ground).
            auto alpha = [&] (int i, int j, int k) {
                if (!slope) { return cell_alpha(i, j, k); }
                double zb = 0, zt = 0;
                for (int n = 0; n < 4; ++n) {
                    const int ii = i + (n & 1), jj = j + (n >> 1);
                    zb += 0.25 * (zn(ii, jj, k) - zn(ii, jj, 0));
                    zt += 0.25 * (zn(ii, jj, k + 1) - zn(ii, jj, 0));
                }
                return cell_alpha(i, j, 0, 5.5, 10.5, zb, zt);
            };
            double sum = 0, thin = 1;
            for (amrex::BoxIterator it(a.box); it.ok(); ++it) {
                const auto p = it();
                const double e = alpha(p[0], p[1], p[2]);
                EXPECT_NEAR(a(p[0], p[1], p[2]), e, tol) << p << " boxes of " << mgs << " slope " << slope;
                sum += e * J(p[0], p[1], p[2]) * 0.1;
                thin = std::min(thin, J(p[0], p[1], p[2]));
            }
            EXPECT_NEAR(sum, kArea, (kDouble ? 1e-12 : 1e-5) * kArea);
            if (slope) { EXPECT_LT(thin, 0.9); }   // the slope changes the layers
            EXPECT_NEAR(cs.p.area_in_cells(), kArea, (kDouble ? 1e-12 : 1e-5) * kArea);
            // The faces: the mean of the two cells', through the periodic sides. The w-faces: none at the ground and
            // the top, inside the two cells' mean by volume (a boundary cell whole).
            for (int d = 0; d < 3; ++d) {
                const Gathered f = gather(cs.p.face_area(d), cs.c.geom);
                for (amrex::BoxIterator it(f.box); it.ok(); ++it) {
                    const auto p = it();
                    amrex::IntVect m = p;
                    m[d] -= 1;
                    double e;
                    if (d == 2) {
                        if (p[2] == 0 || p[2] == 20) {
                            e = 0;
                        } else {
                            const double Jb = J(p[0], p[1], m[2]), Jt = J(p[0], p[1], p[2]);
                            const double wb = m[2] == 0 ? 1.0 : 0.5, wt = p[2] == 19 ? 1.0 : 0.5;
                            e = (wb * alpha(p[0], p[1], m[2]) * Jb + wt * alpha(p[0], p[1], p[2]) * Jt) / (0.5 * (Jb + Jt));
                        }
                    } else {
                        const int n = d == 0 ? 16 : 8;
                        amrex::IntVect pp = p;
                        pp[d] = (p[d] % n + n) % n;
                        m[d] = (m[d] % n + n) % n;
                        e = 0.5 * (alpha(m[0], m[1], m[2]) + alpha(pp[0], pp[1], pp[2]));
                    }
                    EXPECT_NEAR(f(p[0], p[1], p[2]), e, tol) << "face " << d << " " << p;
                }
            }
        }
        // Across the periodic seam: centred on x = 1, the slab is x in -1.5..3.5.
        {
            steer::PvOptions o = array_options();
            o.center = {1, 4};
            Case cs(mgs, o);
            const Gathered a = gather(cs.p.area(), cs.c.geom);
            for (amrex::BoxIterator it(a.box); it.ok(); ++it) {
                const auto p = it();
                EXPECT_NEAR(a(p[0], p[1], p[2]), cell_alpha(p[0], p[1], p[2], -1.5, 3.5), tol) << p;
            }
            EXPECT_GT(a(15, 3, 7), 0.39);
            EXPECT_NEAR(cs.p.area_in_cells(), kArea, (kDouble ? 1e-12 : 1e-5) * kArea);
        }
    }
}

TEST (PvPorous, BuildRefusesAFootprintOutsideTheDomain)
{
    // Not periodic in x: a slab centred on x = 1 leaves the domain.
    PCase c = steer::lamtest::flat_case(16, 8, 20, 16, 8, 2, false, true, 16);
    steer::PvOptions o = array_options();
    o.center = {1, 4};
    steer::PvPorous p;
    const std::string m = abort_message([&] { p.build(o, test_table(), c.geom, c.z, c.mesh.detJ, c.ba, c.dm); });
    EXPECT_NE(m.find("pv.type = porous: the cells hold"), std::string::npos) << m;
    EXPECT_NE(m.find("must lie inside the domain"), std::string::npos) << m;
    // A slab above the mesh's top.
    o.center = {8, 4};
    o.clearance = 1.8;
    steer::PvPorous p2;
    EXPECT_NE(abort_message([&] { p2.build(o, test_table(), c.geom, c.z, c.mesh.detJ, c.ba, c.dm); }).find("the cells hold"), std::string::npos);
    // A slab inside the domain whose first cells lie beside the inflow face (x from 0 to 5 m).
    o = array_options();
    o.center = {2.5, 4};
    steer::PvPorous p4;
    const std::string m4 = abort_message([&] { p4.build(o, test_table(), c.geom, c.z, c.mesh.detJ, c.ba, c.dm); });
    EXPECT_NE(m4.find("cells of the slab lie beside a side of the domain that is not periodic"), std::string::npos) << m4;
    // One cell away it is built.
    o.center = {3.5, 4};
    steer::PvPorous p5;
    EXPECT_EQ(abort_message([&] { p5.build(o, test_table(), c.geom, c.z, c.mesh.detJ, c.ba, c.dm); }), "");
    // The resolved type.
    o = array_options();
    o.type = steer::PvType::panels;
    steer::PvPorous p3;
    EXPECT_NE(abort_message([&] { p3.build(o, test_table(), c.geom, c.z, c.mesh.detJ, c.ba, c.dm); }).find("needs pv.type = porous"), std::string::npos);
}

// In a uniform wind every face of the slab has the wind's angle: the array's force is the table's coefficient at
// that angle times 1/2 A |U|, whatever the cells.
TEST (PvPorous, ForceInAUniformWindIsTheTablesAtTheWindsAngle)
{
    const double tol = kDouble ? 1e-11 : 2e-4;
    for (const int mgs : {16, 4}) {
        for (const double az : {270.0, 200.0}) {
            steer::PvOptions o = array_options();
            o.azimuth = az;
            if (az != 270.0) { o.rows = 2; o.pitch = 1.5; o.table_length = 2.0; }   // a turned slab that stays in the domain
            Case cs(mgs, o);
            const double A = cs.p.layer().panel_area;
            const double nx = cs.p.layer().front[0], ny = cs.p.layer().front[1];
            // Angles at the table's rows (20, 60, 150), between them (40, 82.5) and outside them (5, 170).
            for (const double phi : {20.0, 60.0, 150.0, 40.0, 82.5, 5.0, 170.0}) {
                for (const double side : {1.0, -1.0}) {
                    const double U = 3, W = 0.4;
                    const double un = U * std::cos(phi * kPi / 180), ut = side * U * std::sin(phi * kPi / 180);
                    const double u = un * nx - ut * ny, v = un * ny + ut * nx;
                    cs.q.u.setVal(static_cast<amrex::Real>(u));
                    cs.q.v.setVal(static_cast<amrex::Real>(v));
                    cs.q.w.setVal(static_cast<amrex::Real>(W));
                    const steer::PvPorousTotals t = cs.p.totals(cs.q.u, cs.q.v, cs.q.w, cs.q.theta);
                    const steer::PvPorousCoeff c = expected_coeff(phi);
                    const double sp = std::sqrt(U * U + W * W), h = 0.5 * A * sp;
                    const double fn = h * c.kn * un, ft = h * c.kt * ut;
                    const double scale = h * 4.0 * U;
                    EXPECT_NEAR(t.force[0], fn * nx - ft * ny, tol * scale) << "angle " << phi << " azimuth " << az << " boxes " << mgs;
                    EXPECT_NEAR(t.force[1], fn * ny + ft * nx, tol * scale) << "angle " << phi << " azimuth " << az;
                    EXPECT_NEAR(t.force[2], h * c.kz * un, tol * scale) << "angle " << phi << " azimuth " << az;
                    EXPECT_GT(t.faces, 0);
                    // 5 and 170 are outside the table's 20 to 150 degrees.
                    EXPECT_EQ(t.outside, (phi < 20 || phi > 150) ? t.faces : amrex::Long(0)) << "angle " << phi;
                }
            }
        }
    }
}

// A sheared wind that turns with x and y: each face's term and coefficient with its own component and the four-point
// means of the others.
TEST (PvPorous, ASlabInTheGroundsCellsGivesItsWholeLiftToTheFacesInside)
{
    // The ground's w-faces hold a boundary value: a slab from 0.04 m to 0.64 m (the first cell is 0.1 m thick) puts
    // the ground cell's area on the first face above it, and the force along z is still the table's.
    const double tol = kDouble ? 1e-11 : 2e-4;
    for (const int mgs : {16, 4}) {
        steer::PvOptions o = array_options();
        o.clearance = 0.04;
        Case cs(mgs, o);
        const double A = cs.p.layer().panel_area;
        const Gathered fw = gather(cs.p.face_area(2), cs.c.geom);
        double ground = 0, sum = 0;
        for (int j = 0; j < 8; ++j) {
            for (int i = 0; i < 16; ++i) {
                ground = std::max(ground, std::abs(fw(i, j, 0)));
                for (int k = 1; k < 20; ++k) { sum += fw(i, j, k) * 0.1; }
            }
        }
        EXPECT_EQ(ground, 0.0);
        EXPECT_NEAR(sum, A, tol * A) << "boxes " << mgs;
        // The first face inside: the ground cell's 0.06 m of slab whole and half of the next cell's 0.1 m, over 0.1 m.
        EXPECT_NEAR(fw(7, 4, 1), kAlpha0 * (0.06 + 0.5 * 0.1) / 0.1, tol * kAlpha0);
        EXPECT_NEAR(fw(7, 4, 2), kAlpha0, tol * kAlpha0);
        const double U = 3, W = 0.4, phi = 40.0;
        const double un = U * std::cos(phi * kPi / 180), ut = U * std::sin(phi * kPi / 180);
        const double nx = cs.p.layer().front[0], ny = cs.p.layer().front[1];
        cs.q.u.setVal(static_cast<amrex::Real>(un * nx - ut * ny));
        cs.q.v.setVal(static_cast<amrex::Real>(un * ny + ut * nx));
        cs.q.w.setVal(static_cast<amrex::Real>(W));
        const steer::PvPorousTotals t = cs.p.totals(cs.q.u, cs.q.v, cs.q.w, cs.q.theta);
        const steer::PvPorousCoeff c = expected_coeff(phi);
        const double h = 0.5 * A * std::sqrt(U * U + W * W);
        EXPECT_NEAR(t.force[2], h * c.kz * un, tol * h * 4.0 * U) << "boxes " << mgs;
        EXPECT_NEAR(t.force[0], h * (c.kn * un * nx - c.kt * ut * ny), tol * h * 4.0 * U);
    }
}

TEST (PvPorous, SinkAtEachFaceInAShearedWind)
{
    const double tol = kDouble ? 1e-12 : 5e-5;
    auto fu = [] (int i, int j, int k) { return 1.0 + 0.3 * k - 0.11 * j + 0.05 * i; };
    auto fv = [] (int i, int j, int k) { return -0.8 + 0.17 * i + 0.02 * k * k - 0.06 * j; };
    auto fw = [] (int i, int j, int k) { return 0.05 * i - 0.03 * j + 0.01 * k; };
    for (const int mgs : {16, 4}) {
        for (const double az : {270.0, 200.0}) {
            steer::PvOptions o = array_options();
            o.azimuth = az;
            if (az != 270.0) { o.pitch = 1.5; o.table_length = 2.0; }
            Case cs(mgs, o);
            const double nx = cs.p.layer().front[0], ny = cs.p.layer().front[1];
            fill(cs.q.u, fu);
            fill(cs.q.v, fv);
            fill(cs.q.w, fw);
            steer::ResidualFields R = cs.sink();
            const amrex::MultiFab* res[3] = {&R.u, &R.v, &R.w};
            int nonzero = 0;
            for (int d = 0; d < 3; ++d) {
                const Gathered r = gather(*res[d], cs.c.geom), a = gather(cs.p.face_area(d), cs.c.geom);
                amrex::MultiFab A(cs.p.face_area(d).boxArray(), cs.c.dm, steer::n_implicit_coefs, 0);
                A.setVal(0);
                cs.p.add_to_implicit(d, A);
                const Gathered ap = gather(A, cs.c.geom);
                for (amrex::BoxIterator it(r.box); it.ok(); ++it) {
                    const auto p = it();
                    const int i = p[0], j = p[1], k = p[2];
                    double u, v, w;
                    if (d == 0) {
                        u = fu(i, j, k);
                        v = 0.25 * (fv(i - 1, j, k) + fv(i, j, k) + fv(i - 1, j + 1, k) + fv(i, j + 1, k));
                        w = 0.25 * (fw(i - 1, j, k) + fw(i, j, k) + fw(i - 1, j, k + 1) + fw(i, j, k + 1));
                    } else if (d == 1) {
                        u = 0.25 * (fu(i, j - 1, k) + fu(i + 1, j - 1, k) + fu(i, j, k) + fu(i + 1, j, k));
                        v = fv(i, j, k);
                        w = 0.25 * (fw(i, j - 1, k) + fw(i, j, k) + fw(i, j - 1, k + 1) + fw(i, j, k + 1));
                    } else {
                        u = 0.25 * (fu(i, j, k - 1) + fu(i + 1, j, k - 1) + fu(i, j, k) + fu(i + 1, j, k));
                        v = 0.25 * (fv(i, j, k - 1) + fv(i, j + 1, k - 1) + fv(i, j, k) + fv(i, j + 1, k));
                        w = fw(i, j, k);
                    }
                    const double al = a(i, j, k);
                    const Expected e = expected_sink(al, nx, ny, u, v, w);
                    const double scale = std::max(1.0, std::abs(e.s[d]));
                    EXPECT_NEAR(r(i, j, k), e.s[d], tol * scale) << "component " << d << " " << p << " azimuth " << az;
                    if (al > 0) { ++nonzero; }
                    for (int n = 0; n < steer::n_implicit_coefs; ++n) {
                        const double ea = (n == steer::coef_P && d < 2) ? e.d[d] : 0.0;
                        EXPECT_NEAR(ap(i, j, k, n), ea, tol * std::max(1.0, ea)) << "a_P " << d << " " << p;
                        EXPECT_GE(ap(i, j, k, n), 0.0);
                    }
                }
            }
            EXPECT_GT(nonzero, 100);
        }
    }
}

TEST (PvPorous, BalanceTemperatureIsTheRootOfTheBalance)
{
    // Without longwave: T = (S + Q A / rho_cp) / Lambda.
    EXPECT_NEAR(steer::pv_porous_balance(0.4, 0.4 * 301.5, 300.2, 0.0, 560 * 7.84, kRhoCp), (0.4 * 301.5 + 560 * 7.84 / kRhoCp) / 0.4, 1e-10);
    // Without convection: T^4 = Ta^4 + Q / (2 eps sigma).
    EXPECT_NEAR(steer::pv_porous_balance(0.0, 0.0, 300.2, 2 * 0.85 * kSigma * 7.84, 560 * 7.84, kRhoCp),
                std::pow(std::pow(300.2, 4) + 560 / (2 * 0.85 * kSigma), 0.25), 1e-10);
    std::mt19937 gen(11);
    std::uniform_real_distribution<double> u01(0, 1);
    for (int n = 0; n < 2000; ++n) {
        const double area = 0.01 + 20 * u01(gen);
        const double lam = area * std::pow(10, -4 + 3 * u01(gen));
        const double tl = 250 + 70 * u01(gen), ta = tl + 10 * (u01(gen) - 0.5);
        const double q = 1400 * u01(gen), eps = n % 4 == 0 ? 0 : u01(gen);
        const double c4 = 2 * eps * kSigma * area;
        const double t = steer::pv_porous_balance(lam, lam * tl, ta, c4, q * area, kRhoCp);
        ASSERT_TRUE(std::isfinite(t)) << n;
        double lo = 1, hi = 1e6;
        for (int b = 0; b < 200; ++b) {
            const double m = 0.5 * (lo + hi);
            const double f = kRhoCp * (lam * m - lam * tl) + c4 * (std::pow(m, 4) - std::pow(ta, 4)) - q * area;
            (f > 0 ? hi : lo) = m;
        }
        EXPECT_NEAR(t, 0.5 * (lo + hi), 1e-11 * t) << n;
    }
    // A column whose theta is not finite has no root. The NaN is tested by equality, which the trap on invalid
    // operations lets through; the scope covers compilers that raise it for a quiet NaN all the same.
    const steer::test::ScopedNoInvalidTrap no_trap;
    EXPECT_TRUE(std::isnan(steer::pv_porous_balance(0.4, std::nan(""), 300, 1e-7, 100, kRhoCp)));
}

TEST (PvPorous, FixedPanelsExchangeHeatAtTheTablesRate)
{
    const double tol = kDouble ? 1e-12 : 5e-5;
    auto fu = [] (int i, int j, int k) { return 1.0 + 0.3 * k - 0.11 * j + 0.05 * i; };
    auto fv = [] (int i, int j, int k) { return -0.8 + 0.17 * i + 0.02 * k * k - 0.06 * j; };
    auto fw = [] (int i, int j, int k) { return 0.05 * i - 0.03 * j + 0.01 * k; };
    auto ft = [] (int i, int j, int k) { return 300 + 0.1 * i - 0.05 * j + 0.2 * k; };
    for (const int mgs : {16, 4}) {
        for (const double scale : {1.0, 0.0}) {   // 0: at rest, the speed floored at 1e-3 m/s
            Case cs(mgs, array_options("fixed"));
            ASSERT_TRUE(cs.p.heat());
            fill(cs.q.u, [&] (int i, int j, int k) { return scale * fu(i, j, k); });
            fill(cs.q.v, [&] (int i, int j, int k) { return scale * fv(i, j, k); });
            fill(cs.q.w, [&] (int i, int j, int k) { return scale * fw(i, j, k); });
            fill(cs.q.theta, ft);
            amrex::MultiFab R(cs.c.ba, cs.c.dm, 1, 0), A(cs.c.ba, cs.c.dm, steer::n_implicit_coefs, 0);
            R.setVal(0);
            A.setVal(0);
            cs.p.add_exchange(cs.q.u, cs.q.v, cs.q.w, cs.q.theta, R);
            cs.p.add_theta_to_implicit(A);
            const Gathered r = gather(R, cs.c.geom), ap = gather(A, cs.c.geom), tp = gather(cs.p.panel_theta(), cs.c.geom);
            double heat = 0;
            for (amrex::BoxIterator it(r.box); it.ok(); ++it) {
                const auto p = it();
                const int i = p[0], j = p[1], k = p[2];
                const double al = cell_alpha(i, j, k);
                const double u = 0.5 * scale * (fu(i, j, k) + fu(i + 1, j, k)), v = 0.5 * scale * (fv(i, j, k) + fv(i, j + 1, k));
                const double w = 0.5 * scale * (fw(i, j, k) + fw(i, j, k + 1));
                const double un = u, ut = v;   // front (1, 0)
                const double phi = (un == 0 && ut == 0) ? 0.0 : std::atan2(std::abs(ut), un) * 180 / kPi;
                const double lam = 2 * al * expected_coeff(phi).ch * std::max(std::sqrt(u * u + v * v + w * w), 1e-3);
                const double e = lam * (ft(i, j, k) - 315);
                EXPECT_NEAR(r(i, j, k), e, tol * std::max(1.0, std::abs(e))) << p << " scale " << scale;
                EXPECT_NEAR(ap(i, j, k, steer::coef_P), lam, tol * std::max(1.0, lam)) << p;
                EXPECT_EQ(tp(i, j, k), al > 0 ? 315.0 : 0.0) << p;
                heat -= kRhoCp * e * 0.1;
                if (al > 0) { EXPECT_GT(lam, 0.0) << p; }
            }
            const steer::PvPorousTotals t = cs.p.totals(cs.q.u, cs.q.v, cs.q.w, cs.q.theta);
            EXPECT_NEAR(t.heat, heat, (kDouble ? 1e-11 : 1e-4) * std::abs(heat));
            EXPECT_EQ(t.theta_min, 315.0);
            EXPECT_EQ(t.theta_max, 315.0);
        }
    }
    // Without heat the exchange refuses.
    Case none(16);
    EXPECT_FALSE(none.p.heat());
    amrex::MultiFab R(none.c.ba, none.c.dm, 1, 0);
    EXPECT_NE(abort_message([&] { none.p.add_exchange(none.q.u, none.q.v, none.q.w, none.q.theta, R); }).find("pv.theta_mode = none"), std::string::npos);
}

TEST (PvPorous, EachColumnsTemperatureIsItsBalance)
{
    auto fu = [] (int i, int j, int k) { return 1.0 + 0.3 * k - 0.11 * j + 0.05 * i; };
    auto fv = [] (int i, int j, int k) { return -0.8 + 0.17 * i + 0.02 * k * k - 0.06 * j; };
    auto ft = [] (int i, int j, int k) { return 300 + 0.4 * i - 0.25 * j + 0.3 * k; };
    for (const double eps : {0.85, 0.0}) {
        std::vector<Gathered> tps;
        for (const int mgs : {16, 4}) {
            steer::PvOptions o = array_options("energy_balance");
            o.emissivity = eps;
            Case cs(mgs, o);
            fill(cs.q.u, fu);
            fill(cs.q.v, fv);
            fill(cs.q.theta, ft);
            amrex::MultiFab R(cs.c.ba, cs.c.dm, 1, 0), A(cs.c.ba, cs.c.dm, steer::n_implicit_coefs, 0);
            R.setVal(0);
            A.setVal(0);
            cs.p.add_exchange(cs.q.u, cs.q.v, cs.q.w, cs.q.theta, R);
            cs.p.add_theta_to_implicit(A);
            const Gathered r = gather(R, cs.c.geom), lam = gather(A, cs.c.geom), tp = gather(cs.p.panel_theta(), cs.c.geom);
            const double absorbed = (0.9 - 0.2) * 800;
            double heat = 0, longwave = 0;
            int columns = 0;
            for (int j = 0; j < 8; ++j) {
                for (int i = 0; i < 16; ++i) {
                    double L = 0, S = 0, Ar = 0, At = 0, T = 0;
                    for (int k = 0; k < 20; ++k) {
                        const double al = cell_alpha(i, j, k), vol = 0.1;
                        if (al > 0) {
                            const double l = lam(i, j, k, steer::coef_P);
                            L += l * vol;
                            S += l * vol * ft(i, j, k);
                            Ar += al * vol;
                            At += al * vol * ft(i, j, k);
                            if (T == 0) { T = tp(i, j, k); }
                            EXPECT_EQ(tp(i, j, k), T) << i << " " << j << " " << k;   // one temperature per column
                            const double e = l * (ft(i, j, k) - T);
                            EXPECT_NEAR(r(i, j, k), e, (kDouble ? 1e-11 : 1e-3) * std::max(1.0, std::abs(e)));
                        } else {
                            EXPECT_EQ(tp(i, j, k), 0.0);
                            EXPECT_EQ(r(i, j, k), 0.0);
                        }
                    }
                    if (Ar == 0) { continue; }
                    ++columns;
                    const double Ta = At / Ar;
                    const double conv = kRhoCp * (L * T - S), lw = 2 * eps * kSigma * Ar * (std::pow(T, 4) - std::pow(Ta, 4));
                    // The balance holds to the precision of lambda (Real) in the sums.
                    EXPECT_NEAR(conv + lw, absorbed * Ar, (kDouble ? 1e-9 : 2e-3) * absorbed * Ar) << i << " " << j;
                    EXPECT_GT(T, Ta);
                    heat += conv;
                    longwave += lw;
                }
            }
            EXPECT_EQ(columns, 6 * 4);   // x in 5.5..10.5, y in 2.6..5.4
            const steer::PvPorousTotals t = cs.p.totals(cs.q.u, cs.q.v, cs.q.w, cs.q.theta);
            EXPECT_NEAR(t.heat, heat, (kDouble ? 1e-9 : 2e-3) * heat);
            EXPECT_NEAR(t.heat + longwave, absorbed * kArea, (kDouble ? 1e-9 : 2e-3) * absorbed * kArea);
            if (eps == 0.0) { EXPECT_NEAR(t.heat, absorbed * kArea, (kDouble ? 1e-9 : 2e-3) * absorbed * kArea); }
            else { EXPECT_LT(t.heat, 0.99 * absorbed * kArea); }
            EXPECT_GT(t.theta_min, 300.0);
            EXPECT_GT(t.theta_max, t.theta_min + 0.5);   // the columns differ
            tps.push_back(tp);
        }
        // The box layout does not change a column's temperature.
        for (std::size_t n = 0; n < tps[0].v.size(); ++n) { ASSERT_EQ(tps[0].v[n], tps[1].v[n]) << n; }
    }
}

// The residual's momentum and theta rows gain the terms, and implicit_rows' a_P their coefficients (no boundary
// conditions: periodic sides, every row).
TEST (PvPorous, ResidualAndImplicitRowsCarryTheTerms)
{
    Case cs(4, array_options("fixed"));
    const double two_pi = 2 * kPi;
    fill(cs.q.u, [&] (int i, int j, int k) { return 2.0 + 0.5 * std::sin(two_pi * i / 16) + 0.1 * k * std::cos(two_pi * j / 8); });
    fill(cs.q.v, [&] (int i, int j, int k) { return 0.7 * std::cos(two_pi * i / 16) + 0.05 * k; });
    fill(cs.q.w, [&] (int i, int j, int) { return 0.1 * std::sin(two_pi * (i + j) / 8); });
    fill(cs.q.theta, [&] (int i, int j, int k) { return 300 + std::sin(two_pi * i / 16) + 0.3 * std::cos(two_pi * j / 8) + 0.1 * k; });
    fill(cs.q.tke, [] (int, int, int) { return 0.1; });
    amrex::MultiFab nu(cs.c.ba, cs.c.dm, 1, 1);
    nu.setVal(0.5);
    steer::ResidualInputs in;
    in.nu = &nu;
    in.gamma_theta = &nu;
    in.gamma_tke = &nu;
    in.theta_ref.z = {0};
    in.theta_ref.theta = {300};
    steer::ResidualInputs inp = in;
    inp.pv_porous = &cs.p;
    steer::ResidualFields R0, R1;
    steer::residual(cs.q, in, cs.c.mesh, cs.c.geom, R0);
    steer::residual(cs.q, inp, cs.c.mesh, cs.c.geom, R1);
    steer::ResidualFields S = cs.sink();
    cs.p.add_exchange(cs.q.u, cs.q.v, cs.q.w, cs.q.theta, S.theta);
    const double tight = kDouble ? 1e-12 : 1e-4;
    amrex::MultiFab* r0[4] = {&R0.u, &R0.v, &R0.w, &R0.theta};
    amrex::MultiFab* r1[4] = {&R1.u, &R1.v, &R1.w, &R1.theta};
    amrex::MultiFab* s[4] = {&S.u, &S.v, &S.w, &S.theta};
    const steer::Equation eqs[4] = {steer::Equation::u, steer::Equation::v, steer::Equation::w, steer::Equation::theta};
    amrex::Array<amrex::MultiFab, 3> F;
    steer::transport_fluxes(cs.q.u, cs.q.v, cs.q.w, cs.q.z_phys_nd, cs.c.mesh, cs.c.geom, F);
    const amrex::Array<const amrex::MultiFab*, 3> Fp{&F[0], &F[1], &F[2]};
    for (int d = 0; d < 4; ++d) {
        const double size = static_cast<double>(s[d]->norm0());
        EXPECT_GT(size, 1e-3) << d;
        amrex::MultiFab::Subtract(*r1[d], *r0[d], 0, 0, 1, 0);
        amrex::MultiFab::Subtract(*r1[d], *s[d], 0, 0, 1, 0);
        EXPECT_LE(static_cast<double>(r1[d]->norm0()), tight * std::max(size, static_cast<double>(r0[d]->norm0()))) << "row " << d;

        amrex::MultiFab A0, A1, Dg(s[d]->boxArray(), cs.c.dm, steer::n_implicit_coefs, 0);
        steer::implicit_rows(Fp, cs.q.z_phys_nd, in, eqs[d], cs.c.mesh, cs.c.geom, A0);
        steer::implicit_rows(Fp, cs.q.z_phys_nd, inp, eqs[d], cs.c.mesh, cs.c.geom, A1);
        Dg.setVal(0);
        if (d < 3) { cs.p.add_to_implicit(d, Dg); }
        else { cs.p.add_theta_to_implicit(Dg); }
        if (d != 2) { EXPECT_GT(static_cast<double>(Dg.norm0(steer::coef_P)), 1e-3) << d; }
        amrex::MultiFab::Subtract(A1, A0, 0, 0, steer::n_implicit_coefs, 0);
        amrex::MultiFab::Subtract(A1, Dg, 0, 0, steer::n_implicit_coefs, 0);
        EXPECT_LE(static_cast<double>(A1.norm0(steer::coef_P)), tight * std::max(1.0, static_cast<double>(A0.norm0(steer::coef_P)))) << "row " << d;
        for (int n = 1; n < steer::n_implicit_coefs; ++n) { EXPECT_EQ(static_cast<double>(A1.norm0(n)), 0.0); }
    }
    amrex::MultiFab::Subtract(R1.tke, R0.tke, 0, 0, 1, 0);
    EXPECT_EQ(static_cast<double>(R1.tke.norm0()), 0.0);
}

TEST (PvPorous, ReportNamesTheForceTheHeatAndTheAnglesOutsideTheTable)
{
    steer::PvPorousTotals t;
    t.force[0] = 12.5; t.force[1] = -1; t.force[2] = -3;
    t.heat = 4000; t.theta_min = 320; t.theta_max = 330;
    t.faces = 100;
    std::string s = steer::pv_porous_report(t, true, 0, 60);
    EXPECT_NE(s.find("steer: pv: force on the porous array (per unit density) 12.5 -1 -3 m^4/s^2\n"), std::string::npos) << s;
    EXPECT_NE(s.find("gives 4000 W to the air"), std::string::npos) << s;
    EXPECT_NE(s.find("panel temperatures 320 to 330 K"), std::string::npos) << s;
    EXPECT_EQ(s.find("warning"), std::string::npos) << s;
    EXPECT_EQ(steer::pv_porous_report(t, false, 0, 60).find("W to the air"), std::string::npos);
    t.outside = 7;
    s = steer::pv_porous_report(t, false, 0, 60);
    EXPECT_NE(s.find("warning: 7 of the slab's 100 u-faces have a wind angle outside the table's 0 to 60 deg (pv.porous_table)"), std::string::npos) << s;
}
