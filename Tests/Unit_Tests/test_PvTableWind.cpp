// The wind at every PV table (PvTableWind.H) on the PvTestHelpers.H mesh (16 x 8 x 20 cells of 1 m x 1 m x 0.1 m, one
// box or 4 x 4 cell boxes):
//   - a uniform wind and winds linear in x, y and the height: the axis values are the closed form off the cell
//     centres, on flat ground and on a sloping one (the height counts from the local ground); un2 and k_slab are the
//     sums over the cells' shares of the slab, written out here;
//   - u_n is the wind against the table's facing direction, whatever the sign of its tilt, for turned tables too;
//   - a table across the periodic seams and box seams gives what the same table gives away from them, once;
//   - an axis below the first cell centre, a table beside a side that is not periodic, a slab cut by one;
//   - the direction's convention, and the file.
#include "PvTableWind.H"
#include "PvTestHelpers.H"
#include "TestHelpers.H"

#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParallelReduce.H>

#include <gtest/gtest.h>

#include <cmath>
#include <cstdio>
#include <fstream>
#include <functional>
#include <sstream>
#include <string>
#include <vector>

using namespace steer::pvtest;

namespace {

constexpr double kDeg = 3.14159265358979323846 / 180;
constexpr double tol = kDouble ? 1e-12 : 2e-5;

using Field = std::function<double(double, double, double)>;   // of x, y and the height above the ground

struct Wind { Field u, v, w, k; };

Field constant (double c) { return [c] (double, double, double) { return c; }; }

// A state with the wind's values at the cell faces and centres, the heights above the ground from the mesh's nodes.
struct WCase
{
    PCase c;
    steer::State q;
    WCase (int mgs, bool px = true, bool py = true, const std::function<double(double, double)>& ground = {})
        : c(steer::lamtest::flat_case(16, 8, 20, 16, 8, 2, px, py, mgs, ground))
    {
        steer::lamtest::define_state(q, c);
        q.theta.setVal(300);
    }
    // wrapped: the fields repeat with the domain, ghost cells included; else they go on as the closed form does.
    void set (const Wind& f, bool wrapped = false)
    {
        auto one = [&] (amrex::MultiFab& mf, const Field& g) {
            const amrex::IntVect t = mf.ixType().toIntVect();
            for (amrex::MFIter mfi(mf, false); mfi.isValid(); ++mfi) {
                const auto a = mf.array(mfi);
                const auto z = q.z_phys_nd.const_array(mfi);
                amrex::Box b = mfi.validbox();
                b.grow(0, 1).grow(1, 1);
                amrex::LoopOnCpu(b, [&] (int i, int j, int k) {
                    double e = 0;
                    int n = 0;
                    for (int di = 0; di <= 1 - t[0]; ++di) {
                        for (int dj = 0; dj <= 1 - t[1]; ++dj) {
                            for (int dk = 0; dk <= 1 - t[2]; ++dk) {
                                e += static_cast<double>(z(i + di, j + dj, k + dk)) - static_cast<double>(z(i + di, j + dj, 0));
                                ++n;
                            }
                        }
                    }
                    double x = i + 0.5 * (1 - t[0]), y = j + 0.5 * (1 - t[1]);
                    if (wrapped) { x -= 16 * std::floor(x / 16); y -= 8 * std::floor(y / 8); }
                    a(i, j, k) = static_cast<amrex::Real>(g(x, y, e / n));
                });
            }
        };
        one(q.u, f.u);
        one(q.v, f.v);
        one(q.w, f.w);
        one(q.tke, f.k);
    }
    [[nodiscard]] std::vector<steer::PvTableWindRow> wind (const std::vector<steer::PvTable>& tables, double pitch) const
    {
        std::vector<steer::PvPanel> p;
        for (const auto& t : tables) { p.push_back(steer::make_pv_panel(t)); }
        return steer::pv_table_wind(p, pitch, c.geom, q);
    }
};

// Facing west (azimuth 270, so u_n = u), 2.8 m long, chord 1 m, tilt 30: the slab 0.5 m high from 0.53 m, the axis at
// 0.78 m.
steer::PvTable west (double x, double y) { return steer::PvTable{x, y, 270, 30, 2.8, 1.0, 0.53}; }

} // namespace

TEST (PvTableWind, UniformWind)
{
    for (int mgs : {16, 4}) {
        WCase w(mgs);
        w.set({constant(3), constant(-4), constant(1), constant(0.7)});
        // A turned table: azimuth A faces (sin A, cos A), and u_n is the wind against it.
        const auto r = w.wind({west(7.83, 3.71), {8.1, 4.2, 200, -25, 2.8, 1.0, 0.4}}, 2.6);
        ASSERT_EQ(r.size(), 2u);
        const double un[2] = {3, -(3 * std::sin(200 * kDeg) - 4 * std::cos(200 * kDeg))};
        for (int m = 0; m < 2; ++m) {
            EXPECT_NEAR(r[m].speed(), 5, 5 * tol);
            EXPECT_NEAR(r[m].direction(), std::atan2(-4.0, 3.0) / kDeg, 100 * tol);
            EXPECT_NEAR(r[m].k, 0.7, tol);
            EXPECT_NEAR(r[m].un2, std::sqrt(26.0) * un[m], 30 * tol);
            EXPECT_NEAR(r[m].k_slab, 0.7, tol);
            EXPECT_FALSE(r[m].below_first);
            EXPECT_NEAR(r[m].inside, 1, 1e-9);
        }
    }
}

// Linear in x, y and the height: the axis point is off the cell centres in all three.
TEST (PvTableWind, LinearWindAtTheAxis)
{
    const Field u = [] (double x, double y, double e) { return 2 + 0.11 * x - 0.07 * y + 1.9 * e; };
    const Field v = [] (double x, double y, double e) { return -1 + 0.05 * x + 0.13 * y + 0.8 * e; };
    const Field k = [] (double x, double y, double e) { return 0.4 + 0.02 * x + 0.03 * y - 0.1 * e; };
    for (int mgs : {16, 4}) {
        WCase w(mgs);
        w.set({u, v, constant(0), k});
        // The second table's lower column in x and y is in another 4 x 4 box than its cell.
        const std::vector<steer::PvTable> t{west(7.83, 3.71), west(8.2, 4.3)};
        const auto r = w.wind(t, 2.6);
        for (std::size_t m = 0; m < t.size(); ++m) {
            const double uu = u(t[m].x, t[m].y, 0.78), vv = v(t[m].x, t[m].y, 0.78);
            EXPECT_NEAR(r[m].speed(), std::hypot(uu, vv), 20 * tol);
            EXPECT_NEAR(r[m].direction(), std::atan2(vv, uu) / kDeg, 500 * tol);
            EXPECT_NEAR(r[m].k, k(t[m].x, t[m].y, 0.78), 5 * tol);
        }
    }
}

// On a sloping ground the height counts from the ground of each column.
TEST (PvTableWind, HeightAboveTheLocalGround)
{
    const auto hill = [] (double x, double y) { return 0.4 * std::sin(x * 2 * 180 * kDeg / 16) * std::cos(y * 2 * 180 * kDeg / 8); };
    for (int mgs : {16, 4}) {
        WCase w(mgs, true, true, hill);
        w.set({[] (double, double, double e) { return 1 + 2.5 * e; }, constant(0), constant(0),
               [] (double, double, double e) { return 0.2 + 0.3 * e; }});
        const auto r = w.wind({west(2.83, 0.71)}, 2.6);
        EXPECT_NEAR(r[0].speed(), 1 + 2.5 * 0.78, 20 * tol);
        EXPECT_NEAR(r[0].k, 0.2 + 0.3 * 0.78, 5 * tol);
    }
}

// The slab's means against the cells' shares of it, written out: x in 7.83 -+ 1.3, y in 3.71 -+ 1.4, the height
// 0.53 to 1.03 m.
TEST (PvTableWind, SlabMeansByTheCellsShares)
{
    const auto u = [] (double x, double y, double e) { return 1 + 0.3 * x + 0.2 * y + 2 * e; };
    const auto k = [] (double x, double y, double e) { return 0.1 + 0.05 * x + 0.04 * y + 0.6 * e; };
    double vol = 0, un2 = 0, ks = 0;
    for (int kk = 0; kk < 20; ++kk) {
        for (int j = 0; j < 8; ++j) {
            for (int i = 0; i < 16; ++i) {
                const double s = overlap(i, i + 1, 7.83 - 1.3, 7.83 + 1.3) * overlap(j, j + 1, 3.71 - 1.4, 3.71 + 1.4)
                                 * overlap(0.1 * kk, 0.1 * (kk + 1), 0.53, 1.03);
                const double uc = u(i + 0.5, j + 0.5, 0.1 * (kk + 0.5));
                vol += s;
                un2 += s * std::sqrt(uc * uc + 0.25 + 0.09) * uc;
                ks += s * k(i + 0.5, j + 0.5, 0.1 * (kk + 0.5));
            }
        }
    }
    EXPECT_NEAR(vol, 2.6 * 2.8 * 0.5, 1e-12);
    for (int mgs : {16, 4}) {
        WCase w(mgs);
        w.set({u, constant(0.5), constant(-0.3), k});
        const auto r = w.wind({west(7.83, 3.71)}, 2.6);
        EXPECT_NEAR(r[0].un2, un2 / vol, 100 * tol);
        EXPECT_NEAR(r[0].k_slab, ks / vol, 5 * tol);
        EXPECT_NEAR(r[0].inside, 1, 1e-6);
        // Another angle of the same sign of the wind: the slab is that of |tilt|, u_n keeps its sign.
        steer::PvTable t = west(7.83, 3.71);
        t.tilt = -30;
        const auto n = w.wind({t}, 2.6);
        EXPECT_NEAR(n[0].un2, un2 / vol, 100 * tol);
    }
}

// A flat table's slab is 0.1 chords thick: 0.53 to 0.63 m, 0.7 of the layer from 0.5 m and 0.3 of the next.
TEST (PvTableWind, FlatTable)
{
    WCase w(4);
    w.set({[] (double, double, double e) { return 10 * e; }, constant(0), constant(0), constant(0.5)});
    steer::PvTable t = west(8, 4);
    t.tilt = 0;
    const auto r = w.wind({t}, 2.6);
    EXPECT_NEAR(r[0].un2, 0.7 * 5.5 * 5.5 + 0.3 * 6.5 * 6.5, 100 * tol);
    EXPECT_NEAR(r[0].speed(), 5.3, 20 * tol);
}

// The same table in a field moved with it by half the domain, so that its axis' columns and its slab cross both
// periodic seams and, with 4 x 4 cell boxes, box seams: the same numbers, not a multiple of them.
TEST (PvTableWind, AcrossTheSeamsOnce)
{
    const auto wave = [] (double x, double y, double e, double x0, double y0) {
        return 3 + std::sin((x - x0) * 360 * kDeg / 16) + 0.5 * std::cos((y - y0) * 360 * kDeg / 8) + e;
    };
    auto at = [&] (int mgs, double x0, double y0, double xt, double yt, double pitch) {
        WCase w(mgs);
        const Field u = [=] (double x, double y, double e) { return wave(x, y, e, x0, y0); };
        const Field k = [=] (double x, double y, double e) { return 0.2 * wave(x, y, e, x0 + 1, y0 + 2); };
        w.set({u, constant(0.4), constant(0), k}, true);
        return w.wind({west(xt, yt)}, pitch)[0];
    };
    for (double pitch : {2.6, 20.0}) {   // a slab wider than the domain too
        const auto a = at(16, 0, 0, 7.8, 3.9, pitch);
        for (int mgs : {16, 4}) {
            // The centre at x = 15.8, y = 7.9 and, wrapped the other way, at x = 0.2 and y = 0.1.
            for (const auto& b : {at(mgs, 8, 4, 15.8, 7.9, pitch), at(mgs, 0, 0, 7.8, 3.9, pitch), at(mgs, 8, 4, 31.8, -0.1, pitch)}) {
                EXPECT_NEAR(b.speed(), a.speed(), 50 * tol);
                EXPECT_NEAR(b.k, a.k, 50 * tol);
                EXPECT_NEAR(b.un2, a.un2, 500 * tol);
                EXPECT_NEAR(b.k_slab, a.k_slab, 50 * tol);
                EXPECT_NEAR(b.inside, 1, 1e-6);
            }
        }
    }
    const auto a = at(16, 0, 0, 4.2, 2.1, 2.6), b = at(4, 12, 6, 0.2, 0.1, 2.6);
    EXPECT_NEAR(b.speed(), a.speed(), 50 * tol);
    EXPECT_NEAR(b.un2, a.un2, 500 * tol);
}

TEST (PvTableWind, BelowTheFirstCellCentre)
{
    WCase w(4);
    w.set({[] (double, double, double e) { return 10 * e; }, constant(0), constant(0), constant(0.5)});
    steer::PvTable t = west(8, 4);
    t.tilt = 0;
    t.clearance = 0.03;
    const auto r = w.wind({t, west(8, 4)}, 2.6);
    EXPECT_NEAR(r[0].speed(), 0.5, 5 * tol);   // the first cell centre is at 0.05 m
    EXPECT_TRUE(r[0].below_first);
    EXPECT_FALSE(r[1].below_first);
    const std::string s = steer::PvTableWind("w.csv").report(r);
    EXPECT_NE(s.find("the axis of 1 tables is below the first cell centre"), std::string::npos) << s;
    EXPECT_EQ(s.find("not periodic"), std::string::npos) << s;
}

// Sides that are not periodic. Ghost cells hold a value far off, which must not enter.
TEST (PvTableWind, BesideASideThatIsNotPeriodic)
{
    WCase w(4, false, false);
    w.set({[] (double x, double, double) { return x < 0 || x > 16 ? 1e6 : 2 + x; }, constant(0), constant(0),
           [] (double x, double y, double) { return x < 0 || x > 16 || y < 0 || y > 8 ? 1e6 : 0.1 * x + 0.2 * y; }});
    // Centres within half a cell of the low sides and of the high ones; the slab in x is cut to 0 .. 1.7 m.
    steer::PvTable lo = west(0.4, 0.3), hi = west(15.7, 7.8);
    const auto r = w.wind({lo, hi, west(8, 4)}, 2.6);
    EXPECT_NEAR(r[0].speed(), 2.5, 10 * tol);
    EXPECT_NEAR(r[0].k, 0.05 + 0.1, tol);
    EXPECT_NEAR(r[1].speed(), 17.5, 50 * tol);
    EXPECT_NEAR(r[1].k, 1.55 + 1.5, 10 * tol);
    EXPECT_NEAR(r[0].inside, 1.7 / 2.6 * 1.7 / 2.8, 1e-6);
    // The slab's mean over the part inside: 1 m of the first column, 0.7 m of the second.
    EXPECT_NEAR(r[0].un2, (2.5 * 2.5 + 0.7 * 3.5 * 3.5) / 1.7, 100 * tol);
    EXPECT_NEAR(r[2].inside, 1, 1e-6);
    const std::string s = steer::PvTableWind("w.csv").report(r);
    EXPECT_NE(s.find("the slab of 2 tables"), std::string::npos) << s;
}

TEST (PvTableWind, DirectionIsWhereTheWindBlowsTo)
{
    auto dir = [] (double u, double v) { steer::PvTableWindRow r; r.u = u; r.v = v; return r.direction(); };
    EXPECT_NEAR(dir(1, 0), 0, 1e-12);
    EXPECT_NEAR(dir(0, 2), 90, 1e-12);
    EXPECT_NEAR(dir(-1, 0), 180, 1e-12);
    EXPECT_NEAR(dir(-1, -0.0), 180, 1e-12);
    EXPECT_NEAR(dir(-1, -1), -135, 1e-12);
    EXPECT_EQ(dir(0, 0), 0);
}

TEST (PvTableWind, FileHoldsOneRowPerTable)
{
    WCase w(4);
    w.set({constant(3), constant(4), constant(0), constant(0.7)});
    const std::vector<steer::PvPanel> p{steer::make_pv_panel(west(7.83, 3.71)), steer::make_pv_panel(west(8.2, 4.3))};
    const auto r = steer::pv_table_wind(p, 2.6, w.c.geom, w.q);
    static int n = 0;
    const std::string name = "ut_pv_table_wind_" + std::to_string(n++) + ".csv";
    const steer::PvTableWind f(name);
    auto lines = [&] () {
        // Read on the I/O rank; the count and the content are the same on every rank after the broadcast.
        amrex::Vector<char> buf;
        amrex::ParallelDescriptor::Barrier();
        amrex::ParallelDescriptor::ReadAndBcastFile(name, buf);
        std::istringstream is(buf.data());
        std::vector<std::string> out;
        for (std::string s; std::getline(is, s);) { out.push_back(s); }
        return out;
    };
    f.open(p, 2.6, w.c.geom);
    ASSERT_EQ(lines().size(), 1u);
    EXPECT_EQ(lines()[0], "table,x,y,speed,direction,k,un2,k_slab");
    f.write(r, p);
    const auto l = lines();
    ASSERT_EQ(l.size(), 3u);
    for (int m = 0; m < 2; ++m) {
        double c[8] = {};
        ASSERT_EQ(std::sscanf(l[m + 1].c_str(), "%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf", c, c + 1, c + 2, c + 3, c + 4, c + 5, c + 6, c + 7), 8);
        EXPECT_EQ(c[0], m + 1);
        EXPECT_EQ(c[1], p[m].c[0]);
        EXPECT_EQ(c[2], p[m].c[1]);
        EXPECT_NEAR(c[3], 5, 5 * tol);
        EXPECT_NEAR(c[4], std::atan2(4.0, 3.0) / kDeg, 100 * tol);
        EXPECT_NEAR(c[5], 0.7, tol);
        EXPECT_NEAR(c[6], 15, 30 * tol);
        EXPECT_NEAR(c[7], 0.7, tol);
    }
    amrex::ParallelDescriptor::Barrier();
    if (amrex::ParallelDescriptor::IOProcessor()) { std::remove(name.c_str()); }
    // The horizontal run of a 1 m chord at 30 degrees is 0.866 m.
    std::string what;
    try { f.open(p, 0.86, w.c.geom); } catch (const std::exception& e) { what = e.what(); }
    EXPECT_NE(what.find("pv.pitch must be larger than the panels' horizontal run"), std::string::npos) << what;
    // The domain is 16 m by 8 m.
    what.clear();
    try { f.open(p, 16.1, w.c.geom); } catch (const std::exception& e) { what = e.what(); }
    EXPECT_NE(what.find("pv.pitch must not exceed the domain's longer horizontal side, 16 m"), std::string::npos) << what;
    f.open(p, 16, w.c.geom);
    if (amrex::ParallelDescriptor::IOProcessor()) { std::remove(name.c_str()); }
}
