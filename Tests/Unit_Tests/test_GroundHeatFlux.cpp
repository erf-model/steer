// The ground's heat flux per column (GroundHeatFlux.H):
//   - the shadow of a panel on flat ground: its corners for a flat panel by hand, and its area L w |n . s| / s_z over
//     a sweep of tilt, azimuth and sun position;
//   - the union of convex polygons against hand areas (overlapping, nested, disjoint, coincident, three-way);
//   - the shaded share of each column: the hand shares of a shadow across columns, the sum against the shadow's
//     area, two overlapping row shadows, a shadow across a periodic seam, on one box and on uneven boxes;
//   - q = f q_shaded + (1 - f) q_sunlit, exact at f = 0 and 1;
//   - the file map: a file of one value gives it exactly, k = 1 gives each point's value at its column, and a value
//     above 1 K m/s aborts naming the key;
//   - the surface layer with a map: a uniform map is the scalar bit for bit (surface state, ghost fill, ground
//     fluxes); with a map of two values each column is that of a uniform run with its own flux (u*, 1/L, k_w, the
//     theta flux through the ground and the ghost fill's theta below it).
#include "BoundaryConditions.H"
#include "GroundHeatFlux.H"
#include "PvArray.H"
#include "SurfaceLayer.H"
#include "SurfaceRoughness.H"
#include "TransportTestHelpers.H"

#include <AMReX_ParmParse.H>

#include <gtest/gtest.h>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace fs = std::filesystem;

namespace {

using steer::GroundPoint;
using steer::GroundPolygon;
using steer::Loc;
using steer::SurfaceLayerOptions;
using steer::ptest::PCase;
using steer::trtest::tol;

constexpr double kPi = 3.14159265358979323846;
const steer::BuoyancyOptions kBuoy{};
const steer::CoriolisOptions kNoCoriolis{};

GroundPolygon rect (double x0, double y0, double x1, double y1) { return {{x0, y0}, {x1, y0}, {x1, y1}, {x0, y1}}; }

// A flat mesh, nx x ny x 16 cells over Lx x Ly, 0.5 m first layer, ratio 1.1, boxes of mgs cells.
PCase flat_case (int nx, int ny, double Lx, double Ly, int mgs, bool periodic)
{
    PCase c;
    c.in.mesh.n_cell = amrex::IntVect(nx, ny, 16);
    c.in.mesh.prob_hi = {static_cast<amrex::Real>(Lx), static_cast<amrex::Real>(Ly), amrex::Real(200)};
    c.in.mesh.is_periodic = {periodic ? 1 : 0, periodic ? 1 : 0, 0};
    c.in.mesh.max_grid_size = {mgs, mgs};
    c.in.mesh.dz0 = amrex::Real(0.5);
    c.in.mesh.stretch_ratio = amrex::Real(1.1);
    c.in.mesh.stretch_ratio_given = true;
    c.in.terrain.smoothing = 0;
    c.make([] (double, double) { return 0.0; });
    return c;
}

amrex::FArrayBox host_copy (const amrex::MultiFab& mf, const amrex::MFIter& mfi)
{
    amrex::FArrayBox f(mf[mfi].box(), mf.nComp(), amrex::The_Pinned_Arena());
    f.copy<amrex::RunOn::Device>(mf[mfi], mf[mfi].box());
    amrex::Gpu::streamSynchronize();
    return f;
}

// The value of a ground-slab field at column (i, j) (valid columns; every rank gets it).
double at (const amrex::MultiFab& mf, int i, int j)
{
    double v = 0;
    for (amrex::MFIter mfi(mf, false); mfi.isValid(); ++mfi) {
        const amrex::IntVect iv(i, j, mfi.validbox().smallEnd(2));
        if (mfi.validbox().contains(iv)) { v = host_copy(mf, mfi)(iv); }
    }
    amrex::ParallelDescriptor::ReduceRealSum(v);
    return v;
}

// The points where a and b differ (NaN equals NaN) over each box grown by ng, all ranks.
amrex::Long count_differ (const amrex::MultiFab& a, const amrex::MultiFab& b, const amrex::IntVect& ng)
{
    amrex::Long n = 0;
    for (amrex::MFIter mfi(a, false); mfi.isValid(); ++mfi) {
        const auto x = host_copy(a, mfi), y = host_copy(b, mfi);
        amrex::LoopOnCpu(amrex::grow(mfi.validbox(), ng), [&] (int i, int j, int k) {
            for (int m = 0; m < a.nComp(); ++m) {
                const double p = x(amrex::IntVect(i, j, k), m), q = y(amrex::IntVect(i, j, k), m);
                if (!(p == q) && !(p != p && q != q)) { ++n; }
            }
        });
    }
    amrex::ParallelDescriptor::ReduceLongSum(n);
    return n;
}

std::string write_points (const std::string& name, const std::function<void(std::ofstream&)>& body)
{
    const fs::path dir = fs::temp_directory_path() / ("steer_q_" + std::to_string(amrex::ParallelDescriptor::NProcs()));
    const std::string file = (dir / name).string();
    if (amrex::ParallelDescriptor::IOProcessor()) {
        fs::create_directories(dir);
        std::ofstream os(file);
        os.precision(17);
        body(os);
    }
    amrex::ParallelDescriptor::Barrier();
    return file;
}

std::string abort_message (const std::function<void()>& f)
{
    try {
        f();
    } catch (const std::runtime_error& e) {
        return e.what();
    }
    return "";
}

// A log-law wind along x over flat ground (u* 0.4 m/s, z0 0.05 m), theta 300 K.
void log_state (steer::State& q, const PCase& c)
{
    q.define(c.ba, c.dm);
    amrex::MultiFab::Copy(q.z_phys_nd, c.z, 0, 0, 1, c.z.nGrow());
    steer::trtest::fill_loc(q.u, Loc::xface, c, [] (double x, double y, double z) {
        return 0.4 / 0.41 * std::log((std::max(z, 0.0) + 0.05) / 0.05) * (1 + 0.05 * std::sin(0.03 * x + 0.02 * y));
    });
    q.v.setVal(0.0);
    q.w.setVal(0.0);
    q.theta.setVal(300.0);
    q.tke.setVal(0.3);
    q.p.setVal(0.0);
}

} // namespace

// A flat panel (tilt 0) 4 m x 2 m at 1.5 m, its row axis along x (facing south): with the sun at zenith 45 deg in the
// south its shadow is the panel moved 1.5 m north; with the sun in the east, 1.5 tan(30) m west.
TEST(GroundHeatFlux, ShadowOfAFlatPanelByHand)
{
    const steer::PvPanel s = steer::make_pv_panel(steer::PvTable{10, 20, 180, 0, 4, 2, 1.5});
    GroundPolygon p = steer::pv_shadow(s, 45, 180);
    ASSERT_EQ(p.size(), 4U);
    double x0 = 1e9, x1 = -1e9, y0 = 1e9, y1 = -1e9;
    for (const auto& v : p) { x0 = std::min(x0, v[0]); x1 = std::max(x1, v[0]); y0 = std::min(y0, v[1]); y1 = std::max(y1, v[1]); }
    EXPECT_NEAR(x0, 8, 1e-12);
    EXPECT_NEAR(x1, 12, 1e-12);
    EXPECT_NEAR(y0, 19 + 1.5, 1e-12);
    EXPECT_NEAR(y1, 21 + 1.5, 1e-12);
    EXPECT_NEAR(steer::polygon_area(p), 8, 1e-12);
    p = steer::pv_shadow(s, 30, 90);
    x0 = 1e9;
    for (const auto& v : p) { x0 = std::min(x0, v[0]); }
    EXPECT_NEAR(x0, 8 - 1.5 * std::tan(kPi / 6), 1e-12);
}

// The shadow's area is the panel's area times |n . s| / s_z, s the unit vector to the sun and n the panel's normal,
// over a sweep of tilts, panel azimuths and sun positions.
TEST(GroundHeatFlux, ShadowAreaIsTheProjectedArea)
{
    double worst = 0;
    for (const double tilt : {0.0, 10.0, 25.0, 40.0, 60.0}) {
        for (const double az : {90.0, 180.0, 213.0, 270.0}) {
            const steer::PvPanel s = steer::make_pv_panel(steer::PvTable{3, 4, az, tilt, 7.5, 2.3, 0.6});
            for (const double zen : {0.0, 20.0, 45.0, 70.0, 85.0}) {
                for (const double saz : {0.0, 77.0, 180.0, 300.0}) {
                    const double z = zen * kPi / 180, a = saz * kPi / 180;
                    const double sun[3] = {std::sin(z) * std::sin(a), std::sin(z) * std::cos(a), std::cos(z)};
                    const double want = 7.5 * 2.3 * std::abs(steer::pv_dot3(s.n, sun)) / sun[2];
                    const double got = steer::polygon_area(steer::pv_shadow(s, zen, saz));
                    worst = std::max(worst, std::abs(got - want) / std::max(want, 1.0));
                }
            }
        }
    }
    EXPECT_LT(worst, 1e-12);
}

// The union of convex polygons: two unit squares overlapping by a quarter (1.75), one inside another (the outer's
// area), disjoint (the sum), coincident (one), three overlapping strips, a triangle across a square, edges that cross
// away from every vertex, and two clips.
TEST(GroundHeatFlux, UnionAreaByHand)
{
    EXPECT_NEAR(steer::union_area({rect(0, 0, 1, 1), rect(0.5, 0.5, 1.5, 1.5)}), 1.75, 1e-14);
    EXPECT_NEAR(steer::union_area({rect(0, 0, 3, 3), rect(1, 1, 2, 2)}), 9, 1e-14);
    EXPECT_NEAR(steer::union_area({rect(0, 0, 1, 1), rect(2, 0, 3, 2)}), 3, 1e-14);
    EXPECT_NEAR(steer::union_area({rect(0, 0, 1, 1), rect(0, 0, 1, 1)}), 1, 1e-14);
    EXPECT_NEAR(steer::union_area({rect(0, 0, 4, 1), rect(0, 0.5, 4, 1.5), rect(0, 1, 4, 2)}), 8, 1e-14);
    // A triangle (0,0) (2,0) (0,2) and the square [1,2] x [0,1]: 2 + 1 - 0.5 (their overlap).
    EXPECT_NEAR(steer::union_area({GroundPolygon{{0, 0}, {2, 0}, {0, 2}}, rect(1, 0, 2, 1)}), 2.5, 1e-14);
    // A rotated square (diamond of half-diagonal 1 at the origin, area 2) clipped to x >= 0: 1.
    const GroundPolygon d{{1, 0}, {0, 1}, {-1, 0}, {0, -1}};
    EXPECT_NEAR(steer::polygon_area(steer::clip_to_rectangle(d, 0, -5, 5, 5)), 1, 1e-14);
    EXPECT_TRUE(steer::clip_to_rectangle(d, 2, 2, 3, 3).empty());
    // A slanted edge across a bound: the triangle (0,0) (4,0) (0,4) clipped to x >= 1 keeps (1,0) (4,0) (1,3): 4.5.
    const GroundPolygon tri{{0, 0}, {4, 0}, {0, 4}};
    EXPECT_NEAR(steer::polygon_area(steer::clip_to_rectangle(tri, 1, -1, 5, 5)), 4.5, 1e-14);
    // Edges that cross where neither polygon has a vertex: the square [0,2]^2 and the triangle (0.5,0.5) (3,0.5)
    // (0.5,3), whose long edge x + y = 3.5 crosses the square's top at x = 1.5: 4 + 3.125 - (2.25 - 0.125) = 5.
    EXPECT_NEAR(steer::union_area({rect(0, 0, 2, 2), GroundPolygon{{0.5, 0.5}, {3, 0.5}, {0.5, 3}}}), 5, 1e-14);
}

// The shaded share of each column of a 16 x 12 grid of 1 m cells (one box, then 4 x 4 boxes, then uneven 8 x 3
// boxes): a flat 4 m x 2 m panel at 1 m with the sun overhead shades [6.25, 10.25] x [3.5, 5.5] (hand shares at its
// edges); a 30 deg sun in the south moves it 1 m tan 30 north; two rows whose shadows overlap give the hand union; a
// shadow across the periodic x seam keeps its area, which a wall face cuts.
TEST(GroundHeatFlux, ShadedShareOfColumns)
{
    const steer::PvPanel flat = steer::make_pv_panel(steer::PvTable{8.25, 4.5, 180, 0, 4, 2, 1});
    for (const int mgs : {16, 4, 3}) {
        for (const bool periodic : {false, true}) {
            const amrex::Box dom(amrex::IntVect(0, 0, 0), amrex::IntVect(15, 11, 3));
            const amrex::RealBox rb({0, 0, 0}, {16, 12, 4});
            const amrex::Geometry geom(dom, rb, 0, {periodic ? 1 : 0, periodic ? 1 : 0, 0});
            amrex::BoxArray ba(dom);
            ba.maxSize(amrex::IntVect(mgs == 3 ? 8 : mgs, mgs, 4));
            const amrex::DistributionMapping dm(ba);
            amrex::MultiFab f;
            steer::shaded_fraction({flat}, 0, 0, geom, ba, dm, f);
            EXPECT_NEAR(at(f, 6, 3), 0.75 * 0.5, 1e-14);
            EXPECT_NEAR(at(f, 7, 4), 1, 1e-14);
            EXPECT_NEAR(at(f, 10, 5), 0.25 * 0.5, 1e-14);
            EXPECT_NEAR(at(f, 11, 4), 0, 1e-14);
            EXPECT_NEAR(steer::shaded_area(f, geom), 8, tol(1e-12, 1e-5));
            // The sun at 30 deg in the south: the same area, moved north.
            steer::shaded_fraction({flat}, 30, 180, geom, ba, dm, f);
            EXPECT_NEAR(steer::shaded_area(f, geom), 8, tol(1e-12, 1e-5));
            EXPECT_NEAR(at(f, 7, 4), 5 - (3.5 + std::tan(kPi / 6)), tol(1e-12, 1e-6));
            // Two rows 1.5 m apart (y = 4.5 and 6): with the sun overhead their 2 m shadows overlap by 0.5 m: union 4 x 3.5.
            const steer::PvPanel second = steer::make_pv_panel(steer::PvTable{8.25, 6, 180, 0, 4, 2, 1});
            steer::shaded_fraction({flat, second}, 0, 0, geom, ba, dm, f);
            EXPECT_NEAR(steer::shaded_area(f, geom), 14, tol(1e-12, 1e-5));
            EXPECT_NEAR(at(f, 8, 5), 1, 1e-14);   // shaded by both, counted once
            // A panel across the x seam (centre 15.5, length 4): periodic keeps 8 m^2, walls keep the 2.5 m inside.
            const steer::PvPanel seam = steer::make_pv_panel(steer::PvTable{15.5, 4.5, 180, 0, 4, 2, 1});
            steer::shaded_fraction({seam}, 0, 0, geom, ba, dm, f);
            EXPECT_NEAR(steer::shaded_area(f, geom), periodic ? 8 : 5, tol(1e-12, 1e-5));
            if (periodic) {
                EXPECT_NEAR(at(f, 0, 4), 1, 1e-14);
                // The ghost column left of x = 0 images column 15, which is shaded.
                double g = 0;
                for (amrex::MFIter mfi(f, false); mfi.isValid(); ++mfi) {
                    const amrex::IntVect iv(-1, 4, 0);
                    if (mfi.validbox().smallEnd(0) == 0 && mfi.validbox().contains(amrex::IntVect(0, 4, 0))) {
                        g = host_copy(f, mfi)(iv);
                    }
                }
                amrex::ParallelDescriptor::ReduceRealSum(g);
                EXPECT_NEAR(g, 1, 1e-14);
            }
        }
    }
}

// q = f q_shaded + (1 - f) q_sunlit: exact at f = 0 and 1, linear between.
TEST(GroundHeatFlux, ShadowFluxIsTheShareWeightedMean)
{
    const amrex::Box dom(amrex::IntVect(0, 0, 0), amrex::IntVect(15, 11, 3));
    const amrex::Geometry geom(dom, amrex::RealBox({0, 0, 0}, {16, 12, 4}), 0, {0, 0, 0});
    amrex::BoxArray ba(dom);
    ba.maxSize(4);
    const amrex::DistributionMapping dm(ba);
    const steer::PvPanel flat = steer::make_pv_panel(steer::PvTable{8.25, 4.5, 180, 0, 4, 2, 1});
    amrex::MultiFab f, q;
    steer::shaded_fraction({flat}, 0, 0, geom, ba, dm, f);
    const amrex::Real qs = amrex::Real(0.13), qh = amrex::Real(0.021);
    steer::shadow_heat_flux(f, qs, qh, q);
    EXPECT_EQ(at(q, 0, 0), static_cast<double>(qs));
    EXPECT_EQ(at(q, 7, 4), static_cast<double>(qh));
    EXPECT_NEAR(at(q, 6, 3), 0.375 * 0.021 + 0.625 * 0.13, tol(1e-15, 1e-7));
}

// The file: one value everywhere (to round-off); with terrain.idw_neighbors = 1 each column takes the value of the point at its
// centre; a value of 1.5 K m/s, a value that is not finite and too many neighbours abort naming the key.
TEST(GroundHeatFlux, FileMap)
{
    PCase c = flat_case(8, 8, 400, 400, 4, false);
    amrex::MultiFab m;
    const std::string one = write_points("one.xyz", [] (std::ofstream& os) { os << "100 100 0.0731\n"; });
    steer::read_heat_flux_map(one, "bc.surface_heat_flux_file", 1, 2.0, c.geom, c.ba, c.dm, m);
    // The weighted mean of one value: that value to the last bit or two (w v / w).
    EXPECT_NEAR(m.min(0), 0.0731, tol(1e-16, 1e-9));
    EXPECT_NEAR(m.max(0), 0.0731, tol(1e-16, 1e-9));
    const std::string grid = write_points("grid.xyz", [] (std::ofstream& os) {
        for (int j = 0; j < 8; ++j) {
            for (int i = 0; i < 8; ++i) { os << 25 + 50 * i << " " << 25 + 50 * j << " " << 0.01 * i - 0.02 * j << "\n"; }
        }
    });
    steer::read_heat_flux_map(grid, "bc.surface_heat_flux_file", 1, 2.0, c.geom, c.ba, c.dm, m);
    double worst = 0;
    for (int j = 0; j < 8; ++j) {
        for (int i = 0; i < 8; ++i) { worst = std::max(worst, std::abs(at(m, i, j) - (0.01 * i - 0.02 * j))); }
    }
    EXPECT_LT(worst, tol(1e-16, 1e-8));
    const std::string big = write_points("big.xyz", [] (std::ofstream& os) { os << "0 0 1.5\n10 10 0.1\n"; });
    const std::string what = abort_message([&] {
        steer::read_heat_flux_map(big, "bc.surface_heat_flux_file", 1, 2.0, c.geom, c.ba, c.dm, m);
    });
    EXPECT_NE(what.find("bc.surface_heat_flux_file"), std::string::npos) << what;
    EXPECT_NE(what.find("1 points have |q| above 1 K m/s"), std::string::npos) << what;
    // A value that is not finite, and more neighbours than points.
    const std::string nan = write_points("nan.xyz", [] (std::ofstream& os) { os << "0 0 nan\n10 10 0.1\n"; });
    const std::string w2 = abort_message([&] {
        steer::read_heat_flux_map(nan, "bc.surface_heat_flux_file", 1, 2.0, c.geom, c.ba, c.dm, m);
    });
    EXPECT_NE(w2.find("1 lines hold a value that is not finite"), std::string::npos) << w2;
    const std::string w3 = abort_message([&] {
        steer::read_heat_flux_map(one, "bc.surface_heat_flux_file", 2, 2.0, c.geom, c.ba, c.dm, m);
    });
    EXPECT_NE(w3.find("terrain.idw_neighbors = 2 must be between 1 and the number of points (1)"), std::string::npos) << w3;
}

// A uniform map of q is the scalar q bit for bit: the surface state, the ghost fill and the ground fluxes, at the
// first centre and with a reference height.
TEST(GroundHeatFlux, UniformMapIsTheScalarBitForBit)
{
    PCase c = flat_case(16, 12, 160, 120, 5, true);
    const amrex::Real q0 = amrex::Real(0.07);
    amrex::MultiFab map(steer::ground_slab(c.ba), c.dm, 1, amrex::IntVect(1, 1, 0));
    map.setVal(q0);
    for (const amrex::Real zref : {amrex::Real(0), amrex::Real(10)}) {
        SurfaceLayerOptions scalar;
        scalar.z0 = amrex::Real(0.05);
        scalar.stability = SurfaceLayerOptions::Stability::heat_flux;
        scalar.heat_flux = q0;
        scalar.zref = zref;
        SurfaceLayerOptions mapped = scalar;
        mapped.heat_flux = amrex::Real(-0.03);   // not read with a map
        mapped.heat_flux_map = &map;
        steer::State q;
        log_state(q, c);
        steer::SurfaceState s1, s2;
        steer::compute_surface_state(q, scalar, kBuoy, c.mesh, c.geom, s1);
        steer::compute_surface_state(q, mapped, kBuoy, c.mesh, c.geom, s2);
        const amrex::IntVect g1(1, 1, 0);
        for (auto [a, b] : {std::pair{&s1.ustar, &s2.ustar}, std::pair{&s1.inv_L, &s2.inv_L}, std::pair{&s1.kwall, &s2.kwall},
                            std::pair{&s1.tau, &s2.tau}, std::pair{&s1.qflux, &s2.qflux}}) {
            EXPECT_EQ(count_differ(*a, *b, g1), 0);
        }
        EXPECT_FALSE(s1.heat_flux_map);
        EXPECT_TRUE(s2.heat_flux_map);
        const steer::BoundaryInputs bin;
        const steer::BoundaryConditions bc(bin, c.geom, c.mesh, kNoCoriolis);
        steer::State qa, qb;
        log_state(qa, c);
        log_state(qb, c);
        bc.fill_ghosts(qa, &scalar, kBuoy);
        bc.fill_ghosts(qb, &mapped, kBuoy);
        EXPECT_EQ(count_differ(qa.u, qb.u, amrex::IntVect(2)), 0);
        EXPECT_EQ(count_differ(qa.theta, qb.theta, amrex::IntVect(2)), 0);
        EXPECT_EQ(count_differ(qa.tke, qb.tke, amrex::IntVect(2)), 0);
        // The theta flux through the ground.
        amrex::MultiFab Gu(amrex::convert(c.ba, amrex::IntVect(1, 0, 1)), c.dm, 1, 0);
        amrex::MultiFab Gv(amrex::convert(c.ba, amrex::IntVect(0, 1, 1)), c.dm, 1, 0);
        amrex::MultiFab Gt1(amrex::convert(c.ba, amrex::IntVect(0, 0, 1)), c.dm, 1, 0), Gk(Gt1.boxArray(), c.dm, 1, 0);
        amrex::MultiFab Gt2(Gt1.boxArray(), c.dm, 1, 0);
        Gt1.setVal(0);
        Gt2.setVal(0);
        steer::set_ground_fluxes(s1, scalar, Gu, Gv, Gt1, Gk);
        steer::set_ground_fluxes(s2, mapped, Gu, Gv, Gt2, Gk);
        EXPECT_EQ(count_differ(Gt1, Gt2, amrex::IntVect(0)), 0);
    }
}

// A map of two values (q = 0.15 K m/s for x < 80 m, -0.02 K m/s beyond): each column is that of a uniform run with
// its own flux, bit for bit: u*, 1/L and k_w, the theta flux through the ground (-q |A|) and the ghost fill's theta
// below the ground. Two uniform runs differ (not vacuous).
TEST(GroundHeatFlux, EachColumnTakesItsOwnFlux)
{
    PCase c = flat_case(16, 12, 160, 120, 5, true);
    const amrex::Real qw = amrex::Real(0.15), qe = amrex::Real(-0.02);
    auto side = [&] (int i) { return i < 8 ? qw : qe; };
    amrex::MultiFab map(steer::ground_slab(c.ba), c.dm, 1, amrex::IntVect(1, 1, 0));
    for (amrex::MFIter mfi(map, false); mfi.isValid(); ++mfi) {
        amrex::FArrayBox h(mfi.fabbox(), 1, amrex::The_Pinned_Arena());
        amrex::LoopOnCpu(mfi.fabbox(), [&] (int i, int j, int k) {
            h(amrex::IntVect(i, j, k)) = side(((i % 16) + 16) % 16);   // periodic ghost columns
        });
        map[mfi].copy<amrex::RunOn::Device>(h, mfi.fabbox(), 0, mfi.fabbox(), 0, 1);
        amrex::Gpu::streamSynchronize();
    }
    SurfaceLayerOptions om, ow, oe;
    for (SurfaceLayerOptions* o : {&om, &ow, &oe}) {
        o->z0 = amrex::Real(0.05);
        o->stability = SurfaceLayerOptions::Stability::heat_flux;
    }
    om.heat_flux_map = &map;
    ow.heat_flux = qw;
    oe.heat_flux = qe;
    steer::State q;
    log_state(q, c);
    steer::SurfaceState sm, sw, se;
    steer::compute_surface_state(q, om, kBuoy, c.mesh, c.geom, sm);
    steer::compute_surface_state(q, ow, kBuoy, c.mesh, c.geom, sw);
    steer::compute_surface_state(q, oe, kBuoy, c.mesh, c.geom, se);
    EXPECT_GT(count_differ(sw.ustar, se.ustar, amrex::IntVect(0)), 0);
    auto pick = [&] (const amrex::MultiFab& m, const amrex::MultiFab& w, const amrex::MultiFab& e, const amrex::IntVect& ng) {
        amrex::Long wrong = 0;
        for (amrex::MFIter mfi(m, false); mfi.isValid(); ++mfi) {
            const auto a = host_copy(m, mfi), b = host_copy(w, mfi), d = host_copy(e, mfi);
            amrex::LoopOnCpu(amrex::grow(mfi.validbox(), ng), [&] (int i, int j, int k) {
                const amrex::IntVect iv(i, j, k);
                const int ii = ((i % 16) + 16) % 16;
                for (int n = 0; n < m.nComp(); ++n) {
                    if (a(iv, n) != (ii < 8 ? b(iv, n) : d(iv, n))) { ++wrong; }
                }
            });
        }
        amrex::ParallelDescriptor::ReduceLongSum(wrong);
        return wrong;
    };
    const amrex::IntVect g1(1, 1, 0);
    EXPECT_EQ(pick(sm.ustar, sw.ustar, se.ustar, g1), 0);
    EXPECT_EQ(pick(sm.inv_L, sw.inv_L, se.inv_L, g1), 0);
    EXPECT_EQ(pick(sm.kwall, sw.kwall, se.kwall, g1), 0);
    EXPECT_EQ(pick(sm.qflux, sw.qflux, se.qflux, g1), 0);
    // The theta flux through the ground: -q |A| (|A| = 1 on flat ground).
    amrex::MultiFab Gu(amrex::convert(c.ba, amrex::IntVect(1, 0, 1)), c.dm, 1, 0);
    amrex::MultiFab Gv(amrex::convert(c.ba, amrex::IntVect(0, 1, 1)), c.dm, 1, 0);
    amrex::MultiFab Gt(amrex::convert(c.ba, amrex::IntVect(0, 0, 1)), c.dm, 1, 0), Gk(Gt.boxArray(), c.dm, 1, 0);
    Gt.setVal(0);
    steer::set_ground_fluxes(sm, om, Gu, Gv, Gt, Gk);
    amrex::Long wrong = 0;
    for (amrex::MFIter mfi(Gt, false); mfi.isValid(); ++mfi) {
        const auto g = host_copy(Gt, mfi);
        amrex::Box b = amrex::enclosedCells(mfi.validbox());
        b.setBig(2, b.smallEnd(2));
        amrex::LoopOnCpu(b, [&] (int i, int j, int k) {
            if (g(amrex::IntVect(i, j, k)) != -side(i)) { ++wrong; }
        });
    }
    amrex::ParallelDescriptor::ReduceLongSum(wrong);
    EXPECT_EQ(wrong, 0);
    // The ghost fill's theta below each valid column, as in the uniform run with its side's flux.
    const steer::BoundaryInputs bin;
    const steer::BoundaryConditions bc(bin, c.geom, c.mesh, kNoCoriolis);
    steer::State qm, qa, qb;
    log_state(qm, c);
    log_state(qa, c);
    log_state(qb, c);
    bc.fill_ghosts(qm, &om, kBuoy);
    bc.fill_ghosts(qa, &ow, kBuoy);
    bc.fill_ghosts(qb, &oe, kBuoy);
    wrong = 0;
    for (amrex::MFIter mfi(qm.theta, false); mfi.isValid(); ++mfi) {
        const auto m = host_copy(qm.theta, mfi), a = host_copy(qa.theta, mfi), b = host_copy(qb.theta, mfi);
        amrex::Box gb = mfi.validbox();
        gb.setRange(2, -2, 2);
        amrex::LoopOnCpu(gb, [&] (int i, int j, int k) {
            const amrex::IntVect iv(i, j, k);
            if (m(iv) != (i < 8 ? a(iv) : b(iv))) { ++wrong; }
        });
    }
    amrex::ParallelDescriptor::ReduceLongSum(wrong);
    EXPECT_EQ(wrong, 0);
    EXPECT_GT(count_differ(qa.theta, qb.theta, amrex::IntVect(0, 0, 2)), 0);
}

// The keys: bc.surface_heat_flux_file with a neutral surface is refused naming it; the shadow's three keys together,
// with their ranges; the refusals that need other namespaces (check_ground_heat_flux), one at a time.
TEST(GroundHeatFlux, InputsAreChecked)
{
    SurfaceLayerOptions o;
    o.heat_flux_file = "q.xyz";
    auto err = steer::check_surface_layer_options(o);
    ASSERT_EQ(err.size(), 1U);
    EXPECT_NE(err[0].find("heat_flux_file is set but the stability is neutral"), std::string::npos) << err[0];
    o.stability = SurfaceLayerOptions::Stability::heat_flux;
    EXPECT_TRUE(steer::check_surface_layer_options(o).empty());

    steer::PvOptions pv;
    pv.type = steer::PvType::panels;
    pv.type_name = "panels";
    pv.chord = 2;
    pv.table_length = 4;
    pv.pitch = 5;
    pv.clearance = 0.5;
    pv.given = {"type", "chord", "table_length", "pitch", "clearance", "sun_zenith"};
    pv.sun_zenith = 86;
    auto join = [] (const std::vector<std::string>& e) { std::string s; for (const auto& x : e) { s += x + "\n"; } return s; };
    std::string all = join(steer::check_pv_options(pv));
    EXPECT_NE(all.find("pv.sun_zenith must be in [0, 85] deg"), std::string::npos) << all;
    EXPECT_NE(all.find("pv.sun_azimuth is required with any of pv.sun_zenith"), std::string::npos) << all;
    EXPECT_NE(all.find("pv.shaded_heat_flux is required with any of pv.sun_zenith"), std::string::npos) << all;
    pv.given.emplace_back("sun_azimuth");
    pv.given.emplace_back("shaded_heat_flux");
    pv.sun_zenith = 30;
    pv.sun_azimuth = 360;
    pv.shaded_heat_flux = -1.2;
    all = join(steer::check_pv_options(pv));
    EXPECT_NE(all.find("pv.sun_azimuth must be in [0, 360) deg"), std::string::npos) << all;
    EXPECT_NE(all.find("pv.shaded_heat_flux must be finite with |q| <= 1 K m/s"), std::string::npos) << all;
    pv.sun_azimuth = 359.9;
    pv.shaded_heat_flux = 0.02;
    all = join(steer::check_pv_options(pv));
    EXPECT_EQ(all.find("pv.sun"), std::string::npos) << all;
    EXPECT_EQ(all.find("shaded_heat_flux"), std::string::npos) << all;
    EXPECT_TRUE(pv.shadow());

    // The refusals that need the other namespaces: one setting at a time from an accepted one.
    steer::GroundHeatFluxSetting ok;
    ok.shadow = true;
    ok.solve = true;
    ok.heat_flux_surface = true;
    EXPECT_TRUE(steer::check_ground_heat_flux(ok).empty());
    auto only = [&] (const steer::GroundHeatFluxSetting& g, const std::string& want) {
        const auto e = steer::check_ground_heat_flux(g);
        EXPECT_EQ(e.size(), 1U) << join(e);
        EXPECT_NE(join(e).find(want), std::string::npos) << join(e);
    };
    steer::GroundHeatFluxSetting g = ok;
    g.solve = false;
    only(g, "pv.sun_zenith has no effect without steady.stage");
    g = ok;
    g.heat_flux_surface = false;
    only(g, "pv.sun_zenith needs bc.zlo = surface_layer and bc.surface_stability = heat_flux");
    g = ok;
    g.file = true;
    only(g, "pv.sun_zenith and bc.surface_heat_flux_file cannot both be given");
    g = ok;
    g.column_flux = true;
    only(g, "pv.sun_zenith is not supported with init.column_stability = mol");
    steer::GroundHeatFluxSetting f = ok;
    f.shadow = false;
    f.file = true;
    EXPECT_TRUE(steer::check_ground_heat_flux(f).empty());
    g = f;
    g.solve = false;
    only(g, "bc.surface_heat_flux_file has no effect without steady.stage");
    g = f;
    g.nests = true;
    only(g, "bc.surface_heat_flux_file is not supported with nests yet");
    g = f;
    g.column_flux = true;
    only(g, "bc.surface_heat_flux_file is not supported with init.column_stability = mol");
}
