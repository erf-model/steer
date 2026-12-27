// init.slope_wind_file (SlopeWind.H): the layer added at a u or v point keeps the volume flux u_s d of its two columns
// on any layers (also a layer thinner than the first cell), wraps in a periodic direction and takes the nearest column
// past a face; over a tilted plane the added w is the closed form of air that follows the coordinate surfaces; on a
// checkpoint's state a layer of nothing changes nothing, whatever its ghost cells hold, and a real one leaves a wind
// that conserves mass; the file's problems and the refusals are named; the checkpoint's record.
#include "BoundaryConditions.H"
#include "Initializer.H"
#include "PoissonTestHelpers.H"
#include "SlopeWind.H"
#include "TransportTestHelpers.H"

#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Utility.H>

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <limits>
#include <string>
#include <vector>

namespace {

using steer::BoundaryInputs;
using steer::FaceType;
using steer::InitOptions;
using steer::PoissonFace;
using steer::ptest::PCase;
using steer::trtest::tol;

// 24 x 20 x 10 cells in four boxes of unequal size, 1000 x 800 x 500 m, layers growing by 1.3 from about 11.7 m;
// periodic in x when asked, never in y.
template <class H>
PCase make_mesh (const H& h, bool periodic_x)
{
    PCase c;
    c.in.mesh.n_cell = amrex::IntVect(24, 20, 10);
    c.in.mesh.prob_hi = {1000, 800, 500};
    c.in.mesh.is_periodic = {periodic_x, 0, 0};
    c.in.mesh.max_grid_size = {16, 16};
    const double r = 1.3;
    c.in.mesh.dz0 = static_cast<amrex::Real>(500 * (r - 1) / (std::pow(r, 10) - 1));
    c.in.mesh.stretch_ratio = static_cast<amrex::Real>(r);
    c.in.mesh.stretch_ratio_given = true;
    c.in.terrain.smoothing = 0;
    c.make(h);
    steer::trtest::smooth_vertical_ghost_nodes(c);
    return c;
}

double hill (double x, double y)
{
    const double dx = x - 500, dy = y - 400;
    return 60 * std::exp(-(dx * dx + dy * dy) / (200.0 * 200.0));
}

void define_state (steer::State& q, const PCase& c)
{
    q.define(c.ba, c.dm);
    amrex::MultiFab::Copy(q.z_phys_nd, c.z, 0, 0, 1, c.z.nGrow());
}

amrex::MultiFab on_host (const amrex::MultiFab& mf)
{
    amrex::MultiFab h(mf.boxArray(), mf.DistributionMap(), mf.nComp(), mf.nGrow(),
                      amrex::MFInfo().SetArena(amrex::The_Pinned_Arena()));
    amrex::dtoh_memcpy(h, mf);
    return h;
}

// The layer of column (i, j): from thinner than the first cell (1 m) to several cells deep, no symmetry.
double layer (int c, int i, int j)
{
    if (c == 0) { return ((i + 2 * j) % 5 == 0) ? 0.0 : 1.0 + 3.7 * i + 1.9 * j; }
    return c == 1 ? 0.8 + 0.11 * i - 0.07 * j : -0.5 + 0.03 * i * j * 0.2 + 0.05 * j;
}

template <class F>
std::vector<double> table (const F& f)
{
    std::vector<double> v;
    for (int c = 0; c < 3; ++c) {
        for (int j = 0; j < 20; ++j) {
            for (int i = 0; i < 24; ++i) { v.push_back(f(c, i, j)); }
        }
    }
    return v;
}

// u_s d (or v_s d) of a column, the index wrapped or clamped as the solver should.
double column_flux (int c, int i, int j, bool periodic_x)
{
    const int ii = periodic_x ? (i + 24) % 24 : std::min(std::max(i, 0), 23);
    const int jj = std::min(std::max(j, 0), 19);
    return layer(0, ii, jj) * layer(c, ii, jj);
}

// The largest error of the added wind's flux over the depth, at the faces of direction d within one ghost layer, and of
// the row below the ground (which must equal the first).
double flux_error (const amrex::MultiFab& vel, const amrex::MultiFab& nodes, int d, bool periodic_x)
{
    const amrex::MultiFab h = on_host(vel), z = on_host(nodes);
    double worst = 0;
    amrex::Long seen = 0;
    for (amrex::MFIter mfi(h); mfi.isValid(); ++mfi) {
        const auto a = h.const_array(mfi);
        const auto zn = z.const_array(mfi);
        amrex::Box b = mfi.validbox();
        b.grow(0, 1).grow(1, 1).setSmall(2, 0).setBig(2, 0);
        const int i1 = d == 0 ? 0 : 1, j1 = d == 0 ? 1 : 0;
        amrex::LoopOnCpu(b, [&] (int i, int j, int) {
            double sum = 0;
            for (int k = 0; k < 10; ++k) {
                const double dz = 0.5 * (static_cast<double>(zn(i, j, k + 1)) + static_cast<double>(zn(i + i1, j + j1, k + 1))
                                         - static_cast<double>(zn(i, j, k)) - static_cast<double>(zn(i + i1, j + j1, k)));
                sum += static_cast<double>(a(i, j, k)) * dz;
            }
            const double want = 0.5 * (column_flux(d + 1, i, j, periodic_x)
                                       + column_flux(d + 1, i - (d == 0 ? 1 : 0), j - (d == 1 ? 1 : 0), periodic_x));
            worst = std::max(worst, std::abs(sum - want));
            worst = std::max(worst, std::abs(static_cast<double>(a(i, j, -1)) - static_cast<double>(a(i, j, 0))));
            ++seen;
        });
    }
    amrex::ParallelDescriptor::ReduceRealMax(worst);
    amrex::ParallelDescriptor::ReduceLongSum(seen);
    EXPECT_GT(seen, 24 * 20);
    return worst;
}

// Lateral faces the adjustment may change the normal velocity of: no walls.
steer::PoissonBC open_faces (bool periodic_x)
{
    steer::PoissonBC f;
    f.face[0] = f.face[3] = periodic_x ? PoissonFace::periodic : PoissonFace::dirichlet;
    f.face[1] = f.face[4] = PoissonFace::dirichlet;
    f.face[2] = f.face[5] = PoissonFace::neumann;
    return f;
}

TEST(SlopeWind, TheLayerKeepsItsColumnsVolumeFlux)
{
    for (const bool periodic_x : {false, true}) {
        const PCase c = make_mesh(hill, periodic_x);
        ASSERT_EQ(c.ba.size(), 4);
        steer::State q;
        define_state(q, c);
        q.u.setVal(0);
        q.v.setVal(0);
        q.w.setVal(0);
        steer::add_slope_wind(table(layer), c.geom, open_faces(periodic_x), q);
        // The flux is up to 130 m x 3 m/s.
        EXPECT_LT(flux_error(q.u, q.z_phys_nd, 0, periodic_x), tol(1e-10, 5e-2)) << periodic_x;
        EXPECT_LT(flux_error(q.v, q.z_phys_nd, 1, periodic_x), tol(1e-10, 5e-2)) << periodic_x;
    }
}

// Over the plane h = a x + b y the surfaces of a mesh without smoothing have the slopes a (1 - s), b (1 - s) at the
// fraction s of the depth. A layer deeper than the domain is a uniform wind; the air that follows the surfaces then has
// w = (1 - s) (a u + b v), added to what w held.
TEST(SlopeWind, TheAddedAirFollowsTheCoordinateSurfaces)
{
    const double a = 0.12, b = -0.05, us = 1.5, vs = -2.0;
    const PCase c = make_mesh([=] (double x, double y) { return a * x + b * y + 40.0; }, false);
    steer::State q;
    define_state(q, c);
    q.u.setVal(3);
    q.v.setVal(1);
    q.w.setVal(amrex::Real(0.25));
    steer::add_slope_wind(table([=] (int n, int, int) { return n == 0 ? 5000.0 : (n == 1 ? us : vs); }), c.geom, open_faces(false), q);
    const amrex::MultiFab u = on_host(q.u), v = on_host(q.v), w = on_host(q.w);
    double worst_u = 0, worst_w = 0;
    for (amrex::MFIter mfi(w); mfi.isValid(); ++mfi) {
        const auto wa = w.const_array(mfi), ua = u.const_array(mfi), va = v.const_array(mfi);
        amrex::Box inner = mfi.validbox();        // one cell from the faces, past which the plane is level
        inner &= amrex::Box(amrex::IntVect(1, 1, 0), amrex::IntVect(22, 18, 9));
        amrex::LoopOnCpu(inner, [&] (int i, int j, int k) {
            const double s = static_cast<double>(c.mesh.zlevels()[k]) / c.ztop;
            worst_w = std::max(worst_w, std::abs(static_cast<double>(wa(i, j, k)) - 0.25 - (1 - s) * (a * us + b * vs)));
            worst_u = std::max({worst_u, std::abs(static_cast<double>(ua(i, j, k)) - 3 - us),
                                std::abs(static_cast<double>(va(i, j, k)) - 1 - vs)});
        });
    }
    amrex::ParallelDescriptor::ReduceRealMax(worst_u);
    amrex::ParallelDescriptor::ReduceRealMax(worst_w);
    EXPECT_LT(worst_u, tol(1e-12, 1e-5));
    EXPECT_LT(worst_w, tol(1e-12, 1e-4));
}

BoundaryInputs west_wind ()
{
    BoundaryInputs in;
    in.face[0] = FaceType::inflow;
    in.face[3] = FaceType::outflow;
    in.face[1] = in.face[4] = in.face[5] = FaceType::slip_wall;
    in.face[2] = FaceType::surface_layer;
    in.inflow.kind = steer::InflowProfileOptions::Kind::log_law;
    in.inflow.ustar = amrex::Real(0.5);
    in.inflow.z0 = amrex::Real(0.1);
    in.inflow.direction = 0;
    return in;
}

void write_file (const std::string& name, const std::int32_t head[2], const std::vector<double>& v, int head_count = 2)
{
    amrex::ParallelDescriptor::Barrier();
    if (amrex::ParallelDescriptor::IOProcessor()) {
        std::ofstream out(name, std::ios::binary | std::ios::trunc);
        out.write(reinterpret_cast<const char*>(head), static_cast<std::streamsize>(head_count * sizeof(std::int32_t)));
        out.write(reinterpret_cast<const char*>(v.data()), static_cast<std::streamsize>(v.size() * sizeof(double)));
    }
    amrex::ParallelDescriptor::Barrier();
}

// A field's valid values kept, its ghost cells set to a value no wind has.
void spoil_ghosts (amrex::MultiFab& mf)
{
    amrex::MultiFab keep(mf.boxArray(), mf.DistributionMap(), 1, 0);
    amrex::MultiFab::Copy(keep, mf, 0, 0, 1, 0);
    mf.setVal(amrex::Real(1.0e30));   // large enough that no difference of two uses cancels it
    amrex::MultiFab::Copy(mf, keep, 0, 0, 1, 0);
}

double change (const amrex::MultiFab& a, const amrex::MultiFab& b)
{
    amrex::MultiFab d(a.boxArray(), a.DistributionMap(), 1, 0);
    amrex::MultiFab::Copy(d, a, 0, 0, 1, 0);
    amrex::MultiFab::Subtract(d, b, 0, 0, 1, 0);
    return static_cast<double>(d.norm0());
}

// The largest size of v on the y faces of row j.
double on_walls (const amrex::MultiFab& v, int j)
{
    const amrex::MultiFab h = on_host(v);
    double most = 0;
    for (amrex::MFIter mfi(h); mfi.isValid(); ++mfi) {
        amrex::Box b = mfi.validbox();
        if (j < b.smallEnd(1) || j > b.bigEnd(1)) { continue; }
        const auto a = h.const_array(mfi);
        amrex::LoopOnCpu(b.setRange(1, j, 1), [&] (int i, int jj, int k) {
            most = std::max(most, std::abs(static_cast<double>(a(i, jj, k))));
        });
    }
    amrex::ParallelDescriptor::ReduceRealMax(most);
    return most;
}

// Periodic in x with walls across y: the adjustment has a solution only when nothing crosses the walls.
TEST(SlopeWind, BetweenWalls)
{
    const PCase c = make_mesh(hill, true);
    BoundaryInputs bin = west_wind();
    bin.face[0] = bin.face[3] = FaceType::periodic;
    steer::PoissonOptions popt;
    popt.reltol = tol(1e-11, 1e-5);
    popt.max_iter = 400;
    InitOptions opt;
    opt.first_guess = InitOptions::FirstGuess::profile;
    opt.slope_wind_file = "ut_slope_wind_walls.bin";
    const std::int32_t head[2] = {24, 20};
    write_file(opt.slope_wind_file, head, table(layer));
    steer::State q;
    define_state(q, c);
    steer::first_guess_state(opt, bin, c.mesh, c.geom, q);
    const auto r = steer::apply_slope_wind(opt, bin, popt, c.mesh, c.geom, false, q);
    EXPECT_EQ(on_walls(q.v, 0), 0.0);
    EXPECT_EQ(on_walls(q.v, 20), 0.0);
    EXPECT_GT(on_walls(q.v, 10), 0.1);
    EXPECT_LT(r.divergence_after, 10 * popt.reltol * r.divergence_before);
}

TEST(SlopeWind, OnACheckpointsState)
{
    const PCase c = make_mesh(hill, false);
    const BoundaryInputs bin = west_wind();
    steer::PoissonOptions popt;
    popt.reltol = tol(1e-11, 1e-5);
    popt.max_iter = 400;
    InitOptions opt;
    opt.first_guess = InitOptions::FirstGuess::profile;
    opt.alpha_v = amrex::Real(0.5);
    steer::State q0;
    define_state(q0, c);
    const auto r0 = steer::initialize_state(opt, bin, popt, c.mesh, c.geom, q0);
    const std::int32_t head[2] = {24, 20};
    for (const bool blowing : {false, true}) {
        steer::State q;
        define_state(q, c);
        amrex::MultiFab::Copy(q.u, q0.u, 0, 0, 1, 0);
        amrex::MultiFab::Copy(q.v, q0.v, 0, 0, 1, 0);
        amrex::MultiFab::Copy(q.w, q0.w, 0, 0, 1, 0);
        q.theta.setVal(300);
        q.tke.setVal(1);
        spoil_ghosts(q.u);
        spoil_ghosts(q.v);
        opt.slope_wind_file = blowing ? "ut_slope_wind.bin" : "ut_slope_wind_none.bin";
        write_file(opt.slope_wind_file, head, table([=] (int n, int i, int j) { return blowing || n > 0 ? layer(n, i, j) : 0.0; }));
        const auto r = steer::apply_slope_wind(opt, bin, popt, c.mesh, c.geom, true, q);
        EXPECT_EQ(r.poisson_backend, "gmres_fft");
        if (blowing) {
            EXPECT_GT(r.divergence_before, 1e4 * r0.divergence_after);
            EXPECT_LT(r.divergence_after, 10 * popt.reltol * r.divergence_before);
            EXPECT_GT(change(q.u, q0.u), 0.5);      // the layer (up to 3.3 m/s) is still there
            EXPECT_GT(change(q.v, q0.v), 0.5);
            EXPECT_EQ(on_walls(q.v, 0), 0.0);       // and none of it goes through the slip walls
            EXPECT_EQ(on_walls(q.v, 20), 0.0);
        } else {
            EXPECT_LT(change(q.u, q0.u), tol(1e-8, 2e-2));
            EXPECT_LT(change(q.v, q0.v), tol(1e-8, 2e-2));
            EXPECT_LT(change(q.w, q0.w), tol(1e-8, 2e-2));
        }
        EXPECT_EQ(static_cast<double>(q.theta.min(0)), 300);
        EXPECT_EQ(static_cast<double>(q.tke.max(0)), 1);
    }
}

TEST(SlopeWind, TheFilesProblemsAreNamed)
{
    const amrex::Box dom(amrex::IntVect(0), amrex::IntVect(23, 19, 9));
    const std::int32_t head[2] = {24, 20}, swapped[2] = {20, 24};
    const std::string name = "ut_slope_wind_file.bin";
    const std::vector<double> good = table(layer);
    std::vector<double> got;
    EXPECT_EQ(steer::read_slope_wind_file("ut_slope_wind_absent.bin", dom, got), "cannot be opened");
    write_file(name, head, good);
    EXPECT_EQ(steer::read_slope_wind_file(name, dom, got), "");
    EXPECT_EQ(got, good);
    write_file(name, swapped, good);
    EXPECT_EQ(steer::read_slope_wind_file(name, dom, got), "is for 20 x 24 columns; the mesh has 24 x 20");
    EXPECT_TRUE(got.empty());
    write_file(name, head, {}, 1);
    EXPECT_NE(steer::read_slope_wind_file(name, dom, got).find("shorter than its header"), std::string::npos);
    auto with = [&] (std::size_t m, double x) {
        std::vector<double> v = good;
        v[m] = x;
        write_file(name, head, v);
        const std::string err = steer::read_slope_wind_file(name, dom, got);
        EXPECT_EQ(got.empty(), !err.empty());
        return err;
    };
    const std::size_t n = 24 * 20;
    std::vector<double> v = good;
    v.pop_back();
    write_file(name, head, v);
    EXPECT_NE(steer::read_slope_wind_file(name, dom, got).find("is too short"), std::string::npos);
    v = good;
    v.push_back(0);
    write_file(name, head, v);
    EXPECT_NE(steer::read_slope_wind_file(name, dom, got).find("is too long"), std::string::npos);
    EXPECT_EQ(with(3 * n - 1, std::numeric_limits<double>::infinity()), "holds a value that is not finite");
    EXPECT_EQ(with(7, std::numeric_limits<double>::quiet_NaN()), "holds a value that is not finite");
    EXPECT_EQ(with(n - 1, -1e-3), "holds a negative depth");
    EXPECT_EQ(with(n - 1, 10001), "holds a depth above 10000 m");
    EXPECT_EQ(with(n - 1, 10000), "");
    EXPECT_EQ(with(n, -50.5), "holds a velocity component above 50 m/s in size");
    EXPECT_EQ(with(n, -50), "");
}

steer::SlopeWindFacts good_facts ()
{
    steer::SlopeWindFacts f;
    f.given = true;
    f.file = "slope.bin";
    f.restart = true;
    return f;
}

TEST(SlopeWind, TheRefusals)
{
    using F = steer::SlopeWindFacts;
    EXPECT_TRUE(steer::check_slope_wind(F{}).empty());
    EXPECT_TRUE(steer::check_slope_wind(good_facts()).empty());
    F guess = good_facts();
    guess.restart = false;
    guess.first_guess = true;
    guess.column_inflow = true;          // the first guess takes its column's inflow
    EXPECT_TRUE(steer::check_slope_wind(guess).empty());
    auto one = [] (void (*change_it)(F&), const std::string& text) {
        F f = good_facts();
        change_it(f);
        const auto err = steer::check_slope_wind(f);
        ASSERT_EQ(err.size(), 1U) << text;
        EXPECT_EQ(err[0].rfind("init.slope_wind_file ", 0), 0U);
        EXPECT_NE(err[0].find(text), std::string::npos) << err[0];
    };
    one([] (F& f) { f.file.clear(); }, "must name a file");
    one([] (F& f) { f.restart = false; }, "has no effect without a wind to add to");
    one([] (F& f) { f.solve = true; }, "needs steady.stage = none");
    one([] (F& f) { f.projection = false; }, "needs init.projection = 1");
    one([] (F& f) { f.nest_guess = true; }, "nest face");
    one([] (F& f) { f.nest_faces = true; }, "nest face");
    one([] (F& f) { f.column_inflow = true; }, "bc.inflow_profile = column");
    one([] (F& f) { f.immersed_ground = true; }, "terrain.representation");
    one([] (F& f) { f.buildings = true; }, "buildings.type");
    one([] (F& f) { f.canopy = true; }, "canopy.type");
    one([] (F& f) { f.pv = true; }, "pv.type");
}

TEST(SlopeWind, TheCheckpointsRecord)
{
    const std::string dir = "ut_slope_wind_chk";
    amrex::UtilCreateCleanDirectory(dir, true);
    steer::write_slope_wind_checkpoint(dir, false);
    amrex::Long found = steer::has_slope_wind(dir) ? 1 : 0;
    amrex::ParallelDescriptor::ReduceLongMax(found);
    EXPECT_EQ(found, 0);
    steer::write_slope_wind_checkpoint(dir, true);
    found = steer::has_slope_wind(dir) ? 1 : 0;
    amrex::ParallelDescriptor::ReduceLongMin(found);
    EXPECT_EQ(found, 1);
}

} // namespace
