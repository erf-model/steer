// Shared by the unit tests of the nest faces (test_NestFaces.cpp, test_RayleighColumn.cpp): the parent and patch
// set-ups, their fields a + b x + c y + d x y on each level, and host-side sums.
#ifndef STEER_NEST_FACES_TEST_HELPERS_H
#define STEER_NEST_FACES_TEST_HELPERS_H

#include "BoundaryConditions.H"
#include "ImplicitOperator.H"
#include "Inputs.H"
#include "Mesh.H"
#include "NestFaces.H"
#include "NestParent.H"
#include "RayleighColumn.H"
#include "Residual.H"
#include "State.H"
#include "StateIO.H"
#include "TestHelpers.H"
#include "ZLevels.H"

#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParallelReduce.H>
#include <AMReX_Utility.H>

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <functional>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace {


constexpr bool kDouble = std::is_same_v<amrex::Real, double>;
constexpr double kTol = kDouble ? 1.0e-11 : 2.0e-5;
constexpr double kBig = 1.0e30;

struct ScopedDir
{
    std::string name;
    ~ScopedDir () {
        amrex::ParallelDescriptor::Barrier();
        if (amrex::ParallelDescriptor::IOProcessor()) { amrex::FileSystem::RemoveAll(name); }
        amrex::ParallelDescriptor::Barrier();
    }
};

struct NestRun
{
    steer::Inputs in;
    amrex::Geometry geom;
    amrex::BoxArray ba;
    amrex::DistributionMapping dm;
    steer::Mesh mesh;
    steer::State q;

    void make (bool reverse = false, const steer::Mesh::GroundEdit& edit = nullptr,
               const steer::Mesh::LevelsEdit& levels = nullptr)
    {
        geom = steer::make_geometry(in.mesh);
        ba = steer::make_box_array(in.mesh);
        if (dm.empty()) { dm = amrex::DistributionMapping(ba); }   // else: the map set by the test
        if (reverse) {
            amrex::Vector<int> pmap = dm.ProcessorMap();
            const int np = amrex::ParallelDescriptor::NProcs();
            for (auto& p : pmap) { p = np - 1 - p; }
            dm = amrex::DistributionMapping(pmap);
        }
        q.define(ba, dm);
        mesh.define(ba, dm);
        mesh.build(in, geom, q.z_phys_nd, edit, levels);
    }
};

// The parent: 20 x 16 x 8 cells of 100 m, stretched layers, uneven boxes.
steer::Inputs parent_inputs (bool hill)
{
    steer::Inputs in;
    in.mesh.n_cell = amrex::IntVect(20, 16, 8);
    in.mesh.prob_lo = {-1000, 500, 0};
    in.mesh.prob_hi = {1000, 2100, 800};
    in.mesh.is_periodic = {0, 0, 0};
    in.mesh.max_grid_size = {7, 6};
    in.mesh.dz0 = 40;
    if (hill) {
        in.terrain.type = "agnesi";
        in.terrain.hill_shape = "round";
        in.terrain.hill_height = 150;
        in.terrain.hill_half_width = 300;
        in.terrain.smoothing = 1;
    }
    return in;
}

// The patch over parent cells 3 to 14 in x and 2 to 11 in y: 24 x 20 cells of
// 50 m, uneven boxes; its own hill, centred in the patch (not the parent's).
steer::Inputs patch_inputs (const steer::Inputs& parent)
{
    steer::Inputs in = parent;
    in.mesh.n_cell = amrex::IntVect(24, 20, 8);
    in.mesh.prob_lo = {-700, 700, 0};
    in.mesh.prob_hi = {500, 1700, 800};
    in.mesh.max_grid_size = {9, 7};
    return in;
}

// Field c on level k: bilinear in x and y. u (c = 0) and v (c = 1) change
// sign over the patch's faces at the lower levels.
double bilinear (double x, double y, int k, int c)
{
    return (1.0 + c) + 0.3 * k + (0.002 + 1.0e-4 * c) * x - (0.0015 - 1.0e-4 * k) * y
         + 1.0e-6 * (1.0 + 0.1 * k + 0.05 * c) * x * y;
}

double pos (const amrex::Geometry& g, const amrex::IndexType& t, int i, int d)
{
    return static_cast<double>(g.ProbLo(d)) + (i + (t.nodeCentered(d) ? 0.0 : 0.5)) * static_cast<double>(g.CellSize(d));
}

// fn(i, j, k, value) at the points of region(mfi) of every box, on the host.
void on_host (const amrex::MultiFab& mf, int comp, const std::function<amrex::Box(const amrex::MFIter&)>& region,
              const std::function<void(int, int, int, double)>& fn)
{
    for (amrex::MFIter mfi(mf, false); mfi.isValid(); ++mfi) {
        const amrex::Box b = region(mfi) & mfi.fabbox();
        if (b.isEmpty()) { continue; }
        amrex::FArrayBox h(b, 1, amrex::The_Pinned_Arena());
        h.copy<amrex::RunOn::Device>(mf[mfi], b, comp, b, 0, 1);
        amrex::Gpu::streamSynchronize();
        amrex::LoopOnCpu(b, [&] (int i, int j, int k) { fn(i, j, k, static_cast<double>(h(amrex::IntVect(i, j, k)))); });
    }
}

amrex::Box valid (const amrex::MFIter& mfi) { return mfi.validbox(); }

// mf = fn(i, j, k) at its valid points, ghost points `ghost`.
void set_valid (amrex::MultiFab& mf, const std::function<double(int, int, int)>& fn, double ghost = kBig)
{
    mf.setVal(static_cast<amrex::Real>(ghost));
    for (amrex::MFIter mfi(mf, false); mfi.isValid(); ++mfi) {
        const amrex::Box b = mfi.validbox();
        amrex::FArrayBox f(b, 1, amrex::The_Pinned_Arena());
        amrex::LoopOnCpu(b, [&] (int i, int j, int k) { f(amrex::IntVect(i, j, k)) = static_cast<amrex::Real>(fn(i, j, k)); });
        mf[mfi].copy<amrex::RunOn::Device>(f, b);
        amrex::Gpu::streamSynchronize();
    }
}

struct Sum
{
    double err{0}, sum{0};
    long n{0}, bad{0};
    void reduce ()
    {
        const auto comm = amrex::ParallelDescriptor::Communicator();
        amrex::ParallelAllReduce::Max(err, comm);
        amrex::ParallelAllReduce::Sum(sum, comm);
        amrex::ParallelAllReduce::Sum(n, comm);
        amrex::ParallelAllReduce::Sum(bad, comm);
    }
    void add (double d) { err = std::max(err, std::isfinite(d) ? std::abs(d) : kBig); ++n; }
};

std::vector<std::pair<amrex::MultiFab*, int>> fields6 (steer::State& q)
{
    return {{&q.u, 0}, {&q.v, 1}, {&q.w, 2}, {&q.p, 3}, {&q.theta, 4}, {&q.tke, 5}};
}

// The parent's checkpoint with the bilinear fields.
std::string write_parent (NestRun& p, const std::string& prefix)
{
    for (auto [mf, c] : fields6(p.q)) {
        const amrex::IndexType t = mf->ixType();
        const int cc = c;
        set_valid(*mf, [&] (int i, int j, int k) { return bilinear(pos(p.geom, t, i, 0), pos(p.geom, t, j, 1), k, cc); });
    }
    return steer::write_checkpoint(prefix, p.q, p.in.mesh, &p.mesh.zlevels());
}

// Faces xlo, ylo, zlo, xhi, yhi, zhi (amrex::Orientation's order).
steer::BoundaryInputs bc_inputs (const std::string& parent, steer::FaceType xlo, steer::FaceType xhi, steer::FaceType ylo,
                                steer::FaceType yhi)
{
    steer::BoundaryInputs b;
    b.face = {xlo, ylo, steer::FaceType::slip_wall, xhi, yhi, steer::FaceType::slip_wall};
    b.nest_parent = parent;
    return b;
}

steer::BoundaryInputs all_nest (const std::string& parent)
{
    const auto n = steer::FaceType::nest;
    return bc_inputs(parent, n, n, n, n);
}

bool is_nest (const steer::BoundaryInputs& b, int d, bool lo)
{
    return b.face[amrex::Orientation(d, lo ? amrex::Orientation::low : amrex::Orientation::high)] == steer::FaceType::nest;
}

// The parent's normal velocity of direction d at face point (index m along
// the face, level k) of face (d, lo) of the patch, after the correction:
// the closed form, with the rows below the ground and above the top holding
// the nearest level (NestParent.H).
double face_velocity (const NestRun& f, int d, bool lo, int m, int k, double delta)
{
    const amrex::Box& dom = f.geom.Domain();
    const int e = 1 - d;
    const double xn = lo ? f.geom.ProbLo(d) : f.geom.ProbHi(d);
    const double xt = static_cast<double>(f.geom.ProbLo(e)) + (m - dom.smallEnd(e) + 0.5) * static_cast<double>(f.geom.CellSize(e));
    const int kc = std::max(dom.smallEnd(2), std::min(dom.bigEnd(2), k));
    const double V = (d == 0) ? bilinear(xn, xt, kc, 0) : bilinear(xt, xn, kc, 1);
    return V + (lo ? delta : -delta);   // V - s delta, s = -1 on a low face
}

// The zone's rate at point (i, j, k) of type t: the closed form of NestFaces.H.
double expected_rate (const NestRun& f, const steer::BoundaryInputs& b, const amrex::IndexType& t, int i, int j, int k, int N,
                      double factor, double delta)
{
    const amrex::Box& dom = f.geom.Domain();
    double rate = 0;
    for (int d = 0; d < 2; ++d) {
        for (const bool lo : {true, false}) {
            if (!is_nest(b, d, lo)) { continue; }
            const int face = lo ? dom.smallEnd(d) : dom.bigEnd(d) + 1;
            const bool nodal = t.nodeCentered(d);
            const double s = std::abs(((d == 0) ? i : j) + (nodal ? 0.0 : 0.5) - face);
            if (nodal ? (s < 0.5 || s > N - 0.5) : (s > N)) { continue; }
            const int e = 1 - d;
            const int oe = t.nodeCentered(e) ? 1 : 0, oz = t.nodeCentered(2) ? 1 : 0;
            const int m = (d == 0) ? j : i;
            const double U = 0.25 * (face_velocity(f, d, lo, m, k, delta) + face_velocity(f, d, lo, m - oe, k, delta)
                                     + face_velocity(f, d, lo, m, k - oz, delta) + face_velocity(f, d, lo, m - oe, k - oz, delta));
            const double Uin = std::max(0.0, lo ? U : -U);
            rate += (1.0 - s / N) * factor * Uin / (N * static_cast<double>(f.geom.CellSize(d)));
        }
    }
    return rate;
}

std::string abort_message (const std::function<void()>& fn)
{
    try { fn(); } catch (const std::runtime_error& e) { return e.what(); }
    return "";
}

bool has (const std::vector<std::string>& err, const std::string& what)
{
    return std::any_of(err.begin(), err.end(), [&] (const std::string& e) { return e.find(what) != std::string::npos; });
}

// sum s W V over the nest faces' valid points, and sum W max(0, -s V).
void host_flux (const NestRun& f, const steer::BoundaryInputs& b, const steer::State& par, double& net, double& inflow, long& n)
{
    Sum s, sin;
    const amrex::MultiFab* vn[2] = {&par.u, &par.v};
    for (int d = 0; d < 2; ++d) {
        amrex::MultiFab W(vn[d]->boxArray(), vn[d]->DistributionMap(), 1, 0);
        amrex::MultiFab::Copy(W, f.mesh.flux_area(d), 0, 0, 1, 0);
        W.mult(f.geom.InvCellSize(d));
        amrex::MultiFab::Multiply(W, *vn[d], 0, 0, 1, 0);   // W V
        for (const bool lo : {true, false}) {
            if (!is_nest(b, d, lo)) { continue; }
            const int face = lo ? f.geom.Domain().smallEnd(d) : f.geom.Domain().bigEnd(d) + 1;
            const double sg = lo ? -1.0 : 1.0;
            on_host(W, 0, [&] (const amrex::MFIter& mfi) { return amrex::Box(mfi.validbox()).setSmall(d, face).setBig(d, face); },
                    [&] (int, int, int, double wv) { s.sum += sg * wv; sin.sum += std::max(0.0, -sg * wv); ++s.n; });
        }
    }
    s.reduce();
    sin.reduce();
    net = s.sum;
    inflow = sin.sum;
    n = s.n;
}

// The patch over a hill with its parent read: what every test below starts from.
struct Case
{
    NestRun p, f;
    ScopedDir dir;
    std::unique_ptr<steer::NestParent> parent;
    Case (const std::string& prefix, bool hill = true, bool reverse = false)
    {
        p.in = parent_inputs(hill);
        p.make();
        dir.name = write_parent(p, prefix);
        f.in = patch_inputs(p.in);
        f.make(reverse);
        parent = std::make_unique<steer::NestParent>(dir.name, f.in.mesh, f.mesh.zlevels(), f.ba, f.dm);
    }
};

} // namespace

#endif
