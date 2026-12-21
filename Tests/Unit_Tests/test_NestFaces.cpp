// The nest faces of a nested patch (NestFaces.H).
//   the net flux through the nest faces is zero to round-off after
//     the correction, for a non-uniform parent over a hill; the
//     correction is the same delta on every face point (the closed
//     form net / sum of the weights); nothing is removed with an
//     outflow face; the sums do not depend on the rank map
//   the blended ground is the parent's on the nest faces (bit for
//     bit), the patch's own from the blend width inwards (bit for
//     bit) and the closed form between
//   the relaxation zone's rate and source equal the closed form at
//     every point of u, v, w, theta and k: zero where the parent's
//     flow leaves, zero outside the zone, the two faces' rates added
//     in a corner
//   the implicit diagonal equals the finite-difference derivative
//     of the source
//   with width 0 the residual and the implicit side are left bit
//     for bit
//   also: the ghost fills and the Dirichlet rows through BoundaryConditions
//     (closed form, corners included; the homogeneous fill; the abort
//     without the parent's values); each input fault is refused
//     naming its key; the restart record.
// The parent's fields are a + b x + c y + d x y on each level (NestParent's
// interpolation reproduces them to round-off), with normal velocities that
// change sign along every face.
#include "BoundaryConditions.H"
#include "ImplicitOperator.H"
#include "Inputs.H"
#include "Mesh.H"
#include "NestFaces.H"
#include "NestParent.H"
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

TEST (NestFaces, NetFluxIsZeroAfterTheCorrection)
{
    Case c("ut_nestfaces_flux");
    const steer::BoundaryInputs b = all_nest(c.dir.name);
    const steer::NestFaces nf(*c.parent, b, c.f.geom, c.f.mesh);
    steer::State raw;
    raw.define(c.f.ba, c.f.dm);
    c.parent->interpolate(raw);

    // The interpolated parent has a net flux (not a field that balances by itself).
    double net0 = 0, in0 = 0, net1 = 0, in1 = 0;
    long n = 0;
    host_flux(c.f, b, raw, net0, in0, n);
    EXPECT_EQ(n, 2L * 8 * (24 + 20));
    EXPECT_GT(std::abs(net0), 1.0e-3 * in0);
    EXPECT_GT(in0, 0.0);
    EXPECT_NEAR(static_cast<double>(nf.flux().net), net0, (kDouble ? 1.0e-12 : 1.0e-5) * in0);
    EXPECT_NEAR(static_cast<double>(nf.flux().inflow), in0, (kDouble ? 1.0e-12 : 1.0e-5) * in0);
    EXPECT_TRUE(nf.flux().applied);
    const double delta = nf.flux().delta;
    EXPECT_NEAR(delta, net0 / static_cast<double>(nf.flux().weight), (kDouble ? 1.0e-13 : 1.0e-6) * std::abs(delta));

    // After: zero to round-off of the flux entering.
    host_flux(c.f, b, nf.parent_fields(), net1, in1, n);
    EXPECT_LT(std::abs(net1), (kDouble ? 1.0e-13 : 1.0e-5) * in0);

    // The same delta off every face point's outward velocity; nothing elsewhere.
    const amrex::MultiFab* cor[2] = {&nf.parent_fields().u, &nf.parent_fields().v};
    const amrex::MultiFab* rw[2] = {&raw.u, &raw.v};
    Sum on_face, off_face;
    for (int d = 0; d < 2; ++d) {
        amrex::MultiFab diff(cor[d]->boxArray(), c.f.dm, 1, 0);
        amrex::MultiFab::Copy(diff, *cor[d], 0, 0, 1, 0);
        amrex::MultiFab::Subtract(diff, *rw[d], 0, 0, 1, 0);
        const int flo = c.f.geom.Domain().smallEnd(d), fhi = c.f.geom.Domain().bigEnd(d) + 1;
        on_host(diff, 0, valid, [&] (int i, int j, int, double v) {
            const int m = (d == 0) ? i : j;
            if (m == flo) { on_face.add(v - delta); }
            else if (m == fhi) { on_face.add(v + delta); }
            else { off_face.add(v); }
        });
    }
    on_face.reduce();
    off_face.reduce();
    EXPECT_GT(on_face.n, 0);
    EXPECT_LT(on_face.err, (kDouble ? 1.0e-13 : 1.0e-5) * std::max(1.0, std::abs(delta)));
    EXPECT_EQ(off_face.err, 0.0);
    // theta, k and w are the interpolation itself.
    amrex::MultiFab d(c.f.ba, c.f.dm, 1, 0);
    amrex::MultiFab::Copy(d, nf.parent_fields().theta, 0, 0, 1, 0);
    amrex::MultiFab::Subtract(d, raw.theta, 0, 0, 1, 0);
    EXPECT_EQ(d.norminf(), amrex::Real(0));
}

TEST (NestFaces, NothingIsRemovedWithAnOutflowFace)
{
    Case c("ut_nestfaces_outflow");
    const auto n = steer::FaceType::nest;
    const steer::BoundaryInputs b = bc_inputs(c.dir.name, n, steer::FaceType::outflow, n, n);
    const steer::NestFaces nf(*c.parent, b, c.f.geom, c.f.mesh);
    EXPECT_FALSE(nf.flux().applied);
    EXPECT_EQ(nf.flux().delta, amrex::Real(0));
    EXPECT_FALSE(nf.is_nest(0, false));
    EXPECT_TRUE(nf.is_nest(0, true));
    steer::State raw;
    raw.define(c.f.ba, c.f.dm);
    c.parent->interpolate(raw);
    amrex::MultiFab d(nf.parent_fields().u.boxArray(), c.f.dm, 1, 0);
    amrex::MultiFab::Copy(d, nf.parent_fields().u, 0, 0, 1, 0);
    amrex::MultiFab::Subtract(d, raw.u, 0, 0, 1, 0);
    EXPECT_EQ(d.norminf(), amrex::Real(0));
    EXPECT_NE(nf.summary().find("not removed"), std::string::npos);
}

TEST (NestFaces, TheNetFluxDoesNotDependOnTheRankMap)
{
    Case a("ut_nestfaces_map_a", true, false), r("ut_nestfaces_map_r", true, true);
    const steer::NestFaces na(*a.parent, all_nest(a.dir.name), a.f.geom, a.f.mesh);
    const steer::NestFaces nr(*r.parent, all_nest(r.dir.name), r.f.geom, r.f.mesh);
    EXPECT_EQ(na.flux().net, nr.flux().net);
    EXPECT_EQ(na.flux().weight, nr.flux().weight);
    EXPECT_EQ(na.flux().delta, nr.flux().delta);
    EXPECT_NE(na.flux().delta, amrex::Real(0));
}

TEST (NestFaces, NoNestFaceAborts)
{
    Case c("ut_nestfaces_none", false);
    const auto in = steer::FaceType::inflow, out = steer::FaceType::outflow;
    const std::string msg = abort_message([&] { steer::NestFaces nf(*c.parent, bc_inputs(c.dir.name, in, out, in, out), c.f.geom, c.f.mesh); });
    EXPECT_NE(msg.find("no lateral face is a nest face"), std::string::npos) << msg;
}

// The log's lines on the net flux: its share of the flux entering, a warning
// above kNestNetWarning of it, and other words when nothing enters.
TEST (NestFaces, SummaryWarnsAboveTheNetFluxThreshold)
{
    {
        Case c("ut_nestfaces_sum_hill");   // the bilinear fields over a hill: a large net
        const steer::NestFaces nf(*c.parent, all_nest(c.dir.name), c.f.geom, c.f.mesh);
        ASSERT_GT(nf.flux().inflow, 0.0);
        ASSERT_GT(std::abs(nf.flux().net), 10 * steer::kNestNetWarning * nf.flux().inflow);
        const std::string s = nf.summary();
        EXPECT_NE(s.find("of the flux entering; removed before the pressure solve"), std::string::npos) << s;
        EXPECT_NE(s.find("WARNING: nest faces: the net flux removed is above 0.001 of the flux entering"), std::string::npos) << s;
        EXPECT_NE(s.find("terrain.nest_blend_width"), std::string::npos) << s;
        // With an outflow face nothing is removed: no warning.
        const steer::NestFaces no(*c.parent, bc_inputs(c.dir.name, steer::FaceType::nest, steer::FaceType::outflow, steer::FaceType::nest,
                                                      steer::FaceType::nest), c.f.geom, c.f.mesh);
        EXPECT_EQ(no.summary().find("WARNING"), std::string::npos) << no.summary();
        EXPECT_NE(no.summary().find("not removed (an outflow face carries it)"), std::string::npos) << no.summary();
    }
    // A uniform wind (speed 5 m/s along x, or none) over flat ground: no net.
    for (const double speed : {5.0, 0.0}) {
        NestRun p, f;
        p.in = parent_inputs(false);
        p.make();
        const double val[6] = {speed, 0.0, 0.0, 0.0, 300.0, 0.1};
        for (auto [mf, n] : fields6(p.q)) {
            const double v = val[n];
            set_valid(*mf, [v] (int, int, int) { return v; });
        }
        const ScopedDir dir{steer::write_checkpoint("ut_nestfaces_sum_flat", p.q, p.in.mesh, &p.mesh.zlevels())};
        f.in = patch_inputs(p.in);
        f.make();
        const steer::NestParent parent(dir.name, f.in.mesh, f.mesh.zlevels(), f.ba, f.dm);
        const steer::NestFaces nf(parent, all_nest(dir.name), f.geom, f.mesh);
        const std::string s = nf.summary();
        EXPECT_TRUE(nf.flux().applied);
        EXPECT_EQ(s.find("WARNING"), std::string::npos) << s;
        if (speed > 0) {
            EXPECT_GT(nf.flux().inflow, 0.0);
            EXPECT_LT(std::abs(nf.flux().net), 1.0e-6 * nf.flux().inflow);
            EXPECT_NE(s.find("of the flux entering; removed before the pressure solve"), std::string::npos) << s;
        } else {
            EXPECT_EQ(nf.flux().inflow, 0.0);
            EXPECT_EQ(nf.flux().delta, amrex::Real(0));
            EXPECT_NE(s.find("no flux enters; mean outward velocity 0.000e+00 m/s; removed before the pressure solve"),
                      std::string::npos) << s;
        }
    }
}

// The ghost fills and rows through BoundaryConditions.
TEST (NestFaces, GhostsAndFacePointsHoldTheParentsValues)
{
    Case c("ut_nestfaces_fill");
    const steer::BoundaryInputs b = all_nest(c.dir.name);
    const steer::NestFaces nf(*c.parent, b, c.f.geom, c.f.mesh);
    const double delta = nf.flux().delta;
    steer::BoundaryConditions bc(b, c.f.geom, c.f.mesh, steer::CoriolisOptions{});
    const steer::BuoyancyOptions buoy;
    for (auto [mf, n] : fields6(c.f.q)) { mf->setVal(amrex::Real(7 + n)); }

    // Without the parent's values the fill is refused.
    const std::string msg = abort_message([&] { bc.fill_ghosts(c.f.q, nullptr, buoy); });
    EXPECT_NE(msg.find("set_nest_faces"), std::string::npos) << msg;

    bc.set_nest_faces(&nf);
    steer::ResidualFields R;
    R.define(c.f.ba, c.f.dm);
    for (auto& r : R.fields()) { r.mf->setVal(amrex::Real(-3)); }
    bc.apply_rows(c.f.q, R);   // before the fill: q = 7 (u), 8 (v) on the face points
    bc.fill_ghosts(c.f.q, nullptr, buoy);

    const amrex::Box& dom = c.f.geom.Domain();
    // Outside the domain in x or y, on the valid levels: the closed form at
    // the point itself (corners included); the normal velocity's face points
    // and its ghost points outside them carry the correction. Inside: untouched.
    Sum ghost, inside, pfield;
    for (auto [mf, n] : fields6(c.f.q)) {
        const amrex::IndexType t = mf->ixType();
        const amrex::Box pts = amrex::convert(dom, t);
        const int fld = n;
        on_host(*mf, 0, [&] (const amrex::MFIter& mfi) { return amrex::grow(mfi.validbox(), amrex::IntVect(2, 2, 0)); },
                [&] (int i, int j, int k, double v) {
            const bool xin = i >= pts.smallEnd(0) && i <= pts.bigEnd(0), yin = j >= pts.smallEnd(1) && j <= pts.bigEnd(1);
            const bool xface = fld == 0 && (i == pts.smallEnd(0) || i == pts.bigEnd(0));
            const bool yface = fld == 1 && (j == pts.smallEnd(1) || j == pts.bigEnd(1));
            if (fld == 3) {
                // p': zero gradient, so 7 + 3 everywhere.
                pfield.add(v - 10.0);
            } else if (fld == 2 && (k == pts.smallEnd(2) || k == pts.bigEnd(2))) {
                // w on the ground and on the top: the walls' rows (the z fill), not the nest's.
            } else if (xin && yin && !xface && !yface) {
                inside.add(v - (7.0 + fld));
            } else {
                double e = bilinear(pos(c.f.geom, t, i, 0), pos(c.f.geom, t, j, 1), k, fld);
                if (fld == 0 && i <= pts.smallEnd(0)) { e += delta; }
                if (fld == 0 && i >= pts.bigEnd(0)) { e -= delta; }
                if (fld == 1 && j <= pts.smallEnd(1)) { e += delta; }
                if (fld == 1 && j >= pts.bigEnd(1)) { e -= delta; }
                ghost.add(v - e);
            }
        });
    }
    ghost.reduce();
    inside.reduce();
    pfield.reduce();
    EXPECT_GT(ghost.n, 0);
    EXPECT_LT(ghost.err, kTol);
    EXPECT_EQ(inside.err, 0.0);
    EXPECT_EQ(pfield.err, 0.0);

    // The rows: R = q - V on the faces' normal-velocity points, untouched elsewhere.
    Sum rows, others;
    const amrex::MultiFab* rf[2] = {&R.u, &R.v};
    for (int d = 0; d < 2; ++d) {
        const int flo = dom.smallEnd(d), fhi = dom.bigEnd(d) + 1;
        on_host(*rf[d], 0, valid, [&] (int i, int j, int k, double v) {
            const int m = (d == 0) ? i : j, mt = (d == 0) ? j : i;
            if (m == flo || m == fhi) { rows.add(v - ((7.0 + d) - face_velocity(c.f, d, m == flo, mt, k, delta))); }
            else { others.add(v + 3.0); }
        });
    }
    rows.reduce();
    others.reduce();
    EXPECT_EQ(rows.n, 2L * 8 * (24 + 20));
    EXPECT_LT(rows.err, kTol);
    EXPECT_EQ(others.err, 0.0);

    // The identity rows of the implicit side are on the same points.
    amrex::MultiFab mask;
    bc.dirichlet_rows(steer::Equation::u, steer::Loc::xface, c.f.mesh, c.f.q.z_phys_nd, mask);
    EXPECT_EQ(static_cast<long>(std::lround(static_cast<double>(mask.sum(0)))), 2L * 8 * 20);

    // The homogeneous fill: zero in the ghosts and on the face points.
    for (auto [mf, n] : fields6(c.f.q)) { mf->setVal(amrex::Real(7 + n)); }
    bc.fill_ghosts(c.f.q, nullptr, buoy, true);
    Sum hom;
    for (auto [mf, n] : fields6(c.f.q)) {
        if (n == 3) { continue; }
        const amrex::Box pts = amrex::convert(dom, mf->ixType());
        const int fld = n;
        on_host(*mf, 0, [&] (const amrex::MFIter& mfi) { return amrex::grow(mfi.validbox(), amrex::IntVect(2, 2, 0)); },
                [&] (int i, int j, int, double v) {
            const bool xin = i > pts.smallEnd(0) - (fld == 0 ? 0 : 1) && i < pts.bigEnd(0) + (fld == 0 ? 0 : 1);
            const bool yin = j > pts.smallEnd(1) - (fld == 1 ? 0 : 1) && j < pts.bigEnd(1) + (fld == 1 ? 0 : 1);
            if (!(xin && yin)) { hom.add(v); }
        });
    }
    hom.reduce();
    EXPECT_GT(hom.n, 0);
    EXPECT_EQ(hom.err, 0.0);
}

TEST (NestFaces, BlendedGroundIsTheParentsOnTheFaceAndThePatchsInside)
{
    NestRun p;
    p.in = parent_inputs(true);
    p.make();
    const ScopedDir dir{write_parent(p, "ut_nestfaces_blend")};
    NestRun own;   // the patch's own ground
    own.in = patch_inputs(p.in);
    own.make();
    const double W = 200;
    for (const bool all : {true, false}) {
        const auto n = steer::FaceType::nest;
        // all: four nest faces. Else xlo and yhi only (the distance is to the nest faces alone).
        const steer::BoundaryInputs b = all ? all_nest(dir.name) : bc_inputs(dir.name, n, steer::FaceType::outflow, steer::FaceType::inflow, n);
        NestRun f;
        f.in = own.in;
        f.in.terrain.nest_blend_width = W;
        const amrex::Geometry g = steer::make_geometry(f.in.mesh);
        const amrex::BoxArray ba = steer::make_box_array(f.in.mesh);
        const amrex::DistributionMapping dm = own.dm;   // one map for the three grounds compared
        const steer::NestParent parent(dir.name, f.in.mesh, steer::make_zlevels(f.in.mesh, g), ba, dm, true);
        f.dm = dm;   // the map the parent was read for
        f.make(false, [&] (amrex::MultiFab& z) { steer::blend_nest_ground(parent, b, W, g, z); });
        EXPECT_GT(static_cast<double>(f.mesh.detJ.min(0)), 0.0);

        amrex::MultiFab hp(f.q.z_phys_nd.boxArray(), f.dm, 1, amrex::IntVect(1, 1, 0));
        parent.interpolate_ground(hp);
        // Per node of the ground: the blended height, the parent's and the patch's own.
        amrex::MultiFab three(f.q.z_phys_nd.boxArray(), f.dm, 3, 0);
        amrex::MultiFab::Copy(three, f.q.z_phys_nd, 0, 0, 1, 0);
        amrex::MultiFab::Copy(three, hp, 0, 1, 1, 0);
        amrex::MultiFab::Copy(three, own.q.z_phys_nd, 0, 2, 1, 0);
        const amrex::Box nodes = amrex::surroundingNodes(g.Domain());
        Sum face, inner, between, differ;
        for (amrex::MFIter mfi(three, false); mfi.isValid(); ++mfi) {
            amrex::Box bx = mfi.validbox();
            if (bx.smallEnd(2) > 0) { continue; }
            bx.setBig(2, 0);
            amrex::FArrayBox h(bx, 3, amrex::The_Pinned_Arena());
            h.copy<amrex::RunOn::Device>(three[mfi], bx, 0, bx, 0, 3);
            amrex::Gpu::streamSynchronize();
            amrex::LoopOnCpu(bx, [&] (int i, int j, int k) {
                const amrex::IntVect iv(i, j, k);
                const double z = h(iv, 0), zp = h(iv, 1), zo = h(iv, 2);
                const double dx = g.CellSize(0), dy = g.CellSize(1);
                double dist = 1.0e30;
                if (is_nest(b, 0, true)) { dist = std::min(dist, (i - nodes.smallEnd(0)) * dx); }
                if (is_nest(b, 0, false)) { dist = std::min(dist, (nodes.bigEnd(0) - i) * dx); }
                if (is_nest(b, 1, true)) { dist = std::min(dist, (j - nodes.smallEnd(1)) * dy); }
                if (is_nest(b, 1, false)) { dist = std::min(dist, (nodes.bigEnd(1) - j) * dy); }
                if (dist == 0) {
                    if (z != zp) { ++face.bad; }
                    face.add(0);
                    differ.err = std::max(differ.err, std::abs(zp - zo));
                } else if (dist >= W) {
                    if (z != zo) { ++inner.bad; }
                    inner.add(0);
                } else {
                    const double t = dist / W, s = t * t * (3 - 2 * t);
                    between.add(z - ((1 - s) * zp + s * zo));
                }
            });
        }
        face.reduce();
        inner.reduce();
        between.reduce();
        differ.reduce();
        EXPECT_GE(face.n, all ? 2L * (25 + 21) - 4 : 25L + 21 - 1);   // the boxes share nodes
        EXPECT_EQ(face.bad, 0);
        EXPECT_GT(inner.n, 0);
        EXPECT_EQ(inner.bad, 0);
        EXPECT_GT(between.n, 0);
        EXPECT_LT(between.err, kDouble ? 1.0e-11 : 1.0e-3);
        EXPECT_GT(differ.err, 1.0) << "the parent's ground and the patch's differ on the face by more than 1 m";
    }
}

// The joint nest's parent surfaces (NestParent::interpolate_ground_smooth) are bicubic: a parent whose
// surfaces are quadratic in x and y comes back exactly at every valid and ghost node of the patch (the
// bilinear interpolate_ground misses the curvature by 0.75 m at the parent cells' centres).
TEST (NestFaces, JointNestSurfacesAreSmoothBetweenTheParentsNodes)
{
    NestRun p;
    p.in = parent_inputs(false);
    p.make();
    const auto zlp = p.mesh.zlevels();
    auto quad = [] (double x, double y, int k) {
        return 20.0 + 1.0e-4 * x * x - 5.0e-5 * x * y + 2.0e-4 * (y - 1300.0) * (y - 1300.0) + 0.5 * k;
    };
    const amrex::IndexType node_t(amrex::IntVect(1, 1, 1));
    set_valid(p.q.z_phys_nd, [&] (int i, int j, int k) {
        return static_cast<double>(zlp[k]) + quad(pos(p.geom, node_t, i, 0), pos(p.geom, node_t, j, 1), k);
    });
    const ScopedDir dir{write_parent(p, "ut_nestfaces_smooth")};
    NestRun f;
    f.in = patch_inputs(p.in);
    f.make();
    const auto zl = steer::make_zlevels(f.in.mesh, f.geom);
    const steer::NestParent parent(dir.name, f.in.mesh, zl, f.ba, f.dm, true);
    amrex::MultiFab hp(f.q.z_phys_nd.boxArray(), f.dm, 1, amrex::IntVect(1, 1, 0));
    parent.interpolate_ground_smooth(hp);
    Sum err;
    for (amrex::MFIter mfi(hp, false); mfi.isValid(); ++mfi) {
        const amrex::Box bx = amrex::grow(mfi.validbox(), amrex::IntVect(1, 1, 0));
        amrex::FArrayBox h(bx, 1, amrex::The_Pinned_Arena());
        h.copy<amrex::RunOn::Device>(hp[mfi], bx, 0, bx, 0, 1);
        amrex::Gpu::streamSynchronize();
        amrex::LoopOnCpu(bx, [&] (int i, int j, int k) {
            const double want = static_cast<double>(zlp[k]) + quad(pos(f.geom, node_t, i, 0), pos(f.geom, node_t, j, 1), k);
            err.add(static_cast<double>(h(amrex::IntVect(i, j, k))) - want);
        });
    }
    err.reduce();
    EXPECT_GE(err.n, 27L * 23 * 9);   // 25 x 21 nodes and one ghost node each side, 9 levels (boxes share nodes)
    EXPECT_LT(err.err, kDouble ? 1.0e-9 : 1.0e-2);
}

// A joint run's nest: the coordinate surfaces are the parent's plus the nest's own ground detail times
// b(zeta) = sinh((H - zeta) / s) / sinh(H / s), s = max(r dx, 2 max|h - h_p| / m) (NestFaces.H), recomputed
// here on the host from the parent's interpolated surfaces.
TEST (NestFaces, JointNestLevelsFollowTheParentsAloft)
{
  // BTF and Sullivan (STF is refused with nests over terrain).
  for (const int smoothing : {0, 2}) {
    SCOPED_TRACE("terrain.smoothing = " + std::to_string(smoothing));
    NestRun p;
    p.in = parent_inputs(true);
    p.in.terrain.smoothing = smoothing;
    p.make();
    const ScopedDir dir{write_parent(p, "ut_nestfaces_levels")};
    NestRun own;   // the nest's own terrain-fitted surfaces
    own.in = patch_inputs(p.in);
    own.make();
    NestRun f;
    f.in = own.in;
    f.dm = own.dm;
    const amrex::Geometry g = steer::make_geometry(f.in.mesh);
    const amrex::BoxArray ba = steer::make_box_array(f.in.mesh);
    const auto zl = steer::make_zlevels(f.in.mesh, g);
    const steer::NestParent parent(dir.name, f.in.mesh, zl, ba, f.dm, true);
    f.make(false, nullptr, [&] (amrex::MultiFab& z, const amrex::Vector<amrex::Real>& lev) {
        steer::follow_parent_levels(parent, g, lev, z, "nest.test");
    });
    EXPECT_GT(static_cast<double>(f.mesh.detJ.min(0)), 0.0);

    amrex::MultiFab hp(f.q.z_phys_nd.boxArray(), f.dm, 1, amrex::IntVect(1, 1, 0));
    parent.interpolate_ground_smooth(hp);
    amrex::MultiFab three(f.q.z_phys_nd.boxArray(), f.dm, 3, 0);
    amrex::MultiFab::Copy(three, f.q.z_phys_nd, 0, 0, 1, 0);
    amrex::MultiFab::Copy(three, hp, 0, 1, 1, 0);
    amrex::MultiFab::Copy(three, own.q.z_phys_nd, 0, 2, 1, 0);
    const int kn = g.Domain().bigEnd(2) + 1;
    const double H = static_cast<double>(zl.back() - zl.front());
    std::vector<amrex::FArrayBox> host;
    std::vector<amrex::Box> boxes;
    for (amrex::MFIter mfi(three, false); mfi.isValid(); ++mfi) {
        const amrex::Box bx = mfi.validbox();
        host.emplace_back(bx, 3, amrex::The_Pinned_Arena());
        host.back().copy<amrex::RunOn::Device>(three[mfi], bx, 0, bx, 0, 3);
        boxes.push_back(bx);
    }
    amrex::Gpu::streamSynchronize();
    // max |h - h_p| and the smallest slope of the parent's surfaces.
    double dh = 0, m = 1.0e30;
    for (std::size_t n = 0; n < host.size(); ++n) {
        const auto& h = host[n];
        amrex::LoopOnCpu(boxes[n], [&] (int i, int j, int k) {
            if (k == 0) { dh = std::max(dh, static_cast<double>(std::abs(h(amrex::IntVect(i, j, 0), 2) - h(amrex::IntVect(i, j, 0), 1)))); }
            if (k < kn) {
                m = std::min(m, (h(amrex::IntVect(i, j, k + 1), 1) - h(amrex::IntVect(i, j, k), 1))
                                    / static_cast<double>(zl[k + 1] - zl[k]));
            }
        });
    }
    const auto comm = amrex::ParallelDescriptor::Communicator();
    amrex::ParallelAllReduce::Max(dh, comm);
    amrex::ParallelAllReduce::Min(m, comm);
    const double s = std::max(2.0 * g.CellSize(0), 2.0 * dh / m);   // patch_inputs: ratio 2, dx = dy
    Sum formula, ground, top, aloft;
    long lower = 0;
    for (std::size_t n = 0; n < host.size(); ++n) {
        const auto& h = host[n];
        amrex::LoopOnCpu(boxes[n], [&] (int i, int j, int k) {
            const double z = h(amrex::IntVect(i, j, k), 0), zp = h(amrex::IntVect(i, j, k), 1), zo = h(amrex::IntVect(i, j, k), 2);
            const double d0 = h(amrex::IntVect(i, j, 0), 2) - h(amrex::IntVect(i, j, 0), 1);
            const double ze = static_cast<double>(zl[k] - zl.front());
            const double b = std::sinh((H - ze) / s) / std::sinh(H / s);
            formula.add(z - (zp + d0 * b));
            if (k == 0) { ground.add(z - zo); }
            if (k == kn) { top.add(z - zp); }
            // Aloft the nest's detail is smaller than with its own BTF surfaces (1 - zeta / H).
            if (smoothing == 0 && k > 0 && k < kn) {
                aloft.add(0);
                if (std::abs(z - zp) > std::abs(zo - zp) + 1.0e-9) { ++aloft.bad; }
                if (std::abs(z - zp) < 0.5 * std::abs(zo - zp)) { ++lower; }
            }
        });
    }
    formula.reduce();
    ground.reduce();
    top.reduce();
    aloft.reduce();
    amrex::ParallelAllReduce::Sum(lower, comm);
    EXPECT_GT(dh, 1.0) << "the nest's ground and the parent's differ";
    EXPECT_LT(formula.err, kDouble ? 1.0e-9 : 1.0e-2);
    EXPECT_EQ(ground.err, 0.0);
    EXPECT_LT(top.err, kDouble ? 1.0e-9 : 1.0e-2);
    if (smoothing == 0) {
        EXPECT_GT(aloft.n, 0);
        EXPECT_EQ(aloft.bad, 0);
        EXPECT_GT(lower, 0);
    }
  }
}

// A joint run's nest whose ground stands far above the parent's: the levels that follow the parent's
// invert near the ground, and follow_parent_levels aborts naming the nest before Mesh's general check (whose
// message names no nest). The parent is flat (m = 1, H = 800 m) and the nest has a round 760 m hill (BTF): dh is
// above 0.91 m H = 728 m, and the first layer at the crest (x = -100 m, y = 1200 m) is about -1.2 m
// thick. With a 700 m hill (0.875 m H) the bound m - dh coth(H/s)/s is 0.032 > 0 and the levels build.
TEST (NestFaces, JointNestLevelsThatInvertAbortNamingTheNest)
{
    NestRun p;
    p.in = parent_inputs(false);
    p.make();
    const ScopedDir dir{write_parent(p, "ut_nestfaces_invert")};
    for (const double height : {760.0, 700.0}) {
        SCOPED_TRACE("hill height " + std::to_string(height) + " m");
        NestRun f;
        f.in = patch_inputs(p.in);
        f.in.terrain.type = "agnesi";
        f.in.terrain.hill_shape = "round";
        f.in.terrain.hill_height = static_cast<amrex::Real>(height);
        f.in.terrain.hill_half_width = 200;
        f.in.terrain.smoothing = 0;
        const amrex::Geometry g = steer::make_geometry(f.in.mesh);
        const amrex::BoxArray ba = steer::make_box_array(f.in.mesh);
        f.dm = amrex::DistributionMapping(ba);
        const steer::NestParent parent(dir.name, f.in.mesh, steer::make_zlevels(f.in.mesh, g), ba, f.dm, true);
        auto levels = [&] (amrex::MultiFab& z, const amrex::Vector<amrex::Real>& lev) {
            steer::follow_parent_levels(parent, g, lev, z, "nest.tall");
        };
        if (height > 728) {
            std::string what;
            try {
                f.make(false, nullptr, levels);
            } catch (const std::runtime_error& e) {
                what = e.what();
            }
            EXPECT_NE(what.find("nest.tall: the levels that follow the outer domain's surfaces"), std::string::npos) << what;
            EXPECT_NE(what.find("invert"), std::string::npos) << what;
            EXPECT_NE(what.find("from level 0 to 1"), std::string::npos) << what;
            EXPECT_NE(what.find("at x = -100 m, y = 1200 m"), std::string::npos) << what;
            EXPECT_NE(what.find("mesh.prob_hi z"), std::string::npos) << what;
        } else {
            EXPECT_NO_THROW(f.make(false, nullptr, levels));
            EXPECT_GT(static_cast<double>(f.mesh.detJ.min(0)), 0.0);
        }
    }
}

// The tests of the relaxation zone share this: the zone's rate, source and diagonal.
struct Zone
{
    Case c{"ut_nestfaces_zone"};
    steer::BoundaryInputs b;
    std::unique_ptr<steer::NestFaces> nf;
    Zone (int N, double factor, bool all = true)
    {
        const auto n = steer::FaceType::nest;
        b = all ? all_nest(c.dir.name) : bc_inputs(c.dir.name, n, steer::FaceType::outflow, n, n);
        b.nest_relax_width = N;
        b.nest_relax_factor = static_cast<amrex::Real>(factor);
        nf = std::make_unique<steer::NestFaces>(*c.parent, b, c.f.geom, c.f.mesh);
        // A state unlike the parent's.
        for (auto [mf, m] : fields6(c.f.q)) {
            const int fld = m;
            set_valid(*mf, [&] (int i, int j, int k) { return 3.0 + 0.5 * fld + 0.07 * i - 0.05 * j + 0.11 * k; });
        }
    }
};

TEST (NestFaces, ZoneRateAndSourceEqualTheClosedForm)
{
    for (const bool all : {true, false}) {
        const int N = 4;
        const double factor = 1.5;
        Zone z(N, factor, all);
        ASSERT_TRUE(z.nf->relax_on());
        const double delta = z.nf->flux().delta;
        steer::ResidualFields R;
        R.define(z.c.f.ba, z.c.f.dm);
        for (auto& r : R.fields()) { r.mf->setVal(amrex::Real(0)); }
        z.nf->add_relaxation(z.c.f.q, R);

        const steer::Loc locs[5] = {steer::Loc::xface, steer::Loc::yface, steer::Loc::zface, steer::Loc::cell, steer::Loc::cell};
        amrex::MultiFab* qf[5] = {&z.c.f.q.u, &z.c.f.q.v, &z.c.f.q.w, &z.c.f.q.theta, &z.c.f.q.tke};
        amrex::MultiFab* rf[5] = {&R.u, &R.v, &R.w, &R.theta, &R.tke};
        const int fld[5] = {0, 1, 2, 4, 5};
        Sum rate, src, pos_rate, zero_in_zone, at_face;
        for (int n = 0; n < 5; ++n) {
            const amrex::MultiFab& rt = z.nf->rate(locs[n]);
            const amrex::IndexType t = rt.ixType();
            ASSERT_EQ(rt.boxArray(), qf[n]->boxArray());
            // rate, q and R side by side.
            amrex::MultiFab three(rt.boxArray(), z.c.f.dm, 3, 0);
            amrex::MultiFab::Copy(three, rt, 0, 0, 1, 0);
            amrex::MultiFab::Copy(three, *qf[n], 0, 1, 1, 0);
            amrex::MultiFab::Copy(three, *rf[n], 0, 2, 1, 0);
            const amrex::Box& dom = z.c.f.geom.Domain();
            for (amrex::MFIter mfi(three, false); mfi.isValid(); ++mfi) {
                const amrex::Box bx = mfi.validbox();
                amrex::FArrayBox h(bx, 3, amrex::The_Pinned_Arena());
                h.copy<amrex::RunOn::Device>(three[mfi], bx, 0, bx, 0, 3);
                amrex::Gpu::streamSynchronize();
                amrex::LoopOnCpu(bx, [&] (int i, int j, int k) {
                    const amrex::IntVect iv(i, j, k);
                    const double e = expected_rate(z.c.f, z.b, t, i, j, k, N, factor, delta);
                    rate.add(h(iv, 0) - e);
                    const double par = bilinear(pos(z.c.f.geom, t, i, 0), pos(z.c.f.geom, t, j, 1), k, fld[n]);
                    // The normal velocity's face points are the Dirichlet rows (apply_rows
                    // replaces what is added there): the source is not compared on them.
                    const bool on_x = n == 0 && (i == dom.smallEnd(0) || i == dom.bigEnd(0) + 1);
                    const bool on_y = n == 1 && (j == dom.smallEnd(1) || j == dom.bigEnd(1) + 1);
                    if (on_x || on_y) { ++at_face.n; return; }
                    src.add(h(iv, 2) - e * (h(iv, 1) - par));
                    if (e > 0) { ++pos_rate.n; }
                    // In the zone of xlo alone with the parent's flow leaving: no source.
                    if (i - dom.smallEnd(0) < N - 1 && j - dom.smallEnd(1) > N && dom.bigEnd(1) - j > N && e == 0) { ++zero_in_zone.n; }
                });
            }
        }
        for (Sum* s : {&rate, &src, &pos_rate, &zero_in_zone, &at_face}) { s->reduce(); }
        EXPECT_GT(pos_rate.n, 1000) << all;
        EXPECT_GT(zero_in_zone.n, 10) << "part of xlo is an outflow part" << all;
        EXPECT_LT(rate.err, kDouble ? 1.0e-14 : 1.0e-7) << all;
        EXPECT_LT(src.err, kDouble ? 1.0e-12 : 1.0e-5) << all;
        EXPECT_GT(at_face.n, 0);
    }
}

TEST (NestFaces, DiagonalIsTheSourcesDerivative)
{
    Zone z(3, 0.8);
    const double eps = kDouble ? 1.0e-3 : 0.25;
    steer::ResidualFields R0, R1;
    R0.define(z.c.f.ba, z.c.f.dm);
    R1.define(z.c.f.ba, z.c.f.dm);
    for (auto& r : R0.fields()) { r.mf->setVal(amrex::Real(0)); }
    for (auto& r : R1.fields()) { r.mf->setVal(amrex::Real(0)); }
    z.nf->add_relaxation(z.c.f.q, R0);
    amrex::MultiFab* qf[5] = {&z.c.f.q.u, &z.c.f.q.v, &z.c.f.q.w, &z.c.f.q.theta, &z.c.f.q.tke};
    for (auto* mf : qf) { mf->plus(static_cast<amrex::Real>(eps), 0, 1, 0); }
    z.nf->add_relaxation(z.c.f.q, R1);
    amrex::MultiFab* r0[5] = {&R0.u, &R0.v, &R0.w, &R0.theta, &R0.tke};
    amrex::MultiFab* r1[5] = {&R1.u, &R1.v, &R1.w, &R1.theta, &R1.tke};
    const steer::Equation eqs[5] = {steer::Equation::u, steer::Equation::v, steer::Equation::w, steer::Equation::theta, steer::Equation::tke};
    const steer::Loc locs[5] = {steer::Loc::xface, steer::Loc::yface, steer::Loc::zface, steer::Loc::cell, steer::Loc::cell};
    for (int n = 0; n < 5; ++n) {
        amrex::MultiFab A(r0[n]->boxArray(), z.c.f.dm, steer::n_implicit_coefs, 0);
        A.setVal(amrex::Real(0));
        z.nf->add_relaxation_to_implicit(eqs[n], locs[n], A);
        EXPECT_GT(A.norminf(steer::coef_P), amrex::Real(0)) << n;
        for (int cc = 1; cc < steer::n_implicit_coefs; ++cc) { EXPECT_EQ(A.norminf(cc), amrex::Real(0)) << n; }
        amrex::MultiFab fd(r0[n]->boxArray(), z.c.f.dm, 1, 0);
        amrex::MultiFab::Copy(fd, *r1[n], 0, 0, 1, 0);
        amrex::MultiFab::Subtract(fd, *r0[n], 0, 0, 1, 0);
        fd.mult(static_cast<amrex::Real>(1.0 / eps));
        amrex::MultiFab::Subtract(fd, A, steer::coef_P, 0, 1, 0);
        EXPECT_LT(static_cast<double>(fd.norminf()), (kDouble ? 1.0e-11 : 1.0e-4)) << n;
    }

    // The residual and the implicit side reach the zone through the boundary
    // conditions' damping hooks (no other damping here): the same bits.
    steer::BoundaryConditions bc(z.b, z.c.f.geom, z.c.f.mesh, steer::CoriolisOptions{});
    bc.set_nest_faces(z.nf.get());
    steer::ResidualFields Rb;
    Rb.define(z.c.f.ba, z.c.f.dm);
    for (auto& r : Rb.fields()) { r.mf->setVal(amrex::Real(0)); }
    bc.add_damping(z.c.f.q, Rb);
    amrex::MultiFab* rb[5] = {&Rb.u, &Rb.v, &Rb.w, &Rb.theta, &Rb.tke};
    for (int n = 0; n < 5; ++n) {
        EXPECT_GT(rb[n]->norminf(), amrex::Real(0)) << n;
        amrex::MultiFab::Subtract(*rb[n], *r1[n], 0, 0, 1, 0);
        EXPECT_EQ(rb[n]->norminf(), amrex::Real(0)) << n;
        amrex::MultiFab A(r0[n]->boxArray(), z.c.f.dm, steer::n_implicit_coefs, 0), Ab(r0[n]->boxArray(), z.c.f.dm, steer::n_implicit_coefs, 0);
        A.setVal(amrex::Real(0));
        Ab.setVal(amrex::Real(0));
        z.nf->add_relaxation_to_implicit(eqs[n], locs[n], A);
        bc.add_damping_to_implicit(eqs[n], locs[n], z.c.f.q.z_phys_nd, Ab);
        amrex::MultiFab::Subtract(Ab, A, 0, 0, steer::n_implicit_coefs, 0);
        EXPECT_EQ(Ab.norminf(steer::coef_P), amrex::Real(0)) << n;
    }
}

// bc.rayleigh_reference = parent: the Rayleigh layer's source is c(z) (q - q_parent), c = coef sin^2(pi/2 (z - zd) /
// (ztop - zd)) above zd, for the fields of bc.rayleigh_fields only, with the parent's own value at each point (the
// bilinear field of its level), and nothing below zd. Flat ground, so z is the level's height (the cell centre for
// u, v, theta and k, the face for w). The diagonal is c.
TEST (NestFaces, RayleighLayerRelaxesTowardsTheParent)
{
    Case c("ut_nestfaces_rayleigh_parent", false);
    const double zd = 250, rc = 0.02, ztop = 800;
    for (const bool with_k : {true, false}) {
        steer::BoundaryInputs b = all_nest(c.dir.name);
        b.rayleigh_zdamp = static_cast<amrex::Real>(zd);
        b.rayleigh_dampcoef = static_cast<amrex::Real>(rc);
        b.rayleigh_fields = {true, true, true, true, with_k};
        b.rayleigh_parent = true;
        const amrex::Geometry& g = c.f.geom;
        ASSERT_TRUE(steer::check_boundary_inputs(b, g, steer::CoriolisOptions{}).empty());
        const steer::NestFaces nf(*c.parent, b, g, c.f.mesh);
        steer::BoundaryConditions bc(b, g, c.f.mesh, steer::CoriolisOptions{});
        bc.set_nest_faces(&nf);
        for (auto [mf, m] : fields6(c.f.q)) {
            const int fld = m;
            set_valid(*mf, [&] (int i, int j, int k) { return 3.0 + 0.5 * fld + 0.07 * i - 0.05 * j + 0.11 * k; });
        }
        steer::ResidualFields R;
        R.define(c.f.ba, c.f.dm);
        for (auto& r : R.fields()) { r.mf->setVal(amrex::Real(0)); }
        bc.add_damping(c.f.q, R);

        const auto& zl = c.f.mesh.zlevels();
        const steer::Equation eqs[5] = {steer::Equation::u, steer::Equation::v, steer::Equation::w, steer::Equation::theta, steer::Equation::tke};
        const steer::Loc locs[5] = {steer::Loc::xface, steer::Loc::yface, steer::Loc::zface, steer::Loc::cell, steer::Loc::cell};
        amrex::MultiFab* qf[5] = {&c.f.q.u, &c.f.q.v, &c.f.q.w, &c.f.q.theta, &c.f.q.tke};
        amrex::MultiFab* rf[5] = {&R.u, &R.v, &R.w, &R.theta, &R.tke};
        const int fld[5] = {0, 1, 2, 4, 5};
        const amrex::Box& dom = g.Domain();
        Sum src, diag, damped, below;
        for (int n = 0; n < 5; ++n) {
            const amrex::IndexType t = qf[n]->ixType();
            amrex::MultiFab A(qf[n]->boxArray(), c.f.dm, steer::n_implicit_coefs, 0);
            A.setVal(amrex::Real(0));
            bc.add_damping_to_implicit(eqs[n], locs[n], c.f.q.z_phys_nd, A);
            amrex::MultiFab three(qf[n]->boxArray(), c.f.dm, 3, 0);
            amrex::MultiFab::Copy(three, *qf[n], 0, 0, 1, 0);
            amrex::MultiFab::Copy(three, *rf[n], 0, 1, 1, 0);
            amrex::MultiFab::Copy(three, A, steer::coef_P, 2, 1, 0);
            const bool on = n < 4 || with_k;
            for (amrex::MFIter mfi(three, false); mfi.isValid(); ++mfi) {
                const amrex::Box bx = mfi.validbox();
                amrex::FArrayBox h(bx, 3, amrex::The_Pinned_Arena());
                h.copy<amrex::RunOn::Device>(three[mfi], bx, 0, bx, 0, 3);
                amrex::Gpu::streamSynchronize();
                amrex::LoopOnCpu(bx, [&] (int i, int j, int k) {
                    const amrex::IntVect iv(i, j, k);
                    const double z = (n == 2) ? static_cast<double>(zl[k]) : 0.5 * (static_cast<double>(zl[k]) + static_cast<double>(zl[k + 1]));
                    const double sn = std::sin(0.5 * 3.14159265358979323846 * (z - zd) / (ztop - zd));
                    const double e = (on && z > zd) ? rc * sn * sn : 0.0;
                    diag.add(h(iv, 2) - e);
                    // The face points' parent values carry the flux correction: not compared (they are Dirichlet rows).
                    const bool on_x = n == 0 && (i == dom.smallEnd(0) || i == dom.bigEnd(0) + 1);
                    const bool on_y = n == 1 && (j == dom.smallEnd(1) || j == dom.bigEnd(1) + 1);
                    if (on_x || on_y) { return; }
                    const double par = bilinear(pos(g, t, i, 0), pos(g, t, j, 1), k, fld[n]);
                    src.add(h(iv, 1) - e * (h(iv, 0) - par));
                    if (e > 0) { ++damped.n; } else { ++below.n; }
                });
            }
        }
        for (Sum* s : {&src, &diag, &damped, &below}) { s->reduce(); }
        EXPECT_GT(damped.n, 1000) << with_k;
        EXPECT_GT(below.n, 1000) << with_k;
        EXPECT_LT(src.err, kDouble ? 1.0e-13 : 1.0e-6) << with_k;
        EXPECT_LT(diag.err, kDouble ? 1.0e-15 : 1.0e-8) << with_k;
        // The state differs from the parent's by O(1): the source is not a round-off quantity.
        EXPECT_GT(static_cast<double>(R.u.norminf()), 1.0e-3);
        EXPECT_GT(static_cast<double>(R.w.norminf()), 1.0e-3);
        EXPECT_EQ(R.tke.norminf() > amrex::Real(0), with_k);
    }
}

// bc.rayleigh_reference: parent lifts the refusal of u, v and k in a patch's layer, needs a nest face, and the key
// needs the layer.
TEST (NestFaces, RayleighReferenceChecksNameTheKey)
{
    const steer::Inputs in = patch_inputs(parent_inputs(false));
    const amrex::Geometry g = steer::make_geometry(in.mesh);
    const steer::CoriolisOptions cor;
    steer::BoundaryInputs b = all_nest("chk");
    b.rayleigh_zdamp = 500;
    b.rayleigh_dampcoef = amrex::Real(0.1);
    EXPECT_TRUE(has(steer::check_boundary_inputs(b, g, cor), "bc.rayleigh_reference = parent relaxes them towards the parent"));
    b.rayleigh_parent = true;
    EXPECT_TRUE(steer::check_boundary_inputs(b, g, cor).empty());
    // The sponge still has the profile as its target.
    steer::BoundaryInputs s = b;
    s.face[3] = steer::FaceType::outflow;
    s.sponge_width = 100;
    s.sponge_strength = amrex::Real(0.1);
    EXPECT_TRUE(has(steer::check_boundary_inputs(s, g, cor), "bc.sponge_width > 0 is not supported with a nest face"));
    // No nest face: no parent.
    steer::BoundaryInputs o = b;
    o.nest_parent.clear();
    o.face[0] = steer::FaceType::inflow;
    o.face[3] = steer::FaceType::outflow;
    o.face[1] = o.face[4] = steer::FaceType::slip_wall;
    EXPECT_TRUE(has(steer::check_boundary_inputs(o, g, cor), "bc.rayleigh_reference = parent needs a nest face"));
    // The key without the layer.
    steer::BoundaryInputs k = all_nest("chk");
    k.given.emplace_back("rayleigh_reference");
    EXPECT_TRUE(has(steer::check_boundary_inputs(k, g, cor), "bc.rayleigh_reference has no effect without bc.rayleigh_zdamp > 0"));
}

TEST (NestFaces, WidthZeroLeavesTheResidualAndTheDiagonal)
{
    Zone z(0, 1.0);
    EXPECT_FALSE(z.nf->relax_on());
    EXPECT_TRUE(z.nf->rate(steer::Loc::cell).empty());
    steer::ResidualFields R;
    R.define(z.c.f.ba, z.c.f.dm);
    int n = 0;
    for (auto& r : R.fields()) {
        const int m = n++;
        set_valid(*r.mf, [&] (int i, int j, int k) { return 0.1 * m + 0.013 * i - 0.007 * j + 0.003 * k; }, 0.0);
    }
    steer::ResidualFields R0;
    R0.define(z.c.f.ba, z.c.f.dm);
    {
        auto a = R.fields();
        auto b0 = R0.fields();
        for (int m = 0; m < static_cast<int>(a.size()); ++m) { amrex::MultiFab::Copy(*b0[m].mf, *a[m].mf, 0, 0, 1, 0); }
    }
    z.nf->add_relaxation(z.c.f.q, R);
    {
        auto a = R.fields();
        auto b0 = R0.fields();
        for (int m = 0; m < static_cast<int>(a.size()); ++m) {
            amrex::MultiFab::Subtract(*b0[m].mf, *a[m].mf, 0, 0, 1, 0);
            EXPECT_EQ(b0[m].mf->norminf(), amrex::Real(0)) << a[m].name;
        }
    }
    amrex::MultiFab A(z.c.f.ba, z.c.f.dm, steer::n_implicit_coefs, 0);
    A.setVal(amrex::Real(0.25));
    z.nf->add_relaxation_to_implicit(steer::Equation::theta, steer::Loc::cell, A);
    for (int cc = 0; cc < steer::n_implicit_coefs; ++cc) {
        EXPECT_EQ(A.min(cc), amrex::Real(0.25));
        EXPECT_EQ(A.max(cc), amrex::Real(0.25));
    }
}

// Each input fault is refused, naming its key.
TEST (NestFaces, InputFaultsAreRefusedNamingTheKey)
{
    steer::Inputs in = patch_inputs(parent_inputs(false));
    const amrex::Geometry g = steer::make_geometry(in.mesh);
    const steer::CoriolisOptions cor;
    const steer::BoundaryInputs good = all_nest("chk");
    EXPECT_TRUE(steer::check_boundary_inputs(good, g, cor).empty());
    EXPECT_TRUE(steer::has_nest_face(good));
    EXPECT_STREQ(steer::face_type_name(steer::FaceType::nest), "nest");
    EXPECT_EQ(steer::face_type_from_name("nest", "bc.xlo"), steer::FaceType::nest);

    auto errs = [&] (const std::function<void(steer::BoundaryInputs&)>& make) {
        steer::BoundaryInputs b = good;
        make(b);
        return steer::check_boundary_inputs(b, g, cor);
    };
    EXPECT_TRUE(has(errs([] (steer::BoundaryInputs& b) { b.face[5] = steer::FaceType::nest; }), "bc.zhi = nest: only the lateral faces"));
    EXPECT_TRUE(has(errs([] (steer::BoundaryInputs& b) { b.face[2] = steer::FaceType::nest; }), "bc.zlo = nest: only the lateral faces"));
    EXPECT_TRUE(has(errs([] (steer::BoundaryInputs& b) { b.face[0] = steer::FaceType::inflow; }), "a nest face with an inflow face needs an outflow face"));
    EXPECT_TRUE(errs([] (steer::BoundaryInputs& b) { b.face[0] = steer::FaceType::inflow; b.face[3] = steer::FaceType::outflow; b.profile_needed = true; }).empty());
    EXPECT_TRUE(has(errs([] (steer::BoundaryInputs& b) { b.nest_relax_width = -1; }), "bc.nest_relax_width = -1: must be >= 0"));
    // 24 x 20 cells: below half the cells across every nest face.
    EXPECT_TRUE(errs([] (steer::BoundaryInputs& b) { b.nest_relax_width = 9; }).empty());
    EXPECT_TRUE(has(errs([] (steer::BoundaryInputs& b) { b.nest_relax_width = 10; }), "bc.nest_relax_width = 10: must be below half the patch's cells in y (20 cells)"));
    EXPECT_FALSE(has(errs([] (steer::BoundaryInputs& b) { b.nest_relax_width = 10; }), "cells in x"));
    EXPECT_TRUE(has(errs([] (steer::BoundaryInputs& b) { b.nest_relax_width = 12; }), "cells in x (24 cells)"));
    // y outflow faces: only x counts.
    EXPECT_TRUE(errs([] (steer::BoundaryInputs& b) { b.face[1] = b.face[4] = steer::FaceType::outflow; b.nest_relax_width = 11; }).empty());
    // A lateral wall beside a nest face: the parent's flow crosses it.
    EXPECT_TRUE(has(errs([] (steer::BoundaryInputs& b) { b.face[1] = steer::FaceType::slip_wall; }),
                    "bc.ylo = slip_wall is not supported with a nest face"));
    EXPECT_TRUE(has(errs([] (steer::BoundaryInputs& b) { b.face[3] = steer::FaceType::no_slip_wall; }),
                    "bc.xhi = no_slip_wall is not supported with a nest face"));
    EXPECT_FALSE(has(errs([] (steer::BoundaryInputs& b) { b.face[1] = steer::FaceType::slip_wall; }), "bc.zhi"));
    // The damping layers relax towards the bc.inflow_* profile: with a nest
    // face and no inflow face the Rayleigh layer damps w and theta only, and
    // there is no sponge.
    auto rayleigh = [] (steer::BoundaryInputs& b, std::array<bool, 5> fields) {
        b.rayleigh_zdamp = 500;
        b.rayleigh_dampcoef = amrex::Real(0.1);
        b.rayleigh_fields = fields;
    };
    const char* const ray = "bc.rayleigh_fields: with a nest face and no inflow face the Rayleigh layer may damp w and theta only";
    EXPECT_TRUE(has(errs([&] (steer::BoundaryInputs& b) { rayleigh(b, {true, true, true, true, true}); }), ray));
    for (const int f : {0, 1, 4}) {
        std::array<bool, 5> one{false, false, true, false, false};
        one[static_cast<std::size_t>(f)] = true;
        EXPECT_TRUE(has(errs([&] (steer::BoundaryInputs& b) { rayleigh(b, one); }), ray)) << f;
    }
    EXPECT_TRUE(errs([&] (steer::BoundaryInputs& b) { rayleigh(b, {false, false, true, false, false}); }).empty());
    EXPECT_TRUE(errs([&] (steer::BoundaryInputs& b) { rayleigh(b, {false, false, true, true, false}); }).empty());
    // With an inflow face the profile is the run's own choice.
    EXPECT_FALSE(has(errs([&] (steer::BoundaryInputs& b) {
        b.face[0] = steer::FaceType::inflow; b.face[3] = steer::FaceType::outflow; rayleigh(b, {true, true, true, true, true}); }), ray));
    EXPECT_TRUE(has(errs([] (steer::BoundaryInputs& b) {
        b.face[3] = steer::FaceType::outflow; b.sponge_width = 100; b.sponge_strength = amrex::Real(0.1); }),
                    "bc.sponge_width > 0 is not supported with a nest face and no inflow face"));
    for (const double bad : {0.0, -1.0, std::numeric_limits<double>::infinity(), std::numeric_limits<double>::quiet_NaN()}) {
        const steer::test::ScopedNoInvalidTrap no_trap;   // a NaN input: the cast or an ordered compare may raise FE_INVALID
        EXPECT_TRUE(has(errs([bad] (steer::BoundaryInputs& b) { b.nest_relax_width = 2; b.nest_relax_factor = static_cast<amrex::Real>(bad); }),
                        "bc.nest_relax_factor = ")) << bad;
    }
    EXPECT_TRUE(has(errs([] (steer::BoundaryInputs& b) { b.given.emplace_back("nest_relax_factor"); }),
                    "bc.nest_relax_factor has no effect without bc.nest_relax_width > 0"));
    EXPECT_TRUE(has(errs([] (steer::BoundaryInputs& b) {
        b.face[0] = steer::FaceType::inflow; b.face[3] = steer::FaceType::outflow; b.face[1] = b.face[4] = steer::FaceType::slip_wall;
        b.profile_needed = true; b.given.emplace_back("nest_relax_width"); }), "bc.nest_relax_width has no effect without a nest face"));

    // The checks of the whole run.
    auto run = [&] (const steer::BoundaryInputs& b, const steer::Inputs& i, bool guess, bool seq) { return steer::check_nest_run(b, i, guess, seq); };
    EXPECT_TRUE(run(good, in, true, false).empty());
    steer::BoundaryInputs no_parent = good;
    no_parent.nest_parent.clear();
    EXPECT_TRUE(has(run(no_parent, in, true, false), "bc.xlo = nest needs bc.nest_parent"));
    EXPECT_TRUE(has(run(no_parent, in, true, false), "init.first_guess = nest needs bc.nest_parent"));
    EXPECT_TRUE(has(run(good, in, false, false), "bc.xlo = nest needs init.first_guess = nest"));
    steer::Inputs restart = in;
    restart.io.restart = "chk00010";
    EXPECT_TRUE(run(good, restart, false, false).empty());
    EXPECT_TRUE(has(run(good, in, true, true), "bc.xlo = nest is not supported with steady.sequencing = 1"));
    steer::BoundaryInputs none = bc_inputs("chk", steer::FaceType::inflow, steer::FaceType::outflow, steer::FaceType::inflow, steer::FaceType::outflow);
    EXPECT_TRUE(run(none, in, true, false).empty());
    EXPECT_TRUE(has(run(none, in, false, false), "bc.nest_parent has no effect without init.first_guess = nest"));
    steer::BoundaryInputs yhi_only = none;
    yhi_only.face[4] = steer::FaceType::nest;
    yhi_only.nest_parent.clear();
    EXPECT_TRUE(has(run(yhi_only, in, true, false), "bc.yhi = nest needs bc.nest_parent"));
    // bc.nest_ratio: 2, 4, 8 or 16; with a parent only.
    for (const int r : {4, 8, 16}) {
        steer::BoundaryInputs br = good;
        br.nest_ratio = r;
        br.given.emplace_back("nest_ratio");
        EXPECT_TRUE(run(br, in, true, false).empty()) << r;
    }
    for (const int r : {0, 1, 3, 6, 12, 32}) {
        steer::BoundaryInputs br = good;
        br.nest_ratio = r;
        EXPECT_TRUE(has(run(br, in, true, false), "bc.nest_ratio = " + std::to_string(r) + ": must be 2, 4, 8 or 16")) << r;
    }
    {
        steer::BoundaryInputs br = none;
        br.nest_parent.clear();
        br.given.emplace_back("nest_ratio");
        EXPECT_TRUE(has(run(br, in, false, false), "bc.nest_ratio has no effect without bc.nest_parent"));
        br.given.clear();
        EXPECT_TRUE(run(br, in, false, false).empty());
    }

    // terrain.nest_blend_width: the patch is 1200 m x 1000 m.
    auto blend = [&] (double W, const steer::BoundaryInputs& b, bool given = true) {
        steer::Inputs i = in;
        i.terrain.nest_blend_width = static_cast<amrex::Real>(W);
        if (given) { i.terrain.given.emplace_back("nest_blend_width"); }
        return run(b, i, true, false);
    };
    EXPECT_TRUE(blend(499, good).empty());
    EXPECT_TRUE(has(blend(500, good), "terrain.nest_blend_width = 500: must be below half the patch's width in y (500 m)"));
    EXPECT_TRUE(has(blend(-1, good), "terrain.nest_blend_width = "));
    {
        const steer::test::ScopedNoInvalidTrap no_trap;   // a NaN input, as above
        EXPECT_TRUE(has(blend(std::numeric_limits<double>::quiet_NaN(), good), "terrain.nest_blend_width = "));
    }
    EXPECT_TRUE(has(blend(std::numeric_limits<double>::infinity(), good), "terrain.nest_blend_width = "));
    EXPECT_TRUE(has(blend(100, none), "terrain.nest_blend_width has no effect without a nest face"));
    EXPECT_TRUE(has(blend(0, none), "terrain.nest_blend_width has no effect without a nest face"));
    EXPECT_TRUE(blend(0, none, false).empty());
    // x faces only: half the width in x (600 m) is the bound.
    steer::BoundaryInputs xonly = good;
    xonly.face[1] = xonly.face[4] = steer::FaceType::outflow;
    EXPECT_TRUE(blend(550, xonly).empty());
    EXPECT_TRUE(has(blend(600, xonly), "in x (600 m)"));
}

// The restart record.
TEST (NestFaces, RestartRecordIsCheckedAgainstTheInputs)
{
    Case c("ut_nestfaces_rst", false);
    steer::BoundaryInputs b = all_nest(c.dir.name);
    const std::string h0 = steer::NestFaces::hash_inputs(*c.parent, b, 0);
    EXPECT_EQ(h0.size(), 64U);
    EXPECT_EQ(h0, steer::NestFaces::hash_inputs(*c.parent, b, 0));
    // Every setting of the record changes it; the parent's path does not.
    steer::BoundaryInputs b2 = b;
    b2.nest_relax_width = 3;
    EXPECT_NE(h0, steer::NestFaces::hash_inputs(*c.parent, b2, 0));
    steer::BoundaryInputs b3 = b2;
    b3.nest_relax_factor = 2;
    EXPECT_NE(steer::NestFaces::hash_inputs(*c.parent, b2, 0), steer::NestFaces::hash_inputs(*c.parent, b3, 0));
    EXPECT_NE(h0, steer::NestFaces::hash_inputs(*c.parent, b, 150));
    steer::BoundaryInputs b4 = b;
    b4.face[3] = steer::FaceType::outflow;
    EXPECT_NE(h0, steer::NestFaces::hash_inputs(*c.parent, b4, 0));
    // A face that is not nest counts too (an outflow face decides whether the net flux is removed).
    steer::BoundaryInputs b6 = b4;
    b6.face[3] = steer::FaceType::inflow;
    EXPECT_NE(steer::NestFaces::hash_inputs(*c.parent, b4, 0), steer::NestFaces::hash_inputs(*c.parent, b6, 0));
    steer::BoundaryInputs b5 = b;
    b5.nest_parent = "elsewhere";
    EXPECT_EQ(h0, steer::NestFaces::hash_inputs(*c.parent, b5, 0));
    // The parent: read again it gives the same record; another step, other
    // fields at the same step, or the patch one parent cell further, another.
    {
        const steer::NestParent again(c.dir.name, c.f.in.mesh, c.f.mesh.zlevels(), c.f.ba, c.f.dm);
        EXPECT_EQ(c.parent->content_digest().size(), 64U);
        EXPECT_EQ(again.content_digest(), c.parent->content_digest());
        EXPECT_EQ(h0, steer::NestFaces::hash_inputs(again, b, 0));

        c.p.q.step = 5;
        const ScopedDir later{steer::write_checkpoint("ut_nestfaces_rst_later", c.p.q, c.p.in.mesh, &c.p.mesh.zlevels())};
        const steer::NestParent p_later(later.name, c.f.in.mesh, c.f.mesh.zlevels(), c.f.ba, c.f.dm);
        EXPECT_EQ(p_later.parent_step(), 5);
        EXPECT_NE(h0, steer::NestFaces::hash_inputs(p_later, b, 0));

        c.p.q.step = c.parent->parent_step();
        c.p.q.u.plus(amrex::Real(0.5), 0, 1, 0);   // another flow, same step and cells
        const ScopedDir flow{steer::write_checkpoint("ut_nestfaces_rst_flow", c.p.q, c.p.in.mesh, &c.p.mesh.zlevels())};
        const steer::NestParent p_flow(flow.name, c.f.in.mesh, c.f.mesh.zlevels(), c.f.ba, c.f.dm);
        EXPECT_EQ(p_flow.parent_step(), c.parent->parent_step());
        EXPECT_EQ(p_flow.parent_cells(), c.parent->parent_cells());
        EXPECT_EQ(p_flow.offset(), c.parent->offset());
        EXPECT_NE(p_flow.content_digest(), c.parent->content_digest());
        EXPECT_NE(h0, steer::NestFaces::hash_inputs(p_flow, b, 0));

        steer::MeshInputs moved = c.f.in.mesh;   // one parent cell (100 m) further in x
        moved.prob_lo[0] += 100;
        moved.prob_hi[0] += 100;
        const steer::NestParent p_moved(c.dir.name, moved, c.f.mesh.zlevels(), c.f.ba, c.f.dm);
        EXPECT_EQ(p_moved.offset()[0], c.parent->offset()[0] + 1);
        EXPECT_EQ(p_moved.content_digest(), c.parent->content_digest());
        EXPECT_NE(h0, steer::NestFaces::hash_inputs(p_moved, b, 0));
    }

    // A checkpoint with the record, and one without (the parent's own).
    const ScopedDir with{"ut_nestfaces_rst_with"};
    amrex::UtilCreateCleanDirectory(with.name, true);
    steer::NestFaces::write_checkpoint(with.name, h0);
    steer::NestFaces::check_restart(with.name, h0);
    const std::string other = abort_message([&] { steer::NestFaces::check_restart(with.name, steer::NestFaces::hash_inputs(*c.parent, b2, 0)); });
    EXPECT_NE(other.find("io.restart = " + with.name), std::string::npos) << other;
    EXPECT_NE(other.find("bc.nest_relax_width"), std::string::npos) << other;
    const std::string dropped = abort_message([&] { steer::NestFaces::check_restart(with.name, ""); });
    EXPECT_NE(dropped.find("written with nest faces"), std::string::npos) << dropped;
    steer::NestFaces::check_restart(c.dir.name, "");
    const std::string added = abort_message([&] { steer::NestFaces::check_restart(c.dir.name, h0); });
    EXPECT_NE(added.find("written without nest faces"), std::string::npos) << added;
    // The record's text is pinned: a checkpoint written today is read by a later version.
    const ScopedDir fixed{"ut_nestfaces_rst_fixed"};
    amrex::UtilCreateCleanDirectory(fixed.name, true);
    auto put = [&] (const std::string& text) {
        if (amrex::ParallelDescriptor::IOProcessor()) { std::ofstream(fixed.name + "/NestFaces") << text; }
        amrex::ParallelDescriptor::Barrier();
    };
    put("gust_nest_faces 1\nsha256 " + h0 + "\n");
    steer::NestFaces::check_restart(fixed.name, h0);
    for (const std::string& bad : {"gust_nest_faces 2\nsha256 " + h0 + "\n", "gust_faces 1\nsha256 " + h0 + "\n",
                                   "gust_nest_faces 1\nmd5 " + h0 + "\n", std::string("gust_nest_faces 1\n")}) {
        put(bad);
        const std::string unread = abort_message([&] { steer::NestFaces::check_restart(fixed.name, h0); });
        EXPECT_NE(unread.find("its NestFaces file cannot be read"), std::string::npos) << bad << unread;
    }
    // No record is written without nest faces.
    const ScopedDir none{"ut_nestfaces_rst_none"};
    amrex::UtilCreateCleanDirectory(none.name, true);
    steer::NestFaces::write_checkpoint(none.name, "");
    steer::NestFaces::check_restart(none.name, "");
}

} // namespace

// A nest's node heights do not depend on its layout: the nest with a blended ground (blend_nest_ground) and
// the joint run's nest (follow_parent_levels), each cut into one box, 9 x 7 boxes and 6 x 10 boxes, have the
// same heights, bit for bit, at every node a box holds (every box's copy of a seam node, and the ghost nodes).
TEST (NestFaces, NestNodeHeightsDoNotDependOnTheLayout)
{
    for (const int smoothing : {0, 2}) {
        NestRun p;
        p.in = parent_inputs(true);
        p.in.terrain.smoothing = smoothing;
        p.make();
        const ScopedDir dir{write_parent(p, "ut_nestfaces_layout")};
        for (const bool joint : {false, true}) {
            SCOPED_TRACE("terrain.smoothing = " + std::to_string(smoothing) + (joint ? ", joint levels" : ", blended ground"));
            auto build = [&] (std::array<int, 2> mgs, NestRun& f) {
                f.in = patch_inputs(p.in);
                f.in.mesh.max_grid_size = {mgs[0], mgs[1]};
                const amrex::Geometry g = steer::make_geometry(f.in.mesh);
                const amrex::BoxArray ba = steer::make_box_array(f.in.mesh);
                f.dm = amrex::DistributionMapping(ba);
                const steer::NestParent parent(dir.name, f.in.mesh, steer::make_zlevels(f.in.mesh, g), ba, f.dm, true);
                const steer::BoundaryInputs b = all_nest(dir.name);
                if (joint) {
                    f.make(false, nullptr, [&] (amrex::MultiFab& z, const amrex::Vector<amrex::Real>& lev) {
                        steer::follow_parent_levels(parent, g, lev, z, "nest.test");
                    });
                } else {
                    f.make(false, [&] (amrex::MultiFab& z) { steer::blend_nest_ground(parent, b, 200, g, z); });
                }
            };
            NestRun one_run;
            build({64, 64}, one_run);
            ASSERT_EQ(one_run.ba.size(), 1);
            for (const std::array<int, 2> mgs : {std::array<int, 2>{9, 7}, std::array<int, 2>{6, 10}}) {
                NestRun f;
                build(mgs, f);
                ASSERT_GT(f.ba.size(), 1);
                const amrex::IntVect ng = f.q.z_phys_nd.nGrowVect();
                amrex::MultiFab ref(f.q.z_phys_nd.boxArray(), f.dm, 1, ng);
                ref.ParallelCopy(one_run.q.z_phys_nd, 0, 0, 1, ng, ng);
                double d = 0;
                for (amrex::MFIter mfi(ref, false); mfi.isValid(); ++mfi) {
                    const amrex::Box bx = mfi.fabbox();
                    amrex::FArrayBox a(bx, 1, amrex::The_Pinned_Arena()), r(bx, 1, amrex::The_Pinned_Arena());
                    a.copy<amrex::RunOn::Device>(f.q.z_phys_nd[mfi], bx, 0, bx, 0, 1);
                    r.copy<amrex::RunOn::Device>(ref[mfi], bx, 0, bx, 0, 1);
                    amrex::Gpu::streamSynchronize();
                    amrex::LoopOnCpu(bx, [&] (int i, int j, int k) {
                        const amrex::IntVect iv(i, j, k);
                        // A NaN on either side counts as a difference (std::max would drop it).
                        const double diff = std::abs(static_cast<double>(a(iv) - r(iv)));
                        d = std::max(d, diff == diff ? diff : std::numeric_limits<double>::infinity());
                    });
                }
                amrex::ParallelAllReduce::Max(d, amrex::ParallelDescriptor::Communicator());
                EXPECT_EQ(d, 0.0) << "max_grid_size " << mgs[0] << " " << mgs[1];
            }
        }
    }
}
