// simplec.theta = frozen: the reader and its refusals, theta held to the last
// bit by the SIMPLEC stage, no buoyancy in the momentum residual or the
// predictor's w rows (the frozen stage with gravity on moves u, v, w and p
// bit for bit as the one with gravity off), the buoyancy kept in the closure
// (a stable theta lowers nu_t), the stage's refusal of residual inputs
// that do not match the option, and the ground ghosts of a frozen theta
// (the linear extension of the first two cells).
#include "BoundaryConditions.H"
#include "Closure.H"
#include "Poisson.H"
#include "PseudoTime.H"
#include "Residual.H"
#include "Simplec.H"
#include "TransportTestHelpers.H"

#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParallelReduce.H>
#include <AMReX_ParmParse.H>

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <memory>
#include <random>
#include <stdexcept>
#include <string>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

namespace {

using steer::FaceType;
using steer::ptest::PCase;

// A flat periodic mesh with uniform layers, several boxes.
PCase flat_case (int nx, int ny, int nz, double Lx, double Ly, double H, int max_grid)
{
    PCase c;
    c.in.mesh.n_cell = amrex::IntVect(nx, ny, nz);
    c.in.mesh.prob_hi = {static_cast<amrex::Real>(Lx), static_cast<amrex::Real>(Ly), static_cast<amrex::Real>(H)};
    c.in.mesh.is_periodic = {1, 1, 0};
    c.in.mesh.max_grid_size = {max_grid, max_grid};
    c.make([] (double, double) { return 0.0; });
    c.z.FillBoundary(c.geom.periodicity());
    c.mesh.build_from_ground(c.in, c.geom, c.z);
    steer::trtest::smooth_vertical_ghost_nodes(c);
    return c;
}

void define_state (steer::State& q, const PCase& c)
{
    q.define(c.ba, c.dm);
    amrex::MultiFab::Copy(q.z_phys_nd, c.z, 0, 0, 1, c.z.nGrow());
}

// Random values on the valid points, then the periodic images (seeded per box
// index, so the field does not depend on the rank count).
void fill_random (amrex::MultiFab& mf, double lo, double hi, unsigned seed, const PCase& c)
{
    for (amrex::MFIter mfi(mf, false); mfi.isValid(); ++mfi) {
        std::mt19937 gen(seed + 7919u * static_cast<unsigned>(mfi.index()));
        std::uniform_real_distribution<double> dist(lo, hi);
        const amrex::Box b = mfi.validbox();
        amrex::FArrayBox f(b, 1, amrex::The_Pinned_Arena());
        amrex::LoopOnCpu(b, [&] (int i, int j, int k) { f(amrex::IntVect(i, j, k)) = static_cast<amrex::Real>(dist(gen)); });
        mf[mfi].copy<amrex::RunOn::Device>(f, b);
        amrex::Gpu::streamSynchronize();
    }
    if (!mf.ixType().cellCentered()) { mf.OverrideSync(c.geom.periodicity()); }
    mf.FillBoundary(c.geom.periodicity());
}

// theta = 300 + gamma z at the cell centres (a uniform stratification).
void fill_stable (amrex::MultiFab& theta, double gamma, const PCase& c)
{
    const amrex::Real dz = c.geom.CellSize(2);
    const auto g = static_cast<amrex::Real>(gamma);
    for (amrex::MFIter mfi(theta, false); mfi.isValid(); ++mfi) {
        const auto a = theta.array(mfi);
        amrex::ParallelFor(mfi.fabbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            amrex::ignore_unused(i, j);
            a(i, j, k) = amrex::Real(300) + g * (static_cast<amrex::Real>(k) + amrex::Real(0.5)) * dz;
        });
    }
    amrex::Gpu::streamSynchronize();
}

double max_abs_diff (const amrex::MultiFab& a, const amrex::MultiFab& b)
{
    amrex::MultiFab d(a.boxArray(), a.DistributionMap(), 1, 0);
    amrex::MultiFab::Copy(d, a, 0, 0, 1, 0);
    amrex::MultiFab::Subtract(d, b, 0, 0, 1, 0);
    return static_cast<double>(d.norm0());
}

void copy_state (steer::State& to, const steer::State& from)
{
    for (auto [t, f] : {std::pair{&to.u, &from.u}, std::pair{&to.v, &from.v}, std::pair{&to.w, &from.w},
                        std::pair{&to.p, &from.p}, std::pair{&to.theta, &from.theta}, std::pair{&to.tke, &from.tke}}) {
        amrex::MultiFab::Copy(*t, *f, 0, 0, 1, 2);
    }
}

// Fixed uniform diffusivities and slip walls (no closure, no wall model).
struct Laminar
{
    amrex::MultiFab nu, gt, gk;
    steer::BoundaryInputs bin;
    std::unique_ptr<steer::BoundaryConditions> bc;
    steer::ResidualInputs in;
    steer::PoissonOptions popt;
    void make (const PCase& c, double visc)
    {
        for (auto* mf : {&nu, &gt, &gk}) {
            mf->define(c.ba, c.dm, 1, 1);
            mf->setVal(static_cast<amrex::Real>(visc));
        }
        in.nu = &nu;
        in.gamma_theta = &gt;
        in.gamma_tke = &gk;
        in.theta_ref.z = {-1000, 5000};
        in.theta_ref.theta = {300, 300};
        bin.face = {FaceType::periodic, FaceType::periodic, FaceType::slip_wall,
                    FaceType::periodic, FaceType::periodic, FaceType::slip_wall};
        bc = std::make_unique<steer::BoundaryConditions>(bin, c.geom, c.mesh, in.coriolis);
        in.bc = bc.get();
        popt.reltol = amrex::Real(1e-10);
    }
};

// A random state with a theta far from the reference (its buoyancy force is
// of order g/theta_0 * 5 K, 0.16 m/s^2, everywhere).
void random_state (steer::State& q, const PCase& c)
{
    define_state(q, c);
    fill_random(q.u, 4, 8, 11, c);
    fill_random(q.v, -2, 2, 12, c);
    fill_random(q.w, -0.5, 0.5, 13, c);
    q.p.setVal(0.0);
    fill_random(q.theta, 295, 305, 14, c);
    q.tke.setVal(0.5);
}

// n SIMPLEC iterations of the laminar stage from q (in place); with theta
// frozen, theta's residual norm is 0 at every iteration.
void run_laminar (steer::State& q, Laminar& lam, const steer::SimplecOptions& opt, const PCase& c, int n)
{
    steer::SimplecStage stage(opt, 2, lam.in, nullptr, lam.popt, c.mesh, c.geom, c.z, 0, c.ba, c.dm);
    stage.init(q);
    amrex::MultiFab dtau;
    for (int it = 0; it < n; ++it) {
        lam.bc->fill_ghosts(q, nullptr, lam.in.buoyancy);
        steer::local_dtau(q, &lam.nu, c.mesh, c.geom, amrex::Real(1), dtau);
        stage.iterate(q, dtau);
        const auto& names = stage.residual_names();
        for (std::size_t r = 0; r < names.size(); ++r) {
            if (opt.theta_frozen && names[r].find("theta") != std::string::npos) {
                EXPECT_EQ(stage.residual_norms()[r], 0) << "it " << it;
            }
        }
    }
}

} // namespace

// ---------------------------------------------------------------------------
// The reader: solve by default, frozen when given, any other value, a
// repeated key or two values refused with the key named.
TEST (FrozenTheta, ReaderAndRefusals)
{
    amrex::ParmParse pp("simplec");
    auto clear = [&] { while (pp.remove("theta") > 0) {} };
    clear();
    EXPECT_FALSE(steer::read_simplec_options().theta_frozen);
    pp.add("theta", std::string("solve"));
    EXPECT_FALSE(steer::read_simplec_options().theta_frozen);
    clear();
    pp.add("theta", std::string("frozen"));
    steer::SimplecOptions o = steer::read_simplec_options();
    EXPECT_TRUE(o.theta_frozen);
    ASSERT_EQ(o.given.size(), 1u);
    EXPECT_EQ(o.given[0], "theta");
    EXPECT_FALSE(o.theta_buoyant);
    clear();
    pp.add("theta", std::string("frozen_buoyant"));
    o = steer::read_simplec_options();
    EXPECT_TRUE(o.theta_frozen);
    EXPECT_TRUE(o.theta_buoyant);
    clear();
    for (const char* bad : {"Frozen", "fixed", "", "1", "buoyant", "frozen_buoyant "}) {
        pp.add("theta", std::string(bad));
        try {
            (void)steer::read_simplec_options();
            ADD_FAILURE() << "simplec.theta = '" << bad << "' was accepted";
        } catch (const std::runtime_error& e) {
            EXPECT_NE(std::string(e.what()).find("simplec.theta"), std::string::npos) << e.what();
        }
        clear();
    }
    pp.add("theta", std::string("frozen"));
    pp.add("theta", std::string("solve"));   // repeated
    EXPECT_THROW(steer::read_simplec_options(), std::runtime_error);
    clear();
    pp.addarr("theta", std::vector<std::string>{"frozen", "solve"});   // two values
    EXPECT_THROW(steer::read_simplec_options(), std::runtime_error);
    clear();
}

// ---------------------------------------------------------------------------
// Three iterations of the laminar stage from a random state whose theta is
// far from the reference, on 4 boxes: with theta frozen, theta is unchanged to
// the last bit and its residual is 0 at every iteration, and u, v, w and p are
// bit for bit those of the same frozen stage with gravity off (no buoyancy in
// the momentum residual nor in the predictor's w rows). The solved stage with
// gravity on moves theta and differs from it in w (the buoyancy acts there).
TEST (FrozenTheta, ThetaHeldAndNoBuoyancyInMomentum)
{
    PCase c = flat_case(8, 8, 8, 800, 800, 400, 4);
    steer::State q0;
    random_state(q0, c);

    steer::SimplecOptions frozen;
    frozen.theta_frozen = true;
    auto run = [&] (bool freeze, double gravity, steer::State& q) {
        Laminar lam;
        lam.make(c, 5.0);
        lam.in.buoyancy.gravity = static_cast<amrex::Real>(gravity);
        lam.in.buoyancy_in_momentum = !freeze;
        define_state(q, c);
        copy_state(q, q0);
        run_laminar(q, lam, freeze ? frozen : steer::SimplecOptions{}, c, 3);
    };
    steer::State a, b, s;
    run(true, 9.81, a);
    run(true, 0.0, b);
    run(false, 9.81, s);

    EXPECT_EQ(max_abs_diff(a.theta, q0.theta), 0);
    for (auto [f, g, name] : {std::tuple{&a.u, &b.u, "u"}, std::tuple{&a.v, &b.v, "v"}, std::tuple{&a.w, &b.w, "w"},
                              std::tuple{&a.p, &b.p, "p"}, std::tuple{&a.tke, &b.tke, "k"}}) {
        EXPECT_EQ(max_abs_diff(*f, *g), 0) << name;
    }
    // The old path: theta solved, buoyancy in w.
    EXPECT_GT(max_abs_diff(s.theta, q0.theta), 1e-6);
    EXPECT_GT(max_abs_diff(s.w, a.w), 1e-6);
}

// ---------------------------------------------------------------------------
// simplec.theta = frozen_buoyant: theta is held to the last bit, as with frozen, and the momentum keeps the buoyancy
// force of the held field. After three iterations from the same random state: w differs from the frozen stage's;
// with gravity off the two stages agree bit for bit (the option adds the force and nothing else). The force is the
// one the residual carries with theta solved: R_w with it minus R_w without it is -(g / theta_0) times the face mean
// of theta - theta_ref (the closed form, at every interior z face).
TEST (FrozenTheta, FrozenBuoyantHoldsThetaAndKeepsTheForce)
{
    PCase c = flat_case(8, 8, 8, 800, 800, 400, 4);
    steer::State q0;
    random_state(q0, c);

    auto run = [&] (bool buoyant, double gravity, steer::State& q) {
        steer::SimplecOptions opt;
        opt.theta_frozen = true;
        opt.theta_buoyant = buoyant;
        Laminar lam;
        lam.make(c, 5.0);
        lam.in.buoyancy.gravity = static_cast<amrex::Real>(gravity);
        lam.in.buoyancy_in_momentum = buoyant;
        define_state(q, c);
        copy_state(q, q0);
        run_laminar(q, lam, opt, c, 3);
    };
    steer::State fb, fz, fb0, fz0;
    run(true, 9.81, fb);
    run(false, 9.81, fz);
    run(true, 0.0, fb0);
    run(false, 0.0, fz0);
    EXPECT_EQ(max_abs_diff(fb.theta, q0.theta), 0);
    EXPECT_GT(max_abs_diff(fb.w, fz.w), 1e-6);
    for (auto [f, g, name] : {std::tuple{&fb0.u, &fz0.u, "u"}, std::tuple{&fb0.v, &fz0.v, "v"}, std::tuple{&fb0.w, &fz0.w, "w"},
                              std::tuple{&fb0.p, &fz0.p, "p"}, std::tuple{&fb0.tke, &fz0.tke, "k"}}) {
        EXPECT_EQ(max_abs_diff(*f, *g), 0) << name;
    }

    // The force itself: the residual with and without it differs by (g / theta_0) times the face mean of
    // theta - theta_ref, on the interior z faces.
    Laminar lam;
    lam.make(c, 5.0);
    lam.in.buoyancy.gravity = amrex::Real(9.81);
    steer::State q;
    define_state(q, c);
    copy_state(q, q0);
    lam.in.bc->fill_ghosts(q, nullptr, lam.in.buoyancy, false, nullptr);
    steer::ResidualFields Ron, Roff;
    Ron.define(c.ba, c.dm);
    Roff.define(c.ba, c.dm);
    lam.in.buoyancy_in_momentum = true;
    steer::residual(q, lam.in, c.mesh, c.geom, Ron, nullptr, nullptr, nullptr);
    lam.in.buoyancy_in_momentum = false;
    steer::residual(q, lam.in, c.mesh, c.geom, Roff, nullptr, nullptr, nullptr);
    const double gt = 9.81 / static_cast<double>(lam.in.buoyancy.theta0);
    const double tref = static_cast<double>(lam.in.theta_ref.theta.front());
    ASSERT_TRUE(std::all_of(lam.in.theta_ref.theta.begin(), lam.in.theta_ref.theta.end(),
                            [&] (amrex::Real t) { return static_cast<double>(t) == tref; }));
    double err = 0, size = 0;
    const int klo = c.geom.Domain().smallEnd(2), khi = c.geom.Domain().bigEnd(2);
    for (amrex::MFIter mfi(Ron.w, false); mfi.isValid(); ++mfi) {
        const amrex::Box bx = mfi.validbox();
        amrex::FArrayBox on(bx, 1, amrex::The_Pinned_Arena()), off(bx, 1, amrex::The_Pinned_Arena());
        amrex::FArrayBox th(q.theta[mfi].box(), 1, amrex::The_Pinned_Arena());
        on.copy<amrex::RunOn::Device>(Ron.w[mfi], bx, 0, bx, 0, 1);
        off.copy<amrex::RunOn::Device>(Roff.w[mfi], bx, 0, bx, 0, 1);
        th.copy<amrex::RunOn::Device>(q.theta[mfi], th.box(), 0, th.box(), 0, 1);
        amrex::Gpu::streamSynchronize();
        amrex::LoopOnCpu(bx, [&] (int i, int j, int k) {
            if (k <= klo || k > khi) { return; }   // the ground and the top are Dirichlet rows
            const amrex::IntVect iv(i, j, k), below(i, j, k - 1);
            const double force = gt * 0.5 * ((static_cast<double>(th(below)) - tref) + (static_cast<double>(th(iv)) - tref));
            err = std::max(err, std::abs((static_cast<double>(on(iv)) - static_cast<double>(off(iv))) + force));
            size = std::max(size, std::abs(force));
        });
    }
    amrex::ParallelAllReduce::Max(err, amrex::ParallelDescriptor::Communicator());
    amrex::ParallelAllReduce::Max(size, amrex::ParallelDescriptor::Communicator());
    EXPECT_GT(size, 1.0e-3);
    EXPECT_LT(err, (std::is_same_v<amrex::Real, double> ? 1.0e-12 : 1.0e-4) * size);
}

// The run-level needs of frozen_buoyant: a patch that holds its parent's theta, and gravity.
TEST (FrozenTheta, FrozenBuoyantNeedsAPatchAndGravity)
{
    auto has = [] (const std::vector<std::string>& err, const std::string& what) {
        return std::any_of(err.begin(), err.end(), [&] (const std::string& e) { return e.find(what) != std::string::npos; });
    };
    steer::SimplecOptions opt;
    opt.theta_frozen = true;
    EXPECT_TRUE(steer::check_frozen_buoyant(opt, false, amrex::Real(0)).empty());   // frozen alone: nothing to check
    opt.theta_buoyant = true;
    EXPECT_TRUE(steer::check_frozen_buoyant(opt, true, amrex::Real(9.81)).empty());
    EXPECT_TRUE(has(steer::check_frozen_buoyant(opt, false, amrex::Real(9.81)), "simplec.theta = frozen_buoyant needs init.first_guess = nest"));
    EXPECT_TRUE(has(steer::check_frozen_buoyant(opt, true, amrex::Real(0)), "simplec.theta = frozen_buoyant has no effect with forcing.gravity = 0"));
    EXPECT_EQ(steer::check_frozen_buoyant(opt, false, amrex::Real(0)).size(), 2u);
}

// ---------------------------------------------------------------------------
// The closure keeps the buoyancy: with the k-L closure and theta frozen at a
// stable 10 K/km, one iteration gives a sum of nu_t below 0.9 of the one
// with gravity off (the stability functions and P_b see N^2), with 4- and 8-cell boxes.
TEST (FrozenTheta, ClosureKeepsTheBuoyancy)
{
    for (const int max_grid : {4, 8}) {
        PCase c = flat_case(8, 8, 8, 800, 800, 400, max_grid);
        steer::ClosureOptions copt;
        steer::Closure closure(copt);
        amrex::MultiFab dist;
        steer::height_above_ground(c.z, dist);
        steer::BoundaryInputs bin;
        bin.face = {FaceType::periodic, FaceType::periodic, FaceType::slip_wall, FaceType::periodic, FaceType::periodic,
                    FaceType::slip_wall};
        steer::PoissonOptions popt;
        steer::SimplecOptions opt;
        opt.theta_frozen = true;
        auto nu_sum = [&] (double gravity) {
            steer::ResidualInputs in;
            in.closure = &closure;
            in.wall_distance = &dist;
            in.theta_ref.z = {-1000, 5000};
            in.theta_ref.theta = {300, 300};
            in.buoyancy.gravity = static_cast<amrex::Real>(gravity);
            in.buoyancy_in_momentum = false;
            const steer::BoundaryConditions bc(bin, c.geom, c.mesh, in.coriolis);
            in.bc = &bc;
            steer::State q;
            define_state(q, c);
            q.u.setVal(6.0);
            q.v.setVal(0.0);
            q.w.setVal(0.0);
            q.p.setVal(0.0);
            fill_stable(q.theta, 0.01, c);
            q.tke.setVal(0.5);
            steer::SimplecStage stage(opt, 2, in, &closure, popt, c.mesh, c.geom, c.z, amrex::Real(1e-6), c.ba, c.dm);
            stage.init(q);
            amrex::MultiFab dtau;
            bc.fill_ghosts(q, nullptr, in.buoyancy);
            steer::local_dtau(q, &stage.nu(), c.mesh, c.geom, amrex::Real(1), dtau);
            stage.iterate(q, dtau);
            return static_cast<double>(stage.nu().sum(0));
        };
        const double with = nu_sum(9.81), without = nu_sum(0.0);
        EXPECT_LT(with, 0.9 * without) << with << " " << without << ", boxes of " << max_grid;
    }
}

// ---------------------------------------------------------------------------
// The stage refuses residual inputs that do not match the option: frozen with
// the momentum buoyancy on, and the momentum buoyancy off without frozen.
TEST (FrozenTheta, StageRefusesMismatchedResidualInputs)
{
    PCase c = flat_case(4, 4, 4, 400, 400, 200, 4);
    Laminar lam;
    lam.make(c, 1.0);
    steer::SimplecOptions opt;
    opt.theta_frozen = true;
    lam.in.buoyancy_in_momentum = true;
    EXPECT_THROW(steer::SimplecStage(opt, 2, lam.in, nullptr, lam.popt, c.mesh, c.geom, c.z, 0, c.ba, c.dm), std::runtime_error);
    opt.theta_frozen = false;
    lam.in.buoyancy_in_momentum = false;
    EXPECT_THROW(steer::SimplecStage(opt, 2, lam.in, nullptr, lam.popt, c.mesh, c.geom, c.z, 0, c.ba, c.dm), std::runtime_error);
    lam.in.buoyancy_in_momentum = true;
    EXPECT_NO_THROW(steer::SimplecStage(opt, 2, lam.in, nullptr, lam.popt, c.mesh, c.geom, c.z, 0, c.ba, c.dm));
    // frozen_buoyant keeps the momentum buoyancy, and is frozen.
    opt.theta_frozen = true;
    opt.theta_buoyant = true;
    EXPECT_NO_THROW(steer::SimplecStage(opt, 2, lam.in, nullptr, lam.popt, c.mesh, c.geom, c.z, 0, c.ba, c.dm));
    lam.in.buoyancy_in_momentum = false;
    EXPECT_THROW(steer::SimplecStage(opt, 2, lam.in, nullptr, lam.popt, c.mesh, c.geom, c.z, 0, c.ba, c.dm), std::runtime_error);
    opt.theta_frozen = false;
    lam.in.buoyancy_in_momentum = true;
    EXPECT_THROW(steer::SimplecStage(opt, 2, lam.in, nullptr, lam.popt, c.mesh, c.geom, c.z, 0, c.ba, c.dm), std::runtime_error);
}

// ---------------------------------------------------------------------------
// With the ground extension (simplec.theta = frozen), theta's two ground ghost
// layers continue the first two cells linearly: on uniform layers
// theta(-1) = 2 theta(0) - theta(1) and theta(-2) = 3 theta(0) - 2 theta(1),
// on every column of 4 boxes (lateral ghost columns included), so the first
// cell's centred d theta/dz is (theta(1) - theta(0))/dz. Off (the default),
// and in a homogeneous fill with it on, the slip ground's mirror holds:
// theta(-1) = theta(0), theta(-2) = theta(1).
TEST (FrozenTheta, GroundGhostsExtendTheFirstTwoCells)
{
    PCase c = flat_case(8, 8, 6, 800, 800, 300, 4);
    steer::State q0;
    random_state(q0, c);
    for (const int mode : {0, 1, 2}) {   // 0: off, 1: on, 2: on but homogeneous
        Laminar lam;
        lam.make(c, 1.0);
        lam.bc->set_theta_ground_extension(mode != 0);
        steer::State q;
        define_state(q, c);
        copy_state(q, q0);
        lam.bc->fill_ghosts(q, nullptr, lam.in.buoyancy, mode == 2);
        double worst = 0;
        for (amrex::MFIter mfi(q.theta, false); mfi.isValid(); ++mfi) {
            amrex::FArrayBox f(q.theta[mfi].box(), 1, amrex::The_Pinned_Arena());
            f.copy<amrex::RunOn::Device>(q.theta[mfi], q.theta[mfi].box());
            amrex::Gpu::streamSynchronize();
            amrex::Box b = mfi.growntilebox(amrex::IntVect(2, 2, 0));
            b.setRange(2, 0, 1);
            amrex::LoopOnCpu(b, [&] (int i, int j, int) {
                const double t0 = f(amrex::IntVect(i, j, 0)), t1 = f(amrex::IntVect(i, j, 1));
                const double g1 = f(amrex::IntVect(i, j, -1)), g2 = f(amrex::IntVect(i, j, -2));
                const double e1 = (mode == 1) ? 2 * t0 - t1 : t0, e2 = (mode == 1) ? 3 * t0 - 2 * t1 : t1;
                worst = std::max({worst, std::abs(g1 - e1), std::abs(g2 - e2)});
            });
        }
        amrex::ParallelDescriptor::ReduceRealMax(worst);
        EXPECT_LT(worst, 1e-10) << "mode " << mode;
    }
}
