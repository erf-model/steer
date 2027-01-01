// Surface layer and wall treatment: similarity functions, reference-height
// lookup, u* from the log law at z_ref on a stretched column, wall k, and the
// wall model in the residual.
#include "Diffusion.H"
#include "ImplicitOperator.H"
#include "ERF_MOSTUtils.H"
#include "MassFlux.H"
#include "Residual.H"
#include "SurfaceLayer.H"
#include "TransportTestHelpers.H"

#include <AMReX_ParmParse.H>

#include <gtest/gtest.h>

#include <cfenv>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

using steer::Loc;
using steer::PoissonFace;
using steer::SurfaceLayerOptions;
using steer::ptest::PCase;
using steer::trtest::tol;

// ERF's similarity functions (the copied ERF_MOSTUtils.H; the drift
// check keeps the file byte-identical to ERF's) against a table computed
// independently in Python from the same formulas (Businger-Dyer psi and phi,
// Jimenez psi), across stable, neutral and unstable z/L. Agreement to 1e-14
// (double; 1e-6 single): the same arithmetic up to the last bits of libm.
TEST(SimilarityFunctions, MatchTheReferenceTable)
{
    struct Row { double zeta, psi_m, psi_h, phi_m, phi_h, psi_m2, psi_h2; };
    const Row rows[] = {
        {-5.0, 2.0684370555523786, 3.2188758248682006, 0.33333333333333331, 0.1111111111111111, 2.1662698828511076, 3.1259808982560124},
        {-1.0, 1.1162322497683264, 1.8812272842144175, 0.49247906050545237, 0.24253562503633297, 1.122645667959417, 1.8882809525335582},
        {-0.1, 0.28361371121278078, 0.53428378194842507, 0.78751106211026789, 0.6201736729460422, 0.28336310869192866, 0.53513129873064347},
        {-0.001, 0.0039801584567773496, 0.0079524222376537237, 0.99603952615630731, 0.99209473766568124, 0.0039801577988990283, 0.0079524254923345351},
        {0.0, 0, 0, 1, 1, 0, 0},
        {0.001, -0.0050000000000000001, -0.0050000000000000001, 1.0049999999999999, 1.0049999999999999, -0.0060970291142994999, -0.0077091468019279798},
        {0.1, -0.5, -0.5, 1.5, 1.5, -0.58839593792915434, -0.84098277137607291},
        {1.0, -5, -5, 6, 6, -5.1322658401041616, -5.6023522548976716},
        {5.0, -25, -25, 26, 26, -14.067438540647672, -12.596013404534858},
    };
    const similarity_funs sf;
    const double t = tol(1e-14, 1e-6);
    // ERF's functions select between their branches; the compiler may evaluate
    // the unstable sqrt(1 - 16 zeta) for a stable zeta too (ERF builds without
    // -fno-math-errno, where sqrt cannot be hoisted; STEER with it), which
    // would raise the invalid trap on a discarded value. Off while they are called.
    const auto prev_fpe = amrex::disableFPExcept(amrex::FPExcept::invalid);
    for (const Row& r : rows) {
        const auto z = static_cast<amrex::Real>(r.zeta);
        const double got[6] = {sf.calc_psi_m(z), sf.calc_psi_h(z), sf.calc_phi_m(z), sf.calc_phi_h(z), sf.calc_psi_m2(z), sf.calc_psi_h2(z)};
        const double want[6] = {r.psi_m, r.psi_h, r.phi_m, r.phi_h, r.psi_m2, r.psi_h2};
        const char* names[6] = {"psi_m", "psi_h", "phi_m", "phi_h", "psi_m2", "psi_h2"};
        for (int n = 0; n < 6; ++n) {
            EXPECT_NEAR(got[n], want[n], t * (1 + std::abs(want[n]))) << names[n] << " at z/L = " << r.zeta;
        }
    }
    // STEER's branch-safe most_phi (the ground ghost fill) equals the
    // table's phi at every row and ERF's functions in between.
    for (const Row& r : rows) {
        amrex::Real pm, ph;
        steer::most_phi(static_cast<amrex::Real>(r.zeta), pm, ph);
        EXPECT_NEAR(pm, r.phi_m, t * (1 + std::abs(r.phi_m))) << r.zeta;
        EXPECT_NEAR(ph, r.phi_h, t * (1 + std::abs(r.phi_h))) << r.zeta;
    }
    for (double zeta = -5; zeta <= 5; zeta += 0.125) {
        amrex::Real pm, ph;
        steer::most_phi(static_cast<amrex::Real>(zeta), pm, ph);
        const auto z = static_cast<amrex::Real>(zeta);
        EXPECT_NEAR(pm, sf.calc_phi_m(z), t * (1 + std::abs(double(pm)))) << zeta;
        EXPECT_NEAR(ph, sf.calc_phi_h(z), t * (1 + std::abs(double(ph)))) << zeta;
    }
    std::feclearexcept(FE_ALL_EXCEPT);
    amrex::setFPExcept(prev_fpe);
    // The companions: psi_m(zeta) = int_0^zeta (1 - phi_m(x)) / x dx, so
    // d psi_m / d zeta = (1 - phi_m) / zeta (central differences, double only).
    if (std::is_same_v<amrex::Real, double>) {
        for (double z : {-2.0, -0.3, 0.2, 1.5}) {
            const double e = 1e-6;
            const double dpm = (sf.calc_psi_m(z + e) - sf.calc_psi_m(z - e)) / (2 * e);
            const double dph = (sf.calc_psi_h(z + e) - sf.calc_psi_h(z - e)) / (2 * e);
            EXPECT_NEAR(dpm, (1 - sf.calc_phi_m(z)) / z, 1e-8) << z;
            EXPECT_NEAR(dph, (1 - sf.calc_phi_h(z)) / z, 1e-8) << z;
        }
    }
}

// The cell-centre heights of a geometric column (first layer dz0, ratio r).
std::vector<double> centres (double dz0, double r, int n)
{
    std::vector<double> h(n);
    double z = 0, dz = dz0;
    for (int k = 0; k < n; ++k) {
        h[k] = z + dz / 2;
        z += dz;
        dz *= r;
    }
    return h;
}

// The lookup on the ERF#3982 column (dz0 = 10 m, ratio 1.1): a
// height on a cell centre belongs to the interval above it, a height on a
// face (10 m, the default ERF query that used to abort) to the interval that
// contains it, the last centre to the last interval; below the first centre
// and above the last are refused (-1, n-1).
TEST(SurfaceLayer, ReferenceIntervalIsHalfOpen)
{
    const int n = 40;
    const std::vector<double> h = centres(10, 1.1, n);
    auto H = [&] (int k) { return static_cast<amrex::Real>(h[static_cast<std::size_t>(k)]); };
    for (int k = 0; k < n - 1; ++k) {
        EXPECT_EQ(steer::reference_interval(H, n, H(k)), k) << "centre " << k;
        const double face = h[static_cast<std::size_t>(k)] + 0.5 * 10 * std::pow(1.1, k);   // top face of cell k
        EXPECT_EQ(steer::reference_interval(H, n, static_cast<amrex::Real>(face)), k) << "face above centre " << k;
    }
    EXPECT_EQ(steer::reference_interval(H, n, H(n - 1)), n - 2);
    EXPECT_EQ(steer::reference_interval(H, n, amrex::Real(10)), 0);
    EXPECT_EQ(steer::reference_interval(H, n, amrex::Real(55.3)), 4);   // [53.7, 69.1)
    EXPECT_EQ(steer::reference_interval(H, n, amrex::Real(4.9)), -1);
    EXPECT_EQ(steer::reference_interval(H, n, H(n - 1) * amrex::Real(1.01)), n - 1);
}


// A flat mesh with geometric layers dz0 (10 m by default), ratio 1.1 (nz
// layers; the top lands where the layers end) over nx x nx x nz cells,
// periodic sides; boxes of max_grid x max_grid columns (0: one box).
PCase flat_column (int nz, int nx = 4, double dz0 = 10, int max_grid = 0)
{
    PCase c;
    c.in.mesh.n_cell = amrex::IntVect(nx, nx, nz);
    c.in.mesh.prob_hi = {400, 400, 1000};
    c.in.mesh.is_periodic = {1, 1, 0};
    c.in.mesh.max_grid_size = {max_grid > 0 ? max_grid : nx, max_grid > 0 ? max_grid : nx};
    c.in.mesh.dz0 = static_cast<amrex::Real>(dz0);
    c.in.mesh.stretch_ratio = amrex::Real(1.1);
    c.in.mesh.stretch_ratio_given = true;
    c.in.terrain.smoothing = 0;
    c.make([] (double, double) { return 0.0; });
    return c;
}

// The 120 m cosine hill of the transport tests, 16 x 12 x 8 cells.
PCase hill ()
{
    steer::ptest::Manufactured ms;
    ms.Lx = 1000;
    ms.Ly = 800;
    ms.H0 = 120;
    return steer::ptest::make_case(16, 12, 8, PoissonFace::periodic, PoissonFace::periodic, ms, 0, true);
}

void define_state (steer::State& q, const PCase& c)
{
    q.define(c.ba, c.dm);
    amrex::MultiFab::Copy(q.z_phys_nd, c.z, 0, 0, 1, c.z.nGrow());
}

// A surface-state field at column (0, 0).
double at00 (const amrex::MultiFab& mf)
{
    double v = 0;
    for (amrex::MFIter mfi(mf, false); mfi.isValid(); ++mfi) {
        if (mfi.validbox().contains(amrex::IntVect(0, 0, 0))) { v = mf[mfi](amrex::IntVect(0, 0, 0)); }
    }
    amrex::ParallelDescriptor::ReduceRealSum(v);
    return v;
}

const steer::BuoyancyOptions kBuoyancy{};

// u* from the log law at z_ref on the stretched column (dz0 = 10 m,
// ratio 1.1, 24 layers): the state carries u = (u*/kappa) ln((z + z0)/z0) at
// its cell-centre heights (u* = 0.45, z0 = 0.1 m, the wind along x + y), and
// the surface layer recovers u* to 2e-5 at the first centre (the default), on
// a face (10 m, the ERF#3982 case), between centres (55.3 m) and on a centre:
// the interpolation in ln(z + z0) is exact for this log law. Linear
// interpolation would miss by 3.5 % at 10 m and 0.05 % at 55.3 m.
TEST(SurfaceLayer, LogLawFrictionVelocityOnAStretchedColumn)
{
    PCase c = flat_column(24);
    steer::State q;
    define_state(q, c);
    const double us = 0.45, z0 = 0.1, kappa = 0.41;
    // Clamped at 0: ghost cells below the ground (z < 0) are not used.
    auto logu = [&] (double z) { return us / kappa * std::log((std::max(z, 0.0) + z0) / z0) / std::sqrt(2.0); };
    steer::trtest::fill_loc(q.u, Loc::xface, c, [&] (double, double, double z) { return logu(z); });
    steer::trtest::fill_loc(q.v, Loc::yface, c, [&] (double, double, double z) { return logu(z); });
    q.w.setVal(0.0);
    const std::vector<double> h = centres(10, 1.1, 24);
    for (double zr : {0.0, 10.0, 55.3, h[6]}) {
        SurfaceLayerOptions opt;
        opt.z0 = static_cast<amrex::Real>(z0);
        opt.zref = static_cast<amrex::Real>(zr);
        steer::SurfaceState s;
        steer::compute_surface_state(q, opt, kBuoyancy, c.mesh, c.geom, s);
        EXPECT_NEAR(at00(s.ustar), us, tol(2e-5, 1e-4) * us) << "zref " << zr;
    }
}

// The independent MOST solve: bisection to 1e-14 on u = kappa U / den(u), the
// same relation (z/L clamped to [-100, 100], den >= m, u >= 0.001 in L).
// qnse: QNSE's stable psi_m, -11.5 ln(1 + 0.2 zeta) (ERF's coefficients), written out here.
double most_ustar (double U, double d, double z0, double qs, double m, bool qnse = false)
{
    const similarity_funs sf;
    const double kappa = 0.41, gq = 9.81 / 300 * qs;
    auto f = [&] (double u) {
        const double uf = std::max(u, 0.001);
        const double zeta = std::max(std::min(-d * kappa * gq / (uf * uf * uf), 100.0), -100.0);
        const double psi = (qnse && zeta > 0) ? -11.5 * std::log(1 + 0.2 * zeta)
                                              : double(sf.calc_psi_m(static_cast<amrex::Real>(zeta)));
        return u - kappa * U / std::max(std::log((d + z0) / z0) - psi, m);
    };
    double a = 1e-4, b = 5.0;
    for (int it = 0; it < 200; ++it) {
        const double mid = 0.5 * (a + b);
        ((f(a) < 0) == (f(mid) < 0) ? a : b) = mid;
    }
    return 0.5 * (a + b);
}

// u* with a surface heat flux is solved to round-off: it matches the
// bisection to 1e-10 for an unstable and a stable flux at 8 m/s and for
// strong convection at low wind (q = 0.3 K m/s at 0.5 m/s, where the relation
// without the den >= 1 limit has only a negative root), and it is positive.
TEST(SurfaceLayer, MostFrictionVelocityWithAHeatFlux)
{
    PCase c = flat_column(24);
    steer::State q;
    define_state(q, c);
    q.v.setVal(0.0);
    q.w.setVal(0.0);
    const double z0 = 0.1;
    const double d = centres(10, 1.1, 24)[0];
    struct Case { double U, qs; };
    for (const Case cs : {Case{8.0, 0.1}, Case{8.0, -0.02}, Case{0.5, 0.3}}) {
        q.u.setVal(static_cast<amrex::Real>(cs.U));
        SurfaceLayerOptions opt;
        opt.z0 = static_cast<amrex::Real>(z0);
        opt.stability = SurfaceLayerOptions::Stability::heat_flux;
        opt.heat_flux = static_cast<amrex::Real>(cs.qs);
        steer::SurfaceState s;
        steer::compute_surface_state(q, opt, kBuoyancy, c.mesh, c.geom, s);
        const double want = most_ustar(cs.U, d, z0, cs.qs, 1.0);   // ln((d + z0)/z0) = 3.9: both floors are 1
        EXPECT_GT(at00(s.ustar), 0.0);
        EXPECT_NEAR(at00(s.ustar), want, tol(1e-10, 1e-4) * want) << "U " << cs.U << " q " << cs.qs;
        EXPECT_NEAR(at00(s.inv_L), -0.41 * 9.81 / 300 * cs.qs / std::pow(std::max(want, 0.001), 3),
                    tol(1e-9, 1e-3) * std::abs(at00(s.inv_L)));
    }
}

// bc.surface_stable_functions = qnse: the stable u* (2 m/s, q = -0.01 K m/s, zeta = 0.087 at
// the 5 m first centre) matches the bisection with QNSE's psi_m to 1e-10 (its only root, 0.198 m/s) and lies 8 %
// above Businger-Dyer's (0.183 m/s, the upper of its three roots); the unstable u* is unchanged.
TEST(SurfaceLayer, QnseFrictionVelocity)
{
    PCase c = flat_column(24);
    steer::State q;
    define_state(q, c);
    q.v.setVal(0.0);
    q.w.setVal(0.0);
    const double z0 = 0.1;
    const double d = centres(10, 1.1, 24)[0];
    struct Case { double U, qs; };
    for (const Case cs : {Case{2.0, -0.01}, Case{8.0, 0.1}}) {
        q.u.setVal(static_cast<amrex::Real>(cs.U));
        SurfaceLayerOptions opt;
        opt.z0 = static_cast<amrex::Real>(z0);
        opt.stability = SurfaceLayerOptions::Stability::heat_flux;
        opt.heat_flux = static_cast<amrex::Real>(cs.qs);
        steer::SurfaceState bd, qn;
        steer::compute_surface_state(q, opt, kBuoyancy, c.mesh, c.geom, bd);
        opt.stable_functions = SurfaceLayerOptions::StableFunctions::qnse;
        steer::compute_surface_state(q, opt, kBuoyancy, c.mesh, c.geom, qn);
        const double want = most_ustar(cs.U, d, z0, cs.qs, 1.0, true);
        EXPECT_NEAR(at00(qn.ustar), want, tol(1e-10, 1e-4) * want) << "U " << cs.U << " q " << cs.qs;
        if (cs.qs < 0) {
            EXPECT_GT(at00(qn.inv_L) * d, 0.08);
            EXPECT_GT(at00(qn.ustar), 1.05 * at00(bd.ustar)) << at00(bd.ustar);
        } else {
            EXPECT_EQ(at00(qn.ustar), at00(bd.ustar));
        }
    }
}

// Every root of the MOST relation on [1e-6, 100] m/s: a scan of 4000 points evenly spaced in ln u, each sign
// change bisected to 1e-15 (the relation of most_ustar, which assumes one root on [1e-4, 5]).
std::vector<double> most_roots (double U, double d, double z0, double qs, double m, bool qnse)
{
    const similarity_funs sf;
    const double kappa = 0.41, gq = 9.81 / 300 * qs;
    auto f = [&] (double u) {
        const double uf = std::max(u, 0.001);
        const double zeta = std::max(std::min(-d * kappa * gq / (uf * uf * uf), 100.0), -100.0);
        const double psi = (qnse && zeta > 0) ? -11.5 * std::log(1 + 0.2 * zeta)
                                              : double(sf.calc_psi_m(static_cast<amrex::Real>(zeta)));
        return u - kappa * U / std::max(std::log((d + z0) / z0) - psi, m);
    };
    std::vector<double> roots;
    const int n = 4000;
    double a = 1e-6, fa = f(a);
    for (int i = 1; i <= n; ++i) {
        double b = 1e-6 * std::pow(1e8, double(i) / n), fb = f(b);
        if ((fa < 0) != (fb < 0)) {
            double lo = a, hi = b;
            while (hi - lo > 1e-15 * hi) {
                const double mid = 0.5 * (lo + hi);
                ((f(lo) < 0) == (f(mid) < 0) ? lo : hi) = mid;
            }
            roots.push_back(0.5 * (lo + hi));
        }
        a = b;
        fa = fb;
    }
    return roots;
}

// A stable flux at low wind where the relation has a positive local minimum between the neutral first guess
// and its only root: q = -0.01 K m/s at 1 m/s over z0 = 2 mm (Businger-Dyer, root 8.1e-4 m/s, at the clamp
// z/L = 100) and at 0.9 m/s over z0 = 0.2 mm (QNSE, root 8.6e-3 m/s), first centre 0.5 m. Newton's slope is
// not positive on the way down; the solve's earlier step there (u - F/2) shrank with F near the minimum and
// did not reach the root in 50 passes, so compute_surface_state aborted. The bisection step on the kept
// bracket reaches the root, which matches the independent scan to 1e-10 (single precision: 1e-4).
TEST(SurfaceLayer, StableFrictionVelocityPastALocalMinimum)
{
    PCase c = flat_column(24, 4, 1.0);
    steer::State q;
    define_state(q, c);
    q.v.setVal(0.0);
    q.w.setVal(0.0);
    const double d = 0.5;
    struct Case { double U, z0, qs; bool qnse; };
    for (const Case cs : {Case{1.0, 0.002, -0.01, false}, Case{0.9, 0.0002, -0.01, true}}) {
        q.u.setVal(static_cast<amrex::Real>(cs.U));
        SurfaceLayerOptions opt;
        opt.z0 = static_cast<amrex::Real>(cs.z0);
        opt.stability = SurfaceLayerOptions::Stability::heat_flux;
        opt.heat_flux = static_cast<amrex::Real>(cs.qs);
        if (cs.qnse) { opt.stable_functions = SurfaceLayerOptions::StableFunctions::qnse; }
        steer::SurfaceState s;
        steer::compute_surface_state(q, opt, kBuoyancy, c.mesh, c.geom, s);
        const std::vector<double> r = most_roots(cs.U, d, cs.z0, cs.qs, 1.0, cs.qnse);   // ln((d + z0)/z0) > 1
        ASSERT_EQ(r.size(), 1u) << "U " << cs.U;
        EXPECT_LT(r[0], 0.01);
        EXPECT_NEAR(at00(s.ustar), r[0], tol(1e-10, 1e-4) * r[0]) << "U " << cs.U << " qnse " << cs.qnse;
    }
}

// A sweep of the stable side: 16 wind speeds from 0.1 to 10.7 m/s (one per row of columns, u along x varying in
// y), q from -0.15 to -0.01 K m/s, z0 from 0.1 mm to 1 m, first centres 0.5 and 5 m, both stable function sets,
// both denominator floors: 81 920 columns, in 320 calls of 256 columns. Every column's u* is a root of the relation: within 1e-10 of one of the
// independent scan's roots (single precision: 2e-3, at near-double roots the relation's round-off moves a float root
// by more than its epsilon). Where the relation has several roots, any of them passes: the test checks that the
// solve converges to a root, not which one (StableFrictionVelocityPastALocalMinimum checks unique roots). On main, 6 of the 5 120 combinations abort the run (the step u - F/2 where the
// slope is not positive); without the stop on a round-off two-cycle, at least one QNSE column does not converge.
TEST(SurfaceLayer, StableFrictionVelocitySweep)
{
    const int nx = 16;
    double Us[nx];
    for (int j = 0; j < nx; ++j) { Us[j] = 0.1 * std::pow(107.0, double(j) / (nx - 1)); }
    amrex::Long checked = 0, wrong = 0;   // amrex::Long: ReduceLongSum's type (plain long fails MSVC and CUDA)
    for (const double dz0 : {1.0, 10.0}) {
        PCase c = flat_column(24, nx, dz0, nx / 2);   // four boxes: every rank of 1, 2 or 4 holds columns
        steer::State q;
        define_state(q, c);
        const double dy = 400.0 / nx;
        steer::trtest::fill_loc(q.u, Loc::xface, c, [&] (double, double y, double) {
            const int j = ((static_cast<int>(std::floor(y / dy)) % nx) + nx) % nx;
            return Us[j];
        });
        q.v.setVal(0.0);
        q.w.setVal(0.0);
        const double d = 0.5 * dz0;
        for (const bool qnse : {false, true}) {
            for (const bool one : {false, true}) {
                for (int iq = 0; iq < 8; ++iq) {
                    const double qs = -0.15 + 0.02 * iq;
                    for (const double z0 : {1e-4, 1e-3, 1e-2, 0.1, 1.0}) {
                        SurfaceLayerOptions opt;
                        opt.z0 = static_cast<amrex::Real>(z0);
                        opt.stability = SurfaceLayerOptions::Stability::heat_flux;
                        opt.heat_flux = static_cast<amrex::Real>(qs);
                        if (qnse) { opt.stable_functions = SurfaceLayerOptions::StableFunctions::qnse; }
                        if (one) { opt.denominator_floor = SurfaceLayerOptions::DenominatorFloor::one; }
                        steer::SurfaceState s;
                        steer::compute_surface_state(q, opt, kBuoyancy, c.mesh, c.geom, s);
                        const double m = one ? 1.0 : std::min(std::log((d + z0) / z0), 1.0);
                        std::vector<std::vector<double>> roots(nx);
                        for (int j = 0; j < nx; ++j) { roots[j] = most_roots(Us[j], d, z0, qs, m, qnse); }
                        for (amrex::MFIter mfi(s.ustar, false); mfi.isValid(); ++mfi) {
                            const amrex::Box vb = mfi.validbox();
                            amrex::FArrayBox h(vb, 1, amrex::The_Pinned_Arena());
                            h.copy<amrex::RunOn::Device>(s.ustar[mfi], vb);
                            amrex::Gpu::streamSynchronize();
                            amrex::LoopOnCpu(vb, [&] (int i, int j, int k) {
                                const double u = h(amrex::IntVect(i, j, k));
                                double e = 1;
                                for (const double r : roots[j]) { e = std::min(e, std::abs(u - r) / r); }
                                ++checked;
                                if (!(e <= tol(1e-10, 2e-3))) {
                                    ++wrong;
                                    if (wrong <= 5) {
                                        ADD_FAILURE() << "U " << Us[j] << " d " << d << " z0 " << z0 << " q " << qs
                                                      << " qnse " << qnse << " one " << one << ": u* " << u
                                                      << ", nearest root off by " << e;
                                    }
                                }
                            });
                        }
                    }
                }
            }
        }
    }
    amrex::ParallelDescriptor::ReduceLongSum(checked);
    amrex::ParallelDescriptor::ReduceLongSum(wrong);
    EXPECT_EQ(checked, amrex::Long(2 * 2 * 2 * 8 * 5 * nx * nx));
    EXPECT_EQ(wrong, amrex::Long(0));
}

// A rough wall below (e - 1) z0: z0 = 0.5 m over a 1 m first layer (first
// centre 0.5 m, ln((d + z0)/z0) = ln 2 = 0.69), the log-law state of
// SurfaceLayer.LogLawFrictionVelocityOnAStretchedColumn with u* = 0.45.
// bc.surface_denominator_floor = log_law (the default) recovers u* to 2e-5 at
// the first centre and at 0.8 m, between the first two centres
// (ln 2.6 = 0.96 < 1): the neutral wall law is the inflow profile's log law at
// every height. With one, u* = kappa U / 1 = 0.45 ln 2 at the first centre
// (the earlier form, 31 % low). With a heat flux at the first centre, both
// floors match the bisection with their m (min(ln 2, 1) and 1) to 1e-10, for
// the unstable, stable and low-wind convective cases.
TEST(SurfaceLayer, RoughWallFollowsTheLogLaw)
{
    PCase c = flat_column(24, 4, 1.0);
    steer::State q;
    define_state(q, c);
    const double us = 0.45, z0 = 0.5, kappa = 0.41;
    auto logu = [&] (double z) { return us / kappa * std::log((std::max(z, 0.0) + z0) / z0) / std::sqrt(2.0); };
    steer::trtest::fill_loc(q.u, Loc::xface, c, [&] (double, double, double z) { return logu(z); });
    steer::trtest::fill_loc(q.v, Loc::yface, c, [&] (double, double, double z) { return logu(z); });
    q.w.setVal(0.0);
    const double d = centres(1, 1.1, 24)[0];
    const double lz = std::log((d + z0) / z0);
    ASSERT_LT(lz, 1.0);
    using Floor = SurfaceLayerOptions::DenominatorFloor;
    for (double zr : {0.0, 0.8}) {
        SurfaceLayerOptions opt;
        opt.z0 = static_cast<amrex::Real>(z0);
        opt.zref = static_cast<amrex::Real>(zr);
        steer::SurfaceState s;
        steer::compute_surface_state(q, opt, kBuoyancy, c.mesh, c.geom, s);
        EXPECT_NEAR(at00(s.ustar), us, tol(2e-5, 1e-4) * us) << "log_law, zref " << zr;
    }
    {
        SurfaceLayerOptions opt;
        opt.z0 = static_cast<amrex::Real>(z0);
        opt.denominator_floor = Floor::one;
        steer::SurfaceState s;
        steer::compute_surface_state(q, opt, kBuoyancy, c.mesh, c.geom, s);
        EXPECT_NEAR(at00(s.ustar), us * lz, tol(2e-5, 1e-4) * us) << "one";
    }
    struct Case { double U, qs; };
    for (const Floor fl : {Floor::log_law, Floor::one}) {
        for (const Case cs : {Case{8.0, 0.1}, Case{8.0, -0.02}, Case{0.5, 0.3}}) {
            q.u.setVal(static_cast<amrex::Real>(cs.U));
            q.v.setVal(0.0);
            SurfaceLayerOptions opt;
            opt.z0 = static_cast<amrex::Real>(z0);
            opt.stability = SurfaceLayerOptions::Stability::heat_flux;
            opt.heat_flux = static_cast<amrex::Real>(cs.qs);
            opt.denominator_floor = fl;
            steer::SurfaceState s;
            steer::compute_surface_state(q, opt, kBuoyancy, c.mesh, c.geom, s);
            const double want = most_ustar(cs.U, d, z0, cs.qs, fl == Floor::one ? 1.0 : std::min(lz, 1.0));
            EXPECT_GT(at00(s.ustar), 0.0);
            EXPECT_NEAR(at00(s.ustar), want, tol(1e-10, 1e-4) * want)
                << (fl == Floor::one ? "one" : "log_law") << ", U " << cs.U << " q " << cs.qs;
        }
    }
}

// An unknown bc.surface_denominator_floor stops the run, naming the key.
TEST(SurfaceLayer, DenominatorFloorKeyIsChecked)
{
    amrex::ParmParse pp("bc");
    pp.add("surface_denominator_floor", std::string("two"));
    std::string what;
    try {
        (void) steer::read_surface_layer_options();
    } catch (const std::runtime_error& e) {
        what = e.what();
    }
    while (pp.remove("surface_denominator_floor") > 0) {}
    EXPECT_NE(what.find("bc.surface_denominator_floor = two"), std::string::npos) << what;
}

// bc.surface_stable_functions and the QNSE coefficients are read, and checked naming the key.
TEST(SurfaceLayer, StableFunctionsKeysAreRead)
{
    amrex::ParmParse pp("bc");
    auto message = [] () {
        try { (void) steer::read_surface_layer_options(); } catch (const std::runtime_error& e) { return std::string(e.what()); }
        return std::string();
    };
    pp.add("surface_stable_functions", std::string("louis"));
    EXPECT_NE(message().find("bc.surface_stable_functions = louis"), std::string::npos);
    while (pp.remove("surface_stable_functions") > 0) {}
    pp.add("surface_qnse_bh", amrex::Real(0.3));
    EXPECT_NE(message().find("bc.surface_qnse_bh is set"), std::string::npos);
    pp.add("surface_stable_functions", std::string("qnse"));
    pp.add("surface_qnse_ah", amrex::Real(4));
    const SurfaceLayerOptions o = steer::read_surface_layer_options();
    EXPECT_EQ(o.stable_functions, SurfaceLayerOptions::StableFunctions::qnse);
    EXPECT_EQ(o.stable_coefficients().ah, amrex::Real(4));
    EXPECT_EQ(o.stable_coefficients().bh, amrex::Real(0.3));
    EXPECT_EQ(o.stable_coefficients().am, amrex::Real(2.5));
    for (const char* k : {"surface_stable_functions", "surface_qnse_ah", "surface_qnse_bh"}) { while (pp.remove(k) > 0) {} }
}

// The wall k: u*^2 / Cmu0^2 exactly for neutral; Axell's
// (u*^3 + kappa B d0)^(2/3) / Cmu0^2 with a heat flux (B = 0 for a stable
// flux). The wall eddy viscosity kappa u* (d + z0) equals Cmu0 sqrt(k_w) kappa
// (d + z0) for neutral.
TEST(SurfaceLayer, WallKAndWallViscosity)
{
    PCase c = flat_column(24);
    steer::State q;
    define_state(q, c);
    q.u.setVal(6.0);
    q.v.setVal(2.0);
    q.w.setVal(0.0);
    for (double qs : {0.0, -0.02, 0.15}) {
        SurfaceLayerOptions opt;
        if (qs != 0) {
            opt.stability = SurfaceLayerOptions::Stability::heat_flux;
            opt.heat_flux = static_cast<amrex::Real>(qs);
        }
        steer::SurfaceState s;
        steer::compute_surface_state(q, opt, kBuoyancy, c.mesh, c.geom, s);
        for (amrex::MFIter mfi(s.ustar, false); mfi.isValid(); ++mfi) {
            const auto us = s.ustar.const_array(mfi);
            const auto kw = s.kwall.const_array(mfi);
            const auto d0 = s.d0.const_array(mfi);
            amrex::LoopOnCpu(mfi.validbox(), [&] (int i, int j, int) {
                const amrex::Real u = us(i, j, 0);
                const amrex::Real inv = amrex::Real(1) / (opt.Cmu0 * opt.Cmu0);
                if (qs == 0) {
                    EXPECT_EQ(kw(i, j, 0), u * u * inv);
                    const double nut = steer::wall_eddy_viscosity(opt.kappa, u, d0(i, j, 0), opt.z0);
                    EXPECT_NEAR(nut, opt.Cmu0 * std::sqrt(kw(i, j, 0)) * opt.kappa * (d0(i, j, 0) + opt.z0),
                                tol(1e-14, 1e-6) * nut);
                } else {
                    const double B = std::max(qs, 0.0) * 9.81 / 300;
                    const double want = std::pow(double(u) * u * u + 0.41 * B * d0(i, j, 0), 2.0 / 3.0) * inv;
                    EXPECT_NEAR(kw(i, j, 0), want, tol(1e-14, 1e-6) * want) << "heat flux " << qs;
                }
            });
        }
    }
}

// The manufactured flow of the transport tests on the hill, theta and k varying.
void hill_state (steer::State& q, const PCase& c)
{
    define_state(q, c);
    const auto fl = steer::trtest::make_flow(c, 120);
    const amrex::Array<amrex::MultiFab*, 3> vel{&q.u, &q.v, &q.w};
    for (int d = 0; d < 3; ++d) {
        steer::trtest::fill_loc(*vel[d], steer::velocity_loc(d), c,
                                    [&] (double x, double y, double z) { return fl.vel(d, x, y, z); });
    }
    steer::trtest::fill_loc(q.theta, Loc::cell, c, [&] (double x, double y, double z) { return 300 + fl.q(x, y, z); });
    steer::trtest::fill_loc(q.tke, Loc::cell, c, [&] (double x, double y, double z) { return 0.3 + 0.1 * fl.q(x, y, z); });
    q.p.setVal(0.0);
}

// Over the hill, each column's geometry and wall stress: d0 is the first
// centre's height above the mean of its four ground nodes over |A|; the stress
// lies along the ground (no component across it) with magnitude u*^2 |A|
// where the wind is above the 0.1 m/s floor; drag = u*^2 |A| / U.
TEST(SurfaceLayer, ColumnsOverTheHill)
{
    PCase c = hill();
    steer::State q;
    hill_state(q, c);
    SurfaceLayerOptions opt;
    steer::SurfaceState s;
    steer::compute_surface_state(q, opt, kBuoyancy, c.mesh, c.geom, s);
    const auto dxinv = c.geom.InvCellSizeArray();
    for (amrex::MFIter mfi(s.tau, false); mfi.isValid(); ++mfi) {
        const auto ta = s.tau.const_array(mfi);
        const auto ar = s.area.const_array(mfi);
        const auto us = s.ustar.const_array(mfi);
        const auto sp = s.speed.const_array(mfi);
        const auto d0 = s.d0.const_array(mfi);
        const auto dg = s.drag.const_array(mfi);
        const auto z = c.z.const_array(mfi);
        amrex::LoopOnCpu(mfi.validbox(), [&] (int i, int j, int) {
            const double zx = 0.5 * (z(i + 1, j, 0) + z(i + 1, j + 1, 0) - z(i, j, 0) - z(i, j + 1, 0)) * dxinv[0];
            const double zy = 0.5 * (z(i, j + 1, 0) + z(i + 1, j + 1, 0) - z(i, j, 0) - z(i + 1, j, 0)) * dxinv[1];
            const double area = std::sqrt(1 + zx * zx + zy * zy);
            double ground = 0, centre = 0;
            for (int a = 0; a < 2; ++a) {
                for (int b = 0; b < 2; ++b) {
                    ground += 0.25 * z(i + a, j + b, 0);
                    centre += 0.125 * (z(i + a, j + b, 0) + z(i + a, j + b, 1));
                }
            }
            EXPECT_NEAR(ar(i, j, 0), area, tol(1e-14, 1e-6));
            const double d = (centre - ground) / area;
            EXPECT_NEAR(d0(i, j, 0), d, tol(1e-12, 1e-4));
            // Neutral u* at the first centre, from the normal distance.
            const double want = 0.41 * double(sp(i, j, 0)) / std::log((d + 0.1) / 0.1);
            EXPECT_NEAR(us(i, j, 0), want, tol(1e-13, 1e-5) * want);
            const double t[3] = {ta(i, j, 0, 0), ta(i, j, 0, 1), ta(i, j, 0, 2)};
            const double mag = std::sqrt(t[0] * t[0] + t[1] * t[1] + t[2] * t[2]);
            EXPECT_NEAR(-zx * t[0] - zy * t[1] + t[2], 0.0, tol(1e-14, 1e-6) * mag);
            const double u2a = double(us(i, j, 0)) * us(i, j, 0) * area;
            EXPECT_NEAR(dg(i, j, 0), u2a / sp(i, j, 0), tol(1e-14, 1e-6) * dg(i, j, 0));
            if (sp(i, j, 0) > 0.11) { EXPECT_NEAR(mag, u2a, tol(1e-13, 1e-5) * u2a); }
        });
    }
}

// The wall model in the residual, on the hill with a heat flux. Against the
// residual without it: R_u, R_v and R_theta change only in the first cells,
// by (G_wall - G_interior) / (J dzeta) of their ground faces (the wall stress
// of the two columns at an edge, the flux -q |A|); R_k's first cells become
// a (k - k_w) (Dirichlet) or gain it (source), a = max(u*, 0.01) / d0.
TEST(SurfaceLayer, WallModelInTheResidual)
{
    PCase c = hill();
    steer::State q;
    hill_state(q, c);
    SurfaceLayerOptions opt;
    opt.stability = SurfaceLayerOptions::Stability::heat_flux;
    opt.heat_flux = amrex::Real(0.05);
    amrex::MultiFab nu(c.ba, c.dm, 1, 1), gk(c.ba, c.dm, 1, 1);
    nu.setVal(2.0);
    gk.setVal(1.0);
    steer::ResidualInputs in;
    in.nu = &nu;
    in.gamma_theta = &nu;
    in.gamma_tke = &gk;
    in.theta_ref.z = {0};
    in.theta_ref.theta = {300};
    steer::SurfaceState s;
    steer::compute_surface_state(q, opt, in.buoyancy, c.mesh, c.geom, s);
    // The interior fluxes and the wall fluxes on the ground faces.
    amrex::Array<amrex::Array<amrex::MultiFab, 3>, 3> Gm;
    amrex::Array<amrex::MultiFab, 3> Gt, Gk;
    steer::momentum_diffusive_fluxes({&q.u, &q.v, &q.w}, nu, c.z, c.mesh, c.geom, Gm);
    steer::scalar_diffusive_fluxes(q.theta, nu, c.z, c.mesh, c.geom, Gt);
    steer::scalar_diffusive_fluxes(q.tke, gk, c.z, c.mesh, c.geom, Gk);
    const amrex::Real dzinv = c.geom.InvCellSize(2);

    for (auto mode : {SurfaceLayerOptions::WallK::dirichlet, SurfaceLayerOptions::WallK::source}) {
        opt.wall_k = mode;
        steer::ResidualFields R, R0;
        in.surface = &opt;
        steer::residual(q, in, c.mesh, c.geom, R);
        in.surface = nullptr;
        steer::residual(q, in, c.mesh, c.geom, R0);
        // field, location, interior flux, wall flux
        // The wall fluxes, written out independently of set_ground_fluxes.
        struct F { const amrex::MultiFab* r; const amrex::MultiFab* r0; int t; const amrex::MultiFab* gi; };
        const F checks[3] = {{&R.u, &R0.u, 1, &Gm[0][2]}, {&R.v, &R0.v, 2, &Gm[1][2]}, {&R.theta, &R0.theta, 0, &Gt[2]}};
        for (const F& f : checks) {
            double worst = 0, scale = 0, rscale = 0;
            for (amrex::MFIter mfi(*f.r, false); mfi.isValid(); ++mfi) {
                const auto r = f.r->const_array(mfi);
                const auto r0 = f.r0->const_array(mfi);
                const auto gi = f.gi->const_array(mfi);
                const auto ta = s.tau.const_array(mfi);
                const auto ar = s.area.const_array(mfi);
                const auto J = c.mesh.detJ.const_array(mfi);
                amrex::LoopOnCpu(mfi.validbox(), [&] (int i, int j, int k) {
                    double expect = 0;
                    if (k == 0) {
                        double Jt = J(i, j, 0), gw = -0.05 * double(ar(i, j, 0));
                        if (f.t == 1) {
                            Jt = 0.5 * (J(i - 1, j, 0) + J(i, j, 0));
                            gw = 0.5 * (double(ta(i - 1, j, 0, 0)) + ta(i, j, 0, 0));
                        }
                        if (f.t == 2) {
                            Jt = 0.5 * (J(i, j - 1, 0) + J(i, j, 0));
                            gw = 0.5 * (double(ta(i, j - 1, 0, 1)) + ta(i, j, 0, 1));
                        }
                        expect = (gw - gi(i, j, 0)) * dzinv / Jt;
                        rscale = std::max(rscale, std::abs(double(r0(i, j, 0))));
                    }
                    worst = std::max(worst, std::abs(double(r(i, j, k)) - r0(i, j, k) - expect));
                    scale = std::max(scale, std::abs(expect));
                });
            }
            amrex::ParallelDescriptor::ReduceRealMax(worst);
            amrex::ParallelDescriptor::ReduceRealMax(scale);
            amrex::ParallelDescriptor::ReduceRealMax(rscale);
            EXPECT_GT(scale, 0.0) << "location " << f.t;
            // Round-off relative to the residual itself (single precision).
            EXPECT_LE(worst, tol(1e-12, 1e-5) * std::max(scale, rscale)) << "location " << f.t;
        }
        double worst = 0, scale = 0;
        for (amrex::MFIter mfi(R.tke, false); mfi.isValid(); ++mfi) {
            const auto r = R.tke.const_array(mfi);
            const auto r0 = R0.tke.const_array(mfi);
            const auto us = s.ustar.const_array(mfi);
            const auto d0 = s.d0.const_array(mfi);
            const auto kw = s.kwall.const_array(mfi);
            const auto kk = q.tke.const_array(mfi);
            const auto gki = Gk[2].const_array(mfi);
            const auto J = c.mesh.detJ.const_array(mfi);
            amrex::LoopOnCpu(mfi.validbox(), [&] (int i, int j, int k) {
                double expect = r0(i, j, k);
                if (k == 0) {
                    const double row = std::max(double(us(i, j, 0)), 0.01) / d0(i, j, 0) * (double(kk(i, j, 0)) - kw(i, j, 0));
                    // Source: the row plus the ground flux going from the interior value to none.
                    const double flux = (0.0 - gki(i, j, 0)) * dzinv / J(i, j, 0);
                    expect = (mode == SurfaceLayerOptions::WallK::dirichlet) ? row : r0(i, j, 0) + row + flux;
                    scale = std::max(scale, std::abs(flux));
                    scale = std::max(scale, std::abs(row));
                }
                scale = std::max(scale, std::abs(double(r0(i, j, k))));
                worst = std::max(worst, std::abs(double(r(i, j, k)) - expect));
            });
        }
        amrex::ParallelDescriptor::ReduceRealMax(worst);
        amrex::ParallelDescriptor::ReduceRealMax(scale);
        EXPECT_GT(scale, 0.0);
        EXPECT_LE(worst, tol(1e-12, 1e-4) * scale) << "wall k";
    }
}

// line_jacobian with the wall model (vertical lines): in the first cells the
// ground neighbour leaves the row (lower 0, its weight off the diagonal); u and
// v add the wall stress's Picard coefficient drag dzeta^-1 / J; k's rows are
// (0, a, 0) for Dirichlet and gain a for the source.
TEST(SurfaceLayer, WallRowsOfTheLineJacobian)
{
    PCase c = hill();
    steer::State q;
    hill_state(q, c);
    SurfaceLayerOptions opt;
    amrex::MultiFab nu(c.ba, c.dm, 1, 1);
    nu.setVal(2.0);
    steer::ResidualInputs in;
    in.nu = &nu;
    in.gamma_theta = &nu;
    in.gamma_tke = &nu;
    in.theta_ref.z = {0};
    in.theta_ref.theta = {300};
    steer::SurfaceState s;
    steer::compute_surface_state(q, opt, in.buoyancy, c.mesh, c.geom, s);
    const amrex::Real dzinv = c.geom.InvCellSize(2);
    using E = steer::Equation;
    for (auto mode : {SurfaceLayerOptions::WallK::dirichlet, SurfaceLayerOptions::WallK::source}) {
        opt.wall_k = mode;
        for (E eq : {E::u, E::v, E::theta, E::tke}) {
            amrex::MultiFab tri, tri0;
            in.surface = &opt;
            steer::line_jacobian(q, in, eq, 2, c.mesh, c.geom, tri);
            in.surface = nullptr;
            steer::line_jacobian(q, in, eq, 2, c.mesh, c.geom, tri0);
            double worst = 0, scale = 0;
            for (amrex::MFIter mfi(tri, false); mfi.isValid(); ++mfi) {
                const auto t = tri.const_array(mfi);
                const auto t0 = tri0.const_array(mfi);
                const auto dg = s.drag.const_array(mfi);
                const auto us = s.ustar.const_array(mfi);
                const auto d0 = s.d0.const_array(mfi);
                const auto J = c.mesh.detJ.const_array(mfi);
                amrex::Box b = mfi.validbox();
                b.setBig(2, 0);
                amrex::LoopOnCpu(b, [&] (int i, int j, int) {
                    double diag = double(t0(i, j, 0, 1)) + t0(i, j, 0, 0);   // lower0 = -a_ZM
                    double lower = 0, upper = t0(i, j, 0, 2);
                    if (eq == E::u) { diag += 0.5 * (double(dg(i - 1, j, 0)) + dg(i, j, 0)) * dzinv / (0.5 * (J(i - 1, j, 0) + J(i, j, 0))); }
                    if (eq == E::v) { diag += 0.5 * (double(dg(i, j - 1, 0)) + dg(i, j, 0)) * dzinv / (0.5 * (J(i, j - 1, 0) + J(i, j, 0))); }
                    if (eq == E::tke) {
                        const double a = std::max(double(us(i, j, 0)), 0.01) / d0(i, j, 0);
                        if (mode == SurfaceLayerOptions::WallK::dirichlet) {
                            diag = a;
                            upper = 0;
                        } else {
                            diag += a;
                        }
                    }
                    const double e[3] = {lower, diag, upper};
                    for (int n = 0; n < 3; ++n) {
                        worst = std::max(worst, std::abs(double(t(i, j, 0, n)) - e[n]));
                        scale = std::max(scale, std::abs(e[n]));
                    }
                });
            }
            amrex::ParallelDescriptor::ReduceRealMax(worst);
            amrex::ParallelDescriptor::ReduceRealMax(scale);
            EXPECT_LE(worst, tol(1e-12, 1e-5) * scale) << "equation " << static_cast<int>(eq) << " mode " << static_cast<int>(mode);
        }
    }
}

// At low wind over a smooth surface (u = 0.01 m/s, so U = 0.1 m/s; z0 = 1 mm,
// u* = 0.0048 m/s) the wall-k
// row uses u* >= 0.01 m/s: a = 0.01 / d0, so the row does not become
// singular.
TEST(SurfaceLayer, WallKRowAtLowWind)
{
    PCase c = flat_column(24);
    steer::State q;
    define_state(q, c);
    q.u.setVal(0.01);
    q.v.setVal(0.0);
    q.w.setVal(0.0);
    q.tke.setVal(0.2);
    SurfaceLayerOptions opt;
    opt.z0 = amrex::Real(0.001);
    steer::SurfaceState s;
    steer::compute_surface_state(q, opt, kBuoyancy, c.mesh, c.geom, s);
    EXPECT_LT(at00(s.ustar), 0.01);
    amrex::MultiFab R(c.ba, c.dm, 1, 0);
    R.setVal(0.0);
    steer::apply_wall_k(s, opt, q.tke, R);
    double r00 = 0;
    for (amrex::MFIter mfi(R, false); mfi.isValid(); ++mfi) {
        if (mfi.validbox().contains(amrex::IntVect(0, 0, 0))) { r00 = R[mfi](amrex::IntVect(0, 0, 0)); }
    }
    amrex::ParallelDescriptor::ReduceRealSum(r00);
    const double want = 0.01 / at00(s.d0) * (0.2 - at00(s.kwall));
    EXPECT_NEAR(r00, want, tol(1e-14, 1e-6) * std::abs(want));
}

// A hybrid mesh's columns whose lower face lies inside the terrain (SurfaceLayerOptions::immersed_columns), on
// the hill with every third column masked, ghost columns included: there tau and drag are 0 and the wall-k rows
// of R_k and of the implicit coefficients are left as they were; in the other columns everything equals the
// run without the mask.
TEST(SurfaceLayer, ImmersedColumnsOfAHybridMesh)
{
    PCase c = hill();
    steer::State q;
    hill_state(q, c);
    SurfaceLayerOptions opt;
    steer::SurfaceState s0, s1;
    steer::compute_surface_state(q, opt, kBuoyancy, c.mesh, c.geom, s0);
    amrex::MultiFab mask(s0.ustar.boxArray(), s0.ustar.DistributionMap(), 1, s0.ustar.nGrowVect());
    for (amrex::MFIter mfi(mask, false); mfi.isValid(); ++mfi) {
        const auto m = mask.array(mfi);
        amrex::LoopOnCpu(mfi.fabbox(), [&] (int i, int j, int k) { m(i, j, k) = ((i + 2 * j + 99) % 3 == 0) ? 1 : 0; });
    }
    opt.immersed_columns = &mask;
    steer::compute_surface_state(q, opt, kBuoyancy, c.mesh, c.geom, s1);
    amrex::MultiFab R0(c.ba, c.dm, 1, 0), R1(c.ba, c.dm, 1, 0);
    R0.setVal(7.0);
    R1.setVal(7.0);
    amrex::MultiFab A0(c.ba, c.dm, steer::n_implicit_coefs, 0), A1(c.ba, c.dm, steer::n_implicit_coefs, 0);
    A0.setVal(3.0);
    A1.setVal(3.0);
    SurfaceLayerOptions plain;
    steer::apply_wall_k(s0, plain, q.tke, R0);
    steer::apply_wall_k_to_implicit(s0, plain, A0);
    steer::apply_wall_k(s1, opt, q.tke, R1);
    steer::apply_wall_k_to_implicit(s1, opt, A1);
    amrex::Long masked = 0, open = 0, bad = 0;
    for (amrex::MFIter mfi(s1.tau, false); mfi.isValid(); ++mfi) {
        const auto m = mask.const_array(mfi);
        const auto t0 = s0.tau.const_array(mfi);
        const auto t1 = s1.tau.const_array(mfi);
        const auto g0 = s0.drag.const_array(mfi);
        const auto g1 = s1.drag.const_array(mfi);
        amrex::LoopOnCpu(amrex::grow(mfi.validbox(), amrex::IntVect(1, 1, 0)), [&] (int i, int j, int k) {
            const bool in = m(i, j, k) > 0;
            for (int n = 0; n < 3; ++n) { bad += (t1(i, j, k, n) != (in ? amrex::Real(0) : t0(i, j, k, n))) ? 1 : 0; }
            bad += (g1(i, j, k) != (in ? amrex::Real(0) : g0(i, j, k))) ? 1 : 0;
            // The unmasked run's stress is not 0 anywhere on the hill (the masked columns are tested).
            bad += (in && g0(i, j, k) == 0) ? 1 : 0;
        });
        const auto r0 = R0.const_array(mfi);
        const auto r1 = R1.const_array(mfi);
        const auto a0 = A0.const_array(mfi);
        const auto a1 = A1.const_array(mfi);
        amrex::Box b = mfi.validbox();
        b.setBig(2, b.smallEnd(2));
        amrex::LoopOnCpu(b, [&] (int i, int j, int k) {
            const bool in = m(i, j, 0) > 0;
            (in ? masked : open) += 1;
            bad += (r1(i, j, k) != (in ? amrex::Real(7) : r0(i, j, k))) ? 1 : 0;
            bad += (!in && r0(i, j, k) == amrex::Real(7)) ? 1 : 0;
            for (int n = 0; n < steer::n_implicit_coefs; ++n) {
                bad += (a1(i, j, k, n) != (in ? amrex::Real(3) : a0(i, j, k, n))) ? 1 : 0;
            }
        });
    }
    amrex::ParallelDescriptor::ReduceLongSum(masked);
    amrex::ParallelDescriptor::ReduceLongSum(open);
    amrex::ParallelDescriptor::ReduceLongSum(bad);
    EXPECT_GT(masked, 0);
    EXPECT_GT(open, 0);
    EXPECT_EQ(bad, 0);
    // A mask on another layout is refused.
    amrex::MultiFab other(c.ba, c.dm, 1, 1);
    other.setVal(0);
    opt.immersed_columns = &other;
    EXPECT_THROW(steer::compute_surface_state(q, opt, kBuoyancy, c.mesh, c.geom, s1), std::runtime_error);
}

// Invalid options are refused, naming the option; a z_ref outside the
// columns, invalid buoyancy options and a missing surface state stop.
TEST(SurfaceLayer, InvalidOptionsAreRefused)
{
    SurfaceLayerOptions opt;
    EXPECT_TRUE(steer::check_surface_layer_options(opt).empty());
    struct Bad { const char* name; amrex::Real SurfaceLayerOptions::* field; amrex::Real value; };
    const Bad bad[] = {{"z0", &SurfaceLayerOptions::z0, 0}, {"Cmu0", &SurfaceLayerOptions::Cmu0, -1},
                       {"kappa", &SurfaceLayerOptions::kappa, std::numeric_limits<amrex::Real>::quiet_NaN()},
                       {"zref", &SurfaceLayerOptions::zref, std::numeric_limits<amrex::Real>::infinity()}};
    for (const Bad& b : bad) {
        SurfaceLayerOptions o;
        o.*(b.field) = b.value;
        const auto err = steer::check_surface_layer_options(o);
        ASSERT_FALSE(err.empty()) << b.name;
        EXPECT_NE(err.at(0).find(b.name), std::string::npos) << b.name;
    }
    opt.heat_flux = 1;
    EXPECT_NE(steer::check_surface_layer_options(opt).at(0).find("neutral"), std::string::npos);
    opt.stability = SurfaceLayerOptions::Stability::heat_flux;
    opt.heat_flux = std::numeric_limits<amrex::Real>::infinity();
    EXPECT_NE(steer::check_surface_layer_options(opt).at(0).find("heat_flux"), std::string::npos);
    opt = SurfaceLayerOptions{};

    PCase c = flat_column(24);
    steer::State q;
    define_state(q, c);
    q.u.setVal(5.0);
    q.v.setVal(0.0);
    q.w.setVal(0.0);
    steer::SurfaceState s;
    opt.zref = 1.0e5;
    EXPECT_THROW(steer::compute_surface_state(q, opt, kBuoyancy, c.mesh, c.geom, s), std::runtime_error);
    opt.zref = 2;   // below the first centre (5 m)
    EXPECT_THROW(steer::compute_surface_state(q, opt, kBuoyancy, c.mesh, c.geom, s), std::runtime_error);
    opt.zref = 0;
    steer::BuoyancyOptions b;
    b.theta0 = 0;
    EXPECT_THROW(steer::compute_surface_state(q, opt, b, c.mesh, c.geom, s), std::runtime_error);
    // The F overload of line_jacobian needs the surface state with a wall model.
    amrex::MultiFab nu(c.ba, c.dm, 1, 1), tri;
    nu.setVal(1.0);
    steer::ResidualInputs in;
    in.nu = &nu;
    in.gamma_theta = &nu;
    in.gamma_tke = &nu;
    in.surface = &opt;
    amrex::Array<amrex::MultiFab, 3> F;
    steer::transport_fluxes(q.u, q.v, q.w, q.z_phys_nd, c.mesh, c.geom, F);
    EXPECT_THROW(steer::line_jacobian({&F[0], &F[1], &F[2]}, q.z_phys_nd, in, steer::Equation::u, 2, c.mesh,
                                          c.geom, tri), std::runtime_error);
}

// The largest downward flux a wind carries (Businger-Dyer): q_c = (4/27) theta_0 kappa^2 U^3 / (5 g d ln^2((d + z0)/z0)),
// where the relation has a double root at u* = (2/3) kappa U / ln((d + z0)/z0). Fluxes within 1e-5 to 1e-13 of q_c,
// below and above it, for 8 winds and 3 roughness lengths (14 400 solves of 36 columns): every solve returns a u*,
// near the double root (within 1 %: the root moves as the square root of the offset) or, above q_c, at the root of
// z/L = 100, kappa U / (ln + 500), to 1e-8. Before the stop on a residual at round-off, Newton's steps at the nearly
// flat root stayed above the step tolerance for 50 passes in some of these solves and the run stopped.
TEST(SurfaceLayer, StableFrictionVelocityAtTheLargestFlux)
{
    if (sizeof(amrex::Real) < 8) { GTEST_SKIP() << "offsets of 1e-13 need double precision"; }
    PCase c = flat_column(24, 4, 1.0);
    steer::State q;
    define_state(q, c);
    q.v.setVal(0.0);
    q.w.setVal(0.0);
    const double d = 0.5, kappa = 0.41, g = kBuoyancy.gravity, th0 = kBuoyancy.theta0;
    int solves = 0, failed = 0, at_fold = 0, at_limit = 0, elsewhere = 0;
    int fold_solves = 0, fold_failed = 0, fold_off = 0;
    for (const double z0 : {0.01, 0.1, 0.5}) {
        const double lz = std::log((d + z0) / z0);
        for (int iu = 0; iu < 8; ++iu) {
            const double U = 0.5 + 0.37 * iu;
            q.u.setVal(static_cast<amrex::Real>(U));
            const double qc = (4.0 / 27.0) * th0 * kappa * kappa * U * U * U / (5.0 * g * d * lz * lz);
            const double fold = (2.0 / 3.0) * kappa * U / lz, limit = kappa * U / (lz + 500.0);
            for (int n = 0; n < 300; ++n) {
                const double rel = std::pow(10.0, -5.0 - 8.0 * n / 299.0);
                for (const double sign : {-1.0, 1.0}) {
                    SurfaceLayerOptions opt;
                    opt.z0 = static_cast<amrex::Real>(z0);
                    opt.stability = SurfaceLayerOptions::Stability::heat_flux;
                    opt.heat_flux = static_cast<amrex::Real>(-qc * (1.0 + sign * rel));
                    steer::SurfaceState s;
                    ++solves;
                    try {
                        steer::compute_surface_state(q, opt, kBuoyancy, c.mesh, c.geom, s);
                    } catch (const std::runtime_error&) {
                        ++failed;
                        continue;
                    }
                    const double u = at00(s.ustar);
                    if (std::abs(u - fold) <= 1e-2 * fold) { ++at_fold; }
                    else if (std::abs(u - limit) <= 1e-8 * limit) { ++at_limit; }
                    else { ++elsewhere; }
                    // The same flux with bc.surface_stable_limit = fold: a u* at the double root on both sides.
                    opt.stable_limit = SurfaceLayerOptions::StableLimit::fold;
                    steer::SurfaceState sf;
                    ++fold_solves;
                    try {
                        steer::compute_surface_state(q, opt, kBuoyancy, c.mesh, c.geom, sf);
                    } catch (const std::runtime_error&) {
                        ++fold_failed;
                        continue;
                    }
                    if (!(std::abs(at00(sf.ustar) - fold) <= 1e-2 * fold)) { ++fold_off; }
                }
            }
        }
    }
    EXPECT_EQ(solves, 14400);
    EXPECT_EQ(failed, 0);
    EXPECT_EQ(elsewhere, 0);
    EXPECT_GE(at_fold, 7200);    // every flux below q_c
    EXPECT_GT(at_limit, 3600);   // most fluxes above it (within round-off of q_c either root is one)
    EXPECT_EQ(fold_solves, 14400);
    EXPECT_EQ(fold_failed, 0);
    EXPECT_EQ(fold_off, 0);
}

// bc.surface_ustar_min: with a downward flux above the largest the wind carries (U = 1 m/s, d = 0.5 m,
// z0 = 0.1 m: q_c = 0.095 K m/s; q = -0.3) u* is kappa U / (ln + 500) = 0.00082 m/s without the limit and exactly
// 0.1 m/s with ustar_min = 0.1, and 1/L, the drag u*^2 / U and the wall k u*^2 / Cmu0^2 are those of 0.1. Below q_c
// (q = -0.05: u* = 0.20) and with the default 0 the limit changes nothing, bit for bit. Neutral, U = 0.2 m/s:
// kappa U / ln 6 = 0.0458 becomes 0.1. The key is read and refused outside 0 to 1, naming it.
TEST(SurfaceLayer, FrictionVelocityFloor)
{
    PCase c = flat_column(24, 4, 1.0);
    steer::State q;
    define_state(q, c);
    q.v.setVal(0.0);
    q.w.setVal(0.0);
    const double d = 0.5, z0 = 0.1, kappa = 0.41, U = 1.0;
    const double lz = std::log((d + z0) / z0);
    q.u.setVal(static_cast<amrex::Real>(U));
    auto run = [&] (double qs, double floor, steer::SurfaceState& s) {
        SurfaceLayerOptions opt;
        opt.z0 = static_cast<amrex::Real>(z0);
        if (qs != 0) {
            opt.stability = SurfaceLayerOptions::Stability::heat_flux;
            opt.heat_flux = static_cast<amrex::Real>(qs);
        }
        opt.ustar_min = static_cast<amrex::Real>(floor);
        steer::compute_surface_state(q, opt, kBuoyancy, c.mesh, c.geom, s);
        return opt;
    };
    steer::SurfaceState s0, s1;
    run(-0.3, 0.0, s0);
    EXPECT_NEAR(at00(s0.ustar), kappa * U / (lz + 500.0), tol(1e-10, 1e-4) * kappa * U / (lz + 500.0));
    const SurfaceLayerOptions o1 = run(-0.3, 0.1, s1);
    const double f = static_cast<double>(amrex::Real(0.1));
    EXPECT_EQ(at00(s1.ustar), f);
    EXPECT_NEAR(at00(s1.inv_L), kappa * kBuoyancy.gravity * 0.3 / (kBuoyancy.theta0 * f * f * f), tol(1e-12, 1e-5) * 10);
    EXPECT_NEAR(at00(s1.drag), f * f / U, tol(1e-13, 1e-6));
    EXPECT_NEAR(at00(s1.kwall), f * f / (o1.Cmu0 * o1.Cmu0), tol(1e-13, 1e-6));
    // A u* above the limit, and the default, are untouched.
    steer::SurfaceState a, b;
    run(-0.05, 0.0, a);
    run(-0.05, 0.1, b);
    EXPECT_GT(at00(a.ustar), 0.15);
    EXPECT_EQ(at00(a.ustar), at00(b.ustar));
    EXPECT_EQ(at00(a.inv_L), at00(b.inv_L));
    // Neutral at low wind.
    q.u.setVal(static_cast<amrex::Real>(0.2));
    steer::SurfaceState n0, n1;
    run(0.0, 0.0, n0);
    run(0.0, 0.1, n1);
    EXPECT_NEAR(at00(n0.ustar), kappa * 0.2 / lz, tol(1e-12, 1e-6));
    EXPECT_EQ(at00(n1.ustar), f);
    EXPECT_EQ(at00(n1.inv_L), 0.0);

    // The key.
    amrex::ParmParse pp("bc");
    auto message = [] () {
        try { (void) steer::read_surface_layer_options(); } catch (const std::runtime_error& e) { return std::string(e.what()); }
        return std::string();
    };
    EXPECT_EQ(steer::read_surface_layer_options().ustar_min, amrex::Real(0));
    pp.add("surface_ustar_min", amrex::Real(0.1));
    EXPECT_EQ(steer::read_surface_layer_options().ustar_min, amrex::Real(0.1));
    while (pp.remove("surface_ustar_min") > 0) {}
    for (const double bad : {-0.01, 1.5}) {
        pp.add("surface_ustar_min", static_cast<amrex::Real>(bad));
        EXPECT_NE(message().find("bc.surface_ustar_min = "), std::string::npos) << bad;
        while (pp.remove("surface_ustar_min") > 0) {}
    }
    SurfaceLayerOptions o;
    o.ustar_min = std::numeric_limits<amrex::Real>::quiet_NaN();
    ASSERT_FALSE(steer::check_surface_layer_options(o).empty());
    EXPECT_NE(steer::check_surface_layer_options(o).at(0).find("ustar_min"), std::string::npos);
    o.ustar_min = 1;
    EXPECT_TRUE(steer::check_surface_layer_options(o).empty());
}

// bc.surface_stability = obukhov_length: 1/L is given, so u* is the log law with psi_m(d/L), with no solve.
// d = 0.5 m, z0 = 0.1 m, U = 3 m/s. Stable, 1/L = 0.2: Businger-Dyer u* = kappa U / (ln 6 + 5 d/L) exactly; QNSE
// from its psi_m. The column's flux is the one u* carries, -u*^3 theta_0 / (kappa g L), and 1/L is the given one.
// A heat-flux run given that flux returns the same u* and 1/L (the other kernel, by its Newton solve), stable and
// unstable (1/L = -0.5). u* is linear in the wind (twice the wind, twice u*; with a given flux it is not).
// d/L is bounded at 100 (a first cell 300 m deep with 1/L = 1). The keys are read; a value outside -1 to 1, both a value and a file, and a value without the
// mode stop the run naming the key.
TEST(SurfaceLayer, FixedObukhovLength)
{
    PCase c = flat_column(24, 4, 1.0);
    steer::State q;
    define_state(q, c);
    q.v.setVal(0.0);
    q.w.setVal(0.0);
    const double d = 0.5, z0 = 0.1, kappa = 0.41, U = 3.0;
    const double lz = std::log((d + z0) / z0);
    const double gth = static_cast<double>(kBuoyancy.gravity) / static_cast<double>(kBuoyancy.theta0);
    q.u.setVal(static_cast<amrex::Real>(U));
    auto fixed = [&] (double invL, bool qnse, steer::SurfaceState& s) {
        SurfaceLayerOptions opt;
        opt.z0 = static_cast<amrex::Real>(z0);
        opt.stability = SurfaceLayerOptions::Stability::obukhov_length;
        opt.inv_L = static_cast<amrex::Real>(invL);
        if (qnse) { opt.stable_functions = SurfaceLayerOptions::StableFunctions::qnse; }
        EXPECT_TRUE(steer::check_surface_layer_options(opt).empty());
        steer::compute_surface_state(q, opt, kBuoyancy, c.mesh, c.geom, s);
        return opt;
    };
    auto flux = [&] (double qs, bool qnse, steer::SurfaceState& s) {
        SurfaceLayerOptions opt;
        opt.z0 = static_cast<amrex::Real>(z0);
        opt.stability = SurfaceLayerOptions::Stability::heat_flux;
        opt.heat_flux = static_cast<amrex::Real>(qs);
        if (qnse) { opt.stable_functions = SurfaceLayerOptions::StableFunctions::qnse; }
        steer::compute_surface_state(q, opt, kBuoyancy, c.mesh, c.geom, s);
    };
    const double rt = tol(1e-12, 2e-5);
    // Stable, Businger-Dyer: the closed form.
    steer::SurfaceState s;
    const SurfaceLayerOptions o = fixed(0.2, false, s);
    const double us = kappa * U / (lz + 5.0 * d * 0.2);
    EXPECT_NEAR(at00(s.ustar), us, rt * us);
    EXPECT_NEAR(at00(s.inv_L), 0.2, rt);
    EXPECT_NEAR(at00(s.qflux), -us * us * us * 0.2 / (kappa * gth), rt);
    EXPECT_LT(at00(s.qflux), 0.0);
    EXPECT_NEAR(at00(s.drag), us * us / U, rt);
    EXPECT_NEAR(at00(s.kwall), us * us / (o.Cmu0 * o.Cmu0), 10 * rt);   // a downward flux does not raise k_w
    // QNSE on the stable side.
    steer::SurfaceState sq;
    const SurfaceLayerOptions oq = fixed(0.2, true, sq);
    const double am = oq.qnse_am, bm = oq.qnse_bm;
    const double usq = kappa * U / (lz + ((am - bm) / bm) * std::log(1.0 + bm * d * 0.2));
    EXPECT_NEAR(at00(sq.ustar), usq, 10 * rt * usq);
    EXPECT_NEAR(at00(sq.ustar), most_ustar(U, d, z0, at00(sq.qflux), std::min(lz, 1.0), true), 1e3 * rt);
    EXPECT_GT(at00(sq.ustar), at00(s.ustar));   // QNSE's psi_m is the smaller correction at this z/L
    // The heat-flux kernel given the column's flux: the same u* and 1/L, stable and unstable, both function sets.
    for (const double invL : {0.2, 0.05, -0.5, -0.02}) {
        for (const bool qnse : {false, true}) {
            steer::SurfaceState a, b;
            fixed(invL, qnse, a);
            flux(at00(a.qflux), qnse, b);
            EXPECT_NEAR(at00(b.ustar), at00(a.ustar), tol(1e-9, 1e-4) * at00(a.ustar)) << invL << " " << qnse;
            EXPECT_NEAR(at00(b.inv_L), invL, tol(1e-8, 1e-3) * std::abs(invL)) << invL << " " << qnse;
            EXPECT_NEAR(at00(b.kwall), at00(a.kwall), tol(1e-8, 1e-3) * at00(a.kwall)) << invL << " " << qnse;
            EXPECT_EQ(at00(a.qflux) > 0, invL < 0);
        }
    }
    // Unstable raises k_w above u*^2 / Cmu0^2.
    steer::SurfaceState un;
    const SurfaceLayerOptions ou = fixed(-0.5, false, un);
    EXPECT_GT(at00(un.kwall), 1.01 * at00(un.ustar) * at00(un.ustar) / (ou.Cmu0 * ou.Cmu0));
    EXPECT_GT(at00(un.ustar), kappa * U / lz);
    // Linear in the wind.
    q.u.setVal(static_cast<amrex::Real>(2 * U));
    steer::SurfaceState s2;
    fixed(0.2, false, s2);
    EXPECT_NEAR(at00(s2.ustar), 2 * us, 2 * rt * us);
    EXPECT_NEAR(at00(s2.qflux), 8 * at00(s.qflux), 8 * rt);
    // A very low wind: no failure, u* small and positive, the flux small.
    q.u.setVal(static_cast<amrex::Real>(0.01));
    steer::SurfaceState lo;
    fixed(1.0, false, lo);
    EXPECT_GT(at00(lo.ustar), 0.0);
    EXPECT_LT(std::abs(at00(lo.qflux)), 1e-3);   // the wall model's lowest wind speed, not zero

    // z/L is held at 100: a first cell 300 m deep (d = 150 m) with 1/L = 1 1/m.
    {
        PCase ct = flat_column(3, 4, 300.0);
        steer::State qt;
        define_state(qt, ct);
        qt.u.setVal(static_cast<amrex::Real>(U));
        qt.v.setVal(0.0);
        qt.w.setVal(0.0);
        SurfaceLayerOptions opt;
        opt.z0 = static_cast<amrex::Real>(z0);
        opt.stability = SurfaceLayerOptions::Stability::obukhov_length;
        opt.inv_L = amrex::Real(1);
        steer::SurfaceState st;
        steer::compute_surface_state(qt, opt, kBuoyancy, ct.mesh, ct.geom, st);
        const double dt = 150.0, ut = kappa * U / (std::log((dt + z0) / z0) + 500.0);
        EXPECT_NEAR(at00(st.ustar), ut, 10 * rt * ut);
        EXPECT_NEAR(at00(st.inv_L), 100.0 / dt, 10 * rt);
    }

    // The checks and the keys.
    SurfaceLayerOptions bad;
    bad.inv_L = amrex::Real(0.1);
    ASSERT_FALSE(steer::check_surface_layer_options(bad).empty());
    EXPECT_NE(steer::check_surface_layer_options(bad).at(0).find("inv_obukhov_length"), std::string::npos);
    bad.stability = SurfaceLayerOptions::Stability::obukhov_length;
    EXPECT_TRUE(steer::check_surface_layer_options(bad).empty());
    bad.inv_L = amrex::Real(1.5);
    EXPECT_FALSE(steer::check_surface_layer_options(bad).empty());
    bad.inv_L = std::numeric_limits<amrex::Real>::quiet_NaN();
    EXPECT_FALSE(steer::check_surface_layer_options(bad).empty());
    bad.inv_L = amrex::Real(0.1);
    bad.heat_flux = amrex::Real(0.05);
    EXPECT_FALSE(steer::check_surface_layer_options(bad).empty());
    bad.heat_flux = 0;
    bad.stable_limit = SurfaceLayerOptions::StableLimit::fold;
    EXPECT_FALSE(steer::check_surface_layer_options(bad).empty());
    amrex::ParmParse pp("bc");
    auto message = [] () {
        try { (void) steer::read_surface_layer_options(); } catch (const std::runtime_error& e) { return std::string(e.what()); }
        return std::string();
    };
    pp.add("surface_stability", std::string("obukhov_length"));
    EXPECT_NE(message().find("needs bc.surface_inv_obukhov_length or bc.surface_inv_obukhov_length_file"), std::string::npos);
    pp.add("surface_inv_obukhov_length", amrex::Real(-0.25));
    const SurfaceLayerOptions r = steer::read_surface_layer_options();
    EXPECT_TRUE(r.stability == SurfaceLayerOptions::Stability::obukhov_length);
    EXPECT_EQ(r.inv_L, amrex::Real(-0.25));
    pp.add("surface_inv_obukhov_length_file", std::string("no_such_file.xyq"));
    EXPECT_NE(message().find("cannot both be given"), std::string::npos);
    while (pp.remove("surface_inv_obukhov_length") > 0) {}
    EXPECT_NE(message().find("bc.surface_inv_obukhov_length_file = no_such_file.xyq: cannot be read"), std::string::npos);
    while (pp.remove("surface_inv_obukhov_length_file") > 0) {}
    while (pp.remove("surface_stability") > 0) {}
    pp.add("surface_stability", std::string("mol"));
    EXPECT_NE(message().find("must be neutral, heat_flux, obukhov_length or surface_temperature"), std::string::npos);
    while (pp.remove("surface_stability") > 0) {}
}

// z/L at the first minimum of the wind a z/L supports, (z/L)^(-1/3) max(lz - psi_m, m), by a scan of z/L from
// 1e-4 to 100 in steps of 0.02 %: independent of most_zeta_fold's closed form and Newton iteration. 100 where the
// wind falls all the way.
double zeta_fold_scan (double lz, double m, bool qnse)
{
    auto wind = [&] (double z) {
        const double psi = qnse ? -((2.5 - 0.2) / 0.2) * std::log(1 + 0.2 * z) : -5 * z;
        return std::pow(z, -1.0 / 3.0) * std::max(lz - psi, m);
    };
    double z = 1e-4, w = wind(z);
    while (z < 100) {
        const double zn = z * 1.0002, wn = wind(zn);
        if (wn > w) { return z; }
        z = zn;
        w = wn;
    }
    return 100;
}

// most_zeta_fold against the scan: Businger-Dyer lz / 10 (lz = 0.5 to 9), and the kink (1 - lz) / 5 where the
// floor m = 1 binds (lz = 0.2: 0.16, above lz / 10 = 0.02); QNSE's first zero for lz = 0.2 to 10, 100 for
// lz = 11 (no zero above c (2 - ln 3) = 10.4), with both floors. To 3e-4 (the scan's step; single 1e-3).
TEST(SurfaceLayer, ZetaAtTheFold)
{
    const steer::StableCoefficients bd{}, qn{amrex::Real(2.5), amrex::Real(0.2), amrex::Real(2.5), amrex::Real(0.2)};
    for (const double lz : {0.2, 0.5, 0.9, 1.7, 3.0, 5.0, 9.0, 10.0, 11.0}) {
        for (const bool one : {false, true}) {
            const double m = one ? 1.0 : std::min(lz, 1.0);
            const double zb = steer::most_zeta_fold<false>(amrex::Real(lz), amrex::Real(m), bd);
            const double zq = steer::most_zeta_fold<true>(amrex::Real(lz), amrex::Real(m), qn);
            EXPECT_NEAR(zb, std::max(lz / 10, (m - lz) / 5), tol(1e-14, 1e-6)) << lz << " " << one;
            EXPECT_NEAR(zb, zeta_fold_scan(lz, m, false), tol(3e-4, 1e-3) * zb) << lz << " " << one;
            EXPECT_NEAR(zq, zeta_fold_scan(lz, m, true), tol(3e-4, 1e-3) * zq) << lz << " " << one;
        }
    }
    EXPECT_NEAR(steer::most_zeta_fold<false>(amrex::Real(0.2), amrex::Real(1), bd), 0.16, tol(1e-14, 1e-6));
    EXPECT_EQ(steer::most_zeta_fold<true>(amrex::Real(11), amrex::Real(1), qn), amrex::Real(100));
    EXPECT_LT(steer::most_zeta_fold<true>(amrex::Real(10), amrex::Real(1), qn), amrex::Real(10));
}

// bc.surface_stable_limit = fold. U = 1 m/s, d = 0.5 m, z0 = 0.1 m (lz = ln 6), theta_0 = 300 K: the largest
// downward flux is q_c = 0.0949 K m/s.
// - q = -0.3 (above q_c), Businger-Dyer: u* = (2/3) kappa U / lz = 0.1525 (0.00082 with none), the column's flux
//   becomes -q_c and 1/L = lz / (10 d). QNSE: u* = kappa U / (lz + c ln(1 + b zf)) with zf from the scan, and the
//   flux -u*^3 theta_0 zf / (kappa g d).
// - q = -0.05 (below q_c) and q = +0.05: u*, 1/L and the flux equal those of none, bit for bit.
// - 41 fluxes from 0.5 q_c to 1.5 q_c: u* never rises with the flux and never steps by more than 15 % (9 % just
//   below q_c, where u* varies as the square root of the distance to it; with none it drops by a factor of 186).
// - The key is read; another value, and fold with a neutral surface, stop the run naming the key.
TEST(SurfaceLayer, StableLimitFold)
{
    PCase c = flat_column(24, 4, 1.0);
    steer::State q;
    define_state(q, c);
    q.v.setVal(0.0);
    q.w.setVal(0.0);
    const double d = 0.5, z0 = 0.1, kappa = 0.41, U = 1.0, g = kBuoyancy.gravity, th0 = kBuoyancy.theta0;
    const double lz = std::log((d + z0) / z0);
    const double qc = (4.0 / 27.0) * th0 * kappa * kappa * U * U * U / (5.0 * g * d * lz * lz);
    q.u.setVal(static_cast<amrex::Real>(U));
    auto run = [&] (double qs, bool fold, bool qnse, steer::SurfaceState& s) {
        SurfaceLayerOptions opt;
        opt.z0 = static_cast<amrex::Real>(z0);
        opt.stability = SurfaceLayerOptions::Stability::heat_flux;
        opt.heat_flux = static_cast<amrex::Real>(qs);
        if (fold) { opt.stable_limit = SurfaceLayerOptions::StableLimit::fold; }
        if (qnse) { opt.stable_functions = SurfaceLayerOptions::StableFunctions::qnse; }
        steer::compute_surface_state(q, opt, kBuoyancy, c.mesh, c.geom, s);
    };
    {
        steer::SurfaceState n, f;
        run(-0.3, false, false, n);
        run(-0.3, true, false, f);
        const double uf = (2.0 / 3.0) * kappa * U / lz;
        EXPECT_NEAR(at00(n.ustar), kappa * U / (lz + 500), tol(1e-10, 1e-4) * uf);
        EXPECT_NEAR(at00(f.ustar), uf, tol(1e-12, 1e-5) * uf);
        EXPECT_NEAR(at00(f.qflux), -qc, tol(1e-11, 1e-4) * qc);
        EXPECT_NEAR(at00(f.inv_L), lz / (10 * d), tol(1e-11, 1e-4));
        EXPECT_EQ(at00(n.qflux), static_cast<double>(amrex::Real(-0.3)));
    }
    {
        steer::SurfaceState f;
        run(-0.3, true, true, f);
        const double zf = zeta_fold_scan(lz, 1.0, true), cq = (2.5 - 0.2) / 0.2;
        const double uf = kappa * U / (lz + cq * std::log(1 + 0.2 * zf));
        EXPECT_GT(zf, 0.2);
        EXPECT_LT(zf, 10.0);
        EXPECT_NEAR(at00(f.ustar), uf, tol(2e-4, 1e-3) * uf);
        EXPECT_NEAR(at00(f.qflux), -uf * uf * uf * th0 * zf / (kappa * g * d), tol(1e-3, 3e-3) * 0.3);
        EXPECT_NEAR(at00(f.inv_L), zf / d, tol(3e-4, 1e-3) * zf / d);
        EXPECT_GT(at00(f.qflux), -0.3);
    }
    for (const double qs : {-0.05, 0.05}) {
        for (const bool qnse : {false, true}) {
            steer::SurfaceState n, f;
            run(qs, false, qnse, n);
            run(qs, true, qnse, f);
            EXPECT_EQ(at00(n.ustar), at00(f.ustar)) << qs << " " << qnse;
            EXPECT_EQ(at00(n.inv_L), at00(f.inv_L)) << qs << " " << qnse;
            EXPECT_EQ(at00(f.qflux), static_cast<double>(amrex::Real(qs))) << qs << " " << qnse;
            EXPECT_EQ(at00(n.kwall), at00(f.kwall)) << qs << " " << qnse;
        }
    }
    double prev = 1, prev_none = 1, worst = 0, worst_none = 0;
    for (int n = 0; n <= 40; ++n) {
        const double qs = -qc * (0.5 + n / 40.0);
        steer::SurfaceState f, o;
        run(qs, true, false, f);
        run(qs, false, false, o);
        const double u = at00(f.ustar), un = at00(o.ustar);
        if (n > 0) {
            EXPECT_LE(u, prev * (1 + tol(1e-12, 1e-5))) << n;
            worst = std::max(worst, prev / u);
            worst_none = std::max(worst_none, prev_none / un);
        }
        prev = u;
        prev_none = un;
    }
    EXPECT_LT(worst, 1.15);
    EXPECT_GT(worst_none, 100.0);

    amrex::ParmParse pp("bc");
    auto message = [] () {
        try { (void) steer::read_surface_layer_options(); } catch (const std::runtime_error& e) { return std::string(e.what()); }
        return std::string();
    };
    EXPECT_EQ(steer::read_surface_layer_options().stable_limit, SurfaceLayerOptions::StableLimit::none);
    pp.add("surface_stable_limit", std::string("fold"));
    EXPECT_NE(message().find("bc.surface_stable_limit = fold is set but the stability is not heat_flux"), std::string::npos) << message();
    pp.add("surface_stability", std::string("heat_flux"));
    EXPECT_EQ(steer::read_surface_layer_options().stable_limit, SurfaceLayerOptions::StableLimit::fold);
    while (pp.remove("surface_stable_limit") > 0) {}
    pp.add("surface_stable_limit", std::string("cap"));
    EXPECT_NE(message().find("bc.surface_stable_limit = cap"), std::string::npos);
    for (const char* k : {"surface_stable_limit", "surface_stability"}) { while (pp.remove(k) > 0) {} }
}

// The sweep of StableFrictionVelocitySweep with bc.surface_stable_limit = fold (16 winds, 8 fluxes, 5 roughness
// lengths, first centres 0.5 and 5 m, both stable functions, both floors: 81 920 columns). Every column has a u*,
// not below the fold's kappa U / max(lz - psi_m(zf), m) with zf from the scan (to 0.1 %); its flux is the given
// one, or a weaker one that equals -u*^3 theta_0 zf / (kappa g d) (to 0.2 %; u* not below the 0.001 m/s of L); and where the flux is the given
// one, u* is the root of none with the larger u*.
TEST(SurfaceLayer, StableLimitFoldSweep)
{
    const int nx = 16;
    double Us[nx];
    for (int j = 0; j < nx; ++j) { Us[j] = 0.1 * std::pow(107.0, double(j) / (nx - 1)); }
    const double kappa = 0.41, g = kBuoyancy.gravity, th0 = kBuoyancy.theta0;
    amrex::Long checked = 0, wrong = 0, reduced = 0, kept = 0;
    for (const double dz0 : {1.0, 10.0}) {
        PCase c = flat_column(24, nx, dz0, nx / 2);
        steer::State q;
        define_state(q, c);
        const double dy = 400.0 / nx;
        steer::trtest::fill_loc(q.u, Loc::xface, c, [&] (double, double y, double) {
            const int j = ((static_cast<int>(std::floor(y / dy)) % nx) + nx) % nx;
            return Us[j];
        });
        q.v.setVal(0.0);
        q.w.setVal(0.0);
        const double d = 0.5 * dz0;
        for (const bool qnse : {false, true}) {
            for (const bool one : {false, true}) {
                for (int iq = 0; iq < 8; ++iq) {
                    const double qs = -0.15 + 0.02 * iq;
                    for (const double z0 : {1e-4, 1e-3, 1e-2, 0.1, 1.0}) {
                        SurfaceLayerOptions opt;
                        opt.z0 = static_cast<amrex::Real>(z0);
                        opt.stability = SurfaceLayerOptions::Stability::heat_flux;
                        opt.heat_flux = static_cast<amrex::Real>(qs);
                        opt.stable_limit = SurfaceLayerOptions::StableLimit::fold;
                        if (qnse) { opt.stable_functions = SurfaceLayerOptions::StableFunctions::qnse; }
                        if (one) { opt.denominator_floor = SurfaceLayerOptions::DenominatorFloor::one; }
                        steer::SurfaceState s;
                        steer::compute_surface_state(q, opt, kBuoyancy, c.mesh, c.geom, s);
                        const double lz = std::log((d + z0) / z0);
                        const double m = one ? 1.0 : std::min(lz, 1.0);
                        const double zf = zeta_fold_scan(lz, m, qnse);
                        const double psi = qnse ? -((2.5 - 0.2) / 0.2) * std::log(1 + 0.2 * zf) : -5 * zf;
                        const double den = std::max(lz - psi, m);
                        std::vector<std::vector<double>> roots(nx);
                        for (int j = 0; j < nx; ++j) { roots[j] = most_roots(Us[j], d, z0, qs, m, qnse); }
                        for (amrex::MFIter mfi(s.ustar, false); mfi.isValid(); ++mfi) {
                            const amrex::Box vb = mfi.validbox();
                            amrex::FArrayBox h(vb, 2, amrex::The_Pinned_Arena());
                            h.copy<amrex::RunOn::Device>(s.ustar[mfi], vb, 0, vb, 0, 1);
                            h.copy<amrex::RunOn::Device>(s.qflux[mfi], vb, 0, vb, 1, 1);
                            amrex::Gpu::streamSynchronize();
                            amrex::LoopOnCpu(vb, [&] (int i, int j, int k) {
                                const double u = h(amrex::IntVect(i, j, k), 0), qf = h(amrex::IntVect(i, j, k), 1);
                                const double ufold = kappa * Us[j] / den;
                                bool ok = std::isfinite(u) && u >= ufold * (1 - 1e-3);
                                if (qf > static_cast<double>(amrex::Real(qs))) {   // the stored flux is the given one rounded to Real
                                    // A weaker flux: the one this u* carries at the fold.
                                    ++reduced;
                                    const double uf = std::max(u, 0.001);   // the u* floor in L
                                    const double carried = -uf * uf * uf * th0 * zf / (kappa * g * d);
                                    ok = ok && std::abs(qf - carried) <= 2e-3 * std::abs(carried)
                                         && std::abs(u - ufold) <= 1e-3 * ufold;
                                } else {
                                    // The given flux: the root of none with the larger u*.
                                    ++kept;
                                    double top = 0;
                                    for (const double r : roots[j]) { top = std::max(top, r); }
                                    ok = ok && qf == static_cast<double>(amrex::Real(qs))
                                         && std::abs(u - top) <= tol(1e-6, 2e-3) * top;
                                }
                                ++checked;
                                if (!ok) {
                                    ++wrong;
                                    if (wrong <= 5) {
                                        ADD_FAILURE() << "U " << Us[j] << " d " << d << " z0 " << z0 << " q " << qs << " qnse "
                                                      << qnse << " one " << one << ": u* " << u << " fold u* " << ufold
                                                      << " flux " << qf << " zf " << zf;
                                    }
                                }
                            });
                        }
                    }
                }
            }
        }
    }
    amrex::ParallelDescriptor::ReduceLongSum(checked);
    amrex::ParallelDescriptor::ReduceLongSum(wrong);
    amrex::ParallelDescriptor::ReduceLongSum(reduced);
    amrex::ParallelDescriptor::ReduceLongSum(kept);
    EXPECT_EQ(checked, amrex::Long(2 * 2 * 2 * 8 * 5 * nx * nx));
    EXPECT_EQ(wrong, amrex::Long(0));
    EXPECT_GT(reduced, amrex::Long(20000));
    EXPECT_GT(kept, amrex::Long(20000));
}

} // namespace
