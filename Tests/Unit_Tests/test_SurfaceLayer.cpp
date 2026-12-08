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

} // namespace
