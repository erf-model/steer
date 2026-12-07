// The PV panels' momentum terms (PvForcing.H) and loads (PvLoads.H), on 16 x 8 x 20 cells of 1 m x 1 m x 0.1 m,
// periodic in x and y, one box or 4 x 4 cell boxes:
//   - a flat panel 2.8 m x 2.8 m at eta = 0.53 m (cells 6..9 x 2..5 of layer 5; the edge cells' centroid columns lie
//     outside it, so only the 2 x 2 inner columns have a blocked z-face): in a uniform wind (3, 1, 0) each panel
//     cell's rate is the log law on both faces, r = 2 A u*^2 / (V |u_t|), u* = kappa |u_t| / ln(d / z0) with
//     d = dz / 2, and d = 10 z0 when that is larger (the cells below the floor are counted); a face's sink is the
//     mean of its two cells' r u_c;
//   - a tilted panel: the rate uses the tangential part of the cells' velocity, each component the mean of its open
//     faces (values planted on the blocked faces change nothing);
//   - each cell gives its whole stress to its open faces (weight 1 to the open face when the other is blocked): over
//     a tilted panel the sink summed over the faces that are not fixed rows, and the load from the stress alone,
//     both equal sum r V (U_c - n_c n . U) over the cells;
//   - the implicit diagonal of the w rows is the derivative of the sink (exact: the sink is linear in w over a flat
//     panel), 0 next to a blocked face and r / 4 in an edge cell with both faces open; a panel in the first cell
//     adds nothing to the ground's w row (a boundary row); blocked faces are identity rows and fixed rows of the
//     predictor's mask, the residual's rows there are R = q;
//   - the viscous fluxes and the implicit couplings through blocked faces are closed (half at the panel's edge),
//     and the mass flux's area there is 0;
//   - the loads: from a manufactured residual on the blocked faces, the force and the moment about the table's axis
//     in closed form, also for a table across the periodic seam; from the wall stress alone, F = 2 A u*^2 U / |u_t|
//     summed over the panel and the moment of that force at the faces' centres, 0.02 m above the axis.
#include "CVFluxes.H"
#include "ImplicitOperator.H"
#include "LaminarTestHelpers.H"
#include "PvForcing.H"
#include "PvLoads.H"

#include <AMReX_ParallelDescriptor.H>

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <memory>
#include <type_traits>
#include <vector>

namespace {

using steer::ptest::PCase;

constexpr bool kDouble = std::is_same_v<amrex::Real, double>;
constexpr double rtol = kDouble ? 1e-12 : 2e-5;
constexpr double kappa = 0.41;

struct Gathered
{
    amrex::Box box;
    int ncomp{0};
    std::vector<double> v;
    [[nodiscard]] double operator() (int i, int j, int k, int n = 0) const
    {
        const auto l = box.length();
        return v[static_cast<std::size_t>((i - box.smallEnd(0)) + l[0] * ((j - box.smallEnd(1)) + static_cast<long>(l[1]) * ((k - box.smallEnd(2)) + static_cast<long>(l[2]) * n)))];
    }
};

Gathered gather (const amrex::MultiFab& f, const amrex::Geometry& geom)
{
    Gathered g;
    g.box = amrex::convert(geom.Domain(), f.ixType());
    g.ncomp = f.nComp();
    amrex::BoxArray ba(g.box);
    amrex::DistributionMapping dm(amrex::Vector<int>{amrex::ParallelDescriptor::IOProcessorNumber()});
    amrex::MultiFab one(ba, dm, g.ncomp, 0, amrex::MFInfo().SetArena(amrex::The_Pinned_Arena()));
    one.setVal(0);
    one.ParallelCopy(f, 0, 0, g.ncomp);
    amrex::Gpu::streamSynchronize();
    g.v.resize(static_cast<std::size_t>(g.box.numPts()) * static_cast<std::size_t>(g.ncomp));
    for (amrex::MFIter mfi(one, false); mfi.isValid(); ++mfi) {
        const amrex::Real* p = one[mfi].dataPtr();
        for (std::size_t n = 0; n < g.v.size(); ++n) { g.v[n] = static_cast<double>(p[n]); }
    }
    amrex::ParallelDescriptor::Bcast(g.v.data(), g.v.size(), amrex::ParallelDescriptor::IOProcessorNumber());
    return g;
}

// mf = f(i, j, k) on every point, ghosts included.
void fill (amrex::MultiFab& mf, const std::function<double(int, int, int)>& f)
{
    for (amrex::MFIter mfi(mf, false); mfi.isValid(); ++mfi) {
        const auto a = mf.array(mfi);
        amrex::LoopOnCpu(mfi.fabbox(), [&] (int i, int j, int k) { a(i, j, k) = static_cast<amrex::Real>(f(i, j, k)); });
    }
}

// mf(p) += dv at the valid point p (on the box that holds it), then the ghosts again.
void bump (amrex::MultiFab& mf, const amrex::IntVect& p, double dv, const amrex::Geometry& geom)
{
    for (amrex::MFIter mfi(mf, false); mfi.isValid(); ++mfi) {
        if (mfi.validbox().contains(p)) { mf[mfi](p) += static_cast<amrex::Real>(dv); }
    }
    mf.FillBoundary(geom.periodicity());
}

double overlap (double a, double b, double c, double d) { return std::max(0.0, std::min(b, d) - std::max(a, c)); }

// The flat panel: x in 6.6..9.4, y in 2.6..5.4, at eta = 0.53 (azimuth 90: the chord along x).
steer::PvTable flat_table (double xc = 8) { return steer::PvTable{xc, 4, 90, 0, 2.8, 2.8, 0.53}; }

double flat_area (int i, int j, int k, double xc = 8)
{
    return k == 5 ? overlap(i, i + 1, xc - 1.4, xc + 1.4) * overlap(j, j + 1, 2.6, 5.4) : 0.0;
}

double ustar2 (double ut, double d, double z0)
{
    const double us = kappa * ut / std::log(std::max(d, 10 * z0) / z0);
    return us * us;
}

// One level with panels: the mesh, the geometry, its momentum terms (the mesh's open faces from the blocked faces,
// as App.cpp) and a state.
struct FCase
{
    PCase c;
    steer::PvArray pv;
    steer::PvForcing f;
    steer::State q;
    amrex::MultiFab no_solid;
    FCase (const std::vector<steer::PvTable>& tables, int mgs, double z0)
        : c(steer::lamtest::flat_case(16, 8, 20, 16, 8, 2, true, true, mgs))
    {
        pv.build_from_tables(tables, "test", c.geom, c.z, c.ba, c.dm);
        steer::PvOptions opt;
        opt.z0 = z0;
        f.build(pv, opt, c.geom, c.mesh.detJ);
        no_solid.define(c.ba, c.dm, 1, 1);
        no_solid.setVal(0);
        c.mesh.set_open_faces(pv.blocked(0), pv.blocked(1), pv.blocked(2), no_solid, c.geom);
        steer::lamtest::define_state(q, c);
        for (amrex::MultiFab* mf : {&q.u, &q.v, &q.w, &q.p, &q.tke}) { mf->setVal(0); }
        q.theta.setVal(300);
    }
    [[nodiscard]] amrex::Array<const amrex::MultiFab*, AMREX_SPACEDIM> open () const
    {
        return {&c.mesh.open_fraction(0), &c.mesh.open_fraction(1), &c.mesh.open_fraction(2)};
    }
    steer::ResidualFields sink ()
    {
        steer::ResidualFields R;
        R.define(c.ba, c.dm);
        for (amrex::MultiFab* mf : {&R.u, &R.v, &R.w}) { mf->setVal(0); }
        f.update(q.u, q.v, q.w);
        f.add_sink(q.u, q.v, q.w, R.u, R.v, R.w);
        return R;
    }
};

} // namespace

TEST (PvForcing, FlatPanelRateIsTheLogLawOnBothFaces)
{
    const double U = 3, V = 1, ut = std::sqrt(U * U + V * V), vol = 0.1;
    for (const double z0 : {1e-4, 1e-2}) {
        for (const int mgs : {16, 4}) {
            FCase fc({flat_table()}, mgs, z0);
            EXPECT_EQ(fc.f.panel_cells(), 16);
            // d = dz / 2 = 0.05 m; with z0 = 0.01 the floor 10 z0 = 0.1 m holds in every panel cell.
            EXPECT_EQ(fc.f.cells_below_floor(), z0 > 1e-3 ? 16 : 0);
            fc.q.u.setVal(U);
            fc.q.v.setVal(V);
            const steer::ResidualFields R = fc.sink();
            const double us2 = ustar2(ut, 0.05, z0);
            const Gathered r = gather(fc.f.rate(), fc.c.geom);
            auto rate = [&] (int i, int j, int k) { return 2 * flat_area(i, j, k) * us2 / (vol * ut); };
            int n = 0;
            for (amrex::BoxIterator it(r.box); it.ok(); ++it) {
                const auto p = it();
                const double e = rate(p[0], p[1], p[2]);
                n += e > 0 ? 1 : 0;
                EXPECT_NEAR(r(p[0], p[1], p[2], steer::kPvRate), e, rtol * 1e3) << p << " z0 " << z0 << " mgs " << mgs;
                EXPECT_NEAR(r(p[0], p[1], p[2], steer::kPvUstar2), e > 0 ? us2 : 0.0, rtol * us2) << p;
                EXPECT_EQ(r(p[0], p[1], p[2], steer::kPvNormalSpeed), 0) << p;
            }
            EXPECT_EQ(n, 16);
            // The sink: the mean of the face's two cells' r u_c; 0 on w (n . U = 0 and w = 0).
            const Gathered Ru = gather(R.u, fc.c.geom), Rv = gather(R.v, fc.c.geom), Rw = gather(R.w, fc.c.geom);
            for (amrex::BoxIterator it(Ru.box); it.ok(); ++it) {
                const auto p = it();
                const int im = (p[0] + 15) % 16, i = p[0] % 16;
                EXPECT_NEAR(Ru(p[0], p[1], p[2]), 0.5 * (rate(im, p[1], p[2]) + rate(i, p[1], p[2])) * U, rtol * 1e3) << p;
            }
            for (amrex::BoxIterator it(Rv.box); it.ok(); ++it) {
                const auto p = it();
                const int jm = (p[1] + 7) % 8, j = p[1] % 8;
                EXPECT_NEAR(Rv(p[0], p[1], p[2]), 0.5 * (rate(p[0], jm, p[2]) + rate(p[0], j, p[2])) * V, rtol * 1e3) << p;
            }
            for (double x : Rw.v) { EXPECT_EQ(x, 0); }
        }
    }
}

TEST (PvForcing, TiltedPanelTakesTheTangentialSpeedOfTheOpenFaces)
{
    const double z0 = 1e-4, U[3] = {2, 0.3, 0.5};
    for (const int mgs : {16, 4}) {
        // Tilted 30 degrees: eta from 0.4 to 1.8 m.
        FCase fc({steer::PvTable{8, 4, 90, 30, 2.8, 2.8, 0.4}}, mgs, z0);
        amrex::MultiFab* qc[3] = {&fc.q.u, &fc.q.v, &fc.q.w};
        // Uniform U, and other values on the blocked faces: a fixed row's value is not the cell's velocity.
        int planted = 0;
        for (int d = 0; d < 3; ++d) {
            qc[d]->setVal(U[d]);
            for (amrex::MFIter mfi(*qc[d], false); mfi.isValid(); ++mfi) {
                const auto a = qc[d]->array(mfi);
                const auto b = fc.pv.blocked(d).const_array(mfi);
                amrex::LoopOnCpu(mfi.validbox(), [&] (int i, int j, int k) {
                    if (b(i, j, k) > 0) { a(i, j, k) = static_cast<amrex::Real>(7 + 3 * d); ++planted; }
                });
            }
            qc[d]->FillBoundary(fc.c.geom.periodicity());
        }
        amrex::ParallelDescriptor::ReduceIntSum(planted);
        EXPECT_GT(planted, 20);
        fc.f.update(fc.q.u, fc.q.v, fc.q.w);
        const Gathered r = gather(fc.f.rate(), fc.c.geom), cells = gather(fc.pv.cells(), fc.c.geom);
        int n = 0;
        for (amrex::BoxIterator it(r.box); it.ok(); ++it) {
            const auto p = it();
            const double A = cells(p[0], p[1], p[2], steer::kPvArea);
            double e[3] = {0, 0, 0};
            if (A > 0) {
                ++n;
                const double nv[3] = {cells(p[0], p[1], p[2], steer::kPvNx), cells(p[0], p[1], p[2], steer::kPvNy),
                                      cells(p[0], p[1], p[2], steer::kPvNz)};
                const double un = nv[0] * U[0] + nv[1] * U[1] + nv[2] * U[2];
                double t2 = 0;
                for (int d = 0; d < 3; ++d) { t2 += (U[d] - un * nv[d]) * (U[d] - un * nv[d]); }
                const double ut = std::sqrt(t2);
                const double d = 0.5 * (std::abs(nv[0]) + std::abs(nv[1]) + 0.1 * std::abs(nv[2]));
                const double us2 = ustar2(ut, d, z0);
                e[0] = 2 * A * us2 / (0.1 * ut);
                e[1] = un;
                e[2] = us2;
            }
            const double tol[3] = {rtol * 1e3, rtol * 10, rtol};
            for (int m = 0; m < 3; ++m) { EXPECT_NEAR(r(p[0], p[1], p[2], m), e[m], tol[m]) << p << " comp " << m; }
        }
        EXPECT_GT(n, 30);
    }
}

TEST (PvForcing, CellsGiveTheirWholeStressToTheOpenFaces)
{
    const double z0 = 1e-4, U[3] = {2, 0.3, 0.5}, V = 0.1;
    for (const int mgs : {16, 4}) {
        FCase fc({steer::PvTable{8, 4, 90, 30, 2.8, 2.8, 0.4}}, mgs, z0);
        amrex::MultiFab* qc[3] = {&fc.q.u, &fc.q.v, &fc.q.w};
        for (int d = 0; d < 3; ++d) { qc[d]->setVal(U[d]); }
        steer::ResidualFields R = fc.sink();
        const Gathered r = gather(fc.f.rate(), fc.c.geom), cells = gather(fc.pv.cells(), fc.c.geom);
        // The cells' total: r V (U_c - n_c n . U).
        double want[3] = {0, 0, 0};
        for (amrex::BoxIterator it(r.box); it.ok(); ++it) {
            const auto p = it();
            for (int c = 0; c < 3; ++c) {
                want[c] += r(p[0], p[1], p[2], steer::kPvRate) * V
                           * (U[c] - cells(p[0], p[1], p[2], steer::kPvNx + c) * r(p[0], p[1], p[2], steer::kPvNormalSpeed));
            }
        }
        // The faces the solve moves: the blocked ones are replaced by their rows. A face on a periodic seam counts once.
        const amrex::MultiFab* Rc[3] = {&R.u, &R.v, &R.w};
        int nblocked = 0;
        for (int c = 0; c < 3; ++c) {
            const Gathered g = gather(*Rc[c], fc.c.geom), b = gather(fc.pv.blocked(c), fc.c.geom);
            double sum = 0;
            for (amrex::BoxIterator it(g.box); it.ok(); ++it) {
                const auto p = it();
                if ((c == 0 && p[0] == 16) || (c == 1 && p[1] == 8)) { continue; }
                if (b(p[0], p[1], p[2]) > 0) { ++nblocked; continue; }
                sum += g(p[0], p[1], p[2]) * V;
            }
            EXPECT_NEAR(sum, want[c], rtol * 1e3 * std::abs(want[0])) << "component " << c << " mgs " << mgs;
        }
        EXPECT_GT(nblocked, 20);
        EXPECT_GT(std::abs(want[2]), 1e-3);
        // The load from the stress alone (R = 0): the same totals.
        for (amrex::MultiFab* mf : {&R.u, &R.v, &R.w}) { mf->setVal(0); }
        const auto L = steer::pv_table_loads(fc.f, fc.c.mesh, fc.c.geom, fc.c.z, R, fc.q);
        for (int c = 0; c < 3; ++c) { EXPECT_NEAR(L[0].F[c], want[c], rtol * 1e3 * std::abs(want[0])) << "load component " << c; }
        // u growing with height: the stress differs from face to face. The load's force and moment are those of the
        // solve's sink on the faces it moves, at the faces' centres (a flat mesh: eta = z).
        fill(fc.q.u, [] (int, int, int k) { return 1 + 0.3 * k; });
        R = fc.sink();
        const steer::PvPanel& pan = fc.pv.panels().at(0);
        double F[3] = {0, 0, 0}, moment = 0;
        for (int c = 0; c < 3; ++c) {
            const Gathered g = gather(*Rc[c], fc.c.geom), b = gather(fc.pv.blocked(c), fc.c.geom);
            for (amrex::BoxIterator it(g.box); it.ok(); ++it) {
                const auto p = it();
                if ((c == 0 && p[0] == 16) || (c == 1 && p[1] == 8) || b(p[0], p[1], p[2]) > 0) { continue; }
                const double f = g(p[0], p[1], p[2]) * V;
                F[c] += f;
                const double xf[3] = {p[0] + (c == 0 ? 0.0 : 0.5), p[1] + (c == 1 ? 0.0 : 0.5), 0.1 * (p[2] + (c == 2 ? 0.0 : 0.5))};
                const double rr[3] = {xf[0] - pan.b[0], xf[1] - pan.b[1], xf[2] - pan.b[2]};
                double e[3] = {0, 0, 0};
                e[c] = f;
                moment += pan.a[0] * (rr[1] * e[2] - rr[2] * e[1]) + pan.a[1] * (rr[2] * e[0] - rr[0] * e[2])
                          + pan.a[2] * (rr[0] * e[1] - rr[1] * e[0]);
            }
        }
        for (amrex::MultiFab* mf : {&R.u, &R.v, &R.w}) { mf->setVal(0); }
        const auto L2 = steer::pv_table_loads(fc.f, fc.c.mesh, fc.c.geom, fc.c.z, R, fc.q);
        for (int c = 0; c < 3; ++c) { EXPECT_NEAR(L2[0].F[c], F[c], rtol * 1e3 * std::abs(F[0])) << "sheared load component " << c; }
        EXPECT_NEAR(L2[0].moment, moment, rtol * 1e3 * std::abs(F[0])) << "mgs " << mgs;
        EXPECT_GT(std::abs(moment), 1e-3);
    }
}

TEST (PvForcing, ImplicitDiagonalIsTheSinksDerivative)
{
    for (const int mgs : {16, 4}) {
        FCase fc({flat_table()}, mgs, 1e-4);
        fc.q.u.setVal(3);
        fc.q.v.setVal(1);
        fill(fc.q.w, [] (int i, int, int k) { return 0.01 * (k + 1) + 0.02 * i; });
        fc.f.update(fc.q.u, fc.q.v, fc.q.w);
        amrex::MultiFab A(fc.q.w.boxArray(), fc.q.w.DistributionMap(), steer::n_implicit_coefs, 0);
        A.setVal(1);
        fc.f.add_to_implicit(2, fc.open(), A);
        const Gathered a = gather(A, fc.c.geom), r = gather(fc.f.rate(), fc.c.geom);
        const Gathered R0 = gather(fc.sink().w, fc.c.geom);
        int nonzero = 0;
        // Columns 6 (an edge cell, both w faces open) and 7 (a blocked face at k = 5); faces around the panel.
        for (const int i : {6, 7}) {
            for (int k = 3; k <= 7; ++k) {
                if (i == 7 && k == 5) { continue; }
                const amrex::IntVect p(i, 3, k);
                bump(fc.q.w, p, 1, fc.c.geom);
                const double dR = gather(fc.sink().w, fc.c.geom)(i, 3, k) - R0(i, 3, k);
                bump(fc.q.w, p, -1, fc.c.geom);
                EXPECT_NEAR(a(i, 3, k, steer::coef_P) - 1, dR, rtol * 1e3) << p << " mgs " << mgs;
                nonzero += std::abs(dR) > 1e-6 ? 1 : 0;
            }
        }
        // In column 6 the edge cell's two faces, each 1/2 r (1 - 1/2).
        EXPECT_EQ(nonzero, 2);
        EXPECT_NEAR(a(6, 3, 5, steer::coef_P) - 1, 0.25 * r(6, 3, 5, steer::kPvRate), rtol * 1e3);
        EXPECT_GT(r(6, 3, 5, steer::kPvRate), 0.01);
        // The blocked face: an identity row.
        for (int m = 0; m < steer::n_implicit_coefs; ++m) { EXPECT_EQ(a(7, 3, 5, m), m == steer::coef_P ? 1 : 0) << m; }
    }
    // A panel in the first cell (below its centroid: no blocked face): the ground's w is a boundary row and not part
    // of the cell's mean, so its row gains nothing, and the high face (weight 1, n_z = 1) gains r (1 - 1) = 0.
    FCase g({steer::PvTable{8, 4, 90, 0, 2.8, 2.8, 0.03}}, 4, 1e-4);
    g.q.u.setVal(3);
    g.f.update(g.q.u, g.q.v, g.q.w);
    amrex::MultiFab A(g.q.w.boxArray(), g.q.w.DistributionMap(), steer::n_implicit_coefs, 0);
    A.setVal(1);
    g.f.add_to_implicit(2, g.open(), A);
    const Gathered a = gather(A, g.c.geom), r = gather(g.f.rate(), g.c.geom), wt = gather(g.f.weight(2), g.c.geom);
    EXPECT_GT(r(8, 3, 0, steer::kPvRate), 0.01);
    EXPECT_EQ(a(8, 3, 0, steer::coef_P), 1);
    EXPECT_EQ(a(8, 3, 1, steer::coef_P), 1);
    EXPECT_EQ(wt(8, 3, 0), 0);
    EXPECT_EQ(wt(8, 3, 1), 1);
}

TEST (PvForcing, BlockedFacesAreFixedRowsWithClosedFluxes)
{
    for (const int mgs : {16, 4}) {
        FCase fc({flat_table()}, mgs, 1e-4);
        const Gathered bz = gather(fc.pv.blocked(2), fc.c.geom);
        double nb = 0;
        for (double x : bz.v) { nb += x; }
        EXPECT_EQ(nb, 4);
        for (const int d : {0, 1}) {
            for (double x : gather(fc.pv.blocked(d), fc.c.geom).v) { EXPECT_EQ(x, 0); }
        }
        // The mass flux's area: 0 on the blocked faces, dx dy elsewhere.
        const Gathered fa = gather(fc.c.mesh.flux_area(2), fc.c.geom);
        for (amrex::BoxIterator it(fa.box); it.ok(); ++it) {
            const auto p = it();
            EXPECT_NEAR(fa(p[0], p[1], p[2]), bz(p[0], p[1], p[2]) > 0 ? 0.0 : 1.0, rtol) << p;
        }
        // The viscous fluxes of u and v through z-faces: closed where both cells of the row hold a blocked face, half
        // where one does; the others stay.
        amrex::Array<amrex::Array<amrex::MultiFab, AMREX_SPACEDIM>, AMREX_SPACEDIM> G;
        for (int c = 0; c < 3; ++c) {
            steer::define_cv_fluxes(steer::velocity_loc(c), fc.c.ba, fc.c.dm, G[static_cast<std::size_t>(c)]);
            for (auto& g : G[static_cast<std::size_t>(c)]) { g.setVal(1); }
        }
        fc.f.close_viscous_fluxes(fc.open(), G);
        const Gathered g02 = gather(G[0][2], fc.c.geom), g12 = gather(G[1][2], fc.c.geom);
        EXPECT_EQ(g02(8, 3, 5), 0);
        EXPECT_EQ(g02(7, 3, 5), 0.5);
        EXPECT_EQ(g02(9, 3, 5), 0.5);
        EXPECT_EQ(g02(6, 3, 5), 1);
        EXPECT_EQ(g02(8, 3, 4), 1);
        EXPECT_EQ(g12(7, 4, 5), 0);
        EXPECT_EQ(g12(7, 3, 5), 0.5);
        EXPECT_EQ(g12(7, 2, 5), 1);
        for (const auto cd : {std::pair{0, 1}, std::pair{1, 0}, std::pair{2, 0}, std::pair{2, 1}}) {
            for (double x : gather(G[static_cast<std::size_t>(cd.first)][static_cast<std::size_t>(cd.second)], fc.c.geom).v) {
                EXPECT_EQ(x, 1) << cd.first << cd.second;
            }
        }
        // The implicit couplings of u through the same z-faces.
        amrex::MultiFab A(fc.q.u.boxArray(), fc.q.u.DistributionMap(), steer::n_implicit_coefs, 0);
        A.setVal(1);
        fc.f.add_to_implicit(0, fc.open(), A);
        const Gathered a = gather(A, fc.c.geom);
        EXPECT_EQ(a(8, 3, 5, steer::coef_ZM), 0);
        EXPECT_EQ(a(8, 3, 5, steer::coef_ZP), 1);
        EXPECT_EQ(a(7, 3, 5, steer::coef_ZM), 0.5);
        EXPECT_EQ(a(8, 3, 4, steer::coef_ZP), 0);
        EXPECT_EQ(a(8, 3, 4, steer::coef_ZM), 1);
        EXPECT_EQ(a(8, 3, 5, steer::coef_XM), 1);
        // The rows: R = q and mask = 1 on the blocked faces only.
        fc.q.w.setVal(0.25);
        steer::ResidualFields R;
        R.define(fc.c.ba, fc.c.dm);
        for (amrex::MultiFab* mf : {&R.u, &R.v, &R.w}) { mf->setVal(7); }
        fc.f.apply_rows(fc.q.u, fc.q.v, fc.q.w, R.u, R.v, R.w);
        amrex::MultiFab mask(fc.q.w.boxArray(), fc.q.w.DistributionMap(), 1, 0);
        mask.setVal(0);
        fc.f.add_fixed_rows(2, mask);
        const Gathered Rw = gather(R.w, fc.c.geom), m = gather(mask, fc.c.geom);
        for (amrex::BoxIterator it(Rw.box); it.ok(); ++it) {
            const auto p = it();
            const bool b = bz(p[0], p[1], p[2]) > 0;
            EXPECT_EQ(Rw(p[0], p[1], p[2]), b ? 0.25 : 7) << p;
            EXPECT_EQ(m(p[0], p[1], p[2]), b ? 1 : 0) << p;
        }
        for (double x : gather(R.u, fc.c.geom).v) { EXPECT_EQ(x, 7); }
    }
}

TEST (PvLoads, ManufacturedResidualGivesTheForceAndTheMoment)
{
    const double V = 0.1;
    // The table in the middle and across the periodic seam at x = 0.
    for (const double xc : {8.0, 0.0}) {
        for (const int mgs : {16, 4}) {
            FCase fc({flat_table(xc)}, mgs, 1e-4);
            const steer::PvPanel& s = fc.pv.panels().at(0);
            ASSERT_NEAR(std::abs(s.a[1]), 1, 1e-14);
            EXPECT_NEAR(s.b[2], 0.53, 1e-14);
            steer::ResidualFields R;
            R.define(fc.c.ba, fc.c.dm);
            for (amrex::MultiFab* mf : {&R.u, &R.v}) { mf->setVal(0); }
            // R_w = x_f - b_x at the z-faces' centres, to the nearest periodic image: F_z = 0 and
            // M = sum -V r_x (r_y a_x - r_x a_y) = V a_y sum r_x^2 = V a_y 4 (1/2)^2.
            auto rx = [&] (int i) { double x = i + 0.5 - xc; return x - 16 * std::nearbyint(x / 16); };
            fill(R.w, [&] (int i, int, int) { return rx(i); });
            // No update: the rates are 0, only the blocked faces count.
            auto L = steer::pv_table_loads(fc.f, fc.c.mesh, fc.c.geom, fc.c.z, R, fc.q);
            ASSERT_EQ(L.size(), 1u);
            EXPECT_NEAR(L[0].F[2], 0, rtol);
            EXPECT_NEAR(L[0].moment, V * s.a[1], rtol) << "xc " << xc << " mgs " << mgs;
            EXPECT_EQ(L[0].F[0], 0);
            EXPECT_EQ(L[0].F[1], 0);
            // R_w = 1: F_z = -4 V, M = V a_y sum r_x = 0.
            R.w.setVal(1);
            L = steer::pv_table_loads(fc.f, fc.c.mesh, fc.c.geom, fc.c.z, R, fc.q);
            EXPECT_NEAR(L[0].F[2], -4 * V, rtol);
            EXPECT_NEAR(L[0].moment, 0, rtol);
        }
    }
}

TEST (PvLoads, WallStressGivesTheDragOfBothFaces)
{
    const double U = 3, V = 1, ut = std::sqrt(U * U + V * V), z0 = 1e-4;
    for (const int mgs : {16, 4}) {
        FCase fc({flat_table()}, mgs, z0);
        fc.q.u.setVal(U);
        fc.q.v.setVal(V);
        fc.f.update(fc.q.u, fc.q.v, fc.q.w);
        steer::ResidualFields R;
        R.define(fc.c.ba, fc.c.dm);
        for (amrex::MultiFab* mf : {&R.u, &R.v, &R.w}) { mf->setVal(0); }
        const auto L = steer::pv_table_loads(fc.f, fc.c.mesh, fc.c.geom, fc.c.z, R, fc.q);
        // F = 2 A u*^2 U / |u_t| over the panel's area 2.8^2.
        const double us2 = ustar2(ut, 0.05, z0), area = 2.8 * 2.8;
        const double Fx = 2 * area * us2 * U / ut, Fy = 2 * area * us2 * V / ut;
        EXPECT_NEAR(L[0].F[0], Fx, rtol * Fx) << "mgs " << mgs;
        EXPECT_NEAR(L[0].F[1], Fy, rtol * Fx);
        EXPECT_NEAR(L[0].F[2], 0, rtol * Fx);
        // The x-faces' centres are at eta 0.55, 0.02 m above the axis (a along y): M = 0.02 a_y F_x.
        const double ay = fc.pv.panels()[0].a[1];
        EXPECT_NEAR(L[0].moment, 0.02 * ay * Fx, rtol * 1e2 * Fx);
    }
}
