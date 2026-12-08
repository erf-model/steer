#ifndef STEER_PV_TEST_HELPERS_H_
#define STEER_PV_TEST_HELPERS_H_

// Shared set-up of the PV unit tests (test_PvForcing.cpp, test_PvHeat.cpp): 16 x 8 x 20 cells of 1 m x 1 m x 0.1 m,
// periodic in x and y, one box or 4 x 4 cell boxes, with a flat panel 2.8 m x 2.8 m at eta = 0.53 m.

#include "LaminarTestHelpers.H"
#include "PvForcing.H"
#include "Residual.H"

#include <AMReX_ParallelDescriptor.H>

#include <algorithm>
#include <cmath>
#include <functional>
#include <type_traits>
#include <vector>

namespace steer::pvtest {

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

inline Gathered gather (const amrex::MultiFab& f, const amrex::Geometry& geom)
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
inline void fill (amrex::MultiFab& mf, const std::function<double(int, int, int)>& f)
{
    for (amrex::MFIter mfi(mf, false); mfi.isValid(); ++mfi) {
        const auto a = mf.array(mfi);
        amrex::LoopOnCpu(mfi.fabbox(), [&] (int i, int j, int k) { a(i, j, k) = static_cast<amrex::Real>(f(i, j, k)); });
    }
}

// mf(p) += dv at the valid point p (on the box that holds it), then the ghosts again.
inline void bump (amrex::MultiFab& mf, const amrex::IntVect& p, double dv, const amrex::Geometry& geom)
{
    for (amrex::MFIter mfi(mf, false); mfi.isValid(); ++mfi) {
        if (mfi.validbox().contains(p)) { mf[mfi](p) += static_cast<amrex::Real>(dv); }
    }
    mf.FillBoundary(geom.periodicity());
}

inline double overlap (double a, double b, double c, double d) { return std::max(0.0, std::min(b, d) - std::max(a, c)); }

// The flat panel: x in 6.6..9.4, y in 2.6..5.4, at eta = 0.53 (azimuth 90: the chord along x).
inline steer::PvTable flat_table (double xc = 8) { return steer::PvTable{xc, 4, 90, 0, 2.8, 2.8, 0.53}; }

inline double flat_area (int i, int j, int k, double xc = 8)
{
    return k == 5 ? overlap(i, i + 1, xc - 1.4, xc + 1.4) * overlap(j, j + 1, 2.6, 5.4) : 0.0;
}

inline double ustar2 (double ut, double d, double z0)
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

} // namespace steer::pvtest

#endif
