// The mass_inflow_outflow lateral face (BoundaryConditions.H): inflow where
// the inflow profile enters the domain, outflow where it leaves, point by
// point at each ghost point's height above the ground. The profile here veers
// with height, so every lateral face has points of both roles, and the ground
// is a ridge whose height varies along the x faces, so the role changes along
// a face as well as with height.
#include "BoundaryConditions.H"
#include "BoundaryConditions_K.H"
#include "ImplicitOperator.H"
#include "Initializer.H"
#include "MassFlux.H"
#include "Poisson.H"
#include "Residual.H"
#include "Simplec.H"
#include "TransportTestHelpers.H"

#include <AMReX_ParmParse.H>

#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <fstream>
#include <limits>
#include <sstream>
#include <string>

namespace {

using steer::BoundaryConditions;
using steer::BoundaryInputs;
using steer::FaceType;
using steer::InflowProfileOptions;
using steer::Loc;
using steer::PoissonFace;
using steer::ptest::PCase;
using steer::trtest::tol;

const steer::BuoyancyOptions kBuoy{};
const steer::CoriolisOptions kNoCoriolis{};

double ridge (double x, double y) { return 40 * 0.5 * (1 - std::cos(2 * M_PI * y / 800)) + 10 * x / 1000; }

PCase mesh_case ()
{
    PCase c;
    c.in.mesh.n_cell = amrex::IntVect(16, 12, 8);
    c.in.mesh.prob_hi = {1000, 800, 500};
    c.in.mesh.is_periodic = {0, 0, 0};
    c.in.mesh.max_grid_size = {8, 8};
    c.in.mesh.dz0 = amrex::Real(500 * 0.06 / (std::pow(1.06, 8) - 1));
    c.in.mesh.stretch_ratio = amrex::Real(1.06);
    c.in.mesh.stretch_ratio_given = true;
    c.in.terrain.smoothing = 0;
    c.make(ridge);
    return c;
}

// A veering profile: near the ground the wind blows towards -x and +y, aloft towards +x and -y. u changes sign
// at 50 m, v at 100 m, so on xlo the profile enters above 50 m and leaves below, on xhi the reverse; likewise y.
const char* const kVeering = "# z u v theta k\n0 -1 3 300 0.5\n50 0 2 300.5 0.4\n100 3 0 301 0.3\n200 6 -2 302 0.2\n600 8 -3 304 0.1\n";

BoundaryInputs mixed_inputs (const std::string& table = kVeering, double angle = 6)
{
    const std::string fname = "ut_mio_profile.txt";
    if (amrex::ParallelDescriptor::IOProcessor()) {
        std::ofstream os(fname);
        os << table;
    }
    amrex::ParallelDescriptor::Barrier();
    BoundaryInputs in;
    const FaceType m = FaceType::mass_inflow_outflow;
    in.face = {m, m, FaceType::slip_wall, m, m, FaceType::slip_wall};
    in.inflow.kind = InflowProfileOptions::Kind::file;
    in.inflow.file = fname;
    in.theta_ref.z = {0, 600};
    in.theta_ref.theta = {300, 304};
    in.mio_inflow_angle = static_cast<amrex::Real>(angle);
    return in;
}

amrex::FArrayBox host_copy (const amrex::MultiFab& mf, const amrex::MFIter& mfi)
{
    amrex::FArrayBox f(mf[mfi].box(), mf.nComp(), amrex::The_Pinned_Arena());
    f.copy<amrex::RunOn::Device>(mf[mfi], mf[mfi].box());
    amrex::Gpu::streamSynchronize();
    return f;
}

// The height above the ground of point (i, j, k) of location type t, as the code computes it (lateral node indices
// clamped to the stored nodes, vertical ones extrapolated), from a host copy of the nodes.
double node_z (const amrex::FArrayBox& z, int i, int j, int k)
{
    const int lo = z.box().smallEnd(2), hi = z.box().bigEnd(2);
    i = std::max(z.box().smallEnd(0), std::min(z.box().bigEnd(0), i));
    j = std::max(z.box().smallEnd(1), std::min(z.box().bigEnd(1), j));
    if (k < lo) { return z(amrex::IntVect(i, j, lo)) + (lo - k) * (double(z(amrex::IntVect(i, j, lo))) - z(amrex::IntVect(i, j, lo + 1))); }
    if (k > hi) { return z(amrex::IntVect(i, j, hi)) + (k - hi) * (double(z(amrex::IntVect(i, j, hi))) - z(amrex::IntVect(i, j, hi - 1))); }
    return z(amrex::IntVect(i, j, k));
}
double height (const amrex::FArrayBox& z, int t, int i, int j, int k)
{
    const int nx = (t & 1) ? 1 : 2, ny = (t & 2) ? 1 : 2, nz = (t & 4) ? 1 : 2;
    double s = 0, g = 0;
    for (int a = 0; a < nx; ++a) {
        for (int b = 0; b < ny; ++b) {
            for (int c = 0; c < nz; ++c) { s += node_z(z, i + a, j + b, k + c); }
            g += node_z(z, i + a, j + b, 0);
        }
    }
    return s / (nx * ny * nz) - g / (nx * ny);
}

// Whether the profile enters through face (d, lo) at height h steeper than angle (degrees): the normal velocity is
// fixed there. An independent copy of the rule.
bool fixes (const steer::InflowProfile::View& p, int d, bool lo, double h, double angle)
{
    amrex::Real u, v, t, k, nut;
    p.eval(static_cast<amrex::Real>(h), u, v, t, k, nut);
    const double un = ((d == 0) ? u : v) * (lo ? 1 : -1);
    const double s = angle >= 90 ? 1.0 : std::sin(angle * M_PI / 180);
    return un > 0 && un > s * std::hypot(double(u), double(v));
}

// Whether the profile enters through face (d, lo) at height h: an independent copy of the rule, on the host view.
bool enters (const steer::InflowProfile::View& p, int d, bool lo, double h)
{
    amrex::Real u, v, t, k, nut;
    p.eval(static_cast<amrex::Real>(h), u, v, t, k, nut);
    const double un = (d == 0) ? u : v;
    return lo ? un > 0 : un < 0;
}

void fill_state (steer::State& q, const PCase& c)
{
    q.define(c.ba, c.dm);
    amrex::MultiFab::Copy(q.z_phys_nd, c.z, 0, 0, 1, c.z.nGrow());
    const auto fl = steer::trtest::make_flow(c, 0);
    const amrex::Array<amrex::MultiFab*, 3> vel{&q.u, &q.v, &q.w};
    for (int d = 0; d < 3; ++d) {
        steer::trtest::fill_loc(*vel[d], steer::velocity_loc(d), c, [&] (double x, double y, double z) { return 0.5 + fl.vel(d, x, y, z); });
    }
    steer::trtest::fill_loc(q.theta, Loc::cell, c, [&] (double x, double y, double z) { return 301 + fl.q(x, y, z); });
    steer::trtest::fill_loc(q.tke, Loc::cell, c, [&] (double x, double y, double z) { return 0.3 + 0.1 * fl.q(x, y, z); });
    steer::trtest::fill_loc(q.p, Loc::cell, c, [&] (double x, double y, double z) { return 2 * fl.q(x, y, z); });
}

} // namespace

// ---------------------------------------------------------------------------
// The ghost fill on all four lateral faces. At every ghost point the role is
// the profile's at that point's own height: where it enters, the tangential
// velocity, theta and k ghosts hold the profile there (w: 0); where it
// leaves, they mirror the cells inside (even). The normal velocity is the
// profile (face point and ghosts) where the profile enters steeper than
// bc.mio_inflow_angle, else even with its face point not written; p is odd.
// Both roles occur on every face, and with 6 degrees both normal-velocity
// roles too (the test is not vacuous); 0 fixes every entering point and 90
// none. Every ghost is finite.
void check_ghosts (double angle)
{
    SCOPED_TRACE("bc.mio_inflow_angle = " + std::to_string(angle));
    PCase c = mesh_case();
    steer::State q;
    fill_state(q, c);
    for (auto* mf : {&q.u, &q.v, &q.w, &q.p, &q.theta, &q.tke}) { mf->setBndry(std::numeric_limits<amrex::Real>::quiet_NaN()); }
    amrex::MultiFab u0(q.u.boxArray(), q.u.DistributionMap(), 1, 0), v0(q.v.boxArray(), q.v.DistributionMap(), 1, 0);
    amrex::MultiFab::Copy(u0, q.u, 0, 0, 1, 0);
    amrex::MultiFab::Copy(v0, q.v, 0, 0, 1, 0);
    BoundaryConditions bc(mixed_inputs(kVeering, angle), c.geom, c.mesh, kNoCoriolis);
    bc.fill_ghosts(q, nullptr, kBuoy);
    const auto p = bc.profile().host_view();
    const int nx = 16, ny = 12;
    int n_in[4] = {0, 0, 0, 0}, n_out[4] = {0, 0, 0, 0}, n_fixed = 0, n_free = 0;
    const double rt = tol(1e-12, 1e-5);
    for (amrex::MFIter mfi(q.p, false); mfi.isValid(); ++mfi) {
        const amrex::Box vb = mfi.validbox();
        const auto z = host_copy(q.z_phys_nd, mfi);
        const auto u = host_copy(q.u, mfi), v = host_copy(q.v, mfi), w = host_copy(q.w, mfi), pp = host_copy(q.p, mfi),
                   t = host_copy(q.theta, mfi), k = host_copy(q.tke, mfi), ub = host_copy(u0, mfi),
                   vb0 = host_copy(v0, mfi);
        for (const auto* f : {&u, &v, &w, &pp, &t, &k}) {
            amrex::LoopOnCpu(f->box(), [&] (int i, int j, int kk) { EXPECT_TRUE(std::isfinite(double((*f)(amrex::IntVect(i, j, kk))))) << i << " " << j << " " << kk; });
        }
        // A cell field at ghost g (layer 1 or 2) of face (d, lo): profile where it enters, else the even mirror.
        auto check_cell = [&] (const amrex::FArrayBox& f, int comp, int d, bool lo, const amrex::IntVect& g, const amrex::IntVect& m) {
            const double h = height(z, 0, g[0], g[1], g[2]);
            amrex::Real pu, pv, pt, pk, pn;
            p.eval(static_cast<amrex::Real>(h), pu, pv, pt, pk, pn);
            const double want = enters(p, d, lo, h) ? (comp == 3 ? double(pt) : double(pk)) : double(f(m));
            EXPECT_NEAR(f(g), want, rt * (1 + std::abs(want))) << "field " << comp << " face " << d << lo << " at " << g;
            return enters(p, d, lo, h);
        };
        amrex::LoopOnCpu(vb, [&] (int i, int j, int kk) {
            for (int d = 0; d < 2; ++d) {
                for (const bool lo : {true, false}) {
                    const int n = d == 0 ? nx : ny;
                    const int ix = d == 0 ? i : j;
                    if (ix != (lo ? 0 : n - 1)) { continue; }
                    const int s = lo ? -1 : 1;
                    auto at = [&] (int off) { amrex::IntVect iv(i, j, kk); iv[d] = (lo ? 0 : n - 1) + s * off; return iv; };
                    // cell fields: ghost layer L mirrors cell L - 1 inside
                    for (int L = 1; L <= 2; ++L) {
                        const bool e = check_cell(t, 3, d, lo, at(L), at(1 - L));
                        check_cell(k, 4, d, lo, at(L), at(1 - L));
                        if (L == 1) { (e ? n_in : n_out)[2 * d + (lo ? 0 : 1)] += 1; }
                        EXPECT_EQ(pp(at(L)), -pp(at(1 - L))) << "p odd";
                    }
                    // the normal velocity: the profile where it enters steeply, else even about the face
                    // point, which keeps its value
                    const amrex::FArrayBox& un = d == 0 ? u : v;
                    const amrex::FArrayBox& un0 = d == 0 ? ub : vb0;
                    const int tn = d == 0 ? 1 : 2;
                    amrex::IntVect fp(i, j, kk);
                    fp[d] = lo ? 0 : n;
                    const bool fx = fixes(p, d, lo, height(z, tn, fp[0], fp[1], fp[2]), angle);
                    (fx ? n_fixed : n_free) += 1;
                    for (int L = 0; L <= 2; ++L) {
                        amrex::IntVect g = fp, m = fp;
                        g[d] += (lo ? -L : L);
                        m[d] -= (lo ? -L : L);
                        if (fx) {
                            amrex::Real pu, pv, pt, pk, pn;
                            p.eval(static_cast<amrex::Real>(height(z, tn, g[0], g[1], g[2])), pu, pv, pt, pk, pn);
                            const double want = d == 0 ? pu : pv;
                            EXPECT_NEAR(un(g), want, rt * (1 + std::abs(want))) << "fixed normal velocity at " << g;
                        } else if (L == 0) {
                            EXPECT_EQ(un(fp), un0(fp)) << "free face point untouched at " << fp;
                        } else {
                            EXPECT_EQ(un(g), un(m)) << "normal velocity even at " << g;
                        }
                    }
                    // the tangential velocity (the other lateral component) and w at their own heights
                    const amrex::FArrayBox& ut = d == 0 ? v : u;
                    const int tt = d == 0 ? 2 : 1;   // YF on x faces, XF on y faces
                    for (int L = 1; L <= 2; ++L) {
                        const amrex::IntVect g = at(L), m = at(1 - L);
                        // v at j = 0 is the ylo face's normal velocity: the y faces fill after the x faces and
                        // write it at its fixed points, ghost columns included (as an inflow face does).
                        const bool corner = (d == 0 && j == 0);
                        const double h = height(z, tt, g[0], g[1], g[2]);
                        amrex::Real pu, pv, pt, pk, pn;
                        p.eval(static_cast<amrex::Real>(h), pu, pv, pt, pk, pn);
                        const double want = enters(p, d, lo, h) ? double(d == 0 ? pv : pu) : double(ut(m));
                        if (!corner) { EXPECT_NEAR(ut(g), want, rt * (1 + std::abs(want))) << "tangential at " << g; }
                        const double hw = height(z, 4, g[0], g[1], g[2]);
                        // w on the ground is the no-flux value (fill_no_flux_w, after the lateral faces): not this face's
                        if (kk == 0) { continue; }
                        const double ww = enters(p, d, lo, hw) ? 0.0 : double(w(m));
                        EXPECT_NEAR(w(g), ww, rt * (1 + std::abs(ww))) << "w at " << g;
                    }
                }
            }
        });
    }
    for (int f = 0; f < 4; ++f) {
        amrex::ParallelDescriptor::ReduceIntSum(n_in[f]);
        amrex::ParallelDescriptor::ReduceIntSum(n_out[f]);
        EXPECT_GT(n_in[f], 0) << "face " << f;
        EXPECT_GT(n_out[f], 0) << "face " << f;
    }
    amrex::ParallelDescriptor::ReduceIntSum(n_fixed);
    amrex::ParallelDescriptor::ReduceIntSum(n_free);
    if (angle >= 90) { EXPECT_EQ(n_fixed, 0); }
    else { EXPECT_GT(n_fixed, 0); }
    EXPECT_GT(n_free, 0);   // the leaving points
}

TEST(MassInflowOutflow, GhostsFollowTheProfileRolePerPoint)
{
    for (const double angle : {0.0, 6.0, 90.0}) { check_ghosts(angle); }
}

// ---------------------------------------------------------------------------
// The implicit side: the folded coefficients applied to a field with zeroed
// ghosts equal the unfolded ones applied to the field with the homogeneous
// fill, for every equation, so the per-point fold takes the fill's role at
// each point. w's ground and top points are Dirichlet (slip walls), and so
// are the lateral points where the profile enters more steeply than
// bc.mio_inflow_angle (the normal velocity is fixed there).
namespace {
// The largest difference between the folded and the unfolded implicit operators (relative to the latter), per
// equation u, v, w, theta, k.
std::array<double, 5> fold_mismatch (const PCase& c, const BoundaryInputs& bin, amrex::Long* fixed_rows_out = nullptr)
{
    std::array<double, 5> rel{};
    std::array<amrex::Long, 2> fixed_rows{0, 0};
    steer::State q;
    fill_state(q, c);
    BoundaryConditions bc(bin, c.geom, c.mesh, kNoCoriolis);
    bc.fill_ghosts(q, nullptr, kBuoy);
    amrex::MultiFab nu(c.ba, c.dm, 1, 1);
    nu.setVal(3.0);
    amrex::Array<amrex::MultiFab, 3> F;
    steer::transport_fluxes(q.u, q.v, q.w, q.z_phys_nd, c.mesh, c.geom, F);
    steer::State v;
    v.define(c.ba, c.dm);
    amrex::MultiFab::Copy(v.z_phys_nd, c.z, 0, 0, 1, c.z.nGrow());
    const amrex::MultiFab* qf[5] = {&q.u, &q.v, &q.w, &q.theta, &q.tke};
    amrex::MultiFab* vf[5] = {&v.u, &v.v, &v.w, &v.theta, &v.tke};
    for (int n = 0; n < 5; ++n) { amrex::MultiFab::Copy(*vf[n], *qf[n], 0, 0, 1, 0); }
    v.p.setVal(0.0);
    bc.fill_ghosts(v, nullptr, kBuoy, true);
    using E = steer::Equation;
    const E eqs[5] = {E::u, E::v, E::w, E::theta, E::tke};
    const Loc locs[5] = {Loc::xface, Loc::yface, Loc::zface, Loc::cell, Loc::cell};
    for (int n = 0; n < 5; ++n) {
        amrex::MultiFab A, Af, out_f(vf[n]->boxArray(), c.dm, 1, 0), out_u(vf[n]->boxArray(), c.dm, 1, 0);
        steer::implicit_coefficients(locs[n], {&F[0], &F[1], &F[2]}, nu, q.z_phys_nd, c.mesh, c.geom, A);
        Af.define(A.boxArray(), c.dm, steer::n_implicit_coefs, 0);
        amrex::MultiFab::Copy(Af, A, 0, 0, steer::n_implicit_coefs, 0);
        bc.apply_to_implicit(eqs[n], locs[n], q.z_phys_nd, Af);
        steer::apply_implicit(locs[n], A, *vf[n], c.mesh, out_u);
        amrex::MultiFab vz(vf[n]->boxArray(), c.dm, 1, 2);
        amrex::MultiFab::Copy(vz, *vf[n], 0, 0, 1, 2);
        const amrex::Box dom = amrex::convert(c.geom.Domain(), vz.ixType());
        for (amrex::MFIter mfi(vz, false); mfi.isValid(); ++mfi) {
            amrex::FArrayBox h = host_copy(vz, mfi);
            amrex::LoopOnCpu(h.box(), [&] (int i, int j, int k) {
                if (!dom.contains(amrex::IntVect(i, j, k))) { h(amrex::IntVect(i, j, k)) = 0; }
            });
            vz[mfi].copy<amrex::RunOn::Device>(h, h.box());
            amrex::Gpu::streamSynchronize();
        }
        steer::apply_implicit(locs[n], Af, vz, c.mesh, out_f);
        // The Dirichlet rows (w on the ground and the top; u, v where the profile enters steeply) are the
        // identity, and no other row is.
        amrex::MultiFab mask;
        if (n < 3) { bc.dirichlet_rows(eqs[n], locs[n], c.mesh, q.z_phys_nd, mask); }
        double worst = 0, scale = 0;
        for (amrex::MFIter mfi(out_f, false); mfi.isValid(); ++mfi) {
            const auto a = host_copy(out_f, mfi), b = host_copy(out_u, mfi), af = host_copy(Af, mfi);
            amrex::FArrayBox mk;
            if (n < 3) { mk = host_copy(mask, mfi); }
            amrex::LoopOnCpu(mfi.validbox(), [&] (int i, int j, int k) {
                const amrex::IntVect iv(i, j, k);
                const bool dir = n < 3 && mk(iv) > 0;
                if (n == 2) { EXPECT_EQ(dir, k == 0 || k == 8) << iv; }
                if (n < 2 && dir) { fixed_rows[static_cast<std::size_t>(n)] += 1; }
                if (dir) {
                    EXPECT_EQ(af(iv, steer::coef_P), 1);
                    for (int m = 1; m < steer::n_implicit_coefs; ++m) { EXPECT_EQ(af(iv, m), 0); }
                    return;
                }
                worst = std::max(worst, std::abs(double(a(iv)) - b(iv)));
                scale = std::max(scale, std::abs(double(b(iv))));
            });
        }
        amrex::ParallelDescriptor::ReduceRealMax(worst);
        amrex::ParallelDescriptor::ReduceRealMax(scale);
        EXPECT_GT(scale, 0.0) << "equation " << n;
        rel[static_cast<std::size_t>(n)] = worst / scale;
    }
    if (fixed_rows_out != nullptr) {
        amrex::Long nf = fixed_rows[0] + fixed_rows[1];
        amrex::ParallelDescriptor::ReduceLongSum(nf);
        *fixed_rows_out = nf;
    }
    return rel;
}
} // namespace

TEST(MassInflowOutflow, FoldsMatchTheHomogeneousFill)
{
    const PCase c = mesh_case();
    for (const double angle : {0.0, 6.0, 90.0}) {
        amrex::Long fixed = 0;
        const auto rel = fold_mismatch(c, mixed_inputs(kVeering, angle), &fixed);
        for (int n = 0; n < 5; ++n) { EXPECT_LE(rel[static_cast<std::size_t>(n)], tol(1e-12, 1e-5)) << "equation " << n << " angle " << angle; }
        if (angle >= 90) { EXPECT_EQ(fixed, 0); }
        else { EXPECT_GT(fixed, 0) << angle; }
    }
}

// The fold takes the role of the ghost point, as the fill does, not of the
// row on the face: a profile whose u changes sign between the height of the
// edge cell (0, j, k) on xlo and that of its ghost (-1, j, k) gives those two
// points different roles there, and the folds still match the fill.
TEST(MassInflowOutflow, FoldTakesTheGhostPointsRole)
{
    const PCase c = mesh_case();
    double hr = 0, hg = 0;
    for (amrex::MFIter mfi(c.z, false); mfi.isValid(); ++mfi) {
        if (mfi.validbox().smallEnd(0) != 0 || mfi.validbox().smallEnd(1) != 0) { continue; }
        const auto z = host_copy(c.z, mfi);
        hr = height(z, 0, 0, 3, 3);
        hg = height(z, 0, -1, 3, 3);
    }
    amrex::ParallelDescriptor::ReduceRealSum(hr);
    amrex::ParallelDescriptor::ReduceRealSum(hg);
    ASSERT_GT(std::abs(hr - hg), 1e-3) << hr << " " << hg;
    // u = 1 - 2 (z < zs), with the switch midway between the two heights.
    const double zs = 0.5 * (hr + hg), e = 0.25 * std::abs(hr - hg);
    std::ostringstream t;
    t.precision(17);
    t << "# z u v theta k\n0 -1 1 300 0.5\n" << zs - e << " -1 1 300.5 0.4\n" << zs + e << " 1 1 300.5 0.4\n600 1 1 304 0.1\n";
    const auto rel = fold_mismatch(c, mixed_inputs(t.str()));
    for (int n = 0; n < 5; ++n) { EXPECT_LE(rel[static_cast<std::size_t>(n)], tol(1e-12, 1e-5)) << "equation " << n; }
}

// A normal component of exactly 0 counts as leaving (the even mirror), on
// both sides: at the table's row z = 50 m of kVeering u is 0.
TEST(MassInflowOutflow, ZeroNormalWindLeaves)
{
    const PCase c = mesh_case();
    BoundaryConditions bc(mixed_inputs(), c.geom, c.mesh, kNoCoriolis);
    const auto p = bc.profile().host_view();
    EXPECT_FALSE(steer::bc_detail::profile_enters(p, 0, true, 50));
    EXPECT_FALSE(steer::bc_detail::profile_enters(p, 0, false, 50));
    EXPECT_FALSE(steer::bc_detail::profile_enters(p, 1, true, 100));
    EXPECT_FALSE(steer::bc_detail::profile_enters(p, 1, false, 100));
    EXPECT_TRUE(steer::bc_detail::profile_enters(p, 0, true, 60));
    EXPECT_TRUE(steer::bc_detail::profile_enters(p, 0, false, 40));
    EXPECT_TRUE(steer::bc_detail::profile_enters(p, 1, true, 90));
    EXPECT_TRUE(steer::bc_detail::profile_enters(p, 1, false, 110));
}


// ---------------------------------------------------------------------------
// bc.outflow_transport = mirror acts where the profile leaves: there the
// ghost transport fluxes are the outflow face's mirror (the normal flux
// continued linearly, the others copied from inside); where it enters they
// stay those computed from the ghost velocities. Both occur on each face.
TEST(MassInflowOutflow, TransportMirrorOnlyWhereTheProfileLeaves)
{
    PCase c = mesh_case();
    steer::State q;
    fill_state(q, c);
    BoundaryConditions bc(mixed_inputs(), c.geom, c.mesh, kNoCoriolis);
    bc.fill_ghosts(q, nullptr, kBuoy);
    amrex::Array<amrex::MultiFab, 3> F0, F1;
    steer::transport_fluxes(q.u, q.v, q.w, q.z_phys_nd, c.mesh, c.geom, F0);
    steer::transport_fluxes(q.u, q.v, q.w, q.z_phys_nd, c.mesh, c.geom, F1);
    bc.outflow_transport(F1, q.z_phys_nd);
    const auto p = bc.profile().host_view();
    const int ncell[2] = {16, 12};
    int seen_in = 0, seen_out = 0;
    for (int cc = 0; cc < 3; ++cc) {
        const int T = cc == 0 ? 1 : cc == 1 ? 2 : 4;
        for (amrex::MFIter mfi(F1[cc], false); mfi.isValid(); ++mfi) {
            const amrex::Box vb = mfi.validbox();
            const auto z = host_copy(q.z_phys_nd, mfi);
            const auto f0 = host_copy(F0[cc], mfi), f1 = host_copy(F1[cc], mfi);
            for (int d = 0; d < 2; ++d) {
                for (const bool lo : {true, false}) {
                    const bool normal = (cc == d);
                    const int face = lo ? 0 : (normal ? ncell[d] : ncell[d] - 1);   // the face point (normal) or edge cell
                    if (lo ? vb.smallEnd(d) != 0 : vb.bigEnd(d) != face) { continue; }
                    amrex::Box slab = vb;
                    slab.setSmall(d, face);
                    slab.setBig(d, face);
                    // the other lateral direction inside the domain (the corners are the later face's)
                    amrex::LoopOnCpu(slab, [&] (int i, int j, int k) {
                        amrex::IntVect g(i, j, k);
                        g[d] += lo ? -1 : 1;
                        const double h = height(z, T, g[0], g[1], g[2]);
                        double want = f0(g);
                        if (!enters(p, d, lo, h)) {
                            amrex::IntVect fi(i, j, k), m(i, j, k);
                            if (normal) { m[d] -= lo ? -1 : 1; want = 2 * double(f0(fi)) - f0(m); }
                            else { want = f0(fi); }
                            ++seen_out;
                        } else {
                            ++seen_in;
                        }
                        EXPECT_NEAR(f1(g), want, tol(1e-12, 1e-5) * (1 + std::abs(want))) << "flux " << cc << " face " << d << lo << " " << g;
                    });
                }
            }
        }
    }
    amrex::ParallelDescriptor::ReduceIntSum(seen_in);
    amrex::ParallelDescriptor::ReduceIntSum(seen_out);
    EXPECT_GT(seen_in, 0);
    EXPECT_GT(seen_out, 0);
}

// ---------------------------------------------------------------------------
// The inputs: lateral faces only; refused with a nest face; it needs the
// inflow profile's keys as an inflow face does; p' = 0 on it in both Poisson
// layers (as outflow, ERF's Outflow).
TEST(MassInflowOutflow, InputsAndPoissonTypes)
{
    steer::MeshInputs m;
    m.n_cell = amrex::IntVect(8, 8, 8);
    m.prob_hi = {100, 100, 100};
    const amrex::Geometry geom = steer::make_geometry(m);
    BoundaryInputs in = mixed_inputs();
    EXPECT_TRUE(steer::check_boundary_inputs(in, geom, kNoCoriolis).empty());
    EXPECT_EQ(steer::face_type_name(FaceType::mass_inflow_outflow), std::string("mass_inflow_outflow"));
    EXPECT_EQ(steer::erf_bc_name(FaceType::mass_inflow_outflow), std::string("Outflow"));
    const auto pb = steer::poisson_bc_from_faces(in, geom);
    const auto ib = steer::initializer_poisson_bc(in, geom);
    for (int o = 0; o < 6; ++o) {
        const bool lateral = (o % 3) < 2;
        EXPECT_EQ(pb.face[o], lateral ? PoissonFace::dirichlet : PoissonFace::neumann) << o;
        EXPECT_EQ(ib.face[o], lateral ? PoissonFace::dirichlet : PoissonFace::neumann) << o;
    }
    // Not on the ground or the top.
    for (const int o : {2, 5}) {
        BoundaryInputs b = in;
        b.face[o] = FaceType::mass_inflow_outflow;
        const auto err = steer::check_boundary_inputs(b, geom, kNoCoriolis);
        ASSERT_FALSE(err.empty());
        EXPECT_NE(err.front().find("mass_inflow_outflow: only the lateral faces"), std::string::npos) << err.front();
    }
    // Not with a nest face.
    {
        BoundaryInputs b = in;
        b.face[0] = FaceType::nest;
        b.nest_parent = "parent";
        bool found = false;
        for (const auto& e : steer::check_boundary_inputs(b, geom, kNoCoriolis)) {
            found = found || e.find("mass_inflow_outflow is not supported with a nest face") != std::string::npos;
        }
        EXPECT_TRUE(found);
    }
    // bc.mio_inflow_angle: degrees in [0, 90], refused outside (the ends accepted) and without the face.
    for (const double a : {-0.5, 90.5, std::numeric_limits<double>::quiet_NaN()}) {
        BoundaryInputs b = in;
        b.mio_inflow_angle = static_cast<amrex::Real>(a);
        bool found = false;
        for (const auto& e : steer::check_boundary_inputs(b, geom, kNoCoriolis)) {
            found = found || e.find("bc.mio_inflow_angle") != std::string::npos;
        }
        EXPECT_TRUE(found) << a;
    }
    for (const double a : {0.0, 90.0}) {
        BoundaryInputs b = in;
        b.mio_inflow_angle = static_cast<amrex::Real>(a);
        EXPECT_TRUE(steer::check_boundary_inputs(b, geom, kNoCoriolis).empty()) << a;
    }
    {
        BoundaryInputs b;
        b.face = {FaceType::inflow, FaceType::periodic, FaceType::surface_layer, FaceType::outflow, FaceType::periodic,
                  FaceType::slip_wall};
        b.given.emplace_back("mio_inflow_angle");
        bool found = false;
        for (const auto& e : steer::check_boundary_inputs(b, geom, kNoCoriolis)) {
            found = found || e.find("bc.mio_inflow_angle has no effect without a mass_inflow_outflow face") != std::string::npos;
        }
        EXPECT_TRUE(found);
    }
    // The sponge and bc.outflow_transport count it as an open face (outflow_transport given: no refusal).
    {
        BoundaryInputs b = in;
        b.sponge_width = 10;
        b.sponge_strength = amrex::Real(0.05);
        b.given.emplace_back("outflow_transport");
        for (const auto& e : steer::check_boundary_inputs(b, geom, kNoCoriolis)) {
            EXPECT_EQ(e.find("sponge_width"), std::string::npos) << e;
            EXPECT_EQ(e.find("outflow_transport"), std::string::npos) << e;
        }
    }
}

// ---------------------------------------------------------------------------
// The pressure correction with the fixed points (d = 0 there, as on every
// Dirichlet row) on faces where p' = 0: their faces carry no p' flux
// (Simplec.cpp hold_fixed_boundary_faces), so one exact correction removes
// the divergence everywhere and leaves the fixed normal velocities at the
// profile. Without the hold, the operator counts a flux through those points
// that the correction then drops, and divergence remains in the edge cells.
// With 90 degrees no point is fixed and nothing is held.
TEST(MassInflowOutflow, PressureCorrectionHoldsTheFixedPoints)
{
    const PCase c = mesh_case();
    for (const double angle : {6.0, 0.0, 90.0}) {
        SCOPED_TRACE("bc.mio_inflow_angle = " + std::to_string(angle));
        steer::State q;
        fill_state(q, c);
        const BoundaryInputs bin = mixed_inputs(kVeering, angle);
        BoundaryConditions bc(bin, c.geom, c.mesh, kNoCoriolis);
        bc.fill_ghosts(q, nullptr, kBuoy);
        // d = 1 off the Dirichlet rows, 0 on them (Transfer.cpp's projection).
        steer::PredictorFields pf;
        const steer::Equation eqs[3] = {steer::Equation::u, steer::Equation::v, steer::Equation::w};
        amrex::MultiFab* dd[3] = {&pf.d_u, &pf.d_v, &pf.d_w};
        amrex::MultiFab mask[2];
        for (int k = 0; k < 3; ++k) {
            bc.dirichlet_rows(eqs[k], steer::velocity_loc(k), c.mesh, q.z_phys_nd, *dd[k]);
            if (k < 2) {
                mask[k].define(dd[k]->boxArray(), dd[k]->DistributionMap(), 1, 0);
                amrex::MultiFab::Copy(mask[k], *dd[k], 0, 0, 1, 0);
            }
            dd[k]->mult(amrex::Real(-1), 0, 1, 0);
            dd[k]->plus(amrex::Real(1), 0, 1, 0);
        }
        const double nfixed = mask[0].sum(0) + mask[1].sum(0);
        if (angle >= 90) { EXPECT_EQ(nfixed, 0.0); }
        else { EXPECT_GT(nfixed, 0.0); }
        amrex::MultiFab u0(q.u.boxArray(), c.dm, 1, 0), v0(q.v.boxArray(), c.dm, 1, 0);
        amrex::MultiFab::Copy(u0, q.u, 0, 0, 1, 0);
        amrex::MultiFab::Copy(v0, q.v, 0, 0, 1, 0);
        steer::PoissonOptions popt;
        popt.reltol = static_cast<amrex::Real>(tol(1e-11, 1e-5));
        steer::PoissonSolver solver(c.mesh, c.geom, c.z, popt);
        amrex::MultiFab div0(c.ba, c.dm, 1, 0), div1(c.ba, c.dm, 1, 0);
        steer::velocity_divergence(q.u, q.v, q.w, q.z_phys_nd, c.mesh, c.geom, div0);
        steer::SimplecWorkspace w;
        const auto res = steer::pressure_correction(q, pf, solver, steer::poisson_bc_from_faces(bin, c.geom), amrex::Real(1),
                                                    c.mesh, c.geom, w);
        steer::velocity_divergence(q.u, q.v, q.w, q.z_phys_nd, c.mesh, c.geom, div1);
        EXPECT_FALSE(res.poisson.singular);
        EXPECT_GT(div0.norm0(), 0.0);
        EXPECT_LE(div1.norm0(), tol(1e-8, 1e-3) * div0.norm0());
        // The fixed points keep their values (the profile).
        for (int k = 0; k < 2; ++k) {
            const amrex::MultiFab& cur = (k == 0) ? q.u : q.v;
            const amrex::MultiFab& old = (k == 0) ? u0 : v0;
            double worst = 0;
            for (amrex::MFIter mfi(mask[k], false); mfi.isValid(); ++mfi) {
                const auto m = host_copy(mask[k], mfi), a = host_copy(cur, mfi), b = host_copy(old, mfi);
                amrex::LoopOnCpu(mfi.validbox(), [&] (int i, int j, int kk) {
                    const amrex::IntVect iv(i, j, kk);
                    if (m(iv) > 0) { worst = std::max(worst, std::abs(double(a(iv)) - b(iv))); }
                });
            }
            amrex::ParallelDescriptor::ReduceRealMax(worst);
            EXPECT_EQ(worst, 0.0) << "component " << k;
        }
    }
}

// The residual rows: at the fixed points R_u, R_v = q - V (V the profile at the face point's height; 0 in the
// homogeneous form), every other row of the faces untouched.
TEST(MassInflowOutflow, FixedPointsAreResidualRows)
{
    const PCase c = mesh_case();
    steer::State q;
    fill_state(q, c);   // the interior values, not the profile, on the face points
    BoundaryConditions bc(mixed_inputs(), c.geom, c.mesh, kNoCoriolis);
    const auto p = bc.profile().host_view();
    for (const bool homogeneous : {false, true}) {
        steer::ResidualFields R;
        R.define(c.ba, c.dm);
        R.u.setVal(1.0);
        R.v.setVal(1.0);
        R.w.setVal(1.0);
        bc.apply_rows(q, R, homogeneous);
        amrex::Long fixed = 0, free_pts = 0;
        for (int d = 0; d < 2; ++d) {
            const amrex::MultiFab& rq = d == 0 ? R.u : R.v;
            const amrex::MultiFab& qq = d == 0 ? q.u : q.v;
            const int n = d == 0 ? 16 : 12;
            for (amrex::MFIter mfi(rq, false); mfi.isValid(); ++mfi) {
                const auto r = host_copy(rq, mfi), a = host_copy(qq, mfi), z = host_copy(q.z_phys_nd, mfi);
                amrex::LoopOnCpu(mfi.validbox(), [&] (int i, int j, int k) {
                    const amrex::IntVect iv(i, j, k);
                    const int m = d == 0 ? i : j;
                    if (m != 0 && m != n) { EXPECT_EQ(r(iv), 1); return; }
                    const double h = height(z, d == 0 ? 1 : 2, i, j, k);
                    if (fixes(p, d, m == 0, h, 6)) {
                        amrex::Real pu, pv, pt, pk, pn;
                        p.eval(static_cast<amrex::Real>(h), pu, pv, pt, pk, pn);
                        const double V = homogeneous ? 0.0 : double(d == 0 ? pu : pv);
                        EXPECT_NEAR(r(iv), a(iv) - V, tol(1e-12, 1e-5) * (1 + std::abs(V))) << iv;
                        ++fixed;
                    } else {
                        EXPECT_EQ(r(iv), 1) << iv;
                        ++free_pts;
                    }
                });
            }
        }
        amrex::ParallelDescriptor::ReduceLongSum(fixed);
        amrex::ParallelDescriptor::ReduceLongSum(free_pts);
        EXPECT_GT(fixed, 0);
        EXPECT_GT(free_pts, 0);
    }
}
