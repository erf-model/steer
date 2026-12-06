// The terrain Poisson operator next to its Neumann faces, after
// erf-model/ERF#5523 and AMReX-Codes/amrex#6339, for both back ends.
//
// Every check uses phi = z, the physical height of the cell centres. Its
// gradient at constant height is zero, so the exact x-face flux is zero, and
// on a tilted plane every column holds the same z-face flux up to the smooth
// change of the layer depths with x. The fluxes are those of
// PoissonSolver::solve for rhs = A z (back end A's operator), whose solution
// is z itself: the measured quantity is the operator's own flux of z, from
// either back end.
//
//  * StretchedGroundSlopeTermUsesCentreDistance: on layers stretched by a
//    fixed ratio r = 1.3, the slope term of the first-row x-face flux divides
//    the difference of the first two cells by the distance between their
//    centres. Divided by the first cell's height it is too large by
//    (1 + r)/2, which leaves |F_x| / (slope |F_x(phi = x)|) = (r - 1)/4 =
//    0.075 in the first row at every resolution (measured 0.075 with that
//    mutant in back end A); with the centre distance it is zero to rounding
//    on a plane (4e-12 A, 2e-11 B; limit 1e-8).
//  * SlopedNeumannTopBackendsAgree: the same rule at a sloped Neumann top
//    (STF mesh, Dirichlet ground). STF levels are not planes, so F_x(z) is not
//    zero there (2.7e-6 of the scale); back ends A and B agree in the top row
//    to 5.4e-11 (limit 1e-8). With A's top-row slope term divided by the
//    edge's own spacing they differ by 1.7e-4.
//  * NeumannSideFaceGivesNoSlopeTermToZFlux: a Neumann x-face adds nothing to
//    the z-face fluxes of the column next to it (its whole flux is zero). With
//    the even mirror alone its slope term stayed, an error of about h_x^2/4 of
//    the vertical gradient in the wall column (the wall node's h_x is half
//    the slope, from the clamped ghost node column; 0.25^2/4 = 0.0156). Measured as the second
//    difference of F_z across the three columns at each wall, relative to F_z:
//    1.6e-2 without the mask (7.8e-3 with z_cross = 0.5), 1.4e-4 with it
//    (7.1e-5): the masked face takes away half of the cross term's own
//    error (zero on uniform layers, from h_x varying with height; second
//    order under smooth refinement), which interior columns share and the
//    second difference cancels (1e-12 inside). Limit 1e-3. Checked for back ends A and B and
//    for A with a split coefficient (z_cross, PoissonCross_K.H), with the
//    plane tilted in x (Neumann x faces) and in y (Neumann y faces). With the
//    y masks' low and high faces swapped the y case gives 1.6e-2, 1.4e-2 and
//    7.8e-3.
#include "PoissonTestHelpers.H"
#include "TestHelpers.H"

#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParallelReduce.H>

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

namespace {

using namespace steer::ptest;
using steer::PoissonFace;

constexpr int kN = 16;     // cells along the tilt
constexpr int kNz = 14;
constexpr double kSlope = 0.25;

// A 2-D tilted plane h = kSlope s over [0, 800] m, s = x (dir 0) or y (dir 1),
// one periodic cell across, Neumann on the faces normal to dir, kNz layers
// from 5 m with a fixed ratio 1.3 (top near 640 m), boxes of 4 cells along
// the tilt. smoothing 0 (BTF, flat top) or 1 (STF: the top keeps part of the
// tilt, z_H = 2.44 h_m / (1 - gamma_m) = 976 m is above it).
struct Plane
{
    PCase c;
    int dir;
};

Plane tilted_plane (int dir, int smoothing = 0)
{
    Plane p{PCase{}, dir};
    PCase& c = p.c;
    c.in.mesh.n_cell = dir == 0 ? amrex::IntVect(kN, 1, kNz) : amrex::IntVect(1, kN, kNz);
    c.in.mesh.prob_hi = dir == 0 ? std::array<amrex::Real, 3>{800, 50, 700} : std::array<amrex::Real, 3>{50, 800, 700};
    c.in.mesh.is_periodic = dir == 0 ? std::array<int, 3>{0, 1, 0} : std::array<int, 3>{1, 0, 0};
    c.in.mesh.max_grid_size = {4, 4};
    c.in.mesh.dz0 = amrex::Real(5);
    c.in.mesh.stretch_ratio = amrex::Real(1.3);
    c.in.mesh.stretch_ratio_given = true;
    c.in.terrain.smoothing = smoothing;
    c.make([dir] (double x, double y) { return kSlope * (dir == 0 ? x : y); });
    return p;
}

struct Fluxes
{
    std::vector<double> fs;   // (kN + 1) x kNz, faces normal to the tilt
    std::vector<double> fz;   // kN x (kNz + 1), z-faces
    double& s (int a, int k) { return fs[k * (kN + 1) + a]; }
    double& z (int a, int k) { return fz[k * kN + a]; }
};

// The fluxes of phi = fn for back end be: rhs = A fn, solved again.
Fluxes fluxes_of (Plane& p, const Fn& fn, const std::string& be, const steer::FaceCoeffs& fc,
                  PoissonFace top = PoissonFace::dirichlet, PoissonFace ground = PoissonFace::neumann)
{
    PCase& c = p.c;
    const int dir = p.dir;
    const auto bc = dir == 0 ? make_bc(PoissonFace::neumann, PoissonFace::periodic, top, ground)
                             : make_bc(PoissonFace::periodic, PoissonFace::neumann, top, ground);
    amrex::MultiFab phi(c.ba, c.dm, 1, 1), rhs(c.ba, c.dm, 1, 0);
    fill_cells(phi, c, fn);
    {
        steer::PoissonOptions oa;
        oa.backend = "gmres_fft";
        steer::PoissonSolver sa(c.mesh, c.geom, c.z, oa);
        sa.apply(rhs, phi, fc, bc);
    }
    const amrex::MultiFab* areas[3] = {&c.mesh.ax, &c.mesh.ay, &c.mesh.az};
    amrex::Array<amrex::MultiFab, 3> F;
    for (int d = 0; d < 3; ++d) { F[d].define(areas[d]->boxArray(), c.dm, 1, 0); }
    steer::PoissonOptions o;
    o.backend = be;
    o.reltol = static_cast<amrex::Real>(tol(1e-12, 1e-5));
    steer::PoissonSolver s(c.mesh, c.geom, c.z, o);
    phi.setVal(0.0);
    s.solve(rhs, phi, fc, bc, &F);

    Fluxes out;
    out.fs.assign((kN + 1) * kNz, 0.0);
    out.fz.assign(kN * (kNz + 1), 0.0);
    const int across = 1 - dir;
    for (const int d : {dir, 2}) {
        for (amrex::MFIter mfi(F[d], false); mfi.isValid(); ++mfi) {
            const amrex::Box bx = mfi.validbox();
            amrex::FArrayBox f(bx, 1, amrex::The_Pinned_Arena());
            f.copy<amrex::RunOn::Device>(F[d][mfi], bx);
            amrex::Gpu::streamSynchronize();
            amrex::LoopOnCpu(bx, [&] (int i, int j, int k) {
                const amrex::IntVect iv(i, j, k);
                if (iv[across] != 0) { return; }
                const int a = iv[dir];
                // A face normal to the tilt shared by two boxes is taken from the box on
                // its high side (boxes span the column, so z-faces are not shared).
                if (d == dir && a == bx.bigEnd(dir) && a != kN) { return; }
                (d == dir ? out.s(a, k) : out.z(a, k)) = f(iv);
            });
        }
    }
    amrex::ParallelAllReduce::Sum(out.fs.data(), static_cast<int>(out.fs.size()), amrex::ParallelDescriptor::Communicator());
    amrex::ParallelAllReduce::Sum(out.fz.data(), static_cast<int>(out.fz.size()), amrex::ParallelDescriptor::Communicator());
    return out;
}

const Fn kHeight = [] (double, double, double z) { return z; };
const Fn kX = [] (double x, double, double) { return x; };

// max over interior faces of |F_s(z)| / (slope |F_s(s)|) in row k.
double slope_ratio (Fluxes& fz, Fluxes& fs, int k)
{
    double r = 0;
    for (int a = 1; a < kN; ++a) { r = std::max(r, std::abs(fz.s(a, k)) / (kSlope * std::abs(fs.s(a, k)))); }
    return r;
}

TEST (PoissonFaces, StretchedGroundSlopeTermUsesCentreDistance)
{
    Plane p = tilted_plane(0);
    for (const std::string be : {"gmres_fft", "mlmg"}) {
        Fluxes fz = fluxes_of(p, kHeight, be, {});
        Fluxes fx = fluxes_of(p, kX, be, {});
        const double first = slope_ratio(fz, fx, 0);
        amrex::Print() << "StretchedGroundSlopeTermUsesCentreDistance " << be << ": first row " << first
                       << ", middle row " << slope_ratio(fz, fx, kNz / 2) << "\n";
        EXPECT_LE(first, tol(1e-8, 1e-3)) << be;
        EXPECT_GT(std::abs(fx.s(kN / 2, 0)), 0) << be;
    }
}

// A sloped Neumann top (STF), with a Dirichlet ground so that the solve is
// not singular. STF levels are not planes, so F_x(z) is not zero there; the
// check is that the two back ends agree in the top row, where each divides the
// slope term by the distance between the two top cells' centres (tp_ext_zhi in
// back end A, top_row in AMReX's MLTerrainPoisson).
TEST (PoissonFaces, SlopedNeumannTopBackendsAgree)
{
    Plane p = tilted_plane(0, 1);
    Fluxes za = fluxes_of(p, kHeight, "gmres_fft", {}, PoissonFace::neumann, PoissonFace::dirichlet);
    Fluxes zb = fluxes_of(p, kHeight, "mlmg", {}, PoissonFace::neumann, PoissonFace::dirichlet);
    Fluxes fx = fluxes_of(p, kX, "gmres_fft", {}, PoissonFace::neumann, PoissonFace::dirichlet);
    double diff = 0, top = 0;
    for (int a = 1; a < kN; ++a) {
        const double scale = kSlope * std::abs(fx.s(a, kNz - 1));
        diff = std::max(diff, std::abs(za.s(a, kNz - 1) - zb.s(a, kNz - 1)) / scale);
        top = std::max(top, std::abs(za.s(a, kNz - 1)) / scale);
    }
    amrex::Print() << "SlopedNeumannTopBackendsAgree: top row A-B " << diff << ", |F_x| " << top << "\n";
    EXPECT_GT(top, 0);
    EXPECT_LE(diff, tol(1e-8, 1e-4));
}

TEST (PoissonFaces, NeumannSideFaceGivesNoSlopeTermToZFlux)
{
    for (const int dir : {0, 1}) {
        Plane p = tilted_plane(dir);
        // A split coefficient for back end A: beta = 1 everywhere, z_cross = 0.5.
        amrex::MultiFab zc(p.c.mesh.az.boxArray(), p.c.dm, 1, 0);
        zc.setVal(0.5);
        steer::FaceCoeffs split;
        split.z_cross = &zc;
        struct Run { std::string be; const steer::FaceCoeffs* fc; const char* what; };
        const steer::FaceCoeffs plain;
        for (const Run& r : {Run{"gmres_fft", &plain, "A"}, Run{"mlmg", &plain, "B"}, Run{"gmres_fft", &split, "A split"}}) {
            Fluxes f = fluxes_of(p, kHeight, r.be, *r.fc);
            // The second difference of F_z across the columns, at each interior z-face:
            // at the walls (columns 0, 1, 2 and kN-1, kN-2, kN-3) and inside (1, 2, 3).
            double wall = 0, inside = 0;
            for (int k = 1; k < kNz; ++k) {
                auto d2 = [&] (int a, int b, int e) { return std::abs(f.z(a, k) - 2 * f.z(b, k) + f.z(e, k)) / std::abs(f.z(b, k)); };
                wall = std::max({wall, d2(0, 1, 2), d2(kN - 1, kN - 2, kN - 3)});
                inside = std::max(inside, d2(1, 2, 3));
            }
            amrex::Print() << "NeumannSideFaceGivesNoSlopeTermToZFlux " << (dir == 0 ? "x " : "y ") << r.what << ": wall "
                           << wall << ", inside " << inside << "\n";
            EXPECT_GT(inside, 0) << r.what << " dir " << dir;
            EXPECT_LE(wall, 1e-3) << r.what << " dir " << dir;
        }
    }
}

} // namespace
