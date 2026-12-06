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
//  * NeumannSideFaceGivesNoSlopeTermToZFlux: a Neumann x-face adds nothing to
//    the z-face fluxes of the column next to it (its whole flux is zero). With
//    the even mirror alone its slope term stayed, an error of order h_x^2/2 of
//    the vertical gradient in the wall column. Measured as the second
//    difference of F_z across the three columns at each wall, relative to F_z:
//    1.6e-2 without the mask (7.8e-3 with z_cross = 0.5), 1.4e-4 with it
//    (7.1e-5): the masked face takes away half of the cross term's own
//    O(dz^2) error, which interior columns share and the second difference
//    cancels (1e-12 inside). Limit 1e-3. Checked for back ends A and B and
//    for A with a split coefficient (z_cross, PoissonCross_K.H).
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

constexpr int kNx = 16;
constexpr int kNz = 14;
constexpr double kSlope = 0.25;

// A 2-D tilted plane h = kSlope x over [0, 800] m, periodic in y (one cell),
// Neumann in x, kNz layers from 5 m with a fixed ratio 1.3 (top near 640 m),
// no smoothing, boxes of 4 cells in x.
PCase tilted_plane ()
{
    PCase c;
    c.in.mesh.n_cell = amrex::IntVect(kNx, 1, kNz);
    c.in.mesh.prob_hi = {800, 50, 700};
    c.in.mesh.is_periodic = {0, 1, 0};
    c.in.mesh.max_grid_size = {4, 4};
    c.in.mesh.dz0 = amrex::Real(5);
    c.in.mesh.stretch_ratio = amrex::Real(1.3);
    c.in.mesh.stretch_ratio_given = true;
    c.in.terrain.smoothing = 0;
    c.make([] (double x, double) { return kSlope * x; });
    return c;
}

struct Fluxes
{
    std::vector<double> fx;   // (kNx + 1) x kNz, x-faces at j = 0
    std::vector<double> fz;   // kNx x (kNz + 1), z-faces at j = 0
    double& x (int i, int k) { return fx[k * (kNx + 1) + i]; }
    double& z (int i, int k) { return fz[k * kNx + i]; }
};

// The fluxes of phi = fn for back end be: rhs = A fn, solved again.
Fluxes fluxes_of (PCase& c, const Fn& fn, const std::string& be, const steer::FaceCoeffs& fc)
{
    const auto bc = make_bc(PoissonFace::neumann, PoissonFace::periodic, PoissonFace::dirichlet);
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
    out.fx.assign((kNx + 1) * kNz, 0.0);
    out.fz.assign(kNx * (kNz + 1), 0.0);
    for (const int d : {0, 2}) {
        for (amrex::MFIter mfi(F[d], false); mfi.isValid(); ++mfi) {
            const amrex::Box bx = mfi.validbox();
            amrex::FArrayBox f(bx, 1, amrex::The_Pinned_Arena());
            f.copy<amrex::RunOn::Device>(F[d][mfi], bx);
            amrex::Gpu::streamSynchronize();
            amrex::LoopOnCpu(bx, [&] (int i, int j, int k) {
                if (j != 0) { return; }
                // An x-face shared by two boxes is taken from the box on its high
                // side (boxes span the column, so z-faces are not shared).
                if (d == 0 && i == bx.bigEnd(0) && i != kNx) { return; }
                (d == 0 ? out.x(i, k) : out.z(i, k)) = f(amrex::IntVect(i, j, k));
            });
        }
    }
    amrex::ParallelAllReduce::Sum(out.fx.data(), static_cast<int>(out.fx.size()), amrex::ParallelDescriptor::Communicator());
    amrex::ParallelAllReduce::Sum(out.fz.data(), static_cast<int>(out.fz.size()), amrex::ParallelDescriptor::Communicator());
    return out;
}

const Fn kHeight = [] (double, double, double z) { return z; };
const Fn kX = [] (double x, double, double) { return x; };

TEST (PoissonFaces, StretchedGroundSlopeTermUsesCentreDistance)
{
    PCase c = tilted_plane();
    for (const std::string be : {"gmres_fft", "mlmg"}) {
        Fluxes fz = fluxes_of(c, kHeight, be, {});
        Fluxes fx = fluxes_of(c, kX, be, {});
        // First row (k = 0) and, for reference, the row in the middle; interior x-faces.
        double first = 0, mid = 0;
        for (int i = 1; i < kNx; ++i) {
            const double scale = kSlope * std::abs(fx.x(i, 0));
            first = std::max(first, std::abs(fz.x(i, 0)) / scale);
            mid = std::max(mid, std::abs(fz.x(i, kNz / 2)) / (kSlope * std::abs(fx.x(i, kNz / 2))));
        }
        amrex::Print() << "StretchedGroundSlopeTermUsesCentreDistance " << be << ": first row " << first
                       << ", middle row " << mid << "\n";
        EXPECT_LE(first, tol(1e-8, 1e-3)) << be;
        EXPECT_GT(std::abs(fx.x(kNx / 2, 0)), 0) << be;
    }
}

TEST (PoissonFaces, NeumannSideFaceGivesNoSlopeTermToZFlux)
{
    PCase c = tilted_plane();
    // A split coefficient for back end A: beta = 1 everywhere, z_cross = 0.5.
    amrex::MultiFab zc(c.mesh.az.boxArray(), c.dm, 1, 0);
    zc.setVal(0.5);
    steer::FaceCoeffs split;
    split.z_cross = &zc;
    struct Run { std::string be; const steer::FaceCoeffs* fc; const char* what; };
    const steer::FaceCoeffs plain;
    for (const Run& r : {Run{"gmres_fft", &plain, "A"}, Run{"mlmg", &plain, "B"}, Run{"gmres_fft", &split, "A split"}}) {
        Fluxes f = fluxes_of(c, kHeight, r.be, *r.fc);
        // The second difference of F_z across the columns, at each interior z-face:
        // at the wall (columns 0, 1, 2 and kNx-1, kNx-2, kNx-3) and inside (1, 2, 3).
        double wall = 0, inside = 0;
        for (int k = 1; k < kNz; ++k) {
            auto d2 = [&] (int a, int b, int e) { return std::abs(f.z(a, k) - 2 * f.z(b, k) + f.z(e, k)) / std::abs(f.z(b, k)); };
            wall = std::max({wall, d2(0, 1, 2), d2(kNx - 1, kNx - 2, kNx - 3)});
            inside = std::max(inside, d2(1, 2, 3));
        }
        amrex::Print() << "NeumannSideFaceGivesNoSlopeTermToZFlux " << r.what << ": wall " << wall << ", inside " << inside
                       << "\n";
        EXPECT_GT(inside, 0) << r.what;
        EXPECT_LE(wall, 1e-3) << r.what;
    }
}

} // namespace
