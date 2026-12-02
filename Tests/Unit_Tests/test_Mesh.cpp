// The stretched terrain-following mesh.
//   vertical levels
//   flat terrain = Cartesian mesh
//   free-stream (GCL)
//   cell volumes sum to the domain
//   smoothing kernel
//   terrain interpolation
//   metrics equal ERF's (gold from ERF at the pinned commit)
// IDW against brute force, restart check, steep-ridge report.
//   levels file, IDW mirror ties, map coordinates, periodic file terrain,
//   smallest detJ, quality report (slope, ground step), refused terrain,
//   ground layer, sentinel / shared / ghost nodes, layout independence
#include "Mesh.H"
#include "SmoothSurface.H"
#include "State.H"
#include "TerrainSurface.H"
#include "TestHelpers.H"
#include "ZLevels.H"

#include <AMReX_ParallelDescriptor.H>
#include <AMReX_PlotFileUtil.H>
#include <AMReX_VisMF.H>

#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <random>

namespace fs = std::filesystem;

namespace {

// A self-contained mesh problem: inputs, geometry, layout and nodal heights.
struct MeshCase
{
    steer::Inputs in;
    amrex::Geometry geom;
    amrex::BoxArray ba;
    amrex::DistributionMapping dm;
    amrex::MultiFab z;
    steer::Mesh mesh;

    void make ()
    {
        geom = steer::make_geometry(in.mesh);
        ba = steer::make_box_array(in.mesh);
        dm = amrex::DistributionMapping(ba);
        z.define(amrex::convert(ba, amrex::IntVect(1)), dm, 1, steer::ngrow_nodal);
        z.setVal(0.0);
        mesh.define(ba, dm);
    }
};

// The 2-D Witch of Agnesi ridge of ERF's Neutral_Hill_2D deck, on 32 x 1 x 16.
MeshCase hill2d (int smoothing)
{
    MeshCase s;
    s.in.mesh.n_cell = amrex::IntVect(32, 1, 16);
    s.in.mesh.prob_lo = {-2560, 0, 0};
    s.in.mesh.prob_hi = {2560, 40, 1000};
    s.in.mesh.is_periodic = {1, 1, 0};
    s.in.terrain.type = "agnesi";
    s.in.terrain.hill_height = 100;
    s.in.terrain.hill_half_width = 500;
    s.in.terrain.smoothing = smoothing;
    s.make();
    return s;
}

// A round hill on a non-periodic, stretched 3-D mesh cut into several boxes.
MeshCase hill3d (int smoothing, const std::string& shape = "round")
{
    MeshCase s;
    s.in.mesh.n_cell = amrex::IntVect(24, 20, 12);
    s.in.mesh.prob_lo = {0, 0, 0};
    s.in.mesh.prob_hi = {2400, 2000, 1200};
    s.in.mesh.max_grid_size = {8, 8};
    s.in.mesh.dz0 = 40;
    s.in.terrain.type = "agnesi";
    s.in.terrain.hill_shape = shape;
    s.in.terrain.hill_height = 150;
    s.in.terrain.hill_half_width = 400;
    s.in.terrain.smoothing = smoothing;
    s.make();
    return s;
}

// Gaussian ground h = H exp(-(r/L)^2), written straight into the k = 0 slab.
void fill_gaussian (amrex::MultiFab& z, const amrex::Geometry& geom, amrex::Real H, amrex::Real L)
{
    const auto dx = geom.CellSizeArray();
    const auto plo = geom.ProbLoArray();
    const auto phi = geom.ProbHiArray();
    const int k0 = geom.Domain().smallEnd(2);
    const int hx = geom.Domain().bigEnd(0) + 1;
    const int hy = geom.Domain().bigEnd(1) + 1;
    for (amrex::MFIter mfi(z); mfi.isValid(); ++mfi) {
        amrex::Box bx = mfi.growntilebox();
        bx.setSmall(2, k0);
        bx.setBig(2, k0);
        const auto a = z.array(mfi);
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            const int ii = amrex::min(amrex::max(i, 0), hx);
            const int jj = amrex::min(amrex::max(j, 0), hy);
            const amrex::Real x = plo[0] + ii * dx[0] - amrex::Real(0.5) * (plo[0] + phi[0]);
            const amrex::Real y = plo[1] + jj * dx[1] - amrex::Real(0.5) * (plo[1] + phi[1]);
            a(i, j, k0) = H * std::exp(-(x * x + y * y) / (L * L));
        });
    }
}

// A ridge along the grid diagonal, h = H exp(-(s/L)^2) with s = (x + y - c) / sqrt 2.
void fill_diagonal_ridge (amrex::MultiFab& z, const amrex::Geometry& geom, amrex::Real H, amrex::Real L)
{
    const auto dx = geom.CellSizeArray();
    const auto plo = geom.ProbLoArray();
    const auto phi = geom.ProbHiArray();
    const int k0 = geom.Domain().smallEnd(2);
    const int hx = geom.Domain().bigEnd(0) + 1;
    const int hy = geom.Domain().bigEnd(1) + 1;
    for (amrex::MFIter mfi(z); mfi.isValid(); ++mfi) {
        amrex::Box bx = mfi.growntilebox();
        bx.setSmall(2, k0);
        bx.setBig(2, k0);
        const auto a = z.array(mfi);
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            const int ii = amrex::min(amrex::max(i, 0), hx);
            const int jj = amrex::min(amrex::max(j, 0), hy);
            const amrex::Real c = amrex::Real(0.5) * (phi[0] + phi[1]);
            const amrex::Real sd = (plo[0] + ii * dx[0] + plo[1] + jj * dx[1] - c) / std::sqrt(amrex::Real(2));
            a(i, j, k0) = H * std::exp(-(sd * sd) / (L * L));
        });
    }
}

// The mode cos(kx x) cos(ky y) in every node of h, ghosts included (device
// kernels live outside TEST bodies for CUDA).
void fill_mode (amrex::MultiFab& h, const amrex::Geometry& geom, double kx, double ky)
{
    const auto dx = geom.CellSizeArray();
    for (amrex::MFIter mfi(h); mfi.isValid(); ++mfi) {
        const auto a = h.array(mfi);
        amrex::ParallelFor(mfi.growntilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            a(i, j, k) = std::cos(kx * i * dx[0]) * std::cos(ky * j * dx[1]);
        });
    }
}

// ERF's Nu_nd holds z - k dz: add k dz back.
void add_k_dz (amrex::MultiFab& zn, amrex::Real ddz)
{
    for (amrex::MFIter mfi(zn); mfi.isValid(); ++mfi) {
        const auto a = zn.array(mfi);
        amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            a(i, j, k) += k * ddz;
        });
    }
}

// Largest |a - b| over valid points, and largest |b| (a, b on the same layout).
std::pair<double, double> max_diff (const amrex::MultiFab& a, int ca, const amrex::MultiFab& b, int cb)
{
    double d = 0, m = 0;
    for (amrex::MFIter mfi(a, false); mfi.isValid(); ++mfi) {
        const amrex::Box bx = mfi.validbox();
        amrex::FArrayBox ha(bx, 1, amrex::The_Pinned_Arena()), hb(bx, 1, amrex::The_Pinned_Arena());
        ha.copy<amrex::RunOn::Device>(a[mfi], bx, ca, bx, 0, 1);
        hb.copy<amrex::RunOn::Device>(b[mfi], bx, cb, bx, 0, 1);
        amrex::Gpu::streamSynchronize();
        amrex::LoopOnCpu(bx, [&] (int i, int j, int k) {
            const amrex::IntVect iv(i, j, k);
            d = std::max(d, std::abs(static_cast<double>(ha(iv) - hb(iv))));
            m = std::max(m, std::abs(static_cast<double>(hb(iv))));
        });
    }
    amrex::ParallelAllReduce::Max(d, amrex::ParallelDescriptor::Communicator());
    amrex::ParallelAllReduce::Max(m, amrex::ParallelDescriptor::Communicator());
    return {d, m};
}

// Largest |a - b| over every point a box holds (ghosts included), and largest |b|.
std::pair<double, double> max_diff_grown (const amrex::MultiFab& a, const amrex::MultiFab& b)
{
    double d = 0, m = 0;
    for (amrex::MFIter mfi(a, false); mfi.isValid(); ++mfi) {
        const amrex::Box bx = mfi.fabbox();
        amrex::FArrayBox ha(bx, 1, amrex::The_Pinned_Arena()), hb(bx, 1, amrex::The_Pinned_Arena());
        ha.copy<amrex::RunOn::Device>(a[mfi], bx, 0, bx, 0, 1);
        hb.copy<amrex::RunOn::Device>(b[mfi], bx, 0, bx, 0, 1);
        amrex::Gpu::streamSynchronize();
        amrex::LoopOnCpu(bx, [&] (int i, int j, int k) {
            const amrex::IntVect iv(i, j, k);
            // A NaN on either side counts as a difference (std::max would drop it).
            const double diff = std::abs(static_cast<double>(ha(iv) - hb(iv)));
            d = std::max(d, diff == diff ? diff : std::numeric_limits<double>::infinity());
            m = std::max(m, std::abs(static_cast<double>(hb(iv))));
        });
    }
    amrex::ParallelAllReduce::Max(d, amrex::ParallelDescriptor::Communicator());
    amrex::ParallelAllReduce::Max(m, amrex::ParallelDescriptor::Communicator());
    return {d, m};
}

// Tolerances: the double-precision value, or a single-precision one.
constexpr double tol (double dbl, double flt) { return std::is_same_v<amrex::Real, double> ? dbl : flt; }

std::string gold (const std::string& name) { return std::string(STEER_SOURCE_DIR) + "/Tests/Unit_Tests/Gold/" + name; }

// The three vertical-grid modes.
TEST (Mesh, VerticalLevels)
{
    steer::MeshInputs m;
    m.n_cell = amrex::IntVect(4, 4, 40);
    m.prob_hi = {400, 400, 1000};
    // Uniform: z_k = k dz.
    auto z = steer::make_zlevels(m, steer::make_geometry(m));
    ASSERT_EQ(z.size(), 41u);
    EXPECT_EQ(z[0], 0);
    EXPECT_EQ(z[40], 1000);
    EXPECT_EQ(z[7], 7 * amrex::Real(25));

    // Solved ratio (Newton, as ERF): the top is reached exactly; the ratio is
    // the one an independent exact-rational bisection gives (1.0421553943273616).
    m.dz0 = 10;
    z = steer::make_zlevels(m, steer::make_geometry(m));
    EXPECT_EQ(z[0], 0);
    EXPECT_EQ(z[1], 10);
    EXPECT_EQ(z[40], 1000);
    if constexpr (std::is_same_v<amrex::Real, double>) {
        EXPECT_NEAR((z[2] - z[1]) / (z[1] - z[0]), 1.0421553943273616, 1e-9);
        EXPECT_NEAR((z[40] - z[39]) / (z[39] - z[38]), 1.0421553943273616, 1e-9);
    }

    // Fixed ratio (ERF's Askervein deck: 20 m x 1.08, 18 layers): the top is
    // wherever the layers end, 20 (1.08^18 - 1) / 0.08 = 749.0048747962335 m.
    m.n_cell[2] = 18;
    m.prob_hi[2] = 440;
    m.dz0 = 20;
    m.stretch_ratio = amrex::Real(1.08);
    z = steer::make_zlevels(m, steer::make_geometry(m));
    EXPECT_EQ(z[1], 20);
    EXPECT_NEAR(z[18], 749.0048747962335, tol(1e-9, 1e-5) * 749);
}

TEST (Mesh, ZLevelsFile)
{
    steer::MeshInputs m;
    m.n_cell = amrex::IntVect(2, 2, 3);
    m.prob_hi = {10, 10, 100};
    m.zlevels_file = "ut_zlevels.txt";
    auto write = [] (const std::string& text) {
        if (amrex::ParallelDescriptor::IOProcessor()) { std::ofstream("ut_zlevels.txt") << text; }
        amrex::ParallelDescriptor::Barrier();
    };
    write("# heights\n0 10\n35  # comment\n120\n");
    const auto z = steer::make_zlevels(m, steer::make_geometry(m));
    EXPECT_EQ(z, (amrex::Vector<amrex::Real>{0, 10, 35, 120}));
    write("0 10 35\n");   // too few
    EXPECT_THROW((void)steer::make_zlevels(m, steer::make_geometry(m)), std::runtime_error);
    write("0 10 5 120\n");   // not increasing
    EXPECT_THROW((void)steer::make_zlevels(m, steer::make_geometry(m)), std::runtime_error);
    write("1 10 35 120\n");   // does not start at 0
    EXPECT_THROW((void)steer::make_zlevels(m, steer::make_geometry(m)), std::runtime_error);
    if (amrex::ParallelDescriptor::IOProcessor()) { fs::remove("ut_zlevels.txt"); }
}

// On flat terrain every smoothing gives the stretched Cartesian
// mesh, z(i, j, k) = z_k: bit for bit for STF and Sullivan; within 2 ulp for
// BTF, whose formula reduces to z_top z_k / z_top on flat ground (ERF's, kept
// as copied) and can round in the last place.
TEST (Mesh, FlatTerrainIsTheCartesianMesh)
{
    for (const int sm : {0, 1, 2}) {
        MeshCase s = hill3d(sm);
        s.in.terrain.type = "flat";
        s.mesh.build(s.in, s.geom, s.z);
        const auto& zl = s.mesh.zlevels();
        long bad = 0;
        const amrex::Real ulp2 = 2 * std::numeric_limits<amrex::Real>::epsilon();
        for (amrex::MFIter mfi(s.z, false); mfi.isValid(); ++mfi) {
            const amrex::Box bx = mfi.validbox();
            amrex::FArrayBox h(bx, 1, amrex::The_Pinned_Arena());
            h.copy<amrex::RunOn::Device>(s.z[mfi], bx);
            amrex::Gpu::streamSynchronize();
            amrex::LoopOnCpu(bx, [&] (int i, int j, int k) {
                const amrex::Real v = h(amrex::IntVect(i, j, k));
                const bool ok = (sm == 0) ? std::abs(v - zl[k]) <= ulp2 * zl[k] : v == zl[k];
                if (!ok) { ++bad; }
            });
        }
        amrex::ParallelAllReduce::Sum(bad, amrex::ParallelDescriptor::Communicator());
        EXPECT_EQ(bad, 0) << "smoothing " << sm;
    }
}

// A uniform wind has zero discrete divergence on every mesh
// (geometric conservation law), Witch of Agnesi and Gaussian hills, BTF,
// STF and Sullivan.
TEST (Mesh, FreeStreamIsPreserved)
{
    for (const int sm : {0, 1, 2}) {
        MeshCase s = hill3d(sm);
        s.mesh.build(s.in, s.geom, s.z);
        const double scale = 15.0 * s.geom.InvCellSize(0);   // |U| + |V| over dx for the wind (10, 5)
        EXPECT_LT(steer::free_stream_divergence(s.mesh, s.geom, s.z, 10, 5), tol(1e-12, 1e-4) * scale)
            << "agnesi, smoothing " << sm;

        MeshCase g = hill3d(sm);
        fill_gaussian(g.z, g.geom, 150, 400);
        g.mesh.build_from_ground(g.in, g.geom, g.z);
        EXPECT_LT(steer::free_stream_divergence(g.mesh, g.geom, g.z, -7, 12), tol(1e-12, 1e-4) * scale)
            << "gaussian, smoothing " << sm;
    }
}

// The cell volumes add up to the domain volume, the column sums of
// (top - ground) dx dy with the ground taken as the mean of each column's
// four nodes (exact for the bilinear ground the mesh represents).
TEST (Mesh, VolumesSumToTheDomain)
{
    for (const int sm : {0, 1, 2}) {
        MeshCase s = hill3d(sm);
        s.mesh.build(s.in, s.geom, s.z);
        const auto dx = s.geom.CellSizeArray();
        const amrex::Real cellv = dx[0] * dx[1] * dx[2];
        double vol = 0, expect = 0;
        const amrex::Real top = s.mesh.zlevels().back();
        ASSERT_LT(s.mesh.quality().max_top_displacement, 1e-6 * top) << "smoothing " << sm;
        for (amrex::MFIter mfi(s.mesh.detJ, false); mfi.isValid(); ++mfi) {
            const amrex::Box bx = mfi.validbox();
            amrex::FArrayBox J(bx, 1, amrex::The_Pinned_Arena());
            J.copy<amrex::RunOn::Device>(s.mesh.detJ[mfi], bx);
            const amrex::Box nb = amrex::convert(bx, amrex::IntVect(1));
            amrex::FArrayBox z(nb, 1, amrex::The_Pinned_Arena());
            z.copy<amrex::RunOn::Device>(s.z[mfi], nb);
            amrex::Gpu::streamSynchronize();
            amrex::LoopOnCpu(bx, [&] (int i, int j, int k) {
                vol += static_cast<double>(J(amrex::IntVect(i, j, k)) * cellv);
                if (k == bx.smallEnd(2)) {
                    const double g = 0.25 * (z(amrex::IntVect(i, j, k)) + z(amrex::IntVect(i + 1, j, k))
                                           + z(amrex::IntVect(i, j + 1, k)) + z(amrex::IntVect(i + 1, j + 1, k)));
                    expect += (top - g) * dx[0] * dx[1];
                }
            });
        }
        amrex::ParallelAllReduce::Sum(vol, amrex::ParallelDescriptor::Communicator());
        amrex::ParallelAllReduce::Sum(expect, amrex::ParallelDescriptor::Communicator());
        EXPECT_NEAR(vol, expect, tol(1e-12, 1e-5) * expect) << "smoothing " << sm;
        // And close to the volume of the domain above the continuous hill, by
        // a 1 m midpoint rule; the difference is the mesh's bilinear ground on
        // 100 m cells (about 3 % of the domain is hill). The top must be flat
        // (z_H below it; the quality report's top-node displacement is below 1e-6 of the top).
        double hill = 0;
        for (int jj = 0; jj < 2000; ++jj) {
            for (int ii = 0; ii < 2400; ++ii) {
                const double x = ii + 0.5 - 1200.0, y = jj + 0.5 - 1000.0;
                hill += 150.0 / (1.0 + (x * x + y * y) / (400.0 * 400.0));
            }
        }
        const double domain = 2400.0 * 2000 * top - hill;
        // The bilinear-vs-continuous difference is 2.4e-5 of the domain.
        EXPECT_NEAR(vol, domain, 1e-4 * domain) << "smoothing " << sm;
    }
}

// The smoothing kernel. Constant: unchanged. Fourier mode on a
// periodic domain: damped by 1 - beta (4 - 2 cos(kx dx) - 2 cos(ky dy)) per pass.
TEST (Mesh, SmoothSurfaceKernel)
{
    steer::MeshInputs m;
    m.n_cell = amrex::IntVect(32, 24, 2);
    m.prob_hi = {3200, 2400, 100};
    m.is_periodic = {1, 1, 0};
    m.max_grid_size = {16, 8};
    const auto geom = steer::make_geometry(m);
    const auto ba = steer::make_box_array(m);
    const amrex::DistributionMapping dm(ba);
    amrex::MultiFab h(amrex::convert(ba, amrex::IntVect(1)), dm, 1, 1);

    h.setVal(123.25);
    steer::smooth_surface(h, geom, 5, amrex::Real(0.2));
    EXPECT_EQ(h.min(0, 0), 123.25);
    EXPECT_EQ(h.max(0, 0), 123.25);

    // Mode with 3 waves in x and 2 in y.
    const double kx = 2 * M_PI * 3 / 3200.0, ky = 2 * M_PI * 2 / 2400.0;
    const auto dx = geom.CellSizeArray();
    fill_mode(h, geom, kx, ky);
    const double beta = 0.1;
    const double g = 1 - beta * (4 - 2 * std::cos(kx * dx[0]) - 2 * std::cos(ky * dx[1]));
    steer::smooth_surface(h, geom, 3, amrex::Real(beta));
    // Every node of the k = 0 slab equals g^3 times its starting value.
    double worst = 0;
    for (amrex::MFIter mfi(h, false); mfi.isValid(); ++mfi) {
        amrex::Box bx = mfi.validbox();
        bx.setBig(2, 0);
        amrex::FArrayBox f(bx, 1, amrex::The_Pinned_Arena());
        f.copy<amrex::RunOn::Device>(h[mfi], bx);
        amrex::Gpu::streamSynchronize();
        amrex::LoopOnCpu(bx, [&] (int i, int j, int) {
            const double want = g * g * g * std::cos(kx * i * dx[0]) * std::cos(ky * j * dx[1]);
            worst = std::max(worst, std::abs(f(amrex::IntVect(i, j, 0)) - want));
        });
    }
    amrex::ParallelAllReduce::Max(worst, amrex::ParallelDescriptor::Communicator());
    EXPECT_LT(worst, tol(1e-12, 1e-6));
    EXPECT_THROW(steer::smooth_surface(h, geom, 1, amrex::Real(0.3)), std::runtime_error);
    EXPECT_THROW(steer::smooth_surface(h, geom, 1, amrex::Real(0.25)), std::runtime_error);
}

// Smoothing on a non-periodic domain. One pass of a mode in x, constant in y,
// on a 16 x 4 strip in two boxes: interior nodes as the stencil gives them, edge
// nodes with the edge node as their own outside neighbour (as ERF clamps), and
// ghost nodes outside the faces equal to the nearest domain node.
TEST (Mesh, SmoothSurfaceNonPeriodic)
{
    steer::MeshInputs m;
    m.n_cell = amrex::IntVect(16, 4, 2);
    m.prob_hi = {1600, 400, 100};
    m.max_grid_size = {8, 4};
    const auto geom = steer::make_geometry(m);
    const auto ba = steer::make_box_array(m);
    const amrex::DistributionMapping dm(ba);
    amrex::MultiFab h(amrex::convert(ba, amrex::IntVect(1)), dm, 1, 1);
    const double kx = 2 * M_PI / 1600.0;
    fill_mode(h, geom, kx, 0.0);
    const double beta = 0.2;
    steer::smooth_surface(h, geom, 1, amrex::Real(beta));
    const double dx = 100;
    auto h0 = [&] (int i) { return std::cos(kx * amrex::max(0, amrex::min(16, i)) * dx); };
    double worst = 0;
    for (amrex::MFIter mfi(h, false); mfi.isValid(); ++mfi) {
        amrex::Box gbx = mfi.fabbox();
        gbx.setSmall(2, 0);
        gbx.setBig(2, 0);
        amrex::FArrayBox f(gbx, 1, amrex::The_Pinned_Arena());
        f.copy<amrex::RunOn::Device>(h[mfi], gbx);
        amrex::Gpu::streamSynchronize();
        amrex::LoopOnCpu(gbx, [&] (int i, int j, int) {
            const int ic = amrex::max(0, amrex::min(16, i));
            // y is constant, so the y neighbours cancel.
            const double want = h0(ic) + beta * (h0(ic + 1) + h0(ic - 1) - 2 * h0(ic));
            worst = std::max(worst, std::abs(f(amrex::IntVect(i, j, 0)) - want));
        });
    }
    amrex::ParallelAllReduce::Max(worst, amrex::ParallelDescriptor::Communicator());
    EXPECT_LT(worst, tol(1e-14, 1e-6));
}

// Terrain interpolation. IDW returns input points exactly and is
// exact on a plane where the k nearest points are placed symmetrically; ERF's
// bilinear form is exact on a plane anywhere inside the table.
TEST (Mesh, TerrainInterpolation)
{
    auto plane = [] (double x, double y) { return 3.0 + 0.02 * x - 0.05 * y; };
    steer::TerrainPoints pts;
    for (int j = 0; j < 11; ++j) {
        for (int i = 0; i < 13; ++i) {
            pts.x.push_back(100.0 * i);
            pts.y.push_back(80.0 * j);
            pts.z.push_back(plane(100.0 * i, 80.0 * j));
        }
    }
    const steer::IdwInterpolator idw4(pts, 4, 2);
    EXPECT_EQ(idw4(500.0, 320.0), pts.z[4 * 13 + 5]);   // an input point: its stored height
    EXPECT_NEAR(idw4(550.0, 360.0), plane(550.0, 360.0), 1e-12);   // centre of 4 points (double in every build)

    steer::TerrainGrid g;
    g.nx = 5;
    g.ny = 4;
    for (int i = 0; i < 5; ++i) { g.x.push_back(10.0 * i * i); }   // uneven spacing
    for (int j = 0; j < 4; ++j) { g.y.push_back(25.0 * j); }
    for (int i = 0; i < 5; ++i) {
        for (int j = 0; j < 4; ++j) { g.z.push_back(plane(g.x[i], g.y[j])); }   // contiguous in y
    }
    for (const auto& [x, y] : std::vector<std::pair<double, double>>{{3.3, 7.1}, {57.0, 41.0}, {159.9, 74.9}, {90.0, 50.0}}) {
        EXPECT_NEAR(steer::erf_bilinear(g, x, y), plane(x, y), 1e-12) << x << " " << y;
    }
    // More neighbours than points: refused, naming the input and the number of points.
    try {
        (void)steer::IdwInterpolator(pts, 144, 2);
        ADD_FAILURE() << "144 neighbours of 143 points were accepted";
    } catch (const std::runtime_error& e) {
        EXPECT_NE(std::string(e.what()).find("terrain.idw_neighbors = 144"), std::string::npos) << e.what();
        EXPECT_NE(std::string(e.what()).find("143"), std::string::npos) << e.what();
    }
    EXPECT_NO_THROW(steer::IdwInterpolator(pts, 143, 2));

    // Outside the table: ERF's fallback clamps to the edge value.
    EXPECT_EQ(steer::erf_bilinear(g, 1000.0, 1000.0), g.z.back());
}

// The bucket search and brute force pick the same neighbours and weights, but
// a compiler may fuse multiply-adds in one and not the other (x86 vs arm64):
// the last bits may differ. A wrong neighbour changes the result by O(1).
constexpr double kSameBits = 1e-13;

// Brute-force IDW (k nearest by distance, ties by index), as the bucket search.
double idw_brute (const steer::TerrainPoints& pts, int k, double xq, double yq)
{
    std::vector<std::pair<double, int>> d(pts.x.size());
    for (std::size_t i = 0; i < pts.x.size(); ++i) {
        const double dx = pts.x[i] - xq, dy = pts.y[i] - yq;
        // The interpolator's distance: each square rounded, then added (no
        // build can fuse it, and it is symmetric in dx and dy).
        d[i] = {std::fma(dx, dx, 0.0) + std::fma(dy, dy, 0.0), static_cast<int>(i)};
    }
    std::partial_sort(d.begin(), d.begin() + k, d.end());
    double ws = 0, zs = 0;
    for (int i = 0; i < k; ++i) {
        if (d[i].first < 1e-12) { return pts.z[d[i].second]; }
        const double w = std::pow(d[i].first, -2.0 / 2.0);
        ws += w;
        zs += w * pts.z[d[i].second];
    }
    return zs / ws;
}

// Mirror-image neighbours tie exactly and the lower index wins, whatever the
// compiler does with multiply-adds (with
// dx * dx + dy * dy contracted to fma(dx, dx, dy * dy) the two mirror images
// of a query on the diagonal of a regular grid differ in the last bit, and a
// build that contracts differently picked the other one: the Askervein
// surface moved by 0.23 m). A 0.1-spaced grid (not exact in binary), the same
// coordinates in x and y, queries on the diagonal, k = 2, 4, 6 and 8, heights
// that differ from point to point; both point orders, so either mirror image
// is the lower index once.
TEST (Mesh, IdwMirrorTiesAreTheLowerIndex)
{
    for (const bool transposed : {false, true}) {
        steer::TerrainPoints g;
        for (int j = 0; j < 9; ++j) {
            for (int i = 0; i < 9; ++i) {
                const int a = transposed ? j : i, b = transposed ? i : j;
                g.x.push_back(0.1 * a);
                g.y.push_back(0.1 * b);
                g.z.push_back(static_cast<double>((7 * a + 3 * b) % 11));
            }
        }
        for (const int k : {2, 4, 6, 8}) {
            const steer::IdwInterpolator idw(g, k, 2);
            for (int n = 1; n < 80; ++n) {
                const double q = 0.01 * n + 0.003;
                EXPECT_EQ(idw(q, q), idw_brute(g, k, q, q)) << transposed << " k " << k << " at " << q;
            }
        }
    }
}

// The bucket search gives the brute-force IDW answer to within kSameBits
// (1e-13 relative: the same neighbours; double precision in every build): a random cloud with queries inside and
// far outside; a regular grid, whose queries at bucket corners and edge
// midpoints have exact distance ties; a transect (all y = 0) queried from a
// 2-D domain, which once took minutes; and a single point.
TEST (Mesh, IdwBucketsEqualBruteForce)
{
    std::mt19937 rng(7);
    std::uniform_real_distribution<double> u(0, 1000), h(0, 50);
    steer::TerrainPoints cloud;
    for (int n = 0; n < 2000; ++n) {
        cloud.x.push_back(u(rng));
        cloud.y.push_back(u(rng) * 0.4);
        cloud.z.push_back(h(rng));
    }
    const steer::IdwInterpolator idw(cloud, 6, 2);
    for (int q = 0; q < 300; ++q) {
        const double xq = u(rng) * 1.2 - 100, yq = u(rng) * 0.6 - 50;
        ASSERT_NEAR(idw(xq, yq), idw_brute(cloud, 6, xq, yq), kSameBits * std::abs(idw_brute(cloud, 6, xq, yq))) << xq << " " << yq;
    }
    for (const auto& [xq, yq] : std::vector<std::pair<double, double>>{{-1e7, 3e6}, {5e6, -5e6}}) {
        ASSERT_NEAR(idw(xq, yq), idw_brute(cloud, 6, xq, yq), kSameBits * std::abs(idw_brute(cloud, 6, xq, yq))) << xq << " " << yq;
    }

    steer::TerrainPoints grid;
    for (int j = 0; j < 10; ++j) {
        for (int i = 0; i < 10; ++i) {
            grid.x.push_back(10.0 * i);
            grid.y.push_back(10.0 * j);
            grid.z.push_back(static_cast<double>((i * 7 + j * 3) % 11));
        }
    }
    for (const int k : {1, 4, 6, 9}) {
        const steer::IdwInterpolator g(grid, k, 2);
        for (int j = -2; j <= 20; ++j) {
            for (int i = -2; i <= 20; ++i) {
                const double xq = 5.0 * i, yq = 5.0 * j;
                ASSERT_NEAR(g(xq, yq), idw_brute(grid, k, xq, yq), kSameBits * std::abs(idw_brute(grid, k, xq, yq))) << "k " << k << " at " << xq << " " << yq;
            }
        }
    }

    steer::TerrainPoints line;
    for (int i = 0; i < 200; ++i) {
        line.x.push_back(10.0 * i);
        line.y.push_back(0.0);
        line.z.push_back(50.0 * (i % 7));
    }
    const steer::IdwInterpolator tl(line, 6, 2);
    for (int j = 0; j <= 16; ++j) {
        for (int i = 0; i <= 16; ++i) {
            const double xq = 125.0 * i, yq = 125.0 * j;
            ASSERT_NEAR(tl(xq, yq), idw_brute(line, 6, xq, yq), kSameBits * std::abs(idw_brute(line, 6, xq, yq))) << xq << " " << yq;
        }
    }

    // A tie across a bucket edge: points at x = 5 (index 0), 0, 4, 10 on a
    // line make two buckets split at x = 5. From x = 2.5 the 2nd nearest
    // inside the first bucket (x = 0) is 2.5 away, exactly the distance to
    // the edge, where x = 5 also lies; x = 5 has the lower index and wins.
    steer::TerrainPoints tie;
    tie.x = {5.0, 0.0, 4.0, 10.0};
    tie.y = {0.0, 0.0, 0.0, 0.0};
    tie.z = {100.0, 0.0, 50.0, 7.0};
    const steer::IdwInterpolator ti(tie, 2, 2);
    EXPECT_NEAR(ti(2.5, 0.0), idw_brute(tie, 2, 2.5, 0.0), kSameBits * 100);
    EXPECT_NEAR(idw_brute(tie, 2, 2.5, 0.0), (50.0 / 2.25 + 100.0 / 6.25) / (1 / 2.25 + 1 / 6.25), kSameBits * 100);

    steer::TerrainPoints one;
    one.x = {3.0};
    one.y = {4.0};
    one.z = {12.5};
    const steer::IdwInterpolator o(one, 1, 2);
    EXPECT_EQ(o(3.0, 4.0), 12.5);
    EXPECT_EQ(o(-1e9, 1e9), 12.5);
}

// Map coordinates. With UTM-sized coordinates (4.6e6 m) the
// file is read and interpolated in double, so an input point is returned
// exactly in every build (in float the coordinates alone are 0.5 m apart).
TEST (Mesh, TerrainAtMapCoordinates)
{
    const fs::path dir = fs::temp_directory_path() / ("steer_utm_" + std::to_string(amrex::ParallelDescriptor::NProcs()));
    const std::string file = (dir / "utm.xyz").string();
    if (amrex::ParallelDescriptor::IOProcessor()) {
        fs::create_directories(dir);
        std::ofstream os(file);
        os.precision(17);
        for (int j = 0; j < 5; ++j) {
            for (int i = 0; i < 5; ++i) { os << 4.6e6 + 0.3 * i << " " << 5.2e6 + 0.3 * j << " " << 100.0 + i + 10.0 * j << "\n"; }
        }
    }
    amrex::ParallelDescriptor::Barrier();
    const auto pts = steer::read_xyz_points(file);
    const steer::IdwInterpolator idw(pts, 6, 2);
    EXPECT_EQ(idw(4.6e6 + 0.3, 5.2e6 + 0.6), 121.0);
}

// File terrain on a periodic domain wraps, so the seam nodes
// 0 and n hold one height and ghosts are periodic images, although the point
// cloud itself is not periodic.
TEST (Mesh, FileTerrainSeamIsPeriodic)
{
    const fs::path dir = fs::temp_directory_path() / ("steer_seam_" + std::to_string(amrex::ParallelDescriptor::NProcs()));
    const std::string file = (dir / "ramp.xyz").string();
    if (amrex::ParallelDescriptor::IOProcessor()) {
        fs::create_directories(dir);
        std::ofstream os(file);
        for (int j = 0; j <= 10; ++j) {
            for (int i = 0; i <= 12; ++i) { os << 100.0 * i << " " << 100.0 * j << " " << 2.0 * i + j << "\n"; }
        }
    }
    amrex::ParallelDescriptor::Barrier();
    MeshCase s;
    s.in.mesh.n_cell = amrex::IntVect(12, 10, 4);
    s.in.mesh.prob_hi = {1200, 1000, 400};
    s.in.mesh.is_periodic = {1, 0, 0};
    s.in.mesh.max_grid_size = {4, 5};
    s.in.terrain.type = "xyz";
    s.in.terrain.file = file;
    s.make();
    steer::fill_terrain_surface(s.z, s.geom, s.in.terrain);
    // Every node (i, j) with i = 12 or a ghost equals the node at i mod 12.
    double worst = 0;
    for (amrex::MFIter mfi(s.z, false); mfi.isValid(); ++mfi) {
        amrex::Box gbx = mfi.fabbox();
        gbx.setSmall(2, 0);
        gbx.setBig(2, 0);
        amrex::FArrayBox f(gbx, 1, amrex::The_Pinned_Arena());
        f.copy<amrex::RunOn::Device>(s.z[mfi], gbx);
        amrex::Gpu::streamSynchronize();
        amrex::LoopOnCpu(gbx, [&] (int i, int j, int) {
            const int iw = ((i % 12) + 12) % 12;
            const int jc = amrex::max(0, amrex::min(10, j));
            // On the ramp's own points IDW returns them exactly.
            const double want = 2.0 * iw + jc;
            worst = std::max(worst, std::abs(f(amrex::IntVect(i, j, 0)) - want));
        });
    }
    amrex::ParallelAllReduce::Max(worst, amrex::ParallelDescriptor::Communicator());
    EXPECT_EQ(worst, 0.0);
}

// z_phys (cell centres), detJ and the nodal heights equal those
// ERF writes for the same deck (ERF 92410d57, Neutral_Hill_2D on 32 x 1 x 16,
// max_step = 0; Tests/Unit_Tests/Gold/README.md). Also the number of STF levels capped,
// which ERF reported as 2 of 16.
TEST (Mesh, MetricsEqualErf)
{
    const char* names[] = {"erf_hill2d_btf", "erf_hill2d_stf", "erf_hill2d_sullivan"};
    for (const int sm : {0, 1, 2}) {
        MeshCase s = hill2d(sm);
        s.mesh.build(s.in, s.geom, s.z);
        amrex::PlotFileData pf(gold(names[sm]));
        amrex::MultiFab zg(s.ba, s.dm, 1, 0), Jg(s.ba, s.dm, 1, 0);
        zg.ParallelCopy(pf.get(0, "z_phys"), 0, 0, 1);
        Jg.ParallelCopy(pf.get(0, "detJ"), 0, 0, 1);
        const auto [dz, mz] = max_diff(s.mesh.z_cc, 0, zg, 0);
        const auto [dJ, mJ] = max_diff(s.mesh.detJ, 0, Jg, 0);
        EXPECT_LE(dz, tol(1e-13, 1e-6) * mz) << names[sm] << " z_phys";
        // detJ is a difference of node heights: float rounding grows by z / dz.
        EXPECT_LE(dJ, tol(1e-13, 1e-5) * mJ) << names[sm] << " detJ";

        // Nodal: ERF writes z - k dz in component 2 of Nu_nd.
        amrex::MultiFab nu;
        amrex::VisMF::Read(nu, gold(names[sm]) + "/Level_0/Nu_nd");
        amrex::MultiFab zn(s.z.boxArray(), s.dm, 1, 0);
        zn.ParallelCopy(nu, 2, 0, 1);
        add_k_dz(zn, s.geom.CellSize(2));
        const auto [dn, mn] = max_diff(s.z, 0, zn, 0);
        EXPECT_LE(dn, tol(1e-12, 1e-6) * mn) << names[sm] << " z_phys_nd";
    }
    MeshCase stf = hill2d(1);
    stf.mesh.build(stf.in, stf.geom, stf.z);
    EXPECT_EQ(stf.mesh.quality().stf_capped_levels, 2);
}

// The mesh keeps the smallest detJ when it makes its metrics (the pressure
// correction reads it every iteration): after build, adopt and a
// restart check, the kept value is the field's minimum to the last bit. On
// flat ground it is the first layer over the computational spacing, 40/100.
TEST (Mesh, KeepsTheSmallestJacobian)
{
    MeshCase flat = hill3d(1);
    flat.in.terrain.type = "flat";
    flat.make();
    flat.mesh.build(flat.in, flat.geom, flat.z);
    EXPECT_NEAR(flat.mesh.min_detJ(), 0.4, 1e-6);

    MeshCase s = hill3d(1);
    s.mesh.build(s.in, s.geom, s.z);
    const amrex::Real m = s.mesh.detJ.min(0);
    EXPECT_EQ(s.mesh.min_detJ(), m);
    EXPECT_LT(m, flat.mesh.min_detJ());   // the hill squeezes the first layer
    s.mesh.check_restart(s.in, s.geom, s.z);
    EXPECT_EQ(s.mesh.min_detJ(), m);

    steer::Mesh other;
    other.define(s.ba, s.dm);
    amrex::MultiFab z2(s.z.boxArray(), s.dm, 1, s.z.nGrowVect());
    amrex::MultiFab::Copy(z2, s.z, 0, 0, 1, s.z.nGrowVect());
    other.adopt(s.mesh, s.geom, z2);
    EXPECT_EQ(other.min_detJ(), other.detJ.min(0));
    EXPECT_EQ(other.min_detJ(), m);
}

// A restart with changed terrain inputs is refused.
TEST (Mesh, RestartWithOtherTerrainIsRefused)
{
    MeshCase s = hill3d(1);
    s.mesh.build(s.in, s.geom, s.z);
    EXPECT_NO_THROW(s.mesh.check_restart(s.in, s.geom, s.z));
    auto other = s.in;
    other.terrain.hill_height = 151;
    EXPECT_THROW(s.mesh.check_restart(other, s.geom, s.z), std::runtime_error);
}

// A checkpoint whose node heights lie within restart_height_tolerance of
// this build's (as from a compiler that contracts the multiply-adds
// differently) restarts, on this build's heights; one beyond it, or with a
// NaN height, is refused. Before, any difference refused it.
TEST (Mesh, RestartAcceptsHeightsWithinAFewUlp)
{
    MeshCase s = hill3d(1);
    s.mesh.build(s.in, s.geom, s.z);
    amrex::MultiFab ref(s.z.boxArray(), s.z.DistributionMap(), 1, s.z.nGrowVect());
    amrex::MultiFab::Copy(ref, s.z, 0, 0, 1, s.z.nGrowVect());
    const amrex::Real tol = steer::restart_height_tolerance(s.mesh.zlevels().back());
    EXPECT_GT(tol, 0);
    EXPECT_LT(tol, amrex::Real(100) * std::numeric_limits<amrex::Real>::epsilon() * s.mesh.zlevels().back());
    // Every valid node moved: up by one ulp, or by +-tol / 2.
    auto perturb = [&] (int mode, amrex::Real by) {
        amrex::MultiFab::Copy(s.z, ref, 0, 0, 1, s.z.nGrowVect());
        for (amrex::MFIter mfi(s.z, false); mfi.isValid(); ++mfi) {
            const auto z = s.z.array(mfi);
            amrex::LoopOnCpu(mfi.validbox(), [&] (int i, int j, int k) {
                const amrex::Real v = z(i, j, k);
                z(i, j, k) = (mode == 0) ? std::nextafter(v, std::numeric_limits<amrex::Real>::infinity())
                           : v + (((i + j + k) % 2 == 0) ? by : -by);
            });
        }
    };
    auto same_as_ref = [&] () {
        amrex::MultiFab d(s.z.boxArray(), s.z.DistributionMap(), 1, s.z.nGrowVect());
        amrex::MultiFab::Copy(d, s.z, 0, 0, 1, s.z.nGrowVect());
        amrex::MultiFab::Subtract(d, ref, 0, 0, 1, s.z.nGrowVect());
        return d.norminf(0, d.nGrow()) == 0;
    };
    perturb(0, 0);
    EXPECT_NO_THROW(s.mesh.check_restart(s.in, s.geom, s.z));
    EXPECT_TRUE(same_as_ref()) << "the run continues on this build's heights";
    perturb(1, tol / 2);
    EXPECT_NO_THROW(s.mesh.check_restart(s.in, s.geom, s.z));
    EXPECT_TRUE(same_as_ref());
    perturb(1, 2 * tol);
    EXPECT_THROW(s.mesh.check_restart(s.in, s.geom, s.z), std::runtime_error);
    perturb(1, 1000 * tol);   // 1.7e-8 m in double
    EXPECT_THROW(s.mesh.check_restart(s.in, s.geom, s.z), std::runtime_error);
    // One NaN node.
    amrex::MultiFab::Copy(s.z, ref, 0, 0, 1, s.z.nGrowVect());
    for (amrex::MFIter mfi(s.z, false); mfi.isValid(); ++mfi) {
        if (mfi.index() != 0) { continue; }
        const amrex::Box vb = mfi.validbox();
        const amrex::IntVect iv = vb.smallEnd() + amrex::IntVect(1, 1, 2);
        s.z.array(mfi)(iv[0], iv[1], iv[2]) = std::numeric_limits<amrex::Real>::quiet_NaN();
    }
    {
        // The check tests the NaN first (d != d, quiet), but clang may still
        // evaluate the ordered d > tol of the same lane, which raises the
        // invalid flag the CI traps: the NaN case runs without the trap.
        const steer::test::ScopedNoInvalidTrap no_trap;
        EXPECT_THROW(s.mesh.check_restart(s.in, s.geom, s.z), std::runtime_error);
    }
}

// The quality report on a steep ridge warns about STF capping.
TEST (Mesh, QualityReportFlagsSteepTerrain)
{
    MeshCase s = hill2d(1);
    s.in.terrain.hill_height = 600;
    s.in.terrain.hill_half_width = 300;
    s.mesh.build(s.in, s.geom, s.z);
    EXPECT_GT(s.mesh.quality().stf_capped_levels, 2);
    EXPECT_NE(s.mesh.quality_report().find("WARNING: the STF smoothing stopped early"), std::string::npos);
    // z_H = 2.44 * 600 / 0.5 = 2928 m is above the 1000 m top: the top is not flat.
    EXPECT_GT(s.mesh.quality().max_top_displacement, 10);
    EXPECT_NE(s.mesh.quality_report().find("WARNING: the terrain imprint reaches the top"), std::string::npos);
    EXPECT_LE(s.mesh.quality().min_nodal_thickness_ratio, s.mesh.quality().min_thickness_ratio);
    EXPECT_GE(s.mesh.quality().min_nodal_thickness_ratio, 0.5 * (1 - 1e-12));   // gamma_m
    EXPECT_GT(s.mesh.quality().max_ground_slope_deg, 30);
    EXPECT_LT(s.mesh.quality().min_thickness_ratio, 0.6);
}

// The report's slope is |grad z|. A ridge along the grid
// diagonal has the slope 0.8578 H / L (max of |dh/ds|, at s = L / sqrt 2);
// the larger of the x and y slopes would give 1/sqrt 2 of it.
TEST (Mesh, QualitySlopeOfDiagonalRidge)
{
    MeshCase s = hill3d(0);
    s.in.mesh.n_cell = amrex::IntVect(80, 80, 12);
    s.in.mesh.prob_hi = {2000, 2000, 1200};
    s.in.mesh.max_grid_size = {32, 32};
    s.make();
    fill_diagonal_ridge(s.z, s.geom, 100, 400);
    s.mesh.build_from_ground(s.in, s.geom, s.z);
    const double exact = std::atan(100.0 / 400.0 * std::sqrt(2.0 / std::exp(1.0))) * 57.29577951308232;
    EXPECT_NEAR(s.mesh.quality().max_ground_slope_deg, exact, 0.1) << "exact " << exact;
}

// A plane ground h = sx x + sy y, written straight into the k = 0 slab.
void fill_ramp (amrex::MultiFab& z, const amrex::Geometry& geom, amrex::Real sx, amrex::Real sy)
{
    const auto dx = geom.CellSizeArray();
    const int k0 = geom.Domain().smallEnd(2);
    const int hx = geom.Domain().bigEnd(0) + 1;
    const int hy = geom.Domain().bigEnd(1) + 1;
    for (amrex::MFIter mfi(z); mfi.isValid(); ++mfi) {
        amrex::Box bx = mfi.growntilebox();
        bx.setSmall(2, k0);
        bx.setBig(2, k0);
        const auto a = z.array(mfi);
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            const int ii = amrex::min(amrex::max(i, 0), hx);
            const int jj = amrex::min(amrex::max(j, 0), hy);
            a(i, j, k0) = sx * ii * dx[0] + sy * jj * dx[1];
        });
    }
}

// A BTF mesh over the ramp h = sx x + sy y: 24 x 20 x nz cells over 2400 x 2000 x 1200 m, in several boxes.
MeshCase ramp (amrex::Real sx, amrex::Real sy, int nz)
{
    MeshCase s;
    s.in.mesh.n_cell = amrex::IntVect(24, 20, nz);
    s.in.mesh.prob_lo = {0, 0, 0};
    s.in.mesh.prob_hi = {2400, 2000, 1200};
    s.in.mesh.max_grid_size = {8, 8};
    s.in.terrain.smoothing = 0;
    s.make();
    fill_ramp(s.z, s.geom, sx, sy);
    s.mesh.build_from_ground(s.in, s.geom, s.z);
    return s;
}

// The report's ground step is the ground's rise to the next column over the
// thinner first layer of the two. On a BTF ramp the first layer at a node is
// dz (1 - h / z_top), so the largest value is at the highest pair of nodes:
// slope * dx / (dz (1 - h_max / z_top)). A ramp in y (dy = 100 m, 0.3: 600 m
// at the far side, layers of 100 m thinned to 50 m) gives 30 / 50 = 0.6; a
// ramp in x (0.3: 720 m, 40 m) gives 30 / 40 = 0.75; both below the warning.
TEST (Mesh, QualityGroundStepOfRamp)
{
    MeshCase y = ramp(0, 0.3, 12);
    EXPECT_NEAR(y.mesh.quality().max_ground_step_layers, 0.6, tol(1e-10, 1e-4));
    MeshCase x = ramp(0.3, 0, 12);
    EXPECT_NEAR(x.mesh.quality().max_ground_step_layers, 0.75, tol(1e-10, 1e-4));
    const std::string rep = x.mesh.quality_report();
    EXPECT_NE(rep.find("max ground step / first layer thickness    = "), std::string::npos) << rep;
    if (std::is_same_v<amrex::Real, double>) {
        EXPECT_NE(rep.find("max ground step / first layer thickness    = 7.500000000e-01"), std::string::npos) << rep;
    }
    EXPECT_EQ(rep.find("WARNING: the ground steps"), std::string::npos) << rep;
}

// Above kGroundStepTested the report warns and names the number. A ramp in x of
// 0.48 (1152 m at the far side) under 120 layers of 10 m thinned to 0.4 m:
// 48 / 0.4 = 120. With 0.4 (960 m, layers of 2 m): 40 / 2 = 20, no warning.
TEST (Mesh, QualityReportWarnsOnAbruptGround)
{
    ASSERT_GT(120.0, static_cast<double>(steer::kGroundStepTested));
    ASSERT_LT(20.0, static_cast<double>(steer::kGroundStepTested));
    MeshCase steep = ramp(0.48, 0, 120);
    EXPECT_NEAR(steep.mesh.quality().max_ground_step_layers, 120.0, tol(1e-7, 0.5));
    const std::string rep = steep.mesh.quality_report();
    EXPECT_NE(rep.find("WARNING: the ground steps by up to 1"), std::string::npos) << rep;
    EXPECT_NE(rep.find(" first layers between neighbouring columns, above the tested 64"), std::string::npos) << rep;
    if (std::is_same_v<amrex::Real, double>) {
        EXPECT_NE(rep.find("WARNING: the ground steps by up to 120 first layers"), std::string::npos) << rep;
    }
    MeshCase mild = ramp(0.4, 0, 120);
    EXPECT_NEAR(mild.mesh.quality().max_ground_step_layers, 20.0, tol(1e-8, 1e-2));
    EXPECT_EQ(mild.mesh.quality_report().find("WARNING: the ground steps"), std::string::npos);
}

// A ground that reaches the top, and inverted cells, stop the run.
TEST (Mesh, TerrainThatFillsTheDomainIsRefused)
{
    MeshCase tall = hill2d(1);
    tall.in.terrain.hill_height = 1000;   // the top level is 1000 m
    EXPECT_THROW(tall.mesh.build(tall.in, tall.geom, tall.z), std::runtime_error);
    // Sullivan: dz/dz_k = 1 - 3 (1 - z_k/z_top)^2 h / z_top < 0 near the ground once h > z_top / 3.
    MeshCase inv = hill2d(2);
    inv.in.terrain.hill_height = 500;
    EXPECT_THROW(inv.mesh.build(inv.in, inv.geom, inv.z), std::runtime_error);
    MeshCase ok = hill2d(2);
    ok.in.terrain.hill_height = 300;
    EXPECT_NO_THROW(ok.mesh.build(ok.in, ok.geom, ok.z));
    EXPECT_GT(ok.mesh.quality().min_nodal_thickness_ratio, 0);
}

// Every mapping keeps the ground layer exactly as the surface
// was given. ERF's BTF rewrote it as h z_top / z_top (within 1 ulp of h) while
// other threads read it, a race on GPU; STEER's copy leaves it alone.
TEST (Mesh, GroundLayerIsTheGivenSurface)
{
    for (const int sm : {0, 1, 2}) {
        MeshCase s = hill3d(sm);
        steer::fill_terrain_surface(s.z, s.geom, s.in.terrain);
        amrex::MultiFab ground(s.z.boxArray(), s.dm, 1, 0);
        amrex::MultiFab::Copy(ground, s.z, 0, 0, 1, 0);
        s.mesh.build_from_ground(s.in, s.geom, s.z);
        long ndiff = 0;
        for (amrex::MFIter mfi(ground, false); mfi.isValid(); ++mfi) {
            amrex::Box bx = mfi.validbox();
            bx.setBig(2, 0);
            amrex::FArrayBox a(bx, 1, amrex::The_Pinned_Arena()), b(bx, 1, amrex::The_Pinned_Arena());
            a.copy<amrex::RunOn::Device>(s.z[mfi], bx);
            b.copy<amrex::RunOn::Device>(ground[mfi], bx);
            amrex::Gpu::streamSynchronize();
            amrex::LoopOnCpu(bx, [&] (int i, int j, int) {
                ndiff += (a(amrex::IntVect(i, j, 0)) != b(amrex::IntVect(i, j, 0))) ? 1 : 0;
            });
        }
        amrex::ParallelAllReduce::Sum(ndiff, amrex::ParallelDescriptor::Communicator());
        EXPECT_EQ(ndiff, 0) << "smoothing " << sm;
    }
}

// Every node of z_phys_nd, ghosts included, holds a height,
// for all three mappings with periodic and non-periodic sides. ERF's builder
// first sets the nodes outside the domain to bogus_large_value (1e150); the
// BTF fix of #4 (the ground layer is not rewritten) had left the ground nodes
// of the ghost columns outside non-periodic sides at that value, and the
// extrapolation below the ground at 2e150, which a Dirichlet-ground Poisson
// solve then read (the Tucker wall distance).
TEST (Mesh, NoSentinelNodesLeft)
{
    for (const int sm : {0, 1, 2}) {
        for (const int per : {0, 1}) {
            MeshCase s = hill3d(sm);
            s.in.mesh.is_periodic = {per, per, 0};
            s.make();
            s.mesh.build(s.in, s.geom, s.z);
            double worst = 0;
            for (amrex::MFIter mfi(s.z, false); mfi.isValid(); ++mfi) {
                const amrex::Box gb = mfi.fabbox();
                amrex::FArrayBox f(gb, 1, amrex::The_Pinned_Arena());
                f.copy<amrex::RunOn::Device>(s.z[mfi], gb);
                amrex::Gpu::streamSynchronize();
                amrex::LoopOnCpu(gb, [&] (int i, int j, int k) {
                    const double v = f(amrex::IntVect(i, j, k));
                    worst = std::isfinite(v) ? std::max(worst, std::abs(v)) : 1e300;
                });
            }
            amrex::ParallelAllReduce::Max(worst, amrex::ParallelDescriptor::Communicator());
            EXPECT_LT(worst, 1e4) << "smoothing " << sm << " periodic " << per;
        }
    }
}

// Node heights shared by two boxes (or periodic images) are equal: the
// operators read each box's copy, and a seam difference would make the two
// boxes that share a face compute different residuals there. Every mapping,
// periodic and not, on several boxes.
TEST (Mesh, SharedNodesAgree)
{
    for (const int sm : {0, 1, 2}) {
        for (const int per : {0, 1}) {
            MeshCase s = hill3d(sm);
            s.in.mesh.is_periodic = {per, per, 0};
            s.make();
            s.mesh.build(s.in, s.geom, s.z);
            ASSERT_GT(s.z.boxArray().size(), 1);
            amrex::MultiFab synced(s.z.boxArray(), s.z.DistributionMap(), 1, 0);
            amrex::MultiFab::Copy(synced, s.z, 0, 0, 1, 0);
            synced.OverrideSync(s.geom.periodicity());
            amrex::MultiFab::Subtract(synced, s.z, 0, 0, 1, 0);
            EXPECT_EQ(static_cast<double>(synced.norm0()), 0.0) << "smoothing " << sm << " periodic " << per;
        }
    }
}

// Every ghost node in x and y holds the height of the node it
// stands for, at every k (ghost rows in z included): its periodic image in a
// periodic direction, the edge node in a non-periodic one. A corner ghost
// outside a non-periodic face and a periodic one (x walls, y periodic: node
// (-1, -1)) is the edge node of the periodic image's column, (0, ny - 1),
// not (0, 0). ERF's construction clamps the ghost columns in both directions
// and FillBoundary cannot reach those corners (their periodic image is a
// ghost node too), so before the fix they held the clamped column's heights.
TEST (Mesh, GhostNodesStandForTheirImages)
{
    for (const int sm : {0, 1, 2}) {
        for (const auto& per : {std::array<int, 3>{1, 0, 0}, std::array<int, 3>{0, 1, 0}, std::array<int, 3>{0, 0, 0},
                                std::array<int, 3>{1, 1, 0}, std::array<int, 3>{0, 1, 1}}) {
            MeshCase s = hill3d(sm, "round");
            s.in.mesh.is_periodic = {per[0], per[1], 0};
            s.make();
            if (per[2] != 0) {
                // Boxes split in z as well (ERF's construction supports it).
                s.ba.maxSize(amrex::IntVect(8, 8, 5));
                s.dm = amrex::DistributionMapping(s.ba);
                s.z.define(amrex::convert(s.ba, amrex::IntVect(1)), s.dm, 1, steer::ngrow_nodal);
                s.z.setVal(0.0);
                s.mesh.define(s.ba, s.dm);
            }
            s.mesh.build(s.in, s.geom, s.z);
            const int nx = s.in.mesh.n_cell[0], ny = s.in.mesh.n_cell[1];
            const int ng = s.z.nGrow();
            const int kl = -ng, kh = s.in.mesh.n_cell[2] + ng;
            const int nk = kh - kl + 1;
            // The columns of the domain's nodes, every k of the fabs, on every
            // rank: the smallest and largest copy over the boxes that hold a
            // node (they must agree; no arithmetic on the values).
            const double inf = std::numeric_limits<double>::infinity();
            std::vector<double> lo((nx + 1) * (ny + 1) * nk, inf), hi(lo.size(), -inf);
            auto at = [&] (int i, int j, int k) { return (static_cast<std::size_t>(k - kl) * (ny + 1) + j) * (nx + 1) + i; };
            for (amrex::MFIter mfi(s.z, false); mfi.isValid(); ++mfi) {
                const amrex::Box gb = mfi.fabbox();
                amrex::FArrayBox f(gb, 1, amrex::The_Pinned_Arena());
                f.copy<amrex::RunOn::Device>(s.z[mfi], gb);
                amrex::Gpu::streamSynchronize();
                const amrex::Box vb = mfi.validbox();
                amrex::LoopOnCpu(gb, [&] (int i, int j, int k) {
                    if (i < vb.smallEnd(0) || i > vb.bigEnd(0) || j < vb.smallEnd(1) || j > vb.bigEnd(1)) { return; }
                    const double v = static_cast<double>(f(amrex::IntVect(i, j, k)));
                    lo[at(i, j, k)] = std::min(lo[at(i, j, k)], v);
                    hi[at(i, j, k)] = std::max(hi[at(i, j, k)], v);
                });
            }
            const auto comm = amrex::ParallelDescriptor::Communicator();
            amrex::ParallelAllReduce::Min(lo.data(), static_cast<int>(lo.size()), comm);
            amrex::ParallelAllReduce::Max(hi.data(), static_cast<int>(hi.size()), comm);
            long split = 0;
            for (std::size_t m = 0; m < lo.size(); ++m) { if (lo[m] != hi[m]) { ++split; } }
            EXPECT_EQ(split, 0) << "copies of a domain node disagree";
            // The node a ghost stands for: periodic node n is node 0.
            auto image = [] (int i, int n, bool p) { return p ? ((i % n) + n) % n : std::max(0, std::min(n, i)); };
            long bad = 0;
            double worst = 0;
            for (amrex::MFIter mfi(s.z, false); mfi.isValid(); ++mfi) {
                const amrex::Box gb = mfi.fabbox();
                amrex::FArrayBox f(gb, 1, amrex::The_Pinned_Arena());
                f.copy<amrex::RunOn::Device>(s.z[mfi], gb);
                amrex::Gpu::streamSynchronize();
                amrex::LoopOnCpu(gb, [&] (int i, int j, int k) {
                    const int ii = image(i, nx, per[0] != 0), jj = image(j, ny, per[1] != 0);
                    if (ii == i && jj == j) { return; }
                    const double ref = lo[at(ii, jj, k)];
                    const double v = static_cast<double>(f(amrex::IntVect(i, j, k)));
                    if (v != ref) { ++bad; worst = std::max(worst, std::abs(v - ref)); }
                });
            }
            amrex::ParallelAllReduce::Sum(bad, comm);
            amrex::ParallelAllReduce::Max(worst, comm);
            EXPECT_EQ(bad, 0) << "smoothing " << sm << ", periodic " << per[0] << " " << per[1] << (per[2] ? ", split in z" : "")
                              << ", worst " << worst << " m";
        }
    }
}

} // namespace

// The Agnesi ground's ghost nodes as written: in a periodic
// direction each is its periodic image (equal to what FillBoundary gives,
// bit for bit), and outside a non-periodic face the nearest domain node.
// The three hill shapes on a domain not centred at the origin, on boxes of 8 cells, with x periodic and
// y not, then the reverse. Before, the periodic ghosts were clamped to the
// face node: off by 2.52 m (x periodic) and 4.05 m (y periodic) here, for
// the shapes that vary along the periodic direction.
TEST(Mesh, AgnesiGhostNodesWrapInPeriodicDirections)
{
    for (const int per : {0, 1}) {
        for (const std::string shape : {"round", "ridge_x", "ridge_y"}) {
            MeshCase s;
            s.in.mesh.n_cell = amrex::IntVect(24, 20, 4);
            s.in.mesh.prob_lo = {-300, -200, 0};
            s.in.mesh.prob_hi = {2100, 1800, 400};
            s.in.mesh.is_periodic = {per == 0 ? 1 : 0, per == 1 ? 1 : 0, 0};
            s.in.mesh.max_grid_size = {8, 8};
            s.in.terrain.type = "agnesi";
            s.in.terrain.hill_shape = shape;
            s.in.terrain.hill_height = 150;
            s.in.terrain.hill_half_width = 400;
            s.make();
            steer::fill_terrain_surface(s.z, s.geom, s.in.terrain);
            amrex::MultiFab ref(s.z.boxArray(), s.z.DistributionMap(), 1, s.z.nGrowVect());
            amrex::MultiFab::Copy(ref, s.z, 0, 0, 1, s.z.nGrowVect());
            ref.FillBoundary(s.geom.periodicity());
            amrex::MultiFab::Subtract(ref, s.z, 0, 0, 1, s.z.nGrowVect());
            EXPECT_EQ(ref.norminf(0, ref.nGrow()), 0) << shape << " periodic " << per;
            amrex::Gpu::streamSynchronize();
            // The ghosts outside the non-periodic faces take the face node.
            const int d = 1 - per;
            const int hi = s.geom.Domain().bigEnd(d) + 1;
            for (amrex::MFIter mfi(s.z); mfi.isValid(); ++mfi) {
                const auto z = s.z.const_array(mfi);
                const amrex::Box gb = mfi.fabbox();
                amrex::LoopOnCpu(gb, [&] (int i, int j, int k) {
                    const int m = (d == 0) ? i : j;
                    if (k != 0 || (m >= 0 && m <= hi)) { return; }
                    const int mc = (m < 0) ? 0 : hi;
                    const int ic = (d == 0) ? mc : i, jc = (d == 1) ? mc : j;
                    if (gb.contains(amrex::IntVect(ic, jc, 0))) {
                        EXPECT_EQ(z(i, j, 0), z(ic, jc, 0)) << shape << " " << i << " " << j;
                    }
                });
            }
        }
    }
}

// The node heights do not depend on the layout: the same mesh cut into one
// box, boxes of at most 8 x 8 cells and of at most 12 x 4 cells has the same heights, bit for bit, at
// every node a box holds (every box's copy of a seam node, and the ghost
// nodes). Each box computes its own copy of a
// shared node and OverrideSync keeps one; with gcc's contracted multiply-adds
// the copies could differ in the last bits, so the kept copy, and the mesh,
// changed with mesh.max_grid_size. Every mapping, periodic and not.
TEST (Mesh, NodeHeightsDoNotDependOnTheLayout)
{
    for (const int sm : {0, 1, 2}) {
        for (const int per : {0, 1}) {
            MeshCase one = hill3d(sm);
            one.in.mesh.is_periodic = {per, per, 0};
            one.in.mesh.max_grid_size = {64, 64};
            one.make();
            one.mesh.build(one.in, one.geom, one.z);
            ASSERT_EQ(one.z.boxArray().size(), 1);
            for (const std::array<int, 2> mgs : {std::array<int, 2>{8, 8}, std::array<int, 2>{12, 4}}) {
                MeshCase s = hill3d(sm);
                s.in.mesh.is_periodic = {per, per, 0};
                s.in.mesh.max_grid_size = {mgs[0], mgs[1]};
                s.make();
                s.mesh.build(s.in, s.geom, s.z);
                ASSERT_GT(s.z.boxArray().size(), 1);
                // The one-box mesh (its ghost nodes too) onto this layout: every box's copy of a seam
                // node, and every ghost node, is compared.
                const amrex::IntVect ng = s.z.nGrowVect();
                amrex::MultiFab ref(s.z.boxArray(), s.z.DistributionMap(), 1, ng);
                ref.ParallelCopy(one.z, 0, 0, 1, ng, ng);
                const auto [d, m] = max_diff_grown(s.z, ref);
                EXPECT_EQ(d, 0.0) << "smoothing " << sm << " periodic " << per << " max_grid_size " << mgs[0] << " "
                                  << mgs[1] << " (largest height " << m << " m)";
            }
        }
    }
}
