// forcing.pressure_gradient_file (PressureGradientField.H): the file's values reach every cell and ghost cell of a
// mesh of several boxes (wrapped in a periodic direction, the nearest cell past a domain face); the force at a face
// is the mean of its two cells, written out again here; a file of another mesh, a short or long file, a missing file
// and a value that is not finite are named; and the refusals with the rest of the deck.
#include "PoissonTestHelpers.H"
#include "PressureGradientField.H"

#include <AMReX_ParallelDescriptor.H>

#include <gtest/gtest.h>

#include <cmath>
#include <cstdint>
#include <fstream>
#include <limits>
#include <string>
#include <vector>

namespace {

using steer::PoissonFace;
using steer::ptest::PCase;

// 24 x 20 x 6 cells in boxes of at most 16 x 16 (four boxes of unequal size), periodic in x, not in y.
PCase make_mesh ()
{
    steer::ptest::Manufactured ms;
    ms.Lx = 1000;
    ms.Ly = 800;
    ms.H0 = 0;
    return steer::ptest::make_case(24, 20, 6, PoissonFace::periodic, PoissonFace::neumann, ms, 0, false);
}

// The force in the file at cell (i, j, k): no symmetry in i, j or k, and F_y unlike F_x.
double force (int c, int i, int j, int k)
{
    return c == 0 ? 1.0e-3 * (1.0 + 0.37 * i - 0.11 * j + 0.05 * k + 0.013 * i * j)
                  : -2.0e-3 + 0.21e-3 * i + 0.17e-3 * j * k - 0.4e-3 * k;
}

std::vector<double> file_values (const amrex::Box& dom)
{
    std::vector<double> v;
    for (int c = 0; c < 2; ++c) {
        for (int k = dom.smallEnd(2); k <= dom.bigEnd(2); ++k) {
            for (int j = dom.smallEnd(1); j <= dom.bigEnd(1); ++j) {
                for (int i = dom.smallEnd(0); i <= dom.bigEnd(0); ++i) { v.push_back(force(c, i, j, k)); }
            }
        }
    }
    return v;
}

// The file, written by the I/O rank alone; the other ranks wait for it.
void write_file (const std::string& name, const std::int32_t head[3], const std::vector<double>& v, int head_count = 3)
{
    // Every rank has finished with the file's last content before it is written again, and none reads before it is
    // written.
    amrex::ParallelDescriptor::Barrier();
    if (amrex::ParallelDescriptor::IOProcessor()) {
        std::ofstream out(name, std::ios::binary | std::ios::trunc);
        out.write(reinterpret_cast<const char*>(head), static_cast<std::streamsize>(head_count * sizeof(std::int32_t)));
        out.write(reinterpret_cast<const char*>(v.data()), static_cast<std::streamsize>(v.size() * sizeof(double)));
    }
    amrex::ParallelDescriptor::Barrier();
}

// A copy of mf the host can read.
amrex::MultiFab on_host (const amrex::MultiFab& mf)
{
    amrex::MultiFab h(mf.boxArray(), mf.DistributionMap(), mf.nComp(), mf.nGrow(),
                      amrex::MFInfo().SetArena(amrex::The_Pinned_Arena()));
    amrex::dtoh_memcpy(h, mf);
    return h;
}

// The cell the field holds at (i, j, k): wrapped in x, the nearest cell in y and z.
double expected_cell (int c, int i, int j, int k, const amrex::Box& dom)
{
    const int nx = dom.length(0);
    const int iw = ((i % nx) + nx) % nx;
    const int jc = std::min(std::max(j, dom.smallEnd(1)), dom.bigEnd(1));
    const int kc = std::min(std::max(k, dom.smallEnd(2)), dom.bigEnd(2));
    return static_cast<double>(static_cast<amrex::Real>(force(c, iw, jc, kc)));
}

TEST(PressureGradientField, TheFileReachesEveryCellAndGhostCell)
{
    const PCase c = make_mesh();
    ASSERT_GT(c.ba.size(), 1);
    const amrex::Box dom = c.geom.Domain();
    const std::int32_t head[3] = {dom.length(0), dom.length(1), dom.length(2)};
    const std::vector<double> v = file_values(dom);
    const std::string name = "ut_pgf_field.bin";
    write_file(name, head, v);

    std::vector<double> got;
    EXPECT_EQ(steer::read_pressure_gradient_file(name, dom, got), "");
    EXPECT_EQ(got, v);

    amrex::MultiFab F;
    steer::read_pressure_gradient_field(name, c.geom, c.ba, c.dm, F);
    ASSERT_EQ(F.nComp(), 2);
    ASSERT_EQ(F.nGrow(), 1);
    const amrex::MultiFab h = on_host(F);
    amrex::Long wrong = 0, seen = 0, ghosts = 0;
    for (amrex::MFIter mfi(h); mfi.isValid(); ++mfi) {
        const auto a = h.const_array(mfi);
        const amrex::Box vb = mfi.validbox();
        amrex::LoopOnCpu(mfi.fabbox(), 2, [&] (int i, int j, int k, int n) {
            ++seen;
            if (!vb.contains(i, j, k)) { ++ghosts; }
            if (static_cast<double>(a(i, j, k, n)) != expected_cell(n, i, j, k, dom)) { ++wrong; }
        });
    }
    amrex::ParallelDescriptor::ReduceLongSum(wrong);
    amrex::ParallelDescriptor::ReduceLongSum(seen);
    amrex::ParallelDescriptor::ReduceLongSum(ghosts);
    EXPECT_EQ(wrong, 0);
    EXPECT_GT(ghosts, 0);
    EXPECT_GT(seen, 2 * dom.numPts());
}

TEST(PressureGradientField, TheForceAtAFaceIsTheMeanOfItsTwoCells)
{
    const PCase c = make_mesh();
    const amrex::Box dom = c.geom.Domain();
    amrex::MultiFab F;
    steer::fill_pressure_gradient_field(file_values(dom), c.geom, c.ba, c.dm, F);
    const double r0 = 0.25;
    amrex::MultiFab Ru(amrex::convert(c.ba, amrex::IntVect(1, 0, 0)), c.dm, 1, 0);
    amrex::MultiFab Rv(amrex::convert(c.ba, amrex::IntVect(0, 1, 0)), c.dm, 1, 0);
    Ru.setVal(static_cast<amrex::Real>(r0));
    Rv.setVal(static_cast<amrex::Real>(r0));

    // No field: nothing changes.
    steer::subtract_pressure_gradient_field(nullptr, Ru, Rv);
    EXPECT_EQ(static_cast<double>(Ru.min(0)), r0);
    EXPECT_EQ(static_cast<double>(Ru.max(0)), r0);
    EXPECT_EQ(static_cast<double>(Rv.min(0)), r0);
    EXPECT_EQ(static_cast<double>(Rv.max(0)), r0);

    steer::subtract_pressure_gradient_field(&F, Ru, Rv);
    // A few units in the last place of 0.25: a compiler may contract r - 0.5 (a + b) into a fused multiply-add.
    const double eps = std::is_same_v<amrex::Real, double> ? 2e-16 : 1e-7;
    double worst = 0;
    amrex::Long faces = 0;
    const amrex::MultiFab* R[2] = {&Ru, &Rv};
    for (int d = 0; d < 2; ++d) {
        const amrex::MultiFab h = on_host(*R[d]);
        for (amrex::MFIter mfi(h); mfi.isValid(); ++mfi) {
            const auto a = h.const_array(mfi);
            amrex::LoopOnCpu(mfi.validbox(), [&] (int i, int j, int k) {
                const double lo = expected_cell(d, i - (d == 0 ? 1 : 0), j - (d == 1 ? 1 : 0), k, dom);
                const double hi = expected_cell(d, i, j, k, dom);
                worst = std::max(worst, std::abs(static_cast<double>(a(i, j, k)) - (r0 - 0.5 * (lo + hi))));
                ++faces;
            });
        }
    }
    amrex::ParallelDescriptor::ReduceRealMax(worst);
    amrex::ParallelDescriptor::ReduceLongSum(faces);
    EXPECT_LE(worst, eps);
    EXPECT_GT(faces, 2 * dom.numPts());
    // The periodic seam in x: the face is the mean of the first and the last cell, 0.37e-3 * 23 / 2 above the first
    // cell's value at j = k = 0. The y face of the domain takes the cell beside it.
    EXPECT_NEAR(0.5 * (expected_cell(0, -1, 0, 0, dom) + expected_cell(0, 0, 0, 0, dom)), 1.0e-3 * (1 + 0.37 * 23 / 2.0), 1e-9);
    EXPECT_NEAR(0.5 * (expected_cell(1, 3, -1, 2, dom) + expected_cell(1, 3, 0, 2, dom)), -2.0e-3 + 0.63e-3 - 0.8e-3, 1e-9);
}

TEST(PressureGradientField, AFileThatDoesNotFitIsNamed)
{
    const PCase c = make_mesh();
    const amrex::Box dom = c.geom.Domain();
    const std::int32_t head[3] = {dom.length(0), dom.length(1), dom.length(2)};
    const std::vector<double> v = file_values(dom);
    std::vector<double> got;
    auto problem = [&] (const std::string& name) { return steer::read_pressure_gradient_file(name, dom, got); };

    EXPECT_EQ(problem("ut_pgf_no_such_file.bin"), "cannot be opened");
    EXPECT_TRUE(got.empty());

    // Another mesh: each count in turn, and x and y exchanged (the same number of values).
    for (int d = 0; d < 3; ++d) {
        std::int32_t other[3] = {head[0], head[1], head[2]};
        other[d] += 1;
        write_file("ut_pgf_shape.bin", other, v);
        EXPECT_NE(problem("ut_pgf_shape.bin").find("the mesh has 24 x 20 x 6"), std::string::npos) << d;
        EXPECT_TRUE(got.empty());
    }
    const std::int32_t swapped[3] = {head[1], head[0], head[2]};
    write_file("ut_pgf_shape.bin", swapped, v);
    EXPECT_NE(problem("ut_pgf_shape.bin").find("is for 20 x 24 x 6 cells"), std::string::npos);

    // A header cut short, one value missing, one value too many.
    write_file("ut_pgf_short.bin", head, {}, 2);
    EXPECT_NE(problem("ut_pgf_short.bin").find("shorter than its header"), std::string::npos);
    std::vector<double> few(v.begin(), v.end() - 1), many(v);
    many.push_back(0.0);
    write_file("ut_pgf_short.bin", head, few);
    EXPECT_NE(problem("ut_pgf_short.bin").find("too short"), std::string::npos);
    EXPECT_TRUE(got.empty());
    write_file("ut_pgf_long.bin", head, many);
    EXPECT_NE(problem("ut_pgf_long.bin").find("too long"), std::string::npos);
    EXPECT_TRUE(got.empty());

    // A value that is not finite, in F_x and in the last value of F_y.
    for (const double bad : {std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity(),
                             -std::numeric_limits<double>::infinity()}) {
        for (const std::size_t at : {std::size_t(7), v.size() - 1}) {
            std::vector<double> w(v);
            w[at] = bad;
            write_file("ut_pgf_nan.bin", head, w);
            EXPECT_EQ(problem("ut_pgf_nan.bin"), "holds a value that is not finite") << at;
            EXPECT_TRUE(got.empty());
        }
    }
    // The size: 1 m/s^2 of either sign is accepted, the next number above it is not.
    for (const double sign : {1.0, -1.0}) {
        std::vector<double> big(v);
        big[3] = sign;
        big[v.size() - 2] = -sign;
        write_file("ut_pgf_nan.bin", head, big);
        EXPECT_EQ(problem("ut_pgf_nan.bin"), "");
        for (const std::size_t at : {std::size_t(3), v.size() - 2}) {
            std::vector<double> w(v);
            w[at] = sign * std::nextafter(1.0, 2.0);
            write_file("ut_pgf_nan.bin", head, w);
            EXPECT_EQ(problem("ut_pgf_nan.bin"), "holds a value above 1 m/s^2 in size") << at;
            EXPECT_TRUE(got.empty());
        }
    }
}

bool mentions (const std::vector<std::string>& err, const std::string& what)
{
    for (const auto& e : err) {
        if (e.find(what) != std::string::npos) { return true; }
    }
    return false;
}

TEST(PressureGradientField, Refusals)
{
    using steer::PressureGradientFileFacts;
    PressureGradientFileFacts ok;
    ok.given = true;
    ok.file = "pg.bin";
    EXPECT_TRUE(steer::check_pressure_gradient_file(ok).empty());
    // Not given: nothing is checked, whatever the rest says.
    PressureGradientFileFacts off;
    off.hierarchy_levels = 3;
    off.nests = off.column_guess = off.column_inflow = off.immersed_ground = off.buildings = off.abl_drive = true;
    EXPECT_TRUE(steer::check_pressure_gradient_file(off).empty());

    struct Case
    {
        const char* message;
        void (*set)(PressureGradientFileFacts&);
    };
    const Case cases[] = {
        {"forcing.pressure_gradient_file must name a file", [] (PressureGradientFileFacts& f) { f.file.clear(); }},
        {"forcing.pressure_gradient_file needs mesh.hierarchy_levels = 1", [] (PressureGradientFileFacts& f) { f.hierarchy_levels = 2; }},
        {"forcing.pressure_gradient_file is not supported with nest.names", [] (PressureGradientFileFacts& f) { f.nests = true; }},
        {"forcing.pressure_gradient_file is not supported with init.first_guess = column",
         [] (PressureGradientFileFacts& f) { f.column_guess = true; }},
        {"forcing.pressure_gradient_file is not supported with bc.inflow_profile = column",
         [] (PressureGradientFileFacts& f) { f.column_inflow = true; }},
        {"forcing.pressure_gradient_file is not supported with an immersed ground yet",
         [] (PressureGradientFileFacts& f) { f.immersed_ground = true; }},
        {"forcing.pressure_gradient_file is not supported with buildings.type yet",
         [] (PressureGradientFileFacts& f) { f.buildings = true; }},
        {"forcing.pressure_gradient_file is not supported with abl.drive",
         [] (PressureGradientFileFacts& f) { f.abl_drive = true; }},
    };
    for (const auto& cs : cases) {
        PressureGradientFileFacts f = ok;
        cs.set(f);
        const auto err = steer::check_pressure_gradient_file(f);
        EXPECT_EQ(err.size(), 1U) << cs.message;
        EXPECT_TRUE(mentions(err, cs.message)) << cs.message;
    }
}

} // namespace
