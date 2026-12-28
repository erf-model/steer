// The PV panel geometry (PvArray.H, PvArray_K.H):
//   - a flat and a tilted panel in one column: face fractions equal the exact cut areas (from the panel's line
//     eta(x), not from the clipping), one blocked z-face; an oblique panel over many cells: the fractions' sums
//     are the area times |n_d| and the cells hold the area; every grid line that crosses the panel inside it has
//     exactly one blocked face, and lines that miss it none; a panel exactly through centroids or on node levels
//     blocks one face per column and counts once; two panels in one cell keep the larger one's normal;
//   - a row on a slope keeps its clearance: each column's blocked z-face lies where the panel's height above the
//     local ground falls between the two centroids, and the fractions' sums hold there;
//   - the same fields, bit for bit, on one box and on 4 x 4 cell boxes, with a table across a periodic seam (run
//     on 1, 2 and 4 ranks by CTest); ties next to a periodic seam block one link;
//   - the area below the first centroids is reported; the table count is capped;
//   - pv.type = none reads no key, and pv is a namespace of the unknown-key check; the inputs' range checks and
//     the pv.file parser name the input.
#include "Inputs.H"
#include "PoissonTestHelpers.H"
#include "PvArray.H"

#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Utility.H>

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <functional>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace {

using steer::ptest::PCase;

constexpr double kPi = 3.14159265358979323846;
constexpr bool kDouble = std::is_same_v<amrex::Real, double>;
constexpr double rtol = kDouble ? 1e-11 : 2e-5;

// nx x ny x nz cells of 1 m x 1 m x 0.1 m, boxes of mgs cells, over the ground h.
PCase make_case (int nx, int ny, int nz, int mgs, bool periodic_x, const std::function<double(double, double)>& h,
                 double dz = 0.1)
{
    PCase c;
    c.in.mesh.n_cell = amrex::IntVect(nx, ny, nz);
    c.in.mesh.prob_hi = {amrex::Real(nx), amrex::Real(ny), amrex::Real(dz * nz)};
    c.in.mesh.is_periodic = {periodic_x ? 1 : 0, 0, 0};
    c.in.mesh.max_grid_size = {mgs, mgs};
    c.in.terrain.smoothing = 0;
    c.make(h);
    return c;
}

double flat (double, double) { return 0.0; }

steer::PvArray build (const PCase& c, const std::vector<steer::PvTable>& t)
{
    steer::PvArray pv;
    pv.build_from_tables(t, "test", c.geom, c.z, c.ba, c.dm);
    return pv;
}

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

// The node heights above the column's ground node, and a cell's centroid height (the mean of 8 nodes).
struct Eta
{
    Gathered z;
    [[nodiscard]] double node (int i, int j, int k) const { return z(i, j, k) - z(i, j, 0); }
    [[nodiscard]] double centroid (int i, int j, int k) const
    {
        double s = 0;
        for (int c = 0; c < 8; ++c) { s += node(i + (c & 1), j + ((c >> 1) & 1), k + ((c >> 2) & 1)); }
        return s / 8;
    }
};

double overlap (double a, double b, double c, double d) { return std::max(0.0, std::min(b, d) - std::max(a, c)); }

std::string abort_message (const std::function<void()>& f)
{
    try {
        f();
    } catch (const std::runtime_error& e) {
        return e.what();
    }
    return "";
}

// A table facing east (+x), its chord in the x-z plane: eta(x) = ec - (x - xc) tan(tilt), y in yc +- len/2.
steer::PvTable east_table (double xc, double yc, double tilt, double len, double chord, double clearance)
{
    return steer::PvTable{xc, yc, 90, tilt, len, chord, clearance};
}

} // namespace

TEST (PvArray, PanelFramesAreOrthonormalWithTheNormalUp)
{
    for (const double az : {0.0, 33.0, 90.0, 200.0, 359.0}) {
        for (const double tilt : {-60.0, 0.0, 25.0, 80.0}) {
            const steer::PvPanel s = steer::make_pv_panel(steer::PvTable{1, 2, az, tilt, 4, 2, 0.5});
            const double f[2] = {std::sin(az * kPi / 180), std::cos(az * kPi / 180)};
            EXPECT_NEAR(s.n[0], std::sin(tilt * kPi / 180) * f[0], 1e-15);
            EXPECT_NEAR(s.n[1], std::sin(tilt * kPi / 180) * f[1], 1e-15);
            EXPECT_NEAR(s.n[2], std::cos(tilt * kPi / 180), 1e-15);
            EXPECT_NEAR(steer::pv_dot3(s.a, s.t), 0, 1e-15);
            EXPECT_NEAR(s.a[2], 0, 1e-15);
            // The low edge at the clearance.
            EXPECT_NEAR(s.c[2] - s.hw * std::abs(s.t[2]), 0.5, 1e-14);
            EXPECT_NEAR(s.lo[2], 0.5, 1e-14);
        }
    }
}

// A horizontal panel inside one column.
TEST (PvArray, FlatPanelInOneColumn)
{
    const PCase c = make_case(8, 8, 20, 8, false, flat);
    // 0.5 m along y, 0.4 m along x, at eta 0.53: z-face k = 5 (dual volume [0.45, 0.55)).
    const steer::PvArray pv = build(c, {east_table(3.5, 3.5, 0, 0.5, 0.4, 0.53)});
    const Gathered fz = gather(pv.face_fraction(2), c.geom), bz = gather(pv.blocked(2), c.geom);
    const Gathered fx = gather(pv.face_fraction(0), c.geom), bx = gather(pv.blocked(0), c.geom);
    for (int i = 0; i < 8; ++i) {
        for (int j = 0; j < 8; ++j) {
            for (int k = 0; k <= 20; ++k) {
                const bool here = i == 3 && j == 3 && k == 5;
                EXPECT_NEAR(fz(i, j, k), here ? 0.2 : 0.0, rtol) << i << " " << j << " " << k;
                EXPECT_EQ(bz(i, j, k), here ? 1.0 : 0.0) << i << " " << j << " " << k;
            }
        }
    }
    for (int i = 0; i <= 8; ++i) {
        for (int j = 0; j < 8; ++j) {
            for (int k = 0; k < 20; ++k) {
                EXPECT_EQ(fx(i, j, k), 0.0);
                EXPECT_EQ(bx(i, j, k), 0.0);
            }
        }
    }
    const Gathered cell = gather(pv.cells(), c.geom);
    EXPECT_NEAR(cell(3, 3, 5, steer::kPvArea), 0.2, rtol);
    EXPECT_EQ(cell(3, 3, 5, steer::kPvCount), 1.0);
    EXPECT_NEAR(cell(3, 3, 5, steer::kPvNz), 1.0, rtol);
    // The centroid at 0.55, the panel at 0.53.
    EXPECT_NEAR(cell(3, 3, 5, steer::kPvOffset), 0.02, kDouble ? 1e-12 : 1e-5);
}

// A tilted panel inside one column, against the cut areas of its line eta(x).
TEST (PvArray, TiltedPanelInOneColumnIsTheExactCut)
{
    const PCase c = make_case(8, 8, 20, 8, false, flat);
    const double tilt = 30, len = 0.5, chord = 0.6, clear = 0.42, xc = 3.5;
    const double tn = std::tan(tilt * kPi / 180), run = chord * std::cos(tilt * kPi / 180);
    const double ec = clear + 0.5 * chord * std::sin(tilt * kPi / 180);
    const steer::PvArray pv = build(c, {east_table(xc, 3.5, tilt, len, chord, clear)});
    const Gathered fz = gather(pv.face_fraction(2), c.geom), fx = gather(pv.face_fraction(0), c.geom);
    const Gathered bz = gather(pv.blocked(2), c.geom), cell = gather(pv.cells(), c.geom);
    const double x0 = xc - run / 2, x1 = xc + run / 2;
    // eta(x) = ec - (x - xc) tn on [x0, x1]: its x where eta is in [e0, e1).
    auto xlen = [&] (double e0, double e1) {
        const double xa = xc - (e1 - ec) / tn, xb = xc - (e0 - ec) / tn;
        return overlap(xa, xb, x0, x1);
    };
    double zsum = 0;
    for (int k = 0; k <= 20; ++k) {
        const double e0 = k == 0 ? 0.0 : 0.1 * k - 0.05, e1 = k == 20 ? 2.0 : 0.1 * k + 0.05;
        EXPECT_NEAR(fz(3, 3, k), len * xlen(e0, e1), rtol) << k;
        zsum += fz(3, 3, k);
    }
    EXPECT_NEAR(zsum, len * run, rtol);
    // x-faces 3 (dual x in [2.5, 3.5)) and 4 ([3.5, 4.5)): the panel's eta over that x, cut by the layer, times len.
    for (int i = 3; i <= 4; ++i) {
        const double xa = std::max(x0, i - 0.5), xb = std::min(x1, i + 0.5);
        const double emin = ec - (xb - xc) * tn, emax = ec - (xa - xc) * tn;
        for (int k = 0; k < 20; ++k) {
            EXPECT_NEAR(fx(i, 3, k), len * overlap(emin, emax, 0.1 * k, 0.1 * k + 0.1) / 0.1, rtol) << i << " " << k;
        }
    }
    // The column's z-link that crosses eta(3.5) = ec = 0.57: from 0.55 to 0.65, face 6.
    for (int k = 0; k <= 20; ++k) { EXPECT_EQ(bz(3, 3, k), k == 6 ? 1.0 : 0.0) << k; }
    // Cells: the panel's length in each layer, times len, over the cosine.
    for (int k = 0; k < 20; ++k) {
        EXPECT_NEAR(cell(3, 3, k, steer::kPvArea), len * xlen(0.1 * k, 0.1 * k + 0.1) / std::cos(tilt * kPi / 180), rtol) << k;
    }
}

// An oblique panel over many cells: sums, and one blocked face on every line that crosses it.
TEST (PvArray, ObliquePanelSumsAndLines)
{
    const PCase c = make_case(16, 16, 30, 4, false, flat);
    const steer::PvTable tb{8.2, 7.9, 33, 22, 7.5, 2.3, 0.37};
    const steer::PvPanel s = steer::make_pv_panel(tb);
    const steer::PvArray pv = build(c, {tb});
    const double area = tb.length * tb.chord;
    EXPECT_NEAR(pv.table_area(), area, 1e-12);
    const double fa[3] = {0.1, 0.1, 1.0};   // the face areas: dy dz, dx dz, dx dy
    std::array<Gathered, 3> f, b;
    for (int d = 0; d < 3; ++d) {
        f[static_cast<std::size_t>(d)] = gather(pv.face_fraction(d), c.geom);
        b[static_cast<std::size_t>(d)] = gather(pv.blocked(d), c.geom);
        double sum = 0;
        for (double v : f[static_cast<std::size_t>(d)].v) { sum += v; }
        EXPECT_NEAR(sum * fa[d], area * std::abs(s.n[d]), rtol * area) << d;
    }
    const Gathered cell = gather(pv.cells(), c.geom);
    double csum = 0;
    for (int i = 0; i < 16; ++i) { for (int j = 0; j < 16; ++j) { for (int k = 0; k < 30; ++k) { csum += cell(i, j, k, steer::kPvArea); } } }
    EXPECT_NEAR(csum, area, rtol * area);

    // A grid line through centroids along d at the other two coordinates: where it meets the plane, and whether
    // that point is inside the panel (margin m from its edges either way), from the panel's frame.
    auto crossing = [&] (int d, const double* p, double m) {
        // p with its d coordinate free: the plane n.(x - c) = 0.
        double r[3] = {p[0] - s.c[0], p[1] - s.c[1], p[2] - s.c[2]};
        r[d] = 0;
        const double rest = steer::pv_dot3(r, s.n);
        r[d] = -rest / s.n[d];
        const double ua = std::abs(steer::pv_dot3(r, s.a)) - s.hl, ut = std::abs(steer::pv_dot3(r, s.t)) - s.hw;
        if (ua < -m && ut < -m) { return 1; }
        if (ua > m || ut > m) { return 0; }
        return -1;   // too near an edge to say
    };
    int lines[3] = {0, 0, 0};
    for (int d = 0; d < 3; ++d) {
        const auto& bd = b[static_cast<std::size_t>(d)];
        const int na = d == 0 ? 16 : 16, nb = d == 2 ? 16 : 30;
        for (int u = 0; u < na; ++u) {
            for (int w = 0; w < nb; ++w) {
                // The line's fixed coordinates: (y, z) for d = 0, (x, z) for d = 1, (x, y) for d = 2.
                double p[3] = {0, 0, 0};
                if (d == 0) { p[1] = u + 0.5; p[2] = 0.1 * w + 0.05; }
                if (d == 1) { p[0] = u + 0.5; p[2] = 0.1 * w + 0.05; }
                if (d == 2) { p[0] = u + 0.5; p[1] = w + 0.5; }
                const int want = crossing(d, p, 1e-6);
                if (want < 0) { continue; }
                // The line must cross the plane between the first and last centroids.
                int count = 0;
                const int n = d == 2 ? 30 : 16;
                for (int e = 1; e < n; ++e) {
                    const int i = d == 0 ? e : u, j = d == 1 ? e : (d == 0 ? u : w), k = d == 2 ? e : w;
                    count += bd(i, j, k) > 0 ? 1 : 0;
                }
                EXPECT_EQ(count, want) << "d " << d << " line " << u << " " << w;
                lines[d] += want;
            }
        }
    }
    // The test sees the panel along every direction.
    for (int d = 0; d < 3; ++d) { EXPECT_GT(lines[d], 3) << d; }
}

// Ties. On 0.125 m layers every height below is exact. A horizontal panel through a row of centroids
// (eta 0.5625, layer 4's) blocks exactly one z-face per column, and lies on the boundary of two z-faces' dual
// volumes, where its area counts once; one at a node level (eta 0.75) lies on the boundary of two cells, where its
// area counts once too.
TEST (PvArray, PanelsOnCentroidsAndNodesCountOnce)
{
    const PCase c = make_case(8, 8, 16, 4, false, flat, 0.125);
    for (const double e : {0.5625, 0.75}) {
        const steer::PvArray pv = build(c, {east_table(4, 4, 0, 4, 4, e)});
        const Gathered bz = gather(pv.blocked(2), c.geom), fz = gather(pv.face_fraction(2), c.geom);
        const Gathered cell = gather(pv.cells(), c.geom);
        double fsum = 0, csum = 0;
        for (double v : fz.v) { fsum += v; }
        for (int i = 0; i < 8; ++i) {
            for (int j = 0; j < 8; ++j) {
                int n = 0;
                for (int k = 0; k <= 16; ++k) { n += bz(i, j, k) > 0 ? 1 : 0; }
                const bool under = i >= 2 && i < 6 && j >= 2 && j < 6;
                EXPECT_EQ(n, under ? 1 : 0) << "eta " << e << " column " << i << " " << j;
                for (int k = 0; k < 16; ++k) { csum += cell(i, j, k, steer::kPvArea); }
            }
        }
        EXPECT_NEAR(fsum, 16, rtol) << e;
        EXPECT_NEAR(csum, 16, rtol) << e;
    }
}

// Two panels in one cell: the areas add, the count is 2, the normal is the larger panel's.
TEST (PvArray, TwoPanelsInOneCellKeepTheLargerOnesNormal)
{
    const PCase c = make_case(8, 8, 20, 8, false, flat);
    // Both inside cell (3, 3, 5) = [3, 4] x [3, 4] x [0.5, 0.6): a horizontal 0.4 x 0.4 panel at 0.52 (area 0.16)
    // and a 0.5 x 0.2 panel tilted 10 degrees about its centre at 0.57 (area 0.1), one table each. The larger
    // panel is listed second, so the normal is not merely the last one's or the first one's by luck.
    const steer::PvTable small{3.5, 3.5, 90, 10, 0.5, 0.2, 0.57 - 0.1 * std::sin(10 * kPi / 180)};
    const steer::PvTable large = east_table(3.5, 3.5, 0, 0.4, 0.4, 0.52);
    for (const auto& order : {std::vector<steer::PvTable>{small, large}, std::vector<steer::PvTable>{large, small}}) {
        const steer::PvArray pv = build(c, order);
        const Gathered cell = gather(pv.cells(), c.geom);
        EXPECT_NEAR(cell(3, 3, 5, steer::kPvArea), 0.26, rtol);
        EXPECT_EQ(cell(3, 3, 5, steer::kPvCount), 2.0);
        EXPECT_NEAR(cell(3, 3, 5, steer::kPvNx), 0.0, rtol);
        EXPECT_NEAR(cell(3, 3, 5, steer::kPvNz), 1.0, rtol);
        EXPECT_NEAR(cell(3, 3, 5, steer::kPvOffset), 0.03, kDouble ? 1e-12 : 1e-5);
    }
}

// On a slope (ground 0.15 x) the panel is at its height above the local ground.
TEST (PvArray, RowOnSlopeKeepsItsClearance)
{
    auto slope = [] (double x, double) { return 0.15 * x; };
    const PCase c = make_case(16, 8, 60, 8, false, slope);
    // Facing south, chord along y: eta(y) = ec + (y - yc) tan(tilt).
    const double tilt = 25, chord = 2, clear = 0.73, yc = 4, tn = std::tan(tilt * kPi / 180);
    const double ec = clear + 0.5 * chord * std::sin(tilt * kPi / 180), half = 0.5 * chord * std::cos(tilt * kPi / 180);
    const steer::PvArray pv = build(c, {steer::PvTable{8, yc, 180, tilt, 10, chord, clear}});
    const Gathered bz = gather(pv.blocked(2), c.geom);
    const Eta eta{gather(c.z, c.geom)};
    int checked = 0;
    for (int i = 4; i < 12; ++i) {           // inside x in [3, 13]
        for (int j = 0; j < 8; ++j) {
            const double y = j + 0.5;
            if (std::abs(y - yc) > half - 1e-6) { continue; }
            const double e = ec + (y - yc) * tn;
            for (int k = 1; k < 60; ++k) {
                const double lo = eta.centroid(i, j, k - 1), hi = eta.centroid(i, j, k);
                const bool want = lo < e && e <= hi;
                EXPECT_EQ(bz(i, j, k), want ? 1.0 : 0.0) << i << " " << j << " " << k << " eta " << e;
                checked += want ? 1 : 0;
            }
        }
    }
    EXPECT_EQ(checked, 8 * 2);
    // The dual volumes tile (x, y, eta) on the terrain-following mesh too: each direction's sum is the area times |n_d|.
    const steer::PvPanel s = steer::make_pv_panel(steer::PvTable{8, yc, 180, tilt, 10, chord, clear});
    for (int d = 0; d < 3; ++d) {
        const Gathered f = gather(pv.face_fraction(d), c.geom);
        double sum = 0;
        const amrex::Box b = f.box;
        for (int i = b.smallEnd(0); i <= b.bigEnd(0); ++i) {
            for (int j = b.smallEnd(1); j <= b.bigEnd(1); ++j) {
                for (int k = b.smallEnd(2); k <= b.bigEnd(2); ++k) {
                    // The face's area in (x, y, eta): its extent across, times its eta extent (x, y faces: the mean of
                    // its two edges' node heights, as the code takes them).
                    double a = 1.0;
                    if (d == 0) { a = 0.5 * (eta.node(i, j, k + 1) + eta.node(i, j + 1, k + 1)) - 0.5 * (eta.node(i, j, k) + eta.node(i, j + 1, k)); }
                    if (d == 1) { a = 0.5 * (eta.node(i, j, k + 1) + eta.node(i + 1, j, k + 1)) - 0.5 * (eta.node(i, j, k) + eta.node(i + 1, j, k)); }
                    sum += f(i, j, k) * a;
                }
            }
        }
        EXPECT_NEAR(sum, 10 * chord * std::abs(s.n[d]), rtol * 20) << d;
    }
    // The layers are not uniform in eta: the ground varies, so the mesh compresses them.
    EXPECT_GT(std::abs(eta.node(15, 0, 30) - eta.node(0, 0, 30)), 0.1);
}

// One box against 4 x 4 cell boxes, a table across the periodic seam in x.
TEST (PvArray, SameFieldsOnEveryLayoutAcrossAPeriodicSeam)
{
    const std::vector<steer::PvTable> t = {steer::PvTable{0.3, 6.1, 250, 28, 6, 1.9, 0.44},
                                           steer::PvTable{9.7, 9.2, 140, -15, 3.3, 1.2, 0.81}};
    const PCase one = make_case(16, 16, 30, 16, true, flat);
    const PCase many = make_case(16, 16, 30, 4, true, flat);
    const steer::PvArray a = build(one, t), b = build(many, t);
    for (int d = 0; d < 3; ++d) {
        EXPECT_EQ(gather(a.face_fraction(d), one.geom).v, gather(b.face_fraction(d), many.geom).v) << d;
        EXPECT_EQ(gather(a.blocked(d), one.geom).v, gather(b.blocked(d), many.geom).v) << d;
    }
    EXPECT_EQ(gather(a.cells(), one.geom).v, gather(b.cells(), many.geom).v);
    // The seam table counted once: the x-faces' sum (face 0 and face 16 are one face, count it once).
    const Gathered fx = gather(b.face_fraction(0), many.geom), fz = gather(b.face_fraction(2), many.geom);
    double sx = 0, sz = 0;
    for (int i = 0; i < 16; ++i) { for (int j = 0; j < 16; ++j) { for (int k = 0; k < 30; ++k) { sx += fx(i, j, k); } } }
    for (double v : fz.v) { sz += v; }
    double ax = 0, az = 0;
    for (const auto& tb : t) {
        const steer::PvPanel s = steer::make_pv_panel(tb);
        ax += tb.length * tb.chord * std::abs(s.n[0]);
        az += tb.length * tb.chord * std::abs(s.n[2]);
    }
    EXPECT_NEAR(sx * 0.1, ax, rtol * 20);
    EXPECT_NEAR(sz, az, rtol * 20);
    const Gathered bx = gather(b.blocked(0), many.geom);
    for (int j = 0; j < 16; ++j) { for (int k = 0; k < 30; ++k) { EXPECT_EQ(bx(0, j, k), bx(16, j, k)); } }
}

// Tilted panels through centroids next to a periodic seam (n_x != 0, so the image's shifted coordinates round
// differently from the table's own). Along each x line of centroids the panel's plane is crossed once, so a line
// that crosses it inside the panel has exactly one blocked x-face, and one that crosses it outside has none.
TEST (PvArray, TiesOnAPeriodicSeamBlockOneLink)
{
    // The domain starts at x = 0.37 m and its cells are 1.1 m wide, so x + L rounds.
    PCase c;
    c.in.mesh.n_cell = amrex::IntVect(16, 8, 40);
    c.in.mesh.prob_lo = {amrex::Real(0.37), 0, 0};
    c.in.mesh.prob_hi = {amrex::Real(0.37 + 17.6), 8, 5};
    c.in.mesh.is_periodic = {1, 0, 0};
    c.in.mesh.max_grid_size = {4, 4};
    c.in.terrain.smoothing = 0;
    c.make(flat);
    const double x0 = c.geom.ProbLo(0), dx = c.geom.CellSize(0);
    int lines = 0;
    for (const double ic : {15.0, 0.0, 15.5, 14.5, 1.0, 14.0}) {
        const double xc = x0 + (ic + 0.5) * dx;
        for (const double tilt : {45.0, -45.0, 26.565051177077990, 63.43494882292201}) {
            for (const double ec : {1.5625, 1.6875, 1.8125}) {
                // The centre on a centroid: clearance + (chord / 2) |sin(tilt)| = ec, as near as rounding allows.
                const steer::PvTable tb = east_table(xc, 4, tilt, 4, 1.3, ec - 0.65 * std::abs(std::sin(tilt * kPi / 180)));
                const steer::PvPanel s = steer::make_pv_panel(tb);
                const steer::PvArray pv = build(c, {tb});
                const Gathered bx = gather(pv.blocked(0), c.geom);
                for (int j = 0; j < 8; ++j) {
                    for (int k = 0; k < 40; ++k) {
                        const double y = j + 0.5, eta = (k + 0.5) * 0.125;
                        // The plane eta - ec = -(x - xc) tan(tilt) meets the line at x - xc = -(eta - ec) / tan(tilt).
                        const double ux = -(eta - s.c[2]) * s.n[2] / s.n[0];
                        const double r[3] = {ux, y - 4, eta - s.c[2]};
                        const double ua = std::abs(r[0] * s.a[0] + r[1] * s.a[1]);
                        const double ut = std::abs(r[0] * s.t[0] + r[1] * s.t[1] + r[2] * s.t[2]);
                        const double ea = ua - s.hl, et = ut - s.hw;
                        if (std::abs(ea) < 1e-9 || std::abs(et) < 1e-9) { continue; }
                        int cuts = 0;
                        for (int i = 0; i < 16; ++i) { cuts += bx(i, j, k) > 0.5 ? 1 : 0; }
                        EXPECT_EQ(cuts, (ea < 0 && et < 0) ? 1 : 0) << ic << " " << tilt << " " << ec << " " << j << " " << k;
                        lines += (ea < 0 && et < 0) ? 1 : 0;
                    }
                }
            }
        }
    }
    EXPECT_GT(lines, 1000);
}

// A panel partly below the first centroids (0.05 m on 0.1 m layers): that part blocks no face, and its area is
// reported. A 30-degree panel from 0.02 m: the part below 0.05 m is 0.03 / sin 30 = 0.06 m of chord, times 2 m.
TEST (PvArray, AreaBelowTheFirstCentroidsIsReported)
{
    const PCase c = make_case(16, 16, 30, 4, false, flat);
    const steer::PvArray low = build(c, {east_table(8, 8, 30, 2, 1, 0.02)});
    EXPECT_NEAR(low.area_below_first_centroid(), 2 * 0.03 / 0.5, kDouble ? 1e-12 : 1e-5);
    const steer::PvArray high = build(c, {east_table(8, 8, 30, 2, 1, 0.06)});
    EXPECT_EQ(high.area_below_first_centroid(), 0.0);
}

TEST (PvArray, RefusesTablesNearFacesAndInTheTopLayer)
{
    const PCase c = make_case(16, 16, 30, 8, false, flat);
    EXPECT_NE(abort_message([&] { build(c, {steer::PvTable{1.2, 8, 180, 20, 1, 1, 0.5}}); }).find("within one cell of the domain's low x face"),
              std::string::npos);
    EXPECT_NE(abort_message([&] { build(c, {steer::PvTable{8, 14.6, 180, 20, 2, 1, 0.5}}); }).find("high y face"), std::string::npos);
    EXPECT_NE(abort_message([&] { build(c, {steer::PvTable{8, 8, 180, 60, 2, 2, 1.3}}); }).find("top layer"), std::string::npos);
    EXPECT_NE(abort_message([&] { build(c, {steer::PvTable{8, 8, 90, 0, 2, 2, 1.0}, steer::PvTable{8, 8, 90, 0, 2, 2, 1.02}}); })
                  .find("overlap"), std::string::npos);
}

namespace {

steer::PvOptions rows_options ()
{
    steer::PvOptions o;
    o.type = steer::PvType::panels;
    o.type_name = "panels";
    o.rows = 3;
    o.pitch = 6;
    o.chord = 2;
    o.table_length = 10;
    o.tilt = 25;
    o.clearance = 0.5;
    o.center = {20, 12};
    o.given = {"type", "rows", "pitch", "chord", "table_length", "tilt", "clearance", "center"};
    return o;
}

bool has_error (const std::vector<std::string>& e, const std::string& s)
{
    return std::any_of(e.begin(), e.end(), [&] (const std::string& m) { return m.find(s) != std::string::npos; });
}

} // namespace

TEST (PvArray, OptionsRangeChecks)
{
    EXPECT_TRUE(steer::check_pv_options(rows_options()).empty());
    {
        steer::PvOptions o;
        o.type_name = "slab";
        EXPECT_TRUE(has_error(steer::check_pv_options(o), "pv.type must be none, panels or porous (got slab)"));
    }
    {
        steer::PvOptions o;
        o.given = {"chord"};
        EXPECT_TRUE(has_error(steer::check_pv_options(o), "pv.chord has no effect with pv.type = none"));
    }
    auto err = [] (const std::function<void(steer::PvOptions&)>& f) {
        steer::PvOptions o = rows_options();
        f(o);
        return steer::check_pv_options(o);
    };
    EXPECT_TRUE(has_error(err([] (auto& o) { o.tilt = 90; }), "pv.tilt must be in (-90, 90)"));
    EXPECT_TRUE(has_error(err([] (auto& o) { o.tilt = -90; }), "pv.tilt must be in (-90, 90)"));
    EXPECT_TRUE(has_error(err([] (auto& o) { o.clearance = 0; }), "pv.clearance must be finite and > 0"));
    EXPECT_TRUE(has_error(err([] (auto& o) { o.given.erase(std::find(o.given.begin(), o.given.end(), "clearance")); }),
                          "pv.clearance is required"));
    EXPECT_TRUE(has_error(err([] (auto& o) { o.chord = -1; }), "pv.chord must be finite and > 0"));
    EXPECT_TRUE(has_error(err([] (auto& o) { o.table_length = 0; }), "pv.table_length must be finite and > 0"));
    EXPECT_TRUE(has_error(err([] (auto& o) { o.rows = 2.5; }), "pv.rows must be an integer"));
    // The horizontal run is 2 cos 25 = 1.81 m.
    EXPECT_TRUE(has_error(err([] (auto& o) { o.pitch = 1.8; }), "pv.pitch must be finite and larger"));
    EXPECT_TRUE(err([] (auto& o) { o.pitch = 1.82; }).empty());
    EXPECT_TRUE(has_error(err([] (auto& o) { o.rows = 1; }), "pv.pitch has no effect with pv.rows = 1"));
    // pv.table_wind_file: the slab's extent, also of one row; its own file.
    {
        auto wind = [] (steer::PvOptions& o) { o.given.emplace_back("table_wind_file"); o.table_wind_file = "wind.csv"; };
        EXPECT_TRUE(err(wind).empty());
        EXPECT_TRUE(err([&] (auto& o) { wind(o); o.rows = 1; }).empty());
        EXPECT_TRUE(has_error(err([&] (auto& o) { wind(o); o.rows = 1; o.pitch = 1.8; }), "pv.pitch must be finite and larger"));
        EXPECT_TRUE(has_error(err([&] (auto& o) { wind(o); o.rows = 1; o.given.erase(std::find(o.given.begin(), o.given.end(), "pitch")); }),
                              "pv.pitch is required with pv.table_wind_file"));
        EXPECT_TRUE(has_error(err([&] (auto& o) { wind(o); o.table_wind_file.clear(); }), "pv.table_wind_file must not be empty"));
        EXPECT_TRUE(has_error(err([&] (auto& o) { wind(o); o.given.emplace_back("force_file"); o.force_file = "wind.csv"; }),
                              "pv.table_wind_file and pv.force_file must be two files"));
        EXPECT_TRUE(err([&] (auto& o) { wind(o); o.given.emplace_back("force_file"); o.force_file = "loads.csv"; }).empty());
        EXPECT_TRUE(has_error(err([&] (auto& o) { wind(o); o.given.emplace_back("porous_table"); o.porous_table = "wind.csv"; }),
                              "pv.table_wind_file would overwrite pv.porous_table"));
    }
    // Without pv.rows only that is reported, not pv.pitch as well.
    {
        const auto e = err([] (auto& o) { o.given.erase(std::find(o.given.begin(), o.given.end(), "rows")); o.rows = 1; });
        EXPECT_TRUE(has_error(e, "pv.rows is required"));
        EXPECT_FALSE(has_error(e, "pv.pitch"));
    }
    EXPECT_TRUE(has_error(err([] (auto& o) { o.rows = 400; o.tables = 300; o.given.emplace_back("tables"); }),
                          "pv.rows * pv.tables must be at most 100000 tables"));
    EXPECT_TRUE(err([] (auto& o) { o.rows = 400; o.tables = 250; o.given.emplace_back("tables"); }).empty());
    EXPECT_TRUE(has_error(err([] (auto& o) { o.given.emplace_back("table_gap"); }), "pv.table_gap has no effect with pv.tables = 1"));
    EXPECT_TRUE(has_error(err([] (auto& o) { o.tables = 2; o.given.emplace_back("tables"); o.table_gap = -1; o.given.emplace_back("table_gap"); }),
                          "pv.table_gap must be finite and >= 0"));
    EXPECT_TRUE(has_error(err([] (auto& o) { o.tables = 0; o.given.emplace_back("tables"); }), "pv.tables must be an integer"));
    EXPECT_TRUE(has_error(err([] (auto& o) { o.azimuth = 360; o.given.emplace_back("azimuth"); }), "pv.azimuth must be in [0, 360)"));
    EXPECT_TRUE(has_error(err([] (auto& o) { o.given.emplace_back("tracker_angle"); }), "pv.tracker_angle has no effect with pv.mount = fixed"));
    EXPECT_TRUE(has_error(err([] (auto& o) { o.given.emplace_back("file"); }), "pv.file has no effect with pv.layout = rows"));
    EXPECT_TRUE(has_error(err([] (auto& o) { o.mount = "pole"; }), "pv.mount must be fixed or tracker"));
    EXPECT_TRUE(has_error(err([] (auto& o) { o.layout = "grid"; }), "pv.layout must be rows or file"));
    // The panels' roughness and the load file.
    EXPECT_TRUE(err([] (auto& o) { o.z0 = 0.1; o.given.emplace_back("z0"); }).empty());
    for (const double z0 : {0.0, -1e-3, 0.1001, std::nan("")}) {
        EXPECT_TRUE(has_error(err([&] (auto& o) { o.z0 = z0; o.given.emplace_back("z0"); }), "pv.z0 must be finite, > 0 and <= 0.1 m"))
            << z0;
    }
    EXPECT_TRUE(err([] (auto& o) { o.force_file = "loads.csv"; o.given.emplace_back("force_file"); }).empty());
    EXPECT_TRUE(has_error(err([] (auto& o) { o.given.emplace_back("force_file"); }), "pv.force_file must not be empty"));
    // The panels' heat (PvHeat.H).
    auto mode = [] (steer::PvOptions& o, const std::string& m) { o.theta_mode_name = m; o.given.emplace_back("theta_mode"); };
    EXPECT_TRUE(err([&] (auto& o) { mode(o, "ambient"); }).empty());
    EXPECT_TRUE(has_error(err([&] (auto& o) { mode(o, "radiative"); }), "pv.theta_mode must be none, ambient, fixed or energy_balance"));
    EXPECT_TRUE(has_error(err([&] (auto& o) { mode(o, "fixed"); }), "pv.theta_panel is required with pv.theta_mode = fixed"));
    EXPECT_TRUE(err([&] (auto& o) { mode(o, "fixed"); o.theta_panel = 320; o.given.emplace_back("theta_panel"); }).empty());
    for (const double t : {0.0, -5.0, std::nan(""), HUGE_VAL}) {
        EXPECT_TRUE(has_error(err([&] (auto& o) { mode(o, "fixed"); o.theta_panel = t; o.given.emplace_back("theta_panel"); }),
                              "pv.theta_panel must be finite and > 0 K")) << t;
    }
    EXPECT_TRUE(has_error(err([&] (auto& o) { mode(o, "ambient"); o.given.emplace_back("theta_panel"); }),
                          "pv.theta_panel has no effect unless pv.theta_mode = fixed"));
    auto balance = [&] (steer::PvOptions& o) {
        mode(o, "energy_balance");
        o.poa_irradiance = 800;
        o.absorptance = 0.9;
        o.efficiency = 0.2;
        o.emissivity = 0.85;
        for (const char* k : {"poa_irradiance", "absorptance", "efficiency", "emissivity"}) { o.given.emplace_back(k); }
    };
    EXPECT_TRUE(err(balance).empty());
    EXPECT_TRUE(err([&] (auto& o) { balance(o); o.poa_irradiance = 0; o.absorptance = 1; o.efficiency = 0; o.emissivity = 0; }).empty());
    EXPECT_TRUE(err([&] (auto& o) { balance(o); o.poa_irradiance = 2000; o.emissivity = 1; }).empty());
    for (const char* k : {"poa_irradiance", "absorptance", "efficiency", "emissivity"}) {
        EXPECT_TRUE(has_error(err([&] (auto& o) { balance(o); o.given.erase(std::find(o.given.begin(), o.given.end(), k)); }),
                              std::string("pv.") + k + " is required with pv.theta_mode = energy_balance")) << k;
        EXPECT_TRUE(has_error(err([&] (auto& o) { mode(o, "fixed"); o.theta_panel = 320; o.given.emplace_back("theta_panel"); o.given.emplace_back(k); }),
                              std::string("pv.") + k + " has no effect unless pv.theta_mode = energy_balance")) << k;
    }
    for (const double g : {-1.0, 2000.5, std::nan("")}) {
        EXPECT_TRUE(has_error(err([&] (auto& o) { balance(o); o.poa_irradiance = g; }), "pv.poa_irradiance must be finite, >= 0 and <= 2000")) << g;
    }
    for (const double a : {0.0, 1.01, std::nan("")}) {
        EXPECT_TRUE(has_error(err([&] (auto& o) { balance(o); o.absorptance = a; }), "pv.absorptance must be in (0, 1]")) << a;
    }
    for (const double e : {-0.01, 1.0, std::nan("")}) {
        EXPECT_TRUE(has_error(err([&] (auto& o) { balance(o); o.efficiency = e; }), "pv.efficiency must be in [0, 1)")) << e;
    }
    EXPECT_TRUE(has_error(err([&] (auto& o) { balance(o); o.absorptance = 0.3; o.efficiency = 0.3; }), "pv.efficiency must be below pv.absorptance"));
    for (const double e : {-0.01, 1.01, std::nan("")}) {
        EXPECT_TRUE(has_error(err([&] (auto& o) { balance(o); o.emissivity = e; }), "pv.emissivity must be in [0, 1]")) << e;
    }
    EXPECT_TRUE(has_error(err([] (auto& o) { o.given.emplace_back("air_density"); }), "pv.air_density has no effect with pv.theta_mode = none"));
    EXPECT_TRUE(err([&] (auto& o) { balance(o); o.air_density = 0.3; o.given.emplace_back("air_density"); }).empty());
    for (const double r : {0.29, 1.51, std::nan("")}) {
        EXPECT_TRUE(has_error(err([&] (auto& o) { mode(o, "ambient"); o.air_density = r; o.given.emplace_back("air_density"); }),
                              "pv.air_density must be finite, >= 0.3 and <= 1.5 kg/m^3")) << r;
    }
    // Tracker: the angle and the axis height; tilt and clearance refused.
    auto tracker = [] (steer::PvOptions& o) {
        o.mount = "tracker";
        o.given = {"type", "mount", "rows", "pitch", "chord", "table_length", "tracker_angle", "axis_height", "center"};
        o.tracker_angle = -40;
        o.axis_height = 1.5;
    };
    EXPECT_TRUE(err(tracker).empty());
    EXPECT_TRUE(has_error(err([&] (auto& o) { tracker(o); o.given.emplace_back("tilt"); }), "pv.tilt has no effect with pv.mount = tracker"));
    EXPECT_TRUE(has_error(err([&] (auto& o) { tracker(o); o.given.emplace_back("clearance"); }), "pv.clearance has no effect with pv.mount = tracker"));
    // The low edge at 1.5 - sin 40 = 0.857 m; an axis at 0.6 m puts it below the ground.
    EXPECT_TRUE(has_error(err([&] (auto& o) { tracker(o); o.axis_height = 0.6; }), "pv.axis_height must be finite and above"));
    // File layout: the rows keys are refused.
    steer::PvOptions f;
    f.type = steer::PvType::panels;
    f.type_name = "panels";
    f.layout = "file";
    f.given = {"type", "layout", "file", "tilt"};
    f.file = "tables.csv";
    EXPECT_TRUE(has_error(steer::check_pv_options(f), "pv.tilt has no effect with pv.layout = file"));
    f.given = {"type", "layout"};
    EXPECT_TRUE(has_error(steer::check_pv_options(f), "pv.file is required"));
    // pv.pitch there is the extent of pv.table_wind_file's slab, and only that.
    f.given = {"type", "layout", "file", "pitch"};
    f.pitch = 6;
    EXPECT_TRUE(has_error(steer::check_pv_options(f), "pv.pitch has no effect with pv.layout = file"));
    f.given.emplace_back("table_wind_file");
    f.table_wind_file = "wind.csv";
    EXPECT_TRUE(steer::check_pv_options(f).empty());
    f.file = "wind.csv";
    EXPECT_TRUE(has_error(steer::check_pv_options(f), "pv.table_wind_file would overwrite pv.file (got wind.csv for both)"));
    f.file = "tables.csv";
    f.given.emplace_back("force_file");
    f.force_file = "tables.csv";
    EXPECT_TRUE(has_error(steer::check_pv_options(f), "pv.force_file would overwrite pv.file"));
    f.given.pop_back();
    f.force_file.clear();
    f.pitch = 0;
    EXPECT_TRUE(has_error(steer::check_pv_options(f), "pv.pitch must be finite and > 0"));
    f.given = {"type", "layout", "file", "table_wind_file"};
    EXPECT_TRUE(has_error(steer::check_pv_options(f), "pv.pitch is required with pv.table_wind_file"));
}

TEST (PvArray, RowsMakeTheTablesTheyDescribe)
{
    steer::PvOptions o = rows_options();
    o.tables = 2;
    o.table_gap = 1;
    o.azimuth = 90;   // facing east: rows step along x, the axis along -y
    const auto t = steer::pv_tables_from_rows(o);
    ASSERT_EQ(t.size(), 6u);
    EXPECT_NEAR(t.front().x, 14, 1e-12);
    EXPECT_NEAR(t.back().x, 26, 1e-12);
    EXPECT_NEAR(t[0].y, 12 + 5.5, 1e-12);
    EXPECT_NEAR(t[1].y, 12 - 5.5, 1e-12);
    for (const auto& tb : t) { EXPECT_EQ(tb.clearance, 0.5); }
    // A tracker's axis height: its centre stays there at any angle.
    o.mount = "tracker";
    o.tracker_angle = -35;
    o.axis_height = 1.4;
    for (const auto& tb : steer::pv_tables_from_rows(o)) {
        EXPECT_NEAR(steer::make_pv_panel(tb).c[2], 1.4, 1e-14);
        EXPECT_EQ(tb.tilt, -35);
    }
}

TEST (PvArray, FileParserNamesTheLine)
{
    std::vector<std::string> err;
    const auto t = steer::parse_pv_tables("# x y az tilt len chord clear\n10, 5, 180, 25, 4, 2, 0.5\n\n12 7 90 -10 3 1.5 0.8 # two\n",
                                          "t.csv", err);
    EXPECT_TRUE(err.empty());
    ASSERT_EQ(t.size(), 2u);
    EXPECT_EQ(t[1].tilt, -10);
    EXPECT_EQ(t[1].clearance, 0.8);
    err.clear();
    steer::parse_pv_tables("1 2 3\n1 2 180 95 4 2 0.5\n1 2 180 20 4 2 0\n1 2 x 20 4 2 1\n", "t.csv", err);
    ASSERT_EQ(err.size(), 4u);
    EXPECT_NE(err[0].find("pv.file = t.csv, line 1: needs 7 numbers"), std::string::npos);
    EXPECT_NE(err[1].find("line 2: tilt must be in (-90, 90)"), std::string::npos);
    EXPECT_NE(err[2].find("line 3: clearance must be finite and > 0"), std::string::npos);
    EXPECT_NE(err[3].find("line 4: needs 7 numbers"), std::string::npos);
    err.clear();
    steer::parse_pv_tables("# nothing\n", "t.csv", err);
    ASSERT_EQ(err.size(), 1u);
    EXPECT_NE(err[0].find("no table"), std::string::npos);
}

// The restart record: the hash of the geometry (pv.z0 and pv.force_file out; pv.file's contents in), and the refusals.
TEST (PvArray, RestartRecordHoldsTheInputsHash)
{
    steer::PvOptions o = rows_options();
    const std::string h = steer::PvArray::hash_inputs(o);
    EXPECT_EQ(h.size(), 64u);
    EXPECT_EQ(steer::PvArray::hash_inputs(steer::PvOptions{}), "");
    {
        steer::PvOptions f = o;
        f.force_file = "loads.csv";
        EXPECT_EQ(steer::PvArray::hash_inputs(f), h) << "pv.force_file is output";
        f.table_wind_file = "wind.csv";
        EXPECT_EQ(steer::PvArray::hash_inputs(f), h) << "pv.table_wind_file is output";
        f.pitch += 1;
        EXPECT_NE(steer::PvArray::hash_inputs(f), h) << "the pitch places the rows";
        f.pitch = o.pitch;
        // One row: the pitch is only the slab's extent, and the record is that of a run without it.
        {
            steer::PvOptions one = o;
            one.rows = 1;
            one.pitch = 0;
            const std::string h1 = steer::PvArray::hash_inputs(one);
            one.pitch = 5;
            EXPECT_EQ(steer::PvArray::hash_inputs(one), h1);
        }
        f.z0 = 2e-4;
        EXPECT_EQ(steer::PvArray::hash_inputs(f), h) << "pv.z0 is a model coefficient";
        f.theta_mode_name = "energy_balance";
        f.poa_irradiance = 700;
        f.air_density = 1.1;
        EXPECT_EQ(steer::PvArray::hash_inputs(f), h) << "the heat inputs are model coefficients";
        f = o;
        f.tilt = 26;
        EXPECT_NE(steer::PvArray::hash_inputs(f), h);
    }
    // pv.layout = file: the file's contents, not its name.
    {
        static int nf = 0;
        const std::string name = "ut_pv_hash_" + std::to_string(nf++) + ".txt";
        auto write = [&] (const char* text) {
            if (amrex::ParallelDescriptor::IOProcessor()) { std::ofstream(name) << text; }
            amrex::ParallelDescriptor::Barrier();
        };
        steer::PvOptions f;
        f.type = steer::PvType::panels;
        f.type_name = "panels";
        f.layout = "file";
        f.file = name;
        write("10 5 180 25 4 2 0.5\n");
        const std::string h1 = steer::PvArray::hash_inputs(f);
        write("10 5 180 25 4 2 0.6\n");
        EXPECT_NE(steer::PvArray::hash_inputs(f), h1);
        EXPECT_NE(h1, h);
        amrex::ParallelDescriptor::Barrier();
        if (amrex::ParallelDescriptor::IOProcessor()) { std::remove(name.c_str()); }
    }
    // A checkpoint directory with and without the record.
    const PCase c = make_case(16, 8, 20, 16, true, flat);
    const steer::PvArray pv = build(c, {east_table(8, 4, 20, 4, 2, 0.5)});
    static int n = 0;
    std::string with = "ut_pv_restart_" + std::to_string(n++), without = with + "_none";
    if (amrex::ParallelDescriptor::IOProcessor()) {
        amrex::UtilCreateDirectory(with, 0755);
        amrex::UtilCreateDirectory(without, 0755);
    }
    amrex::ParallelDescriptor::Barrier();
    pv.write_checkpoint(with, h);
    EXPECT_EQ(abort_message([&] { steer::PvArray::check_restart(with, h); }), "");
    EXPECT_EQ(abort_message([&] { steer::PvArray::check_restart(without, ""); }), "");
    o.tilt = 26;
    EXPECT_NE(abort_message([&] { steer::PvArray::check_restart(with, steer::PvArray::hash_inputs(o)); }).find("the pv inputs differ"),
              std::string::npos);
    EXPECT_NE(abort_message([&] { steer::PvArray::check_restart(with, ""); }).find("written with PV panels"), std::string::npos);
    EXPECT_NE(abort_message([&] { steer::PvArray::check_restart(without, h); }).find("written without PV panels"), std::string::npos);
    // A record that cannot be read.
    if (amrex::ParallelDescriptor::IOProcessor()) { std::ofstream(without + "/PvArray") << "garbage\n"; }
    amrex::ParallelDescriptor::Barrier();
    EXPECT_NE(abort_message([&] { steer::PvArray::check_restart(without, h); }).find("cannot be read"), std::string::npos);
    amrex::ParallelDescriptor::Barrier();
    if (amrex::ParallelDescriptor::IOProcessor()) {
        std::remove((with + "/PvArray").c_str());
        std::remove(with.c_str());
        std::remove((without + "/PvArray").c_str());
        std::remove(without.c_str());
    }
}

// Without pv keys nothing is on, and pv.* keys are checked.
TEST (PvArray, NoneReadsNothingAndPvIsANamespace)
{
    const steer::PvOptions o = steer::read_pv_options();
    EXPECT_FALSE(o.active());
    EXPECT_TRUE(o.given.empty());
    EXPECT_TRUE(steer::check_pv_options(o).empty());
    const auto& ns = steer::owned_namespaces();
    EXPECT_NE(std::find(ns.begin(), ns.end(), "pv"), ns.end());
    const auto msg = steer::unknown_inputs({{"pv.tilts", false}, {"pv.tilt", true}});
    ASSERT_EQ(msg.size(), 1u);
    EXPECT_NE(msg[0].find("pv.tilts"), std::string::npos);
}
