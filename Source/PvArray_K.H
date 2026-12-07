#ifndef STEER_PV_ARRAY_K_H_
#define STEER_PV_ARRAY_K_H_

// The geometry kernels of PV panels (PvArray.H): a panel table is a flat rectangle in the coordinates
// (x, y, eta), eta the height above the local ground, so a table on a slope keeps its clearance.
//
// - pv_segment_cuts: whether a segment (the line between two cell centroids) crosses a panel. The two
//   ends' signed distances to the panel's plane (pv_centroid_distance) are tested half-open (>= 0 against
//   < 0), so a panel through a row of centroids blocks exactly one of the two links that meet there.
// - pv_clip_cross: the panel clipped to an axis-aligned box [lo, hi) (Sutherland-Hodgman, the low planes
//   closed and the high planes open, so a panel lying in a box face is counted once), returning the sum
//   of the edge cross products of the clipped polygon: its component d is twice the polygon's area
//   projected along d, and its length twice the polygon's area.

#include <AMReX_Extension.H>
#include <AMReX_GpuQualifiers.H>

#include <cmath>

namespace steer {

//! One panel table: centre c, unit vectors along the row axis (a, horizontal), along the chord (t, falling
//! towards the side the panel faces) and the upper face's normal (n = a x t, n[2] >= 0), half length hl
//! along a and half chord hw along t, all in (x, y, eta). lo and hi bound it.
struct PvPanel
{
    double c[3]{};
    double a[3]{};
    double t[3]{};
    double n[3]{};
    double hl{0};
    double hw{0};
    double lo[3]{};
    double hi[3]{};
    //! A periodic image: the table's own centre (b) and the image's shift in cells (shift); b = c, shift 0 for
    //! the table itself. pv_centroid_distance uses them so that every image gives a centroid the same bits.
    double b[3]{};
    int shift[2]{0, 0};
    //! The table's index in the run's list (from 0), the same for its periodic images.
    int table{0};
};

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
double pv_dot3 (const double* u, const double* v) noexcept { return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]; }

//! Whether the segment p -> q crosses the panel (the crossing point inside it, edges included).
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool pv_segment_cuts (const PvPanel& s, const double* p, const double* q, double dp, double dq) noexcept
{
    if ((dp >= 0) == (dq >= 0)) { return false; }
    const double rp[3] = {p[0] - s.c[0], p[1] - s.c[1], p[2] - s.c[2]};
    const double rq[3] = {q[0] - s.c[0], q[1] - s.c[1], q[2] - s.c[2]};
    // dp and dq differ in sign, so dp - dq is not 0.
    const double f = dp / (dp - dq);
    const double x[3] = {rp[0] + f * (rq[0] - rp[0]), rp[1] + f * (rq[1] - rp[1]), rp[2] + f * (rq[2] - rp[2])};
    return std::abs(pv_dot3(x, s.a)) <= s.hl && std::abs(pv_dot3(x, s.t)) <= s.hw;
}

//! The same, the ends' signed distances taken from p and q.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool pv_segment_cuts (const PvPanel& s, const double* p, const double* q) noexcept
{
    const double rp[3] = {p[0] - s.c[0], p[1] - s.c[1], p[2] - s.c[2]};
    const double rq[3] = {q[0] - s.c[0], q[1] - s.c[1], q[2] - s.c[2]};
    return pv_segment_cuts(s, p, q, pv_dot3(rp, s.n), pv_dot3(rq, s.n));
}

//! The signed distance to the panel's plane of the centroid of column (i, j) at height eta, x0 + (i + 1/2) dx
//! and y0 + (j + 1/2) dy. It is taken from the table's own centre with the index moved back by the image's
//! shift, so a centroid has one value for every image of a table and every face that uses it: the half-open
//! sign test then blocks exactly one link at a tie on a periodic seam too.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
double pv_centroid_distance (const PvPanel& s, double x0, double y0, double dx, double dy, int i, int j,
                             double eta) noexcept
{
    const double r[3] = {x0 + (i - s.shift[0] + 0.5) * dx - s.b[0], y0 + (j - s.shift[1] + 0.5) * dy - s.b[1],
                         eta - s.b[2]};
    return pv_dot3(r, s.n);
}

//! Whether the panel's bounding box meets [lo, hi].
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool pv_box_meets (const PvPanel& s, const double* lo, const double* hi) noexcept
{
    return !(s.hi[0] < lo[0] || s.lo[0] > hi[0] || s.hi[1] < lo[1] || s.lo[1] > hi[1] || s.hi[2] < lo[2] || s.lo[2] > hi[2]);
}

//! The sum of the edge cross products of the panel clipped to [lo, hi) (see above) into cr.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void pv_clip_cross (const PvPanel& s, const double* lo, const double* hi, double* cr) noexcept
{
    cr[0] = cr[1] = cr[2] = 0;
    if (!pv_box_meets(s, lo, hi)) { return; }
    // A quadrilateral clipped by six planes has at most 10 vertices; round-off on an edge lying in a plane can add
    // more, so the writes are bounded.
    constexpr int kMax = 16;
    double v[kMax][3];
    double w[kMax][3];
    int nv = 4;
    for (int m = 0; m < 4; ++m) {
        const double ea = (m == 0 || m == 3) ? -s.hl : s.hl;
        const double et = (m < 2) ? -s.hw : s.hw;
        for (int d = 0; d < 3; ++d) { v[m][d] = s.c[d] + ea * s.a[d] + et * s.t[d]; }
    }
    for (int plane = 0; plane < 6 && nv > 0; ++plane) {
        const int d = plane / 2;
        const bool low = (plane % 2) == 0;
        // f >= 0 inside a low plane, f > 0 inside a high one.
        auto f = [&] (const double* x) { return low ? x[d] - lo[d] : hi[d] - x[d]; };
        auto inside = [&] (double fv) { return low ? fv >= 0 : fv > 0; };
        int nw = 0;
        for (int m = 0; m < nv; ++m) {
            const double* cur = v[m];
            const double* nxt = v[(m + 1) % nv];
            const double fc = f(cur), fn = f(nxt);
            const bool ic = inside(fc), in = inside(fn);
            if (ic && nw < kMax) {
                for (int e = 0; e < 3; ++e) { w[nw][e] = cur[e]; }
                ++nw;
            }
            if (ic != in && nw < kMax) {
                const double g = fc / (fc - fn);
                for (int e = 0; e < 3; ++e) { w[nw][e] = cur[e] + g * (nxt[e] - cur[e]); }
                // The clipped coordinate exactly on the plane.
                w[nw][d] = low ? lo[d] : hi[d];
                ++nw;
            }
        }
        nv = nw;
        for (int m = 0; m < nv; ++m) { for (int e = 0; e < 3; ++e) { v[m][e] = w[m][e]; } }
    }
    if (nv < 3) { return; }
    // Relative to the first vertex, for less round-off.
    for (int m = 1; m + 1 < nv; ++m) {
        const double p[3] = {v[m][0] - v[0][0], v[m][1] - v[0][1], v[m][2] - v[0][2]};
        const double q[3] = {v[m + 1][0] - v[0][0], v[m + 1][1] - v[0][1], v[m + 1][2] - v[0][2]};
        cr[0] += p[1] * q[2] - p[2] * q[1];
        cr[1] += p[2] * q[0] - p[0] * q[2];
        cr[2] += p[0] * q[1] - p[1] * q[0];
    }
}

//! The panel's area in [lo, hi) projected along d (0, 1, 2).
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
double pv_projected_area (const PvPanel& s, const double* lo, const double* hi, int d) noexcept
{
    double cr[3];
    pv_clip_cross(s, lo, hi, cr);
    return 0.5 * std::abs(cr[d]);
}

//! The panel's area in [lo, hi).
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
double pv_area (const PvPanel& s, const double* lo, const double* hi) noexcept
{
    double cr[3];
    pv_clip_cross(s, lo, hi, cr);
    return 0.5 * std::sqrt(cr[0] * cr[0] + cr[1] * cr[1] + cr[2] * cr[2]);
}

} // namespace steer

#endif
