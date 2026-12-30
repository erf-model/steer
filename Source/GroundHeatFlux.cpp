#include "GroundHeatFlux.H"

#include "SurfaceRoughness.H"
#include "TerrainSurface.H"

#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParallelReduce.H>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <utility>

namespace steer {

namespace {

constexpr double kDegToRad = 3.14159265358979323846 / 180.0;

// The polygon's y-interval on the vertical line at x (false: the line misses it). Edges along the line are skipped
// (the callers' x lies strictly inside a slab, where no vertex is).
bool vertical_interval (const GroundPolygon& p, double x, double& ylo, double& yhi)
{
    bool hit = false;
    const std::size_t n = p.size();
    for (std::size_t e = 0; e < n; ++e) {
        const GroundPoint& a = p[e];
        const GroundPoint& b = p[(e + 1) % n];
        if (a[0] == b[0]) { continue; }
        const double lo = std::min(a[0], b[0]), hi = std::max(a[0], b[0]);
        if (x < lo || x > hi) { continue; }
        const double y = a[1] + (x - a[0]) / (b[0] - a[0]) * (b[1] - a[1]);
        if (!hit) { ylo = yhi = y; hit = true; }
        else { ylo = std::min(ylo, y); yhi = std::max(yhi, y); }
    }
    return hit;
}

// The x of the crossing of segments a-b and c-d, when they cross (end points included).
bool crossing_x (const GroundPoint& a, const GroundPoint& b, const GroundPoint& c, const GroundPoint& d, double& x)
{
    const double rx = b[0] - a[0], ry = b[1] - a[1], sx = d[0] - c[0], sy = d[1] - c[1];
    const double den = rx * sy - ry * sx;
    if (den == 0) { return false; }   // parallel: the slab edges at their vertices cover the overlap
    const double qx = c[0] - a[0], qy = c[1] - a[1];
    const double t = (qx * sy - qy * sx) / den, u = (qx * ry - qy * rx) / den;
    if (t < 0 || t > 1 || u < 0 || u > 1) { return false; }
    x = a[0] + t * rx;
    return true;
}

} // namespace

GroundPolygon pv_shadow (const PvPanel& s, double zenith_deg, double azimuth_deg)
{
    const double len = std::tan(zenith_deg * kDegToRad);
    const double ex = -len * std::sin(azimuth_deg * kDegToRad), ey = -len * std::cos(azimuth_deg * kDegToRad);
    GroundPolygon p;
    p.reserve(4);
    // The corners in order around the rectangle: (+a, +t), (+a, -t), (-a, -t), (-a, +t).
    const double sa[4] = {1, 1, -1, -1}, st[4] = {1, -1, -1, 1};
    for (int m = 0; m < 4; ++m) {
        double c[3];
        for (int d = 0; d < 3; ++d) { c[d] = s.c[d] + sa[m] * s.hl * s.a[d] + st[m] * s.hw * s.t[d]; }
        p.push_back({c[0] + c[2] * ex, c[1] + c[2] * ey});
    }
    return p;
}

GroundPolygon clip_to_rectangle (const GroundPolygon& p, double x0, double y0, double x1, double y1)
{
    GroundPolygon cur = p;
    // The four half-planes: x >= x0, x <= x1, y >= y0, y <= y1 (axis d, bound v, keep the side of sign).
    const int axis[4] = {0, 0, 1, 1};
    const double bound[4] = {x0, x1, y0, y1};
    const double sign[4] = {1, -1, 1, -1};
    for (int h = 0; h < 4 && !cur.empty(); ++h) {
        GroundPolygon next;
        const int d = axis[h];
        const std::size_t n = cur.size();
        for (std::size_t e = 0; e < n; ++e) {
            const GroundPoint& a = cur[e];
            const GroundPoint& b = cur[(e + 1) % n];
            const double fa = sign[h] * (a[static_cast<std::size_t>(d)] - bound[h]);
            const double fb = sign[h] * (b[static_cast<std::size_t>(d)] - bound[h]);
            if (fa >= 0) { next.push_back(a); }
            if ((fa >= 0) != (fb >= 0)) {
                const double t = fa / (fa - fb);
                GroundPoint x{a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])};
                x[static_cast<std::size_t>(d)] = bound[h];   // on the bound exactly
                next.push_back(x);
            }
        }
        cur = std::move(next);
    }
    if (cur.size() < 3) { cur.clear(); }
    return cur;
}

double polygon_area (const GroundPolygon& p)
{
    double a = 0;
    const std::size_t n = p.size();
    for (std::size_t e = 0; e < n; ++e) {
        const GroundPoint& u = p[e];
        const GroundPoint& v = p[(e + 1) % n];
        a += u[0] * v[1] - v[0] * u[1];
    }
    return 0.5 * std::abs(a);
}

double union_area (const std::vector<GroundPolygon>& polys)
{
    std::vector<const GroundPolygon*> live;
    for (const auto& p : polys) { if (p.size() >= 3) { live.push_back(&p); } }
    if (live.empty()) { return 0; }
    if (live.size() == 1) { return polygon_area(*live[0]); }
    std::vector<double> xs;
    for (const auto* p : live) { for (const auto& v : *p) { xs.push_back(v[0]); } }
    for (std::size_t m = 0; m < live.size(); ++m) {
        for (std::size_t n = m + 1; n < live.size(); ++n) {
            const GroundPolygon& P = *live[m];
            const GroundPolygon& Q = *live[n];
            for (std::size_t e = 0; e < P.size(); ++e) {
                for (std::size_t f = 0; f < Q.size(); ++f) {
                    double x;
                    if (crossing_x(P[e], P[(e + 1) % P.size()], Q[f], Q[(f + 1) % Q.size()], x)) { xs.push_back(x); }
                }
            }
        }
    }
    std::sort(xs.begin(), xs.end());
    xs.erase(std::unique(xs.begin(), xs.end()), xs.end());
    double area = 0;
    std::vector<std::pair<double, double>> iv;
    for (std::size_t s = 0; s + 1 < xs.size(); ++s) {
        const double xa = xs[s], xb = xs[s + 1];
        const double xm = 0.5 * (xa + xb);
        iv.clear();
        for (const auto* p : live) {
            double lo, hi;
            if (vertical_interval(*p, xm, lo, hi) && hi > lo) { iv.emplace_back(lo, hi); }
        }
        if (iv.empty()) { continue; }
        std::sort(iv.begin(), iv.end());
        double len = 0, cl = iv[0].first, ch = iv[0].second;
        for (std::size_t k = 1; k < iv.size(); ++k) {
            if (iv[k].first > ch) { len += ch - cl; cl = iv[k].first; ch = iv[k].second; }
            else { ch = std::max(ch, iv[k].second); }
        }
        len += ch - cl;
        area += (xb - xa) * len;
    }
    return area;
}

void shaded_fraction (const std::vector<PvPanel>& panels, double zenith_deg, double azimuth_deg,
                      const amrex::Geometry& geom, const amrex::BoxArray& cell_ba, const amrex::DistributionMapping& dm,
                      amrex::MultiFab& f)
{
    const auto plo = geom.ProbLoArray();
    const auto phi = geom.ProbHiArray();
    const auto dx = geom.CellSizeArray();
    const double x0 = static_cast<double>(plo[0]), y0 = static_cast<double>(plo[1]);
    const double hx = static_cast<double>(dx[0]), hy = static_cast<double>(dx[1]);
    const double Lx = static_cast<double>(phi[0]) - x0, Ly = static_cast<double>(phi[1]) - y0;
    // Every shadow, with its periodic images that overlap the domain (whole periods in a periodic direction).
    std::vector<GroundPolygon> shadows;
    for (const auto& s : panels) {
        const GroundPolygon p = pv_shadow(s, zenith_deg, azimuth_deg);
        double bx0 = p[0][0], bx1 = p[0][0], by0 = p[0][1], by1 = p[0][1];
        for (const auto& v : p) {
            bx0 = std::min(bx0, v[0]); bx1 = std::max(bx1, v[0]);
            by0 = std::min(by0, v[1]); by1 = std::max(by1, v[1]);
        }
        int nx0 = 0, nx1 = 0, ny0 = 0, ny1 = 0;
        if (geom.isPeriodic(0)) {
            nx0 = static_cast<int>(std::floor((x0 - bx1) / Lx)); nx1 = static_cast<int>(std::ceil((x0 + Lx - bx0) / Lx));
        }
        if (geom.isPeriodic(1)) {
            ny0 = static_cast<int>(std::floor((y0 - by1) / Ly)); ny1 = static_cast<int>(std::ceil((y0 + Ly - by0) / Ly));
        }
        for (int nx = nx0; nx <= nx1; ++nx) {
            for (int ny = ny0; ny <= ny1; ++ny) {
                const double sx = nx * Lx, sy = ny * Ly;
                if (bx1 + sx < x0 || bx0 + sx > x0 + Lx || by1 + sy < y0 || by0 + sy > y0 + Ly) { continue; }
                GroundPolygon q = p;
                for (auto& v : q) { v[0] += sx; v[1] += sy; }
                shadows.push_back(std::move(q));
            }
        }
    }
    f.clear();
    f.define(ground_slab(cell_ba), dm, 1, amrex::IntVect(1, 1, 0));
    f.setVal(0);
    for (amrex::MFIter mfi(f, false); mfi.isValid(); ++mfi) {
        const amrex::Box vb = mfi.validbox();
        const int k0 = vb.smallEnd(2);
        const int ilo = vb.smallEnd(0), jlo = vb.smallEnd(1), nxb = vb.length(0), nyb = vb.length(1);
        // The shadows whose bounding box meets each column of the box.
        std::vector<std::vector<int>> hits(static_cast<std::size_t>(nxb) * static_cast<std::size_t>(nyb));
        for (std::size_t m = 0; m < shadows.size(); ++m) {
            const auto& p = shadows[m];
            double bx0 = p[0][0], bx1 = p[0][0], by0 = p[0][1], by1 = p[0][1];
            for (const auto& v : p) {
                bx0 = std::min(bx0, v[0]); bx1 = std::max(bx1, v[0]);
                by0 = std::min(by0, v[1]); by1 = std::max(by1, v[1]);
            }
            const int i0 = std::max(ilo, static_cast<int>(std::floor((bx0 - x0) / hx)));
            const int i1 = std::min(vb.bigEnd(0), static_cast<int>(std::floor((bx1 - x0) / hx)));
            const int j0 = std::max(jlo, static_cast<int>(std::floor((by0 - y0) / hy)));
            const int j1 = std::min(vb.bigEnd(1), static_cast<int>(std::floor((by1 - y0) / hy)));
            for (int j = j0; j <= j1; ++j) {
                for (int i = i0; i <= i1; ++i) {
                    hits[static_cast<std::size_t>(j - jlo) * static_cast<std::size_t>(nxb) + static_cast<std::size_t>(i - ilo)]
                        .push_back(static_cast<int>(m));
                }
            }
        }
        amrex::FArrayBox h(vb, 1, amrex::The_Pinned_Arena());
        const auto ha = h.array();
        const double cell = hx * hy;
        std::vector<GroundPolygon> pieces;
        for (int j = jlo; j <= vb.bigEnd(1); ++j) {
            for (int i = ilo; i <= vb.bigEnd(0); ++i) {
                const auto& list = hits[static_cast<std::size_t>(j - jlo) * static_cast<std::size_t>(nxb) + static_cast<std::size_t>(i - ilo)];
                double fr = 0;
                if (!list.empty()) {
                    const double cx0 = x0 + i * hx, cy0 = y0 + j * hy;
                    pieces.clear();
                    for (const int m : list) {
                        GroundPolygon c = clip_to_rectangle(shadows[static_cast<std::size_t>(m)], cx0, cy0, cx0 + hx, cy0 + hy);
                        if (!c.empty()) { pieces.push_back(std::move(c)); }
                    }
                    // The union lies in the column: a share above 1 is round-off.
                    fr = std::min(1.0, union_area(pieces) / cell);
                }
                ha(i, j, k0) = static_cast<amrex::Real>(fr);
            }
        }
        f[mfi].copy<amrex::RunOn::Device>(h, vb, 0, vb, 0, 1);
        amrex::Gpu::streamSynchronize();   // h is freed at the end of this iteration
    }
    image_ghost_columns(f, geom);
}

void shadow_heat_flux (const amrex::MultiFab& f, amrex::Real q_sunlit, amrex::Real q_shaded, amrex::MultiFab& q)
{
    q.clear();
    q.define(f.boxArray(), f.DistributionMap(), 1, f.nGrowVect());
    for (amrex::MFIter mfi(q, false); mfi.isValid(); ++mfi) {
        const auto o = q.array(mfi);
        const auto a = f.const_array(mfi);
        amrex::ParallelFor(mfi.fabbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const amrex::Real s = a(i, j, k);
            o(i, j, k) = s * q_shaded + (amrex::Real(1) - s) * q_sunlit;
        });
    }
}

void read_heat_flux_map (const std::string& file, const std::string& key, int k, double power,
                         const amrex::Geometry& geom, const amrex::BoxArray& cell_ba,
                         const amrex::DistributionMapping& dm, amrex::MultiFab& q)
{
    read_ground_flux_map(file, key, k, power, kMaxGroundHeatFlux, "q", "K m/s (about 1200 W/m^2)", geom, cell_ba, dm, q);
}

void read_ground_flux_map (const std::string& file, const std::string& key, int k, double power, double limit,
                           const std::string& symbol, const std::string& unit, const amrex::Geometry& geom,
                           const amrex::BoxArray& cell_ba, const amrex::DistributionMapping& dm, amrex::MultiFab& q,
                           double lower)
{
    const TerrainPoints pts = read_xyz_points(file, key);
    const auto n = static_cast<long>(pts.z.size());
    std::vector<std::string> err;
    if (pts.nonfinite > 0) {
        err.push_back(std::to_string(pts.nonfinite) + " lines hold a value that is not finite; every " + symbol + " must be finite");
    }
    long big = 0;
    for (const double v : pts.z) { if (!(std::abs(v) <= limit)) { ++big; } }
    if (big > 0) {
        char b[200];
        std::snprintf(b, sizeof(b), "%ld points have |%s| above %g %s", big, symbol.c_str(), limit, unit.c_str());
        err.emplace_back(b);
    }
    long low = 0;
    for (const double v : pts.z) { if (v < lower) { ++low; } }
    if (low > 0) {
        char b[200];
        std::snprintf(b, sizeof(b), "%ld points have %s below %g %s", low, symbol.c_str(), lower, unit.c_str());
        err.emplace_back(b);
    }
    if (k < 1 || k > n) {
        err.push_back("terrain.idw_neighbors = " + std::to_string(k) + " must be between 1 and the number of points ("
                      + std::to_string(n) + ")");
    }
    if (!err.empty()) {
        std::string all = "steer: " + key + " = " + file + ":";
        for (const auto& e : err) { all += "\n  " + e; }
        amrex::Abort(all);
    }
    const IdwInterpolator idw(pts, k, power);
    q.clear();
    q.define(ground_slab(cell_ba), dm, 1, amrex::IntVect(1, 1, 0));
    q.setVal(0);
    const auto dx = geom.CellSizeArray();
    const auto plo = geom.ProbLoArray();
    for (amrex::MFIter mfi(q, false); mfi.isValid(); ++mfi) {
        const amrex::Box vb = mfi.validbox();
        amrex::FArrayBox h(vb, 1, amrex::The_Pinned_Arena());
        const auto ha = h.array();
        amrex::LoopOnCpu(vb, [&] (int i, int j, int kk) {
            const double x = static_cast<double>(plo[0]) + (i + 0.5) * static_cast<double>(dx[0]);
            const double y = static_cast<double>(plo[1]) + (j + 0.5) * static_cast<double>(dx[1]);
            ha(i, j, kk) = static_cast<amrex::Real>(idw(x, y));
        });
        q[mfi].copy<amrex::RunOn::Device>(h, vb, 0, vb, 0, 1);
        amrex::Gpu::streamSynchronize();   // h is freed at the end of this iteration
    }
    image_ghost_columns(q, geom);
}

std::string heat_flux_summary (const amrex::MultiFab& q, const char* unit)
{
    amrex::ReduceOps<amrex::ReduceOpMin, amrex::ReduceOpMax, amrex::ReduceOpSum> ops;
    amrex::ReduceData<amrex::Real, amrex::Real, double> data(ops);   // the sum in double for single precision
    for (amrex::MFIter mfi(q, false); mfi.isValid(); ++mfi) {
        const auto a = q.const_array(mfi);
        ops.eval(mfi.validbox(), data, [=] AMREX_GPU_DEVICE (int i, int j, int k) -> amrex::GpuTuple<amrex::Real, amrex::Real, double> {
            return {a(i, j, k), a(i, j, k), static_cast<double>(a(i, j, k))};
        });
    }
    const auto r = data.value();
    amrex::Real lo = amrex::get<0>(r), hi = amrex::get<1>(r);
    double sum = amrex::get<2>(r);
    amrex::ParallelAllReduce::Min(lo, amrex::ParallelDescriptor::Communicator());
    amrex::ParallelAllReduce::Max(hi, amrex::ParallelDescriptor::Communicator());
    amrex::ParallelAllReduce::Sum(sum, amrex::ParallelDescriptor::Communicator());
    const double mean = sum / static_cast<double>(q.boxArray().numPts());
    char b[128];
    std::snprintf(b, sizeof(b), "min %.4g, max %.4g, mean %.4g %s", static_cast<double>(lo), static_cast<double>(hi), mean, unit);
    return b;
}

double shaded_area (const amrex::MultiFab& f, const amrex::Geometry& geom)
{
    // Summed in double on the host side of each box, in box order: the log's number, not a residual.
    double s = 0;
    for (amrex::MFIter mfi(f, false); mfi.isValid(); ++mfi) {
        amrex::FArrayBox h(mfi.validbox(), 1, amrex::The_Pinned_Arena());
        h.copy<amrex::RunOn::Device>(f[mfi], mfi.validbox(), 0, mfi.validbox(), 0, 1);
        amrex::Gpu::streamSynchronize();
        const auto ha = h.const_array();
        amrex::LoopOnCpu(mfi.validbox(), [&] (int i, int j, int k) { s += static_cast<double>(ha(i, j, k)); });
    }
    amrex::ParallelAllReduce::Sum(s, amrex::ParallelDescriptor::Communicator());
    return s * static_cast<double>(geom.CellSize(0)) * static_cast<double>(geom.CellSize(1));
}

std::vector<std::string> check_ground_heat_flux (const GroundHeatFluxSetting& g)
{
    std::vector<std::string> err;
    if (g.shadow) {
        if (!g.solve) {
            err.emplace_back("pv.sun_zenith has no effect without steady.stage (the ground's heat flux acts in a solve)");
        } else if (!g.heat_flux_surface) {
            err.emplace_back("pv.sun_zenith needs bc.zlo = surface_layer and bc.surface_stability = heat_flux (the sunlit "
                             "ground's flux is bc.surface_heat_flux)");
        }
        if (g.file) {
            err.emplace_back("pv.sun_zenith and bc.surface_heat_flux_file cannot both be given (one ground flux: the shadow or a map)");
        }
    }
    if (g.file) {
        if (!g.solve) { err.emplace_back("bc.surface_heat_flux_file has no effect without steady.stage (the ground's flux acts in a solve)"); }
        if (g.nests) { err.emplace_back("bc.surface_heat_flux_file is not supported with nests yet"); }
    }
    // With init.column_stability = mol (or surface_cooling) the 3-D run takes the column's flux as bc.surface_heat_flux: the shadow's sunlit
    // flux would change, and a file would replace the flux the column was solved for.
    if (g.column_flux && g.shadow) {
        err.emplace_back("pv.sun_zenith is not supported with init.column_stability = mol or surface_cooling (the column's flux would become "
                         "the sunlit flux); use init.column_stability = heat_flux");
    }
    if (g.column_flux && g.file) {
        err.emplace_back("bc.surface_heat_flux_file is not supported with init.column_stability = mol or surface_cooling (the map replaces the "
                         "column's flux); use init.column_stability = heat_flux");
    }
    return err;
}

} // namespace steer
