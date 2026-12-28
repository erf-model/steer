#include "PvTableWind.H"

#include "PvPorous.H"   // kPvPorousMinThickness

#include <AMReX_GpuAtomic.H>
#include <AMReX_GpuContainers.H>
#include <AMReX_MFIter.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParallelReduce.H>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <sstream>

namespace steer {

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr const char* kHeader = "table,x,y,speed,direction,k,un2,k_slab\n";

//! What the kernels add up per table.
enum Acc { kAccU = 0, kAccV, kAccK, kAccBelow, kAccVol, kAccUn2, kAccKSlab, kNumAcc };

std::string exact (double x)
{
    char buf[40];
    std::snprintf(buf, sizeof(buf), "%.17g", x);
    return buf;
}

//! A table's axis point: the lower corner (i, j) of the four columns of cells around it, the weights of the upper
//! ones, and its height above the ground.
struct AxisPoint
{
    int i, j, table;
    double fx, fy, eta;
};

//! The slab of a table or of a periodic image of it: its plan as a flat panel, its heights above the ground, and the
//! direction of u_n.
struct Slab
{
    PvPanel plan;
    double lo, hi;
    double nx, ny;
    int table;
};

//! The cell that holds position s (in cells from the domain's low side), and the lower cell centre and weight of the
//! linear interpolation at s.
void locate (double s, int& cell, int& low, double& frac)
{
    cell = static_cast<int>(std::floor(s));
    const double r = s - cell;
    low = r >= 0.5 ? cell : cell - 1;
    frac = r >= 0.5 ? r - 0.5 : r + 0.5;
}

//! Brings the cell into the domain across a periodic side. Beyond the last cell centre before a side that is not
//! periodic, that cell's values hold (the ghost cells there may stand for values on the face).
void settle (bool periodic, int n, int& cell, int& low, double& frac)
{
    if (periodic) {
        const int c = ((cell % n) + n) % n;
        low += c - cell;
        cell = c;
    } else if (low < 0) {
        low = 0;
        frac = 0;
    } else if (low > n - 2) {
        low = n - 2;
        frac = 1;
    }
}

//! The horizontal extent of the panel's chord (m).
double horizontal_run (const PvPanel& p) { return 2 * p.hw * std::sqrt(p.t[0] * p.t[0] + p.t[1] * p.t[1]); }

//! The slab a table stands in, over the pitch.
Slab make_slab (const PvPanel& p, double pitch)
{
    Slab s;
    const double fx = -p.a[1], fy = p.a[0];   // the facing direction
    s.table = p.table;
    s.lo = p.c[2] - p.hw * std::abs(p.t[2]);
    s.hi = std::max(p.c[2] + p.hw * std::abs(p.t[2]), s.lo + 2 * p.hw * kPvPorousMinThickness);
    s.nx = -fx;
    s.ny = -fy;
    PvPanel& q = s.plan;
    q = p;
    q.c[2] = 0;
    q.t[0] = fx; q.t[1] = fy; q.t[2] = 0;
    q.n[0] = 0; q.n[1] = 0; q.n[2] = 1;
    q.hw = 0.5 * pitch;
    for (int d = 0; d < 3; ++d) {
        const double e = q.hl * std::abs(q.a[d]) + q.hw * std::abs(q.t[d]);
        q.lo[d] = q.c[d] - e;
        q.hi[d] = q.c[d] + e;
    }
    return s;
}

//! The slab and its periodic images that reach the domain.
void add_images (const Slab& s, const amrex::Geometry& geom, std::vector<Slab>& out)
{
    int lo[2] = {0, 0}, hi[2] = {0, 0};
    for (int d = 0; d < 2; ++d) {
        if (!geom.isPeriodic(d)) { continue; }
        const double p0 = static_cast<double>(geom.ProbLo(d)), l = static_cast<double>(geom.ProbLength(d));
        lo[d] = -static_cast<int>(std::floor((s.plan.hi[d] - p0) / l));
        hi[d] = -static_cast<int>(std::floor((s.plan.lo[d] - p0) / l));
    }
    for (int m = lo[0]; m <= hi[0]; ++m) {
        for (int n = lo[1]; n <= hi[1]; ++n) {
            Slab im = s;
            const double sh[2] = {m * static_cast<double>(geom.ProbLength(0)), n * static_cast<double>(geom.ProbLength(1))};
            for (int d = 0; d < 2; ++d) { im.plan.c[d] += sh[d]; im.plan.lo[d] += sh[d]; im.plan.hi[d] += sh[d]; }
            out.push_back(im);
        }
    }
}

//! The axis points of one box: u, v and k linear in the height in each of the four columns, then in x and y.
void sample_points (const amrex::Gpu::DeviceVector<AxisPoint>& pts, const amrex::Array4<amrex::Real const>& u,
                    const amrex::Array4<amrex::Real const>& v, const amrex::Array4<amrex::Real const>& tke,
                    const amrex::Array4<amrex::Real const>& z, int klo, int khi, double* acc)
{
    const AxisPoint* p = pts.data();
    amrex::ParallelFor(static_cast<int>(pts.size()), [=] AMREX_GPU_DEVICE (int m) noexcept
    {
        const AxisPoint s = p[m];
        double val[3] = {0, 0, 0};
        double below = 0;
        for (int c = 0; c < 4; ++c) {
            const int ii = s.i + (c & 1), jj = s.j + ((c >> 1) & 1);
            const double wt = ((c & 1) != 0 ? s.fx : 1 - s.fx) * ((c & 2) != 0 ? s.fy : 1 - s.fy);
            // The height of the column's cell centre above its ground: the mean of the cell's 8 nodes.
            auto centre = [&] (int k) {
                double e = 0;
                for (int n = 0; n < 4; ++n) {
                    const int in = ii + (n & 1), jn = jj + ((n >> 1) & 1);
                    const double g = static_cast<double>(z(in, jn, klo));
                    e += (static_cast<double>(z(in, jn, k)) - g) + (static_cast<double>(z(in, jn, k + 1)) - g);
                }
                return 0.125 * e;
            };
            int k = klo;
            double t = 0;
            double e0 = centre(klo);
            if (s.eta < e0) {
                if (wt > 0) { below = 1; }
            } else {
                double e1 = e0;
                while (k < khi) {
                    e1 = centre(k + 1);
                    if (s.eta < e1) { break; }
                    e0 = e1;
                    ++k;
                }
                if (k < khi) { t = (s.eta - e0) / (e1 - e0); }
            }
            const int kp = k < khi ? k + 1 : k;
            auto cell = [&] (int kk, double w) {
                val[0] += w * 0.5 * (static_cast<double>(u(ii, jj, kk)) + static_cast<double>(u(ii + 1, jj, kk)));
                val[1] += w * 0.5 * (static_cast<double>(v(ii, jj, kk)) + static_cast<double>(v(ii, jj + 1, kk)));
                val[2] += w * static_cast<double>(tke(ii, jj, kk));
            };
            cell(k, wt * (1 - t));
            cell(kp, wt * t);
        }
        // One box holds the point, so these are stores into zeros.
        double* a = acc + static_cast<std::ptrdiff_t>(s.table) * kNumAcc;
        a[kAccU] = val[0];
        a[kAccV] = val[1];
        a[kAccK] = val[2];
        a[kAccBelow] = below;
    });
}

//! One slab's sums over the cells of bx: the volume inside the slab, and with it |U| u_n and k.
void sum_slab (const Slab& s, const amrex::Box& bx, double x0, double y0, double dx, double dy,
               const amrex::Array4<amrex::Real const>& u, const amrex::Array4<amrex::Real const>& v,
               const amrex::Array4<amrex::Real const>& w, const amrex::Array4<amrex::Real const>& tke,
               const amrex::Array4<amrex::Real const>& z, int klo, double* acc)
{
    double* a = acc + static_cast<std::ptrdiff_t>(s.table) * kNumAcc;
    amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        double zb = 0, zt = 0;
        for (int n = 0; n < 4; ++n) {
            const int in = i + (n & 1), jn = j + ((n >> 1) & 1);
            const double g = static_cast<double>(z(in, jn, klo));
            zb += static_cast<double>(z(in, jn, k)) - g;
            zt += static_cast<double>(z(in, jn, k + 1)) - g;
        }
        zb *= 0.25;
        zt *= 0.25;
        const double h = amrex::min(zt, s.hi) - amrex::max(zb, s.lo);
        if (!(h > 0)) { return; }
        const double lo[3] = {x0 + i * dx, y0 + j * dy, -1.0}, hi[3] = {x0 + (i + 1) * dx, y0 + (j + 1) * dy, 1.0};
        const double vol = h * pv_area(s.plan, lo, hi);
        if (!(vol > 0)) { return; }
        const double uu = 0.5 * (static_cast<double>(u(i, j, k)) + static_cast<double>(u(i + 1, j, k)));
        const double vv = 0.5 * (static_cast<double>(v(i, j, k)) + static_cast<double>(v(i, j + 1, k)));
        const double ww = 0.5 * (static_cast<double>(w(i, j, k)) + static_cast<double>(w(i, j, k + 1)));
        amrex::HostDevice::Atomic::Add(a + kAccVol, vol);
        amrex::HostDevice::Atomic::Add(a + kAccUn2, vol * std::sqrt(uu * uu + vv * vv + ww * ww) * (uu * s.nx + vv * s.ny));
        amrex::HostDevice::Atomic::Add(a + kAccKSlab, vol * static_cast<double>(tke(i, j, k)));
    });
}

} // namespace

double PvTableWindRow::speed () const { return std::sqrt(u * u + v * v); }

double PvTableWindRow::direction () const
{
    if (u == 0 && v == 0) { return 0; }
    const double d = std::atan2(v, u) * 180 / kPi;
    return d <= -180 ? 180.0 : d;   // v = -0
}

std::vector<PvTableWindRow> pv_table_wind (const std::vector<PvPanel>& panels, double pitch, const amrex::Geometry& geom,
                                           const State& q)
{
    if (!(pitch > 0)) { amrex::Abort("steer: pv_table_wind needs a pitch > 0"); }
    if (q.u.nGrow() < 1 || q.v.nGrow() < 1 || q.tke.nGrow() < 1 || q.z_phys_nd.nGrow() < 1) {
        amrex::Abort("steer: pv_table_wind: the state needs a ghost layer");
    }
    const amrex::Box& dom = geom.Domain();
    const int klo = dom.smallEnd(2), khi = dom.bigEnd(2);
    const double x0 = static_cast<double>(geom.ProbLo(0)), y0 = static_cast<double>(geom.ProbLo(1));
    const double dx = static_cast<double>(geom.CellSize(0)), dy = static_cast<double>(geom.CellSize(1));

    // The axis points with the cell that holds each, and the slabs with their images.
    struct Owned { AxisPoint p; int ci, cj; };
    std::vector<Owned> points;
    std::vector<Slab> slabs;
    std::vector<double> full(panels.size());
    for (std::size_t m = 0; m < panels.size(); ++m) {
        PvPanel p = panels[m];
        p.table = static_cast<int>(m);
        Owned o{};
        locate((p.c[0] - x0) / dx, o.ci, o.p.i, o.p.fx);
        locate((p.c[1] - y0) / dy, o.cj, o.p.j, o.p.fy);
        settle(geom.isPeriodic(0), dom.length(0), o.ci, o.p.i, o.p.fx);
        settle(geom.isPeriodic(1), dom.length(1), o.cj, o.p.j, o.p.fy);
        o.p.eta = p.c[2];
        o.p.table = p.table;
        points.push_back(o);
        const Slab s = make_slab(p, pitch);
        full[m] = pitch * 2 * p.hl * (s.hi - s.lo);
        add_images(s, geom, slabs);
    }

    const std::size_t n = panels.size() * static_cast<std::size_t>(kNumAcc);
    amrex::Gpu::DeviceVector<double> dacc(n, 0.0);
    double* acc = dacc.data();
    for (amrex::MFIter mfi(q.tke, false); mfi.isValid(); ++mfi) {
        const amrex::Box vb = mfi.validbox();
        const auto u = q.u.const_array(mfi), v = q.v.const_array(mfi), w = q.w.const_array(mfi);
        const auto tke = q.tke.const_array(mfi);
        const auto z = q.z_phys_nd.const_array(mfi);
        std::vector<AxisPoint> mine;
        for (const Owned& o : points) {
            if (vb.contains(amrex::IntVect(o.ci, o.cj, klo))) { mine.push_back(o.p); }
        }
        amrex::Gpu::DeviceVector<AxisPoint> dpts(mine.size());
        if (!mine.empty()) {
            amrex::Gpu::copy(amrex::Gpu::hostToDevice, mine.begin(), mine.end(), dpts.begin());
            sample_points(dpts, u, v, tke, z, klo, khi, acc);
        }
        for (const Slab& s : slabs) {
            // The cells of the slab's bounding rectangle (one more each way against round-off; they hold no area).
            const double r[4] = {(s.plan.lo[0] - x0) / dx, (s.plan.hi[0] - x0) / dx, (s.plan.lo[1] - y0) / dy, (s.plan.hi[1] - y0) / dy};
            if (r[1] < vb.smallEnd(0) || r[0] > vb.bigEnd(0) + 1 || r[3] < vb.smallEnd(1) || r[2] > vb.bigEnd(1) + 1) { continue; }
            amrex::Box bx = vb;
            for (int d = 0; d < 2; ++d) {
                const double a = std::max(r[2 * d] - 1, static_cast<double>(vb.smallEnd(d)));
                const double b = std::min(r[2 * d + 1] + 1, static_cast<double>(vb.bigEnd(d)));
                bx.setSmall(d, static_cast<int>(std::floor(a)));
                bx.setBig(d, static_cast<int>(std::floor(b)));
            }
            if (bx.ok()) { sum_slab(s, bx, x0, y0, dx, dy, u, v, w, tke, z, klo, acc); }
        }
        // The points go out of scope here: the kernels that read them finish first.
        amrex::Gpu::streamSynchronize();
    }
    std::vector<double> host(n);
    amrex::Gpu::copy(amrex::Gpu::deviceToHost, dacc.begin(), dacc.end(), host.begin());
    amrex::Gpu::streamSynchronize();
    amrex::ParallelAllReduce::Sum(host.data(), static_cast<int>(n), amrex::ParallelDescriptor::Communicator());

    std::vector<PvTableWindRow> out(panels.size());
    for (std::size_t m = 0; m < panels.size(); ++m) {
        const double* a = host.data() + m * static_cast<std::size_t>(kNumAcc);
        if (!(a[kAccVol] > 0)) { amrex::Abort("steer: pv.table_wind_file: table " + std::to_string(m + 1) + " has no cell of its slab in the domain"); }
        PvTableWindRow& r = out[m];
        r.u = a[kAccU];
        r.v = a[kAccV];
        r.k = a[kAccK];
        r.below_first = a[kAccBelow] > 0;
        r.un2 = a[kAccUn2] / a[kAccVol];
        r.k_slab = a[kAccKSlab] / a[kAccVol];
        r.inside = a[kAccVol] / full[m];
    }
    return out;
}

void PvTableWind::open (const std::vector<PvPanel>& panels, double pitch, const amrex::Geometry& geom) const
{
    const double side = std::max(static_cast<double>(geom.ProbLength(0)), static_cast<double>(geom.ProbLength(1)));
    if (!(pitch <= side)) {
        std::ostringstream os;
        os.precision(10);
        os << "steer: pv.pitch must not exceed the domain's longer horizontal side, " << side << " m, with pv.table_wind_file (got "
           << pitch << ")";
        amrex::Abort(os.str());
    }
    for (std::size_t m = 0; m < panels.size(); ++m) {
        const double run = horizontal_run(panels[m]);
        if (!(pitch > run)) {
            std::ostringstream os;
            os.precision(10);
            os << "steer: pv.pitch must be larger than the panels' horizontal run, chord cos(tilt) = " << run << " m for table "
               << (m + 1) << " (got " << pitch << ")";
            amrex::Abort(os.str());
        }
    }
    if (amrex::ParallelDescriptor::IOProcessor()) {
        std::ofstream os(m_file, std::ios::trunc);
        if (!os.good()) { amrex::FileOpenFailed(m_file); }
        os << kHeader;
    }
    amrex::ParallelDescriptor::Barrier();
}

void PvTableWind::write (const std::vector<PvTableWindRow>& rows, const std::vector<PvPanel>& panels) const
{
    if (rows.size() != panels.size()) { amrex::Abort("steer: PvTableWind::write: one row per table expected"); }
    if (!amrex::ParallelDescriptor::IOProcessor()) { return; }
    std::ofstream os(m_file, std::ios::trunc);
    if (!os.good()) { amrex::FileOpenFailed(m_file); }
    os << kHeader;
    for (std::size_t m = 0; m < rows.size(); ++m) {
        const PvTableWindRow& r = rows[m];
        os << (m + 1) << "," << exact(panels[m].c[0]) << "," << exact(panels[m].c[1]) << "," << exact(r.speed()) << ","
           << exact(r.direction()) << "," << exact(r.k) << "," << exact(r.un2) << "," << exact(r.k_slab) << "\n";
    }
    os.close();
    if (!os.good()) { amrex::Abort("steer: pv.table_wind_file = " + m_file + ": the write failed"); }
}

std::string PvTableWind::report (const std::vector<PvTableWindRow>& rows) const
{
    std::ostringstream os;
    os.precision(6);
    double smin = HUGE_VAL, smax = -HUGE_VAL, nmin = HUGE_VAL, nmax = -HUGE_VAL;
    std::size_t below = 0, cut = 0;
    for (const auto& r : rows) {
        smin = std::min(smin, r.speed());
        smax = std::max(smax, r.speed());
        nmin = std::min(nmin, r.un2);
        nmax = std::max(nmax, r.un2);
        if (r.below_first) { ++below; }
        if (r.inside < 1 - 1.0e-3) { ++cut; }   // a single-precision domain's cells miss its length by up to 3e-4 of a slab
    }
    os << "steer: pv: wind at the " << rows.size() << " tables: speed at the axis " << smin << " to " << smax
       << " m/s, slab mean of |U| u_n " << nmin << " to " << nmax << " m^2/s^2, to " << m_file << "\n";
    if (below > 0) {
        os << "steer: pv: warning: the axis of " << below << " tables is below the first cell centre: their speed, direction and "
           << "k in " << m_file << " are the first cells'\n";
    }
    if (cut > 0) {
        os << "steer: pv: warning: the slab of " << cut << " tables (pv.pitch along the facing direction) reaches beyond a side of "
           << "the domain that is not periodic: un2 and k_slab are means over the part inside\n";
    }
    return os.str();
}

} // namespace steer
