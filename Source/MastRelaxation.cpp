// Relaxation of the wind towards measured profiles near their stations (MastRelaxation.H).
#include "MastRelaxation.H"

#include "Heights_K.H"
#include "ImplicitOperator.H"
#include "Residual.H"
#include "Stencil_K.H"

#include <AMReX.H>
#include <AMReX_GpuContainers.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Print.H>
#include <AMReX_Reduce.H>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <limits>
#include <sstream>

namespace steer {

namespace {

constexpr double kMaxHeight = 5000;   // m above ground
constexpr double kMaxWind = 150;      // m/s, each component

[[noreturn]] void file_error (const std::string& file, int line, const std::string& what)
{
    std::string at = "steer: mast.profile_files: " + file;
    if (line > 0) { at += ", line " + std::to_string(line); }
    amrex::Abort(at + ": " + what);
    std::abort();   // amrex::Abort is not marked noreturn
}

//! The numbers of a line without its comment; aborts on anything else.
std::vector<double> numbers (const std::string& file, int line, std::string text)
{
    text = text.substr(0, text.find('#'));
    std::istringstream is(text);
    std::vector<double> v;
    std::string word;
    while (is >> word) {
        char* end = nullptr;
        const double x = std::strtod(word.c_str(), &end);
        if (word.empty() || end != word.c_str() + word.size() || !std::isfinite(x)) { file_error(file, line, "'" + word + "' is not a finite number"); }
        v.push_back(x);
    }
    return v;
}

//! The stations' heights and wind, device-usable; station s owns the entries offset[s] to offset[s + 1] - 1.
struct StationView
{
    const amrex::Real* x;
    const amrex::Real* y;
    const int* offset;
    const amrex::Real* z;
    const amrex::Real* vel;
    int n;
};

struct Weights
{
    amrex::Real inv_rh2, inv_rz2, inv_tau;
    amrex::Real period_x, period_y;   //!< 0: not periodic
};

//! The distance along one direction, to the nearest image where it is periodic.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real separation (amrex::Real a, amrex::Real b, amrex::Real period) noexcept
{
    const amrex::Real d = amrex::Math::abs(a - b);
    return (period > 0) ? amrex::min(d, amrex::Math::abs(period - d)) : d;
}

//! The rate and the target at a point (x, y) with the height h above its ground.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void rate_and_target (const StationView& st, const Weights& w, amrex::Real x, amrex::Real y, amrex::Real h, amrex::Real& rate,
                      amrex::Real& target) noexcept
{
    const auto cutoff = static_cast<amrex::Real>(mast::kCutoff);
    amrex::Real sw = 0, swt = 0;
    for (int s = 0; s < st.n; ++s) {
        const amrex::Real ax = separation(x, st.x[s], w.period_x), ay = separation(y, st.y[s], w.period_y);
        const int first = st.offset[s], last = st.offset[s + 1] - 1;
        const amrex::Real d = amrex::max(st.z[first] - h, h - st.z[last], amrex::Real(0));
        const amrex::Real r2 = (ax * ax + ay * ay) * w.inv_rh2 + d * d * w.inv_rz2;
        if (r2 > cutoff) { continue; }
        amrex::Real t = 0;
        if (h <= st.z[first]) { t = st.vel[first]; }
        else if (h >= st.z[last]) { t = st.vel[last]; }
        else {
            int b = first + 1;
            while (st.z[b] < h) { ++b; }
            const amrex::Real f = (h - st.z[b - 1]) / (st.z[b] - st.z[b - 1]);
            t = (1 - f) * st.vel[b - 1] + f * st.vel[b];
        }
        const amrex::Real wt = std::exp(amrex::Real(-0.25) * r2);
        sw += wt;
        swt += wt * t;
    }
    rate = amrex::min(sw, amrex::Real(1)) * w.inv_tau;
    // The divisor is chosen, not the quotient: a compiler may evaluate both sides of a choice, and 0 / 0 stops a run
    // that traps invalid operations.
    target = swt / ((sw > 0) ? sw : amrex::Real(1));
}

} // namespace

// Device lambdas: functions with external linkage (nvcc).
namespace mast_detail {

//! The place of the points of type T.
template <int T>
struct Points
{
    amrex::Real x0, y0, dx, dy;
    int klo;

    explicit Points (const amrex::Geometry& geom)
        : x0(geom.ProbLo(0)), y0(geom.ProbLo(1)), dx(geom.CellSize(0)), dy(geom.CellSize(1)), klo(geom.Domain().smallEnd(2)) {}

    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real x (int i) const noexcept
    {
        return x0 + (static_cast<amrex::Real>(i) + (stencil::nodal(T, 0) ? amrex::Real(0) : amrex::Real(0.5))) * dx;
    }
    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real y (int j) const noexcept
    {
        return y0 + (static_cast<amrex::Real>(j) + (stencil::nodal(T, 1) ? amrex::Real(0) : amrex::Real(0.5))) * dy;
    }
    //! Height above the ground below the point.
    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real h (const NodeZ& nz, int i, int j, int k) const noexcept
    {
        return height_above_ground<T>(nz, i, j, k, klo);
    }
};

//! Component 0 the rate, 1 the target, at the points of type T.
template <int T>
void fill (const StationView& st, const Weights& w, const amrex::Geometry& geom, const amrex::MultiFab& z_nd, amrex::MultiFab& out)
{
    const Points<T> at(geom);
    for (amrex::MFIter mfi(out, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const auto o = out.array(mfi);
        const amrex::Box zb = z_nd[mfi].box();
        const NodeZ nz{z_nd.const_array(mfi), amrex::lbound(zb), amrex::ubound(zb)};
        amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            rate_and_target(st, w, at.x(i), at.y(j), at.h(nz, i, j, k), o(i, j, k, 0), o(i, j, k, 1));
        });
    }
}

//! The largest weight (at most 1) of the stations of st, and the lowest height above ground, over the points of type T.
template <int T>
amrex::GpuTuple<amrex::Real, amrex::Real> reach (const StationView& st, Weights w, const amrex::Geometry& geom,
                                                 const amrex::MultiFab& z_nd, const amrex::MultiFab& layout)
{
    w.inv_tau = 1;
    const Points<T> at(geom);
    amrex::ReduceOps<amrex::ReduceOpMax, amrex::ReduceOpMin> ops;
    amrex::ReduceData<amrex::Real, amrex::Real> data(ops);
    for (amrex::MFIter mfi(layout, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const amrex::Box zb = z_nd[mfi].box();
        const NodeZ nz{z_nd.const_array(mfi), amrex::lbound(zb), amrex::ubound(zb)};
        ops.eval(mfi.tilebox(), data, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept -> amrex::GpuTuple<amrex::Real, amrex::Real>
        {
            const amrex::Real h = at.h(nz, i, j, k);
            amrex::Real rate = 0, target = 0;
            rate_and_target(st, w, at.x(i), at.y(j), h, rate, target);
            return {rate, h};
        });
    }
    return data.value(ops);
}

void add_source (const amrex::MultiFab& c, const amrex::MultiFab& q, amrex::MultiFab& R)
{
    for (amrex::MFIter mfi(R, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const auto r = R.array(mfi);
        const auto a = q.const_array(mfi);
        const auto m = c.const_array(mfi);
        amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            r(i, j, k) += m(i, j, k, 0) * (a(i, j, k) - m(i, j, k, 1));
        });
    }
}

} // namespace mast_detail

namespace mast {

Station parse_station (const std::string& file, const std::string& text)
{
    Station st;
    st.file = file;
    std::istringstream is(text.rfind("\xEF\xBB\xBF", 0) == 0 ? text.substr(3) : text);   // without a byte-order mark
    std::string line;
    bool placed = false;
    for (int n = 1; std::getline(is, line); ++n) {
        const std::vector<double> v = numbers(file, n, line);
        if (v.empty()) { continue; }
        if (!placed) {
            if (v.size() != 2) { file_error(file, n, "the first line must be the station's x and y (m)"); }
            st.x = v[0];
            st.y = v[1];
            placed = true;
            continue;
        }
        if (v.size() != 3) { file_error(file, n, "a height's line must be z (m above ground), u and v (m/s)"); }
        if (!(v[0] > 0 && v[0] <= kMaxHeight)) { file_error(file, n, "the height must be above 0 and at most 5000 m"); }
        if (!st.z.empty() && !(v[0] > st.z.back())) { file_error(file, n, "the heights must increase"); }
        if (std::abs(v[1]) > kMaxWind || std::abs(v[2]) > kMaxWind) { file_error(file, n, "u and v must be from -150 to 150 m/s"); }
        st.z.push_back(v[0]);
        st.u.push_back(v[1]);
        st.v.push_back(v[2]);
    }
    if (st.z.empty()) { file_error(file, 0, "no height"); }
    return st;
}

Station read_station (const std::string& file)
{
    int exists = 0;
    if (amrex::ParallelDescriptor::IOProcessor()) { exists = std::filesystem::is_regular_file(file) ? 1 : 0; }
    amrex::ParallelDescriptor::Bcast(&exists, 1, amrex::ParallelDescriptor::IOProcessorNumber());
    if (exists == 0) { file_error(file, 0, "no such file"); }
    amrex::Vector<char> text;
    amrex::ParallelDescriptor::ReadAndBcastFile(file, text);
    // Null characters at the end are the buffer's: one is always added, and on Windows one more for each line that ends
    // in CR LF. Any other is the file's own and stops the run as a word that is no number.
    std::string content(text.begin(), text.end());
    content.erase(content.find_last_not_of('\0') + 1);
    return parse_station(file, content);
}

std::vector<std::string> check_places (const std::vector<Station>& stations, const amrex::Array<amrex::Real, 3>& prob_lo,
                                       const amrex::Array<amrex::Real, 3>& prob_hi)
{
    std::vector<std::string> err;
    for (std::size_t n = 0; n < stations.size(); ++n) {
        const auto& s = stations[n];
        if (s.x < prob_lo[0] || s.x > prob_hi[0] || s.y < prob_lo[1] || s.y > prob_hi[1]) {
            err.emplace_back("mast.profile_files: " + s.file + ": the station is outside the domain");
        }
        for (std::size_t m = 0; m < n; ++m) {
            if (stations[m].x == s.x && stations[m].y == s.y) {
                err.emplace_back("mast.profile_files: " + stations[m].file + " and " + s.file
                                 + " are at the same place; give their heights in one file");
            }
        }
    }
    return err;
}

} // namespace mast

MastRelaxationOptions read_mast_options ()
{
    MastRelaxationOptions opt;
    amrex::ParmParse pp("mast");
    for (const char* key : {"profile_files", "time_scale", "horizontal_radius", "vertical_radius"}) {
        if (pp.contains(key)) { opt.given.emplace_back(key); }
    }
    pp.queryarr("profile_files", opt.files);
    pp.query("time_scale", opt.time_scale);
    pp.query("horizontal_radius", opt.horizontal_radius);
    pp.query("vertical_radius", opt.vertical_radius);
    return opt;
}

void read_stations (MastRelaxationOptions& opt)
{
    opt.stations.clear();
    for (const auto& f : opt.files) { opt.stations.push_back(mast::read_station(f)); }
}

std::vector<std::string> check_mast_options (const MastRelaxationOptions& opt, const MastRelaxationFacts& facts)
{
    std::vector<std::string> err;
    if (!opt.active()) {
        for (const auto& k : opt.given) {
            if (k != "profile_files") { err.emplace_back("mast." + k + " has no effect without mast.profile_files"); }
        }
        return err;
    }
    if (opt.files.size() > static_cast<std::size_t>(mast::kMaxStations)) {
        err.emplace_back("mast.profile_files: at most " + std::to_string(mast::kMaxStations) + " files");
    }
    for (std::size_t n = 0; n < opt.files.size(); ++n) {
        if (opt.files[n].empty()) { err.emplace_back("mast.profile_files: a file's name must not be empty"); }
        if (std::find(opt.files.begin(), opt.files.begin() + static_cast<std::ptrdiff_t>(n), opt.files[n])
            != opt.files.begin() + static_cast<std::ptrdiff_t>(n)) {
            err.emplace_back("mast.profile_files: " + opt.files[n] + " is given twice");
        }
    }
    auto range = [&] (const char* key, amrex::Real v, double lo, double hi) {
        const auto x = static_cast<double>(v);
        if (!(x >= lo && x <= hi)) {
            char b[160];
            std::snprintf(b, sizeof(b), "mast.%s = %g: must be from %g to %g", key, x, lo, hi);
            err.emplace_back(b);
        }
    };
    range("time_scale", opt.time_scale, 1, 1e6);
    range("horizontal_radius", opt.horizontal_radius, 1, 1e6);
    range("vertical_radius", opt.vertical_radius, 1, 1e4);
    if (!facts.solve) { err.emplace_back("mast.profile_files has no effect with steady.stage = none"); }
    if (facts.unsteady) { err.emplace_back("mast.profile_files is not supported with steady.stage = unsteady"); }
    if (facts.nests) { err.emplace_back("mast.profile_files is not supported with nest.names"); }
    if (facts.ground_immersed) {
        err.emplace_back("mast.profile_files is not supported with terrain.representation = " + facts.representation);
    }
    return err;
}

void MastRelaxation::define (const MastRelaxationOptions& opt, const amrex::Geometry& geom, const amrex::MultiFab& z_nd,
                             const amrex::BoxArray& ba, const amrex::DistributionMapping& dm)
{
    std::vector<amrex::Real> x, y, z, vel[2];
    std::vector<int> offset{0};
    for (const auto& s : opt.stations) {
        x.push_back(static_cast<amrex::Real>(s.x));
        y.push_back(static_cast<amrex::Real>(s.y));
        for (std::size_t n = 0; n < s.z.size(); ++n) {
            z.push_back(static_cast<amrex::Real>(s.z[n]));
            vel[0].push_back(static_cast<amrex::Real>(s.u[n]));
            vel[1].push_back(static_cast<amrex::Real>(s.v[n]));
        }
        offset.push_back(static_cast<int>(z.size()));
    }
    amrex::Gpu::DeviceVector<amrex::Real> dxs(x.size()), dys(y.size()), dz(z.size()), dvel(z.size());
    amrex::Gpu::DeviceVector<int> doff(offset.size());
    amrex::Gpu::copy(amrex::Gpu::hostToDevice, x.begin(), x.end(), dxs.begin());
    amrex::Gpu::copy(amrex::Gpu::hostToDevice, y.begin(), y.end(), dys.begin());
    amrex::Gpu::copy(amrex::Gpu::hostToDevice, z.begin(), z.end(), dz.begin());
    amrex::Gpu::copy(amrex::Gpu::hostToDevice, offset.begin(), offset.end(), doff.begin());
    const Weights w{1 / (opt.horizontal_radius * opt.horizontal_radius), 1 / (opt.vertical_radius * opt.vertical_radius),
                    1 / opt.time_scale, geom.isPeriodic(0) ? geom.ProbLength(0) : amrex::Real(0),
                    geom.isPeriodic(1) ? geom.ProbLength(1) : amrex::Real(0)};
    m_largest.assign(opt.stations.size(), amrex::Real(0));
    m_lowest = std::numeric_limits<amrex::Real>::max();
    for (int d = 0; d < 2; ++d) {
        amrex::Gpu::copy(amrex::Gpu::hostToDevice, vel[d].begin(), vel[d].end(), dvel.begin());
        const StationView st{dxs.data(), dys.data(), doff.data(), dz.data(), dvel.data(), static_cast<int>(opt.stations.size())};
        auto& f = m_field[static_cast<std::size_t>(d)];
        f.define(amrex::convert(ba, amrex::IntVect::TheDimensionVector(d)), dm, 2, 0);
        if (d == 0) { mast_detail::fill<stencil::XF>(st, w, geom, z_nd, f); } else { mast_detail::fill<stencil::YF>(st, w, geom, z_nd, f); }
        // The two copies of a face on a periodic seam are one unknown: the same bits in both.
        f.OverrideSync(geom.periodicity());
        for (std::size_t s = 0; s < opt.stations.size(); ++s) {
            const StationView one{st.x + s, st.y + s, st.offset + s, st.z, st.vel, 1};
            const auto r = (d == 0) ? mast_detail::reach<stencil::XF>(one, w, geom, z_nd, f) : mast_detail::reach<stencil::YF>(one, w, geom, z_nd, f);
            m_largest[s] = amrex::max(m_largest[s], amrex::get<0>(r));
            m_lowest = amrex::min(m_lowest, amrex::get<1>(r));
        }
        amrex::Gpu::streamSynchronize();   // before dvel is written again or freed
    }
    amrex::ParallelDescriptor::ReduceRealMax(m_largest.data(), static_cast<int>(m_largest.size()));
    amrex::ParallelDescriptor::ReduceRealMin(m_lowest);
}

void MastRelaxation::report (const MastRelaxationOptions& opt, const std::string& label, bool finest) const
{
    amrex::Print() << "steer: " << label << "mast: u and v relax towards measured profiles over " << opt.time_scale << " s, radii "
                   << opt.horizontal_radius << " m and " << opt.vertical_radius << " m\n";
    for (std::size_t n = 0; n < opt.stations.size(); ++n) {
        const auto& s = opt.stations[n];
        amrex::Print() << "steer: " << label << "mast.profile_files: " << s.file << " at (" << s.x << ", " << s.y << ") m, heights "
                       << s.z.front() << " to " << s.z.back() << " m above the ground (" << s.z.size() << "), largest weight on this mesh "
                       << m_largest[n] << "\n";
        if (finest && !(m_largest[n] > 0)) {
            file_error(s.file, 0, "the station reaches no point of the mesh; raise mast.horizontal_radius or "
                                  "mast.vertical_radius, or remove the file");
        }
        if (finest && s.z.front() > 2 * static_cast<double>(m_lowest)) {
            amrex::Print() << "steer: NOTE: " << s.file << ": the lowest points of the mesh are " << m_lowest
                           << " m above the ground; below " << s.z.front() << " m they relax towards the wind measured at "
                           << s.z.front() << " m, which is above the wind near the ground. A smaller mast.vertical_radius weakens this\n";
        }
    }
}

void MastRelaxation::add (const State& q, ResidualFields& R) const
{
    mast_detail::add_source(m_field[0], q.u, R.u);
    mast_detail::add_source(m_field[1], q.v, R.v);
}

void MastRelaxation::add_to_implicit (int d, amrex::MultiFab& A) const
{
    amrex::MultiFab::Add(A, m_field[static_cast<std::size_t>(d)], 0, coef_P, 1, 0);
}

} // namespace steer
