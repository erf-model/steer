#include "SlopeWind.H"

#include "Heights_K.H"
#include "MassFlux_K.H"

#include <AMReX_GpuContainers.H>
#include <AMReX_GpuDevice.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Print.H>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>

namespace steer {

namespace {

const char* const kRecord = "SlopeWind";

//! The layer of a column: the depth and one velocity component, the column index clamped or wrapped.
struct LayerView
{
    amrex::Real const* v;
    int ilo, jlo, nx, ny;
    bool px, py;
    amrex::Long n;
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    amrex::Real operator() (int c, int i, int j) const noexcept
    {
        i -= ilo;
        j -= jlo;
        i = px ? ((i % nx) + nx) % nx : amrex::max(0, amrex::min(nx - 1, i));
        j = py ? ((j % ny) + ny) % ny : amrex::max(0, amrex::min(ny - 1, j));
        return v[c * n + static_cast<amrex::Long>(j) * nx + i];
    }
};

//! The added velocity at the points of type T (XF or YF) of add, ghost layer included: comp 1 (u_s) or 2 (v_s).
template <int T>
void fill_addition (amrex::MultiFab& add, int comp, const LayerView& layer, const amrex::MultiFab& z_nd, int klo, int khi)
{
    using namespace stencil;
    constexpr int di = (T == XF) ? 1 : 0, dj = (T == YF) ? 1 : 0;
    for (amrex::MFIter mfi(add, false); mfi.isValid(); ++mfi) {
        const auto a = add.array(mfi);
        const auto za = z_nd.const_array(mfi);
        const NodeZ z{za, amrex::lbound(za), amrex::ubound(za)};
        amrex::ParallelFor(mfi.fabbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            if (k > khi) { a(i, j, k) = 0; return; }
            const int kc = amrex::max(k, klo);   // the row below the ground: the first layer's
            const int i1 = i + dj, j1 = j + di;  // the face's other node
            const amrex::Real half = amrex::Real(0.5);
            const amrex::Real ground = half * (z.ground(i, j, klo) + z.ground(i1, j1, klo));
            const amrex::Real lo = half * (z(i, j, kc) + z(i1, j1, kc)) - ground;
            const amrex::Real hi = half * (z(i, j, kc + 1) + z(i1, j1, kc + 1)) - ground;
            amrex::Real sum = 0;
            for (int s = 0; s < 2; ++s) {
                const int ic = i - s * di, jc = j - s * dj;
                const amrex::Real f = amrex::max(amrex::Real(0), amrex::min(amrex::Real(1), (layer(0, ic, jc) - lo) / (hi - lo)));
                sum += f * layer(comp, ic, jc);
            }
            a(i, j, k) = half * sum;
        });
    }
}

//! Nothing is added to the velocity normal to a lateral wall (dir 0: u, 1: v), on the wall itself.
void clear_walls (amrex::MultiFab& add, int dir, const PoissonBC& faces, const amrex::Geometry& geom)
{
    const amrex::Box dom = amrex::convert(geom.Domain(), add.ixType());
    for (amrex::MFIter mfi(add, false); mfi.isValid(); ++mfi) {
        for (const int side : {0, 1}) {
            if (faces.face[dir + 3 * side] != PoissonFace::neumann) { continue; }
            const int at = side == 0 ? dom.smallEnd(dir) : dom.bigEnd(dir);
            amrex::Box wall = mfi.fabbox();
            if (at < wall.smallEnd(dir) || at > wall.bigEnd(dir)) { continue; }
            wall.setRange(dir, at, 1);
            add[mfi].setVal<amrex::RunOn::Device>(amrex::Real(0), wall, 0, 1);
        }
    }
}

//! The ghost cells of u or v past the domain's faces: the nearest valid value (the images are filled first).
void zero_gradient_ghosts (amrex::MultiFab& mf, const amrex::Geometry& geom)
{
    mf.FillBoundary(geom.periodicity());
    const amrex::Box dom = amrex::convert(geom.Domain(), mf.ixType());
    const bool px = geom.isPeriodic(0), py = geom.isPeriodic(1);
    for (amrex::MFIter mfi(mf, false); mfi.isValid(); ++mfi) {
        const auto a = mf.array(mfi);
        const amrex::Box b = mfi.fabbox();
        const auto lo = amrex::lbound(dom), hi = amrex::ubound(dom);
        for (int d = 0; d < 3; ++d) {
            if ((d == 0 && px) || (d == 1 && py)) { continue; }
            // One direction after the other, over the whole box: a corner takes a value filled before it.
            amrex::Box below = b, above = b;
            below.setBig(d, dom.smallEnd(d) - 1);
            above.setSmall(d, dom.bigEnd(d) + 1);
            for (const amrex::Box& g : {below, above}) {
                if (!g.ok()) { continue; }
                amrex::ParallelFor(g, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    const int ii = d == 0 ? amrex::max(lo.x, amrex::min(hi.x, i)) : i;
                    const int jj = d == 1 ? amrex::max(lo.y, amrex::min(hi.y, j)) : j;
                    const int kk = d == 2 ? amrex::max(lo.z, amrex::min(hi.z, k)) : k;
                    a(i, j, k) = a(ii, jj, kk);
                });
            }
        }
    }
}

//! w on the faces of the ground, k = klo: a += s b there.
void add_ground_faces (amrex::MultiFab& a, const amrex::MultiFab& b, amrex::Real s, int klo)
{
    for (amrex::MFIter mfi(a, false); mfi.isValid(); ++mfi) {
        amrex::Box ground = mfi.validbox();
        ground.setRange(2, klo, 1);
        a[mfi].saxpy<amrex::RunOn::Device>(s, b[mfi], ground, ground, 0, 0, 1);
    }
}

} // namespace

std::vector<std::string> check_slope_wind (const SlopeWindFacts& f)
{
    std::vector<std::string> err;
    if (!f.given) { return err; }
    const std::string key = "init.slope_wind_file ";
    if (f.file.empty()) { err.emplace_back(key + "must name a file"); }
    if (f.nest_guess || f.nest_faces) {
        err.emplace_back(key + "is not supported with init.first_guess = nest or a nest face yet");
    } else if (!f.first_guess && !f.restart) {
        err.emplace_back(key + "has no effect without a wind to add to: init.first_guess = profile or column, or io.restart");
    }
    if (f.solve) {
        err.emplace_back(key + "needs steady.stage = none (the momentum equations hold no force for the added wind, so a "
                               "solve would remove it): run the solve first, then restart its checkpoint with this key");
    }
    if (!f.projection) { err.emplace_back(key + "needs init.projection = 1 (the added wind does not conserve mass by itself)"); }
    if (f.restart && f.column_inflow) {
        err.emplace_back(key + "on a restart takes only the types of the lateral faces: leave out bc.inflow_profile = column");
    }
    if (f.immersed_ground) { err.emplace_back(key + "is not supported with an immersed ground yet (terrain.representation)"); }
    if (f.buildings) { err.emplace_back(key + "is not supported with buildings.type yet"); }
    if (f.canopy) { err.emplace_back(key + "is not supported with canopy.type yet"); }
    if (f.pv) { err.emplace_back(key + "is not supported with pv.type yet"); }
    return err;
}

std::string read_slope_wind_file (const std::string& file, const amrex::Box& domain, std::vector<double>& values)
{
    values.clear();
    {   // The file is little-endian and read as it is.
        const std::uint32_t one = 1;
        unsigned char first = 0;
        std::memcpy(&first, &one, 1);
        if (first != 1) { amrex::Abort("steer: init.slope_wind_file is not supported on a big-endian host"); }
    }
    std::ifstream in(file, std::ios::binary);
    if (!in) { return "cannot be opened"; }
    std::int32_t head[2] = {0, 0};
    in.read(reinterpret_cast<char*>(head), sizeof(head));
    if (in.gcount() != static_cast<std::streamsize>(sizeof(head))) { return "is shorter than its header (2 int32: nx ny)"; }
    if (head[0] != domain.length(0) || head[1] != domain.length(1)) {
        return "is for " + std::to_string(head[0]) + " x " + std::to_string(head[1]) + " columns; the mesh has "
               + std::to_string(domain.length(0)) + " x " + std::to_string(domain.length(1));
    }
    const std::size_t n = static_cast<std::size_t>(domain.length(0)) * static_cast<std::size_t>(domain.length(1));
    values.resize(3 * n);
    const auto bytes = static_cast<std::streamsize>(3 * n * sizeof(double));
    in.read(reinterpret_cast<char*>(values.data()), bytes);
    std::string bad;
    if (in.gcount() != bytes) {
        bad = "is too short: it must hold 3 nx ny float64 after the header";
    } else if (in.peek() != std::ifstream::traits_type::eof()) {
        bad = "is too long: it must hold 3 nx ny float64 after the header";
    }
    for (std::size_t m = 0; bad.empty() && m < 3 * n; ++m) {
        // The bits are tested, not the value: a comparison with a signalling NaN would trap.
        std::uint64_t b = 0;
        std::memcpy(&b, &values[m], sizeof(b));
        if ((b & 0x7ff0000000000000ULL) == 0x7ff0000000000000ULL) {
            bad = "holds a value that is not finite";
        } else if (m < n && values[m] < 0) {
            bad = "holds a negative depth";
        } else if (m < n && values[m] > kMaxSlopeWindDepth) {
            bad = "holds a depth above 10000 m";
        } else if (m >= n && std::abs(values[m]) > kMaxSlopeWindSpeed) {
            bad = "holds a velocity component above 50 m/s in size";
        }
    }
    if (!bad.empty()) { values.clear(); }
    return bad;
}

void add_slope_wind (const std::vector<double>& values, const amrex::Geometry& geom, const PoissonBC& faces, State& q)
{
    const amrex::Box dom = geom.Domain();
    const amrex::Long n = static_cast<amrex::Long>(dom.length(0)) * dom.length(1);
    if (static_cast<amrex::Long>(values.size()) != 3 * n) {
        amrex::Abort("steer: add_slope_wind: values must hold 3 nx ny numbers");
    }
    amrex::Gpu::DeviceVector<amrex::Real> dv(values.size());
    {
        amrex::Gpu::PinnedVector<amrex::Real> hv(values.size());
        for (std::size_t m = 0; m < values.size(); ++m) { hv[m] = static_cast<amrex::Real>(values[m]); }
        amrex::Gpu::copyAsync(amrex::Gpu::hostToDevice, hv.begin(), hv.end(), dv.begin());
        amrex::Gpu::streamSynchronize();
    }
    const LayerView layer{dv.data(), dom.smallEnd(0), dom.smallEnd(1), dom.length(0), dom.length(1),
                          geom.isPeriodic(0), geom.isPeriodic(1), n};
    const int klo = dom.smallEnd(2), khi = dom.bigEnd(2);
    amrex::MultiFab du(q.u.boxArray(), q.u.DistributionMap(), 1, 1), dv_(q.v.boxArray(), q.v.DistributionMap(), 1, 1);
    fill_addition<stencil::XF>(du, 1, layer, q.z_phys_nd, klo, khi);
    fill_addition<stencil::YF>(dv_, 2, layer, q.z_phys_nd, klo, khi);
    clear_walls(du, 0, faces, geom);
    clear_walls(dv_, 1, faces, geom);
    amrex::MultiFab::Add(q.u, du, 0, 0, 1, 1);
    amrex::MultiFab::Add(q.v, dv_, 0, 0, 1, 1);
    const auto dxinv = geom.InvCellSizeArray();
    for (amrex::MFIter mfi(q.w, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const auto w = q.w.array(mfi);
        const auto a = du.const_array(mfi);
        const auto b = dv_.const_array(mfi);
        const auto z = q.z_phys_nd.const_array(mfi);
        amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            w(i, j, k) += massflux::no_flux_w(z, a, b, i, j, k, dxinv[0], dxinv[1]);
        });
    }
    amrex::Gpu::streamSynchronize();   // the device table goes out of scope
}

InitResult apply_slope_wind (const InitOptions& opt, const BoundaryInputs& bc, const PoissonOptions& popt, const Mesh& mesh,
                             const amrex::Geometry& geom, bool restart, State& q)
{
    std::vector<double> values;
    const std::string err = read_slope_wind_file(opt.slope_wind_file, geom.Domain(), values);
    if (!err.empty()) { amrex::Abort("steer: init.slope_wind_file = " + opt.slope_wind_file + " " + err); }
    // The ground faces' w carries no flux for u and v at the ground, which depend on the row below it. The solve took
    // that row from the log law, the adjustment takes the first layer's (zero gradient): the difference of the two w is
    // kept here and given back at the end, so that with no layer the checkpoint's w stays.
    const int klo = geom.Domain().smallEnd(2);
    amrex::MultiFab ground_w;
    if (restart) {
        ground_w.define(q.w.boxArray(), q.w.DistributionMap(), 1, 0);
        amrex::MultiFab::Copy(ground_w, q.w, 0, 0, 1, 0);
        zero_gradient_ghosts(q.u, geom);
        zero_gradient_ghosts(q.v, geom);
        zero_ground_flux(q, mesh, geom);
        add_ground_faces(ground_w, q.w, amrex::Real(-1), klo);
    }
    const std::size_t n = values.size() / 3;
    double depth = 0, speed = 0;
    std::size_t blowing = 0;
    for (std::size_t m = 0; m < n; ++m) {
        const double s = std::hypot(values[n + m], values[2 * n + m]);
        if (values[m] > 0 && s > 0) {
            ++blowing;
            depth = std::max(depth, values[m]);
            speed = std::max(speed, s);
        }
    }
    add_slope_wind(values, geom, initializer_poisson_bc(bc, geom), q);
    char line[300];
    std::snprintf(line, sizeof(line), "steer: init.slope_wind_file = %s: a layer in %lld of %lld columns, up to %.4g m deep "
                  "and %.4g m/s (horizontal), added to the %s\n", opt.slope_wind_file.substr(0, 100).c_str(),
                  static_cast<long long>(blowing), static_cast<long long>(n), depth, speed,
                  restart ? "checkpoint's wind" : "first guess");
    amrex::Print() << line;
    const InitResult r = correct_initial_state(opt, bc, popt, mesh, geom, q);
    if (restart) { add_ground_faces(q.w, ground_w, amrex::Real(1), klo); }
    return r;
}

void write_slope_wind_checkpoint (const std::string& dir, bool added)
{
    if (!added) { return; }
    if (amrex::ParallelDescriptor::IOProcessor()) {
        const std::string name = dir + "/" + kRecord;
        std::ofstream os(name);
        if (!os.good()) { amrex::FileOpenFailed(name); }
        os << "STEER_slope_wind 1\n";
    }
    amrex::ParallelDescriptor::Barrier();
}

bool has_slope_wind (const std::string& dir)
{
    int found = 0;
    if (amrex::ParallelDescriptor::IOProcessor()) { found = std::ifstream(dir + "/" + kRecord).good() ? 1 : 0; }
    amrex::ParallelDescriptor::Bcast(&found, 1, amrex::ParallelDescriptor::IOProcessorNumber());
    return found != 0;
}

} // namespace steer
