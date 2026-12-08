#include "PvLoads.H"

#include <AMReX_GpuContainers.H>
#include <AMReX_GpuAtomic.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParallelReduce.H>
#include <AMReX_iMultiFab.H>

#include <cmath>
#include <cstdio>
#include <fstream>

namespace steer {

namespace {

std::string exact (double x)
{
    char buf[40];
    std::snprintf(buf, sizeof(buf), "%.17g", x);
    return buf;
}

//! A table's centre and axis, on the device.
struct PvAxis
{
    double b[3];
    double a[3];
};

} // namespace

std::vector<PvTableLoad> pv_table_loads (const PvForcing& f, const Mesh& mesh, const amrex::Geometry& geom,
                                         const amrex::MultiFab& z_nd, const ResidualFields& R, const State& q)
{
    const PvArray& pv = f.geometry();
    const std::vector<PvPanel>& panels = pv.panels();
    const int nt = static_cast<int>(panels.size());
    std::vector<PvAxis> axes(panels.size());
    for (std::size_t m = 0; m < panels.size(); ++m) {
        for (int d = 0; d < 3; ++d) { axes[m].b[d] = panels[m].b[d]; axes[m].a[d] = panels[m].a[d]; }
    }
    amrex::Gpu::DeviceVector<PvAxis> daxes(axes.size());
    amrex::Gpu::copy(amrex::Gpu::hostToDevice, axes.begin(), axes.end(), daxes.begin());
    // Per table: F_x, F_y, F_z, M.
    amrex::Gpu::DeviceVector<double> dacc(static_cast<std::size_t>(4 * nt), 0.0);
    const PvAxis* ax = daxes.data();
    double* acc = dacc.data();

    const auto dx = geom.CellSizeArray();
    const double x0 = static_cast<double>(geom.ProbLo(0)), y0 = static_cast<double>(geom.ProbLo(1));
    const double len[2] = {static_cast<double>(geom.ProbLength(0)), static_cast<double>(geom.ProbLength(1))};
    const bool per[2] = {geom.isPeriodic(0), geom.isPeriodic(1)};
    const int k0 = geom.Domain().smallEnd(2);
    const double cell = static_cast<double>(dx[0] * dx[1] * dx[2]);
    const amrex::MultiFab* Rc[3] = {&R.u, &R.v, &R.w};
    const amrex::MultiFab* qc[3] = {&q.u, &q.v, &q.w};
    const amrex::MultiFab& rate = f.rate();
    const amrex::MultiFab& cells = pv.cells();
    const amrex::MultiFab& ctab = pv.cell_table();
    for (int c = 0; c < 3; ++c) {
        const int di = (c == 0) ? 1 : 0, dj = (c == 1) ? 1 : 0, dk = (c == 2) ? 1 : 0;
        const int nc = kPvNx + c;
        // A face on a box boundary or a periodic image counts once.
        const std::unique_ptr<amrex::iMultiFab> owner = Rc[c]->OwnerMask(geom.periodicity());
        for (amrex::MFIter mfi(*Rc[c], false); mfi.isValid(); ++mfi) {
            const auto r = Rc[c]->const_array(mfi);
            const auto x = qc[c]->const_array(mfi);
            const auto own = owner->const_array(mfi);
            const auto wt = f.weight(c).const_array(mfi);
            const auto bl = pv.blocked(c).const_array(mfi);
            const auto ft = pv.face_table(c).const_array(mfi);
            const auto rt = rate.const_array(mfi);
            const auto n = cells.const_array(mfi);
            const auto ct = ctab.const_array(mfi);
            const auto J = mesh.detJ.const_array(mfi);
            const auto z = z_nd.const_array(mfi);
            amrex::ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                if (own(i, j, k) == 0) { return; }
                const double vol = 0.5 * static_cast<double>(J(i - di, j - dj, k - dk) + J(i, j, k)) * cell;
                // The face's parts: the holding force of a blocked face, and the stress of each of its two cells with
                // the face's weight in that cell (PvForcing::add_sink; 0 on a blocked face and on the ground's w).
                const double hlo = static_cast<double>(pv_face_weight(wt(i, j, k), wt(i - di, j - dj, k - dk)));
                const double hhi = static_cast<double>(pv_face_weight(wt(i, j, k), wt(i + di, j + dj, k + dk)));
                const int tb[3] = {bl(i, j, k) > amrex::Real(0) ? static_cast<int>(ft(i, j, k)) : -1,
                                   static_cast<int>(ct(i - di, j - dj, k - dk)), static_cast<int>(ct(i, j, k))};
                const double val[3] = {
                    -static_cast<double>(r(i, j, k)) * vol,
                    hlo * vol * static_cast<double>(pv_cell_sink(rt(i - di, j - dj, k - dk, kPvRate), n(i - di, j - dj, k - dk, nc),
                                                                 rt(i - di, j - dj, k - dk, kPvNormalSpeed), x(i, j, k))),
                    hhi * vol * static_cast<double>(pv_cell_sink(rt(i, j, k, kPvRate), n(i, j, k, nc), rt(i, j, k, kPvNormalSpeed),
                                                                 x(i, j, k)))};
                // The face's centre in (x, y, eta): the mean of its four nodes' heights above their ground.
                auto eta = [&] (int ii, int jj, int kk) {
                    return static_cast<double>(z(ii, jj, kk)) - static_cast<double>(z(ii, jj, k0));
                };
                double p[3];
                if (c == 0) {
                    p[0] = x0 + i * static_cast<double>(dx[0]);
                    p[1] = y0 + (j + 0.5) * static_cast<double>(dx[1]);
                    p[2] = 0.25 * (eta(i, j, k) + eta(i, j + 1, k) + eta(i, j, k + 1) + eta(i, j + 1, k + 1));
                } else if (c == 1) {
                    p[0] = x0 + (i + 0.5) * static_cast<double>(dx[0]);
                    p[1] = y0 + j * static_cast<double>(dx[1]);
                    p[2] = 0.25 * (eta(i, j, k) + eta(i + 1, j, k) + eta(i, j, k + 1) + eta(i + 1, j, k + 1));
                } else {
                    p[0] = x0 + (i + 0.5) * static_cast<double>(dx[0]);
                    p[1] = y0 + (j + 0.5) * static_cast<double>(dx[1]);
                    p[2] = 0.25 * (eta(i, j, k) + eta(i + 1, j, k) + eta(i, j + 1, k) + eta(i + 1, j + 1, k));
                }
                for (int s = 0; s < 3; ++s) {
                    const int t = tb[s];
                    if (t < 0 || val[s] == 0.0) { continue; }
                    double rr[3] = {p[0] - ax[t].b[0], p[1] - ax[t].b[1], p[2] - ax[t].b[2]};
                    for (int d = 0; d < 2; ++d) {
                        if (per[d]) { rr[d] -= len[d] * std::nearbyint(rr[d] / len[d]); }
                    }
                    // a . (r x F e_c) = F (r x e_c) . a, with r x e_c written out per component.
                    const double cx = (c == 0) ? 0.0 : (c == 1) ? -rr[2] : rr[1];
                    const double cy = (c == 0) ? rr[2] : (c == 1) ? 0.0 : -rr[0];
                    const double cz = (c == 0) ? -rr[1] : (c == 1) ? rr[0] : 0.0;
                    const double m = val[s] * (ax[t].a[0] * cx + ax[t].a[1] * cy + ax[t].a[2] * cz);
                    amrex::HostDevice::Atomic::Add(acc + 4 * t + c, val[s]);
                    amrex::HostDevice::Atomic::Add(acc + 4 * t + 3, m);
                }
            });
        }
        // The owner mask goes out of scope here: the kernels that read it finish first.
        amrex::Gpu::streamSynchronize();
    }
    std::vector<double> host(static_cast<std::size_t>(4 * nt));
    amrex::Gpu::copy(amrex::Gpu::deviceToHost, dacc.begin(), dacc.end(), host.begin());
    amrex::Gpu::streamSynchronize();
    amrex::ParallelAllReduce::Sum(host.data(), static_cast<int>(host.size()), amrex::ParallelDescriptor::Communicator());
    std::vector<PvTableLoad> out(panels.size());
    for (int t = 0; t < nt; ++t) {
        for (int c = 0; c < 3; ++c) { out[static_cast<std::size_t>(t)].F[c] = host[static_cast<std::size_t>(4 * t + c)]; }
        out[static_cast<std::size_t>(t)].moment = host[static_cast<std::size_t>(4 * t + 3)];
    }
    return out;
}

std::array<double, 2> pv_mean_wind_direction (const State& q, const amrex::Geometry& geom)
{
    const double su = static_cast<double>(q.u.sum_unique(0, false, geom.periodicity()));
    const double sv = static_cast<double>(q.v.sum_unique(0, false, geom.periodicity()));
    const double s = std::sqrt(su * su + sv * sv);
    if (!(s > 0)) { return {1.0, 0.0}; }
    return {su / s, sv / s};
}

std::vector<PvTableLoad> PvLoads::evaluate (const State& q, ResidualInputs in, const Mesh& mesh, const amrex::Geometry& geom,
                                            const PvForcing& f)
{
    in.pv_loads = true;
    in.time = nullptr;
    in.defect = nullptr;
    in.relax = nullptr;
    in.inject = nullptr;
    residual(q, in, mesh, geom, m_R, nullptr, nullptr, &m_ws);
    // residual() updated the panels' rates at q (in.pv), which the stress reads.
    return pv_table_loads(f, mesh, geom, q.z_phys_nd, m_R, q);
}

void PvLoads::open (bool heat) const
{
    if (amrex::ParallelDescriptor::IOProcessor()) {
        std::ofstream os(m_file, std::ios::trunc);
        if (!os.good()) { amrex::FileOpenFailed(m_file); }
        os << "table,x,y,Fx,Fy,Fz,drag,lift,moment" << (heat ? ",theta_panel,heat" : "") << "\n";
    }
    amrex::ParallelDescriptor::Barrier();
}

void PvLoads::write (const std::vector<PvTableLoad>& loads, const std::vector<PvPanel>& panels, const std::array<double, 2>& e,
                     const std::vector<PvTableHeat>* heat) const
{
    if (!amrex::ParallelDescriptor::IOProcessor()) { return; }
    if (heat != nullptr && heat->size() != loads.size()) { amrex::Abort("steer: PvLoads::write: one heat entry per table expected"); }
    std::ofstream os(m_file, std::ios::trunc);
    if (!os.good()) { amrex::FileOpenFailed(m_file); }
    os << "table,x,y,Fx,Fy,Fz,drag,lift,moment" << (heat != nullptr ? ",theta_panel,heat" : "") << "\n";
    for (std::size_t t = 0; t < loads.size(); ++t) {
        const PvTableLoad& l = loads[t];
        os << (t + 1) << "," << exact(panels[t].b[0]) << "," << exact(panels[t].b[1]) << "," << exact(l.F[0]) << "," << exact(l.F[1])
           << "," << exact(l.F[2]) << "," << exact(l.F[0] * e[0] + l.F[1] * e[1]) << "," << exact(l.F[2]) << "," << exact(l.moment);
        if (heat != nullptr) { os << "," << exact((*heat)[t].theta_panel) << "," << exact((*heat)[t].heat); }
        os << "\n";
    }
}

} // namespace steer
