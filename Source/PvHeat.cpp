#include "PvHeat.H"

#include "BuildingTheta.H"   // close_scalar_fluxes, close_scalar_couplings
#include "ERF_Constants.H"   // Cp_d
#include "ImplicitOperator.H"

#include <AMReX_GpuAtomic.H>
#include <AMReX_GpuContainers.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParallelReduce.H>

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>

namespace steer {

double pv_balance_temperature (const PvTableSums& s, double absorbed, double emissivity, double rho_cp, int* iters)
{
    const double ta = s.area_theta / s.area;
    const double c4 = 2 * emissivity * kStefanBoltzmann * s.area;
    // f(T) = rho_cp (Lambda T - S) + c4 (T^4 - Ta^4) - absorbed A: increasing and convex for T > 0, so Newton's method
    // converges from any start: from the left one step lands at or right of the root, and from there the iterates fall
    // to it. The start is the smaller of the roots with convection alone and with longwave alone (the latter far
    // closer where the exchange is weak).
    auto f = [&] (double t) { return rho_cp * (s.lambda_v * t - s.lambda_v_theta) + c4 * (t * t * t * t - ta * ta * ta * ta) - absorbed * s.area; };
    double t = (s.lambda_v_theta + absorbed * s.area / rho_cp) / s.lambda_v;
    if (c4 > 0) { t = std::min(t, std::pow(absorbed * s.area / c4 + ta * ta * ta * ta, 0.25)); }
    for (int n = 1; n <= 100; ++n) {
        const double fp = rho_cp * s.lambda_v + 4 * c4 * t * t * t;
        const double dt = f(t) / fp;
        t -= dt;
        if (std::abs(dt) <= 4 * std::numeric_limits<double>::epsilon() * std::abs(t)) {
            if (iters != nullptr) { *iters = n; }
            return t;
        }
    }
    if (iters != nullptr) { *iters = 100; }
    return std::numeric_limits<double>::quiet_NaN();
}

namespace {

//! Per table, from the cells with a panel (valid cells, so each once): lambda V, lambda V theta, A, A theta,
//! lambda V theta_p and A theta_p from tp (theta itself when tp is null: the last two are then not used). Collective.
//! 6 values per table. One kernel, no branch on tp inside it (nvcc refuses a first capture in an if constexpr).
std::vector<double> table_sums (const PvForcing& f, const amrex::MultiFab& detJ, const amrex::Geometry& geom,
                                const amrex::MultiFab& theta, const amrex::MultiFab* tp)
{
    const PvArray& pv = f.geometry();
    const int nt = pv.table_count();
    constexpr int nc = 6;
    const amrex::MultiFab& tpf = tp != nullptr ? *tp : theta;
    amrex::Gpu::DeviceVector<double> dacc(static_cast<std::size_t>(nc * nt), 0.0);
    double* acc = dacc.data();
    const auto dx = geom.CellSizeArray();
    const double cell = static_cast<double>(dx[0] * dx[1] * dx[2]);
    for (amrex::MFIter mfi(theta, false); mfi.isValid(); ++mfi) {
        const auto c = pv.cells().const_array(mfi);
        const auto ct = pv.cell_table().const_array(mfi);
        const auto r = f.rate().const_array(mfi);
        const auto J = detJ.const_array(mfi);
        const auto t = theta.const_array(mfi);
        const auto p = tpf.const_array(mfi);
        amrex::ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const int m = static_cast<int>(ct(i, j, k));
            if (m < 0 || !(c(i, j, k, kPvArea) > amrex::Real(0))) { return; }
            const double lv = static_cast<double>(r(i, j, k, kPvHeatRate)) * static_cast<double>(J(i, j, k)) * cell;
            const double a = static_cast<double>(c(i, j, k, kPvArea));
            const double th = static_cast<double>(t(i, j, k));
            double* s = acc + nc * m;
            amrex::HostDevice::Atomic::Add(s, lv);
            amrex::HostDevice::Atomic::Add(s + 1, lv * th);
            amrex::HostDevice::Atomic::Add(s + 2, a);
            amrex::HostDevice::Atomic::Add(s + 3, a * th);
            const double q = static_cast<double>(p(i, j, k));
            amrex::HostDevice::Atomic::Add(s + 4, lv * q);
            amrex::HostDevice::Atomic::Add(s + 5, a * q);
        });
    }
    std::vector<double> host(static_cast<std::size_t>(nc * nt));
    amrex::Gpu::copy(amrex::Gpu::deviceToHost, dacc.begin(), dacc.end(), host.begin());
    amrex::Gpu::streamSynchronize();
    amrex::ParallelAllReduce::Sum(host.data(), static_cast<int>(host.size()), amrex::ParallelDescriptor::Communicator());
    return host;
}

} // namespace

void PvHeat::build (const PvForcing& f, const PvOptions& opt, const amrex::Geometry& geom, const amrex::MultiFab& z_nd,
                    const amrex::MultiFab& detJ, const ReferenceProfile& ref)
{
    if (!f.active()) { amrex::Abort("steer: PvHeat::build needs the panels' momentum terms"); }
    if (opt.theta_mode() == PvThetaMode::none) { amrex::Abort("steer: PvHeat::build with pv.theta_mode = none"); }
    m_f = &f;
    m_detJ = &detJ;
    m_geom = geom;
    m_mode = opt.theta_mode();
    m_absorbed = (opt.absorptance - opt.efficiency) * opt.poa_irradiance;
    m_emissivity = opt.emissivity;
    m_rho_cp = opt.air_density * static_cast<double>(Cp_d);
    const amrex::MultiFab& cells = f.geometry().cells();
    m_tp.define(cells.boxArray(), cells.DistributionMap(), 1, 0);
    m_tp.setVal(0.0);
    if (m_mode == PvThetaMode::fixed) {
        m_tp.setVal(static_cast<amrex::Real>(opt.theta_panel));
    } else if (m_mode == PvThetaMode::ambient) {
        amrex::MultiFab ref_cells(cells.boxArray(), cells.DistributionMap(), 1, 1);
        fill_theta_ref(ref, z_nd, ref_cells);
        amrex::MultiFab::Copy(m_tp, ref_cells, 0, 0, 1, 0);
    } else {
        m_T.assign(static_cast<std::size_t>(f.geometry().table_count()), 0.0);
    }
}

void PvHeat::update (const amrex::MultiFab& theta)
{
    if (m_mode != PvThetaMode::energy_balance) { return; }
    check_layout(theta, "update");
    const PvArray& pv = m_f->geometry();
    const std::vector<double> s = table_sums(*m_f, *m_detJ, m_geom, theta, nullptr);
    const int nt = pv.table_count();
    for (int t = 0; t < nt; ++t) {
        const PvTableSums ts{s[static_cast<std::size_t>(6 * t)], s[static_cast<std::size_t>(6 * t + 1)],
                             s[static_cast<std::size_t>(6 * t + 2)], s[static_cast<std::size_t>(6 * t + 3)]};
        // A table holds no cell only if every cell it passes through belongs to another table (cell_table): it then
        // has no balance of its own.
        if (!(ts.area > 0)) { m_T[static_cast<std::size_t>(t)] = 0; continue; }
        const double temp = pv_balance_temperature(ts, m_absorbed, m_emissivity, m_rho_cp);
        if (!std::isfinite(temp) || !(temp > 0)) {
            amrex::Abort("steer: pv.theta_mode = energy_balance: no panel temperature for table " + std::to_string(t + 1)
                         + " (heat rate sum " + std::to_string(ts.lambda_v) + " m^3/s, area " + std::to_string(ts.area)
                         + " m^2, mean air theta " + std::to_string(ts.area_theta / ts.area) + " K)");
        }
        m_T[static_cast<std::size_t>(t)] = temp;
    }
    amrex::Gpu::DeviceVector<double> dT(m_T.size());
    amrex::Gpu::copy(amrex::Gpu::hostToDevice, m_T.begin(), m_T.end(), dT.begin());
    const double* T = dT.data();
    for (amrex::MFIter mfi(m_tp, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const auto p = m_tp.array(mfi);
        const auto ct = pv.cell_table().const_array(mfi);
        amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const int m = static_cast<int>(ct(i, j, k));
            p(i, j, k) = m >= 0 ? static_cast<amrex::Real>(T[m]) : amrex::Real(0);
        });
    }
    // dT goes out of scope here: the kernels that read it finish first.
    amrex::Gpu::streamSynchronize();
}

void PvHeat::check_layout (const amrex::MultiFab& field, const char* where) const
{
    if (field.boxArray() != m_tp.boxArray() || field.DistributionMap() != m_tp.DistributionMap()) {
        amrex::Abort(std::string("steer: PvHeat::") + where + ": the field is not on the panels' cells");
    }
}

void PvHeat::close_fluxes (const amrex::Array<const amrex::MultiFab*, AMREX_SPACEDIM>& open,
                           amrex::Array<amrex::MultiFab, AMREX_SPACEDIM>& Gt) const
{
    close_scalar_fluxes(open, Gt);
}

void PvHeat::add_exchange (const amrex::MultiFab& theta, amrex::MultiFab& Rt) const
{
    check_layout(theta, "add_exchange");
    check_layout(Rt, "add_exchange");
    const amrex::MultiFab& rate = m_f->rate();
    for (amrex::MFIter mfi(Rt, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const auto r = Rt.array(mfi);
        const auto t = theta.const_array(mfi);
        const auto p = m_tp.const_array(mfi);
        const auto l = rate.const_array(mfi);
        // lambda is 0 in the cells without a panel (PvForcing::update).
        amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const amrex::Real lam = l(i, j, k, kPvHeatRate);
            if (lam > amrex::Real(0)) { r(i, j, k) += lam * (t(i, j, k) - p(i, j, k)); }
        });
    }
}

void PvHeat::add_to_implicit (const amrex::Array<const amrex::MultiFab*, AMREX_SPACEDIM>& open, amrex::MultiFab& A) const
{
    check_layout(A, "add_to_implicit");
    close_scalar_couplings(open, A);
    const amrex::MultiFab& rate = m_f->rate();
    for (amrex::MFIter mfi(A, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const auto a = A.array(mfi);
        const auto l = rate.const_array(mfi);
        amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            a(i, j, k, coef_P) += l(i, j, k, kPvHeatRate);
        });
    }
}

std::vector<PvTableHeat> PvHeat::table_heat (const amrex::MultiFab& theta) const
{
    check_layout(theta, "table_heat");
    const std::vector<double> s = table_sums(*m_f, *m_detJ, m_geom, theta, &m_tp);
    const int nt = m_f->geometry().table_count();
    std::vector<PvTableHeat> out(static_cast<std::size_t>(nt));
    for (int t = 0; t < nt; ++t) {
        const double* x = s.data() + 6 * t;
        PvTableHeat& h = out[static_cast<std::size_t>(t)];
        h.theta_panel = x[2] > 0 ? x[5] / x[2] : std::numeric_limits<double>::quiet_NaN();
        h.heat = m_rho_cp * (x[4] - x[1]);
    }
    return out;
}

} // namespace steer
