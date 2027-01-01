#include "ConvectiveLength.H"

#include "GroundHeatFlux.H"

#include <AMReX_GpuDevice.H>
#include <AMReX_MFIter.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Reduce.H>

#include <sstream>

namespace steer {

void fill_fraction_cap (const amrex::MultiFab& zi, const amrex::MultiFab& q, amrex::Real l0, amrex::Real fraction,
                        int klo, amrex::MultiFab& cap)
{
    const int ng = cap.nGrow();
    for (amrex::MFIter mfi(cap, false); mfi.isValid(); ++mfi) {
        amrex::Box bx = mfi.validbox();
        bx.grow(0, ng);
        bx.grow(1, ng);
        const auto lm = cap.array(mfi);
        const auto za = zi.const_array(mfi);
        const auto qa = q.const_array(mfi);
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            // A column without a depth (zi <= 0) keeps l0 through the max of fraction_cap.
            if (qa(i, j, klo) > 0) { lm(i, j, k) = convective::fraction_cap(l0, fraction, za(i, j, klo)); }
        });
    }
}

void fill_balance (const amrex::MultiFab& zi, const amrex::MultiFab& q, const amrex::MultiFab& dist, amrex::Real l0,
                   amrex::Real g_theta, amrex::Real kappa, amrex::Real cratio, amrex::Real c1, int klo, amrex::MultiFab& cap,
                   amrex::MultiFab& production)
{
    const int ng = cap.nGrow();
    for (amrex::MFIter mfi(cap, false); mfi.isValid(); ++mfi) {
        amrex::Box bx = mfi.validbox();
        bx.grow(0, ng);
        bx.grow(1, ng);
        const amrex::Box vb = mfi.validbox();
        const auto lm = cap.array(mfi);
        const auto pr = production.array(mfi);
        const auto za = zi.const_array(mfi);
        const auto qa = q.const_array(mfi);
        const auto d = dist.const_array(mfi);
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const amrex::Real z = d(i, j, k);
            const amrex::Real h = za(i, j, klo);
            if (!(qa(i, j, klo) > 0) || !(h > 0) || !(z > 0) || z >= h) { return; }
            const convective::Balance b = convective::balance(z, h, qa(i, j, klo), g_theta, kappa, cratio, l0, c1);
            lm(i, j, k) = b.cap;
            if (vb.contains(i, j, k)) { pr(i, j, k) = b.production; }
        });
    }
}

namespace convective {

std::vector<std::string> check_setup (const SetupFacts& f)
{
    std::vector<std::string> err;
    if (f.mode == ConvectiveMode::none) { return err; }
    const std::string what = "turb.convective = " + std::string(f.mode == ConvectiveMode::zi_fraction ? "zi_fraction" : "zi_balance");
    if (!f.heat_flux_surface) {
        err.emplace_back(what + " needs bc.zlo = surface_layer with bc.surface_stability = heat_flux, obukhov_length or surface_temperature (the ground's heat flux)");
    }
    if (!f.theta_frozen) {
        err.emplace_back(what + " needs simplec.theta = frozen or frozen_buoyant (with theta solved the closure's own buoyant production acts)");
    }
    // isnan first: the ordered comparison traps on NaN.
    if (std::isnan(f.gravity) || !(f.gravity > 0)) {
        err.emplace_back(what + " needs forcing.gravity > 0 (the convective velocity scale)");
    }
    return err;
}

} // namespace convective

void ConvectiveLength::define (const ClosureOptions& opt, const convective::LevelInputs& in, const amrex::Geometry& geom,
                               const amrex::BoxArray& ba, const amrex::DistributionMapping& dm, const amrex::MultiFab& dist)
{
    if (opt.convective == ConvectiveMode::none) { return; }
    m_l0 = opt.max_geom_lscale;
    read_ground_flux_map(opt.convective_zi_file, "turb.convective_zi_file", in.idw_neighbors, in.idw_power, convective::kMaxZi,
                         "zi", "m", geom, ba, dm, m_zi);
    // The ground's flux on the map's layout: the surface layer's map, or its uniform value.
    m_q.define(m_zi.boxArray(), dm, 1, m_zi.nGrowVect());
    if (in.heat_flux_map != nullptr) {
        amrex::MultiFab::Copy(m_q, *in.heat_flux_map, 0, 0, 1, m_zi.nGrowVect());
    } else {
        m_q.setVal(in.heat_flux);
    }
    m_cap.define(ba, dm, 1, 1);
    m_cap.setVal(m_l0);
    const int klo = geom.Domain().smallEnd(2);
    if (opt.convective == ConvectiveMode::zi_fraction) {
        fill_fraction_cap(m_zi, m_q, m_l0, opt.convective_fraction, klo, m_cap);
    } else {
        m_production.define(ba, dm, 1, 0);
        m_production.setVal(amrex::Real(0));
        fill_balance(m_zi, m_q, dist, m_l0, in.g_theta, opt.kappa, opt.Cmu0 / opt.convective_cmu,
                     convective::velocity_scale_c1(opt.convective_c1, opt.kappa), klo, m_cap, m_production);
    }
}

std::string ConvectiveLength::summary () const
{
    std::ostringstream o;
    // The cap is kNoCap where the length is kappa z: report the largest finite cap.
    amrex::ReduceOps<amrex::ReduceOpMax> rop;
    amrex::ReduceData<amrex::Real> data(rop);
    for (amrex::MFIter mfi(m_cap, false); mfi.isValid(); ++mfi) {
        const auto a = m_cap.const_array(mfi);
        rop.eval(mfi.validbox(), data, [=] AMREX_GPU_DEVICE (int i, int j, int k) -> amrex::GpuTuple<amrex::Real>
        {
            return {a(i, j, k) < convective::kNoCap ? a(i, j, k) : amrex::Real(0)};
        });
    }
    amrex::Real finite_max = amrex::max(m_l0, amrex::get<0>(data.value()));
    amrex::ParallelDescriptor::ReduceRealMax(finite_max);
    o << "length cap " << m_cap.min(0) << " to " << finite_max << " m";
    if (!m_production.empty()) { o << "; added production of k up to " << m_production.max(0) << " m2/s3"; }
    o << "; zi " << m_zi.min(0) << " to " << m_zi.max(0) << " m";
    return o.str();
}

} // namespace steer
