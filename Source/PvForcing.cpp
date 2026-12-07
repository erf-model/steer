#include "PvForcing.H"

#include "BuildingForcing.H"   // open_face_mean
#include "ImplicitOperator.H"

#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Print.H>
#include <AMReX_Reduce.H>

#include <cmath>

namespace steer {

void PvForcing::build (const PvArray& pv, const PvOptions& opt, const amrex::Geometry& geom, const amrex::MultiFab& detJ)
{
    if (!pv.active()) { amrex::Abort("steer: PvForcing::build needs the panels' geometry"); }
    if (detJ.nGrow() < 1) { amrex::Abort("steer: PvForcing::build: detJ needs a ghost layer"); }
    m_pv = &pv;
    m_geom = geom;
    m_detJ = &detJ;
    m_z0 = static_cast<amrex::Real>(opt.z0);
    const amrex::MultiFab& cells = pv.cells();
    m_rate.define(cells.boxArray(), cells.DistributionMap(), kNumPvRates, 1);
    m_rate.setVal(0.0);
    // The faces' weights in a cell's speed: 0 on a blocked face (a fixed row, u_d = 0), else 1. One ghost layer:
    // periodic images, else 1 (no panel reaches within a cell of a face that is not periodic).
    for (int d = 0; d < 3; ++d) {
        const amrex::MultiFab& b = pv.blocked(d);
        amrex::MultiFab& wt = m_weight[static_cast<std::size_t>(d)];
        wt.define(b.boxArray(), b.DistributionMap(), 1, 1);
        wt.setVal(1.0);
        amrex::MultiFab::Subtract(wt, b, 0, 0, 1, 0);
        if (d == 2) {
            // The ground's w is a boundary row, not the air's speed: a cell on the ground reads w from its high face
            // only, and gives its stress to that face alone.
            const int kg = geom.Domain().smallEnd(2);
            for (amrex::MFIter mfi(wt, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                const auto a = wt.array(mfi);
                amrex::Box g = mfi.tilebox();
                if (g.smallEnd(2) > kg) { continue; }
                g.setBig(2, kg);
                amrex::ParallelFor(g, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept { a(i, j, k) = 0; });
            }
        }
        wt.FillBoundary(geom.periodicity());
    }
    // The cells with a panel, and those whose half-thickness along the normal is below the law's floor of 10 z0.
    const auto dx = geom.CellSizeArray();
    const amrex::Real floor = amrex::Real(10) * m_z0;
    amrex::ReduceOps<amrex::ReduceOpSum, amrex::ReduceOpSum> op;
    amrex::ReduceData<amrex::Long, amrex::Long> data(op);
    for (amrex::MFIter mfi(cells, false); mfi.isValid(); ++mfi) {
        const auto c = cells.const_array(mfi);
        const auto J = detJ.const_array(mfi);
        op.eval(mfi.validbox(), data, [=] AMREX_GPU_DEVICE (int i, int j, int k) -> amrex::GpuTuple<amrex::Long, amrex::Long>
        {
            if (!(c(i, j, k, kPvArea) > amrex::Real(0))) { return {amrex::Long(0), amrex::Long(0)}; }
            const amrex::Real half = amrex::Real(0.5) * (std::abs(c(i, j, k, kPvNx)) * dx[0] + std::abs(c(i, j, k, kPvNy)) * dx[1]
                                                         + std::abs(c(i, j, k, kPvNz)) * J(i, j, k) * dx[2]);
            return {amrex::Long(1), half < floor ? amrex::Long(1) : amrex::Long(0)};
        });
    }
    m_cells = amrex::get<0>(data.value(op));
    m_below_floor = amrex::get<1>(data.value(op));
    amrex::ParallelDescriptor::ReduceLongSum(m_cells);
    amrex::ParallelDescriptor::ReduceLongSum(m_below_floor);
    if (m_below_floor > 0) {
        amrex::Print() << "steer: note: pv.z0 = " << opt.z0 << " m: " << m_below_floor << " of " << m_cells
                       << " panel cells are thinner along the panel's normal than 20 z0; the wall law reads the speed there as at "
                       << "10 z0 (docs/pv_arrays.rst)\n";
    }
}

void PvForcing::update (const amrex::MultiFab& u, const amrex::MultiFab& v, const amrex::MultiFab& w)
{
    const amrex::Real z0 = m_z0, kappa = amrex::Real(0.41), umin = kPvMinSpeed;
    const auto dx = m_geom.CellSizeArray();
    m_rate.setVal(0.0);
    const amrex::MultiFab& cells = m_pv->cells();
    for (amrex::MFIter mfi(m_rate, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const auto r = m_rate.array(mfi);
        const auto c = cells.const_array(mfi);
        const auto J = m_detJ->const_array(mfi);
        const auto uu = u.const_array(mfi);
        const auto vv = v.const_array(mfi);
        const auto ww = w.const_array(mfi);
        const auto wx = m_weight[0].const_array(mfi);
        const auto wy = m_weight[1].const_array(mfi);
        const auto wz = m_weight[2].const_array(mfi);
        amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const amrex::Real area = c(i, j, k, kPvArea);
            if (!(area > amrex::Real(0))) { return; }
            const amrex::Real nx = c(i, j, k, kPvNx), ny = c(i, j, k, kPvNy), nz = c(i, j, k, kPvNz);
            const amrex::Real uc = open_face_mean(uu(i, j, k), uu(i + 1, j, k), wx(i, j, k), wx(i + 1, j, k));
            const amrex::Real vc = open_face_mean(vv(i, j, k), vv(i, j + 1, k), wy(i, j, k), wy(i, j + 1, k));
            const amrex::Real wc = open_face_mean(ww(i, j, k), ww(i, j, k + 1), wz(i, j, k), wz(i, j, k + 1));
            const amrex::Real un = nx * uc + ny * vc + nz * wc;
            const amrex::Real tx = uc - un * nx, ty = vc - un * ny, tz = wc - un * nz;
            const amrex::Real ut = std::sqrt(tx * tx + ty * ty + tz * tz);
            const amrex::Real dz = J(i, j, k) * dx[2];
            const amrex::Real d = amrex::Real(0.5) * (std::abs(nx) * dx[0] + std::abs(ny) * dx[1] + std::abs(nz) * dz);
            const amrex::Real us2 = pv_ustar2(ut, d, z0, kappa);
            r(i, j, k, kPvRate) = pv_rate(area, dx[0] * dx[1] * dz, ut, us2, umin);
            r(i, j, k, kPvNormalSpeed) = un;
            r(i, j, k, kPvUstar2) = us2;
            r(i, j, k, kPvHeatRate) = pv_heat_rate(area, dx[0] * dx[1] * dz, ut, d, z0, kappa, umin);
        });
    }
    m_rate.FillBoundary(m_geom.periodicity());
}

void PvForcing::add_sink (const amrex::MultiFab& u, const amrex::MultiFab& v, const amrex::MultiFab& w, amrex::MultiFab& Ru,
                          amrex::MultiFab& Rv, amrex::MultiFab& Rw) const
{
    const amrex::MultiFab* q[3] = {&u, &v, &w};
    amrex::MultiFab* R[3] = {&Ru, &Rv, &Rw};
    const amrex::MultiFab& cells = m_pv->cells();
    for (int c = 0; c < 3; ++c) {
        const int di = (c == 0) ? 1 : 0, dj = (c == 1) ? 1 : 0, dk = (c == 2) ? 1 : 0;
        const int nc = kPvNx + c;
        const amrex::MultiFab& wc = m_weight[static_cast<std::size_t>(c)];
        for (amrex::MFIter mfi(*R[c], amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            const auto r = m_rate.const_array(mfi);
            const auto n = cells.const_array(mfi);
            const auto x = q[c]->const_array(mfi);
            const auto wt = wc.const_array(mfi);
            const auto a = R[c]->array(mfi);
            amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                const amrex::Real hlo = pv_face_weight(wt(i, j, k), wt(i - di, j - dj, k - dk));
                const amrex::Real hhi = pv_face_weight(wt(i, j, k), wt(i + di, j + dj, k + dk));
                const amrex::Real lo = pv_cell_sink(r(i - di, j - dj, k - dk, kPvRate), n(i - di, j - dj, k - dk, nc),
                                                    r(i - di, j - dj, k - dk, kPvNormalSpeed), x(i, j, k));
                const amrex::Real hi = pv_cell_sink(r(i, j, k, kPvRate), n(i, j, k, nc), r(i, j, k, kPvNormalSpeed), x(i, j, k));
                a(i, j, k) += hlo * lo + hhi * hi;
            });
        }
    }
}

void PvForcing::close_viscous_fluxes (const amrex::Array<const amrex::MultiFab*, AMREX_SPACEDIM>& open,
                                      amrex::Array<amrex::Array<amrex::MultiFab, AMREX_SPACEDIM>, AMREX_SPACEDIM>& G) const
{
    for (int d = 0; d < 3; ++d) {
        for (int c = 0; c < 3; ++c) {
            if (c == d) { continue; }
            // The flux's point lies between the d-faces of the two cells of c's row.
            const int di = (c == 0) ? 1 : 0, dj = (c == 1) ? 1 : 0, dk = (c == 2) ? 1 : 0;
            amrex::MultiFab& Gcd = G[static_cast<std::size_t>(c)][static_cast<std::size_t>(d)];
            for (amrex::MFIter mfi(Gcd, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                const auto g = Gcd.array(mfi);
                const auto o = open[static_cast<std::size_t>(d)]->const_array(mfi);
                amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    g(i, j, k) *= amrex::Real(0.5) * (o(i - di, j - dj, k - dk) + o(i, j, k));
                });
            }
        }
    }
}

void PvForcing::apply_rows (const amrex::MultiFab& u, const amrex::MultiFab& v, const amrex::MultiFab& w, amrex::MultiFab& Ru,
                            amrex::MultiFab& Rv, amrex::MultiFab& Rw) const
{
    const amrex::MultiFab* q[3] = {&u, &v, &w};
    amrex::MultiFab* R[3] = {&Ru, &Rv, &Rw};
    for (int c = 0; c < 3; ++c) {
        for (amrex::MFIter mfi(*R[c], amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            const auto a = R[c]->array(mfi);
            const auto x = q[c]->const_array(mfi);
            const auto b = m_pv->blocked(c).const_array(mfi);
            amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                if (b(i, j, k) > amrex::Real(0)) { a(i, j, k) = x(i, j, k); }
            });
        }
    }
}

void PvForcing::add_to_implicit (int c, const amrex::Array<const amrex::MultiFab*, AMREX_SPACEDIM>& open, amrex::MultiFab& A) const
{
    const int di = (c == 0) ? 1 : 0, dj = (c == 1) ? 1 : 0, dk = (c == 2) ? 1 : 0;
    const int nc = kPvNx + c;
    const amrex::MultiFab& cells = m_pv->cells();
    const amrex::MultiFab& wc = m_weight[static_cast<std::size_t>(c)];
    // a_P += sum r h (1 - n_c^2 h): h the face's weight in its cell's mean of component c (open_face_mean).
    for (amrex::MFIter mfi(A, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const auto a = A.array(mfi);
        const auto r = m_rate.const_array(mfi, kPvRate);
        const auto n = cells.const_array(mfi);
        const auto wt = wc.const_array(mfi);
        amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            // The cell below this face along c reads the face as its high face; the cell above as its low face.
            const amrex::Real hlo = pv_face_weight(wt(i, j, k), wt(i - di, j - dj, k - dk));
            const amrex::Real hhi = pv_face_weight(wt(i, j, k), wt(i + di, j + dj, k + dk));
            const amrex::Real nlo = n(i - di, j - dj, k - dk, nc), nhi = n(i, j, k, nc);
            a(i, j, k, coef_P) += r(i - di, j - dj, k - dk) * hlo * (amrex::Real(1) - nlo * nlo * hlo)
                                  + r(i, j, k) * hhi * (amrex::Real(1) - nhi * nhi * hhi);
        });
    }
    // The couplings through the blocked faces normal to d, as close_viscous_fluxes. a_P keeps the closed part, so the
    // row stays diagonally dominant; this changes the rate of convergence, not the fixed point.
    for (int d = 0; d < 3; ++d) {
        if (d == c) { continue; }
        const int ei = (d == 0) ? 1 : 0, ej = (d == 1) ? 1 : 0, ek = (d == 2) ? 1 : 0;
        const int lo = coef_XM + 2 * d, hi = lo + 1;
        for (amrex::MFIter mfi(A, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            const auto a = A.array(mfi);
            const auto o = open[static_cast<std::size_t>(d)]->const_array(mfi);
            amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                a(i, j, k, lo) *= amrex::Real(0.5) * (o(i - di, j - dj, k - dk) + o(i, j, k));
                a(i, j, k, hi) *= amrex::Real(0.5) * (o(i - di + ei, j - dj + ej, k - dk + ek) + o(i + ei, j + ej, k + ek));
            });
        }
    }
    for (amrex::MFIter mfi(A, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const auto a = A.array(mfi);
        const auto b = m_pv->blocked(c).const_array(mfi);
        amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            if (b(i, j, k) > amrex::Real(0)) {
                for (int m = 0; m < n_implicit_coefs; ++m) { a(i, j, k, m) = 0; }
                a(i, j, k, coef_P) = 1;
            }
        });
    }
}

void PvForcing::add_fixed_rows (int c, amrex::MultiFab& mask) const
{
    for (amrex::MFIter mfi(mask, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const auto m = mask.array(mfi);
        const auto b = m_pv->blocked(c).const_array(mfi);
        amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            if (b(i, j, k) > amrex::Real(0)) { m(i, j, k) = 1; }
        });
    }
}

} // namespace steer
