// The damping layers of the boundary conditions: the Rayleigh layer under the
// top and the lateral sponge, in the residual and on the implicit diagonal.
#include "BoundaryConditions.H"
#include "BoundaryConditions_K.H"
#include "NestFaces.H"

#include "CVFluxes.H"
#include "Heights_K.H"
#include "ImplicitOperator.H"
#include "Stencil_K.H"

#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Reduce.H>

#include <cmath>

namespace steer {

using namespace bc_detail;

namespace {

//! The damping coefficient c(x, y, z) of both layers (1/s), device-usable.
struct DampingCoef
{
    bool rayleigh, sponge;
    amrex::Real zd, rc, ztop, zorg, sw, inv_w, ss;
    amrex::GpuArray<amrex::Real, 3> plo, phi;
    amrex::GpuArray<int, 4> lateral;   //!< xlo, xhi, ylo, yhi hold an inflow or outflow
    //! The Rayleigh part alone (1/s).
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    amrex::Real rayleigh_part (amrex::Real z) const noexcept
    {
        const amrex::Real pi = amrex::Real(3.14159265358979323846);
        if (rayleigh && z > zd) {
            const amrex::Real s = std::sin(amrex::Real(0.5) * pi * (z - zd) / (ztop - zd));
            return rc * s * s;
        }
        return 0;
    }
    //! The sponge part alone (1/s).
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    amrex::Real sponge_part (amrex::Real x, amrex::Real y) const noexcept
    {
        amrex::Real c = 0;
        if (sponge) {
            const amrex::Real dist[4] = {x - plo[0], phi[0] - x, y - plo[1], phi[1] - y};
            for (int n = 0; n < 4; ++n) {
                if (lateral[n] && dist[n] < sw) {
                    const amrex::Real r = 1 - dist[n] * inv_w;   // inv_w: 1/sw, finite when off
                    c += ss * r * r;
                }
            }
        }
        return c;
    }
};

//! ztop: the mesh's top level, where the Rayleigh ramp ends.
DampingCoef damping_coef (const BoundaryInputs& in, const amrex::Geometry& geom, amrex::Real ztop)
{
    DampingCoef d{};
    d.zd = in.rayleigh_zdamp;
    d.rc = in.rayleigh_dampcoef;
    // An absolute height is measured from the terrain's zero, height_origin above the mesh's lower face
    // (an immersed ground); with bc.rayleigh_height = above_ground the ramp's end stays the top level.
    d.zorg = in.rayleigh_above_ground ? amrex::Real(0) : in.height_origin;
    d.ztop = ztop - d.zorg;
    d.sw = in.sponge_width;
    d.ss = in.sponge_strength;
    d.rayleigh = d.zd > 0;
    d.sponge = d.sw > 0;
    d.inv_w = d.sponge ? 1 / d.sw : amrex::Real(0);   // no x/0 for the compiler to evaluate early
    d.plo = geom.ProbLoArray();
    d.phi = geom.ProbHiArray();
    for (int dd = 0; dd < 2; ++dd) {
        for (const bool lo : {true, false}) {
            const FaceType t = in.face[amrex::Orientation(dd, lo ? amrex::Orientation::low : amrex::Orientation::high)];
            d.lateral[2 * dd + (lo ? 0 : 1)] = (t == FaceType::inflow || t == FaceType::outflow || t == FaceType::mass_inflow_outflow) ? 1 : 0;
        }
    }
    return d;
}

//! Height above the ground and absolute height of the point (i, j, k) of type t.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void point_heights (int t, const NodeZ& nz, int i, int j, int k, int klo, amrex::Real& h, amrex::Real& zc) noexcept
{
    if (t == stencil::XF) { h = height_above_ground<stencil::XF>(nz, i, j, k, klo); zc = point_z<stencil::XF>(nz, i, j, k); }
    else if (t == stencil::YF) { h = height_above_ground<stencil::YF>(nz, i, j, k, klo); zc = point_z<stencil::YF>(nz, i, j, k); }
    else if (t == stencil::ZF) { h = height_above_ground<stencil::ZF>(nz, i, j, k, klo); zc = point_z<stencil::ZF>(nz, i, j, k); }
    else { h = height_above_ground<stencil::CC>(nz, i, j, k, klo); zc = point_z<stencil::CC>(nz, i, j, k); }
}

} // namespace

void BoundaryConditions::add_damping (const State& q, ResidualFields& R) const
{
    if (m_nest != nullptr) { m_nest->add_relaxation(q, R); }
    if (!damping_on()) { return; }
    if (m_in.rayleigh_parent && m_in.rayleigh_zdamp > 0) { add_rayleigh_to_parent(q, R); }
    const int klo = m_geom.Domain().smallEnd(2);
    const InflowProfile::View prof = m_profile.view();
    const DampingCoef coef = damping_coef(m_in, m_geom, m_mesh.zlevels().back());
    const auto plo = m_geom.ProbLoArray();
    const auto dx = m_geom.CellSizeArray();
    const amrex::MultiFab* qf[5] = {&q.u, &q.v, &q.w, &q.theta, &q.tke};
    amrex::MultiFab* rf[5] = {&R.u, &R.v, &R.w, &R.theta, &R.tke};
    const int ff[5] = {f_u, f_v, f_w, f_theta, f_tke};
    for (int n = 0; n < 5; ++n) {
        const int f = ff[n];
        // bc.rayleigh_reference = parent: the Rayleigh part is add_rayleigh_to_parent's; the sponge stays here.
        const bool with_rayleigh = m_in.rayleigh_fields[static_cast<std::size_t>(n)] && !m_in.rayleigh_parent;
        const bool above_ground = m_in.rayleigh_above_ground;
        if (!with_rayleigh && !coef.sponge) { continue; }
        for (amrex::MFIter mfi(*rf[n], amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            const amrex::Box bx = mfi.tilebox();
            const auto r = rf[n]->array(mfi);
            const auto a = qf[n]->const_array(mfi);
            const amrex::Box zb = q.z_phys_nd[mfi].box();
            const NodeZ nz{q.z_phys_nd.const_array(mfi), amrex::lbound(zb), amrex::ubound(zb)};
            const int tt = (n < 3) ? (1 << n) : 0;
            const bool nx = (tt & 1) != 0, ny = (tt & 2) != 0;
            amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                amrex::Real h, zc;
                point_heights(tt, nz, i, j, k, klo, h, zc);
                const amrex::Real x = plo[0] + (i + (nx ? 0 : amrex::Real(0.5))) * dx[0];
                const amrex::Real y = plo[1] + (j + (ny ? 0 : amrex::Real(0.5))) * dx[1];
                // The Rayleigh layer relaxes towards the free atmosphere:
                // theta towards the sounding at the point's absolute height
                // (the terrain-following profile height would impose a warm
                // anomaly over a crest; the height above the ground with
                // bc.rayleigh_height = above_ground), u and v towards the
                // profile, w to 0.
                // The sponge relaxes towards the inflow profile (the height
                // above the ground, as the inflow itself).
                const amrex::Real zr = above_ground ? h : zc - coef.zorg;   // the layer's height coordinate
                const amrex::Real cr = with_rayleigh ? coef.rayleigh_part(zr) : amrex::Real(0);
                const amrex::Real cs = coef.sponge_part(x, y);
                if (cr > 0) {
                    const amrex::Real ref = (f == f_w) ? amrex::Real(0) : profile_value(prof, f, (f == f_theta) ? zr : h);
                    r(i, j, k) += cr * (a(i, j, k) - ref);
                }
                if (cs > 0) {
                    const amrex::Real ref = (f == f_w) ? amrex::Real(0) : profile_value(prof, f, h);
                    r(i, j, k) += cs * (a(i, j, k) - ref);
                }
            });
        }
    }
}

void BoundaryConditions::add_rayleigh_to_parent (const State& q, ResidualFields& R) const
{
    if (m_nest == nullptr) {
        amrex::Abort("steer: BoundaryConditions: bc.rayleigh_reference = parent, but the nest faces were not attached "
                     "(set_nest_faces)");
    }
    const int klo = m_geom.Domain().smallEnd(2);
    const DampingCoef coef = damping_coef(m_in, m_geom, m_mesh.zlevels().back());
    const bool above_ground = m_in.rayleigh_above_ground;
    const State& par = m_nest->parent_fields();
    if (q.p.boxArray() != par.theta.boxArray() || q.p.DistributionMap() != par.theta.DistributionMap()) {
        amrex::Abort("steer: BoundaryConditions: bc.rayleigh_reference = parent: the state is not on the layout the parent "
                     "was read for");
    }
    const amrex::MultiFab* qf[5] = {&q.u, &q.v, &q.w, &q.theta, &q.tke};
    const amrex::MultiFab* pf[5] = {&par.u, &par.v, &par.w, &par.theta, &par.tke};
    amrex::MultiFab* rf[5] = {&R.u, &R.v, &R.w, &R.theta, &R.tke};
    for (int n = 0; n < 5; ++n) {
        if (!m_in.rayleigh_fields[static_cast<std::size_t>(n)]) { continue; }
        const int tt = (n < 3) ? (1 << n) : 0;
        for (amrex::MFIter mfi(*rf[n], amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            const amrex::Box bx = mfi.tilebox();
            const auto r = rf[n]->array(mfi);
            const auto a = qf[n]->const_array(mfi);
            const auto p = pf[n]->const_array(mfi);
            const amrex::Box zb = q.z_phys_nd[mfi].box();
            const NodeZ nz{q.z_phys_nd.const_array(mfi), amrex::lbound(zb), amrex::ubound(zb)};
            amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                amrex::Real h, zc;
                point_heights(tt, nz, i, j, k, klo, h, zc);
                // The parent's value at the point itself (the same level k: no level refines in z).
                const amrex::Real cr = coef.rayleigh_part(above_ground ? h : zc - coef.zorg);
                if (cr > 0) { r(i, j, k) += cr * (a(i, j, k) - p(i, j, k)); }
            });
        }
    }
}

BoundaryConditions::CanopyZoneCounts BoundaryConditions::canopy_in_boundary_zones (const amrex::MultiFab& f,
                                                                                   const amrex::MultiFab& z_nd) const
{
    const amrex::Box& dom = m_geom.Domain();
    const int klo = dom.smallEnd(2);
    // The first cell column inside each inflow face, and inside each mass_inflow_outflow face where the profile
    // enters at the cell's height (0: no, 1: inflow, 2: mass_inflow_outflow).
    auto kind = [&] (int d, amrex::Orientation::Side s) {
        const FaceType t = m_in.face[amrex::Orientation(d, s)];
        return (t == FaceType::inflow) ? 1 : (t == FaceType::mass_inflow_outflow) ? 2 : 0;
    };
    const int in_xlo = kind(0, amrex::Orientation::low), in_xhi = kind(0, amrex::Orientation::high);
    const int in_ylo = kind(1, amrex::Orientation::low), in_yhi = kind(1, amrex::Orientation::high);
    const InflowProfile::View prof = m_profile.view();
    const int x0 = dom.smallEnd(0), x1 = dom.bigEnd(0), y0 = dom.smallEnd(1), y1 = dom.bigEnd(1);
    const DampingCoef coef = damping_coef(m_in, m_geom, m_mesh.zlevels().back());
    const bool above_ground = m_in.rayleigh_above_ground;
    // The Rayleigh layer counts when it relaxes a field other than w (u, v, theta, k) towards the profile.
    const auto& rf = m_in.rayleigh_fields;
    const bool rayleigh_to_profile = rf[0] || rf[1] || rf[3] || rf[4];
    const auto plo = m_geom.ProbLoArray();
    const auto dx = m_geom.CellSizeArray();
    amrex::ReduceOps<amrex::ReduceOpSum, amrex::ReduceOpSum> rop;
    amrex::ReduceData<amrex::Long, amrex::Long> data(rop);
    for (amrex::MFIter mfi(f, false); mfi.isValid(); ++mfi) {
        const amrex::Box bx = mfi.validbox();
        const auto fa = f.const_array(mfi);
        const amrex::Box zb = z_nd[mfi].box();
        const NodeZ nz{z_nd.const_array(mfi), amrex::lbound(zb), amrex::ubound(zb)};
        rop.eval(bx, data, [=] AMREX_GPU_DEVICE (int i, int j, int k) -> amrex::GpuTuple<amrex::Long, amrex::Long>
        {
            if (!(fa(i, j, k) > 0)) { return {0, 0}; }
            amrex::Real h, zc;
            point_heights(stencil::CC, nz, i, j, k, klo, h, zc);
            auto at = [&] (int kd, bool on, int d, bool lo) {
                return on && (kd == 1 || (kd == 2 && profile_enters(prof, d, lo, h)));
            };
            const bool inflow = at(in_xlo, i == x0, 0, true) || at(in_xhi, i == x1, 0, false)
                             || at(in_ylo, j == y0, 1, true) || at(in_yhi, j == y1, 1, false);
            const amrex::Real x = plo[0] + (i + amrex::Real(0.5)) * dx[0];
            const amrex::Real y = plo[1] + (j + amrex::Real(0.5)) * dx[1];
            const bool damped = (rayleigh_to_profile && coef.rayleigh_part(above_ground ? h : zc - coef.zorg) > 0) || coef.sponge_part(x, y) > 0;
            return {inflow ? amrex::Long(1) : amrex::Long(0), damped ? amrex::Long(1) : amrex::Long(0)};
        });
    }
    auto v = data.value(rop);
    amrex::Long n[2] = {amrex::get<0>(v), amrex::get<1>(v)};
    amrex::ParallelDescriptor::ReduceLongSum(n, 2);
    return {n[0], n[1]};
}

void BoundaryConditions::add_damping_to_implicit (Equation eq, Loc loc, const amrex::MultiFab& z_nd, amrex::MultiFab& A) const
{
    if (m_nest != nullptr) { m_nest->add_relaxation_to_implicit(eq, loc, A); }
    if (!damping_on()) { return; }
    const int klo = m_geom.Domain().smallEnd(2);
    const DampingCoef coef = damping_coef(m_in, m_geom, m_mesh.zlevels().back());
    const int n = (eq == Equation::u) ? 0 : (eq == Equation::v) ? 1 : (eq == Equation::w) ? 2 : (eq == Equation::theta) ? 3 : 4;
    const bool with_rayleigh = m_in.rayleigh_fields[static_cast<std::size_t>(n)];
    const bool above_ground = m_in.rayleigh_above_ground;
    const auto plo = m_geom.ProbLoArray();
    const auto dx = m_geom.CellSizeArray();
    const int tt = static_cast<int>(loc);
    const bool nx = (tt & 1) != 0, ny = (tt & 2) != 0;
    for (amrex::MFIter mfi(A, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const amrex::Box bx = mfi.tilebox();
        const auto a = A.array(mfi);
        const amrex::Box zb = z_nd[mfi].box();
        const NodeZ nz{z_nd.const_array(mfi), amrex::lbound(zb), amrex::ubound(zb)};
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            amrex::Real h, zc;
            point_heights(tt, nz, i, j, k, klo, h, zc);
            const amrex::Real x = plo[0] + (i + (nx ? 0 : amrex::Real(0.5))) * dx[0];
            const amrex::Real y = plo[1] + (j + (ny ? 0 : amrex::Real(0.5))) * dx[1];
            a(i, j, k, coef_P) += (with_rayleigh ? coef.rayleigh_part(above_ground ? h : zc - coef.zorg) : amrex::Real(0)) + coef.sponge_part(x, y);
        });
    }
}

} // namespace steer
