// The damping layers of the boundary conditions: the Rayleigh layer under the
// top and the lateral sponge, in the residual and on the implicit diagonal.
#include "BoundaryConditions.H"
#include "BoundaryConditions_K.H"
#include "MastRelaxation.H"
#include "NestFaces.H"
#include "RayleighColumn.H"
#include "SurfaceRoughness.H"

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

//! The Rayleigh layer's rate (1/s) at the point (i, j, k) of type tt: the layer of bc.rayleigh_zdamp.
struct FixedRate
{
    DampingCoef coef;
    NodeZ nz;
    int tt, klo;
    bool above_ground;
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    amrex::Real operator() (int i, int j, int k) const noexcept
    {
        amrex::Real h, zc;
        point_heights(tt, nz, i, j, k, klo, h, zc);
        return coef.rayleigh_part(above_ground ? h : zc - coef.zorg);
    }
};

//! The same with the columns' layer of bc.rayleigh_zi_file (RayleighColumn.H): the larger of the two rates.
//! zi: the map's slab of this box (at k = kz; one lateral ghost ring); (di, dj): the offset to the second column of
//! an x or y face point, (0, 0) for a cell or a z face.
struct ColumnRate
{
    FixedRate fixed;
    amrex::Array4<const amrex::Real> zi;
    amrex::Real factor, depth;
    int di, dj, kz;
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    amrex::Real operator() (int i, int j, int k) const noexcept
    {
        amrex::Real h, zc;
        point_heights(fixed.tt, fixed.nz, i, j, k, fixed.klo, h, zc);
        const amrex::Real z = amrex::Real(0.5) * (zi(i - di, j - dj, kz) + zi(i, j, kz));
        return amrex::max(fixed.coef.rayleigh_part(fixed.above_ground ? h : zc - fixed.coef.zorg),
                          rayleigh_column::rate(fixed.coef.rc, z, factor, depth, h));
    }
};

//! No Rayleigh layer on this field.
struct NoRate
{
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    amrex::Real operator() (int, int, int) const noexcept { return amrex::Real(0); }
};

//! The parent's value at the point itself (the same level k: no level refines in z).
struct ParentValue
{
    amrex::Array4<const amrex::Real> p;
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    amrex::Real operator() (int i, int j, int k) const noexcept { return p(i, j, k); }
};

//! bc.rayleigh_parent_w = zero: w's reference.
struct ZeroValue
{
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    amrex::Real operator() (int, int, int) const noexcept { return amrex::Real(0); }
};

//! r += c (a - ref): one kernel per pair of rate and reference.
template <class Rate, class Ref>
void relax_towards (const amrex::Box& bx, const amrex::Array4<amrex::Real>& r, const amrex::Array4<const amrex::Real>& a,
                    const Rate& rate, const Ref& ref)
{
    amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        const amrex::Real cr = rate(i, j, k);
        if (cr > 0) { r(i, j, k) += cr * (a(i, j, k) - ref(i, j, k)); }
    });
}

//! a_P += c + the sponge's rate: one kernel per rate. nx, ny: the point is on an x or y face.
template <class Rate>
void add_rate_to_diagonal (const amrex::Box& bx, const amrex::Array4<amrex::Real>& a, const Rate& rate, const DampingCoef& coef,
                           const amrex::GpuArray<amrex::Real, 3>& plo, const amrex::GpuArray<amrex::Real, 3>& dx, bool nx, bool ny)
{
    amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        const amrex::Real x = plo[0] + (i + (nx ? 0 : amrex::Real(0.5))) * dx[0];
        const amrex::Real y = plo[1] + (j + (ny ? 0 : amrex::Real(0.5))) * dx[1];
        a(i, j, k, coef_P) += rate(i, j, k) + coef.sponge_part(x, y);
    });
}

//! The map's slab of the box of mfi (BoundaryConditions::set_rayleigh_zi) with the layer's inputs, for a point of
//! type tt.
ColumnRate column_rate (const FixedRate& fixed, const amrex::MultiFab& zi, const amrex::MFIter& mfi, const BoundaryInputs& in)
{
    const auto a = zi.const_array(mfi);
    return ColumnRate{fixed, a, in.rayleigh_zi_factor, in.rayleigh_zi_depth, fixed.tt == stencil::XF ? 1 : 0,
                      fixed.tt == stencil::YF ? 1 : 0, amrex::lbound(a).z};
}

//! Aborts unless the map of bc.rayleigh_zi_file was attached on the layout of like (a field of the level).
void check_zi_map (const BoundaryInputs& in, const amrex::MultiFab* zi, const amrex::MultiFab& like)
{
    if (in.rayleigh_zi_file.empty()) { return; }
    if (zi == nullptr) {
        amrex::Abort("steer: BoundaryConditions: bc.rayleigh_zi_file is given, but its map was not attached (set_rayleigh_zi)");
    }
    if (zi->nComp() != 1 || !zi->ixType().cellCentered() || zi->nGrowVect()[0] < 1 || zi->nGrowVect()[1] < 1
        || zi->boxArray() != ground_slab(amrex::convert(like.boxArray(), amrex::IntVect(0)))
        || zi->DistributionMap() != like.DistributionMap()) {
        amrex::Abort("steer: BoundaryConditions: bc.rayleigh_zi_file: the map is not on this level's ground slab with one "
                     "lateral ghost ring");
    }
}

} // namespace

void BoundaryConditions::add_damping (const State& q, ResidualFields& R) const
{
    if (m_nest != nullptr) { m_nest->add_relaxation(q, R); }
    if (m_mast != nullptr) { m_mast->add(q, R); }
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
    check_zi_map(m_in, m_zi, q.p);
    const bool columns = !m_in.rayleigh_zi_file.empty();
    const amrex::MultiFab* qf[5] = {&q.u, &q.v, &q.w, &q.theta, &q.tke};
    const amrex::MultiFab* pf[5] = {&par.u, &par.v, &par.w, &par.theta, &par.tke};
    amrex::MultiFab* rf[5] = {&R.u, &R.v, &R.w, &R.theta, &R.tke};
    for (int n = 0; n < 5; ++n) {
        if (!m_in.rayleigh_fields[static_cast<std::size_t>(n)]) { continue; }
        const int tt = (n < 3) ? (1 << n) : 0;
        const bool to_zero = (n == 2 && m_in.rayleigh_parent_w_zero);
        for (amrex::MFIter mfi(*rf[n], amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            const amrex::Box bx = mfi.tilebox();
            const auto r = rf[n]->array(mfi);
            const auto a = qf[n]->const_array(mfi);
            const amrex::Box zb = q.z_phys_nd[mfi].box();
            const NodeZ nz{q.z_phys_nd.const_array(mfi), amrex::lbound(zb), amrex::ubound(zb)};
            const FixedRate fixed{coef, nz, tt, klo, above_ground};
            const ParentValue parent{pf[n]->const_array(mfi)};
            // One kernel per option: the layer with or without the columns' part, towards the parent or 0.
            if (columns) {
                const ColumnRate col = column_rate(fixed, *m_zi, mfi, m_in);
                if (to_zero) { relax_towards(bx, r, a, col, ZeroValue{}); } else { relax_towards(bx, r, a, col, parent); }
            } else if (to_zero) {
                relax_towards(bx, r, a, fixed, ZeroValue{});
            } else {
                relax_towards(bx, r, a, fixed, parent);
            }
        }
    }
}

namespace {

//! The canopy cells of f in an inflow column and in a damping layer (this rank): one kernel per rate.
//! in_*: 0 no, 1 inflow, 2 mass_inflow_outflow at the low and high x and y faces; x0 ... y1: the domain's ends.
template <class Rate>
void count_canopy_zones (const amrex::Box& bx, const amrex::Array4<const amrex::Real>& fa, const NodeZ& nz, const Rate& rate,
                         bool rayleigh_counts, const DampingCoef& coef, const InflowProfile::View& prof,
                         const amrex::GpuArray<int, 4>& in_face, const amrex::GpuArray<int, 4>& ends, int klo,
                         const amrex::GpuArray<amrex::Real, 3>& plo, const amrex::GpuArray<amrex::Real, 3>& dx,
                         amrex::ReduceOps<amrex::ReduceOpSum, amrex::ReduceOpSum>& rop,
                         amrex::ReduceData<amrex::Long, amrex::Long>& data)
{
    rop.eval(bx, data, [=] AMREX_GPU_DEVICE (int i, int j, int k) -> amrex::GpuTuple<amrex::Long, amrex::Long>
    {
        if (!(fa(i, j, k) > 0)) { return {0, 0}; }
        amrex::Real h, zc;
        point_heights(stencil::CC, nz, i, j, k, klo, h, zc);
        auto at = [&] (int kd, bool on, int d, bool lo) {
            return on && (kd == 1 || (kd == 2 && profile_enters(prof, d, lo, h)));
        };
        const bool inflow = at(in_face[0], i == ends[0], 0, true) || at(in_face[1], i == ends[1], 0, false)
                         || at(in_face[2], j == ends[2], 1, true) || at(in_face[3], j == ends[3], 1, false);
        const amrex::Real x = plo[0] + (i + amrex::Real(0.5)) * dx[0];
        const amrex::Real y = plo[1] + (j + amrex::Real(0.5)) * dx[1];
        const bool damped = (rayleigh_counts && rate(i, j, k) > 0) || coef.sponge_part(x, y) > 0;
        return {inflow ? amrex::Long(1) : amrex::Long(0), damped ? amrex::Long(1) : amrex::Long(0)};
    });
}

} // namespace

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
    const amrex::GpuArray<int, 4> in_face{kind(0, amrex::Orientation::low), kind(0, amrex::Orientation::high),
                                          kind(1, amrex::Orientation::low), kind(1, amrex::Orientation::high)};
    const amrex::GpuArray<int, 4> ends{dom.smallEnd(0), dom.bigEnd(0), dom.smallEnd(1), dom.bigEnd(1)};
    const InflowProfile::View prof = m_profile.view();
    const DampingCoef coef = damping_coef(m_in, m_geom, m_mesh.zlevels().back());
    const bool above_ground = m_in.rayleigh_above_ground;
    // The Rayleigh layer counts when it relaxes a field other than w (u, v, theta, k) towards its reference.
    const auto& rf = m_in.rayleigh_fields;
    const bool rayleigh_counts = rf[0] || rf[1] || rf[3] || rf[4];
    const bool columns = !m_in.rayleigh_zi_file.empty();
    check_zi_map(m_in, m_zi, f);
    const auto plo = m_geom.ProbLoArray();
    const auto dx = m_geom.CellSizeArray();
    amrex::ReduceOps<amrex::ReduceOpSum, amrex::ReduceOpSum> rop;
    amrex::ReduceData<amrex::Long, amrex::Long> data(rop);
    for (amrex::MFIter mfi(f, false); mfi.isValid(); ++mfi) {
        const amrex::Box bx = mfi.validbox();
        const auto fa = f.const_array(mfi);
        const amrex::Box zb = z_nd[mfi].box();
        const NodeZ nz{z_nd.const_array(mfi), amrex::lbound(zb), amrex::ubound(zb)};
        const FixedRate fixed{coef, nz, stencil::CC, klo, above_ground};
        if (columns) {
            count_canopy_zones(bx, fa, nz, column_rate(fixed, *m_zi, mfi, m_in), rayleigh_counts, coef, prof, in_face, ends, klo,
                               plo, dx, rop, data);
        } else {
            count_canopy_zones(bx, fa, nz, fixed, rayleigh_counts, coef, prof, in_face, ends, klo, plo, dx, rop, data);
        }
    }
    auto v = data.value(rop);
    amrex::Long n[2] = {amrex::get<0>(v), amrex::get<1>(v)};
    amrex::ParallelDescriptor::ReduceLongSum(n, 2);
    return {n[0], n[1]};
}

void BoundaryConditions::add_damping_to_implicit (Equation eq, Loc loc, const amrex::MultiFab& z_nd, amrex::MultiFab& A) const
{
    if (m_nest != nullptr) { m_nest->add_relaxation_to_implicit(eq, loc, A); }
    if (m_mast != nullptr && (eq == Equation::u || eq == Equation::v)) { m_mast->add_to_implicit(eq == Equation::u ? 0 : 1, A); }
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
    const bool columns = with_rayleigh && !m_in.rayleigh_zi_file.empty();
    if (columns) { check_zi_map(m_in, m_zi, z_nd); }
    for (amrex::MFIter mfi(A, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const amrex::Box bx = mfi.tilebox();
        const auto a = A.array(mfi);
        const amrex::Box zb = z_nd[mfi].box();
        const NodeZ nz{z_nd.const_array(mfi), amrex::lbound(zb), amrex::ubound(zb)};
        const FixedRate fixed{coef, nz, tt, klo, above_ground};
        // One kernel per option: no layer on this field, the layer, or the layer with the columns' part.
        if (columns) {
            add_rate_to_diagonal(bx, a, column_rate(fixed, *m_zi, mfi, m_in), coef, plo, dx, nx, ny);
        } else if (with_rayleigh) {
            add_rate_to_diagonal(bx, a, fixed, coef, plo, dx, nx, ny);
        } else {
            add_rate_to_diagonal(bx, a, NoRate{}, coef, plo, dx, nx, ny);
        }
    }
}

} // namespace steer
