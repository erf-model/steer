#include "BuildingForcing.H"

#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Reduce.H>
#include <AMReX_iMultiFab.H>

#include <cmath>
#include <limits>

namespace steer {

namespace {

//! The row the boundary conditions own among component c's: w on the ground, where they
//! set w from the terrain's slope. A fixed w = 0 there would fight them on a slope.
int ground_row (int c, const amrex::Geometry& geom)
{
    return c == 2 ? geom.Domain().smallEnd(2) : std::numeric_limits<int>::min();
}

} // namespace

void BuildingForcing::build (const Buildings& b, const BuildingsOptions& opt, const amrex::Geometry& geom, const amrex::MultiFab& detJ)
{
    if (!b.active()) { amrex::Abort("steer: BuildingForcing::build needs the buildings' geometry"); }
    m_b = &b;
    m_geom = geom;
    m_detJ = &detJ;
    m_z0 = static_cast<amrex::Real>(opt.z0);
    m_z0_map = nullptr;   // a rebuild forgets the map of the last level
    m_needs_z0_map = opt.immersed_ground && opt.ground_z0_map;
    m_wall_form = opt.wall_form;
    m_rate.define(b.beta().boxArray(), b.beta().DistributionMap(), kNumBuildingRates, 1);
    m_rate.setVal(0.0);
    m_immersed_ground = opt.immersed_ground;
    m_k_towards = opt.wall_tke && opt.wall_k_bound == BuildingWallKBound::impinging && side_law() && !opt.immersed_ground;
    m_k_cell_mean = opt.wall_tke && opt.wall_k_speed == BuildingWallKSpeed::cell_mean && side_law() && !opt.immersed_ground;
    m_spacing.clear();   // a rebuild without an immersed ground keeps no spacing
    if (m_immersed_ground && wall_law()) { make_centroid_spacing(); }
    m_lee.build(b, geom, detJ, opt.immersed_ground ? static_cast<amrex::Real>(opt.ground_lee_turn) : amrex::Real(0),
                static_cast<amrex::Real>(opt.ground_lee_turn_ramp));
    // The weight of each face in a cell's speed: 0 on a fixed row with buildings.wall_speed =
    // open_faces, else 1. A fixed row is a blocked face (fraction 1), but for w on the ground,
    // which is the boundary conditions' row (its value follows the slope). One ghost layer:
    // periodic images, else the nearest domain column (an open side has the edge column's fixed rows).
    for (int d = 0; d < 3; ++d) {
        amrex::MultiFab& wt = m_weight[static_cast<std::size_t>(d)];
        wt.define(b.beta_face(d).boxArray(), b.beta_face(d).DistributionMap(), 1, 1);
        wt.setVal(1.0);
        if (opt.wall_speed != BuildingWallSpeed::open_faces) { continue; }
        for (amrex::MFIter mfi(wt, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            const auto a = wt.array(mfi);
            const auto f = b.beta_face(d).const_array(mfi);
            const int kg = ground_row(d, geom);
            amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                a(i, j, k) = (f(i, j, k) == amrex::Real(1) && k != kg) ? amrex::Real(0) : amrex::Real(1);
            });
        }
        image_ghost_columns(wt, geom);
    }
    // The wall cells whose fluid centroid is within 10 z0 of a wall with the law: there the
    // law reads the speed as at 10 z0, so the stress does not follow the distance. An immersed
    // ground has no floor (form7_ustar2_exact): none is counted.
    m_wall_cells = 0;
    m_below_floor = 0;
    if (wall_law() && !opt.immersed_ground) {
        const int bits = side_law() ? (kWallRoof | kWallUnder | kWallXlo | kWallXhi | kWallYlo | kWallYhi) : (kWallRoof | kWallUnder);
        const int n0 = side_law() ? kWallD1x : kWallD1z;
        const amrex::Real floor = amrex::Real(10) * m_z0;
        amrex::ReduceOps<amrex::ReduceOpSum, amrex::ReduceOpSum> op;
        amrex::ReduceData<amrex::Long, amrex::Long> data(op);
        for (amrex::MFIter mfi(b.beta(), false); mfi.isValid(); ++mfi) {
            const auto beta = b.beta().const_array(mfi);
            const auto wl = b.wall().const_array(mfi);
            op.eval(mfi.validbox(), data, [=] AMREX_GPU_DEVICE (int i, int j, int k) -> amrex::GpuTuple<amrex::Long, amrex::Long>
            {
                if (beta(i, j, k) >= amrex::Real(1) || (static_cast<int>(wl(i, j, k, kWallMask)) & bits) == 0) {
                    return {amrex::Long(0), amrex::Long(0)};
                }
                bool below = false;
                for (int n = n0; n <= kWallD1z; n += 2) { below = below || (wl(i, j, k, n) > amrex::Real(0) && wl(i, j, k, n) < floor); }
                return {amrex::Long(1), below ? amrex::Long(1) : amrex::Long(0)};
            });
        }
        m_wall_cells = amrex::get<0>(data.value(op));
        m_below_floor = amrex::get<1>(data.value(op));
        amrex::ParallelDescriptor::ReduceLongSum(m_wall_cells);
        amrex::ParallelDescriptor::ReduceLongSum(m_below_floor);
        if (m_below_floor > 0) {
            amrex::Print() << "steer: note: buildings.z0 = " << opt.z0 << " m: " << m_below_floor << " of " << m_wall_cells
                           << " wall cells have their fluid centroid within 10 z0 of a wall; the wall law reads the speed there "
                           << "as at 10 z0, so the stress does not follow the distance (docs/buildings.rst, Limits)\n";
        }
    }
}

namespace {

//! The law at the 10 z0 floor (buildings) and at the exact distances (an immersed ground).
struct FlooredLaw {
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE static amrex::Real ustar2 (amrex::Real a, amrex::Real b, amrex::Real beta, amrex::Real d1,
                                                                    amrex::Real d2, amrex::Real z0, amrex::Real kappa) noexcept
    { return form7_ustar2(a, b, beta, d1, d2, z0, kappa); }
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE static void heat (amrex::Real us2, amrex::Real beta, amrex::Real d1, amrex::Real d2,
                                                           amrex::Real z0, amrex::Real kappa, amrex::Real& o, amrex::Real& r) noexcept
    { form7_heat_velocities(us2, beta, d1, d2, z0, kappa, o, r); }
};
struct ExactLaw {
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE static amrex::Real ustar2 (amrex::Real a, amrex::Real b, amrex::Real beta, amrex::Real d1,
                                                                    amrex::Real d2, amrex::Real z0, amrex::Real kappa) noexcept
    { return form7_ustar2_exact(a, b, beta, d1, d2, z0, kappa); }
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE static void heat (amrex::Real us2, amrex::Real beta, amrex::Real d1, amrex::Real d2,
                                                           amrex::Real z0, amrex::Real kappa, amrex::Real& o, amrex::Real& r) noexcept
    { form7_heat_velocities_exact(us2, beta, d1, d2, z0, kappa, o, r); }
};

//! The rates of roofs and undersides, on u and v, with the law LAW and the roughness accessor Z0
//! (UniformZ0, or MapZ0 for an immersed ground with a map: each pair its own kernel). A cell takes
//! the z0 of its own column, for its own speed and for the reference cell above or below it.
template <typename LAW, typename Z0>
void roof_rates (const Buildings& b, const std::array<amrex::MultiFab, 3>& weight, const amrex::MultiFab& detJ,
                 const amrex::Geometry& geom, const amrex::MultiFab& u, const amrex::MultiFab& v, const Roughness& rough,
                 amrex::Real kappa, amrex::Real umin, amrex::MultiFab& rate_mf)
{
    const amrex::Real dzeta = geom.CellSize(2);
    const amrex::MultiFab& bz = b.beta_face(2);
    for (amrex::MFIter mfi(rate_mf, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const auto r = rate_mf.array(mfi);
        const auto uu = u.const_array(mfi);
        const auto vv = v.const_array(mfi);
        const auto beta = b.beta().const_array(mfi);
        const auto wx = weight[0].const_array(mfi);
        const auto wy = weight[1].const_array(mfi);
        const auto wl = b.wall().const_array(mfi);
        const auto fz = bz.const_array(mfi);
        const auto J = detJ.const_array(mfi);
        const Z0 zf = Z0::of(rough, mfi);
        const int klo = geom.Domain().smallEnd(2), khi = geom.Domain().bigEnd(2);
        amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const int mask = static_cast<int>(wl(i, j, k, kWallMask));
            if (beta(i, j, k) >= amrex::Real(1) || (mask & (kWallRoof | kWallUnder)) == 0) { return; }
            const amrex::Real z0 = zf(i, j);
            auto speed = [&] (int kk) {
                const amrex::Real uc = open_face_mean(uu(i, j, kk), uu(i + 1, j, kk), wx(i, j, kk), wx(i + 1, j, kk));
                const amrex::Real vc = open_face_mean(vv(i, j, kk), vv(i, j + 1, kk), wy(i, j, kk), wy(i, j + 1, kk));
                return std::sqrt(uc * uc + vc * vc);
            };
            const amrex::Real own = speed(k);
            const amrex::Real inv = amrex::Real(1) / (amrex::max(own, umin) * J(i, j, k) * dzeta);
            const amrex::Real d1 = wl(i, j, k, kWallD1z), d2 = wl(i, j, k, kWallD2z);
            const amrex::Real inv_dn = amrex::Real(1) / (J(i, j, k) * dzeta);
            amrex::Real rate = 0, top = 0, heat_own = 0, heat_ref = 0, ho = 0, hr = 0;
            if ((mask & kWallRoof) != 0) {
                const amrex::Real ref = k < khi ? speed(k + 1) : amrex::Real(0);
                const amrex::Real us2 = LAW::ustar2(own, ref, beta(i, j, k), d1, d2, z0, kappa);
                const amrex::Real area = wall_area_fraction(fz(i, j, k), fz(i, j, k + 1), beta(i, j, k));
                rate += area * us2 * inv;
                top = amrex::max(top, us2);
                LAW::heat(us2, beta(i, j, k), d1, d2, z0, kappa, ho, hr);
                heat_own += area * ho * inv_dn;
                heat_ref += area * hr * inv_dn;
            }
            if ((mask & kWallUnder) != 0) {
                const amrex::Real ref = k > klo ? speed(k - 1) : amrex::Real(0);
                const amrex::Real us2 = LAW::ustar2(own, ref, beta(i, j, k), d1, d2, z0, kappa);
                const amrex::Real area = wall_area_fraction(fz(i, j, k + 1), fz(i, j, k), beta(i, j, k));
                rate += area * us2 * inv;
                top = amrex::max(top, us2);
                LAW::heat(us2, beta(i, j, k), d1, d2, z0, kappa, ho, hr);
                heat_own += area * ho * inv_dn;
                heat_ref += area * hr * inv_dn;
            }
            r(i, j, k, 0) = rate;
            r(i, j, k, 1) = rate;
            r(i, j, k, kBuildingUstar2) = top;
            r(i, j, k, kBuildingHeatOwn) = heat_own;
            r(i, j, k, kBuildingHeatRefZ) = heat_ref;
        });
    }
}

//! buildings.wall_k_bound = impinging: in each wall cell, for its walls along x, y and z, the share of the
//! reference cell's kinetic energy that moves towards the wall (towards_wall_share), from the means of the
//! reference cell's faces; the larger of the two where a cell has walls on both sides (with fully blocked
//! faces their reference cells are solid and at rest; with partly blocked ones both walls take the larger
//! share). A reference cell above or below the domain's layers gives 0; one beyond a lateral face is a ghost
//! cell and holds the boundary condition's values, as for the law's reference speed.
void towards_wall_shares (const Buildings& b, const amrex::Geometry& geom, const amrex::MultiFab& u, const amrex::MultiFab& v,
                          const amrex::MultiFab& w, amrex::MultiFab& rate_mf)
{
    const int klo = geom.Domain().smallEnd(2), khi = geom.Domain().bigEnd(2);
    for (amrex::MFIter mfi(rate_mf, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const auto r = rate_mf.array(mfi);
        const auto uu = u.const_array(mfi);
        const auto vv = v.const_array(mfi);
        const auto ww = w.const_array(mfi);
        const auto beta = b.beta().const_array(mfi);
        const auto wl = b.wall().const_array(mfi);
        amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const int mask = static_cast<int>(wl(i, j, k, kWallMask));
            if (beta(i, j, k) >= amrex::Real(1) || mask == 0) { return; }
            const amrex::Real half = amrex::Real(0.5);
            auto uc = [&] (int ii, int jj, int kk) { return half * (uu(ii, jj, kk) + uu(ii + 1, jj, kk)); };
            auto vc = [&] (int ii, int jj, int kk) { return half * (vv(ii, jj, kk) + vv(ii, jj + 1, kk)); };
            auto wc = [&] (int ii, int jj, int kk) { return half * (ww(ii, jj, kk) + ww(ii, jj, kk + 1)); };
            amrex::Real sx = 0, sy = 0, sz = 0;
            // A wall on the cell's low side: towards it is the negative direction.
            if ((mask & kWallXlo) != 0) { sx = amrex::max(sx, towards_wall_share(-uc(i + 1, j, k), vc(i + 1, j, k), wc(i + 1, j, k))); }
            if ((mask & kWallXhi) != 0) { sx = amrex::max(sx, towards_wall_share(uc(i - 1, j, k), vc(i - 1, j, k), wc(i - 1, j, k))); }
            if ((mask & kWallYlo) != 0) { sy = amrex::max(sy, towards_wall_share(-vc(i, j + 1, k), uc(i, j + 1, k), wc(i, j + 1, k))); }
            if ((mask & kWallYhi) != 0) { sy = amrex::max(sy, towards_wall_share(vc(i, j - 1, k), uc(i, j - 1, k), wc(i, j - 1, k))); }
            if ((mask & kWallRoof) != 0 && k < khi) { sz = amrex::max(sz, towards_wall_share(-wc(i, j, k + 1), uc(i, j, k + 1), vc(i, j, k + 1))); }
            if ((mask & kWallUnder) != 0 && k > klo) { sz = amrex::max(sz, towards_wall_share(wc(i, j, k - 1), uc(i, j, k - 1), vc(i, j, k - 1))); }
            r(i, j, k, kBuildingTowardsX) = sx;
            r(i, j, k, kBuildingTowardsY) = sy;
            r(i, j, k, kBuildingTowardsZ) = sz;
        });
    }
}

//! buildings.wall_k_speed = cell_mean: the largest u*^2 of each wall cell's walls at the cell's
//! root-mean-square speeds (cell_mean_square), in component kBuildingUstar2K. The distances, the
//! reference cells and the floor are the law's (roof_rates and the sides' kernels of update).
void wall_k_ustar2 (const Buildings& b, const std::array<amrex::MultiFab, 3>& weight, const amrex::Geometry& geom,
                    const amrex::MultiFab& u, const amrex::MultiFab& v, const amrex::MultiFab& w, amrex::Real z0,
                    amrex::Real kappa, amrex::MultiFab& rate_mf)
{
    const int klo = geom.Domain().smallEnd(2), khi = geom.Domain().bigEnd(2);
    for (amrex::MFIter mfi(rate_mf, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const auto r = rate_mf.array(mfi);
        const auto uu = u.const_array(mfi);
        const auto vv = v.const_array(mfi);
        const auto ww = w.const_array(mfi);
        const auto beta = b.beta().const_array(mfi);
        const auto wx = weight[0].const_array(mfi);
        const auto wy = weight[1].const_array(mfi);
        const auto wz = weight[2].const_array(mfi);
        const auto wl = b.wall().const_array(mfi);
        amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const int mask = static_cast<int>(wl(i, j, k, kWallMask));
            if (beta(i, j, k) >= amrex::Real(1) || mask == 0) { return; }
            auto u2 = [&] (int ii, int jj, int kk) { return cell_mean_square(uu(ii, jj, kk), uu(ii + 1, jj, kk), wx(ii, jj, kk), wx(ii + 1, jj, kk)); };
            auto v2 = [&] (int ii, int jj, int kk) { return cell_mean_square(vv(ii, jj, kk), vv(ii, jj + 1, kk), wy(ii, jj, kk), wy(ii, jj + 1, kk)); };
            auto w2 = [&] (int ii, int jj, int kk) { return cell_mean_square(ww(ii, jj, kk), ww(ii, jj, kk + 1), wz(ii, jj, kk), wz(ii, jj, kk + 1)); };
            const amrex::Real b0 = beta(i, j, k);
            amrex::Real top = 0;
            if ((mask & (kWallRoof | kWallUnder)) != 0) {
                const amrex::Real own = std::sqrt(u2(i, j, k) + v2(i, j, k));
                const amrex::Real d1 = wl(i, j, k, kWallD1z), d2 = wl(i, j, k, kWallD2z);
                if ((mask & kWallRoof) != 0) {
                    const amrex::Real ref = k < khi ? std::sqrt(u2(i, j, k + 1) + v2(i, j, k + 1)) : amrex::Real(0);
                    top = amrex::max(top, form7_ustar2(own, ref, b0, d1, d2, z0, kappa));
                }
                if ((mask & kWallUnder) != 0) {
                    const amrex::Real ref = k > klo ? std::sqrt(u2(i, j, k - 1) + v2(i, j, k - 1)) : amrex::Real(0);
                    top = amrex::max(top, form7_ustar2(own, ref, b0, d1, d2, z0, kappa));
                }
            }
            if ((mask & (kWallXlo | kWallXhi)) != 0) {
                const amrex::Real own = std::sqrt(v2(i, j, k) + w2(i, j, k));
                const amrex::Real d1 = wl(i, j, k, kWallD1x), d2 = wl(i, j, k, kWallD2x);
                if ((mask & kWallXlo) != 0) { top = amrex::max(top, form7_ustar2(own, std::sqrt(v2(i + 1, j, k) + w2(i + 1, j, k)), b0, d1, d2, z0, kappa)); }
                if ((mask & kWallXhi) != 0) { top = amrex::max(top, form7_ustar2(own, std::sqrt(v2(i - 1, j, k) + w2(i - 1, j, k)), b0, d1, d2, z0, kappa)); }
            }
            if ((mask & (kWallYlo | kWallYhi)) != 0) {
                const amrex::Real own = std::sqrt(u2(i, j, k) + w2(i, j, k));
                const amrex::Real d1 = wl(i, j, k, kWallD1y), d2 = wl(i, j, k, kWallD2y);
                if ((mask & kWallYlo) != 0) { top = amrex::max(top, form7_ustar2(own, std::sqrt(u2(i, j + 1, k) + w2(i, j + 1, k)), b0, d1, d2, z0, kappa)); }
                if ((mask & kWallYhi) != 0) { top = amrex::max(top, form7_ustar2(own, std::sqrt(u2(i, j - 1, k) + w2(i, j - 1, k)), b0, d1, d2, z0, kappa)); }
            }
            r(i, j, k, kBuildingUstar2K) = top;
        });
    }
}

}   // namespace

void BuildingForcing::set_ground_roughness (const amrex::MultiFab& map)
{
    if (m_b == nullptr || !m_immersed_ground) {
        amrex::Abort("steer: BuildingForcing::set_ground_roughness needs an immersed ground (terrain.representation = immersed_forcing or hybrid)");
    }
    check_roughness_map("BuildingForcing::set_ground_roughness", map, m_rate);
    m_z0_map = &map;
}

void BuildingForcing::update (const amrex::MultiFab& u, const amrex::MultiFab& v, const amrex::MultiFab& w)
{
    // The lee turn does not depend on the wall law (it reads m_weight, which build sets either way).
    m_lee.update(u, v, m_weight);
    if (!wall_law()) { return; }
    const amrex::Real z0 = m_z0, kappa = amrex::Real(0.41), umin = kBuildingMinSpeed;
    m_rate.setVal(0.0);
    // Roofs and undersides: on u and v.
    if (m_needs_z0_map && m_z0_map == nullptr) {
        amrex::Abort("steer: BuildingForcing::update: the immersed ground's roughness is a map (bc.surface_z0_file) and none was set");
    }
    if (m_immersed_ground && m_z0_map != nullptr) {
        roof_rates<ExactLaw, MapZ0>(*m_b, m_weight, *m_detJ, m_geom, u, v, ground_roughness(), kappa, umin, m_rate);
    } else if (m_immersed_ground) {
        roof_rates<ExactLaw, UniformZ0>(*m_b, m_weight, *m_detJ, m_geom, u, v, Roughness(z0), kappa, umin, m_rate);
    } else {
        roof_rates<FlooredLaw, UniformZ0>(*m_b, m_weight, *m_detJ, m_geom, u, v, Roughness(z0), kappa, umin, m_rate);
    }
    if (side_law()) {
        // Sides normal to x: on v and w. The reference cell is the next one out along x. Only a
        // partial cell weighs it (beta > 0), and such a cell has one wall along x, facing away
        // from a cell that is not solid (Buildings_K.H: wall_on_low_side; an immersed ground has no
        // side walls, and its roofs follow ground_roof).
        const amrex::Real dx = m_geom.CellSize(0), dy = m_geom.CellSize(1);
        for (amrex::MFIter mfi(m_rate, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            const auto r = m_rate.array(mfi);
            const auto vv = v.const_array(mfi);
            const auto ww = w.const_array(mfi);
            const auto beta = m_b->beta().const_array(mfi);
            const auto wy = m_weight[1].const_array(mfi);
            const auto wz = m_weight[2].const_array(mfi);
            const auto wl = m_b->wall().const_array(mfi);
            const auto fx = m_b->beta_face(0).const_array(mfi);
            amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                const int mask = static_cast<int>(wl(i, j, k, kWallMask));
                if (beta(i, j, k) >= amrex::Real(1) || (mask & (kWallXlo | kWallXhi)) == 0) { return; }
                auto speed = [&] (int ii) {
                    const amrex::Real vc = open_face_mean(vv(ii, j, k), vv(ii, j + 1, k), wy(ii, j, k), wy(ii, j + 1, k));
                    const amrex::Real wc = open_face_mean(ww(ii, j, k), ww(ii, j, k + 1), wz(ii, j, k), wz(ii, j, k + 1));
                    return std::sqrt(vc * vc + wc * wc);
                };
                const amrex::Real own = speed(i);
                const amrex::Real inv = amrex::Real(1) / (amrex::max(own, umin) * dx);
                const amrex::Real d1 = wl(i, j, k, kWallD1x), d2 = wl(i, j, k, kWallD2x);
                amrex::Real rate = 0, top = r(i, j, k, kBuildingUstar2), heat_own = 0, heat_ref = 0, ho = 0, hr = 0;
                if ((mask & kWallXlo) != 0) {
                    const amrex::Real us2 = form7_ustar2(own, speed(i + 1), beta(i, j, k), d1, d2, z0, kappa);
                    const amrex::Real area = wall_area_fraction(fx(i, j, k), fx(i + 1, j, k), beta(i, j, k));
                    rate += area * us2 * inv;
                    top = amrex::max(top, us2);
                    form7_heat_velocities(us2, beta(i, j, k), d1, d2, z0, kappa, ho, hr);
                    heat_own += area * ho / dx;
                    heat_ref += area * hr / dx;
                }
                if ((mask & kWallXhi) != 0) {
                    const amrex::Real us2 = form7_ustar2(own, speed(i - 1), beta(i, j, k), d1, d2, z0, kappa);
                    const amrex::Real area = wall_area_fraction(fx(i + 1, j, k), fx(i, j, k), beta(i, j, k));
                    rate += area * us2 * inv;
                    top = amrex::max(top, us2);
                    form7_heat_velocities(us2, beta(i, j, k), d1, d2, z0, kappa, ho, hr);
                    heat_own += area * ho / dx;
                    heat_ref += area * hr / dx;
                }
                r(i, j, k, 1) += rate;
                r(i, j, k, 2) += rate;
                r(i, j, k, kBuildingUstar2) = top;
                r(i, j, k, kBuildingHeatOwn) += heat_own;
                r(i, j, k, kBuildingHeatRefX) = heat_ref;
            });
        }
        // Sides normal to y: on u and w.
        for (amrex::MFIter mfi(m_rate, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            const auto r = m_rate.array(mfi);
            const auto uu = u.const_array(mfi);
            const auto ww = w.const_array(mfi);
            const auto beta = m_b->beta().const_array(mfi);
            const auto wx = m_weight[0].const_array(mfi);
            const auto wz = m_weight[2].const_array(mfi);
            const auto wl = m_b->wall().const_array(mfi);
            const auto fy = m_b->beta_face(1).const_array(mfi);
            amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                const int mask = static_cast<int>(wl(i, j, k, kWallMask));
                if (beta(i, j, k) >= amrex::Real(1) || (mask & (kWallYlo | kWallYhi)) == 0) { return; }
                auto speed = [&] (int jj) {
                    const amrex::Real uc = open_face_mean(uu(i, jj, k), uu(i + 1, jj, k), wx(i, jj, k), wx(i + 1, jj, k));
                    const amrex::Real wc = open_face_mean(ww(i, jj, k), ww(i, jj, k + 1), wz(i, jj, k), wz(i, jj, k + 1));
                    return std::sqrt(uc * uc + wc * wc);
                };
                const amrex::Real own = speed(j);
                const amrex::Real inv = amrex::Real(1) / (amrex::max(own, umin) * dy);
                const amrex::Real d1 = wl(i, j, k, kWallD1y), d2 = wl(i, j, k, kWallD2y);
                amrex::Real rate = 0, top = r(i, j, k, kBuildingUstar2), heat_own = 0, heat_ref = 0, ho = 0, hr = 0;
                if ((mask & kWallYlo) != 0) {
                    const amrex::Real us2 = form7_ustar2(own, speed(j + 1), beta(i, j, k), d1, d2, z0, kappa);
                    const amrex::Real area = wall_area_fraction(fy(i, j, k), fy(i, j + 1, k), beta(i, j, k));
                    rate += area * us2 * inv;
                    top = amrex::max(top, us2);
                    form7_heat_velocities(us2, beta(i, j, k), d1, d2, z0, kappa, ho, hr);
                    heat_own += area * ho / dy;
                    heat_ref += area * hr / dy;
                }
                if ((mask & kWallYhi) != 0) {
                    const amrex::Real us2 = form7_ustar2(own, speed(j - 1), beta(i, j, k), d1, d2, z0, kappa);
                    const amrex::Real area = wall_area_fraction(fy(i, j + 1, k), fy(i, j, k), beta(i, j, k));
                    rate += area * us2 * inv;
                    top = amrex::max(top, us2);
                    form7_heat_velocities(us2, beta(i, j, k), d1, d2, z0, kappa, ho, hr);
                    heat_own += area * ho / dy;
                    heat_ref += area * hr / dy;
                }
                r(i, j, k, 0) += rate;
                r(i, j, k, 2) += rate;
                r(i, j, k, kBuildingUstar2) = top;
                r(i, j, k, kBuildingHeatOwn) += heat_own;
                r(i, j, k, kBuildingHeatRefY) = heat_ref;
            });
        }
    }
    if (m_k_cell_mean) { wall_k_ustar2(*m_b, m_weight, m_geom, u, v, w, z0, kappa, m_rate); }
    if (m_k_towards) { towards_wall_shares(*m_b, m_geom, u, v, w, m_rate); }
    // Outside a non-periodic side face the ground (or building) continues as the nearest domain column, as beta
    // and the wall bits do. The u (v) point on an outflow face then takes the edge column's whole rate, not
    // the mean of it and 0 (add_sink, add_to_implicit).
    image_ghost_columns(m_rate, m_geom);
}

void BuildingForcing::add_sink (const amrex::MultiFab& u, const amrex::MultiFab& v, const amrex::MultiFab& w, amrex::MultiFab& Ru,
                                amrex::MultiFab& Rv, amrex::MultiFab& Rw) const
{
    m_lee.add_sink(w, Rw);
    if (!wall_law()) { return; }
    const amrex::MultiFab* q[3] = {&u, &v, &w};
    amrex::MultiFab* R[3] = {&Ru, &Rv, &Rw};
    // w has no wall parallel to it without the sides' law.
    const int nc = side_law() ? 3 : 2;
    for (int c = 0; c < nc; ++c) {
        const int di = (c == 0) ? 1 : 0, dj = (c == 1) ? 1 : 0, dk = (c == 2) ? 1 : 0;
        for (amrex::MFIter mfi(*R[c], amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            const auto r = m_rate.const_array(mfi, c);
            const auto x = q[c]->const_array(mfi);
            const auto a = R[c]->array(mfi);
            amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                a(i, j, k) += amrex::Real(0.5) * (r(i - di, j - dj, k - dk) + r(i, j, k)) * x(i, j, k);
            });
        }
    }
}

void BuildingForcing::close_viscous_fluxes (const amrex::Array<const amrex::MultiFab*, AMREX_SPACEDIM>& open,
                                            amrex::Array<amrex::Array<amrex::MultiFab, AMREX_SPACEDIM>, AMREX_SPACEDIM>& G) const
{
    if (!wall_law()) { return; }
    // Walls normal to d: z alone without the sides' law.
    for (int d = side_law() ? 0 : 2; d < 3; ++d) {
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
    if (!m_spacing.empty()) {
        // An immersed ground: u and v across the top face of a roof cell, over the distance between the
        // two cells' fluid centroids (make_centroid_spacing). The face at k lies on the roof cell k - 1.
        for (int c = 0; c < 2; ++c) {
            const int di = (c == 0) ? 1 : 0, dj = (c == 1) ? 1 : 0;
            amrex::MultiFab& Gcz = G[static_cast<std::size_t>(c)][2];
            for (amrex::MFIter mfi(Gcz, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                const auto g = Gcz.array(mfi);
                const auto sp = m_spacing.const_array(mfi);
                amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    g(i, j, k) *= amrex::Real(0.5) * (sp(i - di, j - dj, k - 1) + sp(i, j, k - 1));
                });
            }
        }
    }
}

void BuildingForcing::make_centroid_spacing ()
{
    // s = (cell-centre spacing) / (d2 - d1) on a roof cell with a reference cell above, else 1. d1 and d2
    // are the build's (from a surface: the mean heights of the two cells' fluid, BuildingsSurface.cpp). Where
    // the ground is level across the cell,
    //   d2 - d1 = (1 - beta) Delta_n / 2 + Delta_ref / 2,  spacing = Delta_n / 2 + Delta_ref / 2,
    // so s >= 1, and s = 1 where beta = 0. On the cells and their ghost layer (wall() has one: periodic
    // images, else the nearest domain column; below and above the domain no bits, so s = 1).
    const amrex::MultiFab& wall = m_b->wall();
    m_spacing.define(wall.boxArray(), wall.DistributionMap(), 1, 1);
    m_spacing.setVal(1.0);
    const amrex::Real dzeta = m_geom.CellSize(2);
    const amrex::Box gdom = amrex::grow(m_geom.Domain(), 2, 1);
    for (amrex::MFIter mfi(m_spacing, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const amrex::Box bx = mfi.growntilebox(1) & amrex::grow(gdom, amrex::IntVect(1, 1, -1));
        const auto sp = m_spacing.array(mfi);
        const auto wl = wall.const_array(mfi);
        const auto J = m_detJ->const_array(mfi);
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const int mask = static_cast<int>(wl(i, j, k, kWallMask));
            const amrex::Real d1 = wl(i, j, k, kWallD1z), d2 = wl(i, j, k, kWallD2z);
            if ((mask & kWallRoof) == 0 || !(d2 > d1)) { return; }
            const amrex::Real centres = amrex::Real(0.5) * (J(i, j, k) + J(i, j, k + 1)) * dzeta;
            sp(i, j, k) = centres / (d2 - d1);
        });
    }
}

void BuildingForcing::apply_rows (const amrex::MultiFab& u, const amrex::MultiFab& v, const amrex::MultiFab& w, amrex::MultiFab& Ru,
                                  amrex::MultiFab& Rv, amrex::MultiFab& Rw) const
{
    const amrex::MultiFab* q[3] = {&u, &v, &w};
    amrex::MultiFab* R[3] = {&Ru, &Rv, &Rw};
    for (int c = 0; c < 3; ++c) {
        for (amrex::MFIter mfi(*R[c], amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            const auto a = R[c]->array(mfi);
            const auto x = q[c]->const_array(mfi);
            const auto b = m_b->beta_face(c).const_array(mfi);
            const int kg = ground_row(c, m_geom);
            amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                if (b(i, j, k) == amrex::Real(1) && k != kg) { a(i, j, k) = x(i, j, k); }
            });
        }
    }
}

void BuildingForcing::add_to_implicit (int c, const amrex::Array<const amrex::MultiFab*, AMREX_SPACEDIM>& open, amrex::MultiFab& A) const
{
    const int di = (c == 0) ? 1 : 0, dj = (c == 1) ? 1 : 0, dk = (c == 2) ? 1 : 0;
    if (c == 2) { m_lee.add_to_implicit(A); }
    if (wall_law() && (c < 2 || side_law())) {
        for (amrex::MFIter mfi(A, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            const auto a = A.array(mfi);
            const auto r = m_rate.const_array(mfi, c);
            // Not on the ground's w: that row is the boundary conditions' identity.
            const int kg = ground_row(c, m_geom);
            amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                if (k != kg) { a(i, j, k, coef_P) += amrex::Real(0.5) * (r(i - di, j - dj, k - dk) + r(i, j, k)); }
            });
        }
        // The couplings through the wall faces normal to d, as close_viscous_fluxes. The whole
        // coupling is scaled, its upwind weight too (the open mass flux has already reduced that
        // one): this changes the rate of convergence, not the fixed point. a_P keeps the closed
        // part, so the row stays diagonally dominant.
        for (int d = side_law() ? 0 : 2; d < 3; ++d) {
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
        if (!m_spacing.empty() && c < 2) {
            // The centroid spacing of close_viscous_fluxes: the couplings across a roof cell's top face grow by
            // s >= 1, and a_P by the same amount, so a_P = sum a_nb still holds.
            for (amrex::MFIter mfi(A, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                const auto a = A.array(mfi);
                const auto sp = m_spacing.const_array(mfi);
                amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    const amrex::Real sb = amrex::Real(0.5) * (sp(i - di, j - dj, k - 1) + sp(i, j, k - 1));
                    const amrex::Real st = amrex::Real(0.5) * (sp(i - di, j - dj, k) + sp(i, j, k));
                    a(i, j, k, coef_P) += (sb - 1) * a(i, j, k, coef_ZM) + (st - 1) * a(i, j, k, coef_ZP);
                    a(i, j, k, coef_ZM) *= sb;
                    a(i, j, k, coef_ZP) *= st;
                });
            }
        }
    }
    for (amrex::MFIter mfi(A, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const auto a = A.array(mfi);
        const auto b = m_b->beta_face(c).const_array(mfi);
        const int kg = ground_row(c, m_geom);
        amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            if (b(i, j, k) == amrex::Real(1) && k != kg) {
                for (int n = 0; n < n_implicit_coefs; ++n) { a(i, j, k, n) = 0; }
                a(i, j, k, coef_P) = 1;
            }
        });
    }
}

void BuildingForcing::add_fixed_rows (int c, amrex::MultiFab& mask) const
{
    for (amrex::MFIter mfi(mask, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const auto m = mask.array(mfi);
        const auto b = m_b->beta_face(c).const_array(mfi);
        const int kg = ground_row(c, m_geom);
        amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            if (b(i, j, k) == amrex::Real(1) && k != kg) { m(i, j, k) = 1; }
        });
    }
}

amrex::Long count_sealed_fluid_cells (const Buildings& b, const amrex::Geometry& geom)
{
    // Each fluid cell takes the largest label among those it reaches through an open
    // face, until nothing changes: one label per connected region.
    const amrex::MultiFab& beta = b.beta();
    // amrex::Long labels: the cell count of a domain can pass the range of int.
    amrex::FabArray<amrex::BaseFab<amrex::Long>> label(beta.boxArray(), beta.DistributionMap(), 1, 1);
    const amrex::Box& dom = geom.Domain();
    const auto lo = amrex::lbound(dom);
    const auto len = amrex::length(dom);
    label.setVal(amrex::Long(-1));
    for (amrex::MFIter mfi(label, false); mfi.isValid(); ++mfi) {
        const auto l = label.array(mfi);
        const auto bc = beta.const_array(mfi);
        amrex::ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            l(i, j, k) = bc(i, j, k) < amrex::Real(1) ? sealed_cell_label(i, j, k, lo, len) : amrex::Long(-1);
        });
    }
    for (;;) {
        label.FillBoundary(geom.periodicity());
        amrex::ReduceOps<amrex::ReduceOpSum> op;
        amrex::ReduceData<amrex::Long> data(op);
        for (amrex::MFIter mfi(label, false); mfi.isValid(); ++mfi) {
            const auto l = label.array(mfi);
            const auto bx = b.beta_face(0).const_array(mfi);
            const auto by = b.beta_face(1).const_array(mfi);
            const auto bz = b.beta_face(2).const_array(mfi);
            const amrex::Real one = 1;
            op.eval(mfi.validbox(), data, [=] AMREX_GPU_DEVICE (int i, int j, int k) -> amrex::GpuTuple<amrex::Long>
            {
                if (l(i, j, k) < 0) { return {amrex::Long(0)}; }
                amrex::Long m = l(i, j, k);
                if (bx(i, j, k) < one) { m = amrex::max(m, l(i - 1, j, k)); }
                if (bx(i + 1, j, k) < one) { m = amrex::max(m, l(i + 1, j, k)); }
                if (by(i, j, k) < one) { m = amrex::max(m, l(i, j - 1, k)); }
                if (by(i, j + 1, k) < one) { m = amrex::max(m, l(i, j + 1, k)); }
                if (bz(i, j, k) < one && k > lo.z) { m = amrex::max(m, l(i, j, k - 1)); }
                if (bz(i, j, k + 1) < one && k < lo.z + len.z - 1) { m = amrex::max(m, l(i, j, k + 1)); }
                const bool changed = m != l(i, j, k);
                l(i, j, k) = m;
                return {changed ? amrex::Long(1) : amrex::Long(0)};
            });
        }
        amrex::Long changed = amrex::get<0>(data.value(op));
        amrex::ParallelDescriptor::ReduceLongSum(changed);
        if (changed == 0) { break; }
    }
    amrex::Long top = -1;
    {
        amrex::ReduceOps<amrex::ReduceOpMax> opm;
        amrex::ReduceData<amrex::Long> datam(opm);
        for (amrex::MFIter mfi(label, false); mfi.isValid(); ++mfi) {
            const auto l = label.const_array(mfi);
            opm.eval(mfi.validbox(), datam, [=] AMREX_GPU_DEVICE (int i, int j, int k) -> amrex::GpuTuple<amrex::Long>
            {
                return {l(i, j, k)};
            });
        }
        top = amrex::get<0>(datam.value(opm));
        amrex::ParallelDescriptor::ReduceLongMax(top);
    }
    amrex::ReduceOps<amrex::ReduceOpSum> op;
    amrex::ReduceData<amrex::Long> data(op);
    for (amrex::MFIter mfi(label, false); mfi.isValid(); ++mfi) {
        const auto l = label.const_array(mfi);
        op.eval(mfi.validbox(), data, [=] AMREX_GPU_DEVICE (int i, int j, int k) -> amrex::GpuTuple<amrex::Long>
        {
            return {(l(i, j, k) >= 0 && l(i, j, k) != top) ? amrex::Long(1) : amrex::Long(0)};
        });
    }
    amrex::Long sealed = amrex::get<0>(data.value(op));
    amrex::ParallelDescriptor::ReduceLongSum(sealed);
    return sealed;
}

} // namespace steer
