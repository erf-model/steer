#include "Mesh.H"

#include "HybridTerrain.H"
#include "SurfaceRoughness.H"
#include "TerrainSurface.H"
#include "ZLevels.H"

#include <ERF_IndexDefines.H>
#include <ERF_TerrainMetrics.H>
#include <ERF_Utils.H>

#include <AMReX_ParallelReduce.H>
#include <AMReX_Print.H>

#include <cmath>
#include <limits>
#include <cstdio>
#include <iomanip>
#include <sstream>

namespace steer {

namespace {

constexpr amrex::Real kRadToDeg = amrex::Real(57.29577951308232);

// ERF's boundary types for the terrain construction: only symmetry would
// change it (mirrored ghost nodes), and STEER has none yet.
amrex::GpuArray<ERF_BC, AMREX_SPACEDIM * 2> terrain_bc (const amrex::Geometry& geom)
{
    amrex::GpuArray<ERF_BC, AMREX_SPACEDIM * 2> bc{};
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        const ERF_BC side = geom.isPeriodic(d) ? ERF_BC::periodic : ERF_BC::outflow;
        bc[amrex::Orientation(d, amrex::Orientation::low)] = side;
        bc[amrex::Orientation(d, amrex::Orientation::high)] = side;
    }
    return bc;
}

//! Make every ghost node of z_phys_nd stand for the node it represents, at
//! every k. After ERF's construction and FillBoundary two kinds were left:
//!  - ghost columns outside a non-periodic face whose periodic image in the
//!    other direction is a ghost too (corners such as (-1, -1) with x walls
//!    and periodic y): ERF clamps them in both directions, to the column of
//!    (0, 0) instead of (0, ny - 1);
//!  - the rows below the ground and above the top of ghost columns: ERF
//!    extrapolates them before FillBoundary, from the clamped columns, and
//!    FillBoundary does not reach them (they are outside every valid box).
//! Here, after FillBoundary: (1) a node outside a non-periodic face takes
//! the height of the edge node of its own row (clamp only in the
//! non-periodic direction; the edge column's periodic ghosts are already
//! filled); (2) every column's rows below the ground and above the top are
//! recomputed from that column with ERF's own expressions, 2 z_0 - z_1 and
//! z_n + (k - n)(z_n - z_{n-1}), so a valid column keeps its values when
//! nothing above changed it, and a ghost column gets exactly its image's.
//! Every side is periodic or zero-gradient here; a symmetry side (ERF_BC::
//! symmetry, none yet) would need its mirrored ghosts kept instead.
void fill_ghost_columns (amrex::MultiFab& z_phys_nd, const amrex::Geometry& geom)
{
    const amrex::Box& domain = geom.Domain();
    const int domlo_x = domain.smallEnd(0);
    const int domhi_x = domain.bigEnd(0) + 1;   // nodal
    const int domlo_y = domain.smallEnd(1);
    const int domhi_y = domain.bigEnd(1) + 1;
    const int k0 = domain.smallEnd(2);
    const int kn = domain.bigEnd(2) + 1;
    const bool per_x = geom.isPeriodic(0);
    const bool per_y = geom.isPeriodic(1);
    for (amrex::MFIter mfi(z_phys_nd, false); mfi.isValid(); ++mfi) {
        const amrex::Box gbx = mfi.fabbox();
        const auto z = z_phys_nd.array(mfi);
        // The domain's levels this fab holds (a layout split in z, which
        // ERF's construction supports, holds part of them).
        amrex::Box lat = gbx;
        lat.setSmall(2, k0);
        lat.setBig(2, kn);
        lat &= gbx;
        amrex::ParallelFor(lat, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const int ic = per_x ? i : amrex::max(domlo_x, amrex::min(domhi_x, i));
            const int jc = per_y ? j : amrex::max(domlo_y, amrex::min(domhi_y, j));
            if (ic != i || jc != j) { z(i, j, k) = z(ic, jc, k); }
        });
        amrex::Box cols = gbx;
        cols.setSmall(2, k0);
        cols.setBig(2, k0);
        const int klo = gbx.smallEnd(2);
        const int khi = gbx.bigEnd(2);
        amrex::ParallelFor(cols, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            constexpr amrex::Real two = 2;
            // ERF's row below the ground, then (more ghost rows) the same line.
            if (klo <= k0 - 1) { z(i, j, k0 - 1) = two * z(i, j, k0) - z(i, j, k0 + 1); }
            for (int k = k0 - 2; k >= klo; --k) {
                z(i, j, k) = z(i, j, k0) + (k0 - k) * (z(i, j, k0) - z(i, j, k0 + 1));
            }
            for (int k = kn + 1; k <= khi; ++k) {
                z(i, j, k) = z(i, j, kn) + (k - kn) * (z(i, j, kn) - z(i, j, kn - 1));
            }
        });
    }
}

} // namespace

void Mesh::define (const amrex::BoxArray& ba, const amrex::DistributionMapping& dm)
{
    using amrex::IntVect;
    detJ.define(ba, dm, 1, 1);
    ax.define(amrex::convert(ba, IntVect(1, 0, 0)), dm, 1, 1);
    ay.define(amrex::convert(ba, IntVect(0, 1, 0)), dm, 1, 1);
    az.define(amrex::convert(ba, IntVect(0, 0, 1)), dm, 1, 1);
    z_cc.define(ba, dm, 1, 1);
    for (auto* mf : {&detJ, &ax, &ay, &az, &z_cc}) { mf->setVal(0.0); }
    m_min_detJ = 0;   // the minimum of the zeroed detJ, until make_metrics
}

void Mesh::build (const Inputs& in, const amrex::Geometry& geom, amrex::MultiFab& z_phys_nd, const GroundEdit& ground_edit,
                  const LevelsEdit& levels_edit)
{
    if (in.terrain.representation == "immersed_forcing") {
        // The mesh does not follow an immersed ground (ImmersedTerrain.H): its lower face is flat.
        TerrainInputs flat = in.terrain;
        flat.type = "flat";
        fill_terrain_surface(z_phys_nd, geom, flat);
    } else if (in.terrain.representation == "hybrid") {
        // The mesh follows the terrain's lower envelope (HybridTerrain.H); the ground is immersed above it.
        fill_terrain_surface(z_phys_nd, geom, in.terrain);
        make_hybrid_envelope(z_phys_nd, geom, in.terrain.hybrid_half_width);
    } else {
        fill_terrain_surface(z_phys_nd, geom, in.terrain);
    }
    if (ground_edit) { ground_edit(z_phys_nd); }
    build_from_ground(in, geom, z_phys_nd, levels_edit);
}

void Mesh::build_from_ground (const Inputs& in, const amrex::Geometry& geom, amrex::MultiFab& z_phys_nd,
                              const LevelsEdit& levels_edit)
{
    m_zlevels = make_zlevels(in.mesh, geom);
    auto bc = terrain_bc(geom);
    int n_capped = 0;
    make_terrain_fitted_coords(0, geom, z_phys_nd, m_zlevels, bc, in.terrain.smoothing,
                               in.terrain.gamma_m, &n_capped);
    m_quality.stf_capped_levels = n_capped;
    if (levels_edit) { levels_edit(z_phys_nd, m_zlevels); }
    // A node shared by two boxes (or a periodic image) gets one value. Each
    // box computes its own copy and the operators read each box's copy, so
    // two boxes that share a face would compute different values there if the
    // copies differed in the last bits; the sync covers any edit or mapping
    // that leaves two copies. The ghost nodes are refilled to match.
    z_phys_nd.OverrideSync(geom.periodicity());
    z_phys_nd.FillBoundary(geom.periodicity());
    fill_ghost_columns(z_phys_nd, geom);

    make_metrics(geom, z_phys_nd);
    make_quality(geom, z_phys_nd);

    const auto& q = m_quality;
    if (!(q.max_ground_height < m_zlevels.back())) {
        amrex::Abort("steer: the terrain (terrain.type = " + in.terrain.type + ") reaches "
                     + std::to_string(q.max_ground_height) + " m, at or above the top level "
                     + std::to_string(m_zlevels.back()) + " m; raise mesh.prob_hi z");
    }
    if (!(q.min_thickness_ratio > 0) || !(q.min_nodal_thickness_ratio > 0)) {
        amrex::Abort("steer: the terrain-following mesh has inverted or empty cells (min layer thickness "
                     "ratio " + std::to_string(q.min_nodal_thickness_ratio) + "); raise mesh.prob_hi z or "
                     "use terrain.smoothing = 1 (STF; not with nest.names)");
    }
}

void Mesh::adopt (const Mesh& from, const amrex::Geometry& geom, amrex::MultiFab& z_phys_nd)
{
    m_zlevels = from.m_zlevels;
    m_quality.stf_capped_levels = from.m_quality.stf_capped_levels;
    make_metrics(geom, z_phys_nd);
    make_quality(geom, z_phys_nd);
}

namespace {
std::string fmt_real (amrex::Real x)
{
    std::ostringstream os;
    os << std::setprecision(4) << x;
    return os.str();
}
} // namespace

void Mesh::check_restart (const Inputs& in, const amrex::Geometry& geom, amrex::MultiFab& z_phys_nd,
                          const GroundEdit& ground_edit, const LevelsEdit& levels_edit)
{
    amrex::MultiFab rebuilt(z_phys_nd.boxArray(), z_phys_nd.DistributionMap(), 1, z_phys_nd.nGrowVect());
    rebuilt.setVal(0.0);
    build(in, geom, rebuilt, ground_edit, levels_edit);

    // Valid nodes only, within restart_height_tolerance: another compiler
    // (or a GPU build) may contract the multiply-adds of the mesh build
    // differently and land a few ulp away; different inputs move nodes by
    // far more. A NaN on either side is refused too, by d != d, a quiet
    // comparison. The ordered d > tol may still be evaluated for it without a
    // branch (clang), which raises the invalid flag: a run with
    // amrex.fpe_trap_invalid = 1 then stops there instead of at the message.
    const amrex::Real tol = restart_height_tolerance(m_zlevels.back());
    amrex::Real maxdiff = 0;
    long nbad = 0;
    for (amrex::MFIter mfi(z_phys_nd, false); mfi.isValid(); ++mfi) {
        const amrex::Box bx = mfi.validbox();
        const auto a = z_phys_nd.const_array(mfi);
        const auto b = rebuilt.const_array(mfi);
        amrex::ReduceOps<amrex::ReduceOpMax, amrex::ReduceOpSum> op;
        amrex::ReduceData<amrex::Real, long> data(op);
        op.eval(bx, data, [=] AMREX_GPU_DEVICE (int i, int j, int k) -> amrex::GpuTuple<amrex::Real, long> {
            const amrex::Real d = std::abs(a(i, j, k) - b(i, j, k));
            const bool bad = (d != d) || d > tol;
            return {bad ? amrex::Real(0) : d, bad ? 1L : 0L};
        });
        const auto v = data.value();
        maxdiff = amrex::max(maxdiff, amrex::get<0>(v));
        nbad += amrex::get<1>(v);
    }
    amrex::ParallelAllReduce::Sum(nbad, amrex::ParallelDescriptor::Communicator());
    amrex::ParallelAllReduce::Max(maxdiff, amrex::ParallelDescriptor::Communicator());
    if (nbad != 0) {
        amrex::Abort("steer: io.restart: the checkpoint's node heights differ from the ones the "
                     "mesh and terrain inputs give at " + std::to_string(nbad)
                     + " nodes (by more than " + fmt_real(tol) + " m); restart with the inputs the checkpoint was "
                     "written with");
    }
    if (maxdiff > 0) {
        amrex::Print() << "steer: io.restart: the checkpoint's node heights differ from this build's by up to "
                       << maxdiff << " m (within " << tol << " m); the run continues on this build's heights\n";
    }
    // This build's heights, ghost nodes too: a checkpoint written before
    // fill_ghost_columns holds the old corner and below-ground ghost heights,
    // and one from another build may differ in the last bits (checked above).
    amrex::MultiFab::Copy(z_phys_nd, rebuilt, 0, 0, 1, z_phys_nd.nGrowVect());
}

void Mesh::make_metrics (const amrex::Geometry& geom, amrex::MultiFab& z_phys_nd)
{
    make_J(geom, z_phys_nd, detJ);
    m_min_detJ = detJ.min(0);
    make_areas(geom, z_phys_nd, ax, ay, az);
    make_zcc(geom, z_phys_nd, z_cc);
}

void Mesh::make_quality (const amrex::Geometry& geom, const amrex::MultiFab& z_phys_nd)
{
    const auto dx = geom.CellSizeArray();
    const amrex::Real dz = dx[2];
    const amrex::Real hmax_dx = std::max(dx[0], dx[1]);
    const int k0 = geom.Domain().smallEnd(2);
    const int nz = geom.Domain().length(2);

    amrex::Gpu::DeviceVector<amrex::Real> dzlev(nz);
    amrex::Vector<amrex::Real> dzlev_h(nz);
    for (int k = 0; k < nz; ++k) { dzlev_h[k] = m_zlevels[k + 1] - m_zlevels[k]; }
    amrex::Gpu::copy(amrex::Gpu::hostToDevice, dzlev_h.begin(), dzlev_h.end(), dzlev.begin());
    const amrex::Real* dzl = dzlev.data();

    // Per cell: thickness ratio and aspect ratio. Per node: slopes of the
    // coordinate surfaces (and of the ground at k = 0), the nodal layer
    // thickness ratio, the ground height and the top-node displacement. Per
    // first-layer cell: centre height above the mean of its four ground nodes.
    amrex::ReduceOps<amrex::ReduceOpMin, amrex::ReduceOpMax, amrex::ReduceOpMin> cell_ops;
    amrex::ReduceData<amrex::Real, amrex::Real, amrex::Real> cell_data(cell_ops);
    amrex::ReduceOps<amrex::ReduceOpMax, amrex::ReduceOpMax, amrex::ReduceOpMin, amrex::ReduceOpMax,
                     amrex::ReduceOpMax, amrex::ReduceOpMax> node_ops;
    amrex::ReduceData<amrex::Real, amrex::Real, amrex::Real, amrex::Real, amrex::Real, amrex::Real>
        node_data(node_ops);
    const amrex::Real ztop_level = m_zlevels[nz];
    const amrex::Real lowest = std::numeric_limits<amrex::Real>::lowest();
    const amrex::Real big = std::numeric_limits<amrex::Real>::max();

    for (amrex::MFIter mfi(detJ, false); mfi.isValid(); ++mfi) {
        const amrex::Box bx = mfi.validbox();
        const auto J = detJ.const_array(mfi);
        const auto zc = z_cc.const_array(mfi);
        const auto z = z_phys_nd.const_array(mfi);
        cell_ops.eval(bx, cell_data, [=] AMREX_GPU_DEVICE (int i, int j, int k)
            -> amrex::GpuTuple<amrex::Real, amrex::Real, amrex::Real>
        {
            const amrex::Real thick = J(i, j, k) * dz;
            const amrex::Real ratio = thick / dzl[k - k0];
            const amrex::Real aspect = hmax_dx / thick;
            amrex::Real first = big;
            if (k == k0) {
                const amrex::Real ground = amrex::Real(0.25) * (z(i, j, k) + z(i + 1, j, k)
                                                                + z(i, j + 1, k) + z(i + 1, j + 1, k));
                first = zc(i, j, k) - ground;
            }
            return {ratio, aspect, first};
        });

        // Every node of the box; slopes only where the x and y neighbours are
        // in the box too.
        const amrex::Box nbx = amrex::convert(bx, amrex::IntVect(1));
        const int ihi = nbx.bigEnd(0);
        const int jhi = nbx.bigEnd(1);
        node_ops.eval(nbx, node_data, [=] AMREX_GPU_DEVICE (int i, int j, int k)
            -> amrex::GpuTuple<amrex::Real, amrex::Real, amrex::Real, amrex::Real, amrex::Real, amrex::Real>
        {
            amrex::Real s = 0;
            if (i < ihi && j < jhi) {
                const amrex::Real sx = (z(i + 1, j, k) - z(i, j, k)) / dx[0];
                const amrex::Real sy = (z(i, j + 1, k) - z(i, j, k)) / dx[1];
                s = std::sqrt(sx * sx + sy * sy);
            }
            // The ground's step to the next column in x and in y, over the
            // thinner first layer of the two columns (ground nodes only). An
            // empty or inverted first layer gives no step here (no 0/0 under
            // an FPE trap): build() refuses that mesh after this report.
            amrex::Real step = 0;
            if (k == k0) {
                const amrex::Real t0 = z(i, j, k + 1) - z(i, j, k);
                if (i < ihi) {
                    const amrex::Real t1 = z(i + 1, j, k + 1) - z(i + 1, j, k);
                    const amrex::Real t = amrex::min(t0, t1);
                    if (t > 0) { step = std::abs(z(i + 1, j, k) - z(i, j, k)) / t; }
                }
                if (j < jhi) {
                    const amrex::Real t1 = z(i, j + 1, k + 1) - z(i, j + 1, k);
                    const amrex::Real t = amrex::min(t0, t1);
                    if (t > 0) { step = amrex::max(step, std::abs(z(i, j + 1, k) - z(i, j, k)) / t); }
                }
            }
            const bool top = (k == k0 + nz);
            const amrex::Real thick = top ? big : (z(i, j, k + 1) - z(i, j, k)) / dzl[k - k0];
            return {s, (k == k0) ? s : amrex::Real(0), thick, (k == k0) ? z(i, j, k) : lowest,
                    top ? std::abs(z(i, j, k) - ztop_level) : amrex::Real(0), step};
        });
    }
    auto cv = cell_data.value();
    auto nv = node_data.value();
    amrex::Real min_ratio = amrex::get<0>(cv);
    amrex::Real max_aspect = amrex::get<1>(cv);
    amrex::Real min_first = amrex::get<2>(cv);
    amrex::Real max_slope = amrex::get<0>(nv);
    amrex::Real max_ground = amrex::get<1>(nv);
    amrex::Real min_nodal = amrex::get<2>(nv);
    amrex::Real max_height = amrex::get<3>(nv);
    amrex::Real max_top = amrex::get<4>(nv);
    amrex::Real max_step = amrex::get<5>(nv);
    const auto comm = amrex::ParallelDescriptor::Communicator();
    amrex::ParallelAllReduce::Min(min_ratio, comm);
    amrex::ParallelAllReduce::Max(max_aspect, comm);
    amrex::ParallelAllReduce::Min(min_first, comm);
    amrex::ParallelAllReduce::Max(max_slope, comm);
    amrex::ParallelAllReduce::Max(max_ground, comm);
    amrex::ParallelAllReduce::Min(min_nodal, comm);
    amrex::ParallelAllReduce::Max(max_height, comm);
    amrex::ParallelAllReduce::Max(max_top, comm);
    amrex::ParallelAllReduce::Max(max_step, comm);

    m_quality.min_thickness_ratio = min_ratio;
    m_quality.min_nodal_thickness_ratio = min_nodal;
    m_quality.max_ground_height = max_height;
    m_quality.max_top_displacement = max_top;
    m_quality.top_level = ztop_level;
    m_quality.max_aspect_ratio = max_aspect;
    m_quality.min_first_centre_height = min_first;
    m_quality.max_ground_step_layers = max_step;
    m_quality.max_surface_slope_deg = std::atan(max_slope) * kRadToDeg;
    m_quality.max_ground_slope_deg = std::atan(max_ground) * kRadToDeg;
    m_quality.nz = nz;
}

std::string Mesh::quality_report () const
{
    const auto& q = m_quality;
    std::ostringstream os;
    char line[160];
    auto put = [&] (const char* name, double v) {
        std::snprintf(line, sizeof(line), "  %-42s = %.9e\n", name, v);
        os << line;
    };
    os << "steer: mesh quality\n";
    put("min cell thickness / flat layer thickness", q.min_thickness_ratio);
    put("min nodal layer thickness / flat thickness", q.min_nodal_thickness_ratio);
    put("max ground height (m)", q.max_ground_height);
    put("max ground slope (deg)", q.max_ground_slope_deg);
    put("max coordinate-surface slope (deg)", q.max_surface_slope_deg);
    put("max aspect ratio max(dx,dy) / thickness", q.max_aspect_ratio);
    put("max ground step / first layer thickness", q.max_ground_step_layers);
    put("min first-cell centre above ground (m)", q.min_first_centre_height);
    put("max top-node displacement (m)", q.max_top_displacement);
    std::snprintf(line, sizeof(line), "  %-42s = %d of %d\n", "STF levels capped by terrain.gamma_m",
                  q.stf_capped_levels, q.nz);
    os << line;
    if (q.stf_capped_levels > 0) {
        os << "WARNING: the STF smoothing stopped early at " << q.stf_capped_levels
           << " levels (terrain.gamma_m); the terrain is steep for this vertical grid\n";
    }
    if (q.max_ground_step_layers > kGroundStepTested) {
        os << "WARNING: the ground steps by up to " << q.max_ground_step_layers
           << " first layers between neighbouring columns, above the tested " << kGroundStepTested
           << " (Tests/Canonical_RANS/Rampart_2D): on a cliff this abrupt the steady iteration converged slowly; "
           << "thicker first layers or finer horizontal cells lower the number (docs/terrain_coordinates.rst)\n";
    }
    if (q.max_top_displacement > amrex::Real(1.e-6) * q.top_level) {
        os << "WARNING: the terrain imprint reaches the top: top nodes are up to " << q.max_top_displacement
           << " m from the flat top level; raise mesh.prob_hi z\n";
    }
    return os.str();
}

amrex::Real residual_scale_height (const Mesh& mesh, const amrex::Geometry& geom)
{
    const auto& z = mesh.zlevels();
    if (z.empty()) { amrex::Abort("steer: residual_scale_height: the mesh has no levels (not built)"); }
    const amrex::Real depth = z.back() - z.front();
    const amrex::Real box = geom.ProbHi(2) - geom.ProbLo(2);
    const amrex::Real tol = amrex::Real(1000) * std::numeric_limits<amrex::Real>::epsilon() * box;
    return (std::abs(depth - box) <= tol) ? box : depth;
}

amrex::Real free_stream_divergence (const Mesh& mesh, const amrex::Geometry& geom,
                                    const amrex::MultiFab& z_phys_nd, amrex::Real U, amrex::Real V)
{
    const auto dxinv = geom.InvCellSizeArray();
    amrex::ReduceOps<amrex::ReduceOpMax> op;
    amrex::ReduceData<amrex::Real> data(op);
    for (amrex::MFIter mfi(mesh.detJ, false); mfi.isValid(); ++mfi) {
        const amrex::Box bx = mfi.validbox();
        const auto J = mesh.detJ.const_array(mfi);
        const auto Ax = mesh.ax.const_array(mfi);
        const auto Ay = mesh.ay.const_array(mfi);
        const auto z = z_phys_nd.const_array(mfi);
        op.eval(bx, data, [=] AMREX_GPU_DEVICE (int i, int j, int k) -> amrex::GpuTuple<amrex::Real>
        {
            const amrex::Real zx_lo = Compute_h_xi_AtKface(i, j, k, dxinv, z);
            const amrex::Real zx_hi = Compute_h_xi_AtKface(i, j, k + 1, dxinv, z);
            const amrex::Real zy_lo = Compute_h_eta_AtKface(i, j, k, dxinv, z);
            const amrex::Real zy_hi = Compute_h_eta_AtKface(i, j, k + 1, dxinv, z);
            const amrex::Real div = U * (Ax(i + 1, j, k) - Ax(i, j, k)) * dxinv[0]
                                  + V * (Ay(i, j + 1, k) - Ay(i, j, k)) * dxinv[1]
                                  - (U * (zx_hi - zx_lo) + V * (zy_hi - zy_lo)) * dxinv[2];
            return {std::abs(div / J(i, j, k))};
        });
    }
    amrex::Real m = amrex::get<0>(data.value());
    amrex::ParallelAllReduce::Max(m, amrex::ParallelDescriptor::Communicator());
    return m;
}

void Mesh::set_open_faces (const amrex::MultiFab& beta_x, const amrex::MultiFab& beta_y, const amrex::MultiFab& beta_z,
                           const amrex::MultiFab& beta_cell, const amrex::Geometry& geom)
{
    const amrex::MultiFab* b[3] = {&beta_x, &beta_y, &beta_z};
    const amrex::MultiFab* a[3] = {&ax, &ay, &az};
    for (int d = 0; d < 3; ++d) {
        if (b[d]->boxArray() != a[d]->boxArray() || b[d]->DistributionMap() != a[d]->DistributionMap()) {
            amrex::Abort("steer: Mesh::set_open_faces: the face fractions are not on the mesh's layout");
        }
        const auto sd = static_cast<std::size_t>(d);
        m_open[sd].define(a[d]->boxArray(), a[d]->DistributionMap(), 1, a[d]->nGrowVect());
        m_open[sd].setVal(1.0);
        amrex::MultiFab::LinComb(m_open[sd], 1.0, m_open[sd], 0, -1.0, *b[d], 0, 0, 1, 0);
        // Outside a non-periodic side face a face is as open as the nearest domain column's: the u (v) point on an
        // outflow face takes the mean of the two columns' z faces, in the viscous fluxes
        // (BuildingForcing::close_viscous_fluxes) and, with bc.outflow_transport = from_velocity, in the transport
        // fluxes (transport_fluxes; mirror, the default, sets those beyond the face itself).
        image_ghost_columns(m_open[sd], geom);
        m_flux_area[sd].define(a[d]->boxArray(), a[d]->DistributionMap(), 1, a[d]->nGrowVect());
        amrex::MultiFab::Copy(m_flux_area[sd], *a[d], 0, 0, 1, a[d]->nGrowVect());
        amrex::MultiFab::Multiply(m_flux_area[sd], m_open[sd], 0, 0, 1, a[d]->nGrowVect());
    }
    m_fluid.define(detJ.boxArray(), detJ.DistributionMap(), 1, 0);
    for (amrex::MFIter mfi(m_fluid, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const auto f = m_fluid.array(mfi);
        const auto bc = beta_cell.const_array(mfi);
        amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            f(i, j, k) = bc(i, j, k) < amrex::Real(1) ? amrex::Real(1) : amrex::Real(0);
        });
    }
    m_has_open = true;
}

} // namespace steer
