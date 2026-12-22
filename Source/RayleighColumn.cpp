// The map of a Rayleigh layer with a base per column (RayleighColumn.H).
#include "RayleighColumn.H"

#include "GroundHeatFlux.H"
#include "TerrainSurface.H"

#include <AMReX.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParallelReduce.H>
#include <AMReX_Reduce.H>

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace steer {

namespace {

//! The least and the largest value of the valid columns (every rank).
void min_max (const amrex::MultiFab& zi, amrex::Real& lo, amrex::Real& hi)
{
    amrex::ReduceOps<amrex::ReduceOpMin, amrex::ReduceOpMax> ops;
    amrex::ReduceData<amrex::Real, amrex::Real> data(ops);
    for (amrex::MFIter mfi(zi, false); mfi.isValid(); ++mfi) {
        const auto a = zi.const_array(mfi);
        ops.eval(mfi.validbox(), data, [=] AMREX_GPU_DEVICE (int i, int j, int k) -> amrex::GpuTuple<amrex::Real, amrex::Real> {
            return {a(i, j, k), a(i, j, k)};
        });
    }
    const auto r = data.value();
    lo = amrex::get<0>(r);
    hi = amrex::get<1>(r);
    amrex::ParallelAllReduce::Min(lo, amrex::ParallelDescriptor::Communicator());
    amrex::ParallelAllReduce::Max(hi, amrex::ParallelDescriptor::Communicator());
}

} // namespace

void read_rayleigh_zi_map (const std::string& file, int k, double power, const amrex::Geometry& geom,
                           const amrex::BoxArray& cell_ba, const amrex::DistributionMapping& dm, amrex::MultiFab& zi)
{
    // The floor is checked on the points: a column's value is a convex mean of them, so no column is below the least
    // point, and one point of 0 among larger ones would pass a check of the columns. Finite values and the upper
    // limit are the shared reader's checks.
    const TerrainPoints pts = read_xyz_points(file, "bc.rayleigh_zi_file");
    long small = 0;
    double least = rayleigh_column::kMaxZi;
    for (const double v : pts.z) {
        if (std::isnan(v)) { continue; }
        if (v < rayleigh_column::kMinZi) { ++small; }
        least = std::min(least, v);
    }
    if (small > 0) {
        char b[320];
        std::snprintf(b, sizeof(b), "steer: bc.rayleigh_zi_file = %s: %ld points have zi below %g m (the least is %g m); "
                      "every zi must be at least %g m (the layer's depth is bc.rayleigh_zi_depth times zi)", file.c_str(),
                      small, rayleigh_column::kMinZi, least, rayleigh_column::kMinZi);
        amrex::Abort(b);
    }
    read_ground_flux_map(file, "bc.rayleigh_zi_file", k, power, rayleigh_column::kMaxZi, "zi", "m", geom, cell_ba, dm, zi);
}

std::string rayleigh_zi_summary (const amrex::MultiFab& zi)
{
    amrex::Real lo = 0, hi = 0;
    min_max(zi, lo, hi);
    char b[120];
    std::snprintf(b, sizeof(b), "min %g, max %g m", static_cast<double>(lo), static_cast<double>(hi));
    return b;
}

} // namespace steer
