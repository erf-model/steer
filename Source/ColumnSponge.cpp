#include "ColumnSponge.H"

#include <AMReX.H>

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace steer {

namespace {

std::string num (amrex::Real x)
{
    char b[64];
    std::snprintf(b, sizeof(b), "%.6g", static_cast<double>(x));
    return b;
}

} // namespace

bool column_sponge_driven (const InitOptions& iopt, const ForcingOptions& fopt)
{
    return iopt.first_guess == InitOptions::FirstGuess::column && fopt.coriolis.enabled
           && std::isfinite(fopt.coriolis.latitude) && std::isfinite(iopt.column_low_latitude_cutoff)
           && std::abs(fopt.coriolis.latitude) < iopt.column_low_latitude_cutoff;
}

std::vector<std::string> check_column_sponge (const InitOptions& iopt, const ForcingOptions& fopt, const BoundaryInputs& bin,
                                              bool restart)
{
    std::vector<std::string> err;
    const bool column = iopt.first_guess == InitOptions::FirstGuess::column;
    const bool geo = fopt.coriolis.enabled && fopt.coriolis.geostrophic;
    const bool driven = column_sponge_driven(iopt, fopt);
    const bool sponge = iopt.column_velocity_sponge_height > 0;
    if (column) {
        const bool cutoff_given = std::find(iopt.given.begin(), iopt.given.end(), "column_low_latitude_cutoff") != iopt.given.end();
        if (cutoff_given && !fopt.coriolis.enabled) {
            err.emplace_back("init.column_low_latitude_cutoff has no effect without forcing.coriolis = 1 (the column has no "
                             "Coriolis term at any latitude)");
        }
        if (sponge && !geo) {
            err.emplace_back("init.column_velocity_sponge_height needs forcing.geostrophic = 1: the sponge relaxes u and v to "
                             "the geostrophic wind (forcing.ug, forcing.vg)");
        }
        if (driven && !geo) {
            err.emplace_back("forcing.latitude = " + num(fopt.coriolis.latitude) + " is below init.column_low_latitude_cutoff = "
                             + num(iopt.column_low_latitude_cutoff) + ": the column has no Coriolis term and is driven by its "
                             "velocity sponge towards the geostrophic wind; set forcing.geostrophic = 1 with forcing.ug, "
                             "forcing.vg (the top wind), or init.column_low_latitude_cutoff = 0 (Coriolis at every latitude)");
        }
        // A steady stable column driven by the sponge does not converge (the surface search stalls, as it does with
        // Coriolis below about 0.5 degrees); the marching column with the held finish does.
        const bool stable_mol = iopt.column_stability == InitOptions::ColumnStability::mol && iopt.column_mol > 0;
        if (driven && stable_mol && !(iopt.column_time > 0)) {
            err.emplace_back("init.column_mol > 0 (stable) with the sponge-driven column (forcing.latitude below "
                             "init.column_low_latitude_cutoff): the steady column does not converge; set init.column_time > 0 "
                             "with init.column_finish = hold_theta");
        }
        if (driven && !sponge) {
            err.emplace_back("forcing.latitude = " + num(fopt.coriolis.latitude) + " is below init.column_low_latitude_cutoff = "
                             + num(iopt.column_low_latitude_cutoff) + ": the column has no Coriolis term and needs "
                             "init.column_velocity_sponge_height (the height above which u and v relax to the top wind), or "
                             "init.column_low_latitude_cutoff = 0 (Coriolis at every latitude)");
        }
    }
    // Geostrophic forcing at latitude 0 drives nothing (f = 0) unless the geostrophic wind is the low-latitude
    // column's top wind: this run's column, or the column a restart continues (bc.inflow_profile = column). The 3-D
    // run then has no driving force of its own, so it needs an inflow face. Nests are not covered (their first guess
    // is not the column, and bc.inflow_profile = column is refused with nest.names).
    if (geo && fopt.coriolis.latitude == 0) {
        const bool own = driven || (restart && bin.inflow.kind == InflowProfileOptions::Kind::column);
        const bool inflow = std::find(bin.face.begin(), bin.face.end(), FaceType::inflow) != bin.face.end();
        if (!own) {
            err.emplace_back("forcing.geostrophic = 1 at forcing.latitude = 0: f = 0, so it would not drive the flow (it is "
                             "allowed with init.first_guess = column below init.column_low_latitude_cutoff, or a restart of "
                             "such a run with bc.inflow_profile = column, where forcing.ug, forcing.vg are the column's top "
                             "wind; not with nest.names)");
        } else if (!inflow) {
            err.emplace_back("forcing.geostrophic = 1 at forcing.latitude = 0 needs an inflow face (bc.xlo, bc.xhi, bc.ylo or "
                             "bc.yhi = inflow): with f = 0 the 3-D run has no force of its own, and the faces bring the "
                             "column's wind in");
        }
    }
    return err;
}

std::vector<double> column_sponge_rates (const InitOptions& iopt, const std::vector<double>& zc)
{
    std::vector<double> cs(zc.size(), 0.0);
    const double h = static_cast<double>(iopt.column_velocity_sponge_height);
    if (!(h > 0) || zc.empty()) { return cs; }
    if (!(h <= zc.back())) {
        char msg[300];
        std::snprintf(msg, sizeof(msg), "steer: column guess: init.column_velocity_sponge_height = %.6g m must be at or below "
                      "the column's top cell centre, %.6g m above the ground", h, zc.back());
        amrex::Abort(msg);
    }
    const double rate = 1.0 / static_cast<double>(iopt.column_velocity_sponge_timescale);
    for (std::size_t k = 0; k < zc.size(); ++k) {
        if (zc[k] >= h) { cs[k] = rate; }
    }
    return cs;
}

} // namespace steer
