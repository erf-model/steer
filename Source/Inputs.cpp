#include "Inputs.H"
#include "HybridTerrain.H"

#include "MeshHierarchy.H"

#include <AMReX.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Print.H>

#include <algorithm>
#include <cmath>
#include <set>
#include <sstream>

namespace steer {

namespace {

bool contains (const std::vector<std::string>& v, const std::string& s)
{
    return std::find(v.begin(), v.end(), s) != v.end();
}

} // namespace

Inputs parse_inputs ()
{
    Inputs in;

    {
        amrex::ParmParse pp("mesh");
        // A wrong value count is recorded here and reported by validate().
        auto count_error = [&in] (const char* key, const char* expect) {
            in.parse_errors.emplace_back(std::string("mesh.") + key + " must be " + expect);
        };
        amrex::Vector<int> n_cell;
        if (pp.queryarr("n_cell", n_cell)) {
            if (n_cell.size() == 3) {
                in.mesh.n_cell = amrex::IntVect(n_cell[0], n_cell[1], n_cell[2]);
            } else {
                count_error("n_cell", "three integers (x y z)");
            }
        }
        amrex::Vector<amrex::Real> lo, hi;
        if (pp.queryarr("prob_lo", lo)) {
            if (lo.size() == 3) {
                for (int d = 0; d < 3; ++d) { in.mesh.prob_lo[d] = lo[d]; }
            } else {
                count_error("prob_lo", "three values (x y z)");
            }
        }
        if (pp.queryarr("prob_hi", hi)) {
            if (hi.size() == 3) {
                for (int d = 0; d < 3; ++d) { in.mesh.prob_hi[d] = hi[d]; }
            } else {
                count_error("prob_hi", "three values (x y z)");
            }
        }
        amrex::Vector<int> per;
        if (pp.queryarr("is_periodic", per)) {
            if (per.size() == 3) {
                for (int d = 0; d < 3; ++d) { in.mesh.is_periodic[d] = per[d]; }
            } else {
                count_error("is_periodic", "three values (x y z), each 0 or 1");
            }
        }
        amrex::Vector<int> mgs;
        if (pp.queryarr("max_grid_size", mgs)) {
            if (mgs.size() == 1) {
                in.mesh.max_grid_size = {mgs[0], mgs[0]};
            } else if (mgs.size() == 2) {
                in.mesh.max_grid_size = {mgs[0], mgs[1]};
            } else {
                count_error("max_grid_size", "one or two integers (x, y; z is never split)");
            }
        }
    }

    {
        amrex::ParmParse pp("mesh");
        for (const char* key : {"dz0", "stretch_ratio", "zlevels_file", "hierarchy_levels", "hierarchy_ratio"}) {
            if (pp.contains(key) && pp.countval(key) != 1) {
                in.parse_errors.emplace_back(std::string("mesh.") + key + " takes exactly one value");
            }
        }
        pp.query("dz0", in.mesh.dz0);
        in.mesh.stretch_ratio_given = pp.query("stretch_ratio", in.mesh.stretch_ratio) != 0;
        pp.query("zlevels_file", in.mesh.zlevels_file);
        pp.query("hierarchy_levels", in.mesh.hierarchy_levels);
        in.mesh.hierarchy_ratio_given = pp.query("hierarchy_ratio", in.mesh.hierarchy_ratio) != 0;
    }

    {
        amrex::ParmParse pp("terrain");
        auto& t = in.terrain;
        for (const char* key : {"type", "file", "smoothing", "gamma_m", "hill_height", "hill_half_width",
                                "hill_shape", "idw_neighbors", "idw_power", "hierarchy_passes", "nest_blend_width",
                                "representation", "flat_height", "small_volfrac", "hybrid_half_width",
                                "lee_turn", "lee_turn_ramp"}) {
            if (pp.contains(key)) {
                t.given.emplace_back(key);
                if (pp.countval(key) != 1) {
                    in.parse_errors.emplace_back(std::string("terrain.") + key + " takes exactly one value");
                }
            }
        }
        pp.query("type", t.type);
        pp.query("file", t.file);
        pp.query("smoothing", t.smoothing);
        pp.query("gamma_m", t.gamma_m);
        pp.query("hill_height", t.hill_height);
        pp.query("hill_half_width", t.hill_half_width);
        pp.query("hill_shape", t.hill_shape);
        pp.query("idw_neighbors", t.idw_neighbors);
        pp.query("nest_blend_width", t.nest_blend_width);
        pp.query("idw_power", t.idw_power);
        pp.query("hierarchy_passes", t.hierarchy_passes);
        pp.query("representation", t.representation);
        pp.query("flat_height", t.flat_height);
        pp.query("small_volfrac", t.small_volfrac);
        pp.query("hybrid_half_width", t.hybrid_half_width);
        pp.query("lee_turn", t.lee_turn);
        pp.query("lee_turn_ramp", t.lee_turn_ramp);
        // The roughness map (bc.surface_z0_file, SurfaceRoughness.H) shares the IDW keys; so do the ground's flux
        // maps (bc.surface_heat_flux_file, GroundHeatFlux.H; vapour.ground_flux_file, Vapour.H) and the maps of the
        // boundary-layer height (bc.rayleigh_zi_file, RayleighColumn.H; turb.convective_zi_file, ConvectiveLength.H).
        t.idw_for_z0_map = amrex::ParmParse("bc").contains("surface_z0_file")
                           || amrex::ParmParse("bc").contains("surface_heat_flux_file")
                           || amrex::ParmParse("bc").contains("surface_inv_obukhov_length_file")
                           || amrex::ParmParse("bc").contains("surface_temperature_file")
                           || amrex::ParmParse("bc").contains("rayleigh_zi_file")
                           || amrex::ParmParse("turb").contains("convective_zi_file")
                           || amrex::ParmParse("vapour").contains("ground_flux_file");
        // So do the canopy's maps (canopy.type = map, Canopy.H). Read as text
        // here; Canopy.cpp reads and checks the key.
        std::string canopy_type;
        amrex::ParmParse("canopy").query("type", canopy_type);
        t.idw_for_canopy_map = (canopy_type == "map");
    }

    {
        amrex::ParmParse pp("io");
        // Scalar keys take exactly one value; extra tokens are an error, not dropped.
        for (const char* key : {"plot_file", "chk_file", "restart", "write_plotfile",
                                "write_checkpoint", "turb_plot_file", "iteration_log", "column_guess_file"}) {
            if (pp.contains(key) && pp.countval(key) != 1) {
                in.parse_errors.emplace_back(std::string("io.") + key + " takes exactly one value");
            }
        }
        pp.query("plot_file", in.io.plot_file);
        pp.query("chk_file", in.io.chk_file);
        pp.query("restart", in.io.restart);
        pp.query("write_plotfile", in.io.write_plotfile);
        pp.query("write_checkpoint", in.io.write_checkpoint);
        pp.query("turb_plot_file", in.io.turb_plot_file);
        pp.query("iteration_log", in.io.iteration_log);
        pp.query("column_guess_file", in.io.column_guess_file);
    }

    // A key given twice would silently take its last value.
    for (const auto& [ns, keys] : std::vector<std::pair<std::string, std::vector<std::string>>>{
             {"mesh", {"n_cell", "prob_lo", "prob_hi", "is_periodic", "max_grid_size", "dz0",
                       "stretch_ratio", "zlevels_file", "hierarchy_levels", "hierarchy_ratio"}},
             {"terrain", {"type", "file", "smoothing", "gamma_m", "hill_height", "hill_half_width",
                          "hill_shape", "idw_neighbors", "idw_power", "hierarchy_passes", "nest_blend_width",
                          "representation", "flat_height", "small_volfrac", "hybrid_half_width",
                          "lee_turn", "lee_turn_ramp"}},
             {"io", {"plot_file", "chk_file", "restart", "write_plotfile", "write_checkpoint", "turb_plot_file",
                     "iteration_log", "column_guess_file"}}}) {
        amrex::ParmParse pp(ns);
        for (const auto& key : keys) {
            if (pp.countname(key) > 1) {
                in.parse_errors.emplace_back(ns + "." + key + " is given more than once");
            }
        }
    }

    return in;
}

std::vector<std::string> validate (const Inputs& in)
{
    std::vector<std::string> err = in.parse_errors;
    const auto& m = in.mesh;

    if (m.n_cell.min() < 1) {
        err.emplace_back("mesh.n_cell must be three integers >= 1 (got "
                         + std::to_string(m.n_cell[0]) + " " + std::to_string(m.n_cell[1])
                         + " " + std::to_string(m.n_cell[2]) + ")");
    }
    for (int d = 0; d < 3; ++d) {
        if (!std::isfinite(m.prob_lo[d]) || !std::isfinite(m.prob_hi[d])) {
            err.emplace_back("mesh.prob_lo and mesh.prob_hi must be finite");
            break;
        }
    }
    for (int d = 0; d < 3; ++d) {
        // Compared only when finite: a NaN in an ordered comparison raises FE_INVALID.
        if (std::isfinite(m.prob_lo[d]) && std::isfinite(m.prob_hi[d])
            && !(m.prob_hi[d] > m.prob_lo[d])) {
            std::ostringstream os;
            os << "mesh.prob_hi must exceed mesh.prob_lo in every direction (direction " << d
               << ": prob_lo = " << m.prob_lo[d] << ", prob_hi = " << m.prob_hi[d] << ")";
            err.emplace_back(os.str());
        }
    }
    for (int d = 0; d < 3; ++d) {
        if (m.is_periodic[d] != 0 && m.is_periodic[d] != 1) {
            err.emplace_back("mesh.is_periodic must be three values, each 0 or 1");
            break;
        }
    }
    if (m.is_periodic[2] == 1) {
        err.emplace_back("mesh.is_periodic: z cannot be periodic (ground and top boundaries)");
    }
    if (m.max_grid_size[0] < 1 || m.max_grid_size[1] < 1) {
        err.emplace_back("mesh.max_grid_size must be one or two integers >= 1 (x, y; z is never split)");
    }

    if (in.io.plot_file.empty()) { err.emplace_back("io.plot_file must not be empty"); }
    if (in.io.chk_file.empty())  { err.emplace_back("io.chk_file must not be empty"); }
    if (in.io.column_guess_file.empty()) { err.emplace_back("io.column_guess_file must not be empty"); }
    if (in.io.write_plotfile != 0 && in.io.write_plotfile != 1) {
        err.emplace_back("io.write_plotfile must be 0 or 1");
    }
    if (in.io.write_checkpoint != 0 && in.io.write_checkpoint != 1) {
        err.emplace_back("io.write_checkpoint must be 0 or 1");
    }
    if (in.io.iteration_log != "table" && in.io.iteration_log != "full") {
        err.emplace_back("io.iteration_log must be table or full (got '" + in.io.iteration_log + "')");
    }

    // Vertical grid. The node heights start at the ground of a flat mesh,
    // z = 0, as ERF's z-levels do.
    if (std::isfinite(m.prob_lo[2]) && m.prob_lo[2] != 0) {
        err.emplace_back("mesh.prob_lo: the z value must be 0 (node heights start at the flat ground)");
    }
    const amrex::Real ztop = m.prob_hi[2];
    if (!std::isfinite(m.dz0) || !(m.dz0 >= 0)) {
        err.emplace_back("mesh.dz0 must be finite and >= 0 (0: uniform layers)");
    } else if (m.stretch_ratio == 0 && m.n_cell[2] >= 1 && std::isfinite(ztop)
               && m.dz0 > ztop / static_cast<amrex::Real>(m.n_cell[2])) {
        err.emplace_back("mesh.dz0 must not exceed prob_hi z / n_cell z (a stretched grid starts thinner than uniform)");
    }
    if (m.stretch_ratio_given || m.stretch_ratio != 0) {
        if (!std::isfinite(m.stretch_ratio) || !(m.stretch_ratio >= 1)) {
            err.emplace_back("mesh.stretch_ratio must be finite and >= 1");
        }
        if (!(m.dz0 > 0)) { err.emplace_back("mesh.stretch_ratio needs mesh.dz0 > 0"); }
    }
    if (!m.zlevels_file.empty() && m.dz0 > 0) {
        err.emplace_back("mesh.zlevels_file and mesh.dz0 cannot both be given");
    }

    // Terrain. A key that has no effect for the chosen type is an error.
    const auto& t = in.terrain;
    auto given = [&t] (const char* k) {
        return std::find(t.given.begin(), t.given.end(), k) != t.given.end();
    };
    const bool is_file = t.type == "xyz" || t.type == "erf_grid";
    if (t.type != "flat" && t.type != "agnesi" && !is_file) {
        err.emplace_back("terrain.type must be flat, agnesi, xyz or erf_grid (got " + t.type + ")");
    }
    if (is_file && t.file.empty()) {
        err.emplace_back("terrain.file is required for terrain.type = " + t.type);
    }
    if (!is_file && given("file")) {
        err.emplace_back("terrain.file has no effect with terrain.type = " + t.type);
    }
    if (t.smoothing < 0 || t.smoothing > 2) {
        err.emplace_back("terrain.smoothing must be 0 (BTF), 1 (STF) or 2 (Sullivan)");
    }
    if (!std::isfinite(t.gamma_m) || !(t.gamma_m > 0) || !(t.gamma_m < 1)) {
        err.emplace_back("terrain.gamma_m must be > 0 and < 1");
    }
    if (given("gamma_m") && t.smoothing != 1) {
        err.emplace_back("terrain.gamma_m has no effect unless terrain.smoothing = 1");
    }
    if (t.type == "agnesi") {
        if (!std::isfinite(t.hill_height) || !(t.hill_height > 0)) {
            err.emplace_back("terrain.hill_height must be finite and > 0 (use terrain.type = flat for no hill)");
        }
        if (!std::isfinite(t.hill_half_width) || !(t.hill_half_width > 0)) {
            err.emplace_back("terrain.hill_half_width must be finite and > 0");
        }
        if (t.hill_shape != "ridge_x" && t.hill_shape != "ridge_y" && t.hill_shape != "round") {
            err.emplace_back("terrain.hill_shape must be ridge_x, ridge_y or round (got " + t.hill_shape + ")");
        }
    } else {
        for (const char* k : {"hill_height", "hill_half_width", "hill_shape"}) {
            if (given(k)) { err.emplace_back(std::string("terrain.") + k + " has no effect unless terrain.type = agnesi"); }
        }
    }
    if (t.type == "xyz" || t.idw_for_z0_map || t.idw_for_canopy_map) {
        if (t.idw_neighbors < 1) { err.emplace_back("terrain.idw_neighbors must be >= 1"); }
        if (!std::isfinite(t.idw_power) || !(t.idw_power > 0)) {
            err.emplace_back("terrain.idw_power must be finite and > 0");
        }
    } else {
        for (const char* k : {"idw_neighbors", "idw_power"}) {
            if (given(k)) {
                err.emplace_back(std::string("terrain.") + k + " has no effect unless terrain.type = xyz, bc.surface_z0_file, "
                                             "bc.surface_heat_flux_file, bc.surface_inv_obukhov_length_file, bc.surface_temperature_file, bc.rayleigh_zi_file, turb.convective_zi_file or "
                                             "vapour.ground_flux_file is given or canopy.type = map");
            }
        }
    }

    // The ground's representation (ImmersedTerrain.H, HybridTerrain.H). The checks that need other
    // namespaces are check_immersed_terrain's.
    const bool immersed = t.ground_immersed();
    const bool hybrid = t.representation == "hybrid";
    const std::string rep = "terrain.representation = " + t.representation;
    if (t.representation != "body_fitted" && !immersed) {
        err.emplace_back("terrain.representation must be body_fitted, immersed_forcing or hybrid (got " + t.representation + ")");
    }
    if (immersed) {
        // hybrid without terrain.flat_height: one first-layer thickness, set after validate (apply_hybrid_defaults).
        if (hybrid && (!std::isfinite(t.flat_height) || !(t.flat_height >= 0))) {
            err.emplace_back("terrain.flat_height must be finite and >= 0 with " + rep);
        } else if (!hybrid && (!std::isfinite(t.flat_height) || !(t.flat_height > 0))) {
            err.emplace_back("terrain.flat_height must be finite and > 0 with " + rep);
        } else if (std::isfinite(m.prob_hi[2]) && !(t.flat_height < m.prob_hi[2])) {
            err.emplace_back("terrain.flat_height must be below mesh.prob_hi z");
        }
        if (!std::isfinite(t.small_volfrac) || !(t.small_volfrac >= amrex::Real(1e-4)) || !(t.small_volfrac < amrex::Real(0.5))) {
            err.emplace_back("terrain.small_volfrac must be >= 1e-4 and < 0.5");
        }
        // immersed_forcing: the mesh is flat, nothing follows or smooths a ground. hybrid: the mesh
        // follows the envelope, which terrain.smoothing and terrain.gamma_m shape aloft as on a
        // body-fitted mesh; there is no grid hierarchy and no nest.
        const std::vector<const char*> flat_keys = hybrid ? std::vector<const char*>{"hierarchy_passes", "nest_blend_width"}
                                                          : std::vector<const char*>{"smoothing", "gamma_m", "hierarchy_passes", "nest_blend_width"};
        for (const char* k : flat_keys) {
            if (given(k)) {
                err.emplace_back(std::string("terrain.") + k + " has no effect with " + rep
                                 + (hybrid ? " (no grid hierarchy and no nests)" : " (the mesh is flat)"));
            }
        }
        if (m.hierarchy_levels > 1) {
            err.emplace_back(rep + " needs mesh.hierarchy_levels = 1 for now");
        }
        // The lee turn (ImmersedLeeTurn.H): 0 is off.
        if (!std::isfinite(t.lee_turn) || !(t.lee_turn >= 0) || !(t.lee_turn <= amrex::Real(0.25))) {
            err.emplace_back("terrain.lee_turn must be 0 (off) or in (0, 0.25] (got " + std::to_string(static_cast<double>(t.lee_turn)) + ")");
        }
        if (!std::isfinite(t.lee_turn_ramp) || !(t.lee_turn_ramp > 0) || !(t.lee_turn_ramp <= 1)) {
            err.emplace_back("terrain.lee_turn_ramp must be in (0, 1] (got " + std::to_string(static_cast<double>(t.lee_turn_ramp)) + ")");
        } else if (given("lee_turn_ramp") && !(t.lee_turn > 0)) {
            err.emplace_back("terrain.lee_turn_ramp has no effect unless terrain.lee_turn > 0");
        }
        if (given("lee_turn") && t.lee_turn > 0 && t.type == "flat") {
            err.emplace_back("terrain.lee_turn has no effect with terrain.type = flat (a flat ground has no lee)");
        }
    } else {
        for (const char* k : {"flat_height", "small_volfrac", "lee_turn", "lee_turn_ramp"}) {
            if (given(k)) {
                err.emplace_back(std::string("terrain.") + k + " has no effect unless terrain.representation = immersed_forcing or hybrid");
            }
        }
    }
    if (hybrid) {
        const amrex::Real lmax = amrex::max(m.prob_hi[0] - m.prob_lo[0], m.prob_hi[1] - m.prob_lo[1]);
        if (!std::isfinite(t.hybrid_half_width) || !(t.hybrid_half_width >= 0)
            || (std::isfinite(lmax) && !(t.hybrid_half_width <= lmax))) {
            err.emplace_back("terrain.hybrid_half_width must be finite, >= 0 and at most the domain's larger lateral length ("
                             + std::to_string(static_cast<double>(lmax)) + " m)");
        }
    } else if (given("hybrid_half_width")) {
        err.emplace_back("terrain.hybrid_half_width has no effect unless terrain.representation = hybrid");
    }

    // The x/y grid hierarchy (MeshHierarchy.H): levels, divisibility, box sizes, passes.
    for (auto& e : check_hierarchy_inputs(m, t)) { err.push_back(std::move(e)); }
    return err;
}

std::vector<std::string> unknown_inputs (const std::vector<InputEntry>& entries)
{
    return unknown_inputs(entries, owned_namespaces());
}

std::vector<std::string> unknown_inputs (const std::vector<InputEntry>& entries,
                                         const std::vector<std::string>& owned)
{
    std::vector<std::string> msg;
    for (const auto& e : entries) {
        const auto dot = e.name.find('.');
        if (dot == std::string::npos) {
            msg.emplace_back("unknown input '" + e.name + "': inputs are namespace.key");
            continue;
        }
        const std::string ns = e.name.substr(0, dot);
        if (contains(owned, ns)) {
            if (!e.used) {
                // The keys of read_newton_options and read_continuation_options
                // only: a misspelt steady.newton_* key gets no hint that it
                // will be read later.
                const auto is_key = [&] (const char* k) { return e.name == std::string("steady.") + k; };
                const bool newton = std::any_of(std::begin(kNewtonInputKeys), std::end(kNewtonInputKeys), is_key)
                                    || std::any_of(std::begin(kContinuationInputKeys), std::end(kContinuationInputKeys), is_key);
                msg.emplace_back("unknown input '" + e.name + "': not an input of namespace '" + ns + "' in this version"
                                 + ((ns == "bc" || ns == "solver")
                                    ? " (read with init.first_guess = profile, column or nest, steady.stage = simplec, or init.slope_wind_file with io.restart)" : "")
                                 + (newton ? " (the Newton-Krylov inputs are read with steady.stage = simplec_newton)" : ""));
            }
        } else if (!contains(amrex_namespaces(), ns)) {
            msg.emplace_back("unknown input '" + e.name + "': unknown namespace '" + ns + "'");
        }
    }
    return msg;
}

std::vector<InputEntry> parmparse_entries ()
{
    std::set<std::string> unused;
    for (const auto& line : amrex::ParmParse::getUnusedInputs()) {
        // getUnusedInputs returns "name = values"
        unused.insert(line.substr(0, line.find(" =")));
    }
    std::vector<InputEntry> out;
    for (const auto& name : amrex::ParmParse::getEntries()) {
        out.push_back({name, unused.count(name) == 0});
    }
    return out;
}

} // namespace steer
