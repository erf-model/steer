// The boundary-condition inputs: the face type names, the bc.* reader and its
// range checks, and the Poisson boundary types of the faces.
#include "BoundaryConditions.H"

#include <AMReX_ParmParse.H>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <utility>
#include <vector>

namespace steer {

namespace {

constexpr int kNumTypes = 9;
const char* const kNames[kNumTypes] = {"periodic", "inflow", "outflow", "slip_wall", "no_slip_wall",
                                       "surface_layer", "geostrophic", "nest", "mass_inflow_outflow"};
// mass_inflow_outflow: p' = 0 on the face, so ERF's Outflow for get_fft_bc.
const char* const kErfNames[kNumTypes] = {"Periodic", "Inflow", "Outflow", "SlipWall", "NoSlipWall",
                                          "surface_layer", "SlipWall", "Inflow", "Outflow"};
const char* const kFaceKeys[6] = {"xlo", "ylo", "zlo", "xhi", "yhi", "zhi"};

} // namespace

const char* face_type_name (FaceType t) { return kNames[static_cast<int>(t)]; }
const char* erf_bc_name (FaceType t) { return kErfNames[static_cast<int>(t)]; }

FaceType face_type_from_name (const std::string& name, const std::string& key)
{
    for (int n = 0; n < kNumTypes; ++n) {
        if (name == kNames[n]) { return static_cast<FaceType>(n); }
    }
    std::string all;
    for (int n = 0; n < kNumTypes; ++n) { all += std::string(n ? ", " : "") + kNames[n]; }
    amrex::Abort("steer: " + key + " = " + name + ": unknown face type (one of " + all + ")");
    return FaceType::periodic;
}

const char* const kSurfaceKeys[] = {"surface_z0", "surface_z0_file", "surface_zref", "surface_stability",
                                    "surface_heat_flux", "surface_heat_flux_file", "surface_inv_obukhov_length",
                                    "surface_inv_obukhov_length_file", "surface_temperature", "surface_temperature_file", "surface_wall_k", "surface_denominator_floor",
                                    "surface_stable_functions", "surface_qnse_am", "surface_qnse_bm", "surface_qnse_ah",
                                    "surface_qnse_bh", "surface_ustar_min", "surface_stable_limit"};

void use_closure_constants (BoundaryInputs& bin, SurfaceLayerOptions& surf, amrex::Real Cmu0, amrex::Real kappa,
                            amrex::Real max_geom_lscale)
{
    surf.Cmu0 = Cmu0;
    surf.kappa = kappa;
    bin.inflow.Cmu0 = Cmu0;
    bin.inflow.kappa = kappa;
    bin.inflow.l_max = max_geom_lscale;
}

BoundaryInputs read_boundary_inputs ()
{
    BoundaryInputs in;
    amrex::ParmParse pp("bc");
    const char* keys[] = {"xlo", "xhi", "ylo", "yhi", "zlo", "zhi", "inflow_profile", "inflow_ustar", "inflow_z0",
                          "inflow_speed", "inflow_zref", "inflow_alpha", "inflow_direction", "inflow_file", "inflow_tke_length",
                          "theta_profile_z", "theta_profile", "theta_ref_height", "zhi_theta_grad", "rayleigh_zdamp",
                          "rayleigh_dampcoef", "rayleigh_fields", "rayleigh_height", "rayleigh_reference", "rayleigh_zi_file",
                          "rayleigh_zi_factor", "rayleigh_zi_depth", "rayleigh_parent_w", "sponge_width", "sponge_strength",
                          "outflow_transport", "mio_inflow_angle", "xlo_wall_velocity", "xhi_wall_velocity", "ylo_wall_velocity", "yhi_wall_velocity",
                          "zlo_wall_velocity", "zhi_wall_velocity", "nest_parent", "nest_relax_width", "nest_relax_factor", "nest_ratio"};
    std::vector<std::string> errs;
    for (const char* key : keys) {
        if (!pp.contains(key)) { continue; }
        in.given.emplace_back(key);
        if (pp.countname(key) > 1) { errs.emplace_back(std::string("bc.") + key + " is given more than once"); }
        const std::string k(key);
        const bool array = k.rfind("theta_profile", 0) == 0;
        const bool three = k.size() > 14 && k.compare(k.size() - 14, 14, "_wall_velocity") == 0;
        if (k == "rayleigh_fields") {
            if (pp.countval(key) < 1) { errs.emplace_back("bc.rayleigh_fields takes at least one field name"); }
            continue;
        }
        if (three && pp.countval(key) != 3) { errs.emplace_back(std::string("bc.") + key + " takes exactly three values (u v w)"); }
        if (!array && !three && pp.countval(key) != 1) { errs.emplace_back(std::string("bc.") + key + " takes exactly one value"); }
    }
    for (const char* key : kSurfaceKeys) {
        if (pp.contains(key)) { in.given.emplace_back(key); }   // read by read_surface_layer_options
    }
    if (!errs.empty()) { amrex::Abort("steer: invalid inputs:\n  " + errs.front()); }
    for (int o = 0; o < 6; ++o) {
        std::string name;
        if (pp.query(kFaceKeys[o], name)) { in.face[o] = face_type_from_name(name, std::string("bc.") + kFaceKeys[o]); }
    }
    std::string kind = "log_law";
    pp.query("inflow_profile", kind);
    using K = InflowProfileOptions::Kind;
    if (kind == "log_law") { in.inflow.kind = K::log_law; }
    else if (kind == "power_law") { in.inflow.kind = K::power_law; }
    else if (kind == "file") { in.inflow.kind = K::file; }
    else if (kind == "column") { in.inflow.kind = K::column; }
    else { amrex::Abort("steer: bc.inflow_profile = " + kind + ": must be log_law, power_law, file or column"); }
    pp.query("inflow_ustar", in.inflow.ustar);
    pp.query("inflow_z0", in.inflow.z0);
    pp.query("inflow_speed", in.inflow.speed_ref);
    pp.query("inflow_zref", in.inflow.z_ref);
    pp.query("inflow_alpha", in.inflow.alpha);
    pp.query("inflow_direction", in.inflow.direction);
    pp.query("inflow_file", in.inflow.file);
    std::string length;
    if (pp.query("inflow_tke_length", length)) {
        if (length == "closure") { in.inflow.length = InflowProfileOptions::Length::closure; }
        else if (length == "unbounded") { in.inflow.length = InflowProfileOptions::Length::unbounded; }
        else { amrex::Abort("steer: bc.inflow_tke_length = " + length + ": must be closure or unbounded"); }
    }
    amrex::Vector<amrex::Real> tz, tt;
    pp.queryarr("theta_profile_z", tz);
    pp.queryarr("theta_profile", tt);
    if (!(tz.empty() && tt.empty())) {
        in.theta_ref.z = tz;
        in.theta_ref.theta = tt;
    }
    {
        std::string th = "absolute";   // the default (BoundaryInputs::theta_ref)
        if (pp.query("theta_ref_height", th)) {
            if (th == "absolute") { in.theta_ref.above_ground = false; }
            else if (th == "above_ground") { in.theta_ref.above_ground = true; }
            else { amrex::Abort("steer: bc.theta_ref_height = " + th + ": must be absolute or above_ground"); }
        }
    }
    pp.query("zhi_theta_grad", in.zhi_theta_grad);
    for (int o = 0; o < 6; ++o) {
        amrex::Vector<amrex::Real> wv;
        if (pp.queryarr((std::string(kFaceKeys[o]) + "_wall_velocity").c_str(), wv) && wv.size() == 3) {
            for (int c = 0; c < 3; ++c) { in.wall_velocity[o][c] = wv[c]; }
        }
    }
    pp.query("rayleigh_zdamp", in.rayleigh_zdamp);
    pp.query("rayleigh_dampcoef", in.rayleigh_dampcoef);
    {
        std::string rh = "absolute";
        if (pp.query("rayleigh_height", rh)) {
            if (rh == "absolute") { in.rayleigh_above_ground = false; }
            else if (rh == "above_ground") { in.rayleigh_above_ground = true; }
            else { amrex::Abort("steer: bc.rayleigh_height = " + rh + ": must be absolute or above_ground"); }
        }
        std::string rr = "profile";
        if (pp.query("rayleigh_reference", rr)) {
            if (rr == "profile") { in.rayleigh_parent = false; }
            else if (rr == "parent") { in.rayleigh_parent = true; }
            else { amrex::Abort("steer: bc.rayleigh_reference = " + rr + ": must be profile or parent"); }
        }
        if (pp.query("rayleigh_zi_file", in.rayleigh_zi_file) && in.rayleigh_zi_file.empty()) {
            amrex::Abort("steer: bc.rayleigh_zi_file: the file's name must not be empty");
        }
        pp.query("rayleigh_zi_factor", in.rayleigh_zi_factor);
        pp.query("rayleigh_zi_depth", in.rayleigh_zi_depth);
        std::string pw = "parent";
        if (pp.query("rayleigh_parent_w", pw)) {
            if (pw == "parent") { in.rayleigh_parent_w_zero = false; }
            else if (pw == "zero") { in.rayleigh_parent_w_zero = true; }
            else { amrex::Abort("steer: bc.rayleigh_parent_w = " + pw + ": must be parent or zero"); }
        }
        std::string transport = "mirror";
        if (pp.query("outflow_transport", transport)) {
            if (transport == "mirror") { in.outflow_mirror_transport = true; }
            else if (transport == "from_velocity") { in.outflow_mirror_transport = false; }
            else { amrex::Abort("steer: bc.outflow_transport = " + transport + ": must be mirror or from_velocity"); }
        }
        pp.query("mio_inflow_angle", in.mio_inflow_angle);
        std::vector<std::string> names;
        if (pp.queryarr("rayleigh_fields", names)) {
            in.rayleigh_fields = {false, false, false, false, false};
            for (const auto& n : names) {
                const int f = (n == "u") ? 0 : (n == "v") ? 1 : (n == "w") ? 2 : (n == "theta") ? 3 : (n == "tke") ? 4 : -1;
                if (f < 0) { amrex::Abort("steer: bc.rayleigh_fields = " + n + ": must be among u, v, w, theta, tke"); }
                in.rayleigh_fields[static_cast<std::size_t>(f)] = true;
            }
        }
    }
    pp.query("sponge_width", in.sponge_width);
    pp.query("sponge_strength", in.sponge_strength);
    if (pp.query("nest_parent", in.nest_parent) && in.nest_parent.empty()) {
        amrex::Abort("steer: bc.nest_parent: the parent checkpoint's directory must not be empty");
    }
    pp.query("nest_relax_width", in.nest_relax_width);
    pp.query("nest_relax_factor", in.nest_relax_factor);
    pp.query("nest_ratio", in.nest_ratio);
    return in;
}

bool has_nest_face (const BoundaryInputs& in)
{
    for (const FaceType t : in.face) { if (t == FaceType::nest) { return true; } }
    return false;
}

std::vector<std::string> check_boundary_inputs (const BoundaryInputs& in, const amrex::Geometry& geom,
                                                const CoriolisOptions& coriolis)
{
    return check_boundary_inputs(in, geom, coriolis, geom.ProbHi(2));
}

std::vector<std::string> check_boundary_inputs (const BoundaryInputs& in, const amrex::Geometry& geom,
                                                const CoriolisOptions& coriolis, amrex::Real ztop)
{
    std::vector<std::string> err;
    bool any_inflow = false, any_outflow = false, any_mixed = false;
    for (int o = 0; o < 6; ++o) {
        const amrex::Orientation ori(o % 3, o < 3 ? amrex::Orientation::low : amrex::Orientation::high);
        const int d = ori.coordDir();
        const FaceType t = in.face[o];
        const std::string key = std::string("bc.") + kFaceKeys[o];
        if (geom.isPeriodic(d) != (t == FaceType::periodic)) {
            err.emplace_back(key + " = " + face_type_name(t) + ": periodic exactly when mesh.is_periodic is 1 in that direction");
            continue;
        }
        if (d < 2) {
            if (t == FaceType::surface_layer || t == FaceType::geostrophic) {
                err.emplace_back(key + " = " + face_type_name(t) + ": only the ground (zlo) or the top (zhi) take this type");
            }
        } else if (t == FaceType::mass_inflow_outflow) {
            err.emplace_back(key + " = mass_inflow_outflow: only the lateral faces (xlo, xhi, ylo, yhi) take this type");
        } else if (t == FaceType::nest) {
            err.emplace_back(key + " = nest: only the lateral faces (xlo, xhi, ylo, yhi) take this type; the patch keeps the "
                             "parent's z-levels, so its ground and top are the parent's (use the parent's " + key + ")");
        } else if (ori.isLow()) {
            if (t != FaceType::surface_layer && t != FaceType::slip_wall && t != FaceType::no_slip_wall) {
                err.emplace_back(key + " = " + face_type_name(t) + ": the ground must be surface_layer, slip_wall or no_slip_wall");
            }
        } else if (t != FaceType::slip_wall && t != FaceType::no_slip_wall && t != FaceType::geostrophic) {
            err.emplace_back(key + " = " + face_type_name(t) + ": the top must be slip_wall, no_slip_wall or geostrophic");
        }
        if (t == FaceType::geostrophic && !(coriolis.enabled && coriolis.geostrophic)) {
            err.emplace_back(key + " = geostrophic needs Coriolis with geostrophic forcing (the wind it holds)");
        }
        any_inflow = any_inflow || t == FaceType::inflow;
        any_outflow = any_outflow || t == FaceType::outflow;
        any_mixed = any_mixed || (d < 2 && t == FaceType::mass_inflow_outflow);
        const std::string wkey = key + "_wall_velocity";
        const bool wgiven = std::find(in.given.begin(), in.given.end(), std::string(kFaceKeys[o]) + "_wall_velocity") != in.given.end();
        if (wgiven && t != FaceType::no_slip_wall) {
            err.emplace_back(wkey + " has no effect without " + key + " = no_slip_wall");
        } else if (wgiven) {
            const auto& wv = in.wall_velocity[o];
            if (!(std::isfinite(wv[0]) && std::isfinite(wv[1]) && std::isfinite(wv[2]))) {
                err.emplace_back(wkey + ": every component must be finite (m/s)");
            } else if (wv[d] != 0) {
                err.emplace_back(wkey + " = " + std::to_string(wv[0]) + " " + std::to_string(wv[1]) + " "
                                 + std::to_string(wv[2]) + ": the normal component must be 0 (the wall moves in its plane)");
            }
        }
    }
    auto given = [&] (const char* k) { return std::find(in.given.begin(), in.given.end(), k) != in.given.end(); };
    const bool needs_profile = any_inflow || any_mixed || in.sponge_width > 0 || (in.rayleigh_zdamp > 0 && !in.rayleigh_parent) || in.profile_needed;
    if (needs_profile) {
        for (const auto& e : check_inflow_profile_options(in.inflow)) { err.push_back(e); }
        // The keys of the other kinds would be read and ignored.
        using K = InflowProfileOptions::Kind;
        const char* kind_name = (in.inflow.kind == K::log_law) ? "log_law" : (in.inflow.kind == K::power_law) ? "power_law"
                                : (in.inflow.kind == K::file) ? "file" : "column";
        auto only_for = [&] (const char* k, K kind) {
            if (given(k) && in.inflow.kind != kind) {
                err.emplace_back(std::string("bc.") + k + " has no effect with bc.inflow_profile = " + kind_name);
            }
        };
        only_for("inflow_ustar", K::log_law);
        only_for("inflow_speed", K::power_law);
        only_for("inflow_zref", K::power_law);
        only_for("inflow_alpha", K::power_law);
        only_for("inflow_file", K::file);
        // A table gives u and v itself (InflowProfile.H).
        if (given("inflow_direction") && (in.inflow.kind == K::file || in.inflow.kind == K::column)) {
            err.emplace_back(std::string("bc.inflow_direction has no effect with bc.inflow_profile = ") + kind_name);
        }
        // The column's table has k (so no length) and the column's own roughness (InflowColumn.H): the face takes
        // the z0 the column ran on, init.column_z0 under a map or bc.surface_z0.
        if (in.inflow.kind == K::column) {
            if (given("inflow_z0")) {
                err.emplace_back("bc.inflow_z0 has no effect with bc.inflow_profile = column (the faces take the column's "
                                 "roughness: init.column_z0 with bc.surface_z0_file, else bc.surface_z0)");
            }
            if (given("inflow_tke_length")) {
                err.emplace_back("bc.inflow_tke_length has no effect with bc.inflow_profile = column (the column's table has k)");
            }
        }
    } else {
        for (const char* k : {"inflow_profile", "inflow_ustar", "inflow_z0", "inflow_speed", "inflow_zref",
                              "inflow_alpha", "inflow_direction", "inflow_file", "inflow_tke_length"}) {
            if (given(k)) {
                err.emplace_back(std::string("bc.") + k
                                 + " has no effect without an inflow face (inflow or mass_inflow_outflow), a damping layer, "
                                 "init.first_guess = profile or column, or io.restart");
            }
        }
    }
    for (const auto& e : check_reference_profile(in.theta_ref)) { err.push_back("bc.theta_profile: " + e); }
    if (in.face[2] != FaceType::surface_layer) {
        for (const char* k : kSurfaceKeys) {
            if (given(k)) { err.emplace_back(std::string("bc.") + k + " has no effect without bc.zlo = surface_layer"); }
        }
    }
    if (in.theta_ref.z.size() != in.theta_ref.theta.size()) {
        err.emplace_back("bc.theta_profile_z and bc.theta_profile need the same number of values");
    } else if (given("theta_ref_height")
               && std::all_of(in.theta_ref.theta.begin(), in.theta_ref.theta.end(),
                              [&] (amrex::Real t) { return t == in.theta_ref.theta.front(); })) {
        err.emplace_back("bc.theta_ref_height has no effect with a uniform bc.theta_profile (theta_ref is the same at every height)");
    }
    if (!std::isfinite(in.zhi_theta_grad)) {
        err.emplace_back("bc.zhi_theta_grad = " + std::to_string(in.zhi_theta_grad) + ": must be finite (K/m)");
    } else if (given("zhi_theta_grad") && in.face[5] == FaceType::no_slip_wall) {
        err.emplace_back("bc.zhi_theta_grad has no effect with bc.zhi = no_slip_wall");
    }
    // Absolute heights are measured from the terrain's zero (height_origin above the mesh's lower face).
    const amrex::Real ztop_abs = in.rayleigh_above_ground ? ztop : ztop - in.height_origin;
    if (std::isnan(in.rayleigh_zdamp) || !(in.rayleigh_zdamp >= 0 && in.rayleigh_zdamp < ztop_abs)) {
        char top[64];
        std::snprintf(top, sizeof(top), "%.1f", static_cast<double>(ztop_abs));
        err.emplace_back("bc.rayleigh_zdamp = " + std::to_string(in.rayleigh_zdamp) + ": must be in [0, the top level "
                         + top + " m) (0: off)");
    }
    if (std::isnan(in.rayleigh_dampcoef) || !(in.rayleigh_dampcoef >= 0 && std::isfinite(in.rayleigh_dampcoef))) {
        err.emplace_back("bc.rayleigh_dampcoef = " + std::to_string(in.rayleigh_dampcoef) + ": must be finite and >= 0 (1/s)");
    } else if (given("rayleigh_dampcoef") && !(in.rayleigh_zdamp > 0)) {
        err.emplace_back("bc.rayleigh_dampcoef has no effect without bc.rayleigh_zdamp > 0");
    } else if (given("rayleigh_fields") && !(in.rayleigh_zdamp > 0)) {
        err.emplace_back("bc.rayleigh_fields has no effect without bc.rayleigh_zdamp > 0");
    } else if (given("rayleigh_height") && !(in.rayleigh_zdamp > 0)) {
        err.emplace_back("bc.rayleigh_height has no effect without bc.rayleigh_zdamp > 0");
    } else if (given("rayleigh_reference") && !(in.rayleigh_zdamp > 0)) {
        err.emplace_back("bc.rayleigh_reference has no effect without bc.rayleigh_zdamp > 0");
    } else if (in.rayleigh_zdamp > 0 && !(in.rayleigh_dampcoef > 0)) {
        err.emplace_back("bc.rayleigh_zdamp > 0 needs bc.rayleigh_dampcoef > 0");
    }
    if (std::isnan(in.mio_inflow_angle) || !(in.mio_inflow_angle >= 0 && in.mio_inflow_angle <= 90)) {
        err.emplace_back("bc.mio_inflow_angle = " + std::to_string(in.mio_inflow_angle) + ": must be in [0, 90] (degrees)");
    } else if (given("mio_inflow_angle") && !any_mixed) {
        err.emplace_back("bc.mio_inflow_angle has no effect without a mass_inflow_outflow face");
    }
    if (std::isnan(in.sponge_width) || !(in.sponge_width >= 0 && std::isfinite(in.sponge_width))) {
        err.emplace_back("bc.sponge_width = " + std::to_string(in.sponge_width) + ": must be finite and >= 0 (0: off)");
    } else if (in.sponge_width > 0 && !(any_inflow || any_outflow || any_mixed)) {
        err.emplace_back("bc.sponge_width > 0 needs an inflow or outflow face to damp towards (inflow, outflow or mass_inflow_outflow)");
    }
    if (std::isnan(in.sponge_strength) || !(in.sponge_strength >= 0 && std::isfinite(in.sponge_strength))) {
        err.emplace_back("bc.sponge_strength = " + std::to_string(in.sponge_strength) + ": must be finite and >= 0 (1/s)");
    } else if (given("sponge_strength") && !(in.sponge_width > 0)) {
        err.emplace_back("bc.sponge_strength has no effect without bc.sponge_width > 0");
    } else if (in.sponge_width > 0 && !(in.sponge_strength > 0)) {
        err.emplace_back("bc.sponge_width > 0 needs bc.sponge_strength > 0");
    }
    // The columns' layer and w's reference (RayleighColumn.H): both belong to the layer that relaxes towards a parent.
    const bool has_zi = !in.rayleigh_zi_file.empty();
    if (has_zi && !in.rayleigh_parent) {
        err.emplace_back("bc.rayleigh_zi_file needs bc.rayleigh_reference = parent (the columns' layer relaxes towards the "
                         "parent run)");
    }
    for (const auto& [name, value] : {std::pair<const char*, amrex::Real>{"rayleigh_zi_factor", in.rayleigh_zi_factor},
                                      std::pair<const char*, amrex::Real>{"rayleigh_zi_depth", in.rayleigh_zi_depth}}) {
        // isnan first: the ordered comparison traps on NaN.
        if (std::isnan(value) || !(value > 0 && std::isfinite(value))) {
            err.emplace_back(std::string("bc.") + name + " = " + std::to_string(value) + ": must be finite and > 0");
        } else if (given(name) && !has_zi) {
            err.emplace_back(std::string("bc.") + name + " has no effect without bc.rayleigh_zi_file");
        }
    }
    if (given("rayleigh_parent_w")) {
        if (!in.rayleigh_parent) {
            err.emplace_back("bc.rayleigh_parent_w has no effect without bc.rayleigh_reference = parent");
        } else if (!in.rayleigh_fields[2]) {
            err.emplace_back("bc.rayleigh_parent_w has no effect without w in bc.rayleigh_fields");
        }
    }
    if (given("outflow_transport") && !(any_outflow || any_mixed)) {
        err.emplace_back("bc.outflow_transport has no effect without an outflow face (outflow or mass_inflow_outflow)");
    }
    // The nest faces (NestFaces.H).
    const bool any_nest = has_nest_face(in);
    if (in.rayleigh_parent && !any_nest) {
        err.emplace_back("bc.rayleigh_reference = parent needs a nest face (bc.xlo, bc.xhi, bc.ylo or bc.yhi = nest, with "
                         "bc.nest_parent): there is no parent run to relax towards");
    }
    if (any_nest && any_mixed) {
        err.emplace_back("bc.xlo ... bc.yhi = mass_inflow_outflow is not supported with a nest face (a patch's faces are the "
                         "parent's; use nest, outflow or periodic)");
    }
    if (any_nest && any_inflow && !any_outflow) {
        err.emplace_back("a nest face with an inflow face needs an outflow face: the inflow profile's flux and the parent's "
                         "do not balance, and only an outflow face can carry the difference");
    }
    if (any_nest) {
        // A lateral wall on a patch: the parent's flow crosses that face (the
        // first guess is the parent's field), so the wall's zero flux is not
        // the parent's.
        for (int d = 0; d < 2; ++d) {
            for (const auto side : {amrex::Orientation::low, amrex::Orientation::high}) {
                const amrex::Orientation o(d, side);
                const FaceType t = in.face[o];
                if (t == FaceType::slip_wall || t == FaceType::no_slip_wall) {
                    err.emplace_back(std::string("bc.") + kFaceKeys[o] + " = " + face_type_name(t) + " is not supported with a nest "
                                     "face: the parent's flow crosses that face. Use nest, outflow or (both faces) periodic");
                }
            }
        }
        // The damping layers relax u, v and k towards the bc.inflow_* profile, not the parent; a nest of nest.names
        // shares the outer deck's layer, which damps the parent the same way (rayleigh_from_outer).
        if (!any_inflow) {
            const auto& rf = in.rayleigh_fields;
            if (in.rayleigh_zdamp > 0 && (rf[0] || rf[1] || rf[4]) && !in.rayleigh_from_outer && !in.rayleigh_parent) {
                err.emplace_back("bc.rayleigh_fields: with a nest face and no inflow face the Rayleigh layer may damp w and theta "
                                 "only (bc.rayleigh_fields = w, or w theta): u, v and tke would relax towards the bc.inflow_* "
                                 "profile, not the parent (bc.rayleigh_reference = parent relaxes them towards the parent)");
            }
            if (in.sponge_width > 0) {
                err.emplace_back("bc.sponge_width > 0 is not supported with a nest face and no inflow face: the sponge relaxes "
                                 "towards the bc.inflow_* profile, not the parent");
            }
        }
    }
    const int N = in.nest_relax_width;
    if (N < 0) {
        err.emplace_back("bc.nest_relax_width = " + std::to_string(N) + ": must be >= 0 (cells; 0: no relaxation zone)");
    } else if (given("nest_relax_width") && !any_nest) {
        err.emplace_back("bc.nest_relax_width has no effect without a nest face (bc.xlo, bc.xhi, bc.ylo or bc.yhi = nest)");
    } else if (N > 0) {
        for (int d = 0; d < 2; ++d) {
            const bool on = in.face[amrex::Orientation(d, amrex::Orientation::low)] == FaceType::nest
                         || in.face[amrex::Orientation(d, amrex::Orientation::high)] == FaceType::nest;
            const int n = geom.Domain().length(d);
            if (on && !(2 * static_cast<long>(N) < n)) {
                err.emplace_back("bc.nest_relax_width = " + std::to_string(N) + ": must be below half the patch's cells in "
                                 + (d == 0 ? "x" : "y") + " (" + std::to_string(n) + " cells)");
            }
        }
    }
    // isfinite first: an ordered compare of a NaN raises FE_INVALID, which the runs trap.
    if (!std::isfinite(in.nest_relax_factor) || !(in.nest_relax_factor > 0)) {
        err.emplace_back("bc.nest_relax_factor = " + std::to_string(in.nest_relax_factor) + ": must be finite and > 0");
    } else if (given("nest_relax_factor") && !(N > 0)) {
        err.emplace_back("bc.nest_relax_factor has no effect without bc.nest_relax_width > 0");
    }
    return err;
}

PoissonBC poisson_bc_from_faces (const BoundaryInputs& in, const amrex::Geometry& geom)
{
    PoissonBC bc;
    for (int o = 0; o < 6; ++o) {
        const amrex::Orientation ori(o % 3, o < 3 ? amrex::Orientation::low : amrex::Orientation::high);
        if (geom.isPeriodic(ori.coordDir())) {
            bc.face[o] = PoissonFace::periodic;
        } else if (fixes_pressure(in.face[o])) {
            bc.face[o] = PoissonFace::dirichlet;
            bc.mixed[o] = in.face[o] == FaceType::mass_inflow_outflow;
        } else {
            bc.face[o] = PoissonFace::neumann;
        }
    }
    return bc;
}

} // namespace steer
