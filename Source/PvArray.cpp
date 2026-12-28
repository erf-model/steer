#include "PvArray.H"

#include "GroundHeatFlux.H"
#include "Sha256.H"

#include <AMReX_GpuContainers.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParallelReduce.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Reduce.H>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <sstream>

namespace steer {

namespace {

const char* const kPvKeys[] = {"type", "layout", "mount", "file", "rows", "pitch", "chord", "table_length", "tables",
                               "table_gap", "azimuth", "tilt", "tracker_angle", "clearance", "axis_height", "center", "z0",
                               "force_file", "theta_mode", "theta_panel", "poa_irradiance", "absorptance", "efficiency",
                               "emissivity", "air_density", "sun_zenith", "sun_azimuth", "shaded_heat_flux", "porous_table",
                               "table_wind_file"};

constexpr double kPi = 3.14159265358979323846;
//! The most tables of a run: the host keeps each with its periodic images and scans them for every tile.
constexpr double kMaxTables = 100000;

bool parse_number (const std::string& tok, double& v)
{
    if (tok.empty()) { return false; }
    char* end = nullptr;
    v = std::strtod(tok.c_str(), &end);
    return *end == '\0';
}

std::string num (double v)
{
    std::ostringstream os;
    os.precision(10);
    os << v;
    return os.str();
}

bool finite_in (double v, double lo, double hi) { return std::isfinite(v) && v > lo && v < hi; }

bool is_count (double v) { return std::isfinite(v) && v >= 1 && v <= 10000 && v == std::floor(v); }

// A table's centre height above the ground: its low edge at the clearance.
double centre_height (const PvTable& t) { return t.clearance + 0.5 * t.chord * std::abs(std::sin(t.tilt * kPi / 180)); }

constexpr const char* kPvMagic = "steer_pv";
constexpr int kPvVersion = 1;

std::string pv_checkpoint_file (const std::string& dir) { return dir + "/PvArray"; }

void bcast_string (std::string& s)
{
    const int root = amrex::ParallelDescriptor::IOProcessorNumber();
    int n = static_cast<int>(s.size());
    amrex::ParallelDescriptor::Bcast(&n, 1, root);
    s.resize(static_cast<std::size_t>(n));
    if (n > 0) { amrex::ParallelDescriptor::Bcast(s.data(), static_cast<std::size_t>(n), root); }
}

} // namespace

namespace {
//! Heights above the local ground: at a node, and at a cell's centroid (the mean of its 8 nodes).
struct PvEta
{
    amrex::Array4<const amrex::Real> z;
    int k0;
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    double eta (int i, int j, int k) const noexcept
    {
        return static_cast<double>(z(i, j, k)) - static_cast<double>(z(i, j, k0));
    }
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    double etac (int i, int j, int k) const noexcept
    {
        double s = 0;
        for (int c = 0; c < 8; ++c) { s += eta(i + (c & 1), j + ((c >> 1) & 1), k + ((c >> 2) & 1)); }
        return 0.125 * s;
    }
};
} // namespace

bool PvOptions::has (const std::string& key) const { return std::find(given.begin(), given.end(), key) != given.end(); }

PvThetaMode PvOptions::theta_mode () const
{
    if (theta_mode_name == "ambient") { return PvThetaMode::ambient; }
    if (theta_mode_name == "fixed") { return PvThetaMode::fixed; }
    if (theta_mode_name == "energy_balance") { return PvThetaMode::energy_balance; }
    return PvThetaMode::none;
}

const std::vector<std::string>& pv_keys ()
{
    static const std::vector<std::string> k(std::begin(kPvKeys), std::end(kPvKeys));
    return k;
}

PvOptions read_pv_options ()
{
    PvOptions opt;
    amrex::ParmParse pp("pv");
    for (const char* key : kPvKeys) {
        if (!pp.contains(key)) { continue; }
        opt.given.emplace_back(key);
        const int want = std::string(key) == "center" ? 2 : 1;
        if (pp.countname(key) > 1) {
            opt.parse_errors.emplace_back(std::string("pv.") + key + " is given more than once");
        } else if (pp.countval(key) != want) {
            opt.parse_errors.emplace_back(std::string("pv.") + key + " takes exactly " + (want == 2 ? "two values" : "one value"));
        }
    }
    pp.query("type", opt.type_name);
    pp.query("layout", opt.layout);
    pp.query("mount", opt.mount);
    pp.query("file", opt.file);
    pp.query("force_file", opt.force_file);
    pp.query("table_wind_file", opt.table_wind_file);
    pp.query("porous_table", opt.porous_table);
    pp.query("theta_mode", opt.theta_mode_name);
    const std::pair<const char*, double*> numbers[] = {
        {"rows", &opt.rows}, {"pitch", &opt.pitch}, {"chord", &opt.chord}, {"table_length", &opt.table_length},
        {"tables", &opt.tables}, {"table_gap", &opt.table_gap}, {"azimuth", &opt.azimuth}, {"tilt", &opt.tilt},
        {"tracker_angle", &opt.tracker_angle}, {"clearance", &opt.clearance}, {"axis_height", &opt.axis_height},
        {"z0", &opt.z0}, {"theta_panel", &opt.theta_panel}, {"poa_irradiance", &opt.poa_irradiance},
        {"absorptance", &opt.absorptance}, {"efficiency", &opt.efficiency}, {"emissivity", &opt.emissivity},
        {"air_density", &opt.air_density}, {"sun_zenith", &opt.sun_zenith}, {"sun_azimuth", &opt.sun_azimuth},
        {"shaded_heat_flux", &opt.shaded_heat_flux}};
    for (const auto& [key, dst] : numbers) {
        std::string s;
        if (pp.countval(key) == 1 && pp.query(key, s) && !parse_number(s, *dst)) {
            opt.parse_errors.emplace_back(std::string("pv.") + key + " = " + s + " is not a number");
        }
    }
    if (pp.countval("center") == 2) {
        for (int n = 0; n < 2; ++n) {
            std::string s;
            pp.get("center", s, n);
            if (!parse_number(s, opt.center[static_cast<std::size_t>(n)])) {
                opt.parse_errors.emplace_back("pv.center = " + s + " is not a number");
            }
        }
    }
    opt.vapour_shadow = amrex::ParmParse("vapour").contains("shaded_ground_flux");
    if (opt.type_name == "panels") { opt.type = PvType::panels; }
    if (opt.type_name == "porous") { opt.type = PvType::porous; }
    return opt;
}

std::vector<std::string> check_pv_options (const PvOptions& opt)
{
    std::vector<std::string> err = opt.parse_errors;
    auto parse_failed = [&] (const std::string& key) {
        return std::any_of(opt.parse_errors.begin(), opt.parse_errors.end(),
                           [&] (const std::string& e) { return e.rfind("pv." + key + " ", 0) == 0; });
    };
    if (opt.type_name != "none" && opt.type_name != "panels" && opt.type_name != "porous") {
        err.emplace_back("pv.type must be none, panels or porous (got " + opt.type_name + ")");
        return err;
    }
    if (!opt.active()) {
        for (const char* k : kPvKeys) {
            if (std::string(k) != "type" && opt.has(k)) { err.emplace_back(std::string("pv.") + k + " has no effect with pv.type = none"); }
        }
        return err;
    }
    auto refuse = [&] (const char* k, const std::string& why) {
        if (opt.has(k)) { err.emplace_back(std::string("pv.") + k + " has no effect " + why); }
    };
    auto require = [&] (const char* k, const std::string& why) {
        if (!opt.has(k)) { err.emplace_back(std::string("pv.") + k + " is required " + why); return false; }
        return !parse_failed(k);
    };
    // The porous slab (PvPorous.H): its table in place of the panels' wall law and loads, and the rows' layout.
    if (opt.porous()) {
        if (require("porous_table", "with pv.type = porous") && opt.porous_table.empty()) {
            err.emplace_back("pv.porous_table must not be empty");
        }
        refuse("z0", "with pv.type = porous (pv.porous_table holds the array's coefficients)");
        refuse("force_file", "with pv.type = porous (the tables are not resolved; the log has the array's force)");
        if (opt.theta_mode_name == "ambient") {
            err.emplace_back("pv.theta_mode = ambient is not supported with pv.type = porous yet (none, fixed or energy_balance)");
        }
        if (opt.layout == "file") {
            err.emplace_back("pv.layout = file is not supported with pv.type = porous yet (the slab is that of pv.layout = rows)");
            return err;
        }
    } else {
        refuse("porous_table", "unless pv.type = porous");
    }
    // The panels' wall law and loads (PvForcing.H, PvLoads.H), with either layout. Whether a stage reads them is the
    // application's check.
    if (opt.has("z0") && !parse_failed("z0") && !(std::isfinite(opt.z0) && opt.z0 > 0 && opt.z0 <= kMaxPvZ0)) {
        err.emplace_back("pv.z0 must be finite, > 0 and <= " + num(kMaxPvZ0) + " m (got " + num(opt.z0) + ")");
    }
    if (opt.has("force_file") && opt.force_file.empty()) { err.emplace_back("pv.force_file must not be empty"); }
    // The wind at every table (PvTableWind.H), resolved or porous, with either layout. pv.pitch is its slab's extent.
    const bool wind = opt.has("table_wind_file");
    if (wind && opt.table_wind_file.empty()) { err.emplace_back("pv.table_wind_file must not be empty"); }
    if (wind && !opt.table_wind_file.empty() && opt.table_wind_file == opt.force_file) {
        err.emplace_back("pv.table_wind_file and pv.force_file must be two files (got " + opt.force_file + " for both)");
    }
    // An output with the name of an input would overwrite it.
    for (const char* out : {"force_file", "table_wind_file"}) {
        const std::string& name = out[0] == 'f' ? opt.force_file : opt.table_wind_file;
        for (const char* in : {"file", "porous_table"}) {
            if (opt.has(out) && opt.has(in) && !name.empty() && name == (in[0] == 'f' ? opt.file : opt.porous_table)) {
                err.emplace_back(std::string("pv.") + out + " would overwrite pv." + in + " (got " + name + " for both)");
            }
        }
    }
    // The panels' heat (PvHeat.H), with either layout.
    const std::string& tm = opt.theta_mode_name;
    if (tm != "none" && tm != "ambient" && tm != "fixed" && tm != "energy_balance") {
        err.emplace_back("pv.theta_mode must be none, ambient, fixed or energy_balance (got " + tm + ")");
    } else {
        const bool fixed = tm == "fixed", balance = tm == "energy_balance";
        if (fixed) {
            if (require("theta_panel", "with pv.theta_mode = fixed") && !(std::isfinite(opt.theta_panel) && opt.theta_panel > 0)) {
                err.emplace_back("pv.theta_panel must be finite and > 0 K (got " + num(opt.theta_panel) + ")");
            }
        } else {
            refuse("theta_panel", "unless pv.theta_mode = fixed");
        }
        if (balance) {
            if (require("poa_irradiance", "with pv.theta_mode = energy_balance")
                && !(std::isfinite(opt.poa_irradiance) && opt.poa_irradiance >= 0 && opt.poa_irradiance <= kMaxPvIrradiance)) {
                err.emplace_back("pv.poa_irradiance must be finite, >= 0 and <= " + num(kMaxPvIrradiance) + " W/m^2 (got "
                                 + num(opt.poa_irradiance) + ")");
            }
            const bool a_ok = require("absorptance", "with pv.theta_mode = energy_balance");
            if (a_ok && !finite_in(opt.absorptance, 0, 1) && opt.absorptance != 1) {
                err.emplace_back("pv.absorptance must be in (0, 1] (got " + num(opt.absorptance) + ")");
            }
            if (require("efficiency", "with pv.theta_mode = energy_balance")) {
                if (!(std::isfinite(opt.efficiency) && opt.efficiency >= 0 && opt.efficiency < 1)) {
                    err.emplace_back("pv.efficiency must be in [0, 1) (got " + num(opt.efficiency) + ")");
                } else if (a_ok && std::isfinite(opt.absorptance) && !(opt.efficiency < opt.absorptance)) {
                    err.emplace_back("pv.efficiency must be below pv.absorptance (the electrical yield is part of the absorbed light; got "
                                     + num(opt.efficiency) + " and " + num(opt.absorptance) + ")");
                }
            }
            if (require("emissivity", "with pv.theta_mode = energy_balance")
                && !(std::isfinite(opt.emissivity) && opt.emissivity >= 0 && opt.emissivity <= 1)) {
                err.emplace_back("pv.emissivity must be in [0, 1] (got " + num(opt.emissivity) + ")");
            }
        } else {
            for (const char* k : {"poa_irradiance", "absorptance", "efficiency", "emissivity"}) {
                refuse(k, "unless pv.theta_mode = energy_balance");
            }
        }
        if (tm == "none") {
            refuse("air_density", "with pv.theta_mode = none");
        } else if (opt.has("air_density") && !parse_failed("air_density")
                   && !(std::isfinite(opt.air_density) && opt.air_density >= 0.3 && opt.air_density <= 1.5)) {
            err.emplace_back("pv.air_density must be finite, >= 0.3 and <= 1.5 kg/m^3 (got " + num(opt.air_density) + ")");
        }
    }
    // The ground's shadow (GroundHeatFlux.H): the three keys together. Whether the surface layer takes a heat flux is
    // the application's check.
    // With vapour.shaded_ground_flux (Vapour.H) the sun's position alone is enough: the heat's shadow is then optional.
    const bool any_sun = opt.has("sun_zenith") || opt.has("sun_azimuth") || opt.has("shaded_heat_flux") || opt.vapour_shadow;
    if (any_sun) {
        const std::string why = opt.vapour_shadow
            ? "with any of pv.sun_zenith, pv.sun_azimuth and pv.shaded_heat_flux, and with vapour.shaded_ground_flux (the "
              "ground's shadow)"
            : "with any of pv.sun_zenith, pv.sun_azimuth and pv.shaded_heat_flux (the ground's shadow)";
        if (require("sun_zenith", why) && !(std::isfinite(opt.sun_zenith) && opt.sun_zenith >= 0 && opt.sun_zenith <= kMaxSunZenith)) {
            err.emplace_back("pv.sun_zenith must be in [0, " + num(kMaxSunZenith) + "] deg (got " + num(opt.sun_zenith) + ")");
        }
        if (require("sun_azimuth", why) && !(std::isfinite(opt.sun_azimuth) && opt.sun_azimuth >= 0 && opt.sun_azimuth < 360)) {
            err.emplace_back("pv.sun_azimuth must be in [0, 360) deg (got " + num(opt.sun_azimuth) + ")");
        }
        if ((opt.vapour_shadow ? opt.has("shaded_heat_flux") : require("shaded_heat_flux", why))
            && !(std::isfinite(opt.shaded_heat_flux) && std::abs(opt.shaded_heat_flux) <= kMaxGroundHeatFlux)) {
            err.emplace_back("pv.shaded_heat_flux must be finite with |q| <= " + num(kMaxGroundHeatFlux) + " K m/s (got "
                             + num(opt.shaded_heat_flux) + ")");
        }
    }
    if (opt.layout != "rows" && opt.layout != "file") {
        err.emplace_back("pv.layout must be rows or file (got " + opt.layout + ")");
        return err;
    }
    if (opt.layout == "file") {
        if (require("file", "with pv.layout = file") && opt.file.empty()) { err.emplace_back("pv.file must not be empty"); }
        if (wind) {
            // Each table's horizontal run is compared with it once pv.file is read (PvTableWind::open).
            if (require("pitch", "with pv.table_wind_file (the extent of each table's slab)") && !finite_in(opt.pitch, 0, HUGE_VAL)) {
                err.emplace_back("pv.pitch must be finite and > 0 (m; got " + num(opt.pitch) + ")");
            }
        } else {
            refuse("pitch", "with pv.layout = file unless pv.table_wind_file is given (each line of pv.file gives its table)");
        }
        for (const char* k : {"mount", "rows", "chord", "table_length", "tables", "table_gap", "azimuth", "tilt",
                              "tracker_angle", "clearance", "axis_height", "center"}) {
            refuse(k, "with pv.layout = file (each line of pv.file gives its table)");
        }
        return err;
    }
    refuse("file", "with pv.layout = rows");
    if (opt.mount != "fixed" && opt.mount != "tracker") {
        err.emplace_back("pv.mount must be fixed or tracker (got " + opt.mount + ")");
        return err;
    }
    const bool tracker = opt.mount == "tracker";
    const double angle = tracker ? opt.tracker_angle : opt.tilt;
    bool angle_ok = false;
    if (tracker) {
        refuse("tilt", "with pv.mount = tracker (pv.tracker_angle sets the panels' angle)");
        refuse("clearance", "with pv.mount = tracker (pv.axis_height sets the panels' height)");
        if (require("tracker_angle", "with pv.mount = tracker")) {
            angle_ok = finite_in(opt.tracker_angle, -90, 90);
            if (!angle_ok) { err.emplace_back("pv.tracker_angle must be in (-90, 90) degrees (got " + num(opt.tracker_angle) + ")"); }
        }
    } else {
        refuse("tracker_angle", "with pv.mount = fixed (pv.tilt sets the panels' angle)");
        refuse("axis_height", "with pv.mount = fixed (pv.clearance sets the panels' height)");
        if (require("tilt", "with pv.mount = fixed")) {
            angle_ok = finite_in(opt.tilt, -90, 90);
            if (!angle_ok) { err.emplace_back("pv.tilt must be in (-90, 90) degrees (got " + num(opt.tilt) + ")"); }
        }
    }
    bool chord_ok = false;
    if (require("chord", "with pv.layout = rows")) {
        chord_ok = finite_in(opt.chord, 0, HUGE_VAL);
        if (!chord_ok) { err.emplace_back("pv.chord must be finite and > 0 (m; got " + num(opt.chord) + ")"); }
    }
    if (require("table_length", "with pv.layout = rows") && !finite_in(opt.table_length, 0, HUGE_VAL)) {
        err.emplace_back("pv.table_length must be finite and > 0 (m; got " + num(opt.table_length) + ")");
    }
    if (require("center", "with pv.layout = rows")
        && !(std::isfinite(opt.center[0]) && std::isfinite(opt.center[1]))) {
        err.emplace_back("pv.center must be two finite numbers (m)");
    }
    const bool rows_ok = require("rows", "with pv.layout = rows");
    if (rows_ok && !is_count(opt.rows)) {
        err.emplace_back("pv.rows must be an integer from 1 to 10000 (got " + num(opt.rows) + ")");
    } else if (!rows_ok) {
        // pv.pitch is judged once pv.rows is known.
    } else if (opt.rows > 1 || wind) {
        if (require("pitch", opt.rows > 1 ? "with pv.rows > 1" : "with pv.table_wind_file (the extent of the table's slab)")) {
            const double run = (chord_ok && angle_ok) ? opt.chord * std::cos(angle * kPi / 180) : 0.0;
            if (!std::isfinite(opt.pitch) || !(opt.pitch > run) || !(opt.pitch > 0)) {
                err.emplace_back("pv.pitch must be finite and larger than the panels' horizontal run, pv.chord cos(angle) = "
                                 + num(run) + " m (got " + num(opt.pitch) + ")");
            }
        }
    } else {
        refuse("pitch", "with pv.rows = 1 unless pv.table_wind_file is given");
    }
    if (opt.has("tables") && parse_failed("tables")) {
        // pv.table_gap is judged once pv.tables is known.
    } else if (opt.has("tables") && !is_count(opt.tables)) {
        err.emplace_back("pv.tables must be an integer from 1 to 10000 (got " + num(opt.tables) + ")");
    } else if (opt.tables > 1) {
        if (opt.has("table_gap") && !parse_failed("table_gap") && !(std::isfinite(opt.table_gap) && opt.table_gap >= 0)) {
            err.emplace_back("pv.table_gap must be finite and >= 0 (m; got " + num(opt.table_gap) + ")");
        }
    } else {
        refuse("table_gap", "with pv.tables = 1");
    }
    if (opt.porous() && rows_ok && is_count(opt.rows) && opt.rows < 2) {
        err.emplace_back("pv.rows must be at least 2 with pv.type = porous (pv.pitch sets the slab's extent across the rows; got "
                         + num(opt.rows) + ")");
    }
    if (is_count(opt.rows) && is_count(opt.tables) && opt.rows * opt.tables > kMaxTables) {
        err.emplace_back("pv.rows * pv.tables must be at most " + std::to_string(static_cast<long>(kMaxTables)) + " tables (got "
                         + num(opt.rows * opt.tables) + ")");
    }
    if (opt.has("azimuth") && !parse_failed("azimuth") && !(std::isfinite(opt.azimuth) && opt.azimuth >= 0 && opt.azimuth < 360)) {
        err.emplace_back("pv.azimuth must be in [0, 360) degrees (got " + num(opt.azimuth) + ")");
    }
    if (tracker) {
        if (require("axis_height", "with pv.mount = tracker")) {
            const double half = (chord_ok && angle_ok) ? 0.5 * opt.chord * std::abs(std::sin(angle * kPi / 180)) : 0.0;
            if (!std::isfinite(opt.axis_height) || !(opt.axis_height > half) || !(opt.axis_height > 0)) {
                err.emplace_back("pv.axis_height must be finite and above the panels' low edge, 0.5 pv.chord |sin(pv.tracker_angle)| = "
                                 + num(half) + " m (got " + num(opt.axis_height) + ")");
            }
        }
    } else if (require("clearance", "with pv.mount = fixed") && !finite_in(opt.clearance, 0, HUGE_VAL)) {
        err.emplace_back("pv.clearance must be finite and > 0 (m; got " + num(opt.clearance) + ")");
    }
    return err;
}

std::vector<PvTable> pv_tables_from_rows (const PvOptions& opt)
{
    const bool tracker = opt.mount == "tracker";
    const double angle = tracker ? opt.tracker_angle : opt.tilt;
    const double phi = opt.azimuth * kPi / 180;
    const double fx = std::sin(phi), fy = std::cos(phi);   // the facing direction
    const double ax = std::cos(phi), ay = -std::sin(phi);  // the row axis
    const int nr = static_cast<int>(opt.rows), nt = static_cast<int>(opt.tables);
    const double step = opt.table_length + (nt > 1 ? opt.table_gap : 0.0);
    std::vector<PvTable> out;
    for (int r = 0; r < nr; ++r) {
        const double sr = (r - 0.5 * (nr - 1)) * (nr > 1 ? opt.pitch : 0.0);
        for (int m = 0; m < nt; ++m) {
            const double sm = (m - 0.5 * (nt - 1)) * step;
            PvTable t;
            t.x = opt.center[0] + sr * fx + sm * ax;
            t.y = opt.center[1] + sr * fy + sm * ay;
            t.azimuth = opt.azimuth;
            t.tilt = angle;
            t.length = opt.table_length;
            t.chord = opt.chord;
            t.clearance = tracker ? opt.axis_height - 0.5 * opt.chord * std::abs(std::sin(angle * kPi / 180)) : opt.clearance;
            out.push_back(t);
        }
    }
    return out;
}

std::vector<PvTable> parse_pv_tables (const std::string& text, const std::string& file, std::vector<std::string>& err)
{
    std::vector<PvTable> out;
    std::istringstream is(text);
    std::string line;
    int ln = 0;
    while (std::getline(is, line)) {
        ++ln;
        const auto hash = line.find('#');
        if (hash != std::string::npos) { line.erase(hash); }
        std::replace(line.begin(), line.end(), ',', ' ');
        std::istringstream ls(line);
        std::vector<double> v;
        std::string tok;
        bool bad = false;
        while (ls >> tok) {
            double x = 0;
            if (!parse_number(tok, x)) { bad = true; break; }
            v.push_back(x);
        }
        if (!bad && v.empty()) { continue; }
        const std::string where = "pv.file = " + file + ", line " + std::to_string(ln) + ": ";
        if (bad || v.size() != 7) {
            err.emplace_back(where + "needs 7 numbers: x y azimuth tilt length chord clearance");
            continue;
        }
        PvTable t{v[0], v[1], v[2], v[3], v[4], v[5], v[6]};
        std::string why;
        if (!std::isfinite(t.x) || !std::isfinite(t.y)) { why = "x and y must be finite"; }
        else if (!(std::isfinite(t.azimuth) && t.azimuth >= 0 && t.azimuth < 360)) { why = "azimuth must be in [0, 360) degrees"; }
        else if (!finite_in(t.tilt, -90, 90)) { why = "tilt must be in (-90, 90) degrees"; }
        else if (!finite_in(t.length, 0, HUGE_VAL)) { why = "length must be finite and > 0 (m)"; }
        else if (!finite_in(t.chord, 0, HUGE_VAL)) { why = "chord must be finite and > 0 (m)"; }
        else if (!finite_in(t.clearance, 0, HUGE_VAL)) { why = "clearance must be finite and > 0 (m)"; }
        if (!why.empty()) { err.emplace_back(where + why); continue; }
        out.push_back(t);
    }
    if (err.empty() && out.empty()) { err.emplace_back("pv.file = " + file + ": no table in the file"); }
    if (static_cast<double>(out.size()) > kMaxTables) {
        err.emplace_back("pv.file = " + file + ": " + std::to_string(out.size()) + " tables, more than "
                         + std::to_string(static_cast<long>(kMaxTables)));
    }
    return out;
}

PvPanel make_pv_panel (const PvTable& tb)
{
    PvPanel s;
    const double phi = tb.azimuth * kPi / 180, beta = tb.tilt * kPi / 180;
    const double fx = std::sin(phi), fy = std::cos(phi);
    s.c[0] = tb.x;
    s.c[1] = tb.y;
    s.c[2] = centre_height(tb);
    s.a[0] = std::cos(phi);
    s.a[1] = -std::sin(phi);
    s.a[2] = 0;
    s.t[0] = std::cos(beta) * fx;
    s.t[1] = std::cos(beta) * fy;
    s.t[2] = -std::sin(beta);
    // n = a x t = (sin(beta) f, cos(beta)).
    s.n[0] = s.a[1] * s.t[2] - s.a[2] * s.t[1];
    s.n[1] = s.a[2] * s.t[0] - s.a[0] * s.t[2];
    s.n[2] = s.a[0] * s.t[1] - s.a[1] * s.t[0];
    s.hl = 0.5 * tb.length;
    s.hw = 0.5 * tb.chord;
    for (int d = 0; d < 3; ++d) {
        const double e = s.hl * std::abs(s.a[d]) + s.hw * std::abs(s.t[d]);
        s.lo[d] = s.c[d] - e;
        s.hi[d] = s.c[d] + e;
        s.b[d] = s.c[d];
    }
    return s;
}

void PvArray::build (const PvOptions& opt, const amrex::Geometry& geom, const amrex::MultiFab& z_nd,
                     const amrex::BoxArray& cell_ba, const amrex::DistributionMapping& dm)
{
    if (!opt.active()) { amrex::Abort("steer: PvArray::build needs pv.type = panels"); }
    if (opt.layout == "rows") {
        build_from_tables(pv_tables_from_rows(opt), "pv.layout = rows", geom, z_nd, cell_ba, dm);
        return;
    }
    // The file on the I/O rank, its text on every rank.
    std::string text;
    int ok = 1;
    const int root = amrex::ParallelDescriptor::IOProcessorNumber();
    if (amrex::ParallelDescriptor::IOProcessor()) {
        std::ifstream is(opt.file);
        if (is) {
            std::ostringstream ss;
            ss << is.rdbuf();
            text = ss.str();
        } else {
            ok = 0;
        }
    }
    amrex::ParallelDescriptor::Bcast(&ok, 1, root);
    if (ok == 0) { amrex::Abort("steer: pv.file = " + opt.file + ": cannot be read"); }
    long n = static_cast<long>(text.size());
    amrex::ParallelDescriptor::Bcast(&n, 1, root);
    text.resize(static_cast<std::size_t>(n));
    if (n > 0) { amrex::ParallelDescriptor::Bcast(text.data(), static_cast<std::size_t>(n), root); }
    std::vector<std::string> err;
    const auto tables = parse_pv_tables(text, opt.file, err);
    if (!err.empty()) {
        std::string msg = "steer: pv.file errors:";
        for (const auto& e : err) { msg += "\n  " + e; }
        amrex::Abort(msg);
    }
    build_from_tables(tables, "pv.file = " + opt.file, geom, z_nd, cell_ba, dm);
}

void PvArray::build_from_tables (const std::vector<PvTable>& tables, const std::string& where, const amrex::Geometry& geom,
                                 const amrex::MultiFab& z_nd, const amrex::BoxArray& cell_ba,
                                 const amrex::DistributionMapping& dm)
{
    m_active = true;
    m_ntables = static_cast<int>(tables.size());
    m_table_area = 0;
    m_area_below = 0;
    m_panels.clear();
    for (int n = 0; n < cell_ba.size(); ++n) {
        if (cell_ba[n].length(2) != geom.Domain().length(2)) {
            amrex::Abort("steer: pv: every box must span the column (the mesh's layout does)");
        }
    }
    const auto dx = geom.CellSizeArray();
    const auto plo = geom.ProbLoArray();
    const auto phi = geom.ProbHiArray();
    const double h[2] = {static_cast<double>(dx[0]), static_cast<double>(dx[1])};

    // The panels with their periodic images near the domain.
    const int ncell[2] = {geom.Domain().length(0), geom.Domain().length(1)};
    std::vector<PvPanel> panels;
    for (std::size_t m = 0; m < tables.size(); ++m) {
        PvPanel s = make_pv_panel(tables[m]);
        s.table = static_cast<int>(m);
        m_panels.push_back(s);
        m_table_area += tables[m].length * tables[m].chord;
        std::array<std::vector<double>, 2> shifts;
        for (int d = 0; d < 2; ++d) {
            const double lo = static_cast<double>(plo[d]), hi = static_cast<double>(phi[d]);
            const char* ax = d == 0 ? "x" : "y";
            if (geom.isPeriodic(d)) {
                const double l = hi - lo;
                if (s.hi[d] - s.lo[d] >= l) {
                    amrex::Abort("steer: " + where + ": table " + std::to_string(m + 1) + " is wider in " + ax
                                 + " than the periodic domain");
                }
                if (s.lo[d] < lo - l || s.hi[d] > hi + l) {
                    amrex::Abort("steer: " + where + ": table " + std::to_string(m + 1) + " lies more than one period from the domain in " + ax);
                }
                for (const double sh : {-l, 0.0, l}) {
                    if (s.hi[d] + sh >= lo - 2 * h[d] && s.lo[d] + sh <= hi + 2 * h[d]) { shifts[static_cast<std::size_t>(d)].push_back(sh); }
                }
            } else {
                if (s.lo[d] < lo + h[d] || s.hi[d] > hi - h[d]) {
                    amrex::Abort("steer: " + where + ": table " + std::to_string(m + 1) + " reaches within one cell of the domain's "
                                 + (s.lo[d] < lo + h[d] ? "low " : "high ") + ax + " face (x " + num(s.lo[0]) + " to " + num(s.hi[0])
                                 + ", y " + num(s.lo[1]) + " to " + num(s.hi[1]) + " m)");
                }
                shifts[static_cast<std::size_t>(d)].push_back(0.0);
            }
        }
        for (const double sx : shifts[0]) {
            for (const double sy : shifts[1]) {
                PvPanel p = s;
                p.c[0] += sx; p.lo[0] += sx; p.hi[0] += sx;
                p.c[1] += sy; p.lo[1] += sy; p.hi[1] += sy;
                p.shift[0] = sx > 0 ? ncell[0] : (sx < 0 ? -ncell[0] : 0);
                p.shift[1] = sy > 0 ? ncell[1] : (sy < 0 ? -ncell[1] : 0);
                panels.push_back(p);
            }
        }
    }

    const amrex::Box& dom = geom.Domain();
    const int k0 = dom.smallEnd(2), ktop = dom.bigEnd(2);
    const double x0 = static_cast<double>(plo[0]), y0 = static_cast<double>(plo[1]);
    const double dxd = h[0], dyd = h[1];
    const bool per[2] = {geom.isPeriodic(0), geom.isPeriodic(1)};
    const int dlo[2] = {dom.smallEnd(0), dom.smallEnd(1)}, dhi[2] = {dom.bigEnd(0) + 1, dom.bigEnd(1) + 1};

    // The panels that may touch a box (with a cell's margin for dual volumes and ghost centroids).
    auto near_panels = [&] (const amrex::Box& bx) {
        const amrex::Box c = amrex::enclosedCells(bx);
        const double lo[3] = {x0 + (c.smallEnd(0) - 1) * dxd, y0 + (c.smallEnd(1) - 1) * dyd, -HUGE_VAL};
        const double hi[3] = {x0 + (c.bigEnd(0) + 2) * dxd, y0 + (c.bigEnd(1) + 2) * dyd, HUGE_VAL};
        std::vector<PvPanel> v;
        for (const auto& p : panels) {
            if (pv_box_meets(p, lo, hi)) { v.push_back(p); }
        }
        return v;
    };

    // The faces.
    double fmax = 0;
    for (int d = 0; d < 3; ++d) {
        amrex::IntVect nodal(0);
        nodal[d] = 1;
        auto& bl = m_blocked[static_cast<std::size_t>(d)];
        auto& fr = m_fraction[static_cast<std::size_t>(d)];
        auto& ft = m_face_table[static_cast<std::size_t>(d)];
        bl.define(amrex::convert(cell_ba, nodal), dm, 1, 0);
        ft.define(amrex::convert(cell_ba, nodal), dm, 1, 0);
        ft.setVal(-1);
        fr.define(amrex::convert(cell_ba, nodal), dm, 1, 0);
        bl.setVal(0);
        fr.setVal(0);
        for (amrex::MFIter mfi(bl, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            const amrex::Box bx = mfi.tilebox();
            const auto list = near_panels(amrex::grow(bx, 1));
            if (list.empty()) { continue; }
            amrex::Gpu::DeviceVector<PvPanel> dp(list.size());
            amrex::Gpu::copy(amrex::Gpu::hostToDevice, list.begin(), list.end(), dp.begin());
            const PvPanel* pp = dp.data();
            const int np = static_cast<int>(list.size());
            const auto b = bl.array(mfi);
            const auto f = fr.array(mfi);
            const auto t = ft.array(mfi);
            const PvEta ev{z_nd.const_array(mfi), k0};
            if (d == 0) {
                const bool open_lo = !per[0];
                const int ilo = dlo[0], ihi = dhi[0];
                amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    const double lo[3] = {x0 + (i - 0.5) * dxd, y0 + j * dyd, 0.5 * (ev.eta(i, j, k) + ev.eta(i, j + 1, k))};
                    const double hi[3] = {x0 + (i + 0.5) * dxd, y0 + (j + 1) * dyd, 0.5 * (ev.eta(i, j, k + 1) + ev.eta(i, j + 1, k + 1))};
                    const bool edge = open_lo && (i == ilo || i == ihi);
                    const double p[3] = {lo[0], y0 + (j + 0.5) * dyd, edge ? 0.0 : ev.etac(i - 1, j, k)};
                    const double q[3] = {hi[0], p[1], edge ? 0.0 : ev.etac(i, j, k)};
                    double area = 0;
                    bool cut = false;
                    int tab = -1;
                    for (int m = 0; m < np; ++m) {
                        area += pv_projected_area(pp[m], lo, hi, 0);
                        const bool cm = !edge && pv_segment_cuts(pp[m], p, q,
                                                               pv_centroid_distance(pp[m], x0, y0, dxd, dyd, i - 1, j, p[2]),
                                                               pv_centroid_distance(pp[m], x0, y0, dxd, dyd, i, j, q[2]));
                        if (cm && !cut) { tab = pp[m].table; }
                        cut = cut || cm;
                    }
                    f(i, j, k) = static_cast<amrex::Real>(area / (dyd * (hi[2] - lo[2])));
                    b(i, j, k) = cut ? amrex::Real(1) : amrex::Real(0);
                    t(i, j, k) = static_cast<amrex::Real>(tab);
                });
            } else if (d == 1) {
                const bool open_lo = !per[1];
                const int jlo = dlo[1], jhi = dhi[1];
                amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    const double lo[3] = {x0 + i * dxd, y0 + (j - 0.5) * dyd, 0.5 * (ev.eta(i, j, k) + ev.eta(i + 1, j, k))};
                    const double hi[3] = {x0 + (i + 1) * dxd, y0 + (j + 0.5) * dyd, 0.5 * (ev.eta(i, j, k + 1) + ev.eta(i + 1, j, k + 1))};
                    const bool edge = open_lo && (j == jlo || j == jhi);
                    const double p[3] = {x0 + (i + 0.5) * dxd, lo[1], edge ? 0.0 : ev.etac(i, j - 1, k)};
                    const double q[3] = {p[0], hi[1], edge ? 0.0 : ev.etac(i, j, k)};
                    double area = 0;
                    bool cut = false;
                    int tab = -1;
                    for (int m = 0; m < np; ++m) {
                        area += pv_projected_area(pp[m], lo, hi, 1);
                        const bool cm = !edge && pv_segment_cuts(pp[m], p, q,
                                                               pv_centroid_distance(pp[m], x0, y0, dxd, dyd, i, j - 1, p[2]),
                                                               pv_centroid_distance(pp[m], x0, y0, dxd, dyd, i, j, q[2]));
                        if (cm && !cut) { tab = pp[m].table; }
                        cut = cut || cm;
                    }
                    f(i, j, k) = static_cast<amrex::Real>(area / (dxd * (hi[2] - lo[2])));
                    b(i, j, k) = cut ? amrex::Real(1) : amrex::Real(0);
                    t(i, j, k) = static_cast<amrex::Real>(tab);
                });
            } else {
                amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    const bool bottom = k == k0, top = k == ktop + 1;
                    const double etop = 0.25 * (ev.eta(i, j, k) + ev.eta(i + 1, j, k) + ev.eta(i, j + 1, k) + ev.eta(i + 1, j + 1, k));
                    const double lo[3] = {x0 + i * dxd, y0 + j * dyd, bottom ? 0.0 : ev.etac(i, j, k - 1)};
                    const double hi[3] = {x0 + (i + 1) * dxd, y0 + (j + 1) * dyd, top ? etop : ev.etac(i, j, k)};
                    const bool edge = bottom || top;
                    const double p[3] = {x0 + (i + 0.5) * dxd, y0 + (j + 0.5) * dyd, lo[2]};
                    const double q[3] = {p[0], p[1], hi[2]};
                    double area = 0;
                    bool cut = false;
                    int tab = -1;
                    for (int m = 0; m < np; ++m) {
                        area += pv_projected_area(pp[m], lo, hi, 2);
                        const bool cm = !edge && pv_segment_cuts(pp[m], p, q,
                                                               pv_centroid_distance(pp[m], x0, y0, dxd, dyd, i, j, p[2]),
                                                               pv_centroid_distance(pp[m], x0, y0, dxd, dyd, i, j, q[2]));
                        if (cm && !cut) { tab = pp[m].table; }
                        cut = cut || cm;
                    }
                    f(i, j, k) = static_cast<amrex::Real>(area / (dxd * dyd));
                    b(i, j, k) = cut ? amrex::Real(1) : amrex::Real(0);
                    t(i, j, k) = static_cast<amrex::Real>(tab);
                });
            }
            // dp lives until the kernels are done.
            amrex::Gpu::streamSynchronize();
        }
        bl.OverrideSync(geom.periodicity());
        fr.OverrideSync(geom.periodicity());
        ft.OverrideSync(geom.periodicity());
        fmax = std::max(fmax, static_cast<double>(fr.max(0)));
    }
    if (fmax > 1 + 1e-9) {
        amrex::Abort("steer: " + where + ": panels overlap in one face's dual volume (fraction " + num(fmax)
                     + " > 1); place the tables further apart or refine the mesh");
    }

    // The cells.
    m_cells.define(cell_ba, dm, kNumPvCellComps, 1);
    m_cells.setVal(0);
    m_cell_table.define(cell_ba, dm, 1, 1);
    m_cell_table.setVal(-1);
    for (amrex::MFIter mfi(m_cells, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const amrex::Box bx = mfi.tilebox();
        const auto list = near_panels(bx);
        if (list.empty()) { continue; }
        amrex::Gpu::DeviceVector<PvPanel> dp(list.size());
        amrex::Gpu::copy(amrex::Gpu::hostToDevice, list.begin(), list.end(), dp.begin());
        const PvPanel* pp = dp.data();
        const int np = static_cast<int>(list.size());
        const auto c = m_cells.array(mfi);
        const auto ct = m_cell_table.array(mfi);
        const auto z = z_nd.const_array(mfi);
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            auto eta = [&] (int ii, int jj, int kk) {
                return static_cast<double>(z(ii, jj, kk)) - static_cast<double>(z(ii, jj, k0));
            };
            const double elo = 0.25 * (eta(i, j, k) + eta(i + 1, j, k) + eta(i, j + 1, k) + eta(i + 1, j + 1, k));
            const double ehi = 0.25 * (eta(i, j, k + 1) + eta(i + 1, j, k + 1) + eta(i, j + 1, k + 1) + eta(i + 1, j + 1, k + 1));
            const double lo[3] = {x0 + i * dxd, y0 + j * dyd, elo};
            const double hi[3] = {x0 + (i + 1) * dxd, y0 + (j + 1) * dyd, ehi};
            const double cen[3] = {x0 + (i + 0.5) * dxd, y0 + (j + 0.5) * dyd, 0.5 * (elo + ehi)};
            double sum = 0, best = 0;
            int count = 0, mbest = -1;
            for (int m = 0; m < np; ++m) {
                const double a = pv_area(pp[m], lo, hi);
                if (a > 0) {
                    sum += a;
                    ++count;
                    if (a > best) { best = a; mbest = m; }
                }
            }
            if (mbest < 0) { return; }
            const PvPanel& s = pp[mbest];
            const double r[3] = {cen[0] - s.c[0], cen[1] - s.c[1], cen[2] - s.c[2]};
            c(i, j, k, kPvArea) = static_cast<amrex::Real>(sum);
            c(i, j, k, kPvCount) = static_cast<amrex::Real>(count);
            c(i, j, k, kPvNx) = static_cast<amrex::Real>(s.n[0]);
            c(i, j, k, kPvNy) = static_cast<amrex::Real>(s.n[1]);
            c(i, j, k, kPvNz) = static_cast<amrex::Real>(s.n[2]);
            c(i, j, k, kPvOffset) = static_cast<amrex::Real>(pv_dot3(r, s.n));
            ct(i, j, k) = static_cast<amrex::Real>(s.table);
        });
        amrex::Gpu::streamSynchronize();
    }
    m_cells.FillBoundary(geom.periodicity());
    m_cell_table.FillBoundary(geom.periodicity());

    // The panels' area below the first cell centroids: no segment runs there, so it blocks no face.
    double below = 0;
    for (amrex::MFIter mfi(m_cells, false); mfi.isValid(); ++mfi) {
        amrex::Box bx = mfi.validbox();
        bx.setSmall(2, k0);
        bx.setBig(2, k0);
        const auto list = near_panels(bx);
        if (list.empty()) { continue; }
        amrex::Gpu::DeviceVector<PvPanel> dp(list.size());
        amrex::Gpu::copy(amrex::Gpu::hostToDevice, list.begin(), list.end(), dp.begin());
        const PvPanel* pp = dp.data();
        const int np = static_cast<int>(list.size());
        const PvEta ev{z_nd.const_array(mfi), k0};
        amrex::ReduceOps<amrex::ReduceOpSum> sop;
        amrex::ReduceData<double> sdata(sop);
        sop.eval(bx, sdata, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept -> amrex::GpuTuple<double>
        {
            const double lo[3] = {x0 + i * dxd, y0 + j * dyd, 0.0};
            const double hi[3] = {x0 + (i + 1) * dxd, y0 + (j + 1) * dyd, ev.etac(i, j, k0)};
            double a = 0;
            for (int m = 0; m < np; ++m) { a += pv_area(pp[m], lo, hi); }
            return {a};
        });
        below += amrex::get<0>(sdata.value(sop));
    }
    amrex::ParallelDescriptor::ReduceRealSum(below);
    m_area_below = below;

    // A panel in the top layer.
    amrex::ReduceOps<amrex::ReduceOpMax> rop;
    amrex::ReduceData<amrex::Real> rdata(rop);
    for (amrex::MFIter mfi(m_cells, false); mfi.isValid(); ++mfi) {
        const auto c = m_cells.const_array(mfi);
        rop.eval(mfi.validbox(), rdata, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept -> amrex::GpuTuple<amrex::Real>
        {
            return {k == ktop ? c(i, j, k, kPvArea) : amrex::Real(0)};
        });
    }
    amrex::Real top = amrex::get<0>(rdata.value(rop));
    amrex::ParallelDescriptor::ReduceRealMax(top);
    if (top > 0) {
        amrex::Abort("steer: " + where + ": a panel reaches the top layer of the mesh; raise the top of the domain or lower the panels");
    }
}

void PvArray::plot_fields (amrex::MultiFab& out, std::vector<std::string>& names) const
{
    names = {"pv_area", "pv_count", "pv_nx", "pv_ny", "pv_nz", "pv_offset", "pv_blocked"};
    out.define(m_cells.boxArray(), m_cells.DistributionMap(), static_cast<int>(names.size()), 0);
    amrex::MultiFab::Copy(out, m_cells, 0, 0, kNumPvCellComps, 0);
    for (amrex::MFIter mfi(out, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const auto o = out.array(mfi);
        const auto bx = m_blocked[0].const_array(mfi);
        const auto by = m_blocked[1].const_array(mfi);
        const auto bz = m_blocked[2].const_array(mfi);
        amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            int bits = 0;
            if (bx(i, j, k) > 0) { bits |= 1; }
            if (bx(i + 1, j, k) > 0) { bits |= 2; }
            if (by(i, j, k) > 0) { bits |= 4; }
            if (by(i, j + 1, k) > 0) { bits |= 8; }
            if (bz(i, j, k) > 0) { bits |= 16; }
            if (bz(i, j, k + 1) > 0) { bits |= 32; }
            o(i, j, k, kNumPvCellComps) = static_cast<amrex::Real>(bits);
        });
    }
    amrex::Gpu::streamSynchronize();
}

std::string PvArray::summary (const amrex::Geometry& geom) const
{
    if (!m_active) { return ""; }
    std::ostringstream os;
    os.precision(8);
    const double cells = static_cast<double>(m_cells.sum(kPvArea));
    os << m_ntables << " table" << (m_ntables == 1 ? "" : "s") << ", area " << m_table_area << " m^2 (cells hold " << cells
       << " m^2 in (x, y, height above ground)); blocked faces x, y, z:";
    for (int d = 0; d < 3; ++d) {
        os << " " << static_cast<long>(std::llround(static_cast<double>(m_blocked[static_cast<std::size_t>(d)].sum_unique(0, false, geom.periodicity()))));
    }
    if (m_area_below > 0) {
        os << "\nsteer: pv: warning: " << m_area_below << " m^2 of the panels lies below the first cell centroids and blocks no "
           << "face (no segment runs there); thinner first layers or a larger clearance move it above";
    }
    return os.str();
}

std::string PvArray::hash_inputs (const PvOptions& opt)
{
    if (!opt.active()) { return ""; }
    std::string text = std::string(kPvMagic) + " " + std::to_string(kPvVersion) + "\ntype " + opt.type_name + "\nlayout " + opt.layout
                       + "\n";
    if (opt.layout == "file") {
        std::string h;
        if (amrex::ParallelDescriptor::IOProcessor()) { h = sha256_file(opt.file); }
        bcast_string(h);
        if (h.empty()) { amrex::Abort("steer: pv.file = " + opt.file + ": cannot be read"); }
        text += "file " + h + "\n";
    } else {
        // One row has no pitch: there pv.pitch only sets the slab of pv.table_wind_file, which is output.
        const std::pair<const char*, double> numbers[] = {
            {"rows", opt.rows}, {"pitch", opt.rows > 1 ? opt.pitch : 0.0}, {"chord", opt.chord}, {"table_length", opt.table_length},
            {"tables", opt.tables}, {"table_gap", opt.table_gap}, {"azimuth", opt.azimuth}, {"tilt", opt.tilt},
            {"tracker_angle", opt.tracker_angle}, {"clearance", opt.clearance}, {"axis_height", opt.axis_height},
            {"center_x", opt.center[0]}, {"center_y", opt.center[1]}};
        text += "mount " + opt.mount + "\n";
        for (const auto& [key, v] : numbers) { text += std::string(key) + " " + hexfloat_canonical(v) + "\n"; }
    }
    return sha256_hex(text);
}

void PvArray::write_checkpoint (const std::string& dir, const std::string& hash) const
{
    if (m_active && amrex::ParallelDescriptor::IOProcessor()) {
        const std::string name = pv_checkpoint_file(dir);
        std::ofstream os(name);
        if (!os.good()) { amrex::FileOpenFailed(name); }
        os << kPvMagic << " " << kPvVersion << "\nsha256 " << hash << "\n";
    }
    amrex::ParallelDescriptor::Barrier();
}

void PvArray::write_record (const std::string& dir, const std::string& hash)
{
    if (hash.empty()) { amrex::Abort("steer: PvArray::write_record needs the inputs' hash"); }
    if (amrex::ParallelDescriptor::IOProcessor()) {
        const std::string name = pv_checkpoint_file(dir);
        std::ofstream os(name);
        if (!os.good()) { amrex::FileOpenFailed(name); }
        os << kPvMagic << " " << kPvVersion << "\nsha256 " << hash << "\n";
    }
    amrex::ParallelDescriptor::Barrier();
}

void PvArray::check_restart (const std::string& dir, const std::string& hash)
{
    const bool active = !hash.empty();
    // The checkpoint's hash ("" without a PvArray file; "?" when unreadable).
    std::string rec;
    if (amrex::ParallelDescriptor::IOProcessor()) {
        std::ifstream is(pv_checkpoint_file(dir));
        if (is) {
            std::string magic, key;
            int version = 0;
            if (!(is >> magic >> version >> key >> rec && magic == kPvMagic && version == kPvVersion && key == "sha256")) { rec = "?"; }
        }
    }
    bcast_string(rec);
    const std::string where = "steer: io.restart = " + dir + ": ";
    if (rec == "?") { amrex::Abort(where + "its PvArray file cannot be read"); }
    if (active && rec.empty()) {
        amrex::Abort(where + "the checkpoint was written without PV panels or before their record; a restart cannot add them (pv.type = none, or start a new run)");
    }
    if (!active && !rec.empty()) { amrex::Abort(where + "the checkpoint was written with PV panels; give the run's pv.* inputs"); }
    if (active && rec != hash) {
        amrex::Abort(where + "the pv inputs differ from the checkpoint's (SHA-256 " + hash + " here, " + rec
                     + " there); a restart continues the same panels");
    }
}

} // namespace steer
