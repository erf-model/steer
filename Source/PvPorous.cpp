#include "PvPorous.H"

#include "ERF_Constants.H"   // Cp_d
#include "GroundHeatFlux.H"  // shaded_fraction: a column's plan share in a rectangle
#include "ImplicitOperator.H"
#include "PvHeat.H"          // kStefanBoltzmann
#include "Stencil_K.H"

#include <AMReX_MFIter.H>
#include <AMReX_ParReduce.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_iMultiFab.H>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <sstream>

namespace steer {

namespace {

constexpr double kPi = 3.14159265358979323846;

std::string num (double v)
{
    std::ostringstream os;
    os.precision(10);
    os << v;
    return os.str();
}

bool parse_number (const std::string& tok, double& v)
{
    if (tok.empty()) { return false; }
    char* end = nullptr;
    v = std::strtod(tok.c_str(), &end);
    return *end == '\0';
}

//! The array's angle (degrees) and its low edge's height (m).
double porous_angle (const PvOptions& opt) { return opt.mount == "tracker" ? opt.tracker_angle : opt.tilt; }
double porous_clearance (const PvOptions& opt)
{
    return opt.mount == "tracker" ? opt.axis_height - 0.5 * opt.chord * std::abs(std::sin(opt.tracker_angle * kPi / 180))
                                  : opt.clearance;
}

//! (uu, vv, ww) at the c-face (i, j, k): its own component and the four-point means of the other two (Stencil_K.H).
template <int C>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void face_velocity (amrex::Array4<amrex::Real const> const& u, amrex::Array4<amrex::Real const> const& v,
                    amrex::Array4<amrex::Real const> const& w, int i, int j, int k, amrex::Real& uu, amrex::Real& vv,
                    amrex::Real& ww) noexcept
{
    using namespace stencil;
    constexpr int T = face(C);
    uu = (C == 0) ? u(i, j, k) : interp<XF, T>(u, i, j, k);
    vv = (C == 1) ? v(i, j, k) : interp<YF, T>(v, i, j, k);
    ww = (C == 2) ? w(i, j, k) : interp<ZF, T>(w, i, j, k);
}

//! The u (C = 0) or v (C = 1) rows: R += s[C], ap = d[C].
template <int C>
void add_horizontal_sink (const amrex::MultiFab& fa, const amrex::MultiFab& u, const amrex::MultiFab& v, const amrex::MultiFab& w,
                          const amrex::Real* tab, int n, amrex::Real nx, amrex::Real ny, amrex::MultiFab& R, amrex::MultiFab& ap)
{
    for (amrex::MFIter mfi(R, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const auto r = R.array(mfi);
        const auto d = ap.array(mfi);
        const auto a = fa.const_array(mfi);
        const auto ua = u.const_array(mfi), va = v.const_array(mfi), wa = w.const_array(mfi);
        amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const amrex::Real al = a(i, j, k);
            amrex::Real diag = 0;
            if (al > amrex::Real(0)) {
                amrex::Real uu, vv, ww;
                face_velocity<C>(ua, va, wa, i, j, k, uu, vv, ww);
                const PvPorousSink s = pv_porous_sink(tab, n, al, nx, ny, uu, vv, ww);
                r(i, j, k) += s.s[C];
                diag = s.d[C];
            }
            d(i, j, k) = diag;
        });
    }
}

//! The w rows: R += s[2].
void add_vertical_sink (const amrex::MultiFab& fa, const amrex::MultiFab& u, const amrex::MultiFab& v, const amrex::MultiFab& w,
                        const amrex::Real* tab, int n, amrex::Real nx, amrex::Real ny, amrex::MultiFab& R)
{
    for (amrex::MFIter mfi(R, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const auto r = R.array(mfi);
        const auto a = fa.const_array(mfi);
        const auto ua = u.const_array(mfi), va = v.const_array(mfi), wa = w.const_array(mfi);
        amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const amrex::Real al = a(i, j, k);
            if (al > amrex::Real(0)) {
                amrex::Real uu, vv, ww;
                face_velocity<2>(ua, va, wa, i, j, k, uu, vv, ww);
                r(i, j, k) += pv_porous_sink(tab, n, al, nx, ny, uu, vv, ww).s[2];
            }
        });
    }
}

//! lambda at the cells from the velocity of their own faces.
void heat_rates (const amrex::MultiFab& alpha, const amrex::MultiFab& u, const amrex::MultiFab& v, const amrex::MultiFab& w,
                 const amrex::Real* tab, int n, amrex::Real nx, amrex::Real ny, amrex::MultiFab& lambda)
{
    const amrex::Real umin = kPvMinSpeed;
    for (amrex::MFIter mfi(lambda, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const auto l = lambda.array(mfi);
        const auto a = alpha.const_array(mfi);
        const auto ua = u.const_array(mfi), va = v.const_array(mfi), wa = w.const_array(mfi);
        amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const amrex::Real al = a(i, j, k);
            amrex::Real lam = 0;
            if (al > amrex::Real(0)) {
                const amrex::Real uu = amrex::Real(0.5) * (ua(i, j, k) + ua(i + 1, j, k));
                const amrex::Real vv = amrex::Real(0.5) * (va(i, j, k) + va(i, j + 1, k));
                const amrex::Real ww = amrex::Real(0.5) * (wa(i, j, k) + wa(i, j, k + 1));
                lam = pv_porous_heat_rate(tab, n, al, nx, ny, uu, vv, ww, umin);
            }
            l(i, j, k) = lam;
        });
    }
}

//! Each column's panel temperature from its balance, into tp in the slab's cells (0 elsewhere). Boxes span the column.
void column_balance (const amrex::MultiFab& alpha, const amrex::MultiFab& lambda, const amrex::MultiFab& theta,
                     const amrex::MultiFab& detJ, double cell, double absorbed, double emissivity, double rho_cp,
                     amrex::MultiFab& tp)
{
    const double two_eps_sigma = 2 * emissivity * kStefanBoltzmann;
    for (amrex::MFIter mfi(tp, false); mfi.isValid(); ++mfi) {
        const amrex::Box vb = mfi.validbox();
        const int klo = vb.smallEnd(2), khi = vb.bigEnd(2);
        const auto o = tp.array(mfi);
        const auto a = alpha.const_array(mfi);
        const auto l = lambda.const_array(mfi);
        const auto t = theta.const_array(mfi);
        const auto J = detJ.const_array(mfi);
        amrex::ParallelFor(amrex::makeSlab(vb, 2, klo), [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            double lam = 0, s = 0, area = 0, at = 0;
            for (int k = klo; k <= khi; ++k) {
                const double al = static_cast<double>(a(i, j, k));
                if (al > 0) {
                    const double vol = static_cast<double>(J(i, j, k)) * cell;
                    const double th = static_cast<double>(t(i, j, k));
                    const double lv = static_cast<double>(l(i, j, k)) * vol;
                    lam += lv;
                    s += lv * th;
                    area += al * vol;
                    at += al * vol * th;
                }
            }
            const double T = area > 0 ? pv_porous_balance(lam, s, at / area, two_eps_sigma * area, absorbed * area, rho_cp) : 0.0;
            for (int k = klo; k <= khi; ++k) {
                o(i, j, k) = a(i, j, k) > amrex::Real(0) ? static_cast<amrex::Real>(T) : amrex::Real(0);
            }
        });
    }
}

void add_heat (const amrex::MultiFab& lambda, const amrex::MultiFab& tp, const amrex::MultiFab& theta, amrex::MultiFab& Rt)
{
    for (amrex::MFIter mfi(Rt, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const auto r = Rt.array(mfi);
        const auto l = lambda.const_array(mfi);
        const auto p = tp.const_array(mfi);
        const auto t = theta.const_array(mfi);
        amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const amrex::Real lam = l(i, j, k);
            if (lam > amrex::Real(0)) { r(i, j, k) += lam * (t(i, j, k) - p(i, j, k)); }
        });
    }
}

//! The w-faces' area density. The ground's and the top's faces hold a boundary value (their rows are replaced), so
//! they take none, and the first face inside takes the whole of the boundary cell's area: with the face's control
//! volume (the mean of its two cells') its area is a V of the boundary cell plus half of the other cell's.
void w_face_density (const amrex::MultiFab& alpha, const amrex::MultiFab& detJ, int klo, int khi, amrex::MultiFab& fc)
{
    for (amrex::MFIter mfi(fc, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const auto o = fc.array(mfi);
        const auto a = alpha.const_array(mfi);
        const auto J = detJ.const_array(mfi);
        amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            if (k <= klo || k > khi) {
                o(i, j, k) = amrex::Real(0);
                return;
            }
            const amrex::Real wb = (k - 1 == klo) ? amrex::Real(1) : amrex::Real(0.5);
            const amrex::Real wt = (k == khi) ? amrex::Real(1) : amrex::Real(0.5);
            const amrex::Real Jb = J(i, j, k - 1), Jt = J(i, j, k);
            o(i, j, k) = (wb * a(i, j, k - 1) * Jb + wt * a(i, j, k) * Jt) / (amrex::Real(0.5) * (Jb + Jt));
        });
    }
}

//! The sum over the c-faces (each once) of the sink's s[C] times the face's control volume, J the mean of its two
//! cells' (w-faces at the ground and the top hold no area).
template <int C>
double face_force (const amrex::MultiFab& fa, const amrex::MultiFab& u, const amrex::MultiFab& v, const amrex::MultiFab& w,
                   const amrex::MultiFab& detJ, const amrex::Geometry& geom, const amrex::Real* tab, int n, amrex::Real nx,
                   amrex::Real ny, double cell)
{
    const auto owner = amrex::OwnerMask(fa, geom.periodicity());
    const auto& am = fa.const_arrays();
    const auto& um = u.const_arrays();
    const auto& vm = v.const_arrays();
    const auto& wm = w.const_arrays();
    const auto& jm = detJ.const_arrays();
    const auto& om = owner->const_arrays();
    const int di = (C == 0) ? 1 : 0, dj = (C == 1) ? 1 : 0, dk = (C == 2) ? 1 : 0;
    const auto r = amrex::ParReduce(amrex::TypeList<amrex::ReduceOpSum>{}, amrex::TypeList<double>{}, fa, amrex::IntVect(0),
        [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept -> amrex::GpuTuple<double>
        {
            const amrex::Real al = am[b](i, j, k);
            if (!(al > amrex::Real(0)) || om[b](i, j, k) == 0) { return {0.0}; }
            amrex::Real uu, vv, ww;
            face_velocity<C>(um[b], vm[b], wm[b], i, j, k, uu, vv, ww);
            const PvPorousSink s = pv_porous_sink(tab, n, al, nx, ny, uu, vv, ww);
            const double J = 0.5 * (static_cast<double>(jm[b](i - di, j - dj, k - dk)) + static_cast<double>(jm[b](i, j, k)));
            return {static_cast<double>(s.s[C]) * J * cell};
        });
    double total = r;
    amrex::ParallelDescriptor::ReduceRealSum(total);
    return total;
}

void bcast_string (std::string& s)
{
    const int root = amrex::ParallelDescriptor::IOProcessorNumber();
    int n = static_cast<int>(s.size());
    amrex::ParallelDescriptor::Bcast(&n, 1, root);
    s.resize(static_cast<std::size_t>(n));
    if (n > 0) { amrex::ParallelDescriptor::Bcast(s.data(), static_cast<std::size_t>(n), root); }
}

} // namespace

PvPorousTable parse_pv_porous_table (const std::string& text, const std::string& file, std::vector<std::string>& err)
{
    PvPorousTable out;
    std::istringstream is(text);
    std::string line;
    int ln = 0, geometry = 0;
    double last = -1;
    while (std::getline(is, line)) {
        ++ln;
        const auto hash = line.find('#');
        if (hash != std::string::npos) { line.erase(hash); }
        std::replace(line.begin(), line.end(), ',', ' ');
        std::istringstream ls(line);
        std::vector<std::string> tok;
        std::string t;
        while (ls >> t) { tok.push_back(t); }
        if (tok.empty()) { continue; }
        const std::string where = "pv.porous_table = " + file + ", line " + std::to_string(ln) + ": ";
        const bool geo = tok[0] == "geometry";
        std::vector<double> v;
        bool bad = false;
        for (std::size_t m = geo ? 1 : 0; m < tok.size(); ++m) {
            double x = 0;
            if (!parse_number(tok[m], x) || !std::isfinite(x)) { bad = true; break; }
            v.push_back(x);
        }
        if (geo) {
            if (bad || v.size() != 4) { err.emplace_back(where + "needs geometry and 4 numbers: tilt pitch chord clearance"); continue; }
            if (++geometry > 1) { err.emplace_back(where + "a second geometry line"); continue; }
            if (!(v[0] > -90 && v[0] < 90) || !(v[1] > 0) || !(v[2] > 0) || !(v[3] > 0)) {
                err.emplace_back(where + "the tilt must be in (-90, 90) degrees and the pitch, chord and clearance > 0 (m)");
                continue;
            }
            out.tilt = v[0]; out.pitch = v[1]; out.chord = v[2]; out.clearance = v[3];
            continue;
        }
        if (bad || v.size() != static_cast<std::size_t>(kNumPorTableComps)) {
            err.emplace_back(where + "needs 5 numbers: angle K_n K_t K_z C_h");
            continue;
        }
        std::string why;
        if (!(v[kPorAngle] >= 0 && v[kPorAngle] <= 180)) { why = "the angle must be in [0, 180] degrees"; }
        else if (!(v[kPorAngle] > last)) { why = "the angles must ascend"; }
        else if (!(v[kPorKn] >= 0 && v[kPorKn] <= kMaxPvPorousCoeff)) { why = "K_n must be in [0, " + num(kMaxPvPorousCoeff) + "]"; }
        else if (!(v[kPorKt] >= 0 && v[kPorKt] <= kMaxPvPorousCoeff)) { why = "K_t must be in [0, " + num(kMaxPvPorousCoeff) + "]"; }
        else if (!(std::abs(v[kPorKz]) <= kMaxPvPorousCoeff)) { why = "|K_z| must be at most " + num(kMaxPvPorousCoeff); }
        else if (!(v[kPorCh] >= 0 && v[kPorCh] <= kMaxPvPorousCoeff)) { why = "C_h must be in [0, " + num(kMaxPvPorousCoeff) + "]"; }
        if (!why.empty()) { err.emplace_back(where + why); continue; }
        last = v[kPorAngle];
        out.rows.insert(out.rows.end(), v.begin(), v.end());
    }
    if (err.empty() && geometry == 0) { err.emplace_back("pv.porous_table = " + file + ": no geometry line (geometry tilt pitch chord clearance)"); }
    if (err.empty() && out.rows.empty()) { err.emplace_back("pv.porous_table = " + file + ": no angle in the file"); }
    return out;
}

std::vector<std::string> check_pv_porous_table (const PvPorousTable& table, const PvOptions& opt)
{
    std::vector<std::string> err;
    const bool tracker = opt.mount == "tracker";
    const std::pair<std::string, std::pair<double, double>> pairs[] = {
        {std::string("tilt (pv.") + (tracker ? "tracker_angle" : "tilt") + ")", {table.tilt, porous_angle(opt)}},
        {"pitch (pv.pitch)", {table.pitch, opt.pitch}},
        {"chord (pv.chord)", {table.chord, opt.chord}},
        {std::string("clearance (") + (tracker ? "pv.axis_height less half the chord's rise" : "pv.clearance") + ")",
         {table.clearance, porous_clearance(opt)}}};
    if (opt.theta_mode() == PvThetaMode::energy_balance && opt.emissivity == 0) {
        for (int n = 0; n < table.size(); ++n) {
            const double* r = table.rows.data() + static_cast<std::size_t>(n) * kNumPorTableComps;
            if (!(r[kPorCh] > 0)) {
                err.emplace_back("pv.porous_table = " + opt.porous_table + ": C_h is 0 at " + num(r[kPorAngle])
                                 + " deg; with pv.theta_mode = energy_balance and pv.emissivity = 0 the panels there have no way "
                                 "to lose their heat (give C_h > 0 at every angle or pv.emissivity > 0)");
                break;
            }
        }
    }
    for (const auto& [name, v] : pairs) {
        if (std::abs(v.first - v.second) > 1.0e-6 * std::max(std::abs(v.first), std::abs(v.second))) {
            err.emplace_back("pv.porous_table = " + opt.porous_table + " was made for another array: its " + name + " is "
                             + num(v.first) + ", the inputs give " + num(v.second));
        }
    }
    return err;
}

PvPorousTable read_pv_porous_table (const PvOptions& opt)
{
    std::string text;
    int ok = 1;
    if (amrex::ParallelDescriptor::IOProcessor()) {
        std::ifstream is(opt.porous_table);
        if (is) {
            std::ostringstream os;
            os << is.rdbuf();
            text = os.str();
        } else {
            ok = 0;
        }
    }
    amrex::ParallelDescriptor::Bcast(&ok, 1, amrex::ParallelDescriptor::IOProcessorNumber());
    if (ok == 0) { amrex::Abort("steer: pv.porous_table = " + opt.porous_table + ": cannot be read"); }
    bcast_string(text);
    std::vector<std::string> err;
    PvPorousTable table = parse_pv_porous_table(text, opt.porous_table, err);
    if (err.empty()) { err = check_pv_porous_table(table, opt); }
    if (!err.empty()) {
        std::string all = "steer: input errors:";
        for (const auto& e : err) { all += "\n  " + e; }
        amrex::Abort(all);
    }
    return table;
}

PvPorousLayer make_pv_porous_layer (const PvOptions& opt)
{
    PvPorousLayer s;
    s.tables = pv_tables_from_rows(opt);
    const double angle = porous_angle(opt);
    const double rise = opt.chord * std::abs(std::sin(angle * kPi / 180));
    const int nt = static_cast<int>(opt.tables);
    const double step = opt.table_length + (nt > 1 ? opt.table_gap : 0.0);
    const double depth = opt.rows * opt.pitch, width = nt * step;
    s.lo = porous_clearance(opt);
    s.hi = s.lo + std::max(rise, kPvPorousMinThickness * opt.chord);
    s.panel_area = opt.rows * nt * opt.chord * opt.table_length;
    s.alpha0 = s.panel_area / (depth * width * (s.hi - s.lo));
    // A wind onto the front blows against the facing direction; a negative angle faces the other way.
    const double phi = opt.azimuth * kPi / 180;
    const double sign = angle < 0 ? 1.0 : -1.0;
    s.front[0] = sign * std::sin(phi);
    s.front[1] = sign * std::cos(phi);
    s.plan.x = opt.center[0];
    s.plan.y = opt.center[1];
    s.plan.azimuth = opt.azimuth;
    s.plan.tilt = 0;
    s.plan.length = width;
    s.plan.chord = depth;
    s.plan.clearance = s.lo;
    return s;
}

void PvPorous::build (const PvOptions& opt, const PvPorousTable& table, const amrex::Geometry& geom, const amrex::MultiFab& z_nd,
                      const amrex::MultiFab& detJ, const amrex::BoxArray& cell_ba, const amrex::DistributionMapping& dm)
{
    if (opt.type != PvType::porous) { amrex::Abort("steer: PvPorous::build needs pv.type = porous"); }
    if (table.size() < 1) { amrex::Abort("steer: PvPorous::build: the table has no angle"); }
    if (detJ.nGrow() < 1) { amrex::Abort("steer: PvPorous::build: detJ needs a ghost layer"); }
    const int klo = geom.Domain().smallEnd(2), khi = geom.Domain().bigEnd(2);
    for (int b = 0; b < static_cast<int>(cell_ba.size()); ++b) {
        if (cell_ba[b].smallEnd(2) != klo || cell_ba[b].bigEnd(2) != khi) {
            amrex::Abort("steer: pv.type = porous: every box must span the whole z column");
        }
    }
    m_detJ = &detJ;
    m_geom = geom;
    m_layer = make_pv_porous_layer(opt);
    m_mode = opt.theta_mode();
    m_absorbed = (opt.absorptance - opt.efficiency) * opt.poa_irradiance;
    m_emissivity = opt.emissivity;
    m_rho_cp = opt.air_density * static_cast<double>(Cp_d);
    m_theta_fixed = opt.theta_panel;
    m_nrows = table.size();
    m_angle_lo = table.rows[kPorAngle];
    m_angle_hi = table.rows[static_cast<std::size_t>((m_nrows - 1) * kNumPorTableComps + kPorAngle)];
    amrex::Gpu::HostVector<amrex::Real> host(table.rows.size());
    for (std::size_t m = 0; m < table.rows.size(); ++m) { host[m] = static_cast<amrex::Real>(table.rows[m]); }
    m_tab.resize(host.size());
    amrex::Gpu::copy(amrex::Gpu::hostToDevice, host.begin(), host.end(), m_tab.begin());

    // Each column's share in the slab's plan: the share a flat table of that plan shades with the sun overhead.
    amrex::MultiFab share;
    shaded_fraction({make_pv_panel(m_layer.plan)}, 0.0, 0.0, geom, cell_ba, dm, share);

    m_alpha.define(cell_ba, dm, 1, 1);
    m_alpha.setVal(0.0);
    const double lo = m_layer.lo, hi = m_layer.hi, alpha0 = m_layer.alpha0;
    for (amrex::MFIter mfi(m_alpha, false); mfi.isValid(); ++mfi) {
        const auto o = m_alpha.array(mfi);
        const auto f = share.const_array(mfi);
        const auto z = z_nd.const_array(mfi);
        const int kf = share[mfi].box().smallEnd(2);
        amrex::ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const double fxy = static_cast<double>(f(i, j, kf));
            double a = 0;
            if (fxy > 0) {
                // The cell's bottom and top above the ground: the means of their four nodes.
                double zb = 0, zt = 0;
                for (int c = 0; c < 4; ++c) {
                    const int ii = i + (c & 1), jj = j + ((c >> 1) & 1);
                    const double g = static_cast<double>(z(ii, jj, klo));
                    zb += static_cast<double>(z(ii, jj, k)) - g;
                    zt += static_cast<double>(z(ii, jj, k + 1)) - g;
                }
                a = alpha0 * fxy * pv_porous_overlap(0.25 * zb, 0.25 * zt, lo, hi);
            }
            o(i, j, k) = static_cast<amrex::Real>(a);
        });
    }
    m_alpha.FillBoundary(geom.periodicity());

    for (int c = 0; c < 3; ++c) {
        amrex::IntVect t(0);
        t[c] = 1;
        auto& fc = m_face[static_cast<std::size_t>(c)];
        fc.define(amrex::convert(cell_ba, t), dm, 1, 0);
        if (c == 2) {
            w_face_density(m_alpha, detJ, klo, khi, fc);
            continue;
        }
        const int di = (c == 0) ? 1 : 0, dj = (c == 1) ? 1 : 0;
        for (amrex::MFIter mfi(fc, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            const auto o = fc.array(mfi);
            const auto a = m_alpha.const_array(mfi);
            amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                o(i, j, k) = amrex::Real(0.5) * (a(i - di, j - dj, k) + a(i, j, k));
            });
        }
    }
    for (int c = 0; c < 2; ++c) {
        auto& ap = m_ap[static_cast<std::size_t>(c)];
        ap.define(m_face[static_cast<std::size_t>(c)].boxArray(), dm, 1, 0);
        ap.setVal(0.0);
    }
    m_lambda.define(cell_ba, dm, 1, 0);
    m_lambda.setVal(0.0);
    m_tp.define(cell_ba, dm, 1, 0);
    m_tp.setVal(0.0);

    // The panels' area in the cells against the tables'.
    const auto dx = geom.CellSizeArray();
    const double cell = static_cast<double>(dx[0]) * static_cast<double>(dx[1]) * static_cast<double>(dx[2]);
    {
        const auto& am = m_alpha.const_arrays();
        const auto& jm = detJ.const_arrays();
        const auto r = amrex::ParReduce(amrex::TypeList<amrex::ReduceOpSum, amrex::ReduceOpSum>{}, amrex::TypeList<double, amrex::Long>{},
            m_alpha, amrex::IntVect(0),
            [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept -> amrex::GpuTuple<double, amrex::Long>
            {
                const double a = static_cast<double>(am[b](i, j, k));
                return {a * static_cast<double>(jm[b](i, j, k)) * cell, a > 0 ? amrex::Long(1) : amrex::Long(0)};
            });
        m_area_cells = amrex::get<0>(r);
        m_cells = amrex::get<1>(r);
        amrex::ParallelDescriptor::ReduceRealSum(m_area_cells);
        amrex::ParallelDescriptor::ReduceLongSum(m_cells);
    }
    const double tol = (sizeof(amrex::Real) == 4) ? 1.0e-4 : 1.0e-8;
    if (!(std::abs(m_area_cells - m_layer.panel_area) <= tol * m_layer.panel_area)) {
        amrex::Abort("steer: pv.type = porous: the cells hold " + num(m_area_cells) + " m^2 of panels, the tables have "
                     + num(m_layer.panel_area) + " m^2: the array's footprint (pv.center, pv.rows, pv.pitch, pv.tables, "
                     "pv.table_length) must lie inside the domain and its top edge below the mesh's top");
    }
    // The faces of a side that is not periodic hold a boundary value: a slab in the cells beside it would lose the
    // share of its drag those faces carry. A cell the slab only touches holds round-off, which is not counted.
    amrex::Long edge = 0;
    {
        const auto& am = m_alpha.const_arrays();
        const amrex::Box dom = geom.Domain();
        const bool px = geom.isPeriodic(0), py = geom.isPeriodic(1);
        const auto tiny = static_cast<amrex::Real>(1.0e-6 * m_layer.alpha0);
        const auto r = amrex::ParReduce(amrex::TypeList<amrex::ReduceOpSum>{}, amrex::TypeList<amrex::Long>{}, m_alpha, amrex::IntVect(0),
            [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept -> amrex::GpuTuple<amrex::Long>
            {
                const bool side = (!px && (i == dom.smallEnd(0) || i == dom.bigEnd(0)))
                                  || (!py && (j == dom.smallEnd(1) || j == dom.bigEnd(1)));
                return {(side && am[b](i, j, k) > tiny) ? amrex::Long(1) : amrex::Long(0)};
            });
        edge = r;
        amrex::ParallelDescriptor::ReduceLongSum(edge);
    }
    if (edge > 0) {
        amrex::Abort("steer: pv.type = porous: " + std::to_string(edge) + " cells of the slab lie beside a side of the domain that "
                     "is not periodic: keep the array's footprint (pv.center, pv.rows, pv.pitch, pv.tables, pv.table_length) at "
                     "least one cell from such a side");
    }
}

void PvPorous::add_sink (const amrex::MultiFab& u, const amrex::MultiFab& v, const amrex::MultiFab& w, amrex::MultiFab& Ru,
                         amrex::MultiFab& Rv, amrex::MultiFab& Rw)
{
    const amrex::MultiFab* vel[3] = {&u, &v, &w};
    const amrex::MultiFab* res[3] = {&Ru, &Rv, &Rw};
    for (int c = 0; c < 3; ++c) {
        const auto& fc = m_face[static_cast<std::size_t>(c)];
        if (vel[c]->boxArray() != fc.boxArray() || vel[c]->DistributionMap() != fc.DistributionMap() || vel[c]->nGrow() < 1
            || res[c]->boxArray() != fc.boxArray() || res[c]->DistributionMap() != fc.DistributionMap()) {
            amrex::Abort("steer: PvPorous::add_sink: the velocity (with a ghost cell) and the residual must be on the array's layout");
        }
    }
    const amrex::Real* tab = m_tab.data();
    const int n = m_nrows;
    const auto nx = static_cast<amrex::Real>(m_layer.front[0]), ny = static_cast<amrex::Real>(m_layer.front[1]);
    add_horizontal_sink<0>(m_face[0], u, v, w, tab, n, nx, ny, Ru, m_ap[0]);
    add_horizontal_sink<1>(m_face[1], u, v, w, tab, n, nx, ny, Rv, m_ap[1]);
    add_vertical_sink(m_face[2], u, v, w, tab, n, nx, ny, Rw);
}

void PvPorous::add_to_implicit (int c, amrex::MultiFab& A) const
{
    if (c < 0 || c > 2) { amrex::Abort("steer: PvPorous::add_to_implicit: c must be 0, 1 or 2"); }
    if (c == 2) { return; }
    const auto& ap = m_ap[static_cast<std::size_t>(c)];
    if (A.boxArray() != ap.boxArray() || A.DistributionMap() != ap.DistributionMap()) {
        amrex::Abort("steer: PvPorous::add_to_implicit: the rows are not on the array's face layout");
    }
    amrex::MultiFab::Add(A, ap, 0, coef_P, 1, 0);
}

void PvPorous::add_exchange (const amrex::MultiFab& u, const amrex::MultiFab& v, const amrex::MultiFab& w,
                             const amrex::MultiFab& theta, amrex::MultiFab& Rt)
{
    if (!heat()) { amrex::Abort("steer: PvPorous::add_exchange with pv.theta_mode = none"); }
    if (theta.boxArray() != m_alpha.boxArray() || theta.DistributionMap() != m_alpha.DistributionMap()
        || Rt.boxArray() != m_alpha.boxArray() || Rt.DistributionMap() != m_alpha.DistributionMap()) {
        amrex::Abort("steer: PvPorous::add_exchange: theta and its residual must be on the array's layout");
    }
    if (amrex::convert(u.boxArray(), amrex::IntVect(0)) != m_alpha.boxArray() || u.DistributionMap() != m_alpha.DistributionMap()
        || amrex::convert(v.boxArray(), amrex::IntVect(0)) != m_alpha.boxArray()
        || amrex::convert(w.boxArray(), amrex::IntVect(0)) != m_alpha.boxArray()) {
        amrex::Abort("steer: PvPorous::add_exchange: the velocity must be on the array's layout");
    }
    const auto nx = static_cast<amrex::Real>(m_layer.front[0]), ny = static_cast<amrex::Real>(m_layer.front[1]);
    heat_rates(m_alpha, u, v, w, m_tab.data(), m_nrows, nx, ny, m_lambda);
    if (m_mode == PvThetaMode::energy_balance) {
        const auto dx = m_geom.CellSizeArray();
        const double cell = static_cast<double>(dx[0]) * static_cast<double>(dx[1]) * static_cast<double>(dx[2]);
        column_balance(m_alpha, m_lambda, theta, *m_detJ, cell, m_absorbed, m_emissivity, m_rho_cp, m_tp);
        if (m_tp.contains_nan(0, 1, 0)) {
            amrex::Abort("steer: pv.theta_mode = energy_balance: a column's panel balance has no root (theta there is not finite, "
                         "or the iteration did not converge)");
        }
    } else {
        // fixed: theta_p in the slab's cells.
        const auto tf = static_cast<amrex::Real>(m_theta_fixed);
        for (amrex::MFIter mfi(m_tp, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            const auto o = m_tp.array(mfi);
            const auto a = m_alpha.const_array(mfi);
            amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                o(i, j, k) = a(i, j, k) > amrex::Real(0) ? tf : amrex::Real(0);
            });
        }
    }
    add_heat(m_lambda, m_tp, theta, Rt);
}

void PvPorous::add_theta_to_implicit (amrex::MultiFab& A) const
{
    if (A.boxArray() != m_lambda.boxArray() || A.DistributionMap() != m_lambda.DistributionMap()) {
        amrex::Abort("steer: PvPorous::add_theta_to_implicit: the rows are not on the array's layout");
    }
    amrex::MultiFab::Add(A, m_lambda, 0, coef_P, 1, 0);
}

PvPorousTotals PvPorous::totals (const amrex::MultiFab& u, const amrex::MultiFab& v, const amrex::MultiFab& w,
                                 const amrex::MultiFab& theta)
{
    PvPorousTotals out;
    const amrex::Real* tab = m_tab.data();
    const int n = m_nrows;
    const auto nx = static_cast<amrex::Real>(m_layer.front[0]), ny = static_cast<amrex::Real>(m_layer.front[1]);
    const auto dx = m_geom.CellSizeArray();
    const double cell = static_cast<double>(dx[0]) * static_cast<double>(dx[1]) * static_cast<double>(dx[2]);
    // The residual gains s: the air loses it, and the array takes it.
    out.force[0] = face_force<0>(m_face[0], u, v, w, *m_detJ, m_geom, tab, n, nx, ny, cell);
    out.force[1] = face_force<1>(m_face[1], u, v, w, *m_detJ, m_geom, tab, n, nx, ny, cell);
    out.force[2] = face_force<2>(m_face[2], u, v, w, *m_detJ, m_geom, tab, n, nx, ny, cell);
    {
        // The u-faces whose wind angle the table does not span.
        const auto owner = amrex::OwnerMask(m_face[0], m_geom.periodicity());
        const auto& am = m_face[0].const_arrays();
        const auto& um = u.const_arrays();
        const auto& vm = v.const_arrays();
        const auto& wm = w.const_arrays();
        const auto& om = owner->const_arrays();
        // A wind at the table's first or last angle is inside it, whatever the round-off of its angle.
        const auto ang_lo = static_cast<amrex::Real>(m_angle_lo - kPvPorousAngleSlack), ang_hi = static_cast<amrex::Real>(m_angle_hi + kPvPorousAngleSlack);
        const auto r = amrex::ParReduce(amrex::TypeList<amrex::ReduceOpSum, amrex::ReduceOpSum>{}, amrex::TypeList<amrex::Long, amrex::Long>{},
            m_face[0], amrex::IntVect(0),
            [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept -> amrex::GpuTuple<amrex::Long, amrex::Long>
            {
                if (!(am[b](i, j, k) > amrex::Real(0)) || om[b](i, j, k) == 0) { return {amrex::Long(0), amrex::Long(0)}; }
                amrex::Real uu, vv, ww;
                face_velocity<0>(um[b], vm[b], wm[b], i, j, k, uu, vv, ww);
                const amrex::Real phi = pv_porous_angle(nx, ny, uu, vv);
                return {amrex::Long(1), (phi < ang_lo || phi > ang_hi) ? amrex::Long(1) : amrex::Long(0)};
            });
        out.faces = amrex::get<0>(r);
        out.outside = amrex::get<1>(r);
        amrex::ParallelDescriptor::ReduceLongSum(out.faces);
        amrex::ParallelDescriptor::ReduceLongSum(out.outside);
    }
    if (heat()) {
        amrex::MultiFab scratch(m_alpha.boxArray(), m_alpha.DistributionMap(), 1, 0);
        scratch.setVal(0.0);
        add_exchange(u, v, w, theta, scratch);   // refreshes lambda and theta_p; scratch = lambda (theta - theta_p)
        const auto& sm = scratch.const_arrays();
        const auto& am = m_alpha.const_arrays();
        const auto& pm = m_tp.const_arrays();
        const auto& jm = m_detJ->const_arrays();
        const auto r = amrex::ParReduce(amrex::TypeList<amrex::ReduceOpSum, amrex::ReduceOpMin, amrex::ReduceOpMax>{},
            amrex::TypeList<double, double, double>{}, scratch, amrex::IntVect(0),
            [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept -> amrex::GpuTuple<double, double, double>
            {
                if (!(am[b](i, j, k) > amrex::Real(0))) { return {0.0, 1.0e300, -1.0e300}; }
                const double tp = static_cast<double>(pm[b](i, j, k));
                return {-static_cast<double>(sm[b](i, j, k)) * static_cast<double>(jm[b](i, j, k)) * cell, tp, tp};
            });
        out.heat = m_rho_cp * amrex::get<0>(r);
        out.theta_min = amrex::get<1>(r);
        out.theta_max = amrex::get<2>(r);
        amrex::ParallelDescriptor::ReduceRealSum(out.heat);
        amrex::ParallelDescriptor::ReduceRealMin(out.theta_min);
        amrex::ParallelDescriptor::ReduceRealMax(out.theta_max);
    }
    return out;
}

std::string pv_porous_report (const PvPorousTotals& t, bool heat, double angle_lo, double angle_hi)
{
    std::ostringstream os;
    os.precision(9);
    os << "steer: pv: force on the porous array (per unit density) " << t.force[0] << " " << t.force[1] << " " << t.force[2]
       << " m^4/s^2\n";
    if (heat) {
        os << "steer: pv: the porous array gives " << t.heat << " W to the air (negative: it cools it); panel temperatures "
           << t.theta_min << " to " << t.theta_max << " K\n";
        if (t.theta_max > kPvHotPanel) {
            os << "steer: pv: warning: a panel temperature is above " << kPvHotPanel << " K: with little wind in the slab the "
               << "exchange carries little heat (no free convection); check pv.emissivity and the wind in the array\n";
        }
    }
    if (t.outside > 0) {
        os << "steer: pv: warning: " << t.outside << " of the slab's " << t.faces << " u-faces have a wind angle outside the "
           << "table's " << angle_lo << " to " << angle_hi << " deg (pv.porous_table): they take the nearest angle's coefficients\n";
    }
    return os.str();
}

void PvPorous::plot_fields (amrex::MultiFab& out, std::vector<std::string>& names) const
{
    out.define(m_alpha.boxArray(), m_alpha.DistributionMap(), 2, 0);
    amrex::MultiFab::Copy(out, m_alpha, 0, 0, 1, 0);
    amrex::MultiFab::Copy(out, m_tp, 0, 1, 1, 0);
    names = {"pv_porous_area", "pv_porous_theta"};
}

std::string PvPorous::summary () const
{
    std::ostringstream os;
    os.precision(9);
    os << "a slab from " << m_layer.lo << " to " << m_layer.hi << " m above the ground, " << m_layer.plan.chord << " m across the rows by "
       << m_layer.plan.length << " m along them; panel area " << m_area_cells << " m^2 in " << m_cells << " cells (tables "
       << m_layer.panel_area << " m^2), " << m_layer.alpha0 << " m^2 per m^3 of slab; " << m_nrows << " wind angle"
       << (m_nrows == 1 ? "" : "s") << " in the table, " << m_angle_lo << " to " << m_angle_hi << " deg";
    return os.str();
}

} // namespace steer
