#include "Vapour.H"

#include "BuildingTheta.H"
#include "Diffusion.H"
#include "GroundHeatFlux.H"
#include "HybridConvection.H"
#include "ImplicitOperator.H"
#include "MassFlux.H"
#include "Predictor.H"
#include "PseudoTime.H"
#include "Stencil_K.H"
#include "SurfaceRoughness.H"
#include "Vapour_K.H"

#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParallelReduce.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Reduce.H>
#include <AMReX_VisMF.H>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <sstream>
#include <utility>

namespace steer {

namespace {

const char* const kVapourKeys[] = {"type", "inflow_qv", "pressure", "ground_flux", "ground_flux_file", "shaded_ground_flux",
                                   "max_iterations", "tolerance", "budget_file"};

constexpr const char* kVapourMagic = "steer_vapour";
constexpr int kVapourVersion = 1;
//! The iterations from the inflow value whose largest rms(R_q) is the reference (as steady.residual_ref_iterations).

std::string vapour_record_file (const std::string& dir) { return dir + "/Vapour"; }
std::string vapour_field_file (const std::string& dir) { return dir + "/Level_0/vapour_qv"; }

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

//! sqrt(sum R^2 / N) over the valid cells (every rank).
double rms (const amrex::MultiFab& R)
{
    const double n = static_cast<double>(R.boxArray().numPts());
    return static_cast<double>(R.norm2(0)) / std::sqrt(n);
}

//! "min a, max b, mean c kg/kg m/s" over the valid columns (every rank).
std::string vapour_flux_summary (const amrex::MultiFab& E)
{
    const double n = static_cast<double>(E.boxArray().numPts());
    char b[128];
    std::snprintf(b, sizeof(b), "min %.4g, max %.4g, mean %.4g kg/kg m/s", static_cast<double>(E.min(0)),
                  static_cast<double>(E.max(0)), static_cast<double>(E.sum(0)) / n);
    return b;
}

} // namespace

bool VapourOptions::has (const std::string& key) const
{
    return std::find(given.begin(), given.end(), key) != given.end();
}

VapourOptions read_vapour_options ()
{
    VapourOptions opt;
    amrex::ParmParse pp("vapour");
    for (const char* key : kVapourKeys) {
        if (!pp.contains(key)) { continue; }
        opt.given.emplace_back(key);
        if (pp.countname(key) > 1) {
            opt.parse_errors.emplace_back(std::string("vapour.") + key + " is given more than once");
        } else if (pp.countval(key) != 1) {
            opt.parse_errors.emplace_back(std::string("vapour.") + key + " takes exactly one value");
        }
    }
    pp.query("type", opt.type_name);
    pp.query("ground_flux_file", opt.ground_flux_file);
    pp.query("budget_file", opt.budget_file);
    const std::pair<const char*, double*> numbers[] = {
        {"inflow_qv", &opt.inflow_qv}, {"pressure", &opt.pressure}, {"ground_flux", &opt.ground_flux},
        {"shaded_ground_flux", &opt.shaded_ground_flux}, {"max_iterations", &opt.max_iterations},
        {"tolerance", &opt.tolerance}};
    for (const auto& [key, dst] : numbers) {
        std::string s;
        if (pp.countval(key) == 1 && pp.query(key, s) && !parse_number(s, *dst)) {
            opt.parse_errors.emplace_back(std::string("vapour.") + key + " = " + s + " is not a number");
        }
    }
    return opt;
}

std::vector<std::string> check_vapour_options (const VapourOptions& opt, const VapourSetting& s)
{
    std::vector<std::string> err = opt.parse_errors;
    if (opt.type_name != "none" && opt.type_name != "passive") {
        err.emplace_back("vapour.type must be none or passive (got " + opt.type_name + ")");
        return err;
    }
    if (!opt.on()) {
        for (const auto& key : opt.given) {
            if (key != "type") { err.emplace_back("vapour." + key + " has no effect with vapour.type = none"); }
        }
        if (s.transpiration) {
            err.emplace_back("canopy.transpiration = resistance needs vapour.type = passive (the leaves' vapour has no field to go to)");
        }
        return err;
    }
    if (!s.solve) { err.emplace_back("vapour.type = passive has no effect without steady.stage (q_v is solved on a solved flow)"); }
    if (s.unsteady) {
        err.emplace_back("vapour.type = passive is not supported with steady.stage = unsteady yet (q_v is solved on a steady flow)");
    }
    if (s.nests) { err.emplace_back("vapour.type = passive is not supported with nests yet"); }
    if (s.buildings) { err.emplace_back("vapour.type = passive is not supported with buildings.type yet"); }
    if (s.immersed) {
        err.emplace_back("vapour.type = passive is not supported with terrain.representation = immersed_forcing or hybrid yet");
    }
    auto in_range = [] (double v, double lo, double hi) { return std::isfinite(v) && v >= lo && v <= hi; };
    if (!in_range(opt.inflow_qv, 0, kMaxInflowQv)) {
        err.emplace_back("vapour.inflow_qv must be in [0, " + num(kMaxInflowQv) + "] kg/kg (got " + num(opt.inflow_qv) + ")");
    }
    if (!in_range(opt.pressure, kMinVapourPressure, kMaxVapourPressure)) {
        err.emplace_back("vapour.pressure must be in [" + num(kMinVapourPressure) + ", " + num(kMaxVapourPressure) + "] Pa (got "
                         + num(opt.pressure) + ")");
    }
    if (!in_range(opt.ground_flux, -kMaxGroundVapourFlux, kMaxGroundVapourFlux)) {
        err.emplace_back("vapour.ground_flux must be finite with |E| <= " + num(kMaxGroundVapourFlux) + " kg/kg m/s (got "
                         + num(opt.ground_flux) + ")");
    }
    if (!in_range(opt.max_iterations, 1, 1.0e6) || opt.max_iterations != std::floor(opt.max_iterations)) {
        err.emplace_back("vapour.max_iterations must be an integer from 1 to 1000000 (got " + num(opt.max_iterations) + ")");
    }
    if (!(std::isfinite(opt.tolerance) && opt.tolerance >= 1.0e-12 && opt.tolerance < 1)) {
        err.emplace_back("vapour.tolerance must be in [1e-12, 1) (got " + num(opt.tolerance) + ")");
    }
    if (opt.shadow()) {
        if (!in_range(opt.shaded_ground_flux, -kMaxGroundVapourFlux, kMaxGroundVapourFlux)) {
            err.emplace_back("vapour.shaded_ground_flux must be finite with |E| <= " + num(kMaxGroundVapourFlux)
                             + " kg/kg m/s (got " + num(opt.shaded_ground_flux) + ")");
        }
        if (!s.panels || !s.sun) {
            err.emplace_back("vapour.shaded_ground_flux needs pv.type = panels or porous with pv.sun_zenith and pv.sun_azimuth (the "
                             "tables' shadow; the sunlit ground's flux is vapour.ground_flux)");
        }
        if (!opt.ground_flux_file.empty()) {
            err.emplace_back("vapour.shaded_ground_flux and vapour.ground_flux_file cannot both be given (one ground flux: "
                             "the shadow or a map)");
        }
    }
    if (opt.has("ground_flux_file") && opt.ground_flux_file.empty()) {
        err.emplace_back("vapour.ground_flux_file is empty");
    }
    if (opt.has("budget_file") && opt.budget_file.empty()) { err.emplace_back("vapour.budget_file must name a file"); }
    if (s.solve && !s.open_face && (opt.ground_flux != 0 || opt.has("ground_flux_file") || opt.shadow())) {
        err.emplace_back("vapour.ground_flux, vapour.ground_flux_file and vapour.shaded_ground_flux need an inflow or an outflow "
                         "face (bc.xlo, bc.xhi, bc.ylo or bc.yhi): with no open face the ground's vapour has no way out and q_v "
                         "has no steady state");
    }
    if (opt.has("ground_flux_file") && opt.has("ground_flux")) {
        err.emplace_back("vapour.ground_flux has no effect with vapour.ground_flux_file (the map gives every column's flux)");
    }
    return err;
}

void Vapour::build (const VapourOptions& opt, const amrex::Geometry& geom, const Mesh& mesh, const amrex::BoxArray& ba,
                    const amrex::DistributionMapping& dm)
{
    if (!opt.on()) { amrex::Abort("steer: Vapour::build needs vapour.type = passive"); }
    m_active = true;
    m_opt = opt;
    m_geom = geom;
    m_mesh = &mesh;
    m_qv.define(ba, dm, 1, ngrow_state);
    m_qv.setVal(static_cast<amrex::Real>(opt.inflow_qv));
    m_flux.define(ground_slab(ba), dm, 1, amrex::IntVect(1, 1, 0));
    m_flux.setVal(static_cast<amrex::Real>(opt.ground_flux));
    m_lad = nullptr;
    m_reference = 0;
    // theta to temperature at the one pressure of the run (ERF's Exner function, p_0 = 1e5 Pa).
    m_exner = static_cast<amrex::Real>(vapour_exner(opt.pressure));
}

void Vapour::set_ground_flux (const amrex::MultiFab& map)
{
    if (!m_active) { amrex::Abort("steer: Vapour::set_ground_flux: not built"); }
    if (map.boxArray() != m_flux.boxArray() || map.DistributionMap() != m_flux.DistributionMap() || map.nComp() != 1
        || map.nGrowVect() != m_flux.nGrowVect()) {
        amrex::Abort("steer: Vapour::set_ground_flux: the map is not on the ground slab of the cells with one ghost column");
    }
    amrex::MultiFab::Copy(m_flux, map, 0, 0, 1, m_flux.nGrowVect());
}

void Vapour::set_transpiration (const amrex::MultiFab& lad, amrex::Real leaf_theta, amrex::Real stomatal_conductance)
{
    if (!m_active) { amrex::Abort("steer: Vapour::set_transpiration: not built"); }
    if (lad.boxArray() != m_qv.boxArray() || lad.DistributionMap() != m_qv.DistributionMap()) {
        amrex::Abort("steer: Vapour::set_transpiration: the leaf area density is not on q_v's cells");
    }
    if (!(leaf_theta > 0) || !(stomatal_conductance > 0)) {
        amrex::Abort("steer: Vapour::set_transpiration: the leaf temperature and the stomatal conductance must be > 0");
    }
    m_lad = &lad;
    m_leaf_theta = leaf_theta;
    m_gs = stomatal_conductance;
}

void Vapour::check_flow (const char* op, const VapourFlow& f) const
{
    const std::string pre = std::string("steer: Vapour::") + op + ": ";
    if (!m_active) { amrex::Abort(pre + "not built"); }
    if (f.q == nullptr || f.gamma == nullptr || f.bc == nullptr) { amrex::Abort(pre + "the flow needs q, gamma and bc"); }
    if (f.q->theta.boxArray() != m_qv.boxArray() || f.q->theta.DistributionMap() != m_qv.DistributionMap()) {
        amrex::Abort(pre + "the flow is not on q_v's layout");
    }
    check_operator_field(op, "gamma", *f.gamma, Loc::cell, *m_mesh, 1);
    if (f.sweeps < 1) { amrex::Abort(pre + "sweeps must be >= 1"); }
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        if (m_geom.isPeriodic(d)) { continue; }
        for (const auto side : {amrex::Orientation::low, amrex::Orientation::high}) {
            if (f.bc->inputs().face[amrex::Orientation(d, side)] == FaceType::nest) {
                amrex::Abort(pre + "a nest face is not supported");
            }
        }
    }
}

void Vapour::fill_ghosts (const BoundaryConditions& bc)
{
    m_qv.FillBoundary(m_geom.periodicity());
    const amrex::Box& dom = m_geom.Domain();
    const amrex::Real qin = static_cast<amrex::Real>(m_opt.inflow_qv);
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        if (m_geom.isPeriodic(d)) { continue; }
        const int ex = (d == 0) ? 1 : 0, ey = (d == 1) ? 1 : 0, ez = (d == 2) ? 1 : 0;
        for (const bool lo : {true, false}) {
            const FaceType ft = bc.inputs().face[amrex::Orientation(d, lo ? amrex::Orientation::low : amrex::Orientation::high)];
            const int edge = lo ? dom.smallEnd(d) : dom.bigEnd(d);
            // The ghost cells of this face in every box: the whole ghost box across the other directions, so the
            // later directions fill the corners from values this one has set.
            const int mirror = lo ? 2 * edge - 1 : 2 * edge + 1;
            for (amrex::MFIter mfi(m_qv, false); mfi.isValid(); ++mfi) {
                amrex::Box gb = mfi.fabbox();
                if (lo) {
                    if (gb.smallEnd(d) >= edge) { continue; }
                    gb.setBig(d, edge - 1);
                } else {
                    if (gb.bigEnd(d) <= edge) { continue; }
                    gb.setSmall(d, edge + 1);
                }
                const auto a = m_qv.array(mfi);
                if (ft == FaceType::inflow) {
                    // The inflow's value in both layers, as theta's profile.
                    amrex::ParallelFor(gb, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept { a(i, j, k) = qin; });
                } else {
                    // Zero gradient: the mirror cell about the face.
                    amrex::ParallelFor(gb, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                    {
                        const int n = ex * i + ey * j + ez * k;
                        const int m = mirror - n;
                        a(i, j, k) = a(i + ex * (m - i), j + ey * (m - j), k + ez * (m - k));
                    });
                }
            }
        }
    }
}

void Vapour::transport (const VapourFlow& f)
{
    const State& q = *f.q;
    transport_fluxes(q.u, q.v, q.w, q.z_phys_nd, *m_mesh, m_geom, m_F);
    f.bc->outflow_transport(m_F, q.z_phys_nd);
}

namespace {

// The leaves' rate a / (1.075 r_b + r_s) of each cell (1/s), from the cell's wind and temperature theta * exner.
void transpiration_rates (const amrex::MultiFab& lad_mf, const State& q, amrex::Real p, amrex::Real exner, amrex::Real gs,
                          amrex::MultiFab& rate)
{
    const amrex::Real half = amrex::Real(0.5);
    for (amrex::MFIter mfi(rate, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const auto r = rate.array(mfi);
        const auto a = lad_mf.const_array(mfi);
        const auto u = q.u.const_array(mfi);
        const auto v = q.v.const_array(mfi);
        const auto w = q.w.const_array(mfi);
        const auto th = q.theta.const_array(mfi);
        amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const amrex::Real uc = half * (u(i, j, k) + u(i + 1, j, k));
            const amrex::Real vc = half * (v(i, j, k) + v(i, j + 1, k));
            const amrex::Real wc = half * (w(i, j, k) + w(i, j, k + 1));
            const amrex::Real wind = std::sqrt(uc * uc + vc * vc + wc * wc);
            const amrex::Real lad = a(i, j, k);
            r(i, j, k) = lad > 0 ? transpiration_rate(lad, wind, p, th(i, j, k) * exner, gs) : amrex::Real(0);
        });
    }
}

} // namespace

void Vapour::transpiration_rate_field (const VapourFlow& f)
{
    if (m_rate.empty()) { m_rate.define(m_qv.boxArray(), m_qv.DistributionMap(), 1, 0); }
    m_rate.setVal(0);
    if (m_lad == nullptr) { return; }
    transpiration_rates(*m_lad, *f.q, static_cast<amrex::Real>(m_opt.pressure), m_exner, m_gs, m_rate);
}

namespace {

void ground_vapour_flux (const amrex::MultiFab& E, const amrex::MultiFab& z_nd, const amrex::Geometry& geom,
                         amrex::MultiFab& Gz)
{
    const auto dxinv = geom.InvCellSizeArray();
    const int klo = geom.Domain().smallEnd(2);
    for (amrex::MFIter mfi(Gz, false); mfi.isValid(); ++mfi) {
        amrex::Box cb = amrex::enclosedCells(mfi.validbox());
        if (cb.smallEnd(2) != klo) { continue; }
        cb.setBig(2, klo);
        const auto g = Gz.array(mfi);
        const auto e = E.const_array(mfi.index());
        const auto z = z_nd.const_array(mfi);
        amrex::ParallelFor(cb, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            const amrex::Real zx = stencil::deriv<stencil::NODE, stencil::ZF, 0>(z, i, j, klo) * dxinv[0];
            const amrex::Real zy = stencil::deriv<stencil::NODE, stencil::ZF, 1>(z, i, j, klo) * dxinv[1];
            g(i, j, klo) = -e(i, j, klo) * std::sqrt(1 + zx * zx + zy * zy);
        });
    }
}

void subtract_transpiration (const amrex::MultiFab& rate, const amrex::MultiFab& qv, amrex::Real q_leaf, amrex::MultiFab& R)
{
    for (amrex::MFIter mfi(R, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const auto r = R.array(mfi);
        const auto c = rate.const_array(mfi);
        const auto q = qv.const_array(mfi);
        amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const amrex::Real dq = q_leaf - q(i, j, k);
            r(i, j, k) -= c(i, j, k) * (dq > 0 ? dq : amrex::Real(0));
        });
    }
}

// The ghost couplings of the first rows inside each face of the domain: out of the diagonal for a zero-gradient
// ghost (g = c0), kept in it for the inflow's given value; the ghost's coefficient is zero either way.
void fold_ghost_couplings (const BoundaryConditions& bc, const amrex::Geometry& geom, amrex::MultiFab& A)
{
    const amrex::Box& dom = geom.Domain();
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        if (geom.isPeriodic(d)) { continue; }
        for (const bool lo : {true, false}) {
            const FaceType ft = bc.inputs().face[amrex::Orientation(d, lo ? amrex::Orientation::low : amrex::Orientation::high)];
            const amrex::Real fold = (ft == FaceType::inflow) ? amrex::Real(0) : amrex::Real(-1);
            const int edge = lo ? dom.smallEnd(d) : dom.bigEnd(d);
            const int ghost_coef = coef_XM + 2 * d + (lo ? 0 : 1);
            for (amrex::MFIter mfi(A, false); mfi.isValid(); ++mfi) {
                amrex::Box fb = mfi.validbox();
                if (fb.smallEnd(d) > edge || fb.bigEnd(d) < edge) { continue; }
                fb.setSmall(d, edge);
                fb.setBig(d, edge);
                const auto a = A.array(mfi);
                amrex::ParallelFor(fb, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    const amrex::Real ag = a(i, j, k, ghost_coef);
                    a(i, j, k, ghost_coef) = 0;
                    a(i, j, k, coef_P) += fold * ag;
                });
            }
        }
    }
}

} // namespace

void Vapour::residual (const VapourFlow& f, amrex::MultiFab& R)
{
    check_flow("residual", f);
    transport(f);
    transpiration_rate_field(f);
    assemble(f, R);
}

// R_q = C - D - S_q at q_v, from the transport fluxes and the rates of the flow (transport,
// transpiration_rate_field). m_flux_part keeps C - D, whose volume sum is the net flux out of the domain.
void Vapour::assemble (const VapourFlow& f, amrex::MultiFab& R)
{
    if (m_flux_part.empty()) { m_flux_part.define(m_qv.boxArray(), m_qv.DistributionMap(), 1, 0); }
    if (R.empty()) { R.define(m_qv.boxArray(), m_qv.DistributionMap(), 1, 0); }
    const State& q = *f.q;
    const Mesh& mesh = *m_mesh;
    fill_ghosts(*f.bc);
    const amrex::Array<const amrex::MultiFab*, AMREX_SPACEDIM> Fp{&m_F[0], &m_F[1], &m_F[2]};
    convection(Loc::cell, m_qv, Fp, f.convection, mesh, m_geom, R, m_Gc);
    if (m_d.empty()) { m_d.define(m_qv.boxArray(), m_qv.DistributionMap(), 1, 0); }
    if (f.hybrid_sigma != nullptr && !f.hybrid_sigma->empty()) {
        ConvectionOptions up = f.convection;
        up.limiter = Limiter::upwind;
        convection(Loc::cell, m_qv, Fp, up, mesh, m_geom, m_d, m_Gc);
        blend_towards_upwind(0, *f.hybrid_sigma, m_d, R);
    }
    scalar_diffusive_fluxes(m_qv, *f.gamma, q.z_phys_nd, mesh, m_geom, m_Gd, f.face_mean);
    // The ground's flux E in place of the ground faces' diffusive flux (as the ground's heat flux, SurfaceLayer.cpp).
    ground_vapour_flux(m_flux, q.z_phys_nd, m_geom, m_Gd[2]);
    // Nothing is conducted through a blocked face (a PV panel).
    if (f.closed_faces) { close_scalar_fluxes({&mesh.open_fraction(0), &mesh.open_fraction(1), &mesh.open_fraction(2)}, m_Gd); }
    flux_divergence(Loc::cell, m_Gd, mesh, m_geom, m_d);
    amrex::MultiFab::Subtract(R, m_d, 0, 0, 1, 0);
    amrex::MultiFab::Copy(m_flux_part, R, 0, 0, 1, 0);
    if (m_lad != nullptr) {
        subtract_transpiration(m_rate, m_qv,
                               saturation_specific_humidity(m_leaf_theta * m_exner, static_cast<amrex::Real>(m_opt.pressure)), R);
    }
}

VapourSolveResult Vapour::solve (const VapourFlow& f, int log_every)
{
    check_flow("solve", f);
    const State& q = *f.q;
    const Mesh& mesh = *m_mesh;
    const amrex::BoxArray& ba = m_qv.boxArray();
    const amrex::DistributionMapping& dm = m_qv.DistributionMap();
    // The flow's part, once: the transport, the rates, the implicit rows and the step.
    transport(f);
    transpiration_rate_field(f);
    const amrex::Array<const amrex::MultiFab*, AMREX_SPACEDIM> Fp{&m_F[0], &m_F[1], &m_F[2]};
    amrex::MultiFab A, ap(ba, dm, 1, 0), dtau, rhs(ba, dm, 1, 0), delta(ba, dm, 1, 1), R(ba, dm, 1, 0);
    implicit_coefficients(Loc::cell, Fp, *f.gamma, q.z_phys_nd, mesh, m_geom, A, f.face_mean);
    fold_ghost_couplings(*f.bc, m_geom, A);
    // The transpiration's rate on the diagonal: the source's derivative where the leaves give vapour, and a
    // relaxation where they do not (the solution is the residual's either way).
    amrex::MultiFab::Add(A, m_rate, 0, coef_P, 1, 0);
    if (f.closed_faces) { close_scalar_couplings({&mesh.open_fraction(0), &mesh.open_fraction(1), &mesh.open_fraction(2)}, A); }
    local_dtau(q, f.nu, mesh, m_geom, f.cfl, dtau, f.dtau_floor);
    for (amrex::MFIter mfi(ap, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const auto p = ap.array(mfi);
        const auto a = A.const_array(mfi);
        const auto dt = dtau.const_array(mfi);
        amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            p(i, j, k) = amrex::Real(1) / dt(i, j, k) + a(i, j, k, coef_P);
        });
    }
    // The residual's reference: that of the uniform inflow state under this run's inputs and flow, so that a restart
    // with other fluxes is measured against its own sources and not the earlier run's.
    const double q_in = m_opt.inflow_qv;
    {
        amrex::MultiFab keep(ba, dm, 1, 0);
        amrex::MultiFab::Copy(keep, m_qv, 0, 0, 1, 0);
        m_qv.setVal(static_cast<amrex::Real>(q_in));
        assemble(f, R);
        m_reference = rms(R);
        amrex::MultiFab::Copy(m_qv, keep, 0, 0, 1, 0);
    }
    VapourSolveResult res;
    const int max_it = static_cast<int>(m_opt.max_iterations);
    const double round_off = 4.0 * static_cast<double>(std::numeric_limits<amrex::Real>::epsilon());
    double r = 0;
    while (true) {
        assemble(f, R);
        r = rms(R);
        if (!std::isfinite(r)) {
            amrex::Abort("steer: vapour: the residual of q_v is not finite after " + std::to_string(res.iterations)
                         + " iterations (vapour.type = passive); check the flow and the vapour.* fluxes");
        }
        // No source at the inflow state (the reference is 0): the first residual of this solve stands in.
        if (!(m_reference > 0)) { m_reference = r; }
        if (r == 0 || r <= m_opt.tolerance * m_reference) {
            res.converged = true;
            break;
        }
        if (res.round_off || res.iterations >= max_it) { break; }
        amrex::MultiFab::Copy(rhs, R, 0, 0, 1, 0);
        rhs.mult(amrex::Real(-1), 0, 1, 0);
        line_sweeps(f.sweep, Loc::cell, A, ap, rhs, f.sweeps, mesh, m_geom, delta);
        amrex::MultiFab::Add(m_qv, delta, 0, 0, 1, 0);
        ++res.iterations;
        const double dq = static_cast<double>(delta.norm0(0, 0));
        // A step below the round-off of q_v itself cannot change it: the precision's floor, whatever the tolerance.
        const double size = static_cast<double>(m_qv.norm0(0, 0));
        // A step below round-off: one more residual (the loop's next pass), then stop.
        if (dq <= round_off * size) { res.round_off = true; }
        if (log_every > 0 && res.iterations % log_every == 0) {
            amrex::Print() << "steer: vapour: iteration " << res.iterations << ", rms residual " << r << " kg/kg/s, max |dq| "
                           << dq << " kg/kg\n";
        }
    }
    // Stopped at the precision's floor without meeting the tolerance: q_v cannot get closer, so the solve is done; the
    // report says which of the two ended it.
    if (res.round_off && !res.converged) { res.converged = true; } else { res.round_off = false; }
    res.residual = r;
    res.reference = m_reference;
    return res;
}

VapourBudget Vapour::budget (const VapourFlow& f)
{
    check_flow("budget", f);
    amrex::MultiFab R;
    residual(f, R);
    const State& q = *f.q;
    VapourBudget b;
    const auto dx = m_geom.CellSizeArray();
    const auto dxinv = m_geom.InvCellSizeArray();
    const double dV = static_cast<double>(dx[0]) * static_cast<double>(dx[1]) * static_cast<double>(dx[2]);
    const double dA = static_cast<double>(dx[0]) * static_cast<double>(dx[1]);
    const int klo = m_geom.Domain().smallEnd(2);
    const amrex::Real p = static_cast<amrex::Real>(m_opt.pressure), exner = m_exner;
    {
        amrex::ReduceOps<amrex::ReduceOpSum, amrex::ReduceOpSum, amrex::ReduceOpMax, amrex::ReduceOpMin, amrex::ReduceOpMax> ops;
        amrex::ReduceData<double, double, amrex::Real, amrex::Real, amrex::Real> data(ops);
        for (amrex::MFIter mfi(m_qv, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            const auto fp = m_flux_part.const_array(mfi);
            const auto rr = R.const_array(mfi);
            const auto J = m_mesh->detJ.const_array(mfi);
            const auto qa = m_qv.const_array(mfi);
            const auto th = q.theta.const_array(mfi);
            ops.eval(mfi.tilebox(), data, [=] AMREX_GPU_DEVICE (int i, int j, int k)
                     -> amrex::GpuTuple<double, double, amrex::Real, amrex::Real, amrex::Real>
            {
                const double vol = static_cast<double>(J(i, j, k));
                return {static_cast<double>(fp(i, j, k)) * vol,
                        (static_cast<double>(fp(i, j, k)) - static_cast<double>(rr(i, j, k))) * vol,
                        qa(i, j, k) / saturation_specific_humidity(th(i, j, k) * exner, p), qa(i, j, k), qa(i, j, k)};
            });
        }
        double flux_sum = amrex::get<0>(data.value(ops)) * dV;
        b.transpiration = amrex::get<1>(data.value(ops)) * dV;
        amrex::Real rh = amrex::get<2>(data.value(ops)), qmin = amrex::get<3>(data.value(ops)), qmax = amrex::get<4>(data.value(ops));
        const auto comm = amrex::ParallelDescriptor::Communicator();
        amrex::ParallelAllReduce::Sum(flux_sum, comm);
        amrex::ParallelAllReduce::Sum(b.transpiration, comm);
        amrex::ParallelAllReduce::Max(rh, comm);
        amrex::ParallelAllReduce::Min(qmin, comm);
        amrex::ParallelAllReduce::Max(qmax, comm);
        b.rh_max = static_cast<double>(rh);
        b.qv_min = static_cast<double>(qmin);
        b.qv_max = static_cast<double>(qmax);
        b.imbalance = flux_sum - b.transpiration;
        b.outflow = flux_sum;   // plus the ground's flux below
    }
    {
        amrex::ReduceOps<amrex::ReduceOpSum> ops;
        amrex::ReduceData<double> data(ops);
        for (amrex::MFIter mfi(m_flux, false); mfi.isValid(); ++mfi) {
            const auto e = m_flux.const_array(mfi);
            const auto z = q.z_phys_nd.const_array(mfi.index());
            ops.eval(mfi.validbox(), data, [=] AMREX_GPU_DEVICE (int i, int j, int) -> amrex::GpuTuple<double>
            {
                const amrex::Real zx = stencil::deriv<stencil::NODE, stencil::ZF, 0>(z, i, j, klo) * dxinv[0];
                const amrex::Real zy = stencil::deriv<stencil::NODE, stencil::ZF, 1>(z, i, j, klo) * dxinv[1];
                return {static_cast<double>(e(i, j, klo)) * static_cast<double>(std::sqrt(1 + zx * zx + zy * zy))};
            });
        }
        b.ground = amrex::get<0>(data.value(ops)) * dA;
        amrex::ParallelAllReduce::Sum(b.ground, amrex::ParallelDescriptor::Communicator());
    }
    b.outflow += b.ground;
    return b;
}

void Vapour::plot_fields (amrex::MultiFab& out, std::vector<std::string>& names) const
{
    if (!m_active) { return; }
    const int n0 = out.empty() ? 0 : out.nComp();
    amrex::MultiFab both(m_qv.boxArray(), m_qv.DistributionMap(), n0 + 1, 0);
    if (n0 > 0) { amrex::MultiFab::Copy(both, out, 0, 0, n0, 0); }
    amrex::MultiFab::Copy(both, m_qv, 0, n0, 1, 0);
    out = std::move(both);
    names.emplace_back("qv");
}

void Vapour::write_checkpoint (const std::string& dir) const
{
    if (!m_active) { return; }
    amrex::VisMF::Write(m_qv, vapour_field_file(dir));
    if (amrex::ParallelDescriptor::IOProcessor()) {
        const std::string name = vapour_record_file(dir);
        std::ofstream os(name);
        if (!os.good()) { amrex::FileOpenFailed(name); }
        os << kVapourMagic << " " << kVapourVersion << "\n";
    }
    amrex::ParallelDescriptor::Barrier();
}

bool Vapour::read_checkpoint (const std::string& dir)
{
    if (!m_active) { return false; }
    // One decision for every rank (the file system may show the directory late).
    // 0: no record (a checkpoint of a run without vapour); 1: a record and its field; 2: a record that cannot be used.
    int ok = 0;
    if (amrex::ParallelDescriptor::IOProcessor() && amrex::FileExists(vapour_record_file(dir))) {
        std::ifstream is(vapour_record_file(dir));
        std::string magic;
        int version = 0;
        const bool parsed = is && (is >> magic >> version) && magic == kVapourMagic && version == kVapourVersion;
        ok = (parsed && amrex::FileExists(vapour_field_file(dir) + "_H")) ? 1 : 2;
    }
    const int io = amrex::ParallelDescriptor::IOProcessorNumber();
    amrex::ParallelDescriptor::Bcast(&ok, 1, io);
    if (ok == 0) { return false; }
    if (ok == 2) {
        amrex::Abort("steer: io.restart = " + dir + ": the checkpoint's vapour record (" + vapour_record_file(dir) + ") is not one "
                     "of this version, or its field " + vapour_field_file(dir) + " is missing; remove the record to start q_v "
                     "from vapour.inflow_qv");
    }
    amrex::MultiFab src;
    amrex::VisMF::Read(src, vapour_field_file(dir));
    if (src.boxArray().minimalBox() != m_qv.boxArray().minimalBox()) {
        amrex::Abort("steer: vapour: the checkpoint's q_v (" + vapour_field_file(dir) + ") is not on this run's cells");
    }
    // The valid cells; the ghosts are filled before every use.
    m_qv.ParallelCopy(src, 0, 0, 1, amrex::IntVect(0), amrex::IntVect(0), m_geom.periodicity());
    return true;
}

void set_vapour_ground_flux (Vapour& v, const VapourOptions& opt, const std::vector<PvPanel>* panels, double zenith_deg,
                             double azimuth_deg, int k, double power, const amrex::Geometry& geom,
                             const amrex::BoxArray& ba, const amrex::DistributionMapping& dm)
{
    amrex::MultiFab E;
    if (!opt.ground_flux_file.empty()) {
        read_ground_flux_map(opt.ground_flux_file, "vapour.ground_flux_file", k, power, kMaxGroundVapourFlux, "E",
                             "kg/kg m/s", geom, ba, dm, E);
        v.set_ground_flux(E);
        amrex::Print() << "steer: vapour: ground vapour flux map (vapour.ground_flux_file): " << vapour_flux_summary(E) << "\n";
    } else if (opt.shadow() && panels != nullptr) {
        amrex::MultiFab shade;
        shaded_fraction(*panels, zenith_deg, azimuth_deg, geom, ba, dm, shade);
        shadow_heat_flux(shade, static_cast<amrex::Real>(opt.ground_flux), static_cast<amrex::Real>(opt.shaded_ground_flux), E);
        v.set_ground_flux(E);
        amrex::Print() << "steer: vapour: the tables shade " << shaded_area(shade, geom) << " m^2 of ground (sun zenith "
                       << zenith_deg << " deg, azimuth " << azimuth_deg << " deg); sunlit vapour flux " << opt.ground_flux
                       << " kg/kg m/s (vapour.ground_flux), shaded " << opt.shaded_ground_flux << " kg/kg m/s; ground vapour flux "
                       << vapour_flux_summary(E) << "\n";
    }
}

void open_vapour_budget (const std::string& file)
{
    if (file.empty() || !amrex::ParallelDescriptor::IOProcessor()) { return; }
    std::ofstream os(file);
    if (!os.good()) { amrex::Abort("steer: vapour.budget_file = " + file + ": cannot be written"); }
    os << "iterations,converged,residual,reference,ground,transpiration,outflow,imbalance,qv_min,qv_max,rh_max\n";
}

void write_vapour_budget (const std::string& file, const VapourSolveResult& r, const VapourBudget& b)
{
    if (file.empty() || !amrex::ParallelDescriptor::IOProcessor()) { return; }
    std::ofstream os(file, std::ios::app);
    if (!os.good()) { amrex::Abort("steer: vapour.budget_file = " + file + ": cannot be written"); }
    char line[400];
    std::snprintf(line, sizeof(line), "%d,%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n", r.iterations,
                  r.converged ? 1 : 0, r.residual, r.reference, b.ground, b.transpiration, b.outflow, b.imbalance, b.qv_min,
                  b.qv_max, b.rh_max);
    os << line;
}

void print_vapour_report (const VapourSolveResult& r, const VapourBudget& b, const VapourOptions& opt)
{
    char line[320];
    const double rel = r.reference > 0 ? r.residual / r.reference : 0.0;
    if (r.round_off) {
        std::snprintf(line, sizeof(line), "steer: vapour: q_v solved on the final flow in %d iterations, to the round-off of q_v: rms "
                      "residual %.3e kg/kg/s, %.3e of its reference (vapour.tolerance = %g is below what this precision "
                      "resolves)\n", r.iterations, r.residual, rel, opt.tolerance);
    } else if (r.converged) {
        std::snprintf(line, sizeof(line), "steer: vapour: q_v solved on the final flow in %d iterations: rms residual %.3e kg/kg/s, "
                      "%.3e of its reference\n", r.iterations, r.residual, rel);
    } else {
        std::snprintf(line, sizeof(line), "steer: vapour: warning: q_v did not reach vapour.tolerance = %g in vapour.max_iterations = "
                      "%d: rms residual %.3e kg/kg/s, %.3e of its reference\n", opt.tolerance, r.iterations, r.residual, rel);
    }
    amrex::Print() << line;
    std::snprintf(line, sizeof(line), "steer: vapour: budget (kg/kg m^3/s): ground %.9e, transpiration %.9e, net outflow %.9e, "
                  "imbalance %.3e\n", b.ground, b.transpiration, b.outflow, b.imbalance);
    amrex::Print() << line;
    std::snprintf(line, sizeof(line), "steer: vapour: q_v from %.9e to %.9e kg/kg; largest relative humidity %.4f (at vapour.pressure "
                  "= %g Pa, theta taken as the temperature)\n", b.qv_min, b.qv_max, b.rh_max, opt.pressure);
    amrex::Print() << line;
    if (b.rh_max > 1) {
        amrex::Print() << "steer: vapour: warning: q_v is above saturation somewhere; STEER does not condense vapour (check "
                       << "vapour.inflow_qv, the ground's flux and the wind near the ground)\n";
    }
    if (b.qv_min < 0) {
        amrex::Print() << "steer: vapour: warning: q_v is negative somewhere (a downward ground flux larger than the air supplies, "
                       << "or an overshoot of the convection scheme)\n";
    }
}

} // namespace steer
