#ifndef STEER_PV_HEAT_H_
#define STEER_PV_HEAT_H_

// How PV panels exchange heat with the air (pv.theta_mode; PvArray.H has the geometry, PvForcing.H the wall law;
// docs/pv_arrays.rst). Each cell a panel passes through (PvArray::cells() area A > 0) exchanges heat with the panel's
// two faces by the form 7 law for a given surface temperature theta_p (BuildingTheta.H), neutral:
//
//   R_theta += lambda (theta - theta_p),   lambda = 2 A kappa^2 max(|u_t|, kPvMinSpeed) / (V ln^2(d / z0)),
//
// lambda the heat rate of PvForcing (kPvHeatRate: both faces, the momentum law's distance d and pv.z0, u_t the cell's
// tangential speed floored at 1e-3 m/s). The theta rows' a_P gains lambda, the derivative with lambda and theta_p
// frozen. The diffusive flux of theta through a blocked face is closed, in the residual and in the implicit
// couplings: no heat is conducted through a panel, the exchange is the heat that crosses it.
//
// theta_p:
//   ambient         the reference profile at the cell's height (bc.theta_profile): a relaxation of theta
//                   towards the profile at the panels (no solar heating); a state at that profile exchanges
//                   nothing;
//   fixed           pv.theta_panel on every panel;
//   energy_balance  one temperature T per table, the root of its steady balance
//                     (alpha - eta) G A_t = rho c_p sum_cells lambda V (T - theta) + 2 eps sigma A_t (T^4 - Ta^4),
//                   A_t the table's area in the cells (each cell to the table with the largest area there,
//                   PvArray::cell_table), G = pv.poa_irradiance on the front face, alpha = pv.absorptance,
//                   eta = pv.efficiency (the electrical yield leaves as electricity), eps = pv.emissivity on both
//                   faces, sigma the Stefan-Boltzmann constant, Ta the area-weighted mean theta of the table's
//                   cells (the longwave exchange is with the air around the table, not with a sky or a ground
//                   temperature), rho = pv.air_density and c_p ERF's Cp_d. theta is taken as the temperature
//                   (the Exner function near the ground is about 1 for sites near sea level). The right side is
//                   increasing in T and convex, so the root is unique; Newton's method from the smaller of the
//                   roots with convection alone and with longwave alone finds it to round-off.
//                   Refused with steady.stage = unsteady (the panel has no heat capacity).
//                   T is set at each residual from the state (lagged in the implicit rows) and reported per table.
//
// Heat into the air, per table (W): H = rho c_p sum_cells lambda V (theta_p - theta). Per-table sums use atomics:
// the last bits can differ between rank counts (and between runs on a GPU), as the loads (PvLoads.H).
//
// Not here: the ground's shadow (a heat flux per ground column), a sky or ground temperature in the longwave, the
// rear face's irradiance, a temperature that varies along a panel, conduction along it, its heat capacity in time,
// stability functions in the exchange, k at the panels.

#include "Forcing.H"
#include "PvForcing.H"

#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>

#include <vector>

namespace steer {

//! The Stefan-Boltzmann constant (W/(m^2 K^4), CODATA 2018, exact).
inline constexpr double kStefanBoltzmann = 5.670374419e-8;
//! The end-of-run log warns when a table's panel temperature passes this (K): the exchange has no free convection.
inline constexpr double kPvHotPanel = 400.0;

//! One table's sums for its balance: Lambda = sum lambda V (m^3/s), S = sum lambda V theta (K m^3/s), A the area (m^2)
//! and Atheta = sum A theta (K m^2), over its cells.
struct PvTableSums
{
    double lambda_v{0}, lambda_v_theta{0}, area{0}, area_theta{0};
};

//! The root T of rho_cp (Lambda T - S) + 2 eps sigma A (T^4 - Ta^4) = absorbed A, absorbed = (alpha - eta) G (W/m^2),
//! Ta = Atheta / A. Needs Lambda > 0 and A > 0. Returns NaN when Newton's method has not converged in 100 steps; iters
//! (when not null) the steps taken.
double pv_balance_temperature (const PvTableSums& s, double absorbed, double emissivity, double rho_cp, int* iters = nullptr);

//! One table's state at the end of a run.
struct PvTableHeat
{
    double theta_panel{0};   //!< the area-weighted mean theta_p of its cells (K): T with energy_balance
    double heat{0};          //!< H, heat into the air (W)
};

//! The theta terms of one level's panels.
class PvHeat
{
public:
    //! f: the momentum terms (its rates give lambda; updated by the residual before update and the rows here).
    //! z_nd: the mesh's node heights, ref: the reference profile (ambient). opt.theta_mode() != none. f and detJ must
    //! outlive this object.
    void build (const PvForcing& f, const PvOptions& opt, const amrex::Geometry& geom, const amrex::MultiFab& z_nd,
                const amrex::MultiFab& detJ, const ReferenceProfile& ref);

    [[nodiscard]] bool active () const { return m_f != nullptr; }
    [[nodiscard]] PvThetaMode mode () const { return m_mode; }
    //! theta_p at the cells with a panel (0 elsewhere; no ghost cells).
    [[nodiscard]] const amrex::MultiFab& panel_theta () const { return m_tp; }
    //! energy_balance: each table's T of the last update (K); empty otherwise.
    [[nodiscard]] const std::vector<double>& table_temperature () const { return m_T; }

    //! energy_balance: each table's T from theta (valid cells read) and the rates of the last PvForcing::update, then
    //! theta_p. Other modes: nothing. Collective.
    void update (const amrex::MultiFab& theta);
    //! Gt[d] *= the open part of the d-faces (Mesh::open_fraction: 0 on a blocked face).
    void close_fluxes (const amrex::Array<const amrex::MultiFab*, AMREX_SPACEDIM>& open,
                       amrex::Array<amrex::MultiFab, AMREX_SPACEDIM>& Gt) const;
    //! R_theta += lambda (theta - theta_p) in the cells with a panel.
    void add_exchange (const amrex::MultiFab& theta, amrex::MultiFab& Rt) const;
    //! a_P += lambda, and the couplings through blocked faces closed.
    void add_to_implicit (const amrex::Array<const amrex::MultiFab*, AMREX_SPACEDIM>& open, amrex::MultiFab& A) const;
    //! Each table's mean theta_p and heat into the air at theta and the last rates. Collective.
    [[nodiscard]] std::vector<PvTableHeat> table_heat (const amrex::MultiFab& theta) const;

private:
    //! Aborts unless field is on the panels' cells (BoxArray and DistributionMapping).
    void check_layout (const amrex::MultiFab& field, const char* where) const;

    const PvForcing* m_f{nullptr};
    const amrex::MultiFab* m_detJ{nullptr};
    amrex::Geometry m_geom;
    PvThetaMode m_mode{PvThetaMode::none};
    double m_absorbed{0}, m_emissivity{0}, m_rho_cp{0};
    amrex::MultiFab m_tp;
    std::vector<double> m_T;
};

} // namespace steer

#endif
