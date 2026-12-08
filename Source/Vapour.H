#ifndef STEER_VAPOUR_H_
#define STEER_VAPOUR_H_

// Water vapour as a passive scalar (vapour.type = passive, docs/vapour.rst): the specific humidity q_v (kg/kg) on
// the cells, carried by the converged flow. It does not act on the flow: no buoyancy, no term of the closure, no
// condensation, no latent heat. The steady equation is theta's without theta's sources,
//
//   R_q = C(q_v) - D_gamma(q_v) - S_q = 0,
//
// with C the convection of theta (its limiter, convection.*, and the stage's upwind blend), D the diffusion with
// theta's diffusivity gamma_theta = kappa + nu_t / Pr_t (the turbulent Schmidt number is the turbulent Prandtl
// number), and the sources
//   * the ground's vapour flux E (kg/kg m/s, upward > 0) through the ground faces, as the ground's heat flux
//     (GroundHeatFlux.H): one value (vapour.ground_flux), a map from a file of "x y E" points
//     (vapour.ground_flux_file), or the shadow of the PV tables (pv.sun_zenith, pv.sun_azimuth with
//     vapour.shaded_ground_flux: E = f E_shaded + (1 - f) E_sunlit, f the column's shaded share);
//   * the leaves' transpiration S_q (canopy.transpiration = resistance, Vapour_K.H) in the canopy's cells.
// Nothing passes through a PV panel (the blocked faces' diffusive fluxes are closed; they carry no transport).
//
// Boundaries: an inflow face holds vapour.inflow_qv in its ghost cells (as theta holds its profile); every other
// face is zero gradient (outflow, the top, the walls, and the ground, whose diffusive flux is E). Ghost fill: the
// periodic images, then x, y and z faces over the ghosts the earlier ones filled, two layers.
//
// Because q_v is passive and its equation is linear in q_v for a given flow, it is solved after the flow's
// iterations end, on the flow as it is then: pseudo-time steps of the defect correction theta uses,
//
//   (1/dtau + A1) dq = -R_q,
//
// with A1 the first-order implicit operator (ImplicitOperator.H) of the flow's transport and gamma_theta, its
// ghost couplings folded (zero gradient: out of the diagonal; inflow: kept), the transpiration rate on the
// diagonal, dtau the local step at steady.cfl_max, and steady.zline_sweeps line sweeps (steady.sweep). A1, dtau
// and the rates do not change during the solve. The solve ends when the root-mean-square of R_q is at most
// vapour.tolerance times its reference (the residual of the uniform field at vapour.inflow_qv under the same flow
// and inputs, found at the start of every solve; where that is zero, the solve's first residual), when a step no
// longer changes q_v above round-off (4 epsilon of its largest value: the precision's floor, reported as such), or
// at vapour.max_iterations.
//
// A ground flux needs a way out: with no inflow or outflow face (periodic sides) the vapour would grow without
// bound, so that combination is refused (check_vapour_options).
//
// The module owns its field, its checkpoint files (<checkpoint>/Vapour and Level_0/vapour_qv), its plotfile
// field ("qv") and its report (the log, and vapour.budget_file): the vapour budget (ground, transpiration, net outflow through the open faces and
// the imbalance, kg/kg m^3/s) and the largest relative humidity q_v / q_sat(theta Pi, vapour.pressure).

#include "BoundaryConditions.H"
#include "Canopy.H"
#include "Convection.H"
#include "LineSweeps.H"
#include "Mesh.H"
#include "PvArray_K.H"
#include "State.H"

#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>

#include <string>
#include <vector>

namespace steer {

//! The largest |E| (kg/kg m/s) of a ground vapour flux: about 3000 W/m^2 of latent heat at 1.2 kg/m^3.
inline constexpr double kMaxGroundVapourFlux = 1.0e-3;
//! The range of vapour.inflow_qv (kg/kg).
inline constexpr double kMaxInflowQv = 0.1;
//! The range of vapour.pressure (Pa).
inline constexpr double kMinVapourPressure = 3.0e4;
inline constexpr double kMaxVapourPressure = 1.1e5;
//! The vapour.* inputs (read_vapour_options).
struct VapourOptions
{
    std::string type_name{"none"};   //!< vapour.type as given (none | passive)
    double inflow_qv{0};             //!< vapour.inflow_qv (kg/kg, [0, 0.1]): the inflow's and the first guess's q_v
    double pressure{101325};         //!< vapour.pressure (Pa, [3e4, 1.1e5]): the air pressure of q_sat
    double ground_flux{0};           //!< vapour.ground_flux (kg/kg m/s, |E| <= 1e-3): the ground's flux, the sunlit one with a shadow
    std::string ground_flux_file;    //!< vapour.ground_flux_file: "x y E" points (empty: none)
    double shaded_ground_flux{0};    //!< vapour.shaded_ground_flux (kg/kg m/s): the shaded ground's flux (needs pv.sun_zenith)
    double max_iterations{2000};     //!< vapour.max_iterations (integer, 1 to 1e6)
    double tolerance{1.0e-6};        //!< vapour.tolerance (in [1e-12, 1)): the drop of rms(R_q) below its reference
    std::string budget_file;         //!< vapour.budget_file: a CSV row of the solve and the budget (empty: none)
    std::vector<std::string> given;          //!< vapour.* keys in the inputs
    std::vector<std::string> parse_errors;   //!< value counts, repeats and values that are not numbers
    [[nodiscard]] bool on () const { return type_name == "passive"; }
    [[nodiscard]] bool has (const std::string& key) const;
    [[nodiscard]] bool shadow () const { return has("shaded_ground_flux"); }
};

//! Read vapour.* (no range checks).
VapourOptions read_vapour_options ();

//! What the run's other inputs say, for the vapour's refusals (check_vapour_options).
struct VapourSetting
{
    bool solve = false;           //!< steady.stage other than none
    bool unsteady = false;        //!< steady.stage = unsteady
    bool nests = false;           //!< nest.names, or a run inside a nest
    bool buildings = false;       //!< buildings.type
    bool immersed = false;        //!< terrain.representation = immersed_forcing or hybrid
    bool panels = false;          //!< pv.type = panels
    bool sun = false;             //!< pv.sun_zenith given
    bool transpiration = false;   //!< canopy.transpiration = resistance
    bool open_face = true;        //!< some face of the domain is an inflow or an outflow
};

//! Range checks and refusals, each naming its input (empty: none).
std::vector<std::string> check_vapour_options (const VapourOptions& opt, const VapourSetting& s);

//! The converged flow and the numerics the vapour solve takes from the run.
struct VapourFlow
{
    const State* q{nullptr};                 //!< the flow, its ghost cells filled
    const amrex::MultiFab* gamma{nullptr};   //!< theta's diffusivity at q (cells, one ghost cell)
    const amrex::MultiFab* nu{nullptr};      //!< the momentum viscosity at q for the local step (null: convective step)
    FaceMean face_mean{FaceMean::arithmetic};
    ConvectionOptions convection;            //!< theta's convection
    const amrex::MultiFab* hybrid_sigma{nullptr};   //!< the stage's upwind blend (null or empty: none)
    const BoundaryConditions* bc{nullptr};
    bool closed_faces{false};                //!< the mesh has blocked faces (PV panels): close the diffusive fluxes
    LineSweepOptions sweep;
    int sweeps{2};                           //!< steady.zline_sweeps
    amrex::Real cfl{8};                      //!< steady.cfl_max
    amrex::Real dtau_floor{0};               //!< steady.dtau_floor
};

//! The vapour budget of a state (kg/kg m^3/s; times the air density: kg/s).
struct VapourBudget
{
    double ground{0};          //!< the ground's flux, sum of E times the ground faces' area
    double transpiration{0};   //!< the leaves' source, sum of S_q times the cells' volume
    double outflow{0};         //!< net flux out through the domain's other faces (convective and diffusive)
    double imbalance{0};       //!< outflow - ground - transpiration: the sum of R_q times the cells' volume
    double rh_max{0};          //!< the largest q_v / q_sat(theta, vapour.pressure)
    double qv_min{0}, qv_max{0};
};

//! The result of Vapour::solve.
struct VapourSolveResult
{
    int iterations{0};
    bool converged{false};
    bool round_off{false};     //!< converged because a step no longer changed q_v above round-off, not by the tolerance
    double residual{0};        //!< rms(R_q) at the end (kg/kg / s)
    double reference{0};       //!< its reference
};

//! The water vapour of level 0.
class Vapour
{
public:
    //! Allocate q_v at vapour.inflow_qv and the ground's flux at vapour.ground_flux.
    void build (const VapourOptions& opt, const amrex::Geometry& geom, const Mesh& mesh, const amrex::BoxArray& ba,
                const amrex::DistributionMapping& dm);
    [[nodiscard]] bool active () const { return m_active; }

    //! The ground's flux per column, on the roughness map's layout (the ground slab with one ghost column): a map
    //! from vapour.ground_flux_file or the tables' shadow (GroundHeatFlux.H). Without it every column holds
    //! vapour.ground_flux.
    void set_ground_flux (const amrex::MultiFab& map);
    //! The leaves' transpiration: the canopy's leaf area density (Canopy::lad, which must outlive this object),
    //! its leaf temperature (K) and stomatal conductance (mol/(m^2 s)).
    void set_transpiration (const amrex::MultiFab& lad, amrex::Real leaf_theta, amrex::Real stomatal_conductance);

    //! q_v's two ghost layers (see above).
    void fill_ghosts (const BoundaryConditions& bc);
    //! R_q at the flow (R on the cells, no ghosts; defined here if empty). q_v's ghosts are filled here.
    void residual (const VapourFlow& f, amrex::MultiFab& R);
    //! Solve to the tolerance (see above). Collective. log_every > 0: a line every that many iterations.
    VapourSolveResult solve (const VapourFlow& f, int log_every = 0);
    //! The budget of q_v at the flow.
    VapourBudget budget (const VapourFlow& f);

    [[nodiscard]] const amrex::MultiFab& qv () const { return m_qv; }
    [[nodiscard]] amrex::MultiFab& qv () { return m_qv; }
    [[nodiscard]] const amrex::MultiFab& ground_flux () const { return m_flux; }

    //! Append "qv" to a plotfile's extra fields (out empty, or cell-centred fields on q_v's layout).
    void plot_fields (amrex::MultiFab& out, std::vector<std::string>& names) const;
    //! <dir>/Vapour (the record's version) and <dir>/Level_0/vapour_qv; nothing unless active.
    void write_checkpoint (const std::string& dir) const;
    //! Restore q_v from a checkpoint that has it; returns false (q_v unchanged) without a record. A record of another
    //! version, or one without its field, aborts naming io.restart.
    //! Collective.
    bool read_checkpoint (const std::string& dir);

private:
    bool m_active{false};
    VapourOptions m_opt;
    amrex::Geometry m_geom;
    const Mesh* m_mesh{nullptr};
    amrex::MultiFab m_qv;     //!< q_v, two ghost cells
    amrex::MultiFab m_flux;   //!< E per column (ground slab, one ghost column)
    const amrex::MultiFab* m_lad{nullptr};
    amrex::Real m_leaf_theta{0}, m_gs{0};
    amrex::Real m_exner{1};   //!< (vapour.pressure / 1e5 Pa)^(R_d/c_p): theta to temperature
    double m_reference{0};    //!< the reference of rms(R_q): the residual of the uniform inflow state (set by solve)
    // Scratch of residual() and solve().
    amrex::Array<amrex::MultiFab, AMREX_SPACEDIM> m_F, m_Gc, m_Gd;
    amrex::MultiFab m_d, m_rate, m_flux_part;
    void transport (const VapourFlow& f);
    void assemble (const VapourFlow& f, amrex::MultiFab& R);
    void transpiration_rate_field (const VapourFlow& f);
    void check_flow (const char* op, const VapourFlow& f) const;
};

//! Set the ground's flux of v from the inputs and say so in the log: the map of vapour.ground_flux_file (read with
//! terrain.idw_neighbors k and terrain.idw_power), or the shadow of panels at the sun's position (degrees) with
//! vapour.shaded_ground_flux (panels null: no tables), else nothing (vapour.ground_flux everywhere).
void set_vapour_ground_flux (Vapour& v, const VapourOptions& opt, const std::vector<PvPanel>* panels, double zenith_deg,
                             double azimuth_deg, int k, double power, const amrex::Geometry& geom,
                             const amrex::BoxArray& ba, const amrex::DistributionMapping& dm);

//! vapour.budget_file: start the file with its header (file empty: nothing). Aborts, naming the input, when it
//! cannot be written.
void open_vapour_budget (const std::string& file);
//! Append the row of a solve and its budget: iterations, converged (0 | 1), residual, reference (kg/kg/s), ground,
//! transpiration, outflow, imbalance (kg/kg m^3/s), qv_min, qv_max (kg/kg), rh_max.
void write_vapour_budget (const std::string& file, const VapourSolveResult& r, const VapourBudget& b);

//! The log lines of a solve and its budget, with the warnings (not converged, above saturation, negative q_v).
void print_vapour_report (const VapourSolveResult& r, const VapourBudget& b, const VapourOptions& opt);

} // namespace steer

#endif
