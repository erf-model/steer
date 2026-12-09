#ifndef STEER_PV_POROUS_H_
#define STEER_PV_POROUS_H_

// A PV array as a porous layer (pv.type = porous; docs/pv_arrays.rst), for arrays too large to resolve table by
// table. The rows of pv.layout = rows are replaced by a slab of air over the array's footprint in which the air takes,
// per unit volume, the force and the heat the tables would give it. No face is blocked and the panels have no volume,
// so continuity, the pressure correction and every diffusive flux are those of a run without panels.
//
// The slab (make_pv_porous_layer), in (x, y, eta), eta the height above the local ground:
//   plan    the rectangle pv.rows pv.pitch (across the rows) by pv.tables (pv.table_length + pv.table_gap) (along
//           them; one table: pv.table_length), centred on pv.center and turned with pv.azimuth;
//   height  from the panels' low edge h_c to h_c + max(pv.chord |sin(angle)|, kPvPorousMinThickness pv.chord), the
//           angle pv.tilt or pv.tracker_angle;
//   alpha0  the panels' area (one face) per unit volume of the slab, pv.chord pv.table_length / (pitch step height).
// A cell holds alpha = alpha0 times its plan share in the rectangle (exact: the polygon clipped to the column,
// GroundHeatFlux.H, with periodic images) times the share of its height (the mean of its nodes' eta, bottom and top)
// in the slab. The sum of alpha V over the cells is the tables' area; build aborts when it is not (a footprint that
// leaves the domain, a slab above the mesh's top).
//
// Momentum (PvPorous_K.H): each velocity face takes the sink at its own point, alpha the mean of its two cells', its
// own component exact and the other two the four-point means of their faces (as the canopy's drag, CanopyDrag.H):
//   R_u += 1/2 alpha |U| ((K_n n_x^2 + K_t n_y^2) u + (K_n - K_t) n_x n_y v),   R_v alike,
//   R_w += 1/2 alpha |U| K_z |u_n|,
// K_n, K_t and K_z from pv.porous_table at the face's wind angle. The u and v rows' a_P gains the coefficient of
// their own component (>= 0: the table's K_n and K_t are >= 0), with |U| and the coefficients frozen; the rest is
// explicit. The sink does not enter the local pseudo-time step. The slab does not resist vertical motion.
//
// Heat (pv.theta_mode = fixed or energy_balance): R_theta += lambda (theta - theta_p) in the cells,
// lambda = 2 alpha C_h max(|U|, kPvMinSpeed), the velocity the mean of the cell's own faces; the theta rows' a_P
// gains lambda. theta_p is pv.theta_panel, or with energy_balance one temperature per ground column, the root of
// that column's balance (PvPorous_K.H) with the inputs of the resolved panels' balance (PvHeat.H). The boxes span the
// column, so a column's sums do not depend on the box layout.
//
// The ground's shadow and the vapour's shaded flux use the tables themselves (pv_tables_from_rows, GroundHeatFlux.H):
// a column's shaded share is exact at any cell size.
//
// The rates are those of the last add_sink and add_exchange (the residual at the solver's state); add_to_implicit
// and add_theta_to_implicit add them, as the resolved panels' terms (PvForcing.H).
//
// Not here: k sources in the slab, a coefficient of its own for the first rows, pv.layout = file, a resistance to w,
// the panels' vapour exchange.

#include "PvArray.H"
#include "PvForcing.H"   // kPvMinSpeed
#include "PvPorous_K.H"

#include <AMReX_Geometry.H>
#include <AMReX_GpuContainers.H>
#include <AMReX_MultiFab.H>

#include <array>
#include <string>
#include <vector>

namespace steer {

//! The slab is at least this share of the chord thick (flat panels have no height of their own).
inline constexpr double kPvPorousMinThickness = 0.1;
//! A wind angle this far (degrees) outside the table's angles is not counted as outside them (PvPorousTotals).
inline constexpr double kPvPorousAngleSlack = 1.0e-3;
//! The largest coefficient of pv.porous_table (K_n, K_t, |K_z|, C_h).
inline constexpr double kMaxPvPorousCoeff = 1.0e4;

//! pv.porous_table: the array the coefficients were made for and one row per wind angle.
struct PvPorousTable
{
    double tilt{0}, pitch{0}, chord{0}, clearance{0};   //!< the "geometry" line (degrees, m)
    std::vector<double> rows;                           //!< kNumPorTableComps per angle, angles ascending
    [[nodiscard]] int size () const { return static_cast<int>(rows.size()) / kNumPorTableComps; }
};

//! The table of a file's text. Lines: "geometry tilt pitch chord clearance" once, then "angle K_n K_t K_z C_h" per
//! angle; comma or white-space separated, '#' comments. Errors name pv.porous_table, the file and the line.
PvPorousTable parse_pv_porous_table (const std::string& text, const std::string& file, std::vector<std::string>& err);

//! The table of pv.porous_table, read on the I/O rank, parsed and checked against the inputs (check_pv_porous_table);
//! aborts with every error. Collective.
PvPorousTable read_pv_porous_table (const PvOptions& opt);

//! The table's geometry line against the inputs (opt checked, pv.type = porous): one message per difference beyond
//! 1e-6 relative.
std::vector<std::string> check_pv_porous_table (const PvPorousTable& table, const PvOptions& opt);

//! The slab of an array (see above).
struct PvPorousLayer
{
    double lo{0}, hi{0};         //!< eta of the slab's bottom and top (m)
    double alpha0{0};            //!< the panels' area per unit volume of the slab (1/m)
    double front[2]{1, 0};       //!< e_n: the horizontal unit vector of a wind onto the panels' front
    double panel_area{0};        //!< the tables' area, one face (m^2)
    PvTable plan;                //!< a flat table with the slab's plan
    std::vector<PvTable> tables; //!< the tables themselves (for the shadow)
};

//! From the inputs (opt checked, pv.type = porous).
PvPorousLayer make_pv_porous_layer (const PvOptions& opt);

//! Sums over the level at a state (PvPorous::totals).
struct PvPorousTotals
{
    double force[3]{0, 0, 0};   //!< the air's force on the array (per unit density, m^4/s^2)
    double heat{0};             //!< the panels' heat into the air (W)
    double theta_min{0}, theta_max{0};   //!< the panel temperatures (K; 0 without heat)
    amrex::Long outside{0};     //!< u-faces of the slab whose wind angle is outside the table's angles
    amrex::Long faces{0};       //!< u-faces of the slab
};

//! The end-of-run log lines of the sums (each starts "steer: pv: " and ends with a newline).
std::string pv_porous_report (const PvPorousTotals& t, bool heat, double angle_lo, double angle_hi);

//! The terms of one level's porous array.
class PvPorous
{
public:
    //! From the inputs (opt checked, pv.type = porous) and the table (checked). z_nd: the mesh's node heights; detJ:
    //! the mesh's, one ghost layer; it must outlive this object. Aborts on boxes not spanning the column and when the
    //! cells' panel area is not the tables' (see above).
    void build (const PvOptions& opt, const PvPorousTable& table, const amrex::Geometry& geom, const amrex::MultiFab& z_nd,
                const amrex::MultiFab& detJ, const amrex::BoxArray& cell_ba, const amrex::DistributionMapping& dm);

    [[nodiscard]] bool active () const { return m_detJ != nullptr; }
    [[nodiscard]] bool heat () const { return m_mode != PvThetaMode::none; }
    [[nodiscard]] const PvPorousLayer& layer () const { return m_layer; }
    //! The table's first and last angle (degrees).
    [[nodiscard]] double angle_lo () const { return m_angle_lo; }
    [[nodiscard]] double angle_hi () const { return m_angle_hi; }
    //! alpha on the cells (1/m), one ghost layer (periodic images, else 0).
    [[nodiscard]] const amrex::MultiFab& area () const { return m_alpha; }
    //! alpha on the c-faces (no ghost faces).
    [[nodiscard]] const amrex::MultiFab& face_area (int c) const { return m_face[static_cast<std::size_t>(c)]; }
    //! The sum of alpha V over the cells (m^2): the tables' area.
    [[nodiscard]] double area_in_cells () const { return m_area_cells; }
    //! The panel temperature in the slab's cells (K; 0 elsewhere and before the first add_exchange).
    [[nodiscard]] const amrex::MultiFab& panel_theta () const { return m_tp; }

    //! R_c += the sink at (u, v, w), which need one ghost cell (filled by the caller, as for the residual); the u and
    //! v rows' own coefficients are kept for add_to_implicit.
    void add_sink (const amrex::MultiFab& u, const amrex::MultiFab& v, const amrex::MultiFab& w, amrex::MultiFab& Ru,
                   amrex::MultiFab& Rv, amrex::MultiFab& Rw);
    //! Component c's rows: a_P gains the coefficient of the last add_sink (nothing for c = 2).
    void add_to_implicit (int c, amrex::MultiFab& A) const;
    //! R_theta += lambda (theta - theta_p) at (u, v, w, theta) (valid cells and their own faces read); lambda and
    //! theta_p are kept (the plotfile's pv_porous_theta is that of the last call: App.cpp calls totals() on the final
    //! state before it writes). Aborts when a column's balance has no root. Needs heat().
    void add_exchange (const amrex::MultiFab& u, const amrex::MultiFab& v, const amrex::MultiFab& w,
                       const amrex::MultiFab& theta, amrex::MultiFab& Rt);
    //! The theta rows' a_P gains lambda of the last add_exchange.
    void add_theta_to_implicit (amrex::MultiFab& A) const;

    //! The sums at a state whose ghost cells the caller has filled (it refreshes the rates). Collective.
    PvPorousTotals totals (const amrex::MultiFab& u, const amrex::MultiFab& v, const amrex::MultiFab& w,
                           const amrex::MultiFab& theta);

    //! The plotfile fields: pv_porous_area (1/m) and pv_porous_theta (K, the panel temperature; 0 without heat).
    void plot_fields (amrex::MultiFab& out, std::vector<std::string>& names) const;
    //! The log line: the slab, its cells and the table's angles.
    [[nodiscard]] std::string summary () const;

private:
    const amrex::MultiFab* m_detJ{nullptr};
    amrex::Geometry m_geom;
    PvPorousLayer m_layer;
    PvThetaMode m_mode{PvThetaMode::none};
    double m_absorbed{0}, m_emissivity{0}, m_rho_cp{0}, m_theta_fixed{0};
    double m_area_cells{0};
    amrex::Long m_cells{0};
    int m_nrows{0};
    double m_angle_lo{0}, m_angle_hi{0};
    amrex::Gpu::DeviceVector<amrex::Real> m_tab;
    amrex::MultiFab m_alpha;
    std::array<amrex::MultiFab, 3> m_face;
    std::array<amrex::MultiFab, 2> m_ap;   //!< the u and v rows' own coefficients
    amrex::MultiFab m_lambda;              //!< lambda (1/s)
    amrex::MultiFab m_tp;                  //!< theta_p (K)
};

} // namespace steer

#endif
