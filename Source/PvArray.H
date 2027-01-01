#ifndef STEER_PV_ARRAY_H_
#define STEER_PV_ARRAY_H_

// PV panel tables as thin tilted plates on the terrain-following mesh, from the pv.* inputs (docs/pv_arrays.rst).
// This file is the geometry; PvForcing.H has how the panels act on momentum and PvLoads.H the loads.
//
// A table is a flat rectangle in (x, y, eta), eta the height above the local ground, so a table on a slope keeps
// its clearance. x is east and y north. pv.azimuth is the compass direction the panel faces (clockwise from
// north, 180 = south): its low edge is on that side. The row axis is horizontal and normal to it.
//
// pv.layout = rows: pv.rows rows, pv.pitch apart along the facing direction, centred on pv.center; each row holds
// pv.tables tables of pv.table_length along the axis, pv.table_gap apart, and pv.chord across it.
//   pv.mount = fixed:   tilt pv.tilt; the low edge pv.clearance above the ground;
//   pv.mount = tracker: rotation pv.tracker_angle about the row axis (positive faces the azimuth, as a tilt);
//                       the axis, at the chord's middle, pv.axis_height above the ground.
// pv.layout = file: one table per line, "x y azimuth tilt length chord clearance" (the centre, degrees, metres;
// clearance the low edge's height), comma or white-space separated, '#' comments.
//
// What is built on the cells of level 0 (PvArray::build), every coordinate in (x, y, eta), eta at a node its
// height minus its column's ground node, an edge or a cell bound the mean of its nodes:
//   blocked(d)        1 on a face normal to d where a panel cuts the segment between the centroids of the face's
//                     two cells, else 0; never on a non-periodic domain face. A panel thus leaves no open path
//                     from one side to the other at any tilt or azimuth, except where it lies below the first
//                     cell centroids (area_below_first_centroid(); the log warns).
//   face_fraction(d)  the panels' area in the face's dual volume (from one cell centroid to the next along d, the
//                     face's extent across), projected along d, over the face's area: in [0, 1]. The dual volumes
//                     tile the region below the top layer, so the fractions' sum over the d-faces, times their areas, is each panel's
//                     area times |n_d|, exactly.
//   cells()           per cell (PvCellComp): the panels' area in it, the count of panels there, and the normal and
//                     the signed distance from the cell's centroid to the plane of the panel with the largest area
//                     in it (the wall data of PvForcing).
// Ghost layers: none on the faces (each copy of a face on a box edge or periodic seam holds one value); one on
// cells(), with periodic images and 0 elsewhere.

#include "PvArray_K.H"

#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>

#include <array>
#include <string>
#include <vector>

namespace steer {

//! The components of PvArray::cells().
enum PvCellComp { kPvArea = 0, kPvCount, kPvNx, kPvNy, kPvNz, kPvOffset, kNumPvCellComps };

//! pv.type: none, panels (thin plates, this file) or porous (a porous slab, PvPorous.H).
enum class PvType { none, panels, porous };

//! pv.theta_mode: how the panels exchange heat with the air (PvHeat.H).
enum class PvThetaMode { none, ambient, fixed, energy_balance };

//! The pv.* inputs (read_pv_options).
struct PvOptions
{
    PvType type{PvType::none};
    std::string type_name{"none"};
    std::string layout{"rows"};
    std::string mount{"fixed"};
    std::string file;
    double rows{1};
    double pitch{0};
    double chord{0};
    double table_length{0};
    double tables{1};
    double table_gap{0};
    double azimuth{180};
    double tilt{0};
    double tracker_angle{0};
    double clearance{0};
    double axis_height{0};
    double z0{1.0e-4};       //!< pv.z0 (m): the panels' roughness in their wall law (PvForcing.H)
    std::string force_file;  //!< pv.force_file: the CSV of each table's load (PvLoads.H); empty: none
    std::string table_wind_file;   //!< pv.table_wind_file: the CSV of the wind at each table (PvTableWind.H); empty: none
    std::string porous_table;   //!< pv.porous_table: the coefficients of pv.type = porous (PvPorous.H)
    std::string theta_mode_name{"none"};   //!< pv.theta_mode (PvHeat.H)
    double theta_panel{0};   //!< pv.theta_panel (K), pv.theta_mode = fixed
    double poa_irradiance{0};   //!< pv.poa_irradiance (W/m^2), energy_balance
    double absorptance{0};   //!< pv.absorptance, energy_balance
    double efficiency{0};    //!< pv.efficiency, energy_balance
    double emissivity{0};    //!< pv.emissivity, energy_balance
    double air_density{1.225};   //!< pv.air_density (kg/m^3): rho in rho c_p of the panels' heat
    double sun_zenith{0};        //!< pv.sun_zenith (deg): the sun's zenith angle of the ground's shadow (GroundHeatFlux.H)
    double sun_azimuth{0};       //!< pv.sun_azimuth (deg, clockwise from north): the sun's direction
    double shaded_heat_flux{0};  //!< pv.shaded_heat_flux (K m/s): the shaded ground's kinematic heat flux
    //! vapour.shaded_ground_flux is given (Vapour.H): the sun's position then serves the ground's vapour flux, and
    //! pv.shaded_heat_flux is not required with it. Set by read_pv_options.
    bool vapour_shadow{false};
    //! The sun's position is given (pv.sun_zenith; check_pv_options requires pv.sun_azimuth with it).
    [[nodiscard]] bool sun () const { return has("sun_zenith"); }
    //! The tables' shadow sets the ground's heat flux (pv.shaded_heat_flux given; check_pv_options requires the
    //! sun's position with it).
    [[nodiscard]] bool shadow () const { return has("shaded_heat_flux"); }
    std::array<double, 2> center{0, 0};
    std::vector<std::string> given;          //!< pv.* keys in the inputs
    std::vector<std::string> parse_errors;   //!< value counts, repeats, not numbers
    [[nodiscard]] bool active () const { return type != PvType::none; }
    //! The tables are resolved as thin plates (PvArray), or stand in a porous slab (PvPorous.H).
    [[nodiscard]] bool panels () const { return type == PvType::panels; }
    [[nodiscard]] bool porous () const { return type == PvType::porous; }
    //! pv.theta_mode (none for a name that check_pv_options refuses).
    [[nodiscard]] PvThetaMode theta_mode () const;
    [[nodiscard]] bool has (const std::string& key) const;
};

//! The largest pv.z0 (m): the wall law floors its distance at 10 z0, which must stay below the cells' half-thickness.
inline constexpr double kMaxPvZ0 = 0.1;
//! The largest pv.poa_irradiance (W/m^2): above the solar constant (1361 W/m^2) with ground reflection to the rear.
inline constexpr double kMaxPvIrradiance = 2000;

//! The keys of the pv namespace.
const std::vector<std::string>& pv_keys ();

//! Read pv.*. No range checks.
PvOptions read_pv_options ();

//! Range checks: one message per violation, each naming the input.
std::vector<std::string> check_pv_options (const PvOptions& opt);

//! One table in input terms: centre (x, y), azimuth and tilt (degrees), length, chord and clearance (m).
struct PvTable
{
    double x{0}, y{0}, azimuth{180}, tilt{0}, length{0}, chord{0}, clearance{0};
};

//! The tables of pv.layout = rows (opt checked).
std::vector<PvTable> pv_tables_from_rows (const PvOptions& opt);

//! The tables of a pv.file text (one per line). Errors name pv.file and the line, one per bad line.
std::vector<PvTable> parse_pv_tables (const std::string& text, const std::string& file, std::vector<std::string>& err);

//! The panel of a table (PvArray_K.H).
PvPanel make_pv_panel (const PvTable& t);

//! A level's panel geometry.
class PvArray
{
public:
    //! From the inputs (opt checked and active): the tables from the rows or from pv.file (read on the I/O
    //! rank), then build_from_tables.
    void build (const PvOptions& opt, const amrex::Geometry& geom, const amrex::MultiFab& z_nd,
                const amrex::BoxArray& cell_ba, const amrex::DistributionMapping& dm);

    //! From tables in memory. Aborts, naming where, on a table within one cell of a non-periodic lateral domain
    //! face or beyond it, on a table wider than a periodic domain, on boxes not spanning the column, on a panel
    //! reaching the top layer, and on two panels whose areas in one dual volume add to more than the face.
    void build_from_tables (const std::vector<PvTable>& tables, const std::string& where, const amrex::Geometry& geom,
                            const amrex::MultiFab& z_nd, const amrex::BoxArray& cell_ba,
                            const amrex::DistributionMapping& dm);

    [[nodiscard]] bool active () const { return m_active; }
    [[nodiscard]] const amrex::MultiFab& blocked (int d) const { return m_blocked[static_cast<std::size_t>(d)]; }
    [[nodiscard]] const amrex::MultiFab& face_fraction (int d) const { return m_fraction[static_cast<std::size_t>(d)]; }
    [[nodiscard]] const amrex::MultiFab& cells () const { return m_cells; }
    //! On each blocked face, the index (from 0) of the table whose panel cuts its link first in the run's list; -1 on
    //! the other faces. No ghost faces.
    [[nodiscard]] const amrex::MultiFab& face_table (int d) const { return m_face_table[static_cast<std::size_t>(d)]; }
    //! In each cell with a panel, the index of the table with the largest area in it (that of cells()' normal); -1
    //! elsewhere. One ghost layer, as cells().
    [[nodiscard]] const amrex::MultiFab& cell_table () const { return m_cell_table; }
    //! The tables' panels (table i at index i, without periodic images).
    [[nodiscard]] const std::vector<PvPanel>& panels () const { return m_panels; }
    [[nodiscard]] int table_count () const { return m_ntables; }
    //! The tables' total area (m^2, from the inputs).
    [[nodiscard]] double table_area () const { return m_table_area; }
    //! The panels' area below the first cell centroids (m^2, in (x, y, eta)): it blocks no face. The log warns.
    [[nodiscard]] double area_below_first_centroid () const { return m_area_below; }

    //! The plotfile fields: pv_area (m^2), pv_count, pv_nx, pv_ny, pv_nz, pv_offset (m) and pv_blocked, the
    //! cell's blocked faces as bits (low x 1, high x 2, low y 4, high y 8, low z 16, high z 32).
    void plot_fields (amrex::MultiFab& out, std::vector<std::string>& names) const;

    //! <dir>/PvArray with the inputs' hash (hash_inputs), when active (I/O rank; collective).
    void write_checkpoint (const std::string& dir, const std::string& hash) const;
    //! The same record for a run whose tables are not resolved (pv.type = porous): hash not empty. Collective.
    static void write_record (const std::string& dir, const std::string& hash);
    //! Refuses (abort naming io.restart) a restart whose checkpoint dir holds another hash than hash (empty without
    //! panels), a hash when hash is empty, or none when it is not.
    static void check_restart (const std::string& dir, const std::string& hash);
    //! The SHA-256 of the panels' geometry: the layout's inputs (pv.file's contents with pv.layout = file). pv.z0 and
    //! the heat inputs (model coefficients, refused without a stage), pv.force_file and pv.table_wind_file (output), and
    //! pv.pitch where no row uses it, are left out. Empty when opt is not active. Collective (pv.file is read on the I/O rank).
    static std::string hash_inputs (const PvOptions& opt);

    //! The log line: tables, their area against the cells' sum, blocked faces per direction.
    [[nodiscard]] std::string summary (const amrex::Geometry& geom) const;

private:
    bool m_active{false};
    int m_ntables{0};
    double m_table_area{0};
    double m_area_below{0};
    std::array<amrex::MultiFab, 3> m_blocked;
    std::array<amrex::MultiFab, 3> m_fraction;
    std::array<amrex::MultiFab, 3> m_face_table;
    amrex::MultiFab m_cells;
    amrex::MultiFab m_cell_table;
    std::vector<PvPanel> m_panels;
};

} // namespace steer

#endif
