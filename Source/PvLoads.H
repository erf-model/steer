#ifndef STEER_PV_LOADS_H_
#define STEER_PV_LOADS_H_

// The load of the air on each PV table (docs/pv_arrays.rst), summed as the buildings' force (BuildingLoads.H):
//
//   F_c(t) = - sum over the blocked c-faces f cut by table t of R_c(f) V(f)
//            + sum over every c-face f of S_c(f) V(f), each cell's part to that cell's table,
//
// R_c the residual of momentum component c per unit volume with the panels' rows and wall stress left out
// (ResidualInputs::pv_loads), S_c the wall stress's sink on the face (PvForcing::add_sink, r h (u_c - n_c (n . U))
// from each of its two cells, h the face's weight in that cell: 0 on a blocked face and on the ground's w, so the
// load counts the stress the solve applies; each part goes to the table with the largest area in its cell,
// PvArray::cell_table), and V(f)
// the face's control volume, J_f dx dy dzeta with J_f the mean of its two cells' detJ. On a blocked face u_c = 0,
// so -R_c V is the force that holds it, the pressure jump across the panel and the shear left in the face's control
// volume; S_c V is the stress the panel takes from the fluid around it. F is kinematic (per unit density, m^4/s^2).
//
// The moment about the table's axis (its row axis a through its centre b, in (x, y, eta)):
//   M(t) = sum over the same faces of a . ((x_f - b) x F_f),
// x_f the face's centre in (x, y, eta), x_f - b taken to the nearest periodic image. A face counts once where two
// boxes share it. The sums use atomics and per-rank partial sums: the last bits can differ between rank counts (and
// between runs on a GPU).
//
// The drag is the horizontal load along the run's mean wind e_U (the mean of u over the x-faces and of v over the
// y-faces, each face once), and the lift the vertical load F_z.
//
// pv.force_file: a CSV with the header "table,x,y,Fx,Fy,Fz,drag,lift,moment" and one row per table at the end of a
// steady run (x, y the table's centre, m; table numbered from 1 as in the inputs). With pv.theta_mode other than none
// two columns follow, "theta_panel,heat": the table's mean panel temperature (K) and its heat into the air (W,
// PvHeat::table_heat).

#include "Mesh.H"
#include "PvForcing.H"
#include "PvHeat.H"
#include "Residual.H"
#include "State.H"

#include <AMReX_Geometry.H>

#include <array>
#include <string>
#include <vector>

namespace steer {

//! One table's load.
struct PvTableLoad
{
    double F[3]{0, 0, 0};   //!< m^4/s^2
    double moment{0};       //!< m^5/s^2, about the table's axis, positive by the right hand along a
};

//! Each table's F and M from R (the residual with in.pv_loads = true) and the state's velocity q (for the stress).
//! Collective.
std::vector<PvTableLoad> pv_table_loads (const PvForcing& f, const Mesh& mesh, const amrex::Geometry& geom,
                                         const amrex::MultiFab& z_nd, const ResidualFields& R, const State& q);

//! The run's mean horizontal wind direction (unit vector; (1, 0) at rest). Collective.
std::array<double, 2> pv_mean_wind_direction (const State& q, const amrex::Geometry& geom);

//! The load file of a run (pv.force_file).
class PvLoads
{
public:
    explicit PvLoads (std::string file) : m_file(std::move(file)) {}
    [[nodiscard]] const std::string& file () const { return m_file; }
    //! Replace the file with its header (I/O rank; collective), before the solve: a path that cannot be written stops
    //! the run there (FileOpenFailed).
    void open (bool heat = false) const;
    //! The loads at state q, whose ghost cells the caller has filled: the residual with in.pv_loads = true, in.time =
    //! null and without the nests' sources. Collective.
    std::vector<PvTableLoad> evaluate (const State& q, ResidualInputs in, const Mesh& mesh, const amrex::Geometry& geom,
                                       const PvForcing& f);
    //! Write the file (I/O rank; replaces any file): one row per table. e: the drag's direction. Aborts
    //! (FileOpenFailed) when it cannot be written.
    //! heat (not null): the theta_panel and heat columns, one entry per table.
    void write (const std::vector<PvTableLoad>& loads, const std::vector<PvPanel>& panels, const std::array<double, 2>& e,
                const std::vector<PvTableHeat>* heat = nullptr) const;

private:
    std::string m_file;
    ResidualFields m_R;
    ResidualWorkspace m_ws;
};

} // namespace steer

#endif
