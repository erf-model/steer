#ifndef STEER_PV_TABLE_WIND_H_
#define STEER_PV_TABLE_WIND_H_

// The wind and k at every PV table at the end of a steady run (pv.table_wind_file; docs/pv_arrays.rst, Wind at every
// table), for resolved panels (PvArray.H) and for the porous array (PvPorous.H), whose tables are those of
// pv.layout = rows. A CSV with one row per table, in the order of the inputs:
//
//   table,x,y,speed,direction,k,un2,k_slab
//
// speed, direction, k: at the table's centre (x, y) and its axis height above the local ground, linear between the
//   cell centres along x, y and the height. speed is horizontal (m/s); direction is where the wind blows to, degrees
//   counter-clockwise from x, as bc.inflow_direction. An axis below the first cell centre takes the first cell's
//   values, and a centre within half a cell of a side that is not periodic the last cell's before it. With resolved
//   panels this point is on the panel.
// un2, k_slab: means over the slab the table stands in: its low edge to its top edge, pv.pitch along the facing
//   direction and the table's length along the axis, both centred on the table. un2 = mean of |U| u_n, u_n the wind
//   against the direction of pv.azimuth, whatever the angle's sign: the UN2 of tools/pv_moment_table.py. Each cell counts with its volume inside the
//   slab. The slab is at least kPvPorousMinThickness chords thick, up from the low edge, as the porous array's.
//
// A periodic side wraps both; the part of a slab beyond a side that is not periodic is left out of its mean.

#include "PvArray_K.H"
#include "State.H"

#include <AMReX_Geometry.H>

#include <string>
#include <utility>
#include <vector>

namespace steer {

//! One table's wind.
struct PvTableWindRow
{
    double u{0}, v{0};      //!< the horizontal wind at the axis (m/s)
    double k{0};            //!< k at the axis (m^2/s^2)
    double un2{0};          //!< the slab's mean of |U| u_n (m^2/s^2)
    double k_slab{0};       //!< the slab's mean of k (m^2/s^2)
    bool below_first{false};    //!< the axis is below the first cell centre
    double inside{1};       //!< the share of the slab inside the domain
    [[nodiscard]] double speed () const;
    [[nodiscard]] double direction () const;   //!< degrees in (-180, 180]; 0 at rest
};

//! Each table's wind at q, its ghost cells filled. panels: the tables (without periodic images); pitch (m).
//! Collective.
std::vector<PvTableWindRow> pv_table_wind (const std::vector<PvPanel>& panels, double pitch, const amrex::Geometry& geom,
                                           const State& q);

//! The file.
class PvTableWind
{
public:
    explicit PvTableWind (std::string file) : m_file(std::move(file)) {}

    //! Starts the file with its header, so a path that cannot be written stops the run before the solve. Aborts on a
    //! table whose horizontal run is not below the pitch (pv.layout = file: check_pv_options cannot see it) and on a
    //! pitch above the domain's longer horizontal side (one row and pv.layout = file, where no row bounds it).
    void open (const std::vector<PvPanel>& panels, double pitch, const amrex::Geometry& geom) const;
    void write (const std::vector<PvTableWindRow>& rows, const std::vector<PvPanel>& panels) const;
    //! The log's lines: the ranges over the tables, and the tables whose axis or slab is not resolved.
    [[nodiscard]] std::string report (const std::vector<PvTableWindRow>& rows) const;
    [[nodiscard]] const std::string& file () const { return m_file; }

private:
    std::string m_file;
};

} // namespace steer

#endif
