#ifndef STEER_MAST_RELAXATION_H
#define STEER_MAST_RELAXATION_H
// Relaxation of the wind towards measured profiles near their stations (mast.*, docs/mast_relaxation.rst), after the
// met-mast forcing of AMR-Wind (MetMastForcing): its weight and time scale, here with profiles and several stations.
//
// Each station s has a place (x_s, y_s) and u and v at heights z_1 < ... < z_N above the ground. At a point with the
// height h above its own ground and the horizontal distance r_s to the station:
//
//   w_s = exp( -1/4 [ r_s^2 / R_h^2 + d_s^2 / R_z^2 ] ),   d_s = max(z_1 - h, h - z_N, 0),
//   t_s = the profile at h, linear between its heights, the end value outside them,
//   c   = min(1, sum_s w_s) / tau,   t = sum_s w_s t_s / sum_s w_s,
//   R_u += c (u - t_u),   R_v += c (v - t_v)
//
// tau = mast.time_scale, R_h = mast.horizontal_radius, R_z = mast.vertical_radius. A station whose bracket [ ] is above
// kCutoff has no weight. In a periodic direction r_s is the distance to the nearest image of the station. w, theta and
// k are not relaxed. Implicit side: c does not depend on the wind, so the u and v rows' a_P gains c, the exact
// derivative.
//
// The points do not move in a steady run, so c and t are evaluated once per level, on the u and v faces.
#include "State.H"

#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>

#include <array>
#include <string>
#include <vector>

namespace steer {

struct ResidualFields;

namespace mast {

//! r^2/R_h^2 + d^2/R_z^2 above which a station has no weight: exp(-9), 1.2e-4 of the rate.
inline constexpr double kCutoff = 36.0;
inline constexpr int kMaxStations = 100;

//! One station's profile.
struct Station
{
    std::string file;
    double x{0}, y{0};
    std::vector<double> z, u, v;
};

//! Reads a file: "x y" (m, the run's coordinates), then "z u v" (m above ground, m/s) per height, lowest first;
//! # starts a comment. Aborts, naming mast.profile_files and the line, on what it cannot use.
[[nodiscard]] Station read_station (const std::string& file);
//! The same from the file's text (file: its name in messages).
[[nodiscard]] Station parse_station (const std::string& file, const std::string& text);
//! Stations outside the domain (x and y between prob_lo and prob_hi), and two at one place.
[[nodiscard]] std::vector<std::string> check_places (const std::vector<Station>& stations, const amrex::Array<amrex::Real, 3>& prob_lo,
                                                     const amrex::Array<amrex::Real, 3>& prob_hi);

} // namespace mast

struct MastRelaxationOptions
{
    std::vector<std::string> files;      //!< mast.profile_files; empty: off
    amrex::Real time_scale{30};          //!< mast.time_scale (s)
    amrex::Real horizontal_radius{500};  //!< mast.horizontal_radius (m)
    amrex::Real vertical_radius{25};     //!< mast.vertical_radius (m)
    std::vector<std::string> given;      //!< the keys in the deck
    std::vector<mast::Station> stations; //!< read from the files (read_stations)

    [[nodiscard]] bool active () const { return !files.empty(); }
};

//! What the options are checked against.
struct MastRelaxationFacts
{
    bool solve{true};            //!< a stage runs
    bool unsteady{false};        //!< steady.stage = unsteady
    bool nests{false};           //!< nest.names
    bool ground_immersed{false};
    std::string representation;  //!< terrain.representation
};

[[nodiscard]] MastRelaxationOptions read_mast_options ();
//! One message per fault, each naming its key.
//! Reads opt.files into opt.stations.
void read_stations (MastRelaxationOptions& opt);
[[nodiscard]] std::vector<std::string> check_mast_options (const MastRelaxationOptions& opt, const MastRelaxationFacts& facts);

//! The rate c and the target t of one level's u and v points.
class MastRelaxation
{
public:
    //! Fills the fields from opt.stations. z_nd: the level's node heights; ba, dm: its cells' layout.
    void define (const MastRelaxationOptions& opt, const amrex::Geometry& geom, const amrex::MultiFab& z_nd,
                 const amrex::BoxArray& ba, const amrex::DistributionMapping& dm);
    //! Logs each station with its largest weight on this level, each line after label. Aborts when a station has no
    //! weight at any point of the finest level; a coarser level may miss one.
    void report (const MastRelaxationOptions& opt, const std::string& label, bool finest) const;

    [[nodiscard]] bool active () const { return !m_field[0].empty(); }
    //! R += c (q - t) for u and v (valid points).
    void add (const State& q, ResidualFields& R) const;
    //! a_P += c for the u rows (d = 0) or the v rows (d = 1).
    void add_to_implicit (int d, amrex::MultiFab& A) const;
    //! Component 0 the rate (1/s), component 1 the target (m/s), on the u (d = 0) or v (d = 1) points.
    [[nodiscard]] const amrex::MultiFab& field (int d) const { return m_field[static_cast<std::size_t>(d)]; }
    //! The largest weight (at most 1) of station s over the level's u and v points.
    [[nodiscard]] amrex::Real largest_weight (std::size_t s) const { return m_largest[s]; }

private:
    std::array<amrex::MultiFab, 2> m_field;
    std::vector<amrex::Real> m_largest;
    amrex::Real m_lowest{0};   //!< the lowest u or v point's height above its ground (m)
};

} // namespace steer

#endif
