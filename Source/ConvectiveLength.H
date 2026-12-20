#ifndef STEER_CONVECTIVE_LENGTH_H
#define STEER_CONVECTIVE_LENGTH_H

// The mixing length of a convective boundary layer whose depth is given
// (turb.convective, with turb.convective_zi_file).
//
// With theta held (simplec.theta = frozen) the k-L closure has no way to learn
// the depth of a convective layer: its geometric length is capped at
// turb.max_geom_lscale, 100 m by default, whatever the layer's depth z_i. Here
// z_i is an input, a map of "x y z_i" points (m, above the ground), and in the
// columns where the ground's heat flux q is upward the cap follows it.
//
//   zi_fraction   the cap is max(turb.max_geom_lscale, f z_i), f =
//                 turb.convective_fraction, at every height of the column. The
//                 closure's harmonic form l_g = l_max kappa z / (l_max + kappa z)
//                 is kept.
//
//   zi_balance    below z_i the eddy viscosity of a convective layer (Troen
//                 and Mahrt 1986, Eqs. 6 to 8 with p = 2, without u_* in the
//                 velocity scale; epsilon = 0.1),
//                     K(z) = kappa w_s z (1 - z/z_i)^2,
//                     w_s^3 = c_1 w_*^3,   w_*^3 = (g/theta_0) q z_i,
//                 c_1 = 7 epsilon kappa by default, or turb.convective_c1 (0.6
//                 in Holtslag and Boville 1993, Eq. A11),
//                 is what the closure returns when k is in balance with the
//                 buoyant production B(z) = (w_*^3/z_i)(1 - 1.2 z/z_i): with
//                 eps = Cmu0^3 k^(3/2)/L and K = c sqrt(k) L (c =
//                 turb.convective_cmu, the closure's c_mu in the layer),
//                     L = ((Cmu0/c) K / B^(1/3))^(3/4),
//                 B floored at a tenth of its surface value in L (B itself
//                 reaches 0 at z = z_i/1.2). The geometric length is then
//                 min(kappa z, L), never below the capped length without the
//                 option, and B is added to the production of k. With theta
//                 held the closure's own buoyant production is that of the
//                 held profile, which is near zero in a mixed layer; B stands
//                 in for the flux the profile does not show.
//
// Columns with q <= 0 or z_i <= 0 keep turb.max_geom_lscale and gain no
// production, as do the cells at and above z_i with zi_balance.

#include "Closure.H"

#include <AMReX_GpuQualifiers.H>
#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>

#include <cmath>
#include <string>
#include <vector>

namespace steer::convective {

//! B's floor in the length of zi_balance, as a share of B at the ground.
inline constexpr amrex::Real kProductionFloor = amrex::Real(0.1);
//! epsilon of Troen and Mahrt (1986): the surface layer's share of the layer's depth, in w_s^3 = 7 epsilon kappa w_*^3.
inline constexpr amrex::Real kSurfaceLayerShare = amrex::Real(0.1);
//! A cap that leaves the geometric length at kappa z.
inline constexpr amrex::Real kNoCap = amrex::Real(1.0e30);

//! zi_fraction: the length cap (m) of a column with q > 0 and zi > 0.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real fraction_cap (amrex::Real l0, amrex::Real fraction, amrex::Real zi) noexcept
{
    return amrex::max(l0, fraction * zi);
}

//! zi_balance at a height z in (0, zi): the cap (m) and the added production of k (m^2/s^3).
struct Balance
{
    amrex::Real cap;
    amrex::Real production;
};

//! turb.convective_c1 = 0: c_1 = 7 epsilon kappa (Troen and Mahrt 1986); otherwise the value given.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real velocity_scale_c1 (amrex::Real given, amrex::Real kappa) noexcept
{
    return given > 0 ? given : 7 * kSurfaceLayerShare * kappa;
}

//! l0: turb.max_geom_lscale; g_theta: g/theta_0; cratio: Cmu0 / turb.convective_cmu; c1: w_s^3 = c1 w_*^3
//! (velocity_scale_c1). The cap is the one that
//! makes the closure's harmonic length l_max kappa z / (l_max + kappa z) equal to
//! max(l0 kappa z / (l0 + kappa z), min(kappa z, L)); kNoCap where that is kappa z.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Balance balance (amrex::Real z, amrex::Real zi, amrex::Real q, amrex::Real g_theta, amrex::Real kappa, amrex::Real cratio,
                 amrex::Real l0, amrex::Real c1) noexcept
{
    const amrex::Real zeta = z / zi;
    const amrex::Real wstar3 = g_theta * q * zi;
    // A flux so small that w_*^3 underflows to 0 (K / B^(1/3) would be 0/0): the column is left as it is.
    if (!(wstar3 > 0)) { return Balance{l0, amrex::Real(0)}; }
    const amrex::Real ws = std::cbrt(c1 * wstar3);
    const amrex::Real K = kappa * ws * z * (1 - zeta) * (1 - zeta);
    const amrex::Real shape = 1 - amrex::Real(1.2) * zeta;
    // A local copy: amrex::max takes references, and a namespace constant bound to one is not usable in device code.
    const amrex::Real floor = kProductionFloor;
    const amrex::Real Bl = wstar3 / zi * amrex::max(shape, floor);
    const amrex::Real L = std::pow(cratio * K / std::cbrt(Bl), amrex::Real(0.75));
    const amrex::Real kz = kappa * z;
    const amrex::Real target = amrex::max(l0 * kz / (l0 + kz), amrex::min(kz, L));
    Balance b;
    b.cap = (target < kz * (1 - amrex::Real(1.0e-6))) ? target * kz / (kz - target) : kNoCap;
    b.production = wstar3 / zi * amrex::max(shape, amrex::Real(0));
    return b;
}

//! What the level needs besides the closure's options.
struct LevelInputs
{
    amrex::Real g_theta{0};                          //!< g / theta_0 (1/(K) m/s^2)
    amrex::Real heat_flux{0};                        //!< the uniform ground flux (K m/s), without a map
    const amrex::MultiFab* heat_flux_map{nullptr};   //!< the ground's flux map (ground slab), or null
    int idw_neighbors{4};                            //!< terrain.idw_neighbors
    double idw_power{2};                             //!< terrain.idw_power
};

//! The largest z_i a map may hold (m).
inline constexpr double kMaxZi = 2.0e4;

//! What the rest of the deck says, for check_setup.
struct SetupFacts
{
    ConvectiveMode mode{ConvectiveMode::none};
    bool heat_flux_surface{false};   //!< bc.zlo = surface_layer with bc.surface_stability = heat_flux
    bool theta_frozen{false};        //!< simplec.theta = frozen
    amrex::Real gravity{0};          //!< forcing.gravity
};

//! What turb.convective needs from the rest of the deck, one message per problem, each naming the option and its
//! mode. Nothing with turb.convective = none.
std::vector<std::string> check_setup (const SetupFacts& f);

} // namespace steer::convective

namespace steer {

//! A level's length cap and added production (turb.convective). It owns its fields; the closure takes pointers to
//! them (Closure::set_convective), so it must outlive the closure's use.
class ConvectiveLength
{
public:
    //! Reads turb.convective_zi_file on the level and fills the fields from the wall distance dist (one lateral
    //! ghost ring filled). Aborts, naming the file's key, on a bad map (GroundHeatFlux.H's reader).
    void define (const ClosureOptions& opt, const convective::LevelInputs& in, const amrex::Geometry& geom,
                 const amrex::BoxArray& ba, const amrex::DistributionMapping& dm, const amrex::MultiFab& dist);

    [[nodiscard]] bool active () const { return !m_cap.empty(); }
    //! The cap (m), valid cells and one lateral ghost ring.
    [[nodiscard]] const amrex::MultiFab& cap () const { return m_cap; }
    //! The added production of k (m^2/s^3), valid cells; null with zi_fraction.
    [[nodiscard]] const amrex::MultiFab* production () const { return m_production.empty() ? nullptr : &m_production; }
    //! z_i on the ground slab (m).
    [[nodiscard]] const amrex::MultiFab& zi () const { return m_zi; }
    //! One line for the log: the ranges of the cap, of the production and of z_i, and the share of columns changed.
    [[nodiscard]] std::string summary () const;

private:
    amrex::MultiFab m_zi, m_q, m_cap, m_production;
    amrex::Real m_l0{0};
};

//! zi_fraction's cap on the cells of cap (grown laterally by its ghosts): the columns with q > 0 (zi <= 0 gives l0).
void fill_fraction_cap (const amrex::MultiFab& zi, const amrex::MultiFab& q, amrex::Real l0, amrex::Real fraction,
                        int klo, amrex::MultiFab& cap);
//! zi_balance's cap (grown laterally by its ghosts) and production (valid cells) below zi in the same columns.
void fill_balance (const amrex::MultiFab& zi, const amrex::MultiFab& q, const amrex::MultiFab& dist, amrex::Real l0,
                   amrex::Real g_theta, amrex::Real kappa, amrex::Real cratio, amrex::Real c1, int klo, amrex::MultiFab& cap,
                   amrex::MultiFab& production);

} // namespace steer

#endif
