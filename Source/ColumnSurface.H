#ifndef STEER_COLUMN_SURFACE_H
#define STEER_COLUMN_SURFACE_H

// The column first guess's surface (ColumnGuess.H): Monin-Obukhov similarity at the first cell for a surface
// temperature, a heat flux or an Obukhov length, and the wall gradients the column's closure takes on the ground face.
// Host code in double precision; the psi and phi functions are StabilityFunctions.H's, in amrex::Real.

#include "StabilityFunctions.H"

namespace steer {

//! Businger-Dyer's stable side has a MOST root only for a bulk Richardson number below 1/beta = 0.2
//! (zeta = Rib ln / (1 - 5 Rib)); the column's surface holds it at this value, zeta = 3.8 ln((z1 + z0)/z0).
constexpr double kRibMaxBusingerDyer = 0.19;

//! MOST at the column's surface for a surface temperature theta_s, from the first cell's speed U1 and theta th1 at
//! height z1, as ERF's surface_temp (ERF_MOSTStress.H): the bulk Richardson number
//! Rib = z1 g (theta_1 - theta_s) / (U1^2 theta0), held in [rib_min, rib_max] (init.column_rib_min, _max; and at
//! most kRibMaxBusingerDyer with Businger-Dyer), gives zeta = z1/L from zeta = Rib (ln - psi_m)^2 / (ln - psi_h)
//! (ln = ln((z1 + z0)/z0), zeta as the 3-D wall model's d/L, clamped to [-100, 100]), solved by ERF's fixed point
//! under-relaxed by a half from the zeta of invL on entry (the previous step's) until the step is within
//! 1e-10 max(1, |zeta|), or (single precision only) until it cycles: within 64 amrex::Real roundings of |zeta|,
//! not shrinking for 50 passes and changing sign in at least 25 of them (ZetaStop, ColumnSurface.cpp). Then
//! u* = kappa U1 / (ln - psi_m) (above 1e-3 m/s), theta* = kappa (theta_1 - theta_s) / (ln - psi_h), q = -u* theta*,
//! 1/L = zeta/z1, and the transfer coefficient ch = kappa u* / (ln - psi_h) (q = -ch (theta_1 - theta_s)). The psi
//! functions are ERF's Businger-Dyer forms, or QNSE's on the stable side (qnse, StabilityFunctions.H); the denominators
//! are kept above the wall law's floor m (min(ln, 1), or 1 with bc.surface_denominator_floor = one). False when the
//! fixed point does not converge in 20000 passes or zeta reaches the clamp.
bool column_surface_most (double kappa, double z0, double z1, double U1, double th1, double theta_s, double grav,
                          double theta0, double den_floor, bool qnse, const StableCoefficients& sc, double rib_min,
                          double rib_max, double& ustar, double& thstar, double& qs, double& invL, double& ch);

//! MOST at the column's surface for a given kinematic heat flux qs (K m/s, upward > 0), the time-marching column's
//! heat_flux surface (ERF's surface_flux, ERF_MOSTStress.H): zeta = z1/L = -kappa g qs z1 / (theta0 u*^3) with
//! u* = kappa U1 / (ln - psi_m(zeta)) (above 1e-3 m/s; the denominator above the wall law's floor, as
//! column_surface_most), solved by the fixed point under-relaxed by a half from the zeta of invL on entry, to the
//! stop of column_surface_most (zeta clamped to [-100, 100]), and once more from zeta = 0 when that fails (a seed
//! above the upper stable root). Then theta* = -qs/u* and 1/L = zeta/z1. False when the fixed point does not
//! converge in 20000 passes or zeta reaches the clamp (a downward flux too large for the wind has no root).
bool column_surface_most_flux (double kappa, double z0, double z1, double U1, double qs, double grav, double theta0,
                               double den_floor, bool qnse, const StableCoefficients& sc, double& ustar, double& thstar,
                               double& invL);

//! MOST at the column's surface for a given Obukhov length (invL = 1/L, non-zero), the time-marching column's mol
//! surface (amrTerrain's most_given_L; the 3-D surface's heat flux is then the column's): zeta = z1/L,
//! u* = kappa U1 / (ln - psi_m(zeta)) (above 1e-3 m/s; the denominator above the wall law's floor, as
//! column_surface_most), theta* = u*^2 theta0 / (kappa g L) and q = -u* theta* (L = -u*^3 theta0 / (kappa g q)), closed
//! form. False when |zeta| >= 100 (beyond the clamp of the other surfaces; ustar, thstar, qs untouched).
bool column_surface_most_length (double kappa, double z0, double z1, double U1, double invL, double grav, double theta0,
                                 double den_floor, bool qnse, const StableCoefficients& sc, double& ustar, double& thstar,
                                 double& qs);

//! MOST's gradients at the first centre, a distance d above the ground, as the 3-D ground fill's (BoundaryConditions.cpp):
//! dU/dz = u* phi_m(zeta) / (kappa (d + z0)) and dtheta/dz = theta* phi_h(zeta) / (kappa (d + z0)), zeta = d / L clamped
//! to [-100, 100], with the stable side sc (StabilityFunctions.H most_phi; the default Businger-Dyer). The column's
//! closure takes them on the wall face.
void column_wall_gradients (double ustar, double thstar, double invL, double d, double z0, double kappa, double& dUdz,
                            double& dthdz, const StableCoefficients& sc = {});

} // namespace steer

#endif
