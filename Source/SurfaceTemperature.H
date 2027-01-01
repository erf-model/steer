#ifndef STEER_SURFACETEMPERATURE_H_
#define STEER_SURFACETEMPERATURE_H_

// The wall model with a given ground temperature (bc.surface_stability = surface_temperature).
//
// The ground's potential temperature theta_s is given (bc.surface_temperature, or per column from
// bc.surface_temperature_file). With the air's theta_a and wind U at the reference point, a normal distance d
// above the ground, MOST gives
//
//   u*     = kappa U / D_m,                      D_m = max(ln((d + z0)/z0) - psi_m(zeta), m),
//   theta* = kappa (theta_a - theta_s) / D_h,    D_h = max(ln((d + z0)/z0) - psi_h(zeta), m),
//   zeta   = d / L = kappa g d theta* / (theta_0 u*^2),
//
// with m the floor of bc.surface_denominator_floor and the roughness of heat equal to that of momentum (z0).
// Eliminating u* and theta*,
//
//   zeta D_h(zeta) = Ri_b D_m(zeta)^2,           Ri_b = g d (theta_a - theta_s) / (theta_0 U^2),
//
// one equation for zeta with the bulk Richardson number Ri_b as its datum. The kinematic heat flux that the
// ground then exchanges is q = -u* theta* (K m/s, upward > 0).
//
// Unlike a given flux, a given temperature difference has a root for every wind: as the wind falls, Ri_b grows,
// u* and the flux fall with it, and nothing runs away. With Businger-Dyer's stable side
// (psi_m = psi_h = -5 zeta) and the floor not binding, zeta = Ri_b lz / (1 - 5 Ri_b), lz = ln((d + z0)/z0): no
// root at or above Ri_b = 0.2, the critical bulk Richardson number. zeta takes its bound of 100 from
// Ri_b = 100 / (lz + 500), just below it, where u* is kappa U / (lz + 500), a ground nearly cut off from the wind;
// u* is continuous in Ri_b there (it falls linearly, kappa U (1 - 5 Ri_b) / lz, to that value). With QNSE the logarithmic psi leaves a root for
// every Ri_b; it passes the bound of 100 at a Ri_b of order 1 to 3 (100 / (lz + ((a - b)/b) ln(1 + 100 b)) with
// equal coefficients for momentum and heat), and the column takes the bound from there. zeta D_h / D_m^2 rises with
// zeta, so the root is the only one, for Businger-Dyer, on the unstable side, and for QNSE with a_m <= 2 a_h (the
// options' check refuses other coefficients with a given ground temperature). On the unstable side the floor m of
// D_h is reached at low wind (psi_h passes lz - m), and the heat transfer coefficient q / (U dtheta) tends to
// kappa^2 / m^2 there.

#include "StabilityFunctions.H"

#include <AMReX_Extension.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_REAL.H>

#include <cmath>
#include <limits>

namespace steer {

//! H(zeta) = zeta D_h(zeta) - Ri_b D_m(zeta)^2, whose root is the column's z/L.
template <bool QNSE>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real most_bulk_residual (amrex::Real zeta, amrex::Real rib, amrex::Real lz, amrex::Real m,
                                const StableCoefficients& sc) noexcept
{
    const amrex::Real dm = amrex::max(lz - most_psi_m<QNSE>(zeta, sc), m);
    const amrex::Real dh = amrex::max(lz - most_psi_h<QNSE>(zeta, sc), m);
    return zeta * dh - rib * dm * dm;
}

//! z/L of a column with the bulk Richardson number rib, in [-100, 100] (the kernels' bound on z/L): the root of
//! most_bulk_residual on the side of rib's sign, by bisection to round-off; 0 for rib = 0; the bound where the
//! residual has no sign change before it (a stable Ri_b at or above the critical one, or strong convection at
//! low wind). H(0) = -Ri_b lz^2 has the sign opposite to rib's, so the bracket is [0, bound].
template <bool QNSE>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real most_zeta_bulk (amrex::Real rib, amrex::Real lz, amrex::Real m, const StableCoefficients& sc) noexcept
{
    const amrex::Real zlim = 100;
    if (rib == 0) { return 0; }
    const amrex::Real sgn = (rib > 0) ? amrex::Real(1) : -amrex::Real(1);
    // In the variable s = |zeta|: G(s) = sgn H(sgn s), G(0) < 0.
    if (sgn * most_bulk_residual<QNSE>(sgn * zlim, rib, lz, m, sc) <= 0) { return sgn * zlim; }
    amrex::Real lo = 0, hi = zlim;
    const amrex::Real eps = std::numeric_limits<amrex::Real>::epsilon();
    for (int n = 0; n < 200; ++n) {
        const amrex::Real mid = amrex::Real(0.5) * (lo + hi);
        if (!(mid > lo && mid < hi)) { break; }
        if (sgn * most_bulk_residual<QNSE>(sgn * mid, rib, lz, m, sc) < 0) { lo = mid; } else { hi = mid; }
        if (hi - lo <= amrex::Real(2) * eps * hi) { break; }
    }
    return sgn * amrex::Real(0.5) * (lo + hi);
}

} // namespace steer

#endif
