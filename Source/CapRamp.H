#ifndef STEER_CAPRAMP_H_
#define STEER_CAPRAMP_H_

// A realizability constant that depends on the strain (turb.realizability_low = C_low > 0), for separated lees:
//
//   nu_t <= C_r(x) k / S,   C_r(x) = C_r - (C_r - C_low) s((x - x_1) / (x_2 - x_1)),   s(t) = t^2 (3 - 2 t),
//
// with C_r = turb.realizability, x_1 = turb.realizability_ramp_start, x_2 = turb.realizability_ramp_end and
// x = P / eps the ratio of the closure's shear production to its dissipation, both with the uncapped nu_t at the
// cell's k. Up to x_1 the cap is that of turb.realizability bit for bit (the factor is exactly 1); from x_2 on it is
// C_low k / S. In neutral flow x = L^2 S^2 / (Cmu0^2 k): 1 where production balances dissipation, above it in the
// shear layer that leaves a crest.
//
// One equilibrium. A neutral layer whose capped production balances its dissipation, C_r(x) k S = eps, has
// C_r(x) sqrt(x) = Cmu0^2. check_cap_ramp refuses a ramp with a solution at or beyond x_1: flat ground then has a
// second steady state and the answer depends on the first guess, or (C_r well below Cmu0^2) its only state lies on
// the ramp. x_2 > (Cmu0^2 / C_low)^2 is necessary (1.53 for C_low = 0.25), not sufficient: the ramp can dip below
// Cmu0^2 between its ends. The check is for neutral air; stratified layers need a margin (docs/turbulence_model.rst).

#include <AMReX_Algorithm.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_REAL.H>

#include <algorithm>
#include <cmath>

namespace steer::cap_ramp {

//! C_r(x) / C_r and its derivative in x.
struct Factor
{
    amrex::Real f, dfdx;
};

//! drop = 1 - C_low / C_r, x1 the start and inv_dx = 1 / (x_2 - x_1). f is exactly 1 (and dfdx 0) for x <= x1.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Factor factor (amrex::Real x, amrex::Real drop, amrex::Real x1, amrex::Real inv_dx) noexcept
{
    const amrex::Real t = amrex::min(amrex::max((x - x1) * inv_dx, amrex::Real(0)), amrex::Real(1));
    return {amrex::Real(1) - drop * t * t * (amrex::Real(3) - amrex::Real(2) * t),
            -drop * amrex::Real(6) * t * (amrex::Real(1) - t) * inv_dx};
}

//! The smallest C_r(x) sqrt(x) for x >= x1 (host, double): the ramp leaves a neutral layer's equilibrium alone if it exceeds Cmu0^2.
//! Beyond x2 it grows with x, so the ramp and its ends are enough.
inline double least_equilibrium (double cr, double low, double x1, double x2) noexcept
{
    const int n = 1000;
    double least = cr * std::sqrt(x1);
    for (int i = 1; i <= n; ++i) {
        const double t = double(i) / n;
        least = std::min(least, (cr - (cr - low) * t * t * (3 - 2 * t)) * std::sqrt(x1 + t * (x2 - x1)));
    }
    return least;
}

} // namespace steer::cap_ramp

#endif
