#ifndef STEER_LONG_TAIL_H_
#define STEER_LONG_TAIL_H_

// Long-tail stable mixing (turb.long_tail_length): the stability functions of
// the ECMWF model (IFS documentation Cy48r1, Part IV,
// Eqs. 3.50, 3.52 and 3.53). With Ri = N^2 / S^2 and 1/l = 1/(kappa z) + 1/lambda,
//
//   K_m = l^2 S / (1 + 2 b Ri / sqrt(1 + d Ri)),
//   K_h = l^2 S / (1 + 2 b Ri sqrt(1 + d Ri)),      b = 5, d = 1,
//
// with S = sqrt(S2), S2 = 2 S_ij S_ij the closure's strain invariant, z = d + z0
// (the distance of the closure's geometric length kappa (d + z0)) and lambda the
// asymptotic length. In stable cells the k-L
// closure's nu_t and nu_t' are raised to at least K_m and K_h (raise() below).
// Unlike the k-L closure these do not vanish when k reaches its floor or at a
// critical Ri: f_m decays as Ri^(-1/2) and f_h as Ri^(-3/2). K_h <= K_m for
// every Ri >= 0, since sqrt(1 + Ri) >= 1 / sqrt(1 + Ri).
//
// The same functions as ERF's erf.rans_long_tail_length and kynema-sgf's
// KLAxell_coeffs.long_tail_length; written for STEER (not a copy).
//
// turb.long_tail_ri_onset = Ri_0 > 0 (the default 0.01) scales K_m and K_h by
// min(1, Ri / Ri_0), so the floor grows from 0 at a neutral cell instead of
// jumping to l^2 S at Ri = 0+. Without it a cell whose N^2 is rounding noise
// about 0 (a neutral layer, theta uniform to 1e-4 K) switches the floor on and
// off from one iteration to the next. Ri_0 = 0 is the ECMWF functions as they
// are, with that step at Ri = 0+.

#include <AMReX_Algorithm.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_REAL.H>

#include <cmath>
#include <limits>

namespace steer::long_tail {

//! The coefficients b and d of the ECMWF functions.
constexpr amrex::Real b = amrex::Real(5);
constexpr amrex::Real d = amrex::Real(1);

//! K_m and K_h (m^2/s).
struct Diffusivities
{
    amrex::Real Km{0};
    amrex::Real Kh{0};
};

//! K_m and K_h at one point; (0, 0) unless lambda > 0, N2 > 0, S2 > 0 and z > 0.
//! lambda: turb.long_tail_length (m); kappa: von Karman constant; z: the
//! closure's distance d + z0 (m), the one of its geometric length; N2: squared buoyancy frequency (1/s^2); S2 = 2 S_ij S_ij (1/s^2);
//! ri_onset: turb.long_tail_ri_onset (0: no ramp).
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Diffusivities diffusivities (amrex::Real lambda, amrex::Real kappa, amrex::Real z, amrex::Real N2, amrex::Real S2,
                             amrex::Real ri_onset) noexcept
{
    Diffusivities K;
    if (!(lambda > 0) || !(N2 > 0) || !(S2 > 0) || !(z > 0)) { return K; }
    const amrex::Real one(1), two(2);
    // Ri bounded at 1/epsilon: N2 / S2 overflows to inf for a subnormal S2, and inf / inf below would be
    // an invalid operation (f_m and f_h are about 0 there either way).
    const amrex::Real Ri = amrex::min(N2 / S2, one / std::numeric_limits<amrex::Real>::epsilon());
    const amrex::Real l = one / (one / (kappa * z) + one / lambda);
    const amrex::Real q = std::sqrt(one + d * Ri);
    // The onset ramp min(1, Ri / Ri_0) (1 without one; the divisor's floor only keeps the unused arm finite).
    const amrex::Real ramp = (ri_onset > 0)
        ? amrex::min(one, Ri / amrex::max(ri_onset, std::numeric_limits<amrex::Real>::min())) : one;
    const amrex::Real base = ramp * l * l * std::sqrt(S2);
    K.Km = base / (one + two * b * Ri / q);
    K.Kh = base / (one + two * b * Ri * q);
    return K;
}

//! The raised pair: nu_t >= K_m and nu_t' >= K_h, with nu_t' carried as the
//! ratio nu_t' / nu_t (the form the solvers relax and apply). nut: the
//! closure's nu_t (after the realizability cap); ratio: its nu_t' / nu_t.
struct Raised
{
    amrex::Real nut;
    amrex::Real ratio;
    bool km;   //!< K_m sets nu_t
    bool kh;   //!< K_h sets nu_t'
};

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Raised raise (amrex::Real nut, amrex::Real ratio, const Diffusivities& K) noexcept
{
    Raised r;
    r.km = K.Km > nut;
    r.kh = K.Kh > ratio * nut;
    r.nut = amrex::max(nut, K.Km);
    const amrex::Real g = amrex::max(ratio * nut, K.Kh);
    // Where neither K sets a value the pair is the closure's, bit for bit. nu_t > 0 wherever the closure
    // runs (k floored above 0); the floor on the divisor only keeps the unused arm finite.
    r.ratio = (r.km || r.kh) ? g / amrex::max(r.nut, std::numeric_limits<amrex::Real>::min()) : ratio;
    return r;
}

} // namespace steer::long_tail

#endif
