#ifndef STEER_STABILITYFUNCTIONS_H_
#define STEER_STABILITYFUNCTIONS_H_

// MOST's stability functions of zeta = z/L, selected by bc.surface_stable_functions.
//
// Unstable side (zeta < 0): Businger-Dyer, ERF's similarity_funs (extern_erf/ERF_MOSTUtils.H), always.
// Stable side (zeta >= 0), one form with two coefficients per function:
//
//   phi(zeta) = (1 + a zeta) / (1 + b zeta),        psi(zeta) = -((a - b) / b) ln(1 + b zeta)   (b > 0),
//
// - businger_dyer (default): a = 5, b = 0, so phi = 1 + 5 zeta and psi = -5 zeta (the b -> 0 limit), ERF's
//   calc_phi_m/calc_psi_m (Dyer 1974);
// - qnse: the quasi-normal scale elimination functions (Sukoriansky, Galperin and Perov 2005), as ERF's
//   enable_qnse_stable_functions (ERF_ComputeDiffusivityYSUNew.cpp): a_m, b_m, a_h, b_h from
//   bc.surface_qnse_am, _bm, _ah, _bh, ERF's defaults 2.5, 0.2, 2.5, 0.2. phi tends to a/b = 12.5 for large
//   zeta (the turbulence is not cut off), where Businger-Dyer grows without bound.
//
// psi is the integral of (1 - phi(x))/x from 0 to zeta. The forms are branch-safe as most_phi's
// (SurfaceLayer.H): each arm of a select only sees an argument of its own sign, |zeta| forms rather than
// min/max, so neither the log nor ERF's square roots meet a negative argument in an arm that is not taken.

#include "ERF_MOSTUtils.H"

#include <AMReX.H>
#include <AMReX_Algorithm.H>
#include <AMReX_Extension.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_REAL.H>

#include <cmath>

namespace steer {

//! The stable-side coefficients: phi_m = (1 + am zeta)/(1 + bm zeta), phi_h = (1 + ah zeta)/(1 + bh zeta).
//! The defaults are Businger-Dyer's (b = 0).
struct StableCoefficients
{
    amrex::Real am{5}, bm{0}, ah{5}, bh{0};
};

//! phi_m and phi_h of zeta with the given stable side (Businger-Dyer unstable side).
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void most_phi (amrex::Real zeta, const StableCoefficients& c, amrex::Real& phi_m, amrex::Real& phi_h) noexcept
{
    const amrex::Real one = 1, gamma = 16;   // Dyer 1974, ERF's value
    const amrex::Real az = std::abs(zeta);
    const amrex::Real zs = amrex::Real(0.5) * (az + zeta);   // max(zeta, 0)
    const amrex::Real zu = amrex::Real(0.5) * (zeta - az);   // min(zeta, 0)
    const amrex::Real r = std::sqrt(one - gamma * zu);       // >= 1
    phi_m = (one + c.am * zs) / (one + c.bm * zs) + (one / std::sqrt(r) - one);
    phi_h = (one + c.ah * zs) / (one + c.bh * zs) + (one / r - one);
}

//! The stable psi of one function, -((a - b)/b) ln(1 + b zeta_s), zeta_s >= 0 and b > 0.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real qnse_psi (amrex::Real zeta_s, amrex::Real a, amrex::Real b) noexcept
{
    return -((a - b) / b) * std::log(amrex::Real(1) + b * zeta_s);
}

//! psi_m of zeta: QNSE's stable side (QNSE = true) or ERF's Businger-Dyer calc_psi_m (QNSE = false, the same values).
template <bool QNSE>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real most_psi_m (amrex::Real zeta, const StableCoefficients& c) noexcept
{
    const similarity_funs sf;
    if constexpr (QNSE) {
        const amrex::Real az = std::abs(zeta);
        const amrex::Real zs = amrex::Real(0.5) * (az + zeta), zu = amrex::Real(0.5) * (zeta - az);
        return (zeta > 0) ? qnse_psi(zs, c.am, c.bm) : sf.calc_psi_m(zu);
    } else {
        // ERF's calc_psi_m, its arms fed by |zeta| forms: -5 zeta stable, the unstable form at min(zeta, 0).
        amrex::ignore_unused(c);
        const amrex::Real az = std::abs(zeta);
        const amrex::Real zs = amrex::Real(0.5) * (az + zeta), zu = amrex::Real(0.5) * (zeta - az);
        return (zeta > 0) ? -amrex::Real(5) * zs : sf.calc_psi_m(zu);   // ERF's beta_m = 5 (private there)
    }
}

//! psi_h of zeta, as most_psi_m.
template <bool QNSE>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real most_psi_h (amrex::Real zeta, const StableCoefficients& c) noexcept
{
    const similarity_funs sf;
    if constexpr (QNSE) {
        const amrex::Real az = std::abs(zeta);
        const amrex::Real zs = amrex::Real(0.5) * (az + zeta), zu = amrex::Real(0.5) * (zeta - az);
        return (zeta > 0) ? qnse_psi(zs, c.ah, c.bh) : sf.calc_psi_h(zu);
    } else {
        // ERF's calc_psi_h, its arms fed by |zeta| forms: -5 zeta stable, the unstable form at min(zeta, 0).
        amrex::ignore_unused(c);
        const amrex::Real az = std::abs(zeta);
        const amrex::Real zs = amrex::Real(0.5) * (az + zeta), zu = amrex::Real(0.5) * (zeta - az);
        return (zeta > 0) ? -amrex::Real(5) * zs : sf.calc_psi_h(zu);   // ERF's beta_h = 5
    }
}

//! z/L at the fold of the prescribed-flux relation (bc.surface_stable_limit = fold), as ERF's
//! similarity_funs::calc_zeta_fold (ERF#4866) with this wall law's denominator floor m.
//!
//! With L set by u* and a downward flux q, u* is proportional to (z/L)^(-1/3) and the wind that a z/L supports is
//! proportional to (z/L)^(-1/3) max(lz - psi_m(z/L), m), lz = ln((d + z0)/z0). Its first minimum over z/L is the
//! fold: the largest flux a given wind carries. The root with the larger u* has z/L below the fold, so a bound at
//! the fold leaves every column that has such a root unchanged.
//!
//! Businger-Dyer (psi_m = -5 z/L): lz / 10, or the kink (m - lz) / 5 where the floor stops binding, if larger.
//! QNSE (psi_m = -c ln(1 + b z/L), c = (a - b)/b): the first zero of
//! f = lz + c ln(1 + b z/L) - 3 c b (z/L) / (1 + b z/L) beyond the kink, by a safeguarded Newton iteration on
//! [kink, 2/b], where f is convex and decreasing; the kink itself when f <= 0 there; 100 (the kernels' bound on
//! z/L) when f has no zero (lz > c (2 - ln 3), 10.4 with the default coefficients). At most 100.
template <bool QNSE>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real most_zeta_fold (amrex::Real lz, amrex::Real m, const StableCoefficients& sc) noexcept
{
    const amrex::Real zlim = 100;
    if constexpr (QNSE) {
        const amrex::Real b = sc.bm;
        const amrex::Real c = (sc.am - sc.bm) / sc.bm;
        if (!(c > 0)) { return zlim; }   // a_m = b_m: psi_m = 0, no fold
        // Under the floor the fold is not below the z/L where the floor stops binding; beyond the bound: no fold.
        if (lz < m && (m - lz) / c >= std::log(amrex::Real(1) + b * zlim)) { return zlim; }
        amrex::Real lo = (lz < m) ? (std::exp((m - lz) / c) - amrex::Real(1)) / b : amrex::Real(0);
        const auto f = [=] (amrex::Real z) noexcept {
            const amrex::Real s = amrex::Real(1) + b * z;
            return lz + c * std::log(s) - amrex::Real(3) * c * b * z / s;
        };
        if (f(lo) <= 0) { return amrex::min(lo, zlim); }
        amrex::Real hi = amrex::Real(2) / b;
        if (lo >= hi || f(hi) >= 0) { return zlim; }
        amrex::Real z = amrex::Real(0.5) * (lo + hi);
        for (int n = 0; n < 30; ++n) {
            const amrex::Real fz = f(z);
            if (fz > 0) { lo = z; } else if (fz < 0) { hi = z; } else { break; }
            const amrex::Real s = amrex::Real(1) + b * z;
            const amrex::Real df = c * b * (b * z - amrex::Real(2)) / (s * s);
            amrex::Real zn = (df < 0) ? z - fz / df : amrex::Real(0.5) * (lo + hi);
            if (!(zn > lo && zn < hi)) { zn = amrex::Real(0.5) * (lo + hi); }
            const bool done = std::abs(zn - z) <= amrex::Real(8) * std::numeric_limits<amrex::Real>::epsilon() * zn;
            z = zn;
            if (done) { break; }
        }
        return amrex::min(z, zlim);
    } else {
        amrex::ignore_unused(sc);
        return amrex::min(amrex::max(lz / amrex::Real(10), (m - lz) / amrex::Real(5)), zlim);
    }
}

} // namespace steer

#endif
