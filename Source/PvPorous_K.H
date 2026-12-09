#ifndef STEER_PV_POROUS_K_H_
#define STEER_PV_POROUS_K_H_

// Point relations of the porous PV array (PvPorous.H; docs/pv_arrays.rst).
//
// The table (pv.porous_table) holds, per wind angle phi (degrees, ascending, in [0, 180]), four coefficients referred
// to the panels' area (one face): K_n, K_t, K_z and C_h. phi is the angle of the horizontal wind from the direction
// onto the panels' front (their low edge): 0 onto the low edge, 90 along the rows, 180 onto the high edge. Between two
// angles of the table the coefficients are linear in cos phi (the share of the wind across the rows); below the first
// and above the last they keep the end value.
//
// With e_n the horizontal unit vector of a wind onto the front, e_t = e_z x e_n, u_n = U . e_n, u_t = U . e_t,
// |U| the speed with w, and alpha the panels' area (one face) per unit volume (1/m), the residual of momentum gains
// (the force on the air is its negative):
//   along e_n:  1/2 alpha |U| K_n u_n
//   along e_t:  1/2 alpha |U| K_t u_t
//   along e_z:  1/2 alpha |U| K_z u_n       (K_z < 0 for panels whose front is their low edge: a wind onto the low
//                                            edge pushes them down and the air up, one onto the high edge the reverse)
// and phi = atan2(|u_t|, u_n). In grid axes the x row gains 1/2 alpha |U| ((K_n n_x^2 + K_t n_y^2) u + (K_n - K_t)
// n_x n_y v). The whole term is explicit in the residual. The row's implicit coefficient is
//   d_x = alpha |U| (K_n n_x^2 + K_t n_y^2 + |K_n - K_t| |n_x n_y|)
// (d_y with n_x and n_y exchanged): twice the own part's Picard coefficient, which is the derivative of |U| u along
// the wind, plus the cross term's size, so that the point update of the pair (u, v) is a contraction for an array
// turned at any angle to the grid (with the own Picard coefficient alone the normal mode's factor leaves [-1, 1] once
// 1/2 alpha |U| K_n dtau > 2). It sets the path of the iteration, not the steady state. The z row's term is explicit.
//
// Heat: R_theta gains lambda (theta - theta_p), lambda = 2 alpha C_h max(|U|, U_min), the 2 for the two faces.
//
// The balance of a column of panels at one temperature T (the steady balance of PvHeat.H per ground column):
//   f(T) = rho c_p (Lambda T - S) + 2 eps sigma A (T^4 - Ta^4) - Q A = 0,
// Lambda = sum lambda V, S = sum lambda V theta, A = sum alpha V, Ta = sum alpha V theta / A over the column's cells,
// Q the absorbed light less the electrical yield (W/m^2). f is increasing and convex for T > 0, so Newton's method
// from the smaller of the two one-term roots converges (PvHeat.cpp).

#include <AMReX_Algorithm.H>
#include <AMReX_Extension.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_REAL.H>

#include <cmath>
#include <limits>

namespace steer {

//! The columns of one row of the table.
enum PvPorousTableComp { kPorAngle = 0, kPorKn, kPorKt, kPorKz, kPorCh, kNumPorTableComps };

//! The coefficients at one angle.
struct PvPorousCoeff
{
    amrex::Real kn{0}, kt{0}, kz{0}, ch{0};
};

//! The table (n rows of kNumPorTableComps, angles ascending) at angle (degrees): linear in cos(angle) between rows,
//! the end rows' values outside them.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
PvPorousCoeff pv_porous_coeff (const amrex::Real* tab, int n, amrex::Real angle) noexcept
{
    int hi = 0;
    while (hi < n && tab[hi * kNumPorTableComps + kPorAngle] < angle) { ++hi; }
    // hi: the first row at or above the angle (n: none).
    const int a = (hi == 0) ? 0 : hi - 1;
    const int b = (hi == n) ? n - 1 : hi;
    const amrex::Real* ra = tab + a * kNumPorTableComps;
    const amrex::Real* rb = tab + b * kNumPorTableComps;
    constexpr amrex::Real rad = amrex::Real(0.01745329251994329577);
    const amrex::Real ca = std::cos(ra[kPorAngle] * rad);
    const amrex::Real span = ca - std::cos(rb[kPorAngle] * rad);
    const amrex::Real t = (span > 0) ? amrex::min(amrex::max((ca - std::cos(angle * rad)) / span, amrex::Real(0)), amrex::Real(1))
                                     : amrex::Real(0);
    const amrex::Real q = amrex::Real(1) - t; // the rows themselves at t = 0 and 1, to the last bit
    PvPorousCoeff c;
    c.kn = q * ra[kPorKn] + t * rb[kPorKn];
    c.kt = q * ra[kPorKt] + t * rb[kPorKt];
    c.kz = q * ra[kPorKz] + t * rb[kPorKz];
    c.ch = q * ra[kPorCh] + t * rb[kPorCh];
    return c;
}

//! The wind angle phi (degrees, in [0, 180]) of the horizontal wind (uu, vv) for the front direction (nx, ny); 0 at
//! rest.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real pv_porous_angle (amrex::Real nx, amrex::Real ny, amrex::Real uu, amrex::Real vv) noexcept
{
    const amrex::Real un = uu * nx + vv * ny;
    const amrex::Real ut = vv * nx - uu * ny;
    constexpr amrex::Real deg = amrex::Real(57.29577951308232087680);
    return (un == 0 && ut == 0) ? amrex::Real(0) : std::atan2(std::abs(ut), un) * deg;
}

//! What the three momentum rows gain at a point with velocity (uu, vv, ww): s[c] the whole term of row c and d[c] the
//! implicit coefficient of the row (see above; 0 for z). alpha: the panels' area per unit volume there.
struct PvPorousSink
{
    amrex::Real s[3]{0, 0, 0};
    amrex::Real d[3]{0, 0, 0};
};

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
PvPorousSink pv_porous_sink (const amrex::Real* tab, int n, amrex::Real alpha, amrex::Real nx, amrex::Real ny, amrex::Real uu,
                             amrex::Real vv, amrex::Real ww) noexcept
{
    const amrex::Real un = uu * nx + vv * ny;
    const amrex::Real ut = vv * nx - uu * ny;
    const amrex::Real speed = std::sqrt(uu * uu + vv * vv + ww * ww);
    const PvPorousCoeff c = pv_porous_coeff(tab, n, pv_porous_angle(nx, ny, uu, vv));
    const amrex::Real h = amrex::Real(0.5) * alpha * speed;
    const amrex::Real fn = h * c.kn * un;
    const amrex::Real ft = h * c.kt * ut;
    PvPorousSink o;
    o.s[0] = fn * nx - ft * ny;
    o.s[1] = fn * ny + ft * nx;
    o.s[2] = h * c.kz * un;
    const amrex::Real cross = std::abs(c.kn - c.kt) * std::abs(nx * ny);
    o.d[0] = amrex::Real(2) * h * (c.kn * nx * nx + c.kt * ny * ny + cross);
    o.d[1] = amrex::Real(2) * h * (c.kn * ny * ny + c.kt * nx * nx + cross);
    return o;
}

//! lambda = 2 alpha C_h max(|U|, umin) (1/s).
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real pv_porous_heat_rate (const amrex::Real* tab, int n, amrex::Real alpha, amrex::Real nx, amrex::Real ny, amrex::Real uu,
                                 amrex::Real vv, amrex::Real ww, amrex::Real umin) noexcept
{
    const amrex::Real speed = std::sqrt(uu * uu + vv * vv + ww * ww);
    const PvPorousCoeff c = pv_porous_coeff(tab, n, pv_porous_angle(nx, ny, uu, vv));
    return amrex::Real(2) * alpha * c.ch * amrex::max(speed, umin);
}

//! The share of [zb, zt] (zt > zb) inside [lo, hi].
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
double pv_porous_overlap (double zb, double zt, double lo, double hi) noexcept
{
    const double a = zb > lo ? zb : lo;
    const double b = zt < hi ? zt : hi;
    return b > a ? (b - a) / (zt - zb) : 0.0;
}

//! The root T of rho_cp (lam T - s) + c4 (T^4 - ta^4) = q_area, c4 = 2 eps sigma A and q_area = Q A (see above).
//! Needs lam > 0 or c4 > 0 (check_pv_porous_table refuses a table and an emissivity that give neither). NaN when s or
//! ta is NaN (tested by equality, which raises no invalid-operation trap) or Newton's method has not converged in
//! 100 steps.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
double pv_porous_balance (double lam, double s, double ta, double c4, double q_area, double rho_cp) noexcept
{
    if (s != s || ta != ta) { return std::numeric_limits<double>::quiet_NaN(); }
    const double ta4 = ta * ta * ta * ta;
    double t = (lam > 0) ? (s + q_area / rho_cp) / lam : std::numeric_limits<double>::max();
    if (c4 > 0) {
        const double tl = std::pow(q_area / c4 + ta4, 0.25);
        t = tl < t ? tl : t;
    }
    for (int it = 0; it < 100; ++it) {
        const double f = rho_cp * (lam * t - s) + c4 * (t * t * t * t - ta4) - q_area;
        const double fp = rho_cp * lam + 4 * c4 * t * t * t;
        const double dt = f / fp;
        t -= dt;
        if (std::abs(dt) <= 4 * std::numeric_limits<double>::epsilon() * std::abs(t)) { return t; }
    }
    return std::numeric_limits<double>::quiet_NaN();
}

} // namespace steer

#endif
