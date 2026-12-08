#ifndef STEER_VAPOUR_K_H_
#define STEER_VAPOUR_K_H_

// Point formulas of the water vapour scalar (Vapour.H, docs/vapour.rst): the saturation specific humidity and the
// leaves' transpiration, the steady form of the moist branch of ERF's fixed-leaf-temperature canopy biophysics
// (ERF_CanopyBiophysics.H, AddCanopyBiophysicsHeatSources, ERF 1b00938, erf-model/ERF#3897):
//
//   e_s(T)   = 611.2 exp(17.67 (T - 273.15) / (T - 273.15 + 243.5))          Pa
//   q_sat    = eps e_s / max(p - (1 - eps) e_s, 1),   eps = R_d / R_v
//   r_s      = p / max(g_s R T, 1e-20)                                        s/m
//   S_q      = a max(q_sat(T_l) - q_v, 0) / (1.075 r_b + r_s)                 1/s (kg/kg per second)
//
// with T_l the leaves' temperature, T the air's, p the pressure (vapour.pressure), g_s the stomatal conductance
// (canopy.stomatal_conductance, mol/(m^2 s)), R = 8.314 J/(mol K), a the leaf area density (1/m) and r_b the leaf
// boundary-layer resistance of the leaf heat (CanopyHeat.H: C_b sqrt(l_w / max(|U|, U_min))). ERF adds
// rho L_v (...) a / L_v to rho q_v: the density and L_v cancel. T = theta * Pi with the Exner function of the run's
// one pressure, Pi = (p / 1e5 Pa)^(R_d / c_p) (vapour_exner; ERF uses its local Pi at this point), for the leaves
// and the air. The leaves do not take vapour back: the source is 0 where q_v > q_sat(T_l).

#include "CanopyHeat.H"

#include <AMReX_GpuQualifiers.H>
#include <AMReX_REAL.H>

#include <cmath>

namespace steer {

//! R_d / R_v (ERF_Constants.H: 287 and 461.505 J/(kg K)).
inline constexpr double kVapourEps = 287.0 / 461.505;
//! The gas constant of ERF's stomatal resistance (J/(mol K)).
inline constexpr double kMolarGasConstant = 8.314;
//! ERF's factor on the leaf boundary-layer resistance for vapour.
inline constexpr double kLeafVapourFactor = 1.075;

//! The Exner function (p / p_0)^(R_d / c_p) of ERF_Constants.H (p_0 = 1e5 Pa, R_d = 287, c_p = 1004.5 J/(kg K)).
inline double vapour_exner (double p) noexcept { return std::pow(p / 1.0e5, 287.0 / 1004.5); }

//! e_s(T) (Pa) at temperature T (K).
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real saturation_vapour_pressure (amrex::Real T) noexcept
{
    const amrex::Real tc = T - amrex::Real(273.15);
    return amrex::Real(611.2) * std::exp(amrex::Real(17.67) * tc / (tc + amrex::Real(243.5)));
}

//! q_sat (kg/kg) at temperature T (K) and pressure p (Pa).
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real saturation_specific_humidity (amrex::Real T, amrex::Real p) noexcept
{
    const amrex::Real eps = amrex::Real(kVapourEps);
    const amrex::Real es = saturation_vapour_pressure(T);
    const amrex::Real den = p - (amrex::Real(1) - eps) * es;
    return eps * es / (den > amrex::Real(1) ? den : amrex::Real(1));
}

//! r_b (s/m) at wind speed |U| (m/s): the leaf heat's boundary-layer resistance (CanopyHeat.H).
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real leaf_boundary_resistance (amrex::Real wind) noexcept
{
    const amrex::Real lw = amrex::Real(kLeafWidth), umin = amrex::Real(kLeafMinWind);
    return amrex::Real(kLeafBoundaryCoeff) * std::sqrt(lw / (wind > umin ? wind : umin));
}

//! r_s (s/m) at pressure p (Pa), air temperature T (K) and stomatal conductance gs (mol/(m^2 s)).
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real stomatal_resistance (amrex::Real p, amrex::Real T, amrex::Real gs) noexcept
{
    const amrex::Real den = gs * amrex::Real(kMolarGasConstant) * T;
    return p / (den > amrex::Real(1.0e-20) ? den : amrex::Real(1.0e-20));
}

//! The transpiration rate a / (1.075 r_b + r_s) (1/s) at leaf area density a (1/m).
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real transpiration_rate (amrex::Real a, amrex::Real wind, amrex::Real p, amrex::Real T, amrex::Real gs) noexcept
{
    return a / (amrex::Real(kLeafVapourFactor) * leaf_boundary_resistance(wind) + stomatal_resistance(p, T, gs));
}

} // namespace steer

#endif
