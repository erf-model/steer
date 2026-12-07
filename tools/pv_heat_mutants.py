#!/usr/bin/env python3
"""
The one-line mutants of the PV panels' heat and its inputs (Source/PvHeat.cpp, Source/PvForcing.H,
Source/PvArray.cpp).

Run against PvHeat.* and PvArray.* by the shared runner tools/mutants.py (two ranks, the unit-test flags). The
table is in docs/testing.rst.

    python3 tools/pv_heat_mutants.py BUILD_DIR [PH1 PH4 ...]
"""
import mutants

M = [
 ('PH1', "the heat rate without the factor 2 of the panel's two faces", 'Source/PvForcing.H',
  'return amrex::Real(2) * area * kappa * kappa',
  'return area * kappa * kappa'),
 ('PH2', "the heat rate without the floor on the speed", 'Source/PvForcing.H',
  'amrex::max(ut, umin) / (vol * l * l)',
  'ut / (vol * l * l)'),
 ('PH3', 'the exchange with the wrong sign', 'Source/PvHeat.cpp',
  'r(i, j, k) += lam * (t(i, j, k) - p(i, j, k));',
  'r(i, j, k) += lam * (p(i, j, k) - t(i, j, k));'),
 ('PH4', "no exchange in the theta rows' a_P", 'Source/PvHeat.cpp',
  'a(i, j, k, coef_P) += l(i, j, k, kPvHeatRate);',
  ''),
 ('PH5', 'the implicit couplings through blocked faces left open', 'Source/PvHeat.cpp',
  '    close_scalar_couplings(open, A);',
  ''),
 ('PH6', 'the diffusive fluxes through blocked faces left open', 'Source/PvHeat.cpp',
  '    close_scalar_fluxes(open, Gt);',
  ''),
 ('PH7', 'the electrical yield left in the panel', 'Source/PvHeat.cpp',
  'm_absorbed = (opt.absorptance - opt.efficiency) * opt.poa_irradiance;',
  'm_absorbed = opt.absorptance * opt.poa_irradiance;'),
 ('PH8', 'the longwave of one face only', 'Source/PvHeat.cpp',
  'const double c4 = 2 * emissivity',
  'const double c4 = emissivity'),
 ('PH9', "the longwave's air temperature weighted by the exchange, not the area", 'Source/PvHeat.cpp',
  '    const double ta = s.area_theta / s.area;\n    const double c4',
  '    const double ta = s.lambda_v_theta / s.lambda_v;\n    const double c4'),
 ('PH10', 'the heat into the air with the wrong sign', 'Source/PvHeat.cpp',
  'h.heat = m_rho_cp * (x[4] - x[1]);',
  'h.heat = m_rho_cp * (x[1] - x[4]);'),
 ('PH11', "ambient panels at one temperature, not the profile's at their height", 'Source/PvHeat.cpp',
  'amrex::MultiFab::Copy(m_tp, ref_cells, 0, 0, 1, 0);',
  'm_tp.setVal(300);'),
 ('PH12', "every cell at the first table's temperature", 'Source/PvHeat.cpp',
  'p(i, j, k) = m >= 0 ? static_cast<amrex::Real>(T[m]) : amrex::Real(0);',
  'p(i, j, k) = m >= 0 ? static_cast<amrex::Real>(T[0]) : amrex::Real(0);'),
 ('PH13', 'pv.air_density read but ignored', 'Source/PvHeat.cpp',
  'm_rho_cp = opt.air_density * static_cast<double>(Cp_d);',
  'm_rho_cp = 1.225 * static_cast<double>(Cp_d);'),
 ('PH14', 'pv.efficiency at or above pv.absorptance accepted', 'Source/PvArray.cpp',
  '!(opt.efficiency < opt.absorptance)',
  'false'),
 ('PH15', 'pv.poa_irradiance above 2000 W/m^2 accepted', 'Source/PvArray.cpp',
  'opt.poa_irradiance >= 0 && opt.poa_irradiance <= kMaxPvIrradiance',
  'opt.poa_irradiance >= 0'),
 ('PH16', "a table's sums over the ghost cells as well", 'Source/PvHeat.cpp',
  'amrex::ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept\n        {\n            const int m = static_cast<int>(ct(i, j, k));\n            if (m < 0 ||',
  'amrex::ParallelFor(amrex::grow(mfi.validbox(), 1), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept\n        {\n            const int m = static_cast<int>(ct(i, j, k));\n            if (m < 0 ||'),
]

if __name__ == "__main__":
    mutants.run(M, "PvHeat.*:PvArray.*", set(), __doc__)
