#!/usr/bin/env python3
"""
The one-line mutants of the water vapour scalar (Source/Vapour.cpp, Source/Vapour_K.H).

Run against Vapour.* by the shared runner tools/mutants.py (two ranks, the unit-test flags). The table is in
docs/testing.rst.

    python3 tools/vapour_mutants.py BUILD_DIR [VQ1 VQ4 ...]
"""
import mutants

M = [
 ('VQ1', "the ground's flux with the wrong sign", 'Source/Vapour.cpp',
  'g(i, j, klo) = -e(i, j, klo)',
  'g(i, j, klo) = e(i, j, klo)'),
 ('VQ2', "the ground's flux per unit plan area on a slope", 'Source/Vapour.cpp',
  '* std::sqrt(1 + zx * zx + zy * zy);',
  '* std::sqrt(1 + 0 * (zx * zx + zy * zy));'),
 ('VQ3', "the budget's ground total per unit plan area on a slope", 'Source/Vapour.cpp',
  'static_cast<double>(std::sqrt(1 + zx * zx + zy * zy))};',
  'static_cast<double>(std::sqrt(1 + 0 * (zx * zx + zy * zy)))};'),
 ('VQ4', 'half the inflow value in the inflow ghost cells', 'Source/Vapour.cpp',
  '{ a(i, j, k) = qin; });',
  '{ a(i, j, k) = qin * amrex::Real(0.5); });'),
 ('VQ5', "a zero-gradient ghost's coupling left on the diagonal", 'Source/Vapour.cpp',
  '? amrex::Real(0) : amrex::Real(-1);',
  '? amrex::Real(0) : amrex::Real(0);'),
 ('VQ6', "the leaf boundary-layer resistance without the vapour's factor 1.075", 'Source/Vapour_K.H',
  'kLeafVapourFactor = 1.075;',
  'kLeafVapourFactor = 1.0;'),
 ('VQ7', 'the leaves take vapour from air above their saturation', 'Source/Vapour.cpp',
  'r(i, j, k) -= c(i, j, k) * (dq > 0 ? dq : amrex::Real(0));',
  'r(i, j, k) -= c(i, j, k) * dq;'),
 ('VQ8', 'diffusion through blocked faces', 'Source/Vapour.cpp',
  'if (f.closed_faces) { close_scalar_fluxes(',
  'if (false) { close_scalar_fluxes('),
 ('VQ9', 'the implicit couplings through blocked faces left open', 'Source/Vapour.cpp',
  'if (f.closed_faces) { close_scalar_couplings(',
  'if (false) { close_scalar_couplings('),
 ('VQ10', 'another constant in the saturation pressure', 'Source/Vapour_K.H',
  'amrex::Real(17.67) * tc',
  'amrex::Real(17.27) * tc'),
 ('VQ11', "the checkpoint's field not copied on a restart", 'Source/Vapour.cpp',
  'm_qv.ParallelCopy(src, 0, 0, 1, amrex::IntVect(0), amrex::IntVect(0), m_geom.periodicity());',
  ''),
 ('VQ12', 'the transpiration with the wrong sign', 'Source/Vapour.cpp',
  'r(i, j, k) -= c(i, j, k) * (dq > 0',
  'r(i, j, k) += c(i, j, k) * (dq > 0'),
 ('VQ13', "the residual's reference kept from an earlier solve", 'Source/Vapour.cpp',
  '        m_reference = rms(R);',
  '        m_reference = std::max(m_reference, rms(R));'),
 ('VQ14', 'theta taken as the temperature (no Exner factor)', 'Source/Vapour.cpp',
  'm_exner = static_cast<amrex::Real>(vapour_exner(opt.pressure));',
  'm_exner = amrex::Real(1);'),
 ('VQ15', 'vapour.inflow_qv above 0.1 accepted', 'Source/Vapour.cpp',
  'if (!in_range(opt.inflow_qv, 0, kMaxInflowQv)) {',
  'if (!in_range(opt.inflow_qv, 0, 1.0)) {'),
 ('VQ16', 'a ground flux accepted with no open face', 'Source/Vapour.cpp',
  'if (s.solve && !s.open_face && (',
  'if (false && !s.open_face && ('),
 ('VQ17', 'a record of another kind read as no record', 'Source/Vapour.cpp',
  'ok = (parsed && amrex::FileExists(vapour_field_file(dir) + "_H")) ? 1 : 2;',
  'ok = (parsed && amrex::FileExists(vapour_field_file(dir) + "_H")) ? 1 : 0;'),
 ('VQ18', "the sunlit and the shaded ground's fluxes swapped", 'Source/Vapour.cpp',
  'static_cast<amrex::Real>(opt.ground_flux), static_cast<amrex::Real>(opt.shaded_ground_flux), E);',
  'static_cast<amrex::Real>(opt.shaded_ground_flux), static_cast<amrex::Real>(opt.ground_flux), E);'),
 ('VQ19', 'transpiration without vapour accepted', 'Source/Vapour.cpp',
  'err.emplace_back("canopy.transpiration = resistance needs vapour.type = passive',
  'if (false) err.emplace_back("canopy.transpiration = resistance needs vapour.type = passive'),
]

EQUIVALENT = {
 'VQ9': 'changes the iteration path, not the converged answer',
 'VQ18': 'outside the unit tests: the regression test pv_flow_vapour_budget fails',
}

if __name__ == "__main__":
    mutants.run(M, "Vapour.*", EQUIVALENT, __doc__)
