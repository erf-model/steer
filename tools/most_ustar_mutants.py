#!/usr/bin/env python3
"""
The one-line mutants of the MOST friction-velocity solve with a heat flux (Source/SurfaceLayer.cpp, columns():
Newton's method with a kept bracket and its bisection step).

Run against the SurfaceLayer tests by the shared runner tools/mutants.py (two ranks, the unit-test flags). The
table is in docs/testing.rst; the sweep against an independent root finder is tools/most_ustar_sweep.py.

    python3 tools/most_ustar_mutants.py BUILD_DIR [MU1 MU4 ...]
"""
import mutants

M = [
 ('MU1', "the earlier step where the slope is not positive, u - F/2 (main's solve)", 'Source/SurfaceLayer.cpp',
  'amrex::Real next = std::sqrt(a * b);',
  'amrex::Real next = amrex::max(amrex::Real(0.5) * ustar, ustar - amrex::Real(0.5) * fu);'),
 ('MU2', "the bracket's lower end not raised by the iterates", 'Source/SurfaceLayer.cpp',
  'if (fu <= 0 && ustar <= b) { a = amrex::max(a, ustar); }',
  ''),
 ('MU3', "the bracket's upper end not lowered by the iterates", 'Source/SurfaceLayer.cpp',
  'if (fu >= 0 && ustar >= a) { b = amrex::min(b, ustar); }',
  ''),
 ('MU4', "the bracket's lower end at zeta = 0 (the neutral u*), not at the clamp", 'Source/SurfaceLayer.cpp',
  'return kappa * U / amrex::max(lz - most_psi_m<QNSE>(amrex::Real(100), sc), den_min);',
  'return kappa * U / amrex::max(lz, den_min);'),
 ('MU5', 'the arithmetic midpoint of the bracket, not the geometric one', 'Source/SurfaceLayer.cpp',
  'amrex::Real next = std::sqrt(a * b);',
  'amrex::Real next = amrex::Real(0.5) * (a + b);'),
 ('MU6', 'no stop on a round-off two-cycle', 'Source/SurfaceLayer.cpp',
  '|| (it > 0 && next == prev && (fu < 0) != (fprev < 0) && step <= hrel_c * next);',
  ';'),
]

if __name__ == "__main__":
    # MU2: the raise keeps a bisection step from returning to an iterate with F < 0 (a step of 0, a false stop);
    # no column of the tests, nor any of the 40 000 random cases of tools/most_ustar_sweep.py --random 10000
    # (double and float), meets a slope that is
    # not positive after an iterate with F < 0.
    mutants.run(M, "SurfaceLayer.*", {'MU2': 'not reached by any tested column',
                                       'MU5': 'slower, same roots'}, __doc__)
