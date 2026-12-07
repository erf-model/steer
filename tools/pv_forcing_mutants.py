#!/usr/bin/env python3
"""
The one-line mutants of the PV panels' momentum terms, loads and inputs
(Source/PvForcing.H, Source/PvForcing.cpp, Source/PvLoads.cpp, Source/PvArray.cpp).

Run against PvForcing.*, PvLoads.* and PvArray.* by the shared runner tools/mutants.py
(two ranks, the unit-test flags). The table is in docs/testing.rst.

    python3 tools/pv_forcing_mutants.py BUILD_DIR [PV1 PV4 ...]
"""
import mutants

M = [
 ('PV1', "the rate without the factor 2 of the panel's two faces", 'Source/PvForcing.H',
  'return amrex::Real(2) * area * us2',
  'return area * us2'),
 ('PV2', "no floor at 10 z0 on the log law's distance", 'Source/PvForcing.H',
  'std::log(amrex::max(d, amrex::Real(10) * z0) / z0)',
  'std::log(d / z0)'),
 ('PV3', "blocked w faces read in the cell's mean of w", 'Source/PvForcing.cpp',
  'open_face_mean(ww(i, j, k), ww(i, j, k + 1), wz(i, j, k), wz(i, j, k + 1))',
  'open_face_mean(ww(i, j, k), ww(i, j, k + 1), amrex::Real(1), amrex::Real(1))'),
 ('PV4', 'the stress on the whole velocity, not its tangential part', 'Source/PvForcing.cpp',
  'tx = uc - un * nx,',
  'tx = uc,'),
 ('PV5', "a cell's stress split in halves over its two faces, a blocked face's half lost", 'Source/PvForcing.cpp',
  'a(i, j, k) += hlo * lo + hhi * hi;',
  'a(i, j, k) += amrex::Real(0.5) * (lo + hi);'),
 ('PV6', "the implicit weight of the low cell from the high cell's face", 'Source/PvForcing.cpp',
  'r(i - di, j - dj, k - dk) * hlo * (amrex::Real(1) - nlo * nlo * hlo)',
  'r(i - di, j - dj, k - dk) * hhi * (amrex::Real(1) - nlo * nlo * hhi)'),
 ('PV7', 'the viscous closure from one cell of the row', 'Source/PvForcing.cpp',
  'g(i, j, k) *= amrex::Real(0.5) * (o(i - di, j - dj, k - dk) + o(i, j, k));',
  'g(i, j, k) *= o(i, j, k);'),
 ('PV8', 'the implicit coupling to the high neighbour closed by the low faces', 'Source/PvForcing.cpp',
  '(o(i - di + ei, j - dj + ej, k - dk + ek) + o(i + ei, j + ej, k + ek))',
  '(o(i - di, j - dj, k - dk) + o(i, j, k))'),
 ('PV9', "the residual's rows not set on the blocked faces", 'Source/PvForcing.cpp',
  'if (b(i, j, k) > amrex::Real(0)) { a(i, j, k) = x(i, j, k); }',
  'if (b(i, j, k) > amrex::Real(1)) { a(i, j, k) = x(i, j, k); }'),
 ('PV10', "the predictor's mask not set on the blocked faces", 'Source/PvForcing.cpp',
  'if (b(i, j, k) > amrex::Real(0)) { m(i, j, k) = 1; }',
  'if (b(i, j, k) > amrex::Real(1)) { m(i, j, k) = 1; }'),
 ('PV11', 'the moment without the periodic image', 'Source/PvLoads.cpp',
  'if (per[d]) { rr[d] -= len[d] * std::nearbyint(rr[d] / len[d]); }',
  ''),
 ('PV12', "a face's centre at its top edge", 'Source/PvLoads.cpp',
  'p[2] = 0.25 * (eta(i, j, k) + eta(i, j + 1, k) + eta(i, j, k + 1) + eta(i, j + 1, k + 1));',
  'p[2] = 0.5 * (eta(i, j, k + 1) + eta(i, j + 1, k + 1));'),
 ('PV13', "a cell's stress split in halves in the loads", 'Source/PvLoads.cpp',
  'hhi * vol * static_cast<double>(pv_cell_sink(rt(i, j, k, kPvRate)',
  '0.5 * vol * static_cast<double>(pv_cell_sink(rt(i, j, k, kPvRate)'),
 ('PV14', 'faces shared by two boxes counted twice in the loads', 'Source/PvLoads.cpp',
  'if (own(i, j, k) == 0) { return; }',
  ''),
 ('PV15', 'pv.tilt left out of the restart hash', 'Source/PvArray.cpp',
  '{"azimuth", opt.azimuth}, {"tilt", opt.tilt},',
  '{"azimuth", opt.azimuth},'),
 ('PV16', 'pv.z0 above 0.1 m accepted', 'Source/PvArray.cpp',
  'opt.z0 > 0 && opt.z0 <= kMaxPvZ0',
  'opt.z0 > 0'),
 ('PV17', "the ground's w kept in the cells' means", 'Source/PvForcing.cpp',
  'amrex::ParallelFor(g, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept { a(i, j, k) = 0; });',
  'amrex::ParallelFor(g, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept { a(i, j, k) = 1; });'),
]

if __name__ == "__main__":
    mutants.run(M, "PvForcing.*:PvLoads.*:PvArray.*", set(), __doc__)
