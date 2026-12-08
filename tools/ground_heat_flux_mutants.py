#!/usr/bin/env python3
"""
The one-line mutants of the ground's heat flux per column: the tables' shadow, the file map and the surface layer that
reads them (Source/GroundHeatFlux.cpp, Source/SurfaceLayer.cpp, Source/BoundaryConditions.cpp, Source/PvArray.cpp).

Run against GroundHeatFlux.* by the shared runner tools/mutants.py (two ranks, the unit-test flags). The table is in
docs/testing.rst.

    python3 tools/ground_heat_flux_mutants.py BUILD_DIR [GH1 GH4 ...]
"""
import mutants

G = 'Source/GroundHeatFlux.cpp'
S = 'Source/SurfaceLayer.cpp'

M = [
 ('GH1', 'the shadow cast towards the sun', G,
  'const double ex = -len * std::sin(azimuth_deg * kDegToRad), ey = -len * std::cos(azimuth_deg * kDegToRad);',
  'const double ex = len * std::sin(azimuth_deg * kDegToRad), ey = len * std::cos(azimuth_deg * kDegToRad);'),
 ('GH2', 'the azimuth measured from x, not from north', G,
  'const double ex = -len * std::sin(azimuth_deg * kDegToRad), ey = -len * std::cos(azimuth_deg * kDegToRad);',
  'const double ex = -len * std::cos(azimuth_deg * kDegToRad), ey = -len * std::sin(azimuth_deg * kDegToRad);'),
 ('GH3', "every corner cast from the panel centre's height", G,
  'p.push_back({c[0] + c[2] * ex, c[1] + c[2] * ey});',
  'p.push_back({c[0] + s.c[2] * ex, c[1] + s.c[2] * ey});'),
 ('GH4', 'the clipped edge crossing at the wrong point', G,
  'const double t = fa / (fa - fb);',
  'const double t = fb / (fb - fa);'),
 ('GH5', "a polygon's area without the factor 1/2", G,
  'return 0.5 * std::abs(a);',
  'return std::abs(a);'),
 ('GH6', 'the union of the shadows as the sum of their areas', G,
  'if (live.size() == 1) { return polygon_area(*live[0]); }',
  '{ double sum = 0; for (const auto* p : live) { sum += polygon_area(*p); } return sum; }'),
 ('GH7', "the slabs without the edges' crossings", G,
  'x)) { xs.push_back(x); }',
  'x)) { }'),
 ('GH8', 'overlapping intervals in a slab not merged', G,
  'if (iv[k].first > ch) {',
  'if (true) {'),
 ('GH9', 'no periodic images of a shadow along x', G,
  'if (geom.isPeriodic(0)) {',
  'if (false) {'),
 ('GH10', "the shaded share's ghost columns not filled", G,
  '    image_ghost_columns(f, geom);\n}\n\nvoid shadow_heat_flux',
  '}\n\nvoid shadow_heat_flux'),
 ('GH11', 'the shaded and sunlit fluxes swapped', G,
  'o(i, j, k) = s * q_shaded + (amrex::Real(1) - s) * q_sunlit;',
  'o(i, j, k) = s * q_sunlit + (amrex::Real(1) - s) * q_shaded;'),
 ('GH12', "the file's |q| above 1 K m/s accepted", G,
  'if (!(std::abs(v) <= kMaxGroundHeatFlux)) { ++big; }',
  'if (false) { ++big; }'),
 ('GH13', 'the file map read at the cell corners, not the centres', G,
  'const double x = static_cast<double>(plo[0]) + (i + 0.5) * static_cast<double>(dx[0]);',
  'const double x = static_cast<double>(plo[0]) + i * static_cast<double>(dx[0]);'),
 ('GH14', 'the map not copied into the surface state', S,
  'amrex::MultiFab::Copy(s.qflux, *opt.heat_flux_map, 0, 0, 1, amrex::IntVect(1, 1, 0));',
  's.qflux.setVal(opt.heat_flux);'),
 ('GH15', "the map's ghost columns not copied", S,
  'amrex::MultiFab::Copy(s.qflux, *opt.heat_flux_map, 0, 0, 1, amrex::IntVect(1, 1, 0));',
  's.qflux.setVal(0); amrex::MultiFab::Copy(s.qflux, *opt.heat_flux_map, 0, 0, 1, 0);'),
 ('GH16', "u* and 1/L from one flux, not the column's", S,
  'const amrex::Real gq_c = g_theta0 * qf(i, j, klo),',
  'const amrex::Real gq_c = g_theta0 * amrex::Real(0.07),'),
 ('GH17', "the theta flux through the ground from one flux, not the column's", S,
  'gt(i, j, k0) = -qf(i, j, k0) * ar(i, j, k0);',
  'gt(i, j, k0) = -amrex::Real(0.07) * ar(i, j, k0);'),
 ('GH18', "the ghost fill's theta gradient from bc.surface_heat_flux, not the column's", 'Source/BoundaryConditions.cpp',
  'g(i, j, k, 2) = -qf(i, j, k) / (us(i, j, k) * s) * phi_h;',
  'g(i, j, k, 2) = -surface_opt.heat_flux / (us(i, j, k) * s) * phi_h;'),
 ('GH19', 'bc.surface_heat_flux_file accepted on a neutral surface', S,
  'if (opt.stability == SurfaceLayerOptions::Stability::neutral && (!opt.heat_flux_file.empty()',
  'if (false && (!opt.heat_flux_file.empty()'),
 ('GH20', "the shadow's three keys not required together", 'Source/PvArray.cpp',
  'if (require("sun_azimuth", why) &&',
  'if (opt.has("sun_azimuth") &&'),
 ('GH21', 'pv.sun_zenith above 85 deg accepted', 'Source/PvArray.cpp',
  'opt.sun_zenith >= 0 && opt.sun_zenith <= kMaxSunZenith',
  'opt.sun_zenith >= 0'),
 ('GH22', 'pv.shaded_heat_flux above 1 K m/s accepted', 'Source/PvArray.cpp',
  'std::abs(opt.shaded_heat_flux) <= kMaxGroundHeatFlux',
  'std::isfinite(opt.shaded_heat_flux)'),
 ('GH23', 'the shadow accepted on a surface without a heat flux', G,
  '} else if (!g.heat_flux_surface) {',
  '} else if (false) {'),
 ('GH24', 'bc.surface_heat_flux_file accepted with nests', G,
  'if (g.nests) {',
  'if (false) {'),
 ('GH25', 'bc.surface_heat_flux_file accepted with a mol column first guess', G,
  'if (g.column_flux && g.file) {',
  'if (false) {'),
]

if __name__ == "__main__":
    mutants.run(M, "GroundHeatFlux.*", set(), __doc__)
