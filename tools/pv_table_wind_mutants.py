#!/usr/bin/env python3
"""
The one-line mutants of the wind at every PV table (Source/PvTableWind.cpp) and of its inputs (Source/PvArray.cpp).

Run against PvTableWind.* and PvArray.* by the shared runner tools/mutants.py (two ranks, the unit-test flags). The
table is in docs/testing.rst.

    python3 tools/pv_table_wind_mutants.py BUILD_DIR [PW1 PW4 ...]
"""
import mutants

F = 'Source/PvTableWind.cpp'
A = 'Source/PvArray.cpp'
M = [
 ('PW1', "the value of the cell that holds the axis, not interpolated in x and y", F,
  '    low = r >= 0.5 ? cell : cell - 1;\n    frac = r >= 0.5 ? r - 0.5 : r + 0.5;',
  '    low = r >= 0.5 ? cell : cell - 1;\n    frac = r >= 0.5 ? 0 : 1;'),
 ('PW2', "no interpolation in the height", F,
  'if (k < khi) { t = (s.eta - e0) / (e1 - e0); }', 'if (k < khi) { t = 0; }'),
 ('PW3', "the heights above z = 0, not the local ground", F,
  'const double g = static_cast<double>(z(in, jn, klo));\n                    e +=', 'const double g = 0;\n                    e +='),
 ('PW4', "the lower column not wrapped with the cell", F,
  '        low += c - cell;\n', ''),
 ('PW5', "the ghost cells of a side that is not periodic read", F,
  '    } else if (low < 0) {', '    } else if (low < -9) {'),
 ('PW6', "the point sampled on every box beside it", F,
  'if (vb.contains(amrex::IntVect(o.ci, o.cj, klo)))',
  'if (amrex::grow(vb, 1).contains(amrex::IntVect(o.ci, o.cj, klo)))'),
 ('PW7', "u_n along the facing direction", F, '    s.nx = -fx;\n    s.ny = -fy;', '    s.nx = fx;\n    s.ny = fy;'),
 ('PW8', "u_n by the sign of the panel's chord direction", F, '    s.nx = -fx;', '    s.nx = p.t[0] > 0 ? -1.0 : 1.0;'),
 ('PW9', "the slab as wide as the chord, not the pitch", F, '    q.hw = 0.5 * pitch;', '    q.hw = p.hw;'),
 ('PW10', "every cell the slab touches counted whole in the height", F,
  'const double vol = h * pv_area(s.plan, lo, hi);', 'const double vol = (zt - zb) * pv_area(s.plan, lo, hi);'),
 ('PW11', "no periodic images", F, 'if (!geom.isPeriodic(d)) { continue; }', 'continue;'),
 ('PW12', "the speed in |U| u_n without w", F, 'std::sqrt(uu * uu + vv * vv + ww * ww)', 'std::sqrt(uu * uu + vv * vv)'),
 ('PW13', "a flat table's slab without a thickness", F, 's.lo + 2 * p.hw * kPvPorousMinThickness', 's.lo + 1.0e-6'),
 ('PW14', "the direction the wind comes from", F, 'std::atan2(v, u) * 180 / kPi;', 'std::atan2(-v, -u) * 180 / kPi;'),
 ('PW15', "the direction's -180 kept", F, 'return d <= -180 ? 180.0 : d;', 'return d;'),
 ('PW16', "un2 and k_slab exchanged in the file", F,
  'exact(r.un2) << "," << exact(r.k_slab)', 'exact(r.k_slab) << "," << exact(r.un2)'),
 ('PW17', "a pitch below a table's horizontal run accepted", F, 'if (!(pitch > run)) {', 'if (!(pitch > 0)) {'),
 ('PW25', "pv.table_wind_file with the name of pv.file accepted", A, 'for (const char* out : {"force_file", "table_wind_file"}) {',
  'for (const char* out : {"force_file"}) {'),
 ('PW24', "a pitch larger than the domain accepted", F, 'if (!(pitch <= side)) {', 'if (!(pitch <= 1.0e30)) {'),
 ('PW18', "an axis below the first cell centre not reported", F, 'if (wt > 0) { below = 1; }', 'if (wt > 2) { below = 1; }'),
 ('PW19', "the cut slab's mean over its whole volume", F,
  'r.un2 = a[kAccUn2] / a[kAccVol];', 'r.un2 = a[kAccUn2] / full[m];'),
 ('PW20', "pv.pitch of one row in the restart record", A, '{"pitch", opt.rows > 1 ? opt.pitch : 0.0}', '{"pitch", opt.pitch}'),
 ('PW21', "pv.pitch not required for the one row's slab", A, 'opt.rows > 1 || wind', 'opt.rows > 1'),
 ('PW22', "pv.table_wind_file and pv.force_file the same file accepted", A,
  'opt.table_wind_file == opt.force_file) {', 'false) {'),
 ('PW23', "pv.pitch accepted with pv.layout = file alone", A,
  'refuse("pitch", "with pv.layout = file unless', 'if (opt.pitch < 0) refuse("pitch", "with pv.layout = file unless'),
]

if __name__ == "__main__":
    mutants.run(M, "PvTableWind.*:PvArray.*", set(), __doc__)
