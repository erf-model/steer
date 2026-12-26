#!/usr/bin/env python3
"""
The mutants (one statement each) of the smaller conveniences (units, void filling, the retry on smoother ground, the
stations' KML, time zones, the PDF map), each run against the self-test (tools/test_steer_conveniences.py) in a scratch copy
of the files. Every mutant must make the self-test fail. The table is in docs/testing.rst.

    python3 tools/conveniences_mutants.py [V1 V4 ...]
"""
import os
import sys

import atm_mutants

Q, V, R = (os.path.join("steer_case", n) for n in ("quantity.py", "voids.py", "smooth_retry.py"))
T, B, P, H = (os.path.join("steer_case", n) for n in ("terrain.py", "builder.py", "plan.py", "schema.py"))
K, L, F, G, Z, S = (os.path.join("steer_library", n) for n in ("station_kml.py", "localtime.py", "pdfmap.py", "grids.py",
                                                              "kmz.py", "stations.py"))
W, X, C, E = (os.path.join("steer_window", "runplan.py"), os.path.join("steer_window", "values.py"), "make_steer_library.py",
              "make_steer_case.py")
M = [
 ("V1", Q, "the US survey foot", "FOOT = 0.3048 ", "FOOT = 1200.0 / 3937.0 "),
 ("V2", Q, "knots in statute miles", '"kts": 1852.0 / 3600.0', '"kts": 1609.344 / 3600.0'),
 ("V3", Q, "miles per hour as km/h", '"mph": 1609.344 / 3600.0', '"mph": 1.0 / 3.6'),
 ("V4", Q, "a unit of another kind accepted", "match.group(2) not in UNITS[kind]", 'match.group(2) not in {**UNITS["m"], **UNITS["m/s"]}'),
 ("V5", H, "the unit dropped in the case description", "return quantity.value(value, unit) if", 'return float(value.split()[0]) if'),
 ("V6", H, "no units in a list", "out = [_number(v, key.unit) for v in items]", "out = [_number(v) for v in items]"),
 ("V7", X, "a unit as its own list entry", "        text = joined(text) ", "        text = text "),
 ("V8", E, "--height without units", "(m, or 20ft)\", quantity.length)", "(m, or 20ft)\", float)"),
 ("V9", C, "--speed without units", 'q.add_argument("--speed", type=quantity.speed', 'q.add_argument("--speed", type=float'),
 ("V10", V, "square cells assumed in the fill", "wx, wy = 1.0, (dx / dy) ** 2", "wx, wy = 1.0, 1.0"),
 ("V11", V, "the ratio inverted", "(dx / dy) ** 2", "(dy / dx) ** 2"),
 ("V12", V, "the solve stopped early", "TOLERANCE = 1.0e-10", "TOLERANCE = 1.0e-2"),
 ("V13", V, "the distance along x in points", "step = (k * dx) ** 2", "step = k ** 2"),
 ("V14", V, "the distance along the axes only", "        best[:, k:] = np.minimum(best[:, k:], along_y[:, :-k] + step)", "        best[:, k:] = np.minimum(best[:, k:], np.maximum(along_y[:, :-k], step))"),
 ("V15", V, "every void filled", "    out[out > reach * (1.0 + 1.0e-12)] = np.inf\n", ""),
 ("V16", V, "a void at the limit left", "    out[out > reach * (1.0 + 1.0e-12)] = np.inf\n", "    out[out >= reach] = np.inf\n"),
 ("V17", T, "filled after thinning", "            if fill > 0.0:\n                raster, count", "            if fill > 0.0:\n                raster = Raster(raster.x[::2], raster.y[::2], raster.values[::2, ::2], raster.source) if point_spacing else raster\n                raster, count"),
 ("V18", V, "data within the limit but beside the window missed", "near_x, near_y = (int(min(reach / d, n)) + 2 for", "near_x, near_y = (1 for"),
 ("V19", B, "terrain.fill_voids ignored", 'p.border_level, fill=t["fill_voids"], kept=kept)', "p.border_level, kept=kept)"),
 ("V20", T, "a point file accepted", "            if given:\n                raise", "            if False:\n                raise"),
 ("V21", R, "squares of 5 cells from the second retry", "return 2 * ((level + 1) // 2) + 1", "return 2 * (level // 2 + 1) + 1"),
 ("V22", R, "each retry from the first ground", "for n in range(1, level + 1)]", "for n in range(level, level + 1)]"),
 ("V23", R, "the square one point short", "np.minimum(np.arange(n) + half + 1, n)", "np.minimum(np.arange(n) + half, n)"),
 ("V24", R, "points with no data in the mean", "np.maximum(count, 1.0) + level", "((2 * half_x + 1) * (2 * half_y + 1)) + level"),
 ("V25", R, "a stopped run tried again", 'STOPPED = (126, 127, 130, 137, 143) ', "STOPPED = (126,) "),
 ("V26", R, "no retry after diverged in run.sh", "in 0) diverged log.txt || break;", "in 0) break;"),
 ("V27", R, "a retry of a run that is not steady", "?diverged /)}", "?(not steady|diverged) /)}"),
 ("V28", R, "one retry more", '[ "$n" -lt %d ]', '[ "$n" -le %d ]'),
 ("V29", R, "the first deck again", "deck=inputs_smooth$n;", "deck=inputs;"),
 ("V30", R, "the failed log lost", "mv log.txt failed_try$n/", "rm log.txt"),
 ("V31", B, "every deck on the first ground", '            smoother.replace("terrain.file", _rel(os.path.join(case_dir, smooth_retry.terrain_name(level)), run_dir))\n', ""),
 ("V32", B, "the datum moves with the smoothing", "p.margin, p.point_spacing, datum,\n", 'p.margin, p.point_spacing, "lowest",\n'),
 ("V33", B, "the border at the smoothed ground's level", "p.border_flat, p.border_slope, 0.0 if flat is None else flat + datum, fill",
  'p.border_flat, p.border_slope, "mean", fill'),
 ("V34", P, "a sweep accepted", "((len(plan.directions) > 1, \"a sweep", "((False, \"a sweep"),
 ("V35", P, "nests accepted", "(bool(plan.patches), \"nests", "(False, \"nests"),
 ("V36", W, "the window's steps without a retry", "            if level == retries or not", "            if True or not"),
 ("V37", W, "the window tries after every run", "or not smooth_retry.failed(base, step.status):", "or False:"),
 ("V38", W, "the last failure not final", "step.may_fail = level < retries", "step.may_fail = True"),
 ("V39", R, "diverged not a failure in the window", 'return last == "diverged"', "return False"),
 ("V40", K, "directions from grid north", "+ gamma, 1)", ", 1)"),
 ("V41", K, "the direction it blows towards", "math.atan2(-u, -v)", "math.atan2(u, v)"),
 ("V42", K, "speeds in m/s", "factor, unit = 1.0 / UNITS[units]", "factor, unit = 1.0"),
 ("V43", K, "360 written for north", "+ gamma, 1) % 360.0", "% 360.0 + gamma, 1)"),
 ("V44", K, "latitude first", '% (lon, lat))\n    out.append("</Document>', '% (lat, lon))\n    out.append("</Document>'),
 ("V45", K, "names not escaped", "% (_esc(s.name), _esc(", "% (s.name, _esc("),
 ("V46", C, "the KML over the station file", "            if other is not None and os.path.realpath(a.station_kml)", "            if False and os.path.realpath(a.station_kml)"),
 ("V47", S, "a station height in feet as metres", 'value = quantity.value(text, "m") if what == "height" else None', 'value = float(text.split()[0]) if what == "height" and "ft" in text else None'),
 ("V48", L, "the offset subtracted", "datetime.timedelta(hours=utc_offset))", "datetime.timedelta(hours=-utc_offset))"),
 ("V49", L, "winter time all year", ".astimezone(zone).replace(tzinfo=None)", ".astimezone(zone).replace(tzinfo=None) - (zone.dst(when) or datetime.timedelta(0))"),
 ("V50", L, "an hour left out accepted", "if shift != first:", "if shift < first:"),
 ("V51", L, "both options accepted", "if (utc_offset is None) == (name is None):", "if utc_offset is None and name is None:"),
 ("V52", F, "lit from the north-east", "LIGHT = (315.0, 45.0)", "LIGHT = (45.0, 45.0)"),
 ("V53", F, "the relief upside down", "light[2] - light[0] * p - light[1] * q", "light[2] + light[0] * p + light[1] * q"),
 ("V54", F, "the basemap's south row first", "return grey.T[::-1].tobytes()", "return grey.T.tobytes()"),
 ("V55", F, "arrows against the wind", "d + 180.0 if math.isfinite(d)", "d if math.isfinite(d)"),
 ("V56", F, "a scale per axis", "k = min(room[0] / width, room[1] / height)", "k = max(room[0] / width, room[1] / height)"),
 ("V57", F, "the table of objects off by one byte", "        starts.append(len(data))\n", "        starts.append(len(data) + 1)\n"),
 ("V58", F, "brackets not escaped", '.replace(b"(", b"\\\\(")', ""),
 ("V59", F, "at least one cell along the shorter side", "0.5 * min(width, height)", "min(width, height)"),
 ("V60", G, "the clip not in the map's extent", "xs, ys, _ = output_cells(lib.x, lib.y, None, clip)\n        h = float", "xs, ys, _ = output_cells(lib.x, lib.y, None, 0.0)\n        h = float"),
 ("V61", G, "--resolution ignored for a PDF", '    if resolution is not None and formats == ("pdf",):', "    if False:"),
 ("V62", G, "a field at rest found while writing", '(("kmz", "vector_cells"), ("pdf", "map_cells"))', '(("kmz", "vector_cells"),)'),
 ("V63", G, "knots inverted", '"kts": 3600.0 / 1852.0', '"kts": 1852.0 / 3600.0'),
 ("V64", Z, "no letter t in the legend", '    "t": (8, 8, 28, 8, 8, 9, 6)}', "    }"),
 ("V65", R, "Ctrl-C starts the next try", "  trap 'exit 130' INT ", "  : "),
 ("V66", R, "a failed try's plotfile left beside the answer", 'if [ -e "$f" ]; then mv', "if false; then mv"),
 ("V67", R, "the same in the window", "            os.replace(os.path.join(folder, name), os.path.join(away, name))", "            pass"),
 ("V68", V, "a void cut at the window's side", "        if not open_:\n", "        if True:\n"),
 ("V69", V, "voids that do not reach the window filled", "void = _connected(inside, ~known & np.isfinite(far))", "void = ~known & np.isfinite(far)"),
 ("V70", V, "the points beside the window counted", "    void &= inside\n", ""),
 ("V71", V, "the search along x stopped early", "if step >= best.max():", "if step >= best.min() + dx * dx:"),
 ("V72", T, "the squares cut at the window's side", "west, south = max(ii[0] - sum(halves[0]), 0), max(jj[0] - sum(halves[1]), 0)", "west, south = ii[0], jj[0]"),
 ("V73", T, "the height of a square's half taken from the first alone", "ii[-1] + sum(halves[0]) + 1]", "ii[-1] + 1]"),
 ("V74", B, "smoothed ground above the top accepted", "self._below_top(self.smooth_terrain[-1].highest,", "self._below_top(0.0,"),
 ("V75", F, "a long title off the page", "_fit(title, 14.0, room[0], 7.0)", "(14.0, title)"),
 ("V76", F, "a long text not cut", "    if size * _width(what) > room * (1.0 + 1.0e-9):", "    if False:"),
 ("V77", G, "a folder name on the map", 'geo.source.split(" (")[0])', "geo.source)"),
 ("V78", Z, "control characters in a KML", '    text = re.sub(', '    re.sub('),
 ("V79", E, "--top without units", '(m, or 6000ft)", quantity.length)', '(m, or 6000ft)", float)'),
]
COPIED = atm_mutants.COPIED + ("steer_window", "make_steer_case.py", "tiff_to_xyz.py", "steer_input_checker", "test_steer_case.py",
                               "test_steer_stations.py", "test_steer_conveniences.py")


if __name__ == "__main__":
    atm_mutants.M, atm_mutants.COPIED, atm_mutants.TEST = M, COPIED, "test_steer_conveniences"
    atm_mutants.run(set(sys.argv[1:]))
