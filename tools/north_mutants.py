#!/usr/bin/env python3
"""
The mutants (one statement each) of latitude and longitude points, EPSG:4326 grids and directions from true north
(tools/steer_library/geographic.py, tools/steer_case and the options of tools/make_steer_library.py), each run against
the self-test (tools/test_steer_north.py) in a scratch copy of the files. Every mutant must make the self-test fail.
The table is in docs/testing.rst.

    python3 tools/north_mutants.py [T1 T4 ...]
"""
import os
import sys

import atm_mutants

L, S = "steer_library", "steer_case"
E, G, T, H, I = (os.path.join(L, n) for n in ("geographic.py", "grids.py", "geotiff.py", "shapefile.py", "index.py"))
U, W, P, Y, B = (os.path.join(S, n) for n in ("geo.py", "wind.py", "plan.py", "schema.py", "builder.py"))
R, C = os.path.join(S, "library.py"), "make_steer_library.py"
M = [
 ("T1", U, "the convergence without the latitude", "np.arctan(np.tan(dlam) * np.sin(np.radians(lat)))", "np.arctan(np.tan(dlam))"),
 ("T2", U, "the convergence as (lon - lon0) sin(lat)", "np.degrees(np.arctan(np.tan(dlam) * np.sin(np.radians(lat))))",
  "np.degrees(dlam * np.sin(np.radians(lat)))"),
 ("T3", U, "the zone's west edge as its meridian", "(6.0 * zone - 183.0))\n    return np.degrees(np.arctan(",
  "(6.0 * zone - 186.0))\n    return np.degrees(np.arctan("),
 ("T4", W, "the convergence added to a direction given", "(float(direction) - turn) % 360.0", "(float(direction) + turn) % 360.0"),
 ("T5", W, "the zone of the longitude, not the one given", 'd.get("utm_zone") or geo.utm_zone(lon)', "geo.utm_zone(lon)"),
 ("T6", W, "the folders named after the grid's directions", '(from_grid_north(d, turn), "dir_" + direction_label(d), d)',
  '(from_grid_north(d, turn), "dir_" + direction_label(from_grid_north(d, turn)), d)'),
 ("T7", P, "the deck's direction not turned", "directions = [wind.from_grid_north(v, plan.north_turn) for v in directions]",
  "directions = list(directions)"),
 ("T8", P, "true without a latitude and longitude accepted",
  'if w["direction_north"] == "true" and case["domain"]["center_lat_lon"] is None:', "if False:"),
 ("T9", P, "direction_north with a direction grid ignored", 'if plan.wind_grid and "wind.direction_north" in given:', "if False:"),
 ("T10", Y, "an unquoted true refused", 'if value is True and "true" in key.choices:', "if False:"),
 ("T11", B, "no note of the turn", "    if plan.north_turn:\n", "    if False:\n"),
 ("T12", R, "the collected directions as given", "[r[0] for r in runs]", "[r[2] for r in runs]"),
 ("T13", E, "a point's longitude first", "utm.latlon_to_utm(lat, lon, geo.zone, geo.south)\n        out.append",
  "utm.latlon_to_utm(lon, lat, geo.zone, geo.south)\n        out.append"),
 ("T14", E, "a point in the northern frame always", "utm.latlon_to_utm(lat, lon, geo.zone, geo.south)\n        out.append",
  "utm.latlon_to_utm(lat, lon, geo.zone, False)\n        out.append"),
 ("T15", E, "a point in its own zone", "utm.latlon_to_utm(lat, lon, geo.zone, geo.south)\n        out.append",
  "utm.latlon_to_utm(lat, lon, utm.utm_zone(lon), geo.south)\n        out.append"),
 ("T16", E, "a latitude out of range accepted", "if not (-90.0 <= lat <= 90.0 and -180.0 <= lon <= 180.0):", "if False:"),
 ("T17", E, "a case with no zone accepted", "    if geo.zone is None:\n", "    if False:\n"),
 ("T18", E, "the convergence taken off a written direction", "np.asarray(direction, dtype=float) + turn", "np.asarray(direction, dtype=float) - turn"),
 ("T19", E, "a degree of latitude on the sphere of the semi-major axis", "utm.WGS84_A * (1.0 - e2) / (1.0 - e2 * s * s) ** 1.5", "utm.WGS84_A"),
 ("T20", E, "the extent of the cell centres, not of the cells", "return float(c[0]) - 0.5 * h, float(c[-1]) + 0.5 * h, h", "return float(c[0]), float(c[-1]), h"),
 ("T21", E, "one cell short", "np.arange(n) - 0.5 * (n - 1)", "np.arange(n - 1) - 0.5 * (n - 2)"),
 ("T22", E, "the grid half a cell off", "np.arange(n) - 0.5 * (n - 1)", "np.arange(n) - 0.5 * n"),
 ("T23", E, "an extent across 180 degrees accepted", "if lon.max() - lon.min() > 180.0:", "if False:"),
 ("T24", E, "a value outside the domain", "np.where(self.inside, value, np.nan)", "value"),
 ("T25", E, "the nearest column, not the bilinear value", "np.clip((p - c[i]) / (c[i + 1] - c[i]), 0.0, 1.0)", "np.round(np.clip((p - c[i]) / (c[i + 1] - c[i]), 0.0, 1.0))"),
 ("T26", E, "values extrapolated in the outer half column", "np.clip((p - c[i]) / (c[i + 1] - c[i]), 0.0, 1.0)", "(p - c[i]) / (c[i + 1] - c[i])"),
 ("T27", E, "the longitude not wrapped", "np.where((lon < -180.0) | (lon >= 180.0), np.mod(lon + 180.0, 360.0) - 180.0, lon)", "lon"),
 ("T28", E, "four decimals in a corner in degrees", "    digits = 10 ", "    digits = 4 "),
 ("T29", G, "geographic grids from grid north", "CALM_FRACTION * speed), sample.turn)", "CALM_FRACTION * speed), 0.0)"),
 ("T30", G, "geographic speeds in m/s whatever the units", "speed, turn = speed * factor, sample.turn", "speed, turn = speed, sample.turn"),
 ("T31", G, "projected grids from grid north always", '            if plan["true_north"]:\n                gx,', "            if False:\n                gx,"),
 ("T32", G, "the shapefile's dir from grid north always", '            if plan["true_north"]:\n                given =', "            if False:\n                given ="),
 ("T33", H, "the arrows turned with dir", "(directions(float(named[i]))[:1] + directions(float(direction[i]))[1:])", "directions(float(named[i]))"),
 ("T34", G, "the CSV from grid north always", "        values = {n: geographic.turned(", "        _ = {n: geographic.turned("),
 ("T35", G, "the ensemble's mean direction not turned", 'DIRECTION_COLUMNS = ("direction", "mean_direction")', 'DIRECTION_COLUMNS = ("direction",)'),
 ("T36", G, "latitude and longitude always in the CSV", "    if lat_lon:\n", "    if geo.zone is not None:\n"),
 ("T37", G, "the UTM code in a geographic GeoTIFF", "            epsg = geographic.EPSG\n", "            pass\n"),
 ("T38", T, "a geographic GeoTIFF called projected", "2 if degrees else 1", "1"),
 ("T39", T, "no angular unit", "        keys.append((2054, 0, 1, 9102))                            # GeogAngularUnits: degree\n", ""),
 ("T40", G, "the projection's .prj beside a geographic grid", "write_grid(path, xs, ys, value, place, prj_text)", "write_grid(path, xs, ys, value, geo, prj_text)"),
 ("T41", G, "geographic files without -4326", "geographic.Geographic(), geographic.SUFFIX", 'geographic.Geographic(), ""'),
 ("T42", G, "--output-north grid accepted for geographic grids", '        if output_north == "grid":', "        if False:"),
 ("T43", G, "--prj accepted for geographic grids", "        if prj:\n            raise LibraryError(\"--prj: not with --grid", "        if False:\n            raise LibraryError(\"--prj: not with --grid"),
 ("T44", I, "the index with the directions as given", '"direction": direction % 360.0, "folder": folder', '"direction": _ % 360.0, "folder": folder'),
 ("T45", C, "query's direction not turned", "    direction = from_grid_north(a.direction, a.turn)", "    direction = a.direction"),
 ("T46", C, "the schedule's directions not turned", "[(when, from_grid_north(d, a.turn), s, c)", "[(when, d, s, c)"),
 ("T47", C, "the members' directions not turned", "[(from_grid_north(d, a.turn), s, w) for d, s, w in members]", "list(members)"),
 ("T48", C, "the printed direction from grid north", "geographic.turned(frm, geographic.turn_at(geo, x, y))", "geographic.turned(frm, 0.0)"),
 ("T49", C, "--output-north true accepted with --atm", '        if a.atm and a.output_north == "true":', "        if False:"),
 ("T50", C, "geographic grids accepted with --atm", '        if (a.atm or a.cloud_cover is not None) and a.grid_coordinates != "projected":', "        if False:"),
 ("T51", C, "--point-coordinates ignored without a point", '    if a.point_coordinates != "case" and not', "    if False and not"),
 ("T52", C, "ensemble's --output-north ignored without a file", '    if a.command == "ensemble" and a.output_north and not', "    if False and not"),
 ("T53", C, "--grid-coordinates ignored without --grids", '        if a.grid_coordinates != "projected":\n            raise LibraryError("--grid-coordinates: only', '        if False:\n            raise LibraryError("--grid-coordinates: only'),
 ("T54", C, "the default name the same for both norths", 'true = "_true" if', 'true = "" if'),
 ("T55", C, "build's --point-coordinates ignored without a point", "                if a.reference_point is None:\n                    raise LibraryError(", "                if a.reference_point is None:\n                    return 0\n                    raise LibraryError("),
 ("T56", G, "geographic grids with neither asc nor tif ignored", '        if not rasters:\n            raise LibraryError("--grid-coordinates geographic: of', '        if False:\n            raise LibraryError("--grid-coordinates geographic: of'),
 ("T57", G, "the shapefile from grid north beside geographic grids", '"true" or coordinates == "geographic")\n    if', '"true")\n    if'),
 ("T58", C, "the CSV from grid north beside geographic grids", '        a.output_north = "true" ', "        pass "),
 ("T59", P, "true with a given geostrophic wind accepted", '        if case["atmosphere"]["geostrophic_wind"] is not None:\n            problems.append("wind.direction_north',
  '        if False:\n            problems.append("wind.direction_north'),
 ("T60", P, "true with a profile table accepted", '        if w["profile"] == "table":\n            problems.append("wind.direction_north',
  '        if False:\n            problems.append("wind.direction_north'),
 ("T61", W, "a flag true in case_resolved.yaml read as grid north", 'not in ("true", True)', '!= "true"'),
 ("T62", C, "no note of the case's north", 'elif hasattr(a, "direction_north") and _case_from_true_north(lib):', "elif False:"),
 ("T63", W, "360 for a hair below the meridian's 0", "0.0 if out >= 360.0 else out", "out"),
]
# test_steer_case.py's helpers are used, test_steer_gis.py's case and TIFF reader too
COPIED = atm_mutants.COPIED + ("make_steer_case.py", "test_steer_north.py", "test_steer_library.py",
                               "test_steer_case.py", "test_steer_gis.py",
                               "tiff_to_xyz.py")


if __name__ == "__main__":
    atm_mutants.M, atm_mutants.COPIED, atm_mutants.TEST = M, COPIED, "test_steer_north"
    atm_mutants.run(set(sys.argv[1:]))
