#!/usr/bin/env python3
"""
The mutants (one statement each) of the forecast hours of weather models (tools/steer_library/nwp.py and forecast.py
and the forecast command of tools/make_steer_library.py), each run against the self-test
(tools/test_steer_forecast.py) in a scratch copy of the files. Every mutant must make the self-test fail; those of
the GRIB reader (V29 to V33 and V70) need eccodes. The table is in docs/testing.rst.

    python3 tools/forecast_mutants.py [V1 V4 ...]
"""
import os
import sys

import atm_mutants

N, F, C = os.path.join("steer_library", "nwp.py"), os.path.join("steer_library", "forecast.py"), "make_steer_library.py"
H = os.path.join("steer_library", "hours.py")
M = [
 ("V1", N, "grid winds not turned", '        if a["uvRelativeToGrid"]:', "        if False:"),
 ("V2", N, "winds turned that are east and north already", '        if a["uvRelativeToGrid"]:', "        if True:"),
 ("V3", N, "the turn the wrong way", "u * np.cos(gamma) + v * np.sin(gamma), -u * np.sin(gamma) + v * np.cos(gamma)",
  "u * np.cos(gamma) - v * np.sin(gamma), u * np.sin(gamma) + v * np.cos(gamma)"),
 ("V4", N, "the turn without the cone's constant", 'np.radians(math.sin(math.radians(a["Latin1InDegrees"])) * wrap(',
  "np.radians(wrap("),
 ("V5", N, "longitudes 0 to 360 not wrapped", "    return (np.asarray(degrees) + 180.0) % 360.0 - 180.0", "    return np.asarray(degrees)"),
 ("V6", N, "NBM's direction as the one the wind blows towards", 'u, v = -a["values"] * np.sin(angle), -a["values"] * np.cos(angle)',
  'u, v = a["values"] * np.sin(angle), a["values"] * np.cos(angle)'),
 ("V7", N, "a maximum read as the wind", '           and f["stepType"] == "instant" and f', "           and f"),
 ("V8", N, "the spread read as the wind", ' and f["productDefinitionTemplateNumber"] == 0]', "]"),
 ("V9", N, "another height read as 10 m", ' and f["level"] == 10\n', "\n"),
 ("V10", N, "two fields of one name", '        if f["shortName"] in by:', "        if False:"),
 ("V11", N, "u and v of different times", "        if a[k] != b[k]:", "        if False:"),
 ("V12", N, "two standard parallels accepted", 'abs(a["Latin1InDegrees"] - a["Latin2InDegrees"]) > 1.0e-6', "False"),
 ("V13", N, "any grid accepted", 'if a["gridType"] not in ("lambert", "regular_ll") or', "if"),
 ("V14", N, "a missing value read as a wind", "    if fastest > MAX_SPEED:", "    if False:"),
 ("V15", N, "alternate rows left as stored", "    out[1::2] = out[1::2, ::-1]\n", ""),
 ("V16", N, "straight rows turned round", "    if after > before:", "    if False:"),
 ("V17", N, "the site at the edge accepted", "    if rows[0] < 0 or rows[-1] >= nj or not globe and (columns[0] < 0 or columns[-1] >= ni):", "    if False:"),
 ("V18", N, "the globe with an edge at Greenwich", "    globe = np.ptp(lat[0])", "    globe = False and np.ptp(lat[0])"),
 ("V19", N, "no margin around the points", "MARGIN = 2 ", "MARGIN = 0 "),
 ("V20", N, "the reach in longitude without the latitude", " * math.cos(math.radians(site[0]))", ""),
 ("V21", N, "a cycle the model does not run", "    if cycle.hour not in m.cycles:", "    if False:"),
 ("V22", N, "the long forecasts from every cycle", "m.last_long if cycle.hour in m.long_cycles else m.last", "m.last_long"),
 ("V23", N, "NBM from hour 0", '"co", SPEED, ALL, 1, 264,', '"co", SPEED, ALL, 0, 264,'),
 ("V24", N, "LAST not reached by the steps", "    if step < 1 or (last - first) % step:", "    if step < 1:"),
 ("V25", N, "the last hour left out", "range(first, last + 1, step)", "range(first, last, step)"),
 ("V26", N, "a missing hour passed over", "    if why:\n", "    if False:\n"),
 ("V27", N, "every hour asked for after a first failure", "    if len(leads) > 1 and (again or not why):", "    if len(leads) > 1:"),
 ("V28", N, "herbie's lines printed", "contextlib.redirect_stdout(io.StringIO())", "contextlib.nullcontext()"),
 ("V29", N, "the file's hour not checked", "    if valid != cycle + datetime.timedelta(hours=lead):", "    if False:"),
 ("V30", N, "NBM's stored rows used", 'straight_rows(a, path) if f["alternativeRowScanning"] else a', "a"),
 ("V31", N, "the grid as columns by rows", 'shape = (f["Nj"], f["Ni"])', 'shape = (f["Ni"] * f["Nj"], 1)'),
 ("V32", N, "a damaged file's own error", "    except (OSError, ValueError, ec.CodesInternalError) as err:", "    except ZeroDivisionError as err:"),
 ("V33", N, "the first grid's places for every file", '                    if f["md5GridSection"] not in _places:\n                        _places.clear()\n',
  '                    if _places:\n                        _places[f["md5GridSection"]] = list(_places.values())[0]\n                    if not _places:\n'),
 ("V34", F, "the wind of one column, not the cell's mean", "max(point.half[0], 0.5000001 * dx)", "0.5000001 * dx"),
 ("V35", F, "a cell of twice the width", "return tuple(0.25 * math.hypot", "return tuple(0.5 * math.hypot"),
 ("V36", F, "a cell between the columns", "max(point.half[1], 0.5000001 * dy)", "point.half[1]"),
 ("V37", F, "true north taken as grid north", "        gamma = np.radians(stations.grid_convergence(hour.lat, hour.lon, f.zone))", "        gamma = 0.0 * hour.lat"),
 ("V38", F, "the convergence added", "np.cos(gamma) * hour.u - np.sin(gamma) * hour.v,\n                np.sin(gamma) * hour.u + np.cos(gamma) * hour.v)",
  "np.cos(gamma) * hour.u + np.sin(gamma) * hour.v,\n                -np.sin(gamma) * hour.u + np.cos(gamma) * hour.v)"),
 ("V39", F, "points outside the domain", "        inside = (x >= self.x[0]) & (x <= self.x[-1]) &", "        inside = (x >= self.x[0]) &"),
 ("V40", F, "a point without a wind used", "np.argwhere(inside & np.isfinite(u + v))", "np.argwhere(inside)"),
 ("V41", F, "the nearest point for the centre's", "        di, dj = np.linalg.solve(slope, [self.centre[0] - x[j, i], self.centre[1] - y[j, i]])", "        di, dj = 0.0, 0.0"),
 ("V42", F, "the centre's neighbour on the wrong side", "i0, j0 = i - (di < 0.0), j - (dj < 0.0)", "i0, j0 = i, j"),
 ("V43", F, "a centre without a wind", "        if not np.isfinite(mean).all():", "        if False:"),
 ("V44", F, "a library without 10 m", "        if min(abs(h - HEIGHT) for h in lib.heights) > stations.HEIGHT_TOL:", "        if False:"),
 ("V45", F, "a library with no place on the map", "        if frame.zone is None:", "        if False:"),
 ("V46", F, "the case not checked", "        self.note = stations.check_case(lib)", "        self.note = None"),
 ("V47", F, "the first points' winds for every hour", "        if key not in self.winds:", "        key = 0\n        if key not in self.winds:"),
 ("V48", F, "a direction rounded past a sector", "            return s[\"direction\"]\n    return rounded", "            pass\n    return rounded"),
 ("V49", F, "a calm hour as a wind", "        if best is None or round(best.speed, 3) <= 0.0:", "        if best is None:"),
 ("V50", F, "the mean of the speeds as the vector's", "len(points), mean, math.hypot(mu, mv),", "len(points), mean, mean,"),
 ("V51", F, "the schedule in UTC", "    return [(local(r.valid, zone), r.fit_direction", "    return [(r.valid, r.fit_direction"),
 ("V52", F, "the report's local time in UTC", "    return [[r.valid.strftime(TIME), local(r.valid, zone).strftime(TIME)", "    return [[r.valid.strftime(TIME), r.valid.strftime(TIME)"),
 ("V53", F, "the model's wind in the schedule", "    return [(local(r.valid, zone), r.fit_direction, r.fit_speed, None)", "    return [(local(r.valid, zone), r.direction, r.speed, None)"),
 ("V54", F, "no edge of the library", "        edge = stations.at_edge(winds, best)", "        edge = False"),
 ("V55", F, "a speed not rounded", "best.v.mean()), round(best.speed, 3)", "best.v.mean()), best.speed"),
 ("V56", os.path.join("steer_library", "localtime.py"), "local time subtracted", "datetime.timedelta(hours=utc_offset))", "datetime.timedelta(hours=-utc_offset))"),
 ("V57", os.path.join("steer_library", "localtime.py"), "any --utc-offset", "        if not (-12.0 <= utc_offset <= 14.0 and (4.0 * utc_offset).is_integer()):", "        if False:"),
 ("V58", H, "options without --grids ignored", "            if given is not None:\n                raise LibraryError(\"%s: only used with --grids\" % option)\n        return",
  "            pass\n        return"),
 ("V59", H, "--grids without a height", "    if a.height is None or a.speed_units is None:", "    if False:"),
 ("V60", H, "the units checked after the download", "    atm.units_keyword(a.speed_units, a.height)\n", ""),
 ("V61", C, "--cloud-cover ignored", "                                             a.speed_units, a.prj, a.cloud_cover)\n        print(\"atm: %d lines; corner",
  "                                             a.speed_units, a.prj, None)\n        print(\"atm: %d lines; corner"),
 ("V62", H, "--grib-dir ignored", "self.leads, site, reach, self.grib_dir)", "self.leads, site, reach, None)"),
 ("V63", C, "the report over the schedule", "    if a.report and a.schedule and os.path.realpath", "    if False and os.path.realpath"),
 ("V64", H, "the output folder not checked", "    if path is not None and (os.path.isdir(path) or not", "    if False and (os.path.isdir(path) or not"),
 ("V65", H, "a file as a folder", "    if path is not None and os.path.exists(path) and not os.path.isdir(path):", "    if False:"),
 ("V66", C, "no note for one point", "    if min(r.points for r in rows) == 1:", "    if False:"),
 ("V67", C, "no note at the edge", "    edge = [\"%g\" % r.lead for r in rows if r.edge]", "    edge = []"),
 ("V68", H, "any --cycle", "    cycle = nwp.parse_cycle(a.cycle)", "    cycle = __import__(\"datetime\").datetime(2025, 12, 31, 18)"),
 ("V69", C, "the prefix checked after the download", "        atm.check_names(prefix)\n    if site.note", "    if site.note"),
 ("V70", N, "one field of a message", "    ec.codes_grib_multi_support_on() ", "    ec.codes_grib_multi_support_off() "),
 ("V71", N, "kept files not used", "        if os.path.isfile(path):", "        if False:"),
 ("V72", N, "a damaged kept file refused", "            with contextlib.suppress(BadFile): ", "            with contextlib.suppress(KeyError): "),
 ("V73", N, "files not kept", "            if folder:\n", "            if False:\n"),
 ("V74", N, "no second try", "    if again:\n", "    if False:\n"),
 ("V75", N, "the other hours left out after a damaged first", "(again or not why)", "not why"),
 ("V76", N, "herbie's own setting for files already there", "priority=SOURCES, overwrite=False)", "priority=SOURCES, overwrite=True)"),
 ("V77", N, "hours started after the time is over", "                    while True:\n                        todo.get_nowait()", "                    while False:\n                        todo.get_nowait()"),
 ("V78", N, "the downloads left behind", "            shutil.rmtree(scratch, ignore_errors=True)", "            pass"),
 ("V79", N, "the archive's note after a failed connection", "NOTES.get(model, \"\") if why[first] == ABSENT else \"\"", "NOTES.get(model, \"\")"),
 ("V80", F, "one point wherever it lies", "FEW = 4 ", "FEW = 1 "),
 ("V81", F, "a wind the library does not hold", "        if edge and best.rms > 0.5", "        if False and best.rms > 0.5"),
 ("V82", F, "the refusal at half the angle", "best.rms > 0.5 * math", "best.rms > 0.25 * math"),
 ("V83", F, "no steady sector seen after the download", "        if not any(s[\"converged\"] for s in lib.sectors):", "        if False:"),
 ("V84", F, "the mean vector as the model's speed", "len(points), mean, math.hypot(mu, mv),", "len(points), math.hypot(mu, mv), math.hypot(mu, mv),"),
 ("V85", F, "the reference speed as the library's over the cells", "math.hypot(best.u.mean(), best.v.mean())", "2.0 * best.speed"),
 ("V86", H, "an empty option", "    if given is not None and not given.strip():", "    if False:"),
 ("V87", H, "a file that cannot be written", "    if path is not None and not os.access(path if", "    if False and not os.access(path if"),
 ("V88", H, "a folder that cannot be written", "    if path is not None and os.path.isdir(path) and not os.access(path, os.W_OK):", "    if False:"),
 ("V89", H, "--prj read after the download", "    grids.read_prj(a.prj)\n", ""),
 ("V90", F, "the reference height left out of the schedule", "% (title, height, above))", "% (title, 0.0, above))"),
]
COPIED = atm_mutants.COPIED + ("test_steer_stations.py", "test_steer_forecast.py", "testdata")


if __name__ == "__main__":
    atm_mutants.M, atm_mutants.COPIED, atm_mutants.TEST = M, COPIED, "test_steer_forecast"
    atm_mutants.run(set(sys.argv[1:]))
