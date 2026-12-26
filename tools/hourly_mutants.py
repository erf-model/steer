#!/usr/bin/env python3
"""
The mutants (one statement each) of the WRF reader and of the runs per forecast hour (tools/steer_library/wrf.py,
hours.py, hourly.py and forecast.py, tools/make_forecast_runs.py), each run against the self-test
(tools/test_steer_hourly.py) in a scratch copy of the files. Every mutant must make the self-test fail; those of the
WRF reader need netCDF4. The table is in docs/testing.rst.

    python3 tools/hourly_mutants.py [R1 R4 ...]
"""
import os
import sys

import atm_mutants

W, Q, F, H = (os.path.join("steer_library", n) for n in ("wrf.py", "hours.py", "forecast.py", "hourly.py"))
C = "make_forecast_runs.py"
M = [
 ("R1", W, "the wind along WRF's grid", "return lat[at], lon[at], gu * c - gv * s, gv * c + gu * s", "return lat[at], lon[at], gu, gv"),
 ("R2", W, "the turn the wrong way", "gu * c - gv * s, gv * c + gu * s", "gu * c + gv * s, gv * c - gu * s"),
 ("R3", W, "the projection's angle of the wrong sign", "    alpha = -np.radians(cone", "    alpha = np.radians(cone"),
 ("R4", W, "two true latitudes as one", "abs(t1 - t2) < 1.0e-4:", "True:"),
 ("R5", W, "the southern cone as a northern one", "        cone = math.copysign(math.log(", "        cone = abs(math.log("),
 ("R6", W, "the southern polar map as a northern one", "        cone = math.copysign(1.0, t1)", "        cone = 1.0"),
 ("R7", W, "the difference in longitude across 180 degrees", "cone * wrap(lon - float(ds.STAND_LON))", "cone * (lon - float(ds.STAND_LON))"),
 ("R8", W, "the file's angle not used", '    if "COSALPHA" in ds.variables and "SINALPHA" in ds.variables:', "    if False:"),
 ("R9", W, "the start of a restart", '            began = "SIMULATION_START_DATE" if "SIMULATION_START_DATE" in ds.ncattrs() else "START_DATE"', '            began = "START_DATE"'),
 ("R10", W, "seconds cut, not rounded", "(when + datetime.timedelta(seconds=30)).replace(second=0)", "when.replace(second=0)"),
 ("R11", W, "the first time of every file", "ma.asarray(v[n] if v", "ma.asarray(v[0] if v"),
 ("R12", W, "missing values as winds", "np.ma.filled(np.ma.asarray(v[n]", "np.ma.getdata(np.ma.asarray(v[n]"),
 ("R13", W, "files of two runs", "            if different:", "            if False:"),
 ("R14", W, "a missing field's own error", "            if missing:", "            if False:"),
 ("R15", W, "two winds for one time", "                raise LibraryError(\"--wrf-files: %s and %s hold different", "                LibraryError(\"--wrf-files: %s and %s hold different"),
 ("R16", W, "a wind of any speed", "np.nanmax(np.hypot(gu, gv)) > MAX_SPEED:", "False:"),
 ("R17", W, "an idealized run", "        if int(ds.MAP_PROJ) == 0 or np.ptp(lat) == 0.0 or np.ptp(lon) == 0.0:", "        if False:"),
 ("R18", W, "an hour the files do not hold", "    if absent:", "    if False:"),
 ("R19", W, "the last hour left out", "range(first, last + 1, step)", "range(first, last, step)"),
 ("R20", W, "files without times", "    if not frames:", "    if False:"),
 ("R21", Q, "--cycle taken and ignored with WRF", "            if given is not None:\n                raise LibraryError(\"%s: not with", "            if False:\n                raise LibraryError(\"%s: not with"),
 ("R22", Q, "--wrf-files ignored with another model", "    if a.wrf_files is not None:", "    if False:"),
 ("R23", Q, "the minutes of the start left out of the names", "STAMP if self.cycle.minute == 0 else \"%Y%m%dT%H%MZ\"", "STAMP"),
 ("R24", F, "rows and columns exchanged in the interpolation", "a * (1 - b) * w[j0, i0 + 1] + (1 - a) * b * w[j0 + 1, i0]\n                          +",
  "a * (1 - b) * w[j0 + 1, i0] + (1 - a) * b * w[j0, i0 + 1]\n                          +"),
 ("R25", F, "one step of Newton's method", "    for _ in range(50):", "    for _ in range(1):"),
 ("R26", F, "points outside the model's grid", "            return a, b, (j0, i0) if inside else None", "            return a, b, (j0, i0)"),
 ("R27", F, "a fine model not averaged", "        m = max(1, math.ceil(", "        m = min(1, math.ceil("),
 ("R28", F, "the places half a step off", "((np.arange(m) + 0.5) / m - 0.5)", "(np.arange(m) / m - 0.5)"),
 ("R29", F, "a hole in the model's wind", "        if not np.isfinite(total).all():", "        if False:"),
 ("R30", F, "places two spacings apart", "math.ceil(cell / (2.0 * min(", "math.ceil(cell / (4.0 * min("),
 ("R31", H, "the height of the case's wind", "abs(height - HEIGHT) > 1.0e-9:", "False:"),
 ("R32", H, "grids of the case replaced", "    if given:\n", "    if False:\n"),
 ("R33", H, "nests accepted", "    if raw.get(\"nests\"):", "    if False:"),
 ("R34", H, "no note of the wind that is not used", "for k in REPLACED if wind.pop(k, None) is not None]", "for k in REPLACED if wind.pop(k, None) is not None and False]"),
 ("R35", H, "the case checked after the download", "            trial = build(*validate(_with(raw, \"trial\", scratch, *files)), base_dir=base)", "            trial = __import__(\"types\").SimpleNamespace(notes=[], errors=0)"),
 ("R36", H, "a case with no place on the map", "        if frame.zone is None:", "        if False:"),
 ("R37", H, "a full folder written into", " and os.listdir(out_dir) and not overwrite:", " and False:"),
 ("R38", H, "the direction the wind blows towards", "np.degrees(np.arctan2(-u, -v))", "np.degrees(np.arctan2(u, v))"),
 ("R39", H, "rasters that end inside the domain", "/ cell - 1.0e-9)) + 1)", "/ cell - 1.0e-9)))"),
 ("R40", H, "rasters as coarse as the model", "/ FINER)", ")"),
 ("R41", H, "refused hours left out unasked", "        if skipped and (not skip or not ready):", "        if not ready:"),
 ("R42", H, "a refused hour stops the others", "        if skipped and (not skip or not ready):", "        if skipped:"),
 ("R43", H, "run.sh stops at the first error", "|| failed=\"$failed $hour\"", "|| exit 1"),
 ("R44", H, "run.sh drops the arguments", "\"./$hour/run.sh\" \"$@\"", "\"./$hour/run.sh\""),
 ("R45", H, "a run that is not steady", "            if status not in (\"steady\", NO_SOLVE):", "            if False:"),
 ("R46", H, "a case written again since its run", "    if not ran.startswith(now.rstrip(b\"\\n\")):", "    if False:"),
 ("R47", H, "a run with arguments refused", "    if not ran.startswith(now.rstrip(b\"\\n\")):", "    if ran != now:"),
 ("R48", H, "hours of two meshes", "        elif len(x) != len(first[0].x)", "        elif False and len(x) != len(first[0].x)"),
 ("R49", H, "a field that is not finite", "        if not (np.isfinite(u).all() and np.isfinite(v).all()):", "        if False:"),
 ("R50", H, "the misfit at the output's height", "dict(u=u[-1], v=v[-1]), scale)", "dict(u=u[0], v=v[0]), scale)"),
 ("R51", H, "the misfit squared", "math.sqrt(((f * got - o) ** 2).sum() / len(o))", "((f * got - o) ** 2).sum() / len(o)"),
 ("R52", H, "UTC in the .atm", "        rows.append((local(h.valid, zone), made[0]", "        rows.append((h.valid, made[0]"),
 ("R53", H, "the grids' names without the hour", "\"%s_%s\" % (prefix, h.label)", "\"%s_%s\" % (prefix, got.hours[0].label)"),
 ("R54", H, "--cloud-cover ignored", "    if cloud is not None:", "    if False:"),
 ("R55", H, "unsteady hours left out unasked", "    if skipped and (not skip or not hours):", "    if not hours:"),
 ("R56", C, "the options checked after the runs are read", "    hours.check_outputs(a)\n", ""),
 ("R57", C, "no note for one point", "    if min(h.row[0] for h in got.hours) == 1:", "    if False:"),
 ("R58", C, "--skip-refused ignored in collect", "a.height, a.skip_refused, not a.no_scale)", "a.height, False, not a.no_scale)"),
 ("R59", C, "--set ignored", "a.out, a.assignments, a.overwrite", "a.out, (), a.overwrite"),
 ("R60", H, "a run without a solve refused", "== \"none\":\n        return NO_SOLVE", "== \"off\":\n        return NO_SOLVE"),
 ("R61", H, "a run without a solve that was cut off", "    if found is None or not ended or", "    if found is None or"),
 ("R62", H, "the deck checker after the download", "        if trial.errors:", "        if False:"),
 ("R63", H, "the old list kept while writing", "        for old in (INDEX, \"run.sh\"):", "        for old in ():"),
 ("R64", H, "a file in the place of a folder", "        if blocked:", "        if False:"),
 ("R65", H, "no note of the hours that stay", "        if left:", "        if False:"),
 ("R66", H, "a section that is not one", "        if not isinstance(raw.get(section) or {}, dict):", "        if False:"),
 ("R67", H, "the model's points only as far as the corners", "place.reach + 2.0 * max(plan.dx, plan.dy)", "place.reach"),
 ("R68", W, "the first time of a minute", " or off < nearest[_minute(when)][0]:", ":"),
 ("R69", W, "a cut-off file", "        if not (np.abs(c ** 2 + s ** 2 - 1.0) < 1.0e-3).all():", "        if False:"),
 ("R70", H, "the factor upside down", "    return along / float((got * got).sum())", "    return float((got * got).sum()) / along"),
 ("R71", H, "the factor over the model's wind", "    return along / float((got * got).sum())", "    return along / float((o * o).sum())"),
 ("R72", H, "the grids not scaled", "u, v = row[-2] * u[0], row[-2] * v[0]", "u, v = u[0], v[0]"),
 ("R73", H, "the grids at 10 m, not at the height", "u, v = row[-2] * u[0], row[-2] * v[0]", "u, v = row[-2] * u[-1], row[-2] * v[-1]"),
 ("R74", H, "a wind against the model's", "    if not along > ALONG * size:", "    if False:"),
 ("R75", H, "a run that does not scale", "        if got != neutral and not (neutral == \"0\" and _zero(got)):", "        if False:"),
 ("R76", H, "the misfit of the run after the factor", "for f in (1.0, factor)]", "for f in (factor, factor)]"),
 ("R77", H, "the scaled misfit without the factor", "for f in (1.0, factor)]", "for f in (1.0, 1.0)]"),
 ("R78", H, "one hour without a factor stops all", "            skipped.append((e, str(err)))\n            continue\n        u, v", "            raise\n        u, v"),
 ("R79", C, "--no-scale ignored", "a.skip_refused, not a.no_scale)", "a.skip_refused, True)"),
 ("R80", C, "no note of a large factor", "        if not 1.0 / hourly.FAR <= h.row[-2] <= hourly.FAR:", "        if False:"),
 ("R81", H, "the checks of the factor made without it", "            if scale:\n", "            if True:\n"),
 ("R82", H, "a wind almost across the model's", "    if not along > ALONG * size:", "    if not along > 0.0:"),
 ("R83", H, "run.sh's arguments not read", "if key in given else index", "if False else index"),
 ("R84", H, "a gravity the deck leaves out", "\"9.81\" if solve else \"0\"", "\"0\""),
 ("R85", H, "a run without a solve needs gravity", "\"9.81\" if solve else \"0\"", "\"9.81\""),
 ("R86", H, "0. and 0 0 0 not taken for 0", "        return all(float(word) == 0.0 for word in text.split())", "        return False"),
 ("R87", H, "one component of 0 taken for a force of 0", "return all(float(word) == 0.0", "return any(float(word) == 0.0"),
 ("R88", C, "no note above 1.5", "        if not 1.0 / hourly.FAR <= h.row[-2] <= hourly.FAR:", "        if not 1.0 / hourly.FAR <= h.row[-2]:"),
 ("R89", C, "no note below 1/1.5", "        if not 1.0 / hourly.FAR <= h.row[-2] <= hourly.FAR:", "        if not h.row[-2] <= hourly.FAR:"),
 ("R90", C, "one name for the scaled and the unscaled files", "\"_unscaled\" * a.no_scale", "\"\""),
 ("R91", C, "the factor and the misfit exchanged", "tuple(h.row[7:])", "tuple(h.row[:6:-1])"),
]
COPIED = atm_mutants.COPIED + ("steer_input_checker", "make_forecast_runs.py", "make_steer_case.py", "test_steer_library.py",
                               "test_steer_stations.py",
                               "test_steer_forecast.py", "test_steer_hourly.py")


if __name__ == "__main__":
    atm_mutants.M, atm_mutants.COPIED, atm_mutants.TEST = M, COPIED, "test_steer_hourly"
    atm_mutants.run(set(sys.argv[1:]))
