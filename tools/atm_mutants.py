#!/usr/bin/env python3
"""
The mutants (one statement each) of the fire-behaviour files (tools/steer_library/atm.py and their options in
tools/make_steer_library.py), each run against the self-test (tools/test_steer_atm.py) in a scratch copy of the
files. Every mutant must make the self-test fail. The table is in docs/testing.rst.

    python3 tools/atm_mutants.py [F1 F4 ...]
"""
import os
import shutil
import subprocess
import sys
import tempfile

A, C = os.path.join("steer_library", "atm.py"), "make_steer_library.py"
M = [
 ("F1", A, "the earlier keyword in every file", "lines = [WINDS_AND_CLOUDS if width == 4 else WINDS, keyword]",
  "lines = [WINDS_AND_CLOUDS, keyword]"),
 ("F2", A, "ENGLISH for km/h", '"kph": ("METRIC", 10.0, "10 m")', '"kph": ("ENGLISH", 10.0, "10 m")'),
 ("F3", A, "mph at 10 m accepted", '"mph": ("ENGLISH", 6.096, "20 ft (6.096 m)")', '"mph": ("ENGLISH", 10.0, "20 ft (6.096 m)")'),
 ("F4", A, "any height accepted", "and abs(float(height) - need) <= HEIGHT_TOL):", "and abs(float(height) - need) <= 1.0e9):"),
 ("F5", A, "day before month", "stamp = NO_TIME if when is None else (when.month, when.day, when.hour, when.minute)",
  "stamp = NO_TIME if when is None else (when.day, when.month, when.hour, when.minute)"),
 ("F6", A, "the time as HH MM", 'lines.append("%02d %02d %02d%02d " % stamp', 'lines.append("%02d %02d %02d %02d " % stamp'),
 ("F7", A, "the grids named with their folders", "    name = os.path.basename(path)\n    if not name or name.split()", "    name = path\n    if not name or name.split()"),
 ("F8", A, "a line with no time as midnight", "NO_TIME = (1, 1, 12, 0)", "NO_TIME = (1, 1, 0, 0)"),
 ("F9", A, "a cloud cover above 100 accepted", "math.isfinite(cloud) and 0.0 <= cloud <= 100.0", "math.isfinite(cloud) and 0.0 <= cloud"),
 ("F10", A, "a negative cloud cover accepted", "math.isfinite(cloud) and 0.0 <= cloud <= 100.0", "math.isfinite(cloud) and cloud <= 100.0"),
 ("F11", A, "the cloud grid as a fraction", 'np.full((len(xs), len(ys)), check_cloud(cloud, "--cloud-cover"))',
  'np.full((len(xs), len(ys)), check_cloud(cloud, "--cloud-cover") / 100.0)'),
 ("F12", A, "equal times accepted in a schedule", "        if out and when <= out[-1][0]:", "        if out and when < out[-1][0]:"),
 ("F13", A, "a schedule of any length", "if out[-1][0] - out[0][0] >= MAX_SPAN:", "if False:"),
 ("F14", A, "a cloud cover on some lines accepted", "if out and (cloud is None) != (out[0][3] is None):", "if False:"),
 ("F15", A, "two winds under one file name", "        if stem in stems.values():", "        if False:"),
 ("F16", A, "a returning wind keyed without the wrap at 360", "return (round(float(direction) % 360.0, 9) % 360.0, float(speed))\n\n\ndef _cells",
  "return (round(float(direction), 9), float(speed))\n\n\ndef _cells"),
 ("F17", A, "the schedule's first cloud cover on every line", "    for (when, direction, speed, _), c in zip(schedule, clouds):",
  "    for (when, direction, speed, _), c in zip(schedule, clouds[:1] * len(schedule)):"),
 ("F18", A, "--cloud-cover with a schedule's own accepted", "    if cloud is not None and schedule[0][3] is not None:", "    if False:"),
 ("F19", A, "the direction grid named as the speed grid", 'named[key] = (made[0], [f for f in made if f.endswith("_ang.asc")][0])',
  "named[key] = (made[0], made[0])"),
 ("F20", A, "the reader takes any keyword", "    if keyword not in (WINDS, WINDS_AND_CLOUDS):\n        raise LibraryError(\"%s: first line",
  "    if False:\n        raise LibraryError(\"%s: first line"),
 ("F21", A, "the reader does not compare the grids' headers", "                elif shape != header:", "                elif False:"),
 ("F22", A, "the reader takes a missing grid", "if os.path.basename(name) != name or not os.path.isfile(grid):", "if False:"),
 ("F23", A, "the reader takes any date", "            datetime.datetime(2000, month, day, hour, minute)            # a leap year", "            pass  # a leap year"),
 ("F24", A, "seconds accepted in a time", 'TIME_FORMAT = "%Y-%m-%dT%H:%M"', 'TIME_FORMAT = "%Y-%m-%dT%H:%M:%S"'),
 ("F25", C, "--atm units checked after the grids are written", "        if a.atm and a.height is not None:\n            atm.units_keyword(a.speed_units, a.height)\n", ""),
 ("F26", C, "--time ignored", '        prepared["time"] = atm.parse_time(a.time, "--time")', '        atm.parse_time(a.time, "--time")'),
 ("F27", C, "--cloud-cover ignored by query", "prepared.get(\"time\"),\n                                    a.cloud_cover, a.prj, a.atm):",
  "prepared.get(\"time\"),\n                                    None, a.prj, a.atm):"),
 ("F28", C, "--time accepted without --atm", "        if a.time is not None and not a.atm:", "        if False:"),
 ("F30", C, "the series in the other units", "schedule, a.speed_units, a.prj,", 'schedule, "kph" if a.speed_units == "mph" else "mph", a.prj,'),
 ("F31", A, "no --prj beside a query's cloud grid", 'os.path.join(out_dir, prefix + "_cld.asc"), cloud, prj)', 'os.path.join(out_dir, prefix + "_cld.asc"), cloud)'),
 ("F32", A, "no --prj beside a schedule's cloud grids", "write_cloud_grid(lib, os.path.join(out_dir, name), c, prj)", "write_cloud_grid(lib, os.path.join(out_dir, name), c)"),
 ("F33", A, "no --prj beside a schedule's wind grids", "units=units,\n                                             prj=prj)", "units=units)"),
 ("F34", A, "a cloud cover of 100 refused", "math.isfinite(cloud) and 0.0 <= cloud <= 100.0", "math.isfinite(cloud) and 0.0 <= cloud < 100.0"),
 ("F35", A, "a name outside ASCII accepted", "    if not name.isascii():", "    if False:"),
 ("F36", A, "two cloud covers under one file name", "            if name in cloud_names.values():", "            if False:"),
 ("F37", A, "the wind's key not rounded", "    return (round(float(direction) % 360.0, 9) % 360.0, float(speed))\n", "    return (float(direction) % 360.0, float(speed))\n"),
 ("F38", A, "a schedule from Python not checked", "    schedule = check_schedule(schedule)\n", ""),
 ("F39", A, "times of any width", '        if not re.fullmatch(r"\\d{4}-\\d{2}-\\d{2}T\\d{2}:\\d{2}", word):', "        if False:"),
 ("F40", A, "the reader takes signed dates", '            if not (re.fullmatch(r"\\d\\d", words[0]) and re.fullmatch(r"\\d\\d", words[1])\n                    and re.fullmatch(r"\\d{4}", words[2])):',
  "            if False:"),
 ("F29", C, "a query's prefix checked after --out and the grids", "    if a.atm or a.cloud_cover is not None:\n        atm.check_names(a.prefix or _query_prefix(a, _case_name(lib)))\n", ""),
]
COPIED = ("steer_library", "steer_case", "make_steer_library.py", "test_steer_atm.py", "test_steer_ensemble.py")
TEST = "test_steer_atm"          # tools/gis_mutants.py runs its own table through this file's run()


def self_test(here, name=None, text=None):
    """The self-test's (exit status, output) in a scratch copy of tools/ (with extern_erf beside it, which
    steer_library imports), the file name replaced by text when given."""
    with tempfile.TemporaryDirectory() as d:
        tools = os.path.join(d, "tools")
        os.makedirs(tools)
        shutil.copytree(os.path.join(here, "..", "extern_erf"), os.path.join(d, "extern_erf"),
                        ignore=shutil.ignore_patterns("__pycache__"))
        os.makedirs(os.path.join(d, "Tests"))                    # the deck checker's list of STEER's inputs
        shutil.copy(os.path.join(here, "..", "Tests", "inputs_reference"), os.path.join(d, "Tests"))
        for c in COPIED:
            path = os.path.join(here, c)
            if os.path.isdir(path):
                shutil.copytree(path, os.path.join(tools, c), ignore=shutil.ignore_patterns("__pycache__"))
            else:
                shutil.copy(path, tools)
        if name:
            with open(os.path.join(tools, name), "w") as fh:
                fh.write(text)
        r = subprocess.run([sys.executable, "-m", "unittest", TEST], cwd=tools,
                           capture_output=True, text=True, env={**os.environ, "PYTHONDONTWRITEBYTECODE": "1"})
    return r.returncode, r.stdout + r.stderr


def run(selected):
    here = os.path.dirname(os.path.abspath(__file__))
    status, out = self_test(here)
    if status != 0:
        raise SystemExit(f"the self-test fails without a mutant:\n{out[-2000:]}")
    survived = []
    for tag, name, what, old, new in M:
        if selected and tag not in selected:
            continue
        with open(os.path.join(here, name)) as fh:
            src = fh.read()
        if src.count(old) != 1:
            raise SystemExit(f"{tag}: the line to mutate is not found once in {name}: {old!r}")
        status, out = self_test(here, name, src.replace(old, new))
        if status != 0 and ("FAILED" not in out or "ModuleNotFoundError" in out or "ImportError" in out
                            or "SyntaxError" in out):
            raise SystemExit(f"{tag}: the self-test did not run:\n{out[-2000:]}")
        killed = status != 0
        print(f"{tag:4s} {'killed' if killed else 'SURVIVED':8s} {what}")
        if not killed:
            survived.append(tag)
    if survived:
        raise SystemExit(f"{len(survived)} mutant(s) survived: {' '.join(survived)}")


if __name__ == "__main__":
    run(set(sys.argv[1:]))
