"""Fire-behaviour files of a wind library: the FARSITE/FlamMap atmosphere file (.atm) and the cloud grid.

    keyword = units_keyword(speed_units, height)     "ENGLISH" (mph at 20 ft) or "METRIC" (km/h at 10 m)
    when = parse_time(text, option)                  a datetime from YYYY-MM-DDTHH:MM
    cloud = check_cloud(value, option)               a cloud cover in percent, 0 to 100
    schedule = read_schedule(path)                   [(datetime, direction, speed, cloud or None)] from a file
    schedule = check_schedule(rows)                  the same rows, checked (times, span, speeds, cloud covers)
    write_atm(path, keyword, rows)                   rows [(datetime or None, vel, ang[, cld])]
    read_atm(path, check_files=True)                 dict keyword, units, rows; the grids checked beside it
    check_names(prefix)                              refuses a prefix an .atm line cannot hold
    export_one(lib, out_dir, prefix, ...)            <prefix>.atm and <prefix>_cld.asc beside a query's grids
    export_series(lib, out_dir, prefix, ...)         one .atm for a schedule, and the grids it names

The atmosphere file is the text file FARSITE and FlamMap read gridded winds from. WindNinja (farsiteAtm.cpp)
has written two forms, and this module writes both:

    WINDS                        the current form (WindNinja since May 2026, FlamMap 6.2): a keyword line, a units
    ENGLISH                      line, then one line per time: month, day, hour and minute (MM DD HHMM, local
    08 14 1500 a_vel.asc a_ang.asc   time), the speed grid and the direction grid

    WINDS_AND_CLOUDS             the earlier form (WindNinja before commit dda8ea40): the same with a third grid on
    ENGLISH                      each line, the cloud cover in percent
    08 14 1500 a_vel.asc a_ang.asc a_cld.asc

The file holds no year and no paths: the grids are named without their folder and stand beside the .atm, as
FlamMap asks. ENGLISH means mph at 20 ft (6.096 m) and METRIC km/h at 10 m; like WindNinja, this module refuses
any other pair of units and height. WindNinja's heights are above the vegetation, as those
of a library built with --heights-above vegetation are; the default library's are above the ground.
A line with no time is written as 01 01 1200, WindNinja's line for a run with no date. The cloud grid is one
value over the library's cells: the library holds no cloud field.
"""
import datetime
import math
import numbers
import os
import re

import numpy as np

from . import grids
from .index import LibraryError

WINDS, WINDS_AND_CLOUDS = "WINDS", "WINDS_AND_CLOUDS"
UNITS = {"mph": ("ENGLISH", 6.096, "20 ft (6.096 m)"), "kph": ("METRIC", 10.0, "10 m")}
HEIGHT_TOL = 1.0e-6                                  # m
NO_TIME = (1, 1, 12, 0)                              # month, day, hour, minute of a line with no time
TIME_FORMAT = "%Y-%m-%dT%H:%M"
MAX_SPAN = datetime.timedelta(days=365)              # the file holds no year


def units_keyword(speed_units, height):
    """The units line for speed grids in speed_units at height (m above the ground or the vegetation); refuses a pair the file
    cannot describe."""
    choices = "; ".join("--speed-units %s with --height %g" % (u, UNITS[u][1]) for u in UNITS)
    if speed_units not in UNITS:
        raise LibraryError("--speed-units: %s; an .atm file is %s" % (speed_units, choices))
    keyword, need, text = UNITS[speed_units]
    real = isinstance(height, numbers.Real) and not isinstance(height, (bool, np.bool_))
    if not (real and math.isfinite(height) and abs(float(height) - need) <= HEIGHT_TOL):
        raise LibraryError("--height: %r m; an .atm file in %s holds the wind at %s (%s); build the library with "
                           "that height" % (height, speed_units, text, choices))
    return keyword


def parse_time(text, option):
    """A datetime from YYYY-MM-DDTHH:MM, every field at its full width (a space in place of T is taken too); the
    year is used to check the date and the order, and is not written."""
    try:
        word = str(text).strip().replace(" ", "T")
        if not re.fullmatch(r"\d{4}-\d{2}-\d{2}T\d{2}:\d{2}", word):
            raise ValueError(word)
        return datetime.datetime.strptime(word, TIME_FORMAT)
    except ValueError:
        raise LibraryError("%s: %r; a time is YYYY-MM-DDTHH:MM (local time, no seconds)" % (option, text))


def check_cloud(value, option):
    """A cloud cover in percent; refuses a value outside 0 to 100."""
    try:
        cloud = float(value)
    except (TypeError, ValueError):
        raise LibraryError("%s: %r is not a number" % (option, value))
    if isinstance(value, (bool, np.bool_)) or not (math.isfinite(cloud) and 0.0 <= cloud <= 100.0):
        raise LibraryError("%s: %r; a cloud cover is in percent, 0 to 100" % (option, value))
    return cloud + 0.0                                # -0.0 as 0.0


def check_schedule(rows, where="--schedule", labels=None):
    """Refuses a schedule [(datetime, direction, speed, cloud or None)] with no lines, times that do not increase,
    a span of 365 days or more (the file holds no year), a direction or speed that is not finite, a speed not
    above 0, a cloud cover out of range or one given on some lines only. Returns the rows with each cloud cover
    checked. labels: what a refusal calls each row (default 'line N')."""
    if not rows:
        raise LibraryError("%s: no lines" % where)
    out = []
    for n, (when, direction, speed, cloud) in enumerate(rows, 1):
        line = labels[n - 1] if labels else "%s: line %d" % (where, n)
        if not isinstance(when, datetime.datetime):
            raise LibraryError("%s: the time %r is not a datetime" % (line, when))
        if not math.isfinite(direction):
            raise LibraryError("%s: direction %r is not a finite angle" % (line, direction))
        if not (math.isfinite(speed) and speed > 0.0):
            raise LibraryError("%s: speed %r is not a finite speed above 0 m/s" % (line, speed))
        if out and when <= out[-1][0]:
            raise LibraryError("%s: the time %s is not after the line before (%s)"
                               % (line, when.strftime(TIME_FORMAT), out[-1][0].strftime(TIME_FORMAT)))
        if out and (cloud is None) != (out[0][3] is None):
            raise LibraryError("%s: a cloud cover on some lines only; give it on every line or on none" % line)
        out.append((when, float(direction), float(speed), None if cloud is None else check_cloud(cloud, line)))
    if out[-1][0] - out[0][0] >= MAX_SPAN:
        raise LibraryError("%s: it spans %s to %s; an .atm file holds no year, so a schedule is shorter than 365 "
                           "days" % (where, out[0][0].strftime(TIME_FORMAT), out[-1][0].strftime(TIME_FORMAT)))
    return out


def read_schedule(path):
    """[(datetime, direction, speed, cloud or None)] from a text file of 'time direction speed [cloud]' per line
    (time YYYY-MM-DDTHH:MM, degrees the wind comes from, m/s at the reference point, percent; spaces or commas;
    # starts a comment), checked by check_schedule; a refusal names the file and the line."""
    try:
        with open(path, encoding="utf-8-sig") as fh:
            lines = fh.readlines()
    except (OSError, UnicodeDecodeError) as err:
        raise LibraryError("--schedule: cannot read %s (%s)" % (path, err))
    rows, numbers_of = [], []
    for n, line in enumerate(lines, 1):
        words = line.split("#", 1)[0].replace(",", " ").split()
        if not words:
            continue
        where = "%s:%d" % (path, n)
        when = parse_time(words[0], where)
        try:
            if len(words) not in (3, 4):
                raise ValueError(line)
            row = (when, float(words[1]), float(words[2]), float(words[3]) if len(words) == 4 else None)
        except ValueError:
            raise LibraryError("%s: %r; a line is 'time direction speed [cloud]'" % (where, line.rstrip("\r\n")))
        rows.append(row)
        numbers_of.append(n)
    if not rows:
        raise LibraryError("--schedule: %s has no lines" % path)
    return check_schedule(rows, "--schedule: %s" % path, ["%s:%d" % (path, n) for n in numbers_of])


def _name(path):
    """A grid's name as the .atm holds it: no folder, no white space (the line is split at spaces)."""
    name = os.path.basename(path)
    if not name or name.split() != [name]:
        raise LibraryError(".atm: the grid name %r has white space; change --prefix" % name)
    if not name.isascii():
        raise LibraryError(".atm: the grid name %r is not ASCII; give --prefix" % name)
    return name


def write_atm(path, keyword, rows):
    """An atmosphere file at path: keyword ENGLISH or METRIC; rows [(datetime or None, vel, ang)] or, for the
    form with clouds, [(datetime or None, vel, ang, cld)], in the order of their times. The grids are named
    without their folders."""
    if keyword not in ("ENGLISH", "METRIC"):
        raise LibraryError(".atm: units keyword %r; ENGLISH or METRIC" % (keyword,))
    if not rows:
        raise LibraryError(".atm: no lines to write to %s" % path)
    width = len(rows[0])
    if width not in (3, 4) or any(len(r) != width for r in rows):
        raise LibraryError(".atm: every line holds a time, a speed grid and a direction grid, and either all or "
                           "none a cloud grid")
    times = [r[0] for r in rows if r[0] is not None]
    if times and len(times) != len(rows):
        raise LibraryError(".atm: a time on some lines only")
    if any(b <= a for a, b in zip(times, times[1:])):
        raise LibraryError(".atm: the times do not increase")
    if len(rows) > 1 and not times:
        raise LibraryError(".atm: several lines need a time each")
    lines = [WINDS_AND_CLOUDS if width == 4 else WINDS, keyword]
    for row in rows:
        when = row[0]
        stamp = NO_TIME if when is None else (when.month, when.day, when.hour, when.minute)
        lines.append("%02d %02d %02d%02d " % stamp + " ".join(_name(p) for p in row[1:]))
    with open(path, "w", encoding="ascii") as fh:
        fh.write("\n".join(lines) + "\n")
    return [path]


def read_atm(path, check_files=True):
    """An atmosphere file read back with the rules of the module's docstring: dict keyword (WINDS or WINDS_AND_CLOUDS), units (ENGLISH or
    METRIC) and rows [(month, day, hour, minute, vel, ang, cld or None)]. Refuses another keyword or units line,
    a line of the wrong length, a date or time that does not exist and a time given twice in a row (the file holds no
    year, so a date may go back at a new year). With check_files,
    every grid named must stand beside the file and all must have one header (cells, corner and cell size), as
    FlamMap asks."""
    try:
        with open(path, encoding="ascii") as fh:
            lines = [line.strip() for line in fh if line.strip()]
    except (OSError, UnicodeDecodeError) as err:
        raise LibraryError("%s: cannot read the atmosphere file (%s)" % (path, err))
    if len(lines) < 3:
        raise LibraryError("%s: %d lines; an atmosphere file has a keyword, a units line and one line per time"
                           % (path, len(lines)))
    keyword, units = lines[0], lines[1]
    if keyword not in (WINDS, WINDS_AND_CLOUDS):
        raise LibraryError("%s: first line %r; %s or %s" % (path, keyword, WINDS, WINDS_AND_CLOUDS))
    if units not in ("ENGLISH", "METRIC"):
        raise LibraryError("%s: second line %r; ENGLISH or METRIC" % (path, units))
    files = 3 if keyword == WINDS_AND_CLOUDS else 2
    rows, header, last = [], None, None
    folder = os.path.dirname(os.path.abspath(path))
    for n, line in enumerate(lines[2:], 3):
        words = line.split()
        where = "%s: line %d" % (path, n)
        if len(words) != 3 + files:
            raise LibraryError("%s: %r; a %s line is 'MM DD HHMM' and %d grids" % (where, line, keyword, files))
        try:
            if not (re.fullmatch(r"\d\d", words[0]) and re.fullmatch(r"\d\d", words[1])
                    and re.fullmatch(r"\d{4}", words[2])):
                raise ValueError(line)
            month, day, hour, minute = int(words[0]), int(words[1]), int(words[2][:2]), int(words[2][2:])
            datetime.datetime(2000, month, day, hour, minute)            # a leap year: 02 29 exists
        except ValueError:
            raise LibraryError("%s: %r does not start with a date and time 'MM DD HHMM'" % (where, line))
        stamp = (month, day, hour, minute)
        if last is not None and stamp == last:
            raise LibraryError("%s: the time %02d %02d %02d%02d twice" % ((where,) + stamp))
        last = stamp
        names = words[3:]
        if check_files:
            for name in names:
                grid = os.path.join(folder, name)
                if os.path.basename(name) != name or not os.path.isfile(grid):
                    raise LibraryError("%s: the grid %s is not beside the atmosphere file" % (where, name))
                try:
                    head = grids.read_grid(grid)[0]
                except (ValueError, KeyError, OSError, LibraryError) as err:
                    raise LibraryError("%s: %s is not an ESRI ASCII grid (%s)" % (where, name, err))
                shape = tuple(head[k] for k in ("ncols", "nrows", "xllcorner", "yllcorner", "cellsize"))
                if header is None:
                    header = shape
                elif shape != header:
                    raise LibraryError("%s: the grid %s has other cells or another corner than the first grid"
                                       % (where, name))
        rows.append(stamp + (names[0], names[1], names[2] if files == 3 else None))
    return dict(keyword=keyword, units=units, rows=rows)


def check_names(prefix):
    """Refuses a prefix the .atm cannot name (white space, characters outside ASCII, or a folder in it)."""
    if os.path.basename(prefix) != prefix:
        raise LibraryError("--prefix: %r holds a folder; the grids stand beside the .atm" % prefix)
    _name(prefix + ".atm")


def _g(x):
    return ("%g" % x).replace(".", "p")


def wind_key(direction, speed):
    """One key for a direction and its turns by 360 degrees (to 1e-9 degree: 53.263 + 360 is not 53.263 in the
    last digits), and the speed."""
    return (round(float(direction) % 360.0, 9) % 360.0, float(speed))


def _cells(lib, prj):
    """(xs, ys, georeference, prj text): what one more grid on the library's cells needs."""
    xs, ys, _ = grids.grid_of(lib.x, lib.y)
    return xs, ys, grids.georeference(lib), grids.read_prj(prj)


def write_cloud_grid(lib, path, cloud, prj=None):
    """The cloud cover (percent) as one value over the cells of the library's grids, with their .prj."""
    xs, ys, geo, prj_text = _cells(lib, prj)
    return grids.write_grid(path, xs, ys, np.full((len(xs), len(ys)), check_cloud(cloud, "--cloud-cover")), geo,
                            prj_text)


def export_one(lib, out_dir, prefix, grid_files, units=None, height=None, when=None, cloud=None, prj=None,
               atm=True):
    """Beside the grids of one wind (grid_files, from grids.export_grids with this prefix, in out_dir):
    <prefix>_cld.asc when a cloud cover is given, and with atm <prefix>.atm of one line (when: a datetime, or
    None for the line with no date). units and height are checked for the .atm only. Returns the files written.
    """
    keyword = units_keyword(units, height) if atm else None
    by_end = {os.path.basename(f)[len(prefix):]: f for f in grid_files}
    files = []
    row = [when, by_end["_vel.asc"], by_end["_ang.asc"]]
    if cloud is not None:
        made = write_cloud_grid(lib, os.path.join(out_dir, prefix + "_cld.asc"), cloud, prj)
        files += made
        row.append(made[0])
    if atm:
        files += write_atm(os.path.join(out_dir, prefix + ".atm"), keyword, [tuple(row)])
    return files


def export_series(lib, out_dir, prefix, height, schedule, units, prj=None, cloud=None):
    """One atmosphere file for a schedule [(datetime, direction, speed, cloud or None)] at height, in out_dir:
    <prefix>.atm, and for each line <prefix>_<D>deg_<S>mps_vel.asc and _ang.asc (a wind that comes back is
    written once and named again). cloud: one cover for every line (refused when the schedule has its own);
    each cover gets one grid <prefix>_<C>pct_cld.asc. Everything is checked, and every wind computed, before the
    first file is written. Returns (files, georeference, note)."""
    keyword = units_keyword(units, height)
    schedule = check_schedule(schedule)
    if cloud is not None and schedule[0][3] is not None:
        raise LibraryError("--cloud-cover: the schedule has a cloud cover on its lines; give one or the other")
    clouds = [check_cloud(cloud, "--cloud-cover") if cloud is not None else row[3] for row in schedule]
    check_names(prefix)
    grids.read_prj(prj)
    grids.grid_of(lib.x, lib.y)
    grids.georeference(lib)
    cloud_names = {}
    for c in clouds:
        if c is not None and c not in cloud_names:
            name = "%s_%spct_cld.asc" % (prefix, _g(c))
            if name in cloud_names.values():
                other = [k for k, v in cloud_names.items() if v == name][0]
                raise LibraryError("--schedule: the cloud covers %r and %r differ but share the file name %s; round "
                                   "them in the schedule" % (other, c, name))
            cloud_names[c] = name
    winds, stems = {}, {}
    for _, direction, speed, _ in schedule:
        key = wind_key(direction, speed)
        if key in winds:
            continue
        stem = "%s_%sdeg_%smps" % (prefix, _g(key[0]), _g(key[1]))
        if stem in stems.values():
            other = [k for k, s in stems.items() if s == stem][0]
            raise LibraryError("--schedule: the winds (%r degrees, %r m/s) and (%r degrees, %r m/s) differ but "
                               "share the file name %s; round them in the schedule" % (other + key + (stem,)))
        w = lib.wind(key[0], key[1], height)
        winds[key] = dict(speed=np.hypot(w["u"], w["v"]), u=w["u"], v=w["v"])
        stems[key] = stem
    files, geo, note, named = [], None, "", {}
    for key, fields in winds.items():
        made, geo, note = grids.export_grids(lib, out_dir, stems[key], fields, ("speed", "u", "v"), units=units,
                                             prj=prj)
        files += made
        named[key] = (made[0], [f for f in made if f.endswith("_ang.asc")][0])
    cloud_files = {}
    for c, name in cloud_names.items():
        made = write_cloud_grid(lib, os.path.join(out_dir, name), c, prj)
        files += made
        cloud_files[c] = made[0]
    rows = []
    for (when, direction, speed, _), c in zip(schedule, clouds):
        vel, ang = named[wind_key(direction, speed)]
        rows.append((when, vel, ang) + ((cloud_files[c],) if c is not None else ()))
    files += write_atm(os.path.join(out_dir, prefix + ".atm"), keyword, rows)
    return files, geo, note
