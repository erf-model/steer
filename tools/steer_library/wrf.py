"""The 10 m wind of local WRF output files (wrfout_*, netCDF) as the Hours of nwp.py.

    run = open_run(paths)                    Run: title, start (UTC) and frames {forecast hour: [(file, index), ...]}
    hours = load(run, leads, site, reach)    [nwp.Hour] around the site, u and v towards true east and north (m/s)

The files are those of one domain of one run. A time that two files hold (a run that was restarted) is used once when
their winds are the same, and refused when they are not. Times are rounded to the minute, as WRF's adaptive time step
writes seconds; of several times in one minute of a file the one nearest the minute is kept.

WRF gives U10 and V10 along its own grid. The model writes the grid's rotation as COSALPHA and SINALPHA,

    u = U10 cos(alpha) - V10 sin(alpha),    v = V10 cos(alpha) + U10 sin(alpha)

and a file without them gets the angle of its map projection,

    alpha = -n wrap(lon - STAND_LON)

    n = 0 on a Mercator map, the sign of TRUELAT1 on a polar stereographic one, and on a Lambert map sin(TRUELAT1) or,
    with two true latitudes, ln(cos t1 / cos t2) / ln(tan(45 - t1/2) / tan(45 - t2/2)).
"""
import collections
import datetime
import math

import numpy as np

from .index import LibraryError
from .nwp import MAX_SPEED, BadFile, Hour, crop, wrap

LAMBERT, POLAR, MERCATOR = 1, 2, 3                   # MAP_PROJ
Run = collections.namedtuple("Run", "title start frames")
SAME = ("GRID_ID", "DX", "DY", "MAP_PROJ", "TRUELAT1", "TRUELAT2", "STAND_LON")      # one domain of one run


def _open(path):
    try:
        import netCDF4
    except ImportError as err:
        raise LibraryError("--wrf-files: reading them needs netCDF4 (pip install netCDF4; not in the Windows package): %s" % err)
    try:
        return netCDF4.Dataset(path)
    except OSError as err:
        raise BadFile("--wrf-files: %s: not a readable netCDF file (%s)" % (path, err))


def _time(text, where):
    try:
        when = datetime.datetime.strptime(text, "%Y-%m-%d_%H:%M:%S")
    except ValueError:
        raise BadFile("--wrf-files: %s: %r is not a WRF time (YYYY-MM-DD_HH:MM:SS)" % (where, text))
    return when


def _minute(when):
    return (when + datetime.timedelta(seconds=30)).replace(second=0)


def open_run(paths):
    """The Run of the files; refuses files that are not one domain of one run."""
    first, frames = None, {}
    for path in paths:
        with _open(path) as ds:
            missing = [v for v in ("Times", "XLAT", "XLONG", "U10", "V10") if v not in ds.variables]
            missing += [a for a in SAME if a not in ds.ncattrs()]
            began = "SIMULATION_START_DATE" if "SIMULATION_START_DATE" in ds.ncattrs() else "START_DATE"
            missing += [began] if began not in ds.ncattrs() else []
            if missing:
                raise BadFile("--wrf-files: %s: no %s; the reader needs WRF's own history files with the 10 m wind"
                              % (path, ", ".join(missing)))
            key = dict({a: float(ds.getncattr(a)) for a in SAME}, start=_minute(_time(str(ds.getncattr(began)), path)))
            if first is None:
                first = (path, key)
            different = [k for k in key if key[k] != first[1][k]]
            if different:
                raise LibraryError("--wrf-files: %s and %s differ in %s; give the files of one domain of one run"
                                   % (first[0], path, ", ".join(different)))
            rows, nearest = np.ma.filled(ds["Times"][:], b" "), {}
            for n, row in enumerate(rows):
                when = _time(b"".join(row).decode("ascii", "replace").strip(" \0"), path)
                off = abs((when - _minute(when)).total_seconds())
                if _minute(when) not in nearest or off < nearest[_minute(when)][0]:      # output every few seconds
                    nearest[_minute(when)] = (off, n)
            for when, (_, n) in nearest.items():
                lead = (when - key["start"]).total_seconds() / 3600.0
                frames.setdefault(int(lead) if lead.is_integer() else lead, []).append((path, n))
    if not frames:
        raise LibraryError("--wrf-files: the files hold no times")
    key = first[1]
    title = "WRF (domain %d, %.4g km)" % (key["GRID_ID"], key["DX"] / 1000.0)
    return Run(title, key["start"], {lead: frames[lead] for lead in sorted(frames)})


def select(run, hours):
    """The forecast hours of ``hours`` = None (every time of the files), [first], [first, last] or
    [first, last, step]; refuses an hour the files do not hold."""
    if hours is None:
        return list(run.frames)
    if not 1 <= len(hours) <= 3:
        raise LibraryError("--hours: give FIRST, FIRST LAST or FIRST LAST STEP")
    first, last, step = (list(hours) + [hours[0], 1][len(hours) - 1:])[:3]
    if first > last or step < 1 or (last - first) % step:
        raise LibraryError("--hours: FIRST is not above LAST, and STEP is 1 or more and goes from FIRST to LAST in whole "
                           "steps (given %d, %d and %d)" % (first, last, step))
    leads = list(range(first, last + 1, step))
    absent = [lead for lead in leads if lead not in run.frames]
    if absent:
        raise LibraryError("--hours: the WRF files have no output %s h after the run's start, %s UTC (they hold %s)"
                           % (", ".join(map(str, absent)), run.start.strftime("%Y-%m-%dT%H:%M"),
                              ", ".join("%.4g" % lead for lead in run.frames)))
    return leads


def rotation(ds, n, lon, where):
    """(cos, sin) of alpha at the points."""
    if "COSALPHA" in ds.variables and "SINALPHA" in ds.variables:
        return _field(ds, "COSALPHA", n), _field(ds, "SINALPHA", n)
    kind, t1, t2 = int(ds.MAP_PROJ), float(ds.TRUELAT1), float(ds.TRUELAT2)
    if kind == MERCATOR:
        cone = 0.0
    elif kind == POLAR:
        cone = math.copysign(1.0, t1)
    elif kind == LAMBERT and abs(t1 - t2) < 1.0e-4:
        cone = math.sin(math.radians(t1))
    elif kind == LAMBERT and t1 * t2 > 0.0:
        a, b = (math.radians(abs(t)) for t in (t1, t2))
        cone = math.copysign(math.log(math.cos(a) / math.cos(b))
                             / math.log(math.tan(math.pi / 4 - a / 2) / math.tan(math.pi / 4 - b / 2)), t1)
    else:
        raise BadFile("--wrf-files: %s: no COSALPHA and SINALPHA, and the angle to true north is not known for "
                      "MAP_PROJ = %d with these true latitudes" % (where, kind))
    alpha = -np.radians(cone * wrap(lon - float(ds.STAND_LON)))
    return np.cos(alpha), np.sin(alpha)


def _field(ds, name, n):
    """[south_north, west_east] at a time; a field written once holds for every time."""
    v = ds[name]
    return np.ma.filled(np.ma.asarray(v[n] if v.dimensions[0] == "Time" else v[:], dtype=float), np.nan)


def _read(path, n, site, reach):
    """(lat, lon, u, v) of a file's time n around the site."""
    with _open(path) as ds:
        lat, lon = _field(ds, "XLAT", n), _field(ds, "XLONG", n)
        if int(ds.MAP_PROJ) == 0 or np.ptp(lat) == 0.0 or np.ptp(lon) == 0.0:
            raise BadFile("--wrf-files: %s: an idealized run, with no place on the map" % path)
        at = np.ix_(*crop(lat, lon, site, reach, "--wrf-files: %s" % path))
        c, s = (a[at] for a in rotation(ds, n, lon, path))
        if not (np.abs(c ** 2 + s ** 2 - 1.0) < 1.0e-3).all():      # a cut-off classic netCDF file reads as zeros
            raise BadFile("--wrf-files: %s: COSALPHA and SINALPHA are not the cosine and sine of an angle; the file may be "
                          "incomplete" % path)
        gu, gv = _field(ds, "U10", n)[at], _field(ds, "V10", n)[at]
    if np.isfinite(gu + gv).any() and np.nanmax(np.hypot(gu, gv)) > MAX_SPEED:
        raise BadFile("--wrf-files: %s: a wind of %g m/s" % (path, np.nanmax(np.hypot(gu, gv))))
    return lat[at], lon[at], gu * c - gv * s, gv * c + gu * s


def load(run, leads, site, reach):
    """[Hour] of the forecast hours around the site (lat, lon); reach (m) is the half-width kept."""
    out = []
    for lead in leads:
        (path, n), *others = run.frames[lead]
        lat, lon, u, v = _read(path, n, site, reach)
        for other, m in others:
            again = _read(other, m, site, reach)
            if any(a.shape != b.shape or not np.array_equal(a, b, equal_nan=True)
                   for a, b in zip((lat, lon, u, v), again)):
                raise LibraryError("--wrf-files: %s and %s hold different winds for the same time, %.4g h after the "
                                   "run's start; give one of them" % (path, other, lead))
        out.append(Hour(lead, run.start + datetime.timedelta(hours=lead), lat, lon, u, v))
    return out
