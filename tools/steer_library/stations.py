"""Fit a wind library to weather stations: the one direction and one speed whose wind is closest to the reports.

    reports = read_stations(path, units)             the rows of a station CSV, checked
    winds, left_out = at_time(reports, when, gap)    one wind per station, interpolated in time
    stations, left_out, note = place(lib, winds)     in the case frame, directions from grid north
    result = fit(lib, stations)                      Fit: direction, speed, rms, the fit at every station
    ranges = direction_ranges(lib, stations, result) the directions that fit almost as well
    held = leave_one_out(lib, stations)              each station's wind from a fit to the other sites
    note = check_case(lib)                           refuses a library whose wind does not scale with the speed

fit, direction_ranges and leave_one_out also take winds = Winds(lib, stations), so that the library is sampled once.

The station CSV has a header line naming its columns (any order): station, height (m, or 20ft; above
the ground, or the vegetation for a library of such heights), speed,
direction (degrees the wind comes from, clockwise from true north), and either lat and lon (degrees, WGS 84) or x
and y (m, case frame); time (YYYY-MM-DDTHH:MM) is optional. Lines that start with # are comments. A blank speed is
a missing report. A speed of 0 is a calm and may have a blank direction.

The fit. Between two neighbouring sectors a and b, the library's wind for the direction theta_a + t (theta_b -
theta_a) and the speed S is (S / L(t)) [(1 - t) A + t B], with A and B the sectors' winds for a unit reference
speed and L(t) the length of their blended reference winds (query.py). Let A and B hold u and v at every station,
o the measured u and v, and c = S / L. The sum of squares |c [(1 - t) A + t B] - o|^2 is smallest over c at

    c = (p + q t) / (r + 2 s t + m t^2),    p = A.o, q = (B - A).o, r = A.A, s = A.(B - A), m = (B - A).(B - A),

where it is |o|^2 - (p + q t)^2 / (r + 2 s t + m t^2). Its only stationary point over t with c not 0 is

    t = (p s - q r) / (q s - p m).

So the smallest value over all directions is at a sector or at one such t per pair of neighbours: the answer is
the exact least-squares one, with no search step. c must be above 0 (a wind blowing backwards is not a solution).

Every station counts the same. Two unknowns are fitted, not one weight per sector: a few stations cannot fix many
weights. The library must be neutral, as its wind is scaled with the speed.
"""
import collections
import csv
import datetime
import math
import os

import numpy as np
import yaml

from .atm import parse_time
from .grids import direction_from, georeference, write_csv
from .index import LibraryError
from .query import _real
from .sample import at_point
from steer_case import quantity  # noqa: E402  (index.py puts tools/ on the path)
from steer_case.geo import grid_convergence  # noqa: E402

UNITS = {"mps": 1.0, "mph": 0.44704, "kph": 1.0 / 3.6, "kts": 1852.0 / 3600.0}      # to m/s
COLUMNS = ("station", "time", "lat", "lon", "x", "y", "height", "speed", "direction")
HEIGHT_TOL = 0.01          # m: a station's height and the library's are the same within this (20 ft as 6.1 m or
                           # 6.096 m: under 0.1 % of the speed on a log law with z0 up to 0.1 m)
MAX_SPEED = 150.0          # m/s: a faster report is refused (wrong units, or a wrong value)
CALM = 1.0e-9              # m/s: an interpolated wind below this is a calm (opposite reports halfway)
ROUND_OFF = 1.0e-9         # a fitted wind this fraction of the measured winds, or less, is round-off, not a fit
SAME_SITE = 1.0            # m: sensors this close stand on one site (a mast), left out together
MAX_GAP = 120.0            # minutes, --max-gap's default
MAX_GAP_LIMIT = 1440.0     # minutes
CLOSE = 0.25               # m/s: direction_ranges' margin on the rms

Report = collections.namedtuple("Report", "station time lat lon x y height speed direction")
Station = collections.namedtuple("Station", "name x y height u v")
Fit = collections.namedtuple("Fit", "direction speed rms u v")


def read_stations(path, units="mps"):
    """[Report] from a station CSV (the module's text), speeds in m/s; a refusal names the file and the line."""
    if units not in UNITS:
        raise LibraryError("--station-units: %r is not one of %s" % (units, ", ".join(UNITS)))
    try:
        with open(path, encoding="utf-8-sig", newline="") as fh:
            text = fh.read()
    except (OSError, UnicodeDecodeError) as err:
        raise LibraryError("--stations: cannot read %s (%s); it is a text file in UTF-8, columns separated by commas"
                           % (path, err))
    if "\0" in text:                                  # the csv module takes it from Python 3.11 on
        raise LibraryError("--stations: %s holds a NUL character; it is a text file in UTF-8" % path)
    lines = [(n, line) for n, line in enumerate(text.splitlines(), 1)
             if line.strip() and not line.lstrip().startswith("#")]
    if not lines:
        raise LibraryError("--stations: %s is empty" % path)
    try:
        rows = list(csv.reader([line for _, line in lines]))
    except csv.Error as err:
        raise LibraryError("--stations: cannot read %s (%s)" % (path, err))
    if len(rows) != len(lines):
        raise LibraryError("--stations: %s: a quoted field spans lines" % path)
    names = [c.strip().lower() for c in rows[0]]
    while names and not names[-1]:                    # a spreadsheet's empty columns
        names.pop()
    header = "%s:%d" % (path, lines[0][0])
    for c in names:
        if c not in COLUMNS:
            raise LibraryError("%s: column %r is not one of %s (separated by commas)" % (header, c, ", ".join(COLUMNS)))
        if names.count(c) > 1:
            raise LibraryError("%s: column %r is given twice" % (header, c))
    for c in ("station", "height", "speed", "direction"):
        if c not in names:
            raise LibraryError("%s: no column %r" % (header, c))
    pairs = [p for p in (("lat", "lon"), ("x", "y")) if p[0] in names or p[1] in names]
    if len(pairs) != 1 or not all(c in names for c in pairs[0]):
        raise LibraryError("%s: give the position either as lat and lon or as x and y" % header)
    reports, where_is, seen = [], {}, set()
    for (n, _), row in zip(lines[1:], rows[1:]):
        where = "%s:%d" % (path, n)
        if not any(c.strip() for c in row):           # a spreadsheet's empty row
            continue
        if not any(c.strip() for c in row[len(names):]):
            row = row[:len(names)]
        if len(row) != len(names):
            raise LibraryError("%s: %d fields for %d columns" % (where, len(row), len(names)))
        cell = dict(zip(names, (c.strip() for c in row)))
        name = cell["station"]
        if not name or "," in name or '"' in name:
            raise LibraryError("%s: station %r; a name is not blank and holds no comma or quote" % (where, name))
        value = {c: _number(cell[c], c, where) for c in pairs[0] + ("height",)}
        if value["height"] <= 0.0:
            raise LibraryError("%s: height %g m; it must be above 0" % (where, value["height"]))
        if "lat" in value and not (-80.0 <= value["lat"] <= 84.0 and -180.0 <= value["lon"] <= 180.0):
            raise LibraryError("%s: lat %g, lon %g is outside -80 to 84 and -180 to 180 degrees"
                               % (where, value["lat"], value["lon"]))
        if where_is.setdefault(name, value) != value:
            raise LibraryError("%s: station %s has another position or height on an earlier line (give each sensor "
                               "its own name)" % (where, name))
        when = parse_time(cell["time"], where) if "time" in names else None
        if (name, when) in seen:
            raise LibraryError("%s: a second report of station %s%s"
                               % (where, name, "" if when is None else " at " + cell["time"]))
        seen.add((name, when))
        speed = direction = None
        if cell["direction"]:
            direction = _number(cell["direction"], "direction", where, MISSING)
            if not 0.0 <= direction <= 360.0:
                raise LibraryError("%s: direction %g is outside 0 to 360 degrees" % (where, direction))
        if cell["speed"]:
            speed = _number(cell["speed"], "speed", where, MISSING) * UNITS[units]
            if not 0.0 <= speed <= MAX_SPEED:
                raise LibraryError("%s: speed %s %s is outside 0 to %g m/s" % (where, cell["speed"], units, MAX_SPEED))
            if direction is not None:
                pass
            elif speed > 0.0:
                raise LibraryError("%s: a speed above 0 with no direction (leave the speed blank for a missing "
                                   "report)" % where)
            else:
                direction = 0.0
        reports.append(Report(name, when, value.get("lat"), value.get("lon"), value.get("x"), value.get("y"),
                              value["height"], speed, direction))
    if not reports:
        raise LibraryError("--stations: %s has no reports" % path)
    return reports


MISSING = "; leave the speed and direction blank for a missing report"


def _number(text, what, where, hint=""):
    try:
        value = float(text)
    except ValueError:
        value = quantity.value(text, "m") if what == "height" else None
        value = math.nan if value is None else value
    if not math.isfinite(value):
        raise LibraryError("%s: %s %r is not a finite number%s" % (where, what, text, hint))
    return value


def _components(speed, direction):
    """(u, v) of a speed and the direction it comes from."""
    a = math.radians(direction)
    return -speed * math.sin(a), -speed * math.cos(a)


def at_time(reports, when=None, max_gap=MAX_GAP):
    """One wind per station: ([(Report, u, v)], [(name, why left out)]), u and v towards true east and north.

    Reports with a time need ``when`` (a datetime on the same clock): u and v are linear in time between the two
    reports either side of it, which are at most ``max_gap`` minutes apart. A report at ``when`` is taken alone."""
    if not (_real(max_gap) and 0.0 < max_gap <= MAX_GAP_LIMIT):
        raise LibraryError("--max-gap: %r is not above 0 and at most %g minutes" % (max_gap, MAX_GAP_LIMIT))
    timed = reports[0].time is not None
    if timed and when is None:
        raise LibraryError("--station-time: needed, as the station file has a time column")
    if when is not None and not timed:
        raise LibraryError("--station-time: the station file has no time column")
    groups = collections.OrderedDict()
    for r in reports:
        groups.setdefault(r.station, []).append(r)
    winds, left_out = [], []
    for name, rs in groups.items():
        rs = sorted((r for r in rs if r.speed is not None), key=lambda r: r.time or datetime.datetime.min)
        if not rs:
            left_out.append((name, "no wind reported"))
            continue
        if not timed:
            winds.append((rs[0],) + _components(rs[0].speed, rs[0].direction))
            continue
        before = [r for r in rs if r.time <= when]
        after = [r for r in rs if r.time >= when]
        if not before or not after:
            left_out.append((name, "no report %s the time" % ("at or before" if not before else "at or after")))
            continue
        a, b = before[-1], after[0]
        gap = (b.time - a.time).total_seconds() / 60.0
        if gap > max_gap:
            left_out.append((name, "the reports either side of the time are %g minutes apart" % gap))
            continue
        t = 0.0 if gap == 0.0 else (when - a.time).total_seconds() / 60.0 / gap
        (ua, va), (ub, vb) = _components(a.speed, a.direction), _components(b.speed, b.direction)
        u, v = (1.0 - t) * ua + t * ub, (1.0 - t) * va + t * vb
        winds.append((a, u, v) if math.hypot(u, v) > CALM else (a, 0.0, 0.0))
    return winds, left_out


def place(lib, winds):
    """([Station], [(name, why left out)], note): the stations in the case frame, for a library (:func:`locate`)."""
    found, left_out, note = locate(georeference(lib), lib.x, lib.y, winds, "library")
    return [Station(r.station, x, y, _library_height(lib, r), u, v) for r, x, y, u, v in found], left_out, note


def locate(frame, xs, ys, winds, holder):
    """([(Report, x, y, u, v)], [(name, why left out)], note): the stations of at_time inside the column centres xs, ys
    of the case. The measured directions are from true north; where the case has a UTM zone they are turned to grid
    north. ``holder``: what has the frame, for the message."""
    from steer_case import geo                            # steer_case sits beside steer_library in tools/
    found, left_out, turned = [], [], []
    for r, u, v in winds:
        if r.lat is not None:
            if frame.zone is None:
                raise LibraryError("--stations: lat and lon need a case placed by domain.center_lat_lon (the "
                                   "%s has %s); give x and y in the case frame" % (holder, frame.source))
            lat, lon = r.lat, r.lon
            east, north, _, _ = geo.latlon_to_utm(lat, lon, frame.zone, frame.south)
            x, y = float(east) - frame.origin[0], float(north) - frame.origin[1]
        else:
            x, y = r.x, r.y
        if not (xs[0] <= x <= xs[-1] and ys[0] <= y <= ys[-1]):
            left_out.append((r.station, "outside the domain"))
            continue
        if frame.zone is not None:
            if r.lat is None:
                lat, lon = (float(a) for a in geo.utm_to_latlon(x + frame.origin[0], y + frame.origin[1],
                                                                frame.zone, frame.south))
            gamma = grid_convergence(lat, lon, frame.zone)
            turned.append(gamma)
            c, s = math.cos(math.radians(gamma)), math.sin(math.radians(gamma))
            u, v = c * u - s * v, s * u + c * v           # a bearing from grid north is the true one less gamma
        found.append((r, x, y, u, v))
    if turned:
        note = "station directions turned from true to grid north by %.3g to %.3g degrees" % (min(turned), max(turned))
    else:
        note = "station directions taken from grid north (%s: no UTM zone)" % frame.source
    return found, left_out, note


def _library_height(lib, report):
    best = min(lib.heights, key=lambda h: abs(h - report.height))
    if abs(best - report.height) > HEIGHT_TOL:
        raise LibraryError("--stations: station %s measures at %g m; the library holds %s m. Build it with that "
                           "height too (make_steer_library.py build --heights ...)"
                           % (report.station, report.height, ", ".join("%g" % h for h in lib.heights)))
    return best


def check_case(lib):
    """Refuses a library whose temperature acts on the flow: its wind does not scale with the speed. Returns a
    note for a drive or an inflow profile whose shape depends on the speed, or for a case file that is not there,
    else None. steer_inputs in the case (abl.theta, abl.drive) stand over the case's own keys, as in the deck."""
    path = os.path.join(os.path.dirname(os.path.abspath(lib.folder)), "case_resolved.yaml")
    if not os.path.isfile(path):
        return "%s not found: not checked that the library is neutral" % path
    try:
        with open(path, encoding="utf-8") as fh:
            case = yaml.safe_load(fh)
        wind, deck = case.get("wind") or {}, case.get("steer_inputs") or {}
        theta = deck.get("abl.theta", (case.get("atmosphere") or {}).get("theta", "neutral"))
        drive = deck.get("abl.drive", wind.get("drive", "inflow_only"))
        profile = wind.get("profile", "log_law")
        lengths = [wind.get(k, "auto") for k in ("boundary_layer_height", "middle_length")]
    except (OSError, ValueError, yaml.YAMLError, AttributeError) as err:
        raise LibraryError("%s: cannot read the case (%s: %s)" % (path, type(err).__name__, err))
    if theta != "neutral":
        raise LibraryError("the library was run with atmosphere.theta: %s; the fit scales the wind with the speed, "
                           "which holds for a neutral library only" % theta)
    if str(drive).startswith("geostrophic"):
        return ("the library was run with drive: %s; its wind scales with the speed only near the speed it was "
                "run at" % drive)
    if profile == "gryning" and "auto" in lengths:
        return ("the library was run with profile: gryning and a depth or middle length that depends on the speed; "
                "its wind scales with the speed only near the speed it was run at")
    return None


class Winds:
    """The library's unit winds at the stations: one array (stations, 2) per converged sector."""

    def __init__(self, lib, stations):
        self.sectors = [s for s in lib.sectors if s["converged"]]
        if not self.sectors:
            raise LibraryError("no sector of the library reached STEER's steady verdict")
        self.at = []
        for s in self.sectors:
            at = np.empty((len(stations), 2))
            for h in {st.height for st in stations}:
                field = lib.wind(s["direction"], 1.0, h)
                for n, st in enumerate(stations):
                    if st.height == h:
                        at[n] = self.sample(lib, field, st)
            self.at.append(at)
        self.unit = [np.array(_components(1.0, s["reference_direction"])) for s in self.sectors]
        self.pairs = []                    # neighbours in the library, both converged, less than 180 degrees apart
        n = len(lib.sectors)
        place_of = {s["direction"]: i for i, s in enumerate(self.sectors)}
        for i in range(n if n > 1 else 0):
            a, b = lib.sectors[i]["direction"], lib.sectors[(i + 1) % n]["direction"]
            width = (b - a) % 360.0
            if a in place_of and b in place_of and width < 180.0:
                self.pairs.append((place_of[a], place_of[b], width))

    def sample(self, lib, field, st):
        """(u, v) of a sector's field at a station; forecast.py takes the mean over a model's cell instead."""
        return [at_point(lib.x, lib.y, field[f], st.x, st.y, "--stations") for f in ("u", "v")]

    def blend(self, i, j, t):
        """(unit-speed winds at the stations) for the direction a share t of the way from sector i to j."""
        length = np.linalg.norm((1.0 - t) * self.unit[i] + t * self.unit[j])
        return ((1.0 - t) * self.at[i] + t * self.at[j]) / length

    def candidates(self, o, use):
        """(direction, unit winds at every station) where the misfit to o over the stations ``use`` can be least."""
        for s, a in zip(self.sectors, self.at):
            yield s["direction"], a
        for i, j, width in self.pairs:
            a, d = self.at[i][use], self.at[j][use] - self.at[i][use]
            p, q = (a * o[use]).sum(), (d * o[use]).sum()
            r, s, m = (a * a).sum(), (a * d).sum(), (d * d).sum()
            below = q * s - p * m
            t = (p * s - q * r) / below if below != 0.0 else -1.0
            if 0.0 < t < 1.0:
                yield (self.sectors[i]["direction"] + t * width) % 360.0, self.blend(i, j, t)


def _best_speed(a, o):
    """(speed, sum of squares) of the least-squares speed for unit winds a and measured winds o; the speed is not
    above 0 when the unit winds blow against the measured ones: not a solution."""
    aa, ao = (a * a).sum(), (a * o).sum()
    speed = ao / aa if abs(ao) > ROUND_OFF * math.sqrt(aa * (o * o).sum()) else 0.0
    return speed, ((speed * a - o) ** 2).sum()


def solve(winds, o, use):
    """The Fit to the measured winds o (stations, 2) over the stations ``use``, or None when no wind is one."""
    best = None
    for direction, a in winds.candidates(o, use):
        speed, sq = _best_speed(a[use], o[use])
        if speed > 0.0 and (best is None or sq < best[0]):
            best = (sq, direction, speed, a)
    if best is None:
        return None
    sq, direction, speed, a = best
    return Fit(direction, speed, math.sqrt(sq / len(use)), speed * a[:, 0], speed * a[:, 1])


def _measured(stations):
    return np.array([[s.u, s.v] for s in stations])


def fit(lib, stations, winds=None):
    """The Fit to the stations: direction (degrees from grid north the wind comes from, the sweep's inflow
    direction), speed (m/s at the library's reference point and first height, as Library.wind takes them), rms
    (m/s, of the length of the vector differences) and the fit's u, v at each station."""
    if not stations:
        raise LibraryError("--stations: no station left to fit")
    winds, o = winds or Winds(lib, stations), _measured(stations)
    if not o.any():
        raise LibraryError("--stations: every station is calm")
    best = solve(winds, o, np.arange(len(stations)))
    if best is None:
        raise LibraryError("--stations: no direction of the library blows along the measured winds (sectors used: "
                           "%s degrees)" % ", ".join("%g" % s["direction"] for s in winds.sectors))
    return best


def at_edge(winds, result):
    """True when the fit is at a sector with no usable neighbour on one side, in a library of more than one: the
    wind may come from a direction the library does not hold."""
    if len(winds.sectors) < 2:
        return False
    for i, s in enumerate(winds.sectors):
        if s["direction"] == result.direction:
            return not (any(p[0] == i for p in winds.pairs) and any(p[1] == i for p in winds.pairs))
    return False


def leave_one_out(lib, stations, winds=None):
    """(u, v) at each station from a fit to the stations of the other sites; NaN where those give no fit. Sensors
    within SAME_SITE of a station (one mast) are left out with it. None when there is one site."""
    winds, o = winds or Winds(lib, stations), _measured(stations)
    others = [np.array([i for i, b in enumerate(stations) if math.hypot(a.x - b.x, a.y - b.y) > SAME_SITE], dtype=int)
              for a in stations]
    if not any(len(use) for use in others):
        return None
    out = np.full((len(stations), 2), np.nan)
    for n, use in enumerate(others):
        got = solve(winds, o, use) if len(use) else None
        if got is not None:
            out[n] = got.u[n], got.v[n]
    return out[:, 0], out[:, 1]


def direction_ranges(lib, stations, result, winds=None, margin=CLOSE):
    """[(from, to)] (degrees, clockwise): the directions, looked at every degree, whose best speed gives an rms
    within ``margin`` m/s of the fit's, and the fit's own. A wide range means that the stations do not fix the
    direction."""
    winds, o = winds or Winds(lib, stations), _measured(stations)
    close = np.zeros(360, dtype=bool)
    for i, s in enumerate(winds.sectors):
        if abs(s["direction"] - round(s["direction"])) < 1.0e-9:
            close[int(round(s["direction"])) % 360] = _near(winds.at[i], o, result, margin)
    for i, j, width in winds.pairs:
        start = winds.sectors[i]["direction"]
        for d in range(math.floor(start) + 1, math.ceil(start + width)):
            close[d % 360] = _near(winds.blend(i, j, (d - start) / width), o, result, margin)
    if close.all():
        return [(0.0, 360.0)]
    out = []
    for d in range(360):
        if close[d] and not close[d - 1]:
            end = d
            while close[(end + 1) % 360]:
                end += 1
            out.append((float(d), float(end % 360)))
    best = result.direction                          # between whole degrees: join it to a range within a degree
    if any((best - lo) % 360.0 <= (hi - lo) % 360.0 for lo, hi in out):
        return out
    for n, (lo, hi) in enumerate(out):
        if (lo - best) % 360.0 < 1.0:
            out[n] = (best, hi)
            return out
        if (best - hi) % 360.0 < 1.0:
            out[n] = (lo, best)
            return out
    return sorted(out + [(best, best)])


def _near(a, o, result, margin):
    speed, sq = _best_speed(a, o)
    return bool(speed > 0.0 and math.sqrt(sq / len(o)) <= result.rms + margin)


REPORT_COLUMNS = ["station", "x", "y", "height", "speed", "direction", "fit_speed", "fit_direction", "misfit",
                  "left_out_speed", "left_out_direction", "left_out_misfit"]


def table(stations, result, held):
    """Rows of REPORT_COLUMNS, one per station: m/s, degrees from grid north; misfit is the length of the vector
    difference; the left_out columns are the wind there from a fit to the other sites (NaN for one site)."""
    hu, hv = held if held is not None else (np.full(len(stations), np.nan),) * 2
    rows = []
    for n, s in enumerate(stations):
        row = [s.name, s.x, s.y, s.height, math.hypot(s.u, s.v), float(direction_from(s.u, s.v))]
        for u, v in ((result.u[n], result.v[n]), (hu[n], hv[n])):
            row += [math.hypot(u, v), float(direction_from(u, v)), math.hypot(u - s.u, v - s.v)]
        rows.append(row)
    return rows


def write_report(path, rows):
    return write_csv(path, REPORT_COLUMNS, rows)
