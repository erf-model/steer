"""Drive a wind library with a weather model's forecast: one direction and one speed for each forecast hour.

    ready = Site(lib)                    the library's domain on the map; refuses a library this cannot use
    points = ready.points(hour)          the model's 10 m winds (nwp.Hour) as Points in the case frame
    rows = fit_hours(ready, hours)       [Row]: the wind of the library closest to the model's, hour by hour
    schedule = schedule_of(rows, zone)   [(local time, direction, speed, None)] for atm.export_series

The model's wind at a point stands for its grid cell, 2.5 to 28 km wide. So it is compared with the mean of the
library's wind over that cell (the part inside the domain), not with the wind of one column, which may be a ridge or a
gully the model does not have. The points are those of the model inside the domain. With fewer than FEW of them the
answer would depend on where they happen to lie, so the model's wind is interpolated to the domain's centre instead: one
point, compared with the library's mean over the model's cell around it.

The fit is that of stations.py: least squares on u and v, in closed form, every point counting the same.
"""
import collections
import math

import numpy as np

from . import stations
from .grids import direction_from, georeference
from .index import LibraryError
from .localtime import local

HEIGHT = 10.0                    # m: the model's wind
Point = collections.namedtuple("Point", "name x y height u v half")       # half: (x, y) half-widths of its cell, m
# The model's mean speed, and the speed and direction of its mean vector; the speed of the library's mean vector over the
# same cells; and what Library.wind takes: fit_speed (at the reference point and the first height) and fit_direction.
Row = collections.namedtuple("Row", "lead valid points mean_speed speed direction library_speed fit_speed fit_direction "
                                    "rms edge")
COLUMNS = ["valid_utc", "local_time", "forecast_hour", "points", "model_speed", "model_vector_speed",
           "model_direction", "library_vector_speed", "rms_misfit", "direction", "speed"]
FEW = 4                          # fewer points in the domain: the wind at its centre instead
TIME = "%Y-%m-%dT%H:%M"


class CellWinds(stations.Winds):
    """The library's unit winds as means over each point's cell."""

    def sample(self, lib, field, point):
        return cell_mean(lib, field, point)


def cell_mean(lib, field, point):
    """(u, v) of field = {u, v} [x, y] on the columns lib.x, lib.y as the mean over the point's cell."""
    dx, dy = lib.x[1] - lib.x[0], lib.y[1] - lib.y[0]                  # never less than the column the point is in
    i = np.abs(lib.x - point.x) <= max(point.half[0], 0.5000001 * dx)
    j = np.abs(lib.y - point.y) <= max(point.half[1], 0.5000001 * dy)
    return [field[f][np.ix_(i, j)].mean() for f in ("u", "v")]


class Place:
    """A domain on the map: the column centres x and y in the case frame, and the frame's Georeference."""

    def __init__(self, x, y, frame, height=HEIGHT):
        from steer_case import geo                            # steer_case sits beside steer_library in tools/
        self.x, self.y, self.frame, self.height, self.geo = x, y, frame, height, geo
        self.centre = (0.5 * float(x[0] + x[-1]), 0.5 * float(y[0] + y[-1]))
        lat, lon = self.latlon(*self.centre)
        self.site = (float(lat), float(lon))
        self.reach = 1.05 * 0.5 * math.hypot(x[-1] - x[0], y[-1] - y[0])     # m; the grid may be turned

    def latlon(self, x, y):
        f = self.frame
        return self.geo.utm_to_latlon(x + f.origin[0], y + f.origin[1], f.zone, f.south)

    def on_case(self, hour):
        """(x, y, u, v) of an nwp.Hour's points, along the case's axes (grid north)."""
        f = self.frame
        east, north = self.geo.latlon_to_utm(hour.lat, hour.lon, f.zone, f.south)[:2]
        gamma = np.radians(stations.grid_convergence(hour.lat, hour.lon, f.zone))
        return (east - f.origin[0], north - f.origin[1], np.cos(gamma) * hour.u - np.sin(gamma) * hour.v,
                np.sin(gamma) * hour.u + np.cos(gamma) * hour.v)

    def points(self, hour):
        """[Point] of an nwp.Hour, u and v along the case's axes (grid north)."""
        x, y, u, v = self.on_case(hour)
        inside = (x >= self.x[0]) & (x <= self.x[-1]) & (y >= self.y[0]) & (y <= self.y[-1])
        if inside.sum() >= FEW:
            use = np.argwhere(inside & np.isfinite(u + v))
            if not len(use):
                raise LibraryError("forecast hour %g: the model has no wind inside the domain" % hour.lead)
            return [Point("%d,%d" % (j, i), float(x[j, i]), float(y[j, i]), self.height, float(u[j, i]),
                          float(v[j, i]), _half(x, y, j, i)) for j, i in use]
        j, i = np.unravel_index(np.argmin((x - self.centre[0]) ** 2 + (y - self.centre[1]) ** 2), x.shape)
        # the centre's place between the points: the grid is straight over one cell
        slope = np.array([[a[j, i + 1] - a[j, i - 1], a[j + 1, i] - a[j - 1, i]] for a in (x, y)]) / 2.0
        di, dj = np.linalg.solve(slope, [self.centre[0] - x[j, i], self.centre[1] - y[j, i]])
        i0, j0 = i - (di < 0.0), j - (dj < 0.0)
        a, b = i + di - i0, j + dj - j0
        mean = [(1 - a) * (1 - b) * w[j0, i0] + a * (1 - b) * w[j0, i0 + 1] + (1 - a) * b * w[j0 + 1, i0]
                + a * b * w[j0 + 1, i0 + 1] for w in (u, v)]
        if not np.isfinite(mean).all():
            raise LibraryError("forecast hour %g: the model has no wind around the domain" % hour.lead)
        return [Point("centre", self.centre[0], self.centre[1], self.height, float(mean[0]), float(mean[1]),
                      _half(x, y, j, i))]

    def wind_on(self, hour, px, py, cell):
        """(u, v) of an nwp.Hour along the case's axes at the case-frame points px, py, each the centre of a square of
        side ``cell``: bilinear between the model's points, and with points closer than ``cell`` the mean of such values
        at even places in the square, at most one spacing apart."""
        x, y, u, v = self.on_case(hour)
        if not np.isfinite(x + y).all():
            raise LibraryError("forecast hour %g: a point of the model has no place" % hour.lead)
        j, i = np.unravel_index(np.argmin((x - self.centre[0]) ** 2 + (y - self.centre[1]) ** 2), x.shape)
        if not (0 < j < x.shape[0] - 1 and 0 < i < x.shape[1] - 1):
            raise LibraryError("forecast hour %g: the model's points do not cover the domain" % hour.lead)
        m = max(1, math.ceil(cell / (2.0 * min(_half(x, y, j, i))) - 1.0e-6))
        inside = cell * ((np.arange(m) + 0.5) / m - 0.5)
        total = np.zeros((2,) + np.shape(px))
        for dy in inside:
            for dx in inside:
                a, b, near = place_of(x, y, px + dx, py + dy, i, j)
                if near is None:
                    raise LibraryError("forecast hour %g: the model's points do not cover the domain" % hour.lead)
                j0, i0 = near
                total += [(1 - a) * (1 - b) * w[j0, i0] + a * (1 - b) * w[j0, i0 + 1] + (1 - a) * b * w[j0 + 1, i0]
                          + a * b * w[j0 + 1, i0 + 1] for w in (u, v)]
        if not np.isfinite(total).all():
            raise LibraryError("forecast hour %g: the model has no wind in part of the domain" % hour.lead)
        return tuple(total / m ** 2)


def place_of(x, y, px, py, i, j):
    """(a, b, (j0, i0)): the points px, py lie at the share a of the way from column i0 to i0 + 1 and b from row j0 to
    j0 + 1 of the curved grid x, y [j, i]; Newton's method from the point (j, i). The last is None when a point is
    outside the grid."""
    nj, ni = x.shape
    fi, fj = np.full(np.shape(px), float(i)), np.full(np.shape(px), float(j))
    for _ in range(50):
        i0 = np.clip(np.floor(fi).astype(int), 0, ni - 2)
        j0 = np.clip(np.floor(fj).astype(int), 0, nj - 2)
        a, b = fi - i0, fj - j0
        miss, da, db = [], [], []
        for f, p in ((x, px), (y, py)):
            f00, f01, f10, f11 = f[j0, i0], f[j0, i0 + 1], f[j0 + 1, i0], f[j0 + 1, i0 + 1]
            miss.append(p - ((1 - a) * (1 - b) * f00 + a * (1 - b) * f01 + (1 - a) * b * f10 + a * b * f11))
            da.append((1 - b) * (f01 - f00) + b * (f11 - f10))
            db.append((1 - a) * (f10 - f00) + a * (f11 - f01))
        if max(np.abs(miss[0]).max(), np.abs(miss[1]).max()) < 1.0e-6:       # m
            inside = min(a.min(), b.min()) > -1.0e-9 and max(a.max(), b.max()) < 1.0 + 1.0e-9
            return a, b, (j0, i0) if inside else None
        det = da[0] * db[1] - db[0] * da[1]
        fi = fi + (miss[0] * db[1] - db[0] * miss[1]) / det
        fj = fj + (da[0] * miss[1] - miss[0] * da[1]) / det
    return None, None, None


class Site(Place):
    def __init__(self, lib):
        self.lib, frame = lib, georeference(lib)
        if frame.zone is None:
            raise LibraryError("forecast: needs a case placed by domain.center_lat_lon (the library has %s)"
                               % frame.source)
        if min(abs(h - HEIGHT) for h in lib.heights) > stations.HEIGHT_TOL:
            raise LibraryError("forecast: the models give the wind at 10 m; the library holds %s m. Build it with that "
                               "height too (make_steer_library.py build --heights ...)"
                               % ", ".join("%g" % h for h in lib.heights))
        self.note = stations.check_case(lib)
        if not any(s["converged"] for s in lib.sectors):
            raise LibraryError("no sector of the library reached STEER's steady verdict")
        super().__init__(lib.x, lib.y, frame, min(lib.heights, key=lambda h: abs(h - HEIGHT)))
        self.winds = {}

    def unit_winds(self, points):
        """The CellWinds of the points; the hours share them."""
        key = tuple((p.x, p.y) + p.half for p in points)
        if key not in self.winds:
            self.winds[key] = CellWinds(self.lib, points)
        return self.winds[key]


def _half(x, y, j, i):
    """Half the model's spacing along its rows and its columns (m), at a point with neighbours on every side."""
    return tuple(0.25 * math.hypot(x[p] - x[q], y[p] - y[q])
                 for p, q in (((j, i + 1), (j, i - 1)), ((j + 1, i), (j - 1, i))))


def fit_hours(site, hours):
    """[Row], one per nwp.Hour: the model's mean wind over the points and the library's wind closest to them. The
    direction is rounded to 0.01 degree and the speed to 0.001 m/s, which the grids' file names can hold."""
    rows = []
    for hour in hours:
        points = site.points(hour)
        o = np.array([[p.u, p.v] for p in points])
        winds = site.unit_winds(points)
        best = stations.solve(winds, o, np.arange(len(points))) if o.any() else None
        if best is None or round(best.speed, 3) <= 0.0:
            raise LibraryError("forecast hour %g (%s UTC): the model is calm there, or no direction of the library "
                               "blows along its wind; choose other --hours"
                               % (hour.lead, hour.valid.strftime(TIME)))
        mu, mv = o.mean(axis=0)
        mean = float(np.hypot(o[:, 0], o[:, 1]).mean())
        edge = stations.at_edge(winds, best)
        if edge and best.rms > 0.5 * math.sqrt((o ** 2).sum() / len(points)):
            raise LibraryError("forecast hour %g (%s UTC): the model's wind is from %.0f degrees, which the library does not "
                               "hold: the closest wind is from %g and misses the model's by %.1f of %.1f m/s; add "
                               "directions to the sweep or choose other --hours"
                               % (hour.lead, hour.valid.strftime(TIME), direction_from(mu, mv), best.direction, best.rms,
                                  mean))
        rows.append(Row(hour.lead, hour.valid, len(points), mean, math.hypot(mu, mv), float(direction_from(mu, mv)),
                        math.hypot(best.u.mean(), best.v.mean()), round(best.speed, 3),
                        _direction(winds, best.direction), best.rms, edge))
    return rows


def _direction(winds, direction):
    """Rounded to 0.01 degree, but never past a sector: beyond it there may be no other."""
    rounded = round(direction, 2)
    for s in winds.sectors:
        if min(direction, rounded) <= s["direction"] <= max(direction, rounded):
            return s["direction"]
    return rounded % 360.0


def schedule_of(rows, zone):
    """[(local time, direction, speed, None)]: atm.py's schedule, on the clock of zone (localtime.py)."""
    return [(local(r.valid, zone), r.fit_direction, r.fit_speed, None) for r in rows]


def table(rows, zone):
    """Lines of COLUMNS."""
    return [[r.valid.strftime(TIME), local(r.valid, zone).strftime(TIME), r.lead, r.points, r.mean_speed, r.speed,
             r.direction, r.library_speed, r.rms, r.fit_direction, r.fit_speed] for r in rows]


def write_schedule(path, rows, zone, title, height, above="ground"):
    """The schedule as the text file that atm --schedule reads; height: the library's first, where its speed holds."""
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("# %s\n# local time, degrees from grid north, m/s at the library's reference point, %g m "
                 "above the %s\n" % (title, height, above))
        for when, direction, speed, _ in schedule_of(rows, zone):
            fh.write("%s %.10g %.3f\n" % (when.strftime(TIME), direction, speed))
    return [path]
