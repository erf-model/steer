"""Drive a wind library with a weather model's forecast: one direction and one speed for each forecast hour.

    ready = Site(lib)                    the library's domain on the map; refuses a library this cannot use
    points = ready.points(hour)          the model's 10 m winds (nwp.Hour) as Points in the case frame
    rows = fit_hours(ready, hours)       [Row]: the wind of the library closest to the model's, hour by hour
    schedule = schedule_of(rows, shift)  [(local time, direction, speed, None)] for atm.export_series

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
        dx, dy = lib.x[1] - lib.x[0], lib.y[1] - lib.y[0]              # never less than the column the point is in
        i = np.abs(lib.x - point.x) <= max(point.half[0], 0.5000001 * dx)
        j = np.abs(lib.y - point.y) <= max(point.half[1], 0.5000001 * dy)
        return [field[f][np.ix_(i, j)].mean() for f in ("u", "v")]


class Site:
    def __init__(self, lib):
        from steer_case import geo                            # steer_case sits beside steer_library in tools/
        self.lib, self.geo, self.frame = lib, geo, georeference(lib)
        if self.frame.zone is None:
            raise LibraryError("forecast: needs a case placed by domain.center_lat_lon (the library has %s)"
                               % self.frame.source)
        if min(abs(h - HEIGHT) for h in lib.heights) > stations.HEIGHT_TOL:
            raise LibraryError("forecast: the models give the wind at 10 m; the library holds %s m. Build it with that "
                               "height too (make_steer_library.py build --heights ...)"
                               % ", ".join("%g" % h for h in lib.heights))
        self.height = min(lib.heights, key=lambda h: abs(h - HEIGHT))
        self.note = stations.check_case(lib)
        if not any(s["converged"] for s in lib.sectors):
            raise LibraryError("no sector of the library reached STEER's steady verdict")
        self.centre = (0.5 * float(lib.x[0] + lib.x[-1]), 0.5 * float(lib.y[0] + lib.y[-1]))
        lat, lon = self.latlon(*self.centre)
        self.site = (float(lat), float(lon))
        self.reach = 1.05 * 0.5 * math.hypot(lib.x[-1] - lib.x[0], lib.y[-1] - lib.y[0])     # m; the grid may be turned
        self.winds = {}

    def latlon(self, x, y):
        f = self.frame
        return self.geo.utm_to_latlon(x + f.origin[0], y + f.origin[1], f.zone, f.south)

    def points(self, hour):
        """[Point] of an nwp.Hour, u and v along the case's axes (grid north)."""
        lib, f = self.lib, self.frame
        east, north = self.geo.latlon_to_utm(hour.lat, hour.lon, f.zone, f.south)[:2]
        x, y = east - f.origin[0], north - f.origin[1]
        gamma = np.radians(stations.grid_convergence(hour.lat, hour.lon, f.zone))
        u, v = np.cos(gamma) * hour.u - np.sin(gamma) * hour.v, np.sin(gamma) * hour.u + np.cos(gamma) * hour.v
        inside = (x >= lib.x[0]) & (x <= lib.x[-1]) & (y >= lib.y[0]) & (y <= lib.y[-1])
        if inside.sum() >= FEW:
            use = np.argwhere(inside & np.isfinite(u + v))
            if not len(use):
                raise LibraryError("forecast hour %d: the model has no wind inside the domain" % hour.lead)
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
            raise LibraryError("forecast hour %d: the model has no wind around the domain" % hour.lead)
        return [Point("centre", self.centre[0], self.centre[1], self.height, float(mean[0]), float(mean[1]),
                      _half(x, y, j, i))]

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
            raise LibraryError("forecast hour %d (%s UTC): the model is calm there, or no direction of the library "
                               "blows along its wind; choose other --hours"
                               % (hour.lead, hour.valid.strftime(TIME)))
        mu, mv = o.mean(axis=0)
        mean = float(np.hypot(o[:, 0], o[:, 1]).mean())
        edge = stations.at_edge(winds, best)
        if edge and best.rms > 0.5 * math.sqrt((o ** 2).sum() / len(points)):
            raise LibraryError("forecast hour %d (%s UTC): the model's wind is from %.0f degrees, which the library does not "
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


def schedule_of(rows, shift):
    """[(local time, direction, speed, None)]: atm.py's schedule; shift is the timedelta from UTC to local time."""
    return [(r.valid + shift, r.fit_direction, r.fit_speed, None) for r in rows]


def table(rows, shift):
    """Lines of COLUMNS."""
    return [[r.valid.strftime(TIME), (r.valid + shift).strftime(TIME), r.lead, r.points, r.mean_speed, r.speed,
             r.direction, r.library_speed, r.rms, r.fit_direction, r.fit_speed] for r in rows]


def write_schedule(path, rows, shift, title, height):
    """The schedule as the text file that atm --schedule reads; height: the library's first, where its speed holds."""
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("# %s\n# local time, degrees from grid north, m/s at the library's reference point, %g m "
                 "above the ground\n" % (title, height))
        for when, direction, speed, _ in schedule_of(rows, shift):
            fh.write("%s %.10g %.3f\n" % (when.strftime(TIME), direction, speed))
    return [path]
