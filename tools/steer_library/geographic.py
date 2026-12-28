"""Latitude, longitude and true north for the wind library: points given in degrees, directions turned between grid
and true north, and grids in latitude and longitude (WGS 84, EPSG:4326).

    turn = library_turn(geo, option)                what a direction from true north is less, to be from grid north
    points = to_case(geo, points, option)           [(name, lat, lon)] as [(name, x, y)] in the case frame
    lat, lon = lat_lon_of(geo, x, y)                of points of the case frame
    turn = turn_at(geo, x, y)                       the bearing of grid north from true north at points (degrees)
    lons, lats, note = cells(geo, xs, ys)           the cells of a geographic grid that covers the cells xs, ys
    frame = Geographic()                            stands in for a Georeference when such a grid is written
    sample = Sampler(lib, geo, xs, ys, lons, lats)  sample(field): a field on those cells

All need the UTM zone of a case whose centre is given as domain.center_lat_lon.

One angle or many. A wind library's direction is the direction of a whole run, so a direction given from true north
is turned by one angle, the convergence at domain.center_lat_lon, as the case tool turns wind.direction and as
WindNinja turns its input direction (at the DEM's centre). A direction written for a cell or a point is turned by the
convergence there (WindNinja adds its one angle everywhere).

The geographic cells are square in degrees. Their side is the projected cell's size divided by the length of a degree
of latitude at the grid's centre, so that they are as tall as the projected cells and narrower on the ground by
cos(latitude). They cover the projected cells' extent; a cell whose centre is outside it has no data. The value at a
cell's centre is bilinear between the library's columns, with the nearest column's value within half a column of the
domain's faces, as in the projected grids; the direction is taken from the wind components there and turned by the
convergence there, as north is true north in such a grid.
"""
import math

import numpy as np

from steer_case import geo as utm  # index.py puts tools/ on the path

from .index import LibraryError

EPSG = 4326
EDGE_POINTS = 257           # along each side of the extent, to find its longest reach in degrees
COVER_TOL = 1.0e-6          # of a cell: an extent this little beyond a whole number of cells takes no further one
SUFFIX = "-4326"            # at the end of the file names, as WindNinja's
WKT = ('GEOGCS["GCS_WGS_1984",DATUM["D_WGS_1984",SPHEROID["WGS_1984",6378137.0,298.257223563]],'
       'PRIMEM["Greenwich",0.0],UNIT["Degree",0.0174532925199433]]')


class Geographic:
    """Takes the place of grids.Georeference for a grid whose x and y are longitude and latitude."""
    origin = (0.0, 0.0)
    digits = 10             # of the corner in an ASCII grid: 1e-10 degree is 0.01 mm

    def prj(self):
        return WKT


def _need_zone(geo, option):
    if geo.zone is None:
        raise LibraryError("%s: needs a case whose centre is given as domain.center_lat_lon (this one: %s)"
                           % (option, geo.source))


def library_turn(geo, option):
    """The convergence at domain.center_lat_lon: a direction from true north less this is from grid north."""
    _need_zone(geo, option)
    return float(utm.grid_convergence(geo.center[0], geo.center[1], geo.zone))


def to_case(geo, points, option):
    """[(name, x, y)] in the case frame of points [(name, latitude, longitude)]."""
    _need_zone(geo, option)
    out = []
    for name, lat, lon in points:
        if not (-90.0 <= lat <= 90.0 and -180.0 <= lon <= 180.0):
            raise LibraryError("%s: %g %g: latitude must be in [-90, 90] and longitude in [-180, 180] (the order is "
                               "latitude, longitude)" % (option, lat, lon))
        with np.errstate(all="ignore"):                 # a place 90 degrees from the meridian; refused as outside
            east, north, _, _ = utm.latlon_to_utm(lat, lon, geo.zone, geo.south)
        out.append((name, float(east) - geo.origin[0], float(north) - geo.origin[1]))
    return out


def lat_lon_of(geo, x, y):
    """Latitude and longitude (in [-180, 180)) of points of the case frame."""
    lat, lon = utm.utm_to_latlon(np.asarray(x, dtype=float) + geo.origin[0], np.asarray(y, dtype=float) + geo.origin[1],
                                 geo.zone, geo.south)
    return lat, np.where((lon < -180.0) | (lon >= 180.0), np.mod(lon + 180.0, 360.0) - 180.0, lon)


def turn_at(geo, x, y):
    """The bearing of grid north from true north (degrees, clockwise) at points of the case frame."""
    lat, lon = lat_lon_of(geo, x, y)
    return utm.grid_convergence(lat, lon, geo.zone)


def turned(direction, turn):
    """A direction from grid north as one from true north, in [0, 360); NaN stays NaN."""
    out = np.mod(np.asarray(direction, dtype=float) + turn, 360.0)
    return np.where(out >= 360.0, 0.0, out)                 # -1e-20 % 360 is 360.0


def turned_wind(u, v, turn):
    """The components (u east, v north) of a wind from grid north as those from true north: the vector turned
    clockwise by turn (degrees), as turned() turns its direction."""
    c, s = np.cos(np.radians(turn)), np.sin(np.radians(turn))
    return u * c + v * s, v * c - u * s


def degree_of_latitude(lat):
    """The length (m) of a degree of latitude: the ellipsoid's meridian radius of curvature times pi / 180."""
    e2 = utm.WGS84_F * (2.0 - utm.WGS84_F)
    s = math.sin(math.radians(lat))
    return math.radians(utm.WGS84_A * (1.0 - e2) / (1.0 - e2 * s * s) ** 1.5)


def _faces(c):
    h = float(c[-1] - c[0]) / (len(c) - 1)
    return float(c[0]) - 0.5 * h, float(c[-1]) + 0.5 * h, h


def cells(geo, xs, ys, most):
    """(longitudes, latitudes, note): the cell centres of the geographic grid that covers the projected cells
    centred at xs, ys (case frame). Refuses an extent that crosses 180 degrees and more than most cells."""
    west, east, h = _faces(xs)
    south, north, _ = _faces(ys)
    a, b = np.linspace(west, east, EDGE_POINTS), np.linspace(south, north, EDGE_POINTS)
    lat, lon = lat_lon_of(geo, np.concatenate([a, a, np.full(b.shape, west), np.full(b.shape, east)]),
                          np.concatenate([np.full(a.shape, south), np.full(a.shape, north), b, b]))
    if lon.max() - lon.min() > 180.0:
        raise LibraryError("--grid-coordinates geographic: the extent crosses the 180 degree meridian")
    step = h / degree_of_latitude(0.5 * (lat.min() + lat.max()))
    out = []
    for c in (lon, lat):
        n = max(2, int(math.ceil((c.max() - c.min()) / step - COVER_TOL)))
        out.append(0.5 * (c.min() + c.max()) + (np.arange(n) - 0.5 * (n - 1)) * step)
    if len(out[0]) * len(out[1]) > most:
        raise LibraryError("--grid-coordinates geographic: %d x %d cells; at most %d in all (give a coarser "
                           "--resolution)" % (len(out[0]), len(out[1]), most))
    return out[0], out[1], ("%d x %d cells of %.6g degrees in latitude and longitude, directions from true north"
                            % (len(out[0]), len(out[1]), step))


class Sampler:
    """The library's fields on the geographic cells lons, lats that cover the projected cells xs, ys."""

    def __init__(self, lib, geo, xs, ys, lons, lats):
        lat, lon = np.meshgrid(lats, lons)                  # (longitude, latitude)
        east, north, _, _ = utm.latlon_to_utm(lat, lon, geo.zone, geo.south)
        x, y = east - geo.origin[0], north - geo.origin[1]
        west, eastern, _ = _faces(xs)
        south, northern, _ = _faces(ys)
        self.inside = (x >= west) & (x <= eastern) & (y >= south) & (y <= northern)
        self.turn = utm.grid_convergence(lat, lon, geo.zone)
        self.at = [self._index(c, p) for c, p in ((lib.x, x), (lib.y, y))]

    @staticmethod
    def _index(c, p):
        """The column left of p and the weight of the next one; the outermost column beyond the first and last."""
        i = np.clip(np.searchsorted(c, p, side="right") - 1, 0, len(c) - 2)
        return i, np.clip((p - c[i]) / (c[i + 1] - c[i]), 0.0, 1.0)

    def __call__(self, field):
        f = np.asarray(field, dtype=float)
        (i, s), (j, t) = self.at
        value = ((1.0 - s) * (1.0 - t) * f[i, j] + s * (1.0 - t) * f[i + 1, j]
                 + (1.0 - s) * t * f[i, j + 1] + s * t * f[i + 1, j + 1])
        return np.where(self.inside, value, np.nan)
