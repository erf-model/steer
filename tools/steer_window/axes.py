"""How the plots name a place on the site (no Qt): latitude and longitude, the distance from the centre, or UTM.

The solver's x and y are metres east and north of the site's centre in the projection of the centre's UTM zone:

    easting = E0 + x,   northing = N0 + y,   (latitude, longitude) = UTM^-1(easting, northing)

with (E0, N0) the centre's. The meridians and parallels are not along x and y (the angle between them is the zone's
convergence, up to about 3 degrees), so a tick of longitude stands where its meridian meets the line the axis is drawn
along: the south edge of a map, or the slice itself.
"""
import math

import numpy as np

from steer_case import geo

SYSTEMS = (("degrees", "Latitude, longitude"), ("centre", "Distance from the centre"), ("utm", "UTM"))
DEFAULT = "degrees"
TITLES = {"degrees": ("Longitude", "Latitude"), "centre": ("x, m east", "y, m north"),
          "utm": ("Easting, m", "Northing, m")}
FORMAT = {"degrees": "%.6f", "centre": "%.0f", "utm": "%.0f"}         # of a place in a field: 0.1 m, or 1 m
SLACK = {"degrees": 0.1, "centre": 0.5, "utm": 0.5}                   # m: what that rounding may move a place by
TICKS = 8                  # at most
SAMPLES = 65               # of an axis, between which longitude and latitude are taken as straight


class PlaceError(Exception):
    """A place cannot be named this way; the message is for the page."""


class Site:
    """Where a result is: the origin (easting, northing) of its frame, the UTM zone and whether south of the equator."""

    def __init__(self, origin=(0.0, 0.0), zone=None, south=False):
        self.origin, self.zone, self.south = origin, zone, bool(south)

    def check(self, system):
        """PlaceError when the result does not say where on the Earth it is."""
        if system != "centre" and self.zone is None:
            raise PlaceError("The result does not say where it is on the Earth. Choose the distance from the centre.")

    def named(self, system, x, y):
        """(longitude, latitude), (x, y) or (easting, northing) of case-frame points."""
        self.check(system)
        if system == "centre":
            return x, y
        east, north = x + self.origin[0], y + self.origin[1]
        if system == "utm":
            return east, north
        lat, lon = geo.utm_to_latlon(east, north, self.zone, self.south)
        return lon, lat                                   # the longitude is one run of numbers across 180 degrees

    def placed(self, system, a, b):
        """Case-frame (x, y) of what named() gives."""
        self.check(system)
        if system == "centre":
            return float(a), float(b)
        if system == "utm":
            return float(a) - self.origin[0], float(b) - self.origin[1]
        if abs(b) > 90.0:                                 # over the pole: the projection would come down on the other side
            return 0.0, math.copysign(math.inf, b)
        east, north, _, _ = geo.latlon_to_utm(b, a, zone=self.zone, south=self.south)
        return float(east) - self.origin[0], float(north) - self.origin[1]

    def words(self, system, x=None, y=None):
        """The place of a slice (x or y) or a column (both) for a plot's title; latitude and longitude need both."""
        self.check(system)
        if system == "centre":
            parts = ["%.0f m %s" % (abs(v), names[v < 0.0]) for v, names in ((x, ("east", "west")), (y, ("north", "south")))
                     if v is not None]
            return " and ".join(parts) + " of the centre"
        if system == "utm":
            return ", ".join("%s %.0f m" % (name, v + o) for name, v, o in zip(("easting", "northing"), (x, y), self.origin)
                             if v is not None)
        lon, lat = self.named(system, x, y)
        return "latitude %.5f, longitude %.5f" % (lat, _wrapped(float(lon)))

    def label(self, system, along):
        """The label of an axis along x or y."""
        if system == "centre":
            return "Distance %s of the centre (m)" % ("east" if along == "x" else "north")
        if system == "utm":
            return "%s, UTM zone %d%s (m)" % ("Easting" if along == "x" else "Northing", self.zone, "S" if self.south else "N")
        return "Longitude (degrees)" if along == "x" else "Latitude (degrees)"

    def ticks(self, system, along, low, high, at):
        """(positions in m, their texts) of round values on the axis along x or y from ``low`` to ``high``; ``at``: the other
        coordinate (m) of the line the axis is drawn along."""
        self.check(system)
        s = np.linspace(low, high, SAMPLES)
        value = np.asarray(self.named(system, s, np.full(SAMPLES, float(at)))[0] if along == "x"
                           else self.named(system, np.full(SAMPLES, float(at)), s)[1], dtype=float)
        step = nice_step(float(value[-1] - value[0]) / TICKS)
        ticks = step * np.arange(math.ceil(value[0] / step - 1.0e-9), math.floor(value[-1] / step + 1.0e-9) + 1)
        digits = max(0, -int(math.floor(math.log10(step) + 1.0e-9)))
        turned = system == "degrees" and along == "x"
        return np.interp(ticks, value, s), ["%.*f" % (digits, (_wrapped(t) if turned else t) + 0.0) for t in ticks]


def _wrapped(lon):
    """A longitude in [-180, 180)."""
    return (lon + 180.0) % 360.0 - 180.0


def nice_step(step):
    """1, 2 or 5 times a power of ten: the first that is at least ``step``."""
    power = 10.0 ** math.floor(math.log10(step))
    return next(n * power for n in (1.0, 2.0, 5.0, 10.0) if n * power >= step * (1.0 - 1.0e-9))
