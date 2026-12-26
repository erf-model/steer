"""Latitude and longitude to UTM and back, without pyproj.

The Krueger series in the third flattening n (Karney 2011, J. Geodesy 85,
475-485, eqs. 7-11 and 35), kept to n^3: the truncation is below 1 mm within
a UTM zone. WGS 84.

    zone = floor((lon + 180) / 6) + 1,   lon0 = 6 zone - 183
    E = 500000 + k0 A (eta' + sum_j alpha_j cos(2 j xi') sinh(2 j eta'))
    N = N0     + k0 A (xi'  + sum_j alpha_j sin(2 j xi') cosh(2 j eta'))

with k0 = 0.9996 and N0 = 10^7 m in the southern hemisphere. A domain that
crosses a zone boundary is projected in the zone of its centre (give ``zone``).
The y axis of the projection is grid north; it differs from true north by the
meridian convergence, about (lon - lon0) sin(lat) (grid_convergence), which the
projection does not remove.

The way back (utm_to_latlon) is the reverted series of the same paper (eqs. 11
and 36), also kept to n^3; a point taken to UTM and back returns within 1e-8
degrees (1 mm) inside a zone.
"""
import math

import numpy as np

WGS84_A = 6378137.0
WGS84_F = 1.0 / 298.257223563
K0 = 0.9996


def utm_zone(lon):
    """The UTM zone (1 to 60) of a longitude in degrees."""
    return int(math.floor((float(lon) + 180.0) / 6.0)) % 60 + 1


def grid_convergence(lat, lon, zone):
    """The bearing of grid north from true north (degrees, clockwise) at a point of a UTM zone, or at
    arrays of points (on the sphere: within 0.001 degree of the ellipsoid's inside a zone). A bearing from
    grid north is the bearing from true north less this angle."""
    dlam = np.radians(lon - (6.0 * zone - 183.0))
    return np.degrees(np.arctan(np.tan(dlam) * np.sin(np.radians(lat))))


def latlon_to_utm(lat, lon, zone=None, south=None):
    """Easting and northing (m) of latitude and longitude (degrees; arrays allowed).

    ``zone`` defaults to that of the mean longitude; ``south`` (a false
    northing of 10^7 m) to the sign of the mean latitude. Returns
    (easting, northing, zone, south).
    """
    lat = np.asarray(lat, dtype=float)
    lon = np.asarray(lon, dtype=float)
    if zone is None:
        zone = utm_zone(float(np.mean(lon)))
    if south is None:
        south = bool(np.mean(lat) < 0.0)
    n = WGS84_F / (2.0 - WGS84_F)
    big_a = WGS84_A / (1.0 + n) * (1.0 + n * n / 4.0 + n ** 4 / 64.0)
    alpha = (n / 2.0 - 2.0 * n * n / 3.0 + 5.0 * n ** 3 / 16.0,
             13.0 * n * n / 48.0 - 3.0 * n ** 3 / 5.0,
             61.0 * n ** 3 / 240.0)
    phi = np.radians(lat)
    dlam = np.radians(lon - (6.0 * zone - 183.0))
    e = 2.0 * math.sqrt(n) / (1.0 + n)
    t = np.sinh(np.arctanh(np.sin(phi)) - e * np.arctanh(e * np.sin(phi)))
    xi = np.arctan2(t, np.cos(dlam))
    eta = np.arctanh(np.sin(dlam) / np.sqrt(1.0 + t * t))
    east = eta.copy()
    north = xi.copy()
    for j, a in enumerate(alpha, start=1):
        east = east + a * np.cos(2 * j * xi) * np.sinh(2 * j * eta)
        north = north + a * np.sin(2 * j * xi) * np.cosh(2 * j * eta)
    east = 500000.0 + K0 * big_a * east
    north = (1.0e7 if south else 0.0) + K0 * big_a * north
    return east, north, zone, south


def utm_to_latlon(east, north, zone, south=False):
    """Latitude and longitude (degrees; arrays allowed) of an easting and northing (m) in a UTM zone; ``south``
    says the northing carries the false northing of 10^7 m."""
    east = np.asarray(east, dtype=float)
    north = np.asarray(north, dtype=float)
    n = WGS84_F / (2.0 - WGS84_F)
    big_a = WGS84_A / (1.0 + n) * (1.0 + n * n / 4.0 + n ** 4 / 64.0)
    beta = (n / 2.0 - 2.0 * n * n / 3.0 + 37.0 * n ** 3 / 96.0,
            n * n / 48.0 + n ** 3 / 15.0,
            17.0 * n ** 3 / 480.0)
    delta = (2.0 * n - 2.0 * n * n / 3.0 - 2.0 * n ** 3,
             7.0 * n * n / 3.0 - 8.0 * n ** 3 / 5.0,
             56.0 * n ** 3 / 15.0)
    xi = (north - (1.0e7 if south else 0.0)) / (K0 * big_a)
    eta = (east - 500000.0) / (K0 * big_a)
    xi1 = xi.copy()
    eta1 = eta.copy()
    for j, b in enumerate(beta, start=1):
        xi1 = xi1 - b * np.sin(2 * j * xi) * np.cosh(2 * j * eta)
        eta1 = eta1 - b * np.cos(2 * j * xi) * np.sinh(2 * j * eta)
    chi = np.arcsin(np.sin(xi1) / np.cosh(eta1))
    phi = chi.copy()
    for j, d in enumerate(delta, start=1):
        phi = phi + d * np.sin(2 * j * chi)
    lam = np.arctan2(np.sinh(eta1), np.cos(xi1))
    return np.degrees(phi), np.degrees(lam) + (6.0 * zone - 183.0)
