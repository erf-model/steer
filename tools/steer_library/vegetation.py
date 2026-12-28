"""The height of the vegetation's top in every column of a run, as a height of STEER's (build --heights-above vegetation).

    top(folder, x, y, deck_value)    (nx, ny): the height above STEER's ground that is 0 m above the vegetation, and
                                     whether the column stands under trees that are a canopy

From the run's deck: 1.5 z0 where the vegetation is roughness (steer_case/displacement.py has the derivation), and the
canopy's height where trees stand (canopy.type = map), if that is higher. The interpolation spreads a little leaf area
into every column near a tree, so a column stands under trees only if points with leaves hold at least half of its
weight (TREED). z0, the canopy's height and its
leaf area index are interpolated to the column centres as the solver does it (Source/SurfaceRoughness.cpp, Canopy.cpp,
IdwInterpolator): inverse distance to the power terrain.idw_power over the terrain.idw_neighbors nearest points, of
ln z0 for the roughness.
"""
import os

import numpy as np

from steer_case import displacement
from steer_case.slope_wind import nearest

SAME_POINT = 1.0e-6                      # m: a point this close gives its own value, as in the solver
SPARE = 8                                # neighbours beyond idw_neighbors, to break ties by the points' order (enough for a
                                         # grid; not for a file that gives each point four times or more)
TREED = 0.5                              # share of a column's weight on points with leaves, to stand under trees


def _points(path, key):
    """x, y and value of an 'x y value' file."""
    rows = []
    try:
        with open(path, encoding="utf-8", errors="replace") as fh:
            for line in fh:
                parts = line.split("#")[0].replace(",", " ").split()
                if len(parts) != 3:
                    continue                                       # as the solver's reader
                try:
                    rows.append([float(p) for p in parts])
                except ValueError:
                    continue
    except OSError as err:
        raise ValueError("%s = %s: cannot be read (%s)" % (key, path, err.strerror))
    data = np.array(rows)
    if not rows or not np.isfinite(data).all():
        raise ValueError("%s = %s: holds no 'x y value' points, or one that is not finite" % (key, path))
    return data.T


def interpolate(px, py, value, x, y, neighbors, power):
    """The solver's inverse-distance mean of ``value`` at the points x, y (1-D)."""
    k, d2 = nearest(px, py, x, y, count=min(neighbors + SPARE, px.size))
    order = np.lexsort((k, d2), axis=1)[:, :neighbors]
    k, d2 = np.take_along_axis(k, order, axis=1), np.take_along_axis(d2, order, axis=1)
    weight = np.maximum(d2, SAME_POINT ** 2) ** (-0.5 * power)
    out = (weight * value[k]).sum(axis=1) / weight.sum(axis=1)
    return np.where(d2[:, 0] < SAME_POINT ** 2, value[k[:, 0]], out)


def top(folder, x, y, deck_value):
    """See above; x (nx) and y (ny) are the column centres. ``deck_value(path, key, default)`` reads the deck."""
    deck = os.path.join(folder, "inputs")

    def get(key, default=None):
        return deck_value(deck, key, default)
    neighbors, power = int(get("terrain.idw_neighbors", "6")), float(get("terrain.idw_power", "2"))
    gx, gy = (a.ravel() for a in np.meshgrid(x, y, indexing="ij"))
    shape = len(x), len(y)

    def field(key, log=False, change=None):
        if get(key) is None:
            raise ValueError("%s: no %s" % (deck, key))
        path = os.path.join(folder, get(key))
        px, py, value = _points(path, key)
        if px.size < neighbors:
            raise ValueError("%s = %s: %d points, fewer than terrain.idw_neighbors = %d" % (key, path, px.size, neighbors))
        if change is not None:
            value = change(value)
        if not log:
            return interpolate(px, py, value, gx, gy, neighbors, power).reshape(shape)
        if not (value > 0.0).all():
            raise ValueError("%s = %s: holds a roughness length that is not above 0" % (key, path))
        return np.exp(interpolate(px, py, np.log(value), gx, gy, neighbors, power)).reshape(shape)

    if get("bc.surface_z0_file") is not None:
        z0 = field("bc.surface_z0_file", log=True)
    elif get("bc.surface_z0") is not None:
        z0 = np.full(shape, float(get("bc.surface_z0")))
    else:
        raise ValueError("%s: no bc.surface_z0 or bc.surface_z0_file; --heights-above vegetation needs the ground's "
                         "roughness" % deck)
    out = displacement.offset(z0)
    canopy = get("canopy.type", "none")
    if canopy == "map":
        trees = field("canopy.lai_file", change=lambda lai: np.where(lai > 0.0, 1.0, 0.0)) >= TREED - 1.0e-12
        trees &= field("canopy.height_file") > out
        return np.where(trees, field("canopy.height_file"), out), trees
    if canopy != "none":
        raise ValueError("%s: canopy.type = %s; --heights-above vegetation reads the trees' height from a canopy map only"
                         % (deck, canopy))
    return out, np.zeros(shape, dtype=bool)
