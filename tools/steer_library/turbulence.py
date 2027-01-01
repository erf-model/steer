"""The velocity fluctuation of a library wind, and its largest value in the column up to a height.

    velocity_fluctuation(k)                                    sqrt(2 k / 3), m/s
    column_heights(lib, top)                                   the library's heights up to top
    fluct = fields(lib, direction, speed, height, top=None)    {"velfluct": (nx, ny), "velfluct_max": (nx, ny)}

The turbulence kinetic energy per unit mass is k = (u'^2 + v'^2 + w'^2) / 2, so sqrt(2 k / 3) is the root mean square
of one component when the three are equal. WindNinja's momentum solver computes the same quantity (ninjafoam.cpp)
and draws its column maximum in the KMZ.

velfluct_max is the largest velocity fluctuation at the library's heights from its lowest to top, which must be one of
them: the library holds k at those heights only. It is therefore at most the maximum of the 3-D field over the same
column: a peak between two of the heights, or below the lowest, is not seen. WindNinja takes every layer of its mesh
from the ground up. The k of each height is blended between the sectors first and the maximum taken after.
"""
import numpy as np

from .index import LibraryError


def velocity_fluctuation(k):
    k = np.asarray(k, dtype=float)
    if (k < 0.0).any():
        raise LibraryError("--turbulence: the library holds a negative turbulence kinetic energy (%g m^2/s^2)" % k.min())
    return np.sqrt(2.0 / 3.0 * k)


def column_heights(lib, top):
    """The library's heights at or below top, lowest first; refuses a top that is not one of its heights."""
    try:
        top = lib.heights[lib.level(top)]
    except LibraryError as err:
        raise LibraryError("--turbulence-column: " + str(err).replace("--height: ", "", 1))
    return sorted(h for h in lib.heights if h <= top)


def fields(lib, direction, speed, height, top=None):
    """The velocity fluctuation (m/s) of Library.wind(direction, speed, height), and with top (m above the ground,
    one of the library's heights) its largest value at the library's heights up to top."""
    out = {"velfluct": velocity_fluctuation(lib.wind(direction, speed, height)["k"])}
    if top is not None:
        column = [lib.wind(direction, speed, h)["k"] for h in column_heights(lib, top)]
        out["velfluct_max"] = velocity_fluctuation(np.max(column, axis=0))
    return out
