"""A reader of FARSITE landscape files (.lcp), without GDAL.

A landscape file holds the ground and its vegetation on one grid: elevation, slope, aspect, fuel model and canopy
cover, then canopy height, base height and bulk density when it has crown fuels, then duff loading and coarse woody
fuel when it has ground fuels. The layout (little-endian):

    byte 0      int32        21: crown fuels, 20: none
         4      int32        21: ground fuels, 20: none
         4164   int32 x 2    columns, rows
         4172   double x 4   east, west, north and south edge
         4204   int32        unit of the edges and the cells: 0 metres, 1 feet, 2 kilometres
         4208   double x 2   cell size in x and in y
         4224   int16 x 10   units: elevation, slope, aspect, fuel option, cover, height, base, density, duff, woody
         7316   int16        the values, all bands of a cell together, rows from the north, columns from the west

This is what GDAL's LCP driver reads; tools/test_steer_landscape.py compares the two when rasterio is there.
"""
import os
import struct

import numpy as np

from .errors import CaseError

HEADER = 7316
FOOT = 0.3048
NODATA = (-9999, -32768, 32767)
GRID_UNIT = {0: 1.0, 1: FOOT, 2: 1000.0}                         # to metres
ELEVATION_UNIT = {0: 1.0, 1: FOOT}
HEIGHT_UNIT = {1: 1.0, 2: FOOT, 3: 0.1, 4: 0.1 * FOOT}           # m, ft, m x 10, ft x 10
COVER_CLASSES, COVER_PERCENT = 0, 1


class Landscape:
    """x and y of the cell centres (m, increasing) and its bands: elevation (m), fuel (the model's number), cover (0 to
    1) and height (m; absent in a file without crown fuels).

    bands: {name: (the file's numbers [j, i], factor to the unit above, extra no-data value or None)}. The numbers stay
    as they are in the file until ``values`` is asked for a part of them, so a large file costs its own size."""

    def __init__(self, x, y, bands, source):
        self.x, self.y, self.bands, self.source = x, y, bands, source

    def values(self, name, rows=slice(None), columns=slice(None)):
        """A band in its unit, NaN for no data; ``rows`` and ``columns`` are slices of y and of x."""
        numbers, factor, nodata = self.bands[name]
        part = numbers[rows, columns]
        missing = np.isin(part, NODATA if nodata is None else NODATA + (nodata,))
        return np.where(missing, np.nan, part * float(factor))


def _unit(table, code, what, path, key):
    if code not in table:
        raise CaseError("%s = %s: %s has the unit code %d; %s are read"
                        % (key, path, what, code, ", ".join(str(c) for c in sorted(table))))
    return table[code]


def read(path, key, elevation_only=False):
    """The Landscape of an .lcp file. ``elevation_only`` leaves the vegetation out, with its units unread."""
    if not os.path.isfile(path):
        raise CaseError("%s = %s: no such file" % (key, path))
    with open(path, "rb") as handle:
        data = handle.read()
    if len(data) < HEADER:
        raise CaseError("%s = %s: %d bytes, shorter than the header of a landscape file (%d)"
                        % (key, path, len(data), HEADER))
    crown, ground = struct.unpack_from("<2i", data, 0)
    if crown not in (20, 21) or ground not in (20, 21):
        raise CaseError("%s = %s: not a landscape file (its first two numbers are %d and %d, not 20 or 21)"
                        % (key, path, crown, ground))
    nx, ny = struct.unpack_from("<2i", data, 4164)
    east, west, north, south = struct.unpack_from("<4d", data, 4172)
    to_m = _unit(GRID_UNIT, struct.unpack_from("<i", data, 4204)[0], "the grid", path, key)
    dx, dy = struct.unpack_from("<2d", data, 4208)
    units = struct.unpack_from("<10h", data, 4224)
    bands = 5 + (3 if crown == 21 else 0) + (2 if ground == 21 else 0)
    if nx < 1 or ny < 1 or len(data) != HEADER + 2 * nx * ny * bands:
        raise CaseError("%s = %s: %d bytes, which is not what its header says (%d x %d cells, %d bands)"
                        % (key, path, len(data), nx, ny, bands))
    # written so that an edge or a cell size that is not a number is refused too
    if not (dx > 0.0 and dy > 0.0 and abs(east - west - nx * dx) <= 0.5 * dx
            and abs(north - south - ny * dy) <= 0.5 * dy):
        raise CaseError("%s = %s: the header's edges (x %.10g .. %.10g, y %.10g .. %.10g) do not fit %d x %d cells of "
                        "%g x %g" % (key, path, west, east, south, north, nx, ny, dx, dy))
    raw = np.frombuffer(data, dtype="<i2", offset=HEADER).reshape(ny, nx, bands)[::-1, :, :]   # rows south to north
    x = to_m * (west + dx * (np.arange(nx) + 0.5))
    y = to_m * (north - dy * (np.arange(ny)[::-1] + 0.5))
    found = {"elevation": (raw[:, :, 0], _unit(ELEVATION_UNIT, units[0], "the elevation", path, key), None)}
    if elevation_only:
        return Landscape(x, y, found, path)
    if units[3] not in (0, 1):
        raise CaseError("%s = %s: its fuel numbers need a conversion file (fuel option %d); write the landscape with "
                        "fuel model numbers" % (key, path, units[3]))
    if units[4] == COVER_CLASSES and np.any((raw[:, :, 4] > 0) & (raw[:, :, 4] < max(NODATA))):
        raise CaseError("%s = %s: its canopy cover is in classes; write the landscape with the cover in percent"
                        % (key, path))
    if units[4] not in (COVER_CLASSES, COVER_PERCENT):
        raise CaseError("%s = %s: the canopy cover has the unit code %d; 1 (percent) is read" % (key, path, units[4]))
    found.update(fuel=(raw[:, :, 3], 1.0, None), cover=(raw[:, :, 4], 0.01, None))
    if crown == 21:
        found["height"] = (raw[:, :, 5], _unit(HEIGHT_UNIT, units[5], "the canopy height", path, key), None)
    return Landscape(x, y, found, path)
