"""One field as a JSON grid: the ESRI ASCII grid's header and values under WindNinja's names.

    write_json_grid(path, field, corner, h, digits, nodata, wkt)
    header, field, x, y = read_json_grid(path)

The keys, their order and the order of the values are those of WindNinja's AsciiGrid::write_json_Grid: ncols, nrows,
xllcorner, yllcorner, cellsize, NODATA_value, WKT (the projection's text, empty when it is not known) and data, one
flat list, the north row first and west to east. WindNinja's file leaves out the commas after five of the header's
lines and writes one after the last value, which the JSON standard (RFC 8259) does not allow; the file written here
is valid JSON. The values have 9 significant digits, as in the ASCII grids (WindNinja: 2 decimals, whole degrees).
"""
import json

import numpy as np

from .index import LibraryError


def write_json_grid(path, field, corner, h, digits, nodata, wkt):
    """field (nx, ny), west-east by south-north, NaN and infinite values as nodata; corner: the south-west corner of
    the south-west cell, written with digits decimals; h: the cell size; wkt: the projection's text or None."""
    nx, ny = field.shape
    rows = np.where(np.isfinite(field), field, nodata).T[::-1]              # north row first, west to east
    with open(path, "w", encoding="utf-8") as fh:
        fh.write('{\n"ncols":%d,\n"nrows":%d,\n"xllcorner":%.*f,\n"yllcorner":%.*f,\n"cellsize":%.9g,\n'
                 '"NODATA_value":%g,\n"WKT":%s,\n"data":[\n'
                 % (nx, ny, digits, corner[0], digits, corner[1], h, nodata, json.dumps((wkt or "").strip())))
        for n, row in enumerate(rows):
            fh.write(",".join("%.9g" % a for a in row) + (",\n" if n < ny - 1 else "\n"))
        fh.write("]\n}\n")
    return [path]


def read_json_grid(path):
    """(header, field, x, y) as grids.read_grid gives them, the header with the file's own keys."""
    try:
        with open(path, encoding="utf-8") as fh:
            header = json.load(fh)
        data = np.array(header.pop("data"), dtype=float)
        nx, ny, h = header["ncols"], header["nrows"], header["cellsize"]
        x = header["xllcorner"] + (np.arange(nx) + 0.5) * h
        y = header["yllcorner"] + (np.arange(ny) + 0.5) * h
        nodata = header["NODATA_value"]
    except (ValueError, KeyError, TypeError, AttributeError) as err:
        raise LibraryError("%s: not a JSON grid (%s: %s)" % (path, type(err).__name__, err))
    if data.shape != (nx * ny,):
        raise LibraryError("%s: %d values, the header says %d rows of %d" % (path, data.size, ny, nx))
    field = data.reshape(ny, nx)[::-1].T.copy()
    field[field == nodata] = np.nan
    return header, field, x, y
