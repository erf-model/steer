"""Wind vectors as a point shapefile, written without shapelib or GDAL.

    write_points(path, east, north, speed, direction, prj_text=None)     path.shp, .shx, .dbf (and .prj)
    info = read_points(path)        dict: points (n, 2), records [{field: value or None}], fields, box

The file follows WindNinja's ShapeVector: one point per cell centre, the south row first and west to east in
each row, with the attributes

    speed      number, 16 wide, 1 decimal     the speed in the units asked for
    dir        whole number, 8 wide           the direction the wind comes from, degrees clockwise from grid north
                                              (from true north when given is passed)
    AM_dir     whole number, 8 wide           dir + 180 (less 360 above 360), less 90 (plus 360 below 0): the
                                              rotation ArcMap's arithmetic style takes for an arrow along the wind
    QGIS_dir   whole number, 8 wide           dir + 180 (less 360 above 360): where the wind goes, for QGIS

each direction rounded as WindNinja does, (long)(value + 0.5), so 360 can appear where the value is within half
a degree below it. A cell with no speed is left out; a cell with a speed and no direction (calm) has the three
direction attributes empty (null), where WindNinja has no such cell.

Formats: the ESRI Shapefile Technical Description (July 1998) for .shp and .shx (shape type 1, Point) and
dBASE III for .dbf. The .dbf carries the fixed date shapelib writes (1995-07-26), so the same fields give the
same bytes.
"""
import math
import os
import struct

import numpy as np

from .index import LibraryError

FIELDS = (("speed", 16, 1), ("dir", 8, 0), ("AM_dir", 8, 0), ("QGIS_dir", 8, 0))
POINT = 1
MAX_WORDS = 2 ** 31 - 1          # the file length is a signed 32-bit count of 16-bit words


def directions(frm):
    """(dir, AM_dir, QGIS_dir) of the direction frm (degrees the wind comes from), as WindNinja's
    ShapeVector::makeShapeFiles rounds them."""
    to = frm + 180.0
    if to > 360.0:
        to -= 360.0
    arithmetic = to - 90.0
    if arithmetic < 0.0:
        arithmetic += 360.0
    return int(frm + 0.5), int(arithmetic + 0.5), int(to + 0.5)


def _header(words, box):
    return (struct.pack(">i5ii", 9994, 0, 0, 0, 0, 0, words) + struct.pack("<ii", 1000, POINT)
            + struct.pack("<8d", box[0], box[1], box[2], box[3], 0.0, 0.0, 0.0, 0.0))


def write_points(path, east, north, speed, direction, prj_text=None, given=None):
    """Points (east, north) with speed and direction (arrays of one length; a NaN speed leaves the point out, a
    NaN direction leaves its three attributes empty) as path with .shp, .shx and .dbf, and .prj when prj_text is
    given (a .prj of that name from an earlier export is removed when it is not). given: the values of dir when they
    are from another north than the map's (true north); AM_dir and QGIS_dir turn an arrow on the map and always follow
    direction. Returns the files."""
    stem = os.path.splitext(path)[0]
    east, north = np.asarray(east, dtype=float).ravel(), np.asarray(north, dtype=float).ravel()
    speed, direction = np.asarray(speed, dtype=float).ravel(), np.asarray(direction, dtype=float).ravel()
    if not (len(east) == len(north) == len(speed) == len(direction)):
        raise LibraryError("shapefile: %d, %d, %d and %d values for one set of points"
                           % (len(east), len(north), len(speed), len(direction)))
    named = direction if given is None else np.asarray(given, dtype=float).ravel()
    if len(named) != len(direction):
        raise LibraryError("shapefile: %d values of dir for %d points" % (len(named), len(direction)))
    keep = np.isfinite(speed)
    east, north, speed, direction = east[keep], north[keep], speed[keep], direction[keep]
    n = len(east)
    named = named[keep]
    if n == 0:
        raise LibraryError("shapefile: no cell has a speed")
    if 50 + 14 * n > MAX_WORDS:
        raise LibraryError("shapefile: %d points do not fit a .shp file" % n)
    limit = 10.0 ** (FIELDS[0][1] - FIELDS[0][2] - 2)
    if float(speed.min()) < 0.0 or float(speed.max()) >= limit:
        raise LibraryError("shapefile: speeds of %g to %g; a speed is 0 or more and fits the attribute (16 wide, "
                           "1 decimal)" % (float(speed.min()), float(speed.max())))
    known = direction[np.isfinite(direction)]
    if np.isinf(direction).any() or (len(known) and not (known.min() >= 0.0 and known.max() <= 360.0)):
        raise LibraryError("shapefile: directions of %g to %g; a direction is 0 to 360 degrees"
                           % (float(direction[~np.isnan(direction)].min()),
                              float(direction[~np.isnan(direction)].max())))
    box = (east.min(), north.min(), east.max(), north.max())
    shp, shx, rows = [], [], []
    for i in range(n):
        shx.append(struct.pack(">ii", 50 + 14 * i, 10))
        shp.append(struct.pack(">ii", i + 1, 10) + struct.pack("<idd", POINT, east[i], north[i]))
        row = " %16.1f" % speed[i]
        if math.isfinite(direction[i]):
            row += "%8d%8d%8d" % (directions(float(named[i]))[:1] + directions(float(direction[i]))[1:])
        else:
            row += " " * 24
        rows.append(row)
    with open(stem + ".shp", "wb") as fh:
        fh.write(_header(50 + 14 * n, box) + b"".join(shp))
    with open(stem + ".shx", "wb") as fh:
        fh.write(_header(50 + 4 * n, box) + b"".join(shx))
    record = 1 + sum(width for _, width, _ in FIELDS)
    with open(stem + ".dbf", "wb") as fh:
        fh.write(struct.pack("<4BIHH20x", 3, 95, 7, 26, n, 32 + 32 * len(FIELDS) + 1, record))
        for name, width, decimals in FIELDS:
            fh.write(struct.pack("<11sc4xBB14x", name.encode("ascii"), b"N", width, decimals))
        fh.write(b"\r" + "".join(rows).encode("ascii") + b"\x1a")
    files = [stem + ".shp", stem + ".shx", stem + ".dbf"]
    if prj_text:
        with open(stem + ".prj", "w", encoding="utf-8") as fh:
            fh.write(prj_text if prj_text.endswith("\n") else prj_text + "\n")
        files.append(stem + ".prj")
    elif os.path.isfile(stem + ".prj"):                          # an earlier export's: it is not this file's
        os.remove(stem + ".prj")
    return files


def read_points(path):
    """The point shapefile at path (.shp, with its .shx and .dbf) read back: dict of points (n, 2), records (one
    dict per point, None for an empty attribute), fields [(name, width, decimals)] and box. Checks the lengths
    the three files state against each other."""
    stem = os.path.splitext(path)[0]
    with open(stem + ".shp", "rb") as fh:
        shp = fh.read()
    with open(stem + ".shx", "rb") as fh:
        shx = fh.read()
    with open(stem + ".dbf", "rb") as fh:
        dbf = fh.read()
    for name, data in ((".shp", shp), (".shx", shx)):
        code, words = struct.unpack(">i", data[:4])[0], struct.unpack(">i", data[24:28])[0]
        version, kind = struct.unpack("<ii", data[28:36])
        if (code, version, kind) != (9994, 1000, POINT) or 2 * words != len(data):
            raise LibraryError("%s%s: not a point shapefile of the length its header states" % (stem, name))
    n = (len(shx) - 100) // 8
    points = np.empty((n, 2))
    for i in range(n):
        offset, length = struct.unpack(">ii", shx[100 + 8 * i:108 + 8 * i])
        number, words = struct.unpack(">ii", shp[2 * offset:2 * offset + 8])
        kind, x, y = struct.unpack("<idd", shp[2 * offset + 8:2 * offset + 28])
        if (number, words, length, kind) != (i + 1, 10, 10, POINT):
            raise LibraryError("%s.shp: record %d is not the point the index names" % (stem, i + 1))
        points[i] = x, y
    count, header, record = struct.unpack("<IHH", dbf[4:12])
    fields, at = [], 32
    while dbf[at:at + 1] != b"\r":
        name, kind, width, decimals = struct.unpack("<11sc4xBB14x", dbf[at:at + 32])
        fields.append((name.split(b"\0")[0].decode("ascii"), width, decimals))
        at += 32
    if count != n or header != at + 1 or len(dbf) != header + count * record + 1 or dbf[-1:] != b"\x1a":
        raise LibraryError("%s.dbf: %d records, the .shx has %d points" % (stem, count, n))
    records = []
    for i in range(n):
        row = dbf[header + i * record:header + (i + 1) * record].decode("ascii")
        values, col = {}, 1
        for name, width, decimals in fields:
            text = row[col:col + width].strip()
            values[name] = None if not text else (float(text) if decimals else int(text))
            col += width
        records.append(values)
    return dict(points=points, records=records, fields=fields, box=struct.unpack("<4d", shp[36:68]))
