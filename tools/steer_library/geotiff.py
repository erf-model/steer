"""One field as a GeoTIFF, written without GDAL.

    write_geotiff(path, x, y, field, origin, nodata, epsg=None, wkt=None, name="", units="")
    info = read_geotiff(path)        dict: field (nx, ny), x, y, nodata, keys {id: value}, name, units

A little-endian classic TIFF with one band of 64-bit floats in one uncompressed strip, the north row first, and
the GeoTIFF tags: ModelPixelScale and ModelTiepoint (the north-west corner of the north-west cell),
GTRasterType PixelIsArea, the projection, GDAL_NODATA, and GDAL_METADATA holding the band's description and
UNITS, as WindNinja's AsciiGrid::exportToTiff sets them. WindNinja writes the same band LZW-compressed in
tiles; the values, the georeference and the metadata are the same and the bytes are not.

The projection is ProjectedCSType = epsg when given (WGS 84 / UTM: 32600 + zone north, 32700 + zone south);
epsg = 4326 is latitude and longitude, written as GeographicType with x the longitude and y the latitude in degrees.
A projection known only by the text of a .prj file (wkt) has no code to put in the keys: the file then has no
projection keys and the text is written beside it as path.aux.xml (<PAMDataset><SRS>), the sidecar GDAL and
ArcGIS write and read for what a TIFF's own tags do not hold. With neither, the file has no projection. A
path.aux.xml left by an earlier export is removed when this one writes none: GDAL reads the sidecar before the
file's own keys.
"""
import os
import struct

import numpy as np

from .index import LibraryError

MAX_BYTES = 2 ** 32 - 1         # a classic TIFF holds offsets in 32 bits
UNIFORM_TOL = 1.0e-6            # relative spread of the cell size, as for the ASCII grids
_TYPE = {3: "H", 4: "I", 12: "d"}
_SIZE = {1: 1, 2: 1, 3: 2, 4: 4, 12: 8}


def _metadata(name, units):
    esc = _xml
    items = []
    if name:
        items.append('  <Item name="DESCRIPTION" sample="0" role="description">%s</Item>\n' % esc(name))
    if units:
        items.append('  <Item name="UNITS" sample="0">%s</Item>\n' % esc(units))
    return "<GDALMetadata>\n%s</GDALMetadata>" % "".join(items) if items else ""


def _geo_keys(epsg):
    """The GeoKeyDirectory shorts."""
    degrees = epsg == 4326
    keys = [(1024, 0, 1, 2 if degrees else 1)] if epsg else []    # GTModelType: geographic or projected
    keys.append((1025, 0, 1, 1))                                   # GTRasterType: PixelIsArea
    if degrees:
        keys.append((2048, 0, 1, int(epsg)))                       # GeographicType
        keys.append((2054, 0, 1, 9102))                            # GeogAngularUnits: degree
    elif epsg:
        keys.append((3072, 0, 1, int(epsg)))                       # ProjectedCSType
        keys.append((3076, 0, 1, 9001))                            # ProjLinearUnits: metre
    flat = [1, 1, 0, len(keys)]
    for key in keys:
        flat += key
    return flat


def _xml(text):
    return text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;").replace('"', "&quot;")


def write_geotiff(path, x, y, field, origin, nodata, epsg=None, wkt=None, name="", units=""):
    """field (nx, ny) at the cell centres x, y (case frame; uniform square cells of x[1] - x[0]) as a GeoTIFF;
    NaN and infinite values as nodata. origin: the case frame's (0, 0) in the projection. wkt (the text of a .prj) takes the place of
    epsg and goes to path.aux.xml. Returns the files written."""
    field = np.asarray(field, dtype=float)
    if field.shape != (len(x), len(y)) or len(x) < 2 or len(y) < 2:
        raise LibraryError("GeoTIFF: a field of shape %s on %d x %d cells" % (field.shape, len(x), len(y)))
    nx, ny = field.shape
    dx, dy = np.diff(np.asarray(x, dtype=float)), np.diff(np.asarray(y, dtype=float))
    spread = max(np.abs(dx - dx[0]).max(), np.abs(dy - dx[0]).max())
    if not (dx.min() > 0.0 and spread <= UNIFORM_TOL * dx[0]):
        raise LibraryError("GeoTIFF: the cells are not uniform squares (%g to %g m in x, %g to %g m in y)"
                           % (dx.min(), dx.max(), dy.min(), dy.max()))
    if 8 * nx * ny > MAX_BYTES - 65536:
        raise LibraryError("GeoTIFF: %d x %d cells do not fit a classic TIFF (4 GB)" % (nx, ny))
    h = float(x[1] - x[0])
    west = origin[0] + float(x[0]) - 0.5 * h
    top = origin[1] + float(y[-1]) + 0.5 * h
    data = np.where(np.isfinite(field), field, nodata).T[::-1].astype("<f8").tobytes()
    keys = _geo_keys(None if wkt else epsg)
    tags = [(256, 4, [nx]), (257, 4, [ny]), (258, 3, [64]), (259, 3, [1]), (262, 3, [1]), (273, 4, [8]),
            (277, 3, [1]), (278, 4, [ny]), (279, 4, [len(data)]), (284, 3, [1]), (339, 3, [3]),
            (33550, 12, [h, h, 0.0]), (33922, 12, [0.0, 0.0, 0.0, west, top, 0.0]), (34735, 3, keys)]
    meta = _metadata(name, units)
    if meta:
        tags.append((42112, 2, meta))
    tags.append((42113, 2, "%.17g" % nodata))
    extra, entries = b"", []
    extra_at = 8 + len(data)
    for tag, kind, values in tags:
        if kind == 2:
            raw = values.encode("ascii") + b"\0"
            count = len(raw)
        else:
            raw = struct.pack("<%d%s" % (len(values), _TYPE[kind]), *values)
            count = len(values)
        if len(raw) <= 4:
            entries.append(struct.pack("<HHI", tag, kind, count) + raw.ljust(4, b"\0"))
        else:
            entries.append(struct.pack("<HHII", tag, kind, count, extra_at + len(extra)))
            extra += raw + (b"\0" if len(raw) % 2 else b"")           # values start on a word boundary
    ifd_at = extra_at + len(extra)
    with open(path, "wb") as fh:
        fh.write(b"II" + struct.pack("<HI", 42, ifd_at))
        fh.write(data)
        fh.write(extra)
        fh.write(struct.pack("<H", len(entries)) + b"".join(entries) + struct.pack("<I", 0))
    if not wkt:
        if os.path.isfile(path + ".aux.xml"):                    # an earlier export's: it would be read for this file
            os.remove(path + ".aux.xml")
        return [path]
    with open(path + ".aux.xml", "w", encoding="utf-8") as fh:
        fh.write("<PAMDataset>\n  <SRS>%s</SRS>\n</PAMDataset>\n" % _xml(" ".join(wkt.split())))
    return [path, path + ".aux.xml"]


def read_geotiff(path):
    """What write_geotiff wrote, read back: dict of field (nx, ny, NaN for no data), x, y (cell centres in the
    file's coordinates), nodata, keys ({GeoKey id: value}), name and units. Reads uncompressed single-strip
    64-bit float files only."""
    with open(path, "rb") as fh:
        f = fh.read()
    if f[:4] != b"II*\0":
        raise LibraryError("%s: not a little-endian classic TIFF" % path)
    at = struct.unpack("<I", f[4:8])[0]
    tags = {}
    for i in range(struct.unpack("<H", f[at:at + 2])[0]):
        entry = f[at + 2 + 12 * i:at + 14 + 12 * i]
        tag, kind, count = struct.unpack("<HHI", entry[:8])
        if kind not in _SIZE:
            continue
        size = _SIZE[kind] * count
        raw = entry[8:8 + size] if size <= 4 else f[struct.unpack("<I", entry[8:])[0]:][:size]
        tags[tag] = (raw.split(b"\0")[0].decode("ascii") if kind == 2
                     else struct.unpack("<%d%s" % (count, _TYPE.get(kind, "B")), raw))
    nx, ny = tags[256][0], tags[257][0]
    if (tags[258][0], tags[259][0], tags[339][0], len(tags[273])) != (64, 1, 3, 1):
        raise LibraryError("%s: not one uncompressed strip of 64-bit floats" % path)
    data = np.frombuffer(f, dtype="<f8", count=nx * ny, offset=tags[273][0]).reshape(ny, nx)
    field = data[::-1].T.copy()
    nodata = float(tags[42113]) if 42113 in tags else None
    if nodata is not None:
        field[field == nodata] = np.nan
    h, tie = tags[33550][0], tags[33922]
    directory = tags[34735]
    keys = {directory[k]: directory[k + 3] for k in range(4, 4 + 4 * directory[3], 4)}
    meta = tags.get(42112, "")

    def item(start):
        if start not in meta:
            return ""
        text = meta.split(start, 1)[1].split(">", 1)[1].split("</Item>", 1)[0]
        return text.replace("&lt;", "<").replace("&gt;", ">").replace("&quot;", '"').replace("&amp;", "&")
    return dict(field=field, x=tie[3] + (np.arange(nx) + 0.5) * h, y=tie[4] - (ny - np.arange(ny) - 0.5) * h,
                nodata=nodata, keys=keys, name=item('name="DESCRIPTION"'), units=item('name="UNITS"'))
