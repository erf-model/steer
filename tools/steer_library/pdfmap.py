"""A one-page PDF map of the wind over the terrain, written with the standard library and numpy.

    write_pdf(path, xs, ys, ground, edges, cells, speed, direction, units, top, title, place)
    shade = hillshade(x, y, ground)     0 (dark) to 1, lit from the north-west

The page is US Letter, upright or on its side as the domain is. The basemap is the shaded relief of the library's own
ground: the cosine of the angle between the ground's normal and a light 45 degrees up in the north-west (azimuth 315 degrees
from grid north), drawn light so that the arrows stand out. The arrows are the KMZ's (kmz.arrow): one per cell, in five
speed classes of equal width from 0 to the top speed, a small square for a calm. Beside the map are the legend, a scale
bar, an arrow to grid north and the coordinates of two corners. The text is Helvetica, which every reader has. The file
is a picture with a scale; the GeoTIFF and the KMZ are the ones that know where they are on the Earth.
"""
import math
import zlib

import numpy as np

from . import kmz
from .index import LibraryError

PAGE = (612.0, 792.0)       # points, 1/72 inch
MARGIN = 36.0
HEADER = 44.0               # above the map
FOOTER = 96.0               # below it: legend, scale bar, corners
MOST_PIXELS = 1000          # of the basemap, along its longer side
ARROWS = 45                 # along the longer side when no cell size is given
MAX_ARROWS = 40000
LIGHT = (315.0, 45.0)       # azimuth and altitude, degrees
PALEST = 0.55               # the grey of a slope with no light: 0 black, 1 white


def cell_for(width, height, native):
    """The cell size (m) of the arrows on an extent of width by height, columns of native: about ARROWS along the
    longer side and at least two along the shorter, never finer than the columns."""
    return max(native, min(max(width, height) / ARROWS, 0.5 * min(width, height)))


def hillshade(x, y, ground):
    """The light on the ground (nx, ny) at the column centres x, y: max(0, n . l), n the ground's unit normal and l the
    unit vector to the light."""
    p, q = np.gradient(np.asarray(ground, dtype=float), x, y)
    azimuth, altitude = (math.radians(a) for a in LIGHT)
    light = math.cos(altitude) * math.sin(azimuth), math.cos(altitude) * math.cos(azimuth), math.sin(altitude)
    return np.maximum(0.0, (light[2] - light[0] * p - light[1] * q) / np.sqrt(1.0 + p * p + q * q))


def scale_length(width):
    """The scale bar's length: the largest of 1, 2 and 5 times a power of ten that is at most a quarter of width."""
    unit = 10.0 ** math.floor(math.log10(0.25 * width))
    return max(m * unit for m in (1.0, 2.0, 5.0) if m * unit <= 0.25 * width * (1.0 + 1.0e-12))


def _text(x, y, size, what):
    data = what.encode("cp1252", "replace").replace(b"\\", b"\\\\").replace(b"(", b"\\(").replace(b")", b"\\)")
    return b"BT /F1 %g Tf %.2f %.2f Td (" % (size, x, y) + data + b") Tj ET\n"


def _width(what):
    """The width of a text in Helvetica over its size, a little above the true one."""
    return sum(1.0 if c in "mwMW@%" or ord(c) > 126 else 0.78 if c.isupper() else 0.6 for c in what)


def _fit(what, size, room, least):
    """(size, text) that stays within room (points): smaller down to least, then cut short."""
    size = max(least, min(size, room / max(_width(what), 1.0)))
    if size * _width(what) > room * (1.0 + 1.0e-9):
        while size * _width(what + "...") > room:
            what = what[:-1]
        what += "..."
    return size, what


def _image(shade):
    """The basemap's bytes: 8-bit greys, the north row first, from the (nx, ny) light."""
    grey = np.clip(255.0 * (PALEST + (1.0 - PALEST) * shade), 0.0, 255.0).round().astype(np.uint8)
    return grey.T[::-1].tobytes()


def write_pdf(path, shade, extent, east, north, cell, speed, direction, units, top, title, place):
    """shade: the basemap (nx, ny) over the extent (west, east, south, north; m); arrows at (east, north) of size cell for
    speed (in units, NaN: none) and direction (degrees from grid north the wind comes from, NaN: calm); top: the top of
    the colour scale, or None for the largest speed; place: a line on where the map is. Returns [path]."""
    speed, direction = np.asarray(speed, dtype=float).ravel(), np.asarray(direction, dtype=float).ravel()
    east, north = np.asarray(east, dtype=float).ravel(), np.asarray(north, dtype=float).ravel()
    if not np.isfinite(speed).any():
        raise LibraryError("--formats pdf: no cell has a speed")
    largest = float(np.nanmax(speed))
    top = largest if top is None else float(top)
    if not (math.isfinite(top) and top >= kmz.MIN_TOP):
        raise LibraryError("--formats pdf: the top of the colour scale is %g %s; it must be %g or more"
                           % (top, kmz.UNIT_TEXT[units], kmz.MIN_TOP))
    splits = kmz.speed_splits(top)
    west, right, south, upper = extent
    width, height = right - west, upper - south
    page = PAGE if height >= width else PAGE[::-1]
    room = page[0] - 2.0 * MARGIN, page[1] - 2.0 * MARGIN - HEADER - FOOTER
    k = min(room[0] / width, room[1] / height)                       # points per metre
    x0 = MARGIN + 0.5 * (room[0] - k * width)
    y0 = page[1] - MARGIN - HEADER - k * height
    out = [b"q %.4f 0 0 %.4f %.4f %.4f cm /Im1 Do Q\n" % (k * width, k * height, x0, y0),
           b"0.3 w 0 G %.4f %.4f %.4f %.4f re S\n" % (x0, y0, k * width, k * height),
           b"q %.4f %.4f %.4f %.4f re W n 1 J 1 j\n" % (x0, y0, k * width, k * height)]
    lines = [[] for _ in kmz.CLASSES]
    for e, n, s, d in zip(east, north, speed, direction):
        if not math.isfinite(s):
            continue
        c = kmz.speed_class(s, splits)
        corners = kmz.arrow(e, n, cell, d + 180.0 if math.isfinite(d) else None, kmz.CLASSES[c][3])
        lines[c].append(b" ".join(b"%.2f %.2f %s" % (x0 + k * (a - west), y0 + k * (b - south), b"l" if i else b"m")
                                  for i, (a, b) in enumerate(corners)))
    pen = min(1.0, 0.09 * k * cell)
    for (_, _, rgb, _), paths in zip(kmz.CLASSES, lines):
        if paths:                                                    # a dark edge, then the colour
            body = b"\n".join(paths) + b"\nS\n"
            out += [b"0.15 G %.3f w\n" % (1.6 * pen), body, b"%.3f %.3f %.3f RG %.3f w\n" % (tuple(c / 255.0 for c in rgb) + (pen,)),
                    body]
    out.append(b"Q\n0 g 0 G\n")
    y = page[1] - MARGIN
    size, title = _fit(title, 14.0, room[0], 7.0)
    out += [_text(MARGIN, y - 14.0, size, title),
            _text(MARGIN, y - 30.0, 9, "Wind over shaded relief; an arrow points the way the wind blows")]
    y = y0 - 16.0
    out.append(_text(MARGIN, y, 9, "Speed, %s" % kmz.UNIT_TEXT[units]))
    labels = kmz.legend_labels(splits)
    if largest > top:
        labels[0] = "> %.2f" % splits[-2]
    for i, label in enumerate(labels):
        rgb = tuple(c / 255.0 for c in kmz.CLASSES[len(labels) - 1 - i][2])
        at = y - 13.0 * (i + 1)
        out += [b"0.15 G 3.8 w %.2f %.2f m %.2f %.2f l S\n" % (MARGIN, at + 3.0, MARGIN + 22.0, at + 3.0),
                b"%.3f %.3f %.3f RG 2 w %.2f %.2f m %.2f %.2f l S 0 G\n" % (rgb + (MARGIN, at + 3.0, MARGIN + 22.0, at + 3.0)),
                _text(MARGIN + 28.0, at, 9, label)]
    bar, left, up = scale_length(width), MARGIN + 150.0, page[0] - MARGIN - 10.0
    out += [b"1.5 w %.2f %.2f m %.2f %.2f l S\n" % (left, y, left + k * bar, y),
            _text(left, y - 12.0, 9, "%g km" % (bar / 1000.0) if bar >= 1000.0 else "%g m" % bar),
            _text(left, y - 32.0, 9, "South-west corner %.0f, %.0f m; north-east %.0f, %.0f m" % (west, south, right, upper)),
            _text(left, y - 45.0, *_fit(place, 9.0, up - 30.0 - left, 7.0))]
    out += [b"1.2 w %.2f %.2f m %.2f %.2f l %.2f %.2f m %.2f %.2f l %.2f %.2f l S\n"
            % (up, y - 24.0, up, y + 4.0, up - 4.0, y - 4.0, up, y + 4.0, up + 4.0, y - 4.0),
            _text(up - 22.0, y - 36.0, 9, "grid north")]
    picture, content = zlib.compress(_image(shade), 9), zlib.compress(b"".join(out), 9)
    objects = [b"<< /Type /Catalog /Pages 2 0 R >>",
               b"<< /Type /Pages /Kids [3 0 R] /Count 1 >>",
               b"<< /Type /Page /Parent 2 0 R /MediaBox [0 0 %g %g] /Contents 6 0 R /Resources << /Font << /F1 4 0 R >> "
               b"/XObject << /Im1 5 0 R >> >> >>" % page,
               b"<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica /Encoding /WinAnsiEncoding >>",
               b"<< /Type /XObject /Subtype /Image /Width %d /Height %d /ColorSpace /DeviceGray /BitsPerComponent 8 "
               b"/Interpolate true /Filter /FlateDecode /Length %d >>\nstream\n" % (shade.shape + (len(picture),))
               + picture + b"\nendstream",
               b"<< /Filter /FlateDecode /Length %d >>\nstream\n" % len(content) + content + b"\nendstream"]
    data, starts = b"%PDF-1.4\n%\xe2\xe3\xcf\xd3\n", []
    for number, body in enumerate(objects, 1):
        starts.append(len(data))
        data += b"%d 0 obj\n" % number + body + b"\nendobj\n"
    table = len(data)
    data += b"xref\n0 %d\n0000000000 65535 f \n" % (len(objects) + 1) + b"".join(b"%010d 00000 n \n" % s for s in starts)
    data += b"trailer\n<< /Size %d /Root 1 0 R >>\nstartxref\n%d\n%%%%EOF\n" % (len(objects) + 1, table)
    with open(path, "wb") as fh:
        fh.write(data)
    return [path]
