"""Wind vectors as a KMZ for Google Earth, written with the standard library.

    write_kmz(path, east, north, cell, speed, direction, zone, south, units, max_speed=None, title="")
    info = read_kmz(path)           dict: splits, arrows [{name, speed, angle, style, coordinates}], files
    splits = speed_splits(top)      the six bounds of the five speed classes

One arrow per cell, in the five speed classes and colours of WindNinja's KmlVector (default scheme: blue, green,
yellow, orange, red, from slow to fast). The classes are of equal width from 0 to the top speed (WindNinja's
equal_interval). The top speed is the largest speed of the field, as in WindNinja, or max_speed when given, so
that several runs share one colour scale; a speed above it is in the top class.

An arrow is drawn in the projection and its corners are taken to longitude and latitude (WGS 84) by
steer_case.geo.utm_to_latlon, so it points along the wind on the globe. Its half-length is 0.2, 0.3, 0.4, 0.5
and 0.5 of the cell for the five classes and its head 0.4 of that, as in WindNinja; a calm cell (a speed and no
direction) is a square of one eighth of the cell. Each arrow holds its speed (in units) and its Angle: the
direction the wind comes from clockwise from true north, the grid direction plus the bearing of grid north at
the cell (the meridian convergence), found from the same inverse projection: the bearing of a step of one cell
to grid north, centred on the cell, atan2(N cos(lat) dlon, M dlat) with N and M the ellipsoid's two radii of
curvature. A speed on a bound is in the class below it, as in WindNinja, while the legend prints each upper
bound 0.01 lower; the legend has two decimals, so a top speed below 0.05 is refused.

The KMZ holds doc.kml and legend.png, a screen overlay of the five colours and their bounds drawn with a small
built-in font (WindNinja draws a bitmap; the date and time overlay of WindNinja is not written). The entries
carry a fixed date and system, so the same fields give the same bytes.
"""
import math
import re
import struct
import zipfile
import zlib

import numpy as np

from steer_case import geo as utm

from .index import LibraryError

CLASSES = (("blue", "ffff0000", (0, 0, 255), 0.4), ("green", "ff00ff00", (0, 255, 0), 0.6),
           ("yellow", "ff00ffff", (255, 255, 0), 0.8), ("orange", "ff007fff", (255, 127, 0), 1.0),
           ("red", "ff0000ff", (255, 0, 0), 1.0))               # name, KML aabbggrr, RGB, length factor
HALF_LENGTH = 0.5           # of the cell, times the class factor
HEAD = 0.4                  # of the half-length
CALM = 16.0                 # the calm square's half-side is the cell over this
MIN_TOP = 0.05              # the least top of the colour scale: five classes of 0.01 in the legend's two decimals
UNIT_TEXT = {"mps": "m/s", "mph": "mph", "kph": "km/h", "kts": "kts"}
KML_DATE = (1980, 1, 1, 0, 0, 0)
FONT = {                    # 5 x 7 dots, one row of bits per number
    "0": (14, 17, 19, 21, 25, 17, 14), "1": (4, 12, 4, 4, 4, 4, 14), "2": (14, 17, 1, 2, 4, 8, 31),
    "3": (30, 1, 1, 14, 1, 1, 30), "4": (2, 6, 10, 18, 31, 2, 2), "5": (31, 16, 30, 1, 1, 17, 14),
    "6": (6, 8, 16, 30, 17, 17, 14), "7": (31, 1, 2, 4, 8, 8, 8), "8": (14, 17, 17, 14, 17, 17, 14),
    "9": (14, 17, 17, 15, 1, 2, 12), ".": (0, 0, 0, 0, 0, 12, 12), "-": (0, 0, 0, 31, 0, 0, 0),
    " ": (0, 0, 0, 0, 0, 0, 0), "/": (1, 1, 2, 4, 8, 16, 16), "m": (0, 0, 26, 21, 21, 21, 21),
    "p": (0, 30, 17, 17, 30, 16, 16), "h": (16, 16, 22, 25, 17, 17, 17), "s": (0, 0, 15, 16, 14, 1, 30),
    "k": (16, 16, 18, 20, 24, 20, 18), ">": (16, 8, 4, 2, 4, 8, 16),
    "t": (8, 8, 28, 8, 8, 9, 6)}


def speed_splits(top):
    """The bounds of the five classes: six values from 0 to top in equal steps."""
    return [i * float(top) / len(CLASSES) for i in range(len(CLASSES) + 1)]


def speed_class(speed, splits):
    """The class (0 to 4) of a speed: the first whose upper bound is not below it; the top class above all."""
    for i in range(1, len(CLASSES)):
        if speed <= splits[i]:
            return i - 1
    return len(CLASSES) - 1


def arrow(east, north, cell, toward, factor):
    """The corners (tail, tip, left of the head, right of the head, tip) of an arrow centred at (east, north)
    pointing toward degrees clockwise from grid north; toward None gives the calm square (closed)."""
    if toward is None:
        s = cell / CALM
        return [(east - s, north + s), (east + s, north + s), (east + s, north - s), (east - s, north - s),
                (east - s, north + s)]
    t = math.radians(toward)
    along, across = (math.sin(t), math.cos(t)), (math.cos(t), -math.sin(t))
    half = cell * HALF_LENGTH * factor
    head = half * HEAD

    def at(a, c):
        return east + a * along[0] + c * across[0], north + a * along[1] + c * across[1]
    return [at(-half, 0.0), at(half, 0.0), at(half - head, -head), at(half - head, head), at(half, 0.0)]


def legend_labels(splits):
    """The five lines of the legend, the fastest class first: '8.00 - 10.00', then upper bounds 0.01 lower."""
    n = len(CLASSES)
    return ["%.2f - %.2f" % (splits[i], splits[i + 1] - (0.0 if i == n - 1 else 0.01)) for i in range(n - 1, -1, -1)]


def _png(pixels):
    """An 8-bit RGB PNG of pixels (rows, columns, 3)."""
    def chunk(kind, data):
        return struct.pack(">I", len(data)) + kind + data + struct.pack(">I", zlib.crc32(kind + data) & 0xffffffff)
    rows, cols, _ = pixels.shape
    raw = b"".join(b"\0" + pixels[r].astype(np.uint8).tobytes() for r in range(rows))
    return (b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">IIBBBBB", cols, rows, 8, 2, 0, 0, 0))
            + chunk(b"IDAT", zlib.compress(raw, 9)) + chunk(b"IEND", b""))


def legend_png(splits, units, above=False):
    """The legend image: the units, then a colour bar and its bounds for each class, the fastest first; above
    marks the top class as open ('> 8.00')."""
    scale, pad, line = 2, 8, 22
    labels = legend_labels(splits)
    if above:
        labels[0] = "> %.2f" % splits[-2]
    width = 2 * pad + 40 + scale * 6 * max(len(a) for a in labels)
    pixels = np.zeros((2 * pad + line * (len(CLASSES) + 1), width, 3), dtype=np.uint8)

    def text(what, row, col):
        for ch in what:
            for r, bits in enumerate(FONT[ch]):
                for c in range(5):
                    if bits >> (4 - c) & 1:
                        pixels[row + scale * r:row + scale * (r + 1), col + scale * c:col + scale * (c + 1)] = 255
            col += scale * 6
    text(UNIT_TEXT[units], pad, pad)
    for i, label in enumerate(labels):
        row = pad + line * (i + 1)
        pixels[row + 5:row + 9, pad:pad + 30] = CLASSES[len(CLASSES) - 1 - i][2]
        text(label, row, pad + 40)
    return _png(pixels)


def _esc(text):
    text = re.sub("[\x00-\x08\x0b\x0c\x0e-\x1f\ufffe\uffff]", "", text)       # not allowed in XML 1.0
    return text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def write_kmz(path, east, north, cell, speed, direction, zone, south, units, max_speed=None, title=""):
    """Arrows at (east, north) (m, UTM zone and hemisphere given; arrays of one length) of size cell, for speed
    (in units; NaN leaves the cell out) and direction (degrees from grid north the wind comes from; NaN is calm)
    as the KMZ path. max_speed: the top of the colour scale (default the largest speed). Returns [path]."""
    if units not in UNIT_TEXT:
        raise LibraryError("KMZ: speed units %r; one of %s" % (units, ", ".join(UNIT_TEXT)))
    east, north = np.asarray(east, dtype=float).ravel(), np.asarray(north, dtype=float).ravel()
    speed, direction = np.asarray(speed, dtype=float).ravel(), np.asarray(direction, dtype=float).ravel()
    if not (len(east) == len(north) == len(speed) == len(direction)):
        raise LibraryError("KMZ: %d, %d, %d and %d values for one set of cells"
                           % (len(east), len(north), len(speed), len(direction)))
    keep = np.isfinite(speed)
    east, north, speed, direction = east[keep], north[keep], speed[keep], direction[keep]
    if len(east) == 0:
        raise LibraryError("KMZ: no cell has a speed")
    top = float(speed.max()) if max_speed is None else float(max_speed)
    if not (math.isfinite(top) and top >= MIN_TOP):
        raise LibraryError("KMZ: the top of the colour scale is %g %s; it must be %g or more (a field at rest has "
                           "no scale of its own: give --kmz-max-speed)" % (top, UNIT_TEXT[units], MIN_TOP))
    splits = speed_splits(top)
    above = bool(speed.max() > top)
    lat0, lon0 = utm.utm_to_latlon(east, north, zone, south)
    lat1, lon1 = utm.utm_to_latlon(east, north + 0.5 * cell, zone, south)      # half a cell to grid north
    lat2, lon2 = utm.utm_to_latlon(east, north - 0.5 * cell, zone, south)      # and to grid south of each cell
    e2 = utm.WGS84_F * (2.0 - utm.WGS84_F)                     # east per radian of longitude over north per radian
    stretch = (1.0 - e2 * np.sin(np.radians(lat0)) ** 2) / (1.0 - e2)       # of latitude, less cos(lat): N / M
    bearing = np.degrees(np.arctan2(np.radians(lon1 - lon2) * np.cos(np.radians(lat0)) * stretch,
                                    np.radians(lat1 - lat2)))
    out = ['<?xml version="1.0" encoding="UTF-8"?>\n<kml xmlns="http://www.opengis.net/kml/2.2">\n<Document>\n'
           "<name>%s</name>\n" % _esc(title or "Wind"),
           "<description>Speed in %s; Angle: degrees clockwise from true north the wind comes from. Classes: %s"
           "</description>\n" % (UNIT_TEXT[units], " ".join("%.9g" % s for s in splits)),
           '<ScreenOverlay><name>Legend</name><Icon><href>legend.png</href></Icon>'
           '<overlayXY x="0" y="1" xunits="fraction" yunits="fraction"/>'
           '<screenXY x="0" y="1" xunits="fraction" yunits="fraction"/>'
           '<size x="0" y="0" xunits="fraction" yunits="fraction"/></ScreenOverlay>\n']
    for name, colour, _, _ in CLASSES:
        out.append('<Style id="%s"><LineStyle><color>%s</color><width>2</width></LineStyle></Style>\n'
                   % (name, colour))
    out.append("<Folder><name>Wind Speed</name>\n")
    for i in range(len(east)):
        k = speed_class(speed[i], splits)
        calm = not math.isfinite(direction[i])
        corners = arrow(east[i], north[i], cell, None if calm else direction[i] + 180.0, CLASSES[k][3])
        lat, lon = utm.utm_to_latlon([c[0] for c in corners], [c[1] for c in corners], zone, south)
        angle = "" if calm else "%.4f" % (round((direction[i] + bearing[i]) % 360.0, 4) % 360.0)
        out.append('<Placemark><name>Cell %d</name><ExtendedData><Data name="Speed"><value>%.6f</value></Data>'
                   '<Data name="Angle"><value>%s</value></Data></ExtendedData><styleUrl>#%s</styleUrl>'
                   "<LineString><tessellate>1</tessellate><coordinates>%s</coordinates></LineString></Placemark>\n"
                   % (i, speed[i], angle, CLASSES[k][0],
                      " ".join("%.8f,%.8f,0" % (lo, la) for lo, la in zip(lon, lat))))
    out.append("</Folder>\n</Document>\n</kml>\n")
    with zipfile.ZipFile(path, "w") as z:
        for name, data in (("doc.kml", "".join(out).encode("utf-8")), ("legend.png", legend_png(splits, units, above))):
            info = zipfile.ZipInfo(name, KML_DATE)
            info.compress_type = zipfile.ZIP_DEFLATED
            info.external_attr = 0o644 << 16
            info.create_system = 3                               # the same bytes on every platform
            z.writestr(info, data)
    return [path]


def read_kmz(path):
    """The KMZ at path read back with the standard library's XML reader: dict of splits (the class bounds of the
    description), arrows (one dict per placemark: name, speed, angle (None when calm), style, coordinates
    [(lon, lat)]), and files (the names in the archive)."""
    import xml.etree.ElementTree as ET
    ns = "{http://www.opengis.net/kml/2.2}"
    with zipfile.ZipFile(path) as z:
        files = z.namelist()
        root = ET.fromstring(z.read("doc.kml"))
    doc = root.find(ns + "Document")
    splits = [float(a) for a in doc.find(ns + "description").text.split("Classes:")[1].split()]
    arrows = []
    for mark in doc.iter(ns + "Placemark"):
        data = {d.get("name"): d.find(ns + "value").text for d in mark.iter(ns + "Data")}
        text = mark.find(ns + "LineString").find(ns + "coordinates").text
        arrows.append(dict(name=mark.find(ns + "name").text, speed=float(data["Speed"]),
                           angle=float(data["Angle"]) if data["Angle"] else None,
                           style=mark.find(ns + "styleUrl").text.lstrip("#"),
                           coordinates=[tuple(float(a) for a in c.split(",")[:2]) for c in text.split()]))
    return dict(splits=splits, arrows=arrows, files=files)
