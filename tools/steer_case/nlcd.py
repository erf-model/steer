"""Land cover of the contiguous United States as a roughness map: the National Land Cover Database (NLCD 2021).

    path = download(box, "land_cover.asc")        class codes of a box (degrees), as an ESRI ASCII grid
    classes("summer")                             {NLCD class: roughness length (m)}, for surface.roughness_map.classes

The map comes from the web coverage service of the Multi-Resolution Land Characteristics (MRLC) Consortium
(https://www.mrlc.gov; a work of the US government, in the public domain). The service returns the class codes in
longitude and latitude at the map's 30 m cells. No key or account is needed. The grid written is a land-cover raster
the case builder reads (``surface.roughness_map.format: land_cover``); ``<name>.sources.txt`` beside it names the source.

The roughness lengths are those of the US EPA: Table 6-6, "Seasonal Values of Surface Roughness (m) for the Annual
NLCD", of the User's Guide for the AERSURFACE Tool (EPA-454/B-26-007, 2026). The columns used are

    winter   1, late autumn after frost and harvest, or winter with no snow
    spring   3, transitional spring with partial green coverage or short annuals
    summer   4, midsummer with lush vegetation
    autumn   5, autumn with unharvested cropland

with the non-airport and non-arid rows. Winter with continuous snow (column 2) and the arid rows (shrub 0.15 m in
place of 0.3 m) are not offered.
"""
import math
import os
import struct
import urllib.error
import urllib.request

import http.client

import numpy as np

from . import dem
from .errors import CaseError

COVERAGE = "mrlc_display__NLCD_2021_Land_Cover_L48"
URL = ("https://www.mrlc.gov/geoserver/mrlc_display/wcs?service=WCS&version=2.0.1&request=GetCoverage"
       "&coverageId=" + COVERAGE + "&format=image/tiff"
       "&subsettingCrs=http://www.opengis.net/def/crs/EPSG/0/4326&subset=Long({west:.6f},{east:.6f})"
       "&subset=Lat({south:.6f},{north:.6f})")
REACH = (24.4, 49.4, -125.0, -66.9)     # south, north, west, east of the contiguous United States (degrees)
MAX_DEGREES = 1.5                       # of a box's longer side
UNCLASSED = (0, 127, 250, 255)          # no land cover: outside the country, or no data
TIMEOUT = 120
SEASONS = ("winter", "spring", "summer", "autumn")

# class: (winter, spring, summer, autumn), m
ROUGHNESS = {
    11: (0.001, 0.001, 0.001, 0.001),   # open water
    12: (0.002, 0.002, 0.002, 0.002),   # perennial ice and snow
    21: (0.02, 0.03, 0.04, 0.03),       # developed, open space
    22: (0.07, 0.09, 0.1, 0.09),        # developed, low intensity
    23: (0.3, 0.3, 0.3, 0.3),           # developed, medium intensity
    24: (0.7, 0.7, 0.7, 0.7),           # developed, high intensity
    31: (0.05, 0.05, 0.05, 0.05),       # barren land
    41: (0.6, 1.0, 1.3, 1.3),           # deciduous forest
    42: (1.3, 1.3, 1.3, 1.3),           # evergreen forest
    43: (0.9, 1.1, 1.3, 1.3),           # mixed forest
    52: (0.3, 0.3, 0.3, 0.3),           # shrub and scrub
    71: (0.01, 0.05, 0.1, 0.1),         # grassland
    81: (0.02, 0.03, 0.15, 0.15),       # pasture and hay
    82: (0.03, 0.04, 0.2, 0.2),         # cultivated crops
    90: (0.4, 0.5, 0.5, 0.5),           # woody wetlands
    95: (0.2, 0.2, 0.2, 0.2),           # emergent herbaceous wetlands
}
FOREST = (41, 42, 43, 90)

ATTRIBUTION = """\
Land cover: National Land Cover Database (NLCD) 2021, contiguous United States, class codes on 30 m cells.
Dewitz, J., 2023, National Land Cover Database (NLCD) 2021 Products: U.S. Geological Survey data release,
https://doi.org/10.5066/P9JZ7AO3. Served by the Multi-Resolution Land Characteristics Consortium, https://www.mrlc.gov.
Accessed {date}. We thank the USGS and the MRLC Consortium for making it public.
Box: latitude {south:.6f} .. {north:.6f}, longitude {west:.6f} .. {east:.6f}
"""


def classes(season):
    """{NLCD class: roughness length (m)} of a season."""
    if season not in SEASONS:
        raise CaseError("land cover: season = '%s': must be one of %s" % (season, ", ".join(SEASONS)))
    column = SEASONS.index(season)
    return {code: row[column] for code, row in ROUGHNESS.items()}


def covers(lat, lon):
    """Whether a point is in the box of the contiguous United States (the map is empty over its neighbours)."""
    return REACH[0] < lat < REACH[1] and REACH[2] < lon < REACH[3]


def check_box(box):
    south, north, west, east = box
    if not (all(math.isfinite(v) for v in box) and south < north and west < east):
        raise CaseError("land cover: the box %s is not south < north, west < east" % (tuple(box),))
    if not (covers(south, west) and covers(north, east)):
        raise CaseError("land cover: latitude %.3f .. %.3f, longitude %.3f .. %.3f reaches outside the contiguous "
                        "United States, which is all the NLCD map covers" % (south, north, west, east))
    if max(north - south, east - west) > MAX_DEGREES:
        raise CaseError("land cover: the box is %.2f by %.2f degrees; at most %g each way is fetched at once"
                        % (north - south, east - west, MAX_DEGREES))


def read_tiff(data):
    """(lon, lat, codes) of the service's GeoTIFF: one 8-bit band, uncompressed, in tiles or strips, either byte order,
    placed by a ModelTransformation or by a pixel scale and a tie point. Rows south to north, cell centres."""
    order = {b"II*\0": "<", b"MM\0*": ">"}.get(data[:4])
    if order is None:
        raise ValueError("not a TIFF")
    at = struct.unpack(order + "I", data[4:8])[0]
    kinds = {1: "B", 3: "H", 4: "I", 12: "d"}
    tags = {}
    for i in range(struct.unpack(order + "H", data[at:at + 2])[0]):
        entry = data[at + 2 + 12 * i:at + 14 + 12 * i]
        tag, kind, count = struct.unpack(order + "HHI", entry[:8])
        if kind not in kinds:
            continue
        size = struct.calcsize(kinds[kind]) * count
        start = struct.unpack(order + "I", entry[8:])[0]
        raw = entry[8:8 + size] if size <= 4 else data[start:start + size]
        tags[tag] = struct.unpack(order + "%d%s" % (count, kinds[kind]), raw)
    nx, ny = tags[256][0], tags[257][0]
    if (tags[258], tags.get(259, (1,)), tags.get(277, (1,))) != ((8,), (1,), (1,)):
        raise ValueError("not one uncompressed 8-bit band")
    if 322 in tags:
        wide, high, starts = tags[322][0], tags[323][0], tags[324]
    else:
        wide, high, starts = nx, min(tags.get(278, (ny,))[0], ny), tags[273]
    across = -(-nx // wide)
    if len(starts) != across * -(-ny // high):
        raise ValueError("%d blocks for %d x %d pixels" % (len(starts), nx, ny))
    codes = np.zeros((ny, nx), dtype=np.uint8)
    for n, start in enumerate(starts):
        row, col = high * (n // across), wide * (n % across)
        rows = high if 322 in tags else min(high, ny - row)
        block = np.frombuffer(data, dtype=np.uint8, count=wide * rows, offset=start).reshape(rows, wide)
        part = codes[row:row + high, col:col + wide]
        part[...] = block[:part.shape[0], :part.shape[1]]
    if 34264 in tags:
        m = tags[34264]
        if m[1] or m[4]:
            raise ValueError("a turned raster")
        dx, dy, x0, y0 = m[0], -m[5], m[3], m[7]
    else:
        (dx, dy), tie = tags[33550][:2], tags[33922]
        x0, y0 = tie[3] - tie[0] * dx, tie[4] + tie[1] * dy
    if not (dx > 0.0 and dy > 0.0):
        raise ValueError("cells of %g by %g degrees" % (dx, dy))
    return x0 + dx * (np.arange(nx) + 0.5), y0 - dy * (np.arange(ny)[::-1] + 0.5), codes[::-1]


def on_square_cells(lon, lat, codes):
    """The nearest class on cells of one size (an ESRI ASCII grid has one): the smaller side of the raster's."""
    dx, dy = (float(c[-1] - c[0]) / (len(c) - 1) for c in (lon, lat))
    cell = min(dx, dy)
    if max(dx, dy) - cell <= 1.0e-9 * cell:
        return lon, lat, codes
    x = np.arange(lon[0], lon[-1] + 1.0e-6 * cell, cell)
    y = np.arange(lat[0], lat[-1] + 1.0e-6 * cell, cell)
    i = np.clip(np.rint((x - lon[0]) / dx).astype(int), 0, len(lon) - 1)
    j = np.clip(np.rint((y - lat[0]) / dy).astype(int), 0, len(lat) - 1)
    return x, y, codes[j][:, i]


class LandCover:
    """What :func:`download` wrote: the grid, its attribution and the classes it holds, the most common first."""

    def __init__(self, path, sources, codes):
        self.path, self.sources = path, sources
        found, count = np.unique(codes, return_counts=True)
        by_count = sorted(zip(count.tolist(), found.tolist()), reverse=True)
        self.classes = [(int(c), n / codes.size) for n, c in by_count]

    def forest_share(self):
        return sum(share for code, share in self.classes if code in FOREST)


def _default_opener(url, timeout):
    return urllib.request.urlopen(url, timeout=timeout)


def download(box, out_path, opener=None, date="(not recorded)"):
    """Fetch the NLCD classes of ``box`` (south, north, west, east; degrees) and write ``out_path`` (.asc).

    A box that holds points with no land cover (beyond the border, or the open sea off the map) is refused: the
    builder would have no roughness for them. ``opener(url, timeout)`` is urllib's urlopen by default."""
    check_box(box)
    if os.path.splitext(out_path)[1].lower() != ".asc":
        raise CaseError("land cover: %s: the output is an ESRI ASCII grid and needs the extension .asc" % out_path)
    south, north, west, east = box
    url = URL.format(south=south, north=north, west=west, east=east)
    try:
        response = (opener or _default_opener)(url, TIMEOUT)
        try:
            data = response.read()
        finally:
            response.close()
    except (urllib.error.URLError, http.client.HTTPException, OSError) as err:
        raise CaseError("land cover: the MRLC map service did not answer (%s)" % (getattr(err, "reason", None) or err)) from None
    try:
        lon, lat, codes = read_tiff(data)
    except (ValueError, KeyError, IndexError, struct.error) as err:
        raise CaseError("land cover: the MRLC map service sent something that is not the map (%s: %s)"
                        % (type(err).__name__, err)) from None
    slack = 2.0 * max(lon[1] - lon[0], lat[1] - lat[0]) if min(len(lon), len(lat)) > 1 else 0.0
    if not (slack > 0.0 and lon[0] <= west + slack and lon[-1] >= east - slack and lat[0] <= south + slack
            and lat[-1] >= north - slack):
        raise CaseError("land cover: the map service sent another area than the one asked for")
    lon, lat, codes = on_square_cells(lon, lat, codes)
    missing = np.isin(codes, UNCLASSED)
    if np.any(missing):
        raise CaseError("land cover: %.1f %% of the area has no NLCD land cover (beyond the border or off the coast)"
                        % (100.0 * np.mean(missing)))
    unknown = sorted(set(np.unique(codes).tolist()) - set(ROUGHNESS))
    if unknown:
        raise CaseError("land cover: the map holds the classes %s, which have no roughness here"
                        % ", ".join(map(str, unknown)))
    sources = os.path.splitext(out_path)[0] + ".sources.txt"
    parts = [out_path + ".part", sources + ".part"]
    try:
        os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
        dem.write_esri_ascii(parts[0], lon, lat, codes.astype(float))
        with open(parts[1], "w", encoding="utf-8") as out:
            out.write(ATTRIBUTION.format(date=date, south=south, north=north, west=west, east=east))
        os.replace(parts[0], out_path)
        os.replace(parts[1], sources)
    except OSError as err:
        raise CaseError("land cover: cannot write %s: %s" % (out_path, err.strerror or err)) from None
    finally:
        for part in parts:
            if os.path.isfile(part):
                os.remove(part)
    return LandCover(out_path, sources, codes)
