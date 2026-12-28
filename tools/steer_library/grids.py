"""Library fields as WindNinja-format files: ESRI ASCII grids with a .prj, GeoTIFF, JSON grids, a shapefile and a KMZ of
vectors, and CSV at points.

    geo = georeference(lib)                       where the case frame sits on the map (from case_resolved.yaml)
    write_grid(path, x, y, field, geo)            one ESRI ASCII grid (and path.prj when geo has one)
    read_grid(path)                               (header dict, field (nx, ny) with NaN for no data, x, y)
    xs, ys, note = grid_of(x, y)                  the square cells of the grids for the columns x, y
    xs, ys, note = output_cells(x, y, resolution, clip)     those cells clipped, then at another cell size
    resample(x, y, field, xs, ys)                 a field on those cells
    plan = check_export(lib, formats, resolution, clip, vector_resolution, kmz_max_speed, prj)
    check_fields(lib, plan, fields, wind, units)  everything an export can refuse, before a file is written
    export_grids(lib, out_dir, prefix, fields, wind, extra, speed_names, units, prj, formats, resolution, clip,
                 vector_resolution, kmz_max_speed, output_north, coordinates, uv)
                                                  <prefix>_vel.asc, <prefix>_ang.asc and one grid per extra;
                                                  with uv <prefix>_u.asc and _v.asc;
                                                  the same as .tif and .json; <prefix>.shp and <prefix>.kmz
    read_prj(prj)                                 the text of a projection file, or None
    export_points(lib, path, points, values, height)                    a CSV at points
    read_points(path)                                                   [(name, x, y)] from 'x y [name]' lines

The grids follow WindNinja's output files (name_vel.asc and name_ang.asc): the speed, and the direction the wind
comes from in degrees clockwise from north. Directions are relative to the grid's north (the y axis of the
case frame, the projection's northing) unless output_north = "true" is asked for: the meridian convergence at each
cell or point is then added (geographic.py). The cells
are the library's columns: the corner is half a cell beyond the first column centre and the first row written is
the north row. An ESRI ASCII grid has one cell size: when the columns are not square (the case builder rounds
each cell count on its own), the fields are resampled onto square cells of the smaller side, from the domain's
south-west corner, as many as fit in each direction; each value is bilinear between the column centres, and the
nearest column's value within half a column of the domain's faces. The direction is then taken from the
resampled wind components, not interpolated as an angle; the speed is resampled on its own, so where the wind
turns between two columns it is above the magnitude of the resampled components (by 1 / cos of half the turn).
The CSV at points is not resampled.

Formats (formats= of export_grids, --formats of the command line): asc (the default), tif (geotiff.py: the same
grids as GeoTIFF), json (jsongrid.py: the same grids as JSON), shp (shapefile.py: one point per cell with speed and
direction), kmz (kmz.py: arrows for Google Earth; needs the UTM zone of a centre given in latitude and longitude) and pdf (pdfmap.py: a one-page map, the
same arrows over the shaded relief, about 45 along the longer side unless vector_resolution is given). A clip (percent of the extent
taken off each side, a whole number of cells, as WindNinja's output buffer clipping) and a resolution (the cell
size of the grids; vector_resolution for the shapefile and the KMZ, default the grids') apply to every format:
the square cells are clipped first, then cells of the resolution are laid from the clipped extent's south-west
corner, as many as fit (for columns that are not square, of the square cells' extent), and the fields are taken
on them by the same bilinear rule (a point value at each cell
centre, not a mean over the cell; WindNinja takes the nearest cell's value).

uv = True adds the wind's components as grids, <prefix>_u and <prefix>_v (u towards the east, v towards the north of the
north that the directions are from): the resampled components that the direction is taken from. Where the cells are the
columns, their length is the speed of _vel; where fields are resampled it can be below it, as said above.

coordinates = "geographic" writes the asc, tif and json grids in latitude and longitude instead (EPSG:4326), as
<prefix>_vel-4326.asc and so on, always with directions from true north (geographic.py).

The case frame sits on the map at the origin of case_resolved.yaml's domain section (the domain centre or its
south-west corner, in the projected frame of domain.center, or in UTM when the centre was given as
domain.center_lat_lon). A .prj (ESRI WKT of WGS 84 / UTM) is written only for a centre given in latitude and
longitude; for a centre in projected metres, give the projection's own .prj file (prj= of export_grids, --prj
of the command line), else none is written.
"""
import math
import os

import numpy as np
import yaml

from . import geographic, geotiff, jsongrid, kmz, pdfmap, shapefile
from .index import LibraryError

NODATA = -9999.0
SQUARE_TOL = 1.0e-6         # relative difference of the cell's two sides
UNIFORM_TOL = 1.0e-6        # relative spread of the column spacing
SPEED_UNITS = {"mps": 1.0, "mph": 3600.0 / 1609.344, "kph": 3.6, "kts": 3600.0 / 1852.0}
CALM_FRACTION = 1.0e-12     # no direction where the wind is at most this fraction of the speed field
FORMATS = ("asc", "tif", "json", "shp", "kmz", "pdf")
RASTERS = ("asc", "tif", "json")
TITLES = {"velfluct": "Velocity Fluctuation", "velfluct_max": "Column Maximum Velocity Fluctuation"}   # in a GeoTIFF
VECTOR_FORMATS = ("shp", "kmz")
NORTHS = ("grid", "true")
COORDINATES = ("projected", "geographic")
DIRECTION_COLUMNS = ("direction", "mean_direction")     # of the CSV at points
PICTURES = ("kmz", "pdf")       # with a colour scale, and with no use for --prj
MAX_CLIP = 50.0             # percent of the extent off each side: below this
MAX_CELLS = 100000000       # of a grid (800 MB as 64-bit floats; a classic TIFF holds 4 GB)
MAX_VECTORS = 500000        # points of the shapefile and arrows of the KMZ (250 000 arrows: 11 s, 105 MB of KML)


class Georeference:
    """origin: the case frame's (0, 0) in the projected frame; zone, south: the UTM zone, or None; source: text;
    center: domain.center_lat_lon, or None."""
    digits = 6              # of the corner in an ASCII grid

    def __init__(self, origin=(0.0, 0.0), zone=None, south=False, source="the case frame (no georeference)",
                 center=None):
        self.center = center
        self.origin = (float(origin[0]), float(origin[1]))
        self.zone = zone
        self.south = bool(south)
        self.source = source

    def prj(self):
        """ESRI WKT of WGS 84 / UTM zone, or None."""
        if self.zone is None:
            return None
        return ('PROJCS["WGS_1984_UTM_Zone_%d%s",GEOGCS["GCS_WGS_1984",DATUM["D_WGS_1984",'
                'SPHEROID["WGS_1984",6378137.0,298.257223563]],PRIMEM["Greenwich",0.0],'
                'UNIT["Degree",0.0174532925199433]],PROJECTION["Transverse_Mercator"],'
                'PARAMETER["False_Easting",500000.0],PARAMETER["False_Northing",%.1f],'
                'PARAMETER["Central_Meridian",%.1f],PARAMETER["Scale_Factor",0.9996],'
                'PARAMETER["Latitude_Of_Origin",0.0],UNIT["Meter",1.0]]'
                % (self.zone, "S" if self.south else "N", 1.0e7 if self.south else 0.0, 6.0 * self.zone - 183.0))


def output_cells(x, y, resolution=None, clip=0.0, option="--resolution", most=MAX_CELLS):
    """(xs, ys, note): the cell centres of the outputs for columns centred at x, y. The square cells of grid_of,
    less clip percent of the extent on each side (a whole number of cells, the nearest), then, with a
    resolution (m), cells of that size from the south-west corner of what is left, as many as fit. Refuses a
    clip outside [0, 50), a resolution that is not above 0, fewer than 2 cells either way and more than most
    cells in all."""
    clip = float(clip)
    if not (0.0 <= clip < MAX_CLIP):
        raise LibraryError("--clip: %g; percent of the extent taken off each side, 0 or more and below %g"
                           % (clip, MAX_CLIP))
    if resolution is not None and not (math.isfinite(resolution) and resolution > 0.0):
        raise LibraryError("%s: %g; a cell size in m, above 0" % (option, resolution))
    xs, ys, note = grid_of(x, y)
    notes = [note] if note else []
    h = float(xs[-1] - xs[0]) / (len(xs) - 1)
    if clip > 0.0:
        cut = [int(len(c) * clip / 100.0 + 0.5) for c in (xs, ys)]
        if len(xs) - 2 * cut[0] < 2 or len(ys) - 2 * cut[1] < 2:
            raise LibraryError("--clip: %g percent leaves %d x %d cells; a grid needs 2 or more each way"
                               % (clip, len(xs) - 2 * cut[0], len(ys) - 2 * cut[1]))
        xs, ys = xs[cut[0]:len(xs) - cut[0]], ys[cut[1]:len(ys) - cut[1]]
        if cut[0] or cut[1]:
            notes.append("clipped by %d and %d cells of %g m on each side (%g percent)" % (cut[0], cut[1], h, clip))
    if resolution is not None and abs(resolution - h) > SQUARE_TOL * h:
        counts = [int(math.floor(len(c) * h / resolution * (1.0 + 1.0e-9))) for c in (xs, ys)]
        if counts[0] * counts[1] > most:
            raise LibraryError("%s: %g m gives %d x %d cells; at most %d in all" % (option, resolution, counts[0],
                                                                                 counts[1], most))
        out = [float(c[0]) - 0.5 * h + (np.arange(n) + 0.5) * resolution for c, n in zip((xs, ys), counts)]
        if len(out[0]) < 2 or len(out[1]) < 2:
            raise LibraryError("%s: %g m gives %d x %d cells on an extent of %g m by %g m; a grid needs 2 or more "
                               "each way" % (option, resolution, len(out[0]), len(out[1]), len(xs) * h, len(ys) * h))
        xs, ys = out
        notes.append("%d x %d cells of %g m (bilinear from the columns)" % (len(xs), len(ys), resolution))
    if len(xs) * len(ys) > most:
        raise LibraryError("%s: %d x %d cells; at most %d in all (give a coarser cell size)"
                           % (option, len(xs), len(ys), most))
    return xs, ys, "; ".join(notes)


def check_export(lib, formats=("asc",), resolution=None, clip=0.0, vector_resolution=None, kmz_max_speed=None,
                 prj=None, output_north=None, coordinates="projected", uv=False):
    """Everything export_grids can refuse before it has the fields, as a dict for it: formats, geo, prj_text,
    cells (xs, ys, note) of the grids and vector_cells of the shapefile and the KMZ."""
    formats = tuple(formats)
    for f in formats:
        if f not in FORMATS:
            raise LibraryError("--formats: %r; one or more of %s" % (f, ", ".join(FORMATS)))
    if not formats or len(set(formats)) != len(formats):
        raise LibraryError("--formats: %s; one or more of %s, each once" % (" ".join(formats) or "none",
                                                                          ", ".join(FORMATS)))
    vectors = [f for f in formats if f in VECTOR_FORMATS]
    rasters = [f for f in formats if f in RASTERS]
    if uv and not rasters:
        raise LibraryError("--uv: only used with asc, tif or json among --formats")
    if vector_resolution is not None and not (vectors or "pdf" in formats):
        raise LibraryError("--vector-resolution: only used with --formats shp, kmz or pdf")
    if resolution is not None and formats == ("pdf",):
        raise LibraryError("--resolution: not used by --formats pdf; --vector-resolution is the size of its arrows' cells")
    if vector_resolution is not None and resolution is not None and not rasters:
        raise LibraryError("--resolution: not used with --vector-resolution and no asc, tif or json among --formats")
    if prj and set(formats) <= set(PICTURES):
        raise LibraryError("--prj: not used by --formats %s (a KMZ is in longitude and latitude, from "
                           "domain.center_lat_lon; a PDF is a picture)" % " ".join(formats))
    if kmz_max_speed is not None:
        if not set(formats) & set(PICTURES):
            raise LibraryError("--kmz-max-speed: only used with --formats kmz or pdf")
        if not (math.isfinite(kmz_max_speed) and kmz_max_speed >= kmz.MIN_TOP):
            raise LibraryError("--kmz-max-speed: %g; the top of the colour scale, %g or more"
                               % (kmz_max_speed, kmz.MIN_TOP))
    if output_north not in (None,) + NORTHS:
        raise LibraryError("--output-north: %r; one of %s" % (output_north, ", ".join(NORTHS)))
    if coordinates not in COORDINATES:
        raise LibraryError("--grid-coordinates: %r; one of %s" % (coordinates, ", ".join(COORDINATES)))
    if coordinates == "geographic":
        if not rasters:
            raise LibraryError("--grid-coordinates geographic: of the asc, tif and json grids; none is among --formats")
        if output_north == "grid":
            raise LibraryError("--output-north grid: not with --grid-coordinates geographic, whose north is true north")
        if prj:
            raise LibraryError("--prj: not with --grid-coordinates geographic (the grids are WGS 84 latitude and "
                               "longitude)")
    prj_text = read_prj(prj)                                         # read once: it may be one of the outputs
    geo = georeference(lib)
    if "kmz" in formats and geo.zone is None:
        raise LibraryError("--formats kmz: a KMZ is in longitude and latitude, known only for a case whose centre "
                           "is given as domain.center_lat_lon")
    if geo.zone is None and (output_north == "true" or coordinates == "geographic"):
        geographic.library_turn(geo, "--grid-coordinates geographic" if coordinates == "geographic"
                                else "--output-north true")
    plan = dict(formats=formats, geo=geo, prj_text=prj_text, kmz_max_speed=kmz_max_speed,
                true_north=output_north == "true" or coordinates == "geographic")
    if rasters:
        plan["cells"] = output_cells(lib.x, lib.y, resolution, clip)
        if coordinates == "geographic":
            plan["lon_lat"] = geographic.cells(geo, plan["cells"][0], plan["cells"][1], MAX_CELLS)
    if vectors:
        named = "--resolution" if vector_resolution is None else "--vector-resolution"
        if vector_resolution is None and resolution is None:
            named = "--formats %s: the library's columns; --vector-resolution" % " ".join(vectors)
        plan["vector_cells"] = output_cells(lib.x, lib.y, resolution if vector_resolution is None
                                            else vector_resolution, clip, named, MAX_VECTORS)
    if "pdf" in formats:
        xs, ys, _ = output_cells(lib.x, lib.y, None, clip)
        h = float(xs[1] - xs[0])
        plan["map_extent"] = tuple(float(a) for a in (xs[0] - 0.5 * h, xs[-1] + 0.5 * h, ys[0] - 0.5 * h, ys[-1] + 0.5 * h))
        width, height = len(xs) * h, len(ys) * h
        plan["map_cells"] = output_cells(lib.x, lib.y, vector_resolution if vector_resolution is not None
                                         else pdfmap.cell_for(width, height, h), clip, "--vector-resolution",
                                         pdfmap.MAX_ARROWS)
        fine = max(width, height) / pdfmap.MOST_PIXELS
        plan["map_base"] = (xs, ys) if fine <= h else output_cells(lib.x, lib.y, fine, clip)[:2]
    return plan


def wind_on(lib, fields, wind, units, cells):
    """(speed in units, direction) of the fields named by wind = (speed, u, v) on the cells (xs, ys, note)."""
    xs, ys = cells[0], cells[1]
    speed = resample(lib.x, lib.y, fields[wind[0]], xs, ys)
    return speed * SPEED_UNITS[units], direction_from(resample(lib.x, lib.y, fields[wind[1]], xs, ys),
                                                      resample(lib.x, lib.y, fields[wind[2]], xs, ys),
                                                      CALM_FRACTION * speed)


def check_fields(lib, plan, fields, wind, units):
    """What an export can refuse once it has the fields, before a file is written: the top of the KMZ's colour
    scale when it is the field's own largest speed. Returns the vectors' (speed, direction), or None."""
    if units not in SPEED_UNITS:
        raise LibraryError("--speed-units: %r; one of %s" % (units, ", ".join(SPEED_UNITS)))
    vectors = wind_on(lib, fields, wind, units, plan["vector_cells"]) if "vector_cells" in plan else None
    if plan["kmz_max_speed"] is None:
        for name, cells in (("kmz", "vector_cells"), ("pdf", "map_cells")):
            if name not in plan["formats"]:
                continue
            speed = vectors[0] if name == "kmz" else wind_on(lib, fields, wind, units, plan[cells])[0]
            top = float(np.nanmax(speed)) if np.isfinite(speed).any() else float("nan")
            if not (math.isfinite(top) and top >= kmz.MIN_TOP):
                raise LibraryError("--formats %s: the largest speed of the field is %g %s; a colour scale needs %g or "
                                   "more: give --kmz-max-speed" % (name, top, kmz.UNIT_TEXT[units], kmz.MIN_TOP))
    return vectors


def georeference(lib):
    """The Georeference of a library from its case folder's case_resolved.yaml (the folder above wind_library/);
    the plain case frame when the file is not there."""
    return case_georeference(os.path.dirname(os.path.abspath(lib.folder)))


def case_georeference(case_dir):
    """The Georeference of a case folder, as georeference()."""
    from steer_case.plan import _resolve_domain          # steer_case sits beside steer_library in tools/
    path = os.path.join(case_dir, "case_resolved.yaml")
    if not os.path.isfile(path):
        return Georeference(source="the case frame (%s not found)" % path)
    try:
        with open(path, encoding="utf-8") as fh:
            case = yaml.safe_load(fh)
        problems = []
        frame = _resolve_domain(case, set(), problems)
    except (OSError, yaml.YAMLError, KeyError, TypeError, ValueError) as err:
        raise LibraryError("%s: cannot read the domain section (%s: %s)" % (path, type(err).__name__, err))
    if problems or frame is None:
        raise LibraryError("%s: domain section refused: %s" % (path, "; ".join(problems) or "no extent"))
    if frame.zone is not None:
        src = "UTM zone %d%s from domain.center_lat_lon" % (frame.zone, "S" if frame.south_hemisphere else "N")
    elif (case.get("domain") or {}).get("center") is not None:
        src = "the projected frame of domain.center (projection not known: give --prj)"
    else:
        src = "the case frame (%s gives no domain centre)" % path
    return Georeference(frame.origin, frame.zone, bool(frame.south_hemisphere), src, frame.lat_lon)


def cell_size(x, y):
    """The cell size of the columns x (nx), y (ny); refuses uneven or non-square cells."""
    if len(x) < 2 or len(y) < 2:
        raise LibraryError("grid: %d x %d columns; an ASCII grid needs 2 or more each way" % (len(x), len(y)))
    dx, dy = np.diff(x), np.diff(y)
    for name, d in (("x", dx), ("y", dy)):
        if not (d.min() > 0.0 and (d.max() - d.min()) <= UNIFORM_TOL * d.mean()):
            raise LibraryError("grid: the column spacing in %s is not uniform (%g to %g m)" % (name, d.min(), d.max()))
    if abs(dx.mean() - dy.mean()) > SQUARE_TOL * dx.mean():
        raise LibraryError("grid: cells of %g m by %g m; an ESRI ASCII grid needs square cells" % (dx.mean(), dy.mean()))
    return float(dx.mean())


def write_grid(path, x, y, field, geo, prj_text=None):
    """field (nx, ny) at the cell centres x, y (case frame; square cells) as an ESRI ASCII grid; NaN as
    NODATA_value. Writes path with .prj for .asc beside it, holding prj_text when given, else geo's WKT when it
    has one."""
    field = np.asarray(field, dtype=float)
    if field.shape != (len(x), len(y)):
        raise LibraryError("grid: a field of shape %s on %d x %d columns" % (field.shape, len(x), len(y)))
    h = cell_size(x, y)
    xll = geo.origin[0] + float(x[0]) - 0.5 * h
    yll = geo.origin[1] + float(y[0]) - 0.5 * h
    with open(path, "w", encoding="ascii") as fh:
        fh.write("ncols %d\nnrows %d\nxllcorner %.*f\nyllcorner %.*f\ncellsize %.9g\nNODATA_value %g\n"
                 % (len(x), len(y), geo.digits, xll, geo.digits, yll, h, NODATA))
        rows = np.where(np.isfinite(field), field, NODATA).T[::-1]          # north row first, west to east
        for row in rows:
            fh.write(" ".join("%.9g" % a for a in row))
            fh.write("\n")
    text = prj_text if prj_text is not None else geo.prj()
    prj_path = os.path.splitext(path)[0] + ".prj"
    if not text:
        if os.path.isfile(prj_path):                             # an earlier export's: it is not this grid's
            os.remove(prj_path)
        return [path]
    with open(prj_path, "w", encoding="utf-8") as fh:
        fh.write(text if text.endswith("\n") else text + "\n")
    return [path, prj_path]


def read_grid(path):
    """(header, field, x, y): the header keys lower case, field (ncols, nrows) west-east by south-north with NaN
    for no data, x and y the cell centres in the grid's own coordinates."""
    with open(path, encoding="ascii") as fh:
        header = {}
        for _ in range(6):
            key, value = fh.readline().split()
            header[key.lower()] = float(value)
        data = np.loadtxt(fh, ndmin=2)
    nx, ny = int(header["ncols"]), int(header["nrows"])
    if data.shape != (ny, nx):
        raise LibraryError("%s: %d x %d values, the header says %d rows of %d" % (path, *data.shape, ny, nx))
    field = data[::-1].T.copy()
    field[field == header["nodata_value"]] = np.nan
    h = header["cellsize"]
    x = header["xllcorner"] + (np.arange(nx) + 0.5) * h
    y = header["yllcorner"] + (np.arange(ny) + 0.5) * h
    return header, field, x, y


def direction_from(u, v, calm=0.0):
    """Degrees from north the wind (u east, v north) comes from; NaN where it is calm (|(u, v)| <= calm)."""
    frm = np.mod(270.0 - np.degrees(np.arctan2(v, u)), 360.0)
    return np.where(np.hypot(u, v) > calm, frm, np.nan)


def grid_of(x, y):
    """(xs, ys, note): the centres of the square cells of the grids for columns centred at x, y; note is empty
    when they are the columns, else says how they were resampled. Refuses uneven columns."""
    if len(x) < 2 or len(y) < 2:
        raise LibraryError("grid: %d x %d columns; an ASCII grid needs 2 or more each way" % (len(x), len(y)))
    d = {}
    for name, c in (("x", x), ("y", y)):
        diff = np.diff(c)
        if not (diff.min() > 0.0 and (diff.max() - diff.min()) <= UNIFORM_TOL * diff.mean()):
            raise LibraryError("grid: the column spacing in %s is not uniform (%g to %g m)"
                               % (name, diff.min(), diff.max()))
        d[name] = float(diff.mean())
    if abs(d["x"] - d["y"]) <= SQUARE_TOL * d["x"]:
        return np.asarray(x, dtype=float), np.asarray(y, dtype=float), ""
    h = min(d["x"], d["y"])
    out = []
    for c, dc in ((x, d["x"]), (y, d["y"])):
        n = int(math.floor(len(c) * dc / h * (1.0 + 1.0e-9)))
        out.append(float(c[0]) - 0.5 * dc + (np.arange(n) + 0.5) * h)
    note = ("columns of %g m by %g m resampled onto %d x %d square cells of %g m (bilinear)"
            % (d["x"], d["y"], len(out[0]), len(out[1]), h))
    return out[0], out[1], note


def resample(x, y, field, xs, ys):
    """field (nx, ny) at the column centres x, y on the cells xs, ys: bilinear (one direction then the other),
    the edge value beyond the outermost centres."""
    field = np.asarray(field, dtype=float)
    if len(xs) == len(x) and len(ys) == len(y) and np.array_equal(xs, x) and np.array_equal(ys, y):
        return field
    along_x = np.array([np.interp(xs, x, field[:, j]) for j in range(len(y))]).T        # (len(xs), ny)
    return np.array([np.interp(ys, y, along_x[i]) for i in range(len(xs))])               # (len(xs), len(ys))


def read_prj(prj):
    """The text of the projection file prj, or None when no file is given."""
    if not prj:
        return None
    try:
        with open(prj, encoding="utf-8-sig") as fh:              # a byte-order mark is not part of the text
            text = fh.read()
    except (OSError, UnicodeDecodeError) as err:
        raise LibraryError("--prj: cannot read %s (%s)" % (prj, err))
    if not text.strip():
        raise LibraryError("--prj: %s is empty" % prj)
    return text


def export_grids(lib, out_dir, prefix, fields, wind, extra=(), speed_names=(), units="mps", prj=None,
                 formats=("asc",), resolution=None, clip=0.0, vector_resolution=None, kmz_max_speed=None,
                 output_north=None, coordinates="projected", uv=False):
    """WindNinja-format grids in out_dir (made when missing): <prefix>_vel.asc (the speed field wind[0], in
    units) and <prefix>_ang.asc (the direction the wind of the components wind[1], wind[2] comes from), and
    <prefix>_<name>.asc for each name of extra (in units when the name is in speed_names). prj: a projection file
    copied beside each grid, else the georeference's own when it has one. formats: asc; tif, the same grids as
    GeoTIFF; json, the same grids as JSON; shp, <prefix>.shp (.shx, .dbf, .prj) of the wind; kmz, <prefix>.kmz of
    the wind (kmz_max_speed: the top of its colour scale, in units; default the field's largest speed). resolution, clip, vector_resolution:
    see output_cells and the module's text. output_north: "true" for directions from true north in the asc and
    tif grids and the shapefile's dir (default grid north). coordinates: "geographic" for asc, tif and json grids in
    latitude and longitude, named -4326, with every direction from true north. uv: also
    <prefix>_u and <prefix>_v, the components wind[1], wind[2] in units. Returns (files, georeference, note)."""
    plan = check_export(lib, formats, resolution, clip, vector_resolution, kmz_max_speed, prj, output_north,
                        coordinates, uv)
    vector_wind = check_fields(lib, plan, fields, wind, units)
    geo, prj_text = plan["geo"], plan["prj_text"]
    if os.path.exists(out_dir) and not os.path.isdir(out_dir):
        raise LibraryError("--grids: %s is a file, not a folder" % out_dir)
    os.makedirs(out_dir, exist_ok=True)
    factor = SPEED_UNITS[units]
    files, note = [], ""
    grid_formats = [f for f in plan["formats"] if f in RASTERS]
    if grid_formats:
        xs, ys, note = plan["cells"]
        place, suffix = geo, ""
        if "lon_lat" in plan:
            lons, lats, more = plan["lon_lat"]
            sample = geographic.Sampler(lib, geo, xs, ys, lons, lats)
            xs, ys, place, suffix = lons, lats, geographic.Geographic(), geographic.SUFFIX
            note = "; ".join(a for a in (note, more) if a)
            speed = sample(fields[wind[0]])
            direction = geographic.turned(direction_from(sample(fields[wind[1]]), sample(fields[wind[2]]),
                                                         CALM_FRACTION * speed), sample.turn)
            speed, turn = speed * factor, sample.turn
        else:
            def sample(field):
                return resample(lib.x, lib.y, field, xs, ys)
            speed, direction = wind_on(lib, fields, wind, units, plan["cells"])
            turn = None
            if plan["true_north"]:
                gx, gy = np.meshgrid(xs, ys, indexing="ij")
                turn = geographic.turn_at(geo, gx, gy)
                direction = geographic.turned(direction, turn)
        layers = [("vel", speed, "Wind Speed", units), ("ang", direction, "Wind Direction", "degrees")]
        if uv:
            u, v = sample(fields[wind[1]]), sample(fields[wind[2]])
            if turn is not None:
                u, v = geographic.turned_wind(u, v, turn)
            layers += [("u", u * factor, "Wind U Component", units), ("v", v * factor, "Wind V Component", units)]
        for name in extra:
            speedy = name in speed_names
            layers.append((name, sample(fields[name]) * (factor if speedy else 1.0), TITLES.get(name, name),
                           units if speedy else ""))
        epsg = None if geo.zone is None else (32700 if geo.south else 32600) + geo.zone
        if "lon_lat" in plan:
            epsg = geographic.EPSG
        for fmt in grid_formats:
            for end, value, name, unit in layers:
                path = os.path.join(out_dir, "%s_%s%s.%s" % (prefix, end, suffix, fmt))
                if fmt == "asc":
                    files += write_grid(path, xs, ys, value, place, prj_text)
                elif fmt == "json":
                    h = cell_size(xs, ys)
                    files += jsongrid.write_json_grid(path, value, (place.origin[0] + float(xs[0]) - 0.5 * h,
                                                                    place.origin[1] + float(ys[0]) - 0.5 * h),
                                                      h, place.digits, NODATA, prj_text or place.prj())
                else:
                    files += geotiff.write_geotiff(path, xs, ys, value, place.origin, NODATA, epsg, prj_text, name, unit)
    if "vector_cells" in plan:
        vx, vy, vnote = plan["vector_cells"]
        speed, direction = vector_wind
        east = geo.origin[0] + np.repeat(vx[None, :], len(vy), axis=0)          # the south row first, west to east
        north = geo.origin[1] + np.repeat(vy[:, None], len(vx), axis=1)
        if "shp" in plan["formats"]:
            given = None
            if plan["true_north"]:
                given = geographic.turned(direction.T, geographic.turn_at(geo, east - geo.origin[0],
                                                                          north - geo.origin[1]))
            files += shapefile.write_points(os.path.join(out_dir, prefix + ".shp"), east, north, speed.T,
                                            direction.T, prj_text if prj_text is not None else geo.prj(), given)
        if "kmz" in plan["formats"]:
            files += kmz.write_kmz(os.path.join(out_dir, prefix + ".kmz"), east, north, float(vx[1] - vx[0]),
                                   speed.T, direction.T, geo.zone, geo.south, units, plan["kmz_max_speed"], prefix)
        if vnote != note:
            note = "; ".join(a for a in (note, "vectors: " + (vnote or "the columns")) if a)
    if "pdf" in plan["formats"]:
        ax, ay, anote = plan["map_cells"]
        speed, direction = wind_on(lib, fields, wind, units, plan["map_cells"])
        gx, gy = np.meshgrid(ax, ay, indexing="ij")
        shade = resample(lib.x, lib.y, pdfmap.hillshade(lib.x, lib.y, lib.ground), *plan["map_base"])
        west, east, south, north = plan["map_extent"]
        files += pdfmap.write_pdf(os.path.join(out_dir, prefix + ".pdf"), shade,
                                  (geo.origin[0] + west, geo.origin[0] + east, geo.origin[1] + south, geo.origin[1] + north),
                                  geo.origin[0] + gx, geo.origin[1] + gy, float(ax[1] - ax[0]), speed, direction, units,
                                  plan["kmz_max_speed"], prefix, geo.source.split(" (")[0])      # no folder names
        note = "; ".join(a for a in (note, "map: " + (anote or "the columns")) if a)
    return files, geo, note


def export_points(lib, path, points, values, height, output_north=None, lat_lon=False):
    """A CSV of values (dict of arrays, one value per point) at points [(name, x, y)]: name, x, y (case frame),
    easting, northing (the case frame's origin added), with lat_lon latitude and longitude, height, then one column
    per value. output_north "true": the direction columns from true north at each point."""
    geo = georeference(lib)
    names = list(values)
    x, y = (np.array([p[k] for p in points]) for k in (1, 2))
    if output_north == "true":
        geographic.library_turn(geo, "--output-north true")                 # refuses a case with no zone
        values = {n: geographic.turned(values[n], geographic.turn_at(geo, x, y)) if n in DIRECTION_COLUMNS
                  else values[n] for n in names}
    place, degrees = [], [[] for _ in points]
    if lat_lon:
        place = ["latitude", "longitude"]
        degrees = [[float(a), float(b)] for a, b in zip(*geographic.lat_lon_of(geo, x, y))]
    columns = ["name", "x", "y", "easting", "northing"] + place + ["height"] + names
    rows = [[p[0], p[1], p[2], p[1] + geo.origin[0], p[2] + geo.origin[1]] + degrees[i] + [height]
            + [float(values[n][i]) for n in names] for i, p in enumerate(points)]
    return write_csv(path, columns, rows)


def write_csv(path, columns, rows):
    """A CSV file: a header line of the column names, then one line per row (numbers with 12 significant digits,
    so a UTM northing keeps 0.1 mm; NaN empty)."""
    def text(a):
        if isinstance(a, str):
            return a
        return "" if not math.isfinite(a) else "%.12g" % a
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(",".join(columns) + "\n")
        for row in rows:
            fh.write(",".join(text(a) for a in row) + "\n")
    return [path]


def read_points(path, what="x y [name]' (m, case frame)"):
    """[(name, x, y)] from a text file of 'x y [name]' per line (spaces or commas; # starts a comment); a point
    with no name is named by its line number. what: the end of a refusal, how a line reads."""
    points = []
    try:
        with open(path, encoding="utf-8") as fh:
            lines = fh.readlines()
    except OSError as err:
        raise LibraryError("--points: cannot read %s (%s)" % (path, err))
    for n, line in enumerate(lines, 1):
        words = line.split("#", 1)[0].replace(",", " ").split()
        if not words:
            continue
        try:
            x, y = float(words[0]), float(words[1])
        except (ValueError, IndexError):
            raise LibraryError("%s:%d: %r; a point is '%s" % (path, n, line.rstrip("\n"), what))
        if not (math.isfinite(x) and math.isfinite(y)):
            raise LibraryError("%s:%d: (%r, %r) is not a finite point" % (path, n, x, y))
        points.append((" ".join(words[2:]) or "point%d" % n, x, y))
    if not points:
        raise LibraryError("--points: %s has no points" % path)
    return points
