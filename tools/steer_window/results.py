"""The wind of a finished run for the Results page (no Qt): fields at a height above the ground, the values at a point and
the exports. The maps cover the area asked for; the rim the case adds around it, where the ground is blended to flat, is
left out of the map, the readings and the exports."""
import math
import os

import numpy as np

from steer_library import geographic, grids, plotfile, sample
from steer_library.index import LibraryError

from . import axes, settings

HEIGHTS = (10.0, 40.0, 80.0, 120.0)
CALM = 0.5                  # m/s: below it a turbulence intensity says nothing
MOST_TURBULENT = 98.0       # % of the area within the turbulence scale
EXPORTS = {"grid": ("asc", "tif"), "earth": ("kmz",)}


class ResultError(Exception):
    """The result cannot be read, or a point is outside it."""


class _Columns:
    """What steer_library's exports read of a library: the columns and where the case is (the folder above ``folder``)."""

    def __init__(self, folder, x, y, ground):
        self.folder, self.x, self.y, self.ground = folder, x, y, ground


def turbulence(k, speed):
    """Turbulence intensity (%): 100 sqrt(2 k / 3) / speed, with k the turbulent kinetic energy; NaN below CALM."""
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(speed >= CALM, 100.0 * np.sqrt(2.0 * np.maximum(k, 0.0) / 3.0) / speed, np.nan)


def square_cells(x, y):
    """The square cells (x, y of their centres) that the files need, of the smaller of the two spacings and as many as fit from
    the south-west corner, or None when the columns x, y are square already: with an area that is not square the counts of
    cells are rounded each way, so the two spacings differ by a few per cent."""
    if len(x) < 2 or len(y) < 2:
        return None                                     # the export refuses it by name
    dx, dy = (float(c[-1] - c[0]) / (len(c) - 1) for c in (x, y))
    if abs(dx - dy) <= grids.SQUARE_TOL * dx:
        return None
    h = min(dx, dy)
    return tuple(c[0] - 0.5 * d + h * (np.arange(int(len(c) * d / h * (1.0 + 1.0e-9))) + 0.5) for c, d in ((x, dx), (y, dy)))


class Results:
    def __init__(self, project):
        self.run_dir = project.run_dir
        path = project.plot_path()
        if path is None or project.ran is None:
            raise ResultError("There is no result yet.")
        self.quick = project.ran["method"] == "quick"
        sizes = [settings.number(project.ran[k]) for k in ("width_km", "length_km")]
        if not all(size is not None and 0.0 < size <= settings.WIDTHS[1] for size in sizes):
            raise ResultError("The area of the last run cannot be read. Run the project again.")
        self.half = tuple(500.0 * size for size in sizes)           # of the area, along x and y
        try:
            cells, header = plotfile.read_cells(path, ["u", "v"] + ([] if self.quick else ["tke"]))
            nodes = plotfile.read_nodes(path)
            lo, hi = header["prob_lo"], header["prob_hi"]
        except (OSError, ValueError, KeyError, IndexError) as err:
            raise ResultError("The result cannot be read: %s" % err) from None
        if not all(np.all(np.isfinite(a)) for a in cells.values()):
            raise ResultError("The result holds values that are not numbers. Run the project again.")
        try:
            place = grids.case_georeference(self.run_dir)
        except LibraryError as err:
            raise ResultError("Where the result is cannot be read: %s" % err) from None
        self.site = axes.Site(place.origin, place.zone, place.south)
        n = nodes.shape
        centres = 0.125 * sum(nodes[i:n[0] - 1 + i, j:n[1] - 1 + j, k:n[2] - 1 + k]
                              for i in (0, 1) for j in (0, 1) for k in (0, 1))
        self.ground = sample.ground(nodes)
        self.agl = sample.heights_above_ground(centres, nodes)
        nx, ny = self.agl.shape[:2]
        self.x = lo[0] + (hi[0] - lo[0]) * (np.arange(nx) + 0.5) / nx
        self.y = lo[1] + (hi[1] - lo[1]) * (np.arange(ny) + 0.5) / ny
        self.cells = cells
        self._levels = {}

    def at(self, height):
        """u, v and speed (m/s) and, with a full solution, tke (m2/s2) and turbulence (%) at a height: (nx, ny)."""
        if height not in self._levels:
            try:
                got = {n: sample.at_heights(a, self.agl, [height])[0] for n, a in self.cells.items()}
            except sample.SampleError as err:
                raise ResultError("There is no wind at %g m: %s" % (height, err)) from None
            got["speed"] = np.hypot(got["u"], got["v"])
            if not self.quick:
                got["turbulence"] = turbulence(got["tke"], got["speed"])
            self._levels[height] = got
        return self._levels[height]

    def inside(self):
        """The columns of the area asked for: slices along x and y."""
        return tuple(slice(int(np.searchsorted(c, -half)), int(np.searchsorted(c, half, side="right")))
                     for c, half in zip((self.x, self.y), self.half))

    def span(self, name, height):
        """(low, high, whether part of the area is above high) of a field's scale over the area: its lowest and highest
        value; for the turbulence, which has no bound where the wind is nearly calm, the value MOST_TURBULENT % is under."""
        part = self.at(height)[name][self.inside()]
        part = part[np.isfinite(part)]
        if not part.size:
            return 0.0, 0.0, False
        high = float(np.percentile(part, MOST_TURBULENT) if name == "turbulence" else part.max())
        return float(part.min()), high, bool(part.max() > high * (1.0 + 1.0e-9))

    def read(self, x, y, height):
        """{speed (m/s), direction (degrees from true north the wind comes from), turbulence (%, or None)} at a point."""
        if not (abs(x) <= self.half[0] and abs(y) <= self.half[1]):
            raise ResultError("This point is outside the area.")
        got = self.at(height)
        try:
            value = {n: float(sample.at_point(self.x, self.y, got[n], x, y)) for n in self.cells}
        except sample.SampleError as err:
            raise ResultError(str(err)) from None
        speed = math.hypot(value["u"], value["v"])
        level = math.nan if self.quick else float(turbulence(value["tke"], speed))
        return {"speed": speed, "direction": self._true_direction(value["u"], value["v"], x, y),
                "turbulence": level if math.isfinite(level) else None}

    def _true_direction(self, u, v, x, y):
        """NaN in a calm."""
        if math.hypot(u, v) <= 0.0:
            return math.nan
        try:
            turn = geographic.turn_at(grids.case_georeference(self.run_dir), np.array([x]), np.array([y]))
        except LibraryError as err:
            raise ResultError("The direction cannot be read: %s" % err) from None
        return float(geographic.turned(grids.direction_from(np.array([u]), np.array([v])), turn)[0])

    def export(self, kind, folder, name, height):
        """Write the wind at a height: ``grid`` (ESRI ASCII and GeoTIFF grids of speed and direction, with the turbulence
        of a full solution) or ``earth`` (a KMZ of arrows). Returns the files."""
        i, j = self.inside()
        got = {n: a[i, j] for n, a in self.at(height).items()}
        x, y, ground = self.x[i], self.y[j], self.ground[i, j]
        cells = square_cells(x, y)
        if cells is not None:
            got = {n: grids.resample(x, y, a, *cells) for n, a in got.items() if n in ("u", "v", "tke")}
            got["speed"] = np.hypot(got["u"], got["v"])
            if not self.quick:
                got["turbulence"] = turbulence(got["tke"], got["speed"])
            ground = grids.resample(x, y, ground, *cells)
            x, y = cells
        lib = _Columns(os.path.join(self.run_dir, "wind_library"), x, y, ground)
        grid = kind == "grid"
        try:
            files, _, _ = grids.export_grids(lib, folder, name, got, ("speed", "u", "v"), formats=EXPORTS[kind],
                                             extra=("turbulence",) if grid and not self.quick else (),
                                             output_north="true" if grid else None)
        except (LibraryError, OSError, ValueError) as err:
            raise ResultError("The files were not written: %s" % err) from None
        return files
