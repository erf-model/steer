#!/usr/bin/env python3
"""Slices and line plots of a STEER plotfile, with numpy and matplotlib.

    python3 tools/steer_plot.py info    PLOTFILE
    python3 tools/steer_plot.py xy      PLOTFILE --var speed --height 80 [--absolute | --level K]
    python3 tools/steer_plot.py xz      PLOTFILE --var speed --y 0
    python3 tools/steer_plot.py yz      PLOTFILE --var w --x 500
    python3 tools/steer_plot.py profile PLOTFILE [PLOTFILE ...] --var speed --x 0 --y 0
    python3 tools/steer_plot.py line    PLOTFILE [PLOTFILE ...] --var speed --along x --y 0 --height 80

Every plot takes --title and -o FILE (a picture; without it a window opens); the slices also take --cmap, --vmin
and --vmax. With --blank-solid the cells inside an immersed ground or a building are left out.
The same functions are used from Python, from the Jupyter notebook and from the marimo notebook in
tools/notebooks/ (docs: Plotting with Python):

    import steer_plot
    run = steer_plot.Run("plt00100")
    steer_plot.plot_xy(run, "speed", height=80.0, cmap="viridis", vmin=4.0, vmax=12.0)

Slices
    xy   at a height above the ground (the default: the slice follows the terrain), at an absolute height
         (--absolute; columns whose ground is above it are blank) or on a model level (--level K, 0 the lowest).
         Linear between the cell centres of each column. Blank below the lowest and above the highest centre,
         so a height inside the lowest half cell is blank too. The ground is the mesh's: the mean over the cell.
    xz   the row of cells that holds y, drawn on the cells' own heights with the ground filled in.
    yz   the same for the row that holds x.
Lines
    profile   a variable against height above the ground (or the absolute height) in the column that holds (x, y).
    line      a variable along x or y at a height above the ground (or an absolute height, or a level).

Variables: every cell variable of the plotfile, and the derived
    speed       sqrt(u^2 + v^2), the horizontal speed (m/s)
    direction   the direction the wind comes from, degrees clockwise from +y (the case frame's north), 0 to 360
    agl         the cell centre's height above the ground (m)
    terrain     the ground height (m); xy slices and lines only

The mesh comes from the plotfile's ``z`` (cell-centre height) and ``detJ`` (cell thickness over the uniform one).
Runs with an immersed ground (or buildings) also hold ``building_beta``, the cells' solid fraction, which
--blank-solid (Run(..., blank_solid=True)) reads: a value is blank where it uses a fully solid cell
(building_beta = 1). The cut cells hold wind and stay. A plotfile without building_beta is drawn as it is.
A turbulence plotfile has ``z_phys`` and no ``detJ``: give the solution plotfile with --mesh (Run(..., mesh=...)).

Limits: one level (a nest is its own plotfile); cell-centred data, the value of the cell that holds a point (no
interpolation in x and y); the whole plotfile is read into memory; matplotlib 3.5 or later.
"""
import argparse
import os
import re
import sys

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "extern_erf"))
import erf_plotfile  # noqa: E402

DERIVED = ("speed", "direction", "agl", "terrain")
# Defaults by the job the colour does: one hue for a magnitude; two hues about zero for a signed variable whose
# drawn values change sign; a cyclic map for a direction. --cmap, --vmin and --vmax replace them.
SIGNED = ("u", "v", "w", "p", "x_velocity", "y_velocity", "z_velocity", "R_u", "R_v", "R_w", "R_p", "R_theta",
          "R_tke")
UNITS = {"u": "m/s", "v": "m/s", "w": "m/s", "speed": "m/s", "direction": "deg", "theta": "K", "tke": "m2/s2",
         "p": "m2/s2", "z": "m", "agl": "m", "terrain": "m", "detJ": "-", "KE": "m2/s2", "Kmv": "m2/s",
         "Khv": "m2/s", "Lturb": "m", "x_velocity": "m/s", "y_velocity": "m/s", "z_velocity": "m/s",
         "walldist": "m", "diss": "m2/s3", "ustar": "m/s", "z_phys": "m"}
GROUND_COLOUR = "#8a8f8c"
SOLID = "building_beta"      # the cells' solid fraction: an immersed ground, buildings
SOLID_WEIGHT = 1.0e-3        # --blank-solid: a solid cell's weight up to this is round-off of the height, not blanked


class PlotError(Exception):
    """A request the plotfile cannot answer; the message names the argument."""


def _header(plotfile):
    """The plotfile's header; a PlotError when it is not one."""
    try:
        return erf_plotfile._read_header(plotfile)
    except (OSError, ValueError, StopIteration, IndexError, AttributeError) as e:
        raise PlotError("%s: not a readable plotfile (a checkpoint?): %s" % (plotfile, e or type(e).__name__))


def find_plotfile(path):
    """`path` when it is a plotfile. When it is a run folder: the plotfile with the highest step among those
    named <prefix><digits> that hold ``u`` (the solution's, not the turbulence diagnostics' or a checkpoint).
    With nests the folder has several prefixes (plt, plt_<name>): the outer domain's is taken, the one every
    other prefix extends with an underscore; prefixes that are not related that way are refused."""
    path = os.fspath(path)
    if os.path.isfile(os.path.join(path, "Header")):
        return path.rstrip("/\\") or path
    if not os.path.isdir(path):
        raise PlotError("%s: no such plotfile or run folder" % path)
    series = {}
    for name in sorted(os.listdir(path)):
        m = re.fullmatch(r"(.*?)(\d+)", name)
        if m and os.path.isfile(os.path.join(path, name, "Header")):
            try:
                names = erf_plotfile._read_header(os.path.join(path, name))["names"]
            except (OSError, ValueError, StopIteration, IndexError, AttributeError):   # a checkpoint's Header
                continue
            if "u" in names:
                series.setdefault(m.group(1), []).append((int(m.group(2)), name))
    if not series:
        raise PlotError("%s: no plotfile with the variable u in this folder (give the plotfile itself)" % path)
    outer = min(series, key=len)
    if any(not p.startswith(outer + "_") for p in series if p != outer):
        raise PlotError("%s holds several plotfile series (%s): give one plotfile"
                        % (path, ", ".join(sorted(series))))
    return os.path.join(path, max(series[outer])[1])


def _read_arrays(plotfile, fields):
    """{field: array[nx, ny, nz]} of the named cell variables, and the header."""
    hdr = _header(plotfile)
    if hdr["ndim"] != 3:
        raise PlotError("%s: a %d-dimensional plotfile is not read" % (plotfile, hdr["ndim"]))
    if hdr["finest"] != 0:
        raise PlotError("%s: a plotfile with refined levels is not read" % plotfile)
    names = hdr["names"]
    for f in fields:
        if f not in names:
            raise PlotError("%s: no variable %s (it has: %s)" % (plotfile, f, ", ".join(names)))
    lo, hi = hdr["lo"], hdr["hi"]
    shape = tuple(hi[d] - lo[d] + 1 for d in range(3))
    out = {f: np.full(shape, np.nan) for f in fields}
    filled = np.zeros(shape, dtype=bool)
    level = os.path.join(plotfile, "Level_0")
    try:
        ncomp, _, boxes, fabs = erf_plotfile._read_cell_h(level)
        if len(boxes) != len(fabs):
            raise ValueError("%d boxes and %d FABs in Cell_H" % (len(boxes), len(fabs)))
        for (blo, bhi), (fname, offset) in zip(boxes, fabs):
            flo, fhi, data = erf_plotfile._read_fab(os.path.join(level, fname), offset, ncomp)
            n = [fhi[d] - flo[d] + 1 for d in range(3)]
            if len(data) != ncomp * n[0] * n[1] * n[2]:
                raise ValueError("%s is shorter than its header says" % fname)
            # Fortran order within a component: i fastest, then j, then k. A FAB may be larger than its box
            # (ghost cells), so the box is cut out of it.
            block = np.frombuffer(data, dtype=data.typecode).reshape((ncomp, n[2], n[1], n[0]))
            src = tuple(slice(blo[d] - flo[d], bhi[d] - flo[d] + 1) for d in (2, 1, 0))
            dst = tuple(slice(blo[d] - lo[d], bhi[d] - lo[d] + 1) for d in range(3))
            for f in fields:
                out[f][dst] = block[names.index(f)][src].transpose(2, 1, 0)
            filled[dst] = True
    except (OSError, ValueError, StopIteration, IndexError, AttributeError) as e:
        raise PlotError("%s: not a readable plotfile: %s" % (plotfile, e or type(e).__name__))
    if not filled.all():
        raise PlotError("%s: its boxes do not cover the domain (%d of %d cells)"
                        % (plotfile, int(filled.sum()), filled.size))
    return hdr, out


class Run:
    """One plotfile: its mesh and its variables, read when first asked for.

    plotfile   a plotfile, or a run folder (its last solution plotfile is taken)
    mesh       the plotfile that holds ``z`` and ``detJ`` when `plotfile` has no ``detJ`` (a turbulence plotfile)
    label      the name in legends and titles (default: the run folder and the plotfile name)
    blank_solid  at_height, column and section give NaN where they use a fully solid cell (``building_beta`` = 1,
               from `plotfile` or else `mesh`); no effect when neither has it (``solid`` is then None).
               field() is never blanked
    """

    def __init__(self, plotfile, mesh=None, label=None, blank_solid=False):
        self.path = find_plotfile(plotfile)
        self._hdr = _header(self.path)
        self.names = list(self._hdr["names"])
        self._cache = {}
        full = os.path.abspath(self.path)
        self.label = label or os.path.join(os.path.basename(os.path.dirname(full)), os.path.basename(full))
        mesh_path = find_plotfile(mesh) if mesh is not None else self.path
        mesh_names = _header(mesh_path)["names"]
        if "z" not in mesh_names or "detJ" not in mesh_names:
            raise PlotError("%s: no z and detJ (a turbulence plotfile?); give the solution plotfile with --mesh"
                            % mesh_path)
        hdr, m = _read_arrays(mesh_path, ["z", "detJ"])
        for key in ("prob_lo", "prob_hi", "lo", "hi"):
            if list(hdr[key]) != list(self._hdr[key]):
                raise PlotError("--mesh %s is another domain than %s (%s: %s and %s)"
                                % (mesh_path, self.path, key, hdr[key], self._hdr[key]))
        self.prob_lo, self.prob_hi = np.array(hdr["prob_lo"]), np.array(hdr["prob_hi"])
        self.shape = m["z"].shape
        if not (np.isfinite(m["z"]).all() and np.isfinite(m["detJ"]).all() and (m["detJ"] > 0).all()
                and (np.diff(m["z"], axis=2) > 0).all()):
            raise PlotError("%s: z and detJ are not a mesh (heights that do not rise, or values that are not "
                            "numbers)" % mesh_path)
        self.dx = (self.prob_hi - self.prob_lo) / np.array(self.shape)
        self.z = m["z"]                                         # cell-centre heights [nx, ny, nz]
        thick = m["detJ"] * self.dx[2]                          # cell thickness (column mean)
        self.ground = self.z[:, :, 0] - 0.5 * thick[:, :, 0]    # ground height [nx, ny]
        self.z_lo = self.z - 0.5 * thick                        # cell bottoms and tops
        self.z_hi = self.z + 0.5 * thick
        self.agl = self.z - self.ground[:, :, None]
        self.x = self.prob_lo[0] + (np.arange(self.shape[0]) + 0.5) * self.dx[0]
        self.y = self.prob_lo[1] + (np.arange(self.shape[1]) + 0.5) * self.dx[1]
        self._cache["z"], self._cache["detJ"] = self.z, m["detJ"]
        self.solid = None                                       # the fully solid cells to blank [nx, ny, nz]
        if blank_solid:
            source = self.path if SOLID in self.names else mesh_path
            if SOLID in self.names or SOLID in mesh_names:
                self.solid = _read_arrays(source, [SOLID])[1][SOLID] >= 1.0
        self._edges = [self.prob_lo[d] + np.arange(self.shape[d] + 1) * self.dx[d] for d in (0, 1)]

    # ---- variables -------------------------------------------------------------------------------------
    def variables(self):
        """The names field() takes: the plotfile's, then the derived ones it can form."""
        have = set(self.names)
        derived = [d for d in DERIVED if d in ("agl", "terrain") or self._wind(have) is not None]
        return self.names + [n for n in ("z", "detJ") if n not in self.names] + derived

    @staticmethod
    def _wind(have):
        for pair in (("u", "v"), ("x_velocity", "y_velocity")):
            if pair[0] in have and pair[1] in have:
                return pair
        return None

    def field(self, var):
        """The variable on the cells, array[nx, ny, nz] (`terrain`: every level holds the ground height)."""
        if var in self._cache:
            return self._cache[var]
        if var == "agl":
            a = self.agl
        elif var == "terrain":
            a = np.broadcast_to(self.ground[:, :, None], self.shape)
        elif var in ("speed", "direction") and var not in self.names:
            pair = self._wind(set(self.names))
            if pair is None:
                raise PlotError("--var %s needs u and v (or x_velocity and y_velocity) in %s" % (var, self.path))
            u, v = self.field(pair[0]), self.field(pair[1])
            a = np.hypot(u, v) if var == "speed" else wind_direction(u, v)
        elif var in self.names:
            a = _read_arrays(self.path, [var])[1][var]
        else:
            raise PlotError("--var %s is not in %s (it has: %s)" % (var, self.path, ", ".join(self.variables())))
        self._cache[var] = a
        return a

    # ---- where -----------------------------------------------------------------------------------------
    def index_x(self, x):
        return self._index(x, 0, "x")

    def index_y(self, y):
        return self._index(y, 1, "y")

    def _index(self, value, d, name):
        lo, hi = self.prob_lo[d], self.prob_hi[d]
        if not lo <= value <= hi:        # a NaN stops here too
            raise PlotError("--%s %g is outside the domain (%g to %g m)" % (name, value, lo, hi))
        # The cell whose edges, as drawn, hold the point; a low edge belongs to its cell.
        return int(np.clip(np.searchsorted(self._edges[d], value, side="right") - 1, 0, self.shape[d] - 1))

    # ---- sampling --------------------------------------------------------------------------------------
    def at_height(self, var, height=None, absolute=False, level=None):
        """The variable on the surface array[nx, ny]: `height` above the ground, or above the datum with
        `absolute`, or on model level `level`. NaN where the surface is outside the column's cell centres.
        `direction` is interpolated through u and v, never through the angle. `terrain` needs neither.
        With blank_solid also NaN where a fully solid cell has a weight above SOLID_WEIGHT in the value (a
        smaller one is round-off at a cell centre); `terrain` is never blanked."""
        out = self._sample(var, height, absolute, level)
        if self.solid is None or var == "terrain":
            return out
        if level is not None:
            return self._blank(out, (slice(None), slice(None), level))
        weight = _interp_columns(self.z if absolute else self.agl, self.solid.astype(float), height)
        return np.where(weight > SOLID_WEIGHT, np.nan, out)

    def _sample(self, var, height, absolute, level):
        """at_height before any blanking of solid cells."""
        if height is not None and level is not None:
            raise PlotError("give one of --height and --level, not both")
        if height is not None and (isinstance(height, bool) or not np.isfinite(height)
                                   or (height < 0.0 and not absolute)):
            raise PlotError("--height %s must be a number and, above the ground, at least 0" % height)
        if level is not None:
            if isinstance(level, bool) or not isinstance(level, (int, np.integer)):
                raise PlotError("--level %r must be an integer" % (level,))
            if absolute:
                raise PlotError("--absolute goes with --height, not with --level")
            if not 0 <= level < self.shape[2]:
                raise PlotError("--level %d is outside 0 to %d" % (level, self.shape[2] - 1))
        if var == "terrain":
            return self.ground.copy()
        if level is not None:
            return self.field(var)[:, :, level].copy()
        if height is None:
            raise PlotError("give one of --height and --level")
        zz = self.z if absolute else self.agl
        if var == "direction" and "direction" not in self.names:
            pair = self._wind(set(self.names))
            if pair is None:
                raise PlotError("--var direction needs u and v in %s" % self.path)
            return wind_direction(_interp_columns(zz, self.field(pair[0]), height),
                                  _interp_columns(zz, self.field(pair[1]), height))
        return _interp_columns(zz, self.field(var), height)

    def _blank(self, values, pick):
        """A copy of `values`, the cells `pick` of a variable, with NaN in the solid ones."""
        return values.copy() if self.solid is None else np.where(self.solid[pick], np.nan, values)

    def height_range(self, absolute=False):
        """(lowest, highest) height at which a slice has a value somewhere."""
        zz = self.z if absolute else self.agl
        return float(zz[:, :, 0].min()), float(zz[:, :, -1].max())

    def column(self, var, x, y):
        """(height above the ground, absolute height, values) of the column that holds (x, y)."""
        i, j = self.index_x(x), self.index_y(y)
        return self.agl[i, j].copy(), self.z[i, j].copy(), self._blank(self.field(var)[i, j], (i, j))

    def section(self, var, plane, at):
        """A vertical section: (s, corner positions [n+1, nz+1], corner heights [n+1, nz+1], values [n, nz],
        ground at the n+1 corners). plane "xz" takes the row that holds y = at, "yz" the row that holds x = at;
        s is the horizontal coordinate's name."""
        if plane == "xz":
            j = self.index_y(at)
            pick = (slice(None), j)
            edges = self._edges[0]
        elif plane == "yz":
            i = self.index_x(at)
            pick = (i, slice(None))
            edges = self._edges[1]
        else:
            raise PlotError("plane %s is not xz or yz" % plane)
        zl, zh = self.z_lo[pick], self.z_hi[pick]                # [n, nz]
        faces = np.concatenate([zl, zh[:, -1:]], axis=1)         # the nz+1 face heights of each column
        corners = np.empty((faces.shape[0] + 1, faces.shape[1]))
        corners[1:-1] = 0.5 * (faces[:-1] + faces[1:])           # between two columns: their mean
        corners[0], corners[-1] = faces[0], faces[-1]
        s2d = np.broadcast_to(edges[:, None], corners.shape)
        return plane[0], s2d, corners, self._blank(self.field(var)[pick], pick), corners[:, 0].copy()


def wind_direction(u, v):
    """The direction the wind comes from, degrees clockwise from +y (north): 270 for a wind along +x."""
    return np.mod(270.0 - np.degrees(np.arctan2(v, u)), 360.0)


def _interp_columns(zz, a, h):
    """a at height h of each column: linear between the centres zz, NaN outside them."""
    nz = zz.shape[2]
    if nz < 2:
        raise PlotError("--height needs at least two levels; use --level 0")
    below = zz <= h
    k = below.sum(axis=2) - 1                                # the last centre at or below h; -1 when none
    inside = (k >= 0) & ((k < nz - 1) | (zz[:, :, -1] == h))
    k0 = np.clip(k, 0, nz - 2)
    take = lambda b, kk: np.take_along_axis(b, kk[:, :, None], axis=2)[:, :, 0]    # noqa: E731
    z0, z1 = take(zz, k0), take(zz, k0 + 1)
    w = (h - z0) / (z1 - z0)
    out = (1.0 - w) * take(a, k0) + w * take(a, k0 + 1)
    return np.where(inside, out, np.nan)


# ---- drawing -----------------------------------------------------------------------------------------------
def _pyplot():
    import matplotlib.pyplot as plt
    return plt


def _cmap(var, cmap, values=None):
    """The colormap: `cmap` when given (a name matplotlib has, or a Colormap), else the variable's default."""
    if cmap is None:
        return default_cmap(var, values)
    import matplotlib
    from matplotlib.colors import Colormap
    if isinstance(cmap, Colormap):
        return cmap
    try:
        known = cmap in matplotlib.colormaps
    except AttributeError:
        raise PlotError("--cmap needs matplotlib 3.5 or later (this is %s)" % matplotlib.__version__)
    if not known:
        raise PlotError("--cmap %s is not a matplotlib colormap (for example viridis, magma, RdBu_r, twilight)"
                        % (cmap,))
    return cmap


def _changes_sign(var, values):
    if var not in SIGNED or values is None:
        return False
    finite = values[np.isfinite(values)]
    return finite.size > 0 and float(finite.min()) < 0.0 < float(finite.max())


def default_cmap(var, values=None):
    """viridis; RdBu_r for a signed variable (a velocity component, p, a residual) whose `values` change sign;
    twilight for a direction; cividis for the terrain."""
    if var == "direction":
        return "twilight"
    if var == "terrain":
        return "cividis"
    return "RdBu_r" if _changes_sign(var, values) else "viridis"


def colour_limits(var, values, vmin=None, vmax=None):
    """(vmin, vmax): the range of `values`; symmetric about zero for a signed variable whose values change
    sign; 0 to 360 for a direction. A limit that is given is kept, and must leave vmin below vmax."""
    for name, lim in (("--vmin", vmin), ("--vmax", vmax)):
        if lim is not None and not np.isfinite(lim):
            raise PlotError("%s must be a number" % name)
    finite = values[np.isfinite(values)]
    if finite.size == 0:
        raise PlotError("nothing to draw: no value here is a number")
    if var == "direction":
        lo, hi = 0.0, 360.0
    elif _changes_sign(var, values):
        top = float(np.abs(finite).max())
        lo, hi = -top, top
    else:
        lo, hi = float(finite.min()), float(finite.max())
        if lo == hi and vmin is None and vmax is None:
            lo, hi = lo - 0.5, hi + 0.5
    if vmin is not None and vmax is not None:
        if not vmin < vmax:
            raise PlotError("--vmin %g must be below --vmax %g" % (vmin, vmax))
    elif vmin is not None and not vmin < hi:
        raise PlotError("--vmin %g must be below the highest value drawn, %g (or give --vmax)" % (vmin, hi))
    elif vmax is not None and not lo < vmax:
        raise PlotError("--vmax %g must be above the lowest value drawn, %g (or give --vmin)" % (vmax, lo))
    return (lo if vmin is None else vmin), (hi if vmax is None else vmax)


def _label(var):
    unit = UNITS.get(var)
    return "%s (%s)" % (var, unit) if unit else var


def _axes(ax, figsize):
    """(figure, axes): the caller's axes, or a new figure. Called after every check, so a refused request
    leaves no empty figure behind."""
    if ax is not None:
        return ax.get_figure(), ax
    fig, ax = _pyplot().subplots(figsize=figsize, constrained_layout=True)
    return fig, ax


def _where(run, var, height, absolute, level):
    if var == "terrain":
        return "the ground"
    if level is not None:
        return "level %d" % level
    return "z = %g m" % height if absolute else "%g m above the ground" % height


def _surface(run, var, height, absolute, level, may_be_solid=False):
    """Run.at_height, refusing a height at which no column has a value. A surface that has values, all of them
    in solid cells, is refused too unless `may_be_solid`."""
    values = run.at_height(var, height=height, absolute=absolute, level=level)
    if not np.isfinite(values).any():
        if run.solid is not None and np.isfinite(run._sample(var, height, absolute, level)).any():
            if may_be_solid:
                return values
            raise PlotError("nothing to draw: %s is inside solid cells everywhere in %s (--blank-solid)"
                            % (_where(run, var, height, absolute, level), run.label))
        if height is not None:
            raise PlotError("--height %g is outside the cell centres everywhere in %s (%g to %g m%s)"
                            % ((height, run.label) + run.height_range(absolute)
                               + ("" if absolute else " above the ground",)))
        raise PlotError("nothing to draw: no value of %s is a number in %s" % (var, run.label))
    return values


def plot_xy(run, var, height=None, absolute=False, level=None, cmap=None, vmin=None, vmax=None, ax=None,
            title=None, terrain_contours=True, colorbar=True):
    """A horizontal slice (see Run.at_height). Returns (figure, axes, the values drawn [nx, ny])."""
    values = _surface(run, var, height, absolute, level)
    lo, hi = colour_limits(var, values, vmin, vmax)
    cmap = _cmap(var, cmap, values)
    fig, ax = _axes(ax, (7.5, 6.0))
    mesh = ax.pcolormesh(run._edges[0], run._edges[1], np.ma.masked_invalid(values).T, cmap=cmap, vmin=lo,
                         vmax=hi, shading="flat", rasterized=True)
    ax.set_facecolor(GROUND_COLOUR)      # blank cells: below the ground, solid or outside the cell centres
    if terrain_contours and var != "terrain" and np.ptp(run.ground) > 1e-6 * max(1.0, run.dx[2]):
        ax.contour(run.x, run.y, run.ground.T, levels=8, colors="k", linewidths=0.5, alpha=0.5)
    ax.set_aspect("equal")
    ax.set_xlabel("x (m)")
    ax.set_ylabel("y (m)")
    ax.set_title(title if title is not None
                 else "%s, %s\n%s" % (_label(var), _where(run, var, height, absolute, level), run.label))
    if colorbar:
        fig.colorbar(mesh, ax=ax, label=_label(var))
    return fig, ax, values


def plot_section(run, var, plane, at, cmap=None, vmin=None, vmax=None, ax=None, title=None, zmax=None,
                 colorbar=True):
    """A vertical section on the cells' own heights (see Run.section), with the ground filled in. The colour
    limits come from the cells below `zmax`. Returns (figure, axes, the values drawn [n, nz])."""
    if var == "terrain":
        raise PlotError("--var terrain is for xy slices and lines")
    s, s2d, z2d, values, ground = run.section(var, plane, at)
    bottom = float(ground.min())
    if zmax is not None and not zmax > bottom:      # a NaN stops here too
        raise PlotError("--zmax %g must be above the lowest ground of the section (%g m)" % (zmax, bottom))
    top = float(z2d.max()) if zmax is None else float(zmax)
    seen = 0.5 * (z2d[:-1, :-1] + z2d[1:, :-1]) < top           # cells whose bottom is below the top
    if run.solid is not None and not np.isfinite(values[seen]).any():
        raise PlotError("nothing to draw: the cells of this section%s are solid (--blank-solid) or without a value"
                        % ("" if zmax is None else " below --zmax %g" % zmax))
    lo, hi = colour_limits(var, np.where(seen, values, np.nan), vmin, vmax)
    cmap = _cmap(var, cmap, np.where(seen, values, np.nan))
    fig, ax = _axes(ax, (9.0, 4.0))
    mesh = ax.pcolormesh(s2d, z2d, np.ma.masked_invalid(values), cmap=cmap, vmin=lo, vmax=hi, shading="flat",
                         rasterized=True)
    if run.solid is not None:                    # the blanked cells, in the ground's colour
        from matplotlib.colors import ListedColormap
        solid = run.solid[(slice(None), run.index_y(at)) if plane == "xz" else (run.index_x(at), slice(None))]
        ax.pcolormesh(s2d, z2d, np.ma.masked_where(~solid, np.ones(solid.shape)),
                      cmap=ListedColormap([GROUND_COLOUR]), shading="flat", rasterized=True)
    floor = bottom - 0.04 * (top - bottom)
    ax.fill_between(s2d[:, 0], ground, floor, color=GROUND_COLOUR, linewidth=0)
    ax.plot(s2d[:, 0], ground, color="k", linewidth=1.0)
    ax.set_xlabel("%s (m)" % s)
    ax.set_ylabel("z (m)")
    ax.set_ylim(floor, top)
    other, d = ("y", 1) if plane == "xz" else ("x", 0)
    centre = (run.y if d == 1 else run.x)[run._index(at, d, other)]
    ax.set_title(title if title is not None
                 else "%s, cells at %s = %g m\n%s" % (_label(var), other, centre, run.label))
    if colorbar:
        fig.colorbar(mesh, ax=ax, label=_label(var))
    return fig, ax, values


def _runs(runs):
    runs = [runs] if isinstance(runs, Run) else list(runs)
    if not runs:
        raise PlotError("no plotfile given")
    return runs


def plot_profile(runs, var, x, y, absolute=False, ax=None, title=None, zmax=None):
    """The variable against height in the column that holds (x, y), one line per run. The axes cover the
    points below `zmax`. Returns (figure, axes, [(height, values) per run])."""
    if var == "terrain":
        raise PlotError("--var terrain has no profile")
    runs = _runs(runs)
    out = []
    for run in runs:
        agl, z, a = run.column(var, x, y)
        out.append((z if absolute else agl, a))
    lowest = min(float(h[0]) for h, _ in out)
    if zmax is not None and not zmax > lowest:      # a NaN stops here too
        raise PlotError("--zmax %g must be above the lowest cell centre (%g m)" % (zmax, lowest))
    if not any(np.isfinite(a if zmax is None else a[h <= zmax]).any() for h, a in out):
        raise PlotError("nothing to draw: no value of %s in this column%s%s"
                        % (var, "" if zmax is None else " below --zmax %g" % zmax,
                           "; its cells are solid (--blank-solid)" if any(r.solid is not None for r in runs)
                           else " is a number"))
    fig, ax = _axes(ax, (4.8, 6.0))
    for run, (h, a) in zip(runs, out):
        ax.plot(a, h, linewidth=2.0, marker="o", markersize=3.0, label=run.label)
    ax.set_xlabel(_label(var))
    ax.set_ylabel("z (m)" if absolute else "height above the ground (m)")
    if zmax is not None:
        seen = np.concatenate([a[(h <= zmax) & np.isfinite(a)] for h, a in out])
        if seen.size:
            pad = 0.05 * (float(seen.max()) - float(seen.min())) or 0.5
            ax.set_xlim(float(seen.min()) - pad, float(seen.max()) + pad)
        ax.set_ylim(top=zmax)
    ax.set_ylim(bottom=min(float(r.ground[r.index_x(x), r.index_y(y)]) for r in runs) if absolute else 0.0)
    ax.grid(True, linewidth=0.4, alpha=0.5)
    i, j = runs[0].index_x(x), runs[0].index_y(y)
    ax.set_title(title if title is not None
                 else "%s, column at x = %g, y = %g m" % (_label(var), runs[0].x[i], runs[0].y[j]))
    if len(out) > 1:
        ax.legend(frameon=False, fontsize="small", loc="upper center", bbox_to_anchor=(0.5, -0.12))
    return fig, ax, out


def plot_line(runs, var, along, at, height=None, absolute=False, level=None, ax=None, title=None):
    """The variable along x (at y = `at`) or along y (at x = `at`) on the surface of Run.at_height, one line
    per run. Returns (figure, axes, [(positions, values) per run])."""
    if along not in ("x", "y"):
        raise PlotError("--along %s is not x or y" % (along,))
    runs = _runs(runs)
    out = []
    for run in runs:
        surface = _surface(run, var, height, absolute, level, may_be_solid=len(runs) > 1)
        if along == "x":
            s, a = run.x, surface[:, run.index_y(at)]
        else:
            s, a = run.y, surface[run.index_x(at), :]
        out.append((s.copy(), a.copy()))
    if not any(np.isfinite(a).any() for _, a in out):
        raise PlotError("nothing to draw along this line: %s has no value here%s"
                        % (_where(runs[0], var, height, absolute, level),
                           " outside solid cells (--blank-solid)" if any(r.solid is not None for r in runs)
                           else " (outside the cell centres?)"))
    fig, ax = _axes(ax, (8.0, 4.0))
    for run, (s, a) in zip(runs, out):
        line, = ax.plot(s, a, linewidth=2.0, label=run.label)
        have = np.concatenate([[False], np.isfinite(a), [False]])
        alone = np.flatnonzero(have[1:-1] & ~have[:-2] & ~have[2:])
        if alone.size:                           # a value between two blanks: a line alone would not show it
            line.set(marker="o", markersize=4.0, markevery=alone.tolist())
    ax.set_xlabel("%s (m)" % along)
    ax.set_ylabel(_label(var))
    ax.grid(True, linewidth=0.4, alpha=0.5)
    other, d = ("y", 1) if along == "x" else ("x", 0)
    centre = (runs[0].y if d == 1 else runs[0].x)[runs[0]._index(at, d, other)]
    ax.set_title(title if title is not None
                 else "%s along %s, cells at %s = %g m, %s"
                 % (_label(var), along, other, centre, _where(runs[0], var, height, absolute, level)))
    if len(out) > 1:
        ax.legend(frameon=False, fontsize="small")
    return fig, ax, out


# ---- command line ------------------------------------------------------------------------------------------
def _parser():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0],
                                epilog="Details: the header of tools/steer_plot.py and docs: Plotting with Python.")
    sub = p.add_subparsers(dest="cmd", required=True)

    def common(q, many=False):
        q.add_argument("plotfile", nargs="+" if many else None, help="a plotfile or a run folder")
        q.add_argument("--mesh", help="the plotfile with z and detJ, for a plotfile that has no detJ")
        q.add_argument("--var", required=True, help="a plotfile variable, or speed, direction, agl, terrain")
        q.add_argument("--blank-solid", action="store_true",
                       help="leave out the cells inside an immersed ground or a building (building_beta = 1)")
        q.add_argument("--title", help="the title, in place of the one written from the request")
        q.add_argument("-o", "--output", help="the picture to write (png, pdf, svg); a window opens without it")
        q.add_argument("--dpi", type=float, default=150.0, help="the picture's resolution (default 150)")

    def colours(q):
        q.add_argument("--cmap", help="a matplotlib colormap name")
        q.add_argument("--vmin", type=float, help="the lowest colour's value (default: from the values drawn)")
        q.add_argument("--vmax", type=float, help="the highest colour's value")

    def surface(q):
        q.add_argument("--height", type=float, help="m above the ground (above the datum with --absolute)")
        q.add_argument("--absolute", action="store_true", help="--height is above the datum, not the ground")
        q.add_argument("--level", type=int, help="a model level, 0 the lowest")

    q = sub.add_parser("info", help="the domain, the cells and the variables")
    q.add_argument("plotfile")
    q.add_argument("--mesh")
    q = sub.add_parser("xy", help="a horizontal slice")
    common(q), colours(q), surface(q)
    q.add_argument("--no-terrain-contours", action="store_true", help="no ground contours over the slice")
    for plane, other in (("xz", "y"), ("yz", "x")):
        q = sub.add_parser(plane, help="a vertical slice at %s" % other)
        common(q), colours(q)
        q.add_argument("--" + other, type=float, required=True, dest="at")
        q.add_argument("--zmax", type=float, help="the top of the picture (m)")
    q = sub.add_parser("profile", help="a variable against height at (x, y)")
    common(q, many=True)
    q.add_argument("--x", type=float, required=True)
    q.add_argument("--y", type=float, required=True)
    q.add_argument("--absolute", action="store_true", help="against the absolute height")
    q.add_argument("--zmax", type=float, help="the top of the picture (m)")
    q.add_argument("--label", action="append", help="a legend name, one per plotfile")
    q = sub.add_parser("line", help="a variable along x or y")
    common(q, many=True), surface(q)
    q.add_argument("--along", required=True, choices=("x", "y"))
    q.add_argument("--x", type=float, help="with --along y")
    q.add_argument("--y", type=float, help="with --along x")
    q.add_argument("--label", action="append", help="a legend name, one per plotfile")
    return p


def info(run):
    lines = ["%s" % run.path,
             "cells   %d x %d x %d" % run.shape,
             "x       %g to %g m (dx %g)" % (run.prob_lo[0], run.prob_hi[0], run.dx[0]),
             "y       %g to %g m (dy %g)" % (run.prob_lo[1], run.prob_hi[1], run.dx[1]),
             "ground  %g to %g m" % (run.ground.min(), run.ground.max()),
             "top     %g m" % run.z_hi.max(),
             "first cell centre  %g to %g m above the ground" % (run.agl[:, :, 0].min(), run.agl[:, :, 0].max()),
             "variables  %s" % ", ".join(run.variables())]
    return "\n".join(lines)


def main(argv=None):
    a = _parser().parse_args(argv)
    try:
        if a.cmd == "info":
            print(info(Run(a.plotfile, mesh=a.mesh)))
            return 0
        if not (np.isfinite(a.dpi) and a.dpi > 0):
            raise PlotError("--dpi %g must be a number above 0" % a.dpi)
        if a.output is not None and "matplotlib.pyplot" not in sys.modules:
            import matplotlib
            matplotlib.use("Agg")                    # no window is needed to write a picture
        if a.cmd in ("profile", "line"):
            labels = a.label or []
            if labels and len(labels) != len(a.plotfile):
                raise PlotError("--label is given %d times for %d plotfiles" % (len(labels), len(a.plotfile)))
            runs = [Run(p, mesh=a.mesh, label=labels[n] if labels else None, blank_solid=a.blank_solid)
                    for n, p in enumerate(a.plotfile)]
        else:
            run = Run(a.plotfile, mesh=a.mesh, blank_solid=a.blank_solid)
            runs = [run]
        for r in runs:
            if a.blank_solid and r.solid is None:
                print("steer_plot: note: %s has no %s%s; --blank-solid blanks nothing in it"
                      % (r.path, SOLID, "" if a.mesh is None else ", nor has --mesh %s" % a.mesh), file=sys.stderr)
        if a.cmd == "xy":
            fig = plot_xy(run, a.var, height=a.height, absolute=a.absolute, level=a.level, cmap=a.cmap,
                          vmin=a.vmin, vmax=a.vmax, title=a.title,
                          terrain_contours=not a.no_terrain_contours)[0]
        elif a.cmd in ("xz", "yz"):
            fig = plot_section(run, a.var, a.cmd, a.at, cmap=a.cmap, vmin=a.vmin, vmax=a.vmax, title=a.title,
                               zmax=a.zmax)[0]
        elif a.cmd == "profile":
            fig = plot_profile(runs, a.var, a.x, a.y, absolute=a.absolute, title=a.title, zmax=a.zmax)[0]
        else:
            at = a.y if a.along == "x" else a.x
            if at is None or (a.x if a.along == "x" else a.y) is not None:
                raise PlotError("--along x takes --y and --along y takes --x")
            fig = plot_line(runs, a.var, a.along, at, height=a.height, absolute=a.absolute, level=a.level,
                            title=a.title)[0]
        if a.output is None:
            _pyplot().show()
            return 0
        try:
            fig.savefig(a.output, dpi=a.dpi)
        except (OSError, ValueError) as e:           # no such folder; a format matplotlib does not write
            raise PlotError("-o %s: %s" % (a.output, e))
        finally:
            _pyplot().close(fig)
        print("wrote %s" % a.output)
    except PlotError as e:
        sys.exit("steer_plot: %s" % e)
    return 0


if __name__ == "__main__":
    sys.exit(main())
