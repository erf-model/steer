"""Build a wind library from a sweep's case folder.

    build(case_dir, heights, reference_point=None, directions=None, above="ground")   writes <case_dir>/wind_library/

A case folder written by tools/make_steer_case.py with ``wind.directions``
holds one ``dir_<DDD>/`` run per direction. For each, the library reads the
run's log (STEER's verdict, the iterations and the last relative residual r)
and its final plotfile, samples u, v, w and k at each height above the ground
(sample.py), and stores them divided by the sector's reference speed (k by
its square): the horizontal wind speed at the reference point and the first
height. Fields are in the case frame (STEER's mesh coordinates); u is towards
+x (east), v towards +y (north). With above = "vegetation" the heights are
measured from the top of the vegetation of each column (vegetation.py), as
WindNinja's are; grid.npz then also holds that top, vegetation_top (m, a height
of STEER's).

Written in <case_dir>/wind_library/ (built in wind_library.tmp/ and swapped in
whole, so a refused build leaves the previous library as it was):

    index.json             the heights and what they are above, the reference point, the grid and one entry per sector
    grid.npz               the column centres x, y and the ground under them
    sector_<DDD>.npz       u, v, w, k (len(heights), nx, ny) divided by the reference speed (k by its square)

A sector whose run did not reach STEER's steady verdict is written with
``"converged": false``; the query (query.py) refuses it. A run that wrote no
verdict, no plotfile after it, an unsteady run and a two-way joint run are
refused here.
"""
import json
import math
import os
import re
import shutil
import sys

import numpy as np
import yaml

from . import plotfile, sample, vegetation

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
from steer_case import wind  # noqa: E402

FORMAT_VERSION = 1                                  # heights above the ground
VERSIONS = {"ground": 1, "vegetation": 2}           # 2: refused by the tools that know no heights above the vegetation
ABOVE = {"ground": "agl", "vegetation": "veg"}      # what the heights are above, and its tag in file names
FOLDER = "wind_library"
INDEX = "index.json"
# "gust: " is the prefix of logs written while the solver was called GUST (October to December 2026).
VERDICT = re.compile(r"^(?:steer|gust): (steady|not steady|diverged) after (\d+) iterations")
PREFIXES = ("steer: ", "gust: ")
GRID_TOL = 1.0e-6     # m: the sectors' column centres and ground must agree
R_COLUMN = 9          # a table row: Iter, CFL, line solver, six residuals, r, then optional notes


class LibraryError(ValueError):
    """A case folder, run or option the library refuses; the message says which."""


def deck_value(path, key, default=None):
    """The value of ``key`` in a STEER deck (a string), or default."""
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            name, _, value = line.split("#")[0].partition("=")      # with or without spaces, as AMReX reads it
            if name.strip() == key and value.split():
                return " ".join(value.split())
    return default


def sweep(case_dir):
    """(case name, [(direction from grid north, folder name, direction as the case gives it)]) from
    case_resolved.yaml."""
    path = os.path.join(case_dir, "case_resolved.yaml")
    if not os.path.isfile(path):
        raise LibraryError("%s: not found; the library needs a case folder written by make_steer_case.py" % path)
    try:
        with open(path, encoding="utf-8") as fh:
            case = yaml.safe_load(fh)
        name = case["case"]["name"]
        runs = None if case["wind"].get("directions") is None else wind.run_directions(case)
    except (yaml.YAMLError, TypeError, KeyError, AttributeError) as err:
        raise LibraryError("%s: not a case description written by make_steer_case.py (%s)" % (path, err))
    if runs is None:
        raise LibraryError("%s: no wind.directions; a library needs a sweep (one run per direction)" % path)
    return name, runs


def table_r(line):
    """r of an iteration-table row of the level-0 run (None for any other line, or a row whose r is '-')."""
    tok = line.split()
    if len(tok) <= R_COLUMN or not tok[0].isdigit():
        return None
    try:
        if tok[1] not in ("-", "inf"):   # CFL; a Newton row may print "-" or "inf"
            float(tok[1])
        return float(tok[R_COLUMN])
    except ValueError:
        return None


def read_log(folder):
    """STEER's verdict in folder/log.txt: (status, iterations, last r before it, plotfile written after it).

    The plotfile is the last <io.plot_file><step> written after the verdict (the deck's io.plot_file; one given
    on the command line is not seen); r is None when the table has no r before the verdict."""
    log = os.path.join(folder, "log.txt")
    if not os.path.isfile(log):
        raise LibraryError("%s: not found; run the case first (run.sh, or make_steer_case --run)" % log)
    deck = os.path.join(folder, "inputs")
    if not os.path.isfile(deck):
        raise LibraryError("%s: not found; the run folder holds the deck STEER ran" % deck)
    prefix = deck_value(deck, "io.plot_file", "plt")
    status, iterations, last_r, plt = None, None, None, None
    with open(log, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            m = VERDICT.match(line)
            if m:
                status, iterations, plt = m.group(1), int(m.group(2)), None
            elif line.startswith(tuple(p + "joint run:" for p in PREFIXES)):
                raise LibraryError("%s: a two-way joint run (nest.names); the library reads single-domain runs" % log)
            elif line.startswith(tuple(p + "unsteady run" for p in PREFIXES)):
                raise LibraryError("%s: an unsteady run; the library reads steady runs" % log)
            elif status is None and table_r(line) is not None:
                last_r = table_r(line)
            elif status is not None and line.startswith(tuple(p + "wrote " for p in PREFIXES)):
                name = line.split()[2]
                if re.fullmatch(re.escape(prefix) + r"\d+", name):
                    plt = os.path.join(folder, name)
    if status is None:
        raise LibraryError("%s: no verdict line (steer: steady/not steady/diverged after N iterations); "
                           "the run did not finish" % log)
    if plt is None or not os.path.isfile(os.path.join(plt, "Header")):
        raise LibraryError("%s: no plotfile %s<step> written after the verdict (io.write_plotfile = 1 writes one; "
                           "an io.plot_file given on the command line is not seen)" % (log, prefix))
    return status, iterations, last_r, plt


def sector(folder, heights, reference_point, above="ground"):
    """One sector's sampled fields and its entry (before the index is written)."""
    status, iterations, last_r, plt = read_log(folder)
    cells, hdr = plotfile.read_cells(plt, ["u", "v", "w", "tke", "z"])
    z_nodes = plotfile.read_nodes(plt)
    agl = sample.heights_above_ground(cells["z"], z_nodes)
    dx = hdr["dx"]
    nx, ny, nz = cells["u"].shape
    if min(nx, ny, nz) < 2:
        raise LibraryError("%s: %d x %d x %d cells; the library needs at least 2 in each direction" % (plt, nx, ny, nz))
    xc = hdr["prob_lo"][0] + (np.arange(nx) + 0.5) * dx[0]
    yc = hdr["prob_lo"][1] + (np.arange(ny) + 0.5) * dx[1]
    top = None
    if above == "vegetation":
        top, trees = vegetation.top(folder, xc, yc, deck_value)
        agl = agl - top[:, :, None]                     # each centre's height above the vegetation
    if reference_point is None:
        reference_point = (0.5 * (hdr["prob_lo"][0] + hdr["prob_hi"][0]), 0.5 * (hdr["prob_lo"][1] + hdr["prob_hi"][1]))
    fields = {f: sample.at_heights(cells[f], agl, heights, above) for f in ("u", "v", "w", "tke")}
    if not all(np.isfinite(a).all() for a in fields.values()):
        raise LibraryError("%s: a sampled field is not finite" % plt)
    u_ref = float(sample.at_point(xc, yc, fields["u"][0], *reference_point))
    v_ref = float(sample.at_point(xc, yc, fields["v"][0], *reference_point))
    s_ref = math.hypot(u_ref, v_ref)
    if not s_ref > 0.0:
        raise LibraryError("%s: no wind at the reference point (%g, %g) m, %g m above the %s"
                           % (plt, reference_point[0], reference_point[1], heights[0], above))
    deck = os.path.join(folder, "inputs")
    z0, z0_in = deck_value(deck, "bc.surface_z0"), deck_value(deck, "bc.inflow_z0")
    entry = {"status": status, "converged": status == "steady", "iterations": iterations, "last_r": last_r,
             "plotfile": os.path.relpath(plt, os.path.dirname(folder)),
             "reference_speed": s_ref,
             "reference_direction": wind.meteorological_from_towards(math.degrees(math.atan2(v_ref, u_ref))),
             "surface_z0": float(z0) if z0 is not None else None,
             "inflow_z0": float(z0_in) if z0_in is not None else None}
    stored = {"u": fields["u"] / s_ref, "v": fields["v"] / s_ref, "w": fields["w"] / s_ref,
              "k": fields["tke"] / s_ref ** 2}
    grid = {"x": xc, "y": yc, "ground": sample.ground(z_nodes)}
    if top is not None:
        grid["vegetation_top"] = top
        entry["canopy_share"] = float(trees.mean())
    return entry, stored, grid, reference_point


def build(case_dir, heights=(10.0,), reference_point=None, directions=None, quiet=True, above="ground"):
    """Write <case_dir>/wind_library/; returns the index (a dict). Every run is read before anything is written."""
    heights = [float(h) for h in heights]
    if not heights:
        raise LibraryError("--heights: give at least one height")
    if above not in ABOVE:
        raise LibraryError("--heights-above: %r; one of %s" % (above, ", ".join(ABOVE)))
    if reference_point is not None:
        reference_point = tuple(float(v) for v in reference_point)
        if len(reference_point) != 2 or not all(math.isfinite(v) for v in reference_point):
            raise LibraryError("--reference-point: give two finite coordinates x y (m, case frame)")
    name, runs = sweep(case_dir)
    if directions is not None:
        labels = {wind.direction_label(r[2]): r for r in runs}
        chosen = []
        for d in directions:
            lab = wind.direction_label(d)
            if lab not in labels:
                raise LibraryError("--directions: %g is not a direction of the sweep (%s)"
                                   % (d, ", ".join("%g" % r[2] for r in runs)))
            if labels[lab] in chosen:
                raise LibraryError("--directions: %g is given twice" % d)
            chosen.append(labels[lab])
        runs = chosen
    sectors, grid0 = [], None
    for direction, folder, _ in sorted(runs, key=lambda r: r[0] % 360.0):
        try:
            entry, stored, grid, reference_point = sector(os.path.join(case_dir, folder), heights, reference_point, above)
        except sample.SampleError as err:   # an option out of range: the same for every run (one mesh)
            raise LibraryError(str(err))
        except (ValueError, OSError) as err:   # LibraryError and the plotfile reader's
            raise LibraryError("%s: %s" % (folder, err))
        if grid0 is None:
            grid0 = grid
        for k in grid:                      # the mesh first: a vegetation top on another mesh has another shape
            if grid[k].shape != grid0[k].shape or np.abs(grid[k] - grid0[k]).max() > GRID_TOL:
                what = "vegetation" if k == "vegetation_top" else "mesh"
                raise LibraryError("%s: the %s differs from %s's; every sector needs the same %s"
                                   % (folder, what, sectors[0][0]["folder"], what))
        entry = dict({"direction": direction % 360.0, "folder": folder,
                      "file": "sector_%s.npz" % folder[len("dir_"):]}, **entry)
        sectors.append((entry, stored))
        if not quiet:
            print("library: %s  %s after %d iterations, reference wind %.4g m/s from %.3f degrees"
                  % (folder, entry["status"], entry["iterations"], entry["reference_speed"], entry["reference_direction"]))
    index = {"format_version": VERSIONS[above], "case": name, "heights": heights,
             "reference_point": list(reference_point), "reference_height": heights[0], "heights_above": above, "grid": "grid.npz",
             "frame": "case frame (STEER mesh coordinates, m); u towards +x (east), v towards +y (north)",
             "stored": "u, v, w divided by reference_speed, k by its square",
             "sectors": [e for e, _ in sectors]}
    out_dir = os.path.join(case_dir, FOLDER)
    tmp_dir, old_dir = out_dir + ".tmp", out_dir + ".old"
    for d in (tmp_dir, old_dir):
        shutil.rmtree(d, ignore_errors=True)
    os.makedirs(tmp_dir)
    for entry, stored in sectors:
        np.savez(os.path.join(tmp_dir, entry["file"]), **stored)
    np.savez(os.path.join(tmp_dir, "grid.npz"), **grid0)
    with open(os.path.join(tmp_dir, INDEX), "w", encoding="utf-8") as fh:
        json.dump(index, fh, indent=1, allow_nan=False)
        fh.write("\n")
    if os.path.isdir(out_dir):
        os.replace(out_dir, old_dir)
    os.replace(tmp_dir, out_dir)
    shutil.rmtree(old_dir, ignore_errors=True)
    return index
