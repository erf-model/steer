"""A wind that varies over the domain: wind.speed_grid and wind.direction_grid, two rasters at wind.height.

STEER takes such a wind through a parent run's checkpoint (bc.nest_parent): its first guess and its nest faces are
read from there. The case tool makes that parent in three steps:

1. :func:`prepare` (when the case is written) turns the two rasters into u and v on the parent's mesh, divided by the
   parent's own wind, and :meth:`WindGrid.write` saves them as wind_grid.npy;
2. wind_grid/inputs (:func:`parent_deck`) is a run without a solve: it writes a checkpoint that holds the case's
   profile, REFERENCE_SPEED at wind.height from the south-west, over the case's ground;
3. :func:`fill` (between the two runs, from run.sh or the set-up window) multiplies every column of that checkpoint:
   u and v by the factors of step 1 and k by the square of the speed's factor, and sets w to 0. The profile's shape stays STEER's own.

The parent has cells twice the case's and reaches PARENT_MARGIN of its cells beyond the domain on every side.
"""
import hashlib
import math
import os

import numpy as np

from . import geo, terrain
from . import wind
from .deck import Deck
from .errors import CaseError
from .hrrr import fabs

FOLDER = "wind_grid"                     # the parent run's folder
DATA = "wind_grid.npy"                   # the factors, in the case folder
PARENT = FOLDER + "/chk00000"            # the parent's checkpoint, from the case's run folder
FILLED = "wind_grid_filled"              # a file in the checkpoint: its columns are already scaled
RATIO = 2                                # parent cell over case cell (bc.nest_ratio's default)
PARENT_MARGIN = 2                        # parent cells beyond the domain (bc.nest_parent asks for 2)
REFERENCE_SPEED = 10.0                   # m/s at wind.height in the parent run
DEFAULT_CAP = 100.0                      # turb.max_geom_lscale's default (m)
MAX_IMBALANCE = 0.25                     # refused above: net flow over mean speed on four nest faces
NOTED_IMBALANCE = 0.1                    # said in the notes above: net flow over the inflow, with an outflow face
FIXED = ("turb.max_geom_lscale", "turb.Cmu0", "turb.kappa", "bc.nest_ratio", "bc.nest_parent")
MAX_SPEED = 150.0                        # m/s: a faster wind is refused (wrong units, or a no-data value)
UNITS = {"mps": 1.0, "mph": 0.44704, "kph": 1.0 / 3.6, "kts": 1852.0 / 3600.0}
KEYS = ("grid_units", "grid_coordinates", "grid_north")
FACES = ("xlo", "xhi", "ylo", "yhi")


def check(case, given, problems, plan, base_dir):
    """The rules between the keys of a gridded wind; sets plan.wind_grid and the two paths."""
    w, a = case["wind"], case["atmosphere"]
    files = [k for k in ("speed_grid", "direction_grid") if w[k] is not None]
    plan.wind_grid = bool(files)
    if not files:
        for name in KEYS:
            if "wind." + name in given:
                problems.append("wind.%s has no effect without wind.speed_grid and wind.direction_grid" % name)
        return
    if len(files) == 1:
        other = "direction_grid" if files == ["speed_grid"] else "speed_grid"
        problems.append("wind.%s: required with wind.%s" % (other, files[0]))
    plan.wind_grid_files = {}
    for name in files:
        path = w[name] if os.path.isabs(w[name]) else os.path.normpath(os.path.join(base_dir, w[name]))
        plan.wind_grid_files[name] = path
        if not os.path.isfile(path):
            problems.append("wind.%s = %s: no such file" % (name, path))
    for name in ("speed", "direction", "directions"):
        if w[name] is not None:
            problems.append("wind.%s: not with wind.speed_grid (the grids give the wind)" % name)
    if w["profile"] not in ("log_law", "power_law"):
        problems.append("wind.profile = %s: not with wind.speed_grid (log_law or power_law: their shape does not "
                        "depend on the speed)" % w["profile"])
    if w["drive"] != "inflow_only":
        problems.append("wind.drive = %s: not with wind.speed_grid (it needs inflow_only)" % w["drive"])
    if w["upstream_roughness"] == "auto":
        problems.append("wind.upstream_roughness = auto: not with wind.speed_grid (give it a number)")
    if "wind.side_faces" in given:
        problems.append("wind.side_faces has no effect with wind.speed_grid: every lateral face takes the grids' wind "
                        "or is an outflow face")
    if a["theta"] != "neutral":
        problems.append("atmosphere.theta = %s: not with wind.speed_grid (it needs neutral)" % a["theta"])
    if a["damping"]["fields"] is not None and set(a["damping"]["fields"]) - {"w"}:
        problems.append("atmosphere.damping.fields: only w with wind.speed_grid (there is no one profile to damp the "
                        "other fields towards)")
    if case["model"]["length_scale_cap"] not in ("auto", DEFAULT_CAP):
        problems.append("model.length_scale_cap = %g: not with wind.speed_grid (the parent run, which has no solve, takes "
                        "STEER's default %g m for the k of the profile)" % (case["model"]["length_scale_cap"], DEFAULT_CAP))
    for name in FIXED:
        if isinstance(case["steer_inputs"], dict) and case["steer_inputs"].get(name) is not None:
            problems.append("steer_inputs.%s: not with wind.speed_grid (it would not reach the parent run, whose profile "
                            "the grids scale)" % name)
    for name, value in (case["steer_inputs"] or {}).items() if isinstance(case["steer_inputs"], dict) else ():
        if str(name).startswith("bc.inflow_") and value is not None:
            problems.append("steer_inputs.%s: has no effect with wind.speed_grid (wind.profile, wind.power_law_exponent and "
                            "wind.upstream_roughness set the profile the grids scale)" % name)
    for name in ("hierarchy_levels", "hierarchy_ratio"):
        if "mesh." + name in given:
            problems.append("mesh.%s: not with wind.speed_grid (a run that starts from a parent has one level)" % name)
    plan.hierarchy_levels, plan.grid_sequencing = 1, False
    if case["surface"]["buildings"]["file"] is not None:
        problems.append("surface.buildings: not with wind.speed_grid (STEER refuses buildings with a nest face)")
    if case["solver"]["grid_sequencing"]:
        problems.append("solver.grid_sequencing = true: not with wind.speed_grid (a run that starts from a parent "
                        "starts on the finest level)")


class WindGrid:
    """The factors [2, y, x] on points half a parent cell apart (its faces and its centres), and what they mean."""

    def __init__(self, factors, faces, u, v, notes):
        self.factors, self.faces, self.notes = factors, faces, notes
        speed = np.hypot(u, v)
        self.lowest, self.highest = float(speed.min()), float(speed.max())
        mu, mv = float(u.mean()), float(v.mean())
        self.mean = math.hypot(mu, mv)
        self.mean_direction = wind.meteorological_from_towards(math.degrees(math.atan2(mv, mu)))

    def write(self, path):
        np.save(path, self.factors, allow_pickle=False)


def _read(plan, name):
    key, path = "wind." + name, plan.wind_grid_files[name]
    fmt = terrain.guess_format(path, key)
    if fmt == "xyz":
        raise CaseError("%s = %s: give a GeoTIFF or an ESRI ASCII grid (.tif, .asc)" % (key, path))
    return terrain.read_raster(path, fmt, key)


def _index(points, axis, key, source, name):
    """The fractional index of ``points`` in a raster's cell centres ``axis`` (increasing, even spacing). The raster
    covers its cells to their edges; the outer half cell takes the outer centre's value."""
    n = axis.size
    f = (points - axis[0]) / ((axis[-1] - axis[0]) / (n - 1))
    if f.min() < -0.5 - 1.0e-6 or f.max() > n - 0.5 + 1.0e-6:
        step = (axis[-1] - axis[0]) / (n - 1)
        raise CaseError("%s = %s does not cover the domain in %s: the file spans %.8g to %.8g, the domain %.8g to %.8g"
                        % (key, source, name, axis[0] - 0.5 * step, axis[-1] + 0.5 * step, points.min(), points.max()))
    f = np.clip(f, 0.0, n - 1.0)
    i = np.minimum(f.astype(int), n - 2)
    return i, f - i


def prepare(plan, case):
    """Read the two grids and return the WindGrid of the plan's mesh."""
    w, frame = case["wind"], plan.frame
    key = "wind.speed_grid"
    speed, direction = _read(plan, "speed_grid"), _read(plan, "direction_grid")
    if min(speed.values.shape) < 2:
        raise CaseError("%s = %s: needs at least 2 rows and 2 columns" % (key, speed.source))
    span = max(speed.x[-1] - speed.x[0], speed.y[-1] - speed.y[0])
    if speed.values.shape != direction.values.shape or max(np.abs(speed.x - direction.x).max(),
                                                           np.abs(speed.y - direction.y).max()) > 1.0e-6 * span:
        raise CaseError("wind.direction_grid = %s: its cells are not those of wind.speed_grid = %s"
                        % (direction.source, speed.source))
    geographic = w["grid_coordinates"] == "geographic" or (w["grid_coordinates"] == "auto" and speed.is_geographic())
    if geographic and frame.lat_lon is None:
        raise CaseError(terrain.geographic_message(key, speed.source))
    true_north = w["grid_north"] == "true" or (w["grid_north"] == "auto" and geographic)
    if true_north and frame.lat_lon is None:
        raise CaseError("wind.grid_north = true: needs domain.center_lat_lon (the angle between true north and the "
                        "projection's)")

    # points half a parent cell (one case cell) apart: the parent's faces and centres in the domain
    px, py = np.meshgrid(np.linspace(frame.x_lo, frame.x_hi, plan.nx + 1) + frame.origin[0],
                         np.linspace(frame.y_lo, frame.y_hi, plan.ny + 1) + frame.origin[1])
    turn = 0.0
    if geographic or true_north:
        lat, lon = geo.utm_to_latlon(px, py, frame.zone, frame.south_hemisphere)
        if true_north:                                  # the bearing of grid north from true north, clockwise
            turn = np.degrees(np.arctan(np.tan(np.radians(lon - (6.0 * frame.zone - 183.0))) * np.sin(np.radians(lat))))
        if geographic:
            px, py = lon, lat
    i, s = _index(px, speed.x, key, speed.source, "longitude" if geographic else "x")
    j, t = _index(py, speed.y, key, speed.source, "latitude" if geographic else "y")

    # only the cells the domain uses are checked: a grid may have no data elsewhere
    used = np.zeros(speed.values.shape, dtype=bool)
    corners = ((j, i, (1 - t) * (1 - s)), (j, i + 1, (1 - t) * s), (j + 1, i, t * (1 - s)), (j + 1, i + 1, t * s))
    for jj, ii, weight in corners:
        used[jj[weight > 0.0], ii[weight > 0.0]] = True
    size, angle = speed.values * UNITS[w["grid_units"]], direction.values
    for name, raster, bad, what in (
            ("speed_grid", speed, ~np.isfinite(size), "no data"),
            ("direction_grid", direction, ~np.isfinite(angle), "no data"),
            ("speed_grid", speed, (size < 0.0) | (size > MAX_SPEED), "a speed outside 0 to %g m/s" % MAX_SPEED),
            ("direction_grid", direction, (angle < 0.0) | (angle > 360.0), "a direction outside 0 to 360 degrees")):
        count = int((bad & used).sum())
        if count:
            raise CaseError("wind.%s = %s: %d of the %d cells in the domain have %s"
                            % (name, raster.source, count, int(used.sum()), what))

    # components at the raster's cells, then bilinear: 350 and 10 degrees meet at north
    a = np.radians(np.where(used, angle, 0.0))
    size = np.where(used, size, 0.0)
    ur, vr = -size * np.sin(a), -size * np.cos(a)
    u = sum(weight * ur[jj, ii] for jj, ii, weight in corners)
    v = sum(weight * vr[jj, ii] for jj, ii, weight in corners)
    g = np.radians(turn)                                # a true bearing less the convergence is a grid bearing
    u, v = u * np.cos(g) - v * np.sin(g), u * np.sin(g) + v * np.cos(g)
    if not np.hypot(u, v).max() > 0.0:
        raise CaseError("%s = %s: the wind is 0 everywhere in the domain" % (key, speed.source))
    faces = lateral_faces(u, v)
    no_solve = (case["steer_inputs"] or {}).get("steady.stage") == "none"
    if no_solve:                                        # the mass-consistent adjustment alone: air may cross every face
        faces = dict.fromkeys(FACES, "outflow")
    factors = np.stack([margin(u), margin(v)])
    result = WindGrid(factors * math.sqrt(2.0) / REFERENCE_SPEED, faces, u, v, [])
    result.notes.append("wind grids: %.4g to %.4g m/s at %g m, vector mean %.4g m/s from %.4g degrees (grid north)"
                        % (result.lowest, result.highest, w["height"], result.mean, result.mean_direction))
    if true_north:
        result.notes.append("wind grids: directions turned from true to grid north by %.3g to %.3g degrees"
                            % (-np.max(turn), -np.min(turn)))
    out = [f for f in FACES if faces[f] == "outflow"]
    net, inflow, along = face_flow(u, v, plan.dx, plan.dy)
    if no_solve:
        result.notes.append("wind grids: no solve (steady.stage = none), so the adjustment to the terrain may change the "
                            "flow through all four faces (outflow)")
    elif out:
        result.notes.append("wind grids: the wind leaves everywhere through %s (outflow); the other faces hold the grids' "
                            "wind" % ", ".join(out))
        if inflow > 0.0 and abs(net) > NOTED_IMBALANCE * inflow:
            result.notes.append("wind grids: over the four faces the grids' outflow is %.3g %% %s than their inflow; the "
                                "outflow faces take what comes in, so the wind there is not the grids'"
                                % (100.0 * abs(net) / inflow, "more" if net > 0.0 else "less"))
    else:
        change = abs(net) / (2.0 * (plan.nx * plan.dx + plan.ny * plan.dy))
        if change > MAX_IMBALANCE * along:
            raise CaseError("%s = %s: no face has the wind leaving everywhere, and more air %s the domain than %s it: STEER "
                            "would change the wind through every face by %.3g m/s at %g m, %.0f %% of the faces' mean "
                            "speed (at most %.0f %%); use a domain or grids with less net flow"
                            % ((key, speed.source) + (("leaves", "enters") if net > 0.0 else ("enters", "leaves"))
                               + (change, w["height"], 100.0 * change / along, 100.0 * MAX_IMBALANCE)))
        result.notes.append("wind grids: no face has the wind leaving everywhere, so all four hold the grids' wind; STEER "
                            "takes the net flow through them out evenly, which changes the wind through every face by about "
                            "%.3g m/s at %g m over flat ground (log.txt, 'steer: nest faces': the change, one value for "
                            "all heights)" % (change, w["height"]))
    return result


def margin(f):
    """f [y, x] and the parent's points beyond the domain. There f goes on with the slope it has inside (an odd
    reflection at the face), so the values STEER interpolates across the face are the grids' own; it never changes sign
    nor passes twice the face's value, so a wind that drops to a calm near a face is not reversed beyond it."""
    reach = RATIO * PARENT_MARGIN
    for axis in (0, 1):
        f = np.moveaxis(f, axis, 0)
        low, high = f[reach:0:-1], f[-2:-reach - 2:-1]
        ends = [np.clip(2.0 * face - inner, np.minimum(0.0, 2.0 * face), np.maximum(0.0, 2.0 * face))
                for face, inner in ((f[:1], low), (f[-1:], high))]
        f = np.moveaxis(np.concatenate([ends[0], f, ends[1]]), 0, axis)
    return f


def face_flow(u, v, dx, dy):
    """(net outflow, inflow, mean speed) over the four faces: flows in m2/s at the grids' height, of u, v [y, x]."""
    def line(q, h):
        return 0.5 * h * float((q[1:] + q[:-1]).sum())
    out = [(-u[:, 0], dy), (u[:, -1], dy), (-v[0], dx), (v[-1], dx)]
    s = np.hypot(u, v)
    length = 2.0 * (dx * (u.shape[1] - 1) + dy * (u.shape[0] - 1))
    speed = sum(line(q, h) for q, h in ((s[:, 0], dy), (s[:, -1], dy), (s[0], dx), (s[-1], dx))) / length
    return sum(line(q, h) for q, h in out), sum(line(np.maximum(-q, 0.0), h) for q, h in out), speed


def lateral_faces(u, v):
    """outflow for a face the wind leaves through at every point, else nest (u, v [y, x] on the domain's points)."""
    least = 1.0e-6 * float(np.hypot(u, v).max())        # above the round-off of a wind along the face
    out = {"xlo": -u[:, 0], "xhi": u[:, -1], "ylo": -v[0, :], "yhi": v[-1, :]}
    return {face: "outflow" if out[face].min() > least else "nest" for face in FACES}


def parent_deck(builder, run_dir, case_dir):
    """The run without a solve whose checkpoint :func:`fill` scales."""
    p, f = builder.plan, builder.plan.frame
    deck = Deck(builder._title("the gridded wind's parent, a checkpoint with the profile (no solve)"))
    hx, hy = RATIO * p.dx, RATIO * p.dy
    deck.section("Mesh: cells of %.6g x %.6g m, %d of them beyond the domain on every side; the case's layers"
                 % (hx, hy, PARENT_MARGIN))
    deck.set("mesh.n_cell", [p.nx // RATIO + 2 * PARENT_MARGIN, p.ny // RATIO + 2 * PARENT_MARGIN, p.layers])
    deck.set("mesh.prob_lo", [_exact(f.x_lo - PARENT_MARGIN * hx), _exact(f.y_lo - PARENT_MARGIN * hy), 0.0])
    deck.set("mesh.prob_hi", [_exact(f.x_hi + PARENT_MARGIN * hx), _exact(f.y_hi + PARENT_MARGIN * hy),
                              float(builder.case["domain"]["top"])])
    deck.set("mesh.max_grid_size", p.max_grid_size)
    builder._vertical(deck)
    deck.section("Terrain")
    if builder.terrain is not None:
        deck.set("terrain.type", "xyz")
        deck.set("terrain.file", os.path.relpath(os.path.join(case_dir, "terrain.xyz"), run_dir).replace(os.sep, "/"))
        deck.set("terrain.smoothing", {"btf": 0, "stf": 1, "sullivan": 2}[builder.case["terrain"]["smoothing"]])
    else:
        deck.set("terrain.type", "flat")
    builder._idw(deck)
    deck.section("The profile, %g m/s at %g m from the south-west: run.sh scales every column to the grids"
                 % (REFERENCE_SPEED, p.height))
    for face, kind in zip(FACES, ("inflow", "outflow", "inflow", "outflow")):
        deck.set("bc." + face, kind)
    deck.set("bc.zlo", "surface_layer")
    deck.set("bc.zhi", "slip_wall")
    deck.set("bc.surface_z0", float(p.upstream_roughness))
    deck.set("bc.inflow_profile", p.profile)
    if p.profile == "power_law":
        deck.set("bc.inflow_speed", REFERENCE_SPEED)
        deck.set("bc.inflow_zref", float(p.height))
        if p.power_law_exponent is not None:
            deck.set("bc.inflow_alpha", float(p.power_law_exponent))
    else:
        deck.set("bc.inflow_ustar", _exact(wind.friction_velocity(REFERENCE_SPEED, p.height, p.upstream_roughness)))
    deck.set("bc.inflow_z0", float(p.upstream_roughness))
    deck.set("bc.inflow_direction", 45.0)
    builder._theta(deck)
    deck.remove("forcing.gravity")                      # STEER refuses it without a solve
    deck.section("The profile as it is: no adjustment to the terrain, no solve")
    deck.set("init.first_guess", "profile")
    deck.set("init.projection", 0)
    deck.set("steady.stage", "none")
    deck.section("Output")
    deck.set("io.write_checkpoint", 1)
    return deck


def _exact(value):
    return "%.17g" % value


def _header(chk):
    """n_cell of a checkpoint."""
    try:
        with open(os.path.join(chk, "Header"), encoding="utf-8") as handle:
            for line in handle:
                words = line.split()
                if words and words[0] == "n_cell":
                    return [int(v) for v in words[1:4]]
    except (OSError, ValueError) as err:
        raise CaseError("%s: cannot read the parent's checkpoint (%s)" % (chk, err)) from None
    raise CaseError("%s: no n_cell in the checkpoint's Header" % chk)


def fill(case_dir):
    """Scale the columns of <case_dir>/wind_grid/chk00000 to the gridded wind; once per run of the parent."""
    chk, data = os.path.join(case_dir, FOLDER, "chk00000"), os.path.join(case_dir, DATA)
    nx, ny, nz = _header(chk)
    done = os.path.join(chk, FILLED)
    if os.path.exists(done):
        raise CaseError("%s holds the gridded wind already; run the parent again first (run.sh does)" % chk)
    try:
        f = np.load(data, allow_pickle=False)
    except (OSError, ValueError) as err:
        raise CaseError("%s: cannot read the gridded wind (%s)" % (data, err)) from None
    if f.shape != (2, 2 * ny + 1, 2 * nx + 1):
        raise CaseError("%s is for another mesh than %s; write the case again" % (data, chk))
    with open(done, "w", encoding="utf-8") as out:      # before the first change: half a fill is never taken for a parent
        out.write("u, v and k of this checkpoint were scaled to %s\n" % DATA)
    with open(data, "rb") as source:                    # STEER's record of its parent reads the _H files: other grids,
        digest = hashlib.sha256(source.read()).hexdigest()              # another record (a restart then stops)
    with open(os.path.join(chk, "Level_0", "u_H"), "a", encoding="utf-8") as out:
        out.write("wind grids %s\n" % digest)
    speed2 = 0.5 * (f[0] ** 2 + f[1] ** 2)
    for name, factor, shape in (("u", f[0][1::2, 0::2], (nx, ny - 1)), ("v", f[1][0::2, 1::2], (nx - 1, ny)),
                                ("tke", speed2[1::2, 1::2], (nx - 1, ny - 1))):
        for lo, hi, a in fabs(chk, name, "r+"):         # each box has its own copy of the points it shares
            i0, j0 = max(lo[0], 0), max(lo[1], 0)
            i1, j1 = min(hi[0], shape[0]), min(hi[1], shape[1])
            a[0, :, j0 - lo[1]:j1 - lo[1] + 1, i0 - lo[0]:i1 - lo[0] + 1] *= factor[None, j0:j1 + 1, i0:i1 + 1]
            a.flush()
    for _, _, a in fabs(chk, "w", "r+"):                # the ground's w is of the unscaled wind: STEER sets the case's own
        a[...] = 0.0
        a.flush()
