"""STEER runs started from weather stations, and the driving wind matched to them.

    done = write(case_file, reports, when, max_gap, out_dir=None, drive="spread", power=2.0, hold_out=())
    got = match(folder, solve, max_runs=6)       solve(case_dir, runs) -> True when the runs ended without an error
    got = compare(folder)

write makes, from a case description (its wind is replaced) and the reports of stations.read_stations,

    OUT/step_00/                a case folder of make_steer_case.py
    OUT/winds/                  step_00_speed.asc and _direction.asc with drive = spread: m/s, degrees from grid north
    OUT/case.yaml               the case description the steps are written from
    OUT/station_run.json        the stations, the options and the driving wind of each step

The starting wind. Each station's wind is brought from its own height h to wind.height with the case's profile P (log_law
or power_law, neutral), times P(wind.height) / P(h). With drive = spread, u and v are spread over the domain with the
weights 1 / d^power of the distance d to each site, and enter through wind.speed_grid (steer_case/wind_grid.py). With
drive = one, their mean over the sites is the one wind of the case. Sensors of one mast (stations.SAME_SITE) are one site.

Matching. The driving wind D of the start is turned by an angle T (clockwise) and multiplied by a factor c, the same at
every point and height: two unknowns. In complex numbers u + i v, the run k, driven by c_k exp(-i T_k) D, gives r_k at the
stations. Neutral air driven by its inflow alone has

    r = c exp(-i T) G(T),     G_k = r_k / (c_k exp(-i T_k)),

with G independent of T over flat ground. next_drive takes G linear in T through the run closest to the stations and its
nearest neighbour in T (constant after the first run) and gives the T and c with the least sum of squares of r - o over the
stations; c follows from T in closed form. The next run is made there. Matching has settled when that wind is that of a run
already made, within TURN_TOL and FACTOR_TOL, whose misfit is the least or about it (SAME_MISFIT); a wind that would repeat a
worse run goes halfway back to the closest. The search is local. The answer is always a run, the one with the least misfit.

r is exactly proportional to c without a solve; a solve's damping layer has a fixed rate, which changes G by about 0.1 %
for half or twice the wind.

Stations held out take no part in the start or in the matching; the table gives their misfit apart.
"""
import collections
import json
import math
import os
import shutil
import tempfile

import numpy as np
import yaml

from . import grids, hourly, plotfile, sample, stations
from .atm import TIME_FORMAT
from .index import LibraryError

FORMAT_VERSION = 1
INDEX, CASE, WINDS = "station_run.json", "case.yaml", "winds"
DRIVES = ("spread", "one")
POWER, MAX_POWER = 2.0, 10.0             # of the distance: --distance-power's default and largest value
HEIGHT = 10.0                            # m: wind.height when the case leaves it out
POWER_LAW_EXPONENT = 0.14                # bc.inflow_alpha's default
MAX_RUNS, MAX_RUNS_LIMIT = 6, 20         # --max-runs, the start among them
TURN_TOL = 0.5                           # degrees
FACTOR_TOL = 0.005                       # of the factor
SAME_MISFIT = 0.01                       # of the stations' rms wind: a run this little behind the closest is as close
FIRST_TURN, LATER_TURN = 90.0, 30.0      # degrees: the farthest next_drive goes from the closest run, by the runs it has
LEAST_REACH, REACH = 5.0, 5.0            # degrees, and times the turn between two runs: how far their slope is followed
CANCEL = 0.1                             # the least mean wind over the mean speed, for one wind
SET_INPUTS = ("abl.", "bc.", "forcing.", "mesh.", "terrain.")    # steer_inputs refused: the wind, its scaling, the heights
RUN_INPUTS = ("amrex.", "fabarray.", "io.")                      # arguments of run.sh that do not change the wind
REPLACED = ("speed", "direction", "directions", "direction_north", "side_faces")
REFUSED = ("speed_grid", "direction_grid", "grid_units", "grid_coordinates", "grid_north")
COLUMNS = ["station", "use", "x", "y", "height", "speed", "direction", "run_speed", "run_direction", "misfit"]

Written = collections.namedtuple("Written", "folder step left_out notes")
Step = collections.namedtuple("Step", "folder factor turn z rms held_rms")
Compared = collections.namedtuple("Compared", "record steps best settled waiting")


def step_name(n):
    return "step_%02d" % n


# ---- the starting wind

def profile_ratio(profile, height, target, z0, exponent=None):
    """P(target) / P(height) of the case's neutral profile: STEER's log_law ln((z + z0) / z0) or power_law z^exponent."""
    if profile == "power_law":
        return (target / height) ** (POWER_LAW_EXPONENT if exponent is None else exponent)
    return math.log((target + z0) / z0) / math.log((height + z0) / z0)


def sites(x, y, w):
    """(x, y, wind) of the sites: sensors within stations.SAME_SITE of a site's first one are averaged into it."""
    groups = []
    for n in range(len(x)):
        for g in groups:
            if math.hypot(x[n] - x[g[0]], y[n] - y[g[0]]) <= stations.SAME_SITE:
                g.append(n)
                break
        else:
            groups.append([n])
    first = [g[0] for g in groups]
    return np.asarray(x)[first], np.asarray(y)[first], np.array([np.mean(np.asarray(w)[g]) for g in groups])


def spread(px, py, x, y, w, power):
    """The winds w at x, y spread to the points px, py with the weights 1 / d^power; at a site, its own wind."""
    near = np.min([np.hypot(px - a, py - b) for a, b in zip(x, y)], axis=0)
    total, weights = np.zeros(np.shape(px), dtype=complex), np.zeros(np.shape(px))
    for a, b, wind in zip(x, y, w):
        d = np.hypot(px - a, py - b)
        share = np.where(near > 0.0, (near / np.where(d > 0.0, d, 1.0)) ** power, d == 0.0)
        total += share * wind
        weights += share
    return total / weights


# ---- writing

def _raw(case_file, assignments):
    from steer_case import CaseError, apply_override, load_yaml
    try:
        raw = load_yaml(case_file)
        for text in assignments:
            apply_override(raw, text)
    except CaseError as err:
        raise hourly._case_error(err, case_file)
    for section in ("case", "wind", "terrain", "slope_wind", "stability", "steer_inputs", "gust_inputs"):
        if not isinstance(raw.get(section) or {}, dict):
            raise LibraryError("%s: %s: must be a section of keys, not %r" % (case_file, section, raw[section]))
    wind = dict(raw.get("wind") or {})
    given = [k for k in REFUSED if wind.get(k) is not None]
    if given:
        raise LibraryError("%s: wind.%s: the stations give the wind; leave it out" % (case_file, given[0]))
    if wind.get("height_above") not in (None, "ground"):
        raise LibraryError("%s: wind.height_above = %s: not with weather stations (their heights are above the ground); "
                           "leave it out" % (case_file, wind["height_above"]))
    if raw.get("nests"):
        raise LibraryError("%s: nests: not with weather stations (the runs are compared on one mesh)" % case_file)
    if (raw.get("terrain") or {}).get("smooth_retries"):
        raise LibraryError("%s: terrain.smooth_retries: not with weather stations (the steps would stand on different "
                           "ground)" % case_file)
    if (raw.get("slope_wind") or {}).get("time") is not None:
        raise LibraryError("%s: slope_wind: not with weather stations (the misfit is taken before the slope wind is added)"
                           % case_file)
    if (raw.get("stability") or {}).get("time") is not None:
        raise LibraryError("%s: stability: not with weather stations (it needs neutral air, and the stability would change with "
                           "the driving wind)" % case_file)
    for key, value in (raw.get("steer_inputs") or raw.get("gust_inputs") or {}).items():       # the old name too
        if str(key).startswith(SET_INPUTS):
            raise LibraryError("%s: steer_inputs.%s = %s: not with weather stations (the tool sets the driving wind and needs "
                               "the case's own forces, mesh and ground)" % (case_file, key, value))
    if wind.get("height") is None:
        wind["height"] = HEIGHT
    dropped = ["wind." + k for k in REPLACED if wind.pop(k, None) is not None]
    raw["wind"] = wind
    return raw, ["%s of the case file %s not used: the stations give the wind"
                 % (", ".join(dropped), "is" if len(dropped) == 1 else "are")] if dropped else []


def _named(raw, name, out_dir, **wind):
    out = dict(raw, case=dict(raw.get("case") or {}, name=name, output_dir=os.path.abspath(out_dir)))
    out["wind"] = dict(raw["wind"], **wind)
    return out


def _check_neutral(plan, case):
    """Refuses what the height step and the matching do not hold for."""
    if plan.theta != "neutral":
        raise LibraryError("atmosphere.theta = %s: not with weather stations (it needs neutral air: the winds are brought to "
                           "one height with the neutral profile)" % plan.theta)
    if plan.profile not in ("log_law", "power_law"):
        raise LibraryError("wind.profile = %s: not with weather stations (it needs log_law or power_law)" % plan.profile)
    if plan.drive != "inflow_only":
        raise LibraryError("wind.drive = %s: not with weather stations (it needs inflow_only)" % plan.drive)
    if plan.upstream_auto:
        raise LibraryError("wind.upstream_roughness = auto: not with weather stations (give it a number)")


def _check_heights(plan, terrain, rows):
    """Refuses a station below the first or above the last cell centres, where a run is not sampled, before anything is
    solved: for the lowest and the highest ground within 1.5 cells, on layers that thin linearly with it (btf)."""
    first = plan.dz0 or plan.top / plan.layers
    last = first * plan.stretch_ratio ** (plan.layers - 1)
    for r in rows:
        low = high = 0.0
        if terrain is not None:
            x, y = np.abs(terrain.x - r["x"]), np.abs(terrain.y - r["y"])
            near = (x <= 1.5 * plan.dx) & (y <= 1.5 * plan.dy)
            near[np.argmin(x ** 2 + y ** 2)] = True
            low, high = float(terrain.z[near].min()), float(terrain.z[near].max())
        low, high = 0.5 * first * (1.0 - low / plan.top), (plan.top - 0.5 * last) * (1.0 - high / plan.top)
        if r["height"] < low * (1.0 - 1.0e-9):
            raise LibraryError("--stations: station %s measures at %g m, below the first cell centre there (%.3g m above the "
                               "ground); use a thinner mesh.first_layer, or leave the station out"
                               % (r["station"], r["height"], low))
        if r["height"] > high * (1.0 + 1.0e-9):
            raise LibraryError("--stations: station %s measures at %g m, above the last cell centre there (%.4g m above the "
                               "ground); use a higher domain.top, or leave the station out" % (r["station"], r["height"], high))


def _step_wind(record, factor, turn):
    """The driving wind of a step: ({wind keys}, factor, turn). One wind is rounded, so that its deck reads like a hand-written
    one; the factor and the turn are then those of the rounded wind."""
    one = record["one"]
    speed = round(one["speed"] * factor, 4)
    direction = round(one["direction"] + turn, 2) % 360.0
    if speed <= 0.0:
        raise LibraryError("a driving wind of 0 m/s")
    turn = (direction - one["direction"] + 180.0) % 360.0 - 180.0
    return dict(speed=speed, direction=direction), speed / one["speed"], turn


def _build_step(record, raw, folder, out_dir, winds_dir, factor, turn, overwrite=False):
    """Write a step's case folder: (Result, step entry). ``winds_dir`` takes its rasters."""
    from steer_case import CaseError, build, validate
    if record["drive"] == "one":
        wind, factor, turn = _step_wind(record, factor, turn)
    else:
        g = record["grid"]
        x, y = (g[a + "0"] + g["cell"] * np.arange(g["n" + a]) for a in "xy")
        s = [r for r in record["stations"] if r["use"]]
        at = sites([r["x"] for r in s], [r["y"] for r in s], [complex(r["start_u"], r["start_v"]) for r in s])
        w = spread(*np.meshgrid(x, y), *at, record["distance_power"]) * _rotation(factor, turn)
        geo = grids.Georeference(record["origin"], record["zone"], record["south"])
        os.makedirs(winds_dir, exist_ok=True)
        files = hourly._write_rasters(os.path.join(winds_dir, folder), x, y, w.real, w.imag, geo)
        wind = dict(speed_grid=os.path.abspath(files[0]), direction_grid=os.path.abspath(files[1]),
                    grid_coordinates="projected", grid_north="grid")
    try:
        result = build(*validate(_named(raw, folder, out_dir, **wind)), base_dir=record["base"], overwrite=overwrite)
    except CaseError as err:
        raise hourly._case_error(err, folder)
    if result.errors:
        raise LibraryError("%s: the deck checker refuses the case:\n%s" % (folder, hourly._checker_errors(result.case_dir)))
    entry = dict(folder=folder, factor=factor, turn=turn, runs=result.runs)
    if record["drive"] == "one":
        entry.update(wind)
    return result, entry


def _rotation(factor, turn):
    """The complex multiplier of a factor and a clockwise turn in degrees, on u + i v."""
    return factor * np.exp(-1j * np.radians(turn))


def write(case_file, reports, when=None, max_gap=stations.MAX_GAP, out_dir=None, drive="spread", power=POWER, hold_out=(),
          assignments=(), overwrite=False):
    """The folder with its first step; a refusal writes nothing."""
    from steer_case import CaseError, resolve, validate
    if drive not in DRIVES:
        raise LibraryError("--drive: %r is not one of %s" % (drive, ", ".join(DRIVES)))
    if not (math.isfinite(power) and 0.0 < power <= MAX_POWER):
        raise LibraryError("--distance-power: %r is not above 0 and at most %g" % (power, MAX_POWER))
    names = {r.station for r in reports}
    for n, name in enumerate(hold_out):
        if name not in names:
            raise LibraryError("--hold-out: no station %r in the file (it has %s)" % (name, ", ".join(sorted(names))))
        if name in hold_out[:n]:
            raise LibraryError("--hold-out: station %s is given twice" % name)
    winds, left_out = stations.at_time(reports, when, max_gap)
    raw, notes = _raw(case_file, assignments)
    base = os.path.dirname(os.path.abspath(case_file))
    try:
        case, given = validate(_named(raw, "trial", base, speed=5.0, direction=240.0))
        plan = resolve(case, given, base)
        named = validate(_named(raw, (raw.get("case") or {}).get("name"), base, speed=5.0, direction=240.0))[0]["case"]
    except CaseError as err:
        raise hourly._case_error(err, case_file)
    _check_neutral(plan, case)

    f = plan.frame
    source = ("UTM zone %d%s" % (f.zone, "S" if f.south_hemisphere else "N") if f.zone is not None else
              "no domain.center_lat_lon")
    geo = grids.Georeference(f.origin, f.zone, bool(f.south_hemisphere), source, f.lat_lon)
    xs = np.array([f.x_lo + 0.5 * plan.dx, f.x_hi - 0.5 * plan.dx])
    ys = np.array([f.y_lo + 0.5 * plan.dy, f.y_hi - 0.5 * plan.dy])
    found, outside, note = stations.locate(geo, xs, ys, winds, "case")
    notes.append(note)
    left_out += outside
    rows = []
    for r, x, y, u, v in found:
        ratio = profile_ratio(plan.profile, r.height, plan.height, plan.upstream_roughness, plan.power_law_exponent)
        rows.append(dict(station=r.station, x=x, y=y, height=r.height, u=u, v=v, start_u=ratio * u, start_v=ratio * v,
                         use=r.station not in hold_out))
    used = [r for r in rows if r["use"]]
    if not used:
        raise LibraryError("--stations: no station left to start from%s"
                           % "".join("\nstation %s: %s" % pair for pair in left_out))
    if not any(r["u"] or r["v"] for r in used):
        raise LibraryError("--stations: every station is calm")
    if not all(name in [r["station"] for r in rows] for name in hold_out):
        gone = [name for name in hold_out if name not in [r["station"] for r in rows]]
        raise LibraryError("--hold-out: station %s has no wind to compare: %s" % (gone[0], dict(left_out)[gone[0]]))
    record = dict(format_version=FORMAT_VERSION, case=named["name"], base=base, drive=drive, distance_power=power,
                  time=None if when is None else when.strftime(TIME_FORMAT), height=plan.height, origin=list(geo.origin),
                  zone=geo.zone, south=geo.south, stations=rows, left_out=[list(pair) for pair in left_out], steps=[])
    if drive == "one":
        at = sites([r["x"] for r in used], [r["y"] for r in used], [complex(r["start_u"], r["start_v"]) for r in used])[2]
        mean = complex(at.mean())
        if abs(mean) < CANCEL * np.abs(at).mean():
            raise LibraryError("--drive one: the stations' winds cancel (their mean is %.2g m/s, their mean speed %.2g m/s); "
                               "one wind does not describe them" % (abs(mean), np.abs(at).mean()))
        record["one"] = dict(speed=abs(mean), direction=float(grids.direction_from(mean.real, mean.imag)))
    else:
        cell = min(plan.dx, plan.dy)
        cx, cy = hourly._centres(f.x_lo, f.x_hi, cell), hourly._centres(f.y_lo, f.y_hi, cell)
        record["grid"] = dict(x0=float(cx[0]), y0=float(cy[0]), nx=len(cx), ny=len(cy), cell=cell)

    if out_dir is None:
        root = named["output_dir"]
        root = root if os.path.isabs(root) else os.path.join(base, root)
        out_dir = os.path.join(root, "%s_stations" % named["name"])
    out_dir = os.path.abspath(out_dir)
    if os.path.exists(out_dir) and not os.path.isdir(out_dir):
        raise LibraryError("--out: %s is a file, not a folder" % out_dir)
    if os.path.isdir(out_dir) and os.listdir(out_dir) and not overwrite:
        raise LibraryError("--out: %s is there and not empty; give --overwrite to write into it" % out_dir)

    scratch = tempfile.mkdtemp()                         # the whole step once beside the folder: what is refused shows here
    try:
        trial, _ = _build_step(record, raw, step_name(0), scratch, os.path.join(scratch, WINDS), 1.0, 0.0)
        if case["terrain"]["smoothing"] == "btf" or trial.terrain is None:
            _check_heights(plan, trial.terrain, rows)
        else:
            notes.append("terrain.smoothing = %s: whether the mesh's cell centres reach the stations' heights shows only after "
                         "the first run" % case["terrain"]["smoothing"])
    except LibraryError as err:
        raise LibraryError(str(err).replace(scratch + os.sep, ""))
    finally:
        shutil.rmtree(scratch, ignore_errors=True)
    os.makedirs(out_dir, exist_ok=True)
    if os.path.lexists(os.path.join(out_dir, INDEX)):    # first: a write that stops part-way leaves no list of other steps
        os.remove(os.path.join(out_dir, INDEX))
    with open(os.path.join(out_dir, CASE), "w", encoding="utf-8") as fh:
        fh.write("# The case description of %s with its --set values; make_station_run.py writes the steps from it.\n"
                 "# wind.speed and wind.direction, or the wind grids, come from station_run.json.\n" % case_file)
        yaml.safe_dump(raw, fh, sort_keys=False, allow_unicode=True)
    result, entry = _build_step(record, raw, step_name(0), out_dir, os.path.join(out_dir, WINDS), 1.0, 0.0, overwrite)
    record["steps"].append(entry)
    _save(out_dir, record)
    return Written(out_dir, entry, left_out, notes + result.notes)


# ---- the record

def _save(folder, record):
    path = os.path.join(folder, INDEX)
    with open(path + ".part", "w", encoding="utf-8") as fh:
        json.dump(record, fh, indent=1, allow_nan=False)
        fh.write("\n")
    os.replace(path + ".part", path)


def _read(folder):
    path = os.path.join(folder, INDEX)
    if not os.path.isfile(path):
        raise LibraryError("%s: not found; make_station_run.py write makes it" % path)
    try:
        with open(path, encoding="utf-8") as fh:
            record = json.load(fh)
        if record["format_version"] != FORMAT_VERSION:
            raise LibraryError("%s: format_version %r; this tool reads %d" % (path, record["format_version"], FORMAT_VERSION))
        for key in ("case", "base", "height", "left_out", "origin", "zone", "south", "distance_power"):
            record[key]
        for st in record["stations"]:
            for key in ("x", "y", "height", "u", "v", "start_u", "start_v"):
                float(st[key])
            st["station"], st["use"]
        for step in record["steps"]:
            float(step["factor"]), float(step["turn"]), step["runs"]
        for key in {"one": ("speed", "direction"), "spread": ("x0", "y0", "nx", "ny", "cell")}[record["drive"]]:
            float(record["one" if record["drive"] == "one" else "grid"][key])
        if not any(st["use"] for st in record["stations"]):
            raise ValueError("stations")
        if [s["folder"] for s in record["steps"]] != [step_name(n) for n in range(len(record["steps"]))] or not record["steps"]:
            raise ValueError("steps")
    except (ValueError, KeyError, TypeError) as err:
        if isinstance(err, LibraryError):
            raise
        raise LibraryError("%s: not a file of make_station_run.py (%s: %s)" % (path, type(err).__name__, err))
    return record


# ---- the finished runs

def at_station(x, y, u, v, agl, st):
    """u + i v of cell fields [x, y, z] at a station: linear in the height above the ground in the four columns around it,
    then bilinear between them. Only those columns have to reach the station's height."""
    if not (x[0] <= st["x"] <= x[-1] and y[0] <= st["y"] <= y[-1]):
        raise LibraryError("station %s is outside the run's columns; write the runs again" % st["station"])
    i = min(int(np.searchsorted(x, st["x"], side="right")) - 1, len(x) - 2)
    j = min(int(np.searchsorted(y, st["y"], side="right")) - 1, len(y) - 2)
    block = np.s_[i:i + 2, j:j + 2]
    try:
        a, b = (sample.at_point(x[i:i + 2], y[j:j + 2], sample.at_heights(f[block], agl[block], [st["height"]])[0], st["x"],
                                st["y"], "--stations") for f in (u, v))
    except sample.SampleError as err:
        raise LibraryError("station %s: %s" % (st["station"], str(err).replace("--heights: ", "")))
    if not (math.isfinite(a) and math.isfinite(b)):
        raise LibraryError("station %s: the run's wind there is not finite" % st["station"])
    return complex(a, b)


def _evaluate(folder, record, entry):
    """The Step of a finished run; LibraryError when it is not finished, not steady or was written again."""
    case_dir = os.path.join(folder, entry["folder"])
    status, iterations, plt = hourly._run_of(case_dir, record["drive"] == "spread")
    _check_arguments(case_dir)
    if status not in ("steady", hourly.NO_SOLVE):
        raise LibraryError("%s after %d iterations" % (status, iterations))
    cells, hdr = plotfile.read_cells(plt, ["u", "v", "z"])
    agl = sample.heights_above_ground(cells["z"], plotfile.read_nodes(plt))
    x, y = (hdr["prob_lo"][d] + (np.arange(cells["u"].shape[d]) + 0.5) * hdr["dx"][d] for d in (0, 1))
    z = np.array([at_station(x, y, cells["u"], cells["v"], agl, st) for st in record["stations"]])
    miss = np.abs(z - _measured(record))
    use = _used(record)
    return Step(entry["folder"], entry["factor"], entry["turn"], z, _rms(miss[use]),
                _rms(miss[~use]) if not use.all() else math.nan)


def _check_arguments(case_dir):
    """Refuses a run with an argument of run.sh that can change the wind: the other steps run without it."""
    from steer_case import resume
    with open(os.path.join(case_dir, resume.RECORD), encoding="utf-8", errors="replace") as fh:
        words = fh.read().rstrip("\n").rsplit("\n", 1)[-1].split()[2:]
    for word in words:
        if "=" in word and not word.startswith(RUN_INPUTS):
            raise LibraryError("run with %s, which the other steps do not have; run it again without it (RESUME=0 ./run.sh), "
                               "or write the runs with --set steer_inputs.%s" % (word, word))


def _rms(miss):
    return math.sqrt(float((miss ** 2).mean()))


def _measured(record):
    return np.array([complex(r["u"], r["v"]) for r in record["stations"]])


def _used(record):
    return np.array([r["use"] for r in record["stations"]])


def _factor(predicted, o):
    """(factor, sum of squares) closest to o for each row of ``predicted`` (turns, stations); a factor not above 0 is 0."""
    c = np.maximum((np.conj(predicted) * o).real.sum(axis=1), 0.0) / (np.abs(predicted) ** 2).sum(axis=1)
    return c, (np.abs(c[:, None] * predicted - o) ** 2).sum(axis=1)


def next_drive(made, o):
    """(factor, turn) with the least misfit to the measured winds o, from the runs made: [(factor, turn, winds)] (the
    module's text)."""
    turns = np.array([t for _, t, _ in made])
    gains = np.array([np.asarray(z) / _rotation(c, t) for c, t, z in made])
    if not (np.abs(gains) ** 2).sum(axis=1).all():
        raise LibraryError("a run is calm at every station; there is nothing to match")
    own = _factor(gains * np.exp(-1j * np.radians(turns))[:, None], o)[1]
    best = int(np.argmin(own))
    apart = np.abs(turns - turns[best])
    others = [n for n in range(len(made)) if apart[n] > 0.5 * TURN_TOL]
    slope, reach = 0.0, FIRST_TURN
    if others:
        near = min(others, key=lambda n: apart[n])
        slope = (gains[near] - gains[best]) / (turns[near] - turns[best])
        reach = min(LATER_TURN, max(LEAST_REACH, REACH * apart[near]))
    steps = np.linspace(-reach, reach, int(round(200 * reach)) + 1)          # every 0.01 degree
    predicted = (gains[best] + steps[:, None] * slope) * np.exp(-1j * np.radians(turns[best] + steps))[:, None]
    factor, sq = _factor(predicted, o)
    n = int(np.argmin(sq))
    if not factor[n] > 0.0:
        raise LibraryError("no turn of the driving wind up to %g degrees blows along the measured winds" % reach)
    return float(factor[n]), float(turns[best] + steps[n])


def _near(made, factor, turn):
    """The runs made that the next one would repeat."""
    return [n for n, (c, t, _) in enumerate(made) if abs(t - turn) <= TURN_TOL and abs(factor / c - 1.0) <= FACTOR_TOL]


def _matching(record, steps):
    use = _used(record)
    made = [(s.factor, s.turn, s.z[use]) for s in steps]
    o = _measured(record)[use]
    factor, turn = next_drive(made, o)
    best = _best(steps)
    while True:
        near = _near(made, factor, turn)
        if not near:
            return factor, turn, False
        if min(steps[n].rms for n in near) <= best.rms + SAME_MISFIT * _rms(np.abs(o)):
            return factor, turn, True
        factor, turn = math.sqrt(factor * best.factor), 0.5 * (turn + best.turn)      # a worse run again: halfway back


def _best(steps):
    return min(steps, key=lambda s: s.rms)


def compare(folder):
    """The finished steps against the stations, with no new run."""
    record = _read(folder)
    steps, waiting = [], None
    for entry in record["steps"]:
        try:
            steps.append(_evaluate(folder, record, entry))
        except (ValueError, OSError) as err:
            waiting = "%s: %s" % (entry["folder"], err)
            break
    if not steps:
        raise LibraryError(waiting)
    return Compared(record, steps, _best(steps), None, waiting)


def match(folder, solve, max_runs=MAX_RUNS, say=lambda step, record: None):
    """Run the steps that are not finished, and new ones until the driving wind settles or max_runs are made. ``solve``
    None writes the next step and stops there (Compared.waiting names it). ``say`` gets each finished Step."""
    if isinstance(max_runs, bool) or not isinstance(max_runs, int) or not 1 <= max_runs <= MAX_RUNS_LIMIT:
        raise LibraryError("--max-runs: %r is not a whole number from 1 to %d" % (max_runs, MAX_RUNS_LIMIT))
    record = _read(folder)
    try:
        with open(os.path.join(folder, CASE), encoding="utf-8") as fh:
            raw = yaml.safe_load(fh)
        dict(raw["wind"])
    except (yaml.YAMLError, KeyError, TypeError, ValueError) as err:
        raise LibraryError("%s: not a file of make_station_run.py (%s)" % (os.path.join(folder, CASE), err))
    steps = []
    while True:
        entry = record["steps"][len(steps)]
        case_dir = os.path.join(folder, entry["folder"])
        try:
            step = _evaluate(folder, record, entry)
        except (ValueError, OSError) as first:
            if solve is None:
                return Compared(record, steps, _best(steps) if steps else None, False, "%s: %s" % (entry["folder"], first))
            if len(steps) >= max_runs:
                return Compared(record, steps, _best(steps), False, None)
            if not solve(case_dir, entry["runs"]):
                raise LibraryError("%s: the run did not end well; see its log.txt" % entry["folder"])
            try:
                step = _evaluate(folder, record, entry)
            except (ValueError, OSError) as err:
                raise LibraryError("%s: %s" % (entry["folder"], err))
        steps.append(step)
        say(step, record)
        if len(steps) < len(record["steps"]):
            continue
        factor, turn, settled = _matching(record, steps)
        if settled or len(steps) >= max_runs:
            return Compared(record, steps, _best(steps), settled, None)
        _, new = _build_step(record, raw, step_name(len(steps)), folder, os.path.join(folder, WINDS), factor, turn, True)
        record["steps"].append(new)
        _save(folder, record)


def driving_wind(record, step):
    """The step's driving wind in words."""
    if record["drive"] == "one":
        one = record["one"]
        return "%.4g m/s from %.2f degrees" % (one["speed"] * step.factor, (one["direction"] + step.turn) % 360.0)
    return "the stations' wind times %.4g, turned %+.2f degrees" % (step.factor, step.turn)


def table(record, step):
    """Rows of COLUMNS, one per station: m/s, degrees from grid north; misfit is the length of the vector difference."""
    rows = []
    for r, z in zip(record["stations"], step.z):
        o = complex(r["u"], r["v"])
        rows.append([r["station"], "used" if r["use"] else "held out", r["x"], r["y"], r["height"], abs(o),
                     float(grids.direction_from(o.real, o.imag)), abs(z), float(grids.direction_from(z.real, z.imag)),
                     abs(z - o)])
    return rows
