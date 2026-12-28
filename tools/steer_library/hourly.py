"""One STEER run per forecast hour, each started from the hour's 10 m wind over the domain (wind.speed_grid,
steer_case/wind_grid.py), and one .atm file of the runs.

    done = write(case_file, request, out_dir=None, assignments=(), overwrite=False, skip=False)
    got = collect(folder, height, skip=False, scale=True)

write makes, from a case description (its wind is replaced) and the model's hours,

    OUT/hour_<HHH>/             a case folder of make_steer_case.py for each hour
    OUT/winds/                  hour_<HHH>_speed.asc and _direction.asc, m/s and degrees from grid north, at 10 m, and
                                hour_<HHH>_points.npz, the model's own points in the domain
    OUT/run.sh                  runs the hours one after the other
    OUT/forecast.json           the model, the cycle and the hours

Everything that can be refused is, before the first of them is written: the case with a uniform wind before the hours are
read, then each hour's wind.

collect reads the runs and gives, for each hour, the fields at a height and what the run made of the model's wind: the rms
difference between the model's points and the run's mean over their cells, at 10 m. With ``scale`` it then multiplies the
hour's wind by the one factor that brings those means closest to the points. The run is neutral and driven by its inflow, so
the scaled wind is that of a run whose inflow was multiplied by the factor.
"""
import collections
import copy
import datetime
import json
import math
import os
import re
import shutil
import tempfile

import numpy as np

from . import forecast, grids, index, plotfile, sample
from .index import LibraryError
from .localtime import local

FORMAT_VERSION = 1
INDEX, WINDS = "forecast.json", "winds"
HEIGHT = 10.0                            # m: the models' wind
FINER = 8                                # raster cells per spacing of the model (never finer than the case's cells)
NO_SOLVE = "no solve"                    # steady.stage = none: the mass-consistent adjustment alone
FAR = 1.5                                # a factor above this, or below its inverse, is noted
ALONG = 0.5                              # least cosine between the run's winds and the model's, over all points
REPLACED = ("speed", "direction", "directions", "direction_north")
REFUSED = ("speed_grid", "direction_grid", "grid_units", "grid_coordinates", "grid_north")
COLUMNS = ["valid_utc", "local_time", "forecast_hour", "status", "iterations", "points", "model_speed",
           "model_vector_speed", "model_direction", "run_vector_speed", "run_direction", "rms_misfit", "factor", "rms_scaled"]

Written = collections.namedtuple("Written", "folder hours skipped notes")
Hour = collections.namedtuple("Hour", "label lead valid status iterations fields row")
Collected = collections.namedtuple("Collected", "index x y folder hours skipped")


def label(lead):
    """hour_006, or hour_006h30 for an output between two hours."""
    minutes = int(round(60.0 * lead))
    return "hour_%03d" % (minutes // 60) + ("h%02d" % (minutes % 60) if minutes % 60 else "")


def _case_error(err, where):
    return LibraryError("; ".join("%s: %s" % (where, p) for p in err.problems))


def _raw(case_file, assignments):
    """The case description with the assignments, its wind section ready for grids; and notes."""
    from steer_case import CaseError, apply_override, load_yaml, quantity
    try:
        raw = load_yaml(case_file)
        for text in assignments:
            apply_override(raw, text)
    except CaseError as err:
        raise _case_error(err, case_file)
    for section in ("case", "wind"):
        if not isinstance(raw.get(section) or {}, dict):
            raise LibraryError("%s: %s: must be a section of keys, not %r" % (case_file, section, raw[section]))
    wind = dict(raw.get("wind") or {})
    given = [k for k in REFUSED if wind.get(k) is not None]
    if given:
        raise LibraryError("wind.%s: the model gives the wind; leave it out" % given[0])
    if wind.get("height_above") not in (None, "ground"):
        raise LibraryError("wind.height_above = %s: not with hourly runs (the model's 10 m wind is taken above the ground); "
                           "leave it out" % wind["height_above"])
    if raw.get("nests"):
        raise LibraryError("%s: nests: not with hourly runs (collect reads one mesh)" % case_file)
    if isinstance(raw.get("terrain"), dict) and raw["terrain"].get("smooth_retries"):
        raise LibraryError("%s: terrain.smooth_retries: not with hourly runs (the hours would stand on different ground)"
                           % case_file)
    height = wind.setdefault("height", HEIGHT)
    if isinstance(height, str):                                 # '10 m': a number with a unit
        height = quantity.value(height, "m") or height
        wind["height"] = HEIGHT if isinstance(height, float) and abs(height - HEIGHT) <= 1.0e-9 else height
    if isinstance(height, bool) or not isinstance(height, (int, float)) or abs(height - HEIGHT) > 1.0e-9:
        raise LibraryError("%s: wind.height = %s: the models give the wind at 10 m; set 10 or leave it out"
                           % (case_file, height))
    dropped = ["wind." + k for k in REPLACED if wind.pop(k, None) is not None]
    raw["wind"] = wind
    return raw, ["%s of the case file %s not used: the model gives the wind"
                 % (", ".join(dropped), "is" if len(dropped) == 1 else "are")] if dropped else []


def _checker_errors(case_dir):
    """The deck checker's errors on the terrain run, from case_summary.txt."""
    with open(os.path.join(case_dir, "case_summary.txt"), encoding="utf-8") as fh:
        lines = [line.strip() for line in fh]
    return "\n".join("%s: %s" % (line, after) for line, after in zip(lines, lines[1:]) if line.startswith("[ERROR]"))


def _with(raw, name, out_dir, speed, direction):
    out = copy.deepcopy(raw)
    out["case"] = dict(out.get("case") or {}, name=name, output_dir=os.path.abspath(out_dir))
    out["wind"].update(speed_grid=os.path.abspath(speed), direction_grid=os.path.abspath(direction))
    return out


def _write_rasters(stem, x, y, u, v, geo):
    """The two rasters of u, v [y, x] at the centres x, y (case frame): their paths."""
    speed = np.hypot(u, v)
    direction = np.where(speed > 0.0, np.mod(np.degrees(np.arctan2(-u, -v)), 360.0), 0.0)
    out = []
    for end, field in (("speed", speed), ("direction", direction)):
        out.append(grids.write_grid("%s_%s.asc" % (stem, end), x, y, field.T, geo)[0])
    return out


def _centres(low, high, cell):
    """Even centres from low on, to high or just past it."""
    return low + cell * np.arange(int(math.ceil((high - low) / cell - 1.0e-9)) + 1)


def write(case_file, request, out_dir=None, assignments=(), overwrite=False, skip=False):
    """The folder of runs; skip leaves out the hours whose wind the case tool refuses."""
    from steer_case import CaseError, build, resolve, validate, wind_grid
    raw, notes = _raw(case_file, assignments)
    base = os.path.dirname(os.path.abspath(case_file))
    scratch = tempfile.mkdtemp()
    try:
        # the case under a uniform wind: what is wrong with it shows before a download
        try:
            case, _ = validate(_with(raw, "trial", scratch, "speed.asc", "direction.asc"))
            named = validate(raw)[0]["case"]
            from steer_case.plan import _resolve_domain, _resolve_mesh, Plan
            problems, plan = [], Plan()
            frame = _resolve_domain(case, set(), problems)
            if frame is None or problems:
                raise CaseError(problems)
            _resolve_mesh(case, frame, problems, plan)
        except CaseError as err:
            raise _case_error(err, case_file)
        if frame.zone is None:
            raise LibraryError("%s: domain.center_lat_lon: needed, as the model's points are in latitude and longitude"
                               % case_file)
        geo = grids.Georeference(frame.origin, frame.zone, bool(frame.south_hemisphere))
        far = max(plan.dx * plan.nx, plan.dy * plan.ny)
        ends = np.array([-far, far])
        files = _write_rasters(os.path.join(scratch, "trial"), 0.5 * (frame.x_lo + frame.x_hi) + ends,
                               0.5 * (frame.y_lo + frame.y_hi) + ends, np.full((2, 2), 6.0), np.full((2, 2), 6.0), geo)
        try:
            trial = build(*validate(_with(raw, "trial", scratch, *files)), base_dir=base)
        except CaseError as err:
            raise _case_error(err, case_file)
        if trial.errors:
            raise LibraryError("%s: the deck checker refuses the case:\n%s" % (case_file, _checker_errors(trial.case_dir)))
        notes += [n for n in trial.notes if not n.startswith("wind grids")]
        if out_dir is None:
            root = named["output_dir"]
            root = root if os.path.isabs(root) else os.path.join(base, root)
            out_dir = os.path.join(root, "%s_%s" % (named["name"], request.tag()))
        out_dir = os.path.abspath(out_dir)
        if os.path.exists(out_dir) and not os.path.isdir(out_dir):
            raise LibraryError("--out: %s is a file, not a folder" % out_dir)
        if os.path.isdir(out_dir) and os.listdir(out_dir) and not overwrite:
            raise LibraryError("--out: %s is there and not empty; give --overwrite to write into it" % out_dir)

        place = forecast.Place(np.array([frame.x_lo, frame.x_hi]), np.array([frame.y_lo, frame.y_hi]), geo)
        ready, skipped = [], []
        for hour in request.load(place.site, place.reach + 2.0 * max(plan.dx, plan.dy)):
            name = label(hour.lead)
            try:
                points = place.points(hour)
                cell = max(min(plan.dx, plan.dy), 2.0 * max(points[0].half) / FINER)
                cx, cy = _centres(frame.x_lo, frame.x_hi, cell), _centres(frame.y_lo, frame.y_hi, cell)
                u, v = place.wind_on(hour, *np.meshgrid(cx, cy), cell)
                files = _write_rasters(os.path.join(scratch, name), cx, cy, u, v, geo)
                case, given = validate(_with(raw, name, scratch, *files))
                wind_grid.prepare(resolve(case, given, base), case)
            except CaseError as err:
                skipped.append((hour, "; ".join(p.replace(scratch + os.sep, "") for p in err.problems)))
                continue
            except LibraryError as err:
                skipped.append((hour, str(err)))
                continue
            ready.append((name, hour, points, files))
        if skipped and (not skip or not ready):
            raise LibraryError("%s%s" % ("\n".join("forecast hour %g (%s UTC): %s" % (h.lead, h.valid.strftime(forecast.TIME),
                                                                                why) for h, why in skipped),
                                         "\nno hour is left" if not ready else
                                         "\n--skip-refused leaves out such hours; or choose other --hours"))

        winds = os.path.join(out_dir, WINDS)
        blocked = [n for n in [WINDS] + [r[0] for r in ready] if os.path.lexists(os.path.join(out_dir, n))
                   and not os.path.isdir(os.path.join(out_dir, n))]
        if blocked:
            raise LibraryError("--out: %s is not a folder" % os.path.join(out_dir, blocked[0]))
        os.makedirs(winds, exist_ok=True)
        for old in (INDEX, "run.sh"):                    # first: a write that stops part-way leaves no list of other hours
            if os.path.lexists(os.path.join(out_dir, old)):
                os.remove(os.path.join(out_dir, old))
        left = sorted(n for n in os.listdir(out_dir) if re.fullmatch(r"hour_\d{3,}(h\d\d)?", n)
                      and n not in [r[0] for r in ready])
        if left:
            notes.append("--overwrite: %s of an earlier write stay in the folder and are not used" % ", ".join(left))
        entries = []
        for name, hour, points, files in ready:
            kept = []
            for path in files:
                for end in (path, os.path.splitext(path)[0] + ".prj"):
                    shutil.copyfile(end, os.path.join(winds, os.path.basename(end)))
                kept.append(os.path.join(winds, os.path.basename(path)))
            np.savez(os.path.join(winds, name + "_points.npz"),
                     points=np.array([[p.x, p.y, p.u, p.v, p.half[0], p.half[1]] for p in points]))
            try:
                result = build(*validate(_with(raw, name, out_dir, *kept)), base_dir=base, overwrite=overwrite)
            except CaseError as err:
                raise _case_error(err, name)
            if result.errors:
                raise LibraryError("%s: the deck checker found %d error(s); see %s"
                                   % (name, result.errors, os.path.join(result.case_dir, "case_summary.txt")))
            wind_notes = [n for n in result.notes if n.startswith("wind grids")]
            entries.append(dict(folder=name, forecast_hour=hour.lead, valid_utc=hour.valid.strftime(forecast.TIME),
                                notes=wind_notes))
        record = dict(format_version=FORMAT_VERSION, case=named["name"], model=request.model, title=request.title,
                      cycle_utc=request.cycle.strftime(forecast.TIME), tag=request.tag(), hours=entries,
                      left_out=[dict(forecast_hour=h.lead, valid_utc=h.valid.strftime(forecast.TIME), why=why)
                                for h, why in skipped])
        with open(os.path.join(out_dir, "run.sh"), "w", encoding="utf-8") as fh:
            fh.write(_script([e["folder"] for e in entries]))
        os.chmod(os.path.join(out_dir, "run.sh"), 0o755)
        path = os.path.join(out_dir, INDEX)
        with open(path + ".part", "w", encoding="utf-8") as fh:
            json.dump(record, fh, indent=1, allow_nan=False)
            fh.write("\n")
        os.replace(path + ".part", path)
    finally:
        shutil.rmtree(scratch, ignore_errors=True)
    return Written(out_dir, entries, record["left_out"], notes)


def _script(folders):
    return """#!/bin/bash
# Runs the forecast hours written by tools/make_forecast_runs.py, one after the other.
#   ./run.sh [key=value ...]     more STEER inputs for every hour
#   STEER=... MPI=... RESUME=0|1 ./run.sh     as for the run.sh of one hour: a steady hour is skipped (RESUME=0 runs it)
# An hour that stops with an error does not stop the others; the exit status is then 1.
set -uo pipefail
cd "$(dirname "$0")"
failed=""
for hour in %s; do
  echo "run.sh: $hour"
  "./$hour/run.sh" "$@" || failed="$failed $hour"
done
[ -z "$failed" ] || { echo "run.sh: these hours stopped with an error:$failed" >&2; exit 1; }
""" % " ".join(folders)


def _read_index(folder):
    path = os.path.join(folder, INDEX)
    if not os.path.isfile(path):
        raise LibraryError("%s: not found; make_forecast_runs.py write makes it" % path)
    try:
        with open(path, encoding="utf-8") as fh:
            record = json.load(fh)
        if record["format_version"] != FORMAT_VERSION:
            raise LibraryError("%s: format_version %r; this tool reads %d" % (path, record["format_version"], FORMAT_VERSION))
        for e in record["hours"]:
            e["valid"] = datetime.datetime.strptime(e["valid_utc"], forecast.TIME)
            if e["folder"] != label(e["forecast_hour"]):
                raise ValueError("folder %r" % e["folder"])
        for key in ("case", "title", "cycle_utc", "tag", "left_out"):
            record[key]
    except (ValueError, KeyError, TypeError) as err:
        if isinstance(err, LibraryError):
            raise
        raise LibraryError("%s: not a file of make_forecast_runs.py (%s: %s)" % (path, type(err).__name__, err))
    return record


def _run_of(folder, wind_grid=True):
    """(status, iterations, plotfile) of a run, with wind grids or one wind; refuses one that did not finish, or whose case
    was written again since."""
    from steer_case import resume
    run = {"dir": ".", "column": False, "wind_grid": wind_grid, "patches": []}
    try:
        with open(os.path.join(folder, resume.RECORD), "rb") as fh:
            ran = fh.read()
        now = resume.record_bytes(folder, run, ())
    except OSError:
        raise LibraryError("not run yet (./run.sh runs it)")
    if not ran.startswith(now.rstrip(b"\n")):
        raise LibraryError("written again since it was run (./run.sh runs it)")
    if index.deck_value(os.path.join(folder, "inputs"), "steady.stage") == "none":
        return NO_SOLVE, 0, _adjusted(folder)
    status, iterations, _, plt = index.read_log(folder)
    return status, iterations, plt


def _adjusted(folder):
    """The plotfile of a run without a solve (steady.stage = none), which has no verdict: the one its log names, once the
    run has ended."""
    prefix, found, ended = index.deck_value(os.path.join(folder, "inputs"), "io.plot_file", "plt"), None, False
    path = os.path.join(folder, "log.txt")
    if os.path.isfile(path):
        with open(path, encoding="utf-8", errors="replace") as fh:
            for line in fh:
                words = line.split()
                if words[:2] == ["steer:", "wrote"] and re.fullmatch(re.escape(prefix) + r"\d+", words[2]):
                    found = os.path.join(folder, words[2])
                ended = line.startswith("AMReX (") and line.rstrip().endswith("finalized")
    if found is None or not ended or not os.path.isfile(os.path.join(found, "Header")):
        raise LibraryError("%s: the run did not finish, or wrote no plotfile" % path)
    return found


class _Columns:
    """What grids.py needs of a library: the columns x and y, and the folder whose parent has case_resolved.yaml."""

    def __init__(self, x, y, case_dir):
        self.x, self.y, self.folder = x, y, os.path.join(case_dir, "run")


def _check_scales(folder):
    """Refuses an hour whose wind does not scale with its inflow: steer_inputs, or an argument of run.sh, can add a force
    that does not. STEER's gravity is not 0 when a deck leaves it out; only a run without a solve may do so."""
    from steer_case import resume
    with open(os.path.join(folder, resume.RECORD), encoding="utf-8", errors="replace") as fh:
        words = fh.read().rstrip("\n").rsplit("\n", 1)[-1].split()[2:]
    given, key = {}, None
    for word in words:                                        # key=value ..., where a value may have spaces
        if "=" in word:
            key, word = word.split("=", 1)
            given[key] = []
        if key is not None:
            given[key].append(word)

    def value(key, default):
        return " ".join(given[key]) if key in given else index.deck_value(os.path.join(folder, "inputs"), key, default)

    solve = value("steady.stage", "simplec") != "none"
    for key, default, neutral in (("abl.theta", "neutral", "neutral"), ("abl.drive", "inflow_only", "inflow_only"),
                                  ("forcing.gravity", "9.81" if solve else "0", "0"), ("forcing.coriolis", "0", "0"),
                                  ("forcing.geostrophic", "0", "0"), ("forcing.pressure_gradient", "0", "0"),
                                  ("forcing.pressure_gradient_file", "none", "none")):
        got = value(key, default)
        if got != neutral and not (neutral == "0" and _zero(got)):
            raise LibraryError("run with %s = %s; its wind does not scale with the inflow, so it has no factor (--no-scale "
                               "takes the run as it is)" % (key, got))


def _zero(text):
    try:
        return all(float(word) == 0.0 for word in text.split())
    except ValueError:
        return False


def _factor(o, got):
    """The factor on the run's winds ``got`` (points, 2) with the least rms difference from the model's ``o``."""
    along, size = float((o * got).sum()), math.sqrt(float((o * o).sum()) * float((got * got).sum()))
    if not along > ALONG * size:
        raise LibraryError("the run's wind is calm or more than about 60 degrees from the model's, so it has no factor "
                           "(--no-scale takes the run as it is)")
    return along / float((got * got).sum())


def _misfit(points, columns, field, scale):
    """(points, model's mean speed, vector speed, direction, the run's vector speed and direction, rms, the factor, the rms
    with it) at 10 m; the run's wind is its mean over each point's cell. Without ``scale`` the factor is 1."""
    o = points[:, 2:4]
    got = np.array([forecast.cell_mean(columns, field, forecast.Point("", p[0], p[1], HEIGHT, p[2], p[3], (p[4], p[5])))
                    for p in points])
    (mu, mv), (ru, rv) = o.mean(axis=0), got.mean(axis=0)
    factor = _factor(o, got) if scale else 1.0
    rms = [math.sqrt(((f * got - o) ** 2).sum() / len(o)) for f in (1.0, factor)]
    return [len(o), float(np.hypot(o[:, 0], o[:, 1]).mean()), math.hypot(mu, mv), float(grids.direction_from(mu, mv)),
            math.hypot(ru, rv), float(grids.direction_from(ru, rv)), rms[0], factor, rms[1]]


def collect(folder, height, skip=False, scale=True):
    """The runs of ``folder`` at ``height`` (m above the ground), each times its factor with ``scale``: Collected. An hour
    that is not finished, not steady or has no factor is refused, or with ``skip`` left out."""
    record = _read_index(folder)
    hours, skipped, first = [], [], None
    for e in record["hours"]:
        case_dir = os.path.join(folder, e["folder"])
        try:
            status, iterations, plt = _run_of(case_dir)
            if status not in ("steady", NO_SOLVE):
                raise LibraryError("%s after %d iterations" % (status, iterations))
            if scale:
                _check_scales(case_dir)
            cells, hdr = plotfile.read_cells(plt, ["u", "v", "z"])
            agl = sample.heights_above_ground(cells["z"], plotfile.read_nodes(plt))
        except (ValueError, OSError) as err:                      # LibraryError and the plotfile reader's
            skipped.append((e, str(err)))
            continue
        heights = [HEIGHT] if height is None else [height] + [HEIGHT] * (height != HEIGHT)
        try:
            u, v = (sample.at_heights(cells[f], agl, heights) for f in ("u", "v"))
        except sample.SampleError as err:                         # the mesh: the same for every hour
            raise LibraryError(str(err).replace("--heights", "--height"))
        if not (np.isfinite(u).all() and np.isfinite(v).all()):
            raise LibraryError("%s: a sampled field is not finite" % plt)
        x, y = (hdr["prob_lo"][d] + (np.arange(cells["u"].shape[d]) + 0.5) * hdr["dx"][d] for d in (0, 1))
        if first is None:
            first = (_Columns(x, y, case_dir), e["folder"])
        elif len(x) != len(first[0].x) or len(y) != len(first[0].y) or max(np.abs(x - first[0].x).max(),
                                                                       np.abs(y - first[0].y).max()) > index.GRID_TOL:
            raise LibraryError("%s: its mesh is not that of %s; write the hours again" % (e["folder"], first[1]))
        with np.load(os.path.join(folder, WINDS, e["folder"] + "_points.npz")) as data:
            points = data["points"]
        try:
            row = _misfit(points, first[0], dict(u=u[-1], v=v[-1]), scale)
        except LibraryError as err:
            skipped.append((e, str(err)))
            continue
        u, v = row[-2] * u[0], row[-2] * v[0]
        hours.append(Hour(e["folder"], e["forecast_hour"], e["valid"], status, iterations,
                          dict(speed=np.hypot(u, v), u=u, v=v), row))
    if skipped and (not skip or not hours):
        raise LibraryError("%s%s" % ("\n".join("%s: %s" % (e["folder"], why) for e, why in skipped),
                                     "\nno hour is left" if not hours else "\n--skip-refused leaves out such hours"))
    return Collected(record, first[0].x, first[0].y, first[0].folder, hours, skipped)


def table(hours, zone):
    """Lines of COLUMNS; the local times are on the clock of zone (localtime.py)."""
    return [[h.valid.strftime(forecast.TIME), local(h.valid, zone).strftime(forecast.TIME), h.lead, h.status, h.iterations]
            + h.row for h in hours]


def export(got, out_dir, prefix, units, height, zone, prj=None, cloud=None):
    """One .atm of the hours in ``out_dir`` and the grids it names: (files, georeference, note)."""
    from . import atm
    keyword = atm.units_keyword(units, height)
    atm.check_names(prefix)
    grids.read_prj(prj)
    files, rows, geo, note = [], [], None, ""
    clouds = ()
    for h in got.hours:
        made, geo, note = grids.export_grids(got, out_dir, "%s_%s" % (prefix, h.label), h.fields, ("speed", "u", "v"),
                                             units=units, prj=prj)
        files += made
        rows.append((local(h.valid, zone), made[0], [f for f in made if f.endswith("_ang.asc")][0]))
    if cloud is not None:
        made = atm.write_cloud_grid(got, os.path.join(out_dir, prefix + "_cld.asc"), cloud, prj)
        files += made
        clouds = (made[0],)
    files += atm.write_atm(os.path.join(out_dir, prefix + ".atm"), keyword, [r + clouds for r in rows])
    return files, geo, note
