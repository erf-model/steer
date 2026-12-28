"""From the settings of a project to its case folder (no Qt): the downloads, the files in data/ and make_steer_case's
build into run/.

    ground = terrain(settings, data_dir, ...)       the elevations on the map's grid (the map before a run)
    prepared = prepare(project, ...)                 data/, case.yaml and run/; raises PrepareError with the reasons
"""
import contextlib
import datetime
import json
import math
import os
import re
import shutil
import threading

import numpy as np
import yaml

from steer_case import CaseError, build, dem, fetch, geo, gryning, nlcd, validate, wind
from steer_case import terrain as terrain_mod
from steer_case.builder import Builder
from steer_case.plan import MARGIN_CELLS, _resolve_domain, resolve

from . import clock, windfile
from . import settings as settings_mod

MAP_POINTS = 161                    # of the map's grid, each way
MAP_PER_DOMAIN = 1.45               # the map's width over the longer side of the domain
MOST_RELIEF = 6000.0                # m
GROUND = (-12000.0, 9000.0)         # m: the elevations a file may hold (the tiles hold the sea floor)
HEADER = "# A STEER case description, written by the STEER window (tools/steer_gui.py) from steer_project.json.\n"
OUTPUT = re.compile(r"(fast_)?(plt|chk|turb)\d+(\.old\.\d+)?$|plt_level\d+_\d+(\.old\.\d+)?$")

# the words of the case tool that the window's user has not seen, and what stands for them here
_PLAIN = (
    (re.compile(r"^terrain download: "), ""),
    (re.compile(r"^https?://\S+: .*", re.S), "The elevation data did not download. Check the internet connection, or use "
                                             "your own elevation file"),
    (re.compile(r"^land cover: "), "Land cover: "),
    (re.compile(r"^elevation file = .* does not cover the domain on the ([^;]+).*"),
     r"The elevation file does not reach the whole site. It ends short on the \1"),
    (re.compile(r"^(roughness map|tree height file) = .* does not cover the domain on the ([^;]+).*"),
     r"The \1 does not reach the whole site. It ends short on the \2"),
)


class PrepareError(Exception):
    """The project cannot be prepared; ``problems`` holds the reasons in plain words."""

    def __init__(self, problems):
        self.problems = [problems] if isinstance(problems, str) else list(problems)
        super().__init__("\n".join(self.problems))


TKE_FLOOR = 1.0e-6                  # m2/s2: model.tke_floor's default


class Cancelled(Exception):
    """The user pressed Stop."""


class Ground:
    """Elevations (m above sea level; NaN beyond the data) at x, y (m east and north of the site): z[j, i]."""

    def __init__(self, x, y, z):
        self.x, self.y, self.z = x, y, z


class Prepared:
    def __init__(self, result, relief, notes):
        self.result, self.relief, self.notes = result, relief, notes


def _frame(s):
    """The builder's frame of the settings' domain, and its margin (m)."""
    size = settings_mod.domain_size(s)
    case, given = validate({"case": {"name": "run"},
                            "domain": {"center_lat_lon": [float(s["lat"]), float(s["lon"])],
                                       "half_width": [0.5 * side for side in size], "top": settings_mod.LEAST_TOP},
                            "mesh": {"preset": s["detail"]}, "surface": {"roughness": 0.1},
                            "wind": {"speed": 8.0, "height": 10.0, "direction": 0.0}})
    problems = []
    frame = _resolve_domain(case, given, problems)
    if problems:
        raise CaseError(problems)
    return frame, MARGIN_CELLS * settings_mod.spacing(s, s["detail"])


def _square(s):
    """The settings with the square area that holds theirs: the map and the download show the same ground around it when
    only the shorter side changes."""
    longer = max(s["width_km"], s["length_km"], key=float)
    return dict(s, width_km=longer, length_km=longer)


_LOCKS, _LOCKS_LOCK = {}, threading.Lock()


def _lock(data_dir):
    """One lock per data folder: the map's download and a run's preparation write and read the same files, also when the
    answer of the first is no longer wanted."""
    with _LOCKS_LOCK:
        return _LOCKS.setdefault(os.path.abspath(data_dir), threading.Lock())


@contextlib.contextmanager
def _held(data_dir, cancelled=None, part=""):
    """The files of a data folder, once whoever has them is done; Cancelled when ``cancelled()`` says so while waiting.
    The land cover and the roughness (``part`` "ground") are apart from the elevation: a slow server of the one does not
    keep the other waiting."""
    lock = _lock(os.path.join(data_dir, part))
    while not lock.acquire(timeout=0.1):
        if cancelled is not None and cancelled():
            raise Cancelled()
    try:
        if cancelled is not None and cancelled():
            raise Cancelled()
        yield
    finally:
        lock.release()


def _saved_box(path):
    """The box recorded beside a finished download, or None."""
    try:
        with open(path + ".json", encoding="utf-8") as handle:
            box = json.load(handle)["box"]
        return box if os.path.isfile(path) else None
    except (OSError, ValueError, KeyError, TypeError):
        return None


def _save_box(path, box):
    with open(path + ".json", "w", encoding="utf-8") as out:
        json.dump({"box": list(box)}, out)


def _forget_box(path):
    if os.path.isfile(path + ".json"):
        os.remove(path + ".json")


def terrain_file(s, data_dir, cache=None, opener=None, progress=None):
    """The elevation file of the settings: the user's own, or the download of the domain and the map around it."""
    if s["terrain_file"]:
        return s["terrain_file"]
    square = _square(s)
    frame, margin = _frame(dict(square, detail="coarse"))            # one box for every detail
    box = dem.box_for_frame(frame, max(margin, 0.5 * (MAP_PER_DOMAIN - 1.0) * settings_mod.mean_width(square)))
    out = os.path.join(data_dir, "terrain.asc")
    if _saved_box(out) != list(box):
        _forget_box(out)
        done = dem.download(box, out, cache or dem.default_cache_dir(), opener=opener, progress=progress,
                            date=datetime.date.today().isoformat())
        if done.voids:
            raise CaseError("the elevation data have %d gaps here; use your own elevation file" % done.voids)
        _save_box(out, box)
    return out


def map_ground(s, path):
    """The Ground of an elevation file on the map's grid."""
    frame, _ = _frame(s)
    raster = terrain_mod.read_raster(path, terrain_mod.guess_format(path, "elevation file"), "elevation file")
    half = 0.5 * MAP_PER_DOMAIN * settings_mod.mean_width(_square(s))
    x = np.linspace(-half, half, MAP_POINTS)
    gx, gy = np.meshgrid(x, x)
    px, py = gx + frame.origin[0], gy + frame.origin[1]
    if raster.is_geographic():
        lat, lon = geo.utm_to_latlon(px, py, frame.zone, frame.south_hemisphere)
        px, py = lon, lat
    z = _bilinear(raster.x, raster.y, raster.values, px, py)
    if not np.any(np.isfinite(z)):
        raise CaseError("the elevation file holds no data at this site")
    low, high = float(np.nanmin(z)), float(np.nanmax(z))
    if low < GROUND[0] or high > GROUND[1]:
        raise CaseError("the elevation file holds heights from %.4g to %.4g m here; they must be between %g and %g m. A value "
                        "that stands for no data must be named in the file" % (low, high, GROUND[0], GROUND[1]))
    return Ground(x, x, z)


def terrain(s, data_dir, cache=None, opener=None, progress=None, cancelled=None):
    """The Ground of the settings' site. Only the checks of the place, the area and the elevation file have to pass.
    ``cancelled()``: asked when the files are free, so that a map nobody waits for any more is not fetched."""
    problems = settings_mod.check_site(s)
    bad = [problems[k] for k in ("place", "width_km", "length_km", "terrain_file") if k in problems]
    if bad:
        raise PrepareError(bad)
    try:
        with _held(data_dir, cancelled):
            os.makedirs(data_dir, exist_ok=True)
            return map_ground(s, terrain_file(s, data_dir, cache, opener, progress))
    except CaseError as err:
        raise PrepareError([plain(p) for p in err.problems]) from None
    except OSError as err:
        raise PrepareError(_disk(err)) from None


def _bilinear(x, y, values, px, py):
    """values[j, i] at (px, py); NaN outside the outermost points."""
    if len(x) < 2 or len(y) < 2:
        raise CaseError("the elevation file has fewer than 2 points one way")
    inside = (px >= x[0]) & (px <= x[-1]) & (py >= y[0]) & (py <= y[-1])
    i = np.clip(np.searchsorted(x, px, side="right") - 1, 0, len(x) - 2)
    j = np.clip(np.searchsorted(y, py, side="right") - 1, 0, len(y) - 2)
    tx, ty = (px - x[i]) / (x[i + 1] - x[i]), (py - y[j]) / (y[j + 1] - y[j])
    out = ((1 - tx) * (1 - ty) * values[j, i] + tx * (1 - ty) * values[j, i + 1]
           + (1 - tx) * ty * values[j + 1, i] + tx * ty * values[j + 1, i + 1])
    return np.where(inside, out, np.nan)


def rim_level(s, path):
    """The elevation (m, the file's datum) of the domain's flat rim: the mean ground outside the area on the sides the wind
    enters, each side by the share of the wind that crosses it. The wind then comes to the area without a step down
    from, or up to, a rim at the height of the hills inside."""
    frame, margin = _frame(s)
    ground = terrain_mod.prepare(path, "auto", "auto", frame, margin, None, "none", 0.0, 0.0, "lowest", key="elevation file")
    turn, areas, sizes = math.radians(settings_mod.arriving_direction(s)), settings_mod.area(s), settings_mod.domain_size(s)
    total = weight = 0.0
    for along, share, area, size in zip((ground.x, ground.y), (math.sin(turn), math.cos(turn)), areas, sizes):
        if abs(share) > 1.0e-6:
            upwind = along * math.copysign(1.0, share)
            total += abs(share) * float(np.mean(ground.z[(upwind > 0.5 * area) & (upwind <= 0.5 * size)]))
            weight += abs(share)
    return float("%.7g" % (total / weight))


def relief(s, path, rim):
    """(highest less lowest ground, the flat rim's height over the lowest) (m) of the domain as the builder prepares it."""
    frame, margin = _frame(s)
    width = settings_mod.mean_width(s)
    ground = terrain_mod.prepare(path, "auto", "auto", frame, margin, None, "lowest",
                                 settings_mod.FLAT_RIM * width, settings_mod.SLOPE_RIM * width, rim,
                                 key="elevation file")
    if ground.relief > MOST_RELIEF:
        raise CaseError("the ground rises %.0f m over the site; at most %.0f m is accepted. Check that the elevation file "
                        "is in metres" % (ground.relief, MOST_RELIEF))
    edge = int(np.argmax(np.abs(ground.x)))                # a point of the flat rim
    return ground.relief, float(ground.z[edge] - ground.z.min())


def land_cover_file(s, data_dir, opener=None):
    """The NLCD classes of the domain and of the ground upwind that sets the arriving wind."""
    frame, margin = _frame(dict(s, detail="coarse"))
    box = dem.box_for_frame(frame, fetch.REACH * settings_mod.FETCH + margin)
    out = os.path.join(data_dir, "land_cover.asc")
    if _saved_box(out) != list(box):
        _forget_box(out)
        nlcd.download(box, out, opener=opener, date=datetime.date.today().isoformat())
        _save_box(out, box)
    return out


def site_points(s, path, what):
    """x, y (m, case frame) and values of a point file in degrees or in metres of the site's UTM zone; refused when it
    does not reach the domain's faces."""
    frame, margin = _frame(s)
    px, py, value = terrain_mod.read_points(path, what)
    if not (np.all(np.isfinite(px)) and np.all(np.isfinite(py)) and np.all(np.isfinite(value))):
        raise CaseError("the %s holds a value that is not a finite number" % what)
    if np.all(np.abs(px) <= 180.0) and np.all(np.abs(py) <= 90.0):
        x, y = frame.from_lat_lon(py, px)
    else:
        x, y = frame.to_case(px, py)
    keep = ((x >= frame.x_lo - margin) & (x <= frame.x_hi + margin)
            & (y >= frame.y_lo - margin) & (y <= frame.y_hi + margin))
    x, y, value = x[keep], y[keep], value[keep]
    if x.size < 16:
        raise CaseError("the %s has %d points on the site; it needs at least 16. Give longitude and latitude, or metres in "
                        "UTM zone %d" % (what, x.size, frame.zone))
    spacing = math.sqrt((frame.x_hi - frame.x_lo) * (frame.y_hi - frame.y_lo) / x.size)
    terrain_mod.check_cover(x, y, frame, spacing, what, os.path.basename(path))
    return x, y, value


def write_trees(s, data_dir):
    """The tree heights and the leaf area index as the solver reads them (x y value, m from the site)."""
    x, y, h = site_points(s, s["tree_file"], "tree height file")
    lo, hi = settings_mod.TREES
    if np.any(h < lo) or np.any(h > hi):
        raise CaseError("the tree height file holds heights from %g to %g m; they must be between %g and %g m"
                        % (h.min(), h.max(), lo, hi))
    if not np.any(h > 0.0):
        raise CaseError("the tree height file has no trees on the site: every height is 0")
    leaves = np.where(h > 0.0, settings_mod.DENSITIES[s["density"]], 0.0)
    out = []
    for name, value in (("tree_height.xyz", h), ("leaf_area.xyz", leaves)):
        out.append(os.path.join(data_dir, name))
        np.savetxt(out[-1], np.column_stack([x, y, value]), fmt="%.3f")
    return out


def write_roughness(s, data_dir):
    """The user's roughness map in UTM metres, as the builder reads it, and its mean over the site: exp of the mean of
    ln z0."""
    x, y, z0 = site_points(s, s["roughness_file"], "roughness map")
    lo, hi = settings_mod.Z0
    if np.any(z0 < lo) or np.any(z0 > hi):
        raise CaseError("the roughness map holds lengths from %g to %g m; they must be between %g and %g m"
                        % (z0.min(), z0.max(), lo, hi))
    mean = float(np.exp(np.mean(np.log(z0))))
    out = os.path.join(data_dir, "roughness.xyz")
    origin = _frame(s)[0].origin
    np.savetxt(out, np.column_stack([x + origin[0], y + origin[1], z0]), fmt=["%.3f", "%.3f", "%.6g"])
    return out, float("%.6g" % mean)


def plain(text):
    """A refusal of the case tool as a sentence for the page."""
    for pattern, by in _PLAIN:
        text = pattern.sub(by, text)
    text = text.strip()
    return text[:1].upper() + text[1:] + ("" if text.endswith((".", "!", "?")) else ".")


def _disk(err):
    return "A file cannot be read or written: %s." % (err.strerror or err)


def clear_outputs(run_dir):
    """Remove the plotfiles and checkpoints of the last run, so that no part of it is taken for the next one's. Only
    folders with STEER's names and a Header go."""
    if not os.path.isdir(run_dir):
        return
    for name in os.listdir(run_dir):
        path = os.path.join(run_dir, name)
        if OUTPUT.match(name) and not os.path.islink(path) and os.path.isfile(os.path.join(path, "Header")):
            shutil.rmtree(path)
    if os.path.isfile(os.path.join(run_dir, "log.txt")):
        os.remove(os.path.join(run_dir, "log.txt"))


def _convergence(s):
    lat, lon = float(s["lat"]), float(s["lon"])
    return float(geo.grid_convergence(lat, lon, geo.utm_zone(lon)))


def write_wind(s, data_dir, z0, convergence, top, base):
    """The inflow table (bc.inflow_file) of the project's wind file, of a calm night whose temperature is solved or of
    unstable air. Its heights are above the ground the wind arrives over, ``base`` metres above the case's zero, where the
    sounding of a solved temperature starts: the night's temperature takes that rise, so that the air that arrives is the
    sounding's at each altitude."""
    out = os.path.join(data_dir, "wind_table.dat")
    if s["wind_from"] != "file":
        towards = wind.towards_from_meteorological(float(s["direction"]) - convergence)
        air = settings_mod.arriving_air(s, z0)
        rise = base if settings_mod.solves_theta(s) else 0.0
        heights, theta = settings_mod.arriving_sounding(s, air, top, rise)
        kept = [0.0] + [z - rise for z in heights if z > rise] if rise else heights
        gryning.write_table(out, air, towards, top, 1.0, kept, list(np.interp(np.add(kept, rise), heights, theta)), TKE_FLOOR)
        return out
    got = windfile.read(s["wind_file"])
    rows = windfile.table(got, z0, convergence, top, settings_mod.SURFACE_THETA, got.stable_below(top - base))
    np.savetxt(out, rows, fmt="%.8g", header="z u v theta k, made from %s; z0 below its lowest height: %.6g m"
               % (os.path.basename(s["wind_file"]).encode("ascii", "replace").decode(), z0), encoding="utf-8")
    return out


def arriving_roughness(s, land_cover):
    """The roughness length (m) the builder gives the arriving wind from the land cover map upwind of the site
    (wind.upstream_roughness: auto). The ground is taken as flat here: only the map and the direction count."""
    direction = settings_mod.arriving_direction(s)
    s = dict(s, terrain_file="", forest=False, air="neutral", theta_from="auto", method="full")
    if s["wind_from"] == "file":
        s.update(wind_from="described", speed=8.0, height=10.0, direction=direction)
    raw = settings_mod.case_description(s, "", {"terrain": "", "roughness": land_cover, "upstream": land_cover}, 0.0)
    del raw["terrain"]
    case, given = validate(raw)
    builder = Builder(resolve(case, given, os.path.dirname(land_cover)))
    builder.prepare_data()
    return builder.upstream[builder.plan.directions[0]].z0


def upwind_roughness(s, data_dir, opener=None, cancelled=None):
    """(the arriving wind's roughness length (m), why the wind cannot be given over it or '') for the Wind page: the land
    cover map is downloaded when it is not there yet."""
    try:
        with _held(data_dir, cancelled, "ground"):
            os.makedirs(data_dir, exist_ok=True)
            if s["ground"] == "nlcd":
                z0 = arriving_roughness(s, land_cover_file(s, data_dir, opener))
            else:
                z0 = write_roughness(s, data_dir)[1]
    except CaseError as err:
        raise PrepareError([plain(p) for p in err.problems]) from None
    except OSError as err:
        raise PrepareError(_disk(err)) from None
    return z0, arriving_refusal(s, z0)


def arriving_refusal(s, z0):
    """Why this wind cannot arrive over ground of roughness ``z0``, or ''."""
    if s["wind_from"] == "file":
        height, lead = windfile.read(s["wind_file"]).height[0], "The lowest height of the wind file, "
    else:
        height, lead = float(s["height"]), ""
    why = settings_mod.rough_ground_refusal(height, z0, "ground as rough as this (%.2g m upwind)" % z0)
    if why:
        return lead + why
    return settings_mod.air_refusal(s, z0)


def _check_arriving_wind(s, z0):
    why = arriving_refusal(s, z0)
    if why:
        raise PrepareError(why)


def prepare(project, run_keys=None, say=None, cancelled=None, cache=None, tile_opener=None, map_opener=None,
            iterations=settings_mod.MAX_ITERATIONS):
    """Make data/, case.yaml and run/ of a project. ``say(text)`` gets each stage; ``cancelled()`` is asked between
    them. The settings are checked again here, whatever wrote them."""
    s = project.settings

    def stage(text):
        if cancelled is not None and cancelled():
            raise Cancelled()
        if say is not None and text:
            say(text)

    problems = settings_mod.check(s)
    if problems:
        raise PrepareError(list(problems.values()))
    try:
        with _held(project.data_dir, cancelled):
            os.makedirs(project.data_dir, exist_ok=True)
            stage("Preparing the terrain")
            files = {"terrain": terrain_file(s, project.data_dir, cache, tile_opener)}
            rim = rim_level(s, files["terrain"])
            high, base = relief(s, files["terrain"], rim)
            upstream = None
            if s["ground"] == "nlcd":
                stage("Getting the land cover")
                with _held(project.data_dir, cancelled, "ground"):
                    files["roughness"] = files["upstream"] = land_cover_file(s, project.data_dir, map_opener)
            elif s["ground"] == "file":
                stage("Reading the roughness map")
                with _held(project.data_dir, cancelled, "ground"):
                    files["roughness"], upstream = write_roughness(s, project.data_dir)
            if s["forest"]:
                stage("Reading the trees")
                files["trees"], files["leaves"] = write_trees(s, project.data_dir)
            stage("Writing the case")
            arriving = upstream
            if s["ground"] == "nlcd":
                arriving = arriving_roughness(s, files["upstream"])
            elif s["ground"] != "file":
                arriving = settings_mod.ground_roughness(s)
            _check_arriving_wind(s, arriving)
            title, blows = project.name, s
            if clock.used(s):                       # the case tool takes one number for it, not the map (stability.time)
                upstream, blows = arriving, clock.with_length(s, arriving)
                title += ": %s. %s" % (clock.label(s), clock.words(s, arriving))
            air = settings_mod.arriving_air(blows, arriving) if s["wind_from"] == "described" else None
            why = settings_mod.rise_refusal(s, settings_mod.domain_top(high, s, base), base, air)
            if why:
                raise PrepareError(why)
            convergence = _convergence(s)
            if settings_mod.writes_wind(blows):     # wind.upstream_roughness = auto is not for a table: the same as a number
                files["wind"] = write_wind(blows, project.data_dir, arriving, convergence, settings_mod.domain_top(high, s, base), base)
                upstream = arriving
            files = {k: _relative(v, project.folder) for k, v in files.items()}
            raw = settings_mod.case_description(s, title, files, high, upstream, run_keys, rim, iterations, base,
                                                convergence, air)
            case, given = validate(raw)
            with open(project.case_file + ".part", "w", encoding="utf-8") as out:
                out.write(HEADER + yaml.safe_dump(raw, sort_keys=False, default_flow_style=None, allow_unicode=True))
            os.replace(project.case_file + ".part", project.case_file)
            clear_outputs(project.run_dir)
            result = build(case, given, project.folder, overwrite=True)
    except CaseError as err:
        raise PrepareError([plain(p) for p in err.problems]) from None
    except OSError as err:
        raise PrepareError(_disk(err)) from None
    if result.errors:
        raise PrepareError(["The check of the solver's inputs refused the case."] + [text for _, text in result.findings])
    stage("")
    return Prepared(result, high, result.notes)


def _relative(path, folder):
    """``path`` from ``folder`` when it is inside it, else as it is."""
    full = os.path.abspath(path)
    if full.startswith(folder + os.sep):
        return os.path.relpath(full, folder).replace(os.sep, "/")
    return full
