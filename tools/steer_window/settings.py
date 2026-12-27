"""The settings of a steady-flow project: their defaults, the checks on them and the case they describe (no Qt).

    problems = check(settings)            {setting: message}; empty when the project can run
    case_description(settings, ...)       the case description make_steer_case.py reads (steer_case.schema)

The window's pages show each message beside its field; :func:`check` is also what the run and a project file read
from disk go through, so a value typed into the file by hand is refused the same way. A value outside its range is
refused, never changed.
"""
import math
import os
import re

import numpy as np

from steer_case import CaseError, gryning, nlcd, presets
from steer_case import wind as wind_mod

from . import windfile

DEFAULTS = {
    "place": "", "lat": None, "lon": None,          # what was typed; the point it stands for
    "width_km": 4,
    "terrain_file": "",                              # empty: downloaded
    "ground": "nlcd", "season": "summer", "z0": 0.05, "roughness_file": "",
    "forest": False, "tree_file": "", "density": "medium",
    "wind_from": "described", "speed": 8.0, "height": 10.0, "direction": 240.0, "air": "neutral", "wind_file": "",
    "temperature": "frozen",
    "method": "full", "detail": "medium",
}

NUMBERS = ("lat", "lon", "width_km", "z0", "speed", "height", "direction")
WIDTHS = (2, 20)                    # km
SPEEDS = (0.5, 60.0)                # m/s
HEIGHTS = (2.0, 200.0)              # m
Z0 = (1.0e-4, 1.5)                  # m; below the first cell's centre, 2 m above the ground
TREES = (0.0, 120.0)                # m
HEIGHT_PER_Z0 = 5.0                 # the wind is given at least this many roughness lengths above the ground
UTM_LATITUDES = (-80.0, 84.0)
STABLE_LATITUDE = 20.0              # the calm night's boundary layer, 0.1 u*/|f|, is over 800 m nearer the equator
SEASONS = nlcd.SEASONS
DETAILS = tuple(presets.MESH)
MAP_Z0 = 0.1                        # m: the ground of a map in the first check of a calm night
DENSITIES = {"sparse": 1.0, "medium": 3.0, "dense": 5.0}         # leaf area index
AIRS = ("neutral", "stable")
# how the arriving wind is given: a speed and a direction with the shape the air gives it (wind.profile), the wind at
# several heights from a file (wind.profile: table), or a column run that finds it (wind.drive: geostrophic_inflow)
WIND_SOURCES = ("described", "file", "column")
COLUMN_LATITUDE = 20.0              # nearer the equator the layer the ground slows is over 3 km deep, far above the domain
TEMPERATURES = ("frozen", "solved")  # of stable air: abl.theta frozen (held as it arrives) or capped (solved with the wind)
THETA_KEYS = {"frozen": "frozen", "solved": "capped"}
WIND_FILES = (".txt", ".csv", ".dat")
METHODS = ("quick", "full")
# one roughness for the site: an NLCD class of EPA's table (steer_case/nlcd.py), or the user's own value
GROUNDS = {"water": 11, "bare": 31, "grass": 71, "crops": 82, "shrubs": 52, "suburb": 23, "city": 24}
GROUND_NAMES = {"water": "Water", "bare": "Bare ground", "grass": "Grass", "crops": "Crops", "shrubs": "Shrubs",
                "suburb": "Suburb", "city": "City", "other": "Other"}
GROUND_KINDS = ("nlcd", "file", "other") + tuple(GROUNDS)
TERRAIN_FILES = (".tif", ".tiff", ".asc", ".grd")
ROUGHNESS_FILES = (".xyz", ".txt", ".dat", ".csv")

# what the case adds around the area asked for, as the terrain walkthrough's case: a flat rim at the domain's faces
# and a band over which the ground goes from the rim to the data (fractions of the domain's width)
FLAT_RIM, SLOPE_RIM = 0.04, 0.08
DOMAIN_PER_AREA = 1.0 / (1.0 - 2.0 * (FLAT_RIM + SLOPE_RIM))
TOP_PER_RELIEF = 4.0                # the domain's height over the relief (docs/walkthroughs/terrain.rst)
LEAST_TOP = 1000.0                  # m
FETCH = 1000.0                      # m: wind.fetch_length, the ground upwind that sets the arriving wind
MAX_ITERATIONS = 6000
DRAG_COEFFICIENT = 0.2              # of the trees (docs/canopy.rst)
STABLE_LENGTH = 100.0               # m: Obukhov length of "clear, calm night"
STABLE_USTAR = 0.4                  # m/s: more keeps the air mixed; 5 m/s at 10 m over z0 = 0.1 m
STABLE_LAPSE = 0.01                 # K/m: its potential temperature gradient
SURFACE_THETA = 300.0               # K

NAME = re.compile(r"[A-Za-z0-9_][A-Za-z0-9_.-]*")
MAX_NAME = 60
RESERVED = {"con", "prn", "aux", "nul"} | {"%s%d" % (p, n) for p in ("com", "lpt") for n in range(1, 10)}
_NUMBER = re.compile(r"[+-]?(\d+\.?\d*|\.\d+)")
_LABELS = {"width_km": "Area", "season": "Season", "ground": "Ground", "density": "Tree density", "air": "Air",
           "method": "Solver", "detail": "Detail", "wind_from": "The wind", "temperature": "The temperature"}


def check_name(name, taken=()):
    """Why ``name`` cannot name a case, or ''. ``taken``: the names in the working folder."""
    if not name:
        return "Give the case a name."
    if not NAME.fullmatch(name):
        return "Use letters, digits, -, _ and . only, without spaces, and do not start with a dot or a dash."
    if len(name) > MAX_NAME:
        return "Use at most %d characters." % MAX_NAME
    if name.endswith(".") or name.split(".")[0].lower() in RESERVED:
        return "Windows does not allow the name %s. Choose another." % name
    if name.lower() in {t.lower() for t in taken}:
        return "There is already a folder with this name. Choose another."
    return ""


def number(value):
    """The number of a text or a number, or None. Not a flag, not NaN or infinite, and no words."""
    if isinstance(value, bool) or value is None:
        return None
    if isinstance(value, str):
        value = value.strip()
        if not re.fullmatch(_NUMBER.pattern + r"([eE][+-]?\d+)?", value):
            return None
    try:
        out = float(value)
    except (TypeError, ValueError, OverflowError):
        return None
    return out if math.isfinite(out) else None


def in_united_states(lat, lon):
    """Whether a point is in the boxes of the contiguous states, Alaska or Hawaii."""
    return (nlcd.covers(lat, lon) or (51.0 < lat < 71.5 and -180.0 < lon < -129.9)
            or (18.9 < lat < 22.3 and -160.3 < lon < -154.8))


class Place:
    """What a typed place is: a name to look up, or a point; with the error that refuses it or a warning."""

    def __init__(self, name="", lat=None, lon=None, error="", warning=""):
        self.name, self.lat, self.lon, self.error, self.warning = name, lat, lon, error, warning


def check_point(lat, lon):
    """The Place of a latitude and a longitude: refused when impossible, with the likely slip named."""
    if abs(lat) > 90.0:
        if abs(lat) <= 180.0 and abs(lon) <= 90.0:
            return Place(error="Latitude %g is not possible. Did you mean %g, %g? Latitude comes first." % (lat, lon, lat))
        return Place(error="Latitude %g is not possible. It must be between -90 and 90." % lat)
    if abs(lon) > 180.0:
        return Place(error="Longitude %g is not possible. It must be between -180 and 180." % lon)
    if not UTM_LATITUDES[0] <= lat <= UTM_LATITUDES[1]:
        return Place(error="Latitude %g is too close to the pole." % lat)
    warning = ""
    if not in_united_states(lat, lon):
        if in_united_states(lat, -lon):
            warning = "This is outside the United States. Did you mean %g, %g? West is negative." % (lat, -lon)
        else:
            warning = "This is outside the United States."
    return Place(lat=lat, lon=lon, warning=warning)


def read_place(text):
    """The Place of what was typed: a name when it holds two letters in a row, else latitude and longitude."""
    text = text.strip()
    if not text:
        return Place(error="Type a place, or a latitude and a longitude.")
    if re.search(r"[^\W\d_]{2}", text):
        return Place(name=text)
    parts = [p for p in re.split(r"\s*[,;]\s*|\s+", text) if p]
    if len(parts) != 2 or not all(_NUMBER.fullmatch(p) for p in parts):
        return Place(error="Give two numbers, latitude then longitude, such as 39.91, -105.23.")
    return check_point(float(parts[0]), float(parts[1]))


def ground_roughness(settings):
    """The site's one roughness length (m), or None with a map."""
    if settings["ground"] == "other":
        return number(settings["z0"])
    code = GROUNDS.get(settings["ground"])
    return None if code is None else nlcd.classes(settings["season"])[code]


def _choice(settings, name, choices, problems):
    if settings[name] not in choices:
        problems[name] = "%s: choose one of %s." % (_LABELS[name], ", ".join(map(str, choices)))


def _range(settings, name, bounds, what, unit, problems):
    value = number(settings[name])
    if value is None:
        problems[name] = "%s must be a number." % what
    elif not bounds[0] <= value <= bounds[1]:
        problems[name] = "%s must be between %g and %g %s." % (what, bounds[0], bounds[1], unit)


def _file(path, kinds, what, problems, name):
    if not isinstance(path, str) or not path:
        problems[name] = "Choose the %s." % what
    elif os.path.splitext(path)[1].lower() not in kinds:
        problems[name] = "The %s must be one of these kinds: %s." % (what, ", ".join(kinds))
    elif not os.path.isfile(path):
        problems[name] = "The %s is not there: %s" % (what, path)
    elif not os.access(path, os.R_OK):
        problems[name] = "The %s cannot be read: %s" % (what, path)


def check_site(s):
    problems = {}
    lat, lon = number(s["lat"]), number(s["lon"])
    if lat is None or lon is None:
        problems["place"] = "Choose a place first."
    else:
        point = check_point(lat, lon)
        if point.error:
            problems["place"] = point.error
    width = number(s["width_km"])
    if width is None or not WIDTHS[0] <= width <= WIDTHS[1]:
        problems["width_km"] = "The area must be between %d and %d km wide." % WIDTHS
    if s["terrain_file"]:
        _file(s["terrain_file"], TERRAIN_FILES, "elevation file", problems, "terrain_file")
    _choice(s, "season", SEASONS, problems)
    _choice(s, "ground", GROUND_KINDS, problems)
    if s["ground"] == "nlcd" and "place" not in problems and not nlcd.covers(lat, lon):
        problems["ground"] = "NLCD covers the contiguous United States only. Choose what covers the ground."
    elif s["ground"] == "other":
        _range(s, "z0", Z0, "The roughness length", "m", problems)
    elif s["ground"] == "file":
        _file(s["roughness_file"], ROUGHNESS_FILES, "roughness map", problems, "roughness_file")
    if not isinstance(s["forest"], bool):
        problems["forest"] = "Forest is either on or off."
    elif s["forest"]:
        _file(s["tree_file"], ROUGHNESS_FILES, "tree height file", problems, "tree_file")
        _choice(s, "density", DENSITIES, problems)
    return problems


def uses(s):
    """The settings of the wind that its source needs; the others have no effect and are not checked."""
    return {"file": ("wind_file",), "column": ("speed", "height", "direction")}.get(
        s["wind_from"], ("speed", "height", "direction", "air"))


def file_stamps(s):
    """{setting: [bytes, time of the last change]} of the user's files that the settings use: a file may change under its name."""
    used = (("terrain_file", True), ("roughness_file", s["ground"] == "file"), ("tree_file", s["forest"]),
            ("wind_file", s["wind_from"] == "file"))
    out = {}
    for name, on in used:
        if on and s[name] and isinstance(s[name], str):
            try:
                stat = os.stat(s[name])
            except (OSError, ValueError):
                continue
            out[name] = [stat.st_size, stat.st_mtime_ns]
    return out


def wind_file(s):
    """The WindFile of a project whose wind comes from a file it can read, else None."""
    if s["wind_from"] != "file" or not isinstance(s["wind_file"], str) or not s["wind_file"]:
        return None
    try:
        return windfile.read(s["wind_file"])
    except CaseError:
        return None


def is_stable(s):
    """Whether the arriving air is stable: chosen on the page, or by the temperature of the wind file."""
    if s["wind_from"] == "file":
        got = wind_file(s)
        return got is not None and got.stable
    return s["wind_from"] == "described" and s["air"] == "stable"


def arriving_direction(s):
    """The direction (degrees from true north) the faces the wind enters by are chosen from."""
    return windfile.middle_direction(windfile.read(s["wind_file"])) if s["wind_from"] == "file" else float(s["direction"])


def _check_wind_file(s, problems):
    _file(s["wind_file"], WIND_FILES, "wind file", problems, "wind_file")
    if problems:
        return
    try:
        got = windfile.read(s["wind_file"])
    except CaseError as err:
        text = "; ".join(err.problems)
        problems["wind_file"] = text[0].upper() + text[1:] + "."
        return
    z0 = ground_roughness(s) if s["ground"] in GROUND_KINDS and s["season"] in SEASONS else None
    if z0 is not None and rough_ground_refusal(got.height[0], z0):
        problems["wind_file"] = "The lowest height of the wind file, " + rough_ground_refusal(got.height[0], z0)


def check_wind(s):
    problems = {}
    _choice(s, "wind_from", WIND_SOURCES, problems)
    if s["wind_from"] == "file":
        _check_wind_file(s, problems)
        if is_stable(s):
            _choice(s, "temperature", TEMPERATURES, problems)
        return problems
    _range(s, "speed", SPEEDS, "The wind speed", "m/s", problems)
    _range(s, "height", HEIGHTS, "The height", "m", problems)
    direction = number(s["direction"])
    if direction is None or not 0.0 <= direction <= 360.0:
        problems["direction"] = "The direction must be between 0 and 360 degrees."
    described = s["wind_from"] != "column"
    if described:
        _choice(s, "air", AIRS, problems)
        if is_stable(s):
            _choice(s, "temperature", TEMPERATURES, problems)
    z0 = ground_roughness(s) if s["ground"] in GROUND_KINDS and s["season"] in SEASONS else None
    height = number(s["height"])
    if "height" not in problems and z0 is not None and rough_ground_refusal(height, z0):
        problems["height"] = rough_ground_refusal(height, z0)
    lat = number(s["lat"])
    if not described:
        if lat is not None and abs(lat) < COLUMN_LATITUDE:
            problems["wind_from"] = "The column model needs a place at least %g degrees from the equator." % COLUMN_LATITUDE
        return problems
    if s["air"] == "stable" and lat is not None and abs(lat) < STABLE_LATITUDE:
        problems["air"] = "The clear, calm night needs a place at least %g degrees from the equator." % STABLE_LATITUDE
    if s["air"] == "stable" and lat is not None and not {"air", "speed", "height", "z0"} & set(problems):
        why = night_refusal(number(s["speed"]), height, z0 or MAP_Z0, lat)
        if why:
            problems["air"] = why
    return problems


def rough_ground_refusal(height, z0, what="this rough ground"):
    """Why a wind at ``height`` cannot be given over ground of roughness ``z0``, or ''."""
    if height >= HEIGHT_PER_Z0 * z0:
        return ""
    return "%g m is too close to %s. Give the wind at %g m or higher." % (height, what, math.ceil(HEIGHT_PER_Z0 * z0))


def arriving_night(s, z0):
    """The gryning.Profile of the clear, calm night over ground of roughness ``z0``, as the case tool makes it."""
    return gryning.solve(float(s["speed"]), float(s["height"]), z0, obukhov=STABLE_LENGTH,
                         f=wind_mod.coriolis_parameter(float(s["lat"])), theta0=SURFACE_THETA)


def writes_wind(s):
    """Whether the arriving wind goes into the case as a table that the window writes: a wind file, and the calm night when its
    temperature is solved (the case tool's own profile of it is for a held temperature)."""
    return s["wind_from"] == "file" or is_stable(s) and s["temperature"] == "solved"


def _night(ustar, z0, f):
    """The arriving wind of a calm night with a friction velocity, as steer_case.gryning writes it."""
    inv_L = 1.0 / STABLE_LENGTH
    return gryning.Profile(ustar, z0, gryning.HEIGHT_C * ustar / f, gryning.inverse_middle_length(ustar, z0, f, inv_L), inv_L)


def night_refusal(speed, height, z0, lat):
    """Why a clear, calm night cannot have this wind over ground of roughness ``z0``, or ''. A windier night keeps its air
    mixed; in a calmer one the layer the wind is known in ends below ``height``."""
    f = 2.0 * 7.2921e-5 * abs(math.sin(math.radians(lat)))
    top = gryning.HEIGHT_C * STABLE_USTAR / f
    if height >= top:
        return "On a calm night this wind is known only up to about %d m. Give it at a lower height, such as 10 m." % top
    most = _night(STABLE_USTAR, z0, f).speed(height)
    if speed > most * (1.0 + 1.0e-9):
        return ("A wind of %g m/s at %g m mixes the air, also on a clear night. Choose windy or cloudy, or give at most "
                "%.1f m/s." % (speed, height, math.floor(10.0 * most + 1.0e-6) / 10.0))
    try:
        gryning.solve(speed, height, z0, obukhov=STABLE_LENGTH, f=f)
    except CaseError:
        least = _night(1.001 * height * f / gryning.HEIGHT_C, z0, f).speed(height)
        return ("On a calm night a wind of %g m/s does not reach %g m. Give the wind at a lower height, such as 10 m, or at "
                "least %.1f m/s." % (speed, height, math.ceil(10.0 * least) / 10.0))
    return ""


def quick_refusal(s):
    """Why the quick estimate is not offered, or ''."""
    reasons = [what for on, what in ((s["forest"], "forest"), (is_stable(s), "stable air (it has no temperature in it)"),
                                      (s["wind_from"] == "column", "the column model")) if on]
    return "Not available with %s." % " or ".join(reasons) if reasons else ""


def check_run(s):
    problems = {}
    _choice(s, "method", METHODS, problems)
    _choice(s, "detail", DETAILS, problems)
    if s["method"] == "quick" and quick_refusal(s):
        problems["method"] = quick_refusal(s).replace("Not", "The quick estimate is not", 1)
    return problems


CHECKS = (check_site, check_wind, check_run)          # one per step of the page


def complete(settings):
    """The settings with the defaults of those not given; ValueError names one that is not known."""
    if not isinstance(settings, dict):
        raise ValueError("the settings are not a list of names and values")
    unknown = sorted(set(map(str, settings)) - set(DEFAULTS))
    if unknown:
        raise ValueError("unknown setting %s" % ", ".join(unknown))
    out = dict(DEFAULTS, **settings)
    for name, value in out.items():
        if isinstance(value, (list, dict)):
            raise ValueError("%s is not one value" % name)
        if name == "forest":
            if not isinstance(value, bool):
                raise ValueError("forest is not true or false")
        elif name not in NUMBERS:
            if not isinstance(value, str):
                raise ValueError("%s is not text" % name)
        elif isinstance(value, str):                          # typed text that is no number stays, for check() to refuse
            out[name] = value if number(value) is None else number(value)
        elif number(value) is None and not (value is None and name in ("lat", "lon")):
            raise ValueError("%s is not a finite number" % name)
    return out


def check(settings):
    """{setting: message} of everything that keeps the project from running."""
    problems = {}
    for part in CHECKS:
        problems.update(part(settings))
    return problems


def domain_width(settings):
    """Width (m) of the square domain: the area asked for and the rim around it."""
    return 1000.0 * float(settings["width_km"]) * DOMAIN_PER_AREA


def spacing(settings, detail):
    """The distance (m) between two values on the ground."""
    from steer_case import grid
    width = domain_width(settings)
    return width / grid.horizontal_cells(width, presets.cell_size(detail, width, width))


def domain_top(relief):
    """Height (m) of the domain: four times the relief in whole hundreds, at least LEAST_TOP."""
    return max(LEAST_TOP, 100.0 * math.ceil(TOP_PER_RELIEF * relief / 100.0 - 1.0e-9))


def case_description(s, title, files, relief, upstream=None, solver=None, rim="mean", iterations=MAX_ITERATIONS, base=0.0,
                     convergence=0.0):
    """The case description of checked settings.

    ``files``: terrain, and where the settings need them roughness (the ground of the domain), upstream (the map
    around it), trees and leaves. ``upstream``: one roughness length (m) for the arriving wind where the tool cannot
    take it from the map. ``solver``: run.* keys. ``rim``: the elevation of the flat rim (m, the file's datum);
    ``base``: its height over the lowest ground. ``convergence``: the bearing of grid north from true north (degrees).
    With a wind file ``files`` also holds wind, the inflow table made from it, and ``upstream`` is needed."""
    problems = check(s)
    if problems:
        raise ValueError("; ".join(problems.values()))
    width, top = domain_width(s), domain_top(relief)
    stable, quick = is_stable(s), s["method"] == "quick"
    case = {
        "case": {"name": "run", "output_dir": ".", "description": title},
        "domain": {"center_lat_lon": [float(s["lat"]), float(s["lon"])], "half_width": 0.5 * width, "top": top},
        "terrain": {"file": files["terrain"], "border": {
            "flat_width": FLAT_RIM * width, "slope_width": SLOPE_RIM * width, "level": rim}},
        "mesh": {"preset": s["detail"]},
        "wind": _arriving_wind(s, files, convergence),
        "surface": {},
        "solver": {},
        "output": {"checkpoint": True},
        "run": dict(solver or {}, resume=False),
    }
    surface, wind = case["surface"], case["wind"]
    if s["ground"] in ("nlcd", "file"):
        surface["roughness_map"] = {"file": files["roughness"]}
        if s["ground"] == "nlcd":
            table = nlcd.classes(s["season"])
            surface["roughness_map"].update(format="land_cover", classes=table)
        else:
            surface["roughness_map"].update(format="xyz", coordinates="projected")
        regional = surface["roughness_map"]
        if s["ground"] == "nlcd" and s["forest"]:      # the trees stand in the file: here the map gives the ground under them
            floor = {c: table[GROUNDS["grass"]] if c in nlcd.FOREST else z0 for c, z0 in table.items()}
            surface["roughness_map"] = dict(regional, classes=floor)
        if upstream is None:             # the NLCD map reaches upwind of the domain; a user's own need not
            wind.update(upstream_roughness="auto", fetch_length=FETCH)
            surface["regional_roughness_map"] = dict(regional, file=files["upstream"])
        else:
            wind["upstream_roughness"] = float(upstream)
    else:
        surface["roughness"] = ground_roughness(s)
    if s["forest"]:
        surface["canopy"] = {"height_file": files["trees"], "lai_file": files["leaves"], "cd": DRAG_COEFFICIENT}
    if stable and s["wind_from"] == "file" and windfile.read(s["wind_file"]).stable_below(top - base):
        heights, theta = windfile.sounding(windfile.read(s["wind_file"]), base, top)
        if s["temperature"] == "solved" and not theta[-1] > theta[-2]:
            raise CaseError("the temperature of the wind file does not rise at the top of the domain, %g m above the ground the "
                            "wind arrives over, so it cannot be solved. Hold it fixed instead" % (top - base))
        case["atmosphere"] = {"theta": THETA_KEYS[s["temperature"]], "sounding": {"heights": heights, "theta": theta}}
    elif stable and s["wind_from"] != "file":
        if s["temperature"] == "frozen":
            wind.update(profile="gryning", obukhov_length=STABLE_LENGTH)
        case["atmosphere"] = {"theta": THETA_KEYS[s["temperature"]], "sounding": {
            "heights": [0.0, 2.0 * top], "theta": [SURFACE_THETA, SURFACE_THETA + 2.0 * STABLE_LAPSE * top]}}
    if quick:
        case["solver"]["mode"] = "mass_consistent"
        case["output"]["checkpoint"] = False
    else:
        case["solver"]["max_iterations"] = int(iterations)
    return case


def _arriving_wind(s, files, convergence):
    """The wind section of the case before the roughness upwind and the shape of stable air."""
    if s["wind_from"] == "file":              # its table is along the case's axes, so the direction is too
        got = windfile.read(s["wind_file"])
        grid = (windfile.middle_direction(got) - convergence) % 360.0
        if np.ptp(got.direction) > 0.0 and abs((grid + 45.0) % 90.0 - 45.0) < 1.0e-3:
            grid = (grid + 2.0e-3) % 360.0    # along an axis two faces would be walls, which a turning wind crosses
        return {"profile": "table", "table": files["wind"], "direction": grid}
    if writes_wind(s):
        return {"profile": "table", "table": files["wind"], "direction": (float(s["direction"]) - convergence) % 360.0}
    out = {"speed": float(s["speed"]), "height": float(s["height"]), "direction": float(s["direction"]),
           "direction_north": "true"}
    if s["wind_from"] == "column":
        out["drive"] = "geostrophic_inflow"
    return out


POINTS = ("north", "northeast", "east", "southeast", "south", "southwest", "west", "northwest")


def direction_name(degrees):
    """north, northeast, ...: the nearest of the eight points."""
    return POINTS[int(math.floor(float(degrees) / 45.0 + 0.5)) % 8]


def summary(s):
    """One sentence or two of what the project is."""
    if s["ground"] == "nlcd":
        ground = "Ground from NLCD, %s" % s["season"]
    elif s["ground"] == "file":
        ground = "Ground from %s" % os.path.basename(s["roughness_file"])
    elif s["ground"] == "other":
        ground = "Ground roughness %s m" % s["z0"]
    else:
        ground = GROUND_NAMES[s["ground"]]
    trees = " with %s forest" % s["density"] if s["forest"] else ""
    if s["wind_from"] == "file":
        blows = "Wind from the file %s" % os.path.basename(s["wind_file"])
    else:
        blows = "Wind %g m/s from %s at %g m%s" % (float(s["speed"]), direction_name(s["direction"]), float(s["height"]),
                                                   ", by the column model" if s["wind_from"] == "column" else "")
    return "%s, %g km by %g km. %s%s. %s." % (
        s["place"] or "%.6g, %.6g" % (float(s["lat"]), float(s["lon"])), float(s["width_km"]), float(s["width_km"]), ground,
        trees, blows)
