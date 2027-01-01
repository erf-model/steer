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

from steer_case import CaseError, nlcd, presets

from . import clock, stability, windfile

DEFAULTS = {
    "place": "", "lat": None, "lon": None,          # what was typed; the point it stands for
    "width_km": 4, "length_km": 4,                    # the area's size along X (west to east) and Y (south to north)
    "terrain_file": "",                              # empty: downloaded
    "ground": "nlcd", "season": "summer", "z0": 0.05, "roughness_file": "",
    "forest": False, "tree_file": "", "density": "medium",
    "wind_from": "described", "speed": 8.0, "height": 10.0, "direction": 240.0, "air": "neutral", "wind_file": "",
    "strength_from": "length", "obukhov_length": 100.0, "heat_flux": -0.02,         # of stable and unstable air
    "local_time": "", "utc_offset": "", "air_temperature": "", "cloud_cover": "",       # of air = clock; asked for, not guessed
    # the temperature over the layer the ground sets: automatic, or an inversion and the lapse rate (K/km) over it
    "theta_from": "auto", "ground_theta": 300.0, "inversion_base": 1000.0, "inversion_width": 200.0, "inversion_strength": 5.0,
    "lapse_rate": 3.0,
    "temperature": "solved",
    "method": "full", "detail": "medium",
}

NUMBERS = ("lat", "lon", "width_km", "length_km", "z0", "speed", "height", "direction", "obukhov_length", "heat_flux",
           "ground_theta", "inversion_base", "inversion_width", "inversion_strength", "lapse_rate", *clock.NUMBERS)
WIDTHS = (2, 20)                    # km, each way
SPEEDS = (0.5, 60.0)                # m/s
HEIGHTS = (2.0, 200.0)              # m
Z0 = (1.0e-4, 1.5)                  # m; below the first cell's centre, 2 m above the ground
TREES = (0.0, 120.0)                # m
HEIGHT_PER_Z0 = 5.0                 # the wind is given at least this many roughness lengths above the ground
UTM_LATITUDES = (-80.0, 84.0)
SEASONS = nlcd.SEASONS
DETAILS = tuple(presets.MESH)
MAP_Z0 = 0.1                        # m: the ground of a map in the first check of a calm night of a given L
DENSITIES = {"sparse": 1.0, "medium": 3.0, "dense": 5.0}         # leaf area index
AIRS = (*stability.AIRS, clock.AIR)
# how the arriving wind is given: a speed and a direction with the shape the air gives it (wind.profile), the wind at
# several heights from a file (wind.profile: table), or a column run that finds it (wind.drive: geostrophic_inflow)
WIND_SOURCES = ("described", "file", "column")
COLUMN_LATITUDE = 20.0              # nearer the equator the layer the ground slows is over 3 km deep, far above the domain
THETA_SOURCES = ("auto", "given")
STEEPEST = stability.STEEPEST       # K/m, of the inversion given
MOST_RISE = 60.0                    # K: of the potential temperature from the ground to the domain's top
PROFILE = {"ground_theta": ((230.0, 330.0), "The temperature at the ground", "K"),
           "inversion_base": ((50.0, 5000.0), "The height of the inversion", "m"),
           "inversion_width": ((10.0, 2000.0), "The width of the inversion", "m"),
           "inversion_strength": ((0.0, 30.0), "The strength of the inversion", "K"),
           "lapse_rate": ((0.0, 20.0), "The lapse rate", "K per km")}
TEMPERATURES = ("solved", "frozen")  # of air that is not all of one temperature: abl.theta frozen (held as it arrives) or capped (solved with the wind)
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
# and a band over which the ground goes from the rim to the data (fractions of the domain's mean width, the same
# distance on every side)
FLAT_RIM, SLOPE_RIM = 0.04, 0.08
DOMAIN_PER_AREA = 1.0 / (1.0 - 2.0 * (FLAT_RIM + SLOPE_RIM))
TOP_PER_RELIEF = 4.0                # the domain's height over the relief (docs/walkthroughs/terrain.rst)
LEAST_TOP = 1000.0                  # m
CLEAR_OF_DAMPING = 0.7              # of the domain's height: the layer over it is damped, so an inversion ends below
FETCH = 1000.0                      # m: wind.fetch_length, the ground upwind that sets the arriving wind
MAX_ITERATIONS = 6000
DRAG_COEFFICIENT = 0.2              # of the trees (docs/canopy.rst)
SURFACE_THETA = stability.THETA     # K

NAME = re.compile(r"[A-Za-z0-9_][A-Za-z0-9_.-]*")
MAX_NAME = 60
RESERVED = {"con", "prn", "aux", "nul"} | {"%s%d" % (p, n) for p in ("com", "lpt") for n in range(1, 10)}
_NUMBER = re.compile(r"[+-]?(\d+\.?\d*|\.\d+)")
_LABELS = {"season": "Season", "ground": "Ground", "density": "Tree density", "air": "Air",
           "method": "Solver", "detail": "Detail", "wind_from": "The wind", "temperature": "The temperature",
           "strength_from": "The strength", "theta_from": "The temperature with height"}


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


def _site_z0(s):
    """The site's one roughness length (m) when it can be used, else None: check_site refuses a wrong one, and a map has none."""
    z0 = ground_roughness(s) if s["ground"] in GROUND_KINDS and s["season"] in SEASONS else None
    return z0 if z0 is not None and Z0[0] <= z0 <= Z0[1] else None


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
    for name, way in (("width_km", "wide (X)"), ("length_km", "long (Y)")):
        size = number(s[name])
        if size is None or not WIDTHS[0] <= size <= WIDTHS[1]:
            problems[name] = "The area must be between %d and %d km %s." % (WIDTHS + (way,))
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
    point = ("speed", "height", "direction")
    if s["wind_from"] in ("file", "column"):
        return ("wind_file",) if s["wind_from"] == "file" else point
    if clock.used(s):
        return (*point, "air", *clock.FIELDS)
    return (*point, "air", "strength_from", "obukhov_length", "heat_flux", "theta_from", *PROFILE)


def in_effect(s):
    """The settings without those of the wind that have no effect: a result is that of these."""
    unused = {"wind_file", *(name for air in AIRS for name in uses(dict(s, wind_from="described", air=air)))} - set(uses(s))
    if s["wind_from"] == "described":
        if not has_layers(s):
            unused.update(("strength_from", *stability.GIVEN.values()))
        elif s["strength_from"] in stability.GIVEN:
            unused.update(name for given, name in stability.GIVEN.items() if given != s["strength_from"])
        if not gives_theta(s):
            unused.update(PROFILE)
    if s["wind_from"] != "file" and not asks_temperature(s):
        unused.add("temperature")
    return {name: value for name, value in s.items() if name not in unused}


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


def gives_theta(s):
    """Whether the user gives the temperature with height."""
    return s["wind_from"] == "described" and s["theta_from"] == "given" and not clock.used(s)


def asks_temperature(s):
    """Whether the temperature may be held or solved: that of unstable air is always held, and neutral air has none. The air
    of a time may be stable at night."""
    if clock.used(s):
        return clock.may_be_stable(s, _site_z0(s))
    return is_stable(s) or gives_theta(s) and s["air"] == "neutral"


def solves_theta(s):
    """Whether the window writes a temperature to be solved; that of a time is known with the ground upwind (clock.with_length)."""
    return not clock.used(s) and asks_temperature(s) and s["temperature"] == "solved"


def _surface_theta(s):
    """The potential temperature (K) at the ground."""
    return float(s["ground_theta"]) if gives_theta(s) else stability.THETA


def _above(s):
    """The inversion and the lapse rate given, as stability.sounding takes them, or None."""
    if not gives_theta(s):
        return None
    return tuple(float(s[k]) for k in ("inversion_base", "inversion_width", "inversion_strength")) + (0.001 * float(s["lapse_rate"]),)


def arriving_sounding(s, air, top, base):
    """The temperature with height of the described wind's air; ``air``: its profile (arriving_air)."""
    return stability.sounding(air, top, base, _surface_theta(s), _above(s))


def has_layers(s):
    """Whether the arriving air was chosen stable or unstable on the page."""
    return s["wind_from"] == "described" and s["air"] in stability.START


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
    z0 = _site_z0(s)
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
        if not clock.used(s):                       # not asked there, so not shown either
            _choice(s, "theta_from", THETA_SOURCES, problems)
        if asks_temperature(s):
            _choice(s, "temperature", TEMPERATURES, problems)
        if gives_theta(s):
            _check_profile(s, problems)
    z0 = _site_z0(s)
    height = number(s["height"])
    if "height" not in problems and z0 is not None and rough_ground_refusal(height, z0):
        problems["height"] = rough_ground_refusal(height, z0)
    lat = number(s["lat"])
    if not described:
        if lat is not None and abs(lat) < COLUMN_LATITUDE:
            problems["wind_from"] = "The column model needs a place at least %g degrees from the equator." % COLUMN_LATITUDE
        return problems
    if clock.used(s):
        clock.check(s, problems)
        if not problems and lat is not None and number(s["lon"]) is not None and z0 is not None:
            why = clock.refusal(s, z0)
            if why:
                problems["local_time"] = why
        return problems
    if not has_layers(s):
        return problems
    _choice(s, "strength_from", tuple(stability.GIVEN), problems)
    if "strength_from" not in problems:
        why = stability.value_refusal(s["air"], s["strength_from"], _strength(s))
        if why:
            problems[stability.GIVEN[s["strength_from"]]] = why
    if lat is not None and abs(lat) < stability.LATITUDE:
        problems["air"] = "Stable and unstable air need a place at least %g degrees from the equator." % stability.LATITUDE
    if lat is not None and not {"air", "speed", "height", "strength_from", "obukhov_length", "heat_flux", "ground_theta"} & set(problems):
        if z0 is None and s["air"] == "stable" and s["strength_from"] == "length":
            z0 = MAP_Z0                      # a first look; the map's own roughness upwind decides (prepare.arriving_refusal)
        why = "" if z0 is None else air_refusal(s, z0)
        if why:
            problems["air"] = why
    return problems


def _check_profile(s, problems):
    for name, (bounds, what, unit) in PROFILE.items():
        _range(s, name, bounds, what, unit, problems)
    if {"inversion_strength", "lapse_rate"} & set(problems):
        return
    if number(s["lapse_rate"]) == 0.0:
        if solves_theta(s):
            problems["lapse_rate"] = "To be solved, the temperature must rise above the inversion too: give a lapse rate above 0, or hold it fixed."
        elif number(s["inversion_strength"]) == 0.0 and s["air"] == "neutral":
            problems["inversion_strength"] = "This temperature is the same at every height. Give an inversion or a lapse rate, or choose automatic."
    if set(PROFILE) & set(problems):
        return
    if number(s["inversion_strength"]) > STEEPEST * number(s["inversion_width"]) * (1.0 + 1.0e-9):
        problems["inversion_width"] = "An inversion of %g K is at least %g m wide: %g K per metre is the most accepted." % (
            number(s["inversion_strength"]), math.ceil(number(s["inversion_strength"]) / STEEPEST - 1.0e-9), STEEPEST)
    elif rise_refusal(s, domain_top(0.0, s), 0.0):
        problems["lapse_rate"] = rise_refusal(s, domain_top(0.0, s), 0.0)


def rise_refusal(s, top, base, air=None):
    """Why the temperature that the user gives cannot fill a domain ``top`` high whose air arrives ``base`` over its zero, or
    ''. ``air``: its profile (arriving_air); without it the rise of stable air itself is left out."""
    if not gives_theta(s):
        return ""
    heights, theta = arriving_sounding(s, air or stability.log_law(1.0, 10.0, 0.1), top, base if solves_theta(s) else 0.0)
    rise = float(np.interp(top, heights, theta)) - theta[0]
    if rise <= MOST_RISE:
        return ""
    return ("The temperature would rise by %.0f K up to the top of the domain, at %g m; at most %g K is accepted. Give a smaller "
            "lapse rate or a weaker inversion." % (rise, top, MOST_RISE))


def rough_ground_refusal(height, z0, what="this rough ground"):
    """Why a wind at ``height`` cannot be given over ground of roughness ``z0``, or ''."""
    if height >= HEIGHT_PER_Z0 * z0:
        return ""
    return "%g m is too close to %s. Give the wind at %g m or higher." % (height, what, math.ceil(HEIGHT_PER_Z0 * z0))


def arriving_air(s, z0):
    """The gryning.Profile of the described wind over ground of roughness ``z0``, as the case tool makes it."""
    if not has_layers(s):
        return stability.log_law(float(s["speed"]), float(s["height"]), z0)
    return stability.profile(float(s["speed"]), float(s["height"]), z0, float(s["lat"]), s["strength_from"], _strength(s),
                             _surface_theta(s))


def _strength(s):
    """The number that says how stable the air is: L (m) or Q (K m/s)."""
    return number(s[stability.GIVEN[s["strength_from"]]])


def air_refusal(s, z0):
    """Why the chosen air cannot arrive with this wind over ground of roughness ``z0``, or ''."""
    if clock.used(s):
        return clock.refusal(s, z0)
    if not has_layers(s):
        return ""
    return stability.refusal(s["air"], s["strength_from"], _strength(s), float(s["speed"]), float(s["height"]), z0, float(s["lat"]),
                             _surface_theta(s))


def air_words(s, z0):
    """What the strength given comes to over ground of roughness ``z0``, or what the time does."""
    if clock.used(s):
        return clock.words(s, z0)
    return stability.words(arriving_air(s, z0), _surface_theta(s))


def change_air(s, air):
    """The settings to change with the choice of the air: a strength of the other sign starts afresh."""
    out = {"air": air}
    for name, start in stability.START.get(air, {}).items():
        value = number(s[name])
        if value is None or value * start <= 0.0:
            out[name] = start
    return out


def writes_wind(s):
    """Whether the arriving wind goes into the case as a table that the window writes: a wind file, air whose
    temperature is solved (it arrives over the rim, not over the case's zero) and unstable air (the case tool's own profile is
    for stable air that is held)."""
    return s["wind_from"] == "file" or solves_theta(s) or has_layers(s) and s["air"] == "unstable"


def quick_refusal(s):
    """Why the quick estimate is not offered, or ''."""
    reasons = [what for on, what in ((s["forest"], "forest"), (is_stable(s), "stable air (it has no temperature in it)"),
                                      (has_layers(s) and s["air"] == "unstable", "unstable air (it has no temperature in it)"),
                                      (gives_theta(s) and s["air"] == "neutral", "an inversion (it has no temperature in it)"),
                                      (clock.used(s), "the air of a date and time (it has no temperature in it)"),
                                      (s["wind_from"] == "column", "the column model")) if on]
    return "Not available with %s." % " or ".join(reasons) if reasons else ""


def check_run(s):
    problems = {}
    _choice(s, "method", METHODS, problems)
    _choice(s, "detail", DETAILS, problems)
    if not problems and not check_site(s) and narrow_refusal(s):
        problems["detail"] = narrow_refusal(s)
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
    if "length_km" not in settings:                       # a project of when the area was square
        out["length_km"] = out["width_km"]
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


def area(settings):
    """The size (m) along X and Y of the area asked for."""
    return 1000.0 * float(settings["width_km"]), 1000.0 * float(settings["length_km"])


def mean_width(settings):
    """The mean of the domain's two sizes (m): the cell size and the rim are fractions of it."""
    return 0.5 * sum(area(settings)) * DOMAIN_PER_AREA


def domain_size(settings):
    """The domain's size (m) along X and Y: the area asked for and the same rim on every side."""
    rim = 2.0 * (FLAT_RIM + SLOPE_RIM) * mean_width(settings)
    return tuple(side + rim for side in area(settings))


def spacing(settings, detail):
    """The larger distance (m) between two values on the ground, of X and Y."""
    from steer_case import grid
    size = domain_size(settings)
    cell = presets.cell_size(detail, *size)
    return max(side / grid.horizontal_cells(side, cell) for side in size)


def narrow_refusal(s):
    """Why the area is too narrow for its detail, or ''. The case tool solves a grid of half the cells first, with at least 16
    cells to a side; STEER needs that for a temperature that is held."""
    from steer_case import grid
    held = asks_temperature(s) and s["temperature"] == "frozen" or has_layers(s) and s["air"] == "unstable"
    if s["method"] == "quick" or not held:
        return ""
    size = domain_size(s)
    cells = [grid.horizontal_cells(side, presets.cell_size(s["detail"], *size)) for side in size]
    if grid.hierarchy_levels(*cells, 1024) > 1:
        return ""
    return "At this detail the area is only %d cells across, too few to hold the temperature. Choose more detail or an area less long." % min(cells)


def domain_top(relief, settings=None, base=0.0):
    """Height (m) of the domain: four times the relief in whole hundreds, at least LEAST_TOP and enough to hold the inversion
    that the settings give, over ground up to the relief when it is held and ``base`` over the lowest when it is solved."""
    high = TOP_PER_RELIEF * relief
    if settings is not None and gives_theta(settings):
        over = base if solves_theta(settings) else relief
        high = max(high, (over + sum(_above(settings)[:2])) / CLEAR_OF_DAMPING)
    return max(LEAST_TOP, 100.0 * math.ceil(high / 100.0 - 1.0e-9))


def case_description(s, title, files, relief, upstream=None, solver=None, rim="mean", iterations=MAX_ITERATIONS, base=0.0,
                     convergence=0.0, air=None):
    """The case description of checked settings.

    ``files``: terrain, and where the settings need them roughness (the ground of the domain), upstream (the map
    around it), trees and leaves. ``upstream``: one roughness length (m) for the arriving wind where the tool cannot
    take it from the map. ``air``: the profile of stable or unstable air over the ground upwind (arriving_air); without it
    the one over ``upstream`` or the site's one roughness. ``solver``: run.* keys. ``rim``: the elevation of the flat rim (m, the file's datum);
    ``base``: its height over the lowest ground. ``convergence``: the bearing of grid north from true north (degrees).
    With a wind file ``files`` also holds wind, the inflow table made from it, and ``upstream`` is needed."""
    problems = check(s)
    if problems:
        raise ValueError("; ".join(problems.values()))
    s = clock.with_length(s, upstream or ground_roughness(s) or MAP_Z0)
    size, width, top = domain_size(s), mean_width(s), domain_top(relief, s, base)
    stable, quick = is_stable(s), s["method"] == "quick"
    case = {
        "case": {"name": "run", "output_dir": ".", "description": title},
        "domain": {"center_lat_lon": [float(s["lat"]), float(s["lon"])], "half_width": [0.5 * side for side in size],
                   "top": top},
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
    elif has_layers(s) or gives_theta(s):
        air = air or arriving_air(s, upstream or ground_roughness(s) or MAP_Z0)
        solved = solves_theta(s)                                     # held air is held by its height above the ground
        if stable and not solved:
            wind.update(profile="gryning", obukhov_length=float("%.6g" % (1.0 / air.inv_L)))
        heights, theta = arriving_sounding(s, air, top, base if solved else 0.0)
        case["atmosphere"] = {"theta": THETA_KEYS["solved" if solved else "frozen"], "sounding": {
            "heights": heights, "theta": theta}}
    elif clock.used(s):
        case["stability"] = clock.section(s)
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


def _kind_of_air(s):
    if s["wind_from"] == "column":
        return ", by the column model"
    out = ""
    if clock.used(s):
        return ", " + clock.label(s)
    if has_layers(s):
        out = ", %s air (%s)" % (s["air"], "L %g m" % _strength(s) if s["strength_from"] == "length" else "Q %g K m/s" % _strength(s))
    if gives_theta(s):
        out += ", inversion of %g K at %g m" % (float(s["inversion_strength"]), float(s["inversion_base"]))
    return out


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
                                                   _kind_of_air(s))
    return "%s, %g km by %g km. %s%s. %s." % (
        s["place"] or "%.6g, %.6g" % (float(s["lat"]), float(s["lon"])), float(s["width_km"]), float(s["length_km"]), ground,
        trees, blows)
