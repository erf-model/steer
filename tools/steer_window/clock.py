"""The arriving air from the date, the time and the clouds (no Qt): the settings of the page's choice "From the date, time and
clouds" (air = clock), over the case tool's ``stability`` section (steer_case/stability.py), which does the work.

The kind of air depends on the wind and on the ground upwind, so it is known only with that ground's roughness z0:

    neutral, unstable, and stable air that is held     the case has the section as it is, and the case tool sets the rest
    stable air whose temperature is solved             the section holds the temperature, so the window takes its Obukhov
                                                       length and writes the case it writes for a length typed by hand
"""
import datetime
import math

from steer_case import CaseError, gryning, slope_wind
from steer_case import stability as tool
from steer_case.schema import SPEC

from . import stability

AIR = "clock"                       # the setting "air"
NUMBERS = {"utc_offset": "The UTC offset", "air_temperature": "The air temperature", "cloud_cover": "The cloud cover"}
FIELDS = ("local_time", *NUMBERS)
KEYS = SPEC[tool.KEY]               # the case tool's ranges and defaults
YEARS = (1950, 2050)
FORM = "2026-07-15 14:00"
MOST_WIND = 60.0                    # m/s: settings.SPEEDS


def used(s):
    return s["wind_from"] == "described" and s["air"] == AIR


def check(s, problems):
    """Add what is wrong with the fields themselves."""
    from .settings import number
    when = slope_wind.local_time(s["local_time"])
    if when is None:
        problems["local_time"] = "Give the local date and time as year-month-day hour:minute, such as %s." % FORM
    elif not YEARS[0] <= when.year <= YEARS[1]:
        problems["local_time"] = "The year must be between %d and %d." % YEARS
    for name, what in NUMBERS.items():
        value, key = number(s[name]), KEYS[name]
        if value is None:
            problems[name] = "%s must be a number." % what
        elif not key.lo <= value <= key.hi:
            problems[name] = "%s must be between %g and %g%s." % (what, key.lo, key.hi, " " + key.unit if key.unit else "")


def utc(s):
    return slope_wind.local_time(s["local_time"]) - datetime.timedelta(hours=float(s["utc_offset"]))


def _air(s, speed, height, z0):
    return tool.Air(utc(s), float(s["lat"]), float(s["lon"]), float(s["air_temperature"]) + 273.15, float(s["cloud_cover"]),
                    KEYS["albedo"].default, KEYS["bowen_ratio"].default, KEYS["ground_heat_fraction"].default, speed, height, z0)


def air(s, z0):
    """The case tool's Air of checked settings over ground of roughness ``z0``."""
    return _air(s, float(s["speed"]), float(s["height"]), z0)


def may_be_stable(s, z0):
    """Whether the air of this time is stable over ground of roughness ``z0``. Without it (None: a map, not read yet), or with a
    wind that is not right yet, whether no sunlight reaches the ground: only then can the air be stable."""
    from .settings import HEIGHTS, SPEEDS, number
    wrong = {}
    check(s, wrong)
    if wrong:
        return False
    try:
        if _air(s, 5.0, 10.0, 0.1).shortwave > 0.0:
            return False
    except (CaseError, ArithmeticError, TypeError, ValueError):                 # a place that is not right yet
        return False
    for name, (low, high) in (("speed", SPEEDS), ("height", HEIGHTS)):
        value = number(s[name])                     # the night's balance does not settle without a wind, and takes seconds to say so
        if value is None or not low <= value <= high:
            return True
    try:
        return z0 is None or air(s, z0).kind == "stable"
    except (CaseError, ArithmeticError, TypeError, ValueError):
        return True


def length(got):
    """The Obukhov length (m) of stable air, as the case tool writes it."""
    return max(gryning.STABLE_L_MIN, float("%.6g" % (1.0 / got.inverse_length)))


def _fails(s, speed, z0):
    """(why there is no wind profile with ``speed``: "calm", "high" or "", the Air)."""
    height, got = float(s["height"]), _air(s, speed, float(s["height"]), z0)
    if got.kind != "stable":
        return "", got
    if 1.0 / got.inverse_length < gryning.STABLE_L_MIN:
        return "calm", got
    try:
        stability.profile(speed, height, z0, float(s["lat"]), "length", length(got))
    except CaseError:
        return "high", got
    return "", got


def _enough(s, z0):
    """A wind over the one given that this night takes, to 0.1 m/s, where 0.1 m/s less is not enough; None up to MOST_WIND."""
    first, most = math.floor(10.0 * float(s["speed"])) + 1, int(10 * MOST_WIND)
    for coarse in (*range(first, most, 10), most):              # by 1 m/s, then by 0.1 within the last of them
        if not _fails(s, 0.1 * coarse, z0)[0]:
            return next(0.1 * n for n in range(max(first, coarse - 9), coarse + 1) if not _fails(s, 0.1 * n, z0)[0])
    return None


def refusal(s, z0):
    """Why the case tool cannot make the air of this time over ground of roughness ``z0``, or ''."""
    speed, height = float(s["speed"]), float(s["height"])
    try:
        why, got = _fails(s, speed, z0)
        if got.kind == "stable" and abs(float(s["lat"])) < stability.LATITUDE:
            return "At this time the air is stable, and stable air needs a place at least %g degrees from the equator." % stability.LATITUDE
        if not why:
            return ""
        least = _enough(s, z0)
    except CaseError as err:
        return "The air of this time cannot be worked out: %s." % "; ".join(err.problems)
    advice = ("Give at least %.1f m/s" % least if least else "Give more wind") + (
        ", the wind at a lower height such as 10 m, or another time." if height > 10.0 else ", or another time.")
    if why == "calm":
        return ("At this time a wind of %g m/s at %g m is too calm: the air is so stable (Pasquill class %s, Obukhov length %.2g m) "
                "that its wind profile is not known. %s" % (speed, height, got.name, 1.0 / got.inverse_length, advice))
    return "In the stable air of this time a wind of %g m/s does not reach %g m. %s" % (speed, height, advice)


def words(s, z0):
    """The class, the sun and the heat flux, for the page."""
    got = air(s, z0)
    out = "%s air, Pasquill class %s. " % (got.kind.capitalize(), got.name)
    out += "The sun is %.0f° %s the horizon. " % (abs(got.elevation), "above" if got.elevation >= 0.0 else "below")
    out += "The ground %s the air by %.0f W/m² (%.2g K m/s)" % (
        "cools" if got.flux < 0.0 else "warms", abs(got.flux), abs(got.kinematic_flux))
    if got.kind == "stable":
        out += ", Obukhov length %.3g m." % length(got)
    elif got.kind == "unstable":
        out += "."
    else:
        out += ", which the run leaves out."
    if got.kind != got.by_class:
        out += " The class alone would give %s air, but the ground %s it, so the air is taken as neutral." % (
            got.by_class, "cools" if got.flux < 0.0 else "warms")
    return out


def _speed_10m(s, got, z0):
    """The wind (m/s) at 10 m: the lower of the ground's balance and, in stable air, of the profile that arrives."""
    if got.kind != "stable":
        return got.speed_10m
    arrives = stability.profile(float(s["speed"]), float(s["height"]), z0, float(s["lat"]), "length", length(got))
    return min(got.speed_10m, float(arrives.speed(tool.CLASS_HEIGHT)))


def warning(s, z0):
    """What to look at again, or ''."""
    got, own, out = air(s, z0), float(s["lon"]) / 15.0, []
    if abs((float(s["utc_offset"]) - own + 12.0) % 24.0 - 12.0) > tool.OFFSET_MAX:       # a day apart across the date line
        out.append("The sun's own time at this place is UTC%+d. Check the UTC offset and its sign." % round(own))
    if s["ground"] == "water":
        out.append("The heat flux is that of land: water warms and cools the air much less.")
    if got.kind != "neutral" and _speed_10m(s, got, z0) < tool.CALM:
        out.append("With less than %g m/s at 10 m in %s air the run may not become steady." % (tool.CALM, got.kind))
    if got.kind == "unstable":
        out.append("The ground of the site warms the air too. Over steep hills such a run may not become steady.")
    if got.kind == "stable":
        out.append("In stable air the wind near the ground grows on its way over the site: read it as an upper estimate.")
    return " ".join(out)


def _time(s):
    """The time as the case has it: as it was read, not as it was typed."""
    when = slope_wind.local_time(s["local_time"])
    return when.strftime("%Y-%m-%d %H:%M:%S" if when.second else "%Y-%m-%d %H:%M")


def section(s):
    """The ``stability`` section of the case."""
    return dict({"time": _time(s)}, **{name: float(s[name]) for name in NUMBERS})


def with_length(s, z0):
    """The settings of the case the window writes itself: stable air to be solved, by the Obukhov length of this time. Any
    others as they are."""
    if not used(s) or s["temperature"] != "solved":
        return s
    got = air(s, z0)
    if got.kind != "stable":
        return s
    return dict(s, air="stable", strength_from="length", obukhov_length=length(got), theta_from="auto")


def label(s):
    return "air of %s (UTC%+g, %g °C, cloud cover %g)" % (
        _time(s), float(s["utc_offset"]), float(s["air_temperature"]), float(s["cloud_cover"]))
