"""The stability of the arriving air from the date, the time, the clouds and the wind (``stability`` in the case
description): the Pasquill class says which kind of air it is, and the energy balance of level ground how strong.

1. sun: its elevation at the domain's centre (slope_wind.sun_position), and from it and the cloud cover the sun's
   radiation Qsw on level ground (slope_wind.shortwave);
2. class: from Qsw, the cloud cover and the wind at 10 m by the table of WindNinja's stability.cpp
   (Stability::SetAlphaField, firelab/windninja commit ac9b6e22; a work of the US government, in the public domain).
   A, AB, B, BC, C and CD: unstable air; D: neutral; E and F: stable;
3. strength: the sensible heat flux Qh of the ground (slope_wind.heat_flux, WindNinja's cellDiurnal.cpp), and at night
   the Obukhov length L that goes with it (slope_wind.night_state).

The result is written as keys the case description already has, so that the run is the one they give by hand:

    neutral     none: the case as it is
    unstable    atmosphere.theta = surface_flux, atmosphere.surface_heat_flux = Qh/(rho cp)
    stable      wind.profile = gryning, wind.obukhov_length = L, atmosphere.theta = frozen and atmosphere.sounding,
                the temperature of surface_air.py

Around sunrise and sunset the class and the heat flux may disagree on the sign (the sun is up, but the ground still loses
more heat than it gets); the air is then neutral, and a note says so.

What differs from WindNinja: its table takes the wind at the height it is given at, this one the wind at 10 m, the height
Pasquill's classes are for (by the neutral log law while the sun is up, by the night's own wind law after). It takes the
sun on each cell's slope, this one on level ground, as there is one arriving wind. And it turns the class into a weight of
its mass-consistent adjustment, not into a temperature and a wind profile.
"""
import copy
import datetime
import math

import numpy as np

from . import gryning, slope_wind, surface_air, wind
from .errors import CaseError

KEY = "stability"
NEEDS = ("utc_offset", "air_temperature")
UNSTABLE, STABLE = ("A", "AB", "B", "BC", "C", "CD"), ("E", "F")
CLASS_HEIGHT = 10.0                 # m, of the wind of Pasquill's classes
CALM = 2.0                          # m/s at 10 m: below it, trial runs in heated or stable air did not all become steady
OFFSET_MAX = 4.0                    # h, of utc_offset from the longitude's own time, before a note asks to check it
HEIGHTS_DIGITS, THETA_DIGITS = 3, 5  # decimals of the sounding written into the deck
# atmosphere and wind keys the tool sets, so that the case may not
SETS = ("atmosphere.theta", "atmosphere.surface_heat_flux", "atmosphere.lapse_rate", "atmosphere.inversion.base",
        "atmosphere.inversion.thickness", "atmosphere.inversion.strength", "atmosphere.inversion.shape",
        "atmosphere.sounding.heights", "atmosphere.sounding.theta", "wind.obukhov_length")
DEPTHS = ("wind.boundary_layer_height", "wind.middle_length")      # of the profile that stable air takes
FIXED = ("abl.theta", "simplec.theta", "bc.theta_profile", "bc.theta_profile_z", "bc.surface_heat_flux", "bc.surface_stability",
         "forcing.gravity", "forcing.theta0")                      # steer_inputs that would change the air


def pasquill_class(shortwave, cloud, speed):
    """The class (A to F, or a pair) of the sun's radiation on the ground (W/m2), the cloud cover (0 to 1) and the wind
    (m/s): the table of WindNinja's Stability::SetAlphaField. A limit itself belongs to the higher wind and to the
    weaker sun."""
    if shortwave > 600.0:
        limits, names = (2.0, 3.0, 5.0), ("A", "AB", "B", "C")
    elif shortwave > 350.0:
        limits, names = (2.0, 3.0, 5.0, 6.0), ("AB", "B", "BC", "CD", "D")
    elif shortwave > 0.0:
        limits, names = (2.0, 5.0), ("B", "C", "D")
    elif cloud > 0.5:
        limits, names = (3.0,), ("E", "D")
    else:
        limits, names = (3.0, 5.0), ("F", "E", "D")
    return names[sum(speed >= limit for limit in limits)]


def _shape(z, z0, inv_l):
    """The wind at z over u*/kappa: the log law, with the night's stability function of slope_wind.night_state."""
    return math.log((z + z0) / z0) + 17.0 * (math.exp(-0.29 * z0 * inv_l) - math.exp(-0.29 * (z + z0) * inv_l))


class Air:
    """The arriving air at one moment.

    ``kind``: neutral, stable or unstable; ``name``: the Pasquill class; ``elevation`` of the sun (degrees); ``shortwave``
    (W/m2, on level ground); ``speed_10m`` (m/s); ``flux`` (W/m2) and ``kinematic_flux`` (K m/s) of the ground, positive
    up; ``inverse_length``: 1/L (1/m) of stable air, else None."""

    def __init__(self, utc, lat, lon, temperature, cloud, albedo, bowen, ground, speed, height, z0):
        self._others = (utc, lat, lon, temperature, cloud, albedo, bowen, ground), (height, z0)
        self.temperature, self.cloud = temperature, cloud
        _, self.elevation, intensity = slope_wind.sun_position(utc, lat, lon)
        level = np.zeros(1)
        light = slope_wind.light(level, level, 0.0, self.elevation, intensity, np.array([self.elevation <= 0.0]))
        self.shortwave = float(slope_wind.shortwave(light, cloud)[0])
        rough = np.array([z0])
        self.flux = float(slope_wind.heat_flux(light, temperature, cloud, albedo, bowen, ground, speed, height, rough)[0])
        inv_l = 0.0
        if self.flux < 0.0 and self.shortwave == 0.0:
            # with the wind as given: slope_wind.LEAST_WIND would make a calm night less stable than it is
            flux, inverse = slope_wind.night_state(level, temperature, cloud, speed, height, rough)
            self.flux, inv_l = float(flux[0]), float(inverse[0])
        self.speed_10m = speed * _shape(CLASS_HEIGHT, z0, inv_l) / _shape(height, z0, inv_l)
        self.name = pasquill_class(self.shortwave, cloud, self.speed_10m)
        self.kinematic_flux = self.flux / slope_wind.heat_capacity(temperature)
        self.by_class = "unstable" if self.name in UNSTABLE else "stable" if self.name in STABLE else "neutral"
        heats = {"unstable": self.flux > 0.0, "stable": self.flux < 0.0, "neutral": True}[self.by_class]
        self.kind = self.by_class if heats else "neutral"
        self.inverse_length = inv_l if self.kind == "stable" else None

    def with_wind(self, speed):
        """The air of the same moment with another wind (m/s) at the same height."""
        before, after = self._others
        return Air(*before, speed, *after)


def local_time(case):
    return slope_wind.local_time(case[KEY]["time"])


def _refusals(case, given, plan):
    """Why ``stability.time`` cannot be used in this case (a list)."""
    s, w = case[KEY], case["wind"]
    out = []
    when = local_time(case)
    if when is None:
        out.append("%s.time = '%s': must be a local date and time, YYYY-MM-DD HH:MM" % (KEY, s["time"]))
    elif not 1950 <= when.year <= 2050:
        out.append("%s.time = %s: the year must be 1950 to 2050 (the formulas for the sun)" % (KEY, s["time"]))
    out += ["%s.%s: required with %s.time" % (KEY, name, KEY) for name in NEEDS if s[name] is None]
    tag = "%s.time: " % KEY
    out += [tag + "not with %s (the tool sets the air's temperature and length)" % name for name in SETS if name in given]
    out += [tag + "not with steer_inputs.%s (the tool sets the air's temperature)" % name
            for name in FIXED if name in (case["steer_inputs"] or {})]
    if "wind.profile" in given and w["profile"] != "gryning":
        out.append(tag + "not with wind.profile = %s (leave it out, or give gryning; in stable air the tool takes gryning)"
                   % w["profile"])
    if w["drive"] != "inflow_only":
        out.append(tag + "not with wind.drive = %s" % w["drive"])
    if w["speed_grid"] is not None or w["direction_grid"] is not None:
        out.append(tag + "not with wind.speed_grid or wind.direction_grid (it needs one wind.speed at wind.height)")
    if w["upstream_roughness"] == "auto":
        out.append(tag + "not with wind.upstream_roughness = auto (each direction would have air of another strength; give "
                   "it a number)")
    if plan.frame.lat_lon is None:
        out.append(tag + "needs domain.center_lat_lon (the sun's position)")
    if "atmosphere.latitude" in given:
        out.append(tag + "not with atmosphere.latitude (that of domain.center_lat_lon is used)")
    if case[slope_wind.KEY]["time"] is not None:
        out.append(tag + "not with slope_wind.time (its layer joins a neutral wind)")
    if case["solver"]["mode"] == "mass_consistent":
        out.append(tag + "not with solver.mode = mass_consistent (the adjustment has no temperature)")
    return out


def apply(case, given, problems, plan):
    """(case, given) with the keys the air gives, copies where they differ; plan.air and plan.air_notes for the summary.
    Without ``stability.time`` both as they are."""
    s = case[KEY]
    plan.air, plan.air_notes = None, []
    if s["time"] is None:
        for name in s:
            if "%s.%s" % (KEY, name) in given:
                problems.append("%s.%s has no effect without %s.time" % (KEY, name, KEY))
        return case, given
    w, a = case["wind"], case["atmosphere"]
    z0 = w["upstream_roughness"] if w["upstream_roughness"] is not None else case["surface"]["roughness"]
    refused = _refusals(case, given, plan)
    if refused or w["speed"] is None or w["height"] is None or z0 is None:       # the last three: _resolve_wind says so
        problems += refused
        case, given = copy.deepcopy(case), given - set(SETS) - set(DEPTHS)
        for name in SETS:                                                        # one message for each key, not two
            _put(case, name, "neutral" if name == "atmosphere.theta" else "linear" if name.endswith("shape") else None)
        return case, given
    when = local_time(case)
    utc = when - datetime.timedelta(hours=s["utc_offset"])
    lat, lon = plan.frame.lat_lon
    try:
        air = Air(utc, lat, lon, s["air_temperature"] + 273.15, s["cloud_cover"], s["albedo"], s["bowen_ratio"],
                  s["ground_heat_fraction"], w["speed"], w["height"], z0)
        out, more = _keys(air, case, plan, z0, lat)
    except CaseError as err:
        problems += ["%s.time: %s" % (KEY, text) for text in err.problems]
        return case, given - set(DEPTHS)
    plan.air = air
    plan.air_notes = _notes(air, utc) + more
    if "%s.very_stable" % KEY in given and air.kind != "stable":
        plan.air_notes.append("%s.very_stable: not used, the air is not stable" % KEY)
    _put(out, KEY + ".time", when.strftime("%Y-%m-%d %H:%M:%S"))                 # as text in case_resolved.yaml
    if abs((s["utc_offset"] - lon / 15.0 + 12.0) % 24.0 - 12.0) > OFFSET_MAX:    # UTC+13 is UTC-11 a day later
        plan.air_notes.append("%s.utc_offset = %g: the sun's own time at %g degrees east is UTC%+.1f; check the sign"
                              % (KEY, s["utc_offset"], lon, lon / 15.0))
    if out["wind"]["profile"] != "gryning":
        unused = [name for name in DEPTHS if name in given]
        given = given - set(unused)
        plan.air_notes += ["%s: not used, the air is not stable" % name for name in unused]
    return out, given - {"atmosphere.reference_temperature"}                     # the sounding starts from it


def _put(case, name, value):
    *sections, key = name.split(".")
    for section in sections:
        case = case[section]
    case[key] = value


def _keys(air, case, plan, z0, lat):
    """(a copy of the case with the keys of the air, notes)."""
    w, a = case["wind"], case["atmosphere"]
    out, notes = copy.deepcopy(case), []
    if air.kind == "neutral":
        return out, notes
    if air.kind == "unstable":
        new = {"atmosphere.theta": "surface_flux", "atmosphere.surface_heat_flux": float("%.6g" % air.kinematic_flux)}
        if w["profile"] == "gryning":
            _check_heated_profile(new["atmosphere.surface_heat_flux"], case, z0, lat)
    else:
        if abs(lat) < gryning.LATITUDE_MIN:
            raise CaseError("stable air needs a place at least %g degrees from the equator (the depth of its layer)"
                            % gryning.LATITUDE_MIN)
        length = 1.0 / air.inverse_length
        if length < gryning.STABLE_L_MIN:
            if case[KEY]["very_stable"] == "refuse":
                try:
                    _night_profile(w["speed"], length, case, z0, lat)
                    limit = "%s.very_stable = limit (the air of %g m), " % (KEY, gryning.STABLE_L_MIN)
                except CaseError:
                    limit = ""                                           # refused as well: not a way out
                raise CaseError("on this night a wind of %g m/s at %g m has an Obukhov length of %.3g m; the wind profile's "
                                "data end at %g m. Give at least %.3g m/s, %sor leave out %s.time (neutral air)"
                                % (w["speed"], w["height"], length, gryning.STABLE_L_MIN,
                                   _least_wind(air, case, z0, lat), limit, KEY))
            notes.append("%s.very_stable = limit: an Obukhov length of %g m in place of %.3g m"
                         % (KEY, gryning.STABLE_L_MIN, length))
        try:
            length, prof = _night_profile(w["speed"], length, case, z0, lat)
        except CaseError as err:
            raise CaseError("on this night no wind profile has %g m/s at %g m (%s, at an Obukhov length of %.3g m, which grows "
                            "with the wind). Give at least %.3g m/s, or leave out %s.time (neutral air)"
                            % (w["speed"], w["height"], err.problems[0].rsplit(": ", 1)[-1],
                               max(length, gryning.STABLE_L_MIN), _least_wind(air, case, z0, lat), KEY))
        heights, theta = _rounded(*surface_air.sounding(prof, plan.top, theta0=a["reference_temperature"]))
        new = {"wind.profile": "gryning", "wind.obukhov_length": length, "atmosphere.theta": "frozen",
               "atmosphere.sounding.heights": heights, "atmosphere.sounding.theta": theta}
        notes.append("stability: the wind near the ground grows on its way in stable air: over 9 km of flat ground the wind at "
                     "10 m rose by 14 to 66 % in trials (docs/case_setup.rst, Limits)")
    for name, value in new.items():
        _put(out, name, value)
    notes.append("stability: set " + ", ".join("%s = %s" % (k, "%g to %g K" % (v[0], v[-1]) if k.endswith("sounding.theta")
                                                             else "0 to %g m" % v[-1] if isinstance(v, list)
                                                             else v if isinstance(v, str) else "%g" % v)
                                                for k, v in new.items()))
    return out, notes


def _rounded(heights, theta):
    """The sounding as the deck holds it; of heights that round to one, the last (the first is the ground, and kept)."""
    out = {}
    for z, t in zip(heights, theta):
        out[round(z, HEIGHTS_DIGITS)] = round(t, THETA_DIGITS)
    return list(out), list(out.values())


def _night_profile(speed, length, case, z0, lat):
    """(L, profile) of stable air with ``speed`` (m/s) at wind.height: L as the deck holds it, STABLE_L_MIN or more. Raises
    CaseError where no profile has that wind."""
    w, zi = case["wind"], case["wind"]["boundary_layer_height"]
    length = max(gryning.STABLE_L_MIN, float("%.6g" % length))
    return length, gryning.solve(speed, w["height"], z0, None if zi == "auto" else zi, w["middle_length"], length,
                                 wind.coriolis_parameter(lat), theta0=case["atmosphere"]["reference_temperature"])


def _least_wind(air, case, z0, lat):
    """The least wind (m/s, in steps of 0.1) at wind.height that this night takes: neutral air by its class, or an Obukhov
    length of STABLE_L_MIN or more and a profile that has the wind. High above the ground the second needs more wind."""
    for tenths in range(1, 1000):
        speed = tenths / 10.0
        trial = air.with_wind(speed)
        if trial.kind == "neutral":
            return speed
        if trial.inverse_length * gryning.STABLE_L_MIN <= 1.0:
            try:
                _night_profile(speed, 1.0 / trial.inverse_length, case, z0, lat)
                return speed
            except CaseError:
                pass
    raise CaseError("no wind up to 100 m/s has an Obukhov length of %g m or more" % gryning.STABLE_L_MIN)


def _check_heated_profile(flux, case, z0, lat):
    """gryning.py's data end at L = -50 m: over heated ground its wind has a least value."""
    w, zi = case["wind"], case["wind"]["boundary_layer_height"]
    try:
        gryning.solve(w["speed"], w["height"], z0, None if zi == "auto" else zi, w["middle_length"], None,
                      wind.coriolis_parameter(lat), heat_flux=flux, theta0=case["atmosphere"]["reference_temperature"])
    except CaseError as err:
        found = err.problems[0].rsplit(": ", 1)[-1]
        raise CaseError("with the heat flux of this time (%g K m/s), wind.profile = gryning has no wind of %g m/s at %g m (%s). "
                        "Leave out wind.profile (the log law), or give more wind" % (flux, w["speed"], w["height"], found))


def _notes(air, utc):
    out = ["stability: %s UTC, the sun %.2f degrees %s the horizon, %.4g W/m2 on level ground; %.3g m/s at 10 m: Pasquill "
           "class %s, %s air" % (utc.strftime("%Y-%m-%d %H:%M"), abs(air.elevation), "above" if air.elevation >= 0.0 else "below",
                                 air.shortwave, air.speed_10m, air.name, air.by_class)]
    text = "stability: heat flux of the ground %.3g W/m2 (%.3g K m/s)" % (air.flux, air.kinematic_flux)
    if air.inverse_length is not None:
        text += ", Obukhov length %.3g m" % (1.0 / air.inverse_length)
    out.append(text)
    if air.kind != air.by_class:
        out.append("stability: neutral air, as the class is %s and the ground %s the air (near sunrise or sunset, over bright "
                   "ground such as snow, or on a warm cloudy night)" % (air.by_class, "cools" if air.flux < 0.0 else "warms"))
    elif air.kind == "neutral":
        out.append("stability: neutral air by its class; the heat flux is not used")
    elif air.speed_10m < CALM:
        out.append("stability: less than %g m/s at 10 m in %s air: the run may not become steady" % (CALM, air.kind))
    return out
