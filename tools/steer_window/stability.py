"""How stable the arriving air is (no Qt): the Obukhov length L or the ground's heat flux Q, the wind profile and the
temperature that go with it, and what is refused.

L and Q are one quantity once the wind is known. With u* the friction velocity of the arriving wind, theta0 the
temperature at the ground, kappa = 0.41 and g = 9.81 m/s2,

    Q = - u*^3 theta0 / (kappa g L)          (K m/s, up from the ground; Q < 0 and L > 0 in stable air)

The wind profile is that of steer_case/gryning.py, which finds u* from the wind at one height and from L or Q. The
temperature is that of the surface layer over the same ground (Dyer 1974, the wall law's functions), theta* = -Q/u*:

    stable      d theta/dz = 5 theta*/(kappa L)        up to z = L (or the layer's top zi)
    unstable    theta = theta0 + theta*/kappa [ln(z/z0) - psi_h(z/L) + psi_h(z0/L)]     up to zi

The part of the stable profile near the ground that goes with ln z, theta*/kappa times a few, is left out. Above that layer the
temperature is constant, or, in stable air, rises by STABLE_LAPSE and higher up as the standard atmosphere; the user may give an inversion and the lapse rate over it
instead, in air of any kind.
"""
import math

import numpy as np

from steer_case import CaseError, gryning
from steer_case import wind as wind_mod

from .windfile import FREE_LAPSE

AIRS = ("neutral", "stable", "unstable")
GIVEN = {"length": "obukhov_length", "flux": "heat_flux"}        # how the strength is given: its setting
START = {"stable": {"obukhov_length": 100.0, "heat_flux": -0.02}, "unstable": {"obukhov_length": -100.0, "heat_flux": 0.1}}
WEAKEST = 10000.0                   # m: |L|; farther from 0 the air is neutral
LENGTHS = {"stable": (gryning.STABLE_L_MIN, WEAKEST), "unstable": (-WEAKEST, gryning.UNSTABLE_L_MAX)}       # m
FLUXES = {"stable": (-0.048, -0.001), "unstable": (0.001, 0.5)}         # K m/s: a clear night's most, a desert noon's
LATITUDE = 20.0                     # the layer the wind is known in, 0.1 u*/|f| deep, is over 800 m nearer the equator
STABLE_LAPSE = 0.01                 # K/m, above the layer that L describes, up to STABLE_DEPTH; FREE_LAPSE above
STEEPEST = 0.2                      # K/m: more than the strongest inversions over a layer 10 m deep or more
STABLE_DEPTH = 1000.0               # m above the ground that the air arrives over
THETA = 300.0                       # K, at the ground
WATTS = 1200.0                      # W/m2 for 1 K m/s: 1.2 kg/m3 times 1005 J/(kg K), rounded
SCAN = 400


def coriolis(lat):
    return wind_mod.coriolis_parameter(lat)


def value_refusal(air, given, value):
    """Why ``value`` (a number or None) cannot be the strength of the air, or ''."""
    if given == "length":
        low, high = LENGTHS[air]
        if value is None or not low <= value <= high:
            return "The Obukhov length of %s air must be between %g and %g m." % (air, low, high)
        return ""
    low, high = FLUXES[air]
    if value is None or not low <= value <= high:
        return "The heat flux of %s air must be between %g and %g K m/s: it %s the ground." % (
            air, low, high, "goes into" if air == "stable" else "comes from")
    return ""


def profile(speed, height, z0, lat, given, value, theta0=THETA):
    """The gryning.Profile with ``speed`` at ``height`` over ground of roughness ``z0``; CaseError when there is none."""
    return gryning.solve(speed, height, z0, f=coriolis(lat), theta0=theta0,
                         **{"obukhov" if given == "length" else "heat_flux": value})


def heat_flux(prof, theta0=THETA):
    return -prof.ustar ** 3 * theta0 * prof.inv_L / (prof.kappa * gryning.GRAVITY)


def _at(ustar, z0, f, given, value, theta0=THETA):
    """The profile of a friction velocity."""
    inv_L = 1.0 / value if given == "length" else -wind_mod.KAPPA * gryning.GRAVITY * value / (theta0 * ustar ** 3)
    return gryning.Profile(ustar, z0, gryning.HEIGHT_C * ustar / f, gryning.inverse_middle_length(ustar, z0, f, inv_L), inv_L)


def _least(height, z0, f, given, value, theta0=THETA):
    """The least wind (m/s) at ``height`` with this strength: a calmer one ends below ``height``, has an L nearer 0 than
    the profile's data, or a temperature that rises faster than STEEPEST."""
    ustar = 1.001 * height * f / gryning.HEIGHT_C
    if given == "flux":
        nearest = abs(gryning.STABLE_L_MIN if value < 0.0 else gryning.UNSTABLE_L_MAX)
        ustar = max(ustar, 1.001 * (nearest * wind_mod.KAPPA * gryning.GRAVITY * abs(value) / theta0) ** (1.0 / 3.0))
        if value < 0.0:                                         # 5 theta*/(kappa L) = 5 g Q^2/(theta0 u*^4)
            ustar = max(ustar, 1.001 * (gryning.STABLE_B * gryning.GRAVITY * value * value / (theta0 * STEEPEST)) ** 0.25)
    return min(_at(ustar * 10.0 ** (n / float(SCAN)), z0, f, given, value, theta0).speed(height) for n in range(SCAN))


def refusal(air, given, value, speed, height, z0, lat, theta0=THETA):
    """Why this wind cannot have air of this strength over ground of roughness ``z0``, or ''."""
    f = abs(coriolis(lat))
    called = "a calm night" if air == "stable" else "a sunny day"
    steep = False
    if air == "stable" and given == "length":                   # more wind than the ground can cool
        most_ustar = (-FLUXES["stable"][0] * wind_mod.KAPPA * gryning.GRAVITY * value / theta0) ** (1.0 / 3.0)
        steepest_ustar = wind_mod.KAPPA * value * math.sqrt(STEEPEST * gryning.GRAVITY / (gryning.STABLE_B * theta0))
        steep = steepest_ustar < most_ustar                     # 5 theta*/(kappa L) = 5 u*^2 theta0/(kappa^2 g L^2)
        most_ustar = min(most_ustar, steepest_ustar)
        top = gryning.HEIGHT_C * most_ustar / f
        if height >= top:
            return "On a calm night this wind is known only up to about %d m. Give it at a lower height, such as 10 m." % top
        most = _at(most_ustar, z0, f, given, value, theta0).speed(height)
        if speed > most * (1.0 + 1.0e-9):
            if steep:
                return ("With this Obukhov length and a wind of %g m/s at %g m the air would warm by more than %g K per metre of "
                        "height. Give at most %.1f m/s, or a larger Obukhov length."
                        % (speed, height, STEEPEST, math.floor(10.0 * most + 1.0e-6) / 10.0))
            return ("A wind of %g m/s at %g m mixes the air, also on a clear night. Choose windy or cloudy, give at most "
                    "%.1f m/s, or give a larger Obukhov length." % (speed, height, math.floor(10.0 * most + 1.0e-6) / 10.0))
    try:
        prof = profile(speed, height, z0, lat, given, value, theta0)
        if air == "stable" and given == "flux" and _steepness(prof, theta0) > STEEPEST * (1.0 + 1.0e-9):
            raise CaseError("the temperature rises too fast")
    except CaseError:
        least = math.ceil(10.0 * _least(height, z0, f, given, value, theta0)) / 10.0
        if given == "length":
            return ("On %s a wind of %g m/s does not reach %g m. Give the wind at a lower height, such as 10 m, or at "
                    "least %.1f m/s." % (called, speed, height, least))
        return ("On %s with this heat flux the wind at %g m is at least %.1f m/s. Give more wind, or a heat flux nearer 0."
                % (called, height, least))
    most = FLUXES["unstable"][1]
    if air == "unstable" and heat_flux(prof, theta0) > most * (1.0 + 1.0e-9):
        return ("With this Obukhov length a wind of %g m/s needs a heat flux of %.2g K m/s from the ground; the sun gives at "
                "most %g. Give less wind, or an Obukhov length farther from 0, or choose windy or cloudy." % (speed, heat_flux(prof, theta0), most))
    return ""


def words(prof, theta0=THETA):
    """L, Q and the layer of a profile, for the page."""
    flux = heat_flux(prof, theta0)
    return ("Obukhov length %.3g m, heat flux %.2g K m/s (about %.2g W/m²), friction velocity %.2g m/s."
            % (1.0 / prof.inv_L, flux, WATTS * flux, prof.ustar))


def psi_h(zeta):
    """Dyer's (1974) stability function of heat for zeta <= 0: 2 ln((1 + sqrt(1 - 16 zeta))/2)."""
    return 2.0 * math.log(0.5 * (1.0 + math.sqrt(1.0 - 16.0 * zeta)))


def log_law(speed, height, z0):
    """The neutral profile of the case tool's log law, with the same k at every height."""
    return gryning.Profile(wind_mod.KAPPA * speed / math.log((height + z0) / z0), z0, math.inf)


def _steepness(prof, theta0):
    """d theta/dz (K/m) of stable air in the layer that L describes."""
    return gryning.STABLE_B * -heat_flux(prof, theta0) / prof.ustar * prof.inv_L / prof.kappa


def _surface_layer(prof, theta0):
    """(heights, temperature less that of the ground) of the part that L describes; constant above."""
    if prof.inv_L == 0.0:
        return [0.0], [0.0]
    if prof.inv_L > 0.0:
        kink = min(1.0 / prof.inv_L, prof.zi)
        return [0.0, kink], [0.0, _steepness(prof, theta0) * kink]
    star = -heat_flux(prof, theta0) / prof.ustar
    heights = [float(z) for z in np.geomspace(max(1.0, 2.0 * prof.z0), prof.zi, 16)]
    return [0.0] + heights, [0.0] + [
        star / prof.kappa * (math.log(z / prof.z0) - psi_h(z * prof.inv_L) + psi_h(prof.z0 * prof.inv_L)) for z in heights]


def sounding(prof, top, base=0.0, theta0=THETA, above=None):
    """(heights (m), potential temperatures (K)) from 0 to twice ``top``, so that no rounding ends it below the top. The part
    over the top goes on with the slope that stable or stratified air has there: the case tool takes it for the gradient at the top.

    ``above``: (the height (m) at which an inversion starts, its width (m), its strength (K), the lapse rate (K/m) over it),
    added to the layer that L describes, which ends at the inversion; None: STABLE_LAPSE and FREE_LAPSE over that layer in stable
    air, else nothing. ``base``: the height over 0 of the ground that the air arrives over, from which all of these heights are
    measured."""
    layer, rise = _surface_layer(prof, theta0)
    stable, end = prof.inv_L > 0.0, top - base
    if above:
        start, width, strength, lapse = above
        steps = [(0.0, 0.0), (start, 0.0), (start + width, strength)]
        highest = start
    else:
        foot = layer[-1]
        steps = [(0.0, 0.0), (foot, 0.0)]
        if stable and foot < STABLE_DEPTH:
            steps.append((STABLE_DEPTH, STABLE_LAPSE * (STABLE_DEPTH - foot)))
        lapse, highest = FREE_LAPSE if stable else 0.0, foot
    at, over = zip(*steps)

    def theta_at(z):
        return (theta0 + low + float(np.interp(min(z, highest), layer, rise)) + float(np.interp(z, at, over))
                + lapse * max(0.0, z - at[-1]))

    low = STABLE_LAPSE * base if stable else 0.0
    heights = sorted({0.0, end} | {z for z in (*layer, *at) if z < end})
    heights = [z for n, z in enumerate(heights) if n == 0 or z > heights[n - 1] + 1.0e-6]
    theta = [theta_at(z) for z in heights]
    slope = max(0.0, theta[-1] - theta[-2]) / (heights[-1] - heights[-2])
    heights.append(end + top)
    theta.append(theta[-1] + slope * top)
    if base > 0.0:
        return [0.0] + [base + z for z in heights], [theta0] + theta
    return heights, theta
