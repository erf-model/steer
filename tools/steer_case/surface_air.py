"""The temperature of stable and unstable air over the wind profile of gryning.py, from its Obukhov length L.

It is that of the surface layer (Dyer 1974, the wall law's functions), with theta0 the temperature at the ground, Q the
ground's heat flux (K m/s, up) and theta* = -Q/u*:

    stable      d theta/dz = 5 theta*/(kappa L)        up to z = L (or the layer's top zi)
    unstable    theta = theta0 + theta*/kappa [ln(z/z0) - psi_h(z/L) + psi_h(z0/L)]     up to zi

The part of the stable profile near the ground that goes with ln z, theta*/kappa times a few, is left out. Above that layer
the temperature is constant, or, in stable air, rises by STABLE_LAPSE and higher up as the standard atmosphere.
"""
import math

import numpy as np

from . import gryning

STABLE_LAPSE = 0.01                 # K/m, above the layer that L describes, up to STABLE_DEPTH; FREE_LAPSE above
STABLE_DEPTH = 1000.0               # m above the ground that the air arrives over
FREE_LAPSE = 0.0033                 # K/m, of the potential temperature: the standard atmosphere's, g/cp - 0.0065
THETA = 300.0                       # K, at the ground


def heat_flux(prof, theta0=THETA):
    return -prof.ustar ** 3 * theta0 * prof.inv_L / (prof.kappa * gryning.GRAVITY)


def psi_h(zeta):
    """Dyer's (1974) stability function of heat for zeta <= 0: 2 ln((1 + sqrt(1 - 16 zeta))/2)."""
    return 2.0 * math.log(0.5 * (1.0 + math.sqrt(1.0 - 16.0 * zeta)))


def steepness(prof, theta0):
    """d theta/dz (K/m) of stable air in the layer that L describes."""
    return gryning.STABLE_B * -heat_flux(prof, theta0) / prof.ustar * prof.inv_L / prof.kappa


def _surface_layer(prof, theta0):
    """(heights, temperature less that of the ground) of the part that L describes; constant above."""
    if prof.inv_L == 0.0:
        return [0.0], [0.0]
    if prof.inv_L > 0.0:
        kink = min(1.0 / prof.inv_L, prof.zi)
        return [0.0, kink], [0.0, steepness(prof, theta0) * kink]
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
