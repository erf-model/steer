"""Atmosphere helpers: the reference sounding and the Rayleigh layer.

The sounding of a linear inversion (amrTerrain's inversionHeight, inversionWidth,
inversionStrength and lapseRate) is piecewise linear:

    theta = T0                                 0 <= z <= base
    theta = T0 + strength (z - base)/thickness base <= z <= base + thickness
    theta = T0 + strength + lapse (z - base - thickness)   above

STEER interpolates ``bc.theta_profile`` linearly between its heights, so the
four corner points give this profile exactly.

The smooth inversion is the profile of Rampanelli and Zardi (2004), A method to determine the capping inversion of the
convective boundary layer, J. Appl. Meteorol. 43, 925-933 (Eqs. 2, 3, 9 and 12):

    theta = T0 + a (tanh(eta) + 1)/2 + b (ln(2 cosh(eta)) + eta)/2,   eta = (z - l)/(c thickness),   c = 1/3

with l = base + thickness/2 and, for the lines of the linear one below and above it,

    b = c lapse thickness,   a = strength - lapse thickness/2.

(b is the paper's Eq. 8, which gives d theta/dz = lapse aloft; its Eq. 14 has a factor 1/2 for c.)
"""
import math

from .errors import CaseError


def inversion_sounding(reference_temperature, top, base=None, thickness=None, strength=None, lapse_rate=None):
    """Heights and theta of the corner points, from the ground to ``top``."""
    t0 = float(reference_temperature)
    lapse = float(lapse_rate or 0.0)
    if base is None:
        if lapse == 0.0:
            return [0.0], [t0]
        return [0.0, top], [t0, t0 + lapse * top]
    thickness = float(thickness)
    strength = float(strength)
    if base + thickness >= top:
        raise CaseError("atmosphere.inversion: base + thickness = %g m reaches the top of the domain (domain.top = %g m)"
                        % (base + thickness, top))
    heights = [0.0, base, base + thickness, top]
    theta = [t0, t0, t0 + strength, t0 + strength + lapse * (top - base - thickness)]
    return heights, theta


SMOOTH_C = 1.0 / 3.0      # c, for the paper's xi = 1.5
SMOOTH_REACH = 4.0        # |eta| of the ends: the curve is within 3.4e-4 a + 1.7e-4 b of its straight lines there
SMOOTH_STEP = 0.2         # of eta: linear between the points, the curve is within 2e-3 a + 3e-3 b
SMOOTH_THINNEST = 1.0     # m: thinner, the points' heights run together in single precision


def smooth_sounding(reference_temperature, top, base, thickness, strength, lapse_rate=None):
    """Heights and theta of the mixed layer with a smooth inversion, from the ground to ``top``."""
    t0, lapse = float(reference_temperature), float(lapse_rate or 0.0)
    middle, scale = base + 0.5 * thickness, SMOOTH_C * thickness
    a, b = strength - 0.5 * lapse * thickness, scale * lapse
    if thickness < SMOOTH_THINNEST:
        raise CaseError("atmosphere.inversion.thickness = %g m: with shape = smooth it must be at least %g m"
                        % (thickness, SMOOTH_THINNEST))
    if a < -1.0e-9 * strength:
        raise CaseError("atmosphere.inversion.strength = %g K: with shape = smooth it must be at least half the lapse rate "
                        "times the thickness (%g K: no jump, the mixed layer grown into the air above it)"
                        % (strength, 0.5 * lapse * thickness))
    a = max(a, 0.0)                   # round-off of a strength of exactly half
    end = middle + SMOOTH_REACH * scale
    if end >= top:
        raise CaseError("atmosphere.inversion: with shape = smooth the inversion ends at %g m, which reaches the top of the "
                        "domain (domain.top = %g m)" % (end, top))

    def theta(z):
        eta = (z - middle) / scale
        return t0 + 0.5 * a * (math.tanh(eta) + 1.0) + 0.5 * b * (math.log(2.0 * math.cosh(eta)) + eta)

    start = middle - SMOOTH_REACH * scale
    count = int(round(2.0 * SMOOTH_REACH / SMOOTH_STEP))
    inner = [middle + scale * (i * SMOOTH_STEP - SMOOTH_REACH) for i in range(count + 1)]
    if start > 0.0:
        heights = [0.0] + inner[:-1]
        values = [t0, t0] + [theta(z) for z in inner[1:-1]]
    else:
        heights = [0.0] + [z for z in inner[:-1] if z > 1.0e-6 * scale]
        values = [theta(z) for z in heights]

    def aloft(z):
        return t0 + a + lapse * (z - middle)
    return heights + [end, float(top)], values + [aloft(end), aloft(top)]


def check_sounding(heights, theta, top):
    """Refuse a sounding STEER would refuse: heights from 0, strictly increasing, equal lengths."""
    if len(heights) != len(theta):
        raise CaseError("atmosphere.sounding: heights has %d values and theta %d; they must be equal in number"
                        % (len(heights), len(theta)))
    if heights[0] != 0.0:
        raise CaseError("atmosphere.sounding.heights: the first height must be 0 (it is %g)" % heights[0])
    for a, b in zip(heights[:-1], heights[1:]):
        if b <= a:
            raise CaseError("atmosphere.sounding.heights: must increase strictly (%g then %g)" % (a, b))
    if heights[-1] < top:
        raise CaseError("atmosphere.sounding.heights: the last height, %g m, is below the top of the domain (%g m)"
                        % (heights[-1], top))


def is_uniform(theta):
    return all(t == theta[0] for t in theta)


def never_falls(theta):
    return all(b >= a for a, b in zip(theta[:-1], theta[1:]))


def gradient_at_top(heights, theta):
    """d theta / dz of the sounding's last segment (0 for a single point)."""
    if len(heights) < 2:
        return 0.0
    return (theta[-1] - theta[-2]) / (heights[-1] - heights[-2])
