"""The wind profile of the whole boundary layer of Gryning et al. (2007), written as an inflow table.

Gryning, S.-E., Batchvarova, E., Bruemmer, B., Joergensen, H., Larsen, S. (2007): On the extension of the wind
profile over homogeneous terrain beyond the surface boundary layer. Boundary-Layer Meteorol. 124, 251-268,
doi:10.1007/s10546-007-9166-9. "Eq." below is an equation of that paper.

The friction velocity falls linearly to 0 at the boundary layer's height zi (Eq. 3 with alpha = 1) and the length
scale is the inverse sum of a surface, a middle (M, the paper's L_MBL) and an upper part (Eq. 4). With z above the
ground, L the Obukhov length and u* the friction velocity at the ground,

    U(z) = u*/kappa [ ln((z + z0)/z0) + s(z) + z/M - z^2/(2 M zi) ],   z <= zi;   U(z) = U(zi) above,

    s = 0                                neutral   (Eq. 8)
    s = 5 z/L (1 - z/(2 zi))             L > 0     (Eq. 15)
    s = -psi(z/L)                        L < 0     (Eqs. 20, 21)

Three choices the paper leaves open or makes differently:
* ln((z + z0)/z0), STEER's log law, for the paper's ln(z/z0): the wind is 0 at z = 0, and STEER's log law comes back
  as M grows;
* the paper writes the stable constant as b, without a value; 5 is Dyer's (1974), and STEER's wall law's;
* STEER's kappa (0.41).

M is given, infinite, or the paper's fit (Eq. 31, with y = u*/(|f| L)):

    u*/(|f| M) = (55 - 2 ln(u*/(|f| z0))) exp(-y^2/400)

zi is given or 0.1 u*/|f| (Eq. 26 with the paper's c = 0.1).
"""
import math

from . import wind
from .errors import CaseError

STABLE_B = 5.0            # b of Eq. 12
UNSTABLE_A = 12.0         # -a of Eq. 16
HEIGHT_C = 0.1            # c of Eq. 26
STABLE_L_MIN = 10.0       # the paper's data: 10 m < L in stable air,
UNSTABLE_L_MAX = -50.0    # L < -50 m in unstable air (Table 1)
CMU0 = 0.5562             # turb.Cmu0's default
GRAVITY = 9.81            # forcing.gravity's default
LOWEST_SPEED_10M = 3.0    # m/s: the paper's data have more at 10 m
TABLE_RATIO = 1.03        # ratio of the table's heights: linear between them, the log is within 1.2e-4 (u*/kappa units)
USTAR_RANGE = (1.0e-3, 20.0)   # m/s: where u* is looked for
SCAN = 800


def psi_unstable(zeta):
    """Eq. 20, zeta = z/L <= 0."""
    x = (1.0 - UNSTABLE_A * zeta) ** (1.0 / 3.0)
    root3 = math.sqrt(3.0)
    return 1.5 * math.log((1.0 + x + x * x) / 3.0) - root3 * math.atan((1.0 + 2.0 * x) / root3) + math.pi / root3


def inverse_middle_length(ustar, z0, f, inv_L):
    """1/M of Eq. 31 (1/m); |f| is used, so it holds in both hemispheres."""
    f = abs(f)
    rossby = ustar / (f * z0)
    y = ustar * inv_L / f
    return f / ustar * (55.0 - 2.0 * math.log(rossby)) * math.exp(-y * y / 400.0)


class Profile:
    """One profile: u* (m/s), z0, zi (m), 1/M and 1/L (1/m)."""

    def __init__(self, ustar, z0, zi, inv_M=0.0, inv_L=0.0, kappa=wind.KAPPA):
        self.ustar, self.z0, self.zi, self.inv_M, self.inv_L, self.kappa = ustar, z0, zi, inv_M, inv_L, kappa

    def shape(self, z):
        """kappa U / u*."""
        z = min(z, self.zi)
        s = math.log((z + self.z0) / self.z0) + z * self.inv_M * (1.0 - 0.5 * z / self.zi)
        if self.inv_L > 0.0:
            s += STABLE_B * z * self.inv_L * (1.0 - 0.5 * z / self.zi)
        elif self.inv_L < 0.0:
            s -= psi_unstable(z * self.inv_L)
        return s

    def speed(self, z):
        return self.ustar / self.kappa * self.shape(z)

    def tke(self, z, floor=0.0):
        """k = u*(z)^2 / Cmu0^2 with the paper's u*(z) = u* (1 - z/zi): the closure's equilibrium for that stress."""
        local = self.ustar * max(0.0, 1.0 - z / self.zi)
        return max(floor, (local / CMU0) ** 2)

    def heights(self, top, extra=()):
        """0, a geometric series from z0/10 to the top, zi and the heights of ``extra`` inside."""
        z = [0.0]
        step = 0.1 * self.z0
        while step < top:
            z.append(step)
            step *= TABLE_RATIO
        z += [h for h in (self.zi,) + tuple(extra) if 0.0 < h < top] + [float(top)]
        z.sort()
        out = [z[0]]
        for h in z[1:]:
            if h > out[-1] * (1.0 + 1.0e-9):
                out.append(h)
        return out


def _candidate(ustar, z0, zi, middle, inv_L, f, heat_flux, theta0):
    """The Profile of a trial u*, or None where it leaves the ranges."""
    if heat_flux is not None:
        inv_L = -wind.KAPPA * GRAVITY * heat_flux / (theta0 * ustar ** 3)      # Eq. 10
        if inv_L > 1.0 / STABLE_L_MIN or inv_L < 1.0 / UNSTABLE_L_MAX:
            return None
    height = zi if zi is not None else HEIGHT_C * ustar / abs(f)
    if middle == "auto":
        inv_M = inverse_middle_length(ustar, z0, f, inv_L)
        if inv_M < 0.0:
            return None
    else:
        inv_M = 0.0 if middle == "none" else 1.0 / middle
    return Profile(ustar, z0, height, inv_M, inv_L)


def solve(speed, height, z0, zi=None, middle="auto", obukhov=None, f=None, heat_flux=None, theta0=300.0):
    """The Profile with ``speed`` at ``height``.

    zi (m) or None for 0.1 u*/|f|; middle (m), "auto" (Eq. 31) or "none"; obukhov (m) or None (neutral), or
    heat_flux (K m/s), which gives L from u*. u* then stands on both sides: the speed is scanned over u* and the root
    refined by bisection. Where two u* give the speed (a cooled surface has a windy and a calm branch) the larger is
    taken. Raises CaseError when none does.
    """
    inv_L = 0.0 if obukhov is None else 1.0 / obukhov

    def excess(ustar):
        prof = _candidate(ustar, z0, zi, middle, inv_L, f, heat_flux, theta0)
        return None if prof is None or prof.zi <= height else prof.speed(height) - speed

    lo, hi = USTAR_RANGE
    above, g_above = hi, excess(hi)
    for i in range(SCAN - 1, -1, -1):
        below = lo * (hi / lo) ** (i / float(SCAN))
        g_below = excess(below)
        if g_above is not None and g_below is not None and g_below <= 0.0 <= g_above:
            a, b = below, above
            for _ in range(200):
                mid = 0.5 * (a + b)
                if mid in (a, b):
                    break
                if excess(mid) <= 0.0:
                    a = mid
                else:
                    b = mid
            return _candidate(b, z0, zi, middle, inv_L, f, heat_flux, theta0)
        above, g_above = below, g_below
    why = "wind.boundary_layer_height above wind.height"
    if heat_flux is not None:
        why += " and an Obukhov length above %g m or below %g m, which atmosphere.surface_heat_flux = %g sets" % (
            STABLE_L_MIN, UNSTABLE_L_MAX, heat_flux)
    raise CaseError("wind.profile = gryning: no friction velocity gives wind.speed = %g m/s at wind.height = %g m with %s"
                    % (speed, height, why))


def write_table(path, prof, towards, top, theta_heights, theta_values, tke_floor):
    """z u v theta k rows for bc.inflow_file, from the ground to ``top``."""
    c, s = wind.unit_vector(towards)
    with open(path, "w", encoding="utf-8") as out:
        out.write("# Gryning et al. (2007) wind profile, doi:10.1007/s10546-007-9166-9; written by make_steer_case.py\n")
        out.write("# %s\n# z (m)  u (m/s)  v (m/s)  theta (K)  k (m2/s2)\n" % describe(prof))
        for z in prof.heights(top, theta_heights):
            u = prof.speed(z)
            out.write("%.10g %.10g %.10g %.10g %.10g\n" % (z, u * c, u * s, _interpolate(z, theta_heights, theta_values),
                                                          prof.tke(z, tke_floor)))


def _interpolate(z, heights, values):
    """Linear between the heights, constant outside (STEER's bc.theta_profile)."""
    if z <= heights[0]:
        return values[0]
    for z0, z1, a, b in zip(heights[:-1], heights[1:], values[:-1], values[1:]):
        if z <= z1:
            return a + (b - a) * (z - z0) / (z1 - z0)
    return values[-1]


def describe(prof):
    """One line with the profile's numbers."""
    length = "infinite" if prof.inv_M < 1.0e-9 else "%.6g m" % (1.0 / prof.inv_M)
    obukhov = "neutral" if prof.inv_L == 0.0 else "L = %.6g m" % (1.0 / prof.inv_L)
    return "u* = %.6g m/s, z0 = %.6g m, %s, boundary-layer height %.6g m, middle length %s" % (
        prof.ustar, prof.z0, obukhov, prof.zi, length)
