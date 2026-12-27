"""The wind at several heights from a file, and the inflow table STEER reads made from it (no Qt).

Each line of the file holds a height above the ground (m), the wind speed (m/s) and the direction the wind comes from
(degrees from true north), and may hold the potential temperature (K). Commas or spaces part the columns; # starts a
comment, and one line of titles may come first.
"""
import functools
import math
import os
import re

import numpy as np

from steer_case import CaseError, gryning, wind

SPEEDS = (0.5, 100.0)              # m/s
LOWEST = (1.0, 200.0)              # m: the lowest height of a file
HIGHEST = 20000.0                  # m
THETA = (200.0, 500.0)             # K
MOST_TURN = 45.0                   # degrees of turning with height: nothing holds it over the site, and the wind mixes
TURN_NOTE = 10.0                   # degrees from which the page says so
LENGTH_CAP = 100.0                 # m, turb.max_geom_lscale's default: the length of the arriving turbulence
MOST_ROWS = 10000
LEAST_RISE = 1.0e-3               # of a height over the one before it: the table is written with 8 digits
FREE_LAPSE = 0.0033                # K/m, of the potential temperature above a stable file: the standard atmosphere's, g/cp - 0.0065
LEVELS = 60                        # of the table between z0 and the domain's top


class WindFile:
    """The columns of a file; ``direction`` is unwrapped (no jump at north), ``theta`` None without a fourth column."""

    def __init__(self, height, speed, direction, theta):
        self.height, self.speed, self.theta = height, speed, theta
        self.direction = np.degrees(np.unwrap(np.radians(direction)))

    @property
    def stable(self):
        """Whether the potential temperature rises with height: the air is then stable, else neutral."""
        return self.theta is not None and bool(self.theta[-1] > self.theta[0])

    def stable_below(self, height):
        """Whether it does so already below ``height`` (m)."""
        return self.stable and float(np.interp(height, self.height, self.theta)) > float(self.theta[0])

    def at(self, height, z0):
        """(speed, direction, theta) at heights (m): between two heights of the file linear in ln(z + z0); below the lowest
        the log law over ``z0`` (STEER's, ln((z + z0)/z0)); above the highest the wind as there."""
        z = np.maximum(np.asarray(height, dtype=float), z0)
        s = np.log(z + z0)
        known = np.log(self.height + z0)
        low = self.speed[0] * np.log(z / z0 + 1.0) / math.log(self.height[0] / z0 + 1.0)
        speed = np.where(z < self.height[0], low, np.interp(s, known, self.speed))
        return speed, np.interp(s, known, self.direction), self.temperature(height)

    def temperature(self, height):
        """theta at heights (m), or None without one: linear between the heights, constant below them, and above them
        constant in neutral air and rising by FREE_LAPSE in stable air."""
        if self.theta is None:
            return None
        z = np.asarray(height, dtype=float)
        above = FREE_LAPSE * np.maximum(z - self.height[-1], 0.0) if self.stable else 0.0
        return np.interp(z, self.height, self.theta) + above

    def _from(self):
        first = float(self.height[np.flatnonzero(self.theta > self.theta[0])[0] - 1])
        return ": stable air" if first == self.height[0] else " above %g m: stable air there" % first

    def tke(self, height, z0):
        """The turbulent kinetic energy (m2/s2) that arrives at heights (m): that of STEER's log law through the lowest
        height of the file. The shear between the heights of a measured wind scatters too much to take it from."""
        ustar = wind.friction_velocity(self.speed[0], self.height[0], z0)
        length = 1.0 / (1.0 + wind.KAPPA * (np.asarray(height, dtype=float) + z0) / LENGTH_CAP)
        return (ustar * length / gryning.CMU0) ** 2

    def text(self):
        """What the file holds, in a sentence or two."""
        from .settings import direction_name
        first, turn = self.direction[0] % 360.0, self.direction[-1] - self.direction[0]
        out = "%d heights from %g to %g m. %.3g m/s from %s (%.0f°) at %g m, %.3g m/s at %g m." % (
            len(self.height), self.height[0], self.height[-1], self.speed[0], direction_name(first), first, self.height[0],
            self.speed[-1], self.height[-1])
        if abs(turn) >= 1.0:
            out += " The direction turns by %.0f°." % abs(turn)
        if np.ptp(self.direction) > TURN_NOTE:
            out += " Much of this turning fades over the site; the column model keeps it."
        if self.theta is not None:
            out += " The temperature rises by %.3g K%s." % (self.theta[-1] - self.theta[0], self._from()) if self.stable else \
                " The temperature is the same at all heights: neutral air."
        return out


def _words(line, n):
    """The columns of a line, parted by ; or , or spaces; ValueError for a comma that is a decimal point: it would be
    read as a column more."""
    mark = ";" if ";" in line else "," if "," in line else None
    words = [w.strip() for w in line.split(mark)] if line.strip() else []
    if mark is not None and any(re.search(r"\d,\d" if mark == ";" else r"\d\s+[\d.+-]", w) for w in words):
        raise ValueError("line %d of the file has commas and another mark between its numbers; write decimals with a point, as in "
                         "10.5" % n)
    return words


def _value(word):
    """The number of a word, NaN and infinity too, or None."""
    from .settings import number
    return float(word) if re.fullmatch(r"[+-]?(nan|inf(inity)?)", word, re.IGNORECASE) else number(word)


def _rows(path):
    """The numbers of the file's lines; ValueError with the line that is not one."""
    out, titles = [], False
    with open(path, encoding="utf-8-sig") as handle:
        for n, line in enumerate(handle, 1):
            words = _words(line.split("#")[0], n)
            if not words:
                continue
            values = [_value(w) for w in words]
            if None in values:
                if out or titles:
                    raise ValueError("line %d of the file is not a row of numbers" % n)
                if any(v is not None for v in values):
                    raise ValueError("line %d of the file is not a row of numbers; when it is the titles, start it with #" % n)
                titles = True
                continue
            out.append(values)
            if len(words) not in (3, 4) or len(words) != len(out[0]):
                raise ValueError("line %d of the file has %d columns; each line needs height, speed and direction, and may "
                                 "have a temperature on all lines" % (n, len(words)))
            if len(out) > MOST_ROWS:
                raise ValueError("the file has more than %d lines" % MOST_ROWS)
    return out


def read(path):
    """The WindFile of ``path``; CaseError in plain words when it cannot be the wind."""
    try:
        stat = os.stat(path)
    except OSError as err:
        raise CaseError("the wind file cannot be read: %s" % (err.strerror or err)) from None
    try:
        got = _read(path, stat.st_mtime_ns, stat.st_size)       # the checks of a page read it at each key
    except OSError as err:                                      # not kept: the file may open the next time
        raise CaseError("the wind file cannot be read: %s" % (err.strerror or err)) from None
    if isinstance(got, str):
        raise CaseError(got)
    return got


@functools.lru_cache(maxsize=8)
def _read(path, changed, size):
    try:
        rows = _rows(path)
    except UnicodeDecodeError:
        return "the wind file is not a text file"
    except ValueError as err:
        return str(err)
    if len(rows) < 2:
        return "the wind file needs at least two heights"
    a = np.array(rows).T
    if not np.isfinite(a).all():
        return "the wind file holds a value that is not a number"
    height, speed, direction = a[:3]
    theta = a[3] if len(a) == 4 else None
    if not LOWEST[0] <= height[0] <= LOWEST[1]:
        return "the lowest height of the wind file must be between %g and %g m; it is %g m" % (LOWEST + (height[0],))
    if np.any(np.diff(height) < LEAST_RISE * height[1:]):
        return "the heights of the wind file must rise from line to line, by 0.1 % or more"
    if height[-1] > HIGHEST:
        return "the wind file reaches %g m; at most %g m is possible" % (height[-1], HIGHEST)
    if np.any(speed < SPEEDS[0]) or np.any(speed > SPEEDS[1]):
        return "the speeds of the wind file must be between %g and %g m/s; they are %g to %g m/s" % (
            SPEEDS + (speed.min(), speed.max()))
    if np.any(direction < 0.0) or np.any(direction > 360.0):
        return "the directions of the wind file must be between 0 and 360 degrees"
    out = WindFile(height, speed, direction, theta)
    if np.ptp(out.direction) > MOST_TURN:
        return "the wind of the file turns by %.0f degrees with height; at most %g is possible" % (np.ptp(out.direction), MOST_TURN)
    if theta is not None:
        if np.any(theta < THETA[0]) or np.any(theta > THETA[1]):
            return "the temperatures of the wind file must be in kelvin, between %g and %g; they are %g to %g" % (
                THETA + (theta.min(), theta.max()))
        if np.any(np.diff(theta) < 0.0):
            return ("the temperature of the wind file falls with height. STEER needs the potential temperature, which rises or "
                    "stays the same in stable or neutral air")
    return out


def middle_direction(got):
    """The middle of the directions of a WindFile (degrees from true north, 0 to 360): the faces the wind enters by."""
    return float(0.5 * (got.direction.min() + got.direction.max())) % 360.0


def table(got, z0, convergence, top, neutral_theta, stable=True):
    """The rows ``z u v theta k`` of bc.inflow_file up to ``top``: u and v along the case's axes, which are turned by
    ``convergence`` (degrees, the bearing of grid north from true north). Every height of the file is a row. Air that is not
    ``stable`` below the top has one temperature, ``neutral_theta``: the case is neutral."""
    z = np.geomspace(z0, top, LEVELS)[1:]
    inside = got.height[got.height < top]
    # a row of the file replaces those of the ladder close to it, so that no two heights are the same when written
    z = z[np.all(np.abs(z[:, None] - inside[None, :]) > LEAST_RISE * z[:, None], axis=1)] if inside.size else z
    z = np.unique(np.concatenate([z, inside]))
    speed, direction, theta = got.at(z, z0)
    ux, uy = np.array([wind.unit_vector(wind.towards_from_meteorological(d)) for d in direction - convergence]).T
    theta = np.full(z.shape, neutral_theta) if theta is None or not stable else theta
    k = got.tke(z, z0)
    rows = np.column_stack([z, speed * ux, speed * uy, theta, k])
    return np.vstack([[0.0, 0.0, 0.0, theta[0], k[0]], rows])


def sounding(got, base, top):
    """(heights, theta) of atmosphere.sounding: the file's temperature above the arriving ground, which stands ``base``
    metres above the case's zero."""
    known = [float(h) for h in got.height if base + h < (1.0 - 1.0e-6) * top]
    theta = got.temperature([0.0] + known + [top - base])
    heights = [0.0] + [base + h for h in known]
    # beyond the top by the slope the air has there, which is the one the solver holds at the top
    slope = (theta[-1] - theta[-2]) / (top - heights[-1])
    return ([float(h) for h in heights] + [float(2.0 * top)],
            [float(t) for t in theta[:-1]] + [float(theta[-2] + slope * (2.0 * top - heights[-1]))])
