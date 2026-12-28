#!/usr/bin/env python3
"""The twist of PV tables in the wind: one torsion equation per table (docs/pv_arrays.rst, Torsion of the tables).

    pv_torsion.py WIND_FILE MOMENT_TABLE --out CSV --geometry CHORD PITCH AXIS_HEIGHT TABLE_LENGTH --azimuth A
                  --angle B --inertia I --stiffness K --damping-ratio Z --arm R [options]

WIND_FILE is the solver's pv.table_wind_file of a farm run whose tables stand at the commanded angle; MOMENT_TABLE is
read by pv_moment_table.py. For each table, theta its angle (positive when the low edge meets a positive UN2),

    I theta'' + c theta' + K (theta - theta0) = M(theta_eff, U),      c = 2 Z sqrt(K I),
    M = 1/2 rho UN2 CHORD^2 TABLE_LENGTH F(theta) / G(theta0),        F = C_M (CHORD cos(theta) / WIDTH)^2 G,

G the UN2_RATIO of the moment table's runs (--moment-curve own_width_turning, the default). theta_eff and the relative
speed hold the motion of the plate at the distance R chords from the axis towards the edge that meets the wind, to
first order in R CHORD theta' / U, U = sqrt(|UN2|):

    M(theta_eff, U) = M(theta, U) - c_a theta',   c_a = (R CHORD / U) (M' cos(theta) + 2 M sin(theta)),

M' the slope of M at a fixed UN2: the plate's motion turns the wind it meets, not the slab it stands in.

The output holds, per table: the static twist, the margin to static divergence, the damping with the wind's part, and
with --gust the peak angle and the peak moment in the torsion tube. The motion does not act back on the farm's flow.
Needs numpy.
"""
import argparse
import csv
import math
import os
import sys

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pv_moment_table  # noqa: E402

WIND_HEADER = ["table", "x", "y", "speed", "direction", "k", "un2", "k_slab"]
CURVES = ("own_width_turning", "own_width", "turning", "stored")
OUT = ["table", "x", "y", "row", "un2", "off_normal", "commanded_angle", "angle", "twist", "moment", "stiffness_margin",
       "divergence_factor", "limit_factor", "limit", "damping_ratio", "damping_ratio_other_edge", "gust_factor",
       "peak_angle", "peak_moment", "utilisation", "status"]
OBLIQUE = 10.0          # degrees off the rows' normal above which the log warns
STEPS_PER_PERIOD = 20   # at least, of the still-air period
STEPS_PER_SCALE = 5     # at least, of the gusts' time scale
MAX_STEPS = 2_000_000
PIECE = 0.1             # degrees: the lines on which F, a product of two linear functions, is taken as linear


class TorsionError(ValueError):
    """An input the tool refuses."""


def need(ok, name, what, got):
    if not ok:
        raise TorsionError(f"{name} must be {what} (got {got})")


class Curves:
    """F = C G over the angle (radians) for the row classes of a moment table: C (C_M, scaled) and G are linear between
    its angles, and F between points at most PIECE apart."""

    def __init__(self, table, kind):
        need(kind in CURVES, "--moment-curve", "one of " + ", ".join(CURVES), kind)
        if kind != "stored" and not table.runs:
            raise TorsionError(f"{table.path}: no WIDTH and UN2_RATIO columns, which --moment-curve {kind} needs "
                               f"(--moment-curve stored does not)")
        self.path, self.names = table.path, list(table.rows)
        b, c, g, self.start, self.stop = [], [], [], [], []
        for name, rows in table.rows.items():
            self.start.append(len(b))
            nodes = []
            for i, (angle, cm, _, _) in enumerate(rows):
                beta = math.radians(angle)
                width, ratio = table.runs[name][i] if table.runs else (None, None)
                gi = ratio if kind in ("own_width_turning", "turning") else 1.0
                s = (table.chord * math.cos(beta) / width) ** 2 if kind in ("own_width_turning", "own_width") else 1.0
                nodes.append((beta, cm * s, gi))
            for p, q in zip(nodes, nodes[1:]):
                n = 1 if p[2] == q[2] else math.ceil(math.degrees(q[0] - p[0]) / PIECE)     # the table's own angles stay
                for m in range(n):
                    for out, v, w in zip((b, c, g), p, q):
                        out.append(v + (w - v) * m / n)
            for out, v in zip((b, c, g), nodes[-1]):
                out.append(v)
            self.stop.append(len(b))
        self.b, self.g = np.array(b), np.array(g)
        self.f = np.array(c) * self.g
        self.start, self.stop = np.array(self.start), np.array(self.stop)
        self.excluded = [(math.radians(lo), math.radians(hi)) for lo, hi in table.excluded]
        # one search for every row class: each class's angles moved by 10 radians times its number
        cls = np.repeat(np.arange(len(self.names)), self.stop - self.start)
        self._key = self.b + 10.0 * cls
        run = np.where(np.diff(self.b) == 0, 1.0, np.diff(self.b))
        # of F, of G, and of F at a fixed G
        self._slope, self._turn, self._still = (np.append(np.diff(v) / run, 0.0) for v in (self.f, self.g, np.array(c)))

    def segment(self, cls, beta):
        i = np.searchsorted(self._key, beta + 10.0 * cls, side="right") - 1
        return np.clip(i, self.start[cls], self.stop[cls] - 2)

    def value(self, cls, beta):
        """F and its slope at a fixed G (per radian) at arrays of row classes and angles; the slope of the line above at
        an angle of the table."""
        i = self.segment(cls, beta)
        x = beta - self.b[i]
        return self.f[i] + self._slope[i] * x, (self.g[i] + self._turn[i] * x) * self._still[i]

    def reference(self, cls, beta):
        """G at one angle."""
        s = slice(self.start[cls], self.stop[cls])
        return float(np.interp(beta, self.b[s], self.g[s]))

    def bounds(self, cls, beta, what):
        """The range of angles without an excluded range around beta; refuses a beta outside the table's angles."""
        lo, hi = self.b[self.start[cls]], self.b[self.stop[cls] - 1]
        inside = lo <= beta <= hi and not any(a < beta < b for a, b in self.excluded)
        if not inside:
            raise TorsionError(f"{what}: {math.degrees(beta):g} degrees against the wind is outside the angles of row "
                               f"class '{self.names[cls]}' of {self.path}, {math.degrees(lo):g} to "
                               f"{math.degrees(hi):g} degrees without its excluded ranges")
        for a, b in self.excluded:
            if b <= beta:
                lo = max(lo, b)
            else:
                hi = min(hi, a)
        return float(lo), float(hi)

    def along(self, cls, lo, hi, beta0, way):
        """The curve's angles from beta0 (left out) to the end of the range in the direction way, and F there."""
        s = slice(self.start[cls], self.stop[cls])
        b, f = self.b[s], self.f[s]
        take = (b > beta0) & (b <= hi) if way > 0 else (b < beta0) & (b >= lo)
        return b[take][::way], f[take][::way]


class Table:
    """One table in the frame where its wind meets the low edge at a positive angle (mirrored for UN2 < 0)."""

    def __init__(self, curves, cls, beta0, stiffness, per_u2, what):
        self.c, self.cls, self.k = curves, cls, stiffness
        self.beta0 = beta0
        self.lo, self.hi = curves.bounds(cls, beta0, what)
        self.a = per_u2 / curves.reference(cls, beta0)      # M = a U^2 F
        # the same for a gust that turns the wind round: the mirrored table, and the angles it holds for
        try:
            lo, hi = curves.bounds(cls, -beta0, what)
            self.back = (per_u2 / curves.reference(cls, -beta0), -hi, -lo)
        except TorsionError:
            self.back = (0.0, math.inf, -math.inf)
        self.f0 = self.f(beta0)
        self.way = 1 if self.f0 > 0 else -1

    def f(self, beta):
        return float(self.c.value(self.cls, beta)[0])

    def slopes(self, beta, still=False):
        """The slopes of F of the lines that meet at beta, one or two at an angle of the table; still: at a fixed G."""
        i = int(self.c.segment(self.cls, beta))
        m = self.c.reference(self.cls, beta) * self.c._still if still else self.c._slope
        if beta != self.c.b[i]:
            return [float(m[i])]
        # an end of the range has one line: the other one, if any, crosses an excluded range
        return [float(m[j]) for j, there in ((i - 1, beta > self.lo), (i, beta < self.hi)) if there]

    def leaves(self):
        """For a table without a moment at theta0: the slope of F on the side it leaves first, and that side."""
        s = self.slopes(self.beta0)
        up = s[-1] if self.beta0 < self.hi else -math.inf
        down = s[0] if self.beta0 > self.lo else -math.inf
        return (up, 1) if up >= down else (down, -1)

    def static(self, u2):
        """The angle at which K (theta - theta0) = M when the wind has risen from rest to u2 = U^2: the first one on the
        way from theta0. None: none inside the range of angles. Without a moment at theta0 that is theta0 itself, up to
        the wind in which the least push sends the table off."""
        way, r0 = self.way, -self.a * u2 * self.f0
        if r0 == 0:
            slope, way = self.leaves()
            if u2 == 0 or self.a * u2 * slope <= self.k:
                return self.beta0
        y, f = self.c.along(self.cls, self.lo, self.hi, self.beta0, way)
        s = self.k * (y - self.beta0) - self.a * u2 * f
        there = np.flatnonzero(s * way >= 0)
        if len(there) == 0:
            return None
        n = there[0]
        x, r = (y[n - 1], s[n - 1]) if n else (self.beta0, r0)
        return float(x + (y[n] - x) * r / (r - s[n]))

    def limit(self, u2):
        """The factor on the wind's speed up to which the static angle moves without a jump and stays in the range, and
        what ends it: 'jump', 'range' or 'none'. U^2 is a function of the static angle, monotonic on each line."""
        if u2 == 0:
            return math.inf, "none"
        if self.f0 == 0:
            slope = self.leaves()[0]
            return (math.sqrt(self.k / (self.a * u2 * slope)), "jump") if slope > 0 else (math.inf, "none")
        last = 0.0
        for y, f in zip(*self.c.along(self.cls, self.lo, self.hi, self.beta0, self.way)):
            if f * self.way <= 0:
                return math.inf, "none"
            v = self.k * (y - self.beta0) / (self.a * f)
            if v < last * (1 - 1e-12):
                return math.sqrt(last / u2), "jump"
            last = v
        return math.sqrt(last / u2), "range"

    def longest_step(self, lo, hi, ahead, behind, arm, inertia, damp):
        """The time step (s) for a march between the angles lo and hi in winds up to ahead and, turned round, behind: the
        smaller of 1/STEPS_PER_PERIOD of the period, shortened by a moment that falls, and one over the rate of damping."""
        c, stiff, rate = self.c, self.k, damp
        for a, u, x, y in ((self.a, ahead, lo, hi), (self.back[0], behind, -hi, -lo)):
            i = slice(int(c.segment(self.cls, x)), int(c.segment(self.cls, y)) + 1)
            g, f = (np.maximum(np.abs(v[i]), np.abs(v[i.start + 1:i.stop + 1])) for v in (c.g, c.f))
            stiff = max(stiff, self.k - a * u * u * float(c._slope[i].min()))
            rate = max(rate, damp + a * u * abs(arm) * float(np.max(g * np.abs(c._still[i]) + 2 * f)))
        return min(2 * math.pi * math.sqrt(inertia / stiff) / STEPS_PER_PERIOD, inertia / max(rate, 1e-300))

    def air_damping(self, beta, u, arm):
        """c_a (N m s) for an arm in metres, the smallest of the lines that meet at beta."""
        return min(self.a * u * arm * (s * math.cos(beta) + 2 * self.f(beta) * math.sin(beta))
                   for s in self.slopes(beta, still=True))


def march(theta, omega, accel, dt, steps, observe=None):
    """theta'' = accel(theta, theta', n, part) by fourth-order Runge-Kutta; n the step and part 0, 1/2 or 1 of it."""
    for n in range(steps):
        a1 = accel(theta, omega, n, 0.0)
        w2 = omega + 0.5 * dt * a1
        a2 = accel(theta + 0.5 * dt * omega, w2, n, 0.5)
        w3 = omega + 0.5 * dt * a2
        a3 = accel(theta + 0.5 * dt * w2, w3, n, 0.5)
        w4 = omega + dt * a3
        a4 = accel(theta + dt * w3, w4, n, 1.0)
        theta = theta + dt / 6 * (omega + 2 * w2 + 2 * w3 + w4)
        omega = omega + dt / 6 * (a1 + 2 * a2 + 2 * a3 + a4)
        if observe is not None:
            theta, omega = observe(n, theta, omega)
    return theta, omega


class GustSeries:
    """Per table a stationary series of variance 1 whose correlation falls as exp(-t / time_scale), sampled every dt. A
    table's series depends on the seed and its number only, not on the other tables."""

    def __init__(self, tables, seed, dt, time_scale):
        self.rng = [np.random.default_rng([seed, int(t)]) for t in tables]
        self.keep = math.exp(-dt / time_scale)
        self.kick = math.sqrt(1 - self.keep ** 2)
        self.now = np.array([r.standard_normal() for r in self.rng])
        self.chunk = max(16, min(1024, 10 ** 7 // max(1, len(self.rng))))       # the memory; not the series
        self._i, self._draw = self.chunk, None
        self.next = self._step()

    def _step(self):
        if self._i == self.chunk:
            self._draw, self._i = np.stack([r.standard_normal(self.chunk) for r in self.rng], axis=1), 0
        x = self.keep * self.now + self.kick * self._draw[self._i]
        self._i += 1
        return x

    def advance(self):
        self.now = self.next
        self.next = self._step()


def random_peaks(curves, tabs, inertia, damp, arm, start, u, sigma, tables, seed, time_scale, dt, steps):
    """The largest |theta - theta0| (its theta), the largest |K (theta - theta0) + c theta'|, both signed, which tables
    left their range of angles, and what each met: the lowest and highest angle, the largest wind from the front and from
    the back. tabs: the Tables; the others arrays, one entry per table, in the tables' own frames.
    A wind that turns round in a gust loads the mirrored table."""
    cls, k = np.array([t.cls for t in tabs]), np.array([t.k for t in tabs])
    beta0 = np.array([t.beta0 for t in tabs])
    front = [np.array(x) for x in zip(*((t.a, t.lo, t.hi) for t in tabs))]
    back = [np.array(x) for x in zip(*(t.back for t in tabs))]
    gusts = GustSeries(tables, seed, dt, time_scale)
    out = np.zeros(len(u), dtype=bool)
    peak, tube = start.copy(), k * (start - beta0)
    met = [start.copy(), start.copy(), np.maximum(u + sigma * gusts.now, 0), np.maximum(-u - sigma * gusts.now, 0)]

    def accel(theta, omega, n, part):
        v = u + sigma * ((1 - part) * gusts.now + part * gusts.next)
        side, a = np.where(v < 0, -1.0, 1.0), np.where(v < 0, back[0], front[0])
        f, m = curves.value(cls, side * theta)
        push = a * v * v * f * side
        air = a * np.abs(v) * arm * (m * np.cos(theta) + 2 * f * np.sin(side * theta))
        return (push - (damp + air) * omega - k * (theta - beta0)) / inertia

    def observe(n, theta, omega):
        nonlocal out, peak, tube
        v = u + sigma * gusts.next                              # the wind at the end of the step
        turned = v < 0
        for i, (pick, x) in enumerate(((np.fmin, theta), (np.fmax, theta), (np.fmax, v), (np.fmax, -v))):
            met[i] = pick(met[i], x)
        lo, hi = np.where(turned, back[1], front[1]), np.where(turned, back[2], front[2])
        out = out | ~((theta >= lo) & (theta <= hi))          # a NaN has left too
        theta, omega = np.where(out, start, theta), np.where(out, 0.0, omega)
        m = k * (theta - beta0) + damp * omega
        peak = np.where(np.abs(theta - beta0) > np.abs(peak - beta0), theta, peak)
        tube = np.where(np.abs(m) > np.abs(tube), m, tube)
        gusts.advance()
        return theta, omega

    march(start.copy(), np.zeros(len(u)), accel, dt, steps, observe)
    return peak, tube, out, met


# --- files ---------------------------------------------------------------------------------------------------------
def read_csv(path, what):
    try:
        with open(path, encoding="utf-8-sig", newline="") as f:
            rows = [r for r in csv.reader(f) if r and any(c.strip() for c in r)]
    except OSError as e:
        raise TorsionError(f"{path}: cannot be read ({e.strerror})") from None
    except (UnicodeError, csv.Error):
        raise TorsionError(f"{path}: not a CSV text file") from None
    if not rows:
        raise TorsionError(f"{path}: empty, not {what}")
    return [c.strip() for c in rows[0]], [[c.strip() for c in r] for r in rows[1:]]


def number(text, where):
    try:
        v = float(text)
    except ValueError:
        raise TorsionError(f"{where}: not a number: '{text}'") from None
    if not math.isfinite(v):
        raise TorsionError(f"{where}: must be finite (got {text})")
    return v


def table_number(text, where):
    if not (text.isascii() and text.isdigit() and int(text) > 0):
        raise TorsionError(f"{where}: a table's number must be a whole number above 0 (got '{text}')")
    return int(text)


def read_wind(path):
    """The columns of a pv.table_wind_file as arrays."""
    header, rows = read_csv(path, "a pv.table_wind_file")
    if header != WIND_HEADER:
        raise TorsionError(f"{path}: not a pv.table_wind_file: its header must be {','.join(WIND_HEADER)}")
    if not rows:
        raise TorsionError(f"{path}: no table: the solver writes the rows at the end of a steady run")
    out = {name: [] for name in WIND_HEADER}
    for n, r in enumerate(rows, 1):
        if len(r) != len(WIND_HEADER):
            raise TorsionError(f"{path}: line {n} of the tables: expected {len(WIND_HEADER)} columns, got {len(r)}")
        where = f"{path}: line {n} of the tables, column "
        out["table"].append(table_number(r[0], where + "table"))
        for name, text in zip(WIND_HEADER[1:], r[1:]):
            out[name].append(number(text, where + name))
        need(out["k_slab"][-1] >= 0, where + "k_slab", ">= 0", r[-1])
    if len(set(out["table"])) != len(rows):
        raise TorsionError(f"{path}: a table's number stands twice")
    return {name: np.array(v) for name, v in out.items()}


PER_TABLE = ("angle", "inertia", "stiffness", "damping_ratio", "capacity")


def read_overrides(path, known):
    """table -> {column: value} of a --tables-file."""
    header, rows = read_csv(path, "a file of tables")
    if header[0] != "table" or len(header) < 2 or len(set(header)) != len(header) or \
            any(h not in PER_TABLE + ("row",) for h in header[1:]):
        raise TorsionError(f"{path}: --tables-file needs the header table and one or more of row, "
                           f"{', '.join(PER_TABLE)}, each once (got {','.join(header)})")
    out = {}
    for n, r in enumerate(rows, 1):
        if len(r) != len(header):
            raise TorsionError(f"{path}: line {n} of the tables: expected {len(header)} columns, got {len(r)}")
        t = table_number(r[0], f"{path}: line {n} of the tables")
        if t not in known:
            raise TorsionError(f"{path}: table {t} is not in the wind file")
        if t in out:
            raise TorsionError(f"{path}: table {t} stands twice")
        # an empty entry keeps the command line's value
        out[t] = {h: (c if h == "row" else number(c, f"{path}: table {t}, column {h}"))
                  for h, c in zip(header[1:], r[1:]) if c}
    return out


def first_row(wind, azimuth, pitch, length):
    """Which tables have no table upwind of them: none more than half a pitch upwind along the rows' normal whose
    centre is less than a table's length away along the rows. Upwind by the sign of the tables' summed UN2."""
    az = math.radians(azimuth)
    face = 1.0 if wind["un2"].sum() >= 0 else -1.0
    up = face * (wind["x"] * math.sin(az) + wind["y"] * math.cos(az))
    along = wind["x"] * math.cos(az) - wind["y"] * math.sin(az)
    reach = length * (1 - 1e-6)             # tables that stand end to end do not shelter each other
    order = np.argsort(along, kind="stable")
    line, height = along[order], up[order]
    lo, hi = np.searchsorted(line, along - reach, "right"), np.searchsorted(line, along + reach, "left")
    return np.array([not np.any(height[lo[i]:hi[i]] > up[i] + 0.5 * pitch) for i in range(len(up))])


def off_normal(wind, azimuth):
    """Degrees between each table's wind at its axis and the rows' normal, 0 to 90."""
    d, az = np.radians(wind["direction"]), math.radians(azimuth)
    return np.degrees(np.arccos(np.clip(np.abs(np.cos(d) * math.sin(az) + np.sin(d) * math.cos(az)), 0, 1)))


def parse_tables(text, known):
    """The table numbers of a list such as 1-40,81."""
    out = set()
    for part in text.split(","):
        ends = [table_number(p, "--first-tables") for p in part.strip().split("-")]
        need(len(ends) in (1, 2) and ends[0] <= ends[-1], "--first-tables", "auto, none or a list such as 1-40,81", text)
        if ends[-1] > max(known):
            raise TorsionError(f"--first-tables: table {ends[-1]} is not in the wind file")
        out.update(range(ends[0], ends[-1] + 1))
    if out - known:
        raise TorsionError(f"--first-tables: table {min(out - known)} is not in the wind file")
    return out


# --- the run -------------------------------------------------------------------------------------------------------
def check_numbers(p, where=""):
    """The range checks of the numbers a table can have of its own."""
    need(-90 < p["angle"] < 90, where + "--angle", "inside (-90, 90) degrees", p["angle"])
    need(math.isfinite(p["inertia"]) and p["inertia"] > 0, where + "--inertia", "finite and > 0 kg m2", p["inertia"])
    need(math.isfinite(p["stiffness"]) and p["stiffness"] > 0, where + "--stiffness", "finite and > 0 N m/rad", p["stiffness"])
    need(0 <= p["damping_ratio"] < 1, where + "--damping-ratio", "in [0, 1)", p["damping_ratio"])
    if p["capacity"] is not None:
        need(math.isfinite(p["capacity"]) and p["capacity"] > 0, where + "--capacity", "finite and > 0 N m", p["capacity"])


GUST_NEEDS = {"none": (), "factor": ("sigma_ratio", "peak_factor"),
              "random": ("sigma_ratio", "time_scale", "duration", "time_step", "seed")}


def check(a):
    need(all(math.isfinite(g) and g > 0 for g in a.geometry), "--geometry", "four finite numbers > 0 (m)", a.geometry)
    need(0 <= a.azimuth < 360, "--azimuth", "in [0, 360) degrees", a.azimuth)
    need(-0.5 <= a.arm <= 0.5, "--arm", "in [-0.5, 0.5] chords", a.arm)
    need(math.isfinite(a.air_density) and a.air_density > 0, "--air-density", "finite and > 0 kg/m3", a.air_density)
    check_numbers(vars(a))
    for name in sorted({n for v in GUST_NEEDS.values() for n in v}):
        flag, given = "--" + name.replace("_", "-"), getattr(a, name) is not None
        if name in GUST_NEEDS[a.gust] and not given:
            raise TorsionError(f"{flag} is required with --gust {a.gust}: the tool holds no gust constants")
        if name not in GUST_NEEDS[a.gust] and given:
            raise TorsionError(f"{flag} has no effect with --gust {a.gust}")
    if a.gust != "none":
        need(0 < a.sigma_ratio <= 2, "--sigma-ratio", "in (0, 2]", a.sigma_ratio)
    if a.gust == "factor":
        need(0 < a.peak_factor <= 10, "--peak-factor", "in (0, 10]", a.peak_factor)
    if a.gust == "random":
        need(math.isfinite(a.time_scale) and a.time_scale > 0, "--time-scale", "finite and > 0 s", a.time_scale)
        need(0 < a.time_step <= a.time_scale / STEPS_PER_SCALE, "--time-step",
             f"in (0, --time-scale / {STEPS_PER_SCALE} = {a.time_scale / STEPS_PER_SCALE:g}] s", a.time_step)
        need(a.time_scale <= a.duration <= MAX_STEPS * a.time_step, "--duration",
             f"at least --time-scale and at most {MAX_STEPS} time steps (s)", a.duration)
        need(a.seed >= 0, "--seed", ">= 0", a.seed)


def solve(a, wind, table):
    """The output's rows (dicts of OUT) for the checked inputs a, the wind file's columns and the moment table."""
    chord, pitch, axis, length = a.geometry
    for name, mine, theirs in (("chord", chord, table.chord), ("pitch", pitch, table.pitch),
                               ("axis height", axis, table.axis_height)):
        if abs(mine - theirs) > 0.01 * theirs:
            raise TorsionError(f"--geometry: the {name} {mine:g} m is not that of {table.path}, {theirs:g} m (within 1 %)")
    curves = Curves(table, a.moment_curve)
    known = {int(t) for t in wind["table"]}
    own = read_overrides(a.tables_file, known) if a.tables_file is not None else {}
    if a.first_tables == "auto":
        first = first_row(wind, a.azimuth, pitch, length)
    else:
        listed = set() if a.first_tables == "none" else parse_tables(a.first_tables, known)
        first = np.array([int(t) in listed for t in wind["table"]])
    oblique = off_normal(wind, a.azimuth)
    rows, march_of = [], []
    for i, t in enumerate(int(t) for t in wind["table"]):
        p = {name: getattr(a, name) for name in PER_TABLE}
        p["row"] = "first" if first[i] else "interior"
        p.update(own.get(t, {}))
        check_numbers(p, f"table {t}: ")
        if p["row"] not in curves.names:
            raise TorsionError(f"table {t}: no row class '{p['row']}' in {table.path} (it has {', '.join(curves.names)})")
        cls, un2, k = curves.names.index(p["row"]), float(wind["un2"][i]), p["stiffness"]
        side, u = (-1.0 if un2 < 0 else 1.0), math.sqrt(abs(un2))
        tab = Table(curves, cls, side * math.radians(p["angle"]), k, 0.5 * a.air_density * chord ** 2 * length, f"table {t}")
        o = dict.fromkeys(OUT, math.nan)
        o.update(table=t, x=wind["x"][i], y=wind["y"][i], row=p["row"], un2=un2, off_normal=oblique[i],
                 commanded_angle=p["angle"], limit="")
        rows.append(o)
        status = []
        o["limit_factor"], o["limit"] = tab.limit(u * u)
        beta = tab.static(u * u)
        critical = 2 * math.sqrt(k * p["inertia"])
        sigma = 0.0 if a.gust == "none" else a.sigma_ratio * math.sqrt(wind["k_slab"][i])
        if a.gust == "random":
            fine(a, t, tab, p, tab.beta0, tab.beta0, u, 0.0)
        if beta is None:
            o["status"] = "no_equilibrium"
            continue
        steep = max(tab.a * u * u * s for s in tab.slopes(beta))
        o.update(angle=side * math.degrees(beta), twist=side * math.degrees(beta - tab.beta0),
                 moment=side * k * (beta - tab.beta0), stiffness_margin=1 - steep / k,
                 divergence_factor=math.sqrt(k / steep) if steep > 0 else math.inf,
                 damping_ratio=p["damping_ratio"] + tab.air_damping(beta, u, a.arm * chord) / critical,
                 damping_ratio_other_edge=p["damping_ratio"] + tab.air_damping(beta, u, -a.arm * chord) / critical)
        if o["limit_factor"] < 1:
            status.append("past_jump")
        if o["damping_ratio"] < 0:
            status.append("negative_damping")
        if a.gust == "random":
            march_of.append((o, tab, p, side, u, sigma, beta, status))
            continue
        top = u + (a.peak_factor * sigma if a.gust == "factor" else 0.0)
        if a.gust == "factor":
            o["gust_factor"] = top / u if u > 0 else math.inf
        peak = tab.static(top * top)
        if peak is None:
            status.append("gust_no_equilibrium")
        else:
            if o["limit"] == "jump" and u * o["limit_factor"] < top and "past_jump" not in status:
                status.append("gust_past_jump")
            finish(o, tab, p, side, peak, k * (peak - tab.beta0), status)
        o["status"] = "+".join(status) or "ok"
    if march_of:
        ks, inertia, ratio, u, sigma, start = (np.array(v) for v in zip(*(
            (p["stiffness"], p["inertia"], p["damping_ratio"], u, sigma, beta) for _, _, p, _, u, sigma, beta, _ in march_of)))
        peak, tube, left, met = random_peaks(
            curves, [m[1] for m in march_of], inertia, 2 * ratio * np.sqrt(ks * inertia), a.arm * chord, start, u, sigma,
            [m[0]["table"] for m in march_of], a.seed, a.time_scale, a.time_step, round(a.duration / a.time_step))
        for n, (o, tab, p, side, u, sigma, beta, status) in enumerate(march_of):
            lo, hi, ahead, behind = (float(v[n]) for v in met)
            fine(a, o["table"], tab, p, lo, hi, ahead, behind)
            if left[n]:
                status.append("left_range")
            else:
                finish(o, tab, p, side, float(peak[n]), float(tube[n]), status)
            o["status"] = "+".join(status) or "ok"
    return rows


def fine(a, t, tab, p, lo, hi, ahead, behind):
    """Refuses a time step too long for table t between the angles lo and hi in winds up to ahead and behind."""
    damp = 2 * p["damping_ratio"] * math.sqrt(p["stiffness"] * p["inertia"])
    most = tab.longest_step(lo, hi, ahead, behind, a.arm * a.geometry[0], p["inertia"], damp)
    need(a.time_step <= most, f"table {t}: --time-step", f"at most {most:.3g} s, 1/{STEPS_PER_PERIOD} of its period or one "
         f"over its rate of damping, both with the wind it meets", a.time_step)


def finish(o, tab, p, side, peak, tube, status):
    o["peak_angle"], o["peak_moment"] = side * math.degrees(peak), side * tube
    if p["capacity"] is not None:
        o["utilisation"] = abs(tube) / p["capacity"]
        if o["utilisation"] > 1:
            status.append("over_capacity")


def write(rows, path):
    def text(v):
        if isinstance(v, str) or isinstance(v, int):
            return str(v)
        return "" if math.isnan(v) else f"{v:.10g}"
    try:
        with open(path, "w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(OUT)
            w.writerows([[text(o[name]) for name in OUT] for o in rows])
    except OSError as e:
        raise TorsionError(f"--out {path}: cannot be written ({e.strerror})") from None


def report(rows, a):
    """The log's lines."""
    out = [f"pv_torsion: {len(rows)} tables, {sum(o['row'] == 'first' for o in rows)} in the row class first, "
           f"moment curve {a.moment_curve}, gusts {a.gust}"]

    def line(what, name, unit, pick, size):
        v = [o for o in rows if not math.isnan(o[name])]
        if v:
            o = pick(v, key=lambda o: size(o[name]))
            out.append(f"pv_torsion: {what}: {o[name]:.4g}{unit} at table {o['table']}")
    line("largest static twist", "twist", " degrees", max, abs)
    line("smallest limit factor on the wind speed", "limit_factor", "", min, float)
    line("smallest divergence factor on the wind speed", "divergence_factor", "", min, float)
    line("smallest damping ratio with the wind", "damping_ratio", "", min, float)
    line("largest peak moment", "peak_moment", " N m", max, abs)
    line("largest share of the capacity", "utilisation", "", max, float)
    counts = {}
    for o in rows:
        for s in o["status"].split("+"):
            counts[s] = counts.get(s, 0) + 1
    out.append("pv_torsion: status: " + ", ".join(f"{n} {s}" for s, n in sorted(counts.items())))
    n = sum(o["off_normal"] > OBLIQUE for o in rows)
    if n:
        out.append(f"pv_torsion: warning: the wind at the axis of {n} tables is more than {OBLIQUE:g} degrees off the rows' "
                   f"normal; the moment table is for a wind along it, and at 30 degrees its first row's moment is a third "
                   f"too large")
    n = sum(o["un2"] < 0 for o in rows)
    if n:
        out.append(f"pv_torsion: warning: un2 < 0 at {n} tables, taken as a wind onto the back; in a wake the moment "
                   f"table does not hold")
    return out


def parser():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter,
                                 allow_abbrev=False)
    ap.add_argument("wind_file", help="the solver's pv.table_wind_file")
    ap.add_argument("moment_table", help="the moment table (pv_moment_table.py)")
    ap.add_argument("--out", required=True, help="the output, one line per table (CSV)")
    ap.add_argument("--geometry", type=float, nargs=4, required=True, metavar=("CHORD", "PITCH", "AXIS_HEIGHT", "LENGTH"),
                    help="the farm's tables (m); the first three as the moment table's, within 1 %%")
    ap.add_argument("--azimuth", type=float, required=True, help="pv.azimuth of the farm run (degrees)")
    ap.add_argument("--angle", type=float, required=True, help="the commanded angle, pv.tracker_angle (degrees)")
    ap.add_argument("--inertia", type=float, required=True, help="about the axis, one table (kg m2)")
    ap.add_argument("--stiffness", type=float, required=True, help="in torsion, one table (N m/rad)")
    ap.add_argument("--damping-ratio", type=float, required=True, help="of the structure, of critical, in [0, 1)")
    ap.add_argument("--arm", type=float, required=True,
                    help="where the plate's motion is taken, in chords from the axis towards the edge that meets the "
                         "wind, in [-0.5, 0.5]; 0: no damping from the wind")
    ap.add_argument("--capacity", type=float, help="the moment the tube can carry (N m); default: not checked")
    ap.add_argument("--air-density", type=float, default=1.225, help="kg/m3 (default 1.225)")
    ap.add_argument("--moment-curve", choices=CURVES, default=CURVES[0],
                    help="own_width: scaled to the panel's own width; turning: with the change of UN2 as a table turns; "
                         "stored: the table's coefficients as they are (default own_width_turning)")
    ap.add_argument("--first-tables", default="auto", help="the tables of the row class first: auto (no table upwind), "
                                                           "none or a list such as 1-40,81; the others are interior")
    ap.add_argument("--tables-file", help="a CSV with the column table and any of row, " + ", ".join(PER_TABLE)
                                          + ": values of single tables")
    ap.add_argument("--gust", choices=tuple(GUST_NEEDS), default="none", help="default none: the mean wind")
    ap.add_argument("--sigma-ratio", type=float, help="sigma_u / sqrt(k_slab), in (0, 2]")
    ap.add_argument("--peak-factor", type=float, help="factor: the peak wind is U + peak factor sigma_u, in (0, 10]")
    ap.add_argument("--time-scale", type=float, help="random: the gusts' time scale (s)")
    ap.add_argument("--duration", type=float, help="random: the length of the series (s)")
    ap.add_argument("--time-step", type=float, help="random: s")
    ap.add_argument("--seed", type=int, help="random: a whole number >= 0")
    return ap


def main(argv=None):
    a = parser().parse_args(argv)
    try:
        check(a)
        wind, table = read_wind(a.wind_file), pv_moment_table.load(a.moment_table)
        for name in (a.wind_file, a.moment_table, a.tables_file):
            if name is not None and os.path.exists(name) and os.path.exists(a.out) and os.path.samefile(name, a.out):
                raise TorsionError(f"--out {a.out} is the input {name}: it would be overwritten")
        rows = solve(a, wind, table)
        write(rows, a.out)
    except (TorsionError, pv_moment_table.TableError) as e:
        sys.exit(f"pv_torsion: {e}")
    print("\n".join(report(rows, a)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
