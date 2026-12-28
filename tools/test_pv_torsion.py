"""Self-tests for tools/pv_torsion.py, against closed forms.

    cd tools && python3 -m unittest -v test_pv_torsion
"""
import contextlib
import csv
import io
import math
import os
import tempfile
import unittest

import numpy as np

import pv_moment_table as mt
import pv_torsion as pt

DEG = math.pi / 180
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
STORED = os.path.join(REPO, "Tests", "Canonical_RANS", "PV_Moment_Table", "moment_table.txt")
HEAD = "geometry 2 6 1.5 7.8\n"
# C_M = 0.1 + 0.5 theta (radians): every line of the table on one straight line
A0, A1 = 0.1, 0.5
LINEAR = HEAD + "row first\n" + "".join(f"{b} {A0 + A1 * b * DEG!r} 0 0\n" for b in (-60, -20, 0, 7, 30, 60))
Q = 0.5 * 1.225 * 4 * 7.8           # M / (U^2 C_M) of this geometry


def table_of(text, beta0, k, kind="stored", row="first"):
    c = pt.Curves(mt.parse(text, "t.txt"), kind)
    return pt.Table(c, c.names.index(row), beta0 * DEG, k, Q, "table 1")


def wind_text(rows):
    return ",".join(pt.WIND_HEADER) + "\n" + "".join(",".join(repr(v) for v in r) + "\n" for r in rows)


class Static(unittest.TestCase):
    def test_linear_moment(self):
        # K (theta - theta0) = q U^2 (A0 + A1 theta): theta - theta0 = q U^2 C_M(theta0) / (K - q U^2 A1)
        k, u2 = 900.0, 48.0
        t = table_of(LINEAR, 10, k)
        want = Q * u2 * (A0 + A1 * 10 * DEG) / (k - Q * u2 * A1)
        self.assertAlmostEqual(t.static(u2) - 10 * DEG, want, places=13)
        self.assertGreater(want, 20 * DEG)               # past the table's angle at 30 degrees
        # downwards when the moment is negative, from the other side of its zero
        t = table_of(LINEAR, -30, k)
        want = Q * u2 * (A0 - A1 * 30 * DEG) / (k - Q * u2 * A1)
        self.assertLess(want, 0)
        self.assertAlmostEqual(t.static(u2) + 30 * DEG, want, places=13)
        self.assertEqual(t.static(0.0), -30 * DEG)
        # and onto another line on that side: C_M = -0.3 at 0 and -0.4 below -20 degrees
        t = table_of(HEAD + "row first\n-60 -0.4 0 0\n-20 -0.4 0 0\n0 -0.3 0 0\n20 0.5 0 0\n", 0, k)
        self.assertAlmostEqual(t.static(k * 30 * DEG / (Q * 0.4)), -30 * DEG, places=13)

    def test_divergence(self):
        # the closed form: U_d^2 = K / (q A1). Just below it the twist passes the table's end; the factor is U_d / U
        k = 900.0
        ud2 = k / (Q * A1)
        t = table_of(LINEAR, 10, k)
        self.assertIsNone(t.static(0.999 * ud2))
        self.assertIsNone(t.static(1.5 * ud2))
        rows = run_tool(LINEAR, [(1, 0.0, 0.0, 5.0, 0.0, 1.0, 30.0, 1.0)], stiffness=k, angle=10)
        self.assertAlmostEqual(float(rows[0]["divergence_factor"]), math.sqrt(ud2 / 30.0), places=8)
        self.assertAlmostEqual(float(rows[0]["stiffness_margin"]), 1 - 30.0 / ud2, places=9)
        # the end of the table at 60 degrees is reached at U^2 = K (50 deg) / (q C_M(60))
        u2 = k * 50 * DEG / (Q * (A0 + A1 * 60 * DEG))
        self.assertAlmostEqual(t.limit(30.0)[0], math.sqrt(u2 / 30.0), places=12)
        self.assertEqual(t.limit(30.0)[1], "range")
        self.assertAlmostEqual(t.static(u2 * (1 - 1e-9)), 60 * DEG, places=7)
        self.assertIsNone(t.static(u2 * (1 + 1e-9)))

    def test_jump(self):
        # C_M 0.1 to 10 degrees, up to 0.4 at 20 and constant to 60: the angle follows the wind to 10 degrees, then
        # jumps. U^2(10) = K 10 / (q 0.1); there the next static angle is on the upper line
        text = HEAD + "row first\n0 0.1 0 0\n10 0.1 0 0\n20 0.4 0 0\n60 0.4 0 0\n"
        k = 500.0
        t = table_of(text, 0, k)
        u2 = k * 10 * DEG / (Q * 0.1)
        self.assertEqual(t.limit(u2 / 4)[1], "jump")
        self.assertAlmostEqual(t.limit(u2 / 4)[0], 2.0, places=12)
        self.assertAlmostEqual(t.static(0.99 * u2), 9.9 * DEG, places=12)
        self.assertAlmostEqual(t.static(1.01 * u2), 40.4 * DEG, places=12)
        # a moment that falls to 0 on the way never lets the table go
        t = table_of(HEAD + "row first\n0 0.1 0 0\n10 0 0 0\n20 -1 0 0\n", 0, k)
        self.assertEqual(t.limit(1.0), (math.inf, "none"))
        self.assertLess(t.static(1e9), 10 * DEG)

    def test_no_moment_at_the_commanded_angle(self):
        # C_M 0 at 0 and rising to both sides (0.4 and 0.8 at 40 degrees): the table rests at 0 up to U^2 = K / (q slope)
        # of the steeper side, and above it goes there: here past the table's end
        text = HEAD + "row first\n-40 -0.8 0 0\n0 0 0 0\n40 0.4 0 0\n"
        k = 500.0
        ud2 = k * 40 * DEG / (Q * 0.8)
        t = table_of(text, 0, k)
        self.assertEqual(t.static(0.99 * ud2), 0.0)
        self.assertIsNone(t.static(1.01 * ud2))
        self.assertAlmostEqual(t.limit(ud2 / 4)[0], 2.0, places=12)
        self.assertEqual(t.limit(ud2 / 4)[1], "jump")
        # with a moment that levels off it finds a new angle on that side: q U^2 0.8 / K below -40 degrees
        t = table_of(text.replace("first\n", "first\n-80 -0.8 0 0\n"), 0, k)
        self.assertAlmostEqual(t.static(1.5 * ud2), -60 * DEG, places=12)
        self.assertEqual(table_of(HEAD + "row first\n-40 0.8 0 0\n0 0 0 0\n40 -1 0 0\n", 0, k).limit(9.0),
                         (math.inf, "none"))

    def test_slope_where_lines_meet(self):
        # at an angle of the table the margin takes the steeper line, and an excluded range's line never counts
        text = HEAD + "row first\n0 0.1 0 0\n10 0.2 0 0\n20 0.6 0 0\n30 0.7 0 0\n"
        t = table_of(text, 10, 1.0)
        for got, want in zip(sorted(t.slopes(10 * DEG)), (0.1 / (10 * DEG), 0.4 / (10 * DEG))):
            self.assertAlmostEqual(got, want, places=12)
        level = HEAD + "row first\n-20 0 0 0\n0 0 0 0\n20 0.4 0 0\n"           # no twist: the angle stays where they meet
        r = run_tool(level, [(1, 0.0, 0.0, 5.0, 0.0, 1.0, 25.0, 1.0)], angle=0, stiffness=9000)[0]
        self.assertEqual(float(r["twist"]), 0.0)
        self.assertAlmostEqual(float(r["stiffness_margin"]), 1 - Q * 25 * 0.4 / (20 * DEG) / 9000, places=9)
        t = table_of("excluded 10 20\n" + text, 10, 1.0)
        self.assertEqual((t.lo, t.hi), (0.0, 10 * DEG))
        self.assertEqual(len(t.slopes(10 * DEG)), 1)
        self.assertAlmostEqual(t.slopes(10 * DEG)[0], 0.1 / (10 * DEG), places=12)
        t = table_of("excluded 10 20\n" + text, 20, 1.0)
        self.assertAlmostEqual(t.lo, 20 * DEG)
        self.assertAlmostEqual(t.slopes(20 * DEG)[0], 0.1 / (10 * DEG), places=12)
        with self.assertRaises(pt.TorsionError):
            table_of("excluded 10 20\n" + text, 15, 1.0)
        with self.assertRaises(pt.TorsionError):
            table_of(text, 31, 1.0)


class Curve(unittest.TestCase):
    TEXT = HEAD + "row first\n0 0.1 0 0 2 0.5\n20 0.3 0 0 1.5 0.2\nrow interior\n0 0.2 0 0 2 0.4\n20 0.8 0 0 1.5 0.1\n"

    def test_the_four_curves(self):
        s = (2 * math.cos(20 * DEG) / 1.5) ** 2
        for kind, f, g in (("stored", 0.3, 1), ("own_width", 0.3 * s, 1), ("turning", 0.3 * 0.2, 0.2),
                           ("own_width_turning", 0.3 * s * 0.2, 0.2)):
            t = table_of(self.TEXT, 20, 1.0, kind)
            self.assertAlmostEqual(t.f0, f, places=14)
            self.assertAlmostEqual(t.a, Q / g, places=10)
        # at any commanded angle the moment is C_M's (scaled), whatever the change of UN2: C_M and G are each linear
        for beta in (10, 2.5):
            t = table_of(self.TEXT, beta, 1.0, "turning")
            self.assertAlmostEqual(t.a * t.f0, Q * (0.1 + 0.01 * beta), places=10)
            t = table_of(self.TEXT, beta, 1.0, "own_width_turning")
            self.assertAlmostEqual(t.a * t.f0, Q * (0.1 + (0.3 * s - 0.1) * beta / 20), places=10)
        # the row classes are separate
        t = table_of(self.TEXT, 5, 1.0, "stored", "interior")
        self.assertAlmostEqual(t.f0, 0.35, places=14)

    def test_against_the_reader(self):
        # the moment at the commanded angle, on and between the stored table's angles, is the reader's
        table = mt.load(STORED)
        for kind in ("stored", "turning"):
            c = pt.Curves(table, kind)
            for cls, row in enumerate(c.names):
                for beta in (-50, -12.5, -2.5, 0, 1, 2.5, 17, 25, 41):
                    t = pt.Table(c, cls, beta * DEG, 1.0, Q, "")
                    self.assertAlmostEqual(t.a * t.f0, table.loads(row, beta, 1.0)["moment"], delta=0.002)

    def test_columns_needed(self):
        with self.assertRaises(pt.TorsionError) as e:
            table_of(LINEAR, 0, 1.0, "own_width")
        self.assertIn("no WIDTH and UN2_RATIO", str(e.exception))

    def test_stored_table(self):
        # the first row of the repository's table: without the false fall at 25 to 30 degrees the scaled moment on the
        # inflow's speed is nearly level there, and the stored one falls by 42 %
        c = pt.Curves(mt.load(STORED), "own_width_turning")
        b = np.radians([25.0, 30.0])
        f = c.value(np.zeros(2, int), b)[0]
        self.assertAlmostEqual(f[1] / f[0], 0.934, places=3)
        f = pt.Curves(mt.load(STORED), "turning").value(np.zeros(2, int), b)[0]
        self.assertAlmostEqual(f[1] / f[0], 0.575, places=3)


class March(unittest.TestCase):
    I, K, Z = 40.0, 9000.0, 0.03

    def test_free_decay_in_still_air(self):
        # theta = e^(-Z w t) (cos wd t + Z / sqrt(1 - Z^2) sin wd t): the logarithmic decrement 2 pi Z / sqrt(1 - Z^2)
        # after each period 2 pi / wd
        w = math.sqrt(self.K / self.I)
        wd = w * math.sqrt(1 - self.Z ** 2)
        c = 2 * self.Z * math.sqrt(self.K * self.I)
        n = 200
        theta, omega = pt.march(np.array([0.1]), np.array([0.0]), lambda th, om, *_: (-c * om - self.K * th) / self.I,
                                2 * math.pi / wd / n, 5 * n)
        self.assertAlmostEqual(math.log(0.1 / theta[0]) / 5, 2 * math.pi * self.Z / math.sqrt(1 - self.Z ** 2), places=6)
        self.assertAlmostEqual(omega[0] / (0.1 * w), 0.0, places=6)

    def test_harmonic_moment(self):
        # the steady answer to M0 cos(wf t): amplitude M0 / sqrt((K - I wf^2)^2 + (c wf)^2), phase atan2(c wf, K - I wf^2)
        z, wf = 0.2, 0.8 * math.sqrt(self.K / self.I)
        c = 2 * z * math.sqrt(self.K * self.I)
        amp = 50.0 / math.hypot(self.K - self.I * wf ** 2, c * wf)
        phase = math.atan2(c * wf, self.K - self.I * wf ** 2)
        errors = []
        for n in (40, 80):
            dt = 2 * math.pi / wf / n
            theta, omega = pt.march(
                np.array([amp * math.cos(phase)]), np.array([amp * wf * math.sin(phase)]),
                lambda th, om, i, part: (50.0 * math.cos(wf * (i + part) * dt) - c * om - self.K * th) / self.I, dt, 20 * n)
            cos, sin = theta[0], omega[0] / wf
            errors.append(math.hypot(cos - amp * math.cos(phase), sin - amp * math.sin(phase)) / amp)
        self.assertLess(errors[0], 1e-4)
        self.assertGreater(errors[0] / errors[1], 14)            # fourth order: 16

    def test_wind_damping(self):
        # c_a is minus the derivative, at rest, of the moment on the turned relative wind: at the arm r towards the edge
        # that meets the wind (at -r (cos, sin)) the plate moves with r theta' (sin, -cos)
        t = table_of(LINEAR, 25, 1.0)
        u, beta = 6.0, 25 * DEG
        for r in (0.7, -0.4):
            def moment(rate):
                vx, vz = u - r * rate * math.sin(beta), r * rate * math.cos(beta)
                return t.a * (vx * vx + vz * vz) * t.f(beta - math.atan2(vz, vx))
            h = 1e-4
            self.assertAlmostEqual(t.air_damping(beta, u, r), -(moment(h) - moment(-h)) / (2 * h), places=5)
        self.assertGreater(t.air_damping(beta, u, 0.7), 1.0)

    def test_wind_damping_at_a_fixed_slab_wind(self):
        # C_M (scaled) from 0.1 to 0.3 s over 20 degrees while G falls from 0.5 to 0.2: the static slope of F is that of
        # the product, the damping's that of C_M times G there; the motion uses the same
        s = (2 * math.cos(20 * DEG) / 1.5) ** 2
        t = table_of(Curve.TEXT, 10, 1.0, "own_width_turning")
        want = 0.35 * (0.3 * s - 0.1) / (20 * DEG)
        turn = -0.3 / (20 * DEG) * (0.1 + 0.3 * s) / 2                 # C_M times the slope of G
        self.assertAlmostEqual(sum(t.slopes((10 + d) * DEG)[0] for d in (-0.01, 0.01)) / 2, want + turn, places=9)
        self.assertAlmostEqual(t.slopes(10 * DEG, still=True)[0], want, places=9)
        self.assertAlmostEqual(float(t.c.value(0, 10 * DEG)[1]), want, places=9)
        c = t.a * 3.0 * 0.5 * (want * math.cos(10 * DEG) + 2 * t.f0 * math.sin(10 * DEG))
        self.assertAlmostEqual(t.air_damping(10 * DEG, 3.0, 0.5), c, places=8)

    def test_damping_where_lines_meet(self):
        t = table_of(HEAD + "row first\n-10 0 0 0\n0 0 0 0\n10 0.5 0 0\n", 0, 1.0)
        m = 0.5 / (10 * DEG)
        self.assertEqual(t.air_damping(0.0, 2.0, 1.0), 0.0)                       # the smaller of 0 and a 2 m
        self.assertAlmostEqual(t.air_damping(0.0, 2.0, -1.0), -Q * 2.0 * m, places=10)

    def test_gust_response_has_the_wind_damping(self):
        # no gusts, no structural damping, a start off the static angle: the peaks' decay is the wind's damping. The
        # table swings by e^(-c_a t / 2 I): at the end of ten periods its energy has fallen by e^(-20 pi c_a / (2 I w))
        t = table_of(LINEAR, 0, 9000.0)
        u, arm, inertia = 5.0, 1.0, 40.0
        ca = t.air_damping(t.static(u * u), u, arm)
        w = math.sqrt((9000.0 - t.a * u * u * A1) / inertia)
        seen = []
        original, dt = pt.march, 2 * math.pi / w / 100

        def spy(theta, omega, accel, dt, steps, observe):
            seen.append(original(theta, omega, accel, dt, steps, observe))
            return seen[-1]
        pt.march = spy
        try:
            pt.random_peaks(t.c, [t], np.array([inertia]), np.zeros(1), arm, np.array([t.static(u * u) + 0.01]),
                            np.array([u]), np.zeros(1), [1], 0, 1.0, dt, 1000)
        finally:
            pt.march = original
        left = (seen[0][0][0] - t.static(u * u)) / 0.01
        self.assertAlmostEqual(left, math.exp(-ca / (2 * inertia) * 1000 * dt), places=3)
        self.assertLess(left, 0.9)


class Gusts(unittest.TestCase):
    def test_variance_and_time_scale(self):
        # 400 tables, 2000 steps of 0.1 s: variance 1 and a correlation e^(-t / T) at t = T and at 2 T
        dt, scale = 0.1, 2.0
        g = pt.GustSeries(range(1, 401), 7, dt, scale)
        x = []
        for _ in range(2000):
            x.append(g.now)
            g.advance()
        x = np.array(x)
        self.assertAlmostEqual(float(x[0].var()), 1.0, delta=0.15)             # stationary from the first sample
        self.assertAlmostEqual(float((x ** 2).mean()), 1.0, delta=0.02)
        self.assertAlmostEqual(float((x[:-20] * x[20:]).mean()), math.exp(-1), delta=0.02)
        self.assertAlmostEqual(float((x[:-40] * x[40:]).mean()), math.exp(-2), delta=0.02)
        self.assertLess(abs(float((x[:, 0] * x[:, 1]).mean())), 0.3)             # two tables have their own

    def test_a_table_keeps_its_series(self):
        a, b = pt.GustSeries([1, 2, 3], 5, 0.1, 1.0), pt.GustSeries([3], 5, 0.1, 1.0)
        c = pt.GustSeries([3], 6, 0.1, 1.0)
        for _ in range(1500):
            a.advance(), b.advance(), c.advance()
        self.assertEqual(a.now[2], b.now[0])
        self.assertNotEqual(b.now[0], c.now[0])

    def test_linear_response_variance(self):
        # a small gust on a table with a level C_M: M = q (U^2 + 2 U sigma n), and theta of a damped oscillator under an
        # exponentially correlated force F of time scale T has the variance
        # sF^2 (b + d) / (I^2 w^2 d (b^2 + b d + w^2)), b = 1/T, d = c/I
        t = table_of(HEAD + "row first\n-20 0.1 0 0\n20 0.1 0 0\n", 0, 4000.0)
        inertia, u, sigma, scale, n = 40.0, 10.0, 0.05, 0.4, 300
        w2, d = 4000.0 / inertia, 2 * 0.1 * math.sqrt(4000.0 / inertia)
        b = 1 / scale
        want = (2 * Q * 0.1 * u * sigma) ** 2 * (b + d) / (inertia ** 2 * w2 * d * (b * b + b * d + w2))
        seen, force = [], []
        original = pt.march

        def spy(theta, omega, accel, dt, steps, observe):
            def watch(i, th, om):
                th, om = observe(i, th, om)
                force.append(4000.0 * th + d * inertia * om)
                if i > 400:
                    seen.append(th)
                return th, om
            return original(theta, omega, accel, dt, steps, watch)
        pt.march = spy
        try:
            peak, tube, left, met = pt.random_peaks(
                t.c, [t] * n, np.full(n, inertia), np.full(n, d * inertia), 0.0, np.full(n, t.static(u * u)),
                np.full(n, u), np.full(n, sigma), range(1, n + 1), 3, scale, 0.02, 3000)
        finally:
            pt.march = original
        seen = np.array(seen)
        self.assertAlmostEqual(float(seen.var()) / want, 1.0, delta=0.04)
        self.assertFalse(left.any())
        # the peaks are those of the series
        whole = np.abs(seen).max(axis=0)
        self.assertTrue(np.all(met[0] <= seen.min(axis=0)) and np.all(met[1] >= seen.max(axis=0)))
        self.assertGreater(met[2].min(), u + 2 * sigma)
        self.assertTrue(np.all(np.abs(peak) >= whole - 1e-15))
        np.testing.assert_allclose(np.abs(tube), np.abs(force).max(axis=0), rtol=1e-12)      # spring and damper

    def test_wind_that_turns_round(self):
        # no mean wind: the gusts blow both ways, a table with an odd C_M sees +-theta alike, and one whose angles do
        # not hold the mirror image is reported
        odd = HEAD + "row first\n-40 -0.4 0 0\n0 0 0 0\n40 0.4 0 0\n"
        args = (np.array([40.0]), np.array([100.0]), 0.0)
        rest = (np.array([0.0]), np.array([4.0]), [1], 1, 1.0, 0.02, 2000)
        t = table_of(odd, 20, 4000.0)
        peak, _, left, met = pt.random_peaks(t.c, [t], *args, np.array([20 * DEG]), *rest)
        self.assertFalse(left[0])
        self.assertGreater(peak[0], 20 * DEG)                  # pushed up by a wind from either side
        self.assertEqual(met[1][0], peak[0])
        self.assertGreater(min(met[2][0], met[3][0]), 4.0)     # one standard deviation, from the front and the back
        # a level C_M pushes one way in a wind onto the front and the other way in one onto the back
        level, n = table_of(HEAD + "row first\n-40 0.1 0 0\n40 0.1 0 0\n", 0, 4000.0), 40
        peak, tube, left, _ = pt.random_peaks(level.c, [level] * n, np.full(n, 40.0), np.full(n, 100.0), 0.0, np.zeros(n),
                                           np.zeros(n), np.full(n, 4.0), range(n), 1, 1.0, 0.02, 1000)
        self.assertFalse(left.any())
        for v in (peak, tube):
            self.assertTrue(10 <= np.sum(v > 0) <= 30)
        t = table_of(HEAD + "row first\n0 0 0 0\n40 0.4 0 0\n", 20, 4000.0)
        self.assertTrue(pt.random_peaks(t.c, [t], *args, np.array([20 * DEG]), *rest)[2][0])


BASE = dict(geometry=(2, 6, 1.5, 7.8), azimuth=270, angle=20, inertia=40, stiffness=9000, damping_ratio=0.02, arm=0.25)


def argv(d, table, **keys):
    out = [os.path.join(d, "wind.csv"), table, "--out", os.path.join(d, "out.csv")]
    for name, v in {**BASE, **keys}.items():
        if v is not None:
            out += ["--" + name.replace("_", "-")] + [str(x) for x in (v if isinstance(v, tuple) else (v,))]
    return out


def run_tool(table, wind, log=None, files=None, **keys):
    with tempfile.TemporaryDirectory() as d:
        with open(os.path.join(d, "wind.csv"), "w") as f:
            f.write(wind if isinstance(wind, str) else wind_text(wind))
        if "\n" in table:
            path = os.path.join(d, "table.txt")
            with open(path, "w") as f:
                f.write(table)
            table = path
            keys.setdefault("moment_curve", "stored")
        if files is not None:
            keys["tables_file"] = os.path.join(d, "own.csv")
            with open(keys["tables_file"], "w") as f:
                f.write(files)
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            pt.main(argv(d, table, **keys))
        if log is not None:
            log.append(out.getvalue())
        with open(os.path.join(d, "out.csv")) as f:
            return list(csv.DictReader(f))


def farm(rows, columns):
    """Rows of tables facing west (a wind from the west), 6 m apart, 8 m along the rows; no two alike."""
    out = []
    for r in range(rows):
        for c in range(columns):
            u2 = 20.0 + 0.3 * c if r == 0 else 6.0 + 0.05 * c + 0.4 * r
            out.append((r * columns + c + 1, 6.0 * r, 8.0 * c, math.sqrt(u2), 0.0, 1.5, u2, 0.5 + 0.01 * c))
    return out


FACTOR = dict(gust="factor", sigma_ratio=1.0, peak_factor=3.0)
RANDOM = dict(gust="random", sigma_ratio=1.0, time_scale=2.0, duration=20.0, time_step=0.02, seed=1)


class Tool(unittest.TestCase):
    def test_farm_of_1000_tables(self):
        # each table's answer is its own: the front row's tables alone give what the farm gives, with every gust type
        wind = farm(25, 40)
        for keys in ({}, FACTOR, {**RANDOM, "time_step": 0.01}):
            whole = run_tool(STORED, wind, **keys)
            self.assertEqual(len(whole), 1000)
            self.assertEqual([r["row"] for r in whole], ["first"] * 40 + ["interior"] * 960)
            for i in (0, 17, 39):
                alone = run_tool(STORED, [wind[i]], **keys)[0]
                for name in pt.OUT:
                    if name in ("row", "limit", "status"):
                        self.assertEqual(alone[name], whole[i][name])
                    else:
                        self.assertEqual(alone[name] == "", whole[i][name] == "", name)
                        if alone[name]:
                            self.assertAlmostEqual(float(alone[name]), float(whole[i][name]), places=7, msg=name)
            self.assertNotEqual(whole[0]["peak_angle"], whole[17]["peak_angle"])

    def test_numbers(self):
        # one table on the linear C_M: every column against the closed form
        u2, k, inertia, z = 25.0, 9000.0, 40.0, 0.02
        wind = [(7, 3.0, 4.0, 5.0, 12.0, 9.0, u2, 1.44)]
        r = run_tool(LINEAR, wind, capacity=150, **FACTOR)[0]
        self.assertEqual((r["table"], r["x"], r["y"], r["row"], r["un2"]), ("7", "3", "4", "first", "25"))
        self.assertAlmostEqual(float(r["off_normal"]), 12.0, places=8)

        def twist(u2):
            return Q * u2 * (A0 + A1 * 20 * DEG) / (k - Q * u2 * A1)
        self.assertAlmostEqual(float(r["twist"]) * DEG, twist(u2), places=10)
        self.assertAlmostEqual(float(r["angle"]), 20 + twist(u2) / DEG, places=7)
        self.assertAlmostEqual(float(r["moment"]), k * twist(u2), places=6)
        beta, m1 = 20 * DEG + twist(u2), Q * u2 * A1
        ca = 0.5 / 5.0 * (m1 * math.cos(beta) + 2 * k * twist(u2) * math.sin(beta))      # the arm 0.25 chords, 0.5 m
        self.assertAlmostEqual(float(r["damping_ratio"]), z + ca / (2 * math.sqrt(k * inertia)), places=9)
        self.assertAlmostEqual(float(r["damping_ratio_other_edge"]), z - ca / (2 * math.sqrt(k * inertia)), places=9)
        top = 5.0 + 3.0 * 1.2                         # sigma = sqrt(k_slab), not the k at the axis
        self.assertAlmostEqual(float(r["gust_factor"]), top / 5.0, places=9)
        self.assertAlmostEqual(float(r["peak_moment"]), k * twist(top ** 2), places=6)
        self.assertAlmostEqual(float(r["peak_angle"]), 20 + twist(top ** 2) / DEG, places=7)
        self.assertAlmostEqual(float(r["utilisation"]), k * twist(top ** 2) / 150, places=8)
        self.assertEqual(r["status"], "over_capacity")
        # without gusts the peaks are the static answer; the moment follows the density
        r = run_tool(LINEAR, wind, air_density=2.45, stiffness=18000)[0]
        self.assertAlmostEqual(float(r["twist"]) * DEG, twist(u2), places=10)
        self.assertEqual(r["peak_moment"], r["moment"])
        self.assertEqual((r["utilisation"], r["gust_factor"], r["status"]), ("", "", "ok"))

    def test_statuses(self):
        wind = [(1, 0.0, 0.0, 5.0, 0.0, 1.0, 25.0, 1.0)]
        r = run_tool(LINEAR, wind, stiffness=200)[0]
        self.assertEqual((r["status"], r["angle"], r["peak_angle"]), ("no_equilibrium", "", ""))
        r = run_tool(LINEAR, wind, stiffness=450, **FACTOR)[0]
        self.assertEqual(r["status"], "gust_no_equilibrium")
        self.assertNotEqual(r["angle"], "")
        r = run_tool(LINEAR, wind, damping_ratio=0, arm=-0.25)[0]
        self.assertEqual(r["status"], "negative_damping")
        log = []
        r = run_tool(LINEAR, wind, log, stiffness=450, **RANDOM)[0]
        self.assertEqual((r["status"], r["peak_moment"]), ("left_range", ""))
        self.assertIn("status: 1 left_range", log[0])

    def test_past_a_jump(self):
        # test_jump's curve: the mean wind, or only the gust's, above the jump at 10 degrees
        text = HEAD + "row first\n0 0.1 0 0\n10 0.1 0 0\n20 0.4 0 0\n60 0.4 0 0\n"
        u2 = 500.0 * 10 * DEG / (Q * 0.1)
        log = []
        for f, keys, want in ((1.05, {}, "past_jump"), (1.05, FACTOR, "past_jump"), (0.9, {}, "ok"),
                              (0.9, FACTOR, "gust_past_jump")):
            keys = {**keys, **({"peak_factor": 1.0} if keys else {})}
            r = run_tool(text, [(1, 0.0, 0.0, 5.0, 0.0, 1.0, u2 * f, 0.5)], log, angle=0, stiffness=500, **keys)[0]
            self.assertEqual(r["status"], want)
        self.assertIn("smallest limit factor on the wind speed: 0.9759", log[0])

    def test_step_with_the_winds_damping(self):
        # a soft, light table with a strong wind damping: the still-air period alone would allow 0.02 s
        wind = [(1, 0.0, 0.0, 10.0, 0.0, 1.0, 100.0, 1.0)]
        keys = dict(angle=41, arm=-0.25, stiffness=192, inertia=0.78, first_tables="none", moment_curve="own_width_turning",
                    **{**RANDOM, "duration": 60})
        self.refused("with the wind it meets", wind=wind, table=STORED, **keys)
        r = run_tool(STORED, wind, **{**keys, "time_step": 0.001, "duration": 5})[0]
        self.assertEqual(r["status"], "ok")
        self.assertLess(abs(float(r["peak_angle"]) - float(r["angle"])), 0.01)

    def test_longest_step(self):
        # C_M falls by 0.1 per degree between 10 and 20 degrees and is level elsewhere; one turn of the wind mirrors it
        text = HEAD + "row first\n-40 1.2 0 0\n10 1.2 0 0\n20 0.2 0 0\n40 0.2 0 0\n"
        k, inertia, u, arm = 4000.0, 40.0, 10.0, 0.5
        t = table_of(text, 0, k)
        drop = 1.0 / (10 * DEG)
        def period(stiff):
            return 2 * math.pi * math.sqrt(inertia / stiff) / 20
        args = (0.0, inertia, 0.0)                     # no arm, no damper: the period alone
        self.assertAlmostEqual(t.longest_step(0, 5 * DEG, u, 0, *args), period(k), places=12)
        self.assertAlmostEqual(t.longest_step(5 * DEG, 12 * DEG, u, 0, *args), period(k + Q * u * u * drop), places=12)
        self.assertAlmostEqual(t.longest_step(-12 * DEG, 5 * DEG, 0, u, *args), period(k + Q * u * u * drop), places=12)
        # a light table: one over the rate of damping, the damper's and the wind's
        inertia, damp = 0.001, 30.0
        rate = (damp + Q * u * arm * 2 * 1.2) / inertia
        self.assertAlmostEqual(t.longest_step(0, 5 * DEG, u, 0, arm, inertia, damp) * rate, 1.0, places=9)
        self.assertAlmostEqual(t.longest_step(0, 5 * DEG, 0, 0, arm, inertia, damp) * damp / inertia, 1.0, places=9)
        rate = (damp + Q * u * arm * (drop + 2 * 1.2)) / inertia
        self.assertAlmostEqual(t.longest_step(0, 15 * DEG, u, 0, -arm, inertia, damp) * rate, 1.0, places=9)

    def test_step_checked_after_the_run(self):
        # test_longest_step's curve: at 8 degrees in the mean wind, on the falling part beyond 10 degrees in the gusts only
        keys = dict(table=HEAD + "row first\n-40 1.2 0 0\n10 1.2 0 0\n20 0.2 0 0\n40 0.2 0 0\n", angle=0, stiffness=4000,
                    wind=[(1, 0.0, 0.0, 5.0, 0.0, 1.0, 25.0, 1.0)], **{**RANDOM, "time_step": 0.03})
        self.refused("with the wind it meets", **keys)
        self.assertEqual(run_tool(**{**keys, "sigma_ratio": 0.01})[0]["status"], "ok")

    def test_out_is_not_an_input(self):
        with tempfile.TemporaryDirectory() as d:
            for name, text in (("wind.csv", wind_text([(1, 0.0, 0.0, 5.0, 0.0, 1.0, 25.0, 1.0)])), ("t.txt", LINEAR),
                               ("own.csv", "table,angle\n1,3\n")):
                with open(os.path.join(d, name), "w") as f:
                    f.write(text)
            for name in ("wind.csv", "t.txt", "own.csv"):
                with open(os.path.join(d, name)) as f:
                    before = f.read()
                a = argv(d, os.path.join(d, "t.txt"), moment_curve="stored", tables_file=os.path.join(d, "own.csv"))
                a[a.index("--out") + 1] = os.path.join(d, ".", name)
                with self.assertRaises(SystemExit) as e:
                    pt.main(a)
                self.assertIn("would be overwritten", str(e.exception))
                with open(os.path.join(d, name)) as f:
                    self.assertEqual(f.read(), before)

    def test_tables_end_to_end(self):
        # 30 tables without a gap behind a front row without its first m: exactly m stand free in the second row
        for m in range(1, 30):
            at = [(0.0, 7.8 * j) for j in range(m, 30)] + [(6.0, 7.8 * j) for j in range(30)]
            wind = {"x": np.array([p[0] for p in at]), "y": np.array([p[1] for p in at]), "un2": np.ones(len(at))}
            self.assertEqual(int(pt.first_row(wind, 270, 6, 7.8)[30 - m:].sum()), m)

    def test_wind_onto_the_back(self):
        # the mirror image: UN2 < 0 on a table at -20 degrees is a wind onto +20 with every sign turned
        front = run_tool(LINEAR, [(1, 0.0, 0.0, 5.0, 0.0, 1.0, 25.0, 1.0)], **RANDOM)[0]
        log = []
        back = run_tool(LINEAR, [(1, 0.0, 0.0, 5.0, 180.0, 1.0, -25.0, 1.0)], log, angle=-20, **RANDOM)[0]
        for name in ("angle", "twist", "moment", "peak_angle", "peak_moment"):
            self.assertAlmostEqual(float(back[name]), -float(front[name]), places=9)
        for name in ("stiffness_margin", "divergence_factor", "damping_ratio", "limit_factor"):
            self.assertEqual(back[name], front[name])
        self.assertIn("un2 < 0 at 1 tables", log[0])

    def test_row_classes(self):
        # two rows facing south (a wind from the south), the second shifted by one table: its last table stands free
        wind = [(1, 0.0, 0.0), (2, 8.0, 0.0), (3, 8.0, 6.0), (4, 16.0, 6.0)]

        def classes(un2, direction, **keys):
            full = [(t, x, y, 3.0, direction, 1.0, un2, 1.0) for t, x, y in wind]
            return [r["row"][0] for r in run_tool(STORED, full, **{"azimuth": 180, **keys})]
        self.assertEqual(classes(9.0, 90.0), ["f", "f", "i", "f"])
        self.assertEqual(classes(-9.0, -90.0), ["f", "i", "f", "f"])
        self.assertEqual(classes(9.0, 90.0, first_tables="2-3"), ["i", "f", "f", "i"])
        self.assertEqual(classes(9.0, 90.0, first_tables="4,1"), ["f", "i", "i", "f"])
        self.assertEqual(classes(9.0, 90.0, first_tables="none"), ["i"] * 4)
        self.assertEqual(classes(9.0, 90.0, files="table,row\n3,first\n"), ["f"] * 4)

    def test_values_of_single_tables(self):
        wind = [(t, 0.0, 8.0 * t, 5.0, 0.0, 1.0, 25.0, 1.0) for t in (1, 2)]
        rows = run_tool(LINEAR, wind, capacity=1000,
                        files="table,angle,stiffness,capacity,inertia,damping_ratio\n2,10,5000,,80,0.05\n")
        same = run_tool(LINEAR, wind[1:], angle=10, stiffness=5000, inertia=80, damping_ratio=0.05, capacity=1000)[0]
        self.assertEqual(rows[1], same)
        self.assertEqual(rows[0], run_tool(LINEAR, wind[:1], capacity=1000)[0])
        self.assertEqual(rows[1]["commanded_angle"], "10")

    def test_warnings(self):
        log = []
        for direction in (9.0, 11.0, 169.0, 171.0):
            run_tool(LINEAR, [(1, 0.0, 0.0, 5.0, direction, 1.0, 25.0, 1.0)], log)
        self.assertEqual(["more than 10 degrees off" in t for t in log], [False, True, True, False])

    def refused(self, words, wind=None, table=LINEAR, **keys):
        with self.assertRaises(SystemExit) as e, contextlib.redirect_stderr(io.StringIO()):
            run_tool(table, wind or [(1, 0.0, 0.0, 5.0, 0.0, 1.0, 25.0, 1.0)], **keys)
        self.assertIn(words, str(e.exception))

    def test_input_ranges(self):
        for name, values in (("inertia", (0, -1, "nan", "inf")), ("stiffness", (0, "inf")), ("damping_ratio", (-0.1, 1, "nan")),
                             ("arm", (0.51, -0.51, "nan")), ("air_density", (0, "nan")), ("angle", (90, -90, "nan")),
                             ("azimuth", (-1, 360)), ("capacity", (0, "inf")), ("geometry", ((2, 6, 0, 7.8),))):
            for v in values:
                self.refused("--" + name.replace("_", "-") + " must be", **{name: v})
        for base, name, values in ((FACTOR, "sigma_ratio", (0, 2.1)), (FACTOR, "peak_factor", (0, 11)),
                                   (RANDOM, "time_scale", (0, "inf")), (RANDOM, "time_step", (0, 0.41)),
                                   (RANDOM, "duration", (1.9, 1e6)), (RANDOM, "seed", (-1,))):
            for v in values:
                self.refused("--" + name.replace("_", "-") + " must be", **{**base, name: v})
        self.refused("1/20 of its period", **{**RANDOM, "time_step": 0.03})         # the period: 0.419 s
        self.refused("61 degrees against the wind is outside", angle=61)

    def test_gust_constants_have_no_default(self):
        for base in (FACTOR, RANDOM):
            for name in base:
                if name != "gust":
                    self.refused(f"--{name.replace('_', '-')} is required with", **{**base, name: None})
        self.refused("--peak-factor has no effect with --gust random", **RANDOM, peak_factor=3)
        self.refused("--sigma-ratio has no effect with --gust none", sigma_ratio=1)

    def test_geometry_is_the_tables(self):
        for g, name in (((2.1, 6, 1.5, 7.8), "chord"), ((2, 6.1, 1.5, 7.8), "pitch"), ((2, 6, 1.4, 7.8), "axis height")):
            self.refused(f"the {name} ", geometry=g)
        # a farm with longer tables: the moment grows with the length
        wind = [(1, 0.0, 0.0, 5.0, 0.0, 1.0, 25.0, 1.0)]
        a = run_tool(LINEAR, wind)[0]
        b = run_tool(LINEAR, wind, geometry=(2, 6, 1.5, 15.6), stiffness=18000)[0]
        self.assertAlmostEqual(float(b["twist"]), float(a["twist"]), places=9)

    def test_files_refused(self):
        head = ",".join(pt.WIND_HEADER) + "\n"
        self.refused("its header must be", wind="table,x,y\n1,0,0\n")
        self.refused("no table: the solver writes", wind=head)
        self.refused("empty", wind="\n")
        self.refused("expected 8 columns, got 7", wind=head + "1,0,0,5,0,1,25\n")
        self.refused("column un2: must be finite", wind=head + "1,0,0,5,0,1,nan,1\n")
        self.refused("column y: not a number", wind=head + "1,0,a,5,0,1,25,1\n")
        self.refused("column k_slab must be >= 0", wind=head + "1,0,0,5,0,1,25,-1\n")
        self.refused("a table's number stands twice", wind=head + "1,0,0,5,0,1,25,1\n1,6,0,5,0,1,25,1\n")
        self.refused("whole number above 0", wind=head + "0,0,0,5,0,1,25,1\n")
        self.refused("table 5 is not in the wind file", files="table,angle\n5,3\n")
        self.refused("table 1 stands twice", files="table,angle\n1,3\n1,3\n")
        self.refused("needs the header table", files="table,tilt\n1,3\n")
        self.refused("table 1: --stiffness must be", files="table,stiffness\n1,-3\n")
        self.refused("no row class 'last'", files="table,row\n1,last\n")
        self.refused("table 99999999999 is not in the wind file", first_tables="1-99999999999")
        self.refused("--first-tables", first_tables="3-1")
        self.refused("cannot be read", tables_file="")
        self.refused("--first-tables", first_tables="a")
        self.refused("no WIDTH and UN2_RATIO", moment_curve="turning")
        self.refused("no row class 'interior'", first_tables="none")


if __name__ == "__main__":
    unittest.main()
