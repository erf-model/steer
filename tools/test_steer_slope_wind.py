"""Tests of the slope wind (tools/steer_case/slope_wind.py, slope_wind in the case description; CTest
steer_slope_wind_selftest).

The sun is held to the published examples of NREL's Solar Position Algorithm report (Reda and Andreas, NREL/TP-560-34302)
and of NREL's SOLPOS (its test program stest00.c); the shadow, the slope's height and length, the heat flux and the speeds
to closed forms and to numbers worked in the test.

    cd tools && python3 -m unittest -v test_steer_slope_wind
"""
import contextlib
import datetime
import io
import math
import os
import subprocess
import sys
import tempfile
import time
import unittest

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import make_steer_case  # noqa: E402
import yaml  # noqa: E402
from steer_case import CaseError, build, geo, resolve, resume, slope_wind, validate  # noqa: E402
from steer_case.terrain import Frame  # noqa: E402
from steer_input_checker import Severity, check_text  # noqa: E402
from steer_window import runplan  # noqa: E402
from test_steer_case import base_case, changed, write_hill  # noqa: E402

LAT, LON = 40.0, -105.3
RHO_CP = 101325.0 / (287.05 * 293.15) * 1006.0          # J/m3/K at 20 degrees C


def slope_case(**changes):
    e, n, _, _ = geo.latlon_to_utm(LAT, LON)
    out = changed(base_case(), domain__center_lat_lon=[LAT, LON], domain__half_width=[1500.0, 1000.0], domain__top=1500.0,
                  mesh__cell_size=100.0, terrain__file="hill.asc", wind__speed=2.0, surface__roughness=0.05,
                  slope_wind={"time": "2026-07-15 09:00", "utc_offset": -6, "air_temperature": 20.0})
    return changed(out, **changes)


def write_terrain(folder):
    e, n, _, _ = geo.latlon_to_utm(LAT, LON)
    write_hill(os.path.join(folder, "hill.asc"), n=90, cell=50.0, x0=e - 2250.0, y0=n - 2250.0)


def ramp(nx=40, ny=9, dx=50.0, slope=0.25, foot=10, crest=30):
    """z [y, x]: level to column ``foot``, rising towards +x to column ``crest``, level beyond."""
    i = np.clip(np.arange(nx), foot, crest) - foot
    return np.tile(slope * dx * i, (ny, 1))


class SunTests(unittest.TestCase):
    def test_the_example_of_the_solar_position_algorithms_report(self):
        utc = datetime.datetime(2003, 10, 17, 19, 30, 30)
        azimuth, elevation, _ = slope_wind.sun_position(utc, 39.742476, -105.1786)
        self.assertAlmostEqual(azimuth, 194.34024, delta=0.01)
        self.assertAlmostEqual(elevation, 90.0 - 50.11162, delta=0.01)         # its refraction is for 820 mbar and 11 C

    def test_the_example_of_solpos(self):
        utc = datetime.datetime(1999, 7, 22, 14, 45, 37)
        azimuth, elevation, intensity = slope_wind.sun_position(utc, 33.65, -84.43)
        self.assertAlmostEqual(azimuth, 97.032875, delta=0.01)
        self.assertAlmostEqual(elevation, 48.409931, delta=0.01)
        # SOLPOS takes the distance from Spencer's series, 0.09 % from the Almanac's here (0.9 W/m2 of 990)
        # extraterrestrial radiation on level ground, and on a panel tilted by 33.65 degrees towards 135 degrees
        flat = 1353.0 * slope_wind.light(np.zeros(1), np.zeros(1), azimuth, elevation, intensity, np.zeros(1, bool))[0]
        self.assertAlmostEqual(flat, 989.668518, delta=1.2)
        t, a = math.tan(math.radians(33.65)), math.radians(135.0)
        tilted = slope_wind.light(np.array([-t * math.sin(a)]), np.array([-t * math.cos(a)]), azimuth, elevation, intensity,
                                  np.zeros(1, bool))[0]
        self.assertAlmostEqual(1353.0 * tilted, 1207.547363, delta=1.4)

    def test_seasons_and_midnight(self):
        noon = datetime.datetime(2026, 6, 21, 12)
        for lat in (0.0, 40.0, -30.0):
            azimuth, elevation, intensity = slope_wind.sun_position(noon, lat, 0.0)
            self.assertAlmostEqual(elevation, 90.0 - abs(lat - 23.44), delta=0.2)
            self.assertLess(min(abs(azimuth - (180.0 if lat > 23.44 else 0.0)), 360.0 - azimuth), 3.0)
        self.assertAlmostEqual(intensity, 1.0 / 1.0163 ** 2, delta=1e-3)                    # near aphelion
        self.assertLess(slope_wind.sun_position(noon + datetime.timedelta(hours=12), 40.0, 0.0)[1], -20.0)


class GroundTests(unittest.TestCase):
    def test_gradient_of_a_plane_is_its_slope_to_the_edge(self):
        x, y = np.meshgrid(50.0 * np.arange(7), 40.0 * np.arange(6))
        zx, zy = slope_wind.gradient(0.3 * x - 0.1 * y + 5.0, 50.0, 40.0)
        np.testing.assert_allclose(zx, 0.3, atol=1e-13)
        np.testing.assert_allclose(zy, -0.1, atol=1e-13)

    def test_gradient_is_horns(self):
        z = np.zeros((3, 3))
        z[2, 2] = 8.0                                                    # a corner: weight 1 of 8
        zx, zy = slope_wind.gradient(z, 2.0, 4.0)
        self.assertAlmostEqual(zx[1, 1], 0.5)
        self.assertAlmostEqual(zy[1, 1], 0.25)

    def test_column_heights(self):
        frame = Frame((0.0, 0.0), 1.0, 1.0, 1.0, 1.0)
        frame.x_lo, frame.x_hi, frame.y_lo, frame.y_hi = 0.0, 30.0, 0.0, 20.0
        x = np.array([2.0, 8.0, 15.0, 5.0, 25.0, 25.0, -5.0])
        y = np.array([5.0, 5.0, 5.0, 15.0, 15.0, 5.0, 5.0])
        z = np.array([1.0, 3.0, 7.0, 4.0, 10.0, 7.0, 1.0e6])            # the last lies outside
        got = slope_wind.column_heights(x[:-1], y[:-1], z[:-1], frame, 3, 2)
        np.testing.assert_allclose(got[0], [2.0, 7.0, 7.0])
        self.assertAlmostEqual(got[1, 0], 4.0)
        # the empty cell's centre is (15, 15); its four nearest points, at squared distances 100, 100, 100 and 149
        w = 1.0 / np.array([100.0, 100.0, 100.0, 149.0])
        self.assertAlmostEqual(got[1, 1], float((w * [7.0, 4.0, 10.0, 3.0]).sum() / w.sum()), places=9)
        both = slope_wind.column_heights(x, y, z, frame, 3, 2)
        self.assertEqual(both[0, 0], 2.0)

    def test_the_nearest_points(self):
        rng = np.random.default_rng(3)
        for n, points in ((3, 40), (300, 40), (900, 40), (900, 1)):
            x, y = rng.random(n) ** 3 * 5000.0, rng.random(n) * 900.0                       # crowded towards x = 0
            cx, cy = rng.random(points) * 6000.0 - 500.0, rng.random(points) * 1000.0
            index, d2 = slope_wind.nearest(x, y, cx, cy)
            every = np.sort((cx[:, None] - x) ** 2 + (cy[:, None] - y) ** 2, axis=1)[:, :min(n, 4)]
            np.testing.assert_allclose(np.sort(d2, axis=1), every, rtol=1e-12)
            np.testing.assert_allclose((cx[:, None] - x[index]) ** 2 + (cy[:, None] - y[index]) ** 2, d2, rtol=1e-12)

    def test_many_empty_cells(self):
        # 250,000 columns on 160,000 points: compared with every point each, this took minutes
        s = (np.arange(400) + 0.5) / 400.0
        x, y = (q.ravel() for q in np.meshgrid(s, s))
        frame = Frame((0.0, 0.0), 1.0, 1.0, 1.0, 1.0)
        frame.x_lo, frame.x_hi, frame.y_lo, frame.y_hi = 0.0, 1.0, 0.0, 1.0
        start = time.process_time()
        z = slope_wind.column_heights(x, y, 2.0 * x - y, frame, 500, 500)
        self.assertLess(time.process_time() - start, 20.0)
        c = (np.arange(500) + 0.5) / 500.0
        self.assertLess(np.abs(z - (2.0 * c[None, :] - c[:, None])).max(), 3.0 / 400.0)

    def test_shadow_of_a_wall(self):
        z = np.zeros((8, 40))
        z[:, 30] = 100.0
        # sun in the east at 30 degrees: the shadow reaches 100 / tan(30) = 173.2 m west, 17.3 cells of 10 m
        got = slope_wind.shaded(z, 10.0, 10.0, 90.0, 30.0)
        want = np.zeros((8, 40), bool)
        want[:, 13:30] = True
        np.testing.assert_array_equal(got, want)
        # from the west the other side, to the domain's end; from the north, along the wall, none
        np.testing.assert_array_equal(slope_wind.shaded(z, 10.0, 10.0, 270.0, 30.0), np.tile(np.arange(40) > 30, (8, 1)))
        self.assertFalse(slope_wind.shaded(z, 10.0, 10.0, 0.0, 30.0)[:, :30].any())
        self.assertTrue(slope_wind.shaded(z, 10.0, 10.0, 90.0, 0.0).all())
        self.assertFalse(slope_wind.shaded(np.zeros((8, 40)), 10.0, 10.0, 90.0, 0.5).any())

    def test_shadow_on_cells_longer_than_wide(self):
        z = np.zeros((40, 8))
        z[30, :] = 100.0
        got = slope_wind.shaded(z, 10.0, 20.0, 0.0, 30.0)                                 # sun in the north, 8.66 rows
        want = np.zeros((40, 8), bool)
        want[22:30] = True
        np.testing.assert_array_equal(got, want)

    def test_light_on_a_slope(self):
        # a slope of 45 degrees that faces the sun at 45 degrees takes all of it; one that faces away none
        toward = slope_wind.light(np.array([-1.0, 2.0]), np.zeros(2), 90.0, 45.0, 1.0, np.zeros(2, bool))
        np.testing.assert_allclose(toward, [1367.0 / 1353.0, 0.0], atol=1e-12)
        self.assertEqual(slope_wind.light(np.array([-1.0]), np.zeros(1), 90.0, 45.0, 1.0, np.ones(1, bool))[0], 0.0)


class SlopeTests(unittest.TestCase):
    """The slope's height and length on a ramp of 0.25 between columns 10 and 30, 50 m cells (steps of 75 m)."""
    SINE = 0.25 / math.hypot(1.0, 0.25)

    def run_of(self, z, up, shade=None, dx=50.0, dy=50.0):
        zx, zy = slope_wind.gradient(z, dx, dy)
        shade = np.full(z.shape, not up) if shade is None else shade
        return slope_wind.slope_run(z, dx, dy, zx, zy, shade, np.full(z.shape, up))

    def test_upslope_from_the_foot(self):
        height, length, sine = self.run_of(ramp(), True)
        # column 25: 15 cells above the foot, 10 steps of 1.5 reach it exactly: D = 187.5 m over 750 m
        self.assertAlmostEqual(height[4, 25], 187.5, places=9)
        self.assertAlmostEqual(length[4, 25], math.hypot(750.0, 187.5), places=9)
        self.assertAlmostEqual(sine[4, 25], self.SINE, places=9)
        # column 24: 14 cells; the tenth step (15 cells) still ends lower, on the level ground
        self.assertAlmostEqual(height[4, 24], 175.0, places=9)
        self.assertEqual(height[4, 5], 0.0)
        self.assertEqual(length[4, 5], 0.0)

    def test_downslope_from_the_crest(self):
        height, length, _ = self.run_of(ramp(), False)
        self.assertAlmostEqual(height[4, 15], 187.5, places=9)
        self.assertAlmostEqual(length[4, 15], math.hypot(750.0, 187.5), places=9)
        self.assertEqual(height[4, 35], 0.0)

    def test_the_light_stops_the_search(self):
        z = ramp()
        shade = np.zeros(z.shape, bool)
        shade[:, :19] = True                         # upslope: sunlit ground only; column 25's fourth step (col. 19) is the last
        height, length, sine = self.run_of(z, True, shade)
        self.assertAlmostEqual(height[4, 25], 4 * 75.0 * 0.25, places=9)
        self.assertAlmostEqual(length[4, 25], math.hypot(300.0, 75.0), places=9)
        shade = np.ones(z.shape, bool)
        shade[:, 21:] = False                        # downslope: shaded ground only; column 15, steps to 16.5, 18, 19.5
        height, _, sine = self.run_of(z, False, shade)
        self.assertAlmostEqual(height[4, 15], 3 * 75.0 * 0.25, places=9)
        shade[:] = False                             # stopped at once: no length, but the local angle is there
        height, length, sine = self.run_of(z, False, shade)
        self.assertEqual((height[4, 15], length[4, 15]), (0.0, 0.0))
        self.assertAlmostEqual(sine[4, 15], self.SINE, places=9)

    def test_the_domains_edge_stops_the_search(self):
        z = np.tile(12.5 * np.arange(20), (6, 1))
        height, _, _ = self.run_of(z, True)
        # column 10 steps to 8.5, 7, ... 1, -0.5 (the face, where the outer column's height stands)
        self.assertAlmostEqual(height[3, 10], 125.0, places=9)
        self.assertAlmostEqual(self.run_of(z, False)[0][3, 10], 9 * 12.5, places=9)

    def test_the_edge_across_the_slope_stops_the_search_too(self):
        # falls to -x and -y alike; steps of 75 / sqrt(2) m, 1.0607 cells, along each: from row 3 the fourth leaves
        x, y = np.meshgrid(12.5 * np.arange(20), 12.5 * np.arange(20))
        height, _, _ = self.run_of(x + y, True)
        self.assertAlmostEqual(height[3, 10], 12.5 * (3 * 1.5 / math.sqrt(2.0) + 3.0), places=9)

    def test_cells_longer_than_wide(self):
        z = ramp(dx=100.0).T                         # rises to +y, rows of 100 m; columns of 50 m: steps of 75 m
        height, length, _ = self.run_of(z, True, dx=50.0, dy=100.0)
        self.assertAlmostEqual(height[25, 4], 15 * 25.0, places=9)
        self.assertAlmostEqual(length[25, 4], math.hypot(1500.0, 375.0), places=9)


def by_bisection(absorbed, t, cloud, speed, height, z0):
    """The night's flux from its own equations, u* found by bisection on the log law (the flux q = u* theta*)."""
    d3 = (96.0 - 60.0 * cloud - absorbed) / 2870.0

    def star(u):
        v = u / 50.0
        root = math.sqrt((15.0 * v * v + 6600.0 * v ** 3) ** 2 + d3 * v * v + 1.55 * v ** 3)
        return t * (root - 15.0 * v * v - 6600.0 * v ** 3)

    def excess(u):
        length = u * u * t / (0.4 * 9.81 * star(u))
        psi = [-17.0 * (1.0 - math.exp(-0.29 * z / length)) for z in (height + z0, z0)]
        return u / 0.4 * (math.log((height + z0) / z0) - psi[0] + psi[1]) - max(speed, 1.788)
    lo, hi = 0.02, 5.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        lo, hi = (lo, mid) if excess(mid) > 0.0 else (mid, hi)
    return -101325.0 / (287.05 * t) * 1006.0 * lo * star(lo)


class HeatTests(unittest.TestCase):
    ARGS = dict(temperature=293.15, cloud=0.0, albedo=0.25, bowen=1.0, ground=0.15, speed=2.0, height=10.0, z0=np.full(1, 0.05))

    def flux(self, sunlight, **changes):
        return float(slope_wind.heat_flux(np.array([sunlight]), **dict(self.ARGS, **changes))[0])

    def test_by_day(self):
        sun = 990.0 * 0.8 - 30.0                                                             # 762 W/m2
        longwave = 5.31e-13 * 293.15 ** 6 - 5.67e-8 * 293.15 ** 4
        self.assertAlmostEqual(self.flux(0.8), 0.5 * 0.85 * (0.75 * sun + longwave) / 1.12, places=9)
        cloudy = (0.75 * sun * (1.0 - 0.75 * 0.5 ** 3.4) + longwave + 30.0) / 1.12
        self.assertAlmostEqual(self.flux(0.8, cloud=0.5), 0.5 * 0.85 * cloudy, places=9)
        self.assertAlmostEqual(self.flux(0.8, bowen=3.0, ground=0.0, albedo=0.1),
                               0.75 * (0.9 * sun + longwave) / 1.12, places=9)

    def test_by_night(self):
        for changes in ({}, {"cloud": 0.6}, {"temperature": 263.15}, {"speed": 9.0}, {"speed": 0.0},
                        {"z0": np.full(1, 0.8)}, {"height": 40.0}):
            a = dict(self.ARGS, **changes)
            want = by_bisection(0.0, a["temperature"], a["cloud"], a["speed"], a["height"], float(a["z0"][0]))
            self.assertLess(want, -1.0)
            self.assertAlmostEqual(self.flux(0.0, **changes) / want, 1.0, delta=1e-6, msg=str(changes))

    def test_low_sun_still_cools(self):
        # 990 x 0.08 - 30 = 49.2 W/m2: the net radiation is still below zero
        got = self.flux(0.08)
        self.assertAlmostEqual(got / by_bisection(0.75 * 49.2, 293.15, 0.0, 2.0, 10.0, 0.05), 1.0, delta=1e-6)
        self.assertNotAlmostEqual(got, self.flux(0.0), delta=0.1)
        self.assertEqual(self.flux(0.02), self.flux(0.0))                       # below 30 / 990 no sunlight at all

    def test_a_wide_range_converges(self):
        z0 = np.array([1.0e-4, 0.01, 0.43, 1.0, 2.5])
        for t in (230.0, 270.0, 320.0):
            for cloud in (0.0, 0.5, 1.0):
                for speed in (0.0, 5.0, 40.0):
                    for height in (6.0, 10.0, 100.0):
                        q = slope_wind.night_flux(np.zeros(5), t, cloud, speed, height, z0)
                        self.assertTrue(np.all(np.isfinite(q)) and np.all(q < 0.0) and np.all(q > -800.0), (t, cloud, speed, height, q))

    def test_where_two_solutions_nearly_meet(self):
        # thousands of small steps; the answer is the largest solution, which the bisection down from above also finds
        for z0, speed, height in ((2.015, 5.0, 50.0), (1.0, 6.8, 80.0)):
            q = slope_wind.night_flux(np.linspace(0.0, 90.0, 400), 288.0, 0.0, speed, height, np.full(400, z0))
            self.assertTrue(np.all(np.isfinite(q)) and np.all(q < 0.0))
        self.assertAlmostEqual(float(slope_wind.night_flux(np.zeros(1), 288.0, 0.0, 5.0, 50.0, np.full(1, 2.0))[0]), -22.8, delta=0.3)
        self.assertAlmostEqual(float(slope_wind.night_flux(np.zeros(1), 288.0, 0.0, 5.0, 50.0, np.full(1, 2.03))[0]), -41.4, delta=0.3)
        both = slope_wind.night_flux(np.zeros((2, 1)), 288.0, 0.0, 5.0, 50.0, np.array([[2.0], [2.03]]))
        self.assertEqual(both.shape, (2, 1))                               # each column its own answer, in its own place
        self.assertGreater(both[0, 0], both[1, 0])

    def test_speeds(self):
        flux, height, length, sine = (np.array(v) for v in ([200.0, -30.0, -30.0, -30.0, 0.0], [100.0] * 5,
                                                            [500.0, 500.0, 500.0, 0.0, 500.0], [0.3, 0.3, 0.1, 0.3, 0.3]))
        got = slope_wind.slope_speed(flux, height, length, sine, 293.15)
        k = 9.81 / (RHO_CP * 293.15)
        self.assertAlmostEqual(got[0], (200.0 * k * 100.0 / 0.4) ** (1.0 / 3.0), places=12)
        grown = 1.0 - math.exp(-500.0 * 0.0101 / 5.0)
        self.assertAlmostEqual(got[1], (30.0 * k * 500.0 * 0.2 / 0.0101 * grown) ** (1.0 / 3.0), places=12)
        self.assertAlmostEqual(got[2], (30.0 * k * 500.0 * 0.1 / 0.0101 * grown) ** (1.0 / 3.0), places=12)
        self.assertEqual((got[3], got[4]), (0.0, 0.0))

    def test_the_air(self):
        self.assertAlmostEqual(slope_wind.heat_capacity(300.0), 1.1766 * 1006.0, delta=0.5)


class LayerTests(unittest.TestCase):
    def layer(self, z, azimuth, elevation, **changes):
        a = dict(intensity=1.0, temperature=293.15, cloud=0.0, albedo=0.25, bowen=1.0, ground=0.15, speed=2.0, height=10.0,
                 z0=np.full(z.shape, 0.05))
        return slope_wind.compute(z, 50.0, 50.0, azimuth, elevation, **dict(a, **changes))

    def test_up_the_slope_by_day(self):
        out = self.layer(ramp(), 270.0, 40.0)                          # the ramp falls to the west, the sun in the west
        s = (out.flux[4, 25] * 9.81 / (RHO_CP * 293.15) * 187.5 / 0.4) ** (1.0 / 3.0)
        self.assertGreater(out.flux[4, 25], 100.0)
        self.assertAlmostEqual(out.u[4, 25], s / math.hypot(1.0, 0.25), places=9)              # +x is up
        self.assertAlmostEqual(out.v[4, 25], 0.0, places=9)
        self.assertAlmostEqual(out.depth[4, 25], 0.05 * 187.5, places=9)
        self.assertEqual((out.u[4, 5], out.depth[4, 5]), (0.0, 0.0))

    def test_down_the_slope_by_night(self):
        out = self.layer(ramp(ny=9).T, 0.0, -30.0)                      # rises to +y
        self.assertTrue(out.shade.all())
        self.assertLess(out.flux.max(), 0.0)
        self.assertLess(out.v[15, 4], -0.5)
        self.assertAlmostEqual(out.u[15, 4], 0.0, places=9)
        self.assertAlmostEqual(out.depth[15, 4], 0.05 * 187.5, places=9)
        x = math.hypot(750.0, 187.5)
        s = (-out.flux[15, 4] * 9.81 / (RHO_CP * 293.15) * 187.5 / 0.0101 * (1.0 - math.exp(-x * 0.0101 / (0.05 * 187.5)))) ** (1 / 3)
        self.assertAlmostEqual(-out.v[15, 4], s / math.hypot(1.0, 0.25), places=9)

    def test_the_file(self):
        depth = np.arange(6.0).reshape(2, 3)
        layer = slope_wind.SlopeWind(depth, depth + 10.0, depth - 20.0, None, None, [])
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "s.bin")
            layer.write(path)
            with open(path, "rb") as handle:
                data = handle.read()
        self.assertEqual(list(np.frombuffer(data[:8], "<i4")), [3, 2])
        self.assertEqual(list(np.frombuffer(data[8:], "<f8")), [0, 1, 2, 3, 4, 5, 10, 11, 12, 13, 14, 15, -20, -19, -18, -17, -16, -15])


class CaseTests(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.dir = self._tmp.name
        write_terrain(self.dir)

    def tearDown(self):
        self._tmp.cleanup()

    def problems(self, **changes):
        with self.assertRaises(CaseError) as caught:
            case, given = validate(slope_case(**changes))
            resolve(case, given, self.dir)
        return "\n".join(caught.exception.problems)

    def build(self, **changes):
        case, given = validate(slope_case(**changes))
        return build(case, given, self.dir, overwrite=True)

    def test_the_keys(self):
        for changes, text in (
                ({"slope_wind__time": "9 am"}, "slope_wind.time = '9 am': must be a local date and time"),
                ({"slope_wind__time": "1900-01-01 00:00"}, "1950 to 2050"),
                ({"slope_wind__utc_offset": None}, "slope_wind.utc_offset: required"),
                ({"slope_wind__air_temperature": None}, "slope_wind.air_temperature: required"),
                ({"slope_wind__time": None}, "slope_wind.utc_offset has no effect without slope_wind.time"),
                ({"slope_wind__utc_offset": 15}, "slope_wind.utc_offset"),
                ({"slope_wind__cloud_cover": 1.1}, "slope_wind.cloud_cover"),
                ({"slope_wind__albedo": -0.1}, "slope_wind.albedo"),
                ({"slope_wind__bowen_ratio": 0.0}, "slope_wind.bowen_ratio"),
                ({"slope_wind__ground_heat_fraction": 1.0}, "slope_wind.ground_heat_fraction"),
                ({"terrain__file": None}, "needs terrain.file"),
                ({"domain__center_lat_lon": None}, "needs domain.center_lat_lon"),
                ({"atmosphere__theta": "capped"}, "not with atmosphere.theta = capped"),
                ({"terrain__smooth_retries": 1}, "not with terrain.smooth_retries"),
                ({"nests": [{"name": "a", "center_lat_lon": [LAT, LON], "half_width": [400.0]}]}, "not with nests"),
                ({"steer_inputs": {"io.restart": "chk"}}, "steer_inputs.io.restart: not with slope_wind.time")):
            self.assertIn(text, self.problems(**changes))
        with open(os.path.join(self.dir, "patches.txt"), "w", encoding="utf-8") as out:
            out.write("0 0 100 100 10 2 0.2\n")
        self.assertIn("not with surface.canopy", self.problems(surface__canopy={"patches_file": "patches.txt"}))
        self.assertIn("not with surface.buildings", self.problems(surface__buildings={"file": "patches.txt"}))
        table = {"profile": "table", "table": "patches.txt", "speed": None, "height": None}
        self.assertIn("not with wind.profile = table", self.problems(wind=dict(direction=270.0, **{k: v for k, v in table.items() if v})))

        case, given = validate(slope_case())
        for name, value in (("wind_grid", True), ("geostrophic_wind", [5.0, 0.0])):
            plan, problems = resolve(case, given, self.dir), []
            setattr(plan, name, value)
            slope_wind.check(case, given, problems, plan)
            self.assertEqual(len(problems), 1)
            self.assertIn("not with %s" % {"wind_grid": "wind.speed_grid"}.get(name, "atmosphere." + name), problems[0])

    def test_none_on_the_banks_of_the_border(self):
        plain = self.build(solver__mode="mass_consistent")
        self.assertTrue(all(self.layer(plain)[0][5, i] > 0.0 for i in (2, 5)))
        result = self.build(solver__mode="mass_consistent", terrain__border={"flat_width": 150.0, "slope_width": 200.0})
        depth, u, v = self.layer(result)
        ny, nx = depth.shape
        x, y = (np.arange(nx) + 0.5) * 3000.0 / nx, (np.arange(ny) + 0.5) * 2000.0 / ny
        band = np.minimum(x, 3000.0 - x)[None, :] < 350.0
        band = band | (np.minimum(y, 2000.0 - y)[:, None] < 350.0)
        for field in (depth, u, v):
            self.assertEqual(np.abs(field[band]).max(), 0.0)
        self.assertGreater((depth[~band] > 0.0).mean(), 0.8)
        self.assertTrue(any("none within 350 m" in n for n in result.notes))

    def test_steer_inputs_reach_the_second_deck(self):
        result = self.build(steer_inputs={"init.alpha_v": 0.2, "vapour.type": "passive", "vapour.ground_flux": 1.0e-5})
        solve, slope = result.decks[0][1], result.decks[1][1]
        self.assertEqual((solve.get("init.alpha_v"), slope.get("init.alpha_v")), ("0.2", "0.2"))
        self.assertIn("vapour.type", solve)
        self.assertNotIn("vapour.type", slope)

    def test_the_time_as_yaml_reads_it(self):
        for text in ("2026-07-15 09:00", "2026-07-15T09:00", "2026-07-15 09:00:00"):
            value = yaml.safe_load("t: " + text)["t"]
            self.assertEqual(slope_wind.local_time(value), datetime.datetime(2026, 7, 15, 9), text)
        self.assertIsNone(slope_wind.local_time(5))

    def layer(self, result):
        with open(os.path.join(result.case_dir, slope_wind.DATA), "rb") as handle:
            nx, ny = np.frombuffer(handle.read(8), "<i4")
            return np.frombuffer(handle.read(), "<f8").reshape(3, ny, nx)

    def test_morning_and_afternoon_over_a_hill(self):
        """The sun side of the hill blows harder, up the hill on every side, whatever the direction of the wind."""
        east, west = {}, {}
        for hour in (9, 17):
            depth, u, v = self.layer(self.build(slope_wind__time="2026-07-15 %02d:00" % hour, solver__mode="mass_consistent"))
            row = depth.shape[0] // 2
            nx = depth.shape[1]
            west[hour], east[hour] = u[row, nx // 2 - 4], u[row, nx // 2 + 3]
            self.assertGreater(west[hour], 0.0)
            self.assertLess(east[hour], 0.0)
        self.assertGreater(-east[9], 1.1 * west[9])
        self.assertGreater(west[17], 1.1 * -east[17])

    def test_the_offset_from_utc(self):
        a = self.layer(self.build(solver__mode="mass_consistent"))
        b = self.layer(self.build(solver__mode="mass_consistent", slope_wind__time="2026-07-15 16:00", slope_wind__utc_offset=1))
        np.testing.assert_array_equal(a, b)

    def test_grid_north(self):
        """At 3 degrees from the zone's meridian the grid is turned by 3 sin(40) = 1.9 degrees, and the sun with it."""
        lon = -102.05
        seen = {}
        original = slope_wind.compute

        def spy(z, dx, dy, azimuth, *args):
            seen["azimuth"] = azimuth
            return original(z, dx, dy, azimuth, *args)
        e, n, _, _ = geo.latlon_to_utm(LAT, lon)
        write_hill(os.path.join(self.dir, "hill.asc"), n=90, cell=50.0, x0=e - 2250.0, y0=n - 2250.0)
        slope_wind.compute = spy
        try:
            self.build(domain__center_lat_lon=[LAT, lon], solver__mode="mass_consistent")
        finally:
            slope_wind.compute = original
        true = slope_wind.sun_position(datetime.datetime(2026, 7, 15, 15), LAT, lon)[0]
        self.assertAlmostEqual(true - seen["azimuth"], math.degrees(math.atan(math.tan(math.radians(2.95)) * math.sin(math.radians(LAT)))),
                               delta=0.01)

    def test_a_fast_run(self):
        result = self.build(solver__mode="mass_consistent")
        self.assertEqual([d[0] for d in result.decks], ["inputs"])
        deck = result.decks[0][1]
        self.assertEqual(deck.get("init.slope_wind_file"), "slope_wind.bin")
        self.assertEqual(deck.get("steady.stage"), "none")
        self.assertTrue(any("up the slope" in n for n in result.notes))
        self.assertEqual(result.findings if hasattr(result, "findings") else [], [])

    def test_a_solved_run(self):
        result = self.build(wind__direction=None, wind__directions=[240.0, 270.0], slope_wind__time="2026-07-15 23:00")
        self.assertEqual([d[0] for d in result.decks],
                         ["dir_240/inputs", "dir_240/inputs_slope_wind", "dir_270/inputs", "dir_270/inputs_slope_wind"])
        solve, slope = result.decks[0][1], result.decks[1][1]
        self.assertNotIn("init.slope_wind_file", solve)
        self.assertNotEqual(solve.get("io.write_checkpoint"), "0")
        self.assertEqual(slope.get("init.slope_wind_file"), "../slope_wind.bin")
        self.assertEqual((slope.get("steady.stage"), slope.get("init.alpha_v")), ("none", "0.5"))
        self.assertNotIn("init.first_guess", slope)
        self.assertEqual(slope.get("io.write_checkpoint"), "0")
        self.assertEqual((slope.get("io.plot_file"), slope.get("io.chk_file")), ("slope_wind_plt", "slope_wind_chk"))
        for key in ("mesh.n_cell", "terrain.file", "bc.xlo", "bc.surface_z0"):
            self.assertEqual(slope.get(key), solve.get(key))
        subprocess.run(["bash", "-n", os.path.join(result.case_dir, "run.sh")], check=True)
        kept = self.build(output__checkpoint=True)
        self.assertNotIn("io.write_checkpoint", kept.decks[1][1])

    def test_nothing_without_the_time(self):
        case = slope_case()
        del case["slope_wind"]
        case, given = validate(case)
        result = build(case, given, self.dir, overwrite=True)
        self.assertEqual([d[0] for d in result.decks], ["inputs"])
        self.assertFalse(os.path.exists(os.path.join(result.case_dir, slope_wind.DATA)))
        with open(os.path.join(result.case_dir, "run.sh"), encoding="utf-8") as handle:
            self.assertNotIn("slope", handle.read())

    # a stand-in for STEER: writes the log and the output names of a solve or of the slope wind's run
    STEER = """#!/bin/bash
echo "$@" >> args.txt
case $1 in
  inputs) rm -rf chk00012; mkdir -p chk00012 plt00012; touch plt00012/Header
     echo "steer: steady after 12 iterations (12 over the run)"; echo "steer: wrote plt00012"; echo "steer: wrote chk00012";;
  *) [ -z "$FAIL" ] || exit 3
     mkdir -p slope_wind_plt00012; touch slope_wind_plt00012/Header; echo "steer: wrote slope_wind_plt00012";;
esac
"""

    def shell(self, result, *args, **env):
        fake = os.path.join(self.dir, "steer.sh")
        with open(fake, "w", encoding="utf-8") as out:
            out.write(self.STEER)
        os.chmod(fake, 0o755)
        ran = subprocess.run(["bash", os.path.join(result.case_dir, "run.sh")] + list(args), stdout=subprocess.PIPE,
                             stderr=subprocess.STDOUT, universal_newlines=True, env=dict(os.environ, STEER=fake, MPI="", **env))
        path = os.path.join(result.case_dir, "args.txt")
        lines = []
        if os.path.isfile(path):
            with open(path, encoding="utf-8") as handle:
                lines = handle.read().splitlines()
            os.remove(path)
        return ran, lines

    @unittest.skipIf(os.name == "nt", "run.sh is a bash script")
    def test_run_sh(self):
        result = self.build()
        ran, lines = self.shell(result, "simplec.max_iterations=5", "amrex.the_arena_init_size=0", FAIL="1")
        self.assertNotEqual(ran.returncode, 0)
        self.assertFalse(resume.finished(result.case_dir, result.runs[0], []))
        extra = ["terrain.idw_neighbors=1", "solver.poisson_reltol=1e-6", "bc.rayleigh_height=9", "bc.theta_ref_height=a b"]
        self.assertEqual(self.shell(result, *extra)[1][1],
                         "inputs_slope_wind io.restart=chk00012 terrain.idw_neighbors=1 solver.poisson_reltol=1e-6 bc.theta_ref_height=a b")
        ran, lines = self.shell(result, "simplec.max_iterations=5", "amrex.the_arena_init_size=0")
        self.assertEqual(ran.returncode, 0, ran.stdout)
        self.assertEqual(lines, ["inputs simplec.max_iterations=5 amrex.the_arena_init_size=0",
                                 "inputs_slope_wind io.restart=chk00012 amrex.the_arena_init_size=0"])
        ran, lines = self.shell(result, "simplec.max_iterations=5", "amrex.the_arena_init_size=0")
        self.assertEqual(lines, [])
        self.assertIn("skipped", ran.stdout)
        ran, lines = self.shell(result)                                     # other arguments: again
        self.assertEqual(lines, ["inputs", "inputs_slope_wind io.restart=chk00012"])
        self.assertTrue(resume.finished(result.case_dir, result.runs[0], []))
        main, level = (os.path.join(result.case_dir, "slope_wind_plt" + n) for n in ("00012", "_level1_00012"))
        with open(os.path.join(result.case_dir, slope_wind.LOG), "a", encoding="utf-8") as out:
            out.write("steer: wrote slope_wind_plt_level1_00012\n")
        os.makedirs(level)
        open(os.path.join(level, "Header"), "w").close()
        os.rename(main, main + ".away")                                    # a coarse level's plotfile is not the answer
        self.assertFalse(resume.finished(result.case_dir, result.runs[0], []))
        self.assertEqual(len(self.shell(result)[1]), 2)
        self.assertTrue(resume.finished(result.case_dir, result.runs[0], []))
        deck = os.path.join(result.case_dir, slope_wind.DECK)                 # another deck for the slope wind: again
        with open(deck, encoding="utf-8") as handle:
            text = handle.read()
        with open(deck, "a", encoding="utf-8") as out:
            out.write("# changed\n")
        self.assertFalse(resume.finished(result.case_dir, result.runs[0], []))
        with open(deck, "w", encoding="utf-8") as out:
            out.write(text)
        os.remove(os.path.join(result.case_dir, slope_wind.LOG))
        self.assertFalse(resume.finished(result.case_dir, result.runs[0], []))
        self.assertEqual(len(self.shell(result)[1]), 2)

    def test_the_windows_steps(self):
        result = self.build()
        steps = runplan.steps(result.case_dir, result.runs)
        self.assertEqual(next(steps).args, ["inputs"])
        with self.assertRaisesRegex(runplan.RunError, "wrote no checkpoint"):
            next(steps)
        steps = runplan.steps(result.case_dir, result.runs)
        next(steps)
        os.makedirs(os.path.join(result.case_dir, "chk00012"))
        step = next(steps)
        self.assertEqual(step.args, ["inputs_slope_wind", "io.restart=chk00012"])
        self.assertEqual(os.path.basename(step.log), slope_wind.LOG)
        self.assertEqual(list(steps), [])

    def test_the_command_line_tool(self):
        path = os.path.join(self.dir, "case.yaml")
        with open(path, "w", encoding="utf-8") as out:
            yaml.safe_dump(slope_case(), out)
        text = io.StringIO()
        with contextlib.redirect_stdout(text):
            self.assertEqual(make_steer_case.main([path, "--strict"]), 0)
        self.assertIn("inputs_slope_wind", text.getvalue())
        self.assertIn("no errors or warnings", text.getvalue())

    def test_the_resolved_case_is_the_same_case(self):
        result = self.build()
        with open(os.path.join(result.case_dir, "case_resolved.yaml"), encoding="utf-8") as handle:
            again = yaml.safe_load(handle)
        self.assertEqual(slope_wind.local_time(again["slope_wind"]["time"]), datetime.datetime(2026, 7, 15, 9))


DECK = """mesh.n_cell = 16 16 16
mesh.prob_hi = 1600. 1600. 800.
bc.xlo = inflow
bc.xhi = outflow
bc.ylo = slip_wall
bc.yhi = slip_wall
bc.zlo = surface_layer
bc.zhi = slip_wall
bc.surface_z0 = 0.05
bc.inflow_profile = log_law
bc.inflow_ustar = 0.3
bc.inflow_z0 = 0.05
steady.stage = none
"""


class DeckCheckerTests(unittest.TestCase):
    def errors(self, more, deck=DECK):
        report = check_text(deck + more)
        return [f.message for f in report.findings if f.severity == Severity.ERROR and "slope_wind" in f.message]

    def test_what_steer_accepts(self):
        for more in ("init.first_guess = profile\n", "io.restart = chk00012\nio.chk_file = new\ninit.alpha_h = 1.\ninit.alpha_v = 0.5\n"):
            report = check_text(DECK + "init.slope_wind_file = s.bin\n" + more)
            bad = [f.message for f in report.findings if f.severity == Severity.ERROR and "no such file" not in f.message
                   and "does not exist" not in f.message and "not found" not in f.message]
            self.assertEqual(bad, [], more)

    def test_what_steer_refuses(self):
        for more, text, deck in (
                ("", "has no effect without a wind", DECK),
                ("init.first_guess = profile\n", "needs steady.stage = none", DECK.replace("= none", "= simplec")),
                ("init.first_guess = profile\ninit.projection = 0\n", "needs init.projection = 1", DECK),
                ("init.first_guess = nest\n", "nest", DECK),
                ("io.restart = c\n", "bc.inflow_profile = column", DECK.replace("log_law", "column")),
                ("init.first_guess = profile\nterrain.representation = hybrid\n", "terrain.representation = hybrid", DECK),
                ("init.first_guess = profile\nbuildings.type = immersed_forcing\n", "buildings.type", DECK),
                ("init.first_guess = profile\ncanopy.type = patches\n", "canopy.type", DECK),
                ("init.first_guess = profile\npv.type = panels\n", "pv.type", DECK)):
            found = self.errors("init.slope_wind_file = s.bin\n" + more, deck)
            self.assertTrue(any(text in m for m in found), (more, found))


if __name__ == "__main__":
    unittest.main()
