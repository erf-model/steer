"""Tests of tools/steer_library/wrf.py, hours.py and hourly.py and of tools/make_forecast_runs.py (CTest
steer_hourly_selftest). No network and no solver run; the WRF files are written here and need netCDF4 (skipped without).

    - WRF's wind turned to true north, from the file's angle and from its map projection, against the grid's own points;
      times, restarts and the refused files (WrfTests, RequestTests)
    - a model's wind at any point of a curved grid, and its mean over squares, against closed forms
      (WindOnTests)
    - the case folders, their rasters, and what is refused before one is written (WriteTests)
    - the table, the grids and the .atm of finished runs, and the runs that are refused (CollectTests)

    cd tools && python3 -m unittest -v test_steer_hourly
"""
import contextlib
import csv
import datetime
import io
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

import numpy as np
import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import make_forecast_runs  # noqa: E402
import make_steer_library  # noqa: E402
import test_steer_library as runs  # noqa: E402
from steer_case import geo, resume  # noqa: E402
from steer_library import LibraryError, forecast, grids, hourly, hours, nwp, stations, wrf  # noqa: E402
from steer_library.atm import read_atm  # noqa: E402

try:
    import netCDF4
    NETCDF = True
except ImportError:
    NETCDF = False

START = datetime.datetime(2025, 12, 31, 18)
CENTER = (39.9, -103.2)                              # 1.8 degrees east of zone 13's meridian
R = 6370000.0


def cone(lat0, lon0, n, lonv, spacing=1000.0, size=(31, 35)):
    """Latitudes and longitudes of a conformal conic grid of cone constant n (1 or -1: polar stereographic; 0: Mercator)
    with its middle at (lat0, lon0)."""
    kj, ki = (spacing * (np.arange(m) - m // 2) for m in size)
    x, y = np.meshgrid(ki, kj)
    c = math.cos(math.radians(lat0))
    if n == 0.0:
        up = math.asinh(math.tan(math.radians(lat0))) + y / (R * c)
        return np.degrees(np.arctan(np.sinh(up))), lon0 + np.degrees(x / (R * c))
    t0 = math.tan(math.pi / 4 - math.radians(lat0) / 2)
    rho0, a0 = R * c / n, n * math.radians((lon0 - lonv + 180.0) % 360.0 - 180.0)
    px, py = rho0 * math.sin(a0) + x, -rho0 * math.cos(a0) + y
    t = t0 * (np.hypot(px, py) / abs(rho0)) ** (1.0 / n)
    return 90.0 - 2.0 * np.degrees(np.arctan(t)), lonv + np.degrees(np.arctan2(px / n, -py / n)) / n


def bearing(lat, lon, j, i):
    """The angle (rad, clockwise from true north) of the grid's y direction at a point, from its neighbours."""
    east = (lon[j + 1, i] - lon[j - 1, i]) * math.cos(math.radians(lat[j, i]))
    return math.atan2(east, lat[j + 1, i] - lat[j - 1, i])


ATTRIBUTES = dict(GRID_ID=2, DX=1000.0, DY=1000.0, MAP_PROJ=1, TRUELAT1=30.0, TRUELAT2=60.0, STAND_LON=-98.0,
                  SIMULATION_START_DATE="2025-12-31_18:00:00", START_DATE="2026-01-01_00:00:00")


def write_wrf(path, times, lat, lon, u, v, alpha=None, leave=(), kind="NETCDF4", **attributes):
    """A wrfout file; lat, lon, u, v [y, x] or [time, y, x]."""
    with netCDF4.Dataset(path, "w", format=kind) as ds:
        shape = np.shape(lat)[-2:]
        for name, size in (("Time", None), ("DateStrLen", 19), ("south_north", shape[0]), ("west_east", shape[1])):
            ds.createDimension(name, size)
        ds.setncatts({k: a for k, a in dict(ATTRIBUTES, **attributes).items() if a is not None})
        if "Times" not in leave:
            ds.createVariable("Times", "S1", ("Time", "DateStrLen"))[:] = \
                np.array([list(t) for t in times], dtype="S1")
        fields = dict(XLAT=lat, XLONG=lon, U10=u, V10=v)
        if alpha is not None:
            fields.update(COSALPHA=np.cos(alpha), SINALPHA=np.sin(alpha))
        for name, a in fields.items():
            if name not in leave:
                ds.createVariable(name, "f8", ("Time", "south_north", "west_east"), fill_value=-9.0e9)[:] = \
                    np.broadcast_to(a, (len(times),) + shape)
    return path


class Dir(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = tmp.name

    def path(self, *names):
        return os.path.join(self.dir, *names)

    def refused(self, text, call, *args, **options):
        with self.assertRaises(LibraryError) as got:
            call(*args, **options)
        self.assertIn(text, str(got.exception))


@unittest.skipUnless(NETCDF, "netCDF4 is not installed")
class WrfTests(Dir):
    def file(self, name="wrfout_d02", times=("2025-12-31_21:00:00",), wind=(6.0, 0.0), **options):
        lat, lon = cone(*CENTER, 0.7, -98.0)
        ones = np.ones_like(lat)
        options.setdefault("alpha", 0.0 * lat)
        return write_wrf(self.path(name), times, options.pop("lat", lat), options.pop("lon", lon), wind[0] * ones,
                         wind[1] * ones, **options)

    def test_the_wind_is_turned_to_true_north(self):
        """A wind along the grid's y blows along the line of its points, whichever way the angle is found."""
        t = math.tan
        def secant(a, b):
            a, b = math.radians(a), math.radians(b)
            return math.log(math.cos(a) / math.cos(b)) / math.log(t(math.pi / 4 + b / 2) / t(math.pi / 4 + a / 2))
        for kind, t1, t2, n, lat0, lon0, lonv in (
                (1, 30.0, 60.0, secant(30.0, 60.0), 40.0, -105.0, -98.0),
                (1, 60.0, 30.0, secant(30.0, 60.0), 40.0, -90.0, -98.0),
                (1, 39.95, 39.95, math.sin(math.radians(39.95)), 40.0, -105.0, -98.0),
                (1, -30.0, -60.0, -secant(30.0, 60.0), -40.0, 178.0, -175.0),
                (2, 60.0, 0.0, 1.0, 64.0, -150.0, -140.0), (2, -71.0, 0.0, -1.0, -75.0, 10.0, 0.0),
                (3, 20.0, 0.0, 0.0, 21.0, -157.0, -150.0)):
            lat, lon = cone(lat0, lon0, n, lonv)
            lon = (lon + 180.0) % 360.0 - 180.0
            want = bearing(lat, (lon - lon0 + 180.0) % 360.0 - 180.0, 10, 9)
            keys = dict(MAP_PROJ=kind, TRUELAT1=t1, TRUELAT2=t2, STAND_LON=lonv)
            angle = -n * np.radians((lon - lonv + 180.0) % 360.0 - 180.0)      # WRF's alpha: its y axis is at -alpha
            self.assertAlmostEqual(math.degrees(-angle[10, 9]), math.degrees(want), delta=0.02)
            for alpha in (angle, None):
                for gu, gv, turn in ((0.0, 5.0, 0.0), (5.0, 0.0, math.pi / 2)):
                    path = write_wrf(self.path("w"), ["2025-12-31_19:00:00"], lat, lon, 0 * lat + gu, 0 * lat + gv, alpha,
                                     **keys)
                    hour, = wrf.load(wrf.open_run([path]), [1], (lat0, lon0), 10000.0)
                    j, i = np.argwhere((hour.lat == lat[10, 9]) & (hour.lon == lon[10, 9]))[0]
                    with self.subTest(kind=kind, t1=t1, given=alpha is not None, turn=turn):
                        self.assertAlmostEqual(math.degrees(math.atan2(hour.u[j, i], hour.v[j, i])),
                                               math.degrees(want + turn), delta=0.02)
                        self.assertAlmostEqual(math.hypot(hour.u[j, i], hour.v[j, i]), 5.0, places=9)

    def test_times(self):
        """Hours from the start of the simulation, not of the restart; seconds of an adaptive step are rounded."""
        paths = [self.file("b", ("2026-01-01_00:00:00", "2026-01-01_00:15:12")),
                 self.file("a", ("2025-12-31_20:59:41", "2025-12-31_21:30:00"), kind="NETCDF3_64BIT_OFFSET")]
        run = wrf.open_run(paths)
        self.assertEqual((run.start, run.title), (START, "WRF (domain 2, 1 km)"))
        self.assertEqual(wrf.select(run, None), [3, 3.5, 6, 6.25])
        self.assertEqual([wrf.select(run, h) for h in ([3], [3, 6, 3])], [[3], [3, 6]])
        got = wrf.load(run, [6.25, 3], CENTER, 5000.0)
        self.assertEqual([(h.lead, h.valid) for h in got], [(6.25, datetime.datetime(2026, 1, 1, 0, 15)),
                                                            (3, datetime.datetime(2025, 12, 31, 21))])
        self.assertEqual([hourly.label(x) for x in (3, 3.5, 6.25, 130, 0)],
                         ["hour_003", "hour_003h30", "hour_006h15", "hour_130", "hour_000"])
        old = wrf.open_run([self.file("old", SIMULATION_START_DATE=None, START_DATE="2025-12-31_12:00:00")])
        self.assertEqual(wrf.select(old, None), [9])
        self.refused("have no output 4, 5 h after the run's start, 2025-12-31T18:00 UTC (they hold 3, 3.5, 6, 6.25)",
                     wrf.select, run, [3, 6])
        for bad in ([6, 3], [3, 6, 0], [3, 6, 2], [3, 6, 1, 1]):
            self.refused("--hours:", wrf.select, run, bad)

    def test_a_nest_that_moves(self):
        """The points are those of the time that is read, also the second one of a file."""
        near, far = cone(*CENTER, 0.7, -98.0), cone(CENTER[0] + 0.05, CENTER[1], 0.7, -98.0)
        lat, lon = (np.array([a, b]) for a, b in zip(far, near))
        path = write_wrf(self.path("m"), ("2025-12-31_19:00:00", "2025-12-31_20:00:00"), lat, lon,
                         np.array([0 * near[0] + 1.0, 0 * near[0] + 2.0]), 0 * near[0], np.array([0 * near[0]] * 2))
        first, second = wrf.load(wrf.open_run([path]), [1, 2], CENTER, 3000.0)
        self.assertEqual((first.u[0, 0], second.u[0, 0]), (1.0, 2.0))
        for hour, lat in ((first, far[0]), (second, near[0])):
            self.assertTrue(np.isin(hour.lat, lat).all())
            self.assertLess(abs(hour.lat - CENTER[0]).min(), 0.006)

    def test_the_same_time_in_two_files(self):
        a, b = self.file("a"), self.file("b")
        self.assertEqual(len(wrf.load(wrf.open_run([a, b]), [3], CENTER, 5000.0)), 1)
        other = self.file("c", wind=(6.0, 0.1))
        self.refused("hold different winds for the same time, 3 h after", wrf.load, wrf.open_run([a, other]), [3], CENTER,
                     5000.0)

    def test_output_every_few_seconds(self):
        """Of the times of one minute the nearest is kept."""
        lat, lon = cone(*CENTER, 0.7, -98.0)
        times = ["2025-12-31_20:%s" % t for t in ("59:35", "59:58", "59:59")] + ["2025-12-31_21:%s" % t
                                                                               for t in ("00:03", "00:29", "00:31")]
        path = write_wrf(self.path("w"), times, lat, lon, np.arange(6.0)[:, None, None] + 0 * lat, 0 * lat, 0 * lat)
        run = wrf.open_run([path])
        self.assertEqual(wrf.select(run, None), [3, 3 + 1 / 60])
        self.assertEqual([h.u[0, 0] for h in wrf.load(run, [3, 3 + 1 / 60], CENTER, 5000.0)], [2.0, 5.0])

    def test_missing_values(self):
        lat, lon = cone(*CENTER, 0.7, -98.0)
        u = np.ma.masked_array(0 * lat + 4.0, mask=np.arange(lat.size).reshape(lat.shape) % 2 == 0)
        path = write_wrf(self.path("w"), ["2025-12-31_21:00:00"], lat, lon, u.filled(-9.0e9), 0 * lat, 0 * lat)
        hour, = wrf.load(wrf.open_run([path]), [3], CENTER, 5000.0)
        self.assertEqual(set(hour.u[np.isfinite(hour.u)]), {4.0})
        self.assertAlmostEqual(np.isnan(hour.u).mean(), 0.5, delta=0.02)

    def test_refused_files(self):
        good = self.file("good")
        for text, options in (("no U10, V10;", dict(leave=("U10", "V10"))), ("no Times;", dict(leave=("Times",))),
                              ("no DX;", dict(DX=None)),
                              ("no START_DATE;", dict(SIMULATION_START_DATE=None, START_DATE=None)),
                              ("is not a WRF time", dict(times=("2025-12-31 21:00:00",)))):
            self.refused(text, wrf.open_run, [self.file("bad", **options)])
        for text, options in (("GRID_ID", dict(GRID_ID=3)), ("DX", dict(DX=3000.0)),
                              ("start", dict(SIMULATION_START_DATE="2025-12-31_12:00:00")),
                              ("STAND_LON", dict(STAND_LON=-97.0))):
            self.refused("differ in %s; give the files of one domain" % text, wrf.open_run,
                         [good, self.file("bad", **options)])
        self.refused("hold no times", wrf.open_run, [self.file("none", times=())])
        text = self.path("text")
        with open(text, "w") as fh:
            fh.write("not netCDF")
        self.refused("not a readable netCDF file", wrf.open_run, [text])
        self.refused("not a readable netCDF file", wrf.open_run, [self.path("absent")])
        lat, lon = cone(*CENTER, 0.7, -98.0)
        cut = write_wrf(self.path("cut"), ["2025-12-31_21:00:00"], lat, lon, 0 * lat + 5.0, 0 * lat, 0 * lat)
        with netCDF4.Dataset(cut, "a") as ds:
            ds["COSALPHA"][:] = 0.0
        self.refused("the file may be incomplete", wrf.load, wrf.open_run([cut]), [3], CENTER, 5000.0)
        for text, options in (("a wind of 151 m/s", dict(wind=(0.0, 151.0))),
                              ("an idealized run", dict(MAP_PROJ=0)),
                              ("an idealized run", dict(lat=0.0 * np.zeros((31, 35)))),
                              ("MAP_PROJ = 6", dict(MAP_PROJ=6, alpha=None)),
                              ("MAP_PROJ = 1", dict(TRUELAT1=30.0, TRUELAT2=-30.0, alpha=None))):
            self.refused(text, wrf.load, wrf.open_run([self.file("bad", **options)]), [3], CENTER, 5000.0)
        self.refused("outside the model's grid or at its edge", wrf.load, wrf.open_run([good]), [3], CENTER, 50000.0)

    def test_without_netcdf4(self):
        with mock.patch.dict(sys.modules, netCDF4=None):
            self.refused("pip install netCDF4", wrf.open_run, ["any"])


class RequestTests(Dir):
    def request(self, *args):
        import argparse
        p = argparse.ArgumentParser()
        hours.add_request(p)
        return hours.check_request(p.parse_args([str(a) for a in args]))

    @unittest.skipUnless(NETCDF, "netCDF4 is not installed")
    def test_wrf(self):
        lat, lon = cone(*CENTER, 0.7, -98.0)
        path = write_wrf(self.path("w"), ["2025-12-31_19:00:00", "2025-12-31_20:00:00"], lat, lon, 0 * lat + 3.0, 0 * lat,
                         0 * lat, SIMULATION_START_DATE="2025-12-31_18:30:00")
        got = self.request("--model", "wrf", "--wrf-files", path)
        self.assertEqual((got.tag(), got.leads, got.cycle.minute), ("wrf_20251231T1830Z", [0.5, 1.5], 30))
        self.assertEqual([h.u[0, 0] for h in got.load(CENTER, 5000.0)], [3.0, 3.0])
        for option, extra in (("--cycle", ("--cycle", "2025-12-31T18")), ("--grib-dir", ("--grib-dir", self.dir)),
                              ("--hours", ("--hours", 7))):
            self.refused(option, self.request, "--model", "wrf", "--wrf-files", path, *extra)

    def test_the_other_models(self):
        self.refused("--wrf-files: needed with --model wrf", self.request, "--model", "wrf")
        good = ("--model", "hrrr", "--cycle", "2025-12-31T18", "--hours", 2, 4)
        self.refused("--wrf-files: only used with --model wrf", self.request, *good, "--wrf-files", "a")
        self.refused("--cycle: needed with --model hrrr", self.request, "--model", "hrrr", "--hours", 2)
        self.refused("--hours: needed with --model hrrr", self.request, *good[:4])
        got = self.request(*good)
        self.assertEqual((got.tag(), got.leads), ("hrrr_20251231T18Z", [2, 3, 4]))
        with mock.patch.object(nwp, "load", return_value="hours") as load:
            self.assertEqual(got.load(CENTER, 5.0), "hours")
        load.assert_called_once_with("hrrr", START, [2, 3, 4], CENTER, 5.0, None)


def place(half=(2000.0, 1500.0)):
    """The domain of the case files below."""
    east, north, zone, south = geo.latlon_to_utm(*CENTER)
    return forecast.Place(np.array([-half[0], half[0]]), np.array([-half[1], half[1]]),
                          grids.Georeference((east, north), zone, south))


def linear(x, y):
    """A wind along the case's axes, linear in x and y, without horizontal divergence."""
    return 6.0 + 1.0e-3 * x + 5.0e-4 * y, 2.0 + 4.0e-4 * x - 1.0e-3 * y


def model_hour(where, wind=linear, spacing=3000.0, lead=6, size=(31, 35)):
    """An hour whose wind along the case's axes is ``wind`` at every point of a Lambert grid."""
    lat, lon = cone(CENTER[0] + 0.004, CENTER[1] - 0.007, 0.63, -98.0, spacing, size)
    east, north = geo.latlon_to_utm(lat, lon, where.frame.zone, where.frame.south)[:2]
    u, v = wind(east - where.frame.origin[0], north - where.frame.origin[1])
    gamma = np.radians(stations.grid_convergence(lat, lon, where.frame.zone))        # grid to true north
    u, v = u + 0.0 * lat, v + 0.0 * lat
    return nwp.Hour(lead, START + datetime.timedelta(hours=lead), lat, lon, np.cos(gamma) * u + np.sin(gamma) * v,
                    -np.sin(gamma) * u + np.cos(gamma) * v)


class WindOnTests(Dir):
    def test_places_on_a_curved_grid(self):
        rng = np.random.default_rng(3)
        i, j = np.meshgrid(np.arange(9.0), np.arange(7.0))
        x = 100.0 * (i * 0.8 + j * 0.6 + 0.02 * i * j)
        y = 100.0 * (-0.6 * i + 0.8 * j + 0.03 * j ** 2)
        a, b = rng.uniform(0, 1, 60), rng.uniform(0, 1, 60)
        i0, j0 = rng.integers(0, 8, 60), rng.integers(0, 6, 60)

        def at(f):
            return ((1 - a) * (1 - b) * f[j0, i0] + a * (1 - b) * f[j0, i0 + 1] + (1 - a) * b * f[j0 + 1, i0]
                    + a * b * f[j0 + 1, i0 + 1])
        ga, gb, (gj, gi) = forecast.place_of(x, y, at(x), at(y), 3, 4)
        np.testing.assert_allclose(gi + ga, i0 + a, atol=1.0e-6)
        np.testing.assert_allclose(gj + gb, j0 + b, atol=1.0e-6)
        for px, py in ((x[0, 0] - 5.0, y[0, 0]), (x[6, 8] + 5.0, y[6, 8] + 5.0)):
            self.assertIsNone(forecast.place_of(x, y, np.array([px]), np.array([py]), 3, 4)[2])

    def test_a_coarse_model_is_interpolated(self):
        where = place()
        px, py = np.meshgrid(np.linspace(-2200, 2200, 12), np.linspace(-1700, 1700, 9))
        for spacing in (3000.0, 1000.0, 27000.0):
            u, v = where.wind_on(model_hour(where, spacing=spacing), px, py, 400.0)
            want = linear(px, py)
            np.testing.assert_allclose(u, want[0], atol=2.0e-3)            # the map's own curvature
            np.testing.assert_allclose(v, want[1], atol=2.0e-3)

    def test_a_fine_model_is_averaged(self):
        """A wave as long as the square leaves its mean; at a point it does not. A linear wind stays as it is."""
        where = place()

        def wave(x, y):
            return 5.0 + np.sin(2.0 * np.pi * x / 400.0), 0.001 * x + np.cos(2.0 * np.pi * y / 400.0)
        px, py = np.meshgrid(np.arange(-2000.0, 2001.0, 350.0), np.arange(-1500.0, 1501.0, 330.0))
        for spacing, size in ((50.0, (131, 141)), (100.0, (61, 71)), (130.0, (61, 71))):
            hour = model_hour(where, wave, spacing, size=size)
            u, v = where.wind_on(hour, px, py, 400.0)
            np.testing.assert_allclose(u, 5.0, atol=0.06)
            np.testing.assert_allclose(v, 0.001 * px, atol=0.06)
            self.assertGreater(abs(where.wind_on(hour, px, py, 0.9 * spacing)[0] - 5.0).max(), 0.7)
            u, v = where.wind_on(model_hour(where, linear, spacing, size=size), px, py, 400.0)
            np.testing.assert_allclose((u, v), linear(px, py), atol=2.0e-3)

    def test_refused(self):
        where = place()
        px, py = np.meshgrid(np.linspace(-2000, 2000, 6), np.linspace(-1500, 1500, 6))
        self.refused("forecast hour 6: the model's points do not cover", where.wind_on,
                     model_hour(where, size=(3, 3), spacing=1000.0), px, py, 800.0)
        for spacing in (3000.0, 100.0):
            hole = model_hour(where, spacing=spacing, size=(61, 71))
            x, y, _, _ = where.on_case(hole)
            hole.u[(abs(x) < 0.6 * spacing + 200.0) & (abs(y) < 0.6 * spacing + 200.0)] = np.nan
            self.refused("no wind in part of the domain", where.wind_on, hole, px, py, 800.0)


CASE = {"case": {"name": "t"}, "domain": {"center_lat_lon": list(CENTER), "half_width": [2000.0, 1500.0], "top": 1000.0},
        "mesh": {"cell_size": 250.0, "layers": 8, "first_layer": 8.0}, "surface": {"roughness": 0.03}}


class RunDir(Dir):
    def case(self, **sections):
        path = self.path("t.yaml")
        with open(path, "w") as fh:
            yaml.safe_dump(dict(CASE, **sections), fh)
        return path

    def tool(self, *args, hours=(), models="hrrr", main=make_forecast_runs.main):
        """(status, stdout, stderr, whether the hours were asked for)."""
        out, err, asked = io.StringIO(), io.StringIO(), []

        def load(model, cycle, leads, site, reach, folder):
            asked.append((leads, site, reach))
            return list(hours)
        with mock.patch.object(nwp, "load", load), contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            status = main([str(a) for a in args])
        return status, out.getvalue(), err.getvalue(), asked

    def write(self, *extra, hours=None, case=None, leads=(6, 7)):
        hours = [model_hour(place(), lead=n) for n in leads] if hours is None else hours
        return self.tool("write", case or self.case(), "--model", "hrrr", "--cycle", "2025-12-31T18", "--hours",
                         min(leads), max(leads), *extra, hours=hours)


class WriteTests(RunDir):
    def test_the_folders(self):
        status, out, err, asked = self.write()
        self.assertEqual((status, err), (0, ""))
        (leads, site, reach), = asked
        self.assertEqual(leads, [6, 7])
        np.testing.assert_allclose(site, CENTER, atol=1.0e-9)
        self.assertAlmostEqual(reach, 1.05 * 2500.0 + 2.0 * 250.0)      # the rasters reach past the faces
        root = self.path("t_hrrr_20251231T18Z")
        self.assertEqual(sorted(os.listdir(root)), ["forecast.json", "hour_006", "hour_007", "run.sh", "winds"])
        with open(os.path.join(root, "forecast.json")) as fh:
            record = json.load(fh)
        self.assertEqual([(h["folder"], h["forecast_hour"], h["valid_utc"]) for h in record["hours"]],
                         [("hour_006", 6, "2026-01-01T00:00"), ("hour_007", 7, "2026-01-01T01:00")])
        # rasters of max(250, 3000/8) m, their centres from face to face, in UTM metres
        head, body = {}, os.path.join(root, "winds", "hour_006_speed.asc")
        with open(body) as fh:
            for _ in range(6):
                key, value = fh.readline().split()
                head[key] = float(value)
        east, north = geo.latlon_to_utm(*CENTER)[:2]
        self.assertEqual(head["ncols"], 12)
        self.assertAlmostEqual(head["cellsize"], 375.0, delta=2.0)
        self.assertAlmostEqual(head["xllcorner"] - east, -2000.0 - 0.5 * head["cellsize"], places=4)
        self.assertAlmostEqual(head["yllcorner"] - north, -1500.0 - 0.5 * head["cellsize"], places=4)
        self.assertGreaterEqual(head["xllcorner"] - east + (head["ncols"] - 0.5) * head["cellsize"], 2000.0)
        x, y = (-half + head["cellsize"] * np.arange(int(head[k])) for half, k in ((2000.0, "ncols"), (1500.0, "nrows")))
        u, v = linear(*np.meshgrid(x, y))
        speed, direction = (np.loadtxt(body.replace("speed", name), skiprows=6)[::-1] for name in ("speed", "direction"))
        np.testing.assert_allclose(speed, np.hypot(u, v), atol=3.0e-3)
        np.testing.assert_allclose(direction, np.degrees(np.arctan2(-u, -v)) % 360.0, atol=0.03)
        with open(os.path.join(root, "hour_007", "case_resolved.yaml")) as fh:
            wind = yaml.safe_load(fh)["wind"]
        self.assertEqual((wind["height"], wind["speed_grid"]),
                         (10.0, os.path.join(root, "winds", "hour_007_speed.asc")))

    def test_the_points_are_kept(self):
        fine = model_hour(place(), spacing=700.0, size=(61, 71))
        self.assertEqual(self.write("--out", self.path("o"), hours=[fine], leads=(6,))[0], 0)
        with np.load(self.path("o", "winds", "hour_006_points.npz")) as data:
            p = data["points"]
        self.assertGreater(len(p), 20)
        self.assertTrue((abs(p[:, 0]) <= 2000.0).all() and (abs(p[:, 1]) <= 1500.0).all())
        np.testing.assert_allclose(p[:, 2:4], np.transpose(linear(p[:, 0], p[:, 1])), atol=1.0e-9)
        np.testing.assert_allclose(p[:, 4:], 350.0, rtol=0.1)

    def test_the_case_file_s_wind(self):
        case = self.case(wind=dict(speed=9.0, directions=[10.0, 20.0], height=10))
        status, out, _, _ = self.write(case=case)
        self.assertEqual(status, 0)
        self.assertIn("note: wind.speed, wind.directions of the case file are not used", out)
        for wind, text in ((dict(height=20.0), "wind.height = 20.0: the models give the wind at 10 m"),
                           (dict(speed_grid="a", direction_grid="b"), "wind.speed_grid: the model gives the wind"),
                           (dict(drive="geostrophic_wind"), "drive")):
            status, _, err, asked = self.write("--overwrite", case=self.case(wind=wind))
            self.assertEqual((status, asked), (2, []), wind)               # before the hours are read
            self.assertIn(text, err)

    def test_refused_before_the_hours_are_read(self):
        moved = dict(CASE["domain"], center=[0.0, 0.0])
        del moved["center_lat_lon"]
        for sections, text in ((dict(domain=moved), "domain.center_lat_lon: needed"),
                               (dict(mesh=dict(CASE["mesh"], cell=3)), "mesh.cell"),
                               (dict(surface=dict(roughness=-1.0)), "surface.roughness"),
                               (dict(terrain=dict(file="absent.asc")), "absent.asc"),
                               (dict(steer_inputs={"steady.no_such_key": 1}), "steady.no_such_key"),
                               (dict(wind=3), "wind: must be a section of keys, not 3"),
                               (dict(case="x"), "case: must be a section of keys"),
                               (dict(nests={"a": dict(half_width=500.0)}), "nests: not with hourly runs"),
                               (dict(wind=dict(height_above="vegetation")), "wind.height_above = vegetation: not with hourly runs"),
                               (dict(terrain=dict(file="absent.asc", smooth_retries=1)), "terrain.smooth_retries: not with hourly runs")):
            status, _, err, asked = self.write(case=self.case(**sections))
            self.assertEqual((status, asked), (2, []), text)
            self.assertIn(text, err)
        os.mkdir(self.path("full"))
        for name in ("full/kept", "file"):
            with open(self.path(name), "w") as fh:
                fh.write("kept")
        for out, text in (("full", "not empty; give --overwrite"), ("file", "is a file, not a folder")):
            status, _, err, asked = self.write("--out", self.path(out))
            self.assertEqual((status, asked), (2, []))
            self.assertIn(text, err)
        self.assertEqual(self.write("--out", " ")[0], 2)
        self.assertEqual(os.listdir(self.path("full")), ["kept"])
        self.assertEqual(self.write("--out", self.path("full"), "--overwrite")[0], 0)
        self.assertEqual(self.write("--out", self.path("set"), "--set", "mesh.layers=9")[0], 0)
        with open(self.path("set", "hour_006", "case_resolved.yaml")) as fh:
            self.assertEqual(yaml.safe_load(fh)["mesh"]["layers"], 9)

    def test_hours_that_are_refused(self):
        """A calm hour and one whose air comes in everywhere: nothing is written, or the others are."""
        where = place()
        hours = [model_hour(where, lambda x, y: (0.0, 0.0), lead=6), model_hour(where, lead=7),
                 model_hour(where, lambda x, y: (-0.004 * x, -0.004 * y), lead=8)]
        status, _, err, _ = self.write("--out", self.path("o"), hours=hours, leads=(6, 8))
        self.assertEqual(status, 2)
        for text in ("forecast hour 6 (2026-01-01T00:00 UTC): ", "forecast hour 8", "--skip-refused"):
            self.assertIn(text, err)
        self.assertNotIn("forecast hour 7", err)
        self.assertFalse(os.path.exists(self.path("o")))
        status, out, _, _ = self.write("--out", self.path("o"), "--skip-refused", hours=hours, leads=(6, 8))
        self.assertEqual(status, 0)
        self.assertIn("hour 6 (2026-01-01T00:00 UTC) left out", out)
        self.assertEqual(sorted(n for n in os.listdir(self.path("o")) if n.startswith("hour")), ["hour_007"])
        status, _, err, _ = self.write("--out", self.path("p"), "--skip-refused", hours=hours[:1], leads=(6,))
        self.assertEqual(status, 2)
        self.assertIn("no hour is left", err)

    def test_writing_again(self):
        """--overwrite: a write that stops part-way leaves no list of the hours before it, hours no longer asked for are
        named, and a file in the way is refused before anything changes."""
        root = self.path("o")
        self.assertEqual(self.write("--out", root)[0], 0)
        os.rename(os.path.join(root, "hour_007"), self.path("kept"))
        with open(os.path.join(root, "hour_007"), "w"):
            pass
        status, _, err, _ = self.write("--out", root, "--overwrite")
        self.assertEqual(status, 2)
        self.assertIn("--out: %s is not a folder" % os.path.join(root, "hour_007"), err)
        self.assertTrue(os.path.isfile(os.path.join(root, "forecast.json")))
        os.remove(os.path.join(root, "hour_007"))
        import steer_case
        built, real = [], steer_case.build

        def stops(*args, **options):
            built.append(1)
            if len(built) == 3:                                             # the trial, the first hour, the second
                raise KeyboardInterrupt
            return real(*args, **options)
        with mock.patch.object(steer_case, "build", stops), self.assertRaises(KeyboardInterrupt):
            self.write("--out", root, "--overwrite")
        self.assertFalse(os.path.exists(os.path.join(root, "forecast.json"))
                         or os.path.exists(os.path.join(root, "run.sh")))
        self.refused("forecast.json: not found", hourly.collect, root, None)
        self.assertEqual(self.write("--out", root, "--overwrite")[0], 0)
        status, out, _, _ = self.write("--out", root, "--overwrite", leads=(7,))
        self.assertEqual(status, 0)
        self.assertIn("note: --overwrite: hour_006 of an earlier write stay in the folder and are not used", out)
        self.assertNotIn("forecast.json.part", os.listdir(root))

    def test_run_all(self):
        """run.sh runs every hour with the arguments, also after one that stops with an error."""
        self.assertEqual(self.write("--out", self.path("o"))[0], 0)
        for name, status in (("hour_006", 3), ("hour_007", 0)):
            with open(self.path("o", name, "run.sh"), "w") as fh:
                fh.write("#!/bin/bash\necho \"$@\" > \"$(dirname \"$0\")/ran\"\nexit %d\n" % status)
        done = subprocess.run([self.path("o", "run.sh"), "a=1", "b=2 3"], stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                              universal_newlines=True, cwd="/")
        self.assertEqual(done.returncode, 1)
        self.assertIn("stopped with an error: hour_006\n", done.stderr)
        for name in ("hour_006", "hour_007"):
            with open(self.path("o", name, "ran")) as fh:
                self.assertEqual(fh.read(), "a=1 b=2 3\n")


NX, NY, DX = 16, 12, 250.0


class CollectTests(RunDir):
    """The hours' runs are plotfiles written here: a wind linear in the height above the ground."""

    def finish(self, folder, wind, status="steady", arguments=(), nx=NX, turn=False):
        with mock.patch.multiple(runs, LO=(-2000.0, -1500.0), DX=DX):
            z_nodes, x, y, agl = runs.mesh(True, nx, NY)
            u, v = wind(*np.meshgrid(x, y, indexing="ij"))
            f = agl / 10.0
            runs.write_plotfile(os.path.join(folder, "plt00010"), u[:, :, None] * f, v[:, :, None] * f, 0 * f, 0 * f,
                                z_nodes, boxes=[((0, 0, 0), (6, NY - 1, 4)), ((7, 0, 0), (nx - 1, NY - 1, 4))])
        runs.write_log(folder, status)
        run = {"dir": ".", "column": False, "wind_grid": True, "patches": []}
        with open(os.path.join(folder, resume.RECORD), "wb") as fh:
            fh.write(resume.record_bytes(folder, run, arguments))

    def forecast(self, spacing=500.0, size=(61, 71), wind=linear, leads=(6, 7)):
        hours = [model_hour(place(), wind, spacing, lead=n, size=size) for n in leads]
        self.assertEqual(self.write("--out", self.path("o"), hours=hours, leads=leads)[0], 0)
        return self.path("o")

    def test_the_files(self):
        root = self.forecast()
        self.finish(os.path.join(root, "hour_006"), linear, arguments=("steady.tol=1e-4",))
        self.finish(os.path.join(root, "hour_007"), lambda x, y: (linear(x, y)[0] + 3.0, linear(x, y)[1] - 4.0))
        out, report = self.path("fire"), self.path("r.csv")
        status, text, err, _ = self.tool("collect", root, "--utc-offset", -7, "--grids", out, "--height", 6.096,
                                         "--speed-units", "mph", "--report", report, "--cloud-cover", 20, "--no-scale")
        self.assertEqual((status, err), (0, ""))
        self.assertIn("not scaled (--no-scale)", text)
        with open(report) as fh:
            rows = list(csv.DictReader(fh))
        self.assertEqual([(r["valid_utc"], r["local_time"], r["forecast_hour"], r["status"], r["iterations"]) for r in rows],
                         [("2026-01-01T00:00", "2025-12-31T17:00", "6", "steady", "10"),
                          ("2026-01-01T01:00", "2025-12-31T18:00", "7", "steady", "10")])
        self.assertEqual([(r["factor"], r["rms_scaled"]) for r in rows], [("1", r["rms_misfit"]) for r in rows])
        # the first run is the model's wind; the second 5 m/s from it everywhere, at 10 m
        self.assertLess(float(rows[0]["rms_misfit"]), 0.15)     # columns of 250 m in cells of 500 m: up to 125 m apart
        self.assertAlmostEqual(float(rows[1]["rms_misfit"]), 5.0, delta=0.15)
        self.assertAlmostEqual(float(rows[0]["model_vector_speed"]), math.hypot(6.0, 2.0), delta=0.1)
        self.assertAlmostEqual(float(rows[0]["run_vector_speed"]), math.hypot(6.0, 2.0), delta=0.1)
        self.assertAlmostEqual(float(rows[0]["model_direction"]), 270.0 - math.degrees(math.atan2(2.0, 6.0)), delta=0.6)
        self.assertAlmostEqual(float(rows[1]["run_direction"]), 270.0 - math.degrees(math.atan2(-2.0, 9.0)), delta=0.6)
        self.assertGreater(float(rows[0]["model_speed"]), float(rows[0]["model_vector_speed"]))
        self.assertIn("atm: 2 lines, the runs' wind as it is;", text)
        name = "t_hrrr_20251231T18Z_6p096m_agl_unscaled"
        got = read_atm(os.path.join(out, name + ".atm"))
        self.assertEqual((got["keyword"], got["units"]), ("WINDS_AND_CLOUDS", "ENGLISH"))
        self.assertEqual([r[:4] for r in got["rows"]], [(12, 31, 17, 0), (12, 31, 18, 0)])
        self.assertEqual([r[4] for r in got["rows"]], [name + "_hour_%03d_vel.asc" % n for n in (6, 7)])
        x, y = -1875.0 + DX * np.arange(NX), -1375.0 + DX * np.arange(NY)
        gx, gy = np.meshgrid(x, y)
        for r, (du, dv) in zip(got["rows"], ((0.0, 0.0), (3.0, -4.0))):
            u, v = (a + d for a, d in zip(linear(gx, gy), (du, dv)))
            speed = np.loadtxt(os.path.join(out, r[4]), skiprows=6)[::-1]
            np.testing.assert_allclose(speed, 0.6096 * np.hypot(u, v) / 0.44704, rtol=1.0e-6)
            angle = np.loadtxt(os.path.join(out, r[5]), skiprows=6)[::-1]
            np.testing.assert_allclose(angle, np.degrees(np.arctan2(-u, -v)) % 360.0, atol=1.0e-4)
        with open(os.path.join(out, got["rows"][0][4])) as fh:
            corner = [float(fh.readline().split()[1]) for _ in range(4)][2:]
        np.testing.assert_allclose(corner, np.array(geo.latlon_to_utm(*CENTER)[:2]) - (2000.0, 1500.0), atol=1.0e-3)

    def test_the_factor(self):
        """A run 0.8 of the model's wind gets 1.25. One of twice the speed, turned by 45 degrees, gets cos(45)/2, which leaves
        sin(45) of the model's wind. The grids at another height take the same factor."""
        def turned(x, y):
            (u, v), c, s = linear(x, y), math.sqrt(2.0), math.sqrt(2.0)
            return c * u - s * v, s * u + c * v
        root = self.forecast()
        self.finish(os.path.join(root, "hour_006"), lambda x, y: tuple(0.8 * f for f in linear(x, y)))
        self.finish(os.path.join(root, "hour_007"), turned)
        out, report = self.path("fire"), self.path("r.csv")
        status, text, err, _ = self.tool("collect", root, "--utc-offset", 0, "--grids", out, "--height", 6.096,
                                         "--speed-units", "mph", "--report", report)
        self.assertEqual((status, err), (0, ""))
        with open(report) as fh:
            rows = [{k: float(r[k]) for k in hourly.COLUMNS[5:]} for r in csv.DictReader(fh)]
        with np.load(os.path.join(root, "winds", "hour_006_points.npz")) as data:
            size = math.sqrt((data["points"][:, 2:4] ** 2).sum(axis=1).mean())
        for r, factor, before, after in zip(rows, (1.25, math.sqrt(0.125)), (0.2, math.sqrt(5.0 - 2.0 * math.sqrt(2.0))),
                                            (0.0, math.sqrt(0.5))):
            self.assertAlmostEqual(r["factor"], factor, delta=0.002 * factor)
            self.assertAlmostEqual(r["rms_misfit"], before * size, delta=0.15)
            self.assertAlmostEqual(r["rms_scaled"], after * size, delta=0.15)
        self.assertAlmostEqual(rows[0]["run_vector_speed"], 0.8 * math.hypot(6.0, 2.0), delta=0.1)      # as it was run
        gx, gy = np.meshgrid(-1875.0 + DX * np.arange(NX), -1375.0 + DX * np.arange(NY))
        for n, r, wind in ((6, rows[0], (0.8 * linear(gx, gy)[0], 0.8 * linear(gx, gy)[1])), (7, rows[1], turned(gx, gy))):
            stem = os.path.join(out, "t_hrrr_20251231T18Z_6p096m_agl_hour_%03d_" % n)
            speed, angle = (np.loadtxt(stem + end + ".asc", skiprows=6)[::-1] for end in ("vel", "ang"))
            np.testing.assert_allclose(speed, r["factor"] * 0.6096 * np.hypot(*wind) / 0.44704, rtol=1.0e-5)
            np.testing.assert_allclose(angle, np.degrees(np.arctan2(-wind[0], -wind[1])) % 360.0, atol=1.0e-4)
        self.assertIn("atm: 2 lines, each hour's wind times its factor;", text)
        lines = [line.split(" | ")[-1].split() for line in text.split("\n") if line.startswith("2026-01-01")]
        self.assertEqual(lines, [["%.3f" % r["factor"], "%.2f" % r["rms_scaled"]] for r in rows])

    def test_the_note_of_a_large_factor(self):
        root = self.forecast(leads=range(6, 10))
        for n, f in zip(range(6, 10), (1.47, 1.0 / 1.47, 1.53, 1.0 / 1.53)):
            self.finish(os.path.join(root, "hour_%03d" % n), lambda x, y: tuple(w / f for w in linear(x, y)))
        status, text, _, _ = self.tool("collect", root, "--utc-offset", 0)
        self.assertEqual((status, [line.split(":")[2:4] for line in text.split("\n") if "note:" in line]),
                         (0, [[" hour_008", " a factor of 1.53"], [" hour_009", " a factor of 0.654"]]))

    def test_runs_without_a_factor(self):
        """A wind against the model's or 65 degrees from it, a run at rest, and one 55 degrees off, which has a factor."""
        root = self.forecast(leads=range(6, 10))

        def turned(degrees, size=1.0):
            c, s = size * math.cos(math.radians(degrees)), size * math.sin(math.radians(degrees))
            return lambda x, y: (c * linear(x, y)[0] - s * linear(x, y)[1], s * linear(x, y)[0] + c * linear(x, y)[1])
        for n, wind in zip(range(6, 10), (turned(180.0), turned(65.0), turned(0.0, 0.0), turned(55.0))):
            self.finish(os.path.join(root, "hour_%03d" % n), wind)
        status, _, err, _ = self.tool("collect", root, "--utc-offset", 0)
        self.assertEqual(status, 2)
        for n in (6, 7, 8):
            self.assertIn("hour_%03d: the run's wind is calm or more than about 60 degrees from the model's" % n, err)
        self.assertIn("--no-scale", err)
        self.assertNotIn("hour_009", err)
        got = hourly.collect(root, None, skip=True)
        self.assertEqual(([h.label for h in got.hours], len(got.skipped)), (["hour_009"], 3))
        self.assertAlmostEqual(got.hours[0].row[7], math.cos(math.radians(55.0)), delta=0.01)
        self.assertEqual([h.row[7] for h in hourly.collect(root, None, scale=False).hours], [1.0] * 4)

    def test_runs_that_do_not_scale(self):
        """A force that does not grow with the wind, from steer_inputs or from an argument of run.sh."""
        theta = {"bc.theta_profile_z": [0.0, 1000.0], "bc.theta_profile": [300.0, 303.0]}
        for text, inputs in (("forcing.gravity = 9.81", dict(theta, **{"forcing.gravity": 9.81})),
                             ("forcing.gravity = 9.81", {"forcing.gravity": None}),
                             ("forcing.coriolis = 1", {"forcing.coriolis": 1, "forcing.latitude": 40.0}),
                             ("forcing.geostrophic = 1", {"forcing.geostrophic": 1}),
                             ("forcing.pressure_gradient = 0. 1e-4 0.", {"forcing.pressure_gradient": "0. 1e-4 0."}),
                             (None, {"forcing.coriolis": 0, "forcing.pressure_gradient": "0. 0. 0."})):
            with self.subTest(text=text, inputs=inputs):
                shutil.rmtree(self.path("o"), ignore_errors=True)
                hours = [model_hour(place(), linear, 500.0, 6, (61, 71))]
                # what STEER or its deck checker would say is not the matter here: the line goes into the written deck
                self.assertEqual(self.write("--out", self.path("o"), hours=hours, leads=(6,))[0], 0)
                folder = os.path.join(self.path("o"), "hour_006")
                with open(os.path.join(folder, "inputs")) as fh:
                    lines = [line for line in fh if line.split()[:1] and line.split()[0] not in inputs]
                with open(os.path.join(folder, "inputs"), "w") as fh:
                    fh.write("".join(lines) + "".join("%s = %s\n" % (k, v) for k, v in inputs.items() if v is not None))
                self.finish(folder, linear)
                if text is None:
                    self.assertEqual(len(hourly.collect(self.path("o"), None).hours), 1)
                    continue
                self.refused("hour_006: run with %s; its wind does not scale" % text, hourly.collect, self.path("o"), None)
                self.assertEqual(len(hourly.collect(self.path("o"), None, scale=False).hours), 1)
        folder = os.path.join(self.path("o"), "hour_006")
        for text, arguments in (("abl.theta = frozen", ("abl.theta=frozen",)), ("abl.drive = pressure_driven",
                                                                               ("abl.drive=pressure_driven",)),
                                ("forcing.coriolis = 1", ("forcing.latitude=40", "forcing.coriolis=1")),
                                ("forcing.pressure_gradient = 0 1e-4 0", ("forcing.pressure_gradient=0 1e-4 0", "steady.tol=1")),
                                ("forcing.pressure_gradient_file = f.bin", ("forcing.pressure_gradient_file=f.bin",))):
            self.finish(folder, linear, arguments=arguments)
            self.refused("hour_006: run with %s; its" % text, hourly.collect, self.path("o"), None)
        self.finish(folder, linear, arguments=("steady.tol=1e-4",))
        self.assertEqual(len(hourly.collect(self.path("o"), None).hours), 1)

    def test_the_table_only(self):
        root = self.forecast(spacing=9000.0, size=(31, 35), leads=(6,))
        self.finish(os.path.join(root, "hour_006"), linear)
        status, text, _, _ = self.tool("collect", root, "--utc-offset", 0)
        self.assertEqual(status, 0)
        self.assertIn("the model's wind at the centre is compared, and the factor is fitted to that one wind", text)
        self.assertNotIn("wrote", text)

    def test_runs_that_are_refused(self):
        root = self.forecast(leads=range(6, 12))
        folders = [os.path.join(root, "hour_%03d" % n) for n in range(6, 12)]
        self.finish(folders[0], linear)
        self.finish(folders[1], linear, status="not steady")
        self.finish(folders[2], linear, status=None)
        self.finish(folders[3], linear)
        with open(os.path.join(folders[3], "inputs"), "a") as fh:
            fh.write("# another deck\n")
        self.finish(folders[5], linear, status="diverged")
        out = self.path("fire")
        args = ("collect", root, "--utc-offset", 0, "--grids", out, "--height", 10, "--speed-units", "kph")
        status, _, err, _ = self.tool(*args)
        self.assertEqual(status, 2)
        self.assertFalse(os.path.exists(out))
        for text in ("hour_007: not steady after 10 iterations", "hour_008: ", "no verdict line",
                     "hour_009: written again since it was run", "hour_010: not run yet", "hour_011: diverged",
                     "--skip-refused"):
            self.assertIn(text, err)
        self.assertNotIn("hour_006", err)
        status, text, _, _ = self.tool(*args, "--skip-refused")
        self.assertEqual(status, 0)
        self.assertIn("hour_007 left out: not steady", text)
        self.assertEqual(len(read_atm(os.path.join(out, "t_hrrr_20251231T18Z_10m_agl.atm"))["rows"]), 1)

    def test_another_wind_after_the_run(self):
        """The deck is the same and the wind is not: the finished run is not taken for the new hour."""
        root = self.forecast(leads=(6,))
        self.finish(os.path.join(root, "hour_006"), linear)
        self.assertEqual(len(hourly.collect(root, None).hours), 1)
        again = [model_hour(place(), linear, 500.0, 6, (61, 71))]
        self.assertEqual(self.write("--out", root, "--overwrite", hours=again, leads=(6,))[0], 0)
        self.assertEqual(len(hourly.collect(root, None).hours), 1)          # the same wind: the run holds
        again = [model_hour(place(), lambda x, y: (linear(x, y)[0] * 1.1, linear(x, y)[1] * 1.1), 500.0, 6, (61, 71))]
        self.assertEqual(self.write("--out", root, "--overwrite", hours=again, leads=(6,))[0], 0)
        self.refused("written again since it was run", hourly.collect, root, None)

    def test_without_a_solve(self):
        """steady.stage = none has no verdict: its plotfile is used once the run has ended."""
        root = self.forecast(leads=(6,))
        folder = os.path.join(root, "hour_006")
        with open(os.path.join(folder, "inputs")) as fh:
            deck = fh.read()
        self.assertEqual(deck.count("= simplec"), 1)
        with open(os.path.join(folder, "inputs"), "w") as fh:
            fh.write("".join(line for line in deck.replace("= simplec", "= none").splitlines(True)
                             if not line.startswith("forcing.gravity")))        # STEER refuses it without a solve
        self.finish(folder, linear, status=None)
        self.refused("the run did not finish", hourly.collect, root, None)
        with open(os.path.join(folder, "log.txt"), "a") as fh:
            fh.write("AMReX (26.12) finalized\n")
        hour, = hourly.collect(root, None).hours
        self.assertEqual((hour.status, hour.iterations), ("no solve", 0))
        self.assertLess(hour.row[6], 0.15)
        self.assertAlmostEqual(hour.row[7], 1.0, delta=0.01)
        os.remove(os.path.join(folder, "plt00010", "Header"))
        self.refused("wrote no plotfile", hourly.collect, root, None)

    def test_refused_folders_and_options(self):
        root = self.forecast()
        self.refused("forecast.json: not found", hourly.collect, self.dir, None)
        self.finish(os.path.join(root, "hour_006"), linear)
        self.finish(os.path.join(root, "hour_007"), linear, nx=NX - 2)
        self.refused("hour_007: its mesh is not that of hour_006", hourly.collect, root, None)
        self.finish(os.path.join(root, "hour_007"), linear)
        self.refused("--height", hourly.collect, root, 500.0)
        self.finish(os.path.join(root, "hour_007"), lambda x, y: (x * np.nan, y))
        self.refused("not finite", hourly.collect, root, None)
        for text, extra in (("--utc-offset", ("--utc-offset", 20)), ("--height", ("--utc-offset", 0, "--height", 10)),
                            ("--grids", ("--utc-offset", 0, "--grids", self.path("g")))):
            status, _, err, _ = self.tool("collect", root, *extra)
            self.assertEqual(status, 2)
            self.assertIn("collect: " + text, err)
        for text in ("[]", "{", json.dumps(dict(format_version=9, hours=[]))):
            with open(os.path.join(root, "forecast.json"), "w") as fh:
                fh.write(text)
            self.refused("forecast.json", hourly.collect, root, None)


class LibraryCommandTests(Dir):
    @unittest.skipUnless(NETCDF, "netCDF4 is not installed")
    def test_forecast_reads_wrf_files(self):
        """make_steer_library.py forecast --model wrf: a uniform wind gives its own speed and direction."""
        import test_steer_forecast as other
        import test_steer_stations as base
        with mock.patch.object(base, "X", other.X), mock.patch.object(base, "Y", other.Y):
            base.write_library(self.path("case"), wind=base.uniform, center=list(CENTER))
        lat, lon = cone(*CENTER, 0.7, -98.0)
        gamma = np.radians(stations.grid_convergence(lat, lon, 13))
        s, d = 7.0, math.radians(240.0)
        u, v = -s * math.sin(d), -s * math.cos(d)
        path = write_wrf(self.path("w"), ["2025-12-31_18:45:00"], lat, lon, np.cos(gamma) * u + np.sin(gamma) * v,
                         -np.sin(gamma) * u + np.cos(gamma) * v, 0 * lat)
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            status = make_steer_library.main(["forecast", self.path("case"), "--model", "wrf", "--wrf-files", path,
                                              "--utc-offset", "-7", "--report", self.path("r.csv"), "--grids",
                                              self.path("g"), "--height", "10", "--speed-units", "kph"])
        self.assertEqual(status, 0)
        with open(self.path("r.csv")) as fh:
            row, = csv.DictReader(fh)
        self.assertEqual((row["forecast_hour"], row["valid_utc"]), ("0.75", "2025-12-31T18:45"))
        self.assertAlmostEqual(float(row["direction"]), 240.0, delta=0.02)
        self.assertAlmostEqual(float(row["speed"]), 7.0, delta=0.01)
        self.assertIn("hilly_wrf_20251231T18Z_10m_agl.atm", os.listdir(self.path("g")))
        self.assertIn(" 0.75 ", out.getvalue())


if __name__ == "__main__":
    unittest.main()
