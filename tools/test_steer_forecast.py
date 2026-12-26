"""Tests of tools/steer_library/nwp.py and forecast.py and the forecast command of tools/make_steer_library.py (CTest
steer_forecast_selftest). No network.

    - a wind along a Lambert grid is turned to true north as the grid's own points say, NBM's speed and direction and
      its alternate rows, the refused fields (WindTests)
    - the points kept around a site, also across the Greenwich meridian (CropTests)
    - cycles, forecast hours and the download, with a herbie module written in the test (RequestTests)
    - the points of a domain, the interpolation to a domain smaller than the model's spacing, and the mean over a
      model's cell against plain loops (SiteTests)
    - hours made from the library at known winds give those winds back (FitTests)
    - the command's files against those of query and atm (CommandTests)
    - real fields of the five models, cut to a few points (testdata/nwp); skipped without eccodes (GribTests)

    cd tools && python3 -m unittest -v test_steer_forecast
"""
import contextlib
import csv
import datetime
import io
import math
import os
import sys
import tempfile
import threading
import types
import unittest
from unittest import mock

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import make_steer_library  # noqa: E402
import test_steer_stations as base  # noqa: E402
from steer_case import geo  # noqa: E402
from steer_library import LibraryError, forecast, nwp, stations  # noqa: E402
from steer_library.atm import read_atm  # noqa: E402

try:
    import eccodes
    ECCODES = True
except (ImportError, RuntimeError):
    ECCODES = False

CYCLE = datetime.datetime(2025, 12, 31, 18)
CENTER = (39.9, -103.2)                              # 1.8 degrees east of zone 13's meridian
X, Y = -6000.0 + 500.0 * np.arange(25), -5000.0 + 500.0 * np.arange(21)      # a domain of 12 km by 10 km
R = 6371229.0


def lambert(lat, lon, lat1, lonv):
    """Plane coordinates (m) of a tangent Lambert conformal projection on the sphere."""
    n = math.sin(math.radians(lat1))
    f = math.cos(math.radians(lat1)) * math.tan(math.pi / 4 + math.radians(lat1) / 2) ** n / n
    rho = R * f / np.tan(np.pi / 4 + np.radians(lat) / 2) ** n
    a = n * np.radians(lon - lonv)
    return rho * np.sin(a), -rho * np.cos(a)


def unlambert(x, y, lat1, lonv):
    n = math.sin(math.radians(lat1))
    f = math.cos(math.radians(lat1)) * math.tan(math.pi / 4 + math.radians(lat1) / 2) ** n / n
    rho = np.hypot(x, y)
    return np.degrees(2 * np.arctan((R * f / rho) ** (1 / n)) - np.pi / 2), lonv + np.degrees(np.arctan2(x, -y)) / n


def field(name, values, lat, lon, **other):
    f = dict(shortName=name, gridType="lambert", Ni=lat.shape[1], Nj=lat.shape[0], typeOfLevel="heightAboveGround",
             level=10, stepType="instant", productDefinitionTemplateNumber=0, uvRelativeToGrid=1,
             jPointsAreConsecutive=0, alternativeRowScanning=0, validityDate=20260101, validityTime=0,
             md5GridSection="g", Latin1InDegrees=38.5, Latin2InDegrees=38.5, LoVInDegrees=262.5,
             lat=lat, lon=lon, values=np.asarray(values, dtype=float))
    f.update(other)
    return f


def grid(lat0, lon0, spacing=3000.0, n=15, lat1=38.5, lonv=-97.5):
    """Latitudes and longitudes of n x n points of a Lambert grid with its middle at (lat0, lon0)."""
    x0, y0 = lambert(lat0, lon0, lat1, lonv)
    k = spacing * (np.arange(n) - n // 2)
    return unlambert(*np.meshgrid(x0 + k, y0 + k), lat1, lonv)


class Case(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = tmp.name

    def library(self, name="case", x=X, y=Y, center=CENTER, **options):
        with mock.patch.object(base, "X", x), mock.patch.object(base, "Y", y):
            return base.write_library(os.path.join(self.dir, name), center=list(center) if center else None, **options)

    def refused(self, text, call, *args, **options):
        with self.assertRaises(LibraryError) as got:
            call(*args, **options)
        self.assertIn(text, str(got.exception))


class WindTests(Case):
    def test_a_wind_along_the_grid_is_turned_to_true_north(self):
        for lat0, lon0, lat1, lonv in ((46.0, -121.0, 38.5, -97.5), (44.0, -70.0, 25.0, -95.0)):
            lat, lon = grid(lat0, lon0, lat1=lat1, lonv=lonv)
            zero, ones = np.zeros_like(lat), np.ones_like(lat)
            keys = dict(Latin1InDegrees=lat1, Latin2InDegrees=lat1, LoVInDegrees=lonv + 360.0)
            for gu, gv, (dj, di) in ((zero, 5 * ones, (1, 0)), (5 * ones, zero, (0, 1))):
                _, _, u, v, valid = nwp.wind_of([field("10u", gu, lat, lon + 360.0, **keys),
                                                 field("10v", gv, lat, lon + 360.0, **keys)], "f")
                # the same step on the ground: east and north of the neighbouring points along the wind
                east = (lon[7 + dj, 7 + di] - lon[7 - dj, 7 - di]) * math.cos(math.radians(lat[7, 7]))
                north = lat[7 + dj, 7 + di] - lat[7 - dj, 7 - di]
                self.assertAlmostEqual(math.degrees(math.atan2(u[7, 7], v[7, 7])),
                                       math.degrees(math.atan2(east, north)), delta=0.01)
                self.assertAlmostEqual(math.hypot(u[7, 7], v[7, 7]), 5.0, places=9)
            self.assertEqual(valid, datetime.datetime(2026, 1, 1))
        # west of the central meridian the grid's north points east of true north: 14.6 degrees there
        lat, lon = grid(46.0, -121.0)
        u = nwp.wind_of([field("10u", 0 * lat, lat, lon), field("10v", 0 * lat + 1.0, lat, lon)], "f")[2]
        self.assertAlmostEqual(math.degrees(math.asin(u[7, 7])),
                               math.sin(math.radians(38.5)) * (-121.0 + 97.5), delta=0.02)

    def test_winds_already_east_and_north_are_left(self):
        lat, lon = np.meshgrid(np.arange(48.0, 44.0, -0.25), np.arange(236.0, 241.0, 0.25), indexing="ij")
        for kind in ("regular_ll", "lambert"):
            keys = dict(gridType=kind, uvRelativeToGrid=0)
            _, _, u, v, _ = nwp.wind_of([field("10u", 0 * lat + 3.0, lat, lon, **keys),
                                         field("10v", 0 * lat - 4.0, lat, lon, **keys)], "f")
            self.assertTrue((u == 3.0).all() and (v == -4.0).all())

    def test_speed_and_direction(self):
        lat, lon = grid(46.0, -121.0, lat1=25.0, lonv=-95.0)
        keys = dict(uvRelativeToGrid=0)
        for direction, u0, v0 in ((0.0, 0.0, -6.0), (90.0, -6.0, 0.0), (210.0, 3.0, 6.0 * math.sqrt(0.75))):
            _, _, u, v, _ = nwp.wind_of([field("10si", 0 * lat + 6.0, lat, lon, **keys),
                                         field("10wdir", 0 * lat + direction, lat, lon, **keys)], "f")
            self.assertAlmostEqual(u[3, 4], u0, places=12)
            self.assertAlmostEqual(v[3, 4], v0, places=12)

    def test_maxima_spreads_and_other_heights_are_passed_over(self):
        lat, lon = grid(46.0, -100.0)
        keys = dict(uvRelativeToGrid=0)
        good = [field("10si", 0 * lat + 6.0, lat, lon, **keys), field("10wdir", 0 * lat, lat, lon, **keys)]
        others = [field("10si", 0 * lat + 60.0, lat, lon, stepType="max", **keys),
                  field("10si", 0 * lat + 60.0, lat, lon, level=80, **keys),
                  field("10si", 0 * lat + 60.0, lat, lon, typeOfLevel="heightAboveSea", **keys),
                  field("10si", 0 * lat + 60.0, lat, lon, productDefinitionTemplateNumber=2, **keys)]
        self.assertAlmostEqual(nwp.wind_of(others + good, "f")[3][0, 0], -6.0)

    def test_refused_fields(self):
        lat, lon = grid(46.0, -100.0)
        u, v = field("10u", 0 * lat, lat, lon), field("10v", 0 * lat, lat, lon)
        speed, angle = field("10si", 0 * lat, lat, lon), field("10wdir", 0 * lat, lat, lon)
        for text, fields in (("found: none", []), ("found: 10u", [u]), ("two fields 10u", [u, dict(u), v]),
                             ("needs one 10 m wind", [u, v, speed, angle]),
                             ("differ in validityTime", [u, dict(v, validityTime=100)]),
                             ("differ in validityDate", [u, dict(v, validityDate=20260102)]),
                             ("differ in md5GridSection", [u, dict(v, md5GridSection="h")]),
                             ("grid of type rotated_ll", [dict(a, gridType="rotated_ll") for a in (u, v)]),
                             ("scan order", [dict(a, jPointsAreConsecutive=1) for a in (u, v)]),
                             ("not Lambert with one", [dict(a, Latin2InDegrees=45.0) for a in (u, v)]),
                             ("not Lambert with one", [dict(a, gridType="regular_ll") for a in (u, v)]),
                             ("a wind of 9999", [dict(u, values=0 * lat + 9999.0), v])):
            with self.subTest(text):
                self.refused(text, nwp.wind_of, fields, "file")

    def test_alternate_rows(self):
        smooth = np.add.outer(np.arange(6.0), 3.0 * np.arange(5.0))
        stored = smooth.copy()
        stored[1::2] = stored[1::2, ::-1]
        np.testing.assert_array_equal(nwp.straight_rows(stored, "f"), smooth)
        self.refused("turned round already", nwp.straight_rows, smooth, "f")


class CropTests(Case):
    def test_the_points_around_a_site(self):
        lat, lon = grid(46.0, -121.0, n=41)
        rows, columns = nwp.crop(lat, lon, (46.0, -121.0), 7000.0)
        east = (lon + 121.0) * 111200.0 * math.cos(math.radians(46.0))
        near = (np.abs(east) <= 7000.0) & (np.abs(lat - 46.0) * 111200.0 <= 7000.0)
        self.assertEqual((rows[0] + 2, rows[-1] - 2), (np.argwhere(near)[:, 0].min(), np.argwhere(near)[:, 0].max()))
        self.assertEqual((columns[0] + 2, columns[-1] - 2),
                         (np.argwhere(near)[:, 1].min(), np.argwhere(near)[:, 1].max()))
        rows, columns = nwp.crop(lat, lon, (46.0, -121.0), 10.0)           # none that near: the nearest and its margin
        self.assertEqual((list(rows), list(columns)), ([18, 19, 20, 21, 22],) * 2)

    def test_a_site_outside_or_at_the_edge(self):
        lat, lon = grid(46.0, -121.0)
        nwp.crop(lat, lon, (float(lat[2, 7]), float(lon[2, 7])), 10.0)
        nwp.crop(lat, lon, (float(lat[7, 12]), float(lon[7, 12])), 10.0)
        for j, i in ((1, 7), (13, 7), (7, 1), (7, 13)):
            self.refused("outside the model's grid", nwp.crop, lat, lon, (float(lat[j, i]), float(lon[j, i])), 10.0)
        self.refused("outside the model's grid", nwp.crop, lat, lon, (10.0, 20.0), 10.0)

    def test_round_the_globe(self):
        lat, lon = np.meshgrid(90.0 - 0.25 * np.arange(721), 0.25 * np.arange(1440), indexing="ij")
        for site_lon, middle in ((0.05, 0), (-0.05, 0), (-0.3, 1439), (179.95, 720), (-103.2, 1027)):
            rows, columns = nwp.crop(lat, lon, (51.0, site_lon), 10.0)
            self.assertEqual(list(columns), [(middle + k) % 1440 for k in (-2, -1, 0, 1, 2)])
            self.assertEqual(list(rows), [154, 155, 156, 157, 158])
        rows, columns = nwp.crop(lat, lon, (51.0, 0.0), 40000.0)           # 0.57 degree east-west, 0.36 north-south
        self.assertEqual(list(columns), [1436, 1437, 1438, 1439, 0, 1, 2, 3, 4])
        self.assertEqual(list(rows), [153, 154, 155, 156, 157, 158, 159])


class RequestTests(Case):
    def test_cycle(self):
        for text in ("2026-08-14T18", "2026-08-14T18:00"):
            self.assertEqual(nwp.parse_cycle(text), datetime.datetime(2026, 8, 14, 18))
        for text in ("2026-08-14", "2026-08-14T18:30", "2026-8-14T18", "2026-02-30T00", "2026-08-14T24", "now"):
            self.refused("--cycle", nwp.parse_cycle, text)

    def test_hours(self):
        at = lambda h: datetime.datetime(2026, 8, 14, h)  # noqa: E731
        self.assertEqual(nwp.check_request("hrrr", at(1), [3]), [3])
        self.assertEqual(nwp.check_request("hrrr", at(1), [0, 18]), list(range(19)))
        self.assertEqual(nwp.check_request("gfs", at(6), [120, 384, 3])[-2:], [381, 384])
        for model, hour, last in (("hrrr", 12, 48), ("hrrr", 13, 18), ("rap", 3, 51), ("rap", 12, 21), ("nam", 0, 60),
                                  ("gfs", 18, 384), ("nbm", 7, 264)):
            self.assertEqual(nwp.check_request(model, at(hour), [last]), [last])
            self.refused("--hours", nwp.check_request, model, at(hour), [last, last + 1])
        self.refused("--hours", nwp.check_request, "nbm", at(0), [0, 3])
        for hours in ([-1, 3], [5, 4], [1, 5, 0], [1, 5, 3], [1, 2, 1, 1]):
            self.refused("--hours", nwp.check_request, "hrrr", at(12), hours)
        for model in ("nam", "gfs"):
            self.refused("--cycle", nwp.check_request, model, at(3), [1])
        self.refused("--model", nwp.check_request, "ecmwf", at(0), [1])

    def herbie(self, there):
        """A herbie whose files hold their hour, or the text that there(lead) gives; and a reader of such files."""
        calls = []

        class Herbie:
            def __init__(self, date, **options):
                calls.append(options)
                self.fxx, self.folder = options["fxx"], options["save_dir"]
                self.text = there(self.fxx)
                self.grib = self.idx = "url" if self.text else None

            def download(self, search, verbose):
                print("Created directory")
                os.makedirs(self.folder, exist_ok=True)
                path = os.path.join(self.folder, "%d.grib2" % self.fxx)
                with open(path, "w") as fh:
                    fh.write("%s %s" % (self.text, search))
                return path

        def read_hour(path, model, cycle, lead, site, reach):
            with open(path) as fh:
                text = fh.read()
            if not text.startswith("good"):
                raise nwp.BadFile(path + ": no wind")
            return lead, text
        module = types.ModuleType("herbie")
        module.Herbie = Herbie
        fakes = {"herbie": module, "eccodes": types.ModuleType("eccodes")}
        stack = contextlib.ExitStack()
        stack.enter_context(mock.patch.dict(sys.modules, fakes))
        stack.enter_context(mock.patch.object(nwp, "read_hour", read_hour))
        return calls, stack

    def load(self, model, leads, folder=None):
        return nwp.load(model, CYCLE, leads, (46.0, -120.0), 1000.0, folder)

    def test_download(self):
        out, leads = io.StringIO(), list(range(1, 20))
        calls, fake = self.herbie(lambda fxx: "good")
        kept = os.path.join(self.dir, "new", "grib")
        with fake, contextlib.redirect_stdout(out):
            self.assertEqual(self.load("nbm", leads, kept), [(n, "good " + nwp.SPEED) for n in leads])
        self.assertEqual({(c["model"], c["product"], c["overwrite"]) for c in calls}, {("nbm", "co", False)})
        self.assertEqual({tuple(c["priority"]) for c in calls}, {("aws", "google", "azure")})
        self.assertEqual(out.getvalue(), "")
        self.assertEqual(sorted(os.listdir(kept)), ["nbm_20251231T18Z_f%03d.grib2" % n for n in leads])
        self.assertFalse(any(os.path.exists(c["save_dir"]) for c in calls))

    def test_kept_files(self):
        calls, fake = self.herbie(lambda fxx: "good")
        with fake:
            self.load("gfs", [3, 6, 9], self.dir)
            del calls[:]
            with open(os.path.join(self.dir, "gfs_20251231T18Z_f006.grib2"), "w"):
                pass                                                           # emptied: asked for again
            self.assertEqual([h[0] for h in self.load("gfs", [3, 6, 9], self.dir)], [3, 6, 9])
            self.assertEqual([c["fxx"] for c in calls], [6])
            with mock.patch.dict(sys.modules, {"herbie": None}):               # all there: neither herbie nor network
                self.assertEqual(len(self.load("gfs", [3, 6, 9], self.dir)), 3)

    def test_damaged_transfers(self):
        for bad in ((1,), (3,), (1, 3)):                                       # the first try only: asked for again
            seen = []
            calls, fake = self.herbie(lambda fxx: seen.append(fxx) or ("cut" if fxx in bad and seen.count(fxx) == 1
                                                                       else "good"))
            with fake:
                self.assertEqual([h[0] for h in self.load("rap", [1, 2, 3, 4])], [1, 2, 3, 4])
            self.assertEqual(sorted(seen), sorted((1, 2, 3, 4) + bad))
        calls, fake = self.herbie(lambda fxx: "cut" if fxx == 3 else "good")
        with fake:
            self.refused("forecast hour 3 (hour 3: the file received is not good: no wind)", self.load, "rap",
                         [1, 2, 3, 4], self.dir)
        self.assertEqual([c["fxx"] for c in calls].count(3), 2)
        self.assertEqual(sorted(os.listdir(self.dir)), ["rap_20251231T18Z_f00%d.grib2" % n for n in (1, 2, 4)])

    def test_missing_hours_are_all_named(self):
        calls, fake = self.herbie(lambda fxx: fxx not in (4, 5) and "good")
        with fake:
            self.refused("forecast hour 4, 5 (hour 4: not in the archives); NBM is not hourly", self.load, "nbm",
                         [1, 2, 3, 4, 5, 6])
        calls, fake = self.herbie(lambda fxx: None)
        with fake:
            self.refused("2 November 2026", self.load, "nam", [1, 2, 3])
        self.assertEqual(len(calls), 1)                 # the first hour is asked for alone

    def test_a_failed_connection(self):
        def broken(fxx):
            raise OSError("no route")
        _, fake = self.herbie(broken)
        with fake, self.assertRaises(LibraryError) as got:
            self.load("gfs", [6])
        self.assertTrue(str(got.exception).endswith("(hour 6: OSError: no route)"))        # not GFS's hours

    def test_no_answer(self):
        go = threading.Event()
        self.addCleanup(go.set)
        calls, fake = self.herbie(lambda fxx: "good" if fxx == 1 else go.wait(20) and None)
        with fake, mock.patch.object(nwp, "WAIT", 0.3):
            self.refused("forecast hour 2, 3, 4, 5, 6, 7 (hour 2: no answer in 0.3 s)", self.load, "hrrr",
                         [1, 2, 3, 4, 5, 6, 7])
        go.set()
        for t in threading.enumerate():
            if t.daemon and t is not threading.current_thread():
                t.join(5)
        self.assertEqual(len(calls), 5)                 # four at a time, and none after the time is over

    def test_without_the_packages(self):
        with mock.patch.dict(sys.modules, {"herbie": None}):
            self.refused("pip install herbie-data eccodes", self.load, "gfs", [6])


def hour_of(site, lat, lon, wind, lead=6):
    """An nwp.Hour whose wind has the components wind(x, y) along the case's axes at the points lat, lon."""
    f = site.frame
    east, north = geo.latlon_to_utm(lat, lon, f.zone, f.south)[:2]
    u, v = wind(east - f.origin[0], north - f.origin[1])
    a = np.radians(stations.grid_convergence(lat, lon, f.zone))
    return nwp.Hour(lead, CYCLE + datetime.timedelta(hours=lead), lat, lon, u * np.cos(a) + v * np.sin(a),
                    -u * np.sin(a) + v * np.cos(a))


class SiteTests(Case):
    def test_points_inside_a_domain(self):
        site = forecast.Site(self.library())
        lat, lon = grid(*CENTER)
        points = site.points(hour_of(site, lat, lon, lambda x, y: (3.0 + x / 4000.0, -2.0 + y / 5000.0)))
        want = []
        e0, n0, zone, south = geo.latlon_to_utm(*CENTER)
        for la, lo in zip(lat.ravel(), lon.ravel()):
            e, n = (float(a) for a in geo.latlon_to_utm(la, lo, zone, south)[:2])
            if -6000.0 <= e - e0 <= 6000.0 and -5000.0 <= n - n0 <= 5000.0:
                want.append((e - e0, n - n0))
        self.assertEqual(len(points), len(want))
        self.assertGreater(len(points), 9)
        for p, (x, y) in zip(points, want):
            for got, value in ((p.x, x), (p.y, y), (p.u, 3.0 + x / 4000.0), (p.v, -2.0 + y / 5000.0)):
                self.assertAlmostEqual(got, value, places=6)
            for half in p.half:
                self.assertAlmostEqual(half, 1500.0, delta=8.0)            # the projections' scales, within 0.5 %
            self.assertEqual(p.height, 10.0)

    def test_true_north(self):
        site = forecast.Site(self.library())
        lat, lon = grid(*CENTER)
        hour = nwp.Hour(1, CYCLE, lat, lon, 0 * lat, 0 * lat - 10.0)               # from true north
        gamma = math.degrees(math.atan(math.tan(math.radians(1.8)) * math.sin(math.radians(39.9))))
        for p in site.points(hour):                    # grid north lies gamma east of true north: from -gamma
            self.assertAlmostEqual(math.degrees(math.atan2(-p.u, -p.v)), -gamma, delta=0.06)

    def test_points_without_a_wind(self):
        site = forecast.Site(self.library())
        lat, lon = grid(*CENTER)
        hour = hour_of(site, lat, lon, lambda x, y: (0 * x + 3.0, 0 * x))
        every = site.points(hour)
        hour.u[7, 7] = np.nan
        self.assertEqual(len(site.points(hour)), len(every) - 1)
        hour.u[:] = np.nan
        self.refused("forecast hour 6: the model has no wind inside", site.points, hour)

    def test_a_domain_between_the_points(self):
        site = forecast.Site(self.library())
        # a turned grid of 28 km by 21 km; the domain's centre at every quarter around the nearest point
        step = 0.25 * np.arange(-3, 4)
        for dlat, dlon in ((0.1, 0.09), (0.1, -0.09), (-0.1, 0.09), (-0.1, -0.09), (0.11, 0.02)):
            lat, lon = np.meshgrid(CENTER[0] + dlat - step, CENTER[1] + dlon + step, indexing="ij")
            hour = hour_of(site, lat, lon, lambda x, y: (3.0 + x / 9000.0, -2.0 + x / 8000.0 - y / 7000.0))
            east, north = geo.latlon_to_utm(lat, lon, site.frame.zone)[:2]
            x, y = east - site.frame.origin[0], north - site.frame.origin[1]
            around = [min((tuple(k) for k in np.argwhere(((x > 0.0) == a) & ((y > 0.0) == b))),
                          key=lambda k: math.hypot(x[k], y[k])) for a in (True, False) for b in (True, False)]
            for k in np.ndindex(lat.shape):              # only the four points around the centre count
                if k not in around:
                    hour.u[k] = np.nan
            (p,) = site.points(hour)
            self.assertAlmostEqual(p.u, 3.0, delta=0.01)
            self.assertAlmostEqual(p.v, -2.0, delta=0.01)
            self.assertEqual((p.x, p.y), (0.0, 0.0))
            self.assertAlmostEqual(p.half[0], 0.125 * 111320.0 * math.cos(math.radians(CENTER[0])), delta=60.0)
            self.assertAlmostEqual(p.half[1], 0.125 * 111035.0, delta=60.0)
        hour.v[:] = np.nan
        self.refused("no wind around the domain", site.points, hour)

    def test_few_points_inside(self):
        # one, two or three points inside: the wind at the centre, whichever points happen to lie inside
        x, y = -1500.0 + 300.0 * np.arange(11), -1500.0 + 300.0 * np.arange(11)
        site = forecast.Site(self.library(x=x, y=y))
        seen = set()
        for shift in np.linspace(-0.5, 0.5, 8):
            x0, y0 = lambert(CENTER[0], CENTER[1], 38.5, -97.5)
            k = 3000.0 * (np.arange(9) - 4 + shift)
            lat, lon = unlambert(*np.meshgrid(x0 + k, y0 + 0.6 * k), 38.5, -97.5)
            hour = hour_of(site, lat, lon, lambda x, y: (3.0 + x / 1500.0, -2.0 + y / 1500.0))
            east, north = geo.latlon_to_utm(lat, lon, site.frame.zone)[:2]
            seen.add(int(((abs(east - site.frame.origin[0]) <= 1500.0)
                          & (abs(north - site.frame.origin[1]) <= 1500.0)).sum()))
            (p,) = site.points(hour)
            self.assertAlmostEqual(p.u, 3.0, delta=0.01)
            self.assertAlmostEqual(p.v, -2.0, delta=0.01)
        self.assertTrue(seen >= {1, 2}, seen)

    def test_the_mean_over_a_cell(self):
        lib = self.library()
        site = forecast.Site(lib)
        points = [forecast.Point("a", 730.0, -410.0, 10.0, 1.0, 0.0, (1500.0, 1400.0)),
                  forecast.Point("b", -5900.0, 4800.0, 10.0, 1.0, 0.0, (1500.0, 1500.0)),      # cut by the edges
                  forecast.Point("c", 260.0, 240.0, 10.0, 1.0, 0.0, (10.0, 10.0))]             # below a column
        winds = site.unit_winds(points)
        for at, s in zip(winds.at, winds.sectors):
            w = lib.wind(s["direction"], 1.0, 10.0)
            for n, p in enumerate(points[:2]):
                got = [(w["u"][i, j], w["v"][i, j]) for i, x in enumerate(lib.x) for j, y in enumerate(lib.y)
                       if abs(x - p.x) <= p.half[0] and abs(y - p.y) <= p.half[1]]
                np.testing.assert_allclose(at[n], np.mean(got, axis=0), rtol=1e-12)
            np.testing.assert_allclose(at[2], [w[f][13, 10] for f in ("u", "v")], rtol=1e-12)      # x 500, y 0: no
        self.assertIs(site.unit_winds(points), winds)
        self.assertIsNot(site.unit_winds(points[:2]), winds)

    def test_refused_libraries(self):
        self.refused("domain.center_lat_lon", forecast.Site, self.library("a", center=None))
        with mock.patch.object(base, "HEIGHTS", [6.096, 20.0]):
            self.refused("10 m; the library holds 6.096, 20 m", forecast.Site, self.library("b"))
        self.refused("neutral library only", forecast.Site,
                     self.library("c", resolved={"atmosphere": {"theta": "solved"}}))
        self.refused("no sector of the library reached", forecast.Site,
                     self.library("d", directions=[0.0, 90.0], unconverged=(0.0, 90.0)))


def cell_mean(lib, direction, speed):
    """wind(x, y) for hour_of: the library's wind at 10 m as means over the points' own cells, by plain loops."""
    w = lib.wind(direction, speed, 10.0)

    def wind(x, y):
        out = np.full((2,) + x.shape, 1.0)
        (xj, xi), (yj, yi) = np.gradient(x), np.gradient(y)
        for at in np.ndindex(x.shape):
            i = np.abs(lib.x - x[at]) <= 0.5 * math.hypot(xi[at], yi[at])
            j = np.abs(lib.y - y[at]) <= 0.5 * math.hypot(xj[at], yj[at])
            if i.any() and j.any():
                out[(slice(None),) + at] = [w[f][i][:, j].mean() for f in ("u", "v")]
        return out
    return wind


class FitTests(Case):
    def test_known_winds_come_back(self):
        lib = self.library()
        site = forecast.Site(lib)
        lat, lon = grid(*CENTER)
        known = [(90.0, 7.0), (355.0, 4.0), (62.5, 12.0), (222.0, 0.8)]
        rows = forecast.fit_hours(site, [hour_of(site, lat, lon, cell_mean(lib, d, s), lead)
                                         for lead, (d, s) in enumerate(known, 3)])
        for lead, (r, (d, s)) in enumerate(zip(rows, known), 3):
            self.assertLess(base.angle(r.fit_direction, d), 1.0e-9)
            self.assertAlmostEqual(r.fit_speed, s, places=9)
            self.assertLess(r.rms, 1.0e-9)
            self.assertEqual((r.lead, r.valid), (lead, CYCLE + datetime.timedelta(hours=lead)))
            self.assertFalse(r.edge)

    def test_model_mean_and_misfit(self):
        site = forecast.Site(self.library(wind=base.uniform, directions=[0.0, 90.0, 180.0, 270.0]))
        lat, lon = grid(*CENTER)
        (r,) = forecast.fit_hours(site, [hour_of(site, lat, lon, lambda x, y: (np.sign(x) * 3.0, 0 * x - 4.0))])
        points = site.points(hour_of(site, lat, lon, lambda x, y: (np.sign(x) * 3.0, 0 * x - 4.0)))
        m = np.mean([p.u for p in points])
        self.assertAlmostEqual(r.mean_speed, 5.0, places=9)
        self.assertAlmostEqual(r.speed, math.hypot(m, 4.0), places=9)
        self.assertAlmostEqual(r.library_speed, math.hypot(m, 4.0), places=9)
        self.assertAlmostEqual(r.direction, math.degrees(math.atan2(-m, 4.0)) % 360.0, places=9)
        self.assertAlmostEqual(r.fit_speed, math.hypot(m, 4.0), delta=0.0006)      # a uniform library: the mean wind
        self.assertAlmostEqual(r.rms, math.sqrt(9.0 - m * m), places=9)
        self.assertEqual(r.points, len(points))

    def test_rounding_and_the_edge(self):
        site = forecast.Site(self.library(wind=base.uniform, directions=[20.125, 60.0, 102.857142857]))
        lat, lon = grid(*CENTER)

        def towards(d, s):
            return lambda x, y: (0 * x - s * math.sin(math.radians(d)), 0 * x - s * math.cos(math.radians(d)))
        rows = forecast.fit_hours(site, [hour_of(site, lat, lon, towards(d, 5.00049)) for d in (10.0, 33.33333,
                                                                                                  102.8556)])
        self.assertEqual(rows[2].fit_direction, 102.857142857)           # 102.86 is past the last sector
        self.assertEqual((rows[0].fit_direction, rows[0].edge), (20.125, True))          # a sector's own stays
        self.assertFalse(rows[1].edge)
        self.assertEqual(rows[1].fit_direction, round(rows[1].fit_direction, 2))
        self.assertEqual(rows[1].fit_speed, 5.0)

    def test_hours_without_a_wind(self):
        site = forecast.Site(self.library(wind=base.uniform, directions=[0.0, 20.0]))
        lat, lon = grid(*CENTER)
        for u, v in ((0.0, 0.0), (0.0, 5.0), (0.0, -4.0e-4)):
            self.refused("forecast hour 6 (2026-01-01T00:00 UTC): the model is calm", forecast.fit_hours, site,
                         [hour_of(site, lat, lon, lambda x, y: (0 * x + u, 0 * x + v))])
        for d, held in ((49.0, True), (51.0, False), (331.0, True), (329.0, False)):         # up to 30 degrees outside
            hour = hour_of(site, lat, lon, lambda x, y: (0 * x - 5.0 * math.sin(math.radians(d)),
                                                         0 * x - 5.0 * math.cos(math.radians(d))))
            if held:
                self.assertTrue(forecast.fit_hours(site, [hour])[0].edge)
            else:
                self.refused("from %g degrees, which the library does not hold" % d, forecast.fit_hours, site, [hour])


class CommandTests(Case):
    KNOWN = [(90.0, 7.0), (355.0, 4.0), (90.0, 7.0)]

    def run_tool(self, *args, hours=None):
        """(status, stdout, stderr, whether the download was asked for)."""
        out, err = io.StringIO(), io.StringIO()
        asked = []

        def load(model, cycle, leads, site, reach, folder):
            asked.append((model, cycle, leads, folder))
            return [hours[lead] for lead in leads]
        with mock.patch.object(nwp, "load", load), \
                contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            status = make_steer_library.main([str(a) for a in args])
        return status, out.getvalue(), err.getvalue(), asked

    def case(self):
        lib = self.library()
        site = forecast.Site(lib)
        lat, lon = grid(*CENTER)
        return lib, os.path.join(self.dir, "case"), \
            {lead: hour_of(site, lat, lon, cell_mean(lib, d, s), lead)
             for lead, (d, s) in zip((10, 13, 16), self.KNOWN)}

    def test_files_of_a_forecast(self):
        lib, case_dir, hours = self.case()
        out, again = os.path.join(self.dir, "out"), os.path.join(self.dir, "again")
        schedule, report = os.path.join(self.dir, "s.txt"), os.path.join(self.dir, "r.csv")
        kept = os.path.join(self.dir, "grib")
        status, text, err, asked = self.run_tool(
            "forecast", case_dir, "--model", "hrrr", "--cycle", "2025-12-31T18", "--hours", 10, 16, 3, "--utc-offset",
            -7, "--grids", out, "--height", 6.096, "--speed-units", "mph", "--cloud-cover", 30, "--schedule", schedule,
            "--report", report, "--grib-dir", kept, hours=hours)
        self.assertEqual((status, err), (0, ""))
        self.assertEqual(asked, [("hrrr", CYCLE, [10, 13, 16], kept)])
        got = read_atm(os.path.join(out, "hilly_hrrr_20251231T18Z_6p096m_agl.atm"))
        self.assertEqual((got["keyword"], got["units"]), ("WINDS_AND_CLOUDS", "ENGLISH"))
        self.assertEqual([r[:4] for r in got["rows"]], [(12, 31, 21, 0), (1, 1, 0, 0), (1, 1, 3, 0)])     # local time
        with open(report) as fh:
            rows = list(csv.DictReader(fh))
        self.assertEqual([r["valid_utc"] for r in rows], ["2026-01-01T04:00", "2026-01-01T07:00", "2026-01-01T10:00"])
        self.assertEqual([r["local_time"] for r in rows], ["2025-12-31T21:00", "2026-01-01T00:00", "2026-01-01T03:00"])
        self.assertEqual([r["forecast_hour"] for r in rows], ["10", "13", "16"])
        for r, a, (d, s) in zip(rows, got["rows"], self.KNOWN):
            self.assertLess(base.angle(float(r["direction"]), d), 1.0e-9)
            self.assertAlmostEqual(float(r["speed"]), s, places=9)
            self.assertLess(float(r["rms_misfit"]), 1.0e-9)
            w = lib.wind(float(r["direction"]), float(r["speed"]), 6.096)
            speed = np.loadtxt(os.path.join(out, a[4]), skiprows=6)
            np.testing.assert_allclose(speed, np.hypot(w["u"], w["v"]).T[::-1] / 0.44704, rtol=1e-7)
        self.assertEqual(got["rows"][0][4:], got["rows"][2][4:])            # a wind that comes back is written once
        with open(schedule) as fh:
            self.assertIn("reference point, 6.096 m above the ground\n", fh.read())
        # the schedule gives atm the same files
        status = self.run_tool("atm", case_dir, "--height", 6.096, "--schedule", schedule, "--grids", again,
                               "--speed-units", "mph", "--cloud-cover", 30, "--prefix",
                               "hilly_hrrr_20251231T18Z_6p096m_agl")[0]
        self.assertEqual((status, sorted(os.listdir(again))), (0, sorted(os.listdir(out))))
        for name in os.listdir(out):
            with open(os.path.join(out, name), "rb") as a, open(os.path.join(again, name), "rb") as b:
                self.assertEqual(a.read(), b.read(), name)

    def test_the_printed_table(self):
        _, case_dir, hours = self.case()
        status, text, _, asked = self.run_tool("forecast", case_dir, "--model", "rap", "--cycle", "2025-12-31T21:00",
                                               "--hours", 13, "--utc-offset", 5.75, hours=hours)
        self.assertEqual(status, 0)
        self.assertIn("2026-01-01T12:45   13", text)
        self.assertNotIn("wrote", text)
        self.assertNotIn("one point", text)
        self.assertNotIn("at the edge", text)
        self.assertIsNone(asked[0][3])                                      # the model's files are not kept

    def test_notes(self):
        self.library("few", wind=base.uniform, directions=[70.0, 120.0, 160.0], unconverged=(160.0,),
                     resolved={"wind": {"drive": "geostrophic_wind"}})
        step = 0.25 * np.arange(-3, 4)
        lat, lon = np.meshgrid(CENTER[0] + 0.1 - step, CENTER[1] + 0.1 + step, indexing="ij")
        hour = nwp.Hour(6, CYCLE, lat, lon, 0 * lat, 0 * lat - 5.0)
        hour = hour._replace(u=0 * lat - 5.0)
        status, text, _, _ = self.run_tool("forecast", os.path.join(self.dir, "few"), "--model", "gfs", "--cycle",
                                           "2025-12-31T18", "--hours", 6, "--utc-offset", 0, hours={6: hour})
        self.assertEqual(status, 0)
        for note in ("one point does not test", "hour 6: the direction is at the edge", "verdict: 160 degrees",
                     "drive: geostrophic_wind"):
            self.assertIn(note, text)

    def test_refused_options(self):
        _, case_dir, hours = self.case()
        out = os.path.join(self.dir, "out")
        good = {"--model": "hrrr", "--cycle": "2025-12-31T18", "--hours": "10", "--utc-offset": "-7"}
        atm = {"--grids": out, "--height": "10", "--speed-units": "kph"}
        file = os.path.join(self.dir, "file")
        with open(file, "w") as fh:
            fh.write("kept")
        same = os.path.join(self.dir, "same")
        shut, blank, closed = (os.path.join(self.dir, n) for n in ("shut", "blank", "closed"))
        os.mkdir(shut)
        for path in (blank, closed):
            with open(path, "w"):
                pass
        os.chmod(closed, 0o444)
        os.chmod(shut, 0o555)
        self.addCleanup(os.chmod, shut, 0o755)
        locked = (("--report", {"--report": os.path.join(shut, "r.csv")}), ("--schedule", {"--schedule": closed}),
                  ("--grids", dict(atm, **{"--grids": shut})))
        if os.access(shut, os.W_OK):                    # root, or a system where the folder stays open
            locked = ()
        for option, change in locked + (("--cycle", {"--cycle": "yesterday"}), ("--hours", {"--hours": "49"}),
                               ("--utc-offset", {"--utc-offset": "-12.25"}),
                               ("--utc-offset", {"--utc-offset": "14.25"}),
                               ("--utc-offset", {"--utc-offset": "5.8"}), ("--utc-offset", {"--utc-offset": "nan"}),
                               ("--height", {"--height": "10"}), ("--speed-units", {"--speed-units": "kph"}),
                               ("--prefix", {"--prefix": "a"}), ("--prj", {"--prj": file}),
                               ("--cloud-cover", {"--cloud-cover": "3"}), ("--grids", {"--grids": out}),
                               ("--height", dict(atm, **{"--height": "6.096"})),
                               ("--cloud-cover", dict(atm, **{"--cloud-cover": "101"})),
                               ("--prj", dict(atm, **{"--prj": out + "none"})),
                               ("--prefix", dict(atm, **{"--prefix": "a/b"})),
                               ("--grids", dict(atm, **{"--grids": file})),
                               ("--grib-dir", {"--grib-dir": file}), ("--report", {"--report": self.dir}),
                               ("--report", {"--report": " "}), ("--schedule", {"--schedule": ""}),
                               ("--grib-dir", {"--grib-dir": ""}), ("--grids", dict(atm, **{"--grids": ""})),
                               ("--prefix", dict(atm, **{"--prefix": ""})), ("--prj", dict(atm, **{"--prj": ""})),
                               ("--prj", dict(atm, **{"--prj": blank})),
                               ("--schedule", {"--schedule": os.path.join(self.dir, "no", "s.txt")}),
                               ("--report, --schedule", {"--report": same, "--schedule": same})):
            with self.subTest(option=option, change=change):
                args = [w for pair in dict(good, **change).items() for w in pair]
                status, _, err, asked = self.run_tool("forecast", case_dir, *args, hours=hours)
                self.assertEqual((status, asked), (2, []))
                self.assertIn("make_steer_library.py: " + option, err)
        self.assertFalse(os.path.exists(out) or os.path.exists(same))
        for option in good:
            args = [w for k, a in good.items() if k != option for w in (k, a)]
            if option != "--model":                                             # wrf needs no cycle and no hours
                status, _, err, asked = self.run_tool("forecast", case_dir, *args)
                self.assertEqual((status, asked), (2, []))
                self.assertIn("--utc-offset, --time-zone: give one of the two" if option == "--utc-offset" else
                              "make_steer_library.py: %s: needed with --model hrrr" % option, err)
                continue
            with self.assertRaises(SystemExit):
                self.run_tool("forecast", case_dir, *args)

    def test_nothing_is_written_when_an_hour_fails(self):
        _, case_dir, hours = self.case()
        hours[13].u[:], hours[13].v[:] = 0.0, 0.0
        out, schedule = os.path.join(self.dir, "out"), os.path.join(self.dir, "s.txt")
        status, _, err, _ = self.run_tool("forecast", case_dir, "--model", "hrrr", "--cycle", "2025-12-31T18",
                                          "--hours", 10, 16, 3, "--utc-offset", -7, "--grids", out, "--height", 10,
                                          "--speed-units", "kph", "--schedule", schedule, hours=hours)
        self.assertEqual(status, 2)
        self.assertIn("forecast hour 13", err)
        self.assertFalse(os.path.exists(out) or os.path.exists(schedule))


# The wind of testdata/nwp/<model>.grib2 at points [j, i] (NBM also in a row stored from east to west):
# latitude, longitude, u, v towards true east and north,
# from the models' full files (cycle 2025-10-14 12 UTC, forecast hour 6).
REAL = {"hrrr": ((0, 1, 45.9837, -120.2500, 0.107, -6.573), (8, 7, 46.2302, -120.1009, 2.125, -1.812)),
        "rap": ((0, 1, 45.6848, -120.4824, -4.102, -0.057), (5, 4, 46.3039, -120.1534, -0.090, -1.774)),
        "nam": ((0, 1, 45.9836, -120.2507, 0.009, -5.108), (8, 7, 46.2301, -120.1015, 1.931, -1.418)),
        "gfs": ((0, 1, 47.0000, -120.7500, -1.666, 0.367), (5, 4, 45.7500, -120.0000, -2.366, -1.073)),
        "nbm": ((0, 1, 46.0349, -120.2354, 0.000, -6.000), (8, 7, 46.2250, -120.1002, 1.400, -2.425),
                (5, 2, 46.1430, -120.2337, 0.764, -4.333))}


@unittest.skipUnless(ECCODES, "eccodes is not installed")
class GribTests(Case):
    CYCLE = datetime.datetime(2025, 10, 14, 12)

    def path(self, model):
        return os.path.join(HERE, "testdata", "nwp", model + ".grib2")

    def test_real_fields(self):
        for model, points in REAL.items():
            with self.subTest(model):
                lat, lon, u, v, valid = nwp.wind_of(nwp.messages(self.path(model)), model)
                self.assertEqual(valid, datetime.datetime(2025, 10, 14, 18))
                for j, i, *want in points:
                    got = (lat[j, i], nwp.wrap(lon[j, i]), u[j, i], v[j, i])
                    np.testing.assert_allclose(got, want, atol=6e-4)

    def test_the_wrong_hour(self):
        nwp.read_hour(self.path("hrrr"), "hrrr", self.CYCLE, 6, (46.2, -120.1), 3000.0)
        self.refused("not 7 h after", nwp.read_hour, self.path("hrrr"), "hrrr", self.CYCLE, 7, (46.2, -120.1), 3000.0)

    def test_two_fields_in_one_message(self):
        for model in ("rap", "nam"):                    # as in the archives; eccodes gives the first alone if not told
            eccodes.codes_grib_multi_support_off()
            with open(self.path(model), "rb") as fh:
                self.assertEqual(fh.read().count(b"GRIB"), 1)
            self.assertEqual([f["shortName"] for f in nwp.messages(self.path(model))], ["10u", "10v"])

    def test_a_damaged_file(self):
        with open(self.path("hrrr"), "rb") as fh:
            data = fh.read()
        cut = os.path.join(self.dir, "cut.grib2")
        with open(cut, "wb") as fh:
            fh.write(data[:800])
        empty = os.path.join(self.dir, "empty.grib2")
        with open(empty, "wb"):
            pass
        for path in (cut, empty):
            with self.assertRaises(nwp.BadFile):
                nwp.read_hour(path, "hrrr", self.CYCLE, 6, (46.2, -120.1), 3000.0)

    def test_every_model_drives_a_library(self):
        lib = self.library(center=(46.2, -120.1), wind=base.uniform,
                           directions=[5.0 * n for n in range(72)])
        site = forecast.Site(lib)
        e0, n0, zone, south = geo.latlon_to_utm(46.2, -120.1)
        for model in REAL:
            with self.subTest(model):
                hour = nwp.read_hour(self.path(model), model, self.CYCLE, 6, site.site, site.reach)
                (r,) = forecast.fit_hours(site, [hour])
                lat, lon = nwp.wind_of(nwp.messages(self.path(model)), model)[:2]
                east, north = geo.latlon_to_utm(lat, lon, zone, south)[:2]
                inside = int(((np.abs(east - e0) <= 6000.0) & (np.abs(north - n0) <= 5000.0)).sum())
                self.assertEqual(r.points, {"rap": 1, "gfs": 1}.get(model, inside))
                self.assertGreater(r.points, 0 if model in ("rap", "gfs") else 9)
                self.assertAlmostEqual(r.fit_speed, r.speed, delta=0.001)          # a uniform library: the mean wind
                self.assertLess(base.angle(r.fit_direction, r.direction), 0.02)


if __name__ == "__main__":
    unittest.main()
