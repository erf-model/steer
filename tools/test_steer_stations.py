"""Tests of tools/steer_library/stations.py and the fit command of tools/make_steer_library.py (CTest
steer_stations_selftest).

The libraries are written by hand (index.json, grid.npz, one .npz per sector), with winds that vary over the
domain and with the direction, so the wind at a station is known for any direction and speed.

    - stations sampled from the library at a known wind, on and between its sectors and across north, give the
      wind back (KnownWindTests)
    - with scattered reports the fit equals a brute-force search, and the speed its closed form (LeastSquaresTests)
    - reading, time interpolation, map position and true north by hand-worked numbers (ReportTests, PlaceTests)
    - the command writes what query writes for the fitted wind (CommandTests)

    cd tools && python3 -m unittest -v test_steer_stations
"""
import contextlib
import csv
import datetime
import io
import json
import math
import os
import sys
import tempfile
import unittest

import numpy as np
import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import make_steer_library  # noqa: E402
from steer_case import geo  # noqa: E402
from steer_library import Library, LibraryError, index, stations  # noqa: E402

X = -1000.0 + 100.0 * np.arange(21)
Y = -800.0 + 100.0 * np.arange(17)
HEIGHTS = [6.096, 10.0]
DIRECTIONS = [0.0, 20.0, 50.0, 90.0, 130.0, 170.0, 200.0, 240.0, 270.0, 300.0, 340.0]      # uneven, across north
SITES = [("A", -730.0, 410.0, 10.0), ("B", 512.0, -333.0, 6.096), ("C", 88.0, 640.0, 10.0),
         ("D", 905.0, 71.0, 6.096), ("E", -250.0, -590.0, 10.0)]
CENTER = (39.9, -103.2)       # 1.8 degrees east of zone 13's meridian: grid north is 1.155 degrees off true north


def towards(direction):
    a = math.radians(direction)
    return np.array([-math.sin(a), -math.cos(a)])


def hilly(d, x, y, n):
    """The unit wind of the sector from d at height number n: speed and turning vary over the domain and with d."""
    speed = (1.0 + 0.1 * n) * (1.0 + 0.3 * np.sin(x / 400.0 + math.radians(d)) + 0.2 * np.cos(y / 300.0))
    turn = 15.0 * np.sin(y / 500.0 + 2.0 * math.radians(d))
    a = np.radians(d + turn)
    return -speed * np.sin(a), -speed * np.cos(a)


def uniform(d, x, y, n):
    e = towards(d)
    return np.full_like(x, e[0]), np.full_like(x, e[1])


def write_library(case_dir, wind=hilly, directions=DIRECTIONS, unconverged=(), center=None, resolved=None,
                  reference=lambda d: d):
    folder = os.path.join(case_dir, index.FOLDER)
    os.makedirs(folder)
    gx, gy = np.meshgrid(X, Y, indexing="ij")
    np.savez(os.path.join(folder, "grid.npz"), x=X, y=Y, ground=np.zeros_like(gx))
    sectors = []
    for d in directions:
        uv = [wind(d, gx, gy, n) for n in range(len(HEIGHTS))]
        u, v = np.array([a for a, _ in uv]), np.array([b for _, b in uv])
        name = "sector_%g.npz" % d
        np.savez(os.path.join(folder, name), u=u, v=v, w=np.zeros_like(u), k=np.full_like(u, 0.02))
        sectors.append(dict(direction=d, folder="dir_%g" % d, file=name, converged=d not in unconverged,
                            status="steady" if d not in unconverged else "not steady",
                            reference_direction=reference(d), reference_speed=1.0))
    with open(os.path.join(folder, index.INDEX), "w") as fh:
        json.dump(dict(format_version=index.FORMAT_VERSION, case="hilly", heights=HEIGHTS, reference_point=[0.0, 0.0],
                       reference_height=HEIGHTS[0], grid="grid.npz", sectors=sectors), fh)
    case = {"case": {"name": "hilly"},
            "domain": dict(center=None, center_lat_lon=center, utm_zone=None, half_width=[1050.0, 850.0], west=None,
                           east=None, south=None, north=None, top=1000.0, origin="center")}
    case.update(resolved or {})
    with open(os.path.join(case_dir, "case_resolved.yaml"), "w") as fh:
        yaml.safe_dump(case, fh)
    return Library(case_dir)


def bilinear(xs, ys, f, x, y):
    i, j = int((x - xs[0]) // 100.0), int((y - ys[0]) // 100.0)
    tx, ty = (x - xs[i]) / 100.0, (y - ys[j]) / 100.0
    return ((1 - tx) * ((1 - ty) * f[i, j] + ty * f[i, j + 1]) + tx * ((1 - ty) * f[i + 1, j] + ty * f[i + 1, j + 1]))


def measured(lib, direction, speed, sites=SITES):
    out = []
    at = {h: lib.wind(direction, speed, h) for h in {s[3] for s in sites}}
    for name, x, y, h in sites:
        w = at[h]
        out.append(stations.Station(name, x, y, h, bilinear(X, Y, w["u"], x, y), bilinear(X, Y, w["v"], x, y)))
    return out


def scattered(sts, rng, size):
    return [s._replace(u=s.u + rng.normal(0.0, size), v=s.v + rng.normal(0.0, size)) for s in sts]


def angle(a, b):
    return abs((a - b + 180.0) % 360.0 - 180.0)


class Folder(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.case = os.path.join(self.tmp.name, "case")

    def file(self, text, name="stations.csv"):
        path = os.path.join(self.tmp.name, name)
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(text)
        return path

    def refused(self, text, call, *args, **kw):
        with self.assertRaises(LibraryError) as caught:
            call(*args, **kw)
        self.assertIn(text, str(caught.exception))


class KnownWindTests(Folder):
    def test_wind_is_recovered(self):
        """On a sector, between two (uneven), and across north; the reference wind turned from the inflow's."""
        lib = write_library(self.case, reference=lambda d: d + 8.0 * math.sin(math.radians(d)))
        for direction in (0.0, 270.0, 7.3, 64.0, 255.5, 339.9, 347.0, 359.6):
            for speed in (0.8, 13.0):
                got = stations.fit(lib, measured(lib, direction, speed))
                self.assertLess(angle(got.direction, direction), 1e-6)
                self.assertAlmostEqual(got.speed, speed, delta=1e-7 * speed)
                self.assertLess(got.rms, 1e-7 * speed)

    def test_two_stations_are_enough_and_one_fits_exactly(self):
        lib = write_library(self.case)
        got = stations.fit(lib, measured(lib, 212.0, 6.0, SITES[:2]))
        self.assertLess(angle(got.direction, 212.0), 1e-6)
        one = measured(lib, 212.0, 6.0, SITES[:1])
        self.assertLess(stations.fit(lib, one).rms, 1e-9)
        self.assertIsNone(stations.leave_one_out(lib, one))

    def test_one_sector_library(self):
        """The direction is the sector's; the speed is A.o / A.A by hand: unit winds (0, -1) at both stations,
        measured (0, -4) and (1, -8): 12 / 2 = 6, misfits (0, -2) and (-1, 2), rms sqrt((4 + 5) / 2)."""
        lib = write_library(self.case, wind=uniform, directions=[0.0])
        got = stations.fit(lib, [stations.Station("a", 0.0, 0.0, 10.0, 0.0, -4.0),
                                 stations.Station("b", 100.0, 0.0, 10.0, 1.0, -8.0)])
        self.assertEqual(got.direction, 0.0)
        self.assertAlmostEqual(got.speed, 6.0, places=12)
        self.assertAlmostEqual(got.rms, math.sqrt(4.5), places=12)
        for u, v in ((0.0, 3.0), (5.0, 3.0e-16), (-5.0, -3.0e-16)):          # against, and across but for round-off
            self.refused("no direction of the library blows along", stations.fit, lib,
                         [stations.Station("a", 0.0, 0.0, 10.0, u, v)])
        self.refused("every station is calm", stations.fit, lib, [stations.Station("a", 0.0, 0.0, 10.0, 0.0, 0.0)])

    def test_unconverged_sector_is_not_used(self):
        """170 is out: a wind from 170 or 150 cannot be had, and the answer never lies between 130 and 200."""
        lib = write_library(self.case, unconverged=(170.0,))
        for d in (150.0, 170.0, 185.0):
            full = write_library(os.path.join(self.tmp.name, "full%g" % d))
            got = stations.fit(lib, measured(full, d, 7.0))
            self.assertFalse(130.0 < got.direction < 200.0, got.direction)
            lib.wind(got.direction, got.speed, 10.0)            # the library gives the answer's wind
        none = write_library(os.path.join(self.tmp.name, "none"), unconverged=DIRECTIONS)
        self.refused("no sector of the library", stations.fit, none, measured(full, 20.0, 5.0))

    def test_wide_gap_is_not_blended(self):
        lib = write_library(self.case, wind=uniform, directions=[0.0, 90.0])
        o = 5.0 * towards(200.0)
        self.refused("no direction", stations.fit, lib, [stations.Station("a", 0.0, 0.0, 10.0, *o)])
        o = 5.0 * towards(120.0)
        sts = [stations.Station("a", 0.0, 0.0, 10.0, *o)]
        got = stations.fit(lib, sts)
        self.assertEqual(got.direction, 90.0)
        self.assertTrue(stations.at_edge(stations.Winds(lib, sts), got))          # nothing beyond 90
        self.assertFalse(stations.at_edge(stations.Winds(lib, sts), got._replace(direction=45.0)))
        ring = write_library(os.path.join(self.tmp.name, "ring"), wind=uniform)
        self.assertFalse(stations.at_edge(stations.Winds(ring, sts), got))
        lib = write_library(os.path.join(self.tmp.name, "wide"), wind=uniform, directions=[0.0, 200.0])
        o = 5.0 * towards(280.0)             # 200 to 0 is 160 degrees; 0 to 200 holds the same winds at 100
        self.assertAlmostEqual(stations.fit(lib, [stations.Station("a", 0.0, 0.0, 10.0, *o)]).direction, 280.0)


class LeastSquaresTests(Folder):
    def test_against_brute_force(self):
        """Scattered reports: no direction (every 0.05 degree) with its best speed, nor a speed 0.1 % off, is
        closer than the fit, and the scan's best is the fit's to its step."""
        lib = write_library(self.case)
        rng = np.random.default_rng(4)
        unit = {}
        scan = np.arange(0.0, 360.0, 0.05)
        for n, d in enumerate(scan):
            unit[n] = np.array([[s.u, s.v] for s in measured(lib, d, 1.0)])
        every = np.array([unit[n] for n in range(len(scan))])
        inside = 0
        for d in (33.0, 118.0, 226.0, 352.0):
            sts = scattered(measured(lib, d, 8.0), rng, 1.5)
            o = np.array([[s.u, s.v] for s in sts])
            speed = np.maximum((every * o).sum(axis=(1, 2)) / (every ** 2).sum(axis=(1, 2)), 0.0)
            rms = np.sqrt(((speed[:, None, None] * every - o) ** 2).sum(axis=(1, 2)) / len(o))
            got = stations.fit(lib, sts)
            best = int(np.argmin(rms))
            self.assertLessEqual(got.rms, rms[best] + 1e-12)
            self.assertAlmostEqual(got.rms, rms[best], delta=1e-4)
            self.assertLess(angle(got.direction, scan[best]), 0.06)
            self.assertAlmostEqual(got.speed, speed[best], delta=0.02)
            again = np.array([[s.u, s.v] for s in measured(lib, got.direction, got.speed)])
            np.testing.assert_allclose(np.column_stack([got.u, got.v]), again, atol=1e-10)
            self.assertAlmostEqual(math.sqrt(((again - o) ** 2).sum() / len(o)), got.rms, places=10)
            inside += min(angle(got.direction, s) for s in DIRECTIONS) > 0.1
        self.assertGreaterEqual(inside, 3)                      # the closed form between sectors was used

    def test_station_left_out(self):
        """One report is wrong by 9 m/s: a fit to the others gives the true wind there; the others' do not."""
        lib = write_library(self.case)
        sts = measured(lib, 64.0, 9.0)
        true = sts[2]
        sts[2] = true._replace(u=true.u + 9.0)
        u, v = stations.leave_one_out(lib, sts)
        self.assertAlmostEqual(u[2], true.u, places=6)
        self.assertAlmostEqual(v[2], true.v, places=6)
        self.assertGreater(math.hypot(u[0] - sts[0].u, v[0] - sts[0].v), 0.1)
        rows = stations.table(sts, stations.fit(lib, sts), (u, v))
        self.assertAlmostEqual(rows[2][-1], 9.0, places=5)
        self.assertLess(rows[2][stations.REPORT_COLUMNS.index("misfit")], 9.0)

    def test_mast_is_left_out_together(self):
        """Two sensors on one mast carry the same 4 m/s error: left out, both give the true wind."""
        lib = write_library(self.case)
        sites = SITES[:3] + [("C2", SITES[2][1] + 0.5, SITES[2][2], 6.096)]
        true = measured(lib, 64.0, 9.0, sites)
        sts = true[:2] + [s._replace(v=s.v + 4.0) for s in true[2:]]
        u, v = stations.leave_one_out(lib, sts)
        for n in (2, 3):
            self.assertAlmostEqual(u[n], true[n].u, places=6)
            self.assertAlmostEqual(v[n], true[n].v, places=6)
        self.assertIsNone(stations.leave_one_out(lib, sts[2:]))

    def test_left_out_without_a_fit(self):
        lib = write_library(self.case)
        sts = measured(lib, 64.0, 9.0, SITES[:2])
        sts[1] = sts[1]._replace(u=0.0, v=0.0)
        u, _ = stations.leave_one_out(lib, sts)                  # the calm alone gives no fit
        self.assertTrue(math.isnan(u[0]) and not math.isnan(u[1]))

    def test_direction_ranges(self):
        """In a uniform wind of 5 m/s the rms at an angle d from the truth is 5 sin d: within 0.25 m/s to 2.866
        degrees. A station whose wind does not change with the direction does not fix it."""
        lib = write_library(self.case, wind=uniform, directions=[float(d) for d in range(0, 360, 10)])
        for d, want in ((95.0, [(93.0, 97.0)]), (359.0, [(357.0, 1.0)])):
            o = 5.0 * towards(d)
            sts = [stations.Station("a", 0.0, 0.0, 10.0, *o), stations.Station("b", 300.0, 0.0, 10.0, *o)]
            self.assertEqual(stations.direction_ranges(lib, sts, stations.fit(lib, sts)), want)
        for d, speed, lo_, hi_ in ((40.8, 20.0, None, 41.0), (40.2, 20.0, 40.0, None), (40.5, 60.0, None, None)):
            o = speed * towards(d)                  # 0.716 and 0.239 degrees: the fit's own direction is in the range
            sts = [stations.Station("a", 0.0, 0.0, 10.0, *o)]
            got = stations.fit(lib, sts)
            self.assertLess(angle(got.direction, d), 0.01)
            self.assertEqual(stations.direction_ranges(lib, sts, got),
                             [(got.direction if lo_ is None else lo_, got.direction if hi_ is None else hi_)])

        def valley(d, x, y, n):
            return uniform(90.0 if d < 180.0 else 270.0, x, y, n)
        lib = write_library(os.path.join(self.tmp.name, "valley"), wind=valley,
                            directions=[float(d) for d in range(0, 360, 10)], reference=lambda d: 0.0)
        sts = [stations.Station("a", 0.0, 0.0, 10.0, -5.0, 0.0)]
        (lo, hi), = stations.direction_ranges(lib, sts, stations.fit(lib, sts))
        self.assertGreaterEqual((hi - lo) % 360.0, 170.0)


HEAD = "station,time,x,y,height,speed,direction\n"


class ReportTests(Folder):
    def read(self, text, units="mps"):
        return stations.read_stations(self.file(text), units)

    def test_columns_and_units(self):
        r, = self.read("# RAWS\nDirection, speed ,height,lon,lat,station\n\n350,10,6.096,-103.2,39.9,KBDU\n", "mph")
        self.assertEqual((r.station, r.lat, r.lon, r.x, r.height, r.direction, r.time),
                         ("KBDU", 39.9, -103.2, None, 6.096, 350.0, None))
        self.assertAlmostEqual(r.speed, 4.4704, places=12)
        for units, value in (("kph", 3.6), ("kts", 3600.0 / 1852.0), ("mps", 1.0)):
            r, = self.read("station,x,y,height,speed,direction\na,0,0,10,%r,0\n" % value, units)
            self.assertAlmostEqual(r.speed, 1.0, places=12)

    def test_spreadsheet_file(self):
        """A byte-order mark, CRLF, empty columns at the end and an empty row."""
        path = os.path.join(self.tmp.name, "excel.csv")
        with open(path, "wb") as fh:
            fh.write(b"\xef\xbb\xbfstation,x,y,height,speed,direction,,\r\na,0,0,10,5,360,,\r\n,,,,,,,\r\nb,1,2,10,0,0,,\r\n")
        self.assertEqual([(r.station, r.speed, r.direction) for r in stations.read_stations(path)],
                         [("a", 5.0, 360.0), ("b", 0.0, 0.0)])
        for raw, message in ((b"station,x\0,y\n", "excel.csv holds a NUL"), ("station,\u00e9".encode("latin-1"), "excel.csv ("),
                             (b"station,x,y,height,speed,direction\na\0,0,0,10,5,0\n", "excel.csv holds a NUL"),
                             (b"station,x," + b"y" * (csv.field_size_limit() + 1), "excel.csv (field larger")):
            with open(path, "wb") as fh:
                fh.write(raw)
            self.refused(message, stations.read_stations, path)

    def test_time_interpolation(self):
        """10 m/s from 270 (u = 10) at 12:00 and 10 m/s from 180 (v = 10) at 13:00: at 12:15 (7.5, 2.5)."""
        text = (HEAD + "a,2021-12-30T13:00,0,0,10,10,180\na,2021-12-30T12:00,0,0,10,10,270\n"
                "a,2021-12-30T12:10,0,0,10,,\na,2021-12-30T15:00,0,0,10,3,0\n")
        reports = self.read(text)
        at = lambda h, m, gap=120.0: stations.at_time(reports, datetime.datetime(2021, 12, 30, h, m), gap)  # noqa: E731
        (_, u, v), = at(12, 15)[0]
        self.assertAlmostEqual(u, 7.5, places=12)
        self.assertAlmostEqual(v, 2.5, places=12)
        (_, u, v), = at(13, 0, 1.0)[0]                                 # a report at the time: no gap
        self.assertAlmostEqual(u, 0.0, places=12)
        self.assertAlmostEqual(v, 10.0, places=12)
        self.assertEqual(len(at(12, 15, 60.0)[0]), 1)
        self.assertIn("60 minutes apart", at(12, 15, 59.0)[1][0][1])
        self.assertIn("at or before", at(11, 59)[1][0][1])
        self.assertIn("at or after", at(15, 1)[1][0][1])
        self.refused("--station-time", stations.at_time, reports)
        for gap in (0.0, -1.0, 1441.0, math.nan):
            self.refused("--max-gap", at, 12, 15, gap)
        turned = self.read(HEAD + "a,2021-12-30T12:00,0,0,10,5,90\na,2021-12-30T13:00,0,0,10,5,270\n")
        (_, u, v), = stations.at_time(turned, datetime.datetime(2021, 12, 30, 12, 30))[0]
        self.assertEqual((u, v), (0.0, 0.0))                           # opposite winds halfway: a calm
        still = self.read("station,x,y,height,speed,direction\na,0,0,10,0,\nb,0,0,10,,\n")
        winds, out = stations.at_time(still)
        self.assertEqual([(w[0].station, abs(w[1]), abs(w[2])) for w in winds], [("a", 0.0, 0.0)])
        self.assertEqual(out, [("b", "no wind reported")])
        self.refused("no time column", stations.at_time, still, datetime.datetime(2021, 12, 30))

    def test_refusals(self):
        plain = "station,x,y,height,speed,direction\n"
        for text, message in (
                ("", "is empty"), (plain, "no reports"),
                ("station,x,y,height,speed\na,0,0,10,1\n", "no column 'direction'"),
                ("station,x,y,height,speed,direction,gust\na,0,0,10,1,0,2\n", "column 'gust'"),
                ("station,x,y,height,speed,direction,x\na,0,0,10,1,0,2\n", "given twice"),
                ("station,x,height,speed,direction\na,0,10,1,0\n", "either as lat and lon"),
                ("station,x,y,lat,lon,height,speed,direction\na,0,0,1,1,10,1,0\n", "either as lat and lon"),
                (plain + "a,0,0,10,1\n", ":2: 5 fields"), (plain + ",0,0,10,1,0\n", ":2: station"),
                (plain + "a,0,0,ten,1,0\n", "height 'ten'"), (plain + "a,0,nan,10,1,0\n", "y 'nan'"),
                (plain + "a,0,0,0,1,0\n", "must be above 0"), (plain + "a,0,0,10,-1,0\n", "outside 0 to 150"),
                (plain + "a,0,0,10,151,0\n", "outside 0 to 150"), (plain + "a,0,0,10,,999\n", "outside 0 to 360"),
                (plain + "a,0,0,10,M,0\n", "speed 'M' is not a finite number; leave"),
                (plain + "a,0,0,10,1,0,7\n", ":2: 7 fields"),
                (plain + "a,0,0,10,1,361\n", "outside 0 to 360"), (plain + "a,0,0,10,1,-1\n", "outside 0 to 360"),
                (plain + "a,0,0,10,1,\n", "no direction"), (plain + "a,0,0,10,1,VRB\n", "direction 'VRB'"),
                (plain + "a,0,0,10,1,0\na,0,0,10,1,0\n", ":3: a second report"),
                (plain + "a,0,0,10,1,0\na,0,5,10,1,0\n", ":3: station a has another position"),
                ("station,lat,lon,height,speed,direction\na,-103,39,10,1,0\n", "lat -103"),
                (HEAD + "a,2021-12-30,0,0,10,1,0\n", "YYYY-MM-DDTHH:MM"),
                (HEAD + "a,2021-12-30T12:00Z,0,0,10,1,0\n", "YYYY-MM-DDTHH:MM")):
            self.refused(message, self.read, text)
        self.refused("--station-units", self.read, plain, "knots")
        self.refused("cannot read", stations.read_stations, os.path.join(self.tmp.name, "absent.csv"))


class PlaceTests(Folder):
    def reports(self, text):
        return stations.at_time(stations.read_stations(self.file(text)))[0]

    def test_true_north(self):
        """A step to true north from the station, projected, gives the bearing of true north on the grid; a wind
        from 300 true is from 300 plus that bearing on the grid. Both hemispheres, both sides of the meridian."""
        for n, (lat, lon) in enumerate(((39.9, -103.2), (39.9, -106.9), (-33.0, -103.2))):
            lib = write_library(os.path.join(self.tmp.name, "c%d" % n), center=[lat, lon])
            (st,), out, note = stations.place(lib, self.reports(
                "station,lat,lon,height,speed,direction\na,%r,%r,10,5,300\n" % (lat, lon)))
            self.assertEqual(out, [])
            self.assertIn("true to grid north", note)
            e, no, _, _ = geo.latlon_to_utm(np.array([lat - 0.001, lat + 0.001]), np.array([lon, lon]), 13, lat < 0)
            bearing = math.degrees(math.atan2(e[1] - e[0], no[1] - no[0]))
            self.assertGreater(abs(bearing), 0.9)
            grid = (270.0 - math.degrees(math.atan2(st.v, st.u))) % 360.0
            self.assertLess(angle(grid, 300.0 + bearing), 0.002)
            self.assertAlmostEqual(math.hypot(st.u, st.v), 5.0, places=12)
            self.assertLess(math.hypot(st.x, st.y), 1e-3)
            (same,), _, _ = stations.place(lib, self.reports("station,x,y,height,speed,direction\na,0,0,10,5,300\n"))
            self.assertAlmostEqual(same.u, st.u, places=6)

    def test_position_and_height(self):
        lib = write_library(self.case, center=list(CENTER))
        e0, n0, zone, south = geo.latlon_to_utm(*CENTER)
        lat, lon = geo.utm_to_latlon(e0 + 640.0, n0 - 210.0, zone, south)
        far = "far,%r,%r,10,5,300\nchina,40,100,10,5,300\n" % (CENTER[0] + 0.1, CENTER[1])
        sts, out, _ = stations.place(lib, self.reports(
            "station,lat,lon,height,speed,direction\na,%r,%r,6.1,5,300\n%s" % (float(lat), float(lon), far)))
        self.assertEqual(out, [("far", "outside the domain"), ("china", "outside the domain")])
        self.assertAlmostEqual(sts[0].x, 640.0, places=2)
        self.assertAlmostEqual(sts[0].y, -210.0, places=2)
        self.assertEqual(sts[0].height, 6.096)
        for h in ("6.12", "8", "9.98"):
            self.refused("--heights", stations.place, lib,
                         self.reports("station,x,y,height,speed,direction\na,0,0,%s,5,300\n" % h))

    def test_no_map(self):
        lib = write_library(self.case)
        (st,), _, note = stations.place(lib, self.reports("station,x,y,height,speed,direction\na,0,0,10,5,270\n"))
        self.assertAlmostEqual(st.u, 5.0, places=12)
        self.assertAlmostEqual(st.v, 0.0, places=12)
        self.assertIn("taken from grid north", note)
        self.refused("center_lat_lon", stations.place, lib,
                     self.reports("station,lat,lon,height,speed,direction\na,39.9,-103.2,10,5,270\n"))

    def test_case_must_be_neutral(self):
        for n, theta in enumerate(("capped", "frozen", "surface_flux")):
            lib = write_library(os.path.join(self.tmp.name, theta), resolved={"atmosphere": {"theta": theta}})
            self.refused("atmosphere.theta: " + theta, stations.check_case, lib)
        lib = write_library(self.case, resolved={"atmosphere": {"theta": "neutral"},
                                                 "wind": {"drive": "geostrophic_column"}})
        self.assertIn("near the speed", stations.check_case(lib))
        gry = {"profile": "gryning", "boundary_layer_height": 800.0, "middle_length": "auto"}
        lib2 = write_library(os.path.join(self.tmp.name, "gryning"), resolved={"wind": gry})
        self.assertIn("gryning", stations.check_case(lib2))
        lib2 = write_library(os.path.join(self.tmp.name, "fixed"), resolved={"wind": dict(gry, middle_length=300.0)})
        self.assertIsNone(stations.check_case(lib2))
        lib2 = write_library(os.path.join(self.tmp.name, "deck"), resolved={"steer_inputs": {"abl.theta": "capped"}})
        self.refused("capped", stations.check_case, lib2)
        lib2 = write_library(os.path.join(self.tmp.name, "drive"),
                             resolved={"steer_inputs": {"abl.drive": "geostrophic_inflow"}})
        self.assertIn("geostrophic_inflow", stations.check_case(lib2))
        with open(os.path.join(self.tmp.name, "drive", "case_resolved.yaml"), "wb") as fh:
            fh.write(b"case: \xff\n")
        self.refused("cannot read the case", stations.check_case, lib2)
        os.remove(os.path.join(self.case, "case_resolved.yaml"))
        self.assertIn("not checked", stations.check_case(lib))
        self.assertIsNone(stations.check_case(write_library(os.path.join(self.tmp.name, "plain"))))


class CommandTests(Folder):
    def run_tool(self, *argv):
        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            rc = make_steer_library.main(list(argv))
        return rc, out.getvalue(), err.getvalue()

    def stations_file(self, lib, direction, speed, time="", extra=""):
        """Reports in mph from true north, as a user has them."""
        lines = ["station,%slat,lon,height,speed,direction" % ("time," if time else "")]
        e0, n0, zone, south = geo.latlon_to_utm(*CENTER)
        for s in measured(lib, direction, speed):
            lat, lon = (float(a) for a in geo.utm_to_latlon(e0 + s.x, n0 + s.y, zone, south))
            frm = (270.0 - math.degrees(math.atan2(s.v, s.u)) + stations.grid_convergence(lat, lon, zone)) % 360.0
            lines.append("%s,%s%.9f,%.9f,%g,%.12g,%.12g" % (s.name, time and time + ",", lat, lon, s.height,
                                                             math.hypot(s.u, s.v) / 0.44704, frm))
        return self.file("\n".join(lines) + "\n" + extra)

    def test_fit_writes_what_query_writes(self):
        lib = write_library(self.case, center=list(CENTER))
        path = self.stations_file(lib, 285.0, 9.0, "2021-12-30T18:00", "out,2021-12-30T18:00,41,-103,10,5,0\n")
        d1, d2 = os.path.join(self.tmp.name, "g1"), os.path.join(self.tmp.name, "g2")
        report = os.path.join(self.tmp.name, "report.csv")
        same = ["--height", "6.096", "--speed-units", "mph", "--prefix", "p", "--atm", "--time", "2021-12-30T11:00"]
        rc, out, err = self.run_tool("fit", self.case, "--stations", path, "--station-time", "2021-12-30T18:00",
                                     "--station-units", "mph", "--report", report, "--grids", d1, *same)
        self.assertEqual((rc, err), (0, ""))
        self.assertIn("station out left out: outside the domain", out)
        self.assertIn("5 stations; wind from 285.0000 degrees, 9 m/s", out)
        self.assertIn("rms misfit at sites left out of the fit", out)
        self.assertIn("runs had 1 to 1 m/s", out)
        self.assertNotIn("at the edge", out)
        self.assertEqual(self.run_tool("query", self.case, "--direction", "285", "--speed", "9", "--grids", d2,
                                       *same)[0], 0)
        self.assertEqual(sorted(os.listdir(d1)), sorted(os.listdir(d2)))
        self.assertIn("p.atm", os.listdir(d1))
        with open(os.path.join(d1, "p.atm")) as a, open(os.path.join(d2, "p.atm")) as b:
            text = a.read()
            self.assertEqual(text, b.read())
        self.assertIn("12 30 1100", text)
        for f in ("p_vel.asc", "p_ang.asc"):
            np.testing.assert_allclose(np.loadtxt(os.path.join(d1, f), skiprows=6),
                                       np.loadtxt(os.path.join(d2, f), skiprows=6), atol=1e-5)
        with open(report) as fh:
            rows = list(csv.DictReader(fh))
        self.assertEqual([r["station"] for r in rows], [s[0] for s in SITES])
        for r, s in zip(rows, measured(lib, 285.0, 9.0)):
            self.assertAlmostEqual(float(r["speed"]), math.hypot(s.u, s.v), places=5)
            self.assertAlmostEqual(float(r["fit_speed"]), math.hypot(s.u, s.v), places=5)
            self.assertLess(float(r["misfit"]), 1e-5)
            self.assertLess(float(r["left_out_misfit"]), 1e-4)

    def test_one_station_and_defaults(self):
        write_library(self.case, unconverged=(170.0,))
        path = self.file("station,x,y,height,speed,direction\na,0,0,10,5,250\n")
        rc, out, _ = self.run_tool("fit", self.case, "--stations", path)
        self.assertEqual(rc, 0)
        self.assertIn("does not test the fit", out)
        self.assertNotIn("sites left out of the fit", out)
        self.assertIn("steady verdict: 170 degrees", out)
        part = os.path.join(self.tmp.name, "part")
        write_library(part, wind=uniform, directions=[0.0, 90.0])
        rc, edge, _ = self.run_tool("fit", part, "--stations",
                                    self.file("station,x,y,height,speed,direction\na,0,0,10,5,120\n", "s120.csv"))
        self.assertEqual(rc, 0)
        self.assertIn("90 degrees is at the edge", edge)
        self.assertIn("m, 6.096 m above the ground: u", out)

    def test_refusals(self):
        write_library(self.case)
        path = self.file("station,x,y,height,speed,direction\na,0,0,10,5,250\n")
        timed = self.file(HEAD + "a,2021-12-30T12:00,0,0,10,5,250\n", "timed.csv")
        grids = os.path.join(self.tmp.name, "g")
        for args, message in (
                ([path, "--max-gap", "60"], "--max-gap: only used"), ([path, "--height", "20"], "--height"),
                ([path, "--station-time", "2021-12-30T12:00"], "no time column"), ([timed], "--station-time: needed"),
                ([timed, "--station-time", "noon"], "--station-time"), ([path, "--time", "2021-12-30T12:00"], "--time"),
                ([timed, "--station-time", "2021-12-30T12:00", "--max-gap", "0"], "--max-gap"),
                ([timed, "--station-time", "2021-12-31T12:00"], "no station left"),
                ([path, "--grids", grids, "--report", path], "is the station file"),
                ([path, "--grids", grids, "--report", os.path.join(grids, "r.csv")], "--report"),
                ([path, "--grids", grids, "--report", self.tmp.name], "--report"),
                ([path, "--grids", grids, "--atm"], "--speed-units: mps"),
                ([path, "--grids", grids, "--atm", "--speed-units", "kph"], "--height 10")):
            rc, out, err = self.run_tool("fit", self.case, "--stations", *args)
            self.assertEqual(rc, 2, args)
            self.assertNotIn("rms misfit", out)              # refused before the fit
            self.assertIn(message, err)
            self.assertFalse(os.path.exists(grids))
        stable = os.path.join(self.tmp.name, "stable")
        write_library(stable, resolved={"atmosphere": {"theta": "frozen"}})
        rc, _, err = self.run_tool("fit", stable, "--stations", path)
        self.assertEqual(rc, 2)
        self.assertIn("neutral library only", err)


if __name__ == "__main__":
    unittest.main()
