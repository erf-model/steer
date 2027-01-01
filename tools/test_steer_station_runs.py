"""Tests of tools/steer_library/station_runs.py and tools/make_station_run.py (CTest steer_station_runs_selftest). No solver
run: a stand-in reads the wind of the deck or of the rasters and writes the plotfile of a wind with a known answer to it.

    - the height step and the spreading against values worked by hand (StartTests)
    - the case folders: one wind gives the deck of make_steer_case.py for that wind, byte for byte; the rasters; and what is
      refused before a folder is written (WriteTests)
    - the next driving wind against closed forms and a search over every angle (NextTests)
    - matching: stations sampled from a known run give back its driving wind, for one wind and for a spread wind; stations held
      out, runs already made, a run that fails, the limit on the runs, and the command (MatchTests)

    cd tools && python3 -m unittest -v test_steer_station_runs
"""
import contextlib
import csv
import io
import json
import math
import os
import shutil
import sys
import tempfile
import unittest
from unittest import mock

import numpy as np
import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import make_station_run  # noqa: E402
import test_steer_library as runs  # noqa: E402
from steer_case import build, resume, validate  # noqa: E402
from steer_library import LibraryError, grids, station_runs, stations  # noqa: E402
from steer_window import console  # noqa: E402

NX, NY = 16, 16
LO = (-400.0, -400.0)
CASE = {"case": {"name": "t"}, "domain": {"half_width": 400.0, "top": 400.0},
        "mesh": {"cell_size": 50.0, "layers": 10, "first_layer": 4.0}, "wind": {"height": 10.0},
        "surface": {"roughness": 0.03}, "solver": {"max_iterations": 50}}


def towards(speed, direction):
    """u + i v of a wind from a direction."""
    return speed * complex(math.cos(math.radians(270.0 - direction)), math.sin(math.radians(270.0 - direction)))


def wind_from(z):
    return abs(z), float(grids.direction_from(z.real, z.imag))


def raster(path):
    """(field [x, y], x, y)."""
    return grids.read_grid(path)[1:]


def known(x, y, direction, bend=1.0):
    """The stand-in's wind at 10 m over the driving wind, for a driving wind from ``direction``: faster over the middle, by a share that
    changes with the direction, and turned the more the farther from it. bend = 0: a flat site."""
    near = np.exp(-(x ** 2 + y ** 2) / 250.0 ** 2)
    a = math.radians(direction)
    return (1.0 + bend * near * (0.4 + 0.3 * math.sin(2.0 * a))
            * np.exp(1j * bend * (0.15 * np.sin(a + x / 300.0) + 0.1 * np.cos(a) * y / 300.0)))


class Solver:
    """Runs a step: the wind of its deck (one wind) or its rasters, times ``known``; linear in the height above the ground."""

    def __init__(self, bend=1.0, status="steady"):
        self.bend, self.status, self.made = bend, status, []

    def field(self, case_dir):
        x, y = (LO[d] + 50.0 * (np.arange(n) + 0.5) for d, n in ((0, NX), (1, NY)))
        x, y = np.meshgrid(x, y, indexing="ij")
        deck = os.path.join(case_dir, "inputs")
        if not os.path.isdir(os.path.join(case_dir, "wind_grid")):
            with open(deck) as fh:
                key = dict(ln.split("#")[0].split("=") for ln in fh if "=" in ln.split("#")[0])
                key = {k.strip(): v.strip() for k, v in key.items()}
            speed = float(key["bc.inflow_ustar"]) / 0.41 * math.log(10.03 / 0.03)
            direction = 270.0 - float(key.get("bc.inflow_direction", 0.0))
            drive = towards(speed, direction) * np.ones_like(x)
        else:
            with open(os.path.join(case_dir, "case_resolved.yaml")) as fh:
                wind = yaml.safe_load(fh)["wind"]
            speed, gx, gy = raster(wind["speed_grid"])
            i, j = np.searchsorted(gx, x[:, 0] - 1.0), np.searchsorted(gy, y[0] - 1.0)
            angle = np.radians(270.0 - raster(wind["direction_grid"])[0])
            drive = (speed * np.exp(1j * angle))[np.ix_(i, j)]
            direction = wind_from(complex(drive.mean()))[1]
        return drive * known(x, y, direction, self.bend)

    def __call__(self, case_dir, steps):
        self.made.append(os.path.basename(case_dir))
        w = self.field(case_dir)
        with mock.patch.multiple(runs, LO=LO):
            z_nodes, _, _, agl = runs.mesh(sloped=False, nx=NX, ny=NY)
            w = w[:, :, None] * agl / 10.0
            boxes = [((0, 0, 0), (6, NY - 1, 4)), ((7, 0, 0), (NX - 1, NY - 1, 4))]
            runs.write_plotfile(os.path.join(case_dir, "plt00010"), w.real, w.imag, 0 * agl, 0 * agl + 1, z_nodes, boxes)
        runs.write_log(case_dir, self.status)
        run = {"dir": ".", "column": False, "wind_grid": os.path.isdir(os.path.join(case_dir, "wind_grid")), "patches": []}
        assert [s["wind_grid"] for s in steps] == [run["wind_grid"]]
        with open(os.path.join(case_dir, resume.RECORD), "wb") as fh:
            fh.write(resume.record_bytes(case_dir, run, ()))
        return True


# cell centres, so that sampling adds nothing to the closed forms; name: (x, y)
PLACES = {"a": (-25.0, 25.0), "b": (-275.0, -175.0), "c": (225.0, 175.0), "d": (75.0, -225.0)}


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

    def case(self, name="t.yaml", **sections):
        case = {k: dict(v) for k, v in CASE.items()}
        for k, v in sections.items():
            case[k] = dict(case.get(k, {}), **v) if isinstance(v, dict) else v
        with open(self.path(name), "w") as fh:
            yaml.safe_dump(case, fh)
        return self.path(name)

    def reports(self, winds, height=10.0, places=PLACES):
        """Reports without a time: {name: u + i v}."""
        out = []
        for name, z in winds.items():
            speed, direction = wind_from(z) if z else (0.0, 0.0)
            h = height[name] if isinstance(height, dict) else height
            out.append(stations.Report(name, None, None, None, places[name][0], places[name][1], h, speed, direction))
        return out

    def write(self, winds, height=10.0, places=PLACES, case=None, **options):
        return station_runs.write(case or self.case(), self.reports(winds, height, places), **options)

    def sampled(self, drive, bend=1.0):
        """The winds a run driven by one wind has at PLACES."""
        direction = wind_from(drive)[1]
        return {n: complex(drive * known(x, y, direction, bend)) for n, (x, y) in PLACES.items()}

    def record(self, folder):
        with open(os.path.join(folder, station_runs.INDEX)) as fh:
            return json.load(fh)


class StartTests(Dir):
    def test_the_height_step(self):
        """ln(10.1 / 0.1) / ln(2.1 / 0.1) = 4.6151205 / 3.0445224; 5^0.14 = 1.2527252; 5^0.2 = 1.3797297."""
        ratio = station_runs.profile_ratio
        self.assertAlmostEqual(ratio("log_law", 2.0, 10.0, 0.1), 1.5158766, places=6)
        self.assertAlmostEqual(ratio("power_law", 2.0, 10.0, 0.1), 1.2527252, places=6)
        self.assertAlmostEqual(ratio("power_law", 2.0, 10.0, 0.1, 0.2), 1.3797297, places=6)

    def test_the_weights(self):
        """At 100 and 300 m from two sites: weights 9 and 1 for the power 2, 3 and 1 for the power 1."""
        x, y, w = [0.0, 400.0], [0.0, 0.0], [10.0, 20.0j]
        for power, want in ((2.0, 9.0 + 2.0j), (1.0, 7.5 + 5.0j)):
            self.assertAlmostEqual(complex(station_runs.spread(np.array([100.0]), np.array([0.0]), x, y, w, power)[0]), want,
                                   places=12)
        for power in (0.1, 2.0):                         # at a site its own wind, also with weights that fall off slowly
            got = station_runs.spread(np.array([0.0, 400.0]), np.zeros(2), x, y, w, power)
            np.testing.assert_allclose(got, w, atol=1e-12)
        got = station_runs.spread(np.array([1.0e4]), np.array([3.0]), x, y, w, 10.0)
        self.assertTrue(np.isfinite(got).all())

    def test_a_mast_is_one_site(self):
        x, y, w = station_runs.sites([0.0, 0.5, 300.0], [0.0, 0.0, 0.0], [8.0, 10.0, 3.0j])
        np.testing.assert_array_equal(x, [0.0, 300.0])
        np.testing.assert_array_equal(w, [9.0, 3.0j])

    def test_the_start_of_a_mast_and_a_station(self):
        """8 m/s and 10 m/s on one mast, 5 m/s at another site, all from the west: the mean is (9 + 5) / 2."""
        places = {"a": (0.0, 0.0), "b": (0.4, 0.0), "c": (200.0, 0.0)}
        got = self.write({"a": 8.0 + 0j, "b": 10.0 + 0j, "c": 5.0 + 0j}, places=places, drive="one")
        self.assertEqual((got.step["speed"], got.step["direction"]), (7.0, 270.0))


class WriteTests(Dir):
    def test_one_wind_is_the_plain_case(self):
        """Stations that report one log-law wind at three heights: the deck of a case with that wind."""
        z0, heights = 0.03, {"a": 10.0, "b": 6.0, "c": 20.0}
        winds = {n: towards(8.0 * math.log((h + z0) / z0) / math.log((10.0 + z0) / z0), 240.0) for n, h in heights.items()}
        got = self.write(winds, heights, drive="one", out_dir=self.path("out"))
        self.assertEqual((got.step["speed"], got.step["direction"]), (8.0, 240.0))
        case = dict(CASE, case={"name": "step_00", "output_dir": self.path("plain")},
                    wind={"height": 10.0, "speed": 8.0, "direction": 240.0})
        plain = build(*validate(case), base_dir=self.dir)
        with open(os.path.join(plain.case_dir, "inputs")) as a, open(self.path("out", "step_00", "inputs")) as b:
            self.assertEqual(a.read(), b.read())

    def test_the_spread_wind(self):
        """One wind everywhere: uniform rasters over the domain. Two winds: each at its site, and beyond the domain's faces."""
        got = self.write({n: towards(8.0, 240.0) for n in PLACES})
        self.assertEqual(got.folder, self.path("t_stations"))
        speed, angle = (raster(os.path.join(got.folder, "winds", "step_00_%s.asc" % n)) for n in ("speed", "direction"))
        values, x, y = speed
        np.testing.assert_allclose(values, 8.0, rtol=1e-8)
        np.testing.assert_allclose(angle[0], 240.0, rtol=1e-8)
        self.assertLessEqual(x[0], -400.0)
        self.assertGreaterEqual(x[-1], 400.0)
        self.assertGreaterEqual(y[-1], 400.0)
        winds = {"a": towards(8.0, 240.0), "b": towards(4.0, 280.0)}
        got = self.write(winds, places={"a": (0.0, 0.0), "b": (200.0, 100.0)}, overwrite=True)
        values, x, y = raster(os.path.join(got.folder, "winds", "step_00_speed.asc"))
        for (px, py), want in (((0.0, 0.0), 8.0), ((200.0, 100.0), 4.0)):
            self.assertAlmostEqual(values[int(np.argmin(abs(x - px))), int(np.argmin(abs(y - py)))], want, places=6)

    def test_the_power_reaches_the_rasters(self):
        winds, places = {"a": 10.0 + 0j, "b": 20.0 + 0j}, {"a": (-200.0, 0.0), "b": (200.0, 0.0)}
        for power, want in ((2.0, 11.0), (1.0, 12.5)):
            got = self.write(winds, places=places, power=power, overwrite=True)
            values, x, y = raster(os.path.join(got.folder, "winds", "step_00_speed.asc"))
            self.assertAlmostEqual(values[int(np.argmin(abs(x + 100.0))), int(np.argmin(abs(y)))], want, places=6)

    def test_the_height_and_the_held_out_in_the_rasters(self):
        """A log-law wind measured at 6 m gives its 10 m value; a held-out station changes no cell."""
        w6 = 8.0 * math.log(6.03 / 0.03) / math.log(10.03 / 0.03)
        got = self.write({"a": towards(w6, 240.0), "b": towards(20.0, 100.0)}, {"a": 6.0, "b": 10.0}, hold_out=["b"])
        speed, angle = (raster(os.path.join(got.folder, "winds", "step_00_%s.asc" % n))[0] for n in ("speed", "direction"))
        np.testing.assert_allclose(speed, 8.0, rtol=1e-8)
        np.testing.assert_allclose(angle, 240.0, rtol=1e-8)

    def test_latitude_and_longitude(self):
        """A station in degrees, west of the zone's meridian: the direction from grid north is the true one less the
        convergence."""
        center = (39.9, -106.8)
        path = self.case(domain={"center_lat_lon": list(center)})
        report = stations.Report("s", None, center[0], center[1], None, None, 10.0, 8.0, 240.0)
        got = station_runs.write(path, [report], drive="one")
        turn = math.degrees(math.atan(math.tan(math.radians(-106.8 + 105.0)) * math.sin(math.radians(39.9))))
        self.assertAlmostEqual(got.step["direction"], 240.0 - turn, delta=0.011)
        row = self.record(got.folder)["stations"][0]
        self.assertLess(math.hypot(row["x"], row["y"]), 0.01)
        self.refused("the case has no domain.center_lat_lon", station_runs.write, self.case(), [report])

    def test_keys_that_are_replaced(self):
        path = self.case(wind={"speed": 3.0, "direction": 10.0, "side_faces": "periodic"})
        got = self.write({"a": 5.0 + 0j}, case=path, drive="one")
        self.assertIn("wind.speed, wind.direction, wind.side_faces of the case file are not used", got.notes[0])
        self.assertEqual(got.step["speed"], 5.0)
        case = {k: v for k, v in CASE.items() if k != "wind"}
        with open(self.path("no_wind.yaml"), "w") as fh:
            yaml.safe_dump(case, fh)
        got = self.write({"a": 5.0 + 0j}, case=self.path("no_wind.yaml"), drive="one", overwrite=True)
        self.assertEqual(self.record(got.folder)["height"], 10.0)

    def test_refused_cases(self):
        wind = {"a": 5.0 + 0j}
        for text, sections in (
                ("wind.speed_grid: the stations give the wind", {"wind": {"speed_grid": "a.asc"}}),
                ("wind.height_above = vegetation", {"wind": {"height_above": "vegetation"}}),
                ("nests: not with weather stations", {"nests": [{"name": "p", "half_width": 100.0}]}),
                ("terrain.smooth_retries: not with weather stations", {"terrain": {"smooth_retries": 1}}),
                ("slope_wind: not with", {"slope_wind": {"time": "2026-08-14T12:00"}}),
                ("steer_inputs.terrain.representation = hybrid", {"steer_inputs": {"terrain.representation": "hybrid"}}),
                ("steer_inputs.bc.inflow_direction = 0", {"steer_inputs": {"bc.inflow_direction": 0}}),
                ("steer_inputs.forcing.gravity = 9.81", {"steer_inputs": {"forcing.gravity": 9.81}}),
                ("steer_inputs.mesh.dz0 = 40", {"steer_inputs": {"mesh.dz0": 40}}),
                ("steer_inputs.abl.theta = frozen", {"steer_inputs": {"abl.theta": "frozen"}}),
                ("steer_inputs.bc.inflow_z0 = 1", {"gust_inputs": {"bc.inflow_z0": 1}}),
                ("stability: not with", {"stability": {"time": "2026-08-14T02:00"}}),
                ("slope_wind: must be a section", {"slope_wind": 5}),
                ("stability: must be a section", {"stability": 5}),
                ("atmosphere.theta = capped: not with", {"atmosphere": {"theta": "capped", "lapse_rate": 0.003}}),
                ("wind.drive = geostrophic_column", {"wind": {"drive": "geostrophic_column"}, "atmosphere": {"latitude": 40.0}}),
                ("wind.profile = low_level_jet", {"wind": {"profile": "low_level_jet"}})):
            for drive in station_runs.DRIVES:
                with self.subTest(text=text, drive=drive):
                    self.refused(text, self.write, wind, case=self.case(**sections), drive=drive)
        self.assertEqual(os.listdir(self.dir), ["t.yaml"])

    def test_refused_stations(self):
        west = {"a": 5.0 + 0j, "b": 4.0 + 0j}
        for text, options in (
                ("--drive: 'two'", dict(drive="two")), ("--distance-power: 0", dict(power=0.0)),
                ("--distance-power: 10.1", dict(power=10.1)), ("--distance-power: nan", dict(power=math.nan)),
                ("--hold-out: no station 'x'", dict(hold_out=["x"])),
                ("--hold-out: station a is given twice", dict(hold_out=["a", "a"])),
                ("no station left to start from", dict(hold_out=["a", "b"])),
                ("station a measures at 1.9 m, below the first cell centre there (2 m", dict(height=1.9))):
            with self.subTest(text=text):
                self.refused(text, self.write, west, **options)
        self.refused("every station is calm", self.write, {"a": 0j, "b": 0j})
        self.refused("the stations' winds cancel", self.write, {"a": 5.0 + 0j, "b": -4.5 + 0j}, drive="one")
        far = dict(PLACES, b=(390.0, 0.0))               # in the domain, past the last column's centre
        self.refused("--hold-out: station b has no wind to compare: outside the domain", self.write, west, places=far,
                     hold_out=["b"])
        self.assertEqual(os.listdir(self.dir), ["t.yaml"])
        got = self.write(west, places=far)
        self.assertEqual(got.left_out, [("b", "outside the domain")])
        self.refused("is there and not empty", self.write, west)
        self.refused("is a file, not a folder", self.write, west, out_dir=self.path("t.yaml"))

    def test_the_last_centre(self):
        """Ten uniform layers under 400 m: the last centre is at 380 m."""
        path = self.case(mesh={"first_layer": 40.0})
        self.write({"a": 5.0 + 0j}, 380.0, case=path, drive="one")
        self.refused("above the last cell centre there (380 m", self.write, {"a": 5.0 + 0j}, 380.1, case=path, drive="one",
                     overwrite=True)
        self.refused("(2 m above the ground)", self.write, {"a": 5.0 + 0j}, 1.99, drive="one", overwrite=True)

    def test_a_small_domain(self):
        """A domain within 180 m of its centre: the rasters are in metres, not degrees."""
        path = self.case(domain={"half_width": 80.0}, mesh={"cell_size": 10.0})
        got = self.write({"a": towards(8.0, 240.0)}, places={"a": (5.0, 5.0)}, case=path)
        self.assertEqual(got.step["factor"], 1.0)

    def test_the_first_centre_over_high_ground(self):
        """Over ground at 100 m under a 400 m top the layers are a quarter thinner: 1.5 m, not 2 m. Another smoothing has
        other centres: they are not checked, and a note says so."""
        with open(self.path("high.asc"), "w") as fh:
            fh.write("ncols 30\nnrows 30\nxllcorner -750\nyllcorner -750\ncellsize 50\nNODATA_value -9999\n")
            fh.write("\n".join([" ".join(["100"] * 30)] * 30) + "\n")
        path = self.case(terrain={"file": "high.asc", "zero_level": 0.0})
        self.write({"a": 5.0 + 0j}, 1.6, case=path, drive="one")
        self.refused("(1.5 m above the ground)", self.write, {"a": 5.0 + 0j}, 1.4, case=path, drive="one", overwrite=True)
        path = self.case(terrain={"file": "high.asc", "zero_level": 0.0, "smoothing": "stf"})
        got = self.write({"a": 5.0 + 0j}, 1.4, case=path, drive="one", overwrite=True)
        self.assertTrue(any("terrain.smoothing = stf" in n for n in got.notes))


class NextTests(unittest.TestCase):
    def test_a_flat_site_needs_one_run(self):
        g = np.array([1.0, 0.8 * np.exp(0.2j), 1.3])
        made = [(1.0, 0.0, 7.0 * g)]
        factor, turn = station_runs.next_drive(made, 7.0 * 1.25 * np.exp(-1j * math.radians(33.0)) * g)
        self.assertAlmostEqual(factor, 1.25, places=9)
        self.assertAlmostEqual(turn, 33.0, places=9)            # clockwise: a wind from 240 becomes one from 273

    def test_a_gain_linear_in_the_turn(self):
        """Two runs fix it; the third is where the measured winds were made, inside and outside the two."""
        g0, dg = np.array([1.0 + 0.1j, 0.7, 1.4 - 0.2j]), np.array([0.010, -0.004j, 0.006 + 0.003j])

        def winds(c, t):
            return c * np.exp(-1j * math.radians(t)) * (g0 + t * dg) * 6.0
        for want in ((1.2, 7.0), (0.7, -9.0), (1.0, 24.0)):
            made = [(1.0, 0.0, winds(1.0, 0.0)), (1.1, 12.0, winds(1.1, 12.0))]
            for order in (made, made[::-1]):
                got = station_runs.next_drive(order, winds(*want))
                np.testing.assert_allclose(got, want, atol=1e-6)
        # a run far off does not enter, wherever it stands in the list: its gain is not on the line through the nearest two
        far, one, two = (1.0, 60.0, 0.3 * winds(1.0, 60.0)), (1.0, 0.0, winds(1.0, 0.0)), (1.1, 12.0, winds(1.1, 12.0))
        for made in ([one, far, two], [far, one, two], [two, one, far]):
            np.testing.assert_allclose(station_runs.next_drive(made, winds(1.2, 7.0)), (1.2, 7.0), atol=1e-6)

    def test_two_runs_close_together(self):
        """Half a degree apart, with gains that differ by the solver's scatter: the slope is followed for 5 degrees, not 30."""
        made = [(1.0, 0.0, np.array([1.0, 1.0 + 0j])), (1.0, 0.5, np.exp(-1j * math.radians(0.5)) * np.array([0.98, 1.01]))]
        turn = station_runs.next_drive(made, np.exp(-1j * math.radians(25.0)) * np.array([1.0, 1.0]))[1]
        self.assertLessEqual(abs(turn), 5.51)

    def test_a_repeated_run_that_is_not_the_closest(self):
        """The next wind is a run already made: settled when that run is about as close as the closest one, else halfway back."""
        o = np.array([1.0 + 0j, 1.0 + 0j]) * 10.0
        record = dict(stations=[dict(u=z.real, v=z.imag, use=True) for z in o])
        for rms, want in ((1.05, (2.0, 10.0, True)), (1.2, (math.sqrt(2.0), 5.0, False))):   # 1 % of 10 m/s is as close
            steps = [station_runs.Step("a", 1.0, 0.0, o, 1.0, math.nan), station_runs.Step("b", 2.0, 10.0, o, rms, math.nan)]
            with mock.patch.object(station_runs, "next_drive", lambda *_: (2.0, 10.0)):
                self.assertEqual(station_runs._matching(record, steps), want)

    def test_no_backward_wind(self):
        """100 degrees off: the largest turn, 90, with cos 10 of the speed; not 80 the other way with a factor of -1."""
        factor, turn = station_runs.next_drive([(1.0, 0.0, np.array([1.0 + 0j]))], np.array([np.exp(-1j * math.radians(100.0))]))
        self.assertAlmostEqual(turn, 90.0, places=9)
        self.assertAlmostEqual(factor, math.cos(math.radians(10.0)), places=9)

    def test_settled(self):
        """Within 0.5 degrees and 0.5 % of one run, not of two different ones."""
        made = [(1.0, 0.0, None), (2.0, 10.0, None)]
        for want, factor, turn in ((True, 1.004, 0.4), (True, 1.996, 9.6), (False, 1.0, 0.6), (False, 1.006, 0.0),
                                   (False, 1.0, 10.0), (False, 2.0, 0.0)):
            with self.subTest(factor=factor, turn=turn):
                self.assertEqual(bool(station_runs._near(made, factor, turn)), want)

    def test_the_least_misfit(self):
        """Stations that no wind fits: against a search over angles and factors."""
        o, z = np.array([5.0 + 1.0j, 2.0 - 3.0j, 4.0j]), np.array([4.0 + 0j, 5.0 + 2.0j, 3.0 + 3.0j])
        factor, turn = station_runs.next_drive([(2.0, 10.0, z)], o)
        t, c = np.meshgrid(np.arange(-80.0, 100.0, 0.25), np.arange(0.02, 4.0, 0.02))
        w = c[..., None] / 2.0 * np.exp(-1j * np.radians(t - 10.0))[..., None] * z
        sq = (np.abs(w - o) ** 2).sum(axis=2)
        n = np.unravel_index(np.argmin(sq), sq.shape)
        self.assertAlmostEqual(turn, t[n], delta=0.3)
        self.assertAlmostEqual(factor, c[n], delta=0.03)

    def test_refused(self):
        with self.assertRaisesRegex(LibraryError, "calm at every station"):
            station_runs.next_drive([(1.0, 0.0, np.zeros(2))], np.ones(2))
        with self.assertRaisesRegex(LibraryError, "no turn of the driving wind up to 90 degrees"):
            station_runs.next_drive([(1.0, 0.0, np.array([1.0 + 0j]))], np.array([-1.0 + 0j]))


class MatchTests(Dir):
    def test_the_known_wind_comes_back(self):
        """Stations sampled from a run driven by 9 m/s from 205 degrees, whose first mean is another wind."""
        winds = self.sampled(towards(9.0, 205.0), 3.0)
        winds["b"] *= 0.6                                              # at 6 m: the stand-in is linear in the height
        got = self.write(winds, dict(dict.fromkeys(PLACES, 10.0), b=6.0), drive="one")
        start = got.step
        self.assertGreater(abs(start["speed"] - 9.0) + abs(start["direction"] - 205.0), 3.0)
        solver = Solver(3.0)
        done = station_runs.match(got.folder, solver)
        self.assertTrue(done.settled)
        self.assertEqual(len(done.steps), 3)
        last = self.record(got.folder)["steps"][int(done.best.folder[-2:])]
        self.assertAlmostEqual(last["speed"], 9.0, delta=0.05)
        self.assertAlmostEqual(last["direction"], 205.0, delta=0.5)
        self.assertLess(done.best.rms, 0.05)
        first = self.sampled(towards(start["speed"], start["direction"]), 3.0)
        first["b"] *= 0.6
        self.assertAlmostEqual(done.steps[0].rms, math.sqrt(sum(abs(first[n] - winds[n]) ** 2 for n in PLACES) / 4.0), places=4)
        self.assertEqual(solver.made, ["step_%02d" % n for n in range(len(done.steps))])
        again = station_runs.match(got.folder, solver)                 # every run is there: none is made again
        self.assertEqual((len(solver.made), again.best.folder), (len(done.steps), done.best.folder))

    def test_a_spread_wind(self):
        """Over a flat site the start is already closest at each of two far stations; a site that turns the wind everywhere is
        matched by a factor and a turn."""
        winds = {"b": towards(8.0, 240.0), "c": towards(6.0, 255.0)}
        got = self.write(winds)
        done = station_runs.match(got.folder, Solver(bend=0.0))
        self.assertTrue(done.settled)
        self.assertEqual(len(done.steps), 1)
        self.assertLess(done.best.rms, 0.05)

        class Turned(Solver):
            def field(self, case_dir):
                return 0.8 * np.exp(-1j * math.radians(20.0)) * super().field(case_dir)
        got = self.write(winds, out_dir=self.path("turned"))
        done = station_runs.match(got.folder, Turned(bend=0.0))
        self.assertTrue(done.settled)
        self.assertEqual(len(done.steps), 2)
        self.assertAlmostEqual(done.best.factor, 1.25, delta=0.01)
        self.assertAlmostEqual(done.best.turn, -20.0, delta=0.3)
        self.assertLess(done.best.rms, 0.05)

    def test_held_out(self):
        """A held-out station with a wrong wind changes neither the start nor the match; its misfit is given apart."""
        winds = self.sampled(towards(9.0, 205.0))
        plain = self.write({n: z for n, z in winds.items() if n != "d"}, drive="one", out_dir=self.path("p"))
        held = self.write(dict(winds, d=winds["d"] + 3.0), drive="one", out_dir=self.path("h"), hold_out=["d"])
        self.assertEqual(held.step["speed"], plain.step["speed"])
        a, b = (station_runs.match(w.folder, Solver()) for w in (plain, held))
        self.assertEqual([(s.factor, s.turn, s.rms) for s in a.steps], [(s.factor, s.turn, s.rms) for s in b.steps])
        self.assertAlmostEqual(b.best.held_rms, 3.0, delta=0.1)
        self.assertTrue(math.isnan(a.best.held_rms))
        rows = {r[0]: r for r in station_runs.table(b.record, b.best)}
        self.assertEqual([rows[n][1] for n in "abcd"], ["used"] * 3 + ["held out"])
        self.assertAlmostEqual(rows["d"][-1], b.best.held_rms, places=9)
        self.assertAlmostEqual(rows["a"][5], abs(winds["a"]), places=9)

    def test_the_limit_and_the_closest_run(self):
        got = self.write(self.sampled(towards(9.0, 205.0), 3.0), drive="one")
        for limit in (1, 2):
            done = station_runs.match(got.folder, Solver(3.0), limit)
            self.assertEqual((done.settled, len(done.steps)), (False, limit))
            self.assertEqual(sorted(n for n in os.listdir(got.folder) if n.startswith("step")),
                             ["step_%02d" % n for n in range(limit)])
        self.assertEqual(done.best.rms, min(s.rms for s in done.steps))
        for bad in (0, 21, 2.0, True):
            self.refused("--max-runs", station_runs.match, got.folder, Solver(), bad)

    def test_written_for_a_queue(self):
        """--no-run: a step is written, run elsewhere, and matching goes on from it."""
        got = self.write(self.sampled(towards(9.0, 205.0)), drive="one")
        done = station_runs.match(got.folder, None)
        self.assertIn("step_00: not run yet", done.waiting)
        Solver()(os.path.join(got.folder, "step_00"), [dict(wind_grid=False)])
        done = station_runs.match(got.folder, None)
        self.assertIn("step_01: not run yet", done.waiting)
        self.assertEqual(len(done.steps), 1)
        self.assertTrue(os.path.isfile(os.path.join(got.folder, "step_01", "run.sh")))
        got = station_runs.compare(got.folder)
        self.assertEqual((len(got.steps), got.waiting[:7]), (1, "step_01"))

    def test_a_waiting_step_counts(self):
        """--max-runs holds for a step that is written and not run."""
        got = self.write(self.sampled(towards(9.0, 205.0), 3.0), drive="one")
        solver = Solver(3.0)
        solver(os.path.join(got.folder, "step_00"), [dict(wind_grid=False)])
        station_runs.match(got.folder, None)
        done = station_runs.match(got.folder, solver, 1)
        self.assertEqual((done.settled, len(done.steps), solver.made), (False, 1, ["step_00"]))

    def test_arguments_of_run_sh(self):
        """An argument that can change the wind is refused; one of AMReX is not."""
        got = self.write(self.sampled(towards(9.0, 205.0)), drive="one")
        Solver()(os.path.join(got.folder, "step_00"), [dict(wind_grid=False)])
        path = os.path.join(got.folder, "step_00", resume.RECORD)
        with open(path, "rb") as fh:
            ran = fh.read().rstrip(b"\n")
        for words, text in ((b" amrex.v=1", None), (b" amrex.v=1 turb.kappa=0.5", "run with turb.kappa=0.5")):
            with open(path, "wb") as fh:
                fh.write(ran + words + b"\n")
            if text is None:
                station_runs.compare(got.folder)
            else:
                self.refused(text, station_runs.compare, got.folder)

    def test_damaged_files(self):
        got = self.write({"a": 5.0 + 0j}, drive="one")
        good = self.record(got.folder)
        path = os.path.join(got.folder, station_runs.INDEX)
        for spoil in (lambda d: d.pop("one"), lambda d: d["steps"][0].pop("factor"), lambda d: d["stations"][0].pop("u"),
                      lambda d: d.update(stations=[]), lambda d: d.update(steps=[]), lambda d: d.update(drive="two")):
            record = json.loads(json.dumps(good))
            spoil(record)
            with open(path, "w") as fh:
                json.dump(record, fh)
            self.refused("not a file of make_station_run.py", station_runs.compare, got.folder)
        with open(path, "w") as fh:
            json.dump(good, fh)
        with open(os.path.join(got.folder, station_runs.CASE), "w") as fh:
            fh.write("wind: [\n")
        self.refused("case.yaml: not a file of make_station_run.py", station_runs.match, got.folder, None)

    def test_runs_that_do_not_count(self):
        got = self.write(self.sampled(towards(9.0, 205.0)), drive="one")
        self.refused("step_00: the run did not end well", station_runs.match, got.folder, lambda *_: False)
        self.refused("step_00: not steady after 10 iterations", station_runs.match, got.folder, Solver(status="not steady"))
        self.refused("step_00: not steady after 10 iterations", station_runs.compare, got.folder)
        Solver()(os.path.join(got.folder, "step_00"), [dict(wind_grid=False)])
        station_runs.compare(got.folder)
        with open(os.path.join(got.folder, "step_00", "inputs"), "a") as fh:
            fh.write("# changed\n")
        self.refused("written again since it was run", station_runs.compare, got.folder)
        self.refused("make_station_run.py write makes it", station_runs.compare, self.dir)

    def test_a_station_between_columns(self):
        """A field linear in x, y and the height is sampled exactly; only the four columns around the station have to reach
        its height."""
        x, y = np.arange(4) * 50.0, np.arange(3) * 50.0
        agl = np.broadcast_to(np.array([2.0, 8.0, 20.0]), (4, 3, 3)).copy()
        u = 2.0 + 0.01 * x[:, None, None] - 0.02 * y[None, :, None] + 0.1 * agl
        agl[0, 0] += 50.0
        got = station_runs.at_station(x, y, u, 2.0 * u, agl, dict(station="s", x=70.0, y=60.0, height=6.0))
        self.assertAlmostEqual(got, (2.0 + 0.7 - 1.2 + 0.6) * (1.0 + 2.0j), places=12)
        self.refused("station s: 60 m is above the last cell centre", station_runs.at_station, x, y, u, u, agl,
                     dict(station="s", x=70.0, y=60.0, height=60.0))
        self.refused("outside the run's columns", station_runs.at_station, x, y, u, u, agl,
                     dict(station="s", x=151.0, y=60.0, height=6.0))

    def command(self, *args):
        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            code = make_station_run.main([str(a) for a in args])
        return code, out.getvalue(), err.getvalue()

    def test_the_command(self):
        """Reports in knots an hour apart, through write, match and compare."""
        with open(self.path("s.csv"), "w") as fh:
            fh.write("station,time,x,y,height,speed,direction\n")
            for n, z in self.sampled(towards(9.0, 205.0)).items():
                speed, direction = wind_from(z)
                for time, share in (("20:30", 0.9), ("21:30", 1.1)):
                    fh.write("%s,2026-08-14T%s,%g,%g,10,%.9f,%.9f\n" % ((n, time) + PLACES[n]
                                                                 + (share * speed / stations.UNITS["kts"], direction)))
        case, out = self.case(run={"executable": sys.executable}), self.path("out")
        good = ("write", case, "--stations", self.path("s.csv"), "--drive", "one", "--out", out)
        for text, args in (("--station-time: needed", good), ("--max-gap: only used with", good + ("--max-gap", 30)),
                           ("--distance-power: only used with --drive spread", good + ("--distance-power", 1)),
                           ("--out: empty", good[:-1] + (" ",))):
            code, _, err = self.command(*args)
            self.assertEqual(code, 2)
            self.assertIn(text, err)
        timed = good + ("--station-time", "2026-08-14T21:00", "--station-units", "kts", "--hold-out", "d")
        code, _, err = self.command(*timed, "--max-gap", 59)
        self.assertEqual(code, 2)
        self.assertIn("the reports either side of the time are 60 minutes apart", err)
        code, text, err = self.command(*timed)
        self.assertEqual((code, err), (0, ""))
        self.assertEqual(self.record(out)["time"], "2026-08-14T21:00")
        for row in self.record(out)["stations"]:
            z = self.sampled(towards(9.0, 205.0))[row["station"]]
            self.assertAlmostEqual(abs(complex(row["u"], row["v"]) - z), 0.0, places=7)
        solver, seen = Solver(), []

        def run(case_dir, steps, steer, ranks, *_):
            seen.append((steer, ranks))
            return solver(case_dir, steps)
        with mock.patch.object(console, "run", run):
            code, text, _ = self.command("match", out, "--max-runs", 1)
            self.assertEqual(code, 1)
            self.assertIn("not settled after 1 runs", text)
            code, text, _ = self.command("match", out, "--report", self.path("r.csv"))
        self.assertEqual(code, 0)
        self.assertEqual(seen[0], (os.path.abspath(sys.executable), 1))
        self.assertIn("match: settled after", text)
        self.assertIn("held out", text)
        self.assertNotIn("every station was used", text)
        with open(self.path("r.csv"), newline="") as fh:
            rows = list(csv.DictReader(fh))
        self.assertEqual([r["station"] for r in rows], list(PLACES))
        self.assertLess(max(float(r["misfit"]) for r in rows), 0.1)
        code, again, _ = self.command("compare", out)
        self.assertEqual(code, 0)
        self.assertEqual(again.count("; rms misfit"), text.count("; rms misfit"))
        shutil.rmtree(os.path.join(out, "step_00"))
        code, text, _ = self.command("match", out, "--no-run")
        self.assertEqual(code, 1)
        self.assertIn("then match again", text)
        code, _, err = self.command("compare", self.path("nowhere"))
        self.assertEqual(code, 2)
        self.assertIn("make_station_run.py compare: ", err)

    def test_no_solver(self):
        got = self.write({"a": 5.0 + 0j}, case=self.case(run={"executable": "./no_steer"}), drive="one")
        code, _, err = self.command("match", got.folder)
        self.assertEqual(code, 2)
        self.assertIn("run.executable = ./no_steer is not a file", err)


if __name__ == "__main__":
    unittest.main()
