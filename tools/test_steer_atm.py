"""Tests of tools/steer_library/atm.py and the --atm, --time and --cloud-cover options and the atm command of
tools/make_steer_library.py (CTest steer_atm_selftest).

The library is the hand-written two-sector one of test_steer_ensemble.py, with the heights 6.096 m (20 ft) and
10 m, so the speeds are closed forms. The atmosphere files are compared with their text, written out here from
WindNinja's farsiteAtm.cpp and FlamMap's description of the file, and read back by atm.read_atm, the module's
own reader (keyword, units, 'MM DD HHMM' and two or three grids per line, the grids beside the file with one
header).

    cd tools && python3 -m unittest -v test_steer_atm
"""
import datetime
import os
import sys
import tempfile
import unittest
from unittest import mock

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import test_steer_ensemble as ens  # noqa: E402
from steer_library import Library, LibraryError, atm, grids  # noqa: E402

FEET20 = 6.096
HEIGHTS = [FEET20, 10.0]
MPH, KPH = 3600.0 / 1609.344, 3.6
LEVEL10 = 1.0 + 0.01 * (10.0 - FEET20)      # the fields at 10 m over those at the first height


def text_of(path):
    with open(path, encoding="ascii") as fh:
        return fh.read()


class AtmCase(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.case = os.path.join(self.tmp.name, "case")
        with mock.patch.object(ens, "HEIGHTS", HEIGHTS):
            ens.write_library(self.case, ens.domain(center_lat_lon=[43.40, -113.03]))
        self.out = os.path.join(self.tmp.name, "out")
        gx, gy = np.meshgrid(ens.X, ens.Y, indexing="ij")
        self.f0 = ens.f0(gx, gy)
        self.f90 = ens.f90(gx, gy)
        self.f90[ens.REVERSED] = 0.3

    def tearDown(self):
        self.tmp.cleanup()

    def own_prj(self):
        path = os.path.join(self.tmp.name, "own.prj")
        with open(path, "w") as fh:
            fh.write("PROJCS[own]\n")
        return path

    def schedule(self, text):
        path = os.path.join(self.tmp.name, "schedule.txt")
        with open(path, "w", encoding="utf-8", newline="") as fh:
            fh.write(text)
        return path


class QueryTests(AtmCase):
    def test_current_form_metric(self):
        """km/h at 10 m: WINDS, METRIC, one line with the time and the two grids; the speed grid in km/h."""
        rc, out, err = ens.quiet_main(["query", self.case, "--direction", "0", "--speed", "6", "--height", "10",
                                       "--grids", self.out, "--speed-units", "kph", "--atm",
                                       "--time", "2026-08-04T09:05"])
        self.assertEqual(rc, 0, err)
        stem = "twosector_0deg_6mps_10m_agl"
        self.assertEqual(text_of(os.path.join(self.out, stem + ".atm")),
                         "WINDS\nMETRIC\n08 04 0905 %s_vel.asc %s_ang.asc\n" % (stem, stem))
        self.assertNotIn(stem + "_cld.asc", os.listdir(self.out))
        read = atm.read_atm(os.path.join(self.out, stem + ".atm"))
        self.assertEqual(read["rows"], [(8, 4, 9, 5, stem + "_vel.asc", stem + "_ang.asc", None)])
        _, vel, _, _ = grids.read_grid(os.path.join(self.out, read["rows"][0][4]))
        np.testing.assert_allclose(vel, 6.0 * LEVEL10 * self.f0 * KPH, rtol=1e-8)
        self.assertIn("wrote %s" % os.path.join(self.out, stem + ".atm"), out)

    def test_earlier_form_english_with_clouds(self):
        """mph at 20 ft with a cloud cover: WINDS_AND_CLOUDS, ENGLISH, three grids; no --time: 01 01 1200."""
        rc, out, err = ens.quiet_main(["query", self.case, "--direction", "90", "--speed", "10", "--height",
                                       "6.096", "--grids", self.out, "--speed-units", "mph", "--atm",
                                       "--cloud-cover", "35", "--prj", self.own_prj()])
        self.assertEqual(rc, 0, err)
        stem = "twosector_90deg_10mps_6p096m_agl"
        self.assertEqual(text_of(os.path.join(self.out, stem + ".atm")),
                         "WINDS_AND_CLOUDS\nENGLISH\n01 01 1200 %s_vel.asc %s_ang.asc %s_cld.asc\n"
                         % (stem, stem, stem))
        read = atm.read_atm(os.path.join(self.out, stem + ".atm"))
        self.assertEqual(read["keyword"], "WINDS_AND_CLOUDS")
        self.assertEqual(read["units"], "ENGLISH")
        head_v, vel, _, _ = grids.read_grid(os.path.join(self.out, stem + "_vel.asc"))
        np.testing.assert_allclose(vel, 10.0 * self.f90 * MPH, rtol=1e-8)
        head_c, cld, _, _ = grids.read_grid(os.path.join(self.out, stem + "_cld.asc"))
        self.assertEqual(head_c, head_v)
        np.testing.assert_array_equal(cld, np.full((ens.NX, ens.NY), 35.0))
        self.assertEqual(text_of(os.path.join(self.out, stem + "_cld.prj")), "PROJCS[own]\n")
        self.assertEqual(text_of(os.path.join(self.out, stem + "_vel.prj")), "PROJCS[own]\n")

    def test_cloud_grid_without_atm(self):
        rc, out, err = ens.quiet_main(["query", self.case, "--direction", "0", "--speed", "6", "--height", "10",
                                       "--grids", self.out, "--cloud-cover", "0"])
        self.assertEqual(rc, 0, err)
        names = os.listdir(self.out)
        self.assertIn("twosector_0deg_6mps_10m_agl_cld.asc", names)
        self.assertFalse([n for n in names if n.endswith(".atm")])
        _, cld, _, _ = grids.read_grid(os.path.join(self.out, "twosector_0deg_6mps_10m_agl_cld.asc"))
        np.testing.assert_array_equal(cld, 0.0)

    def test_refusals_write_nothing(self):
        kph10 = ["--height", "10", "--grids", self.out, "--speed-units", "kph"]
        for argv, word in ((["--height", "10", "--grids", self.out, "--atm"], "--speed-units: mps"),
                           (["--height", "6.096", "--grids", self.out, "--speed-units", "kph", "--atm"],
                            "--height: 6.096 m; an .atm file in kph holds the wind at 10 m"),
                           (["--height", "10", "--grids", self.out, "--speed-units", "mph", "--atm"],
                            "--height: 10.0 m; an .atm file in mph holds the wind at 20 ft"),
                           (["--height", "10", "--atm"], "--atm: only used with --grids"),
                           (["--height", "10", "--cloud-cover", "5"], "--cloud-cover: only used with --grids"),
                           (kph10 + ["--time", "2026-08-04T09:05"], "--time: only used with --atm"),
                           (kph10 + ["--atm", "--time", "2026-02-30T10:00"], "--time: '2026-02-30T10:00'"),
                           (kph10 + ["--atm", "--time", "2026-08-04T09:05:30"], "no seconds"),
                           (kph10 + ["--atm", "--time", "08-04T09:05"], "YYYY-MM-DDTHH:MM"),
                           (kph10 + ["--atm", "--cloud-cover", "100.5"], "--cloud-cover: 100.5"),
                           (kph10 + ["--cloud-cover", "-1"], "--cloud-cover: -1.0"),
                           (kph10 + ["--cloud-cover", "nan"], "0 to 100"),
                           (kph10 + ["--atm", "--prefix", "two words"], "white space"),
                           (kph10 + ["--atm", "--prefix", "sub/name"], "holds a folder"),
                           (kph10 + ["--cloud-cover", "5", "--prefix", "vent_\u00e9"], "is not ASCII"),
                           (kph10 + ["--atm", "--time", "2026-8-4T9:05"], "YYYY-MM-DDTHH:MM")):
            npz = os.path.join(self.tmp.name, "fields")
            rc, out, err = ens.quiet_main(["query", self.case, "--direction", "0", "--speed", "6", "--out", npz]
                                          + argv)
            self.assertEqual(rc, 2, argv)
            self.assertIn(word, err, argv)
            self.assertNotIn("wrote", out, argv)
            self.assertFalse(os.path.exists(self.out), argv)
            self.assertFalse(os.path.exists(npz + ".npz"), argv)

    def test_case_name_that_is_not_ascii_needs_a_prefix(self):
        """The default prefix starts with the case's name: refused for an .atm when it is not ASCII."""
        index = os.path.join(self.case, "wind_library", "index.json")
        with open(index) as fh:
            text = fh.read()
        with open(index, "w") as fh:
            fh.write(text.replace('"twosector"', '"vall\\u00e9e"'))
        argv = ["query", self.case, "--direction", "0", "--speed", "6", "--height", "10", "--grids", self.out,
                "--speed-units", "kph", "--atm"]
        rc, out, err = ens.quiet_main(argv)
        self.assertEqual(rc, 2)
        self.assertIn("is not ASCII; give --prefix", err)
        self.assertFalse(os.path.exists(self.out))
        rc, out, err = ens.quiet_main(argv + ["--prefix", "valley"])
        self.assertEqual(rc, 0, err)
        self.assertIn("valley.atm", os.listdir(self.out))

    def test_ensemble_has_no_atm(self):
        with self.assertRaises(SystemExit), mock.patch("sys.stderr"):
            ens.quiet_main(["ensemble", self.case, "--height", "10", "--directions", "0", "--speeds", "5",
                            "--grids", self.out, "--atm"])


class SeriesTests(AtmCase):
    def test_schedule_current_form(self):
        """Four times, three winds (one comes back), across a new year: one line per time in the order given,
        each wind's grids written once; the blended wind's grids are the query's."""
        sched = self.schedule("# time direction speed\n"
                              "2026-12-31T22:00 0 6\n"
                              "2026-12-31T23:30, 90, 10\n"
                              "\n"
                              "2027-01-01T01:00 45 7.5   # a blend\n"
                              "2027-01-01T02:00 360 6\n")
        rc, out, err = ens.quiet_main(["atm", self.case, "--height", "6.096", "--schedule", sched, "--grids",
                                       self.out, "--speed-units", "mph"])
        self.assertEqual(rc, 0, err)
        self.assertIn("atm: 4 lines, 3 winds", out)
        p = "twosector_6p096m_agl"
        a, b, c = p + "_0deg_6mps", p + "_90deg_10mps", p + "_45deg_7p5mps"
        self.assertEqual(text_of(os.path.join(self.out, p + ".atm")),
                         "WINDS\nENGLISH\n"
                         "12 31 2200 %s_vel.asc %s_ang.asc\n"
                         "12 31 2330 %s_vel.asc %s_ang.asc\n"
                         "01 01 0100 %s_vel.asc %s_ang.asc\n"
                         "01 01 0200 %s_vel.asc %s_ang.asc\n" % (a, a, b, b, c, c, a, a))
        self.assertEqual(sorted(n for n in os.listdir(self.out) if n.endswith(".asc")),
                         sorted(s + e for s in (a, b, c) for e in ("_vel.asc", "_ang.asc")))
        self.assertEqual(len(atm.read_atm(os.path.join(self.out, p + ".atm"))["rows"]), 4)
        _, vel, _, _ = grids.read_grid(os.path.join(self.out, a + "_vel.asc"))
        np.testing.assert_allclose(vel, 6.0 * self.f0 * MPH, rtol=1e-8)
        _, vel, _, _ = grids.read_grid(os.path.join(self.out, b + "_vel.asc"))
        np.testing.assert_allclose(vel, 10.0 * self.f90 * MPH, rtol=1e-8)
        w = Library(self.case).wind(45.0, 7.5, FEET20)
        _, vel, _, _ = grids.read_grid(os.path.join(self.out, c + "_vel.asc"))
        np.testing.assert_allclose(vel, np.hypot(w["u"], w["v"]) * MPH, rtol=1e-8)
        _, ang, _, _ = grids.read_grid(os.path.join(self.out, c + "_ang.asc"))
        np.testing.assert_allclose(ang, grids.direction_from(w["u"], w["v"]), rtol=1e-8)

    def test_schedule_with_clouds(self):
        """A cloud cover per line: WINDS_AND_CLOUDS, one cloud grid per cover; --cloud-cover gives one for all."""
        sched = self.schedule("2026-08-04T10:00 0 6 0\n2026-08-04T11:00 0 6 62.5\n2026-08-04T12:00 90 6 0\n")
        rc, out, err = ens.quiet_main(["atm", self.case, "--height", "10", "--schedule", sched, "--grids",
                                       self.out, "--speed-units", "kph", "--prefix", "fire"])
        self.assertEqual(rc, 0, err)
        self.assertEqual(text_of(os.path.join(self.out, "fire.atm")),
                         "WINDS_AND_CLOUDS\nMETRIC\n"
                         "08 04 1000 fire_0deg_6mps_vel.asc fire_0deg_6mps_ang.asc fire_0pct_cld.asc\n"
                         "08 04 1100 fire_0deg_6mps_vel.asc fire_0deg_6mps_ang.asc fire_62p5pct_cld.asc\n"
                         "08 04 1200 fire_90deg_6mps_vel.asc fire_90deg_6mps_ang.asc fire_0pct_cld.asc\n")
        atm.read_atm(os.path.join(self.out, "fire.atm"))
        _, cld, _, _ = grids.read_grid(os.path.join(self.out, "fire_62p5pct_cld.asc"))
        np.testing.assert_array_equal(cld, 62.5)
        plain = self.schedule("\ufeff2026-08-04T10:00 0 6\r\n2026-08-04T11:00 90 6\r\n")    # a BOM, Windows ends
        out2 = os.path.join(self.tmp.name, "out2")
        prj = self.own_prj()
        rc, out, err = ens.quiet_main(["atm", self.case, "--height", "10", "--schedule", plain, "--grids", out2,
                                       "--speed-units", "kph", "--cloud-cover", "100", "--prj", prj])
        self.assertEqual(rc, 0, err)
        p = "twosector_10m_agl"                                         # the default prefix
        self.assertEqual(text_of(os.path.join(out2, p + ".atm")).splitlines()[2:],
                         ["08 04 1000 %s_0deg_6mps_vel.asc %s_0deg_6mps_ang.asc %s_100pct_cld.asc" % (p, p, p),
                          "08 04 1100 %s_90deg_6mps_vel.asc %s_90deg_6mps_ang.asc %s_100pct_cld.asc" % (p, p, p)])
        for end in ("_0deg_6mps_vel", "_90deg_6mps_ang", "_100pct_cld"):
            self.assertEqual(text_of(os.path.join(out2, p + end + ".prj")), "PROJCS[own]\n", end)

    def test_wind_that_comes_back_a_turn_later(self):
        """53.263 and 53.263 + 360 are one wind (they differ in the last digits after the modulo)."""
        self.assertNotEqual((53.263 + 360.0) % 360.0, 53.263)
        sched = self.schedule("2026-08-04T10:00 53.263 6\n2026-08-04T11:00 413.263 6\n2026-08-04T12:00 -1e-20 6\n"
                              "2026-08-04T13:00 0 6\n")
        rc, out, err = ens.quiet_main(["atm", self.case, "--height", "10", "--schedule", sched, "--grids",
                                       self.out, "--speed-units", "kph", "--prefix", "p"])
        self.assertEqual(rc, 0, err)
        self.assertIn("atm: 4 lines, 2 winds", out)
        self.assertEqual([line.split()[3] for line in text_of(os.path.join(self.out, "p.atm")).splitlines()[2:]],
                         ["p_53p263deg_6mps_vel.asc"] * 2 + ["p_0deg_6mps_vel.asc"] * 2)

    def test_export_series_checks_a_schedule_given_from_python(self):
        """The function refuses what the schedule file's reader refuses, before any file."""
        lib = Library(self.case)
        t = datetime.datetime(2026, 8, 4, 10, 0)
        hour = datetime.timedelta(hours=1)
        for rows, word in (([(t, 0.0, 6.0, None), (t, 90.0, 6.0, None)], "is not after the line before"),
                           ([(t, 0.0, 6.0, None), (t + hour, 90.0, 6.0, 10.0)], "on some lines only"),
                           ([(t, 0.0, 6.0, 150.0)], "0 to 100"),
                           ([(t, 0.0, 6.0, None), (t + 800 * 24 * hour, 90.0, 6.0, None)], "shorter than 365 days"),
                           ([(t, 0.0, -6.0, None)], "above 0"),
                           ([], "no lines")):
            with self.assertRaises(LibraryError, msg=word) as caught:
                atm.export_series(lib, self.out, "p", 10.0, rows, "kph")
            self.assertIn(word, str(caught.exception))
            self.assertFalse(os.path.exists(self.out), word)

    def test_schedule_refusals_write_nothing(self):
        good = "2026-08-04T10:00 0 6\n"
        for text, extra, word in (
                (good + "2026-08-04T10:00 90 6\n", [], "is not after the line before"),
                (good + "2026-08-04T09:00 90 6\n", [], "is not after the line before"),
                (good + "2027-08-04T10:00 90 6\n", [], "shorter than 365 days"),
                (good + "2026-08-04T11:00 90 6 10\n", [], "a cloud cover on some lines only"),
                ("2026-08-04T10:00 0 6 10\n", ["--cloud-cover", "5"], "give one or the other"),
                ("2026-08-04T10:00 0 6 5\n2026-08-04T11:00 90 6 120\n", [], "0 to 100"),
                ("2026-08-04T10:00 0 6 20.00001\n2026-08-04T11:00 90 6 20.00004\n", [],
                 "cloud covers 20.00001 and 20.00004 differ but share the file name"),
                (good + "2026-8-4T11:00 90 5\n", [], "YYYY-MM-DDTHH:MM"),
                (good, ["--prefix", "vent_\u00e9"], "is not ASCII"),
                (good, ["--prefix", "sub/name"], "holds a folder"),
                (good + "2026-08-04T11:00 90\n", [], "'time direction speed [cloud]'"),
                (good + "2026-08-04T11:00 90 fast\n", [], "'time direction speed [cloud]'"),
                (good + "2026-08-04T11:00 90 0\n", [], "not a finite speed above 0"),
                (good + "2026-08-04T11:00 nan 5\n", [], "not a finite angle"),
                (good + "2026-13-04T11:00 90 5\n", [], "YYYY-MM-DDTHH:MM"),
                ("# nothing\n", [], "has no lines"),
                ("2026-08-04T10:00 0 5.0000001\n2026-08-04T11:00 0 5.0000002\n", [], "share the file name"),
                (good, ["--cloud-cover", "101"], "--cloud-cover: 101.0"),
                (good, ["--prefix", "a b"], "white space"),
                (good, ["--prj", os.path.join(self.tmp.name, "none.prj")], "--prj:")):
            rc, out, err = ens.quiet_main(["atm", self.case, "--height", "10", "--schedule", self.schedule(text),
                                           "--grids", self.out, "--speed-units", "kph"] + extra)
            self.assertEqual(rc, 2, text)
            self.assertIn(word, err, text)
            self.assertFalse(os.path.exists(self.out), text)
        rc, out, err = ens.quiet_main(["atm", self.case, "--height", "6.096", "--schedule", self.schedule(good),
                                       "--grids", self.out, "--speed-units", "kph"])
        self.assertEqual(rc, 2)
        self.assertIn("--height: 6.096 m", err)
        a_file = self.schedule(good)
        rc, out, err = ens.quiet_main(["atm", self.case, "--height", "10", "--schedule", a_file, "--grids", a_file,
                                       "--speed-units", "kph"])
        self.assertEqual(rc, 2)
        self.assertIn("is a file, not a folder", err)
        rc, out, err = ens.quiet_main(["atm", self.case, "--height", "10", "--schedule",
                                       os.path.join(self.tmp.name, "none.txt"), "--grids", self.out,
                                       "--speed-units", "kph"])
        self.assertEqual(rc, 2)
        self.assertIn("--schedule: cannot read", err)
        self.assertFalse(os.path.exists(self.out))

    def test_unconverged_sector_is_refused_before_any_file(self):
        case = os.path.join(self.tmp.name, "stalled")
        with mock.patch.object(ens, "HEIGHTS", HEIGHTS):
            ens.write_library(case, unconverged=(90.0,))
        sched = self.schedule("2026-08-04T10:00 0 6\n2026-08-04T11:00 90 6\n")
        rc, out, err = ens.quiet_main(["atm", case, "--height", "10", "--schedule", sched, "--grids", self.out,
                                       "--speed-units", "kph"])
        self.assertEqual(rc, 2)
        self.assertIn("did not reach STEER's steady verdict", err)
        self.assertFalse(os.path.exists(self.out))


class ReaderWriterTests(AtmCase):
    """write_atm and read_atm on files written by hand."""

    def grid(self, name, shift=0.0):
        os.makedirs(self.out, exist_ok=True)
        grids.write_grid(os.path.join(self.out, name), ens.X + shift, ens.Y, np.ones((ens.NX, ens.NY)),
                         grids.Georeference())

    def atm_file(self, text):
        os.makedirs(self.out, exist_ok=True)
        path = os.path.join(self.out, "hand.atm")
        with open(path, "w") as fh:
            fh.write(text)
        return path

    def test_units_keyword(self):
        self.assertEqual(atm.units_keyword("mph", 6.096), "ENGLISH")
        self.assertEqual(atm.units_keyword("kph", 10.0), "METRIC")
        self.assertEqual(atm.units_keyword("kph", 10), "METRIC")
        self.assertEqual(atm.units_keyword("kph", np.float32(10.0)), "METRIC")
        self.assertEqual(atm.units_keyword("kph", np.int64(10)), "METRIC")
        self.assertEqual(atm.check_cloud(-0.0, "c"), 0.0)
        self.assertEqual(str(atm.check_cloud(-0.0, "c")), "0.0")
        self.assertEqual(atm.check_cloud(100, "c"), 100.0)
        for bad in (True, np.True_, "x", None, 100.0000001):
            with self.assertRaises(LibraryError, msg=repr(bad)):
                atm.check_cloud(bad, "c")
        for units, height in (("mps", 10.0), ("mph", 10.0), ("kph", 6.096), ("mph", 6.1), ("kph", 10.001),
                              ("kph", float("nan")), ("kph", None), ("kph", True)):
            with self.assertRaises(LibraryError, msg=(units, height)):
                atm.units_keyword(units, height)

    def test_write_atm_refusals(self):
        t = datetime.datetime(2026, 8, 4, 10, 0)
        path = os.path.join(self.tmp.name, "w.atm")
        for keyword, rows, word in (("SI", [(t, "a", "b")], "ENGLISH or METRIC"),
                                    ("METRIC", [], "no lines"),
                                    ("METRIC", [(t, "a", "b"), (t + datetime.timedelta(hours=1), "a", "b", "c")],
                                     "either all or none"),
                                    ("METRIC", [(t, "a")], "either all or none"),
                                    ("METRIC", [(t, "a", "b"), (None, "a", "b")], "a time on some lines only"),
                                    ("METRIC", [(None, "a", "b"), (None, "c", "d")], "need a time each"),
                                    ("METRIC", [(t, "a", "b"), (t, "c", "d")], "do not increase"),
                                    ("METRIC", [(t, "a b", "c")], "white space")):
            with self.assertRaises(LibraryError, msg=word) as caught:
                atm.write_atm(path, keyword, rows)
            self.assertIn(word, str(caught.exception))
            self.assertFalse(os.path.exists(path), word)
        atm.write_atm(path, "METRIC", [(t, os.path.join("some", "folder", "a_vel.asc"), "a_ang.asc")])
        self.assertEqual(text_of(path), "WINDS\nMETRIC\n08 04 1000 a_vel.asc a_ang.asc\n")     # no folders

    def test_read_atm_takes_both_forms(self):
        for name in ("v.asc", "a.asc", "c.asc"):
            self.grid(name)
        read = atm.read_atm(self.atm_file("WINDS\nENGLISH\n07 01 0000 v.asc a.asc\n\n07 01 1300 v.asc a.asc\n"))
        self.assertEqual(read, dict(keyword="WINDS", units="ENGLISH",
                                    rows=[(7, 1, 0, 0, "v.asc", "a.asc", None), (7, 1, 13, 0, "v.asc", "a.asc", None)]))
        read = atm.read_atm(self.atm_file("WINDS_AND_CLOUDS\nMETRIC\n02 29 2359 v.asc a.asc c.asc\n"))
        self.assertEqual(read["rows"], [(2, 29, 23, 59, "v.asc", "a.asc", "c.asc")])

    def test_read_atm_refusals(self):
        for name in ("v.asc", "a.asc", "c.asc"):
            self.grid(name)
        self.grid("moved.asc", shift=25.0)
        line = "07 01 1300 v.asc a.asc\n"
        for text, word in (("WIND\nENGLISH\n" + line, "first line"),
                           ("WINDS\nMPH\n" + line, "second line"),
                           ("WINDS\nENGLISH\n", "one line per time"),
                           ("WINDS\nENGLISH\n07 01 1300 v.asc a.asc c.asc\n", "and 2 grids"),
                           ("WINDS_AND_CLOUDS\nENGLISH\n" + line, "and 3 grids"),
                           ("WINDS\nENGLISH\n7 01 1300 v.asc a.asc\n", "'MM DD HHMM'"),
                           ("WINDS\nENGLISH\n07 01 13:00 v.asc a.asc\n", "'MM DD HHMM'"),
                           ("WINDS\nENGLISH\n+7 01 +100 v.asc a.asc\n", "'MM DD HHMM'"),
                           ("WINDS\nENGLISH\n02 30 1300 v.asc a.asc\n", "'MM DD HHMM'"),
                           ("WINDS\nENGLISH\n07 01 2400 v.asc a.asc\n", "'MM DD HHMM'"),
                           ("WINDS\nENGLISH\n" + line + line, "twice"),
                           ("WINDS\nENGLISH\n07 01 1300 v.asc none.asc\n", "is not beside the atmosphere file"),
                           ("WINDS\nENGLISH\n07 01 1300 v.asc moved.asc\n", "another corner"),
                           ("WINDS\nENGLISH\n07 01 1300 v.asc hand.atm\n", "is not an ESRI ASCII grid")):
            with self.assertRaises(LibraryError, msg=text) as caught:
                atm.read_atm(self.atm_file(text))
            self.assertIn(word, str(caught.exception), text)
        self.assertEqual(len(atm.read_atm(self.atm_file("WINDS\nENGLISH\n07 01 1300 v.asc none.asc\n"),
                                          check_files=False)["rows"]), 1)


if __name__ == "__main__":
    unittest.main()
