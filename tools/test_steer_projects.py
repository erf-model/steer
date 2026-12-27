"""Tests of what is behind the STEER window without Qt (CTest steer_projects_selftest): the settings and their checks,
the project files, the place search, the NLCD land cover, the case written for the solver and the maps of a result.

No network: the elevation tiles, the land cover map and the place search are made here.

    cd tools && python3 -m unittest -v test_steer_projects
"""
import datetime
import io
import json
import math
import os
import struct
import sys
import tempfile
import unittest
import urllib.error

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import numpy as np  # noqa: E402
import yaml  # noqa: E402

import test_steer_dem as dem_tests  # noqa: E402
import test_steer_library as library_tests  # noqa: E402
from steer_case import CaseError, geo, nlcd, validate  # noqa: E402
from steer_window import places, prepare, project, results, settings, stability, windfile  # noqa: E402

LAT, LON = 43.4, -113.02               # UTM zone 12, 2.02 degrees west of its central meridian


def given(**changes):
    return dict(settings.DEFAULTS, **dict({"lat": LAT, "lon": LON}, **changes))


class Folder(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.dir = os.path.realpath(self._tmp.name)

    def tearDown(self):
        self._tmp.cleanup()

    def write(self, name, text):
        path = os.path.join(self.dir, name)
        with open(path, "w", encoding="utf-8") as out:
            out.write(text)
        return path


class NameTests(unittest.TestCase):
    def test_accepted(self):
        for name in ("ridge-west", "a", "2026_run.v2", "_x", "x" * 60, "console"):
            self.assertEqual(settings.check_name(name, ["other"]), "", name)

    def test_refused(self):
        for name, words in (("", "Give the case a name"), ("two words", "without spaces"), ("-x", "do not start"),
                            (".hidden", "do not start"), ("..", "do not start"), ("a/b", "letters, digits"),
                            ("a\\b", "letters, digits"), ("é", "letters, digits"), ("a\n", "letters, digits"),
                            ("x" * 61, "at most 60"), ("CON", "Windows"), ("nul.txt", "Windows"), ("com1", "Windows"),
                            ("end.", "Windows"), ("Ridge", "already a folder")):
            self.assertIn(words, settings.check_name(name, ["ridge"]), repr(name))


class PlaceTests(unittest.TestCase):
    def test_points(self):
        for text, point in (("39.91, -105.23", (39.91, -105.23)), ("39.91 -105.23", (39.91, -105.23)),
                            (" 39.91;-105.23 ", (39.91, -105.23)), ("+40,-105.", (40.0, -105.0))):
            got = settings.read_place(text)
            self.assertEqual((got.lat, got.lon, got.error, got.warning), point + ("", ""), text)

    def test_names(self):
        for text in ("Marshall, Colorado", "Boulder 80301", "Säntis", "東京"):
            got = settings.read_place(text)
            self.assertEqual((got.name, got.lat, got.error), (text, None, ""))

    def test_refused(self):
        for text, words in (("", "Type a place"), ("   ", "Type a place"), ("39.91", "two numbers"),
                            ("39.91, -105.23, 7", "two numbers"), ("39,91, -105,23", "two numbers"),
                            ("39.9N, 105.2W", "two numbers"), ("1e2, 5", "two numbers"),
                            ("-105.23, 39.91", "Did you mean 39.91, -105.23? Latitude comes first"),
                            ("95, 100", "between -90 and 90"), ("200, 10", "between -90 and 90"),
                            ("40, 181", "between -180 and 180"), ("85, 10", "too close to the pole"),
                            ("-81, 10", "too close to the pole")):
            got = settings.read_place(text)
            self.assertIn(words, got.error, repr(text))
            self.assertIsNone(got.lat)

    def test_warnings(self):
        self.assertIn("Did you mean 39.91, -105.23? West is negative", settings.read_place("39.91, 105.23").warning)
        self.assertEqual(settings.read_place("57.2, -7.4").warning, "This is outside the United States.")
        for text in ("64.8, -147.7", "19.8, -155.5"):               # Alaska and Hawaii
            self.assertEqual(settings.read_place(text).warning, "")


class CheckTests(Folder):
    def test_the_defaults_need_only_a_place(self):
        self.assertEqual(settings.check(settings.DEFAULTS), {"place": "Choose a place first."})
        self.assertEqual(settings.check(given()), {})

    def test_wrong_values(self):
        """Each wrong value is refused under its own name, with its limits, and nothing else is."""
        text = self.write("trees.txt", "")
        for changes, name, words in (
                (dict(lat="north"), "place", "Choose a place"), (dict(lat=float("nan")), "place", "Choose a place"),
                (dict(lat=True), "place", "Choose a place"), (dict(lat=95.0, lon=200.0), "place", "not possible"),
                (dict(width_km=1), "width_km", "between 2 and 20 km"), (dict(width_km=20.5), "width_km", "2 and 20"),
                (dict(width_km="wide"), "width_km", "2 and 20"), (dict(width_km=None), "width_km", "2 and 20"),
                (dict(length_km=1.9), "length_km", "between 2 and 20 km long"), (dict(length_km="long"), "length_km", "2 and 20"),
                (dict(speed=0.4), "speed", "between 0.5 and 60 m/s"), (dict(speed=61), "speed", "0.5 and 60"),
                (dict(speed=-8), "speed", "0.5 and 60"), (dict(speed="fast"), "speed", "must be a number"),
                (dict(speed=""), "speed", "must be a number"), (dict(speed="inf"), "speed", "must be a number"),
                (dict(speed="8 mph"), "speed", "must be a number"), (dict(speed="1e999"), "speed", "must be a number"),
                (dict(height=1.9), "height", "between 2 and 200 m"), (dict(height=201), "height", "2 and 200"),
                (dict(direction=-5), "direction", "between 0 and 360"), (dict(direction=361), "direction", "0 and 360"),
                (dict(direction="west"), "direction", "0 and 360"),
                (dict(ground="other", z0=0), "z0", "between 0.0001 and 1.5 m"),
                (dict(ground="other", z0=1.6), "z0", "0.0001 and 1.5"), (dict(ground="other", z0="x"), "z0", "a number"),
                (dict(ground="mud"), "ground", "choose one of"), (dict(season="monsoon"), "season", "choose one of"),
                (dict(ground="file"), "roughness_file", "Choose the roughness map"),
                (dict(ground="file", roughness_file=text + "x"), "roughness_file", "one of these kinds"),
                (dict(ground="file", roughness_file="/none/a.xyz"), "roughness_file", "is not there"),
                (dict(terrain_file="/none/a.tif"), "terrain_file", "is not there"),
                (dict(terrain_file=text), "terrain_file", "one of these kinds"),
                (dict(terrain_file=7), "terrain_file", "Choose the elevation file"),
                (dict(forest=True), "tree_file", "Choose the tree height file"),
                (dict(forest=True, tree_file=self.dir + "/x.txt"), "tree_file", "is not there"),
                (dict(forest=True, tree_file=text, density="wild"), "density", "choose one of"),
                (dict(forest="yes"), "forest", "on or off"), (dict(air="windy"), "air", "choose one of"),
                (dict(method="slow"), "method", "choose one of"), (dict(detail="huge"), "detail", "choose one of"),
                (dict(method="quick", air="stable", speed=4.0), "method", "not available"),
                (dict(method="quick", forest=True, tree_file=text), "method", "not available"),
                (dict(air="stable", speed=4.0, lat=19.0, lon=20.0, ground="grass"), "air", "from the equator"),
                (dict(air="stable", speed=5.1), "air", "give at most 4.9 m/s"),
                (dict(air="stable", speed=12.0, height=80.0, ground="grass"), "air", "mixes the air"),
                (dict(air="stable", speed=4.5, ground="city"), "air", "mixes the air"),
                (dict(air="stable", speed=1.0, height=100.0, ground="grass"), "air", "does not reach 100 m"),
                (dict(air="stable", speed=8.0, height=200.0, lat=70.0, lon=20.0, ground="grass"), "air", "does not reach 200 m"),
                (dict(lat=57.2, lon=-7.4), "ground", "contiguous United States only"),
                (dict(ground="city", height=3.0), "height", "4 m or higher"),
                (dict(ground="other", z0=1.5, height=7.4), "height", "8 m or higher"),
                (dict(air="stable", speed=4.0, temperature="melted"), "temperature", "choose one of"),
                (dict(wind_from="guess"), "wind_from", "choose one of"),
                (dict(wind_from="column", lat=19.9, lon=20.0, ground="grass"), "wind_from", "20 degrees from the equator"),
                (dict(wind_from="column", speed=61), "speed", "0.5 and 60"),
                (dict(wind_from="column", direction="west"), "direction", "0 and 360"),
                (dict(wind_from="column", ground="city", height=3.0), "height", "4 m or higher"),
                (dict(wind_from="column", method="quick"), "method", "not available with the column model"),
                (dict(wind_from="file"), "wind_file", "Choose the wind file"),
                (dict(wind_from="file", wind_file=7), "wind_file", "Choose the wind file"),
                (dict(wind_from="file", wind_file="/none/mast.txt"), "wind_file", "is not there"),
                (dict(wind_from="file", wind_file=self.write("mast.dem", "10 8 240")), "wind_file", "one of these kinds"),
                (dict(wind_from="file", wind_file=text), "wind_file", "at least two heights"),
                (dict(wind_from="file", wind_file=self.write("low.txt", "3 5 240\n50 9 240\n"), ground="city"), "wind_file",
                 "The lowest height of the wind file, 3 m is too close"),
                (dict(wind_from="file", wind_file=self.write("warm.txt", "10 5 240 300\n50 9 240 301\n"), method="quick"),
                 "method", "not available")):
            found = settings.check(given(**changes))
            self.assertEqual(list(found), [name], changes)
            self.assertIn(words, found[name], changes)
            self.assertRaises(ValueError, settings.case_description, given(**changes), "t", {"terrain": "t"}, 1.0)

    def test_limits_are_accepted(self):
        for changes in (dict(width_km=2), dict(width_km=20, length_km=2), dict(speed=0.5), dict(speed="60"), dict(height=2),
                        dict(height=200), dict(direction=0), dict(direction=360), dict(ground="other", z0=1.5, height=7.5),
                        dict(ground="other", z0=1.0e-4), dict(air="stable", speed=4.9, lat=-20.0, lon=20.0, ground="grass"),
                        dict(air="stable", speed=9.0, height=100.0, ground="grass"),
                        # what the way chosen does not use is not asked for
                        dict(temperature="melted"),                                   # neutral air has no use for it
                        dict(wind_from="column", lat=-20.0, lon=20.0, ground="grass", air="windy", wind_file="/none"),
                        dict(wind_from="file", wind_file=self.write("m.txt", "10 5 240\n50 9 240\n"), speed="", height=None,
                             direction="?", air="?", method="quick")):
            self.assertEqual(settings.check(given(**changes)), {}, changes)

    def test_a_hand_edited_file(self):
        for wrong, words in (([], "not a list"), ({"sped": 8}, "unknown setting sped"), ({"speed": [8]}, "speed is not one"),
                             ({"terrain_file": 5}, "terrain_file is not text"), ({"place": True}, "place is not text"),
                             ({"forest": "yes"}, "forest is not true"), ({"z0": float("nan")}, "z0 is not a finite"),
                             ({"speed": 10 ** 400}, "speed is not a finite"), ({"speed": None}, "speed is not a finite"),
                             ({"width_km": True}, "width_km is not a finite")):
            with self.assertRaisesRegex(ValueError, words):
                settings.complete(wrong)
        self.assertEqual(settings.complete({"speed": 5}), dict(settings.DEFAULTS, speed=5))
        self.assertEqual(settings.complete({"width_km": 7})["length_km"], 7)          # a project of when the area was square
        got = settings.complete({"width_km": "4", "lat": "43.4", "lon": "-113", "speed": "fast"})
        self.assertEqual([got[k] for k in ("width_km", "lat", "lon", "speed")], [4.0, 43.4, -113.0, "fast"])
        self.assertIn("43.4, -113, 4 km by 4 km", settings.summary(dict(got, speed=8)))

    def test_the_night_of_the_arriving_wind(self):
        """At the limit the ground cools by 0.048 K m/s, 58 W/m2: u* = (0.048 x 0.41 x 9.81 x 100 / 300)^(1/3) = 0.4007 m/s."""
        from steer_case import gryning
        f = stability.coriolis(45.0)
        for z0, height in ((0.1, 10.0), (0.7, 10.0), (0.001, 40.0)):
            low, high = 0.5, 30.0
            for _ in range(60):
                mid = 0.5 * (low + high)
                why = stability.refusal("stable", "length", 100.0, mid, height, z0, 45.0)
                low, high = (low, mid) if why else (mid, high)
            self.assertAlmostEqual(gryning.solve(low, height, z0, obukhov=100.0, f=f).ustar, 0.400735, places=6)

    def test_the_words(self):
        self.assertEqual([settings.direction_name(d) for d in (0, 22, 23, 90, 240, 337, 338, 360)],
                         ["north", "north", "northeast", "east", "southwest", "northwest", "north", "north"])
        self.assertEqual(settings.summary(given(place="Butte")),
                         "Butte, 4 km by 4 km. Ground from NLCD, summer. Wind 8 m/s from southwest at 10 m.")


class CaseTests(unittest.TestCase):
    FILES = {"terrain": "data/t.asc", "roughness": "data/l.asc", "upstream": "data/l.asc", "trees": "data/h.xyz",
             "leaves": "data/a.xyz"}

    def test_the_domain(self):
        """The area is the domain less a rim of 4 % and a blend of 8 % on each side: 4 km of 5.263 km."""
        np.testing.assert_allclose(settings.domain_size(given()), [4000.0 / 0.76] * 2, rtol=1e-12)
        self.assertEqual([settings.domain_top(r) for r in (0.0, 250.0, 251.0, 750.0)], [1000.0, 1000.0, 1100.0, 3000.0])

    def test_a_neutral_case(self):
        got = settings.case_description(given(), "t", self.FILES, 750.0)
        self.assertEqual(got["domain"]["top"], 3000.0)
        self.assertEqual(got["wind"], {"speed": 8.0, "height": 10.0, "direction": 240.0, "direction_north": "true",
                                       "upstream_roughness": "auto", "fetch_length": 1000.0})
        self.assertEqual(got["surface"]["roughness_map"]["classes"][42], 1.3)
        self.assertNotIn("canopy", got["surface"])
        self.assertNotIn("atmosphere", got)
        self.assertEqual(got["solver"], {"max_iterations": 6000})

    def test_forest_on_the_land_cover(self):
        """The trees come from the file, so the forest classes give grass under them; upwind they stay forest."""
        import unittest.mock as mock
        with mock.patch.object(settings, "check", return_value={}):
            got = settings.case_description(given(forest=True, density="dense"), "t", self.FILES, 100.0)["surface"]
        self.assertEqual([got["roughness_map"]["classes"][c] for c in (41, 42, 43, 90, 52)], [0.1, 0.1, 0.1, 0.1, 0.3])
        self.assertEqual(got["regional_roughness_map"]["classes"][42], 1.3)
        self.assertEqual(got["canopy"], {"height_file": "data/h.xyz", "lai_file": "data/a.xyz", "cd": 0.2})

    def test_stable_quick_and_one_roughness(self):
        got = settings.case_description(given(air="stable", speed=4.0, ground="water", temperature="frozen"), "t", self.FILES, 100.0)
        self.assertEqual((got["wind"]["profile"], got["wind"]["obukhov_length"]), ("gryning", 100.0))
        heights, theta = (got["atmosphere"]["sounding"][k] for k in ("heights", "theta"))
        self.assertEqual(heights, [0.0, 100.0, 1000.0, 2000.0])
        self.assertAlmostEqual((theta[2] - theta[1]) / 900.0, 0.01, places=9)
        self.assertEqual(got["surface"], {"roughness": 0.001})
        got = settings.case_description(given(method="quick"), "t", self.FILES, 100.0)
        self.assertEqual(got["solver"], {"mode": "mass_consistent"})
        self.assertFalse(got["output"]["checkpoint"])


class WindFileTests(Folder):
    """The wind at several heights: the file, the inflow table of it and the temperature of the case."""

    def read(self, text, name="mast.txt"):
        return windfile.read(self.write(name, text))

    def test_files_that_are_refused(self):
        for n, (text, words) in enumerate((
                ("", "at least two heights"), ("10 8 240\n", "at least two heights"), ("10 8\n20 9\n", "line 1 .* 2 columns"),
                ("10 8 240\n20 9 240 300\n", "line 2 .* 4 columns"), ("10 8 240\n20 x 240\n", "line 2 .* not a row"),
                ("height speed\nm m/s\n10 8 240\n", "line 2 .* not a row"),
                ("10,5 8 240\n80,5 9 240\n", "line 1 .* decimals with a point"), ("10;5,5;240\n20;6,5;240\n", "decimals with a point"),
                ("height at 10\n10 8 240\n20 9 240\n", "line 1 .* start it with #"), ("1_0 8 240\n20 9 240\n", "line 1 .* not a row"),
                ("10 8 240\n10.0000001 9 240\n", "must rise .* by 0.1 % or more"), ("10, 8, 240,\n20, 9, 240,\n", "line 1 .* not a row"),
                ("".join("%d 8 240\n" % n for n in range(1, 10002)), "more than 10000 lines"), ("10 8 west\n20 9 240\n", "line 1 .* not a row"),
                ("10 8 240\n20 nan 240\n", "not a number"), ("10 8 240\n20 inf 240\n", "not a number"),
                ("0.9 8 240\n20 9 240\n", "lowest height .* between 1 and 200 m; it is 0.9"),
                ("201 8 240\n300 9 240\n", "lowest height"), ("20 8 240\n10 9 240\n", "must rise"),
                ("10 8 240\n10 9 240\n", "must rise"), ("10 8 240\n20001 9 240\n", "at most 20000 m"),
                ("10 0.4 240\n20 9 240\n", "speeds .* between 0.5 and 100"), ("10 8 240\n20 101 240\n", "speeds"),
                ("10 8 -1\n20 9 240\n", "directions .* between 0 and 360"), ("10 8 240\n20 9 361\n", "directions"),
                ("10 8 340\n20 9 26\n", "turns by 46 degrees"), ("10 8 240 20\n20 9 240 21\n", "in kelvin"),
                ("10 8 240 300\n20 9 240 299\n", "falls with height"))):
            with self.assertRaisesRegex(CaseError, words, msg=text):
                self.read(text, "f%d.txt" % n)
        path = os.path.join(self.dir, "binary.txt")
        with open(path, "wb") as out:
            out.write(b"\xff\xfe\x00")
        with self.assertRaisesRegex(CaseError, "not a text file"):
            windfile.read(path)
        with self.assertRaisesRegex(CaseError, "cannot be read"):
            windfile.read(self.dir)
        path = self.write("held.txt", "10 8 240\n20 9 240\n")
        import unittest.mock as mock
        with mock.patch.object(windfile, "_rows", side_effect=PermissionError(13, "held by another program")):
            with self.assertRaisesRegex(CaseError, "held by another"):
                windfile.read(path)
        self.assertEqual(windfile.read(path).speed[0], 8.0)                      # it opens the next time

    def test_what_is_read(self):
        got = self.read("height, speed, direction\n# a mast\n10, 5, 350\n\n40; 7; 10  # the top\n")
        np.testing.assert_allclose(got.direction, [350.0, 370.0])            # through north, not round by south
        self.assertAlmostEqual(windfile.middle_direction(got), 0.0, places=9)
        self.assertFalse(got.stable)
        self.assertEqual(got.text(), "2 heights from 10 to 40 m. 5 m/s from north (350°) at 10 m, 7 m/s at 40 m. "
                                     "The direction turns by 20°. Much of this turning fades over the site; the column model keeps it.")
        self.assertIn("neutral air", self.read("10 5 240 300\n40 7 240 300\n", "b.txt").text())
        self.assertIn("rises by 6 K above 20 m: stable air there", self.read("10 5 240 300\n20 6 240 300\n40 7 240 306\n", "e.txt").text())
        self.assertIn("rises by 2 K: stable air", self.read("10 5 240 300\n40 7 240 302\n", "c.txt").text())
        path = self.write("d.txt", "10 5 240\n40 7 240\n")
        self.assertEqual(windfile.read(path).speed[1], 7.0)
        self.write("d.txt", "10 5 240\n40 17 240\n")                         # changed under the same name
        self.assertEqual(windfile.read(path).speed[1], 17.0)

    def test_the_table(self):
        """A log-law file comes back as the log law: U = (u*/0.41) ln((z + z0)/z0), below and between its heights; above it the
        wind stays. From 240 degrees and with grid north 2 degrees east of true, u = U sin(58), v = U cos(58)."""
        z0, law = 0.1, lambda z: 0.5 / 0.41 * np.log((z + 0.1) / 0.1)
        got = self.read("".join("%g %.10g 240\n" % (z, law(z)) for z in (10.0, 37.0, 200.0)))
        rows = windfile.table(got, z0, 2.0, 1000.0, 300.0)
        np.testing.assert_array_equal(rows[0, :4], [0.0, 0.0, 0.0, 300.0])
        self.assertTrue(np.all(np.diff(rows[:, 0]) > 0.0))
        self.assertTrue({10.0, 37.0, 200.0, 1000.0} <= set(np.round(rows[:, 0], 9)))
        z = rows[1:, 0]
        speed = law(np.minimum(z, 200.0))
        np.testing.assert_allclose(rows[1:, 1], speed * math.sin(math.radians(58.0)), rtol=1e-8)
        np.testing.assert_allclose(rows[1:, 2], speed * math.cos(math.radians(58.0)), rtol=1e-8)

    def test_the_turbulence(self):
        """STEER's own for the log law of u* = 0.5 m/s with its length cap of 100 m: k = (0.5 / (0.5562 (1 + 0.41 (z + z0)/100)))^2,
        and no scatter of the file's shear in it."""
        first = 0.5 / 0.41 * math.log(10.1 / 0.1)
        got = self.read("10 %.10g 240\n20 9.9 240\n30 9.8 240\n40 11 240\n" % first)
        rows = windfile.table(got, 0.1, 0.0, 1000.0, 300.0)
        z = rows[1:, 0]
        np.testing.assert_allclose(rows[1:, 4], (0.5 / (0.5562 * (1.0 + 0.41 * (z + 0.1) / 100.0))) ** 2, rtol=1e-6)

    def test_an_inversion_above_the_domain(self):
        """The temperature rises only above the top: the run is neutral; below it, it is stable."""
        path = self.write("high.txt", "10 5 240 290\n1500 9 240 290\n2000 9 240 296\n")
        files = dict(CaseTests.FILES, wind="w.dat")
        for relief, stable in ((100.0, False), (450.0, True)):                      # tops at 1000 and 1800 m
            got = settings.case_description(given(wind_from="file", wind_file=path), "t", files, relief, 0.27)
            self.assertEqual("atmosphere" in got, stable)
            self.assertNotIn("obukhov_length", got["wind"])

    def test_the_temperature(self):
        got = self.read("10 5 240 300\n110 9 240 302\n")
        heights, theta = windfile.sounding(got, 50.0, 1000.0)
        self.assertEqual(heights, [0.0, 60.0, 160.0, 2000.0])
        np.testing.assert_allclose(theta, [300.0, 300.0, 302.0, 302.0 + 0.0033 * 1840.0], rtol=1e-12)
        heights, theta = windfile.sounding(got, 0.0, 60.0)                           # the domain ends inside the file
        self.assertEqual(heights, [0.0, 10.0, 120.0])                                  # and goes on by 0.02 K/m
        np.testing.assert_allclose(theta, [300.0, 300.0, 302.2], rtol=1e-12)
        rows = windfile.table(got, 0.1, 0.0, 1000.0, 290.0)
        self.assertAlmostEqual(float(np.interp(60.0, rows[:, 0], rows[:, 3])), 301.0, delta=0.05)
        self.assertAlmostEqual(rows[-1, 3], 302.0 + 0.0033 * 890.0, places=6)

    def test_a_solved_calm_night_comes_from_grid_north(self):
        got = settings.case_description(given(air="stable", speed=4.0, temperature="solved", direction=240.0), "t",
                                        dict(CaseTests.FILES, wind="w.dat"), 100.0, 0.27, convergence=-1.4)
        self.assertEqual((got["wind"]["profile"], got["wind"]["table"]), ("table", "w.dat"))
        self.assertAlmostEqual(got["wind"]["direction"], 241.4, places=9)

    def test_a_temperature_that_cannot_be_solved(self):
        path = self.write("flat.txt", "10 5 240 300\n110 9 240 302\n2000 9 240 302\n")
        s = given(wind_from="file", wind_file=path, temperature="solved")
        with self.assertRaisesRegex(CaseError, "does not rise at the top of the domain, 1000 m above"):
            settings.case_description(s, "t", dict(CaseTests.FILES, wind="w.dat"), 100.0, 0.27)
        got = settings.case_description(dict(s, temperature="frozen"), "t", dict(CaseTests.FILES, wind="w.dat"), 100.0, 0.27)
        self.assertEqual(got["atmosphere"]["theta"], "frozen")

    def test_the_cases(self):
        path = self.write("m.txt", "10 5 230 300\n110 9 250 302\n")
        files = dict(CaseTests.FILES, wind="data/wind_table.dat")
        got = settings.case_description(given(wind_from="file", wind_file=path), "t", files, 100.0, 0.27, base=50.0,
                                        convergence=-1.4)
        held = settings.case_description(given(wind_from="file", wind_file=path, temperature="frozen"), "t", files, 100.0, 0.27)
        self.assertEqual({k: got["wind"][k] for k in ("profile", "table", "upstream_roughness")},
                         {"profile": "table", "table": "data/wind_table.dat", "upstream_roughness": 0.27})
        self.assertAlmostEqual(got["wind"]["direction"], 241.4, places=9)        # the middle, 240, from grid north
        self.assertNotIn("speed", got["wind"])
        self.assertEqual((got["atmosphere"]["theta"], held["atmosphere"]["theta"]), ("capped", "frozen"))      # solved by default
        self.assertEqual(got["atmosphere"]["sounding"]["heights"][:3], [0.0, 60.0, 160.0])
        got = settings.case_description(given(wind_from="column"), "t", self.files_of(files), 100.0)
        self.assertEqual((got["wind"]["drive"], got["wind"]["speed"]), ("geostrophic_inflow", 8.0))
        self.assertNotIn("atmosphere", got)
        self.assertIn("by the column model", settings.summary(given(wind_from="column")))
        self.assertIn("Wind from the file m.txt", settings.summary(given(wind_from="file", wind_file=path, speed="")))

    @staticmethod
    def files_of(files):
        return {k: v for k, v in files.items() if k != "wind"}

    def test_along_an_axis(self):
        """A wind that turns with height and whose middle is along x would meet walls at y: its direction is moved a hair."""
        path = self.write("m.txt", "10 5 260\n110 9 280\n")
        files = dict(CaseTests.FILES, wind="w.dat")
        wind = settings.case_description(given(wind_from="file", wind_file=path), "t", files, 100.0, 0.27)["wind"]
        self.assertNotEqual(wind["direction"], 270.0)
        self.assertAlmostEqual(wind["direction"], 270.0, delta=0.01)


class FindTests(unittest.TestCase):
    def setUp(self):
        places._last[0] = None
        self.addCleanup(places._last.__setitem__, 0, None)          # the next search has the real clock
        self.asked, self.waits = [], []

    def find(self, name, rows=None, raw=None, error=None, now=0.0):
        def opener(request, timeout):
            self.asked.append(request)
            if error:
                raise error
            return io.BytesIO(raw if raw is not None else json.dumps(rows).encode())
        return places.find(name, opener, self.waits.append, lambda: now)

    def test_an_answer(self):
        rows = [{"display_name": "Butte, A County, Idaho, 83201, United States", "lat": "43.395600", "lon": "-113.02404"},
                {"display_name": "One, Two, Three, Four, Five", "lat": "10", "lon": "20"},
                {"display_name": "Pole", "lat": "89.9", "lon": "0"}]
        self.assertEqual(self.find("  Big   Butte ", rows), [("Butte, A County, Idaho, United States", 43.3956, -113.02404),
                                                             ("One, Two, Four, Five", 10.0, 20.0)])
        self.assertIn("q=Big+Butte&", self.asked[0].full_url)
        self.assertEqual(self.asked[0].get_header("User-agent"), "STEER-case-window/1.0")
        self.assertEqual(self.find("x y", []), [])

    def test_one_search_a_second(self):
        self.find("aa", [], now=100.0)
        self.find("bb", [], now=100.25)
        self.find("cc", [], now=101.5)
        self.assertEqual(self.waits, [0.75])
        self.find("dd", [], now=5.0)                                 # a clock set back: no longer than a second
        self.assertEqual(self.waits, [0.75, 1.0])

    def test_failures(self):
        for kw in (dict(error=urllib.error.URLError("x")), dict(raw=b"<html>"), dict(rows={"error": "no"}),
                   dict(rows=[{"lat": "1"}]), dict(raw=b"\xff")):
            with self.assertRaises(places.LookupFailed, msg=kw):
                self.find("aa", **kw)
        for text in (" ", "x" * 201):
            with self.assertRaises(places.LookupFailed):
                self.find(text, [])
        self.assertEqual(len(self.asked), 5)


def map_tiff(west, south, dx, dy, codes, order=">", tile=16):
    """A land cover GeoTIFF as MRLC's service sends it (tiles, a ModelTransformation) of codes[j, i], south to north."""
    ny, nx = codes.shape
    across, down = -(-nx // tile), -(-ny // tile)
    whole = np.zeros((down * tile, across * tile), np.uint8)
    whole[:ny, :nx] = codes[::-1]
    blocks = [whole[r * tile:(r + 1) * tile, c * tile:(c + 1) * tile].tobytes() for r in range(down) for c in range(across)]
    turn = struct.pack(order + "16d", dx, 0, 0, west, 0, -dy, 0, south + ny * dy, 0, 0, 0, 0, 0, 0, 0, 1)
    tags = [(256, "I", nx), (257, "I", ny), (258, "H", 8), (259, "H", 1), (277, "H", 1), (322, "I", tile), (323, "I", tile)]
    body, at = b"".join(blocks), 8
    starts = struct.pack(order + "%dI" % len(blocks), *(at + n * tile * tile for n in range(len(blocks))))
    starts_at = at + len(body)
    turn_at = starts_at + len(starts)
    entries = [struct.pack(order + "HHI" + k + ("2x" if k == "H" else ""), t, {"H": 3, "I": 4}[k], 1, v) for t, k, v in tags]
    entries.append(struct.pack(order + "HHI", 324, 4, len(blocks)) + (starts if len(blocks) == 1 else
                                                                      struct.pack(order + "I", starts_at)))
    entries.append(struct.pack(order + "HHII", 34264, 12, 16, turn_at))
    return ({">": b"MM\0*", "<": b"II*\0"}[order] + struct.pack(order + "I", turn_at + len(turn)) + body + starts + turn
            + struct.pack(order + "H", len(entries)) + b"".join(entries) + bytes(4))


class MapServer:
    """Stands in for the map service: class 52 west of LON, 71 east of it, on cells of 1/3600 degree."""

    def __init__(self, change=None):
        self.change, self.asked = change, []

    def __call__(self, url, timeout):
        self.asked.append(url)
        west, east = map(float, url.split("Long(")[1].split(")")[0].split(","))
        south, north = map(float, url.split("Lat(")[1].split(")")[0].split(","))
        d = 1.0 / 3600.0
        nx, ny = int(math.ceil((east - west) / d)), int(math.ceil((north - south) / d))
        codes = np.where(west + d * (np.arange(nx) + 0.5) < LON, 52, 71)[None, :] * np.ones((ny, 1), int)
        if self.change:
            codes = self.change(codes)
        return io.BytesIO(map_tiff(west, south, d, d, codes.astype(np.uint8)))


class LandCoverTests(Folder):
    BOX = (43.39, 43.41, -113.03, -113.01)

    def test_the_epa_table(self):
        """Rows of Table 6-6 of EPA-454/B-26-007: evergreen forest, crops, shrubs, water."""
        summer, winter = nlcd.classes("summer"), nlcd.classes("winter")
        self.assertEqual([summer[c] for c in (42, 82, 52, 11)], [1.3, 0.2, 0.3, 0.001])
        self.assertEqual([winter[c] for c in (41, 82, 71)], [0.6, 0.03, 0.01])
        self.assertEqual([nlcd.classes("spring")[c] for c in (41, 71)], [1.0, 0.05])
        with self.assertRaisesRegex(CaseError, "season"):
            nlcd.classes("fall")

    def test_the_raster(self):
        codes = np.arange(20 * 37).reshape(20, 37) % 251
        for order in "<>":
            lon, lat, got = nlcd.read_tiff(map_tiff(-100.0, 40.0, 0.5, 0.25, codes, order))
            np.testing.assert_array_equal(got, codes)
            self.assertEqual((lon[0], lon[-1], lat[0], lat[-1]), (-99.75, -81.75, 40.125, 44.875))
        with self.assertRaises(ValueError):
            nlcd.read_tiff(b"GIF89a__")

    def test_square_cells(self):
        x, y, got = nlcd.on_square_cells(np.array([0.0, 2.0]), np.array([0.0, 1.0]), np.array([[1, 2], [3, 4]]))
        self.assertEqual((x.tolist(), y.tolist()), ([0.0, 1.0, 2.0], [0.0, 1.0]))
        self.assertEqual(got[:, [0, 2]].tolist(), [[1, 2], [3, 4]])

    def test_a_download(self):
        out = os.path.join(self.dir, "a.asc")
        got = nlcd.download(self.BOX, out, MapServer(), "2026-12-26")
        self.assertEqual(sorted(c for c, _ in got.classes), [52, 71])
        self.assertAlmostEqual(dict(got.classes)[52], 0.5, delta=0.02)
        with open(got.sources, encoding="utf-8") as handle:
            text = handle.read()
        self.assertIn("10.5066/P9JZ7AO3", text)
        self.assertIn("2026-12-26", text)

    def test_refused(self):
        def one(value):
            def change(codes):
                codes = codes.copy()
                codes[3, 4] = value
                return codes
            return change
        out = os.path.join(self.dir, "a.asc")
        for box, server, words in (
                (self.BOX, MapServer(one(0)), "no NLCD land cover"), (self.BOX, MapServer(one(99)), "classes 99"),
                (self.BOX, lambda u, t: io.BytesIO(b"<ServiceException>"), "not the map"),
                (self.BOX, lambda u, t: io.BytesIO(map_tiff(0, 0, 1, 1, np.full((4, 4), 52))), "another area"),
                ((57.0, 57.1, -7.1, -7.0), MapServer(), "contiguous"), ((43.4, 43.3, -113.1, -113.0), MapServer(), "not south"),
                ((40.0, 42.0, -113.1, -113.0), MapServer(), "at most 1.5")):
            with self.assertRaisesRegex(CaseError, words):
                nlcd.download(box, out, server)
        self.assertEqual(os.listdir(self.dir), [])


class ProjectTests(Folder):
    def test_create_save_and_load(self):
        p = project.create(self.dir, "ridge", "steady")
        p.settings.update(given(place="Säntis"))
        p.save()
        got = project.load(p.folder)
        self.assertEqual((got.error, got.status, got.settings, got.kind), ("", "new", p.settings, "steady"))
        for name, kind, words in (("Ridge", "steady", "already"), ("a b", "steady", "spaces"), ("x", "solar", "no pages yet"),
                                  ("x", "nonsense", "no pages yet")):
            with self.assertRaisesRegex(project.ProjectError, words):
                project.create(self.dir, name, kind)
        self.assertEqual(os.listdir(self.dir), ["ridge"])

    def test_what_is_shown(self):
        p = project.create(self.dir, "ridge", "steady")
        p.status, p.plotfile, p.ran = "steady", "plt00010", dict(p.settings)
        self.assertEqual(p.shown_status(), "new")                              # its plotfile is gone
        os.makedirs(p.plot_path())
        open(os.path.join(p.plot_path(), "Header"), "w").close()
        self.assertTrue(p.has_result())
        p.settings["speed"] = 9.0
        self.assertEqual((p.shown_status(), p.has_result()), ("changed", False))
        p.settings["speed"] = 8.0
        p.status = "not steady"
        p.iterations = 6000
        self.assertEqual(p.longer(), 12000)
        p.status = "running"
        p.save()
        self.assertEqual(project.load(p.folder).status, "stopped")             # the window that ran it is gone

    def test_files_that_are_refused(self):
        """A damaged or edited file is listed with the reason, and stays as it is."""
        p = project.create(self.dir, "ridge", "steady")
        path = os.path.join(p.folder, project.FILE)
        with open(path, encoding="utf-8") as handle:
            good = json.load(handle)
        for text, words in (("{", "Expecting"), ("[]", "not a project file"), ("[" * 100000, "steer_project"),
                            (json.dumps(dict(good, steer_project=2)), "this version"),
                            (json.dumps(dict(good, type="boat")), "type"), (json.dumps(dict(good, type=["steady"])), "type"),
                            (json.dumps(dict(good, status="fine")), "status"),
                            (json.dumps(dict(good, plotfile="../../x")), "plotfile"),
                            (json.dumps(dict(good, iterations=-1)), "iteration"),
                            (json.dumps(dict(good, last_run="noon")), "noon"),
                            (json.dumps(dict(good, message=5)), "message"),
                            (json.dumps(dict(good, settings={"sped": 1})), "unknown setting sped"),
                            (json.dumps(dict(good, ran={"width_km": [4]})), "width_km"),
                            (" " * (project.MAX_BYTES + 1), "too large")):
            self.write(os.path.join("ridge", project.FILE), text)
            got, = project.projects(self.dir)
            self.assertEqual(got.status, "unreadable", text[:40])
            self.assertIn(words, got.error)
            self.assertFalse(got.has_result())
            with open(path, encoding="utf-8") as handle:
                self.assertEqual(handle.read(), text)

    def test_a_file_changed_after_the_run(self):
        path = self.write("mast.txt", "10 6 230\n200 12 250\n")
        p = project.create(self.dir, "ridge", "steady")
        p.settings.update(given(wind_from="file", wind_file=path, roughness_file="/not/used"))
        p.ran, p.files, p.status, p.plotfile = dict(p.settings), settings.file_stamps(p.settings), "steady", "plt00010"
        self.assertEqual(list(p.files), ["wind_file"])
        os.makedirs(os.path.join(p.run_dir, "plt00010"))
        open(os.path.join(p.run_dir, "plt00010", "Header"), "w").close()
        p.save()
        self.assertEqual(project.load(p.folder).shown_status(), "steady")
        self.write("mast.txt", "10 20 100\n200 25 100\n")
        self.assertEqual(project.load(p.folder).shown_status(), "changed")
        os.remove(path)                                                         # gone: the result is still of these settings
        self.assertEqual(project.load(p.folder).shown_status(), "steady")
        for wrong in ([1], {"wind_file": 5}, {"wind_file": [1.5, 2]}, {"other": [1, 2]}):
            p.files = wrong
            p.save()
            self.assertIn("list of files", project.load(p.folder).error)

    def test_the_working_folder(self):
        p = project.create(self.dir, "ridge", "steady")
        file = self.write("a.txt", "")
        for path, words in (("", "Choose a folder"), ("projects", "whole path"), (file, "a file"), (p.folder, "itself a project"),
                            (file + "/x", "cannot write")):
            self.assertIn(words, project.check_folder(path), path)
            with self.assertRaises(project.ProjectError):
                project.open_folder(path)
        new = os.path.join(self.dir, "a", "b")
        self.assertEqual(project.open_folder(" %s " % new), new)
        self.assertTrue(os.path.isdir(new))

    def test_the_list_and_the_times(self):
        for name, last in (("b", None), ("A", None), ("c", "2026-12-20T09:15:00"), ("d", "2026-12-21T09:15:00")):
            p = project.create(self.dir, name, "steady")
            p.last_run = last
            p.save()
        os.mkdir(os.path.join(self.dir, "photos"))
        self.assertEqual([p.name for p in project.projects(self.dir)], ["d", "c", "A", "b"])
        day = datetime.date(2026, 12, 21)
        self.assertEqual([project.when(t, day) for t in (None, "2026-12-21T09:05:00", "2026-12-20T23:59:00",
                                                         "2026-12-02T10:00:00", "2025-03-03T10:00:00")],
                         ["Never", "Today, 09:05", "Yesterday, 23:59", "2 Dec, 10:00", "3 Mar 2025"])

    def test_the_outcome(self):
        def ends(text, quick=False):
            return project.outcome(self.write("log", text), quick)
        steady = "steer: steady after 120 iterations: r = 9e-05"
        self.assertEqual(ends("steer: wrote plt00000\n%s\nsteer: wrote plt00120\n" % steady), ("steady", steady, "plt00120", 120))
        self.assertEqual(ends("steer: wrote plt00000\n%s\n" % steady)[0], "failed")        # not the first guess's file
        self.assertEqual(ends("steer: not steady after 6000 iterations\nsteer: wrote plt06000\n")[0], "not steady")
        self.assertEqual(ends("steer: diverged after 7 iterations\n")[0], "diverged")
        self.assertEqual(ends("steer: wrote fast_plt00000\n", True), ("quick", "", "fast_plt00000", 0))
        self.assertEqual(ends("steer: wrote plt00000\n")[0], "failed")
        self.assertEqual(project.outcome(self.dir + "/none", True)[0], "failed")


def hill(path, zone=12, half=6000.0, height=400.0, slope=0.0, hole=None):
    """An ESRI ASCII grid in UTM metres: a Gaussian hill at the site on ground at 1500 m, rising by ``slope`` eastward.
    ``hole``: a value put at the site."""
    e, n = (float(v) for v in geo.latlon_to_utm(LAT, LON, zone)[:2])
    x = np.arange(-half, half + 1.0, 100.0)
    z = 1500.0 + slope * x[None, :] + height * np.exp(-(x[None, :] ** 2 + x[:, None] ** 2) / (2.0 * 600.0 ** 2))
    if hole is not None:
        z[len(x) // 2, len(x) // 2] = hole
    with open(path, "w", encoding="utf-8") as out:
        out.write("ncols %d\nnrows %d\nxllcenter %.3f\nyllcenter %.3f\ncellsize 100\nNODATA_value -9999\n"
                  % (len(x), len(x), e - half, n - half))
        np.savetxt(out, z[::-1], fmt="%.2f")
    return path


class PrepareBase(Folder):
    """A project over a hill, with a land cover server of the test."""

    def setUp(self):
        super().setUp()
        self.p = project.create(self.dir, "ridge", "steady")
        self.server = MapServer()

    def prepare(self, **changes):
        changes.setdefault("terrain_file", self.dir + "/hill.asc")
        if not os.path.isfile(self.dir + "/hill.asc"):
            hill(self.dir + "/hill.asc")
        self.p.settings = given(detail="coarse", **changes)
        return prepare.prepare(self.p, {"executable": "steer", "ranks": 1}, map_opener=self.server)

    def deck(self, name="inputs"):
        with open(os.path.join(self.p.run_dir, name), encoding="utf-8") as handle:
            return dict([t.strip() for t in line.split("#")[0].split("=", 1)] for line in handle if "=" in line.split("#")[0])

    def points(self, name, value, half=6000.0, degrees=True, step=200.0):
        """An x y value file over the site: value(x, y), with x, y in metres from it."""
        x, y = (a.ravel() for a in np.meshgrid(np.arange(-half, half + 1, step), np.arange(-half, half + 1, step)))
        e, n = (float(v) for v in geo.latlon_to_utm(LAT, LON, 12)[:2])
        px, py = x + e, y + n
        if degrees:
            lat, lon = geo.utm_to_latlon(px, py, 12)
            px, py = lon, lat
        path = os.path.join(self.dir, name)
        np.savetxt(path, np.column_stack([px, py, np.broadcast_to(value(x, y), x.shape)]), fmt="%.7f")
        return path

    def refused(self, words, **changes):
        with self.assertRaisesRegex(prepare.PrepareError, words):
            self.prepare(**changes)
        return False


class PrepareTests(PrepareBase):
    def test_the_land_cover_case(self):
        got = self.prepare(direction=270)
        self.assertFalse(got.result.errors)
        self.assertAlmostEqual(got.relief, 400.0, delta=5.0)
        deck = self.deck()
        self.assertEqual(float(deck["mesh.prob_hi"].split()[2]), 1600.0 if got.relief <= 400.0 else 1700.0)
        with open(self.p.case_file, encoding="utf-8") as handle:
            level = yaml.safe_load(handle)["terrain"]["border"]["level"]
        self.assertAlmostEqual(level, 1500.0, delta=2.0)             # the plain west of the hill, not the domain's mean
        self.assertEqual(int(deck["steady.max_iterations"]), 6000)
        # west wind: the ground upwind is all shrubs (class 52, 0.3 m)
        self.assertAlmostEqual(float(deck["bc.inflow_z0"]), 0.3, delta=0.02)
        self.prepare()
        self.assertEqual(len(self.server.asked), 1)                 # kept for the same site
        self.prepare(lon=LON + 0.001)
        self.assertEqual(len(self.server.asked), 2)
        with open(self.p.case_file, encoding="utf-8") as handle:
            self.assertEqual(yaml.safe_load(handle)["surface"]["roughness_map"]["file"], "data/land_cover.asc")

    def test_stable_and_quick(self):
        self.assertFalse(self.prepare(air="stable", speed=4.0, ground="grass").result.errors)
        self.assertFalse(self.prepare(method="quick").result.errors)

    def test_the_rim_is_at_the_ground_the_wind_comes_over(self):
        """On a slope of 0.1 up to the east the ground outside the area is 200 to 263 m below or above the centre's."""
        s = given(detail="coarse", terrain_file=self.dir + "/slope.asc", direction=270.0)
        hill(s["terrain_file"], height=0.0, slope=0.1)
        half = 0.5 * settings.domain_size(s)[0]
        middle = 0.1 * 0.5 * (2000.0 + half)
        for direction, level in ((270.0, 1500.0 - middle), (90.0, 1500.0 + middle), (0.0, 1500.0),
                                 (225.0, 1500.0 - 0.5 * middle)):
            self.assertAlmostEqual(prepare.rim_level(dict(s, direction=direction), s["terrain_file"]), level, delta=8.0)

    def test_the_wind_over_a_rough_map(self):
        """The checks with 5 z0 and of the calm night use the ground upwind: evergreen forest, 1.3 m."""
        self.server.change = lambda codes: np.full_like(codes, 42)
        self.refused("2 m is too close to ground as rough as this .1.3 m upwind.. Give the wind at 7 m or higher", height=2.0)
        self.refused("mixes the air", air="stable", speed=4.5)
        self.assertFalse(self.prepare(height=7.0).result.errors)

    def test_the_roughness_upwind(self):
        """West of the site shrubs (0.3 m), east of it grass (0.1 m): what the Wind page shows is what the case takes."""
        for source, direction, z0 in (("described", 270.0, 0.3), ("described", 90.0, 0.1), ("column", 270.0, 0.28)):
            s = given(direction=direction, wind_from=source)
            got, why = prepare.upwind_roughness(s, self.p.data_dir, self.server)
            self.assertAlmostEqual(got, z0, delta=0.02)
            self.assertEqual(why, "")
            self.prepare(direction=direction, wind_from=source)
            self.assertAlmostEqual(float(self.deck()["bc.inflow_z0"]) / got, 1.0, delta=0.005)
        self.assertEqual(len(self.server.asked), 1)                              # one map serves all directions
        self.server.change = lambda codes: np.full_like(codes, 42)
        got, why = prepare.upwind_roughness(given(height=3.0, width_km=5), self.p.data_dir, self.server)
        self.assertAlmostEqual(got, 1.3, delta=0.01)
        self.assertIn("too close to ground as rough as this (1.3 m upwind)", why)
        self.server.change = lambda codes: 1 / 0
        with self.assertRaises(ZeroDivisionError):
            prepare.upwind_roughness(given(width_km=6), self.p.data_dir, self.server)
        with self.assertRaises(prepare.Cancelled):
            prepare.upwind_roughness(given(), self.p.data_dir, self.server, lambda: True)

    def test_the_wind_from_a_file(self):
        path = self.write("mast.txt", "10 6 230 300\n200 12 250 303\n")
        got = self.prepare(wind_from="file", wind_file=path, speed="", direction="")
        self.assertFalse(got.result.errors)
        deck = self.deck()
        name = deck["bc.inflow_file"].strip('"')
        rows = np.loadtxt(os.path.join(self.p.run_dir, name))
        at = rows[np.argmin(np.abs(rows[:, 0] - 10.0))]
        self.assertAlmostEqual(math.hypot(at[1], at[2]), 6.0, places=5)
        # from 230 degrees of true north, by the turn of the grid at the site
        turn = float(geo.grid_convergence(LAT, LON, 12))
        self.assertAlmostEqual(math.degrees(math.atan2(-at[1], -at[2])) % 360.0, 230.0 - turn, places=4)
        z0 = prepare.upwind_roughness(given(direction=240), self.p.data_dir, self.server)[0]
        self.assertAlmostEqual(float(deck["bc.inflow_z0"]) / z0, 1.0, delta=0.005)          # as for 240 degrees
        self.server.change = lambda codes: np.full_like(codes, 42)
        self.p.settings = None
        import shutil
        shutil.rmtree(self.p.data_dir)
        self.refused("lowest height of the wind file, 5 m is too close", wind_from="file",
                     wind_file=self.write("low.txt", "5 6 230\n200 12 250\n"))

    def test_the_temperature_of_a_calm_night(self):
        """Held or solved, the same wind, temperature and turbulence arrive; only what the solver does with theta differs."""
        decks, tables = [], []
        for how, name in (("frozen", "frozen"), ("solved", "capped")):
            got = self.prepare(air="stable", speed=4.0, temperature=how)
            self.assertFalse(got.result.errors)
            decks.append(self.deck())
            self.assertEqual(decks[-1]["abl.theta"], name)
            tables.append(np.loadtxt(os.path.join(self.p.run_dir, decks[-1]["bc.inflow_file"].strip('"'))))
        z = np.array([2.0, 10.0, 50.0, 200.0, 900.0])
        for n in range(1, 5):
            a, b = (np.interp(z, t[:, 0], t[:, n]) for t in tables)
            np.testing.assert_allclose(a, b, rtol=2e-3)
        self.assertAlmostEqual(float(decks[1]["bc.zhi_theta_grad"]), 0.0033, places=9)
        self.assertAlmostEqual(float(decks[0]["bc.inflow_z0"]) / float(decks[1]["bc.inflow_z0"]), 1.0, delta=0.005)
        file = self.write("mast.txt", "10 6 230 300\n200 12 250 303\n")
        self.assertFalse(self.prepare(wind_from="file", wind_file=file, temperature="solved").result.errors)
        self.assertEqual((self.deck()["abl.theta"], round(float(self.deck()["bc.zhi_theta_grad"]), 6)), ("capped", 0.0033))

    def test_the_temperature_that_arrives_over_a_valley(self):
        """The rim stands 400 m over the lowest ground, where the sounding starts: the table, which starts at the rim, holds
        the sounding's temperature at the same altitude."""
        hill(self.dir + "/hill.asc", height=-400.0)
        path = self.write("mast.txt", "10 6 270 300\n200 12 270 303\n")
        for changes, ground in ((dict(air="stable", speed=3.0, direction=270.0), 304.0), (dict(wind_from="file", wind_file=path), 300.0)):
            self.assertFalse(self.prepare(temperature="solved", **changes).result.errors)
            deck = self.deck()
            table = np.loadtxt(os.path.join(self.p.run_dir, deck["bc.inflow_file"].strip('"')))
            heights, theta = (np.array(deck[k].split(), dtype=float) for k in ("bc.theta_profile_z", "bc.theta_profile"))
            self.assertAlmostEqual(table[0, 3], ground, delta=0.06)
            z = np.array([0.0, 50.0, 200.0, 700.0])
            np.testing.assert_allclose(np.interp(z, table[:, 0], table[:, 3]), np.interp(400.0 + z, heights, theta), atol=0.1)

    def test_a_rise_between_the_top_over_the_rim_and_the_top(self):
        hill(self.dir + "/hill.asc", height=-400.0)
        path = self.write("high.txt", "10 5 270 290\n1350 9 270 290\n1600 9 270 296\n")
        self.assertFalse(self.prepare(wind_from="file", wind_file=path).result.errors)
        table = np.loadtxt(os.path.join(self.p.run_dir, self.deck()["bc.inflow_file"].strip('"')))
        self.assertGreater(table[-1, 0], 1350.0)
        self.assertEqual(set(table[:, 3]), {300.0})

    def test_the_column_model(self):
        self.assertFalse(self.prepare(wind_from="column", direction=270).result.errors)
        deck = self.deck(os.path.join("column", "inputs"))
        self.assertEqual((deck["abl.drive"], float(deck["init.column_target_height"])), ("geostrophic_column", 10.0))
        self.assertAlmostEqual(math.hypot(float(deck["init.column_target_u"]), float(deck["init.column_target_v"])), 8.0, places=6)
        # near 0.3 m of the shrubs; a little less, as the wind aloft turns and has come over some of the grass
        self.assertAlmostEqual(float(deck["bc.surface_z0"]), 0.28, delta=0.02)
        self.assertAlmostEqual(float(deck["forcing.latitude"]), LAT, delta=0.02)

    def test_downloads_at_once(self):
        """Two areas fetched at the same time leave the file of one of them, whole, with its own box beside it."""
        import threading
        north, east = np.meshgrid(1.0 - np.arange(1201) / 1200.0, np.arange(1201) / 1200.0, indexing="ij")
        tiles = dem_tests.Server({(43, o): np.rint(1000.0 * north).astype(">i2").tobytes() for o in (-114, -113)})
        found, cache = [], os.path.join(self.dir, "cache")

        def fetch(width):
            try:
                found.append(prepare.terrain(given(width_km=width), self.p.data_dir, cache, tiles).x[-1])
            except Exception as err:
                found.append(err)
        threads = [threading.Thread(target=fetch, args=(w,)) for w in (8, 6, 4, 7, 5)]
        for t in threads:
            t.start()
        for t in threads:
            t.join()
        self.assertEqual(sorted(round(x) for x in found), [round(0.5 * 1.45 * 1000.0 * w / 0.76) for w in (4, 5, 6, 7, 8)])
        with self.assertRaises(prepare.Cancelled):
            prepare.terrain(given(), self.p.data_dir, cache, tiles, cancelled=lambda: True)

    def test_the_trees(self):
        trees = self.points("trees.xyz", lambda x, y: np.where(x < 0.0, 15.0, 0.0))
        self.assertFalse(self.prepare(forest=True, tree_file=trees, density="dense").result.errors)
        x, y, h = np.loadtxt(os.path.join(self.p.data_dir, "tree_height.xyz")).T
        np.testing.assert_array_equal(h, np.where(x < -1.0, 15.0, 0.0))      # in metres from the site
        self.assertAlmostEqual(float(np.min(np.hypot(x, y))), 0.0, delta=0.5)
        leaves = np.loadtxt(os.path.join(self.p.data_dir, "leaf_area.xyz"))[:, 2]
        np.testing.assert_array_equal(leaves, np.where(h > 0.0, 5.0, 0.0))

    def test_the_users_roughness(self):
        """The arriving wind takes the mean of ln z0: sqrt(0.01 x 0.25) = 0.05 m over halves of 0.01 and 0.25 m."""
        z0 = self.points("z0.xyz", lambda x, y: np.where(x < -1.0, 0.01, 0.25), half=6100.0, degrees=False)
        self.prepare(ground="file", roughness_file=z0)
        name, = [f for f in os.listdir(self.p.run_dir) if "rough" in f]
        x, _, got = np.loadtxt(os.path.join(self.p.run_dir, name)).T        # what the solver reads: metres from the site
        self.assertTrue(np.all(np.abs(x) < 3000.0))
        np.testing.assert_allclose(got, np.where(x < -1.0, 0.01, 0.25), rtol=1e-6)
        self.assertAlmostEqual(float(self.deck()["bc.inflow_z0"]), 0.05, delta=0.002)

    def test_wrong_files(self):
        flat = lambda v: (lambda x, y: np.full(x.shape, float(v)))                          # noqa: E731
        many = dict(forest=True)
        self.refused("must be between 0 and 120 m", tree_file=self.points("a.xyz", flat(150)), **many)
        self.refused("must be between 0 and 120 m", tree_file=self.points("b.xyz", flat(-1)), **many)
        self.refused("no trees", tree_file=self.points("c.xyz", flat(0)), **many)
        self.refused("needs at least 16", tree_file=self.write("d.xyz", "10 20 5\n" * 30), **many)
        self.refused("does not reach the whole site", tree_file=self.points("e.xyz", flat(9), half=1500.0), **many)
        self.refused("not a finite number|number", tree_file=self.write("f.xyz", "-113.02 43.4 nan\n" * 30), **many)
        self.refused("ree height file", tree_file=self.write("g.xyz", "tall trees here\n"), **many)
        self.refused("between 0.0001 and 1.5 m", ground="file", roughness_file=self.points("h.xyz", flat(2.0)))
        self.refused("4 m or higher", ground="file", roughness_file=self.points("i.xyz", flat(0.7)), height=3.0)
        self.refused("does not reach the whole site", terrain_file=hill(self.dir + "/small.asc", half=1500.0))
        self.refused("in metres", terrain_file=hill(self.dir + "/cm.asc", height=70000.0))
        strange = given(terrain_file=hill(self.dir + "/fill.asc", hole=-3.4028235e38))
        with self.assertRaisesRegex(prepare.PrepareError, "between -12000 and 9000 m"):
            prepare.terrain(strange, self.p.data_dir)
        self.refused(".", terrain_file=strange["terrain_file"])
        self.refused(".", terrain_file=self.write("junk.asc", "ncols many\n"))
        self.refused(".", terrain_file=self.write("junk.tif", "II not a tiff"))
        self.refused("between 0.5 and 60", speed=99.0)                # the settings are checked here too
        self.assertFalse(os.path.exists(os.path.join(self.p.run_dir, "inputs")))

    def test_the_download_and_the_map(self):
        """The map's ground is the tiles' plane: 1000 m a degree of latitude, 2400 m a degree of longitude."""
        north, east = np.meshgrid(1.0 - np.arange(1201) / 1200.0, np.arange(1201) / 1200.0, indexing="ij")
        tiles = dem_tests.Server({(43, o): np.rint(1000.0 * north + 2400.0 * (east + o + 114)).astype(">i2").tobytes()
                                  for o in (-114, -113)})
        cache = os.path.join(self.dir, "cache")
        s = given()
        ground = prepare.terrain(s, self.p.data_dir, cache, tiles)
        self.assertEqual((ground.z.shape, len(tiles.requests)), ((161, 161), 2))
        lat, lon = geo.utm_to_latlon(*(a + o for a, o in zip(np.meshgrid(ground.x, ground.y),
                                                             geo.latlon_to_utm(LAT, LON, 12)[:2])), 12)
        np.testing.assert_allclose(ground.z, 1000.0 * (lat - 43.0) + 2400.0 * (lon + 114.0), atol=0.6)
        prepare.terrain(s, self.p.data_dir, cache, tiles)
        self.assertEqual(len(tiles.requests), 2)
        with self.assertRaisesRegex(prepare.PrepareError, "^The elevation data did not download. Check the internet"):
            prepare.terrain(dict(s, lat=45.5), self.p.data_dir, cache, tiles)
        with self.assertRaisesRegex(prepare.PrepareError, "Choose a place"):
            prepare.terrain(dict(s, lat=None), self.p.data_dir, cache, tiles)

    def test_a_run_leaves_nothing_for_the_next(self):
        run = self.p.run_dir
        for name in ("plt00010", "chk00010", "turb00010", "fast_plt00000", "plt_level1_00010", "plt_mine", "notes"):
            os.makedirs(os.path.join(run, name))
            open(os.path.join(run, name, "Header"), "w").close()
        os.makedirs(os.path.join(run, "plt00020"))                    # no Header: not steer's
        prepare.clear_outputs(run)
        self.assertEqual(sorted(os.listdir(run)), ["notes", "plt00020", "plt_mine"])

    def test_a_longer_run(self):
        self.p.settings = given(detail="coarse", ground="grass", terrain_file=hill(self.dir + "/hill.asc"))
        prepare.prepare(self.p, {"executable": "steer", "ranks": 1}, iterations=12000)
        self.assertEqual(self.deck()["steady.max_iterations"], "12000")


class ResultBase(Folder):
    """A wind from 240 degrees of the grid, 0.8 m/s per metre above the ground: 8 m/s at 10 m, 32 at 40."""

    def setUp(self):
        super().setUp()
        self.p = project.create(self.dir, "ridge", "steady")
        library_tests.uniform_run(self.p.run_dir, 240.0, 8.0, k=1.5, sloped=True)
        half = 0.5 * library_tests.DX * library_tests.NX
        with open(os.path.join(self.p.run_dir, "case_resolved.yaml"), "w", encoding="utf-8") as out:
            case, _ = validate({"case": {"name": "run"}, "domain": {"center_lat_lon": [LAT, LON], "half_width": half,
                                                                    "top": 1000.0},
                                "mesh": {"preset": "coarse"}, "surface": {"roughness": 0.1},
                                "wind": {"speed": 8.0, "height": 10.0, "direction": 240.0}})
            yaml.safe_dump(case, out)
        self.half = half
        self.done(0.0015 * half)

    def done(self, width, method="full"):
        self.p.ran = dict(self.p.settings, width_km=width, length_km=width, method=method)
        self.p.settings, self.p.status, self.p.plotfile = dict(self.p.ran), "steady", "plt00010"


class ResultTests(ResultBase):
    def test_the_fields(self):
        r = results.Results(self.p)
        np.testing.assert_allclose(r.at(10.0)["speed"], 8.0, rtol=1e-9)
        np.testing.assert_allclose(r.at(40.0)["speed"], 32.0, rtol=1e-9)
        # sqrt(2 x 1.5 / 3) = 1 m/s of 8 m/s
        np.testing.assert_allclose(r.at(10.0)["turbulence"], 12.5, rtol=1e-9)
        self.assertTrue(math.isnan(results.turbulence(np.array([1.0]), np.array([0.4]))[0]))

    def test_a_reading_is_from_true_north(self):
        got = results.Results(self.p).read(0.0, 0.0, 10.0)
        turn = math.degrees(math.atan(math.tan(math.radians(LON + 111.0)) * math.sin(math.radians(LAT))))
        self.assertAlmostEqual(turn, -1.388, places=3)
        self.assertAlmostEqual(got["direction"], 240.0 + turn, places=2)
        self.assertAlmostEqual(got["speed"], 8.0, places=6)
        self.assertAlmostEqual(got["turbulence"], 12.5, places=6)

    def test_the_area_only(self):
        r = results.Results(self.p)
        i, j = r.inside()
        self.assertTrue(0 < r.x[i].size < r.x.size and np.all(np.abs(r.x[i]) <= r.half[0]))
        for x, y in ((r.half[0] * 1.01, 0.0), (0.0, -r.half[1] * 1.01), (math.nan, 0.0)):
            with self.assertRaisesRegex(results.ResultError, "outside the area"):
                r.read(x, y, 10.0)
        self.assertEqual(r.span("turbulence", 10.0)[2], False)
        level = r.at(10.0)["turbulence"]
        level[r.x.size // 2, r.y.size // 2] = 400.0                  # one calm spot does not set the scale
        low, high, more = r.span("turbulence", 10.0)
        self.assertTrue(low < 12.6 and high < 400.0 and more)
        r.at(10.0)["speed"][0, 0] = 99.0                             # in the rim
        self.assertAlmostEqual(r.span("speed", 10.0)[1], 8.0, places=6)

    def test_the_exports(self):
        r = results.Results(self.p)
        out = os.path.join(self.dir, "out")
        os.makedirs(out)
        files = [os.path.basename(f) for f in r.export("grid", out, "a", 10.0)]
        self.assertIn("a_vel.tif", files)
        self.assertTrue(any("turb" in f for f in files))
        with open(os.path.join(out, "a_vel.asc"), encoding="utf-8") as handle:
            head = dict(handle.readline().split() for _ in range(6))
        self.assertEqual(int(head["ncols"]), r.x[r.inside()[0]].size)
        self.assertEqual([os.path.basename(f) for f in r.export("earth", out, "a", 10.0)], ["a.kmz"])

    def test_no_result(self):
        self.p.plotfile = None
        with self.assertRaisesRegex(results.ResultError, "no result yet"):
            results.Results(self.p)
        self.p.plotfile = "plt00010"
        with open(os.path.join(self.p.plot_path(), "Header"), "w", encoding="utf-8") as out:
            out.write("HyperCLaw-V1.1\n")
        with self.assertRaisesRegex(results.ResultError, "cannot be read"):
            results.Results(self.p)
        library_tests.uniform_run(self.p.run_dir, 240.0, 8.0, nan=True)
        with self.assertRaisesRegex(results.ResultError, "not numbers"):
            results.Results(self.p)


if __name__ == "__main__":
    unittest.main()
