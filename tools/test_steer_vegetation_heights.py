"""Tests of heights above the vegetation (CTest steer_vegetation_heights_selftest): wind.height_above of the case tool
(steer_case/displacement.py) and --heights-above of the wind library (steer_library/vegetation.py).

The reference is WindNinja's log law, ln((z_v + h - d) / z0) at z_v above vegetation h = 10 z0 high with d = 0.75 h,
written out here, not taken from the module. The solver's interpolation is checked against a search of every point.

    cd tools && python3 -m unittest -v test_steer_vegetation_heights
"""
import contextlib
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

import test_steer_forecast as fore  # noqa: E402
import test_steer_library as runs  # noqa: E402
import test_steer_stations as sta  # noqa: E402
from steer_case import displacement, wind  # noqa: E402
from steer_library import Library, LibraryError, build, forecast, grids, station_kml, stations, vegetation  # noqa: E402
from test_steer_case import CaseDir, base_case, changed  # noqa: E402

KAPPA = 0.41


def windninja(ustar, z_v, z0):
    """WindNinja's neutral log law at z_v above the vegetation."""
    h = 10.0 * z0
    return ustar / KAPPA * math.log((z_v + h - 0.75 * h) / z0)


class OffsetTests(unittest.TestCase):
    def test_the_two_laws_give_one_wind(self):
        for z0 in (0.0002, 0.01, 0.5, 2.0):
            for z_v in (0.5, 6.096, 10.0, 80.0):
                z = z_v + displacement.offset(z0)
                self.assertAlmostEqual(wind.log_law_speed(0.4, z, z0), windninja(0.4, z_v, z0), places=12)

    def test_by_hand(self):
        self.assertAlmostEqual(displacement.offset(2.0), 3.0, places=12)           # 10 m above a 20 m forest is 13 m
        np.testing.assert_allclose(displacement.offset(np.array([0.01, 0.5])), [0.015, 0.75], rtol=1e-12)


class CaseTests(CaseDir):
    def test_the_deck_has_windninjas_friction_velocity(self):
        """8 m/s at 10 m above 20 m trees: u* = 0.41 x 8 / ln(15 / 2)."""
        raw = changed(base_case(), surface__roughness=2.0, wind__height_above="vegetation")
        deck, result = self.deck(raw)
        self.assertAlmostEqual(float(deck["bc.inflow_ustar"][0]), 0.41 * 8.0 / math.log(7.5), places=6)
        self.assertIn("10 m above the vegetation is 13 m above STEER's ground", " ".join(result.notes))
        self.assertIn("8 m/s at 13 m", result.summary)

    def test_the_roughness_upwind_counts(self):
        raw = changed(base_case(), surface__roughness=0.03, wind__upstream_roughness=1.0, wind__height_above="vegetation")
        deck, _ = self.deck(raw)
        self.assertAlmostEqual(float(deck["bc.inflow_ustar"][0]), 0.41 * 8.0 / math.log((10.0 + 2.5) / 1.0), places=6)

    def test_the_resolved_case_holds_the_converted_height(self):
        raw = changed(base_case(), surface__roughness=2.0, wind__height_above="vegetation")
        deck, result = self.deck(raw)
        with open(os.path.join(result.case_dir, "case_resolved.yaml"), encoding="utf-8") as fh:
            resolved = yaml.safe_load(fh)
        self.assertEqual((resolved["wind"]["height"], resolved["wind"]["height_above"]), (13.0, "ground"))
        again, _ = self.deck(changed(base_case(), case__name="again", surface__roughness=2.0, wind__height=13.0))
        self.assertEqual(again, deck)

    def test_ground_is_the_default_and_changes_nothing(self):
        deck, result = self.deck(base_case())
        named, _ = self.deck(changed(base_case(), case__name="named", wind__height_above="ground"))
        self.assertEqual(named, deck)
        self.assertAlmostEqual(float(deck["bc.inflow_ustar"][0]), 0.41 * 8.0 / math.log(10.03 / 0.03), places=6)
        self.assertNotIn("above the vegetation", " ".join(result.notes))

    def test_a_column_run_reaches_the_wind_at_the_raised_height(self):
        raw = changed(base_case(), surface__roughness=2.0, wind__height_above="vegetation", wind__drive="geostrophic_column",
                      atmosphere__latitude=40.0)
        deck, _ = self.deck(raw, "column/inputs")
        self.assertEqual(float(deck["init.column_target_height"][0]), 13.0)

    def test_stable_air_from_the_time_takes_the_raised_height(self):
        """The class table asks for the wind at 10 m: 8 m/s at 13 m over z0 = 2 m is less there."""
        raw = changed(base_case(), surface__roughness=2.0, wind__height_above="vegetation", domain__center_lat_lon=[40.0, -105.0],
                      stability__time="2026-07-01 12:00", stability__utc_offset=-7, stability__air_temperature=25.0)
        result = self.build(raw)
        same = self.build(changed(raw, case__name="s", wind__height=13.0, wind__height_above=None))
        self.assertEqual(result.plan.air.speed_10m, same.plan.air.speed_10m)
        self.assertIn("stability.time takes the wind at 10 m above STEER's ground", " ".join(result.notes))
        self.assertLess(result.plan.air.speed_10m, 7.9)

    def test_refusals(self):
        def problems(**keys):
            return "\n".join(self.refused(changed(base_case(), wind__height_above="vegetation", **keys)))
        self.assertIn("wind.height_above", "\n".join(self.refused_key("canopy")))
        self.assertIn("vegetation: not with wind.upstream_roughness = auto", problems(wind__upstream_roughness="auto"))
        self.assertIn("vegetation: not with wind.speed_grid", problems(wind__speed_grid="a.asc", wind__direction_grid="b.asc"))
        self.assertIn("vegetation: not with wind.profile = low_level_jet", problems(wind__profile="low_level_jet",
                                                                                 wind__height=200.0))
        with open(os.path.join(self.dir, "t.dat"), "w", encoding="utf-8") as fh:
            fh.write("0 0 0 300\n100 8 0 300\n1000 9 0 300\n")
        self.assertIn("vegetation has no effect without wind.height",
                      problems(wind__profile="table", wind__table="t.dat", wind__speed=None, wind__height=None))
        self.assertIn("surface.roughness: required", problems(surface__roughness=None))
        for name in ("height_file", "patches_file"):
            keys = {"surface__canopy__" + name: "h.xyz"}
            self.assertIn("vegetation: with a canopy, give wind.upstream_roughness", problems(**keys))
            self.assertNotIn("with a canopy, give", problems(wind__upstream_roughness=2.0, wind__profile="low_level_jet", **keys))

    def test_a_refusal_has_the_converted_height_explained(self):
        """12 m is above the 10 m given, and below the 13 m that the check reads."""
        keys = dict(surface__roughness=2.0, wind__profile="gryning", wind__boundary_layer_height=12.0, atmosphere__latitude=40.0)
        text = "\n".join(self.refused(changed(base_case(), wind__height_above="vegetation", **keys)))
        self.assertIn("(13 m)", text)
        self.assertIn("10 m above the vegetation is 13 m above STEER's ground", text)

    def refused_key(self, value):
        from steer_case.errors import CaseError
        from steer_case.schema import validate
        with self.assertRaises(CaseError) as caught:
            validate(changed(base_case(), wind__height_above=value))
        return caught.exception.problems


class InterpolationTests(unittest.TestCase):
    @staticmethod
    def brute(px, py, value, x, y, count, power):
        """The solver's rule, one point at a time: ties go to the point that comes first."""
        out = []
        for a, b in zip(x, y):
            near = sorted(((px[i] - a) ** 2 + (py[i] - b) ** 2, i) for i in range(len(px)))[:count]
            if near[0][0] < 1e-12:
                out.append(value[near[0][1]])
                continue
            w = [d2 ** (-power / 2.0) for d2, _ in near]
            out.append(sum(wi * value[i] for wi, (_, i) in zip(w, near)) / sum(w))
        return out

    def test_against_a_search_of_every_point(self):
        """A regular grid, where the sixth and seventh neighbours tie, and scattered points."""
        rng = np.random.default_rng(3)
        gx, gy = (a.ravel() for a in np.meshgrid(np.arange(12) * 50.0, np.arange(9) * 50.0))
        for px, py in ((gx, gy), (rng.uniform(0, 600, 90), rng.uniform(0, 400, 90))):
            value = rng.uniform(-3, 3, px.size)
            x, y = np.concatenate([gx + 25.0, [px[7], -200.0]]), np.concatenate([gy, [py[7], 900.0]])
            for count, power in ((6, 2.0), (1, 2.0), (4, 1.0)):
                np.testing.assert_allclose(vegetation.interpolate(px, py, value, x, y, count, power),
                                           self.brute(px, py, value, x, y, count, power), rtol=1e-12, atol=1e-13)


class TopTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = tmp.name
        self.run = os.path.join(self.dir, "dir_270")
        os.makedirs(self.run)
        self.x, self.y = np.array([-100.0, 0.0, 100.0]), np.array([-50.0, 50.0])

    def deck(self, text):
        with open(os.path.join(self.run, "inputs"), "w", encoding="utf-8") as fh:
            fh.write(text)

    def points(self, name, value):
        """x y value at the column centres (each takes its own point's value) and around them."""
        with open(os.path.join(self.dir, name), "w", encoding="utf-8") as fh:
            fh.write("# x y value\n")
            for a in (-200.0, -100.0, 0.0, 100.0, 200.0):
                for b in (-150.0, -50.0, 50.0, 150.0):
                    fh.write("%g %g %.17g\n" % (a, b, value(a, b)))

    def top(self):
        from steer_library.index import deck_value
        out, self.trees = vegetation.top(self.run, self.x, self.y, deck_value)
        return out

    def test_one_roughness(self):
        with open(os.path.join(self.dir, "z.xyz"), "wb") as fh:                   # a comment that is not UTF-8
            fh.write(b"# f\xfcr\n" + b"0 0 0.4\n" * 6)
        self.deck("bc.surface_z0_file = ../z.xyz\n")
        np.testing.assert_allclose(self.top(), np.full((3, 2), 0.6), rtol=1e-12)
        self.deck("bc.surface_z0 = 0.4\n")
        np.testing.assert_allclose(self.top(), np.full((3, 2), 0.6), rtol=1e-12)

    def test_a_map_is_read_beside_the_run_and_not_transposed(self):
        self.points("roughness.xyz", lambda a, b: 0.1 + 0.001 * (a + 200.0) + 1.0 * (b > 0.0))
        self.deck("bc.surface_z0_file = ../roughness.xyz\n")
        want = [[1.5 * (0.1 + 0.001 * (a + 200.0) + 1.0 * (b > 0.0)) for b in self.y] for a in self.x]
        np.testing.assert_allclose(self.top(), want, rtol=1e-12)

    def test_between_points_the_logarithm_is_averaged(self):
        """Two points as far from the centre: sqrt(0.01 x 1) = 0.1 m."""
        with open(os.path.join(self.dir, "z.xyz"), "w", encoding="utf-8") as fh:
            fh.write("-10 0 0.01\n10 0 1.0\n")
        self.deck("bc.surface_z0_file = ../z.xyz\nterrain.idw_neighbors = 2\n")
        self.x, self.y = np.array([0.0]), np.array([0.0])
        np.testing.assert_allclose(self.top(), [[0.15]], rtol=1e-12)

    def test_the_decks_neighbours_and_power(self):
        with open(os.path.join(self.dir, "z.xyz"), "w", encoding="utf-8") as fh:
            fh.write("-10 0 0.01\n20 0 1.0\n500 0 7.0\n")
        self.x, self.y = np.array([0.0]), np.array([0.0])
        for count, power, want in ((1, 2.0, 0.01), (2, 1.0, 0.01 ** (2.0 / 3.0)), (2, 2.0, 0.01 ** 0.8)):
            self.deck("bc.surface_z0_file = ../z.xyz\nterrain.idw_neighbors = %d\nterrain.idw_power = %g\n" % (count, power))
            np.testing.assert_allclose(self.top(), [[1.5 * want]], rtol=1e-12)

    def test_a_canopy_counts_where_it_has_leaves(self):
        self.points("h.xyz", lambda a, b: 20.0 if a >= 0.0 else 0.5)
        self.points("lai.xyz", lambda a, b: 3.0 if a > 0.0 else 0.0 if a == 0.0 else 1.0)
        self.deck("bc.surface_z0 = 2.0\ncanopy.type = map\ncanopy.height_file = ../h.xyz\ncanopy.lai_file = ../lai.xyz\n")
        # west: 0.5 m of leaves under 3 m; middle: a height without leaves; east: trees
        np.testing.assert_allclose(self.top(), [[3.0, 3.0], [3.0, 3.0], [20.0, 20.0]], rtol=1e-12)
        self.assertEqual(self.trees.tolist(), [[False, False], [False, False], [True, True]])

    def test_a_column_beside_a_tree_does_not_stand_under_it(self):
        """Three points as far from the centre: one with leaves is a third of the weight, two are two thirds."""
        self.x, self.y = np.array([0.0]), np.array([0.0])
        for leaves, want in (((3.0, 0.0, 0.0), 0.15), ((0.2, 0.1, 0.0), 20.0)):
            for name, values in (("h.xyz", (20.0, 20.0, 20.0)), ("lai.xyz", leaves)):
                with open(os.path.join(self.dir, name), "w", encoding="utf-8") as fh:
                    fh.write("-10 0 %g\n10 0 %g\n0 10 %g\n" % values)
            self.deck("bc.surface_z0=0.1\ncanopy.type=map\ncanopy.height_file=../h.xyz\ncanopy.lai_file=../lai.xyz\n"
                      "terrain.idw_neighbors=3\n")                          # no spaces: as AMReX reads it too
            np.testing.assert_allclose(self.top(), [[want]], rtol=1e-12)

    def refusal(self):
        with self.assertRaises(ValueError) as caught:
            self.top()
        return str(caught.exception)

    def test_refusals(self):
        self.deck("bc.surface_z0 = 0.1\ncanopy.type = patches\n")
        self.assertIn("canopy.type = patches", self.refusal())
        self.deck("bc.surface_z0 = 0.1\ncanopy.type = map\n")
        self.assertIn("no canopy.lai_file", self.refusal())
        self.deck("bc.inflow_z0 = 0.1\n")
        self.assertIn("no bc.surface_z0 or bc.surface_z0_file; --heights-above", self.refusal())
        self.deck("bc.surface_z0_file = ../none.xyz\n")
        self.assertIn("cannot be read", self.refusal())
        for text, words in (("# nothing\n", "no 'x y value' points"), ("0 0 nan\n" * 6, "not finite"),
                            ("0 0 0.1\n", "fewer than terrain.idw_neighbors = 6"), ("0 0 0\n" * 6, "not above 0")):
            with open(os.path.join(self.dir, "z.xyz"), "w", encoding="utf-8") as fh:
                fh.write(text)
            self.deck("bc.surface_z0_file = ../z.xyz\n")
            self.assertIn(words, self.refusal())


class LibraryTests(unittest.TestCase):
    """runs.uniform_run's wind is linear in the height, 8 m/s at 10 m: it is sampled exactly at any height."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = os.path.join(tmp.name, "case")
        runs.write_case(self.dir, [260.0, 280.0])
        for d in (260, 280):
            runs.uniform_run(os.path.join(self.dir, "dir_%d" % d), d, 8.0, sloped=True)
        _, self.x, self.y, _ = runs.mesh()
        self.z0 = np.where(self.x[:, None] > 0.0, 2.0, 0.02) * np.ones(len(self.y))
        with open(os.path.join(self.dir, "roughness.xyz"), "w", encoding="utf-8") as fh:
            for i, a in enumerate(self.x):
                for j, b in enumerate(self.y):
                    fh.write("%g %g %g\n" % (a, b, self.z0[i, j]))
        for d in (260, 280):
            with open(os.path.join(self.dir, "dir_%d" % d, "inputs"), "w", encoding="utf-8") as fh:
                fh.write("bc.surface_z0_file = ../roughness.xyz\nbc.inflow_z0 = 0.05\n")

    def main(self, *argv):
        return runs.quiet_main([str(a) for a in argv])

    def test_each_column_is_read_at_its_own_height(self):
        index = build(self.dir, [10.0, 40.0], above="vegetation")
        self.assertEqual(index["heights_above"], "vegetation")
        lib = Library(self.dir)
        self.assertEqual((lib.above, lib.height_tag), ("vegetation", "veg"))
        self.assertEqual((index["format_version"], index["sectors"][0]["canopy_share"]), (2, 0.0))
        # the reference point (0, 0) is the column of index 3, x = 0: z0 = 0.02 there
        at_ref = 10.0 + 0.03
        self.assertAlmostEqual(index["sectors"][0]["reference_speed"], 0.8 * at_ref, places=12)
        for height in (10.0, 40.0):
            w = lib.wind(260.0, 5.0, height)
            np.testing.assert_allclose(np.hypot(w["u"], w["v"]), 5.0 * (height + 1.5 * self.z0) / at_ref, rtol=1e-12)
        with np.load(os.path.join(self.dir, "wind_library", "grid.npz")) as grid:
            np.testing.assert_allclose(grid["vegetation_top"], 1.5 * self.z0, rtol=1e-12)

    def test_the_default_is_the_ground(self):
        self.assertEqual(build(self.dir, [10.0])["format_version"], 1)
        lib = Library(self.dir)
        self.assertEqual((lib.above, lib.height_tag), ("ground", "agl"))
        w = lib.wind(260.0, 5.0, 10.0)
        np.testing.assert_allclose(np.hypot(w["u"], w["v"]), 5.0, rtol=1e-12)
        with np.load(os.path.join(self.dir, "wind_library", "grid.npz")) as grid:
            self.assertNotIn("vegetation_top", grid)

    def test_an_index_from_before_the_key(self):
        build(self.dir, [10.0])
        path = os.path.join(self.dir, "wind_library", "index.json")
        with open(path, encoding="utf-8") as fh:
            index = json.load(fh)
        del index["heights_above"]
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(index, fh)
        self.assertEqual(Library(self.dir).above, "ground")
        index["heights_above"] = "sea"
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(index, fh)
        with self.assertRaisesRegex(LibraryError, "heights_above 'sea'"):
            Library(self.dir)

    def test_the_range_of_heights_is_above_the_vegetation(self):
        """The first centre is at 2 m: 1 m above grass is below it, although the forest's columns could give it. The
        last is at 60 m: 58 m above the forest is 61 m."""
        with self.assertRaisesRegex(LibraryError, "1 m is below the first cell centre.*1.97 m above its vegetation"):
            build(self.dir, [1.0], above="vegetation")
        build(self.dir, [1.98], above="vegetation")
        with self.assertRaisesRegex(LibraryError, "58 m is above the last cell centre.*57 m above its vegetation"):
            build(self.dir, [58.0], above="vegetation")
        build(self.dir, [58.0])

    def test_vegetation_that_differs_between_runs(self):
        with open(os.path.join(self.dir, "dir_280", "inputs"), "w", encoding="utf-8") as fh:
            fh.write("bc.surface_z0 = 0.5\n")
        with self.assertRaisesRegex(LibraryError, "vegetation differs"):
            build(self.dir, [10.0], above="vegetation")

    def test_other_words_are_refused(self):
        with self.assertRaisesRegex(LibraryError, "--heights-above: 'canopy'"):
            build(self.dir, [10.0], above="canopy")
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            self.main("build", self.dir, "--heights-above", "canopy")

    def test_the_command_line_says_what_the_heights_are_above(self):
        out, resolved = os.path.join(self.dir, "out"), os.path.join(self.dir, "case_resolved.yaml")
        with open(resolved, encoding="utf-8") as fh:
            case = yaml.safe_load(fh)
        case["domain"] = dict(center=[500000.0, 4000000.0], half_width=[1000.0, 1000.0], origin="center", top=1000.0,
                              west=None, east=None, south=None, north=None, utm_zone=None, center_lat_lon=None)
        with open(resolved, "w", encoding="utf-8") as fh:
            yaml.safe_dump(case, fh)
        for above, tag in (("vegetation", "veg"), ("ground", "agl")):
            rc, text, err = self.main("build", self.dir, "--heights", "6.096", "10", "--heights-above", above)
            self.assertEqual((rc, err), (0, ""))
            self.assertIn("heights 6.096, 10 m%s)" % (" above the vegetation" if above == "vegetation" else ""), text)
            self.assertEqual("0 % of the columns stand under trees" in text, above == "vegetation")
            rc, text, err = self.main("query", self.dir, "--direction", 270, "--speed", 5, "--height", "20ft", "--grids", out,
                                      "--atm", "--speed-units", "mph")
            self.assertEqual((rc, err), (0, ""))
            self.assertIn("6.096 m above the %s: u " % above, text)
            self.assertIn("t_270deg_5mps_6p096m_%s.atm" % tag, os.listdir(out))
            rc, text, err = self.main("ensemble", self.dir, "--height", 10, "--directions", 265, "--speeds", 5, "--grids", out)
            self.assertEqual((rc, err), (0, ""))
            self.assertIn("10 m above the %s: mean" % above, text)
            self.assertTrue([f for f in os.listdir(out) if f.startswith("t_ensemble_10m_" + tag)])
            schedule = os.path.join(self.dir, "s.txt")
            with open(schedule, "w", encoding="utf-8") as fh:
                fh.write("2026-08-14T15:00 270 5\n")
            rc, text, err = self.main("atm", self.dir, "--height", 10, "--schedule", schedule, "--grids", out, "--speed-units", "kph")
            self.assertEqual((rc, err), (0, ""))
            self.assertIn("t_10m_%s.atm" % tag, os.listdir(out))

    def test_the_files_of_stations_and_schedules(self):
        path = os.path.join(self.dir, "s.txt")
        for above in ("ground", "vegetation"):
            forecast.write_schedule(path, [], None, "title", 10.0, above)
            with open(path, encoding="utf-8") as fh:
                self.assertIn("10 m above the %s\n" % above, fh.read())

    def test_station_kml(self):
        frame = grids.Georeference((500000.0, 4000000.0), 13, False)
        rows = [stations.Station("A", 0.0, 0.0, 10.0, 3.0, 0.0)]
        path = os.path.join(self.dir, "s.kml")
        for above in ("ground", "vegetation"):
            station_kml.write(path, rows, stations.Fit(0.0, 1.0, 0.0, [3.0], [0.0]), frame, "kts", "", above)
            with open(path, encoding="utf-8") as fh:
                self.assertIn("10 m above the %s" % above, fh.read())


class OtherCommandTests(unittest.TestCase):
    """fit and forecast on the libraries of their own tests, marked as above the vegetation."""

    def helper(self, cls, name):
        made = cls(name)
        made.setUp()
        self.addCleanup(made.doCleanups)
        self.addCleanup(made.tearDown)
        return made

    def mark(self, case_dir):
        path = os.path.join(case_dir, "wind_library", "index.json")
        with open(path, encoding="utf-8") as fh:
            index = json.load(fh)
        index.update(heights_above="vegetation", format_version=2)
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(index, fh)

    def test_fit(self):
        made = self.helper(sta.CommandTests, "test_fit_writes_what_query_writes")
        lib = sta.write_library(made.case, center=list(sta.CENTER))
        path, kml = made.stations_file(lib, 80.0, 7.0), os.path.join(made.tmp.name, "s.kml")
        self.mark(made.case)
        rc, text, err = made.run_tool("fit", made.case, "--stations", path, "--station-units", "mph", "--station-kml", kml)
        self.assertEqual((rc, err), (0, ""))
        self.assertIn("m above the vegetation; rms misfit", text)
        self.assertNotIn("above the ground", text)
        with open(kml, encoding="utf-8") as fh:
            self.assertIn("m above the vegetation", fh.read())

    def test_forecast(self):
        made = self.helper(fore.CommandTests, "test_files_of_a_forecast")
        _, case_dir, hours = made.case()
        self.mark(case_dir)
        out, schedule = os.path.join(made.dir, "out"), os.path.join(made.dir, "s.txt")
        rc, text, err, _ = made.run_tool(
            "forecast", case_dir, "--model", "hrrr", "--cycle", "2025-12-31T18", "--hours", 10, 16, 3, "--utc-offset", -7,
            "--grids", out, "--height", 6.096, "--speed-units", "mph", "--schedule", schedule, hours=hours)
        self.assertEqual((rc, err), (0, ""))
        self.assertIn("compared with the library's at 10 m above the vegetation", text)
        self.assertIn("6.096 m above the vegetation\n", text)
        self.assertNotIn("above the ground", text)
        self.assertIn("hilly_hrrr_20251231T18Z_6p096m_veg.atm", os.listdir(out))
        with open(schedule, encoding="utf-8") as fh:
            self.assertIn("6.096 m above the vegetation\n", fh.read())


if __name__ == "__main__":
    unittest.main()
