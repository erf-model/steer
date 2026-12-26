"""Tests of latitude and longitude points, EPSG:4326 grids and directions from true north, in the case tool
(wind.direction_north, tools/steer_case) and the wind library (--point-coordinates, --direction-north,
--output-north, --grid-coordinates; tools/steer_library/geographic.py) (CTest steer_north_selftest).

The angle between grid and true north is compared with values stored from pyproj 3.6.1 and with the projection itself:
the bearing on the grid of a short step along the meridian. The library is the hand-written two-sector one of
test_steer_ensemble.py, whose speeds are linear in x or y, so that every value has a closed form.

    cd tools && python3 -m unittest -v test_steer_north
"""
import csv
import math
import os
import struct
import sys
import unittest

import numpy as np
import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import test_steer_ensemble as ens  # noqa: E402
import test_steer_library as runs  # noqa: E402
from steer_case import geo, library  # noqa: E402
from steer_case.wind import from_grid_north  # noqa: E402
from steer_library import Library, geotiff, grids, index, shapefile  # noqa: E402
from test_steer_case import CaseDir, base_case, changed  # noqa: E402
from test_steer_gis import GisCase, geo_keys, tiff_tags  # noqa: E402

LAT, LON, ZONE = 43.40, -113.03, 12          # GisCase's centre, west of zone 12's meridian (111 W)


def step_north(lat, lon, zone):
    """The bearing of true north on the grid (degrees, clockwise from the y axis): a step along the meridian."""
    e, n, _, _ = geo.latlon_to_utm(np.array([lat - 5.0e-4, lat + 5.0e-4]), np.array([lon, lon]), zone, lat < 0.0)
    return math.degrees(math.atan2(e[1] - e[0], n[1] - n[0]))


def turn(lat=LAT, lon=LON, zone=ZONE):
    """What a bearing from true north is less, to be from grid north."""
    return -step_north(lat, lon, zone)


def apart(a, b):
    return np.abs((np.asarray(a) - np.asarray(b) + 180.0) % 360.0 - 180.0)


class ConvergenceTests(unittest.TestCase):
    # latitude, longitude, zone, meridian_convergence of pyproj 3.6.1's get_factors
    PYPROJ = ((40.0, -105.0, 13, 0.0), (40.0, -104.0, 13, 0.642826), (43.4, -113.03, 12, -1.395099),
              (46.2, -120.1, 10, 2.093969), (65.0, -147.5, 6, -0.453156), (-21.1, 55.5, 40, 0.540105),
              (-33.0, 151.0, 56, 1.089594), (0.5, 5.9, 31, 0.025329))

    def test_against_pyproj_and_the_projection(self):
        for lat, lon, zone, want in self.PYPROJ:
            got = float(geo.grid_convergence(lat, lon, zone))
            self.assertAlmostEqual(got, want, delta=1.0e-3, msg=(lat, lon))
            self.assertAlmostEqual(got, turn(lat, lon, zone), delta=1.0e-3, msg=(lat, lon))

    def test_by_hand(self):
        """At 30 degrees north, 3 degrees east of the meridian: atan(tan(3) / 2) = 1.5010288 degrees."""
        self.assertAlmostEqual(float(geo.grid_convergence(30.0, 6.0, 31)), 1.5010288, places=6)
        self.assertEqual(float(geo.grid_convergence(30.0, 3.0, 31)), 0.0)


class CaseTests(CaseDir):
    def case(self, **changes):
        return changed(base_case(), **dict({"domain__center_lat_lon": [LAT, LON], "wind__direction_north": "true"}, **changes))

    def deck(self, result, folder="."):
        return float(index.deck_value(os.path.join(result.case_dir, folder, "inputs"), "bc.inflow_direction"))

    def test_direction_from_true_north(self):
        """The deck's vector is the true bearing drawn on the grid; the default leaves the direction as given."""
        result = self.build(self.case(wind__direction=200.0))
        self.assertLess(apart(self.deck(result), 270.0 - (200.0 - turn())), 2.0e-3)
        self.assertGreater(apart(self.deck(result), 70.0), 1.3)
        self.assertIn("turned from true to grid north", result.summary)
        plain = self.build(self.case(case__name="g", wind__direction=200.0, wind__direction_north=None))
        self.assertEqual(self.deck(plain), 70.0)
        self.assertNotIn("true", " ".join(plain.notes))

    def test_unquoted_true(self):
        """YAML reads true as a flag; it is the choice here."""
        result = self.build(self.case(wind__direction=200.0, wind__direction_north=True))
        self.assertGreater(apart(self.deck(result), 70.0), 1.3)

    def test_the_zone_given(self):
        result = self.build(self.case(wind__direction=200.0, domain__utm_zone=11))
        self.assertLess(apart(self.deck(result), 270.0 - (200.0 - turn(zone=11))), 2.0e-3)

    def test_sweep(self):
        """The folders carry the directions as given; the decks, the library's sectors and the collected columns are
        from grid north."""
        given = [0.0, 90.0, 180.5]
        result = self.build(self.case(wind__direction=None, wind__directions=given, wind__drive="geostrophic_column"))
        name, swept = index.sweep(result.case_dir)
        self.assertEqual([r[1:] for r in swept], [("dir_000", 0.0), ("dir_090", 90.0), ("dir_180p5", 180.5)])
        settings = library._settings(result.case_dir)
        self.assertEqual(settings["folders"], ["dir_000", "dir_090", "dir_180p5"])
        for (grid_from, folder, d), collected in zip(swept, settings["directions"]):
            self.assertLess(apart(grid_from, d - turn()), 2.0e-3)
            self.assertEqual(collected, grid_from)
            with open(os.path.join(result.case_dir, folder, "inputs")) as fh:
                self.assertIn("wind from %.6g degrees" % grid_from, fh.readline())

    def test_library_build(self):
        """The index holds the directions from grid north, in their order there (0.5 true is 358.4 on the grid of zone
        10's east), and the files, folders and --directions the ones given."""
        lat, lon, given = 46.2, -120.1, [0.5, 90.0, 200.0]
        result = self.build(self.case(domain__center_lat_lon=[lat, lon], wind__direction=None, wind__directions=given))
        to_grid = turn(lat, lon, 10)
        for d, folder in zip(given, ("dir_000p5", "dir_090", "dir_200")):
            runs.uniform_run(os.path.join(result.case_dir, folder), d - to_grid, 6.0)
        made = index.build(result.case_dir, [10.0])
        self.assertEqual([(e["folder"], e["file"]) for e in made["sectors"]],
                         [("dir_090", "sector_090.npz"), ("dir_200", "sector_200.npz"), ("dir_000p5", "sector_000p5.npz")])
        for e, d in zip(made["sectors"], (90.0, 200.0, 0.5)):
            self.assertLess(apart(e["direction"], d - to_grid), 2.0e-3)
            self.assertLess(apart(e["direction"], e["reference_direction"]), 2.0e-3)
        self.assertEqual([e["folder"] for e in index.build(result.case_dir, [10.0], directions=[200.0])["sectors"]], ["dir_200"])

    def test_flag_in_the_resolved_case(self):
        """The quotes of case_resolved.yaml's 'true' lost in an edit: the same case."""
        result = self.build(self.case(wind__direction=None, wind__directions=[0.0, 90.0]))
        path = os.path.join(result.case_dir, "case_resolved.yaml")
        with open(path) as fh:
            text = fh.read()
        self.assertEqual(text.count("direction_north: 'true'"), 1)
        want = index.sweep(result.case_dir)
        with open(path, "w") as fh:
            fh.write(text.replace("direction_north: 'true'", "direction_north: true"))
        self.assertEqual(index.sweep(result.case_dir), want)
        self.assertEqual(from_grid_north(0.0, 1.0e-20), 0.0)

    def test_refused(self):
        for changes, text in ((dict(domain__center_lat_lon=None), "wind.direction_north = true: needs domain.center_lat_lon"),
                              (dict(wind__drive="geostrophic_inflow", wind__speed=None, wind__height=None,
                                    atmosphere__geostrophic_wind=[10.0, 0.0]), "not with atmosphere.geostrophic_wind"),
                              (dict(wind__profile="table", wind__table="t.dat"), "not with wind.profile = table"),
                              (dict(wind__direction_north="magnetic"), "wind.direction_north = 'magnetic': must be grid, true"),
                              (dict(wind__direction=None, wind__speed=None, wind__speed_grid="s.asc",
                                    wind__direction_grid="d.asc"), "wind.direction_north has no effect")):
            with self.assertRaises(Exception) as caught:
                self.build(self.case(**changes))
            self.assertIn(text, str(caught.exception))


class LibraryCase(GisCase):
    T = turn()

    def ok(self, status):
        self.assertEqual(status[0], 0, status[2])
        return status[1]

    def refused(self, text, status):
        self.assertEqual(status[0], 2, status[1])
        self.assertIn(text, status[2])
        self.assertFalse(os.path.exists(self.out))

    def field(self, name):
        return grids.read_grid(self.path(name))[1]

    def lat_lon(self, x, y):
        lat, lon = geo.utm_to_latlon(self.origin[0] + x, self.origin[1] + y, ZONE)
        return "%.9f" % float(lat), "%.9f" % float(lon)


class DirectionTests(LibraryCase):
    def test_query_direction_from_true_north(self):
        """From 45 true is from 45 - turn on the grid, with that name; the grids are from grid north."""
        out = self.ok(self.query("--direction-north", "true", direction="45"))
        self.assertIn("directions given from true north", out)
        true = self.field("w_ang.asc")
        self.ok(self.query("--prefix", "g", direction=repr(45.0 - self.T)))
        self.assertLess(apart(true, self.field("g_ang.asc")).max(), 5.0e-3)
        self.ok(self.query("--prefix", "p", direction="45"))
        self.assertGreater(apart(true, self.field("p_ang.asc")).max(), 0.5)

    def test_default_name_says_true(self):
        for more, name in (((), "twosector_45deg_6mps_10m_agl_vel.asc"),
                           (("--direction-north", "true"), "twosector_45deg_true_6mps_10m_agl_vel.asc")):
            self.ok(ens.quiet_main(["query", self.case, "--direction", "45", "--speed", "6", "--height", "10",
                                    "--grids", self.out] + list(more)))
            self.assertTrue(os.path.isfile(self.path(name)))

    def test_output_from_true_north(self):
        """From 90 on the grid is from 90 + turn; the column that blows back from 270 + turn. The arrows of the
        shapefile stay on the map's north, and the speed is unchanged."""
        self.ok(self.query("--output-north", "true", "--formats", "asc", "tif", "shp", direction="90"))
        want = np.full(self.gx.shape, 90.0 + self.T)
        want[ens.REVERSED] += 180.0
        self.assertLess(apart(self.field("w_ang.asc"), want).max(), 3.0e-3)
        self.assertLess(apart(geotiff.read_geotiff(self.path("w_ang.tif"))["field"], want).max(), 3.0e-3)
        np.testing.assert_allclose(self.field("w_vel.asc"), 6.0 * self.f90, rtol=1.0e-8)
        records = shapefile.read_points(self.path("w.shp"))["records"]
        self.assertEqual({(r["dir"], r["AM_dir"], r["QGIS_dir"]) for r in records},
                         {(int(90.0 + self.T + 0.5), 180, 270), (int(270.0 + self.T + 0.5), 0, 90)})

    def test_note_of_the_case_north(self):
        """A query of a true-north case's library says which north its own direction is from."""
        path = os.path.join(self.case, "case_resolved.yaml")
        base = ["query", self.case, "--direction", "45", "--speed", "6", "--height", "10"]
        for north, said in (("true", True), ("grid", False)):
            with open(path) as fh:
                case = yaml.safe_load(fh)
            case.setdefault("wind", {})["direction_north"] = north
            with open(path, "w") as fh:
                yaml.safe_dump(case, fh)
            self.assertEqual("note: the case gives its directions from true north" in self.ok(ens.quiet_main(base)), said)
            self.assertNotIn("note: the case", self.ok(ens.quiet_main(base + ["--direction-north", "true"])))

    def test_printed_direction(self):
        x, y = ens.REF
        lat, lon = geo.utm_to_latlon(self.origin[0] + x, self.origin[1] + y, ZONE)
        out = self.ok(ens.quiet_main(["query", self.case, "--direction", "90", "--speed", "6", "--height", "10",
                                      "--output-north", "true"]))
        shown = float(out.split("m/s from ")[1].split(" degrees (true north)")[0])
        self.assertLess(apart(shown, 90.0 + turn(float(lat), float(lon))), 3.0e-3)
        out = self.ok(ens.quiet_main(["query", self.case, "--direction", "90", "--speed", "6", "--height", "10"]))
        self.assertIn("m/s from 90.0000 degrees; k", out)

    def test_members_and_schedule(self):
        """ensemble and atm turn what they are given, as query does."""
        self.ok(ens.quiet_main(["ensemble", self.case, "--height", "10", "--directions", "45", "--speeds", "6",
                                "--direction-north", "true", "--grids", self.out, "--prefix", "e"]))
        want = self.ok(self.query("--prefix", "g", direction=repr(45.0 - self.T))) and self.field("g_ang.asc")
        self.assertLess(apart(self.field("e_ang.asc"), want).max(), 5.0e-3)
        schedule = os.path.join(self.tmp.name, "s.txt")
        with open(schedule, "w") as fh:
            fh.write("2026-07-01T12:00 45 6\n")
        self.ok(ens.quiet_main(["atm", self.case, "--height", "10", "--schedule", schedule, "--grids", self.out,
                                "--speed-units", "kph", "--direction-north", "true", "--prefix", "a"]))
        named = [f for f in os.listdir(self.out) if f.startswith("a_") and f.endswith("_ang.asc")]
        self.assertEqual(len(named), 1)
        self.assertLess(apart(self.field(named[0]), want).max(), 5.0e-3)


class PointTests(LibraryCase):
    def points(self, lines, *more, command=("query", "--direction", "90", "--speed", "6")):
        path = os.path.join(self.tmp.name, "p.txt")
        with open(path, "w") as fh:
            fh.write("\n".join(lines) + "\n")
        os.makedirs(self.out, exist_ok=True)
        self.ok(ens.quiet_main([command[0], self.case, "--height", "10", "--points", path, "--grids", self.out, "--prefix", "w"]
                               + list(command[1:]) + list(more)))
        with open(self.path("w_points.csv"), newline="") as fh:
            return list(csv.DictReader(fh))

    def test_points_round_trip(self):
        """A place in degrees is that of the case frame to 1 mm, with its two degrees in the CSV; the wind there is
        the linear field's."""
        xy = [(10.0, 12.5), (-60.0, -30.0)]
        rows = self.points(["%s %s mast %d" % (self.lat_lon(x, y) + (n,)) for n, (x, y) in enumerate(xy)],
                           "--point-coordinates", "lat_lon", "--output-north", "true")
        for n, ((x, y), row) in enumerate(zip(xy, rows)):
            lat, lon = (float(a) for a in self.lat_lon(x, y))
            self.assertEqual(row["name"], "mast %d" % n)
            self.assertAlmostEqual(float(row["x"]), x, delta=1.0e-3)
            self.assertAlmostEqual(float(row["y"]), y, delta=1.0e-3)
            self.assertAlmostEqual(float(row["latitude"]), lat, delta=2.0e-8)
            self.assertAlmostEqual(float(row["longitude"]), lon, delta=2.0e-8)
            self.assertAlmostEqual(float(row["speed"]), 6.0 * ens.f90(x, y), delta=1.0e-3)
            self.assertLess(apart(float(row["direction"]), 90.0 + turn(lat, lon)), 3.0e-3)

    def test_default_csv_is_unchanged(self):
        row = self.points(["10 12.5 a"])[0]
        self.assertEqual(list(row), ["name", "x", "y", "easting", "northing", "height", "u", "v", "w", "k", "speed", "direction"])
        self.assertEqual(float(row["direction"]), 90.0)

    def test_ensemble_points(self):
        row = self.points(["%s %s" % self.lat_lon(10.0, 12.5)], "--point-coordinates", "lat_lon", "--output-north", "true",
                          command=("ensemble", "--directions", "90", "--speeds", "6"))[0]
        self.assertAlmostEqual(float(row["mean_speed"]), 6.0 * ens.f90(10.0, 12.5), delta=1.0e-3)
        self.assertLess(apart(float(row["mean_direction"]), 90.0 + self.T), 3.0e-3)

    def test_one_point(self):
        lat, lon = self.lat_lon(10.0, 0.0)
        out = self.ok(ens.quiet_main(["query", self.case, "--direction", "0", "--speed", "6", "--height", "10",
                                      "--point", lat, lon, "--point-coordinates", "lat_lon"]))
        self.assertAlmostEqual(float(out.split("speed ")[1].split(" m/s")[0]), 6.0 * ens.f0(10.0, 0.0), delta=1.0e-4)

    def test_southern_hemisphere(self):
        """South of the equator, west of the meridian: true north lies the other way, and the false northing counts."""
        lat0, lon0 = -21.1, 55.5
        case = os.path.join(self.tmp.name, "south")
        ens.write_library(case, ens.domain(center_lat_lon=[lat0, lon0]))
        out = self.ok(ens.quiet_main(["query", case, "--direction", "90", "--speed", "6", "--height", "10",
                                      "--point", str(lat0), str(lon0), "--point-coordinates", "lat_lon",
                                      "--output-north", "true"]))
        self.assertIn("at (", out)
        shown = float(out.split("m/s from ")[1].split(" degrees")[0])
        self.assertLess(apart(shown, 90.0 + turn(lat0, lon0, 40)), 3.0e-3)
        self.assertGreater(shown, 90.5)

    def test_reference_point(self):
        """build --reference-point in degrees: the place handed on is the case frame's."""
        import make_steer_library
        seen, kept = [], make_steer_library.build
        make_steer_library.build = lambda *a, **k: seen.append(a) or dict(sectors=[], heights=[10.0])
        try:
            self.ok(ens.quiet_main(["build", self.case, "--reference-point"] + list(self.lat_lon(30.0, -20.0))
                                   + ["--point-coordinates", "lat_lon"]))
            self.assertEqual(ens.quiet_main(["build", self.case, "--point-coordinates", "lat_lon"])[0], 2)
        finally:
            make_steer_library.build = kept
        np.testing.assert_allclose(seen[0][2], (30.0, -20.0), atol=1.0e-3)


class GeographicTests(LibraryCase):
    def test_grids(self):
        """Every cell of the EPSG:4326 grids holds the field of its place, from true north; outside the domain none."""
        self.ok(self.query("--grid-coordinates", "geographic", "--formats", "asc", "tif", "--speed-units", "mph",
                           direction="90"))
        self.assertEqual(sorted(os.listdir(self.out)), sorted("w_%s-4326.%s" % (a, b) for a in ("vel", "ang")
                                                              for b in ("asc", "prj", "tif")))
        head, speed, lons, lats = grids.read_grid(self.path("w_vel-4326.asc"))
        angle = self.field("w_ang-4326.asc")
        lon, lat = np.meshgrid(lons, lats, indexing="ij")
        # square in degrees, 25 m tall: a degree of latitude at 43.4 N is 111101 m (Snyder 1987, table 1: 111.1 km)
        self.assertAlmostEqual(head["cellsize"] * 111101.0, 25.0, delta=0.01)
        east, north, _, _ = geo.latlon_to_utm(lat, lon, ZONE)
        x, y = east - self.origin[0], north - self.origin[1]
        inside = (np.abs(x) <= 75.0) & (np.abs(y) <= 50.0)
        np.testing.assert_array_equal(np.isfinite(speed), inside)
        self.assertTrue(20 <= inside.sum() < inside.size)
        flat = inside & ((x < 0.0) | (x > 0.0) & (y > 15.0)) & (x < 12.0)    # away from the column that blows back
        self.assertGreater(flat.sum(), 10)
        want = 6.0 * ens.f90(x, np.clip(y, -37.5, 37.5)) * 3600.0 / 1609.344
        np.testing.assert_allclose(speed[flat], want[flat], rtol=1.0e-6)
        self.assertLess(apart(angle[flat], 90.0 + self.T).max(), 3.0e-3)
        # the four corners of the projected cells lie in the grid
        for cx, cy in ((-75, -50), (75, -50), (-75, 50), (75, 50)):
            la, lo = (float(a) for a in self.lat_lon(cx, cy))
            half = 0.5 * head["cellsize"] + 1.0e-8
            self.assertTrue(lons[0] - half <= lo <= lons[-1] + half and lats[0] - half <= la <= lats[-1] + half)
        tif = geotiff.read_geotiff(self.path("w_vel-4326.tif"))
        np.testing.assert_allclose(tif["field"], speed, rtol=1.0e-8)
        np.testing.assert_allclose(tif["x"], lons, atol=1.0e-9)
        np.testing.assert_allclose(tif["y"], lats, atol=1.0e-9)
        # GeoTIFF 1.0: GTModelType 2 is geographic, GeographicType 4326 WGS 84, angular unit 9102 degree
        self.assertEqual(geo_keys(tiff_tags(self.path("w_vel-4326.tif"))[0]), {1024: 2, 1025: 1, 2048: 4326, 2054: 9102})
        with open(self.path("w_vel-4326.prj")) as fh:
            self.assertTrue(fh.read().startswith('GEOGCS["GCS_WGS_1984"'))

    def test_one_north_beside_geographic_grids(self):
        """The CSV, the printed direction and the shapefile written with geographic grids are from true north too."""
        points = os.path.join(self.tmp.name, "p.txt")
        with open(points, "w") as fh:
            fh.write("10 12.5 a\n")
        out = self.ok(self.query("--grid-coordinates", "geographic", "--formats", "asc", "shp", "--points", points,
                                 direction="90"))
        self.assertIn("degrees (true north)", out)
        with open(self.path("w_points.csv"), newline="") as fh:
            self.assertLess(apart(float(next(csv.DictReader(fh))["direction"]), 90.0 + self.T), 3.0e-3)
        lib = Library(self.case)                                                  # and from Python, with no option set
        w = lib.wind(90.0, 6.0, 10.0)
        grids.export_grids(lib, self.out, "p", dict(speed=np.hypot(w["u"], w["v"]), u=w["u"], v=w["v"]),
                           ("speed", "u", "v"), formats=("asc", "shp"), coordinates="geographic")
        for name in ("w.shp", "p.shp"):
            records = shapefile.read_points(self.path(name))["records"]
            self.assertEqual({r["dir"] for r in records}, {int(90.0 + self.T + 0.5), int(270.0 + self.T + 0.5)})

    def test_resolution_clip_and_ensemble(self):
        """The cell is the projected one's height; a clip takes the rim off; every statistic is written."""
        self.ok(ens.quiet_main(["ensemble", self.case, "--height", "10", "--directions", "0", "--speeds", "6", "--grids",
                                self.out, "--prefix", "e", "--grid-coordinates", "geographic", "--resolution", "12.5"]))
        head, median, lons, lats = grids.read_grid(self.path("e_p50-4326.asc"))
        self.assertAlmostEqual(head["cellsize"] * 111101.0, 12.5, delta=0.01)
        lon, lat = np.meshgrid(lons, lats, indexing="ij")
        x = np.clip(geo.latlon_to_utm(lat, lon, ZONE)[0] - self.origin[0], ens.X[0], ens.X[-1])
        seen = np.isfinite(median)
        np.testing.assert_allclose(median[seen], 6.0 * ens.f0(x, 0.0)[seen], rtol=1.0e-6)
        self.ok(self.query("--grid-coordinates", "geographic", "--clip", "20"))
        head, speed, lons, lats = grids.read_grid(self.path("w_vel-4326.asc"))
        lon, lat = np.meshgrid(lons, lats, indexing="ij")
        east, north, _, _ = geo.latlon_to_utm(lat, lon, ZONE)
        kept = (np.abs(east - self.origin[0]) <= 50.0) & (np.abs(north - self.origin[1]) <= 25.0)
        np.testing.assert_array_equal(np.isfinite(speed), kept)

    def test_across_180_degrees(self):
        case = os.path.join(self.tmp.name, "date")
        ens.write_library(case, ens.domain(center_lat_lon=[-17.0, 179.9999]))
        status = ens.quiet_main(["query", case, "--direction", "0", "--speed", "6", "--height", "10", "--grids", self.out,
                                 "--grid-coordinates", "geographic"])
        self.refused("crosses the 180 degree meridian", status)
        # a point on the other side of it is read in the domain's zone
        self.ok(ens.quiet_main(["query", case, "--direction", "0", "--speed", "6", "--height", "10",
                                "--point", "-17.0", "-179.9999", "--point-coordinates", "lat_lon"]))


class RefusalTests(LibraryCase):
    def test_options(self):
        for more, text in (
                (("--grid-coordinates", "geographic", "--formats", "shp"), "neither is among --formats"),
                (("--grid-coordinates", "geographic", "--output-north", "grid"), "--output-north grid: not with"),
                (("--grid-coordinates", "geographic", "--prj", __file__), "--prj: not with --grid-coordinates"),
                (("--grid-coordinates", "geographic", "--atm", "--speed-units", "kph"), "not with --atm"),
                (("--grid-coordinates", "geographic", "--cloud-cover", "5"), "not with --cloud-cover"),
                (("--output-north", "true", "--atm", "--speed-units", "kph"), "--output-north true: not with --atm"),
                (("--point-coordinates", "lat_lon"), "--point-coordinates: only used with --point or --points"),
                (("--point-coordinates", "lat_lon", "--point", "-113", "43.4"), "the order is latitude, longitude")):
            self.refused(text, self.query(*more))
        base = ["ensemble", self.case, "--height", "10", "--directions", "0", "--speeds", "6"]
        self.refused("--output-north: only used with", ens.quiet_main(base + ["--output-north", "true"]))
        self.refused("--output-north: only used with", ens.quiet_main(base + ["--output-north", "true", "--formats", "kmz",
                                                                              "--grids", self.out]))
        self.refused("--grid-coordinates: only used with --grids", ens.quiet_main(base + ["--grid-coordinates", "geographic"]))

    def test_no_place_on_the_earth(self):
        case = os.path.join(self.tmp.name, "flat")
        ens.write_library(case, ens.domain(center=[500000.0, 4000000.0]))
        base = ["query", case, "--direction", "0", "--speed", "6", "--height", "10"]
        for more, option in ((["--direction-north", "true"], "--direction-north true"),
                             (["--output-north", "true"], "--output-north true"),
                             (["--output-north", "true", "--grids", self.out], "--output-north true"),
                             (["--grid-coordinates", "geographic", "--grids", self.out], "--grid-coordinates geographic"),
                             (["--point", "43", "-113", "--point-coordinates", "lat_lon"], "--point")):
            self.refused(option + ": needs a case whose centre is given as domain.center_lat_lon",
                         ens.quiet_main(base + more))


del LibraryCase, GisCase, CaseDir          # their own tests run in their own files


if __name__ == "__main__":
    unittest.main()
