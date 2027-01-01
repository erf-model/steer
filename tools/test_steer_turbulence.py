"""Tests of the velocity-fluctuation, u/v and JSON grids of a wind library (tools/steer_library/turbulence.py,
jsongrid.py, the uv grids of grids.py; --turbulence, --turbulence-column, --uv and --formats json of
tools/make_steer_library.py) (CTest steer_turbulence_selftest).

The library is the two-sector one of test_steer_ensemble.py with three heights given out of order and a k whose peak is
at another height in each sector, so the fluctuation, the column maximum and the components are closed forms. The JSON
file is compared with one written by hand from WindNinja's AsciiGrid::write_json_Grid (firelab/windninja, master as
read on 28 December 2026), its commas put right. No file written by WindNinja was at hand.

    cd tools && python3 -m unittest -v test_steer_turbulence
"""
import json
import math
import os
import re
import sys
import unittest

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import test_steer_ensemble as ens  # noqa: E402
from steer_case import geo as utm  # noqa: E402
from steer_library import Library, LibraryError, geotiff, grids, index, jsongrid, turbulence  # noqa: E402
from test_steer_gis import GisCase  # noqa: E402

HEIGHTS = [40.0, 10.0, 80.0]                                    # the first is the reference height
K = {0: (0.04, 0.01, 0.02), 90: (0.01, 0.03, 0.05)}             # per unit reference speed squared, at HEIGHTS
MPH = 3600.0 / 1609.344


def slope(x):
    return 1.0 + 0.002 * x


class TurbulenceCase(GisCase):
    """GisCase's library with HEIGHTS, the same wind at each and K (times slope(x))."""

    def setUp(self):
        super().setUp()
        folder = os.path.join(self.case, index.FOLDER)
        for d in K:
            path = os.path.join(folder, "sector_%03d.npz" % d)
            with np.load(path) as f:
                old = {n: f[n][0] for n in ("u", "v", "w")}
            new = {n: np.repeat(a[None], len(HEIGHTS), axis=0) for n, a in old.items()}
            np.savez(path, k=np.array([k * slope(self.gx) for k in K[d]]), **new)
        path = os.path.join(folder, index.INDEX)
        with open(path) as fh:
            head = json.load(fh)
        head.update(heights=HEIGHTS, reference_height=HEIGHTS[0])
        with open(path, "w") as fh:
            json.dump(head, fh)

    def k(self, height, weight90=0.0):
        n = HEIGHTS.index(height)
        return ((1.0 - weight90) * K[0][n] + weight90 * K[90][n]) * slope(self.gx)

    def grid(self, name):
        return grids.read_grid(self.path(name))[1]

    def done(self, *more, **wind):
        rc, out, err = self.query(*more, **wind)
        self.assertEqual(rc, 0, err)
        return out


class FluctuationTests(TurbulenceCase):
    def test_known_k(self):
        """k = 1.5 u'^2 for equal components: 0.375 gives 0.5 m/s."""
        np.testing.assert_allclose(turbulence.velocity_fluctuation([0.0, 0.375, 1.5, 6.0]), [0.0, 0.5, 1.0, 2.0], rtol=1e-15)
        with self.assertRaisesRegex(LibraryError, "negative turbulence kinetic energy"):
            turbulence.velocity_fluctuation([0.1, -1.0e-9])

    def test_grid_scales_with_the_speed_and_takes_the_units(self):
        self.done("--turbulence", "--speed-units", "mph", "--formats", "asc", "tif", "json")
        want = np.sqrt(2.0 * self.k(10.0) / 3.0) * 6.0 * MPH
        np.testing.assert_allclose(self.grid("w_velfluct.asc"), want, rtol=1e-8)
        tif = geotiff.read_geotiff(self.path("w_velfluct.tif"))
        np.testing.assert_allclose(tif["field"], want, rtol=1e-14)
        self.assertEqual((tif["name"], tif["units"]), ("Velocity Fluctuation", "mph"))
        np.testing.assert_allclose(jsongrid.read_json_grid(self.path("w_velfluct.json"))[1], want, rtol=1e-8)
        self.assertFalse(os.path.exists(self.path("w_velfluct_max.asc")))

    def test_column_maximum_of_the_blend(self):
        """Midway the blended k is 0.025, 0.02 and 0.035 at 40, 10 and 80 m: 0.025 up to 40 m, where the mean of the two
        sectors' maxima would give 0.035."""
        out = self.done("--turbulence", "--turbulence-column", "40", direction="45")
        root = np.sqrt(2.0 * slope(self.gx) / 3.0) * 6.0
        np.testing.assert_allclose(self.grid("w_velfluct.asc"), math.sqrt(0.02) * root, rtol=1e-8)
        np.testing.assert_allclose(self.grid("w_velfluct_max.asc"), math.sqrt(0.025) * root, rtol=1e-8)
        self.assertIn("heights 10, 40 m above the ground; a peak between them or below the lowest is not seen", out)
        self.done("--turbulence-column", "80", "--prefix", "top", direction="45")
        np.testing.assert_allclose(self.grid("top_velfluct_max.asc"), math.sqrt(0.035) * root, rtol=1e-8)
        self.assertFalse(os.path.exists(self.path("top_velfluct.asc")))
        self.done("--turbulence-column", "10", "--prefix", "low", direction="45")
        np.testing.assert_allclose(self.grid("low_velfluct_max.asc"), math.sqrt(0.02) * root, rtol=1e-8)

    def test_peak_inside_the_column(self):
        """From 0 degrees the peak is at 40 m, between the lowest and the highest height."""
        lib = Library(self.case)
        got = turbulence.fields(lib, 0.0, 1.0, 10.0, 80.0)
        np.testing.assert_allclose(got["velfluct_max"], np.sqrt(2.0 * 0.04 * slope(self.gx) / 3.0), rtol=1e-14)
        self.assertEqual(turbulence.column_heights(lib, 80.0), [10.0, 40.0, 80.0])

    def test_fit_writes_them_too(self):
        stations = os.path.join(self.tmp.name, "s.csv")
        with open(stations, "w") as fh:
            fh.write("station,height,speed,direction,x,y\n")
            for n, (x, y) in enumerate(((-30.0, 0.0), (30.0, 20.0))):
                fh.write("s%d,10,%r,%r,%r,%r\n" % (n, 6.0 * float(ens.f0(x, y)), self.gamma(x, y), x, y))
        rc, out, err = ens.quiet_main(["fit", self.case, "--stations", stations, "--height", "10", "--grids", self.out,
                                       "--prefix", "f", "--turbulence", "--turbulence-column", "80", "--uv"])
        self.assertEqual(rc, 0, err)
        np.testing.assert_allclose(self.grid("f_velfluct_max.asc"), np.sqrt(2.0 * self.k(40.0) / 3.0) * 6.0, rtol=2e-2)
        self.assertTrue(os.path.exists(self.path("f_u.asc")))
        for more, message in ((["--turbulence-column", "30"], "--turbulence-column: 30.0 m is not a height of the library"),
                              (["--uv", "--formats", "shp"], "--uv: only used with asc, tif or json among --formats")):
            rc, out, err = ens.quiet_main(["fit", self.case, "--stations", stations, "--height", "10", "--grids", self.out] + more)
            self.assertEqual((rc, out), (2, ""), more)                       # before the fit prints its table
            self.assertIn(message, err)

    def gamma(self, x, y):
        lat, lon = utm.utm_to_latlon(self.origin[0] + x, self.origin[1] + y, 12, False)
        return float(utm.grid_convergence(lat, lon, 12)) % 360.0


class ComponentTests(TurbulenceCase):
    def test_components_against_speed_and_direction(self):
        self.done("--uv", "--speed-units", "kph", "--formats", "asc", "tif", direction="45")
        u, v, speed, frm = (self.grid("w_%s.asc" % n) for n in ("u", "v", "vel", "ang"))
        scale = 6.0 * 3.6 / math.hypot(0.5, 0.5)
        east = -0.5 * self.f90 * scale
        east[ens.REVERSED] = +0.5 * 0.3 * scale
        np.testing.assert_allclose(u, east, rtol=1e-8)
        np.testing.assert_allclose(v, -0.5 * self.f0 * scale, rtol=1e-8)
        np.testing.assert_allclose(u, -speed * np.sin(np.radians(frm)), rtol=1e-7)
        np.testing.assert_allclose(v, -speed * np.cos(np.radians(frm)), rtol=1e-7)
        tif = geotiff.read_geotiff(self.path("w_v.tif"))
        np.testing.assert_allclose(tif["field"], v, rtol=1e-8)
        self.assertEqual((tif["name"], tif["units"]), ("Wind V Component", "kph"))
        self.assertEqual(geotiff.read_geotiff(self.path("w_u.tif"))["name"], "Wind U Component")

    def test_components_from_true_north(self):
        """The wind from grid north (0, -s) blows from the convergence gamma: (-s sin gamma, -s cos gamma)."""
        self.done("--uv", "--output-north", "true")
        speed = 6.0 * self.f0
        lat, lon = utm.utm_to_latlon(self.origin[0] + self.gx, self.origin[1] + self.gy, 12, False)
        gamma = np.radians(utm.grid_convergence(lat, lon, 12))
        self.assertLess(gamma.max(), -0.02)                                  # -1.4 degrees, west of the meridian
        np.testing.assert_allclose(self.grid("w_u.asc"), -speed * np.sin(gamma), rtol=1e-7)
        np.testing.assert_allclose(self.grid("w_v.asc"), -speed * np.cos(gamma), rtol=1e-7)

    def test_components_of_geographic_grids(self):
        self.done("--uv", "--turbulence", "--grid-coordinates", "geographic", "--formats", "asc", "json", "--clip", "25",
                  direction="45")
        u, v, speed, frm = (self.grid("w_%s-4326.asc" % n) for n in ("u", "v", "vel", "ang"))
        self.assertTrue(np.isnan(u).any() and np.isfinite(u).any())
        np.testing.assert_array_equal(np.isnan(u), np.isnan(speed))
        np.testing.assert_allclose(np.mod(270.0 - np.degrees(np.arctan2(v, u)), 360.0), frm, atol=1e-5)
        for name in ("u", "ang", "velfluct"):
            head, field, x, y = jsongrid.read_json_grid(self.path("w_%s-4326.json" % name))
            _, asc, ax, ay = grids.read_grid(self.path("w_%s-4326.asc" % name))
            np.testing.assert_array_equal(field, asc)
            np.testing.assert_allclose(x, ax, rtol=0, atol=1e-12)
            np.testing.assert_allclose(y, ay, rtol=0, atol=1e-12)
            self.assertTrue(head["WKT"].startswith('GEOGCS["GCS_WGS_1984"'))

    def test_ensemble_components_are_the_vector_mean(self):
        rc, _, err = ens.quiet_main(["ensemble", self.case, "--height", "10", "--directions", "0", "90", "--speeds", "4",
                                     "--direction-weights", "1", "3", "--grids", self.out, "--prefix", "e", "--uv"])
        self.assertEqual(rc, 0, err)
        np.testing.assert_allclose(self.grid("e_v.asc"), -0.25 * 4.0 * self.f0, rtol=1e-8)
        keep = np.ones(self.f90.shape, dtype=bool)
        keep[ens.REVERSED] = False
        np.testing.assert_allclose(self.grid("e_u.asc")[keep], (-0.75 * 4.0 * self.f90)[keep], rtol=1e-8)


class JsonTests(TurbulenceCase):
    def test_layout_is_windninjas(self):
        """write_json_Grid's keys and order; five header lines without their comma there have one here."""
        path = os.path.join(self.tmp.name, "a.json")
        field = np.array([[1.0, 4.0], [2.5, np.nan], [-3.0, 1.0 / 3.0]])             # 3 columns, 2 rows
        self.assertEqual(jsongrid.write_json_grid(path, field, (500000.0, 4800000.5), 30.0, 6, -9999.0, 'PROJCS["a"]\n'), [path])
        with open(path) as fh:
            text = fh.read()
        self.assertEqual(text, '{\n"ncols":3,\n"nrows":2,\n"xllcorner":500000.000000,\n"yllcorner":4800000.500000,\n'
                               '"cellsize":30,\n"NODATA_value":-9999,\n"WKT":"PROJCS[\\"a\\"]",\n"data":[\n'
                               '4,-9999,0.333333333,\n1,2.5,-3\n]\n}\n')
        self.assertEqual(list(json.loads(text)), ["ncols", "nrows", "xllcorner", "yllcorner", "cellsize", "NODATA_value",
                                                  "WKT", "data"])
        head, back, x, y = jsongrid.read_json_grid(path)
        np.testing.assert_allclose(back, field, rtol=1e-8)
        np.testing.assert_array_equal(x, [500015.0, 500045.0, 500075.0])
        np.testing.assert_array_equal(y, [4800015.5, 4800045.5])

    def test_reader_refuses_what_is_not_a_grid(self):
        path = os.path.join(self.tmp.name, "a.json")
        for text, message in (("{}", "not a JSON grid"), ("[1]", "not a JSON grid"), ("{1", "not a JSON grid"),
                              ('{"ncols":2,"nrows":2,"xllcorner":0,"yllcorner":0,"cellsize":1,"NODATA_value":-9999,"data":[1,2,3]}',
                               "3 values, the header says 2 rows of 2")):
            with open(path, "w") as fh:
                fh.write(text)
            with self.assertRaisesRegex(LibraryError, message):
                jsongrid.read_json_grid(path)

    def test_same_grid_as_the_ascii_one(self):
        out = self.done("--formats", "asc", "json", "--uv", "--resolution", "40", direction="45")
        for name in ("vel", "ang", "u", "v"):
            head, field, x, y = jsongrid.read_json_grid(self.path("w_%s.json" % name))
            ahead, asc, ax, ay = grids.read_grid(self.path("w_%s.asc" % name))
            np.testing.assert_array_equal(field, asc)
            np.testing.assert_array_equal((x[0], y[0], len(x), len(y)), (ax[0], ay[0], len(ax), len(ay)))
            for key in ("ncols", "nrows", "xllcorner", "yllcorner", "cellsize", "NODATA_value"):
                self.assertEqual(head[key], ahead[key.lower()])
            with open(self.path("w_%s.prj" % name)) as fh:
                self.assertEqual(head["WKT"], fh.read().strip())
            self.assertIn("wrote %s\n" % self.path("w_%s.json" % name), out)

    def test_projection_given_and_not_known(self):
        prj = os.path.join(self.tmp.name, "mine.prj")
        with open(prj, "w") as fh:
            fh.write('LOCAL_CS["mine"]\n')
        self.done("--formats", "json", "--prj", prj)
        self.assertEqual(sorted(os.listdir(self.out)), ["w_ang.json", "w_vel.json"])
        self.assertEqual(jsongrid.read_json_grid(self.path("w_vel.json"))[0]["WKT"], 'LOCAL_CS["mine"]')
        os.remove(os.path.join(self.case, "case_resolved.yaml"))
        self.done("--formats", "json")
        self.assertEqual(jsongrid.read_json_grid(self.path("w_vel.json"))[0]["WKT"], "")


class OptionTests(TurbulenceCase):
    def test_defaults_write_what_they_did(self):
        self.done()
        self.assertEqual(sorted(os.listdir(self.out)), ["w_ang.asc", "w_ang.prj", "w_vel.asc", "w_vel.prj"])

    def test_atm_names_the_wind_grids(self):
        self.done("--uv", "--turbulence", "--formats", "json", "asc", "--atm", "--speed-units", "kph")
        with open(self.path("w.atm")) as fh:
            self.assertEqual(fh.read(), "WINDS\nMETRIC\n01 01 1200 w_vel.asc w_ang.asc\n")

    def test_refusals_write_nothing(self):
        npz = os.path.join(self.tmp.name, "o.npz")
        rasters = "asc, tif or json among --formats"
        for more, message in ((["--turbulence-column", "30"], "--turbulence-column: 30.0 m is not a height of the library"),
                              (["--turbulence-column", "457.2"], "--turbulence-column: 457.2 m is not a height"),
                              (["--turbulence-column", "nan"], "--turbulence-column: nan m is not a height"),
                              (["--turbulence", "--formats", "shp"], "--turbulence: only used with --grids and " + rasters),
                              (["--turbulence-column", "40", "--formats", "kmz"], "--turbulence-column: only used with"),
                              (["--uv", "--formats", "shp", "pdf"], "--uv: only used with " + rasters)):
            rc, _, err = self.query("--out", npz, *more)
            self.assertEqual(rc, 2, more)
            self.assertIn(message, err, more)
            self.assertFalse(os.path.exists(self.out) or os.path.exists(npz), more)
        points = os.path.join(self.tmp.name, "p.txt")
        with open(points, "w") as fh:
            fh.write("0 0\n")
        for more in (["--turbulence"], ["--turbulence-column", "40"], ["--uv"]):
            rc, _, err = ens.quiet_main(["query", self.case, "--direction", "0", "--speed", "6", "--height", "10",
                                         "--points", points] + more)
            self.assertEqual(rc, 2, more)
            self.assertTrue(re.search("%s: only used with --grids" % more[0], err), err)
        with self.assertRaisesRegex(turbulence.LibraryError, "--uv: only used with " + rasters):
            grids.check_export(Library(self.case), formats=("shp",), uv=True)


if __name__ == "__main__":
    unittest.main()
