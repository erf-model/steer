"""Tests of the GeoTIFF, shapefile and KMZ outputs of a wind library (tools/steer_library/geotiff.py,
shapefile.py, kmz.py), of the clip and the output resolution (grids.output_cells) and of the options --formats,
--resolution, --vector-resolution, --clip and --kmz-max-speed of tools/make_steer_library.py (CTest
steer_gis_selftest).

The library is the hand-written two-sector one of test_steer_ensemble.py, so the speeds and directions are
closed forms. The GeoTIFF is read by tools/tiff_to_xyz.py (a reader written for another purpose) and by
struct from the TIFF 6.0 and GeoTIFF 1.0 tag numbers; the shapefile by struct from the ESRI Shapefile Technical
Description; the KMZ by the standard library's zip and XML readers, its coordinates taken back to UTM with the
forward projection, which is checked on its own against pyproj. The direction attributes are compared with
WindNinja's ShapeVector::makeShapeFiles worked by hand, and the speed classes with KmlVector's equal-interval
rule.

ThirdPartyTests read the same files with rasterio (GDAL), pyshp and pyproj when they are installed and are
skipped otherwise.

    cd tools && python3 -m unittest -v test_steer_gis
"""
import math
import os
import struct
import sys
import tempfile
import unittest
import zipfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import test_steer_ensemble as ens  # noqa: E402
import tiff_to_xyz  # noqa: E402
from steer_case import geo  # noqa: E402
from steer_library import Library, LibraryError, geotiff, grids, kmz, shapefile  # noqa: E402

LAT, LON, ZONE = 43.40, -113.03, 12
MPH = 3600.0 / 1609.344
NX, NY, DX = ens.NX, ens.NY, ens.DX


def tiff_tags(path):
    """{tag: values} of a little-endian classic TIFF, read by struct from the tag numbers of the TIFF 6.0 and
    GeoTIFF 1.0 specifications."""
    with open(path, "rb") as fh:
        f = fh.read()
    assert f[:4] == b"II*\0"
    at = struct.unpack("<I", f[4:8])[0]
    fmt = {2: "s", 3: "H", 4: "I", 12: "d"}
    size = {2: 1, 3: 2, 4: 4, 12: 8}
    tags, order = {}, []
    for i in range(struct.unpack("<H", f[at:at + 2])[0]):
        tag, kind, count, value = struct.unpack("<HHII", f[at + 2 + 12 * i:at + 14 + 12 * i])
        nb = size[kind] * count
        raw = f[value:value + nb] if nb > 4 else f[at + 10 + 12 * i:at + 10 + 12 * i + nb]
        tags[tag] = raw.rstrip(b"\0").decode("ascii") if kind == 2 else struct.unpack("<%d%s" % (count, fmt[kind]), raw)
        order.append(tag)
    assert order == sorted(order), "TIFF tags must be in ascending order"
    return tags, len(f)


def geo_keys(tags):
    d = tags[34735]
    assert d[:3] == (1, 1, 0) and len(d) == 4 + 4 * d[3]
    return {d[k]: d[k + 3] for k in range(4, len(d), 4)}


class GisCase(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.case = os.path.join(self.tmp.name, "case")
        ens.write_library(self.case, ens.domain(center_lat_lon=[LAT, LON]))
        self.out = os.path.join(self.tmp.name, "out")
        east, north, _, _ = geo.latlon_to_utm(LAT, LON)
        self.origin = (float(east), float(north))
        gx, gy = np.meshgrid(ens.X, ens.Y, indexing="ij")
        self.gx, self.gy = gx, gy
        self.f0 = ens.f0(gx, gy)
        self.f90 = ens.f90(gx, gy)
        self.f90[ens.REVERSED] = 0.3

    def tearDown(self):
        self.tmp.cleanup()

    def query(self, *more, direction="0", speed="6"):
        """query at 10 m into self.out with the prefix w; --speed or --prefix in more take the place of these."""
        more = list(more)
        if "--speed" in more:
            speed = more.pop(more.index("--speed") + 1)
            more.remove("--speed")
        named = [] if "--prefix" in more else ["--prefix", "w"]
        return ens.quiet_main(["query", self.case, "--direction", direction, "--speed", speed, "--height", "10",
                               "--grids", self.out] + named + more)

    def path(self, name):
        return os.path.join(self.out, name)


class ProjectionTests(unittest.TestCase):
    def test_utm_to_latlon_against_pyproj(self):
        """EPSG:32612, 32740 and 32633 to EPSG:4326 with pyproj 3.8.0 (PROJ 9.5), stored here."""
        for zone, south, east, north, lat, lon in ((12, False, 335613.4339877729, 4807236.990838195,
                                                    43.3999999996, -113.0300000000),
                                                   (40, True, 344000.0, 7666000.0, -21.1004412092, 55.4980937143),
                                                   (33, False, 700000.0, 8650000.0, 77.7947726719, 23.5027499941)):
            got = geo.utm_to_latlon(east, north, zone, south)
            self.assertAlmostEqual(float(got[0]), lat, delta=1.0e-8)
            self.assertAlmostEqual(float(got[1]), lon, delta=1.0e-8)

    def test_there_and_back(self):
        rng = np.random.default_rng(3)
        for zone, south, lat0 in ((12, False, 43.4), (40, True, -21.1), (31, False, 0.5), (19, True, -55.0)):
            lat = lat0 + rng.uniform(-2.0, 2.0, 200)
            lon = 6.0 * zone - 183.0 + rng.uniform(-3.5, 3.5, 200)
            east, north, _, _ = geo.latlon_to_utm(lat, lon, zone, south)
            back = geo.utm_to_latlon(east, north, zone, south)
            np.testing.assert_allclose(back[0], lat, atol=1.0e-8, rtol=0.0)
            np.testing.assert_allclose(back[1], lon, atol=1.0e-8, rtol=0.0)


class CellTests(unittest.TestCase):
    """The columns are 6 x 4 cells of 25 m: the extent is 150 m by 100 m from (-75, -50)."""

    def test_no_change(self):
        xs, ys, note = grids.output_cells(ens.X, ens.Y)
        np.testing.assert_array_equal(xs, ens.X)
        np.testing.assert_array_equal(ys, ens.Y)
        self.assertEqual(note, "")
        xs, ys, note = grids.output_cells(ens.X, ens.Y, resolution=25.0, clip=0.0)
        np.testing.assert_array_equal(xs, ens.X)
        self.assertEqual(note, "")

    def test_clip_snaps_to_cells(self):
        """WindNinja's clipGridInPlaceSnapToCells: (int)(cells * percent / 100 + 0.5) cells off each side."""
        xs, ys, note = grids.output_cells(ens.X, ens.Y, clip=10.0)           # 0.6 -> 1 cell in x, 0.4 -> 0 in y
        np.testing.assert_array_equal(xs, ens.X[1:5])
        np.testing.assert_array_equal(ys, ens.Y)
        self.assertIn("clipped by 1 and 0 cells of 25 m", note)
        xs, ys, _ = grids.output_cells(ens.X, ens.Y, clip=25.0)              # 1.5 -> 2 and 1.0 -> 1
        np.testing.assert_array_equal(xs, ens.X[2:4])
        np.testing.assert_array_equal(ys, ens.Y[1:3])
        xs, ys, note = grids.output_cells(ens.X, ens.Y, clip=5.0)            # 0.3 and 0.2: nothing
        np.testing.assert_array_equal(xs, ens.X)
        self.assertEqual(note, "")

    def test_resolution_from_the_south_west_corner(self):
        xs, ys, note = grids.output_cells(ens.X, ens.Y, resolution=50.0)
        np.testing.assert_allclose(xs, [-50.0, 0.0, 50.0])
        np.testing.assert_allclose(ys, [-25.0, 25.0])
        self.assertIn("3 x 2 cells of 50 m", note)
        xs, ys, _ = grids.output_cells(ens.X, ens.Y, resolution=40.0)        # 3 and 2 cells fit; 30 and 20 m left
        np.testing.assert_allclose(xs, [-55.0, -15.0, 25.0])
        np.testing.assert_allclose(ys, [-30.0, 10.0])
        xs, ys, _ = grids.output_cells(ens.X, ens.Y, resolution=10.0)
        self.assertEqual((len(xs), len(ys)), (15, 10))
        np.testing.assert_allclose(xs[[0, -1]], [-70.0, 70.0])

    def test_clip_then_resolution(self):
        xs, ys, note = grids.output_cells(ens.X, ens.Y, resolution=10.0, clip=10.0)       # x: -50 to 50
        np.testing.assert_allclose(xs, -45.0 + 10.0 * np.arange(10))
        np.testing.assert_allclose(ys, -45.0 + 10.0 * np.arange(10))
        self.assertIn("clipped", note)
        self.assertIn("10 x 10 cells of 10 m", note)

    def test_refusals_name_the_option(self):
        for clip in (-1.0, 50.0, 75.0, float("nan"), float("inf")):
            with self.assertRaisesRegex(LibraryError, "^--clip: "):
                grids.output_cells(ens.X, ens.Y, clip=clip)
        with self.assertRaisesRegex(LibraryError, "^--clip: 40 percent leaves 2 x 0 cells"):
            grids.output_cells(ens.X, ens.Y, clip=40.0)
        for res in (0.0, -5.0, float("nan"), float("inf")):
            with self.assertRaisesRegex(LibraryError, "^--resolution: "):
                grids.output_cells(ens.X, ens.Y, resolution=res)
        with self.assertRaisesRegex(LibraryError, "^--resolution: 60 m gives 2 x 1 cells"):
            grids.output_cells(ens.X, ens.Y, resolution=60.0)
        with self.assertRaisesRegex(LibraryError, "^--vector-resolution: 60 m"):
            grids.output_cells(ens.X, ens.Y, resolution=60.0, option="--vector-resolution")
        self.assertEqual(len(grids.output_cells(ens.X, ens.Y, clip=49.0 * 0.5)[0]), 4)    # 24.5: 1.47 -> 1 cell


class GeoTiffTests(GisCase):
    def test_tags_values_and_georeference(self):
        """One strip of 64-bit floats, the north row first; the tie point is the north-west corner; UTM 12N."""
        field = 3.0 + 0.01 * self.gx - 0.002 * self.gy ** 2
        field[2, NY - 1] = np.nan
        path = os.path.join(self.tmp.name, "f.tif")
        self.assertEqual(geotiff.write_geotiff(path, ens.X, ens.Y, field, (500000.0, 4100000.0), -9999.0,
                                               epsg=32613, name="Wind Speed", units="mph"), [path])
        tags, size = tiff_tags(path)
        self.assertEqual((tags[256], tags[257], tags[258], tags[259], tags[262], tags[277], tags[284], tags[339]),
                         ((NX,), (NY,), (64,), (1,), (1,), (1,), (1,), (3,)))
        self.assertEqual((tags[273], tags[278], tags[279]), ((8,), (NY,), (8 * NX * NY,)))
        self.assertEqual(tags[33550], (DX, DX, 0.0))
        self.assertEqual(tags[33922], (0.0, 0.0, 0.0, 500000.0 - 75.0, 4100000.0 + 50.0, 0.0))
        self.assertEqual(geo_keys(tags), {1024: 1, 1025: 1, 3072: 32613, 3076: 9001})
        self.assertEqual(float(tags[42113]), -9999.0)
        self.assertEqual(tags[42112], '<GDALMetadata>\n  <Item name="DESCRIPTION" sample="0" role="description">'
                                      'Wind Speed</Item>\n  <Item name="UNITS" sample="0">mph</Item>\n'
                                      '</GDALMetadata>')
        with open(path, "rb") as fh:
            rows = np.frombuffer(fh.read()[8:8 + 8 * NX * NY], dtype="<f8").reshape(NY, NX)
        np.testing.assert_array_equal(rows[0], np.where(np.isnan(field[:, -1]), -9999.0, field[:, -1]))
        np.testing.assert_array_equal(rows[-1], field[:, 0])                    # the south row last, west first
        a, x0, y0, sx, sy = tiff_to_xyz.read_tiff(path)                         # the repository's other reader
        self.assertEqual((x0, y0, sx, sy), (499925.0, 4100050.0, DX, DX))
        np.testing.assert_array_equal(a[::-1].T, field)
        back = geotiff.read_geotiff(path)
        np.testing.assert_array_equal(back["field"], field)
        np.testing.assert_array_equal(back["x"], ens.X + 500000.0)
        np.testing.assert_array_equal(back["y"], ens.Y + 4100000.0)
        self.assertEqual((back["name"], back["units"], back["nodata"]), ("Wind Speed", "mph", -9999.0))

    def test_projection_from_a_prj_file_and_none(self):
        """A .prj's text has no code for the keys: it goes to the .aux.xml sidecar; with neither, no projection."""
        path = os.path.join(self.tmp.name, "f.tif")
        files = geotiff.write_geotiff(path, ens.X, ens.Y, self.f0, (0.0, 0.0), -9999.0, epsg=32613,
                                      wkt='PROJCS["a & b",\n  UNIT["Meter",1.0]]\n', name="k")
        self.assertEqual(files, [path, path + ".aux.xml"])
        self.assertEqual(geo_keys(tiff_tags(path)[0]), {1025: 1})
        with open(path + ".aux.xml") as fh:
            self.assertEqual(fh.read(), "<PAMDataset>\n  <SRS>PROJCS[&quot;a &amp; b&quot;, UNIT[&quot;Meter&quot;,"
                                        "1.0]]</SRS>\n</PAMDataset>\n")
        self.assertNotIn("UNITS", tiff_tags(path)[0][42112])
        os.remove(path + ".aux.xml")
        self.assertEqual(geotiff.write_geotiff(path, ens.X, ens.Y, self.f0, (0.0, 0.0), -9999.0), [path])
        tags, _ = tiff_tags(path)
        self.assertEqual(geo_keys(tags), {1025: 1})
        self.assertNotIn(42112, tags)
        self.assertFalse(os.path.exists(path + ".aux.xml"))

    def test_refuses_a_field_of_another_shape(self):
        path = os.path.join(self.tmp.name, "f.tif")
        with self.assertRaisesRegex(LibraryError, "GeoTIFF: a field of shape"):
            geotiff.write_geotiff(path, ens.X, ens.Y, self.f0.T, (0.0, 0.0), -9999.0)
        for x, y in ((ens.X, 2.0 * ens.Y), (ens.X ** 3, ens.Y), (ens.X[::-1], ens.Y), (ens.X, ens.Y[::-1])):
            with self.assertRaisesRegex(LibraryError, "GeoTIFF: the cells are not uniform squares"):
                geotiff.write_geotiff(path, x, y, self.f0, (0.0, 0.0), -9999.0)
        self.assertFalse(os.path.exists(path))

    def test_sidecars_of_an_earlier_export_are_removed(self):
        """A .tif.aux.xml or .prj left by an export with --prj would be read for a later export without it."""
        own = os.path.join(self.tmp.name, "own.prj")
        with open(own, "w", encoding="utf-8") as fh:
            fh.write("\ufeffPROJCS[own]\r\n")                                    # a byte-order mark, as Windows writes
        rc, _, err = self.query("--formats", "asc", "tif", "shp", "--prj", own)
        self.assertEqual(rc, 0, err)
        with open(self.path("w_vel.tif.aux.xml"), encoding="utf-8") as fh:
            self.assertIn("<SRS>PROJCS[own]</SRS>", fh.read())
        bare = os.path.join(self.tmp.name, "bare")
        ens.write_library(bare)
        rc, _, err = ens.quiet_main(["query", bare, "--direction", "0", "--speed", "6", "--height", "10",
                                     "--grids", self.out, "--prefix", "w", "--formats", "asc", "tif", "shp"])
        self.assertEqual(rc, 0, err)
        self.assertEqual(sorted(os.listdir(self.out)), ["w.dbf", "w.shp", "w.shx", "w_ang.asc", "w_ang.tif",
                                                        "w_vel.asc", "w_vel.tif"])
        empty = os.path.join(self.tmp.name, "empty.prj")
        with open(empty, "w") as fh:
            fh.write(" \n")
        rc, _, err = self.query("--formats", "tif", "--prj", empty, "--prefix", "e")
        self.assertEqual(rc, 2)
        self.assertIn("--prj: %s is empty" % empty, err)
        self.assertFalse([n for n in os.listdir(self.out) if n.startswith("e")])

    def test_query_writes_the_grids_as_geotiff(self):
        """--formats asc tif: the two formats hold the same cells; the speed in mph, the direction 0 (from north)."""
        rc, out, err = self.query("--formats", "asc", "tif", "--speed-units", "mph")
        self.assertEqual(rc, 0, err)
        self.assertEqual(sorted(os.listdir(self.out)), ["w_ang.asc", "w_ang.prj", "w_ang.tif", "w_vel.asc",
                                                        "w_vel.prj", "w_vel.tif"])
        vel = geotiff.read_geotiff(self.path("w_vel.tif"))
        np.testing.assert_allclose(vel["field"], 6.0 * self.f0 * MPH, rtol=1e-14)
        np.testing.assert_allclose(vel["x"], ens.X + self.origin[0], rtol=0, atol=1e-6)
        np.testing.assert_allclose(vel["y"], ens.Y + self.origin[1], rtol=0, atol=1e-6)
        self.assertEqual(vel["keys"], {1024: 1, 1025: 1, 3072: 32612, 3076: 9001})
        self.assertEqual((vel["name"], vel["units"]), ("Wind Speed", "mph"))
        ang = geotiff.read_geotiff(self.path("w_ang.tif"))
        np.testing.assert_array_equal(ang["field"], np.zeros((NX, NY)))
        self.assertEqual((ang["name"], ang["units"]), ("Wind Direction", "degrees"))
        head, asc, ax, ay = grids.read_grid(self.path("w_vel.asc"))
        np.testing.assert_allclose(asc, vel["field"], rtol=1e-8)
        np.testing.assert_allclose(ax, vel["x"], rtol=0, atol=1e-6)
        np.testing.assert_allclose(ay, vel["y"], rtol=0, atol=1e-6)
        self.assertIn("wrote %s" % self.path("w_vel.tif"), out)

    def test_tif_alone_southern_zone_and_calm(self):
        """--formats tif writes no .asc; a southern centre is EPSG:327zz; a calm cell is no data in the direction."""
        case = os.path.join(self.tmp.name, "south")
        ens.write_library(case, ens.domain(center_lat_lon=[-21.1, 55.5]))
        rc, _, err = ens.quiet_main(["query", case, "--direction", "90", "--speed", "6", "--height", "10",
                                     "--grids", self.out, "--prefix", "s", "--formats", "tif"])
        self.assertEqual(rc, 0, err)
        self.assertEqual(sorted(os.listdir(self.out)), ["s_ang.tif", "s_vel.tif"])
        self.assertEqual(geotiff.read_geotiff(self.path("s_vel.tif"))["keys"][3072], 32740)
        rest = dict(speed=np.zeros((NX, NY)), u=np.zeros((NX, NY)), v=np.zeros((NX, NY)))
        grids.export_grids(Library(case), self.out, "s", rest, ("speed", "u", "v"), formats=("tif",))
        self.assertTrue(np.isnan(geotiff.read_geotiff(self.path("s_ang.tif"))["field"]).all())
        with open(self.path("s_ang.tif"), "rb") as fh:
            self.assertEqual(struct.unpack("<d", fh.read()[8:16])[0], -9999.0)

    def test_prj_option_and_no_georeference(self):
        own = os.path.join(self.tmp.name, "own.prj")
        with open(own, "w") as fh:
            fh.write("PROJCS[own]\n")
        rc, _, err = self.query("--formats", "tif", "shp", "--prj", own)
        self.assertEqual(rc, 0, err)
        self.assertEqual(sorted(os.listdir(self.out)), ["w.dbf", "w.prj", "w.shp", "w.shx", "w_ang.tif",
                                                        "w_ang.tif.aux.xml", "w_vel.tif", "w_vel.tif.aux.xml"])
        self.assertEqual(geotiff.read_geotiff(self.path("w_vel.tif"))["keys"], {1025: 1})
        with open(self.path("w_vel.tif.aux.xml")) as fh:
            self.assertIn("<SRS>PROJCS[own]</SRS>", fh.read())
        with open(self.path("w.prj")) as fh:
            self.assertEqual(fh.read(), "PROJCS[own]\n")
        bare = os.path.join(self.tmp.name, "bare")
        ens.write_library(bare)                                               # no case_resolved.yaml: the case frame
        out = os.path.join(self.tmp.name, "bare_out")
        rc, _, err = ens.quiet_main(["query", bare, "--direction", "0", "--speed", "6", "--height", "10",
                                     "--grids", out, "--prefix", "b", "--formats", "tif", "shp"])
        self.assertEqual(rc, 0, err)
        self.assertEqual(sorted(os.listdir(out)), ["b.dbf", "b.shp", "b.shx", "b_ang.tif", "b_vel.tif"])
        back = geotiff.read_geotiff(os.path.join(out, "b_vel.tif"))
        self.assertEqual(back["keys"], {1025: 1})
        np.testing.assert_array_equal(back["x"], ens.X)

    def test_ensemble_statistics_as_geotiff(self):
        rc, _, err = ens.quiet_main(["ensemble", self.case, "--height", "10", "--directions", "0", "--speeds", "6",
                                     "--percentiles", "50", "--thresholds", "--grids", self.out, "--prefix", "e",
                                     "--formats", "tif", "--speed-units", "kph"])
        self.assertEqual(rc, 0, err)
        names = sorted(os.listdir(self.out))
        self.assertIn("e_vel.tif", names)
        self.assertIn("e_p50.tif", names)
        self.assertIn("e_preversal.tif", names)
        self.assertFalse([n for n in names if not n.endswith(".tif")])
        p50 = geotiff.read_geotiff(self.path("e_p50.tif"))
        np.testing.assert_allclose(p50["field"], 6.0 * self.f0 * 3.6, rtol=1e-12)
        self.assertEqual((p50["name"], p50["units"]), ("p50", "kph"))
        self.assertEqual(geotiff.read_geotiff(self.path("e_preversal.tif"))["units"], "")


class ShapefileTests(GisCase):
    def test_direction_attributes_as_windninja(self):
        """ShapeVector::makeShapeFiles by hand: dir; dir + 180 (less 360 above 360) - 90 (+ 360 below 0);
        dir + 180 (less 360 above 360); each (long)(value + 0.5)."""
        for frm, expect in ((0.0, (0, 90, 180)), (90.0, (90, 180, 270)), (180.0, (180, 270, 360)),
                            (270.0, (270, 0, 90)), (44.5, (45, 135, 225)), (359.6, (360, 90, 180)),
                            (180.2, (180, 270, 0)), (89.4, (89, 179, 269)), (269.7, (270, 360, 90))):
            self.assertEqual(shapefile.directions(frm), expect, frm)

    def test_bytes_of_the_three_files(self):
        """Two points and a calm one, against the ESRI Shapefile Technical Description and dBASE III."""
        path = os.path.join(self.tmp.name, "v.shp")
        files = shapefile.write_points(path, [10.0, 30.0, 20.0, 5.0], [200.0, 100.0, 150.0, 1.0],
                                       [3.44, 12.36, 0.0, np.nan], [270.0, 44.5, np.nan, 10.0], "PROJCS[x]")
        stem = os.path.join(self.tmp.name, "v")
        self.assertEqual(files, [stem + ".shp", stem + ".shx", stem + ".dbf", stem + ".prj"])
        with open(stem + ".shp", "rb") as fh:
            shp = fh.read()
        self.assertEqual(len(shp), 100 + 3 * 28)                                # the point with no speed is left out
        self.assertEqual(struct.unpack(">7i", shp[:28]), (9994, 0, 0, 0, 0, 0, len(shp) // 2))
        self.assertEqual(struct.unpack("<2i", shp[28:36]), (1000, 1))
        self.assertEqual(struct.unpack("<8d", shp[36:100]), (10.0, 100.0, 30.0, 200.0, 0.0, 0.0, 0.0, 0.0))
        for i, (x, y) in enumerate(((10.0, 200.0), (30.0, 100.0), (20.0, 150.0))):
            rec = shp[100 + 28 * i:128 + 28 * i]
            self.assertEqual(struct.unpack(">2i", rec[:8]), (i + 1, 10))        # the number from 1; 10 words
            self.assertEqual(struct.unpack("<i2d", rec[8:]), (1, x, y))
        with open(stem + ".shx", "rb") as fh:
            shx = fh.read()
        self.assertEqual(len(shx), 100 + 3 * 8)
        self.assertEqual(struct.unpack(">i", shx[24:28])[0], len(shx) // 2)
        self.assertEqual(shx[28:100], shp[28:100])
        self.assertEqual(struct.unpack(">6i", shx[100:]), (50, 10, 64, 10, 78, 10))        # offsets in words
        with open(stem + ".dbf", "rb") as fh:
            dbf = fh.read()
        self.assertEqual(struct.unpack("<4BIHH", dbf[:12]), (3, 95, 7, 26, 3, 32 + 4 * 32 + 1, 41))
        self.assertEqual(dbf[12:32], bytes(20))
        for i, (name, width, decimals) in enumerate((("speed", 16, 1), ("dir", 8, 0), ("AM_dir", 8, 0),
                                                     ("QGIS_dir", 8, 0))):
            d = dbf[32 + 32 * i:64 + 32 * i]
            self.assertEqual(d[:11], name.encode().ljust(11, b"\0"))
            self.assertEqual((d[11:12], d[16], d[17]), (b"N", width, decimals))
        self.assertEqual(dbf[160:161], b"\r")
        self.assertEqual(dbf[161:].decode(),
                         " " + "3.4".rjust(16) + "270".rjust(8) + "0".rjust(8) + "90".rjust(8)
                         + " " + "12.4".rjust(16) + "45".rjust(8) + "135".rjust(8) + "225".rjust(8)
                         + " " + "0.0".rjust(16) + " " * 24 + "\x1a")
        with open(stem + ".prj") as fh:
            self.assertEqual(fh.read(), "PROJCS[x]\n")
        back = shapefile.read_points(path)
        np.testing.assert_array_equal(back["points"], [[10.0, 200.0], [30.0, 100.0], [20.0, 150.0]])
        self.assertEqual(back["records"][0], dict(speed=3.4, dir=270, AM_dir=0, QGIS_dir=90))
        self.assertEqual(back["records"][2], dict(speed=0.0, dir=None, AM_dir=None, QGIS_dir=None))

    def test_refusals(self):
        path = os.path.join(self.tmp.name, "v.shp")
        with self.assertRaisesRegex(LibraryError, "shapefile: no cell has a speed"):
            shapefile.write_points(path, [1.0], [2.0], [np.nan], [0.0])
        with self.assertRaisesRegex(LibraryError, "shapefile: 2, 2, 1 and 2 values"):
            shapefile.write_points(path, [1.0, 2.0], [2.0, 3.0], [1.0], [0.0, 1.0])
        with self.assertRaisesRegex(LibraryError, "a speed is 0 or more and fits the attribute"):
            shapefile.write_points(path, [1.0], [2.0], [1.0e13], [0.0])
        for direction in (-0.5, 360.5, 1.0e9, float("inf")):
            with self.assertRaisesRegex(LibraryError, "shapefile: directions of .* a direction is 0 to 360"):
                shapefile.write_points(path, [1.0, 2.0], [2.0, 3.0], [1.0, 1.0], [np.nan, direction])
        with self.assertRaisesRegex(LibraryError, "shapefile: speeds of -1 to 2"):
            shapefile.write_points(path, [1.0, 2.0], [2.0, 3.0], [-1.0, 2.0], [0.0, 0.0])
        self.assertFalse(os.path.exists(path))
        shapefile.write_points(path, [1.0], [2.0], [9.0e12], [0.0], "PROJCS[x]")
        self.assertTrue(os.path.exists(os.path.join(self.tmp.name, "v.prj")))
        shapefile.write_points(path, [1.0], [2.0], [9.0e12], [360.0])
        self.assertEqual(shapefile.read_points(path)["records"][0]["speed"], 9.0e12)
        self.assertFalse(os.path.exists(os.path.join(self.tmp.name, "v.prj")))

    def test_query_writes_the_wind_as_points(self):
        """One point per column, the south row first and west to east; the wind from 90 degrees with the column
        that blows back (from 270)."""
        rc, out, err = self.query("--formats", "shp", "--speed-units", "mph", direction="90", speed="10")
        self.assertEqual(rc, 0, err)
        self.assertEqual(sorted(os.listdir(self.out)), ["w.dbf", "w.prj", "w.shp", "w.shx"])
        back = shapefile.read_points(self.path("w.shp"))
        self.assertEqual(len(back["records"]), NX * NY)
        east = self.origin[0] + np.tile(ens.X, NY)
        north = self.origin[1] + np.repeat(ens.Y, NX)
        np.testing.assert_allclose(back["points"][:, 0], east, rtol=0, atol=1e-6)
        np.testing.assert_allclose(back["points"][:, 1], north, rtol=0, atol=1e-6)
        np.testing.assert_allclose(back["box"], (east.min(), north.min(), east.max(), north.max()), rtol=0, atol=1e-6)
        speed = (10.0 * self.f90 * MPH).T.ravel()                                # y slow, x fast
        for i, rec in enumerate(back["records"]):
            self.assertEqual(rec["speed"], float("%.1f" % speed[i]), i)
            blows_back = i == ens.REVERSED[1] * NX + ens.REVERSED[0]
            self.assertEqual((rec["dir"], rec["AM_dir"], rec["QGIS_dir"]),
                             (270, 0, 90) if blows_back else (90, 180, 270), i)
        with open(self.path("w.prj")) as fh:
            self.assertIn('PROJCS["WGS_1984_UTM_Zone_12N"', fh.read())
        self.assertIn("wrote %s" % self.path("w.dbf"), out)


class KmzTests(GisCase):
    def test_classes_as_windninja_equal_interval(self):
        """KmlVector::calcSpeedSplitVals (equal_interval): six bounds i * max / 5; a speed is in the first class
        whose upper bound is not below it."""
        splits = kmz.speed_splits(10.0)
        self.assertEqual(splits, [0.0, 2.0, 4.0, 6.0, 8.0, 10.0])
        self.assertEqual([kmz.speed_class(s, splits) for s in (0.0, 2.0, 2.01, 4.0, 5.0, 6.0, 6.5, 8.0, 8.01, 10.0,
                                                               12.0)], [0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4])
        self.assertEqual(kmz.legend_labels(splits), ["8.00 - 10.00", "6.00 - 7.99", "4.00 - 5.99", "2.00 - 3.99",
                                                     "0.00 - 1.99"])
        self.assertEqual([c[:2] for c in kmz.CLASSES], [("blue", "ffff0000"), ("green", "ff00ff00"),
                                                        ("yellow", "ff00ffff"), ("orange", "ff007fff"),
                                                        ("red", "ff0000ff")])        # KML colours are aabbggrr

    def test_arrow_geometry(self):
        """Half-length 0.5 * factor of the cell, head 0.4 of it; towards 90 degrees the tip is east of the tail."""
        tail, tip, left, right, last = kmz.arrow(100.0, 200.0, 50.0, 90.0, 0.8)
        np.testing.assert_allclose(tail, (80.0, 200.0), atol=1e-12)
        np.testing.assert_allclose(tip, (120.0, 200.0), atol=1e-12)
        self.assertEqual(last, tip)
        np.testing.assert_allclose(sorted((left, right)), [(112.0, 192.0), (112.0, 208.0)], atol=1e-12)
        tail, tip, _, _, _ = kmz.arrow(0.0, 0.0, 50.0, 180.0, 0.4)               # towards the south
        np.testing.assert_allclose((tail, tip), ((0.0, 10.0), (0.0, -10.0)), atol=1e-12)
        tail, tip, _, _, _ = kmz.arrow(0.0, 0.0, 10.0, 45.0, 1.0)
        np.testing.assert_allclose(tip, (5.0 * math.sin(math.pi / 4), 5.0 * math.cos(math.pi / 4)), atol=1e-12)
        square = kmz.arrow(0.0, 0.0, 32.0, None, 1.0)
        self.assertEqual(square, [(-2.0, 2.0), (2.0, 2.0), (2.0, -2.0), (-2.0, -2.0), (-2.0, 2.0)])

    def kmz_of(self, *more, direction="0", speed="6"):
        rc, out, err = self.query("--formats", "kmz", *more, direction=direction, speed=speed)
        self.assertEqual(rc, 0, err)
        prefix = more[more.index("--prefix") + 1] if "--prefix" in more else "w"
        return kmz.read_kmz(self.path(prefix + ".kmz"))

    def test_query_writes_arrows(self):
        """The wind from the north at 6 m/s: speed 6 f0, the classes over 0 to its largest value; each arrow's
        corners, taken back to UTM, are the arrow drawn in the projection; Angle adds the meridian convergence."""
        back = self.kmz_of()
        self.assertEqual(os.listdir(self.out), ["w.kmz"])
        self.assertEqual(back["files"], ["doc.kml", "legend.png"])
        speed = (6.0 * self.f0).T.ravel()
        np.testing.assert_allclose(back["splits"], [i * speed.max() / 5.0 for i in range(6)], rtol=1e-8)
        self.assertEqual(len(back["arrows"]), NX * NY)
        east = self.origin[0] + np.tile(ens.X, NY)
        north = self.origin[1] + np.repeat(ens.Y, NX)
        styles = set()
        for i, a in enumerate(back["arrows"]):
            self.assertEqual(a["name"], "Cell %d" % i)
            self.assertAlmostEqual(a["speed"], speed[i], places=5)
            k = kmz.speed_class(speed[i], back["splits"])
            self.assertEqual(a["style"], kmz.CLASSES[k][0])
            styles.add(a["style"])
            half = DX * 0.5 * kmz.CLASSES[k][3]
            lon, lat = zip(*a["coordinates"])
            ce, cn, _, _ = geo.latlon_to_utm(lat, lon, ZONE, False)
            np.testing.assert_allclose(ce[:2], [east[i], east[i]], rtol=0, atol=2e-3)       # 8 decimals of a degree
            np.testing.assert_allclose(cn[:2], [north[i] + half, north[i] - half], rtol=0, atol=2e-3)   # to the south
            self.assertEqual(a["coordinates"][1], a["coordinates"][4])
            np.testing.assert_allclose(sorted(ce[2:4]), [east[i] - 0.4 * half, east[i] + 0.4 * half], atol=2e-3)
            np.testing.assert_allclose(cn[2:4], north[i] - 0.6 * half, rtol=0, atol=2e-3)
            lat_c, lon_c = geo.utm_to_latlon(east[i], north[i], ZONE)
            convergence = math.degrees(math.atan(math.tan(math.radians(lon_c + 111.0))
                                                 * math.sin(math.radians(lat_c))))
            self.assertAlmostEqual(a["angle"], convergence % 360.0, places=3)             # grid direction 0
        self.assertLess(abs(convergence + 1.395), 0.01)                # 2.03 degrees west of the meridian at 43.4 N
        self.assertEqual(styles, {"yellow", "orange", "red"})          # 6 f0 is 4.5 to 7.5 m/s: no slow class

    def test_one_colour_scale_for_several_runs(self):
        """--kmz-max-speed: the same bounds whatever the field; a speed above the top is in the top class."""
        slow = self.kmz_of("--kmz-max-speed", "20", speed="2")
        fast = self.kmz_of("--kmz-max-speed", "20", speed="12")
        self.assertEqual(slow["splits"], [0.0, 4.0, 8.0, 12.0, 16.0, 20.0])
        self.assertEqual(fast["splits"], slow["splits"])
        self.assertEqual({a["style"] for a in slow["arrows"]}, {"blue"})               # 1.5 to 2.5 m/s
        self.assertEqual({a["style"] for a in fast["arrows"]}, {"yellow", "orange"})   # 9 to 15 m/s
        over = self.kmz_of("--kmz-max-speed", "5")
        self.assertEqual(over["splits"][-1], 5.0)
        self.assertEqual({a["style"] for a in over["arrows"] if a["speed"] > 5.0}, {"red"})
        with zipfile.ZipFile(self.path("w.kmz")) as z:                          # the top class is open: '> 4.00'
            self.assertEqual(z.read("legend.png"), kmz.legend_png(over["splits"], "mps", above=True))
        mph = self.kmz_of("--kmz-max-speed", "20", "--speed-units", "mph", "--prefix", "a&b <c>", speed="2")
        with zipfile.ZipFile(self.path("a&b <c>.kmz")) as z:
            self.assertEqual(z.read("legend.png"), kmz.legend_png(mph["splits"], "mph"))
            self.assertNotEqual(z.read("legend.png"), kmz.legend_png(mph["splits"], "mps"))
            kml = z.read("doc.kml").decode("utf-8")
            self.assertEqual([i.create_system for i in z.infolist()], [3, 3])
        self.assertIn("<name>a&amp;b &lt;c&gt;</name>", kml)
        self.assertIn("<description>Speed in mph;", kml)
        self.assertEqual(mph["splits"], slow["splits"])                                # in the units of the speeds
        self.assertAlmostEqual(mph["arrows"][0]["speed"], slow["arrows"][0]["speed"] * MPH, places=5)

    def test_calm_cells_and_true_north(self):
        """From 90 degrees the Angle is 90 plus the convergence; the reversed column's is 270 plus it. A field at
        rest has no scale of its own; with one given its cells are squares with no Angle."""
        back = self.kmz_of(direction="90", speed="10")
        ref = back["arrows"][0]["angle"]
        self.assertLess(abs(ref - (90.0 - 1.395)), 0.01)
        rev = back["arrows"][ens.REVERSED[1] * NX + ens.REVERSED[0]]
        self.assertLess(abs(rev["angle"] - (270.0 - 1.395)), 0.01)
        lon, lat = zip(*rev["coordinates"])
        ce, _, _, _ = geo.latlon_to_utm(lat, lon, ZONE, False)
        self.assertGreater(ce[1], ce[0])                                         # the tip is east of the tail
        rest = dict(speed=np.zeros((NX, NY)), u=np.zeros((NX, NY)), v=np.zeros((NX, NY)))
        lib = Library(self.case)
        with self.assertRaisesRegex(LibraryError, "--formats kmz: the largest speed of the field is 0 m/s"):
            grids.export_grids(lib, self.out + "_rest", "w", rest, ("speed", "u", "v"), formats=("asc", "kmz"))
        self.assertFalse(os.path.exists(self.out + "_rest"))                     # refused before the .asc
        grids.export_grids(lib, self.out, "w", rest, ("speed", "u", "v"), formats=("kmz",), kmz_max_speed=5.0)
        calm = kmz.read_kmz(self.path("w.kmz"))
        self.assertEqual({(a["angle"], a["style"], a["speed"]) for a in calm["arrows"]}, {(None, "blue", 0.0)})
        lon, lat = zip(*calm["arrows"][0]["coordinates"])
        ce, cn, _, _ = geo.latlon_to_utm(lat, lon, ZONE, False)
        np.testing.assert_allclose(ce - (self.origin[0] + ens.X[0]), np.array([-1, 1, 1, -1, -1]) * DX / 16, atol=2e-3)
        np.testing.assert_allclose(cn - (self.origin[1] + ens.Y[0]), np.array([1, 1, -1, -1, 1]) * DX / 16, atol=2e-3)

    def test_legend_image_and_same_bytes(self):
        """legend.png is an 8-bit RGB PNG whose rows hold the five colours, the fastest first; two exports of one
        wind are the same bytes."""
        import zlib
        self.kmz_of("--kmz-max-speed", "10")
        with open(self.path("w.kmz"), "rb") as fh:
            first = fh.read()
        with zipfile.ZipFile(self.path("w.kmz")) as z:
            self.assertEqual([i.date_time for i in z.infolist()], [(1980, 1, 1, 0, 0, 0)] * 2)
            png = z.read("legend.png")
            kml = z.read("doc.kml").decode("utf-8")
        self.assertEqual(png[:8], b"\x89PNG\r\n\x1a\n")
        self.assertEqual(png[12:16], b"IHDR")
        width, height, depth, colour = struct.unpack(">IIBB", png[16:26])
        self.assertEqual((depth, colour), (8, 2))
        at = png.index(b"IDAT")
        size = struct.unpack(">I", png[at - 4:at])[0]
        raw = zlib.decompress(png[at + 4:at + 4 + size])
        self.assertEqual(len(raw), height * (1 + 3 * width))
        self.assertEqual(struct.unpack(">I", png[at + 4 + size:at + 8 + size])[0],
                         zlib.crc32(png[at:at + 4 + size]) & 0xffffffff)
        pixels = np.frombuffer(raw, dtype=np.uint8).reshape(height, 1 + 3 * width)[:, 1:].reshape(height, width, 3)
        bars = [tuple(int(c) for c in pixels[8 + 22 * (i + 1) + 6, 10]) for i in range(5)]
        self.assertEqual(bars, [(255, 0, 0), (255, 127, 0), (255, 255, 0), (0, 255, 0), (0, 0, 255)])
        self.assertEqual(int(pixels[2, 2].sum()), 0)                             # a black ground
        self.assertGreater(int((pixels[8:22] == 255).all(axis=2).sum()), 20)     # the units' text
        self.assertIn("<href>legend.png</href>", kml)
        self.assertIn("Speed in m/s;", kml)
        self.assertIn('<Style id="orange"><LineStyle><color>ff007fff</color>', kml)
        self.kmz_of("--kmz-max-speed", "10")
        with open(self.path("w.kmz"), "rb") as fh:
            self.assertEqual(fh.read(), first)
        open_top = kmz.legend_png(kmz.speed_splits(10.0), "mph", above=True)
        self.assertNotEqual(open_top, kmz.legend_png(kmz.speed_splits(10.0), "mph"))

    def test_kmz_needs_latitude_and_longitude(self):
        bare = os.path.join(self.tmp.name, "bare")
        ens.write_library(bare, ens.domain(center=[500000.0, 4100000.0]))
        rc, _, err = ens.quiet_main(["query", bare, "--direction", "0", "--speed", "6", "--height", "10",
                                     "--grids", self.out, "--formats", "asc", "kmz"])
        self.assertEqual(rc, 2)
        self.assertIn("--formats kmz: a KMZ is in longitude and latitude", err)
        self.assertFalse(os.path.exists(self.out))                               # refused before the .asc is written

    def test_southern_hemisphere(self):
        """A centre at 21.1 S, 55.5 E (zone 40 south): the first arrow is at the south-west column."""
        case = os.path.join(self.tmp.name, "south")
        ens.write_library(case, ens.domain(center_lat_lon=[-21.1, 55.5]))
        rc, _, err = ens.quiet_main(["query", case, "--direction", "0", "--speed", "6", "--height", "10",
                                     "--grids", self.out, "--prefix", "s", "--formats", "kmz"])
        self.assertEqual(rc, 0, err)
        east, north, zone, south = geo.latlon_to_utm(-21.1, 55.5)
        self.assertEqual((zone, south), (40, True))
        a = kmz.read_kmz(self.path("s.kmz"))["arrows"][0]
        lon, lat = zip(*a["coordinates"])
        self.assertLess(max(abs(b + 21.1) for b in lat), 0.01)
        ce, cn, _, _ = geo.latlon_to_utm(lat, lon, 40, True)
        np.testing.assert_allclose(ce[:2], float(east) + ens.X[0], rtol=0, atol=2e-3)
        np.testing.assert_allclose(0.5 * (cn[0] + cn[1]), float(north) + ens.Y[0], rtol=0, atol=2e-3)
        self.assertGreater(cn[0], cn[1])                                         # towards the south
        lat_c, lon_c = geo.utm_to_latlon(float(east) + ens.X[0], float(north) + ens.Y[0], 40, True)
        convergence = math.degrees(math.atan(math.tan(math.radians(lon_c - 57.0)) * math.sin(math.radians(lat_c))))
        self.assertAlmostEqual(a["angle"], convergence % 360.0, places=3)
        self.assertGreater(convergence, 0.5)                   # west of the meridian, south of the equator: east

    def test_writer_refusals(self):
        path = os.path.join(self.tmp.name, "a.kmz")
        with self.assertRaisesRegex(LibraryError, "KMZ: no cell has a speed"):
            kmz.write_kmz(path, [1.0], [2.0], 10.0, [np.nan], [0.0], 12, False, "mps")
        with self.assertRaisesRegex(LibraryError, "KMZ: 1, 1, 2 and 1 values"):
            kmz.write_kmz(path, [1.0], [2.0], 10.0, [1.0, 2.0], [0.0], 12, False, "mps")
        with self.assertRaisesRegex(LibraryError, "KMZ: speed units 'knots'"):
            kmz.write_kmz(path, [1.0], [2.0], 10.0, [1.0], [0.0], 12, False, "knots")
        for top in (0.0, 0.049, -1.0, float("nan"), float("inf")):
            with self.assertRaisesRegex(LibraryError, "KMZ: the top of the colour scale"):
                kmz.write_kmz(path, [1.0], [2.0], 10.0, [1.0], [0.0], 12, False, "mps", max_speed=top)
        self.assertFalse(os.path.exists(path))
        kmz.write_kmz(path, [1.0], [2.0], 10.0, [1.0], [0.0], 12, False, "mps", max_speed=0.05)
        self.assertEqual(kmz.legend_labels(kmz.speed_splits(0.05))[-2:], ["0.01 - 0.01", "0.00 - 0.00"])

    def test_angle_stays_below_360(self):
        """On the central meridian the convergence is 0: a direction a hair below 360 is written as 0.0000."""
        path = os.path.join(self.tmp.name, "a.kmz")
        kmz.write_kmz(path, [500000.0, 500000.0], [4800000.0, 4800100.0], 100.0, [1.0, 1.0],
                      [359.99996, 359.9999], 12, False, "mps")
        self.assertEqual([a["angle"] for a in kmz.read_kmz(path)["arrows"]], [0.0, 359.9999])
        with zipfile.ZipFile(path) as z:
            self.assertNotIn(b"360.0000", z.read("doc.kml"))


class OptionTests(GisCase):
    def test_clip_and_resolution_on_every_format(self):
        """--clip 10 takes one column off each side in x; --resolution 10 lays 10 x 10 cells over what is left:
        the speed 6 (1 + 0.004 x) is linear, so the bilinear value at each cell centre is the closed form."""
        rc, out, err = self.query("--formats", "asc", "tif", "shp", "--clip", "10", "--resolution", "10")
        self.assertEqual(rc, 0, err)
        xs = -45.0 + 10.0 * np.arange(10)
        expect = np.repeat((6.0 * (1.0 + 0.004 * xs))[:, None], 10, axis=1)
        head, asc, ax, ay = grids.read_grid(self.path("w_vel.asc"))
        self.assertEqual((head["ncols"], head["nrows"], head["cellsize"]), (10, 10, 10.0))
        np.testing.assert_allclose(head["xllcorner"], self.origin[0] - 50.0, rtol=0, atol=1e-6)
        np.testing.assert_allclose(head["yllcorner"], self.origin[1] - 50.0, rtol=0, atol=1e-6)
        np.testing.assert_allclose(asc, expect, rtol=1e-8)
        tif = geotiff.read_geotiff(self.path("w_vel.tif"))
        np.testing.assert_allclose(tif["field"], expect, rtol=1e-13)
        np.testing.assert_allclose(tif["x"], self.origin[0] + xs, rtol=0, atol=1e-6)
        shp = shapefile.read_points(self.path("w.shp"))                          # the vectors on the grids' cells
        self.assertEqual(len(shp["records"]), 100)
        np.testing.assert_allclose(shp["points"][:10, 0], self.origin[0] + xs, rtol=0, atol=1e-6)
        self.assertIn("clipped by 1 and 0 cells of 25 m on each side (10 percent); 10 x 10 cells of 10 m (bilinear "
                      "from the columns)\n", out)

    def test_vector_resolution_is_for_the_vectors(self):
        rc, out, err = self.query("--formats", "asc", "shp", "kmz", "--vector-resolution", "50")
        self.assertEqual(rc, 0, err)
        head, _, _, _ = grids.read_grid(self.path("w_vel.asc"))
        self.assertEqual((head["ncols"], head["nrows"], head["cellsize"]), (NX, NY, DX))
        shp = shapefile.read_points(self.path("w.shp"))
        np.testing.assert_allclose(shp["points"][:, 0] - self.origin[0], np.tile([-50.0, 0.0, 50.0], 2), atol=1e-6)
        np.testing.assert_allclose(shp["points"][:, 1] - self.origin[1], np.repeat([-25.0, 25.0], 3), atol=1e-6)
        self.assertEqual([r["speed"] for r in shp["records"]], [4.8, 6.0, 7.2] * 2)        # 6 (1 + 0.004 x)
        arrows = kmz.read_kmz(self.path("w.kmz"))["arrows"]
        self.assertEqual(len(arrows), 6)
        lon, lat = zip(*arrows[5]["coordinates"])                                # 7.2 m/s: the top class, 25 m half
        _, cn, _, _ = geo.latlon_to_utm(lat, lon, ZONE, False)
        self.assertAlmostEqual(cn[0] - cn[1], 50.0, delta=4e-3)
        self.assertIn("vectors: 3 x 2 cells of 50 m", out)

    def test_options_refused_before_anything_is_written(self):
        npz = os.path.join(self.tmp.name, "fields.npz")
        for more, message in ((["--formats", "asc", "asc"], "--formats: asc asc; one or more of"),
                              (["--clip", "50"], "--clip: 50; percent of the extent"),
                              (["--clip", "-1"], "--clip: -1;"),
                              (["--clip", "40"], "--clip: 40 percent leaves"),
                              (["--resolution", "0"], "--resolution: 0; a cell size in m, above 0"),
                              (["--resolution", "60"], "--resolution: 60 m gives 2 x 1 cells"),
                              (["--vector-resolution", "50"], "--vector-resolution: only used with --formats shp"),
                              (["--formats", "shp", "--vector-resolution", "-2"], "--vector-resolution: -2;"),
                              (["--formats", "shp", "--vector-resolution", "60"], "--vector-resolution: 60 m gives"),
                              (["--kmz-max-speed", "5"], "--kmz-max-speed: only used with --formats kmz"),
                              (["--formats", "kmz", "--kmz-max-speed", "0"], "--kmz-max-speed: 0; the top"),
                              (["--formats", "kmz", "--kmz-max-speed", "0.04"], "--kmz-max-speed: 0.04; the top"),
                              (["--formats", "kmz", "--kmz-max-speed", "nan"], "--kmz-max-speed: nan;"),
                              (["--formats", "shp", "--resolution", "10", "--vector-resolution", "50"],
                               "--resolution: not used with --vector-resolution and no asc, tif or json"),
                              (["--formats", "kmz", "--prj", __file__], "--prj: not used by --formats kmz"),
                              (["--formats", "asc", "tif", "shp", "kmz", "--speed", "0.005"],
                               "--formats kmz: the largest speed of the field is 0.00625 m/s"),
                              (["--formats", "tif", "--resolution", "0.001"],
                               "--resolution: 0.001 m gives 150000 x 100000 cells; at most 100000000 in all"),
                              (["--formats", "shp", "--vector-resolution", "0.1"],
                               "--vector-resolution: 0.1 m gives 1500 x 1000 cells; at most 500000 in all"),
                              (["--formats", "tif", "--atm", "--speed-units", "kph"],
                               "--atm: names the ESRI ASCII grids; add asc to --formats"),
                              (["--formats", "tif", "--cloud-cover", "10"],
                               "--cloud-cover: names the ESRI ASCII grids"),
                              (["--cloud-cover", "10", "--clip", "10"], "--cloud-cover: the cloud grid is on"),
                              (["--cloud-cover", "10", "--resolution", "50"], "--cloud-cover: the cloud grid is on")):
            rc, out, err = self.query("--out", npz, *more)
            self.assertEqual(rc, 2, more)
            self.assertIn(message, err, more)
            self.assertFalse(os.path.exists(self.out), more)
            self.assertFalse(os.path.exists(npz), more)
        for more, option in ((["--formats", "tif"], "--formats"), (["--resolution", "50"], "--resolution"),
                             (["--vector-resolution", "50"], "--vector-resolution"), (["--clip", "10"], "--clip"),
                             (["--kmz-max-speed", "5"], "--kmz-max-speed")):
            rc, _, err = ens.quiet_main(["query", self.case, "--direction", "0", "--speed", "6", "--height", "10"]
                                        + more)
            self.assertEqual(rc, 2, more)
            self.assertIn("%s: only used with --grids" % option, err)
        with self.assertRaises(SystemExit):                                      # argparse: not one of the formats
            self.query("--formats", "geojson")

    def test_atm_with_clip_and_more_formats(self):
        """The .atm names the .asc grids whatever else is written; a clip changes the grids, not the file."""
        rc, _, err = self.query("--formats", "asc", "tif", "--atm", "--speed-units", "kph", "--clip", "25")
        self.assertEqual(rc, 0, err)
        with open(self.path("w.atm")) as fh:
            self.assertEqual(fh.read(), "WINDS\nMETRIC\n01 01 1200 w_vel.asc w_ang.asc\n")
        head, _, _, _ = grids.read_grid(self.path("w_vel.asc"))
        self.assertEqual((head["ncols"], head["nrows"]), (2, 2))

    def test_python_interface_checks_the_same(self):
        lib = Library(self.case)
        w = lib.wind(0.0, 6.0, 10.0)
        fields = dict(speed=np.hypot(w["u"], w["v"]), u=w["u"], v=w["v"])
        for more, message in ((dict(formats=("png",)), "--formats: 'png'"), (dict(formats=()), "--formats: none"),
                              (dict(clip=60.0), "--clip: 60"), (dict(kmz_max_speed=3.0), "--kmz-max-speed: only"),
                              (dict(resolution=-1.0), "--resolution: -1")):
            with self.assertRaisesRegex(LibraryError, message):
                grids.export_grids(lib, self.out, "w", fields, ("speed", "u", "v"), **more)
            self.assertFalse(os.path.exists(self.out))
        files, _, note = grids.export_grids(lib, self.out, "w", fields, ("speed", "u", "v"), formats=("shp",))
        self.assertEqual([os.path.basename(f) for f in files], ["w.shp", "w.shx", "w.dbf", "w.prj"])
        self.assertEqual(note, "")
        files, _, note = grids.export_grids(lib, self.out, "v", fields, ("speed", "u", "v"), formats=("shp",),
                                            resolution=50.0)                    # with no grids: the vectors' own
        self.assertEqual(len(shapefile.read_points(self.path("v.shp"))["records"]), 6)
        self.assertEqual(note, "vectors: 3 x 2 cells of 50 m (bilinear from the columns)")
        with self.assertRaisesRegex(LibraryError, "--formats shp: the library's columns; --vector-resolution: 6 x 4 "
                                                  "cells; at most 20 in all"):
            grids.output_cells(ens.X, ens.Y, option="--formats shp: the library's columns; --vector-resolution",
                               most=20)


class ThirdPartyTests(GisCase):
    """The same files read by rasterio (GDAL), pyshp and pyproj; skipped where they are not installed."""

    def test_rasterio_reads_the_geotiff(self):
        try:
            import rasterio
        except ImportError:
            self.skipTest("rasterio is not installed")
        rc, _, err = self.query("--formats", "asc", "tif", "--speed-units", "mph", direction="90", speed="10")
        self.assertEqual(rc, 0, err)
        with rasterio.open(self.path("w_vel.tif")) as d, rasterio.open(self.path("w_vel.asc")) as asc:
            self.assertEqual((d.width, d.height, d.count, d.dtypes[0], d.nodata), (NX, NY, 1, "float64", -9999.0))
            self.assertEqual(d.crs.to_epsg(), 32612)
            self.assertEqual(d.descriptions, ("Wind Speed",))
            self.assertEqual(d.tags(1).get("UNITS"), "mph")
            self.assertEqual(d.tags().get("AREA_OR_POINT"), "Area")
            np.testing.assert_allclose(tuple(d.transform)[:6], (DX, 0.0, self.origin[0] - 75.0, 0.0, -DX,
                                                               self.origin[1] + 50.0), rtol=0, atol=1e-6)
            np.testing.assert_allclose(tuple(d.transform)[:6], tuple(asc.transform)[:6], rtol=0, atol=1e-5)
            np.testing.assert_allclose(d.read(1)[::-1].T, 10.0 * self.f90 * MPH, rtol=1e-14)
            np.testing.assert_allclose(d.read(1), asc.read(1), rtol=1e-6)
        with rasterio.open(self.path("w_ang.tif")) as d:
            expect = np.full((NX, NY), 90.0)
            expect[ens.REVERSED] = 270.0
            np.testing.assert_array_equal(d.read(1)[::-1].T, expect)
        own = os.path.join(self.tmp.name, "own.prj")
        with open(own, "w") as fh:
            fh.write(grids.Georeference((0.0, 0.0), 13, False).prj())
        rc, _, err = self.query("--formats", "tif", "--prj", own, "--prefix", "p")
        self.assertEqual(rc, 0, err)
        with rasterio.open(self.path("p_vel.tif")) as d:                         # the projection from the sidecar
            self.assertEqual(d.crs.to_epsg(), 32613)

    def test_pyshp_reads_the_shapefile(self):
        try:
            import shapefile as pyshp
        except ImportError:
            self.skipTest("pyshp is not installed")
        rc, _, err = self.query("--formats", "shp", direction="90", speed="10")
        self.assertEqual(rc, 0, err)
        with pyshp.Reader(self.path("w.shp")) as r:
            self.assertEqual((r.shapeTypeName, len(r)), ("POINT", NX * NY))
            self.assertEqual([tuple(f)[:4] for f in r.fields[1:]],
                             [("speed", "N", 16, 1), ("dir", "N", 8, 0), ("AM_dir", "N", 8, 0),
                              ("QGIS_dir", "N", 8, 0)])
            i = ens.REVERSED[1] * NX + ens.REVERSED[0]
            self.assertEqual(list(r.record(i)), [3.0, 270, 0, 90])
            self.assertEqual(list(r.record(0)), [float("%.1f" % (10.0 * self.f90[0, 0])), 90, 180, 270])
            np.testing.assert_allclose(r.shape(i).points[0], (self.origin[0] + ens.X[ens.REVERSED[0]],
                                                              self.origin[1] + ens.Y[ens.REVERSED[1]]), atol=1e-6)

    def test_pyproj_places_the_arrows(self):
        try:
            import pyproj
        except ImportError:
            self.skipTest("pyproj is not installed")
        rc, _, err = self.query("--formats", "kmz")
        self.assertEqual(rc, 0, err)
        to_utm = pyproj.Transformer.from_crs(4326, 32612, always_xy=True)
        arrows = kmz.read_kmz(self.path("w.kmz"))["arrows"]
        a = arrows[NX * NY - 1]                                                  # 7.5 m/s: the top class
        east, north = to_utm.transform(*zip(*a["coordinates"]))
        np.testing.assert_allclose(east[:2], self.origin[0] + ens.X[-1], rtol=0, atol=2e-3)
        np.testing.assert_allclose(north[:2], self.origin[1] + ens.Y[-1] + np.array([12.5, -12.5]), rtol=0, atol=2e-3)
        factors = pyproj.Proj(32612).get_factors(*pyproj.Transformer.from_crs(32612, 4326, always_xy=True).transform(
            self.origin[0] + ens.X[-1], self.origin[1] + ens.Y[-1]))
        self.assertAlmostEqual(a["angle"], factors.meridian_convergence % 360.0, places=3)


if __name__ == "__main__":
    unittest.main()
