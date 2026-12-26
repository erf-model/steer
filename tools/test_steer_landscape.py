"""Tests of the landscape file (tools/steer_case/lcp.py and landscape.py; CTest steer_landscape_selftest).

The heights pinned here are worked by hand from WindNinja's table (src/ninja/ninja.cpp, commit 3b87bdbc) and from the
fuel bed depths of Anderson (1982) and of Scott and Burgan (2005). The reader is compared with GDAL's LCP driver when
rasterio is installed. Every landscape is made in the test.

    cd tools && python3 -m unittest -v test_steer_landscape
"""
import os
import struct
import unittest

import numpy as np

from steer_case import landscape, lcp, roughness, terrain
from steer_case.errors import CaseError
from steer_case.terrain import Frame
from test_steer_case import CaseDir, base_case, changed, write_tiff

try:
    import rasterio
except ImportError:
    rasterio = None

FOOT = 0.3048


def write_lcp(path, bands, x_west=-3000.0, y_north=3000.0, cell=250.0, crown=True, ground=False, units=(0, 0, 2, 0, 1, 3, 3, 3, 0, 0),
              grid_unit=0, edges=None):
    """An .lcp file. bands: [elevation, slope, aspect, fuel, cover, height, base, density, ...], rows from the north."""
    data = np.stack([np.asarray(b) for b in bands], axis=-1).astype("<i2")
    ny, nx, count = data.shape
    assert count == 5 + 3 * crown + 2 * ground
    header = bytearray(lcp.HEADER)
    struct.pack_into("<3i", header, 0, 21 if crown else 20, 21 if ground else 20, 40)
    struct.pack_into("<2i", header, 4164, nx, ny)
    struct.pack_into("<4d", header, 4172, *(edges or (x_west + nx * cell, x_west, y_north, y_north - ny * cell)))
    struct.pack_into("<i", header, 4204, grid_unit)
    struct.pack_into("<2d", header, 4208, cell, cell)
    struct.pack_into("<10h", header, 4224, *units)
    with open(path, "wb") as out:
        out.write(bytes(header) + data.tobytes())


def uniform_bands(n=24, elevation=100, fuel=102, cover=0, height=0):
    """Eight bands with one value each (height in m x 10)."""
    return [np.full((n, n), v) for v in (elevation, 0, 0, fuel, cover, height, 0, 0)]


def points(path, columns):
    """A point file as {(x, y): the values}."""
    data = np.loadtxt(path)
    assert data.shape[1] == 2 + columns
    return {(row[0], row[1]): tuple(row[2:]) for row in data}


class ReaderTests(CaseDir):
    def lcp(self, *args, **options):
        path = os.path.join(self.dir, "land.lcp")
        write_lcp(path, *args, **options)
        return path

    def refusal(self, path, elevation_only=False):
        with self.assertRaises(CaseError) as caught:
            lcp.read(path, "surface.landscape.file", elevation_only)
        self.assertIn("surface.landscape.file = ", str(caught.exception))
        return str(caught.exception)

    def test_every_cell_is_where_it_belongs(self):
        """Three columns and two rows, all values different: the first row of the file is the northern one."""
        bands = [np.array([[1, 2, 3], [4, 5, 6]]) + 10 * b for b in range(8)]
        land = lcp.read(self.lcp(bands, x_west=500.0, y_north=900.0, cell=30.0), "k")
        np.testing.assert_allclose(land.x, [515.0, 545.0, 575.0])
        np.testing.assert_allclose(land.y, [855.0, 885.0])
        np.testing.assert_allclose(land.values("elevation"), [[4, 5, 6], [1, 2, 3]])
        np.testing.assert_allclose(land.values("fuel"), [[34, 35, 36], [31, 32, 33]])
        np.testing.assert_allclose(land.values("cover"), [[0.44, 0.45, 0.46], [0.41, 0.42, 0.43]])
        np.testing.assert_allclose(land.values("height"), [[5.4, 5.5, 5.6], [5.1, 5.2, 5.3]])

    def test_ground_fuels_change_the_stride(self):
        bands = [np.array([[1, 2], [3, 4]]) + 10 * b for b in range(10)]
        land = lcp.read(self.lcp(bands, ground=True), "k")
        np.testing.assert_allclose(land.values("fuel"), [[33, 34], [31, 32]])
        land = lcp.read(self.lcp(bands[:7], crown=False, ground=True), "k")
        np.testing.assert_allclose(land.values("fuel"), [[33, 34], [31, 32]])
        self.assertNotIn("height", land.bands)

    def test_units(self):
        """100 in the file as a height is 100 m, 100 ft, 10 m or 10 ft; an elevation is in metres or feet."""
        for code, metres in ((1, 100.0), (2, 30.48), (3, 10.0), (4, 3.048)):
            path = self.lcp(uniform_bands(height=100), units=(0, 0, 2, 0, 1, code, 3, 3, 0, 0))
            np.testing.assert_allclose(lcp.read(path, "k").values("height"), metres)
        for code, metres in ((0, 100.0), (1, 30.48)):
            path = self.lcp(uniform_bands(), units=(code, 0, 2, 0, 1, 3, 3, 3, 0, 0))
            np.testing.assert_allclose(lcp.read(path, "k").values("elevation"), metres)
            np.testing.assert_allclose(lcp.read(path, "k", elevation_only=True).values("elevation"), metres)
        for code, first in ((0, 5.0), (1, 5.0 * FOOT), (2, 5000.0)):
            path = self.lcp(uniform_bands(4), x_west=0.0, y_north=40.0, cell=10.0, grid_unit=code)
            self.assertAlmostEqual(lcp.read(path, "k").x[0], first)
            self.assertAlmostEqual(lcp.read(path, "k").y[0], first)

    def test_no_data(self):
        bands = uniform_bands(2)
        for band, value in ((0, -9999), (3, -32768), (4, 32767), (5, -32768)):
            bands[band][0, 1] = value
        land = lcp.read(self.lcp(bands), "k")
        for values in (land.values("elevation"), land.values("fuel"), land.values("cover"), land.values("height")):
            np.testing.assert_array_equal(np.isnan(values), [[False, False], [False, True]])

    def test_refusals(self):
        self.assertIn("no such file", self.refusal(os.path.join(self.dir, "none.lcp")))
        path = os.path.join(self.dir, "short.lcp")
        with open(path, "wb") as out:
            out.write(b"x" * 100)
        self.assertIn("100 bytes, shorter than the header", self.refusal(path))
        with open(path, "wb") as out:
            out.write(b"x" * 8000)
        self.assertIn("not a landscape file", self.refusal(path))
        path = self.lcp(uniform_bands())
        with open(path, "ab") as out:
            out.write(b"\0\0")
        self.assertIn("not what its header says (24 x 24 cells, 8 bands)", self.refusal(path))
        nan = float("nan")
        for edges in ((3001.0 + 250.0, -3000.0, 3000.0, -3000.0), (3000.0, -3000.0, 3000.0, -2700.0), (nan,) * 4,
                      (3000.0, -3000.0, nan, -3000.0)):
            self.assertIn("do not fit", self.refusal(self.lcp(uniform_bands(), edges=edges)))
        for at, value, words in ((0, 2, "the elevation has the unit code 2"), (3, 2, "need a conversion file"),
                                 (4, 2, "the canopy cover has the unit code 2"), (5, 0, "the canopy height has the unit code 0")):
            units = [0, 0, 2, 0, 1, 3, 3, 3, 0, 0]
            units[at] = value
            self.assertIn(words, self.refusal(self.lcp(uniform_bands(), units=units)))
        self.assertIn("the grid has the unit code 7", self.refusal(self.lcp(uniform_bands(), grid_unit=7)))
        classes = (0, 0, 2, 0, 0, 3, 3, 3, 0, 0)
        self.assertIn("is in classes", self.refusal(self.lcp(uniform_bands(cover=3), units=classes)))
        self.assertEqual(lcp.read(self.lcp(uniform_bands(), units=classes), "k").values("cover").max(), 0.0)

    def test_the_elevation_needs_no_vegetation_units(self):
        path = self.lcp(uniform_bands(), units=(0, 0, 2, 4, 9, 9, 3, 3, 0, 0))
        self.assertEqual(lcp.read(path, "k", elevation_only=True).values("elevation").max(), 100.0)

    @unittest.skipIf(rasterio is None, "rasterio is not installed")
    def test_against_gdal(self):
        """A file GDAL writes read here, and a file of write_lcp read by GDAL."""
        rng = np.random.default_rng(3)
        bands = [rng.integers(lo, hi, (5, 4)).astype("int16") for lo, hi in
                 ((900, 1800), (0, 40), (0, 359), (101, 109), (0, 100), (0, 400), (0, 100), (0, 40))]
        tif, path = os.path.join(self.dir, "a.tif"), os.path.join(self.dir, "a.lcp")
        with rasterio.open(tif, "w", driver="GTiff", width=4, height=5, count=8, dtype="int16", crs="EPSG:32611",
                           transform=rasterio.transform.from_origin(400000.0, 3800000.0, 30.0, 30.0)) as out:
            for n, band in enumerate(bands):
                out.write(band, n + 1)
        from rasterio.shutil import copy
        try:
            copy(tif, path, driver="LCP", LINEAR_UNIT="METER", LATITUDE="34")
        except Exception as err:          # a GDAL built without the driver
            self.skipTest("GDAL does not write LCP: %s" % err)
        land = lcp.read(path, "k")
        np.testing.assert_allclose(land.x, 400015.0 + 30.0 * np.arange(4))
        np.testing.assert_allclose(land.y, 3799865.0 + 30.0 * np.arange(5))
        for values, n, scale in ((land.values("elevation"), 0, 1.0), (land.values("fuel"), 3, 1.0), (land.values("cover"), 4, 0.01), (land.values("height"), 5, 0.1)):
            np.testing.assert_allclose(values, scale * bands[n][::-1])
        write_lcp(path, bands, x_west=400000.0, y_north=3800000.0, cell=30.0)
        with rasterio.open(path) as data:
            self.assertEqual(data.bounds, (400000.0, 3799850.0, 400120.0, 3800000.0))
            for n, band in enumerate(bands):
                np.testing.assert_array_equal(data.read(n + 1), band)
            self.assertEqual(data.tags(6)["CANOPY_HT_UNIT_NAME"], "Meters x 10")


class MappingTests(unittest.TestCase):
    def test_heights_by_hand(self):
        table = landscape.height_table()
        for code, feet in ((1, 1.0), (3, 2.5), (4, 6.0), (8, 0.2), (12, 2.3), (101, 0.4), (104, 2.0), (109, 5.0), (121, 0.9),
                           (124, 2.1), (145, 6.0), (149, 4.4), (161, 0.6), (163, 1.3), (165, 1.0), (181, 0.2), (188, 0.3),
                           (189, 0.6), (201, 1.0), (204, 2.7)):
            self.assertAlmostEqual(table[code], feet * FOOT, places=12)
        for code, h in ((90, 0.00230769), (91, 5.0), (92, 0.00076923), (93, 1.0), (98, 0.00153846), (99, 0.00230769)):
            self.assertEqual(table[code], h)
        # 13 of Anderson, 40 of Scott and Burgan, 6 unburnable
        self.assertEqual(len(table), 59)

    def test_order_of_the_rules_on_the_ground(self):
        fuel = np.array([102.0, 98.0, np.nan, 300.0, np.nan, 102.0])
        canopy = np.array([7.0, 7.0, 7.0, 7.0, 0.0, np.nan])
        h, unknown = landscape.ground_heights(fuel, canopy, landscape.height_table(), 0.384615)
        np.testing.assert_allclose(h, [FOOT, 0.00153846, 7.0, 7.0, 0.384615, FOOT])
        np.testing.assert_array_equal(unknown, [False, False, False, False, True, False])

    def test_changes(self):
        table = landscape.height_table({102: 0.5, 300: 2})
        self.assertEqual((table[102], table[300], table[91]), (0.5, 2.0, 5.0))
        for bad in ({}, [1], {"GR2": 1.0}, {True: 1.0}, {102: 0.0}, {102: -1.0}, {102: True}, {102: "tall"},
                    {102: float("nan")}, {102: 121.0}, {0: 1.0}, {-5: 1.0}):
            with self.assertRaises(CaseError) as caught:
                landscape.height_table(bad)
            self.assertIn("surface.landscape.fuel_heights", str(caught.exception))


class CaseTests(CaseDir):
    """Cases on a landscape whose cells are the case's: 250 m, 24 x 24 around a 4 km domain."""

    def setUp(self):
        super().setUp()
        self.bands = uniform_bands()

    def case(self, **changes):
        write_lcp(os.path.join(self.dir, "land.lcp"), self.bands)
        return changed(base_case(), surface__roughness=None, surface__landscape__file="land.lcp",
                       wind__upstream_roughness=0.03, **changes)

    def forest(self, **changes):
        """Conifer litter (188) under trees of 20 m and 60 % cover east of x = 0, grass (104) west of it."""
        self.bands[3][:] = 104
        for band, value in ((3, 188), (4, 60), (5, 200)):
            self.bands[band][:, 12:] = value
        return self.case(**changes)

    def test_trees_as_roughness(self):
        deck, result = self.deck(self.forest())
        self.assertEqual(deck["bc.surface_z0_file"], ["roughness.xyz"])
        self.assertNotIn("bc.surface_z0", deck)
        self.assertNotIn("canopy.type", deck)
        z0 = points(os.path.join(result.case_dir, "roughness.xyz"), 1)
        veg = points(os.path.join(result.case_dir, "vegetation.xyz"), 2)
        self.assertEqual(set(z0), set(veg))
        self.assertGreater(len(z0), 16 * 16)
        for (x, y), (value,) in z0.items():
            h = 20.0 if x > 0.0 else 0.6096
            self.assertAlmostEqual(value, 0.1 * h, places=9)
            self.assertAlmostEqual(veg[x, y][0], h, places=9)
            self.assertAlmostEqual(veg[x, y][1], 0.75 * h, places=9)
        for name in ("roughness.xyz", "vegetation.xyz"):
            self.assertIn(name, result.files)
        self.assertNotIn("canopy_height.xyz", result.files)
        self.assertIn("trees on", " ".join(result.notes))

    def test_trees_as_canopy(self):
        deck, result = self.deck(self.forest(surface__landscape__trees="canopy", surface__landscape__canopy_lai=4.0,
                                             surface__canopy__cd=0.2))
        self.assertEqual(deck["canopy.type"], ["map"])
        self.assertEqual(deck["canopy.height_file"], ["canopy_height.xyz"])
        self.assertEqual(deck["canopy.lai_file"], ["canopy_lai.xyz"])
        self.assertEqual(float(deck["canopy.cd"][0]), 0.2)
        maps = [points(os.path.join(result.case_dir, name), 1) for name in
                ("roughness.xyz", "canopy_height.xyz", "canopy_lai.xyz")]
        for at, (z0,) in maps[0].items():
            want = (0.1 * 0.3 * FOOT, 20.0, 2.4) if at[0] > 0.0 else (0.1 * 2.0 * FOOT, 0.0, 0.0)
            if -750.0 < at[0] < 0.0:          # the trees' height goes on for three points, for the interpolation
                want = (want[0], 20.0, 0.0)
            for got, value in zip((z0, maps[1][at][0], maps[2][at][0]), want):
                self.assertAlmostEqual(got, value, places=8)
        for name in ("canopy_height.xyz", "canopy_lai.xyz"):
            self.assertIn(name, result.files)
        with open(os.path.join(self.dir, "cd.xyz"), "w", encoding="utf-8") as out:
            out.write("".join("%d %d 0.3\n" % (x, y) for x in (-2000, 0, 2000) for y in (-2000, 0, 2000)))
        raw = changed(self.forest(surface__landscape__trees="canopy", surface__landscape__canopy_lai=4.0,
                                  surface__canopy__cd_file="cd.xyz", surface__canopy__profile="lalic_mihailovic"), case__name="t2")
        deck, result = self.deck(raw)
        self.assertEqual(deck["canopy.cd_file"], ["canopy_cd.xyz"])
        self.assertEqual(deck["canopy.profile"], ["lalic_mihailovic"])

    def heights(self, raw):
        """{x of the column's centre: h} along the row y = 125 m."""
        result = self.build(raw)
        return {x: h for (x, y), (h, _) in points(os.path.join(result.case_dir, "vegetation.xyz"), 2).items() if y == 125.0}

    def test_the_cover_limit(self):
        """5 % counts as trees and 4 % does not; a canopy without height does not either. Column 12 is at x = 125 m."""
        for column, cover, height in ((12, 5, 100), (13, 4, 100), (14, 80, 0), (15, -9999, 100), (16, 80, -9999)):
            self.bands[4][:, column], self.bands[5][:, column] = cover, height
        h = self.heights(self.case())
        for x, want in ((125.0, 10.0), (375.0, FOOT), (625.0, FOOT), (875.0, FOOT), (1125.0, FOOT)):
            self.assertAlmostEqual(h[x], want, places=5)
        notes = " ".join(self.build(self.case(), overwrite=True).notes)
        self.assertRegex(notes, r"\d+ points have no canopy cover or no canopy height")

    def test_trees_win_over_the_fuel(self):
        """A tree over an urban or water cell is a tree, as in WindNinja."""
        self.bands[3][:, 12], self.bands[4][:, 12], self.bands[5][:, 12] = 98, 50, 150
        self.assertAlmostEqual(self.heights(self.case())[125.0], 15.0)

    def test_unknown_fuel(self):
        self.bands[3][:, 12], self.bands[3][:, 13] = 250, -9999
        problem = " ".join(self.refused(self.case()))
        self.assertIn("in no table (250)", problem)
        self.assertRegex(problem, r"\d+ points without data")
        h = self.heights(self.case(surface__landscape__default_height=0.384615, surface__landscape__fuel_heights={250: 3.0}))
        self.assertAlmostEqual(h[125.0], 3.0)
        self.assertAlmostEqual(h[375.0], 0.384615)
        # outside the domain and its margin nothing is asked of the data
        self.bands[3][:] = 102
        self.bands[3][:, 0] = 250
        self.build(changed(self.case(), domain__half_width=[1500.0], case__name="edge"), dry_run=True)

    def test_thin_trees_under_canopy_mode_do_not_act_twice(self):
        """Without a fuel model the ground under a canopy takes the default, never the trees' height."""
        self.bands[3][:, 12:], self.bands[4][:, 12:], self.bands[5][:, 12:] = -9999, 60, 200
        raw = self.case(surface__landscape__trees="canopy", surface__landscape__canopy_lai=4.0, surface__canopy__cd=0.2,
                        surface__landscape__default_height=0.1)
        h = self.heights(raw)
        self.assertAlmostEqual(h[125.0], 0.1)
        self.assertAlmostEqual(h[-125.0], FOOT)

    def mosaic(self, **changes):
        """62.5 m points, 2 x 2 to a block of 125 m: per block one point of 20 m trees with 60 % cover over litter
        (188), one of water (98) and two of grass (104)."""
        n = 96
        bands = uniform_bands(n, fuel=104)
        bands[3][::2, ::2], bands[4][::2, ::2], bands[5][::2, ::2] = 188, 60, 200
        bands[3][1::2, 1::2] = 98
        write_lcp(os.path.join(self.dir, "land.lcp"), bands, cell=62.5)
        return changed(base_case(), surface__roughness=None, surface__landscape__file="land.lcp",
                       wind__upstream_roughness=0.03, **changes)

    def test_a_thinned_file_is_averaged(self):
        """The mean of ln z0 over each block's four points, and the forest's drag at the trees' height."""
        _, result = self.deck(self.mosaic())
        veg = points(os.path.join(result.case_dir, "vegetation.xyz"), 2)
        want = (20.0 * 0.00153846 * 0.6096 ** 2) ** 0.25
        for h, d in veg.values():
            self.assertAlmostEqual(h, want, places=6)
            self.assertAlmostEqual(d, 0.75 * want, places=6)
        x = sorted({x for x, _ in veg})
        np.testing.assert_allclose(np.diff(x), 125.0)
        self.assertAlmostEqual((x[0] / 125.0) % 1.0, 0.5)              # the middle of the block's points
        self.assertIn("averaged to %d at about 125 m, trees on 25 %%" % len(veg), " ".join(result.notes))
        _, result = self.deck(self.mosaic(surface__landscape__trees="canopy", surface__landscape__canopy_lai=4.0,
                                          surface__canopy__cd=0.2, case__name="t2"))
        z0, height, lai = (points(os.path.join(result.case_dir, name), 1) for name in
                           ("roughness.xyz", "canopy_height.xyz", "canopy_lai.xyz"))
        ground = 0.1 * (0.09144 * 0.00153846 * 0.6096 ** 2) ** 0.25
        for at in z0:
            self.assertAlmostEqual(height[at][0], 20.0)
            self.assertAlmostEqual(lai[at][0], 0.6)
            self.assertAlmostEqual(z0[at][0], ground, places=7)

    def test_the_trees_height_beside_the_forest(self):
        """Mean of the treed neighbours, three points out; further away there is no canopy."""
        height = np.zeros((1, 7))
        height[0, 0] = 12.0
        np.testing.assert_allclose(landscape._spread(height, height > 0), [[12, 12, 12, 12, 0, 0, 0]])
        height[0, 2] = 18.0
        np.testing.assert_allclose(landscape._spread(height, height > 0), [[12, 15, 18, 18, 18, 18, 0]])
        height = np.zeros((3, 3))
        height[0, 0], height[2, 2] = 10.0, 30.0
        self.assertAlmostEqual(landscape._spread(height, height > 0)[1, 1], 20.0)

    def test_rules_between_keys(self):
        good = self.forest()
        for changes, words in (
                ({"surface__roughness": 0.1}, "surface.roughness and surface.landscape.file are both given"),
                ({"surface__roughness_map__file": "land.lcp"}, "surface.roughness_map.file and surface.landscape.file"),
                ({"wind__upstream_roughness": None}, "wind.upstream_roughness: required with surface.landscape"),
                ({"surface__landscape__trees": "canopy", "surface__canopy__cd": 0.2}, "surface.landscape.canopy_lai: required"),
                ({"surface__landscape__trees": "canopy", "surface__landscape__canopy_lai": 4.0}, "give surface.canopy.cd or"),
                ({"surface__landscape__canopy_lai": 4.0}, "canopy_lai has no effect without"),
                ({"surface__canopy__cd": 0.2}, "surface.canopy.cd has no effect without"),
                ({"surface__canopy__profile": "uniform"}, "surface.canopy.profile has no effect without"),
                ({"surface__canopy__patches_file": "p.txt"}, "not with surface.landscape.file"),
                ({"surface__canopy__height_file": "h.xyz"}, "not with surface.landscape.file"),
                ({"surface__canopy__lai_file": "h.xyz"}, "not with surface.landscape.file"),
                ({"surface__landscape__fuel_heights": {"GR2": 1.0}}, "surface.landscape.fuel_heights"),
                ({"surface__landscape__default_height": 0.0}, "surface.landscape.default_height"),
                ({"surface__landscape__default_height": 121.0}, "surface.landscape.default_height"),
                ({"wind__drive": "couette"}, "couette needs a uniform surface.roughness, not surface.landscape")):
            problems = " | ".join(self.refused(changed(good, **changes)))
            self.assertIn(words, problems)
        for name, value in (("trees", "roughness"), ("canopy_lai", 4.0), ("fuel_heights", {102: 1.0}), ("default_height", 1.0)):
            raw = changed(base_case(), **{"surface__landscape__" + name: value})
            self.assertIn("surface.landscape.%s has no effect without surface.landscape.file" % name, " ".join(self.refused(raw)))
        self.assertIn("or surface.landscape.file", " ".join(self.refused(changed(base_case(), surface__roughness=None))))
        # both maps' interpolation keys act on this one too
        deck, _ = self.deck(changed(good, terrain__idw_neighbors=1, case__name="idw"))
        self.assertEqual(deck["terrain.idw_neighbors"], ["1"])

    def test_data_refusals(self):
        self.bands[4][5, 5] = 130
        self.assertIn("canopy cover (%)", " ".join(self.refused(self.case())))
        self.bands = uniform_bands(cover=50, height=1300)
        self.assertIn("canopy height (m) from 130 to 130", " ".join(self.refused(self.case())))
        self.bands = uniform_bands()
        self.assertIn("no point of the domain has trees", " ".join(self.refused(self.case(
            surface__landscape__trees="canopy", surface__landscape__canopy_lai=4.0, surface__canopy__cd=0.2))))
        self.assertIn("does not cover the domain", " ".join(self.refused(changed(self.case(), domain__half_width=[4000.0]))))
        raw = self.case()
        write_lcp(os.path.join(self.dir, "land.lcp"), self.bands[:5], crown=False)
        self.assertIn("has no canopy height", " ".join(self.refused(raw)))
        for name in ("land.asc", "land.img", "land"):
            self.assertIn("must be a landscape file", " ".join(self.refused(changed(raw, surface__landscape__file=name))))
        write_lcp(os.path.join(self.dir, "land.lcp"), self.bands, x_west=-118.1, y_north=34.4, cell=0.001)
        self.assertIn("is in longitude and latitude", " ".join(self.refused(raw)))

    def test_other_keys_refuse_a_landscape_file(self):
        raw = changed(self.case(), surface__landscape=None, surface__roughness_map__file="land.lcp")
        self.assertIn("give it as surface.landscape.file", " ".join(self.refused(raw)))
        raw = changed(self.case(), wind__upstream_roughness="auto", surface__regional_roughness_map__file="land.lcp")
        self.assertIn("give x y z0 points or a land-cover raster", " ".join(self.refused(raw)))

    def test_rough_ground_note(self):
        """The first centre is at 4 m: 1.72 x 2 m = 3.44 m is below it, 1.72 x 2.4 m = 4.12 m above."""
        self.bands = uniform_bands(cover=50, height=200)
        self.assertNotIn("1.72 z0", " ".join(self.build(self.case(), dry_run=True).notes))
        self.bands = uniform_bands(cover=50, height=240)
        self.assertIn("1.72 z0", " ".join(self.build(self.case(), dry_run=True).notes))
        # no wall law acts in a run without a solve
        self.assertNotIn("1.72 z0", " ".join(self.build(self.case(solver__mode="mass_consistent"), dry_run=True).notes))
        # ground of 230 m under a top of 1000 m thins the first layer: its centre is at 3.08 m, below 3.44 m
        self.bands = uniform_bands(cover=50, height=200)
        self.bands[0] = np.tile(10 * np.arange(24), (24, 1))
        self.assertIn("1.72 z0 is above the first cell's centre (3.08 m", " ".join(self.build(self.case(
            terrain__file="land.lcp"), dry_run=True).notes))

    def test_unused_heights_are_noted(self):
        notes = " ".join(self.build(self.case(surface__landscape__fuel_heights={102: 0.4, 1020: 2.0}), dry_run=True).notes)
        self.assertIn("no point has the fuel model 1020", notes)

    def test_terrain_from_the_landscape(self):
        """The file is the terrain too: feet, a plane that rises 10 ft per cell to the east."""
        self.bands[0] = np.tile(1000 + 10 * np.arange(24), (24, 1))
        raw = self.case(terrain__file="land.lcp")
        write_lcp(os.path.join(self.dir, "land.lcp"), self.bands, units=(1, 0, 2, 0, 1, 3, 3, 3, 0, 0))
        result = self.build(raw)
        ground = {(x, y): z for (x, y), (z,) in points(os.path.join(result.case_dir, "terrain.xyz"), 1).items()}
        low = min(x for x, _ in ground)
        for (x, _), z in ground.items():
            self.assertAlmostEqual(z, 10.0 * FOOT * (x - low) / 250.0, delta=6.0e-4)

    def test_no_solve(self):
        """solver.mode = mass_consistent takes the roughness and refuses the canopy."""
        good = changed(self.forest(), solver__mode="mass_consistent")
        self.assertIn("surface.landscape.file", " ".join(self.build(good, dry_run=True).notes))
        raw = changed(good, surface__landscape__trees="canopy", surface__landscape__canopy_lai=4.0, surface__canopy__cd=0.2)
        self.assertIn("surface.landscape.trees = canopy", " ".join(self.refused(raw)))

    def test_upstream_roughness_of_each_direction(self):
        """wind.upstream_roughness = auto beside a landscape: the inflow is the regional map's 0.2 m."""
        with open(os.path.join(self.dir, "regional.xyz"), "w", encoding="utf-8") as out:
            out.write("".join("%d %d 0.2\n" % (x, y) for x in range(-8000, 8001, 200) for y in range(-8000, 8001, 200)))
        raw = changed(self.forest(), wind__upstream_roughness="auto", surface__regional_roughness_map__file="regional.xyz")
        deck, result = self.deck(raw)
        self.assertAlmostEqual(float(deck["bc.inflow_z0"][0]), 0.2)
        self.assertNotIn("surface.roughness_map", " ".join(result.notes))


@unittest.skipIf(rasterio is None, "rasterio is not installed")
class GeotiffTests(CaseDir):
    """LANDFIRE's product: the bands in LANDFIRE's units (canopy height in m x 10)."""

    def frame(self, zone=11, south=False):
        return Frame((400000.0, 3800000.0), 500.0, 500.0, 500.0, 500.0, lat_lon=(34.33, -118.09), zone=zone,
                     south_hemisphere=south)

    def tif(self, count=8, crs="EPSG:32611", origin=(399000.0, 3801000.0), size=100.0, nodata=-9999, transform=None, west_fuel=102):
        path = os.path.join(self.dir, "land.tif")
        bands = uniform_bands(20, cover=50, height=150)
        if west_fuel != 102:                                   # a treeless first column
            bands[3][:, 0], bands[4][:, 0], bands[5][:, 0] = west_fuel, 0, 0
        bands[3][:, 10] = 98                                   # x from 0 to 100 m
        bands[4][:, 10] = bands[5][:, 10] = 0
        with rasterio.open(path, "w", driver="GTiff", width=20, height=20, count=count, dtype="int16", crs=crs, nodata=nodata,
                           transform=transform or rasterio.transform.from_origin(origin[0], origin[1], size, size)) as out:
            for n in range(count):
                out.write(bands[n].astype("int16"), n + 1)
        return path

    def prepare(self, path, frame=None):
        options = {"trees": "roughness", "canopy_lai": None, "fuel_heights": None, "default_height": None}
        return landscape.prepare(path, options, frame or self.frame(), 0.0, None, 4.0)

    def refusal(self, *args):
        with self.assertRaises(CaseError) as caught:
            self.prepare(*args)
        return str(caught.exception)

    def test_bands_and_units(self):
        for crs in ("EPSG:32611", "EPSG:26911", "EPSG:6340", None):
            v = self.prepare(self.tif(crs=crs))
            np.testing.assert_allclose(v.h, np.where((v.x > 0.0) & (v.x < 100.0), 0.00153846, 15.0))
            self.assertEqual(v.x.size, 100)

    def test_longitude_and_latitude(self):
        """A geographic file is projected: the water column is one cell (0.001 degrees, about 92 m) wide.
        The unknown fuel in the first column, 640 m west of the centre, is outside the domain."""
        path = self.tif(crs="EPSG:4326", origin=(-118.0975, 34.3405), size=0.001, west_fuel=250)
        v = self.prepare(path, Frame((399738.0, 3799366.0), 500.0, 500.0, 500.0, 500.0, lat_lon=(34.33, -118.09), zone=11,
                                     south_hemisphere=False))
        water = v.x[v.h < 0.01]
        self.assertGreater(water.size, 5)
        self.assertLess(water.max() - water.min(), 30.0)

    def test_refusals(self):
        self.assertIn("5 bands", self.refusal(self.tif(count=5)))
        self.assertIn("1 band;", self.refusal(self.tif(count=1)))
        self.assertIn("UTM zone 11 (EPSG:32611)", self.refusal(self.tif(crs="EPSG:5070")))
        self.assertIn("(EPSG:32612)", self.refusal(self.tif(crs="EPSG:32611"), self.frame(zone=12)))
        self.assertIn("(EPSG:32711)", self.refusal(self.tif(crs="EPSG:32611"), self.frame(south=True)))
        self.assertIn("(EPSG:32711)", self.refusal(self.tif(crs="EPSG:26911"), self.frame(south=True)))
        no_centre = Frame((-118.09, 34.33), 500.0, 500.0, 500.0, 500.0)
        message = self.refusal(self.tif(crs="EPSG:4326", origin=(-118.0975, 34.3405), size=0.001), no_centre)
        self.assertIn("give domain.center_lat_lon, or reproject", message)
        self.assertNotIn("coordinates", message)
        turned = rasterio.Affine(100.0, 5.0, 399000.0, 5.0, -100.0, 3801000.0)
        self.assertIn("rotated", self.refusal(self.tif(transform=turned)))
        with open(os.path.join(self.dir, "bad.tif"), "w", encoding="utf-8") as out:
            out.write("not a raster")
        self.assertIn("cannot read the GeoTIFF", self.refusal(os.path.join(self.dir, "bad.tif")))
        self.assertIn("no such file", self.refusal(os.path.join(self.dir, "none.tif")))

    def test_no_data_of_the_file(self):
        """The file's own nodata value (here 98) and FARSITE's -9999 are both no data."""
        path = self.tif(nodata=98)
        self.assertIn("points without data", self.refusal(path))


class WithoutRasterioTests(CaseDir):
    def test_the_message_names_the_package(self):
        import sys
        from unittest import mock
        path = os.path.join(self.dir, "land.tif")
        open(path, "w").close()
        with mock.patch.dict(sys.modules, {"rasterio": None}), self.assertRaises(CaseError) as caught:
            landscape._read_geotiff(path, None)
        self.assertIn("pip install rasterio", str(caught.exception))


class NeighbourTests(CaseDir):
    def test_pixel_interleaved_bands(self):
        """Without rasterio and without GDAL's writer: 3 bands, 2 x 4 pixels."""
        import sys
        from unittest import mock
        path = os.path.join(self.dir, "three.tif")
        first = np.arange(8).reshape(2, 4)
        write_tiff(path, np.stack([first, first + 100, first + 200], axis=-1), 0.0, 20.0, 10.0, dtype="<i2")
        with mock.patch.dict(sys.modules, {"rasterio": None}):
            np.testing.assert_array_equal(terrain.read_geotiff(path, "terrain.file").values, first[::-1])

    @unittest.skipIf(rasterio is None, "rasterio is not installed")
    def test_the_first_of_several_bands_without_rasterio(self):
        """The built-in reader takes band 1 of LANDFIRE's GeoTIFF as the terrain, whichever way the bands are laid out."""
        import sys
        from unittest import mock
        bands = [np.arange(12).reshape(3, 4) + 100 * (b + 1) for b in range(8)]
        for layout in ("pixel", "band"):
            for compress in ("none", "lzw"):
                path = os.path.join(self.dir, "%s_%s.tif" % (layout, compress))
                with rasterio.open(path, "w", driver="GTiff", width=4, height=3, count=8, dtype="int16", interleave=layout,
                                   compress=compress, transform=rasterio.transform.from_origin(0.0, 30.0, 10.0, 10.0)) as out:
                    for n, band in enumerate(bands):
                        out.write(band.astype("int16"), n + 1)
                with mock.patch.dict(sys.modules, {"rasterio": None}):
                    values = terrain.read_geotiff(path, "terrain.file").values
                np.testing.assert_array_equal(values, bands[0][::-1])

    def test_formats(self):
        self.assertEqual(terrain.guess_format("A/LAND.LCP", "k"), "lcp")
        with self.assertRaises(CaseError):
            roughness.prepare("x.lcp", "auto", "auto", "esa_cci", None, None, 0.0, None)


if __name__ == "__main__":
    unittest.main()
