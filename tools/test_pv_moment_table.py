"""Self-tests for tools/pv_moment_table.py.

    cd tools && python3 -m unittest -v test_pv_moment_table

The reader returns the file's points exactly and a linear M(angle) exactly between them, refuses a point outside the
table's range or inside an excluded range (naming the file and the angle), mirrors a wind onto the back, and
refuses a file it cannot read as a table.
"""
import contextlib
import io
import math
import os
import tempfile
import unittest
import unittest.mock

import pv_moment_table as mt

# C_M = 0.02 angle + 0.1 (linear), C_X and C_Z not linear in the angle
TEXT = """# a made-up table
geometry 2 6 1.5 7.8
excluded -5 5
row first
-30 -0.5 1.5 2.0
-5 0.0 0.3 0.4
5 0.2 0.25 -0.5
15 0.4 0.75 -1.0
40 0.9 1.5 -1.25
row interior
-30, -0.25, 3.0, 4.0     # commas are white space
-5 0.0 0.5 1.0
5 0.1 0.5 -1.0
15 0.3 1.0 -2.0
40 0.8 4.0 -3.0
50 1.0 5.0 -3.5
"""


class Reader(unittest.TestCase):
    def setUp(self):
        self.t = mt.parse(TEXT, "made_up.txt")

    def test_geometry_and_bounds(self):
        self.assertEqual((self.t.chord, self.t.pitch, self.t.axis_height, self.t.length), (2.0, 6.0, 1.5, 7.8))
        self.assertEqual(self.t.bounds("first"), (-30.0, 40.0))
        self.assertEqual(self.t.bounds("interior"), (-30.0, 50.0))      # each row class has its own range
        self.assertEqual(self.t.coefficients("interior", 45.0)[0], 0.9)
        with self.assertRaises(mt.TableError):
            self.t.coefficients("first", 45.0)
        self.assertEqual(self.t.excluded, [(-5.0, 5.0)])
        self.assertEqual(list(self.t.rows), ["first", "interior"])

    def test_points_are_exact(self):
        # every point of the file comes back bit for bit, in each row class
        for name, rows in self.t.rows.items():
            for angle, cm, cx, cz in rows:
                self.assertEqual(self.t.coefficients(name, angle)[:3], (cm, cx, cz))
        self.assertEqual(self.t.coefficients("interior", -30.0)[:3], (-0.25, 3.0, 4.0))

    def test_linear_between_points(self):
        # C_M of the first row is 0.02 angle + 0.1 from 5 to 40 degrees: a nearest-point reader gives 0.4 at 12
        for angle in (5.0, 7.5, 12.0, 15.0, 22.0, 39.0):
            self.assertAlmostEqual(self.t.coefficients("first", angle)[0], 0.02 * angle + 0.1, places=14)
        # C_X between 15 (0.75) and 40 (1.5), C_Z between 5 (-0.5) and 15 (-1.0)
        self.assertAlmostEqual(self.t.coefficients("first", 20.0)[1], 0.75 + 0.2 * 0.75, places=14)
        self.assertAlmostEqual(self.t.coefficients("first", 7.5)[2], -0.625, places=14)
        # the two row classes are separate
        self.assertAlmostEqual(self.t.coefficients("interior", 10.0)[0], 0.2, places=14)

    def test_slope(self):
        per_rad = 0.02 * 180 / math.pi
        self.assertAlmostEqual(self.t.coefficients("first", 12.0)[3], per_rad, places=12)
        self.assertAlmostEqual(self.t.coefficients("first", 15.0)[3], per_rad, places=12)     # both lines the same
        # at a point where two lines meet, their mean: interior at 15 has 0.02 and 0.02 per degree; at -5 only the
        # line from -30 counts (the other side is excluded), at an end the one line
        self.assertAlmostEqual(self.t.coefficients("interior", -5.0)[3], 0.01 * 180 / math.pi, places=12)
        self.assertAlmostEqual(self.t.coefficients("interior", 5.0)[3], per_rad, places=12)
        self.assertAlmostEqual(self.t.coefficients("first", -30.0)[3], 0.02 * 180 / math.pi, places=12)
        self.assertAlmostEqual(self.t.coefficients("first", 40.0)[3], per_rad, places=12)
        # a table whose two lines differ: 0.1 and 0.3 per degree meet at 10 degrees
        t = mt.parse("geometry 2 6 1.5 7.8\nrow a\n0 0 0 0\n10 1 0 0\n20 4 0 0\n")
        self.assertAlmostEqual(t.coefficients("a", 10.0)[3], 0.5 * (0.1 + 0.3) * 180 / math.pi, places=12)
        self.assertAlmostEqual(t.coefficients("a", 10.0001)[3], 0.3 * 180 / math.pi, places=9)

    def test_outside_the_range_is_refused(self):
        for angle in (-30.001, 40.5, 90.0, -1e9):
            with self.assertRaises(mt.TableError) as e:
                self.t.coefficients("first", angle)
            self.assertIn("made_up.txt", str(e.exception))
            self.assertIn("angle", str(e.exception))
            self.assertIn("outside the table's range", str(e.exception))
            self.assertIn("-30 to 40", str(e.exception))
        with self.assertRaises(mt.TableError):
            self.t.coefficients("first", float("nan"))

    def test_excluded_range_is_refused(self):
        for angle in (0.0, -4.999, 4.999):
            with self.assertRaises(mt.TableError) as e:
                self.t.coefficients("first", angle)
            self.assertIn("made_up.txt", str(e.exception))
            self.assertIn("excluded range -5 to 5", str(e.exception))
        # its two ends are points of the table
        self.assertEqual(self.t.coefficients("first", -5.0)[0], 0.0)
        self.assertEqual(self.t.coefficients("first", 5.0)[0], 0.2)

    def test_unknown_row_class(self):
        with self.assertRaises(mt.TableError) as e:
            self.t.coefficients("last", 10.0)
        self.assertIn("no row class 'last'", str(e.exception))

    def test_loads(self):
        # M = 1/2 rho UN2 c^2 L C_M, F = 1/2 rho UN2 c L C
        v = self.t.loads("first", 15.0, 3.0, rho=1.2)
        q = 0.5 * 1.2 * 3.0 * 2.0 * 7.8
        self.assertAlmostEqual(v["moment"], q * 2.0 * 0.4, places=12)
        self.assertAlmostEqual(v["fx"], q * 0.75, places=12)
        self.assertAlmostEqual(v["fz"], q * -1.0, places=12)
        self.assertAlmostEqual(v["slope"], q * 2.0 * 0.02 * 180 / math.pi, places=10)
        # the default density
        self.assertAlmostEqual(self.t.loads("first", 15.0, 3.0)["moment"], 0.5 * 1.225 * 3.0 * 4.0 * 7.8 * 0.4, places=12)
        # no wind: no load
        self.assertEqual(self.t.loads("first", 15.0, 0.0)["moment"], 0.0)

    def test_wind_onto_the_back_is_the_mirror_image(self):
        # a wind onto the back of a table at 30 degrees: the coefficients of -30 with M and F_x reversed
        v = self.t.loads("first", 30.0, -3.0, rho=1.0)
        q = 0.5 * 3.0 * 2.0 * 7.8
        self.assertAlmostEqual(v["moment"], q * 2.0 * 0.5, places=12)
        self.assertAlmostEqual(v["fx"], -q * 1.5, places=12)
        self.assertAlmostEqual(v["fz"], q * 2.0, places=12)
        self.assertAlmostEqual(v["slope"], q * 2.0 * 0.02 * 180 / math.pi, places=10)
        # the mirrored angle is checked against the range: -(-35) = 35 is inside, -(35) = -35 is not
        self.t.loads("first", -35.0, -1.0)
        with self.assertRaises(mt.TableError) as e:
            self.t.loads("first", 35.0, -1.0)
        self.assertIn("the mirror image of the angle 35 degrees", str(e.exception))
        with self.assertRaises(mt.TableError) as e:
            self.t.loads("first", 45.0, 1.0)
        self.assertNotIn("mirror", str(e.exception))

    def test_loads_refuse_bad_numbers(self):
        for un2, rho in ((float("nan"), 1.2), (float("inf"), 1.2), (1.0, 0.0), (1.0, -1.0), (1.0, float("nan"))):
            with self.assertRaises(mt.TableError):
                self.t.loads("first", 15.0, un2, rho)


class Parser(unittest.TestCase):
    GOOD = "geometry 2 6 1.5 7.8\nrow a\n0 0 0 0\n10 1 0 0\n"

    def bad(self, text, words):
        with self.assertRaises(mt.TableError) as e:
            mt.parse(text, "bad.txt")
        self.assertIn("bad.txt", str(e.exception))
        self.assertIn(words, str(e.exception))

    def test_good(self):
        self.assertEqual(mt.parse(self.GOOD).bounds("a"), (0.0, 10.0))

    def test_errors(self):
        self.bad("row a\n0 0 0 0\n10 1 0 0\n", "no geometry line")
        self.bad("geometry 2 6 1.5 7.8\n", "no row class")
        self.bad(self.GOOD + "geometry 2 6 1.5 7.8\n", "bad.txt:5: a second geometry line")
        self.bad("geometry 2 6 1.5\nrow a\n0 0 0 0\n10 1 0 0\n", "bad.txt:1: expected 4 numbers, got 3")
        self.bad("geometry 2 6 0 7.8\nrow a\n0 0 0 0\n10 1 0 0\n", "must be > 0")
        self.bad("geometry 2 6 1.5 7.8\n0 0 0 0\n", "before the first 'row NAME'")
        self.bad("geometry 2 6 1.5 7.8\nrow a\n0 0 0 0\n", "needs at least two angles")
        self.bad("geometry 2 6 1.5 7.8\nrow a\n10 0 0 0\n10 1 0 0\n", "bad.txt:4: the angles must ascend")
        self.bad("geometry 2 6 1.5 7.8\nrow a\n10 0 0 0\n0 1 0 0\n", "the angles must ascend")
        self.bad("geometry 2 6 1.5 7.8\nrow a\n0 0 0\n10 1 0 0\n", "bad.txt:3: expected 4 numbers, got 3")
        self.bad("geometry 2 6 1.5 7.8\nrow a\n0 x 0 0\n10 1 0 0\n", "not a number")
        self.bad("geometry 2 6 1.5 7.8\nrow a\n0 nan 0 0\n10 1 0 0\n", "must be finite")
        self.bad("geometry 2 6 1.5 7.8\nrow a\n0 0 0 0\n90 1 0 0\n", "inside (-90, 90)")
        self.bad(self.GOOD + "row a\n0 0 0 0\n10 1 0 0\n", "a second row class 'a'")
        self.bad("geometry 2 6 1.5 7.8\nrow a b\n", "expected 'row NAME'")
        self.bad("excluded 5 5\n" + self.GOOD, "needs LO < HI")
        # an excluded range must be the gap between two neighbouring angles, in every row class
        self.bad("excluded 0 5\n" + self.GOOD, "not the gap between two neighbouring angles of row class 'a'")
        self.bad("excluded 0 20\ngeometry 2 6 1.5 7.8\nrow a\n0 0 0 0\n10 1 0 0\n20 1 0 0\n", "not the gap")
        # an excluded range at an end of the table leaves that end no line
        self.bad("excluded 0 10\n" + self.GOOD + "20 3 0 0\n", "ends at the first or last angle")
        self.bad("excluded 10 20\n" + self.GOOD + "20 3 0 0\n", "ends at the first or last angle")
        # two excluded ranges that meet leave a point with no line on either side
        self.bad("excluded 0 10\nexcluded 10 20\ngeometry 2 6 1.5 7.8\nrow a\n-5 0 0 0\n0 0 0 0\n10 1 0 0\n20 3 0 0\n"
                 "30 4 0 0\n", "meet: write one range")
        self.bad("excluded 0 10\nexcluded 0 10\ngeometry 2 6 1.5 7.8\nrow a\n-5 0 0 0\n0 0 0 0\n10 1 0 0\n20 3 0 0\n",
                 "meet")
        wide = "geometry 2 6 1.5 7.8\nrow a\n-10 0 0 0\n0 0 0 0\n10 1 0 0\n20 1 0 0\n"
        self.bad("excluded 0 10\n" + wide + "row b\n-10 0 0 0\n0 0 0 0\n5 0 0 0\n10 1 0 0\n20 1 0 0\n",
                 "neighbouring angles of row class 'b'")
        self.bad("geometry 2 6 1.5 0\nrow a\n0 0 0 0\n10 1 0 0\n", "must be > 0")
        self.bad("geometry 2 6 1.5 7.8\nrow a\n-90 0 0 0\n10 1 0 0\n", "inside (-90, 90)")
        self.bad("geometry 2 6 1.5 7.8\nrow a\n0 0 0 0 0\n10 1 0 0\n", "bad.txt:3: expected 4 numbers, got 5")

    def test_run_columns(self):
        # WIDTH and UN2_RATIO, on every line or on none; the coefficients do not see them
        head = "geometry 2 6 1.5 7.8\nrow a\n"
        t = mt.parse(head + "0 0 3 4 2 0.5\n10 1 5 6 1.5 0.25\n")
        self.assertEqual(t.runs, {"a": [(2.0, 0.5), (1.5, 0.25)]})
        self.assertEqual(t.rows, {"a": [(0.0, 0.0, 3.0, 4.0), (10.0, 1.0, 5.0, 6.0)]})
        self.assertEqual(mt.parse(self.GOOD).runs, {})
        self.bad(head + "0 0 0 0 2 0.5\n10 1 0 0\n", "bad.txt:4: expected 6 numbers, got 4")
        self.bad(head + "0 0 0 0\n10 1 0 0 2 0.5\n", "bad.txt:4: expected 4 numbers, got 6")
        self.bad(head + "0 0 0 0 0 0.5\n10 1 0 0 2 0.5\n", "bad.txt:3: WIDTH and UN2_RATIO must be > 0")
        self.bad(head + "0 0 0 0 2 0\n10 1 0 0 2 0.5\n", "WIDTH and UN2_RATIO must be > 0")

    def test_excluded_gap_accepted(self):
        t = mt.parse("excluded 0 10\ngeometry 2 6 1.5 7.8\nrow a\n-10 -2 0 0\n0 0 0 0\n10 1 0 0\n20 3 0 0\n")
        with self.assertRaises(mt.TableError):
            t.coefficients("a", 5.0)
        self.assertEqual(t.coefficients("a", 15.0)[0], 2.0)
        # every angle of the file has a slope
        for angle, want in ((-10.0, 0.2), (0.0, 0.2), (10.0, 0.2), (20.0, 0.2)):
            self.assertAlmostEqual(t.coefficients("a", angle)[3], want * 180 / math.pi, places=12)

    def test_load_and_command_line(self):
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "table.txt")
            with open(path, "w") as f:
                f.write(TEXT)
            t = mt.load(path)
            self.assertEqual(t.path, path)
            self.assertEqual(t.coefficients("first", 15.0)[0], 0.4)
            with self.assertRaises(mt.TableError) as e:
                mt.load(os.path.join(d, "none.txt"))
            self.assertIn("cannot be read", str(e.exception))
            # a byte-order mark is not part of the first line; bytes that are not text are refused
            with open(path, "w", encoding="utf-8-sig") as f:
                f.write(TEXT)
            self.assertEqual(mt.load(path).coefficients("first", 15.0)[0], 0.4)
            binary = os.path.join(d, "binary.txt")
            with open(binary, "wb") as f:
                f.write(b"geometry 2 6 1.5 7.8\n\xff\xfe\n")
            with self.assertRaises(mt.TableError) as e:
                mt.load(binary)
            self.assertIn("not a text file", str(e.exception))
            with open(path, "w") as f:
                f.write(TEXT)
            out = io.StringIO()
            with contextlib.redirect_stdout(out), unittest.mock.patch("sys.argv", ["x", "show", path]):
                self.assertEqual(mt.main(), 0)
            self.assertIn("row class interior: 6 angles, -30 to 50 degrees", out.getvalue())
            self.assertIn("      15  3.00000e-01  1.00000e+00 -2.00000e+00", out.getvalue())
            self.assertIn("excluded: -5 to 5 degrees", out.getvalue())
            out = io.StringIO()
            with contextlib.redirect_stdout(out), \
                    unittest.mock.patch("sys.argv", ["x", "at", path, "first", "15", "3", "--rho", "1"]):
                self.assertEqual(mt.main(), 0)
            self.assertIn(f"moment {0.5 * 3.0 * 4.0 * 7.8 * 0.4:.9e} N m, F_x {0.5 * 3.0 * 2.0 * 7.8 * 0.75:.9e} N, "
                          f"F_z {0.5 * 3.0 * 2.0 * 7.8 * -1.0:.9e} N", out.getvalue())
            out = io.StringIO()
            with contextlib.redirect_stdout(out), unittest.mock.patch("sys.argv", ["x", "at", path, "first", "15", "3"]):
                self.assertEqual(mt.main(), 0)                   # the default density, 1.225 kg/m3
            self.assertIn(f"moment {0.5 * 1.225 * 3.0 * 4.0 * 7.8 * 0.4:.9e} N m", out.getvalue())
            with unittest.mock.patch("sys.argv", ["x", "at", path, "first", "0", "3"]):
                with self.assertRaises(SystemExit) as e:
                    mt.main()
            self.assertIn("excluded range", str(e.exception))


if __name__ == "__main__":
    unittest.main()
