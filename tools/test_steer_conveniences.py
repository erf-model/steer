"""Tests of the smaller conveniences of the case tool and the wind library (CTest steer_conveniences_selftest):

    - a number with a unit (steer_case/quantity.py): factors, the case description, the command lines, the window's lists
    - the fill of an elevation raster's voids (steer_case/voids.py): a plane is filled exactly on oblong cells, a square
      hole's centre has the closed form of the discrete Laplace equation, the distance limit is exact
    - the retry on smoother ground (steer_case/smooth_retry.py): the mean of a known field, run.sh and the window's steps
      with a fake steer that fails
    - the stations of a fit as a KML (steer_library/station_kml.py), directions against the projection
    - local times by a named zone (steer_library/localtime.py) over both changes of the clock
    - the PDF map (steer_library/pdfmap.py): its structure, one arrow's points, the relief of a plane
    - knots in the grids and in the KMZ's legend

    cd tools && python3 -m unittest -v test_steer_conveniences
"""
import datetime
import math
import os
import re
import shutil
import signal
import subprocess
import tempfile
import time
import unittest
import zlib

import numpy as np

import make_steer_case
import test_steer_ensemble as ens
import test_steer_stations as sta
from steer_case import CaseError, build, geo, quantity, resume, smooth_retry, terrain, validate, voids
from steer_library import Library, LibraryError, grids, kmz, localtime, pdfmap, station_kml, stations
from steer_window import runplan, values
from test_steer_case import base_case, changed, write_hill

DENVER = (39.9, -105.2)


class Folder(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = tmp.name

    def path(self, *names):
        return os.path.join(self.dir, *names)


class QuantityTests(unittest.TestCase):
    def test_factors(self):
        for text, kind, want in (("20 ft", "m", 6.096), ("6.5m", "m", 6.5), ("1e2ft", "m", 30.48), ("10 mph", "m/s", 4.4704),
                                 ("36 km/h", "m/s", 10.0), ("36kph", "m/s", 10.0), ("18 kts", "m/s", 9.26),
                                 ("3 m/s", "m/s", 3.0), ("3mps", "m/s", 3.0), ("-5 ft", "m", -1.524)):
            self.assertAlmostEqual(quantity.value(text, kind), want, places=12, msg=text)
        for text, kind in (("20 ft", "m/s"), ("10 mph", "m"), ("ft", "m"), ("20 feet", "m"), ("2 0 ft", "m"), ("", "m")):
            self.assertIsNone(quantity.value(text, kind), text)

    def test_the_case_description(self):
        raw = changed(base_case(), wind__speed="20 mph", wind__height="20 ft", domain__half_width=["6562 ft", 2000])
        case, _ = validate(raw)
        self.assertAlmostEqual(case["wind"]["speed"], 8.9408, places=12)
        self.assertAlmostEqual(case["wind"]["height"], 6.096, places=12)
        self.assertAlmostEqual(case["domain"]["half_width"][0], 2000.0976, places=9)
        for change, words in ((dict(wind__speed="20 ft"), r"wind.speed = '20 ft': must be .*\(in m/s; a unit may follow: .*kts\)"),
                              (dict(wind__height="-20 ft"), "wind.height = '-20 ft': must be"),
                              (dict(mesh__layers="16 m"), "mesh.layers"),
                              (dict(wind__direction="270 m"), "wind.direction = '270 m': must be a number ≥ 0 and ≤ 360$")):
            with self.assertRaisesRegex(CaseError, words):
                validate(changed(base_case(), **change))

    def test_the_options(self):
        _, args = make_steer_case.parse_args(["c.yaml", "--speed", "18kts", "--height", "33 ft"])
        got = dict(make_steer_case.overrides_from_args(args))
        self.assertAlmostEqual(got["wind.speed"], 9.26, places=12)
        self.assertAlmostEqual(got["wind.height"], 10.0584, places=12)
        _, args = make_steer_case.parse_args(["c.yaml", "--top", "6000ft", "--cell-size", "500 ft", "--roughness", "1ft"])
        got = dict(make_steer_case.overrides_from_args(args))
        self.assertAlmostEqual(got["domain.top"], 1828.8, places=9)
        self.assertAlmostEqual(got["mesh.cell_size"], 152.4, places=9)
        self.assertAlmostEqual(got["surface.roughness"], 0.3048, places=12)
        self.assertEqual((quantity.length("7"), quantity.speed("8.5")), (7.0, 8.5))
        for text in ("7 mph", "high"):
            with self.assertRaises(Exception):
                quantity.length(text)

    def test_the_windows_lists(self):
        key = dict(values.field_names())["domain.half_width"]
        self.assertEqual(values.from_text("domain.half_width", key, "800 ft, 1 m"), (True, ["800ft", "1m"]))
        self.assertEqual(values.from_text("domain.half_width", key, "800 ft 900"), (True, ["800ft", 900]))
        self.assertEqual(values.from_text("domain.half_width", key, "800 900"), (True, [800, 900]))


class VoidTests(Folder):
    def test_a_plane_is_filled_exactly(self):
        dx, dy = 7.0, 13.0
        x, y = np.meshgrid(dx * np.arange(30), dy * np.arange(24))
        plane = 900.0 + 0.31 * x - 0.17 * y
        z = plane.copy()
        z[4:12, 6:19] = np.nan
        z[15, 3] = np.nan
        got, count, far = voids.fill(z, dx, dy, 1000.0)
        self.assertEqual(count, 8 * 13 + 1)
        np.testing.assert_allclose(got, plane, atol=1.0e-6)
        # the middle of 8 rows of 13 columns: 4 rows (52 m) or 7 columns (49 m) from the data
        self.assertAlmostEqual(far, min(4 * dy, 7 * dx))

    def test_a_window(self):
        # the voids that reach into the window are filled as on the whole raster, the others left
        rng = np.random.default_rng(5)
        joined = 0
        for _ in range(40):
            ny, nx = rng.integers(20, 50, 2)
            z = 100.0 * rng.random((ny, nx))
            for _ in range(8):
                j, i, h, w = rng.integers(0, ny), rng.integers(0, nx), rng.integers(1, 14), rng.integers(1, 14)
                z[j:j + h, i:i + w] = np.nan
            if not np.isfinite(z).any():
                continue
            j0, i0 = rng.integers(0, ny - 6), rng.integers(0, nx - 6)
            window = (j0, j0 + 6, i0, i0 + 6)
            whole, _, _ = voids.fill(z, 2.0, 3.0, 9.0)
            part, count, far = voids.fill(z, 2.0, 3.0, 9.0, window)
            cut = np.s_[j0:j0 + 6, i0:i0 + 6]
            np.testing.assert_allclose(part[cut], whole[cut], atol=1.0e-6)
            self.assertEqual(count, int((np.isnan(z[cut]) & np.isfinite(whole[cut])).sum()))
            self.assertLessEqual(far, 9.0)
            joined += count > 0
        self.assertGreater(joined, 10)
        z = np.arange(30.0) * np.ones((9, 1))
        z[2:5, 3:6] = z[2:5, 12:15] = np.nan
        part, count, _ = voids.fill(z, 1.0, 1.0, 20.0, (0, 9, 0, 5))
        self.assertEqual(count, 6)
        np.testing.assert_allclose(part[2:5, 3:6], z[1, 3:6] * np.ones((3, 1)), atol=1.0e-8)
        self.assertTrue(np.isnan(part[2:5, 12:15]).all())
        z = np.arange(30.0) * np.ones((29, 1))                         # a window with no data in it or beside it
        z[8:21, 8:21] = np.nan
        part, count, far = voids.fill(z, 1.0, 1.0, 7.0, (13, 16, 13, 16))
        self.assertEqual((count, far), (9, 7.0))
        np.testing.assert_allclose(part[13:16, 13:16], np.arange(13.0, 16.0) * np.ones((3, 1)), atol=1.0e-8)

    def test_oblong_cells(self):
        # one void point, 10 m from its neighbours in x and 20 m in y: (3 + 5) / 10^2 + (11 + 13) / 20^2 over their weights
        z = np.array([[0.0, 11.0, 0.0], [3.0, np.nan, 5.0], [0.0, 13.0, 0.0]])
        self.assertAlmostEqual(voids.fill(z, 10.0, 20.0, 10.0)[0][1, 1], (8.0 / 100.0 + 24.0 / 400.0) / (2.0 / 100.0 + 2.0 / 400.0),
                               places=9)

    def test_a_square_hole(self):
        # 3 x 3 void: the data are 1 on the west side, 0 on the others; the discrete Laplace equation gives the centre
        # 1/4 (by symmetry the four sides add to 1)
        z = np.zeros((5, 5))
        z[1:4, 0] = 1.0
        z[1:4, 1:4] = np.nan
        got, count, _ = voids.fill(z, 10.0, 10.0, 100.0)
        self.assertEqual(count, 9)
        self.assertAlmostEqual(got[2, 2], 0.25, places=9)
        a = np.zeros((9, 9))                                          # the same system, solved directly
        b = np.zeros(9)
        for n in range(9):
            j, i = divmod(n, 3)
            a[n, n] = 4.0
            b[n] = 1.0 if i == 0 else 0.0
            for m in range(9):
                q, p = divmod(m, 3)
                if abs(j - q) + abs(i - p) == 1:
                    a[n, m] = -1.0
        np.testing.assert_allclose(got[1:4, 1:4].ravel(), np.linalg.solve(a, b), atol=1.0e-9)

    def test_distances_are_exact(self):
        rng = np.random.default_rng(3)
        known = rng.random((23, 31)) < 0.02
        dx, dy = 3.0, 5.0
        j, i = np.nonzero(known)
        gy, gx = np.meshgrid(np.arange(23), np.arange(31), indexing="ij")
        want = np.sqrt(((gx[..., None] - i) * dx) ** 2 + ((gy[..., None] - j) * dy) ** 2).min(axis=2)
        reach = 21.0
        got = voids.distances(known, dx, dy, reach)
        np.testing.assert_allclose(got[want <= reach], want[want <= reach])
        self.assertTrue(np.isinf(got[want > reach]).all() and (want > reach).any())

    def test_a_void_beyond_the_limit_keeps_no_value(self):
        z = np.ones((9, 40))
        z[:, 10:30] = np.nan
        got, count, far = voids.fill(z, 1.0, 1.0, 4.0)
        self.assertEqual((count, far), (9 * 8, 4.0))
        self.assertEqual(int(np.isnan(got).sum()), 9 * 12)
        np.testing.assert_allclose(got[np.isfinite(got)], 1.0)

    def hole(self, name="hill.asc", rows=slice(38, 43), columns=slice(38, 43)):
        path = self.path(name)
        center = write_hill(path, nodata_at=(rows, columns))
        return path, center

    def prepare(self, path, center, fill, half=2000.0, **more):
        frame = terrain.Frame(center, half, half, half, half)
        return terrain.prepare(path, "auto", "auto", frame, 400.0, more.pop("spacing", None), "none", 0.0, 0.0, "lowest",
                               fill=fill, **more)

    def test_the_case_tool(self):
        path, center = self.hole()                                    # 5 x 5 points of 100 m: the middle is 300 m from data
        with self.assertRaisesRegex(CaseError, "25 of the .* have no data; give terrain.fill_voids"):
            self.prepare(path, center, 0.0)
        with self.assertRaisesRegex(CaseError, "1 of the .* farther than terrain.fill_voids = 299 m"):
            self.prepare(path, center, 299.0)
        got = self.prepare(path, center, 300.0)
        self.assertTrue(any("25 points without data were filled" in n and "300 m from data" in n for n in got.notes))
        self.assertTrue(1200.0 < got.highest < 1300.0)
        thinned = self.prepare(path, center, 300.0, spacing=200.0)    # filled before it is thinned
        at = {(x, y): z for x, y, z in zip(got.x, got.y, got.z)}
        for x, y, z in zip(thinned.x, thinned.y, thinned.z):
            self.assertAlmostEqual(z, at[x, y], places=9)

    def test_a_patch_has_its_parents_values(self):
        path, center = self.hole(columns=slice(38, 52))
        parent = self.prepare(path, center, 1000.0)
        frame = terrain.Frame(center, 800.0, 800.0, 800.0, 800.0)      # its margin cuts the void
        patch = terrain.prepare(path, "auto", "auto", frame, 100.0, None, "none", 0.0, 0.0, "lowest", fill=1000.0,
                                border_frame=terrain.Frame(center, 2000.0, 2000.0, 2000.0, 2000.0))
        at = {(x, y): z for x, y, z in zip(parent.x, parent.y, parent.z)}
        for x, y, z in zip(patch.x, patch.y, patch.z):
            self.assertAlmostEqual(z, at[x, y], places=6)

    def test_through_the_case_file_and_refusals(self):
        path, center = self.hole()
        raw = changed(base_case(), terrain__file=path, domain__center=list(center), terrain__fill_voids="1000 ft")
        case, given = validate(raw)
        result = build(case, given, self.dir, dry_run=True)
        self.assertIn("25 points without data were filled", result.summary)
        for bad in (-1.0, "far"):
            with self.assertRaisesRegex(CaseError, "terrain.fill_voids"):
                validate(changed(raw, terrain__fill_voids=bad))
        with self.assertRaisesRegex(CaseError, "terrain.fill_voids has no effect without terrain.file"):
            case, given = validate(changed(base_case(), terrain__fill_voids=10.0))
            build(case, given, self.dir, dry_run=True)
        points = self.path("p.xyz")
        with open(points, "w") as fh:
            fh.write("0 0 1\n")
        with self.assertRaisesRegex(CaseError, "terrain.fill_voids: only for a raster"):
            self.prepare(points, center, 10.0)


FAKE = r"""#!/bin/bash
# fails as often as $FAKE_FAILS says, with the status $FAKE_STATUS (0: the verdict diverged); then steady
echo "$1 $(awk '$1 == "terrain.file" {print $3}' "$1")" >> "$FAKE_CALLS"
n=$(wc -l < "$FAKE_CALLS" | tr -d " ")
if [ "$n" -le "$FAKE_FAILS" ]; then
  mkdir -p plt00500 && touch plt00500/Header; echo "steer: wrote plt00500"
  [ "$FAKE_STATUS" = 0 ] && echo "steer: ${FAKE_VERDICT:-diverged} after 7 iterations (7 over the run)"
  echo "try $n"; exit "$FAKE_STATUS"
fi
echo "steer: steady after 12 iterations (12 over the run)"
mkdir -p plt00012 && touch plt00012/Header
echo "steer: wrote plt00012"
"""


class RetryTests(Folder):
    def test_the_squares(self):
        self.assertEqual([smooth_retry.cells(n) for n in (1, 2, 3)], [3, 3, 5])
        # squares of 3, 3 and 5 cells of 100 m on points 20 m apart: 15, 15 and 25 points across
        self.assertEqual(smooth_retry.half_widths(3, 100.0, 20.0), [7, 7, 12])
        self.assertEqual(smooth_retry.half_widths(1, 100.0, 1000.0), [1])

    def test_the_mean(self):
        x, y = np.meshgrid(np.arange(20.0), np.arange(16.0))
        got = smooth_retry.mean(5.0 + 2.0 * x - y + 0.5 * x * x, 2, 1)
        # inside, the mean of x^2 over five points is x^2 + 2; a plane keeps its values
        np.testing.assert_allclose(got[1:-1, 2:-2], (5.0 + 2.0 * x - y + 0.5 * x * x + 1.0)[1:-1, 2:-2])
        self.assertAlmostEqual(got[0, 0], np.mean([5.0 + 2.0 * i - j + 0.5 * i * i for i in range(3) for j in range(2)]))
        z = np.ones((5, 5))
        z[2, 2], z[0, 0] = np.nan, 9.0
        got = smooth_retry.mean(z, 1, 1)
        self.assertTrue(np.isnan(got[2, 2]) and np.isnan(got).sum() == 1)
        self.assertAlmostEqual(got[1, 1], (9.0 + 7.0) / 8.0)

    def case(self, retries=3, **changes):
        path = self.path("hill.asc")
        center = write_hill(path)
        return changed(changed(base_case(), terrain__file=path, domain__center=list(center), terrain__smooth_retries=retries),
                       **changes)

    def write(self, raw, **options):
        case, given = validate(raw)
        return build(case, given, self.dir, check=False, **options)

    def test_the_files(self):
        plain = self.write(self.case(retries=0))
        with open(os.path.join(plain.case_dir, "run.sh")) as fh:
            self.assertNotIn("smooth", fh.read())
        with open(os.path.join(plain.case_dir, "inputs")) as fh:
            before = fh.read()
        got = self.write(self.case(), overwrite=True)
        with open(os.path.join(got.case_dir, "inputs")) as fh:
            self.assertEqual(fh.read(), before)
        heights = [np.loadtxt(os.path.join(got.case_dir, "terrain.xyz"))]
        for n in (1, 2, 3):
            with open(os.path.join(got.case_dir, "inputs_smooth%d" % n)) as fh:
                self.assertEqual(fh.read(), before.replace("terrain.xyz", "terrain_smooth%d.xyz" % n))
            heights.append(np.loadtxt(os.path.join(got.case_dir, "terrain_smooth%d.xyz" % n)))
            np.testing.assert_array_equal(heights[n][:, :2], heights[0][:, :2])
        # the hill is a product of two Gaussians, and so is its mean over a square: its height is that of one, squared.
        # Squares of 3, 3 and 5 cells of 250 m are 7, 7 and 13 points of 100 m
        one = np.exp(-(100.0 * np.arange(-40, 41)) ** 2 / (2.0 * 400.0 ** 2))
        lowest = 100.0 * math.exp(-2.0 * 3000.0 ** 2 / (2.0 * 400.0 ** 2))           # z = 0, at the corners
        for n, points in zip((1, 2, 3), (7, 7, 13)):
            one = np.convolve(one, np.full(points, 1.0 / points), "same")
            self.assertAlmostEqual(heights[n][:, 2].max(), 100.0 * one[40] ** 2 - lowest, places=2)

    def test_the_datum_of_a_pit_stays(self):
        raw = self.case()
        write_hill(raw["terrain"]["file"], height=-100.0)              # its lowest point rises with each smoothing
        got = self.write(raw)
        ground = [np.loadtxt(os.path.join(got.case_dir, n)) for n in ("terrain.xyz", "terrain_smooth3.xyz")]
        self.assertAlmostEqual(ground[0][:, 2].min(), 0.0, places=2)
        self.assertGreater(ground[1][:, 2].min(), 30.0)
        self.assertAlmostEqual(ground[1][0, 2], ground[0][0, 2], places=2)     # a corner, far from the pit

    def test_the_border_and_the_datum_stay(self):
        raw = self.case(terrain__border={"flat_width": 500.0, "slope_width": 500.0})
        got = self.write(raw)
        ground = [np.loadtxt(os.path.join(got.case_dir, n)) for n in ("terrain.xyz", "terrain_smooth3.xyz")]
        flat = np.maximum(abs(ground[0][:, 0]), abs(ground[0][:, 1])) > 1500.0
        for g in ground:
            np.testing.assert_allclose(g[flat, 2], ground[0][flat, 2][0], atol=1.0e-3)

    def run_sh(self, case_dir, fails, status, resume_="1", verdict="diverged"):
        fake, calls = self.path("fake"), self.path("calls")
        with open(fake, "w") as fh:
            fh.write(FAKE)
        os.chmod(fake, 0o755)
        if os.path.exists(calls):
            os.remove(calls)
        run = subprocess.run(["bash", os.path.join(case_dir, "run.sh")], capture_output=True, text=True,
                             env=dict(os.environ, STEER=fake, MPI="", FAKE_CALLS=calls, FAKE_FAILS=str(fails), RESUME=resume_,
                                      FAKE_STATUS=str(status), FAKE_VERDICT=verdict))
        if not os.path.exists(calls):
            return run.returncode, [], run.stderr
        with open(calls) as fh:
            return run.returncode, [line.split() for line in fh], run.stderr

    @unittest.skipIf(os.name == "nt", "run.sh is a bash script")
    def test_run_sh(self):
        got = self.write(self.case(retries=2))
        tries = [["inputs", "terrain.xyz"], ["inputs_smooth1", "terrain_smooth1.xyz"], ["inputs_smooth2", "terrain_smooth2.xyz"]]
        for fails, status, code, runs in ((0, 1, 0, 1), (1, 1, 0, 2), (2, 134, 0, 3), (3, 1, 1, 3), (9, 0, 0, 3), (1, 0, 0, 2),
                                          (1, 127, 127, 1), (1, 143, 143, 1)):
            with self.subTest(fails=fails, status=status):
                returned, calls, err = self.run_sh(got.case_dir, fails, status, resume_="0")
                self.assertEqual((returned, calls), (code, tries[:runs]), err)
                logs = [n for n in (1, 2, 3) if os.path.exists(os.path.join(got.case_dir, "failed_try%d" % n))]
                self.assertEqual(logs, list(range(1, runs)))
                if runs > 1:
                    with open(os.path.join(got.case_dir, "failed_try1", "log.txt")) as fh:
                        self.assertIn("try 1", fh.read())
                    self.assertTrue(os.path.exists(os.path.join(got.case_dir, "failed_try1", "plt00500", "Header")))
                    self.assertIn("again on smoother ground", err)
                if fails < runs:                                       # the answer's plotfile alone
                    self.assertFalse(os.path.exists(os.path.join(got.case_dir, "plt00500")))
                shutil.rmtree(os.path.join(got.case_dir, "plt00500"), ignore_errors=True)
        self.assertEqual(len(self.run_sh(got.case_dir, 1, 0, verdict="not steady", resume_="0")[1]), 1)
        self.assertEqual(len(self.run_sh(got.case_dir, 1, 1, resume_="0")[1]), 2)
        self.assertEqual(self.run_sh(got.case_dir, 0, 0)[1], [])       # a retry's answer counts as finished
        self.assertTrue(resume.finished(got.case_dir, got.runs[0]))

    @unittest.skipIf(os.name == "nt", "run.sh is a bash script")
    def test_ctrl_c_ends_run_sh(self):
        got = self.write(self.case(retries=2))
        fake, calls = self.path("fake"), self.path("calls")
        with open(fake, "w") as fh:                                    # as STEER, which ends with a plain error
            fh.write("#!/bin/bash\ntrap 'exit 2' INT\necho \"$1\" >> '%s'\nfor i in {1..100}; do sleep 0.1; done\n" % calls)
        os.chmod(fake, 0o755)
        run = subprocess.Popen(["bash", os.path.join(got.case_dir, "run.sh")], stderr=subprocess.PIPE, start_new_session=True,
                               env=dict(os.environ, STEER=fake, MPI=""),
                               preexec_fn=lambda: signal.signal(signal.SIGINT, signal.default_int_handler))
        for _ in range(200):
            if os.path.exists(calls):
                break
            time.sleep(0.05)
        os.killpg(run.pid, signal.SIGINT)
        run.communicate(timeout=30)
        with open(calls) as fh:
            self.assertEqual((run.returncode, fh.read()), (130, "inputs\n"))

    def test_a_slope_stays_with_a_void_across_the_window(self):
        # a plane keeps its elevations with every retry, at the domain's faces too; its void reaches past what the case reads
        n = 121
        x = 100.0 * np.arange(n)
        z = 500.0 + 0.3 * np.meshgrid(x, x)[0]
        z[50:70, 78:104] = np.nan                                      # x from 7.8 to 10.3 km; the domain ends at 8 km
        path = self.path("plane.asc")
        with open(path, "w") as fh:
            fh.write("ncols %d\nnrows %d\nxllcenter 500000\nyllcenter 4000000\ncellsize 100\nNODATA_value -9999\n" % (n, n))
            np.savetxt(fh, np.where(np.isfinite(z), z, -9999.0)[::-1], fmt="%.6f")
        raw = changed(self.case(), terrain__file=path, terrain__fill_voids=2000.0, terrain__zero_level="none",
                      domain__center=[506000.0, 4006000.0], domain__half_width=[2000.0], domain__top=9000.0)
        got = self.write(raw)
        for name in ("terrain.xyz", "terrain_smooth1.xyz", "terrain_smooth3.xyz"):
            ground = np.loadtxt(os.path.join(got.case_dir, name))
            self.assertGreaterEqual(ground[:, 0].max(), 2000.0)
            if name == "terrain.xyz":
                same = ground
            np.testing.assert_allclose(ground[:, 2], 500.0 + 0.3 * (ground[:, 0] + 6000.0), atol=2.0e-3, err_msg=name)
            np.testing.assert_array_equal(ground[:, :2], same[:, :2])

    def test_smoothed_before_it_is_thinned(self):
        x = 10.0 * np.arange(200)
        z = np.meshgrid(x, x)[0] ** 2 / 1000.0
        raster = terrain.Raster(500000.0 + x, 4000000.0 + x, z, "r")
        frame = terrain.Frame((501000.0, 4001000.0), 500.0, 500.0, 500.0, 500.0)
        px, _, got, _ = terrain.raster_points(raster, frame, False, 0.0, "k", 50.0, (1, (100.0, 100.0)))
        # 31 points, 10 m apart: the mean of x^2 is x^2 + 100 (15 x 16 / 3)
        np.testing.assert_allclose(got, ((px + 1000.0) ** 2 + 8000.0) / 1000.0, rtol=1.0e-9)
        self.assertEqual(px.size, 21 * 21)

    def test_smoothed_ground_above_the_top(self):
        # a summit that a border flattens spreads inwards
        raw = self.case(terrain__border={"flat_width": 500.0, "slope_width": 0.0})
        n = 81
        x = 100.0 * np.arange(n) - 4000.0
        gx, gy = np.meshgrid(x, x)
        with open(raw["terrain"]["file"], "w") as fh:
            fh.write("ncols %d\nnrows %d\nxllcenter 500000\nyllcenter 4000000\ncellsize 100\nNODATA_value -9999\n" % (n, n))
            np.savetxt(fh, 900.0 * np.exp(-((gx - 1800.0) ** 2 + gy ** 2) / (2.0 * 100.0 ** 2)), fmt="%.6f")
        raw["domain"].update(center=[504000.0, 4004000.0], half_width=[2000.0], top=100000.0)
        got = self.write(raw)
        tops = [np.loadtxt(os.path.join(got.case_dir, n))[:, 2].max() for n in ("terrain.xyz", "terrain_smooth1.xyz")]
        self.assertGreater(tops[1], tops[0] + 1.0)
        raw["domain"]["top"] = 0.5 * (tops[0] + tops[1])
        raw["mesh"]["first_layer"] = 1.0
        with self.assertRaisesRegex(CaseError, r"terrain.smooth_retries \(retry 1\) reaches .*raise domain.top"):
            case, given = validate(raw)
            build(case, given, self.dir, check=False, overwrite=True)

    def test_the_windows_steps(self):
        got = self.write(self.case(retries=2))
        for outcomes, want in ((["steady"], ["inputs"]), ([3, "steady"], ["inputs", "inputs_smooth1"]),
                               (["diverged", 1, 1], ["inputs", "inputs_smooth1", "inputs_smooth2"]),
                               (["not steady"], ["inputs"])):
            with self.subTest(outcomes=outcomes):
                notes, ran, last = [], [], None
                for step, outcome in zip(runplan.steps(got.case_dir, got.runs, False, notes.append), outcomes + ["none left"]):
                    self.assertNotEqual(outcome, "none left")
                    ran.append(step.args[0])
                    step.status = outcome if isinstance(outcome, int) else 0
                    with open(step.log, "w") as fh:
                        fh.write("" if step.status else "steer: %s after 5 iterations\n" % outcome)
                    last = step
                self.assertEqual(ran, want)
                self.assertEqual(last.may_fail, len(ran) < 3)
                self.assertEqual(len(notes), len(ran) - 1)
                self.assertEqual(os.path.exists(os.path.join(got.case_dir, "failed_try1", "log.txt")), len(ran) > 1)

    def test_a_failed_try_is_set_aside(self):
        for name in ("plt00500", "chk00500", "plt00010"):
            os.mkdir(self.path(name))
        with open(self.path("log.txt"), "w") as fh:
            fh.write("steer: wrote plt00500\nsteer: wrote chk00500\nsteer: wrote plt00700\nsteer: wrote a/b\n")
        smooth_retry.set_aside(self.dir, 1)
        self.assertEqual(sorted(os.listdir(self.dir)), ["failed_try1", "plt00010"])
        self.assertEqual(sorted(os.listdir(self.path("failed_try1"))), ["chk00500", "log.txt", "plt00500"])
        smooth_retry.clear(self.dir)
        self.assertEqual(os.listdir(self.dir), ["plt00010"])

    def test_refusals(self):
        nest = [{"name": "a", "center": None, "half_width": [500.0]}]
        for change, words in ((dict(wind__direction=None, wind__directions=[0.0, 90.0]), "not with a sweep"),
                              (dict(nests=[dict(nest[0], center=[504050.0, 4004050.0])]), "not with nests"),
                              (dict(terrain__file=None), "has no effect without terrain.file")):
            with self.assertRaisesRegex(CaseError, "terrain.smooth_retries.*" + words):
                case, given = validate(self.case(**change))
                build(case, given, self.dir, dry_run=True)
        for bad in (4, -1, 1.5):
            with self.assertRaisesRegex(CaseError, "terrain.smooth_retries"):
                validate(self.case(retries=bad))
        points = self.path("p.xyz")
        with open(points, "w") as fh:
            fh.write("0 0 1\n")
        with self.assertRaisesRegex(CaseError, "terrain.smooth_retries: only for a raster"):
            terrain.prepare(points, "auto", "auto", terrain.Frame((0, 0), 1, 1, 1, 1), 0.0, None, "none", 0.0, 0.0, "lowest",
                            smooth=(1, (1.0, 1.0)))


class StationKmlTests(sta.CommandTests):
    def test_the_stations(self):
        lib = sta.write_library(self.case, center=sta.CENTER)
        path = self.stations_file(lib, 80.0, 7.0)
        out, report = os.path.join(self.tmp.name, "s.kml"), os.path.join(self.tmp.name, "r.csv")
        rc, text, err = self.run_tool("fit", self.case, "--stations", path, "--station-units", "mph", "--station-kml", out,
                                      "--report", report)
        self.assertEqual((rc, err), (0, ""))
        self.assertIn("wrote " + out, text)
        marks = station_kml.read(out)
        with open(path) as fh:
            rows = [line.strip().split(",") for line in fh][1:]
        self.assertEqual([m["name"] for m in marks], [r[0] for r in rows])
        for m, (name, lat, lon, height, speed, direction) in zip(marks, rows):
            self.assertAlmostEqual(m["lat"], float(lat), delta=2.0e-7)
            self.assertAlmostEqual(m["lon"], float(lon), delta=2.0e-7)
            self.assertEqual((float(m["height_m"]), m["units"]), (float(height), "mph"))
            for prefix in ("", "fit_"):                                # the reports are the library's own wind
                self.assertAlmostEqual(float(m[prefix + "speed"]), float(speed), delta=2.0e-3)
                self.assertLess(sta.angle(float(m[prefix + "direction"]), float(direction)), 0.06)

    def test_a_calm_names_and_the_edge_of_north(self):
        frame = grids.Georeference((500000.0, 4000000.0), 13, False)   # on the zone's meridian: no convergence
        rows = [stations.Station("A & <B>\x01", 0.0, 0.0, 10.0, 0.0, 0.0), stations.Station("C", 0.0, 0.0, 10.0, 0.0001, -5.0)]
        path = os.path.join(self.tmp.name, "k.kml")
        station_kml.write(path, rows, stations.Fit(0.0, 1.0, 0.0, [3.0, 0.0], [0.0, 2.0]), frame, "kts")
        a, c = station_kml.read(path)
        self.assertEqual((a["name"], a["direction"], a["fit_direction"], a["fit_speed"]), ("A & <B>", "", "270.0", "5.832"))
        self.assertEqual((c["direction"], c["fit_direction"], c["speed"]), ("0.0", "180.0", "9.719"))

    def test_refusals(self):
        lib = sta.write_library(self.case, center=sta.CENTER)
        path = self.stations_file(lib, 80.0, 7.0)
        for target, words in ((self.tmp.name, "--station-kml: "), (path, "is the file of --stations"),
                              (os.path.join(self.tmp.name, "r.csv"), "is the file of --report")):
            rc, _, err = self.run_tool("fit", self.case, "--stations", path, "--station-units", "mph", "--station-kml", target,
                                       "--report", os.path.join(self.tmp.name, "r.csv"))
            self.assertEqual(rc, 2)
            self.assertIn(words, err)
        with self.assertRaisesRegex(LibraryError, "--station-kml: .*domain.center_lat_lon"):
            station_kml.check(grids.Georeference())

    def test_a_height_in_feet(self):
        text = "station,x,y,height,speed,direction\na,0,0,%s,5,270\n"
        (got,) = stations.read_stations(self.file(text % "20 ft"))
        self.assertAlmostEqual(got.height, 6.096, places=12)
        for bad in ("20 mph", "tall"):
            self.refused("height", stations.read_stations, self.file(text % bad))


for _name in [n for n in dir(sta.CommandTests) if n.startswith("test_")]:   # its helpers are used here, not its tests
    if _name not in StationKmlTests.__dict__:
        setattr(StationKmlTests, _name, None)


class TimeZoneTests(unittest.TestCase):
    def setUp(self):
        self.zone = localtime.zone_of(None, "America/Denver")

    def test_the_clock(self):
        utc = datetime.datetime
        for when, want in ((utc(2026, 1, 15, 12), utc(2026, 1, 15, 5)), (utc(2026, 7, 15, 12), utc(2026, 7, 15, 6)),
                           (utc(2026, 3, 8, 8, 59), utc(2026, 3, 8, 1, 59)), (utc(2026, 3, 8, 9), utc(2026, 3, 8, 3)),
                           (utc(2026, 11, 1, 7), utc(2026, 11, 1, 1)), (utc(2026, 11, 1, 8), utc(2026, 11, 1, 1)),
                           (utc(2026, 11, 1, 9), utc(2026, 11, 1, 2))):
            self.assertEqual(localtime.local(when, self.zone), want)
        fixed = localtime.zone_of(-3.5, None)
        self.assertEqual(localtime.local(utc(2026, 1, 1), fixed), utc(2025, 12, 31, 20, 30))
        self.assertEqual((localtime.text(fixed), localtime.text(self.zone)), ("UTC-3.5 h", "America/Denver time"))

    def test_an_hour_that_comes_twice(self):
        hours = [datetime.datetime(2026, 11, 1, h) for h in range(5, 11)]
        with self.assertRaisesRegex(LibraryError, "America/Denver: the clock goes back .*2026-11-01T01:00.*--utc-offset -6 or -7"):
            localtime.check(hours, self.zone)
        with self.assertRaisesRegex(LibraryError, "the clock goes back"):          # two hours apart, shown as one
            localtime.check([hours[1], hours[3]], self.zone)
        spring = [datetime.datetime(2026, 3, 8, h) for h in range(5, 12)]
        with self.assertRaisesRegex(LibraryError, "the clock goes forward .*2026-03-08T03:00.*--utc-offset -7 or -6"):
            localtime.check(spring, self.zone)
        localtime.check(spring[:4], self.zone)
        localtime.check(hours, localtime.zone_of(-6.0, None))
        localtime.check(hours[:3], self.zone)

    def test_refusals(self):
        for offset, name in ((None, None), (-7.0, "America/Denver")):
            with self.assertRaisesRegex(LibraryError, "--utc-offset, --time-zone: give one"):
                localtime.zone_of(offset, name)
        for name in ("America/Nowhere", "../etc", "", "America"):
            with self.assertRaisesRegex(LibraryError, "--time-zone: .*is not known"):
                localtime.zone_of(None, name)
        for offset in (-12.25, 14.25, 5.8, float("nan")):
            with self.assertRaisesRegex(LibraryError, "--utc-offset"):
                localtime.zone_of(offset, None)


def streams(path):
    """The objects of a PDF by number, its streams unpacked, after a check of the cross-reference table."""
    with open(path, "rb") as fh:
        data = fh.read()
    table = int(re.search(rb"startxref\n(\d+)\n%%EOF\n$", data).group(1))
    lines = data[table:].split(b"\n")
    count = int(lines[1].split()[1])
    out = {}
    for n in range(1, count):
        start = int(lines[2 + n].split()[0])
        head = b"%d 0 obj\n" % n
        assert data[start:start + len(head)] == head, n
        body = data[start + len(head):data.index(b"\nendobj", start)]
        if b"stream\n" in body:
            words, packed = body.split(b"stream\n", 1)
            size = int(re.search(rb"/Length (\d+)", words).group(1))
            assert packed[size:] == b"\nendstream", n
            body = words, zlib.decompress(packed[:size])
        out[n] = body
    return out


class PdfTests(Folder):
    def test_the_relief(self):
        x, y = 10.0 * np.arange(12), 20.0 * np.arange(9)
        gx, gy = np.meshgrid(x, y, indexing="ij")
        # a plane that rises to the south-east at 45 degrees faces the light: 1; one that rises to the north-west: 0
        s = math.sqrt(0.5)
        np.testing.assert_allclose(pdfmap.hillshade(x, y, s * gx - s * gy), 1.0, atol=1.0e-12)
        np.testing.assert_allclose(pdfmap.hillshade(x, y, -s * gx + s * gy), 0.0, atol=1.0e-12)
        np.testing.assert_allclose(pdfmap.hillshade(x, y, 0.0 * gx), s, atol=1.0e-12)
        self.assertEqual([pdfmap.scale_length(w) for w in (4000.0, 9999.0, 21000.0, 3.0e4)], [1000.0, 2000.0, 5000.0, 5000.0])

    def test_one_arrow(self):
        shade = np.arange(12.0).reshape(4, 3) / 11.0
        path = self.path("m.pdf")
        pdfmap.write_pdf(path, shade, (1000.0, 5000.0, 2000.0, 5000.0), [3000.0, 1500.0], [3500.0, 2500.0], 1000.0,
                         [10.0, 1.0], [270.0, np.nan], "kts", None, "A (map)", "here")
        got = streams(path)
        self.assertIn(b"/MediaBox [0 0 792 612]", got[3])             # wider than tall: on its side
        words, picture = got[5]
        self.assertIn(b"/Width 4 /Height 3", words)
        grey = np.frombuffer(picture, dtype=np.uint8).reshape(3, 4)
        np.testing.assert_array_equal(grey[::-1].T, np.round(255.0 * (0.55 + 0.45 * shade)))     # the north row first
        page = got[6][1].decode("cp1252")
        width, _, _, height, x0, y0 = (float(a) for a in re.search(r"q (.*) cm /Im1 Do", page).group(1).split())
        self.assertAlmostEqual(width / 4000.0, height / 3000.0, places=6)
        k = width / 4000.0
        self.assertAlmostEqual(k, min(720.0 / 4000.0, (612.0 - 72.0 - 44.0 - 96.0) / 3000.0), places=5)
        # the wind from the west at the top speed: red, 1000 m long, its head 200 m
        tail, tip, left, right = (((x0 + k * (e - 1000.0)), (y0 + k * (n - 2000.0)))
                                  for e, n in ((2500.0, 3500.0), (3500.0, 3500.0), (3300.0, 3700.0), (3300.0, 3300.0)))
        line = re.search(r"1.000 0.000 0.000 RG [\d.]+ w\n(.*)\n", page).group(1)
        points = [tuple(float(a) for a in p) for p in re.findall(r"([\d.]+) ([\d.]+) [ml]", line)]
        self.assertEqual(len(points), 5)
        np.testing.assert_allclose(points[:2] + [points[4]], [tail, tip, tip], atol=0.02)
        np.testing.assert_allclose(sorted(points[2:4]), sorted([left, right]), atol=0.02)
        self.assertEqual(len(re.findall(r"0.000 0.000 1.000 RG [\d.]+ w\n[\d.]+ [\d.]+ m", page)), 1)     # the calm, blue
        for text in ("(A \\(map\\))", "(Speed, kts)", "(8.00 - 10.00)", "(0.00 - 1.99)", "(1 km)", "(here)"):
            self.assertIn(text, page)

    def library(self, **more):
        ens.write_library(self.dir, **more)
        return Library(self.dir)

    def test_the_command(self):
        self.library(case_resolved=ens.domain())
        out = self.path("o")
        rc, text, err = ens.quiet_main(["query", self.dir, "--direction", "0", "--speed", "10kts", "--height", "10", "--grids", out,
                                        "--formats", "asc", "pdf", "--speed-units", "kts", "--prefix", "w"])
        self.assertEqual((rc, err), (0, ""))
        self.assertIn("wrote " + os.path.join(out, "w.pdf"), text)
        page = streams(os.path.join(out, "w.pdf"))[6][1].decode()
        self.assertEqual(len(re.findall(r" m [\d.]+ [\d.]+ l [\d.]+ [\d.]+ l [\d.]+ [\d.]+ l [\d.]+ [\d.]+ l\b", page)),
                         2 * ens.NX * ens.NY)                          # the columns, each drawn twice (edge and colour)
        # 10 knots in, knots out: the largest value is 10 times the library's largest
        _, field, x, y = grids.read_grid(os.path.join(out, "w_vel.asc"))
        self.assertAlmostEqual(float(field.max()), 10.0 * ens.f0(ens.X[-1], 0.0), places=6)
        self.assertIn("%.2f)" % (10.0 * ens.f0(ens.X[-1], 0.0)), page)
        self.assertNotIn(os.path.basename(self.dir), page)             # a map to pass on names no folder
        base = ["query", self.dir, "--direction", "0", "--speed", "1", "--height", "10", "--grids", out]
        self.assertEqual(ens.quiet_main(base + ["--formats", "pdf", "--prefix", "a" * 120])[0], 0)
        page = streams(os.path.join(out, "a" * 120 + ".pdf"))[6][1].decode()
        size = float(re.search(r"/F1 ([\d.]+) Tf [\d. ]+ Td \(a+\) Tj", page).group(1))
        self.assertLessEqual(size * 0.556 * 120, 720.0)                 # Helvetica's a is 0.556 of its size wide
        for more, words in ((["--formats", "pdf", "--resolution", "25"], "--resolution: not used by --formats pdf"),
                            (["--formats", "pdf", "--vector-resolution", "0.2"], "--vector-resolution"),
                            (["--formats", "pdf", "kmz", "--prj", __file__], "--prj: not used"),
                            (["--formats", "pdf", "--kmz-max-speed", "0"], "--kmz-max-speed"),
                            (["--formats", "asc", "--kmz-max-speed", "9"], "only used with --formats kmz or pdf")):
            rc, _, err = ens.quiet_main(base + more)
            self.assertEqual(rc, 2, more)
            self.assertIn(words, err)
        rc, _, err = ens.quiet_main(base[:5] + ["0.01"] + base[6:] + ["--formats", "pdf"])
        self.assertEqual(rc, 2)
        self.assertIn("--formats pdf: the largest speed", err)

    def test_long_words(self):
        self.assertEqual(pdfmap._fit("ridge", 14.0, 540.0, 7.0), (14.0, "ridge"))
        size, text = pdfmap._fit("a" * 100, 14.0, 540.0, 7.0)
        self.assertEqual(text, "a" * 100)
        self.assertAlmostEqual(size * 100 * 0.6, 540.0)
        size, text = pdfmap._fit("a" * 400, 14.0, 540.0, 7.0)
        self.assertEqual((size, text[-4:]), (7.0, "a..."))
        self.assertLessEqual(7.0 * pdfmap._width(text), 540.0)

    def test_the_cells(self):
        self.assertEqual(pdfmap.cell_for(4500.0, 3000.0, 10.0), 100.0)
        self.assertEqual(pdfmap.cell_for(3000.0, 6000.0, 250.0), 250.0)
        self.assertEqual(pdfmap.cell_for(6000.0, 100.0, 10.0), 50.0)
        lib = self.library()
        plan = grids.check_export(lib, ("pdf",), clip=20.0)
        self.assertEqual(plan["map_extent"], (-50.0, 50.0, -25.0, 25.0))   # one column of 25 m off each side
        self.assertEqual((len(plan["map_cells"][0]), len(plan["map_cells"][1])), (4, 2))


class KnotTests(unittest.TestCase):
    def test_knots(self):
        self.assertAlmostEqual(grids.SPEED_UNITS["kts"] * 0.514444444444, 1.0, places=11)
        for units in grids.SPEED_UNITS:                               # each has its text, and the font every letter of it
            self.assertGreater(len(kmz.legend_png([0.0, 1.0, 2.0, 3.0, 4.0, 5.0], units)), 100)


if __name__ == "__main__":
    unittest.main()
