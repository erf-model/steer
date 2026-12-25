"""wind.speed_grid and wind.direction_grid (tools/steer_case/wind_grid.py): the wind read from two rasters against closed
forms, the parent run's checkpoint after the scaling, the decks and the refusals. No solver run."""
import hashlib
import math
import os
import subprocess
import sys
import unittest

import numpy as np

from test_hrrr_case import write_multifab
from test_steer_case import CaseDir, base_case, changed, read_deck

from steer_case import CaseError, geo, wind_grid
from steer_case.hrrr import fabs
from steer_window import runplan

CELL, N = 500.0, 10                 # the rasters: 10 x 10 cells over -2500 to 2500 m (the domain: -2000 to 2000 m)


def write_asc(path, values, x0=-2500.0, y0=-2500.0, cell=CELL):
    """values [y, x], y increasing."""
    with open(path, "w", encoding="utf-8") as out:
        out.write("ncols %d\nnrows %d\nxllcorner %.10f\nyllcorner %.10f\ncellsize %.12g\nNODATA_value -9999\n"
                  % (values.shape[1], values.shape[0], x0, y0, cell))
        for row in values[::-1]:
            out.write(" ".join("%.10g" % v for v in row) + "\n")


def centres(x0=-2500.0, cell=CELL, n=N):
    return x0 + cell * (np.arange(n) + 0.5)


def speed_and_direction(u, v):
    return np.hypot(u, v), np.degrees(np.arctan2(-u, -v)) % 360.0


def linear(x, y):
    """A wind linear in x and in y, without horizontal divergence."""
    return 8.0 + 1.0e-3 * x, 3.0 - 1.0e-3 * y


class GridDir(CaseDir):
    def grids(self, u, v, **where):
        s, d = speed_and_direction(u, v)
        write_asc(os.path.join(self.dir, "s.asc"), s, **where)
        write_asc(os.path.join(self.dir, "d.asc"), d, **where)

    def linear_grids(self):
        x, y = np.meshgrid(centres(), centres())
        self.grids(*linear(x, y))

    def case(self, **changes):
        raw = changed(base_case(), wind__speed=None, wind__direction=None, wind__speed_grid=os.path.join(self.dir, "s.asc"),
                      wind__direction_grid=os.path.join(self.dir, "d.asc"))
        return changed(raw, **changes)

    def wind(self, raw):
        """(u, v) at wind.height on the parent's half-cell points, and the build's result."""
        result = self.build(raw)
        f = np.load(os.path.join(result.case_dir, wind_grid.DATA))
        return f * wind_grid.REFERENCE_SPEED / math.sqrt(2.0), result


class ReadTests(GridDir):
    def test_linear_wind(self):
        """At every point of the domain and of the parent's margin the wind is the linear one."""
        self.linear_grids()
        (u, v), _ = self.wind(self.case())
        self.assertEqual(u.shape, (25, 25))                      # 16 cells of 250 m and 4 points more on every side
        x = -3000.0 + 250.0 * np.arange(25)
        want = linear(*np.meshgrid(x, x))
        np.testing.assert_allclose(u, want[0], atol=1.0e-7)
        np.testing.assert_allclose(v, want[1], atol=1.0e-7)

    def test_direction_across_north(self):
        """350 and 10 degrees side by side: half-way the wind is from the north, never from the south."""
        d = np.where(np.arange(N) % 2 == 0, 350.0, 10.0) * np.ones((N, 1))
        write_asc(os.path.join(self.dir, "s.asc"), np.full((N, N), 8.0))
        write_asc(os.path.join(self.dir, "d.asc"), d)
        (u, v), result = self.wind(self.case())
        np.testing.assert_allclose(v[12, 4:21:2], -8.0 * math.cos(math.radians(10.0)), rtol=1.0e-7)
        np.testing.assert_allclose(u[12, 4:21:2], 0.0, atol=1.0e-7)       # x = -2000, -1500, ...: between two cells
        self.assertAlmostEqual(abs(u[12, 5]), 8.0 * math.sin(math.radians(10.0)), places=6)      # a cell's centre
        self.assertTrue(any("from 360 degrees" in n or "from 0 degrees" in n or "e-" in n for n in result.notes
                            if "vector mean" in n), result.notes)

    def test_units(self):
        """10 mph, km/h and knots in m/s."""
        self.grids(np.full((N, N), 10.0), np.zeros((N, N)))
        for units, want in (("mps", 10.0), ("mph", 4.4704), ("kph", 2.7777778), ("kts", 5.1444444)):
            (u, _), _ = self.wind(self.case(wind__grid_units=units, case__name=units))
            np.testing.assert_allclose(u, want, rtol=1.0e-7)
        self.grids(np.full((N, N), 200.0), np.zeros((N, N)))               # 89 m/s: the limit is in m/s
        (u, _), _ = self.wind(self.case(wind__grid_units="mph", case__name="fast"))
        np.testing.assert_allclose(u, 89.408, rtol=1.0e-7)

    def test_outer_half_cell(self):
        """A raster that ends at the domain's faces covers it; between the last centre and the face its value holds."""
        x, y = np.meshgrid(centres(-2000.0, 500.0, 8), centres(-2000.0, 500.0, 8))
        self.grids(*linear(x, y), x0=-2000.0, y0=-2000.0)
        (u, _), _ = self.wind(self.case())
        np.testing.assert_allclose(u[12, 4:6], linear(-1750.0, 0.0)[0], atol=1.0e-7)
        np.testing.assert_allclose(u[12, 6], linear(-1500.0, 0.0)[0], atol=1.0e-7)

    def test_margin(self):
        """Beyond a face: linear when the wind is, never of the other sign, never more than twice the face's value."""
        f = wind_grid.margin(np.array([[8.0, 7.0, 6.0, 5.0, 4.0, 3.0]] * 6))
        self.assertEqual(f.shape, (14, 14))
        np.testing.assert_allclose(f[3], [12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0, 0])
        calm = np.array([[0.0, 0.0, 4.0, 8.0, 8.0, 1.0]] * 6)
        np.testing.assert_allclose(wind_grid.margin(calm)[:, :4], 0.0)
        np.testing.assert_allclose(wind_grid.margin(-calm)[7, -4:], [0.0, 0.0, 0.0, -2.0])
        np.testing.assert_allclose(wind_grid.margin(calm.T), wind_grid.margin(calm).T)

    def test_net_flow(self):
        x, y = np.meshgrid(centres(), centres())
        self.grids(4.0 - 3.0e-3 * x, 1.0 - 2.0e-3 * y)                    # comes in through all four faces
        problems = self.refused(self.case())
        self.assertTrue(any("more air enters the domain than leaves it" in p and "by 5 m/s at 10 m" in p for p in problems),
                        problems)                                          # 5e-3 1/s over (4000 m)^2, through 16000 m of faces
        self.grids(-3.0e-3 * y - 2.0e-4 * x, 3.0e-3 * x)                  # a vortex that takes in 0.2 m/s
        result = self.build(self.case(case__name="b"))
        self.assertTrue(any("by about 0.2 m/s" in n for n in result.notes), result.notes)
        self.grids(6.0 - 1.0e-3 * x, 0.0 * y + 2.0)                       # 8 m/s in, 4 m/s out: 4 of 10 m/s is missing
        result = self.build(self.case(case__name="o"))
        self.assertTrue(any("outflow is 40 % less than their inflow" in n for n in result.notes), result.notes)

    def test_true_north(self):
        """A direction from true north on a projected grid: the vector towards true north from the projection itself."""
        lat, lon, zone = 40.0, -103.0, 13                        # 2 degrees east of the zone's meridian
        ex, ny = geo.latlon_to_utm(lat, lon, zone)[:2]
        write_asc(os.path.join(self.dir, "s.asc"), np.full((N, N), 8.0), x0=ex - 2500.0, y0=ny - 2500.0)
        write_asc(os.path.join(self.dir, "d.asc"), np.full((N, N), 200.0), x0=ex - 2500.0, y0=ny - 2500.0)
        dx, dy = (b - a for a, b in zip((ex, ny), geo.latlon_to_utm(lat + 1.0e-4, lon, zone)))
        north = np.array([dx, dy]) / math.hypot(dx, dy)
        east = np.array([north[1], -north[0]])
        a = math.radians(200.0)
        want = -8.0 * (math.sin(a) * east + math.cos(a) * north)
        place = dict(domain__center_lat_lon=[lat, lon])
        (u, v), _ = self.wind(self.case(wind__grid_north="true", **place))
        self.assertAlmostEqual(u[12, 12], want[0], places=5)
        self.assertAlmostEqual(v[12, 12], want[1], places=5)
        (u, v), _ = self.wind(self.case(case__name="g", **place))          # auto: grid north for a projected file
        self.assertAlmostEqual(u[12, 12], -8.0 * math.sin(a), places=6)
        self.assertAlmostEqual(v[12, 12], -8.0 * math.cos(a), places=6)

    def test_geographic(self):
        """A grid in degrees: speed is linear in the longitude and the latitude of each point; auto is true north."""
        lat, lon, zone = 40.0, -103.0, 13
        n, step = 12, 0.005
        lo_x, lo_y = lon - 6 * step, lat - 6 * step
        x, y = np.meshgrid(centres(lo_x, step, n), centres(lo_y, step, n))
        write_asc(os.path.join(self.dir, "s.asc"), 8.0 + 40.0 * (x - lon) + 20.0 * (y - lat), x0=lo_x, y0=lo_y, cell=step)
        write_asc(os.path.join(self.dir, "d.asc"), np.full((n, n), 200.0), x0=lo_x, y0=lo_y, cell=step)
        (u, v), _ = self.wind(self.case(domain__center_lat_lon=[lat, lon], wind__grid_coordinates="geographic"))
        ex, ny = geo.latlon_to_utm(lat, lon, zone)[:2]
        for j, i in ((12, 12), (5, 18), (19, 7)):
            la, lo = geo.utm_to_latlon(ex + 250.0 * (i - 12), ny + 250.0 * (j - 12), zone)[:2]
            self.assertAlmostEqual(math.hypot(u[j, i], v[j, i]), 8.0 + 40.0 * (lo - lon) + 20.0 * (la - lat), places=5)
        turn = (math.degrees(math.atan2(-u[12, 12], -v[12, 12])) - 200.0) % 360.0 - 360.0
        self.assertAlmostEqual(turn, -math.degrees(math.radians(2.0) * math.sin(math.radians(40.0))), places=2)

    def test_refused_grids(self):
        x, y = np.meshgrid(centres(), centres())
        u, v = linear(x, y)
        s, d = speed_and_direction(u, v)
        sp, dp = os.path.join(self.dir, "s.asc"), os.path.join(self.dir, "d.asc")

        def both(s2, d2, message, **changes):
            write_asc(sp, s2)
            write_asc(dp, d2)
            self.assertTrue(any(message in p for p in self.refused(self.case(**changes))), message)

        def put(a, value, j=5, i=5):
            b = a.copy()
            b[j, i] = value
            return b
        both(put(s, -9999.0), d, "wind.speed_grid = %s: 1 of the 100 cells in the domain have no data" % sp)
        both(s, put(d, -9999.0), "wind.direction_grid = %s: 1 of the 100 cells in the domain have no data" % dp)
        both(put(s, -1.0), d, "speed outside 0 to 150")
        both(put(s, 151.0), d, "speed outside 0 to 150")
        both(put(s, 400.0), d, "speed outside 0 to 150", wind__grid_units="mph")
        both(s, put(d, 361.0), "direction outside 0 to 360")
        both(s, put(d, -1.0), "direction outside 0 to 360")
        both(0.0 * s, d, "0 everywhere in the domain")
        both(s[:, :-1], d, "its cells are not those of wind.speed_grid")
        both(s[1:-1, 2:-1], d[1:-1, 2:-1], "does not cover the domain in x")
        both(s[1:, 1:], d[1:, 1:], "does not cover the domain", domain__half_width=[2400.0], mesh__cell_size=300.0)
        write_asc(sp, s)
        write_asc(dp, d, x0=-2400.0)
        self.assertTrue(any("its cells are not those" in p for p in self.refused(self.case())))

    def test_cells_beyond_the_domain_are_not_checked(self):
        x, y = np.meshgrid(centres(-4500.0, 500.0, 18), centres(-4500.0, 500.0, 18))
        s, d = speed_and_direction(*linear(x, y))
        s[0, 0], d[17, 17] = -9999.0, -9999.0
        write_asc(os.path.join(self.dir, "s.asc"), s, x0=-4500.0, y0=-4500.0)
        write_asc(os.path.join(self.dir, "d.asc"), d, x0=-4500.0, y0=-4500.0)
        (u, _), _ = self.wind(self.case())
        self.assertAlmostEqual(u[12, 20], linear(2000.0, 0.0)[0], places=6)


class RuleTests(GridDir):
    def test_keys_that_do_not_go_together(self):
        self.linear_grids()
        for change, message in (
                (dict(wind__direction_grid=None), "wind.direction_grid: required with wind.speed_grid"),
                (dict(wind__speed_grid=None), "wind.speed_grid: required with wind.direction_grid"),
                (dict(wind__speed=8.0), "wind.speed: not with wind.speed_grid"),
                (dict(wind__direction=270.0), "wind.direction: not with wind.speed_grid"),
                (dict(wind__directions=[0.0, 90.0]), "wind.directions: not with wind.speed_grid"),
                (dict(wind__height=None), "wind.height: required"),
                (dict(wind__profile="gryning"), "wind.profile = gryning: not with wind.speed_grid"),
                (dict(wind__drive="couette"), "wind.drive = couette: not with wind.speed_grid"),
                (dict(wind__upstream_roughness="auto"), "wind.upstream_roughness = auto: not with wind.speed_grid"),
                (dict(wind__side_faces="periodic"), "wind.side_faces has no effect with wind.speed_grid"),
                (dict(atmosphere__theta="frozen"), "atmosphere.theta = frozen: not with wind.speed_grid"),
                (dict(atmosphere__damping={"fields": ["w", "u"]}), "atmosphere.damping.fields: only w"),
                (dict(model__length_scale_cap=30.0), "model.length_scale_cap = 30: not with wind.speed_grid"),
                (dict(solver__grid_sequencing=True), "solver.grid_sequencing = true: not with wind.speed_grid"),
                (dict(surface__buildings={"file": "b.txt"}), "surface.buildings: not with wind.speed_grid"),
                (dict(steer_inputs={"turb.Cmu0": 0.5}), "steer_inputs.turb.Cmu0: not with wind.speed_grid"),
                (dict(steer_inputs={"bc.inflow_z0": 0.5}), "steer_inputs.bc.inflow_z0: has no effect with wind.speed_grid"),
                (dict(mesh__hierarchy_levels=2), "mesh.hierarchy_levels: not with wind.speed_grid"),
                (dict(wind__speed_grid="none.asc"), "none.asc: no such file"),
                (dict(wind__grid_north="true"), "domain.center_lat_lon")):
            problems = self.refused(self.case(**change))
            self.assertTrue(any(message in p for p in problems), "%s: %s" % (message, problems))
        for key in ("grid_units", "grid_coordinates", "grid_north"):
            value = {"grid_units": "mph", "grid_coordinates": "projected", "grid_north": "grid"}[key]
            problems = self.refused(changed(base_case(), **{"wind__" + key: value}))
            self.assertEqual(problems, ["wind.%s has no effect without wind.speed_grid and wind.direction_grid" % key])


class DeckTests(GridDir):
    def test_faces(self):
        """A face the wind leaves through everywhere is an outflow face; any other holds the grids' wind."""
        ones = np.ones((3, 3))
        self.assertEqual(wind_grid.lateral_faces(ones, ones), dict(xlo="nest", xhi="outflow", ylo="nest", yhi="outflow"))
        self.assertEqual(wind_grid.lateral_faces(-ones, -ones), dict(xlo="outflow", xhi="nest", ylo="outflow", yhi="nest"))
        self.assertEqual(wind_grid.lateral_faces(ones, 0.0 * ones), dict(xlo="nest", xhi="outflow", ylo="nest", yhi="nest"))
        self.assertEqual(wind_grid.lateral_faces(ones, 1.0e-15 * ones)["yhi"], "nest")      # round-off
        one = ones.copy()
        one[1, 2] = -0.1                                          # one point of xhi where the wind comes in
        self.assertEqual(wind_grid.lateral_faces(one, ones)["xhi"], "nest")

    def test_decks(self):
        self.linear_grids()
        result = self.build(self.case(), check=True)
        self.assertEqual((result.errors, result.warnings), (0, 0), result.findings)       # both decks pass the deck checker
        main = read_deck(os.path.join(result.case_dir, "inputs"))
        parent = read_deck(os.path.join(result.case_dir, "wind_grid", "inputs"))
        self.assertEqual([main["bc." + f] for f in wind_grid.FACES], [["nest"], ["outflow"], ["nest"], ["outflow"]])
        self.assertEqual(main["init.first_guess"], ["nest"])
        self.assertEqual(main["bc.nest_parent"], ["wind_grid/chk00000"])
        self.assertEqual([float(v) for v in parent["mesh.prob_lo"]], [-3000.0, -3000.0, 0.0])
        self.assertEqual([float(v) for v in parent["mesh.prob_hi"]], [3000.0, 3000.0, 1000.0])
        self.assertEqual(parent["mesh.n_cell"], ["12", "12", "16"])
        for key in ("mesh.dz0", "mesh.stretch_ratio", "bc.surface_z0"):
            self.assertEqual(main[key], parent[key], key)
        ustar = float(parent["bc.inflow_ustar"][0])               # 10 m/s at 10 m from the south-west
        self.assertAlmostEqual(ustar / 0.41 * math.log(10.03 / 0.03), 10.0, places=10)
        self.assertEqual(float(parent["bc.inflow_direction"][0]), 45.0)
        self.assertEqual(parent["steady.stage"], ["none"])
        self.assertEqual(parent["init.projection"], ["0"])
        result = self.build(self.case(mesh__cell_size=62.5, case__name="fine"))       # with one wind: 4 levels, sequencing
        self.assertIn(" 1 hierarchy level", result.summary)
        self.assertNotIn("grid sequencing on", result.summary)

    def test_power_law(self):
        self.linear_grids()
        result = self.build(self.case(wind__profile="power_law", wind__power_law_exponent=0.2, wind__height=20.0), check=True)
        self.assertEqual((result.errors, result.warnings), (0, 0), result.findings)
        parent = read_deck(os.path.join(result.case_dir, "wind_grid", "inputs"))
        got = [float(parent["bc.inflow_" + k][0]) for k in ("speed", "zref", "alpha")]
        self.assertEqual(got, [10.0, 20.0, 0.2])

    def test_no_solve_opens_the_faces(self):
        self.linear_grids()
        _, result = self.wind(self.case(steer_inputs={"steady.stage": "none"}))
        main = read_deck(os.path.join(result.case_dir, "inputs"))
        self.assertEqual([main["bc." + f] for f in wind_grid.FACES], [["outflow"]] * 4)

    def test_patch_takes_the_run_checkpoint(self):
        self.linear_grids()
        result = self.build(self.case(nests=[{"name": "a", "center": [0.0, 0.0], "half_width": 500.0}]))
        main = read_deck(os.path.join(result.case_dir, "inputs"))
        self.assertNotEqual(main.get("io.write_checkpoint"), ["0"])
        self.assertTrue(os.path.isfile(os.path.join(result.case_dir, "nest_a", "inputs")))

    @unittest.skipIf(sys.platform == "win32", "run.sh is a bash script")
    def test_run_script(self):
        self.linear_grids()
        result = self.build(self.case())
        path = os.path.join(result.case_dir, "run.sh")
        self.assertEqual(subprocess.run(["bash", "-n", path]).returncode, 0)
        with open(path, encoding="utf-8") as handle:
            text = handle.read()
        order = [text.index(s) for s in ("rm -rf wind_grid/chk00000", "( cd wind_grid && ", '${PYTHON:-python3} "$TOOL" --fill-wind .',
                                         '$MPI "$STEER" inputs "$@"')]
        self.assertEqual(order, sorted(order))
        self.assertIn("decks_and_args inputs wind_grid/inputs .steer_case_data", text)
        with open(os.path.join(result.case_dir, ".steer_case_data"), encoding="utf-8") as handle:
            self.assertIn("wind_grid.npy", handle.read())          # other grids: the run is not skipped


def write_checkpoint(chk, nx, ny, nz):
    """A parent checkpoint of ones (w: 5) in two boxes along x with one ghost cell; the ghosts hold 1 too."""
    os.makedirs(chk)
    with open(os.path.join(chk, "Header"), "w", encoding="utf-8") as out:
        out.write("steer checkpoint\nn_cell %d %d %d\n" % (nx, ny, nz))
    half = nx // 2
    for name, (ex, ey, ez) in (("u", (1, 0, 0)), ("v", (0, 1, 0)), ("w", (0, 0, 1)), ("tke", (0, 0, 0))):
        write_multifab(chk, name, [((x0 - 1, -1, -1), np.full((1, nz + ez + 2, ny + ey + 2, half + ex + 2),
                                                              5.0 if name == "w" else 1.0)) for x0 in (0, half)])


class FillTests(GridDir):
    def filled(self):
        self.linear_grids()
        result = self.build(self.case())
        chk = os.path.join(result.case_dir, "wind_grid", "chk00000")
        write_checkpoint(chk, 12, 12, 3)
        return result, chk

    def check_filled(self, chk):
        scale = math.sqrt(2.0) / 10.0

        def at(x, y):
            u, v = linear(x, y)
            return u * scale, v * scale
        for name, ox, oy, extent in (("u", 0.0, 0.5, (12, 11)), ("v", 0.5, 0.0, (11, 12)), ("tke", 0.5, 0.5, (11, 11))):
            seen = set()
            for lo, hi, a in fabs(chk, name):
                for j in range(lo[1], hi[1] + 1):
                    for i in range(lo[0], hi[0] + 1):
                        inside = 0 <= i <= extent[0] and 0 <= j <= extent[1]
                        fu, fv = at(-3000.0 + 500.0 * (i + ox), -3000.0 + 500.0 * (j + oy))
                        want = {"u": fu, "v": fv, "tke": 0.5 * (fu ** 2 + fv ** 2)}[name] if inside else 1.0
                        np.testing.assert_allclose(a[0, :, j - lo[1], i - lo[0]], want, rtol=1.0e-7, atol=1.0e-8,
                                                   err_msg="%s %d %d" % (name, i, j))
                        seen.add((i, j))
            self.assertIn(extent, seen)
        for _, _, a in fabs(chk, "w"):
            self.assertEqual(float(np.abs(a).max()), 0.0)

    def test_columns(self):
        result, chk = self.filled()
        wind_grid.fill(result.case_dir)
        self.check_filled(chk)
        with open(os.path.join(chk, "Level_0", "u_H"), encoding="utf-8") as handle:     # STEER's record of the parent
            text = handle.read()
        with open(os.path.join(result.case_dir, wind_grid.DATA), "rb") as handle:
            self.assertIn("wind grids %s\n" % hashlib.sha256(handle.read()).hexdigest(), text)
        with self.assertRaisesRegex(CaseError, "already"):         # a second scaling would square the factors
            wind_grid.fill(result.case_dir)
        self.check_filled(chk)

    def test_command_line(self):
        result, chk = self.filled()
        tool = os.path.join(os.path.dirname(os.path.abspath(__file__)), "make_steer_case.py")
        for want in (0, 2):
            ran = subprocess.run([sys.executable, tool, "--fill-wind", result.case_dir], capture_output=True, text=True)
            self.assertEqual(ran.returncode, want, ran.stderr)
        self.assertIn("already", ran.stderr)
        self.check_filled(chk)
        ran = subprocess.run([sys.executable, tool, "--fill-wind", result.case_dir, "--quiet"], capture_output=True, text=True)
        self.assertNotEqual(ran.returncode, 0)

    def test_another_mesh(self):
        result, chk = self.filled()
        with open(os.path.join(chk, "Header"), "w", encoding="utf-8") as out:
            out.write("n_cell 14 12 3\n")
        with self.assertRaisesRegex(CaseError, "another mesh"):
            wind_grid.fill(result.case_dir)
        os.remove(os.path.join(chk, "Header"))
        with self.assertRaisesRegex(CaseError, "cannot read"):
            wind_grid.fill(result.case_dir)

    def test_the_window_runs_the_same_steps(self):
        self.linear_grids()
        result = self.build(self.case())
        chk = os.path.join(result.case_dir, "wind_grid", "chk00000")
        write_checkpoint(chk, 14, 14, 3)                           # of an earlier run
        steps = runplan.steps(result.case_dir, result.runs)
        first = next(steps)
        self.assertEqual((first.cwd, first.args), (os.path.join(result.case_dir, "wind_grid"), ["inputs"]))
        self.assertFalse(os.path.exists(chk))
        write_checkpoint(chk, 12, 12, 3)                           # what steer writes in this step
        second = next(steps)
        self.assertEqual(second.cwd, result.case_dir)
        self.check_filled(chk)


if __name__ == "__main__":
    unittest.main()
