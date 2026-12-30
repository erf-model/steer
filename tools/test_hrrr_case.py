"""tools/make_hrrr_case.py on an HRRR cut-out, a checkpoint and a plotfile made here: no network and no STEER.

The cut-out is on HRRR's own Lambert grid (sphere of 6371229 m, one standard parallel 38.5 N, central meridian 97.5 W),
projected here in closed form, so the directions the tool must find are known independently of its own formulas."""
import contextlib
import io
import json
import math
import os
import signal
import stat
import sys
import tempfile
import types
import unittest
from unittest import mock

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import make_hrrr_case  # noqa: E402
from steer_case import CaseError, dem, geo, hrrr, hrrr_case  # noqa: E402
from steer_case.deck import read_deck  # noqa: E402

LAT, LON = 39.0, -104.0            # 6.5 degrees west of HRRR's central meridian, 1 degree east of its UTM zone's
RADIUS, CONE = 6371229.0, math.sin(math.radians(38.5))
HEIGHTS = np.array([10.0, 40.0, 120.0, 400.0, 1000.0, 2500.0, 6000.0, 12000.0])


def lambert(lat, lon):
    """HRRR's grid coordinates (m) of latitude and longitude."""
    t = lambda p: np.tan(np.pi / 4 + np.radians(p) / 2)
    f = math.cos(math.radians(38.5)) * t(38.5) ** CONE / CONE
    r = RADIUS * f / t(lat) ** CONE
    a = CONE * np.radians(lon + 97.5)
    return r * np.sin(a), -r * np.cos(a)


def from_lambert(x, y):
    f = math.cos(math.radians(38.5)) * np.tan(np.pi / 4 + math.radians(38.5) / 2) ** CONE / CONE
    r = np.hypot(x, y)
    lat = np.degrees(2 * np.arctan((RADIUS * f / r) ** (1 / CONE)) - np.pi / 2)
    return lat, -97.5 + np.degrees(np.arctan2(x, -y)) / CONE


def cut_out(n=19, **change):
    """An HRRR cut-out of (2n + 1)^2 points: 10 m/s along the grid's x at every height over flat ground at 1500 m."""
    x0, y0 = lambert(LAT, LON)
    s = 3000.0 * np.arange(-n, n + 1)
    gx, gy = np.meshgrid(x0 + s, y0 + s)
    lat, lon = from_lambert(gx, gy)
    shape = (HEIGHTS.size,) + lat.shape
    full = lambda v: np.full(shape, float(v))
    flat = lambda v: np.full(lat.shape, float(v))
    ground = change.pop("ground", flat(1500.0))
    z = HEIGHTS[:, None, None] + ground
    tv = 290.0 * (1 + 0.61 * float(np.mean(change.get("nat_q", 0.0))))
    d = dict(lat=lat, lon=lon, nat_u=full(10), nat_v=full(0), nat_w=full(0), nat_gh=z, nat_t=full(290),
             nat_pres=8.5e4 * np.exp(-9.81 * (z - 1500.0) / (287.04 * tv)), nat_q=full(0), nat_tke=full(0.5),
             nat_clwmr=full(0), sfc_orog=ground, sfc_fsr=flat(0.1), sfc_fricv=flat(0.4), sfc_blh=flat(900),
             sfc_ishf=flat(200), sfc_slhtf=flat(0), sfc_t2m=flat(290), sfc_sh2=flat(0), sfc_tskin=flat(292),
             sfc_u10=flat(8), sfc_v10=flat(0))
    d.update(change)
    d.setdefault("sfc_sp", d["nat_pres"][0] * math.exp(9.81 * HEIGHTS[0] / (287.04 * tv)))
    return d


def write_multifab(folder, name, boxes):
    """A VisMF of doubles: boxes = [(lo, array [ncomp, nz, ny, nx])], ghosts included in the array."""
    level = os.path.join(folder, "Level_0")
    os.makedirs(level, exist_ok=True)
    lines, offset = [], 0
    with open(os.path.join(level, name + "_D_00000"), "wb") as f:
        for lo, a in boxes:
            hi = [lo[i] + a.shape[3 - i] - 1 for i in range(3)]
            head = ("FAB ((8, (64 11 52 0 1 12 0 1023)),(8, (8 7 6 5 4 3 2 1)))((%d,%d,%d) (%d,%d,%d) (0,0,0)) %d\n"
                    % (*lo, *hi, a.shape[0])).encode()
            lines.append("FabOnDisk: %s_D_00000 %d" % (name, offset))
            f.write(head)
            f.write(np.ascontiguousarray(a, dtype="<f8").tobytes())
            offset += len(head) + a.size * 8
    with open(os.path.join(level, name + "_H"), "w") as f:
        f.write("1\n1\n1\n(0,0,0)\n%d\n%s\n" % (len(lines), "\n".join(lines)))


def quiet(work, *args, **kw):
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        result = work(*args, **kw)
    return result, out.getvalue()


class Folder(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = tmp.name

    def npz(self, **change):
        path = os.path.join(self.dir, "cut.npz")
        np.savez(path, **cut_out(**change))
        return path

    def fields(self, **change):
        return hrrr.Hrrr(self.npz(**change), LAT, LON)


class FieldTests(Folder):
    def grid_axis(self):
        """The direction of the grid's x axis in UTM at the centre, from two points 2 km apart."""
        x0, y0 = lambert(LAT, LON)
        ends = [geo.latlon_to_utm(*from_lambert(x0 + s, y0), 13, False)[:2] for s in (-1000.0, 1000.0)]
        return math.atan2(ends[1][1] - ends[0][1], ends[1][0] - ends[0][0])

    def test_winds_turn_from_the_grid_to_utm(self):
        a = self.grid_axis()
        self.assertGreater(abs(math.degrees(a)), 3.0)          # the test's site does turn the wind
        for wind, angle in ((dict(), a), (dict(nat_u=cut_out()["nat_v"], nat_v=cut_out()["nat_u"]), a + math.pi / 2)):
            hr = self.fields(**wind)
            at = lambda name: float(hr.at(name, np.zeros((1, 1)), np.zeros((1, 1)), np.full((1, 1, 1), 400.0))[0, 0, 0])
            self.assertAlmostEqual(at("u"), 10 * math.cos(angle), delta=0.005)
            self.assertAlmostEqual(at("v"), 10 * math.sin(angle), delta=0.005)

    def test_points_are_placed_in_the_case_frame(self):
        hr = self.fields()
        k = np.argmin(np.hypot(hr.x, hr.y))
        self.assertLess(math.hypot(hr.x[k], hr.y[k]), 0.01)
        self.assertGreater(hr.x.max(), 50000.0)
        self.assertGreater(np.corrcoef(hr.y, cut_out()["lat"].ravel())[0, 1], 0.99)
        # a value that differs at every point is found again at its own place
        tke = np.random.default_rng(1).random(cut_out()["lat"].shape)
        hr = self.fields(nat_tke=1 + tke + 0 * cut_out()["nat_u"])
        c = 15 * 39 + 25
        got = hr.at("tke", np.full((1, 1), hr.x[c]), np.full((1, 1), hr.y[c]), np.full((1, 1, 1), 400.0))[0, 0, 0]
        self.assertAlmostEqual(got, 1 + tke.ravel()[c], places=6)

    def test_profiles(self):
        speed = HEIGHTS[:, None, None] * 0.01 + np.zeros_like(cut_out()["nat_u"])
        hr = self.fields(nat_u=speed, nat_w=np.full_like(speed, -2.0), nat_q=np.full_like(speed, 0.01),
                         nat_tke=np.zeros_like(speed))
        at = lambda name, h: hr.tab[name][0, int(round(h / hrrr.DH))]
        wind = lambda h: math.hypot(at("u", h), at("v", h))
        self.assertAlmostEqual(wind(80.0), 0.8)                # linear between levels, by height above ground
        self.assertAlmostEqual(wind(4.0), 0.1 * math.log(4 / 0.1) / math.log(10 / 0.1))   # the log law below 10 m
        self.assertAlmostEqual(wind(0.0), 0.0, places=5)
        tv = 290 * 1.0061
        p = 8.5e4 * math.exp(-9.81 * 10 / (287.04 * tv))
        w = 2.0 * 287.04 * tv / (p * 9.81)                     # w = -omega / (rho g): sinking pressure is rising air
        self.assertAlmostEqual(at("w", 10.0), w)
        self.assertAlmostEqual(at("w", 4.0), 0.4 * w)
        self.assertAlmostEqual(at("theta", 10.0), tv * (1e5 / p) ** 0.2857)
        self.assertEqual(at("tke", 10.0), 1e-4)
        u, v = (hr.at(n, np.zeros((1, 1)), np.zeros((1, 1)), np.full((1, 1, 1), 81.0))[0, 0, 0] for n in ("u", "v"))
        self.assertAlmostEqual(math.hypot(u, v), 0.81, places=5)       # between two entries of the 2 m table

    def test_height_is_above_each_columns_ground(self):
        ground = 1500.0 + 300.0 * np.random.default_rng(1).random(cut_out()["lat"].shape)
        hr = self.fields(ground=ground, nat_u=HEIGHTS[:, None, None] * 0.01 + np.zeros((1,) + ground.shape))
        np.testing.assert_allclose(np.hypot(hr.tab["u"], hr.tab["v"])[:, 200], 4.0)

    def test_heights_come_from_the_pressures(self):
        """HRRR's own height field is some metres off its pressures. It must not move the levels, and an atmosphere at
        rest over hills must feel no force."""
        c = cut_out()
        ground = 1500.0 + 300.0 * np.random.default_rng(1).random(c["lat"].shape)
        hr = self.fields(ground=ground, nat_gh=HEIGHTS[:, None, None] * 1.25 + ground)
        np.testing.assert_allclose(hr.h, np.broadcast_to(HEIGHTS[:, None], hr.h.shape), rtol=1e-9)
        hr.pressure_force()
        low = hr.hg <= 2500.0                                   # the highest levels have no neighbour to compare with
        self.assertLess(max(np.abs(hr.tab[f][:, low]).max() for f in ("pgx", "pgy")), 1e-9)

    def test_mean_theta_is_at_constant_altitude(self):
        """An isothermal atmosphere: theta depends on the altitude only, whatever the ground."""
        ground = 1500.0 + 300.0 * np.random.default_rng(1).random(cut_out()["lat"].shape)
        hr = self.fields(ground=ground)
        lowest = ground.ravel()[(np.abs(hr.x) <= 12500) & (np.abs(hr.y) <= 12500)].min()
        theta = lambda z: 290 * (1e5 / 8.5e4) ** 0.2857 * math.exp(0.2857 * 9.81 * (z - 1500) / (287.04 * 290))
        got = hr.mean_theta(12500.0, 1400.0, [0, 200, 420, 1000])
        for value, z in zip(got, (lowest, max(1600, lowest), 1820, 2400)):
            self.assertAlmostEqual(value, theta(z), delta=0.15)

    def test_heat_flux(self):
        """200 W/m2 sensible, 100 latent, 290 K, 850 hPa, q 0.01: by hand."""
        c = cut_out()
        hr = self.fields(sfc_slhtf=c["sfc_slhtf"] + 100, sfc_sh2=c["sfc_sh2"] + 0.01)
        rho = 8.5e4 / (287.04 * 290 * 1.0061)
        self.assertAlmostEqual(rho, 1.01493, places=5)
        theta = 290 * (1e5 / 84979.8) ** 0.2857 * 1.0061       # at 2 m, 20.0 Pa below the surface pressure
        expected = 200 / (rho * 1004.6) * (1e5 / 8.5e4) ** 0.2857 * 1.0061 + 0.61 * theta * 100 / (rho * 2.5e6)
        np.testing.assert_allclose(hr.heat_flux(), expected, rtol=1e-5)

    def test_pressure_force(self):
        """An isothermal atmosphere whose ln p falls with the grid's x: the force is R T times the slope, along x, at
        every height, and a sloping ground must not add to it."""
        slope = 1.0e-7                                          # 1/m
        c = cut_out()
        s = 3000.0 * np.arange(-19, 20)
        for ground in (c["sfc_orog"], c["sfc_orog"] + 0.01 * s[None, :]):
            z = HEIGHTS[:, None, None] + ground
            hr = self.fields(ground=ground, nat_pres=8.5e4 * np.exp(-9.81 * z / (287.04 * 290.0) - slope * s))
            hr.pressure_force()
            fx, fy = (float(hr.at(name, np.zeros((1, 1)), np.zeros((1, 1)), np.full((1, 1, 1), 300.0))[0, 0, 0])
                      for name in ("pgx", "pgy"))
            # ln p is linear in z only through its levels, so continued values are exact here
            self.assertAlmostEqual(math.hypot(fx, fy) / (287.04 * 290 * slope), 1.0, delta=2e-3)
            self.assertAlmostEqual(math.atan2(fy, fx), self.grid_axis(), delta=2e-3)

    def test_a_missing_field_is_named(self):
        c = cut_out()
        del c["nat_tke"]
        path = os.path.join(self.dir, "short.npz")
        np.savez(path, **c)
        with self.assertRaisesRegex(CaseError, "nat_tke"):
            hrrr.Hrrr(path, LAT, LON)

    def test_a_point_outside_is_refused(self):
        with self.assertRaisesRegex(CaseError, "outside the HRRR cut-out"):
            self.fields().at("u", np.full((1, 1), 9e4), np.zeros((1, 1)), np.full((1, 1, 1), 10.0))


class FetchTests(Folder):
    def herbie(self, n=30, west=0.0):
        """A stand-in for the herbie module that serves two products from cut_out, on a (2n + 1)^2 grid."""
        c = cut_out(n)
        calls = []

        class Herbie:
            def __init__(self, cycle, model, product, fxx, save_dir, verbose):
                calls.append((cycle, model, product, fxx))
                self.product = product

            def xarray(self, search, remove_grib):
                calls.append(search)
                value = lambda a: types.SimpleNamespace(values=a)

                class Set(dict):
                    data_vars = property(lambda s: list(s))
                    latitude, longitude = value(c["lat"]), value(c["lon"] % 360.0)

                names = [k for k in c if k.startswith(self.product + "_")]
                short = lambda k: "t" if k == "sfc_tskin" else k[4:]     # cfgrib's name of TMP:surface
                return [Set({short(k): value(c[k]) for k in names[::2]}),
                        Set({short(k): value(c[k]) for k in names[1::2]})]

        return types.SimpleNamespace(Herbie=Herbie), calls, c

    def test_the_cut_out(self):
        module, calls, c = self.herbie()
        path = os.path.join(self.dir, "got.npz")
        with mock.patch.dict(sys.modules, herbie=module, cfgrib=types.ModuleType("cfgrib")):
            hrrr.fetch("2024-02-27 20:00", 1, LAT, LON, path, self.dir)
        self.assertEqual(calls[::2], [("2024-02-27 20:00", "hrrr", p, 1) for p in ("nat", "sfc")])
        lines = (":TMP:surface:1 hour fcst", ":TMP:2 m above ground:1 hour fcst", ":PRES:surface:1 hour fcst",
                 ":HGT:surface:1 hour fcst", ":SHTFL:surface:1 hour fcst", ":HPBL:surface:1 hour fcst")
        for line in lines:                                       # the lines of HRRR's index the surface search takes
            self.assertRegex(line, calls[3])
        for line in (":TMP:500 mb:1 hour fcst", ":TMP:1 hybrid level:1 hour fcst", ":DPT:2 m above ground:"):
            self.assertNotRegex(line, calls[3])
        got = np.load(path)
        self.assertEqual(set(got.files), set(c))
        np.testing.assert_array_equal(got["nat_gh"], c["nat_gh"][:, 11:-11, 11:-11])   # 19 points to each side of 61
        np.testing.assert_allclose(got["lon"], c["lon"][11:-11, 11:-11])

    def test_a_download_without_a_field(self):
        module, calls, c = self.herbie()
        del c["sfc_tskin"]
        path = os.path.join(self.dir, "got.npz")
        with mock.patch.dict(sys.modules, herbie=module, cfgrib=types.ModuleType("cfgrib")), \
                self.assertRaisesRegex(CaseError, "has no sfc_tskin"):
            hrrr.fetch("2024-02-27 20:00", 1, LAT, LON, path, self.dir)
        self.assertFalse(os.path.exists(path))

    def test_too_near_the_edge(self):
        module = self.herbie(n=18)[0]
        with mock.patch.dict(sys.modules, herbie=module, cfgrib=types.ModuleType("cfgrib")), \
                self.assertRaisesRegex(CaseError, "57 km from its edge"):
            hrrr.fetch("2024-02-27 20:00", 1, LAT, LON, os.path.join(self.dir, "got.npz"), self.dir)

    def test_without_herbie(self):
        with mock.patch.dict(sys.modules, herbie=None), self.assertRaisesRegex(CaseError, "pip install herbie-data"):
            hrrr.fetch("2024-02-27 20:00", 1, LAT, LON, os.path.join(self.dir, "got.npz"), self.dir)


class CaseTests(Folder):
    """The whole command on a made-up terrain: a 300 m ridge on a plain at 1600 m."""

    def download(self, box, out, cache, sea_floor, date):
        south, north, west, east = box
        n, m, d = 160, 200, (north - south) / 159
        with open(out, "w") as f:
            f.write("ncols %d\nnrows %d\nxllcorner %.8f\nyllcorner %.8f\ncellsize %.10f\nNODATA_value -9999\n"
                    % (int((east - west) / d) + 2, n + 1, west, south, d))
            lon = west + d * (np.arange(int((east - west) / d) + 2) + 0.5)
            row = " ".join("%.2f" % v for v in 1603.0 + 300.0 * np.exp(-((lon - LON) / 0.03) ** 2))
            f.write((row + "\n") * (n + 1))

    def command(self, *args):
        with mock.patch.object(dem, "download", self.download):
            return quiet(make_hrrr_case.main, [str(a) for a in args])

    def make(self, *args, name="case", **change):
        out = os.path.join(self.dir, name)
        text = self.command("--lat", LAT, "--lon", LON, "--valid", "2024-02-27 21:00", "--out", out, "--hrrr",
                            self.npz(**change), *args)[1]
        return out, text

    def test_the_decks(self):
        out, text = self.make()
        p0, p1, patch = (read_deck(os.path.join(out, n, "inputs")) for n in ("p0", "p1", "patch"))

        def one(deck, key):
            return " ".join(str(v) for v in deck[key]) if isinstance(deck[key], (list, tuple)) else str(deck[key])

        for deck, cells, half in ((p0, 56, 28000), (p1, 100, 25000), (patch, 200, 12500)):
            # 303 m above the 1600 m level: 3303 m; 43 layers of 10 m growing by 1.08 reach 3295.8 m, 44 are enough
            self.assertEqual(one(deck, "mesh.n_cell"), "%d %d 44" % (cells, cells))
            self.assertEqual(one(deck, "mesh.prob_lo"), "-%d. -%d. 0." % (half, half))
            self.assertEqual(one(deck, "mesh.prob_hi"), "%d. %d. 3569.50" % (half, half))
            self.assertEqual(one(deck, "bc.rayleigh_zdamp"), "2498.65")
        self.assertEqual(one(p1, "bc.nest_parent"), "../p0/chk00000")
        want = {"bc.nest_parent": "../p1/chk00000", "bc.nest_ratio": "4", "init.first_guess": "nest",
                "simplec.theta": "frozen_buoyant", "turb.realizability": "0.309",
                "bc.rayleigh_height": "above_ground", "bc.rayleigh_dampcoef": "0.2", "forcing.coriolis": "1",
                "bc.surface_stability": "heat_flux", "bc.rayleigh_reference": "parent",
                "bc.rayleigh_fields": "u v w tke", "bc.rayleigh_parent_w": "zero",
                "bc.rayleigh_zi_file": "../hrrr_zi_hold.xyq", "turb.convective": "zi_balance",
                "turb.convective_zi_file": "../hrrr_zi.xyq", "turb.long_tail_length": "150.",
                "bc.surface_heat_flux_file": "../hrrr_flux.xyq", "bc.surface_z0_file": "../hrrr_z0.xyq",
                "forcing.latitude": "39.0", "bc.surface_heat_flux": "0.2042", "forcing.theta0": "305.",
                "steady.max_iterations": "4000"}
        self.assertEqual({k: one(patch, k) for k in want}, want)
        self.assertNotIn("forcing.pressure_gradient_file", patch)
        # theta of the isothermal cut-out at the 1600 m level, 100 m above HRRR's ground, and 3000 m higher
        z, th = (np.array([float(v) for v in patch["bc." + k]]) for k in ("theta_profile_z", "theta_profile"))
        for height in (0.0, 3000.0):
            want = 290 * (1e5 / 8.5e4) ** 0.2857 * math.exp(0.2857 * 9.81 * (height + 100) / (287.04 * 290))
            self.assertAlmostEqual(th[z == height][0], want, delta=0.5)
        self.assertGreaterEqual(z[-1], 3569.5)
        self.assertNotIn("WARNING", text)
        for name, value in (("zi", 900.0), ("z0", 0.1), ("flux", 0.2042)):
            a = np.loadtxt(os.path.join(out, "hrrr_%s.xyq" % name))
            self.assertEqual(a.shape, (39 * 39, 3))
            np.testing.assert_allclose(a[:, 2], value, atol=6e-5)
        self.assertRegex(open(os.path.join(out, "run.sh")).read(), r'(?s)PYTHON:-.*--case .* --run "\$@"\n$')
        self.assertEqual(json.load(open(os.path.join(out, "case.json")))["cycle"], "2024-02-27 20:00")

    def test_every_key_is_one_steer_reads(self):
        """Each deck key is in Tests/inputs_reference, which CTest keeps equal to what the solver reads."""
        root = os.path.dirname(os.path.dirname(os.path.abspath(make_hrrr_case.__file__)))
        reference = open(os.path.join(root, "Tests", "inputs_reference"), encoding="utf-8").read()
        night = self.make(name="night", sfc_ishf=cut_out()["sfc_ishf"] - 260)[0]
        self.assertIn("bc.surface_temperature_file", read_deck(os.path.join(night, "patch", "inputs")))
        for out, names in ((self.make()[0], ("p0", "p1", "patch")), (night, ("patch",))):
            for name in names:
                for key in read_deck(os.path.join(out, name, "inputs")):
                    self.assertRegex(reference, r"(?m)^\W*%s\b" % key.replace(".", r"\."), key)

    def test_a_deep_boundary_layer(self):
        """zi = 2900 m over 303 m of relief: a top above 4653 m, and nothing held below 2900 m."""
        out = self.make(sfc_blh=cut_out()["sfc_blh"] + 2000)[0]
        patch = read_deck(os.path.join(out, "patch", "inputs"))
        self.assertGreater(float(patch["mesh.prob_hi"][2]), 4653.0)
        self.assertGreaterEqual(float(patch["bc.rayleigh_zdamp"][0]), 2900.0)

    def test_files_of_a_set_up_that_stopped(self):
        """They are used again for the same request only."""
        out = os.path.join(self.dir, "x")
        args = ["--lat", LAT, "--lon", LON, "--out", out, "--valid"]
        fetched = []

        def fetch(cycle, lead, lat, lon, path, grib):
            fetched.append(cycle)
            np.savez(path, **cut_out())

        def no_network(*a, **kw):
            raise CaseError("no network")

        with mock.patch.object(hrrr, "fetch", fetch):
            with mock.patch.object(self, "download", no_network), self.assertRaisesRegex(CaseError, "no network"):
                self.command(*args, "2024-02-27 21:00")
            with self.assertRaisesRegex(CaseError, "another place or hour"):
                self.command(*args, "2024-07-01 12:00")
            self.command(*args, "2024-02-27 21:00")
        self.assertEqual(fetched, ["2024-02-27 20:00"])

    def test_options(self):
        out = self.make("--pressure-gradient", "--long-tail", "30", "--max-iterations", "7", "--lead", "3")[0]
        text = open(os.path.join(out, "patch", "inputs")).read()
        self.assertRegex(text, r"forcing.pressure_gradient_file\s*= ../hrrr_force.bin\n")
        self.assertRegex(text, r"simplec.theta\s*= frozen\n")       # the force contains what the buoyancy gives
        self.assertRegex(text, r"long_tail_length\s*= 30\.\n")
        self.assertRegex(text, r"max_iterations\s*= 7\n")
        self.assertEqual(json.load(open(os.path.join(out, "case.json")))["cycle"], "2024-02-27 18:00")

    def test_the_hold_floor(self):
        """The hold starts at HRRR's boundary-layer height and no lower than the floor; the convection closure
        keeps HRRR's own height. Numbers by hand: heights of 40, 250 and 900 m with a floor of 300 m."""
        np.testing.assert_array_equal(hrrr_case.hold_height(np.array([40.0, 250.0, 300.0, 900.0]), 300.0),
                                      [300.0, 300.0, 300.0, 900.0])
        c = cut_out()
        blh = np.full_like(c["sfc_blh"], 900.0)
        blh[:, : blh.shape[1] // 2] = 40.0                     # a shallow layer over the western half
        out, text = self.make(name="floor", sfc_blh=blh)
        zi = np.loadtxt(os.path.join(out, "hrrr_zi.xyq"))
        held = np.loadtxt(os.path.join(out, "hrrr_zi_hold.xyq"))
        np.testing.assert_array_equal(zi[:, :2], held[:, :2])
        self.assertEqual(sorted(set(zi[:, 2])), [40.0, 900.0])
        self.assertEqual(sorted(set(held[:, 2])), [300.0, 900.0])
        np.testing.assert_array_equal(held[:, 2], np.maximum(zi[:, 2], 300.0))
        deck = open(os.path.join(out, "patch", "inputs")).read()
        self.assertRegex(deck, r"bc.rayleigh_zi_file\s*= ../hrrr_zi_hold.xyq\n")
        self.assertRegex(deck, r"turb.convective_zi_file\s*= ../hrrr_zi.xyq\n")
        self.assertIn("no lower than 300 m above ground", deck)
        self.assertRegex(text, r"the hold starts at 300 m above ground.* at 45 % of HRRR's points")
        self.assertEqual(json.load(open(os.path.join(out, "case.json")))["hold_floor"], 300.0)
        # another floor, and none: the deck of before the option, HRRR's height everywhere
        out, text = self.make("--hold-floor", "120", name="floor120", sfc_blh=blh)
        self.assertEqual(sorted(set(np.loadtxt(os.path.join(out, "hrrr_zi_hold.xyq"))[:, 2])), [120.0, 900.0])
        out, text = self.make("--hold-floor", "2000", name="floor2000", sfc_blh=blh)   # the largest floor
        self.assertEqual(set(np.loadtxt(os.path.join(out, "hrrr_zi_hold.xyq"))[:, 2]), {2000.0})
        out, text = self.make("--hold-floor", "0", name="nofloor", sfc_blh=blh)
        self.assertFalse(os.path.exists(os.path.join(out, "hrrr_zi_hold.xyq")))
        deck = open(os.path.join(out, "patch", "inputs")).read()
        self.assertRegex(deck, r"bc.rayleigh_zi_file\s*= ../hrrr_zi.xyq\n")
        self.assertNotIn("no lower than", deck)
        self.assertNotIn("the hold starts at", text)

    def test_the_ground_of_a_stable_hour(self):
        """An hour whose ground cools takes HRRR's ground temperature; other hours, and --stable-surface heat_flux,
        the heat flux. theta_s by hand: 280 K and 285 K at the cut-out's surface pressure with 0.01 kg/kg of vapour."""
        c = cut_out()
        skin = np.full_like(c["sfc_tskin"], 280.0)
        skin[:, : skin.shape[1] // 2] = 285.0
        night = dict(sfc_ishf=c["sfc_ishf"] - 260, sfc_tskin=skin, sfc_sh2=np.full_like(skin, 0.01))
        np.testing.assert_allclose(c["sfc_sp"], 8.5e4)
        out, text = self.make(name="stable", **night)
        theta_s = np.loadtxt(os.path.join(out, "hrrr_thetas.xyq"))
        np.testing.assert_array_equal(theta_s[:, :2], np.loadtxt(os.path.join(out, "hrrr_flux.xyq"))[:, :2])
        factor = (1.0e5 / 8.5e4) ** 0.2857 * 1.0061             # 1.04753 * 1.0061
        self.assertEqual(sorted(set(theta_s[:, 2])), [round(280.0 * factor, 4), round(285.0 * factor, 4)])
        self.assertAlmostEqual(theta_s[:, 2].min(), 295.097, delta=0.005)   # 280 * 1.05392
        west, east = theta_s[theta_s[:, 0] < -6000.0, 2], theta_s[theta_s[:, 0] > 6000.0, 2]
        self.assertEqual((set(west), set(east)), ({round(285.0 * factor, 4)}, {round(280.0 * factor, 4)}))
        deck = open(os.path.join(out, "patch", "inputs")).read()
        for key, value in (("bc.surface_stability", "surface_temperature"),
                           ("bc.surface_temperature_file", "../hrrr_thetas.xyq"),
                           ("bc.surface_stable_functions", "qnse"), ("bc.surface_ustar_min", "1.e-4"),
                           ("bc.surface_heat_flux_file", "../hrrr_flux.xyq")):
            self.assertRegex(deck, rf"(?m)^{key}\s*= {value}$")
        self.assertNotRegex(deck, r"(?m)^bc.surface_heat_flux\s*=")
        self.assertIn("the surface layer takes the ground's temperature from HRRR", text)
        self.assertNotIn("WARNING: the ground cools", text)
        info = json.load(open(os.path.join(out, "case.json")))
        self.assertEqual((info["stable_surface"], info["surface"]), ("temperature", "surface_temperature"))
        # the flux form of before the option
        out, text = self.make("--stable-surface", "heat_flux", name="flux", **night)
        deck = open(os.path.join(out, "patch", "inputs")).read()
        self.assertRegex(deck, r"(?m)^bc.surface_stability\s*= heat_flux$")
        self.assertRegex(deck, r"(?m)^bc.surface_heat_flux\s*= -0\.\d+$")
        for word in ("surface_temperature", "qnse", "ustar_min"):
            self.assertNotIn(word, deck)
        self.assertFalse(os.path.exists(os.path.join(out, "hrrr_thetas.xyq")))
        self.assertEqual(json.load(open(os.path.join(out, "case.json")))["surface"], "heat_flux")
        # a daytime hour keeps the flux whatever the ground's temperature
        out, text = self.make(name="day", sfc_tskin=skin)
        self.assertRegex(open(os.path.join(out, "patch", "inputs")).read(), r"(?m)^bc.surface_stability\s*= heat_flux$")
        self.assertFalse(os.path.exists(os.path.join(out, "hrrr_thetas.xyq")))
        self.assertNotIn("the ground cools", text)
        # a cut-out of before the download kept the ground's temperature
        old = cut_out(sfc_ishf=c["sfc_ishf"] - 260)
        del old["sfc_tskin"]
        path = os.path.join(self.dir, "old.npz")
        np.savez(path, **old)
        args = ["--lat", LAT, "--lon", LON, "--valid", "2024-02-27 21:00", "--hrrr", path, "--out"]
        with self.assertRaisesRegex(CaseError, "has no ground temperature.*--stable-surface heat_flux"):
            self.command(*args, os.path.join(self.dir, "oldnight"))
        self.assertIn("WARNING: the ground cools",
                      self.command(*args, os.path.join(self.dir, "oldflux"), "--stable-surface", "heat_flux")[1])

    def test_warnings(self):
        c = cut_out()
        cloud = c["nat_clwmr"].copy()
        cloud[4] = 1e-4
        self.assertIn("WARNING: the ground cools", self.make("--stable-surface", "heat_flux", name="night",
                                                             sfc_ishf=c["sfc_ishf"] - 260)[1])
        self.assertIn("cloud water", self.make(name="cloud", nat_clwmr=cloud)[1])
        cloud[4], cloud[7] = 0.0, 1e-4                          # cloud at 12 km does not matter
        self.assertNotIn("cloud water", self.make(name="cirrus", nat_clwmr=cloud)[1])

    def test_refusals(self):
        npz, out = self.npz(), os.path.join(self.dir, "x")
        full = {"--lat": LAT, "--lon": LON, "--valid": "2024-02-27 21:00", "--out": out, "--hrrr": npz}
        for change, words in (({"--lat": None}, "missing --lat"), ({"--lon": 104.0}, "the longitude is negative"),
                              ({"--valid": "2024-02-27"}, "--valid = '2024-02-27'"),
                              ({"--valid": "2024-02-27 21:30"}, "whole hours"), ({"--lead": 0}, "--lead = 0"),
                              ({"--long-tail": -1}, "--long-tail"), ({"--long-tail": "nan"}, "--long-tail"),
                              ({"--hold-floor": -1}, "--hold-floor"), ({"--hold-floor": "nan"}, "--hold-floor"),
                              ({"--stable-surface": "skin"}, "--stable-surface = skin"),
                              ({"--hold-floor": 2001}, "--hold-floor"), ({"--hold-floor": 250.5}, "--hold-floor"),
                              ({"--ranks": 2}, "are for --run"), ({"--compare": ""}, "--compare needs a case"),
                              ({"--max-iterations": 0}, "--max-iterations"),
                              ({"--hrrr": "/no/file"}, "--hrrr: no file"),
                              ({"--grib-dir": "g"}, "leave out --grib-dir"),
                              ({"--lat": LAT + 0.4}, "does not reach 30 km"),
                              ({"--case": self.dir}, "leave out --lat")):
            args = [str(v) for kv in {**full, **change}.items() if kv[1] is not None for v in kv if v != ""]
            with self.assertRaises(CaseError) as caught:
                self.command(*args)
            self.assertIn(words, str(caught.exception))
        self.make(name="twice")
        with self.assertRaisesRegex(CaseError, "already holds a case"):
            self.make(name="twice")
        for args, words in ((["--long-tail", 30, "--run"], "leave out --long-tail"), ([], "say what to do"),
                            (["--hold-floor", 30, "--run"], "leave out --hold-floor"),
                            (["--stable-surface", "heat_flux", "--run"], "leave out --stable-surface")):
            with self.assertRaisesRegex(CaseError, words):
                self.command("--case", self.dir, *args)
        with open(npz, "wb") as f:
            f.write(b"PK half a file")
        with self.assertRaisesRegex(CaseError, "not a readable HRRR cut-out"):
            hrrr.Hrrr(npz, LAT, LON)
        with self.assertRaisesRegex(CaseError, "has no case.json"):
            self.command("--case", self.dir, "--compare")


class ParentTests(Folder):
    def test_hrrr_is_written_into_the_checkpoint(self):
        """A 4 x 3 x 5 mesh in two boxes with one ghost cell, over a ground that rises eastward: every valid point must
        get HRRR at its own place and height above that ground, and p' must be left alone."""
        os.makedirs(os.path.join(self.dir, "p0", "chk00000"))
        chk = os.path.join(self.dir, "p0", "chk00000")
        nx, ny, nz, dx, dz = 4, 3, 5, 5000.0, 100.0
        with open(os.path.join(chk, "Header"), "w") as f:
            f.write("n_cell %d %d %d\nprob_lo %s %s %s\nprob_hi %s %s %s\n" % (
                nx, ny, nz, *(float(v).hex() for v in (-10000, -7500, 0, 10000, 7500, 500))))
        ghosts = 1
        types_ = {"z_phys_nd": (1, 1, 1), "u": (1, 0, 0), "v": (0, 1, 0), "w": (0, 0, 1), "theta": (0, 0, 0),
                  "tke": (0, 0, 0), "p": (0, 0, 0)}
        ground = lambda i: 50.0 * i
        for name, t in types_.items():
            boxes = []
            for first, last in ((0, 1), (2, 3)):
                n = (nz + t[2] + 2 * ghosts, ny + t[1] + 2 * ghosts, last - first + 1 + t[0] + 2 * ghosts)
                a = np.full((1,) + n, -777.0)
                if name == "z_phys_nd":
                    k, _, i = np.meshgrid(*(np.arange(m) - ghosts for m in n), indexing="ij")
                    a[0] = dz * k + ground(i + first)
                boxes.append(((first - ghosts, -ghosts, -ghosts), a))
            write_multifab(chk, name, boxes)
        # the wind grows with height and eastward; HRRR's w is constant above its first level
        c = cut_out()
        x = 3000.0 * np.arange(-19, 20)
        np.savez(os.path.join(self.dir, "hrrr.npz"), **cut_out(
            nat_u=0.01 * HEIGHTS[:, None, None] + 1e-4 * x + 0 * c["nat_u"], nat_w=c["nat_w"] - 2.0,
            nat_tke=0.001 * HEIGHTS[:, None, None] + 0 * c["nat_u"]))
        hrrr.fill_parent(self.dir, dict(lat=LAT, lon=LON, top=500.0))
        hr = hrrr.Hrrr(os.path.join(self.dir, "hrrr.npz"), LAT, LON)
        for name, t in types_.items():
            if name == "z_phys_nd":
                continue
            for lo, hi, a in hrrr.fabs(chk, name):
                for k in range(nz + t[2]):
                    for j in range(ny + t[1]):
                        for i in range(max(0, lo[0] + ghosts), hi[0] - ghosts + 1):
                            got = a[0, k - lo[2], j - lo[1], i - lo[0]]
                            if name == "p":
                                self.assertEqual(got, -777.0)
                                continue
                            px = -10000 + dx * (i + (0 if t[0] else 0.5))
                            py = -7500 + dx * (j + (0 if t[1] else 0.5))
                            height = dz * (k + (0 if t[2] else 0.5))      # above the ground under the point
                            want = 0.0 if name == "w" and k == 0 else float(
                                hr.at(name, np.array([[px]]), np.array([[py]]), np.array([[[height]]]))[0, 0, 0])
                            self.assertAlmostEqual(got, want, places=9, msg="%s %s" % (name, (i, j, k)))
                self.assertEqual(a[0, 0, 0, 0], -777.0)                    # ghosts are not written

    def test_single_precision(self):
        """A field of 4-byte reals is read and written as such; another byte order is refused."""
        values = np.arange(8.0).reshape(1, 2, 2, 2)
        write_multifab(self.dir, "u", [((0, 0, 0), values)])
        path = os.path.join(self.dir, "Level_0", "u_D_00000")
        with open(path, "rb") as f:
            head = f.readline()
        single = head.replace(b"((8, (64 11 52 0 1 12 0 1023)),(8, (8 7 6 5 4 3 2 1)))",
                              b"((4, (32 8 23 0 1 9 0 127)),(4, (4 3 2 1)))")
        self.assertNotEqual(single, head)
        with open(path, "wb") as f:
            f.write(single + values.astype("<f4").tobytes())
        (_, _, a), = hrrr.fabs(self.dir, "u", "r+")
        np.testing.assert_array_equal(a, values)
        a[0, 1, 1, 1] = 70.0
        a.flush()
        self.assertEqual(list(hrrr.fabs(self.dir, "u"))[0][2][0, 1, 1, 1], 70.0)
        with open(path, "wb") as f:
            f.write(head.replace(b"8 7 6 5 4 3 2 1", b"1 2 3 4 5 6 7 8") + values.astype(">f8").tobytes())
        with self.assertRaisesRegex(CaseError, "little-endian"):
            list(hrrr.fabs(self.dir, "u"))


LOG_LAW = lambda h: 5.0 * np.log(h / 0.1) / math.log(100.0)          # 5 m/s at 10 m over z0 = 0.1 m


def write_plotfile(path, n=80, factor=1.0):
    """A patch plotfile in two boxes: factor times the log law at each cell's height; the ground rises eastward."""
    dz = 10.0 * 1.08 ** np.arange(20)
    centre = np.cumsum(dz) - 0.5 * dz
    X, Y = hrrr_case.centres(n)
    z = centre[:, None, None] + 0.02 * (X + 12500.0)
    h3 = np.broadcast_to(centre[:, None, None], z.shape)
    a = np.array([0.6 * factor * LOG_LAW(h3), -0.8 * factor * LOG_LAW(h3), z])
    os.makedirs(path)
    with open(os.path.join(path, "Header"), "w") as f:
        f.write("HyperCLaw-V1.1\n3\nu\nv\nz\n")
    write_multifab(path, "Cell", [((0, 0, 0), a[:, :, :, :n // 2]), ((n // 2, 0, 0), a[:, :, :, n // 2:])])
    return h3


class CompareTests(Folder):
    def case(self, factor):
        npz = os.path.join(self.dir, "hrrr.npz")
        np.savez(npz, **cut_out(nat_u=LOG_LAW(HEIGHTS)[:, None, None] + 0 * cut_out()["nat_u"],
                                sfc_u10=np.full(cut_out()["lat"].shape, 5.0)))
        write_plotfile(os.path.join(self.dir, "patch", "plt00171"), factor=factor)
        with open(os.path.join(self.dir, "patch", "log.txt"), "w") as f:
            f.write("steer: nest faces: every nest face's outward velocity changed by 4.101e-01 m/s\n"
                    "steer: steady after 171 iterations (171 over the run)\n")
        # an older result under the name AMReX gives it, and an earlier output
        for old in ("plt00171.old.0012345", "plt00020"):
            os.makedirs(os.path.join(self.dir, "patch", old))
        info = dict(lat=LAT, lon=LON, top=457.0, valid="2024-02-27 21:00")
        return info, quiet(hrrr_case.compare, self.dir, info)[1]

    def test_a_patch_equal_to_hrrr(self):
        text = self.case(1.0)[1]
        self.assertIn("steady after 171 iterations", text)
        self.assertIn("p1 none, patch +0.41", text)
        self.assertIn("bias +0.00, rms 0.00, more than 1 m/s apart in 0 %", text)
        rows = [r.split() for r in text.split("\n") if r.startswith("  ")]
        self.assertEqual([r[0] for r in rows], ["10", "30", "60", "100", "150", "250", "400"])
        for r in rows:
            self.assertAlmostEqual(float(r[1]), LOG_LAW(float(r[0])), delta=0.0051)
            if float(r[0]) in HEIGHTS:                          # between its levels HRRR is linear, not a log law
                self.assertEqual((r[1], r[3]), (r[2], "0.00"))

    def test_a_patch_a_third_faster(self):
        text = self.case(4 / 3)[1]
        self.assertRegex(text, r"10 m wind: STEER 6\.67, HRRR 5\.00 m/s; bias \+1\.67, rms 1\.67, "
                               r"more than 1 m/s apart in 100 %, 2 m/s in 0 %")
        self.assertEqual(open(os.path.join(self.dir, "compare.txt")).read(), text)

    def test_the_force_file(self):
        """The header, the order (x fastest, then y, then height; F_x first) and the value held below 200 m."""
        npz = os.path.join(self.dir, "hrrr.npz")
        s = 3000.0 * np.arange(-19, 20)
        z = HEIGHTS[:, None, None] + 1500.0
        # a slope of ln p that grows eastward, and air that is colder in the east, so that the force grows with height
        np.savez(npz, **cut_out(nat_t=290 - 5e-5 * s + 0 * cut_out()["nat_t"],
                                nat_pres=8.5e4 * np.exp(-9.81 * z / (287.04 * 290.0) - 1e-12 * s ** 2 - 1e-7 * s
                                                        + 2e-7 * s[:, None])))
        h3 = write_plotfile(os.path.join(self.dir, "heights", "plt00001"), n=20)
        hrrr_case.write_force(self.dir, dict(lat=LAT, lon=LON, top=457.0))
        raw = open(os.path.join(self.dir, "hrrr_force.bin"), "rb").read()
        self.assertEqual(np.frombuffer(raw[:12], "<i4").tolist(), [20, 20, 20])
        f = np.frombuffer(raw[12:], "<f8").reshape(2, 20, 20, 20)
        hr = hrrr.Hrrr(npz, LAT, LON)
        hr.pressure_force()
        X, Y = hrrr_case.centres(20)
        for i, name in enumerate(("pgx", "pgy")):
            np.testing.assert_allclose(f[i], hr.at(name, X, Y, np.maximum(h3, 200.0)), rtol=1e-9)
        self.assertGreater(f[0, 0, 0, -1], f[0, 0, 0, 0])      # the force along x grows eastward
        self.assertLess(f[1].max(), 0.0)
        np.testing.assert_array_equal(f[:, 0], f[:, 5])                     # 5 m and 68 m: both below 200 m
        self.assertGreater(np.abs(f[0, -1] - f[0, 0]).min(), 1e-5)


@unittest.skipIf(os.name == "nt", "the run step is for Linux and macOS")
class RunTests(Folder):
    """The run step with a stand-in for mpiexec that records its calls and prints the log it is told to."""

    def setUp(self):
        super().setUp()
        for sub in ("p0", "p1", "patch"):
            os.makedirs(os.path.join(self.dir, sub))
            with open(os.path.join(self.dir, sub, "inputs"), "w") as f:
                f.write("steady.max_iterations       = 4000\nio.write_checkpoint         = 1\n"
                        "forcing.pressure_gradient_file= ../hrrr_force.bin\n")
            open(os.path.join(self.dir, sub, "terrain.xyz"), "w").close()
        bin_dir = os.path.join(self.dir, "bin")
        os.makedirs(bin_dir)
        with open(os.path.join(bin_dir, "mpiexec"), "w") as f:
            f.write('#!/bin/sh\necho "$(basename "$PWD") $*" >> ../calls.txt\n'
                    '[ -f say.sh ] && exec sh ./say.sh\nexit 0\n')
        os.chmod(os.path.join(bin_dir, "mpiexec"), stat.S_IRWXU)
        for patch in (mock.patch.dict(os.environ, PATH=bin_dir + os.pathsep + os.environ["PATH"]),
                      mock.patch.object(hrrr_case, "POLL", 0.05),
                      mock.patch.object(hrrr, "fill_parent", lambda *a: self.log("fill")),
                      mock.patch.object(hrrr_case, "write_force", lambda *a: self.log("force"))):
            patch.start()
            self.addCleanup(patch.stop)

    def log(self, word):
        with open(os.path.join(self.dir, "calls.txt"), "a") as f:
            f.write(word + "\n")

    def calls(self):
        path = os.path.join(self.dir, "calls.txt")
        text = open(path).read().split("\n")[:-1] if os.path.exists(path) else []
        if text:
            os.remove(path)
        return text

    def say(self, sub, script):
        with open(os.path.join(self.dir, sub, "say.sh"), "w") as f:
            f.write(script)

    def run_case(self, force=True):
        a = types.SimpleNamespace(ranks=3, steer="/x/steer")
        return quiet(hrrr_case.run, self.dir, dict(pressure_gradient=force), a)[1]

    def test_the_order_and_what_is_left(self):
        line = "%s -n 3 /x/steer inputs"
        self.say("patch", "echo 'steer: steady after 12 iterations'\n")
        self.assertIn("patch: steady after 12 iterations", self.run_case())
        self.assertEqual(self.calls(), [line % "p0", "fill", line % "p1", line % "heights", "force", line % "patch"])
        heights = open(os.path.join(self.dir, "heights", "inputs")).read()
        self.assertEqual(heights, "steady.max_iterations       = 1\nio.write_checkpoint         = 0\n")
        self.run_case()
        self.assertEqual(self.calls(), [])                      # everything is present
        with open(os.path.join(self.dir, "patch", "inputs"), "a") as f:
            f.write("turb.long_tail_length = 30.\n")
        os.makedirs(os.path.join(self.dir, "patch", "plt00005"))
        self.run_case()                                         # an edited patch is run again, with its force
        self.assertEqual(self.calls(), [line % "heights", "force", line % "patch"])
        os.remove(os.path.join(self.dir, "p1.done"))            # what follows a step that was run is run again
        self.run_case()
        self.assertEqual(self.calls(), [line % "p1", line % "heights", "force", line % "patch"])
        self.assertFalse(os.path.exists(os.path.join(self.dir, "patch", "plt00005")))   # an unfinished run's

    def test_a_killed_tool_takes_the_solver_with_it(self):
        def not_caught(*_):
            raise AssertionError("the signal was not caught")

        self.addCleanup(signal.signal, signal.SIGTERM, signal.signal(signal.SIGTERM, not_caught))
        self.say("p0", "echo $$ > ../pid\nkill -TERM $PPID\nexec sleep 30\n")
        with self.assertRaises(SystemExit):
            self.run_case()
        with self.assertRaises(ProcessLookupError):
            os.kill(int(open(os.path.join(self.dir, "pid")).read()), 0)

    def test_one_run_at_a_time(self):
        import fcntl
        with open(os.path.join(self.dir, "run.lock"), "w") as f:
            fcntl.flock(f, fcntl.LOCK_EX)
            with self.assertRaisesRegex(CaseError, "is being run already"):
                self.run_case()
        self.assertEqual(self.calls(), [])

    def test_without_the_force(self):
        self.run_case(force=False)
        self.assertNotIn("force", self.calls())

    def test_a_failed_parent_stops_and_is_run_again(self):
        self.say("p1", "echo 'amrex::Abort::0::bc.nest_parent !!!'\nexit 6\n")
        with self.assertRaisesRegex(CaseError, "p1 failed: amrex::Abort::0::bc.nest_parent"):
            self.run_case()
        self.assertEqual(len(self.calls()), 3)
        os.remove(os.path.join(self.dir, "p1", "say.sh"))
        self.run_case()
        self.assertEqual(self.calls()[0].split()[0], "p1")

    def rows(self, residual, last):
        """A log of 2000 iterations whose residuals follow residual(n)."""
        with open(os.path.join(self.dir, "patch", "rows.txt"), "w") as f:
            for n in range(10, 2001, 10):
                r = residual(n)
                f.write("  %d  1.6e+01  lusgs  %.3e  %.3e  %.3e  1e-3  0.0  1e-7  %.3e\n" % (n, r, r / 2, r / 3, last))

    def test_a_stalled_patch_is_stopped(self):
        self.rows(lambda n: 1e-3, 2e-3)
        self.say("patch", "cat rows.txt\nexec sleep 20\n")
        with self.assertRaisesRegex(CaseError, "the patch did not finish"):
            self.run_case()
        self.assertFalse(os.path.exists(os.path.join(self.dir, "patch.done")))

    def test_a_converging_or_converged_patch_is_not_stopped(self):
        for residual, last in ((lambda n: 10 ** (-n / 800), 2e-3), (lambda n: 1e-3, 9e-5)):
            self.rows(residual, last)
            self.say("patch", "cat rows.txt\nsleep 0.5\necho 'steer: not steady after 2000 iterations'\n")
            text = self.run_case()
            self.assertIn("patch: not steady after 2000 iterations", text)
            self.assertIn("WARNING: the patch is not steady", text)
            os.remove(os.path.join(self.dir, "patch.done"))


if __name__ == "__main__":
    unittest.main()
