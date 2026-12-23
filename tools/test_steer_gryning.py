"""wind.profile = gryning (tools/steer_case/gryning.py): the formulas against numerical integrals of the paper's wind
gradients and values read from its tables and figures, the solve for u*, and the decks and tables written."""
import math
import os
import unittest

import numpy as np

from test_steer_case import CaseDir, base_case, changed

from steer_case import CaseError, gryning

ZI, M, Z0 = 500.0, 150.0, 0.03


def integral(inv_L, z, n=8000):
    """kappa/u* times the integral of dU/dz from the ground, Simpson in ln z: Eq. 7 (neutral), Eq. 14 (stable) and Eq. 18
    less its term III and term I's z/zi part (unstable: what Eq. 21 keeps), with z + z0 in the log part."""
    def gradient(s):
        if inv_L > 0.0:
            return 1.0 / (s + Z0) + 5.0 * inv_L * (1.0 - s / ZI) + (1.0 - s / ZI) / M
        phi = (1.0 - 12.0 * s * inv_L) ** (-1.0 / 3.0)
        return 1.0 / (s + Z0) + (phi - 1.0) / s + (1.0 - s / ZI) / M
    a, b = math.log(1.0e-9), math.log(z)
    h = (b - a) / n
    return h / 3.0 * sum((1 if i in (0, n) else 4 if i % 2 else 2) * gradient(math.exp(a + i * h)) * math.exp(a + i * h)
                         for i in range(n + 1))


class ProfileTests(unittest.TestCase):
    def test_shape_is_the_integral_of_the_gradient(self):
        for length in (None, 28.0, 108.0, 323.0, -275.0, -142.0, -71.0):
            inv_L = 0.0 if length is None else 1.0 / length
            prof = gryning.Profile(0.4, Z0, ZI, 1.0 / M, inv_L)
            for z in (2.0, 10.0, 80.0, 250.0, 499.0):
                self.assertAlmostEqual(prof.shape(z), integral(inv_L, z), delta=1.0e-6, msg="L %s, z %g" % (length, z))

    def test_limits(self):
        log = gryning.Profile(0.4, Z0, ZI)
        self.assertEqual(log.speed(0.0), 0.0)
        self.assertAlmostEqual(log.speed(100.0), 0.4 / 0.41 * math.log(100.03 / 0.03), places=12)    # the log law
        prof = gryning.Profile(0.4, Z0, ZI, 1.0 / M)
        self.assertEqual(prof.speed(900.0), prof.speed(ZI))
        for sign in (1.0, -1.0):                                        # both branches meet the neutral one
            near = gryning.Profile(0.4, Z0, ZI, 1.0 / M, sign * 1.0e-9)
            self.assertAlmostEqual(near.speed(400.0), prof.speed(400.0), delta=1.0e-5)

    def test_turbulence_follows_the_stress(self):
        prof = gryning.Profile(0.4, Z0, ZI, 1.0 / M)
        self.assertAlmostEqual(prof.tke(0.0), (0.4 / 0.5562) ** 2, places=12)
        self.assertAlmostEqual(prof.tke(0.5 * ZI), 0.25 * prof.tke(0.0), places=12)
        self.assertEqual(prof.tke(2.0 * ZI, 1.0e-6), 1.0e-6)

    def test_hovsore_curves(self):
        """u/u* read from the curves of the paper's Figs. 4 and 7 (to about 1), with z0, L, M of its Table 3, zi of
        Table 2 and kappa = 0.4. The stable constant is a choice: 4 would pass here too, 6 would not."""
        for z0, zi, middle, length, z, value in ((0.014, 320.0, 150.0, None, 160.0, 25.5), (0.018, 500.0, None, -71.0, 160.0, 18.3),
                                                 (0.008, 200.0, 250.0, 108.0, 40.0, 25.2)):
            prof = gryning.Profile(1.0, z0, zi, 1.0 / middle if middle else 0.0, 1.0 / length if length else 0.0, kappa=0.4)
            self.assertAlmostEqual(prof.speed(z), value, delta=1.0)

    def test_middle_length_of_equation_31(self):
        """By hand: u* = 0.4, f = 1e-4, z0 = 0.04: ln(1e5) = 11.5129, 55 - 23.0259 = 31.9741, M = 4000/31.9741 = 125.101 m;
        L = 400 m gives y = 10, a factor exp(1/4)."""
        self.assertAlmostEqual(1.0 / gryning.inverse_middle_length(0.4, 0.04, 1.0e-4, 0.0), 125.101, delta=1.0e-2)
        for f, length in ((1.0e-4, 400.0), (-1.0e-4, -400.0)):
            self.assertAlmostEqual(1.0 / gryning.inverse_middle_length(0.4, 0.04, f, 1.0 / length), 125.101 * math.exp(0.25),
                                   delta=2.0e-2)


class SolveTests(unittest.TestCase):
    def test_reference_wind_over_a_sweep(self):
        count = 0
        for speed in (3.0, 8.0, 20.0):
            for height in (10.0, 80.0):
                for z0 in (0.0002, 0.03, 0.8):
                    for f in (3.0e-5, -1.0e-4, 1.4e-4):
                        for length in (None, 10.0, 100.0, 1000.0, -50.0, -300.0):
                            prof = gryning.solve(speed, height, z0, zi=600.0, obukhov=length, f=f)
                            self.assertAlmostEqual(prof.speed(height), speed, delta=1.0e-9 * speed)
                            self.assertAlmostEqual(prof.inv_M, gryning.inverse_middle_length(prof.ustar, z0, f, prof.inv_L))
                            count += 1
        self.assertEqual(count, 324)

    def test_auto_height(self):
        prof = gryning.solve(8.0, 10.0, Z0, f=-1.0e-4)
        self.assertAlmostEqual(prof.zi, 0.1 * prof.ustar / 1.0e-4, places=9)

    def test_heat_flux_gives_the_obukhov_length(self):
        for flux in (0.1, -0.02):
            prof = gryning.solve(8.0, 10.0, Z0, zi=600.0, middle="none", heat_flux=flux, theta0=290.0)
            self.assertAlmostEqual(prof.speed(10.0), 8.0, delta=1.0e-8)
            self.assertAlmostEqual(1.0 / prof.inv_L, -prof.ustar ** 3 * 290.0 / (0.41 * 9.81 * flux), delta=1.0e-6)

    def test_the_windy_branch_of_a_cooled_surface(self):
        """2.5 m/s at 10 m, q = -0.0015 K m/s: u* solves (u*/kappa)(ln(10.03/0.03) + 50/L (1 - 1/120)), L ~ u*^3, twice;
        the larger is within 15 % of the neutral 0.176 m/s."""
        prof = gryning.solve(2.5, 10.0, Z0, zi=600.0, middle="none", heat_flux=-0.0015)
        neutral = 0.41 * 2.5 / math.log(10.03 / 0.03)
        self.assertLess(prof.ustar, neutral)
        self.assertGreater(prof.ustar, 0.85 * neutral)

    def test_solutions_at_the_edges_of_the_range_are_found(self):
        """Made from u* and L just inside the range, closer to its edge than one step of the scan."""
        for ustar, length in ((0.3, -50.05), (0.45, -51.0), (0.2, 10.02)):
            made = gryning.Profile(ustar, Z0, 600.0, 1.0 / M, 1.0 / length)
            flux = -ustar ** 3 * 300.0 / (0.41 * 9.81 * length)
            prof = gryning.solve(made.speed(10.0), 10.0, Z0, 600.0, M, heat_flux=flux)
            if length < 0.0:
                self.assertAlmostEqual(prof.ustar, ustar, places=8)
            else:                                     # the windy branch: never the smaller u*
                self.assertGreaterEqual(prof.ustar, ustar - 1.0e-9)
        edge = gryning.solve(5.025, 10.0, Z0, zi=None, middle=M, f=0.1 * 0.352 / 10.0)       # zi just above 10 m
        self.assertGreater(edge.zi, 10.0)

    def test_the_refusal_names_the_limit(self):
        for args, keys, text in (((80.0, 10.0, 5.0, 600.0, M), {}, "friction velocity between"),
                                 ((8.0, 10.0, 1.0e-5, 600.0), {"f": 2.0e-8}, "wind.middle_length"),
                                 ((8.0, 10.0, Z0, None, M), {"f": 1.0}, "wind.boundary_layer_height above")):
            with self.assertRaises(CaseError) as caught:
                gryning.solve(*args, **keys)
            self.assertIn(text, str(caught.exception))
        self.assertNotIn("surface_heat_flux", str(caught.exception))

    def test_no_solution_is_refused(self):
        with self.assertRaises(CaseError) as caught:
            gryning.solve(2.0, 10.0, Z0, zi=600.0, middle="none", heat_flux=-0.05)
        self.assertIn("atmosphere.surface_heat_flux", str(caught.exception))
        with self.assertRaises(CaseError):                 # u* near 0.24 m/s: L near -14 m, outside the data's range
            gryning.solve(3.0, 10.0, Z0, zi=600.0, middle="none", heat_flux=0.08)


def gryning_case(**changes):
    keys = {"wind__profile": "gryning", "wind__boundary_layer_height": 600.0, "wind__middle_length": 150.0}
    keys.update(changes)
    return changed(base_case(), **keys)


SOUNDING = {"heights": [0.0, 300.0, 1100.0], "theta": [300.0, 303.0, 305.4]}


class CaseTests(CaseDir):
    def test_refusals_name_their_keys(self):
        frozen = {"atmosphere__theta": "frozen", "atmosphere__sounding": SOUNDING}
        cases = [
            (changed(base_case(), wind__boundary_layer_height=500.0), "wind.boundary_layer_height has no effect"),
            (changed(base_case(), wind__obukhov_length=100.0), "wind.obukhov_length has no effect"),
            (changed(base_case(), wind__middle_length="none"), "wind.middle_length has no effect"),
            (changed(base_case(), wind__profile="gryning"), "wind.boundary_layer_height and wind.middle_length = auto: needs"),
            (gryning_case(wind__middle_length="auto"), "wind.middle_length = auto: needs atmosphere.latitude"),
            (gryning_case(wind__middle_length="auto", atmosphere__latitude=4.9), "at least 5 degrees from the equator"),
            (gryning_case(atmosphere__latitude=45.0), "atmosphere.latitude has no effect"),
            (gryning_case(wind__boundary_layer_height=5.0), "must be above wind.height"),
            (gryning_case(wind__obukhov_length=5.0, **frozen), "wind.obukhov_length = 5"),
            (gryning_case(wind__obukhov_length=-20.0, **frozen), "wind.obukhov_length = -20"),
            (gryning_case(wind__obukhov_length=0.0, **frozen), "wind.obukhov_length = 0"),
            (gryning_case(wind__obukhov_length=-100.0, **frozen), "use atmosphere.theta = surface_flux for unstable air"),
            (gryning_case(wind__obukhov_length=100.0, atmosphere__theta="frozen",
                          atmosphere__sounding={"heights": [0.0, 300.0, 1100.0], "theta": [303.0, 300.0, 305.4]}),
             "atmosphere.theta must rise from the ground"),
            (gryning_case(steer_inputs={"turb.Cmu0": 0.4}), "steer_inputs.turb.Cmu0: not with wind.profile = gryning"),
            (gryning_case(atmosphere__theta="surface_flux", atmosphere__surface_heat_flux=0.1,
                          steer_inputs={"bc.surface_heat_flux": -0.02}), "steer_inputs.bc.surface_heat_flux: not with"),
            (gryning_case(wind__obukhov_length=100.0), "wind.obukhov_length needs atmosphere.theta = frozen"),
            (gryning_case(wind__obukhov_length=100.0, atmosphere__theta="surface_flux", atmosphere__surface_heat_flux=-0.01),
             "atmosphere.surface_heat_flux sets the Obukhov length"),
            (gryning_case(wind__speed=None), "wind.speed: required with wind.profile = gryning"),
            (gryning_case(wind__drive="couette"), "wind.drive = couette needs wind.profile = log_law"),
            (gryning_case(wind__drive="geostrophic_inflow", atmosphere__latitude=45.0), "wind.profile = gryning: not with wind.drive"),
        ]
        for raw, text in cases:
            problems = self.refused(raw)
            self.assertTrue(any(text in p for p in problems), "expected '%s' in %s" % (text, problems))

    def table(self, folder):
        with open(os.path.join(folder, "gryning_table.dat"), encoding="utf-8") as handle:
            return [[float(v) for v in line.split()] for line in handle if not line.startswith("#")]

    def test_deck_and_table(self):
        raw = gryning_case(wind__direction=225.0)
        deck, _ = self.deck(raw)
        self.assertEqual(deck["bc.inflow_profile"], ["file"])
        self.assertEqual(deck["bc.inflow_file"], ["gryning_table.dat"])
        self.assertNotIn("bc.inflow_direction", deck)
        self.assertNotIn("bc.inflow_ustar", deck)
        result = self.build(raw, overwrite=True, check=True)
        self.assertEqual((result.errors, result.warnings), (0, 0))
        rows = self.table(result.case_dir)
        self.assertEqual((rows[0][0], rows[0][1], rows[-1][0]), (0.0, 0.0, 1000.0))
        self.assertIn(600.0, [r[0] for r in rows])
        self.assertTrue(all(b[0] > a[0] for a, b in zip(rows, rows[1:])))
        z0 = raw["surface"]["roughness"]
        height, speed = raw["wind"]["height"], raw["wind"]["speed"]
        prof = gryning.solve(speed, height, z0, 600.0, 150.0)
        for z, u, v, theta, k in rows:
            self.assertAlmostEqual(u, prof.speed(z) / math.sqrt(2.0), delta=1.0e-7)       # from the south-west
            self.assertAlmostEqual(v, u, delta=1.0e-7)
            self.assertEqual(theta, 300.0)
            self.assertAlmostEqual(k, max(1.0e-6, (prof.ustar * max(0.0, 1.0 - z / 600.0) / 0.5562) ** 2), delta=1.0e-8)
        for (za, ua, *_), (zb, ub, *_) in zip(rows[1:], rows[2:]):          # STEER interpolates linearly; from z0/10 up
            mid = 0.5 * (za + zb)                     # off by the second derivative: the log's and the parabola's part
            bound = (0.06 ** 2 / 8.0 + (zb - za) ** 2 / (8.0 * 150.0 * 600.0)) * prof.ustar / 0.41
            self.assertAlmostEqual(math.sqrt(0.5) * (ua + ub), prof.speed(mid), delta=1.01 * bound + 1.0e-6)
        self.assertLess(len(rows), 160)               # STEER searches the table row by row
        first = result.plan.dz0 or result.plan.top / result.plan.layers
        self.assertLess(rows[1][0], 0.1 * first)
        self.assertIn("gryning from 225 degrees", result.summary)

    def test_theta_column_holds_the_sounding(self):
        result = self.build(gryning_case(wind__obukhov_length=100.0, atmosphere__theta="frozen",
                                         atmosphere__sounding=SOUNDING))
        rows = {r[0]: r[3] for r in self.table(result.case_dir)}
        self.assertEqual((rows[0.0], rows[300.0]), (300.0, 303.0))
        self.assertAlmostEqual(rows[max(rows)], 305.1, places=6)             # the top, 1000 m, between two heights
        z = min(rows, key=lambda h: abs(h - 150.0))
        self.assertAlmostEqual(rows[z], 300.0 + 0.01 * z, places=6)

    def test_surface_flux_sets_the_profile(self):
        result = self.build(gryning_case(atmosphere__theta="surface_flux", atmosphere__surface_heat_flux=0.1,
                                         atmosphere__reference_temperature=290.0))
        raw = base_case()
        prof = gryning.solve(raw["wind"]["speed"], raw["wind"]["height"], raw["surface"]["roughness"], 600.0, 150.0,
                             heat_flux=0.1, theta0=290.0)
        self.assertLess(prof.inv_L, 0.0)
        self.assertAlmostEqual(self.table(result.case_dir)[-1][1], prof.speed(1000.0), delta=1.0e-6)

    def test_every_key_reaches_the_table(self):
        """Heights and lengths other than the other tests', and a roughness upstream that is not the ground's."""
        raw = gryning_case(wind__boundary_layer_height=450.0, wind__middle_length=220.0, wind__obukhov_length=120.0,
                           wind__upstream_roughness=0.2, atmosphere__theta="frozen", atmosphere__sounding=SOUNDING)
        deck, _ = self.deck(raw)
        self.assertEqual(float(deck["bc.inflow_z0"][0]), 0.2)
        result = self.build(raw, overwrite=True)
        speed, height = raw["wind"]["speed"], raw["wind"]["height"]

        def shape(z):                                 # Eq. 15 written out
            return math.log((z + 0.2) / 0.2) + 5.0 * z / 120.0 * (1.0 - z / 900.0) + z / 220.0 * (1.0 - z / 900.0)
        top = self.table(result.case_dir)[-1]
        self.assertAlmostEqual(top[1], speed * shape(450.0) / shape(height), delta=1.0e-6)
        self.assertFalse(any("the profile is neutral over" in note for note in result.notes))

    def test_neutral_profile_over_a_stable_sounding_is_noted(self):
        result = self.build(gryning_case(atmosphere__theta="frozen", atmosphere__sounding=SOUNDING))
        self.assertTrue(any("the profile is neutral over" in note for note in result.notes))

    def test_auto_height_above_the_top_is_noted(self):
        result = self.build(gryning_case(wind__boundary_layer_height="auto", atmosphere__latitude=6.0))
        self.assertTrue(any("above domain.top" in note for note in result.notes))

    def test_ground_below_zero_extends_the_table(self):
        x, y = np.meshgrid(np.arange(-3000.0, 3001.0, 100.0), np.arange(-3000.0, 3001.0, 100.0))
        z = -100.0 * np.exp(-(x ** 2 + y ** 2) / (2.0 * 600.0 ** 2))
        np.savetxt(os.path.join(self.dir, "pit.xyz"), np.column_stack([x.ravel(), y.ravel(), z.ravel()]), fmt="%.4f")
        result = self.build(gryning_case(terrain={"file": "pit.xyz", "zero_level": "none"}), overwrite=True)
        self.assertLess(result.terrain.lowest, -90.0)
        self.assertAlmostEqual(self.table(result.case_dir)[-1][0], result.plan.top - result.terrain.lowest, places=5)

    def test_auto_takes_the_latitude(self):
        for keys in ({"atmosphere__latitude": -40.0}, {"domain__center": None, "domain__center_lat_lon": [-40.0, 175.0]}):
            result = self.build(gryning_case(wind__boundary_layer_height="auto", wind__middle_length="auto", **keys), overwrite=True)
            f = 2.0 * 2.0 * math.pi / 86400.0 * math.sin(math.radians(40.0))
            raw = base_case()
            prof = gryning.solve(raw["wind"]["speed"], raw["wind"]["height"], raw["surface"]["roughness"], f=f)
            self.assertIn(gryning.describe(prof), result.summary)

    def test_a_sweep_has_a_table_per_direction_in_the_data_list(self):
        result = self.build(gryning_case(wind__direction=None, wind__directions=[0.0, 90.0]))
        north, east = (self.table(os.path.join(result.case_dir, d)) for d in ("dir_000", "dir_090"))
        self.assertLess(north[-1][2], -8.0)                  # from the north: v < 0
        self.assertEqual(north[-1][1], 0.0)
        self.assertLess(east[-1][1], -8.0)
        with open(os.path.join(result.case_dir, ".steer_case_data"), encoding="utf-8") as handle:
            listed = handle.read()
        for name in ("dir_000/gryning_table.dat", "dir_090/gryning_table.dat"):
            self.assertIn(name, listed)

    def test_each_direction_takes_its_own_upstream_roughness(self):
        """0.03 m west of x = 0 and 0.3 m east of it: the west wind and the east wind get their own u*."""
        with open(os.path.join(self.dir, "z0.xyz"), "w", encoding="utf-8") as out:
            for j in range(-60, 61):
                for i in range(-60, 61):
                    out.write("%g %g %g\n" % (250.0 * i + 125.0, 250.0 * j, 0.03 if i < 0 else 0.3))
        raw = gryning_case(wind__direction=None, wind__directions=[270.0, 90.0], wind__upstream_roughness="auto")
        raw["surface"]["regional_roughness_map"] = {"file": "z0.xyz"}
        result = self.build(raw)
        speed, height = raw["wind"]["speed"], raw["wind"]["height"]
        for name, z0, sign in (("dir_270", 0.03, 1.0), ("dir_090", 0.3, -1.0)):
            prof = gryning.solve(speed, height, z0, 600.0, 150.0)
            top = self.table(os.path.join(result.case_dir, name))[-1]
            self.assertAlmostEqual(top[1], sign * prof.speed(1000.0), delta=1.0e-6)

    def test_low_wind_is_noted(self):
        result = self.build(gryning_case(wind__speed=2.0))
        self.assertTrue(any("the paper's data have more" in note for note in result.notes))


if __name__ == "__main__":
    unittest.main()
