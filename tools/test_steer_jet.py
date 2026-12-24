"""wind.profile = low_level_jet (tools/steer_case/jet.py) and atmosphere.inversion.shape = smooth (atmosphere.py): the
published formulas against a finite-difference solution, values read from the papers' figures and tables, and the
decks and tables written."""
import cmath
import math
import os
import unittest

import numpy as np

from test_steer_case import CaseDir, base_case, changed

from steer_case import CaseError, atmosphere, jet
from steer_case.deck import read_deck

F45 = 2.0 * 2.0 * math.pi / 86400.0 * math.sin(math.radians(45.0))


def solved(phase, eps, wind_at_0, n=300, steps=300, depth=16.0):
    """(Z, 1 - wind/G over 1 - W): Crank-Nicolson in T on dw/dT = -i (w - 1) + eps d2w/dZ2 with w = W at Z = 0, from
    the Ekman spiral of eps = 1; four half steps of backward Euler first. Written from the paper's Eqs. 1, 2, 5, 6."""
    s = np.linspace(0.0, 1.0, n + 1)
    z = depth * np.sinh(6.0 * s) / math.sinh(6.0)
    w = 1.0 - (1.0 - wind_at_0) * np.exp(-(1.0 + 1j) * z / math.sqrt(2.0))
    h = np.diff(z)
    lo, up = 2.0 * eps / (h[:-1] * (h[:-1] + h[1:])), 2.0 * eps / (h[1:] * (h[:-1] + h[1:]))
    half = 0.5 * phase / steps
    # (1 - half A) w = right-hand side by elimination (Thomas), the same matrix in every step; the ends are held
    diagonal, ratio = [], [0.0]
    for low, high in zip(lo.tolist(), up.tolist()):
        diagonal.append(1.0 + half * (low + high + 1j) - half * low * ratio[-1])
        ratio.append(half * high / diagonal[-1])
    low = (half * lo).tolist()

    def solve(w, right):
        carry = [w[0]]
        for i, value in enumerate(right.tolist()):
            carry.append((value + low[i] * carry[-1]) / diagonal[i])
        for i in range(n - 1, 0, -1):
            w[i] = carry[i] + ratio[i] * w[i + 1]

    for _ in range(4):
        solve(w, w[1:-1] + half * 1j)
    for _ in range(steps - 2):
        solve(w, w[1:-1] + half * (lo * w[:-2] - (lo + up + 1j) * w[1:-1] + up * w[2:] + 2j))
    return z, w


class OscillationTests(unittest.TestCase):
    def test_against_a_finite_difference_solution(self):
        for phase, eps in ((0.5, 0.1), (2.5, 0.1), (3.1, 0.1), (2.5, 0.01), (1.5, 0.001)):
            wave = jet.Oscillation(phase, eps)
            for held in (0.0, 0.55 * cmath.exp(0.4j)) if eps == 0.01 else (0.0,):   # the paper's, and a wind held at Z = 0
                z, w = solved(phase, eps, held)
                exact = np.array([1.0 + (1.0 - held) * wave.phi(x) for x in z])
                self.assertLess(np.max(np.abs(exact - w)), 1.5e-3, "T %g, eps %g, held %s" % (phase, eps, held))

    def test_figure_2(self):
        """The largest U of the paper's Fig. 2 at T = 2.5 (curves f), read to 0.03, and its Z, to 0.15."""
        for eps, peak, height in ((0.1, 1.38, 1.1), (0.01, 1.66, 0.45)):
            wave = jet.Oscillation(2.5, eps)
            u = [(1.0 + wave.phi(0.01 * i).real, 0.01 * i) for i in range(1, 800)]
            self.assertAlmostEqual(max(u)[0], peak, delta=0.03)
            self.assertAlmostEqual(max(u)[1], height, delta=0.15)

    def test_slope_and_ends(self):
        for phase, eps in ((0.5, 1.0e-4), (2.5, 0.1), (math.pi, 1.0e-4), (math.pi, 0.1)):
            wave = jet.Oscillation(phase, eps)
            self.assertAlmostEqual(abs(wave.phi(0.0) + 1.0), 0.0, places=12)
            step = 1.0e-5 * math.sqrt(eps)
            self.assertAlmostEqual(abs((wave.phi(step) - wave.phi(0.0)) / step / wave.slope - 1.0), 0.0, places=3)
            self.assertLess(abs(wave.phi(12.0)), 3.0e-4)


class JetTests(unittest.TestCase):
    CASES = [(ux, zx, z0, length, eps, phase) for ux, zx in ((8.0, 80.0), (20.0, 230.0), (30.0, 700.0))
             for z0 in (0.0002, 0.03, 0.6) for length in (None, 10.0, 60.0, 400.0)
             for eps, phase in ((0.1, 2.5), (1.0e-4, 2.5), (0.1, 0.5), (0.01, math.pi)) if 0.1 * zx >= 10.0 * z0 and 0.1 * zx <= (length or 1.0e9)]

    def test_a_sweep_meets_the_jet_and_joins_smoothly(self):
        self.assertEqual(len(self.CASES), 108)
        for ux, zx, z0, length, eps, phase in self.CASES:
            prof = jet.Profile(ux, zx, z0, 1.0 / length if length else 0.0, eps, phase)
            what = "Ux %g, zx %g, z0 %g, L %s, eps %g, T %g" % (ux, zx, z0, length, eps, phase)
            self.assertAlmostEqual(prof.speed(zx), ux, delta=1.0e-6 * ux, msg=what)
            self.assertLessEqual(max(prof.speed(zx * 0.02 * i) for i in range(1, 400)), ux * (1.0 + 1.0e-6), what)
            z, dz = prof.z_m, 1.0e-6 * zx
            below, above = prof.speed(z) - prof.speed(z - dz), prof.speed(z + dz) - prof.speed(z)
            self.assertAlmostEqual(prof.speed(z + 1.0e-9), prof.speed(z), delta=1.0e-6 * ux, msg=what)
            self.assertAlmostEqual(above / below, 1.0, delta=2.0e-3, msg=what)
            law = prof.ustar / 0.41 * (math.log((0.5 * z + z0) / z0) + (5.0 * 0.5 * z / length if length else 0.0))
            self.assertAlmostEqual(prof.speed(0.5 * z), law, delta=1.0e-12 * ux)
            self.assertEqual(prof.speed(0.0), 0.0)

    def test_the_wind_at_the_join_is_along_the_shear(self):
        prof = jet.Profile(20.0, 230.0, 0.03, 1.0 / 50.0)
        held = 1.0 - prof.deficit
        self.assertAlmostEqual(abs(held), prof.slip, places=12)
        self.assertAlmostEqual(cmath.phase(prof.deficit * prof.wave.slope / held), 0.0, places=12)
        self.assertAlmostEqual(prof.wave.phase, 2.5)

    def test_the_measured_shape(self):
        """U/U_x of Banta et al. (2006), Fig. 7c, read to about 0.02; with L = 40 m, z0 = 0.03 m and their mean jet. The
        profile is fuller than the data in the middle: up to 0.16 there, 0.10 RMS."""
        data = ((0.08, 0.35), (0.17, 0.45), (0.27, 0.54), (0.37, 0.63), (0.47, 0.71), (0.57, 0.78), (0.67, 0.85),
                (0.77, 0.91), (0.87, 0.96), (0.97, 1.0), (1.5, 0.95), (2.0, 0.92), (3.0, 0.88))
        prof = jet.Profile(17.5, 200.0, 0.03, 1.0 / 40.0)
        off = [prof.speed(200.0 * z) / 17.5 - u for z, u in data]
        self.assertLess(math.sqrt(sum(d * d for d in off) / len(off)), 0.105)
        self.assertLess(max(abs(d) for d in off), 0.17)

    def test_k(self):
        prof = jet.Profile(20.0, 230.0, 0.03, 1.0 / 50.0)
        ground = (prof.ustar / 0.5562) ** 2
        for z, part in ((0.0, 1.0), (115.0, 0.7), (230.0, 0.4), (900.0, 0.4)):       # 1 - 0.6 z/z_x: 0.05 to 0.02
            self.assertAlmostEqual(prof.tke(z), ground * part ** 2, places=12)
        self.assertEqual(prof.tke(900.0, 5.0), 5.0)

    def test_no_join_is_refused(self):
        with self.assertRaises(CaseError) as caught:
            jet.Profile(20.0, 230.0, 1.0e-300)
        self.assertIn("wind.profile = low_level_jet: no jet", str(caught.exception))
        with self.assertRaises(CaseError):                 # soon after sunset, with next to no mixing: almost uniform
            jet.Profile(18.0, 200.0, 0.03, 1.0 / 50.0, 1.0e-4, 0.5)
        jet.Profile(18.0, 200.0, 0.03, 1.0 / 50.0, 1.0e-4, 1.0)


SOUNDING = {"heights": [0.0, 300.0, 1100.0], "theta": [300.0, 306.0, 308.0]}


def jet_case(**changes):
    keys = {"wind__profile": "low_level_jet", "wind__speed": 18.0, "wind__height": 220.0, "wind__obukhov_length": 60.0,
            "atmosphere__theta": "frozen", "atmosphere__sounding": SOUNDING}
    keys.update(changes)
    return changed(base_case(), **keys)


def smooth_case(**changes):
    keys = {"atmosphere__theta": "frozen", "atmosphere__lapse_rate": 0.004, "atmosphere__inversion__shape": "smooth",
            "atmosphere__inversion__base": 400.0, "atmosphere__inversion__thickness": 150.0,
            "atmosphere__inversion__strength": 3.0}
    keys.update(changes)
    return changed(base_case(), **keys)


class JetCaseTests(CaseDir):
    def test_refusals_name_their_keys(self):
        cases = [
            (changed(base_case(), wind__jet_hours=8.0), "wind.jet_hours has no effect"),
            (changed(base_case(), wind__jet_mixing_ratio=0.05), "wind.jet_mixing_ratio has no effect"),
            (changed(base_case(), wind__obukhov_length=60.0), "wind.obukhov_length has no effect"),
            (jet_case(wind__boundary_layer_height=500.0), "wind.boundary_layer_height has no effect"),
            (jet_case(wind__middle_length=100.0), "wind.middle_length has no effect"),
            (jet_case(wind__jet_mixing_ratio=0.2), "wind.jet_mixing_ratio"),
            (jet_case(wind__jet_mixing_ratio=5.0e-5), "wind.jet_mixing_ratio"),
            (jet_case(wind__jet_hours=0.0), "wind.jet_hours"),
            (jet_case(wind__jet_hours=8.0), "wind.jet_hours = 8: needs atmosphere.latitude"),
            (jet_case(wind__jet_hours=8.0, atmosphere__latitude=0.0), "wind.jet_hours = 8: needs atmosphere.latitude"),
            (jet_case(wind__jet_hours=8.5, atmosphere__latitude=45.0), "must be 1.35 to 8.485 h at latitude 45"),
            (jet_case(wind__jet_hours=1.3, atmosphere__latitude=-45.0), "must be 1.35 to 8.485 h at latitude -45"),
            (jet_case(atmosphere__latitude=45.0), "atmosphere.latitude has no effect"),
            (jet_case(wind__height=1000.0), "must be below domain.top"),
            (jet_case(wind__height=2.9), "at least 100 times the inflow's roughness length"),
            (jet_case(wind__obukhov_length=9.0), "wind.obukhov_length = 9"),
            (jet_case(wind__obukhov_length=21.9), "wind.obukhov_length = 21.9: with wind.profile = low_level_jet it must be at"),
            (jet_case(wind__obukhov_length=-50.0), "wind.obukhov_length = -50"),
            (jet_case(atmosphere__theta="neutral", atmosphere__sounding=None), "wind.obukhov_length needs atmosphere.theta = frozen"),
            (jet_case(atmosphere__sounding={"heights": [0.0, 300.0, 1100.0], "theta": [306.0, 300.0, 308.0]}),
             "atmosphere.theta must rise from the ground"),
            (jet_case(atmosphere__theta="surface_flux", atmosphere__surface_heat_flux=-0.02, wind__obukhov_length=None),
             "wind.profile = low_level_jet: not with atmosphere.theta = surface_flux"),
            (jet_case(wind__drive="geostrophic_inflow", atmosphere__latitude=45.0), "wind.profile = low_level_jet: not with wind.drive"),
            (jet_case(wind__drive="couette"), "wind.drive = couette needs wind.profile = log_law"),
            (jet_case(wind__speed=None), "wind.speed: required with wind.profile = low_level_jet"),
            (jet_case(steer_inputs={"turb.kappa": 0.4}), "steer_inputs.turb.kappa: not with wind.profile = low_level_jet"),
            (jet_case(wind__upstream_roughness="auto"), "wind.upstream_roughness = auto: not with wind.profile = low_level_jet"),
        ]
        for raw, text in cases:
            problems = self.refused(raw)
            self.assertTrue(any(text in p for p in problems), "expected '%s' in %s" % (text, problems))

    def table(self, folder):
        with open(os.path.join(folder, "jet_table.dat"), encoding="utf-8") as handle:
            self.head = handle.readline()
            return [[float(v) for v in line.split()] for line in handle if not line.startswith("#")]

    def test_deck_and_table(self):
        """Every key away from its default, a wind from the south-west and a roughness upstream of its own."""
        raw = jet_case(wind__direction=225.0, wind__upstream_roughness=0.1, wind__jet_mixing_ratio=0.02, wind__jet_hours=6.0,
                       atmosphere__latitude=-45.0)
        result = self.build(raw)
        rows = self.table(result.case_dir)
        self.assertIn("10.1002/qj.628", self.head)
        prof = jet.Profile(18.0, 220.0, 0.1, 1.0 / 60.0, 0.02, F45 * 6.0 * 3600.0)
        for z, u, v, theta, k in rows:
            self.assertAlmostEqual(u, prof.speed(z) / math.sqrt(2.0), delta=1.0e-7)
            self.assertAlmostEqual(v, u, delta=1.0e-7)
            self.assertAlmostEqual(theta, 300.0 + 0.02 * z if z <= 300.0 else 306.0 + 0.0025 * (z - 300.0), delta=1.0e-6)
            self.assertAlmostEqual(k, prof.tke(z), delta=1.0e-8)
        heights = [r[0] for r in rows]
        self.assertIn(220.0, heights)
        self.assertTrue(any(abs(z - 22.0) < 1.0e-9 for z in heights))
        self.assertEqual(max(math.hypot(r[1], r[2]) for r in rows), math.hypot(*rows[heights.index(220.0)][1:3]))
        self.assertLess(len(rows), 160)
        deck = read_deck(os.path.join(result.case_dir, "inputs"))
        self.assertEqual((deck["bc.inflow_profile"], deck["bc.inflow_file"]), (["file"], ["jet_table.dat"]))
        self.assertEqual(float(deck["bc.inflow_z0"][0]), 0.1)
        self.assertIn("low_level_jet from 225 degrees", result.summary)
        self.assertFalse(any("surface layer is neutral" in n for n in result.notes))

    def test_auto_hours_and_a_neutral_surface_layer(self):
        result = self.build(jet_case(wind__obukhov_length=None))
        prof = jet.Profile(18.0, 220.0, 0.03, 0.0, 0.1, 2.5)
        top = self.table(result.case_dir)[-1]
        self.assertAlmostEqual(top[1], prof.speed(1000.0), delta=1.0e-6)
        self.assertTrue(any("surface layer is neutral" in n for n in result.notes))

    def test_the_limits_themselves_pass(self):
        for keys in ({"wind__obukhov_length": 22.0}, {"wind__height": 2.8, "surface__roughness": 0.028},
                     {"wind__jet_hours": 1.35, "atmosphere__latitude": 45.0}, {"wind__jet_hours": 8.485, "atmosphere__latitude": 45.0}):
            self.build(jet_case(**keys), overwrite=True)

    def test_notes(self):
        low = self.build(jet_case(wind__height=60.0))
        self.assertTrue(any("thinner than the first layer" in n for n in low.notes))
        x, y = np.meshgrid(np.arange(-3000.0, 3001.0, 200.0), np.arange(-3000.0, 3001.0, 200.0))
        for ground, relief in ((0.0, 500.0), (650.0, 0.0)):
            z = ground + relief * np.exp(-(x ** 2 + y ** 2) / (2.0 * 600.0 ** 2)) + 0.001 * x
            np.savetxt(os.path.join(self.dir, "dem.xyz"), np.column_stack([x.ravel(), y.ravel(), z.ravel()]), fmt="%.4f")
            raw = jet_case(terrain={"file": "dem.xyz", "zero_level": "none"}, wind__height=520.0)
            if ground:
                self.assertTrue(any("the jet is above domain.top" in p for p in self.refused(raw)))
            else:
                self.assertTrue(any("the jet reaches domain.top" in n for n in self.build(raw, overwrite=True).notes))

    def test_a_sweep(self):
        result = self.build(jet_case(wind__direction=None, wind__directions=[0.0, 90.0]))
        north, east = (self.table(os.path.join(result.case_dir, d)) for d in ("dir_000", "dir_090"))
        self.assertLess(north[-1][2], -10.0)
        self.assertLess(east[-1][1], -10.0)
        with open(os.path.join(result.case_dir, ".steer_case_data"), encoding="utf-8") as handle:
            self.assertIn("dir_090/jet_table.dat", handle.read())


class SmoothInversionTests(CaseDir):
    def test_published_fits(self):
        """Tables 1 and 2 of Rampanelli and Zardi (2004): their fit's Delta theta', theta_00 and h_2 from its Delta h, h_0,
        theta_m, gamma and Delta theta (a = Delta theta' of Eq. 20): Figs. 6b, 7a, 7b, 8a, 9a and 9b. The columns of Figs. 6a
        and 8b do not satisfy the paper's Eqs. 10 and 20 to their digits. The value at the middle is the formula's."""
        for dh, h0, tm, t00, gamma, jump, jump1 in ((644.0, 517.0, 292.1, 292.9, 1.45e-3, 2.53, 2.07),
                                                    (272.0, 628.0, 295.6, 296.1, 0.88e-3, 1.21, 1.09),
                                                    (1254.0, 525.0, 275.7, 281.4, 5.38e-3, 15.36, 11.98),
                                                    (581.0, 961.0, 299.6, 298.6, 2.09e-3, 2.19, 1.58),
                                                    (259.0, 574.0, 292.3, 288.9, 4.86e-3, 0.71, 0.09),
                                                    (105.0, 330.0, 299.2, 299.5, 2.02e-3, 1.16, 1.05)):
            heights, theta = atmosphere.smooth_sounding(tm, 6000.0, h0, dh, jump, gamma)
            middle = h0 + 0.5 * dh
            aloft = theta[-1] - gamma * heights[-1]
            self.assertAlmostEqual(aloft, t00, delta=0.1)                                   # Eq. 10
            self.assertAlmostEqual(aloft + gamma * middle - tm, jump1, delta=0.02)          # Eq. 20
            at = float(np.interp(middle, heights, theta))                                   # a/2 + b ln(2)/2, b = gamma dh/3
            self.assertAlmostEqual(at, tm + 0.5 * jump1 + 0.5 * math.log(2.0) * gamma * dh / 3.0, delta=0.02)

    def test_the_curve_between_its_points(self):
        a, b, scale = 3.0 - 0.5 * 0.004 * 150.0, 0.004 * 50.0, 50.0
        heights, theta = atmosphere.smooth_sounding(290.0, 1000.0, 400.0, 150.0, 3.0, 0.004)
        self.assertEqual((heights[0], theta[0], theta[1]), (0.0, 290.0, 290.0))
        self.assertTrue(all(q > p for p, q in zip(heights, heights[1:])))
        for z in np.arange(1.0, 1000.0, 1.0):
            e = (z - 475.0) / scale                    # Eqs. 2, 3 and 9, written with logistic functions
            curve = 290.0 + a / (1.0 + math.exp(-2.0 * e)) + 0.5 * b * math.log1p(math.exp(2.0 * e))
            self.assertAlmostEqual(float(np.interp(z, heights, theta)), curve, delta=2.0e-3 * (a + b))
        self.assertAlmostEqual(atmosphere.gradient_at_top(heights, theta), 0.004, places=12)

    def test_the_lines_of_the_linear_inversion(self):
        line = atmosphere.inversion_sounding(290.0, 2000.0, 400.0, 150.0, 3.0, 0.004)
        curve = atmosphere.smooth_sounding(290.0, 2000.0, 400.0, 150.0, 3.0, 0.004)
        for z in (100.0, 250.0, 700.0, 1500.0, 2000.0):
            self.assertAlmostEqual(float(np.interp(z, *line)), float(np.interp(z, *curve)), delta=1.0e-9)

    def test_low_base_and_no_lapse_rate(self):
        heights, theta = atmosphere.smooth_sounding(300.0, 1000.0, 20.0, 300.0, 5.0)
        self.assertEqual(heights[0], 0.0)
        self.assertAlmostEqual(theta[0], 300.0 + 5.0 / (1.0 + math.exp(2.0 * 170.0 / 100.0)), places=10)
        self.assertTrue(atmosphere.never_falls(theta))
        self.assertEqual(atmosphere.gradient_at_top(heights, theta), 0.0)

    def test_deck(self):
        deck, _ = self.deck(smooth_case(atmosphere__reference_temperature=295.0))
        heights, theta = ([float(v) for v in deck[k]] for k in ("bc.theta_profile_z", "bc.theta_profile"))
        self.assertEqual((heights[0], heights[-1], theta[0]), (0.0, 1000.0, 295.0))
        self.assertGreater(len(heights), 30)
        self.assertAlmostEqual(theta[-1], 298.0 + 0.004 * 450.0, places=6)
        straight, plain = (read_deck(os.path.join(self.build(smooth_case(atmosphere__inversion__shape=shape), overwrite=True)
                                                  .case_dir, "inputs")) for shape in ("linear", None))
        self.assertEqual(straight["bc.theta_profile_z"], plain["bc.theta_profile_z"])
        self.assertEqual(len(plain["bc.theta_profile_z"]), 4)

    def test_refusals(self):
        for raw, text in ((smooth_case(atmosphere__inversion__strength=0.29), "at least half the lapse rate"),
                          (smooth_case(atmosphere__inversion__base=730.0), "the inversion ends at 1005 m"),
                          (smooth_case(atmosphere__inversion__base=None), "missing: base"),
                          (smooth_case(atmosphere__inversion__thickness=0.9), "atmosphere.inversion.thickness = 0.9"),
                          (smooth_case(atmosphere__inversion__shape="round"), "atmosphere.inversion.shape"),
                          (changed(base_case(), atmosphere__inversion__shape="smooth"), "atmosphere.inversion.shape has no effect")):
            problems = self.refused(raw)
            self.assertTrue(any(text in p for p in problems), "expected '%s' in %s" % (text, problems))
        self.deck(smooth_case(atmosphere__lapse_rate=0.003, atmosphere__inversion__thickness=190.0,
                              atmosphere__inversion__strength=0.285))                     # exactly half, less round-off


if __name__ == "__main__":
    unittest.main()
