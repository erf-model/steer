#!/usr/bin/env python3
"""Self-test of three parts of the STEER window without Qt (steer_window/stability.py, axes.py and the area of settings.py):
how stable the arriving air is, the names of a place on the plots, and an area whose two sizes differ.

    cd tools && python3 -m unittest -v test_steer_site
"""
import datetime
import json
import math
import os
import re
import shutil
import unittest
from unittest import mock

import numpy as np

import test_steer_projects as projects_tests
from steer_case import atmosphere, build, geo, gryning, surface_air, validate
from steer_case import stability as tool
from steer_library import grids
from steer_window import axes, clock, prepare, project, results, settings, stability

LAT, LON = projects_tests.LAT, projects_tests.LON
F45 = gryning.wind.coriolis_parameter(45.0)
given = projects_tests.given


def flux_of(ustar, length, theta0=300.0):
    """-u*^3 theta0/(kappa g L), written out."""
    return -ustar ** 3 * theta0 / (0.41 * 9.81 * length)


class AirTests(unittest.TestCase):
    def test_length_and_flux_are_one(self):
        """The flux of a profile given by L, given back as Q, finds the same profile."""
        for air, length, speed in (("stable", 100.0, 4.0), ("stable", 300.0, 6.0), ("unstable", -100.0, 5.0), ("unstable", -60.0, 3.0)):
            by_length = stability.profile(speed, 10.0, 0.1, 45.0, "length", length)
            self.assertAlmostEqual(by_length.speed(10.0), speed, places=9)
            flux = stability.heat_flux(by_length)
            self.assertAlmostEqual(flux, flux_of(by_length.ustar, length), places=12)
            by_flux = stability.profile(speed, 10.0, 0.1, 45.0, "flux", flux)
            self.assertAlmostEqual(1.0 / by_flux.inv_L / length, 1.0, places=6, msg=air)
            cold = stability.profile(speed, 10.0, 0.1, 45.0, "flux", 0.9 * flux, 270.0)              # 0.9 = 270/300: the same L
            self.assertAlmostEqual(1.0 / cold.inv_L / length, 1.0, places=6, msg=air)
            self.assertAlmostEqual(stability.heat_flux(cold, 270.0), flux_of(cold.ustar, length, 270.0), places=9)

    def test_values_that_are_refused(self):
        for air, given_as, value, words in (
                ("stable", "length", 9.9, "stable air must be between 10 and 10000 m"), ("stable", "length", -100.0, "between 10 and"),
                ("stable", "length", 10001.0, "10 and 10000"), ("unstable", "length", -49.0, "between -10000 and -50 m"),
                ("unstable", "length", 100.0, "-10000 and -50"), ("unstable", "length", 0.0, "-10000 and -50"),
                ("stable", "flux", 0.02, "between -0.048 and -0.001 K m/s: it goes into the ground"),
                ("stable", "flux", -0.05, "-0.048"), ("stable", "flux", 0.0, "-0.048"), ("unstable", "flux", -0.1, "0.001 and 0.5"),
                ("unstable", "flux", 0.51, "it comes from the ground"), ("unstable", "flux", None, "0.001 and 0.5")):
            self.assertIn(words, stability.value_refusal(air, given_as, value))
        for air, given_as, value in (("stable", "length", 10.0), ("stable", "length", 10000.0), ("unstable", "length", -50.0),
                                     ("stable", "flux", -0.048), ("unstable", "flux", 0.5), ("unstable", "flux", 0.001)):
            self.assertEqual(stability.value_refusal(air, given_as, value), "")
        for name in ("obukhov_length", "heat_flux"):
            for air in ("stable", "unstable"):
                self.assertIn(name, settings.check(given(ground="grass", speed=4.0, air=air, **{
                    name: "much", "strength_from": {"obukhov_length": "length", "heat_flux": "flux"}[name]})))
        self.assertEqual(list(settings.check(given(ground="grass", speed=4.0, air="stable", strength_from="guess"))), ["strength_from"])
        self.assertEqual(settings.check(given(ground="grass", speed=4.0, air="stable", heat_flux="much")), {})     # not the one used
        self.assertEqual(settings.check(given(obukhov_length="much")), {})                              # neutral air has none
        self.assertIn("20 degrees from the equator", settings.check(given(ground="grass", lat=10.0, lon=20.0, air="unstable",
                                                                          obukhov_length=-100.0))["air"])

    def edge(self, refused, low, high):
        """The speed between one that is refused and one that is not."""
        for _ in range(50):
            mid = 0.5 * (low + high)
            low, high = (mid, high) if refused(mid) == refused(low) else (low, mid)
        return 0.5 * (low + high)

    def test_a_night_cools_no_faster_at_any_length(self):
        """The most wind for a length is where the ground cools by 0.048 K m/s, at any temperature of the ground."""
        for length, theta0 in ((30.0, 300.0), (100.0, 300.0), (400.0, 300.0), (400.0, 330.0), (100.0, 240.0)):
            speed = self.edge(lambda u: bool(stability.refusal("stable", "length", length, u, 10.0, 0.1, 45.0, theta0)), 3.0, 30.0)
            found = stability.heat_flux(gryning.solve(speed, 10.0, 0.1, obukhov=length, f=F45), theta0)
            self.assertAlmostEqual(found, -0.048, places=5)
        self.assertIn("give a larger Obukhov length", stability.refusal("stable", "length", 100.0, 8.0, 10.0, 0.1, 45.0))

    def test_air_that_warms_too_fast(self):
        """5 theta*/(kappa L) is at most 0.2 K/m: u* = 0.41 L sqrt(0.2 9.81/(5 300)) for a length, (5 9.81 Q^2/(330 0.2))^(1/4) for a flux."""
        ustar = 0.41 * 10.0 * math.sqrt(0.2 * 9.81 / 1500.0)
        speed = self.edge(lambda u: bool(stability.refusal("stable", "length", 10.0, u, 10.0, 0.1, 45.0)), 2.0, 5.0)
        prof = gryning.solve(speed, 10.0, 0.1, obukhov=10.0, f=F45)
        self.assertAlmostEqual(prof.ustar, ustar, places=6)
        heights, theta = stability.sounding(prof, 1500.0)
        self.assertAlmostEqual((theta[1] - theta[0]) / heights[1], 0.2, places=6)
        self.assertIn("more than 0.2 K per metre", stability.refusal("stable", "length", 10.0, 4.0, 10.0, 0.1, 45.0))
        speed = self.edge(lambda u: bool(stability.refusal("stable", "flux", -0.048, u, 5.0, 0.01, 20.0, 330.0)), 3.0, 8.0)
        prof = stability.profile(speed, 5.0, 0.01, 20.0, "flux", -0.048, 330.0)
        self.assertAlmostEqual(prof.ustar, (5.0 * 9.81 * 0.048 ** 2 / 66.0) ** 0.25, places=6)
        least = math.ceil(10.0 * speed) / 10.0
        self.assertIn("is at least %.1f m/s" % least, stability.refusal("stable", "flux", -0.048, speed - 0.05, 5.0, 0.01, 20.0, 330.0))
        self.assertEqual(stability.refusal("stable", "flux", -0.048, least, 5.0, 0.01, 20.0, 330.0), "")

    def test_the_least_wind_of_a_flux(self):
        """Unstable air: at the least wind L is -50 m. The speed named is accepted and a little less is not."""
        import re
        for air, flux, height in (("unstable", 0.1, 10.0), ("unstable", 0.4, 10.0), ("stable", -0.03, 10.0), ("stable", -0.048, 10.0), ("unstable", 0.001, 60.0)):
            why = stability.refusal(air, "flux", flux, 0.5, height, 0.1, 45.0)
            least = float(re.search(r"at least ([\d.]+) m/s", why).group(1))
            self.assertEqual(stability.refusal(air, "flux", flux, least, height, 0.1, 45.0), "")
            self.assertTrue(stability.refusal(air, "flux", flux, least - 0.15, height, 0.1, 45.0), (air, flux))
        ustar = (50.0 * 0.41 * 9.81 * 0.4 / 300.0) ** (1.0 / 3.0)
        self.assertAlmostEqual(stability._least(10.0, 0.1, F45, "flux", 0.4),
                               stability._at(ustar, 0.1, F45, "flux", 0.4).speed(10.0), delta=0.02)
        self.assertIn("On a sunny day a wind of 0.5 m/s does not reach 100 m",
                      stability.refusal("unstable", "length", -100.0, 0.5, 100.0, 0.1, 45.0))
        self.assertIn("the sun gives at most 0.5", stability.refusal("unstable", "length", -50.0, 9.0, 10.0, 0.1, 45.0))

    def test_the_unstable_temperature(self):
        """Its gradient is theta*/(kappa z) (1 - 16 z/L)^(-1/2) with theta* = -Q/u*, and there is none above the layer."""
        prof = stability.profile(5.0, 10.0, 0.1, 45.0, "length", -100.0)
        star = -flux_of(prof.ustar, -100.0) / prof.ustar
        heights, theta = (np.array(v) for v in stability.sounding(prof, 2000.0))
        self.assertEqual((heights[0], theta[0], heights[-1]), (0.0, 300.0, 4000.0))
        self.assertAlmostEqual(heights[-3], prof.zi, places=6)
        self.assertEqual((theta[-1], heights[-2]), (theta[-3], 2000.0))
        self.assertTrue(np.all(np.diff(theta[:-2]) < 0.0))
        for n in (2, 8, 14):                    # between two heights: the integral of the gradient, by its trapezia
            z = np.linspace(heights[n], heights[n + 1], 4001)
            slope = star / (0.41 * z) / np.sqrt(1.0 + 16.0 * z / 100.0)
            self.assertAlmostEqual(theta[n + 1] - theta[n], float(np.sum(0.5 * (slope[1:] + slope[:-1]) * np.diff(z))), places=6)
        slope = star / (0.41 * np.geomspace(0.1, heights[1], 20001)) / np.sqrt(1.0 + 0.16 * np.geomspace(0.1, heights[1], 20001))
        self.assertAlmostEqual(theta[1] - 300.0, float(np.sum(0.5 * (slope[1:] + slope[:-1]) * np.diff(np.geomspace(0.1, heights[1], 20001)))), places=5)

    def test_the_stable_temperature(self):
        """It rises by 5 theta*/(kappa L) up to z = L or the layer's top, by 0.01 K/m above and below, and by 0.0033 K/m from 1000 m on."""
        for length, speed in ((50.0, 3.0), (100.0, 4.5), (2000.0, 5.0)):
            prof = stability.profile(speed, 10.0, 0.1, 45.0, "length", length)
            slope = 5.0 * prof.ustar ** 2 * 300.0 / (0.41 ** 2 * 9.81 * length ** 2)
            kink = min(length, prof.zi)
            heights, theta = stability.sounding(prof, 1500.0)
            high = 300.0 + slope * kink + 0.01 * (1000.0 - kink)
            np.testing.assert_allclose(heights, [0.0, kink, 1000.0, 1500.0, 3000.0])
            np.testing.assert_allclose(theta, [300.0, 300.0 + slope * kink, high, high + 1.65, high + 6.6], atol=1e-9)
            heights, theta = stability.sounding(prof, 1500.0, 200.0)
            np.testing.assert_allclose(np.interp([200.0, 200.0 + kink], heights, theta), [302.0, 302.0 + slope * kink], atol=1e-9)

    def test_the_slope_at_the_top(self):
        """The case tool takes the last slope for the gradient at the domain's top: it is the one there, not one above it."""
        prof = stability.profile(16.0, 10.0, 0.1, 43.4, "flux", -0.02)
        self.assertGreater(min(prof.zi, 1.0 / prof.inv_L), 1200.0)                 # the layer goes on over the top
        slope = 5.0 * prof.ustar ** 2 * 300.0 * prof.inv_L ** 2 / (0.41 ** 2 * 9.81)
        for base in (0.0, 200.0):
            self.assertAlmostEqual(atmosphere.gradient_at_top(*stability.sounding(prof, 1000.0, base)) / slope, 1.0, places=6)
        prof = stability.profile(4.5, 10.0, 0.1, 45.0, "length", 100.0)
        self.assertAlmostEqual(atmosphere.gradient_at_top(*stability.sounding(prof, 8000.0, 500.0)), 0.0033, places=9)
        self.assertLess(np.interp(8000.0, *stability.sounding(prof, 8000.0)) - 300.0, 40.0)

    def test_the_words(self):
        prof = stability.profile(5.0, 10.0, 0.1, 45.0, "length", -100.0)
        flux = flux_of(prof.ustar, -100.0)
        self.assertIn("Obukhov length -100 m, heat flux %.2g K m/s (about %.2g W/m²)" % (flux, 1200.0 * flux), stability.words(prof))
        self.assertIn("unstable air (L -100 m).", settings.summary(given(place="B", speed=5.0, air="unstable", obukhov_length=-100.0)))
        self.assertIn("stable air (Q -0.02 K m/s).", settings.summary(given(place="B", air="stable", strength_from="flux")))

    def test_the_change_of_air(self):
        s = given(obukhov_length=250.0)
        self.assertEqual(settings.change_air(s, "stable"), {"air": "stable"})
        self.assertEqual(settings.change_air(s, "unstable"), {"air": "unstable", "obukhov_length": -100.0, "heat_flux": 0.1})
        self.assertEqual(settings.change_air(dict(s, obukhov_length="x"), "stable")["obukhov_length"], 100.0)
        self.assertEqual(settings.change_air(s, "neutral"), {"air": "neutral"})

    def test_settings_without_effect(self):
        """A look at another air, its strength or an inversion that is not used leaves the result as it is; one that is used does not."""
        s = given(speed=4.0)
        for changes, same in ((dict(obukhov_length=-100.0, heat_flux=0.1, strength_from="flux", temperature="frozen", lapse_rate=9.0), True),
                              (dict(air="stable"), False), (dict(theta_from="given"), False), (dict(wind_file="a.txt"), True),
                              (dict(wind_from="column"), False), (dict(speed=5.0), False), (dict(length_km=9.0), False)):
            self.assertEqual(settings.in_effect(dict(s, **changes)) == settings.in_effect(s), same, changes)
        for base, changes, same in (
                (dict(air="stable"), dict(heat_flux=-0.03), True), (dict(air="stable"), dict(obukhov_length=90.0), False),
                (dict(air="stable", strength_from="flux"), dict(heat_flux=-0.03), False), (dict(air="stable"), dict(temperature="frozen"), False),
                (dict(air="unstable"), dict(temperature="frozen"), True), (dict(theta_from="given"), dict(ground_theta=280.0), False),
                (dict(theta_from="given"), dict(temperature="frozen"), False), (dict(wind_from="column"), dict(air="stable"), True),
                (dict(wind_from="file", wind_file="a.txt"), dict(speed=9.0), True),
                (dict(wind_from="file", wind_file="a.txt"), dict(wind_file="b.txt"), False)):
            s = given(**base)
            self.assertEqual(settings.in_effect(dict(s, **changes)) == settings.in_effect(s), same, (base, changes))


class ProfileTests(projects_tests.PrepareBase):
    """The temperature with height that the user gives: 295 K, 6 K from 800 to 1000 m, 4 K per km above."""

    GIVEN = dict(theta_from="given", ground_theta=295.0, inversion_base=800.0, inversion_width=200.0, inversion_strength=6.0,
                 lapse_rate=4.0)

    def test_the_sounding(self):
        air = stability.log_law(8.0, 10.0, 0.1)
        self.assertAlmostEqual(air.speed(10.0), 8.0, places=12)
        self.assertAlmostEqual(air.speed(300.0) / 8.0, math.log(3001.0) / math.log(101.0), places=12)
        s = given(**self.GIVEN)
        heights, theta = settings.arriving_sounding(s, air, 1500.0, 0.0)
        np.testing.assert_allclose(heights, [0.0, 800.0, 1000.0, 1500.0, 3000.0])
        np.testing.assert_allclose(theta, [295.0, 295.0, 301.0, 303.0, 309.0])
        heights, theta = settings.arriving_sounding(s, air, 1500.0, 250.0)                      # the rim 250 m up
        np.testing.assert_allclose(np.interp([0.0, 250.0, 1050.0, 1250.0, 1500.0], heights, theta), [295.0, 295.0, 295.0, 301.0, 302.0])
        self.assertEqual(heights[-1], 3000.0)
        for theta0, air_name in ((290.0, "unstable"), (290.0, "stable")):       # one that starts inside the layer ends it there
            prof = stability.profile(4.0, 10.0, 0.1, 45.0, "length", -100.0 if air_name == "unstable" else 100.0, theta0)
            _, theta = stability.sounding(prof, 1500.0, 0.0, theta0, (50.0, 25.0, 5.0, 0.0))
            heights, plain = stability.sounding(prof, 1500.0, 0.0, theta0)
            self.assertLess(50.0, prof.zi)
            self.assertAlmostEqual(theta[-1] - 5.0, np.interp(50.0, heights, plain), delta=0.1)
            self.assertEqual(len(set(theta[-3:])), 1)
        for air_name, length in (("stable", 100.0), ("unstable", -100.0)):      # added to the layer that L describes
            s = given(**dict(self.GIVEN, air=air_name, obukhov_length=length, speed=4.0, ground="grass"))
            prof = settings.arriving_air(s, 0.1)
            ground = np.interp(2000.0, *stability.sounding(prof, 1500.0, 0.0, 295.0, (3000.0, 1.0, 0.0, 0.0)))
            heights, theta = settings.arriving_sounding(s, prof, 1500.0, 0.0)
            np.testing.assert_allclose(np.interp([790.0, 1000.0, 1500.0], heights, theta), [ground, ground + 6.0, ground + 8.0], atol=1e-9)
            self.assertTrue((ground > 295.05) == (air_name == "stable") and abs(ground - 295.0) < 5.0)

    def test_what_is_refused(self):
        for changes, name, words in (
                (dict(ground_theta=20.0), "ground_theta", "between 230 and 330 K"), (dict(ground_theta="warm"), "ground_theta", "a number"),
                (dict(inversion_base=49.0), "inversion_base", "between 50 and 5000 m"),
                (dict(inversion_width=5.0), "inversion_width", "between 10 and 2000 m"),
                (dict(inversion_strength=-1.0), "inversion_strength", "between 0 and 30 K"),
                (dict(lapse_rate=-6.5), "lapse_rate", "between 0 and 20 K per km"),
                (dict(inversion_strength=6.0, inversion_width=29.0), "inversion_width", "at least 30 m wide"),
                (dict(lapse_rate=0.0), "lapse_rate", "To be solved"),
                (dict(lapse_rate=0.0, inversion_strength=0.0, temperature="frozen"), "inversion_strength", "the same at every height"),
                (dict(lapse_rate=20.0, inversion_base=5000.0), "lapse_rate", "would rise by 64 K"),
                (dict(theta_from="guess"), "theta_from", "choose one of"), (dict(temperature="melted"), "temperature", "choose one of"),
                (dict(method="quick"), "method", "an inversion")):
            if name == "lapse_rate" and "rise" in words:
                changes = dict(changes, inversion_strength=18.0)
            found = settings.check(given(**dict(self.GIVEN, **changes)))
            self.assertEqual(list(found), [name], (changes, found))
            self.assertIn(words, found[name])
        for changes in (dict(inversion_width=30.0), dict(lapse_rate=0.0, temperature="frozen"), dict(inversion_strength=0.0), dict(temperature="frozen"),
                        dict(theta_from="auto", lapse_rate="?"), dict(wind_from="column", lapse_rate="?")):
            self.assertEqual(settings.check(given(**dict(self.GIVEN, **changes))), {}, changes)
        self.assertEqual(settings.check(given(theta_from="given")), {})                          # the values it starts from
        # a hill high enough takes the domain's top so far up that the rise is too large there
        why = settings.rise_refusal(given(**self.GIVEN), 15000.0, 0.0)
        self.assertIn("rise by 62 K up to the top of the domain, at 15000 m; at most 60 K", why)
        self.assertEqual(settings.rise_refusal(given(**self.GIVEN), 14000.0, 0.0), "")
        self.assertEqual(settings.rise_refusal(given(), 1.0e6, 0.0), "")
        s = given(**dict(self.GIVEN, air="stable", temperature="solved", speed=4.0))                 # 0.01 K/m below the rim counts
        prof = settings.arriving_air(s, 0.1)
        self.assertEqual(settings.rise_refusal(s, 12000.0, 2000.0), "")
        self.assertIn("would rise by", settings.rise_refusal(s, 12000.0, 2000.0, prof))
        self.assertEqual(settings.arriving_sounding(s, prof, 12000.0, 2000.0)[1][1], 315.0)
        s = given(temperature="solved", air="unstable")
        self.assertFalse(settings.solves_theta(s) or settings.asks_temperature(s))

    def test_the_domain_holds_the_inversion(self):
        """Its upper 30 % is damped: 1000 m of inversion top over a relief of 200 m needs 1715 m; solved, over a rim at 100 m, 1572 m."""
        s = given(**dict(self.GIVEN, temperature="frozen"))
        self.assertEqual([settings.domain_top(200.0), settings.domain_top(200.0, s), settings.domain_top(900.0, s)], [1000.0, 1800.0, 3600.0])
        self.assertEqual(settings.domain_top(200.0, dict(s, temperature="solved"), 100.0), 1600.0)

    def test_the_case(self):
        """Held, by the height above the ground; solved, by altitude, with a table that starts at the rim 400 m up."""
        projects_tests.hill(self.dir + "/hill.asc", height=-400.0)
        for how, name, rise in (("frozen", "frozen", 0.0), ("solved", "capped", 400.0)):
            self.assertFalse(self.prepare(temperature=how, direction=270.0, **self.GIVEN).result.errors)
            deck = self.deck()
            self.assertEqual((deck["abl.theta"], float(deck["forcing.theta0"]) if name == "capped" else 295.0), (name, 295.0))
            heights, theta = (np.array(deck[k].split(), dtype=float) for k in ("bc.theta_profile_z", "bc.theta_profile"))
            np.testing.assert_allclose(np.interp(rise + np.array([700.0, 1000.0, 1100.0]), heights, theta), [295.0, 301.0, 301.4], atol=0.15)
            self.assertGreaterEqual(float(deck["mesh.prob_hi"].split()[2]), 1400.0 / 0.7 - 1.0e-6)
            if how == "solved":
                rows = np.loadtxt(os.path.join(self.p.run_dir, deck["bc.inflow_file"].strip('"')))
                np.testing.assert_allclose(np.interp([700.0, 1000.0, 1100.0], rows[:, 0], rows[:, 3]), [295.0, 301.0, 301.4], atol=0.15)
                self.assertAlmostEqual(float(np.interp(10.0, rows[:, 0], np.hypot(rows[:, 1], rows[:, 2]))), 8.0, places=2)
                self.assertAlmostEqual(float(deck["bc.zhi_theta_grad"]), 0.004, places=9)

    def test_too_high_a_hill(self):
        projects_tests.hill(self.dir + "/hill.asc", height=2000.0)
        self.refused("would rise by .* at 8000 m", **dict(self.GIVEN, lapse_rate=9.0))
        self.assertFalse(self.prepare(**dict(self.GIVEN, lapse_rate=7.0)).result.errors)

    def test_the_words(self):
        self.assertIn("at 10 m, inversion of 6 K at 800 m.", settings.summary(given(place="B", **self.GIVEN)))


class AirCaseTests(projects_tests.PrepareBase):
    def table(self, deck):
        return np.loadtxt(os.path.join(self.p.run_dir, deck["bc.inflow_file"].strip('"')))

    def test_a_night_given_by_its_heat_flux(self):
        """The case takes the length that the flux has over the ground upwind, and the table has that profile."""
        self.assertFalse(self.prepare(air="stable", speed=4.0, strength_from="flux", heat_flux=-0.02, temperature="frozen").result.errors)
        deck = self.deck()
        z0 = float(deck["bc.inflow_z0"])
        prof = gryning.solve(4.0, 10.0, z0, heat_flux=-0.02, f=gryning.wind.coriolis_parameter(LAT))
        with open(self.p.case_file, encoding="utf-8") as handle:
            case = projects_tests.yaml.safe_load(handle)
        self.assertAlmostEqual(case["wind"]["obukhov_length"] * prof.inv_L, 1.0, delta=2e-3)
        rows = self.table(deck)
        for z in (5.0, 10.0, 80.0):
            self.assertAlmostEqual(float(np.interp(z, rows[:, 0], np.hypot(rows[:, 1], rows[:, 2]))), prof.speed(z), delta=0.02)

    def test_a_sunny_day(self):
        """Held, with the wind and the temperature of the same length; a sunny day over a valley is that over a plain."""
        tables = []
        for height in (400.0, -400.0):
            projects_tests.hill(self.dir + "/hill.asc", height=height)
            self.assertFalse(self.prepare(air="unstable", speed=5.0, obukhov_length=-100.0, direction=270.0).result.errors)
            deck = self.deck()
            self.assertEqual(deck["abl.theta"], "frozen")
            rows = self.table(deck)
            prof = gryning.solve(5.0, 10.0, float(deck["bc.inflow_z0"]), obukhov=-100.0, f=gryning.wind.coriolis_parameter(LAT))
            self.assertAlmostEqual(float(np.interp(50.0, rows[:, 0], np.hypot(rows[:, 1], rows[:, 2]))), prof.speed(50.0), delta=0.02)
            star = -flux_of(prof.ustar, -100.0) / prof.ustar
            fall = star / 0.41 * (math.log(5.0) - 2.0 * math.log((1.0 + math.sqrt(9.0)) / (1.0 + math.sqrt(2.6))))
            at = np.interp([10.0, 50.0], rows[:, 0], rows[:, 3])
            self.assertAlmostEqual(at[1] - at[0], fall, delta=0.02)
            self.assertAlmostEqual(rows[0, 3], 300.0, places=6)
            heights, theta = (np.array(deck[k].split(), dtype=float) for k in ("bc.theta_profile_z", "bc.theta_profile"))
            np.testing.assert_allclose(np.interp([10.0, 50.0], heights, theta), at, atol=0.02)
            tables.append(at)
        np.testing.assert_allclose(tables[0], tables[1], atol=0.03)

    def test_the_limit_over_the_sites_own_ground(self):
        """6 m/s is too much for 100 m over grass and not over water, where the friction velocity is less."""
        s = dict(speed=6.0, air="stable", obukhov_length=100.0)
        self.assertEqual(list(settings.check(given(ground="grass", **s))), ["air"])
        self.assertEqual(settings.check(given(ground="water", **s)), {})

    def test_what_the_ground_upwind_refuses(self):
        self.server.change = lambda codes: np.full_like(codes, 11)                       # water: 0.001 m
        self.refused("with this heat flux the wind at 10 m is at least", air="unstable", strength_from="flux", heat_flux=0.4, speed=3.0)
        got, why = prepare.upwind_roughness(self.p.settings, self.p.data_dir, self.server)
        self.assertIn("with this heat flux", why)


class ClockTests(projects_tests.PrepareBase):
    """The air from the date, the time and the clouds (steer_window/clock.py)."""
    SKY = dict(air="clock", utc_offset=-6.0, air_temperature=20.0, cloud_cover=0.1)
    DAY, NIGHT = "2026-07-15 14:00", "2026-07-15 23:00"

    def at(self, time, **changes):
        return dict(self.SKY, local_time=time, speed=4.0, **changes)

    def files(self, folder):
        """The deck's keys and every table beside it."""
        out = {}
        for name in sorted(os.listdir(folder)):
            if name.endswith(".dat"):
                out[name] = np.loadtxt(os.path.join(folder, name)).tolist()
        with open(os.path.join(folder, "inputs"), encoding="utf-8") as handle:
            out["inputs"] = [line.split("#")[0].rstrip() for line in handle if line.split("#")[0].strip()]
        return out

    def tool_air(self, hour, z0, speed=4.0):
        """The case tool's own answer for 2026-07-15, ``hour`` UTC of that day (over 24: the next)."""
        utc = datetime.datetime(2026, 7, 15) + datetime.timedelta(hours=hour)
        return tool.Air(utc, LAT, LON, 293.15, 0.1, 0.25, 1.0, 0.15, speed, 10.0, z0)

    def test_the_decks_are_the_case_tools(self):
        """By day, in a windy night and in a held one the deck is that of the case tool with the keys given by hand."""
        for ground in ("grass", "nlcd"):
            for time, hour, speed, kind in ((self.DAY, 20.0, 4.0, "unstable"), (self.NIGHT, 29.0, 8.0, "neutral"),
                                            (self.NIGHT, 29.0, 4.0, "stable")):
                with self.subTest(ground=ground, kind=kind):
                    asked = dict(self.at(time, ground=ground, temperature="frozen"), speed=speed)
                    self.assertFalse(self.prepare(**asked).result.errors)
                    got, z0 = self.files(self.p.run_dir), float(self.deck()["bc.inflow_z0"])
                    with open(self.p.case_file, encoding="utf-8") as handle:
                        raw = projects_tests.yaml.safe_load(handle)
                    self.assertEqual(raw.pop("stability"), {"time": time, "utc_offset": -6.0, "air_temperature": 20.0, "cloud_cover": 0.1})
                    if ground == "nlcd":
                        self.assertAlmostEqual(raw["wind"]["upstream_roughness"], z0, places=8)
                        z0 = raw["wind"]["upstream_roughness"]
                    air = self.tool_air(hour, z0, speed)
                    self.assertEqual(air.kind, kind)
                    if kind == "unstable":
                        raw["atmosphere"] = {"theta": "surface_flux", "surface_heat_flux": float("%.6g" % air.kinematic_flux)}
                    elif kind == "stable":
                        length = float("%.6g" % (1.0 / air.inverse_length))
                        prof = gryning.solve(speed, 10.0, z0, f=gryning.wind.coriolis_parameter(LAT), obukhov=length)
                        heights, theta = surface_air.sounding(prof, raw["domain"]["top"])
                        raw["wind"].update(profile="gryning", obukhov_length=length)
                        raw["atmosphere"] = {"theta": "frozen", "sounding": {"heights": [round(z, 3) for z in heights],
                                                                             "theta": [round(v, 5) for v in theta]}}
                    raw["case"]["name"] = "by_hand"
                    build(*validate(raw), self.p.folder, overwrite=True)
                    hand = os.path.join(self.p.folder, "by_hand")
                    self.assertEqual(self.files(hand), got)
                    shutil.rmtree(hand)

    def test_a_solved_night_is_that_of_its_length(self):
        """The window's own case of stable air with the Obukhov length of this time, over the rim and not from the case's zero."""
        for ground in ("grass", "nlcd"):
            with self.subTest(ground=ground):
                self.assertFalse(self.prepare(**self.at(self.NIGHT, ground=ground)).result.errors)
                got, deck = self.files(self.p.run_dir), self.deck()
                self.assertEqual(deck["abl.theta"], "capped")
                length = 1.0 / self.tool_air(29.0, float(deck["bc.inflow_z0"])).inverse_length
                self.prepare(air="stable", speed=4.0, obukhov_length=float("%.6g" % length), ground=ground)
                self.assertEqual(self.files(self.p.run_dir), got)

    def test_an_inversion_of_the_other_airs_has_no_part(self):
        """One given for neutral air before the choice was changed does not raise the domain or enter the case."""
        for time in (self.DAY, self.NIGHT):
            self.prepare(**self.at(time, ground="grass"))
            got = self.files(self.p.run_dir)
            self.prepare(**self.at(time, ground="grass", theta_from="given", inversion_base=4000.0, ground_theta=280.0))
            self.assertEqual(self.files(self.p.run_dir), got)

    def test_the_description_names_the_time(self):
        self.prepare(**self.at(self.NIGHT, ground="grass"))
        with open(self.p.case_file, encoding="utf-8") as handle:
            text = projects_tests.yaml.safe_load(handle)["case"]["description"]
        self.assertIn("air of 2026-07-15 23:00 (UTC-6, 20 °C, cloud cover 0.1). Stable air, Pasquill class E", text)

    def test_the_fields(self):
        good = dict(self.at(self.DAY), ground="grass")
        self.assertEqual(settings.check(given(**good)), {})
        for name, value, words in (("local_time", "", "year-month-day"), ("local_time", "15/07/2026 14:00", "year-month-day"),
                                   ("local_time", "2026-02-30 14:00", "year-month-day"), ("local_time", "1949-12-31 23:00", "1950 and 2050"),
                                   ("utc_offset", "", "must be a number"), ("utc_offset", -12.5, "between -12 and 14 h"),
                                   ("utc_offset", 14.5, "between -12 and 14 h"), ("air_temperature", "", "must be a number"),
                                   ("air_temperature", 293.0, "between -60 and 60 degrees C"), ("cloud_cover", 30.0, "between 0 and 1."),
                                   ("cloud_cover", -0.1, "between 0 and 1.")):
            got = settings.check(given(**dict(good, **{name: value})))
            self.assertEqual(list(got), [name])
            self.assertIn(words, got[name])
        for name, value in (("utc_offset", 14.0), ("utc_offset", -12.0), ("cloud_cover", 1.0), ("air_temperature", 60.0),
                            ("local_time", "2050-12-31 12:00")):
            self.assertEqual(settings.check(given(**dict(good, **{name: value}))), {}, (name, value))
        # nothing is guessed: a project that only chose the air asks for the rest
        self.assertEqual(sorted(settings.check(given(air="clock", ground="grass"))), ["air_temperature", "cloud_cover", "local_time", "utc_offset"])

    def test_a_night_too_calm(self):
        """L is under 10 m for 2 m/s over grass: refused, and the wind that is named is accepted and the one below it is not."""
        s = given(**dict(self.at(self.NIGHT, ground="grass"), speed=2.0))
        why = settings.check(s)
        self.assertEqual(list(why), ["local_time"])
        self.assertIn("Pasquill class F, Obukhov length 6.2 m", why["local_time"])
        self.assertIn("at least 2.4 m/s", why["local_time"])
        self.assertEqual(settings.check(dict(s, speed=2.4)), {})
        self.assertIn("local_time", settings.check(dict(s, speed=2.3)))
        self.assertGreaterEqual(1.0 / self.tool_air(29.0, 0.1, 2.4).inverse_length, 10.0)
        self.assertLess(1.0 / self.tool_air(29.0, 0.1, 2.3).inverse_length, 10.0)
        self.assertEqual(settings.check(dict(s, local_time=self.DAY)), {})
        self.refused("too calm", **dict(self.at(self.NIGHT), speed=1.0))                   # and over the land cover's roughness
        self.assertIn("too calm", prepare.upwind_roughness(self.p.settings, self.p.data_dir, self.server)[1])

    def test_the_least_wind_of_a_wind_given_high_up(self):
        """At 100 m the profile must reach the height too: the wind named is accepted, and the one below it is not."""
        for speed, why in ((1.4, "too calm"), (6.3, "does not reach 100 m")):
            s = given(**dict(self.at(self.NIGHT, ground="grass", height=100.0), speed=speed, cloud_cover=0.0))
            got = settings.check(s)["local_time"]
            self.assertIn(why, got)
            self.assertIn("at a lower height such as 10 m", got)
            least = float(re.search(r"at least ([\d.]+) m/s", got).group(1))
            self.assertEqual(settings.check(dict(s, speed=least)), {})
            self.assertIn("local_time", settings.check(dict(s, speed=round(least - 0.1, 1))))

    def test_values_on_the_way_to_others(self):
        """What is typed on the way is refused beside its own field, and raises nothing: the project is saved with it."""
        for z0 in (0.0, -0.05, "", 1.0e9):
            for air, length in (("clock", 100.0), ("stable", 100.0), ("unstable", -100.0)):
                for time in (self.DAY, self.NIGHT):
                    s = given(**dict(self.at(time, ground="other", z0=z0, obukhov_length=length), air=air))
                    self.assertEqual(list(settings.check(s)), ["z0"], (z0, air, time))
        for name, value in (("air_temperature", -273.15), ("cloud_cover", -0.1), ("cloud_cover", 30.0)):
            for time in (self.DAY, self.NIGHT):
                s = given(**dict(self.at(time, ground="grass"), **{name: value}))
                self.assertEqual(list(settings.check(s)), [name])
                self.assertFalse(settings.asks_temperature(s))
                settings.in_effect(s)

    def test_a_wind_on_the_way_to_another(self):
        """A speed or a height out of its range is refused without the night's balance, which takes seconds to fail on it."""
        for name, value in (("speed", 0.0), ("speed", -3.0), ("speed", 1.0e300), ("speed", ""), ("height", 0.0), ("height", -5.0)):
            s = given(**dict(self.at(self.NIGHT, ground="grass"), **{name: value}))
            with mock.patch.object(clock, "air", side_effect=AssertionError("the balance of a wind that is not right")):
                self.assertEqual(list(settings.check(s)), [name], value)
                self.assertTrue(settings.asks_temperature(s))
                settings.in_effect(s)

    def test_a_setting_that_is_not_asked(self):
        """The temperature with height is not on the page with the air of a time, so a wrong one cannot stop the run."""
        s = given(**self.at(self.NIGHT, ground="grass", theta_from="x"))
        self.assertEqual(settings.check(s), {})
        self.assertEqual(list(settings.check(dict(s, air="neutral"))), ["theta_from"])

    def test_the_wind_at_10_m_of_the_profile_that_arrives(self):
        """6.1 m/s at 80 m: 2.4 m/s at 10 m in the ground's balance, under 2 m/s in the profile of the case."""
        s = given(**dict(self.at("2026-07-15 23:00", ground="grass", height=80.0), speed=6.1, cloud_cover=0.0))
        self.assertGreater(clock.air(s, 0.1).speed_10m, 2.3)
        self.assertLess(settings.arriving_air(clock.with_length(s, 0.1), 0.1).speed(10.0), 2.0)
        self.assertIn("With less than 2 m/s at 10 m in stable air", clock.warning(s, 0.1))

    def test_the_time_as_it_was_read(self):
        self.assertEqual(clock.section(given(**self.at(" 2026-07-15\n14:00")))["time"], self.DAY)
        self.assertIn("air of 2026-07-15 14:00:30 (", clock.label(given(**self.at("2026-07-15T14:00:30"))))

    def test_near_the_equator(self):
        """Stable air has no known depth there; the day's log law needs none."""
        s = dict(given(**self.at(self.NIGHT, ground="grass")), lat=15.0)
        self.assertIn("at least 20 degrees", settings.check(s)["local_time"])
        self.assertEqual(settings.check(dict(s, local_time=self.DAY)), {})

    def test_more_cooling_than_a_length_typed_by_hand_may_have(self):
        """Over 1 m of roughness the night's own balance gives 0.053 K m/s, over the 0.048 that bounds a length typed by hand."""
        s = dict(self.at(self.NIGHT, ground="other", z0=1.0), speed=4.5)
        air = self.tool_air(29.0, 1.0, 4.5)
        self.assertLess(air.kinematic_flux, stability.FLUXES["stable"][0])
        self.assertIn("air", settings.check(given(**dict(s, air="stable", obukhov_length=1.0 / air.inverse_length))))
        self.assertFalse(self.prepare(**s).result.errors)
        self.assertEqual(self.deck()["abl.theta"], "capped")

    def test_what_is_asked_and_what_counts(self):
        day, night = given(**self.at(self.DAY)), given(**self.at(self.NIGHT))
        self.assertEqual([settings.asks_temperature(s) for s in (day, night)], [False, True])
        effect = settings.in_effect
        self.assertEqual(effect(day), effect(dict(day, obukhov_length=20.0, theta_from="given", temperature="frozen", strength_from="flux")))
        self.assertNotEqual(effect(night), effect(dict(night, temperature="frozen")))
        for name, value in (("local_time", self.NIGHT), ("utc_offset", -7.0), ("air_temperature", 5.0), ("cloud_cover", 0.5)):
            self.assertNotEqual(effect(day), effect(dict(day, **{name: value})), name)
            self.assertEqual(effect(given()), effect(given(**{name: value})), name)
        windy = given(**dict(self.at(self.NIGHT, ground="grass", width_km=2.0, length_km=13.0, detail="coarse"), speed=9.0))
        self.assertFalse(settings.asks_temperature(windy))                        # neutral over this ground: nothing to hold
        self.assertEqual(settings.check(dict(windy, temperature="frozen")), {})
        self.assertEqual(effect(windy), effect(dict(windy, temperature="frozen")))
        self.assertTrue(settings.asks_temperature(dict(windy, speed=4.0)))
        self.assertIn("the air of a date and time", settings.quick_refusal(day))
        self.assertIn("method", settings.check(dict(day, method="quick", ground="grass")))
        self.assertIn("too few", settings.narrow_refusal(dict(night, temperature="frozen", width_km=2.0, length_km=13.0, detail="coarse")))
        self.assertIn("air of 2026-07-15 14:00 (UTC-6, 20 °C, cloud cover 0.1)", settings.summary(day))

    def test_the_words(self):
        day, night = given(**self.at(self.DAY)), given(**self.at(self.NIGHT))
        self.assertEqual(clock.words(day, 0.1), "Unstable air, Pasquill class B. The sun is 68° above the horizon. The ground warms the "
                                                "air by 217 W/m² (0.18 K m/s).")
        self.assertIn("Stable air, Pasquill class E. The sun is 16° below", clock.words(night, 0.1))
        self.assertIn("cools the air by 36 W/m² (0.03 K m/s), Obukhov length 66.9 m.", clock.words(night, 0.1))
        self.assertIn("which the run leaves out.", clock.words(dict(night, speed=8.0), 0.1))
        self.assertIn("The class alone would give unstable air, but the ground cools it", clock.words(dict(day, local_time="2026-07-15 20:20"), 0.1))
        for s, z0, words in ((dict(day, utc_offset=6.0), 0.1, "UTC-8"), (dict(day, speed=1.5), 0.1, "less than 2 m/s"),
                             (day, 0.1, "steep hills"), (night, 0.1, "upper estimate")):
            self.assertIn(words, clock.warning(s, z0))
        self.assertNotIn("UTC", clock.warning(day, 0.1))
        self.assertIn("is UTC+0.", clock.warning(dict(day, lon=-2.0, utc_offset=8.0), 0.1))
        self.assertNotIn("UTC", clock.warning(dict(day, lon=-175.2, lat=-21.1, utc_offset=13.0), 0.1))          # Tonga, over the date line
        self.assertIn("that of land", clock.warning(dict(day, ground="water"), 0.001))
        self.assertNotIn("that of land", clock.warning(day, 0.1))
        self.assertNotIn("less than", clock.warning(day, 0.1))
        self.assertEqual(clock.warning(dict(night, speed=8.0), 0.1), "")


class OldProjectTests(projects_tests.PrepareBase):
    def test_a_project_of_the_version_before(self):
        """Without the new settings a square area opens with its result, but not that of stable air: its temperature is another now."""
        new = ("length_km", "strength_from", "obukhov_length", "heat_flux", "theta_from", *settings.PROFILE, *clock.FIELDS)
        for air, status, new in (("neutral", "not steady", new), ("stable", "changed", new), ("neutral", "not steady", clock.FIELDS),
                                 ("stable", "not steady", clock.FIELDS)):
            self.p.settings = given(air=air, speed=4.0, width_km=6.0, length_km=6.0)
            self.p.save()
            path = os.path.join(self.p.folder, "steer_project.json")
            with open(path, encoding="utf-8") as handle:
                data = json.load(handle)
            data["settings"] = {k: v for k, v in data["settings"].items() if k not in new}
            data.update(ran=dict(data["settings"]), status="not steady", plotfile="plt00001")
            with open(path, "w", encoding="utf-8") as handle:
                json.dump(data, handle)
            os.makedirs(os.path.join(self.p.run_dir, "plt00001"), exist_ok=True)
            with open(os.path.join(self.p.run_dir, "plt00001", "Header"), "w", encoding="utf-8"):
                pass
            got = project.load(self.p.folder)
            self.assertEqual((got.error, got.shown_status(), settings.area(got.settings)), ("", status, (6000.0, 6000.0)))


class AreaTests(projects_tests.PrepareBase):
    def test_the_domain(self):
        """The rim is one distance on every side, 0.12 of the domain's mean size: 6 km by 2 km gets 632 m."""
        s = given(width_km=6, length_km=2)
        np.testing.assert_allclose(settings.domain_size(s), [6000.0 + 1263.157895, 2000.0 + 1263.157895], rtol=1e-9)
        case = settings.case_description(s, "t", {"terrain": "t", "roughness": "l", "upstream": "l"}, 100.0)
        self.assertEqual(case["domain"]["half_width"], [0.5 * side for side in settings.domain_size(s)])
        border = case["terrain"]["border"]
        self.assertAlmostEqual(border["flat_width"] + border["slope_width"], 0.5 * 1263.157895, places=5)
        self.assertIn("6 km by 2 km", settings.summary(dict(s, place="B")))
        old = {k: v for k, v in given(width_km=9).items() if k != "length_km"}                   # saved when the area was square
        self.assertEqual(settings.area(settings.complete(old)), (9000.0, 9000.0))

    def test_the_deck(self):
        got = self.prepare(width_km=6, length_km=2, direction=270.0)
        self.assertFalse(got.result.errors)
        deck = self.deck()
        low, high = (np.array(deck[k].split(), dtype=float) for k in ("mesh.prob_lo", "mesh.prob_hi"))
        np.testing.assert_allclose((high - low)[:2], settings.domain_size(self.p.settings), rtol=1e-5)
        cells = np.array(deck["mesh.n_cell"].split(), dtype=float)[:2]
        self.assertAlmostEqual(settings.spacing(self.p.settings, "coarse"), max((high - low)[:2] / cells), delta=0.01)

    def test_an_area_too_narrow_for_the_detail(self):
        """20 km by 2 km at coarse detail is 24 cells across. Held air needs a coarser grid of 16 or more before it: the page says so."""
        for air, refused in ((dict(air="unstable", obukhov_length=-100.0), True), (dict(air="stable", temperature="frozen"), True),
                             (dict(theta_from="given", temperature="frozen"), True), (dict(), False), (dict(air="stable"), False),
                             (dict(theta_from="given"), False)):
            for sizes in (dict(width_km=20, length_km=2), dict(width_km=2, length_km=20)):
                found = settings.check(given(speed=4.0, ground="grass", detail="coarse", **dict(air, **sizes)))
                self.assertEqual(list(found), ["detail"] if refused else [], air)
                self.assertIn("only 24 cells across", found.get("detail", "only 24 cells across"))
                self.assertEqual(settings.check(given(speed=4.0, ground="grass", detail="medium", **dict(air, **sizes))), {})
        self.assertEqual(settings.check(given(speed=4.0, ground="grass", detail="coarse", air="stable", temperature="frozen", width_km=12, length_km=2)), {})
        self.assertFalse(self.prepare(speed=4.0, air="stable", temperature="frozen", width_km=8, length_km=2).result.errors)

    def test_the_rim_of_each_side(self):
        """On a slope up to the east the ground between the area and the domain's west face is that of the X sizes."""
        s = given(detail="coarse", terrain_file=self.dir + "/slope.asc", width_km=6, length_km=2)
        projects_tests.hill(s["terrain_file"], height=0.0, slope=0.1)
        middle = 0.1 * 0.5 * (3000.0 + 0.5 * 7263.157895)
        for direction, level in ((270.0, 1500.0 - middle), (90.0, 1500.0 + middle), (0.0, 1500.0)):
            self.assertAlmostEqual(prepare.rim_level(dict(s, direction=direction), s["terrain_file"]), level, delta=8.0)

    def test_the_map_is_the_longer_sides_square(self):
        path = projects_tests.hill(self.dir + "/hill.asc")
        for sizes in ((6, 2), (2, 6), (6, 6)):
            ground = prepare.map_ground(given(width_km=sizes[0], length_km=sizes[1]), path)
            self.assertAlmostEqual(ground.x[-1], 0.5 * 1.45 * 6000.0 / 0.76, places=6)
            self.assertAlmostEqual(ground.y[-1], ground.x[-1], places=6)


class AreaResultTests(projects_tests.ResultBase):
    """The made-up run, with an area and cells that are not square."""

    def setUp(self):
        super().setUp()
        self.r = results.Results(self.p)

    def test_the_two_halves(self):
        self.p.ran["length_km"] = self.p.ran["width_km"] * 0.5
        r = results.Results(self.p)
        i, j = r.inside()
        self.assertGreater(r.x[i].size, r.y[j].size)
        self.assertTrue(np.all(np.abs(r.y[j]) <= 0.5 * r.half[0]))
        r.read(0.0, r.half[1] * 0.99, 10.0)
        with self.assertRaisesRegex(results.ResultError, "outside the area"):
            r.read(0.0, r.half[1] * 1.01, 10.0)

    def test_cells_that_are_not_square(self):
        x, y = np.arange(6) * 12.0 + 6.0, np.arange(9) * 10.0 + 5.0
        xs, ys = results.square_cells(x, y)
        np.testing.assert_allclose(xs, np.arange(7) * 10.0 + 5.0)               # 72 m hold 7 cells of 10 m
        np.testing.assert_allclose(ys, y)
        self.assertIsNone(results.square_cells(x, x))
        r = self.r
        r.y = r.y * 1.2
        r.half = (r.half[0], r.half[1] * 1.2)
        slope = 0.01 * r.x[:, None] + 0.02 * r.y[None, :]
        r.at(10.0)["u"] = 8.0 + slope
        r.at(10.0)["v"] = 0.0 * slope
        files = r.export("grid", os.path.join(self.dir, "out"), "a", 10.0)
        with open([f for f in files if f.endswith("a_vel.asc")][0], encoding="utf-8") as handle:
            head = dict(handle.readline().split() for _ in range(6))
            rows = np.array([line.split() for line in handle], dtype=float)
        step = float(r.x[1] - r.x[0])
        self.assertAlmostEqual(float(head["cellsize"]), step, places=6)
        origin = grids.case_georeference(self.p.run_dir).origin
        px = float(head["xllcorner"]) - origin[0] + step * (np.arange(rows.shape[1]) + 0.5)
        py = float(head["yllcorner"]) - origin[1] + step * (np.arange(rows.shape[0]) + 0.5)
        inner = (slice(1, -1), slice(1, -1))
        np.testing.assert_allclose(rows[::-1][inner], (8.0 + 0.01 * px[None, :] + 0.02 * py[:, None])[inner], atol=2e-3)


class AxesTests(unittest.TestCase):
    def setUp(self):
        east, north, zone, south = geo.latlon_to_utm(LAT, LON)
        self.site = axes.Site((float(east), float(north)), zone, south)

    def test_there_and_back(self):
        for system in ("degrees", "centre", "utm"):
            a, b = self.site.named(system, 1234.5, -987.6)
            np.testing.assert_allclose(self.site.placed(system, float(a), float(b)), (1234.5, -987.6), atol=2e-3)
        lon, lat = self.site.named("degrees", 0.0, 0.0)
        np.testing.assert_allclose((lat, lon), (LAT, LON), atol=1e-8)
        self.assertEqual(self.site.placed("degrees", LON, 180.0 - LAT), (0.0, math.inf))                # not over the pole
        self.assertEqual(self.site.named("utm", 10.0, 20.0), (self.site.origin[0] + 10.0, self.site.origin[1] + 20.0))

    def test_ticks_stand_where_the_meridian_meets_the_line(self):
        for at in (-9000.0, 0.0, 9000.0):
            places, texts = self.site.ticks("degrees", "x", -10000.0, 10000.0, at)
            self.assertTrue(4 <= len(texts) <= 9, texts)
            for x, text in zip(places, texts):
                self.assertAlmostEqual(float(self.site.named("degrees", x, at)[0]), float(text), places=6)
        moved = self.site.ticks("degrees", "x", -1.0e4, 1.0e4, 9000.0)[0][0] - self.site.ticks("degrees", "x", -1.0e4, 1.0e4, -9000.0)[0][0]
        west = float(self.site.ticks("degrees", "x", -1.0e4, 1.0e4, 0.0)[1][0])
        turn = math.radians(float(geo.grid_convergence(LAT, west, 12)))
        self.assertAlmostEqual(moved, -18000.0 * math.tan(turn), delta=3.0)           # the meridians lean by the convergence
        places, texts = self.site.ticks("degrees", "y", -2000.0, 2000.0, -2000.0)
        for y, text in zip(places, texts):
            self.assertAlmostEqual(float(self.site.named("degrees", -2000.0, y)[1]), float(text), places=6)

    def test_ticks_in_metres(self):
        places, texts = self.site.ticks("centre", "x", -2000.0, 2000.0, 0.0)
        self.assertEqual((list(places), texts), ([500.0 * n for n in range(-4, 5)], ["%d" % (500 * n) for n in range(-4, 5)]))
        places, texts = self.site.ticks("utm", "y", -2000.0, 2000.0, 0.0)
        np.testing.assert_allclose([float(t) - self.site.origin[1] for t in texts], places, atol=1e-6)
        self.assertTrue(all(float(t) % 500.0 == 0.0 for t in texts))

    def test_across_the_date_line(self):
        east, north, zone, south = geo.latlon_to_utm(-17.0, 179.99)
        site = axes.Site((float(east), float(north)), zone, south)
        places, texts = site.ticks("degrees", "x", -5000.0, 5000.0, 0.0)
        self.assertTrue(np.all(np.diff(places) > 0.0) and all(-180.0 <= float(t) <= 180.0 for t in texts))
        self.assertTrue(any(float(t) < 0.0 for t in texts) and any(float(t) > 0.0 for t in texts))
        self.assertIn("longitude -179.9", site.words("degrees", 5000.0, 0.0))
        for lon in (float(site.named("degrees", 5000.0, 0.0)[0]), -179.963):
            self.assertAlmostEqual(site.placed("degrees", lon, -17.0)[0] / 5000.0, 1.0, delta=0.01)
            self.assertLess(abs(site.placed("degrees", lon, -17.0)[1]), 100.0)             # a parallel is not quite along x
        self.assertEqual(site.label("utm", "y"), "Northing, UTM zone 60S (m)")

    def test_no_place_on_the_earth(self):
        site = axes.Site()
        self.assertEqual(site.named("centre", 1.0, 2.0), (1.0, 2.0))
        for system in ("degrees", "utm"):
            with self.assertRaisesRegex(axes.PlaceError, "Choose the distance from the centre"):
                site.ticks(system, "x", -1.0, 1.0, 0.0)

    def test_the_words(self):
        self.assertEqual(self.site.words("centre", y=-30.0), "30 m south of the centre")
        self.assertEqual(self.site.words("centre", 20.0, 0.0), "20 m east and 0 m north of the centre")
        self.assertEqual(self.site.words("utm", x=20.0), "easting %.0f m" % (self.site.origin[0] + 20.0))
        self.assertEqual(self.site.words("degrees", 0.0, 0.0), "latitude %.5f, longitude %.5f" % (LAT, LON))


if __name__ == "__main__":
    unittest.main()
