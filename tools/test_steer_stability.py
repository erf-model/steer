"""Tests of the arriving air from the date, the time and the clouds (tools/steer_case/stability.py, ``stability`` in the
case description; CTest steer_stability_selftest).

The class is held to WindNinja's table, copied by hand from its stability.cpp; the heat flux and the Obukhov length to
numbers worked in the test; and the case to the one that gives the same air by its own keys.

    cd tools && python3 -m unittest -v test_steer_stability
"""
import contextlib
import copy
import datetime
import io
import math
import os
import sys
import tempfile
import types
import unittest

import numpy as np
import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from steer_case import CaseError, build, gryning, resolve, stability, surface_air, validate  # noqa: E402
from steer_case import slope_wind, wind  # noqa: E402
from steer_library import stations  # noqa: E402
from test_steer_case import base_case, changed  # noqa: E402

LAT, LON = 40.0, -105.3
NIGHT, NOON, DAWN = "2026-07-15 02:00", "2026-07-15 13:00", "2026-07-15 06:30"
RHO_CP = 101325.0 / (287.05 * 293.15) * 1006.0          # J/m3/K at 20 degrees C


def air_case(time=NIGHT, **changes):
    out = changed(base_case(), domain__center_lat_lon=[LAT, LON], domain__top=1500.0, domain__half_width=[4000.0],
                  wind__speed=4.0, wind__height=10.0, surface__roughness=0.1, stability={"time": time, "utc_offset": -6, "air_temperature": 20.0})
    out["wind"].pop("profile", None)
    return changed(out, **changes)


def plan_of(raw):
    return resolve(*validate(raw), ".")


def problems_of(raw):
    try:
        plan_of(raw)
    except CaseError as err:
        return err.problems
    return []


class ClassTests(unittest.TestCase):
    def test_the_table_of_windninja(self):
        """Stability::SetAlphaField: (Qsw above, the first class, then (from this wind on, class))."""
        table = [(600.001, 0.0, "A", [(2.0, "AB"), (3.0, "B"), (5.0, "C")]),
                 (1000.0, 1.0, "A", [(2.0, "AB"), (3.0, "B"), (5.0, "C")]),
                 (600.0, 0.0, "AB", [(2.0, "B"), (3.0, "BC"), (5.0, "CD"), (6.0, "D")]),
                 (350.001, 0.9, "AB", [(2.0, "B"), (3.0, "BC"), (5.0, "CD"), (6.0, "D")]),
                 (350.0, 0.0, "B", [(2.0, "C"), (5.0, "D")]),
                 (0.001, 1.0, "B", [(2.0, "C"), (5.0, "D")]),
                 (0.0, 0.501, "E", [(3.0, "D")]),
                 (0.0, 1.0, "E", [(3.0, "D")]),
                 (0.0, 0.5, "F", [(3.0, "E"), (5.0, "D")]),
                 (0.0, 0.0, "F", [(3.0, "E"), (5.0, "D")])]
        for shortwave, cloud, first, steps in table:
            for speed in np.arange(0.0, 12.0, 0.25):
                expected = first
                for start, name in steps:
                    if speed >= start:
                        expected = name
                self.assertEqual(stability.pasquill_class(shortwave, cloud, float(speed)), expected, (shortwave, cloud, speed))

    def test_the_kinds_of_the_classes(self):
        self.assertEqual(set(stability.UNSTABLE), {"A", "AB", "B", "BC", "C", "CD"})
        self.assertEqual(set(stability.STABLE), {"E", "F"})

    def test_the_wind_of_the_class_is_at_10_m(self):
        """By day the neutral log law's: 6 m/s at 50 m over 0.1 m is 4.45 m/s at 10 m, B where 6 m/s is C. At night the law of
        stable air: 8 m/s at 80 m over 0.03 m is E, where the log law's 5.9 m/s would be D."""
        air = plan_of(air_case(NOON, wind__speed=6.0, wind__height=50.0)).air
        self.assertAlmostEqual(air.speed_10m, 6.0 * math.log(101.0) / math.log(501.0), places=12)
        self.assertEqual((air.name, plan_of(air_case(NOON, wind__speed=6.0)).air.name), ("B", "C"))
        air = plan_of(air_case(wind__speed=8.0, wind__height=80.0, surface__roughness=0.03)).air
        self.assertEqual((air.name, air.kind), ("E", "stable"))
        self.assertAlmostEqual(air.speed_10m, 3.3, delta=0.05)
        same = plan_of(air_case(wind__speed=air.speed_10m, surface__roughness=0.03)).air      # the same night from its 10 m wind
        self.assertAlmostEqual(same.inverse_length / air.inverse_length, 1.0, places=6)
        self.assertAlmostEqual(same.flux / air.flux, 1.0, places=6)


class StrengthTests(unittest.TestCase):
    def test_the_heat_flux_of_a_summer_noon(self):
        """The energy balance by hand from the sun's height, which test_steer_slope_wind.py holds to published examples."""
        air = plan_of(air_case(NOON, stability__cloud_cover=0.3)).air
        self.assertAlmostEqual(air.elevation, 71.6, delta=0.3)             # 90 - 40 + 21.5, seven minutes before the noon
        light = math.sin(math.radians(air.elevation)) * 1367.0 / 1353.0 * 0.9674      # the sun is farthest in July
        shortwave = (990.0 * light - 30.0) * (1.0 - 0.75 * 0.3 ** 3.4)
        self.assertAlmostEqual(air.shortwave / shortwave, 1.0, delta=1e-3)
        t = 293.15
        net = (0.75 * air.shortwave + 5.31e-13 * t ** 6 - 5.67e-8 * t ** 4 + 60.0 * 0.3) / 1.12
        self.assertAlmostEqual(air.flux, 0.5 * 0.85 * net, places=8)
        self.assertAlmostEqual(air.kinematic_flux, air.flux / RHO_CP, places=12)
        self.assertEqual((air.kind, air.inverse_length), ("unstable", None))

    def test_the_night_obeys_its_own_equations(self):
        """From Qh and L alone: u* and the log law of stable air, the temperature scale, and L."""
        for speed, cloud, z0, temperature in ((4.0, 0.0, 0.1, 20.0), (3.2, 0.4, 0.03, -5.0), (2.9, 0.8, 0.3, 10.0)):
            raw = air_case(wind__speed=speed, surface__roughness=z0, stability__cloud_cover=cloud,
                           stability__air_temperature=temperature)
            air, t = plan_of(raw).air, temperature + 273.15
            flux, inv_l = air.flux / (101325.0 / (287.05 * t) * 1006.0), air.inverse_length
            ustar = (-flux * 0.4 * 9.81 / (t * inv_l)) ** (1.0 / 3.0)
            psi = -17.0 * (math.exp(-0.29 * z0 * inv_l) - math.exp(-0.29 * (10.0 + z0) * inv_l))
            self.assertAlmostEqual(0.4 * speed / (math.log((10.0 + z0) / z0) - psi) / ustar, 1.0, places=6)
            v, d3 = ustar / 50.0, (96.0 - 60.0 * cloud) / 2870.0
            a = 15.0 * v ** 2 + 6600.0 * v ** 3
            self.assertAlmostEqual(-flux / ustar / (t * (math.sqrt(a ** 2 + d3 * v ** 2 + 1.55 * v ** 3) - a)), 1.0, places=6)
            self.assertEqual(air.kind, "stable")

    def test_the_time_is_local(self):
        """02:00 at UTC-6 is 08:00 UTC, which at Greenwich's longitude is day."""
        self.assertLess(plan_of(air_case()).air.elevation, -20.0)
        self.assertGreater(plan_of(air_case(domain__center_lat_lon=[LAT, 0.0])).air.elevation, 30.0)

    def test_the_ground_keys_reach_the_heat_flux(self):
        base = plan_of(air_case(NOON)).air
        for key, value, factor in (("bowen_ratio", 3.0, 1.5), ("ground_heat_fraction", 0.575, 0.5)):
            self.assertAlmostEqual(plan_of(air_case(NOON, **{"stability__" + key: value})).air.flux / base.flux, factor, places=9)
        dark = plan_of(air_case(NOON, stability__albedo=0.1)).air
        self.assertAlmostEqual(dark.flux - base.flux, 0.425 * 0.15 * base.shortwave / 1.12, places=8)


class CaseTests(unittest.TestCase):
    def setUp(self):
        self.folder = tempfile.TemporaryDirectory()
        self.addCleanup(self.folder.cleanup)

    def files(self, raw, name):
        """{file: text} of the decks and the table of a case written, and its result."""
        case, given = validate(changed(raw, case__name=name, case__output_dir=self.folder.name))
        with contextlib.redirect_stdout(io.StringIO()):
            result = build(case, given, self.folder.name)
        self.assertEqual((result.errors, result.warnings), (0, 0), result.findings)
        out = {}
        for rel in ("inputs", "gryning_table.dat"):
            path = os.path.join(result.case_dir, rel)
            if os.path.exists(path):
                with open(path, encoding="utf-8") as handle:
                    out[rel] = "".join(line for line in handle if name not in line)
        return out, result

    def resolved(self, result):
        with open(os.path.join(result.case_dir, "case_resolved.yaml"), encoding="utf-8") as handle:
            return yaml.safe_load(handle)

    def test_day_is_the_case_with_its_heat_flux(self):
        got, result = self.files(air_case(NOON), "auto")
        by_hand = air_case()
        del by_hand["stability"]
        flux = float("%.6g" % plan_of(air_case(NOON)).air.kinematic_flux)
        want, _ = self.files(changed(by_hand, atmosphere__theta="surface_flux", atmosphere__surface_heat_flux=flux), "hand")
        self.assertEqual(got, want)
        self.assertIn("bc.surface_heat_flux", got["inputs"])
        self.assertNotIn("gryning_table.dat", got)
        text = "\n".join(result.notes)
        self.assertIn("Pasquill class B, unstable air", text)
        self.assertIn("atmosphere.surface_heat_flux = %g" % flux, text)
        self.assertEqual(self.resolved(result)["atmosphere"]["theta"], "surface_flux")
        self.assertEqual(self.resolved(result)["stability"]["time"], NOON + ":00")

    def test_night_is_the_case_with_its_length_and_sounding(self):
        got, result = self.files(air_case(), "auto")
        length = float("%.6g" % (1.0 / plan_of(air_case()).air.inverse_length))
        prof = gryning.solve(4.0, 10.0, 0.1, obukhov=length, f=wind.coriolis_parameter(LAT))
        # Dyer's stable layer up to L, 0.01 K/m to 1000 m, 0.0033 K/m above
        star = prof.ustar ** 2 * 300.0 / (0.41 * 9.81 * length)
        heights, theta = [0.0, length, 1000.0, 1500.0], [300.0]
        for a, b, slope in ((0.0, length, 5.0 * star / (0.41 * length)), (length, 1000.0, 0.01), (1000.0, 1500.0, 0.0033)):
            theta.append(theta[-1] + slope * (b - a))
        by_hand = air_case()
        del by_hand["stability"]
        sounding = {"heights": [round(z, 3) for z in heights] + [3000.0],
                    "theta": [round(t, 5) for t in theta] + [round(theta[-1] + 0.0033 * 1500.0, 5)]}
        want, _ = self.files(changed(by_hand, wind__profile="gryning", wind__obukhov_length=length, atmosphere__theta="frozen",
                                     atmosphere__sounding=sounding), "hand")
        self.assertEqual(got, want)
        self.assertIn("gryning_table.dat", got)
        self.assertIn("Pasquill class E, stable air", "\n".join(result.notes))
        self.assertEqual(self.resolved(result)["wind"]["obukhov_length"], length)

    def test_a_patch_has_the_air_of_its_parent(self):
        """The patch holds the parent's temperature, or has its heat flux; the deck checker finds nothing."""
        for time, line in ((NIGHT, "abl.theta = frozen"), (NOON, "bc.surface_stability = heat_flux")):
            raw = air_case(time, domain__half_width=[2000.0], mesh__cell_size=100.0,
                           nests=[{"name": "a", "center": None, "half_width": 400.0}])
            raw["nests"][0]["center"] = list(plan_of(changed(raw, nests=[])).frame.center)
            _, result = self.files(raw, "nest" + time[-5:-3])
            with open(os.path.join(result.case_dir, "nest_a", "inputs"), encoding="utf-8") as handle:
                self.assertIn(line, " ".join(handle.read().split()))

    def test_a_windy_night_is_the_case_without_the_section(self):
        got, result = self.files(air_case(wind__speed=8.0), "auto")
        by_hand = air_case(wind__speed=8.0)
        del by_hand["stability"]
        self.assertEqual(got, self.files(by_hand, "hand")[0])
        self.assertIn("neutral air by its class", "\n".join(result.notes))

    def test_a_wind_library_sees_that_the_air_is_not_neutral(self):
        for time, theta in ((NIGHT, "frozen"), (NOON, "surface_flux")):
            _, result = self.files(air_case(time), "lib" + theta)
            library = types.SimpleNamespace(folder=os.path.join(result.case_dir, "library"))
            with self.assertRaisesRegex(stations.LibraryError, "atmosphere.theta: " + theta):
                stations.check_case(library)

    def test_sunrise_is_neutral(self):
        """The sun is up (class C), and the ground still cools the air."""
        plan = plan_of(air_case(DAWN))
        self.assertGreater(plan.air.shortwave, 0.0)
        self.assertLess(plan.air.flux, 0.0)
        self.assertEqual((plan.air.name, plan.air.by_class, plan.air.kind, plan.theta), ("C", "unstable", "neutral", "neutral"))
        self.assertIn("ground cools the air", " ".join(plan.air_notes))

    def test_a_hot_overcast_night_is_neutral(self):
        """At 45 degrees C under cloud the balance warms the air; the class is E."""
        plan = plan_of(air_case(wind__speed=2.0, stability__air_temperature=45.0, stability__cloud_cover=1.0))
        self.assertEqual((plan.air.name, plan.air.by_class, plan.air.kind), ("E", "stable", "neutral"))
        self.assertGreater(plan.air.flux, 0.0)
        self.assertIn("ground warms the air", " ".join(plan.air_notes))

    def test_the_users_case_is_not_changed(self):
        case, given = validate(air_case(stability__time=datetime.datetime(2026, 7, 15, 2, 0)))
        before = copy.deepcopy((case, given))
        plan = resolve(case, given, ".")
        self.assertEqual((case, given), before)
        self.assertEqual(plan.case["stability"]["time"], NIGHT + ":00")

    def test_a_sweep_and_gryning_by_day(self):
        raw = air_case(NOON, wind__speed=8.0, wind__profile="gryning", wind__directions=[0.0, 90.0])
        del raw["wind"]["direction"]
        plan = plan_of(raw)
        self.assertEqual((plan.profile, plan.theta, len(plan.directions)), ("gryning", "surface_flux", 2))

    def test_the_ground_temperature_given_is_kept(self):
        plan = plan_of(air_case(atmosphere__reference_temperature=290.0))
        self.assertEqual(plan.theta_values[0], 290.0)
        for time, speed in ((NOON, 4.0), (NIGHT, 8.0), (DAWN, 4.0)):            # also where the air is neutral
            plan_of(air_case(time, wind__speed=speed, atmosphere__reference_temperature=290.0))

    def test_the_boundary_layer_height_given_is_used(self):
        """The temperature's layer ends at the lower of L and the boundary layer's height."""
        plan = plan_of(air_case(wind__profile="gryning", wind__boundary_layer_height=30.0))
        self.assertEqual(plan.theta_heights[1], 30.0)

    def test_the_arriving_roughness_counts(self):
        rough = plan_of(air_case(wind__upstream_roughness=0.5)).air.inverse_length
        self.assertEqual(rough, plan_of(air_case(surface__roughness=0.5)).air.inverse_length)
        self.assertNotAlmostEqual(rough, plan_of(air_case()).air.inverse_length, places=3)


class LimitTests(unittest.TestCase):
    def test_a_very_calm_night(self):
        raw = air_case(wind__speed=1.9)
        found = problems_of(raw)
        self.assertEqual(len(found), 1, found)
        self.assertRegex(found[0], r"stability\.time: .* Obukhov length of 4\.98 m.* stability\.very_stable = limit")
        least = float(found[0].split("Give at least ")[1].split()[0])
        self.assertEqual(plan_of(air_case(wind__speed=least)).theta, "frozen")
        self.assertEqual(len(problems_of(air_case(wind__speed=round(least - 0.1, 3)))), 1)
        self.assertEqual(problems_of(air_case(wind__speed=1.9, wind__boundary_layer_height=100.0)), found)
        plan = plan_of(changed(raw, stability__very_stable="limit"))
        self.assertEqual((plan.obukhov, plan.theta), (gryning.STABLE_L_MIN, "frozen"))
        self.assertIn("10 m in place of", " ".join(plan.air_notes))
        self.assertLess(1.0 / plan.air.inverse_length, 10.0)

    def test_the_least_wind_high_above_the_ground(self):
        """There the profile needs more wind than L = 10 m does: the wind the message names must be one the tool takes."""
        for height, speed in ((100.0, 2.0), (100.0, 6.5), (200.0, 2.0), (200.0, 10.0)):
            for very_stable in ("refuse", "limit"):
                with self.subTest(height=height, speed=speed, very_stable=very_stable):
                    raw = air_case(wind__height=height, wind__speed=speed, stability__very_stable=very_stable)
                    found = problems_of(raw)
                    self.assertEqual(len(found), 1, found)
                    self.assertNotIn("very_stable = limit", found[0])        # refused as well, so not named
                    least = float(found[0].split("Give at least ")[1].split()[0])
                    self.assertEqual(plan_of(changed(raw, wind__speed=least)).theta, "frozen")
                    self.assertEqual(len(problems_of(changed(raw, wind__speed=round(least - 0.1, 3)))), 1)
                    for more in (0.1, 0.5, 1.0, 2.0, 5.0, 15.0):
                        self.assertEqual(problems_of(changed(raw, wind__speed=least + more)), [], least + more)

    def test_the_least_wind_may_be_that_of_neutral_air(self):
        """A layer lower than wind.height has no profile at any L; the first wind taken is the one of class D."""
        raw = air_case(wind__height=200.0, wind__speed=10.0, wind__boundary_layer_height=100.0)
        found = problems_of(raw)
        self.assertEqual(len(found), 1, found)
        least = float(found[0].split("Give at least ")[1].split()[0])
        self.assertEqual(plan_of(changed(raw, wind__speed=least)).air.kind, "neutral")
        self.assertEqual(len(problems_of(changed(raw, wind__speed=round(least - 0.1, 3)))), 1)

    def test_no_floor_on_the_wind_of_a_calm_night(self):
        """1 m/s over very rough ground: the 1.788 m/s of the slope wind would give L = 10.2 m, and pass."""
        found = problems_of(air_case(wind__speed=1.0, surface__roughness=1.0))
        self.assertRegex(" ".join(found), r"a wind of 1 m/s at 10 m has an Obukhov length of 2\.\d+ m")

    def test_heights_that_round_to_one(self):
        """A top of 3280.84 ft is 1000.00003 m, just over the height where the lapse rate changes."""
        plan = plan_of(air_case(domain__top=1000.00003))
        self.assertEqual(plan.theta_heights[2:], [1000.0, 2000.0])

    def test_near_the_equator_by_day(self):
        self.assertEqual(plan_of(air_case(NOON, domain__center_lat_lon=[1.3, LON])).theta, "surface_flux")

    def test_the_profile_depths_by_day(self):
        """Used by stable air only: a note, not a refusal that depends on the hour."""
        for time, speed, noted in ((NOON, 4.0, True), (NIGHT, 8.0, True), (NIGHT, 4.0, False)):
            plan = plan_of(air_case(time, wind__speed=speed, wind__boundary_layer_height=500.0))
            self.assertEqual("wind.boundary_layer_height: not used" in " ".join(plan.air_notes), noted, (time, speed))

    def test_a_wrong_sign_of_the_utc_offset_is_noted(self):
        for offset, noted in ((-6, False), (-7, False), (6, True)):
            plan = plan_of(air_case(NOON, stability__utc_offset=offset, wind__speed=8.0))
            self.assertEqual("check the sign" in " ".join(plan.air_notes), noted, offset)

    def test_the_utc_offset_near_the_date_line(self):
        """UTC+13 in Tonga is the sun's UTC-11.7 a day later."""
        for lon, offset, noted in ((-175.2, 13, False), (-157.4, 14, False), (-171.8, -11, False), (178.4, 12, False),
                                   (-175.2, 7, True), (178.4, -6, True)):
            plan = plan_of(air_case(NOON, domain__center_lat_lon=[-21.1, lon], stability__utc_offset=offset, wind__speed=8.0))
            self.assertEqual("check the sign" in " ".join(plan.air_notes), noted, (lon, offset))

    def test_calm_air_is_noted(self):
        text = "less than 2 m/s at 10 m"
        for time, speed, noted in ((NOON, 1.99, True), (NOON, 2.0, False), (NIGHT, 1.9, True), (NIGHT, 4.0, False),
                                   (DAWN, 1.0, False)):
            plan = plan_of(air_case(time, wind__speed=speed, stability__very_stable="limit"))
            self.assertEqual(text in " ".join(plan.air_notes), noted, (time, speed))

    def test_the_limit_leaves_other_air_alone(self):
        plan = plan_of(air_case(stability__very_stable="limit"))
        self.assertEqual(plan.obukhov, float("%.6g" % (1.0 / plan.air.inverse_length)))
        self.assertIn("not used", " ".join(plan_of(air_case(NOON, stability__very_stable="limit")).air_notes))

    def test_no_night_is_warmer_aloft_than_inversions_are(self):
        """Below 0.2 K/m for every stable night that is written."""
        count = 0
        for speed in np.arange(1.0, 5.0, 0.5):
            for z0 in (0.001, 0.03, 0.3, 1.0):
                for cloud in (0.0, 0.5, 1.0):
                    for temperature in (-20.0, 15.0):
                        air = stability.Air(slope_wind.local_time(NIGHT), LAT, 0.0, temperature + 273.15, cloud, 0.25, 1.0, 0.15,
                                            float(speed), 10.0, z0)
                        if air.kind == "stable" and air.inverse_length <= 0.1:
                            prof = gryning.solve(float(speed), 10.0, z0, obukhov=1.0 / air.inverse_length,
                                                 f=wind.coriolis_parameter(LAT))
                            self.assertLess(surface_air.steepness(prof, 300.0), 0.2)
                            count += 1
        self.assertGreater(count, 40)

    def test_refusals(self):
        full = {"heights": [0.0, 2000.0], "theta": [300.0, 310.0]}
        for changes, text in (
                ({"stability__time": "15 July"}, "stability.time = '15 July': must be a local date"),
                ({"stability__time": "2150-07-15 02:00"}, "the year must be 1950 to 2050"),
                ({"stability__utc_offset": None}, "stability.utc_offset: required"),
                ({"stability__air_temperature": None}, "stability.air_temperature: required"),
                ({"stability__cloud_cover": 1.5}, "stability.cloud_cover = 1.5"),
                ({"stability__very_stable": "clamp"}, "stability.very_stable = 'clamp'"),
                ({"atmosphere__theta": "neutral"}, "stability.time: not with atmosphere.theta (the tool sets the air"),
                ({"atmosphere__theta": "surface_flux", "atmosphere__surface_heat_flux": 0.1}, "stability.time: not with atmosphere.surface_heat_flux"),
                ({"atmosphere__lapse_rate": 0.003}, "stability.time: not with atmosphere.lapse_rate"),
                ({"atmosphere__sounding": full}, "stability.time: not with atmosphere.sounding.heights"),
                ({"atmosphere__inversion": {"base": 500.0, "thickness": 100.0, "strength": 3.0}}, "stability.time: not with atmosphere.inversion.base"),
                ({"atmosphere__latitude": 30.0}, "stability.time: not with atmosphere.latitude"),
                ({"wind__obukhov_length": 50.0}, "stability.time: not with wind.obukhov_length"),
                ({"wind__profile": "log_law"}, "stability.time: not with wind.profile = log_law"),
                ({"wind__profile": "power_law"}, "stability.time: not with wind.profile = power_law"),
                ({"wind__drive": "geostrophic_column"}, "stability.time: not with wind.drive = geostrophic_column"),
                ({"wind__drive": "couette"}, "stability.time: not with wind.drive = couette"),
                ({"wind__speed_grid": "s.asc", "wind__direction_grid": "d.asc"}, "stability.time: not with wind.speed_grid"),
                ({"wind__upstream_roughness": "auto"}, "stability.time: not with wind.upstream_roughness = auto"),
                ({"domain__center_lat_lon": None}, "stability.time: needs domain.center_lat_lon"),
                ({"domain__center_lat_lon": [2.0, LON]}, "stability.time: stable air needs a place at least 5 degrees from the equator"),
                ({"slope_wind": {"time": NIGHT, "utc_offset": -6, "air_temperature": 20.0}}, "stability.time: not with slope_wind.time"),
                ({"solver__mode": "mass_consistent"}, "stability.time: not with solver.mode = mass_consistent"),
                ({"steer_inputs": {"bc.surface_heat_flux": 0.01}}, "stability.time: not with steer_inputs.bc.surface_heat_flux"),
                ({"steer_inputs": {"abl.theta": "frozen"}}, "stability.time: not with steer_inputs.abl.theta"),
                ({"stability__time": NOON, "wind__profile": "gryning"}, "has no wind of 4 m/s at 10 m (the wind there is 4.994 to"),
                ({"wind__speed": None}, "wind.speed: required"),
                ({"surface__roughness": None}, "surface.roughness: required")):
            with self.subTest(changes=changes):
                try:
                    found = problems_of(air_case(**changes))
                except CaseError as err:                                       # the reader's own checks
                    found = err.problems
                self.assertIn(text, "\n".join(found))

    def test_a_refusal_is_said_once(self):
        """Not again as a key without effect."""
        for changes in ({"wind__obukhov_length": 50.0}, {"atmosphere__surface_heat_flux": 0.1}, {"atmosphere__lapse_rate": 0.003}):
            found = problems_of(air_case(**changes))
            self.assertEqual(len(found), 1, found)

    def test_keys_without_the_time(self):
        found = problems_of(air_case(stability__time=None))
        self.assertEqual(sorted(found), ["stability.%s has no effect without stability.time" % k
                                         for k in ("air_temperature", "utc_offset")])


if __name__ == "__main__":
    unittest.main()
