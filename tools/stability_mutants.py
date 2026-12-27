#!/usr/bin/env python3
"""The one-line mutants of the arriving air from the date and the clouds (tools/steer_case/stability.py and its use in the
case tool), each run against tools/test_steer_stability.py in a scratch copy of tools/ with the runner of
gryning_mutants.py. Every mutant must make a test fail.

    python3 tools/stability_mutants.py [C1 K2 ...]
"""
import sys

from gryning_mutants import main

T, S, P, B, A = "stability.py", "slope_wind.py", "plan.py", "builder.py", "surface_air.py"
M = [
 ("C1", T, "strong sun starts lower", "if shortwave > 600.0:", "if shortwave > 550.0:"),
 ("C2", T, "strong sun includes its limit", "if shortwave > 600.0:", "if shortwave >= 600.0:"),
 ("C3", T, "moderate sun starts higher", "elif shortwave > 350.0:", "elif shortwave > 400.0:"),
 ("C4", T, "moderate sun includes its limit", "elif shortwave > 350.0:", "elif shortwave >= 350.0:"),
 ("C5", T, "half cloud counts as cloudy", "elif cloud > 0.5:", "elif cloud >= 0.5:"),
 ("C6", T, "a limit belongs to the lower wind", "sum(speed >= limit", "sum(speed > limit"),
 ("C7", T, "strong sun, B up to 6 m/s", "(2.0, 3.0, 5.0), (\"A\"", "(2.0, 3.0, 6.0), (\"A\""),
 ("C8", T, "moderate sun, no neutral class", "(2.0, 3.0, 5.0, 6.0)", "(2.0, 3.0, 5.0, 60.0)"),
 ("C9", T, "weak sun, neutral from 6 m/s", "limits, names = (2.0, 5.0)", "limits, names = (2.0, 6.0)"),
 ("C10", T, "cloudy night, neutral from 4 m/s", "limits, names = (3.0,)", "limits, names = (4.0,)"),
 ("C11", T, "clear night, neutral from 6 m/s", "limits, names = (3.0, 5.0), (\"F\"", "limits, names = (3.0, 6.0), (\"F\""),
 ("C12", T, "E and F swapped", "(\"F\", \"E\", \"D\")", "(\"E\", \"F\", \"D\")"),
 ("C13", T, "the night's cloud reversed", "elif cloud > 0.5:", "elif cloud < 0.5:"),
 ("W1", T, "the class from the wind as given", "pasquill_class(self.shortwave, cloud, self.speed_10m)", "pasquill_class(self.shortwave, cloud, speed)"),
 ("W2", T, "the wind of 2 m", "CLASS_HEIGHT = 10.0", "CLASS_HEIGHT = 2.0"),
 ("W3", T, "the shapes the other way up", "speed * _shape(CLASS_HEIGHT, z0, inv_l) / _shape(height, z0, inv_l)", "speed * _shape(height, z0, inv_l) / _shape(CLASS_HEIGHT, z0, inv_l)"),
 ("W4", T, "the night's class by the log law", "speed * _shape(CLASS_HEIGHT, z0, inv_l) / _shape(height, z0, inv_l)", "speed * _shape(CLASS_HEIGHT, z0, 0.0) / _shape(height, z0, 0.0)"),
 ("W5", T, "the slope wind's least wind", "cloud, speed, height, rough)\n            self.flux", "cloud, max(speed, slope_wind.LEAST_WIND), height, rough)\n            self.flux"),
 ("W6", T, "the least wind named too low", "gryning.STABLE_L_MIN <= 1.0:", "gryning.STABLE_L_MIN <= 1.2:"),
 ("H1", T, "W/m2 for K m/s", "self.flux / slope_wind.heat_capacity(temperature)", "self.flux"),
 ("H3", T, "Celsius for kelvin", "s[\"air_temperature\"] + 273.15", "s[\"air_temperature\"] + 273.15 * 1.02"),
 ("H4", S, "1/L of the wrong temperature scale", "KAPPA * G * theta[done] / (temperature", "KAPPA * G * d3[done] / (temperature"),
 ("H5", S, "L for 1/L", "return flux.reshape(shape), inverse_length.reshape(shape)", "return flux.reshape(shape), 1.0 / inverse_length.reshape(shape)"),
 ("H6", T, "local time taken for UTC", "- datetime.timedelta(hours=s[\"utc_offset\"])", "- datetime.timedelta(hours=0)"),
 ("H7", T, "the offset added", "- datetime.timedelta(hours=s[\"utc_offset\"])", "+ datetime.timedelta(hours=s[\"utc_offset\"])"),
 ("K1", T, "a cooling ground under unstable air", "\"unstable\": self.flux > 0.0", "\"unstable\": True"),
 ("K2", T, "a warming ground under stable air", "\"stable\": self.flux < 0.0", "\"stable\": True"),
 ("K3", T, "the disagreement not noted", "if air.kind != air.by_class:", "if False:"),
 ("K4", T, "the class C called neutral", "UNSTABLE, STABLE = (\"A\", \"AB\", \"B\", \"BC\", \"C\", \"CD\")", "UNSTABLE, STABLE = (\"A\", \"AB\", \"B\", \"BC\", \"CD\")"),
 ("D1", T, "the unstable temperature frozen", "\"atmosphere.theta\": \"surface_flux\"", "\"atmosphere.theta\": \"frozen\""),
 ("D2", T, "the night's temperature solved", "\"atmosphere.theta\": \"frozen\"", "\"atmosphere.theta\": \"solve\""),
 ("D3", T, "the night's log law kept", "\"wind.profile\": \"gryning\"", "\"wind.profile\": \"log_law\""),
 ("D4", T, "1/L for L", "length = 1.0 / air.inverse_length", "length = 100.0 * air.inverse_length"),
 ("D5", T, "below 10 m let through", "if length < gryning.STABLE_L_MIN:", "if length < 0.0:"),
 ("D6", T, "limit always", "if case[KEY][\"very_stable\"] == \"refuse\":", "if False:"),
 ("D7", T, "the limit not noted", "notes.append(\"%s.very_stable = limit", "[].append(\"%s.very_stable = limit"),
 ("D8", T, "the reference temperature ignored", "surface_air.sounding(prof, plan.top, theta0=a[\"reference_temperature\"])", "surface_air.sounding(prof, plan.top)"),
 ("D9", T, "the boundary layer height ignored", "None if zi == \"auto\" else zi, middle", "None, middle"),
 ("D10", T, "the surface's z0 for the arriving wind's", "z0 = w[\"upstream_roughness\"] if w[\"upstream_roughness\"] is not None", "z0 = w[\"upstream_roughness\"] if False"),
 ("D11", T, "the user's case changed", "out, notes = copy.deepcopy(case), []", "out, notes = case, []"),
 ("D13", T, "the reference temperature called unused", " - {\"atmosphere.reference_temperature\"}", ""),
 ("D14", A, "the slope of the layer", "gryning.STABLE_B * -heat_flux", "0.8 * gryning.STABLE_B * -heat_flux"),
 ("R1", T, "a key the tool sets let through", "for name in SETS if name in given]", "for name in SETS[1:] if name in given]"),
 ("R2", T, "the Obukhov length given let through", "\"wind.obukhov_length\")\n", ")\n"),
 ("R3", T, "another profile let through", "if \"wind.profile\" in given and w[\"profile\"] != \"gryning\":", "if False:"),
 ("R4", T, "a driven wind let through", "if w[\"drive\"] != \"inflow_only\":", "if w[\"drive\"] == \"couette\":"),
 ("R5", T, "a gridded wind let through", "if w[\"speed_grid\"] is not None or w[\"direction_grid\"] is not None:", "if False:"),
 ("R6", T, "auto roughness let through", "if w[\"upstream_roughness\"] == \"auto\":", "if False:"),
 ("R7", T, "stable air at the equator let through", "if abs(lat) < gryning.LATITUDE_MIN:", "if False:"),
 ("R15", T, "steer_inputs over the tool's air let through", "for name in FIXED if", "for name in () if"),
 ("R16", T, "gryning in too little wind left to its own message", "if w[\"profile\"] == \"gryning\":", "if False:"),
 ("R17", T, "the depths of the profile refused by the hour", "given = given - set(unused)", "pass"),
 ("R18", T, "the depths said twice on a calm night", "return case, given - set(DEPTHS)", "return case, given"),
 ("R19", T, "the wrong sign of the offset not noted", "> OFFSET_MAX:", "> 99.0:"),
 ("D15", T, "heights that round to one kept", "out[round(z, HEIGHTS_DIGITS)]", "out[z]"),
 ("D16", T, "the time written into the user's case", "_put(out, KEY + \".time\"", "_put(case, KEY + \".time\""),
 ("P3", B, "a patch that solves its temperature", "deck.set(\"abl.theta\", \"frozen\")", "pass"),
 ("P4", B, "a patch over neutral ground", "deck.set(\"bc.surface_stability\", \"heat_flux\")", "pass"),
 ("R8", T, "another latitude let through", "if \"atmosphere.latitude\" in given:", "if False:"),
 ("R9", T, "a slope wind let through", "if case[slope_wind.KEY][\"time\"] is not None:", "if False:"),
 ("R10", T, "the adjustment let through", "if case[\"solver\"][\"mode\"] == \"mass_consistent\":", "if False:"),
 ("R11", T, "any year", "elif not 1950 <= when.year <= 2050:", "elif False:"),
 ("R12", T, "keys without the time let through", "if \"%s.%s\" % (KEY, name) in given:", "if False:"),
 ("R13", T, "very_stable without effect not noted", "in given and air.kind != \"stable\":", "in given and False:"),
 ("R14", T, "a refused key said twice", "for name in SETS:                             ", "for name in ():                             "),
 ("K5", T, "calm air not noted", "elif air.speed_10m < CALM:", "elif False:"),
 ("K6", T, "the limit itself called calm", "elif air.speed_10m < CALM:", "elif air.speed_10m <= CALM:"),
 ("P1", P, "case_resolved.yaml of the case as written", "plan.case = case  ", "pass  "),
 ("P2", B, "the summary without the air", " + p.air_notes", ""),
]

if __name__ == "__main__":
    main(set(sys.argv[1:]), M, "test_steer_stability")
