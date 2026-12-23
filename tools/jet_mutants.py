#!/usr/bin/env python3
"""The one-line mutants of the low-level jet (tools/steer_case/jet.py), of the smooth inversion (atmosphere.py) and of
their use in plan.py and builder.py, each run against tools/test_steer_jet.py in a scratch copy of tools/ (the runner is
gryning_mutants.py's). Every mutant must make a test fail.

    python3 tools/jet_mutants.py [J1 A2 ...]
"""
import sys

import gryning_mutants

J, A, P, B = "jet.py", "atmosphere.py", "plan.py", "builder.py"
M = [
 ("J1", J, "the other sense of rotation", "turn = cmath.exp(-1j *", "turn = cmath.exp(1j *"),
 ("J2", J, "eps left out of the series' weights", "(eps ** n * turn - 1.0)", "(turn - 1.0)"),
 ("J3", J, "the recurrence's second term added", "- z * z / (2.0 * eps) * term)", "+ z * z / (2.0 * eps) * term)"),
 ("J4", J, "4 terms of the series", "TERMS = 30 ", "TERMS = 4 "),
 ("J5", J, "the slope at Z = 0 without the Ekman part", "self.slope = (1.0 + 1j) / math.sqrt(2.0) * turn + sum(", "self.slope = sum("),
 ("J6", J, "the wind at the join along the geostrophic wind", "return r * cmath.exp(1j * (-cmath.phase(slip + r * cmath.exp(-1j * d)) - d))", "return complex(1.0 - slip)"),
 ("J7", J, "no stable term in the surface layer", "+ gryning.STABLE_B * z * self.inv_L", "+ 0.0 * z"),
 ("J8", J, "no stable term in the shear", "shear = 1.0 / (self.z_m + self.z0) + gryning.STABLE_B * self.inv_L", "shear = 1.0 / (self.z_m + self.z0)"),
 ("J9", J, "the jet's height from the ground in the scale", "self.scale = z / (self.jet_height - self.z_m)", "self.scale = z / self.jet_height"),
 ("J10", J, "the same in the join", "scale = nose[0] / (self.jet_height - self.z_m)", "scale = nose[0] / self.jet_height"),
 ("J11", J, "the jet's speed aloft", "self.geostrophic = self.jet_speed / peak", "self.geostrophic = self.jet_speed"),
 ("J12", J, "k from sigma_u, not its square", "min(1.0, z / self.jet_height))) ** 2)", "min(1.0, z / self.jet_height))))"),
 ("J13", J, "k falling above the jet", "TKE_FALL * min(1.0, z / self.jet_height)", "TKE_FALL * (z / self.jet_height)"),
 ("J14", J, "the join's roughness ignored in the shear", "1.0 / (self.z_m + self.z0) +", "1.0 / (self.z_m + 10.0 * self.z0) +"),
 ("J15", J, "the maximum not refined between the scan's points", "        while b - a > 1.0e-7 * b:", "        while b - a > 1.0e-1 * b:"),
 ("J16", J, "a surface layer of a fifth", "SURFACE_LAYER = 0.1 ", "SURFACE_LAYER = 0.2 "),
 ("J17", J, "no join accepted", "        if hi is None:", "        if False:"),
 ("J18", J, "the join left out of the table", "self.kinks = (self.z_m, height)", "self.kinks = (height,)"),
 ("J19", J, "the jet's height left out of the table", "self.kinks = (self.z_m, height)", "self.kinks = (self.z_m,)"),
 ("J20", J, "the default eps", "MIXING_RATIO = 0.1 ", "MIXING_RATIO = 0.01 "),
 ("J21", J, "the time of auto", "PHASE = 2.5 ", "PHASE = 2.0 "),
 ("A1", A, "b of the paper's Eq. 14", "scale * lapse\n", "0.5 * thickness * lapse\n"),
 ("A2", A, "a without the lapse rate", "a, b = strength - 0.5 * lapse * thickness,", "a, b = strength,"),
 ("A3", A, "c = 1/2", "SMOOTH_C = 1.0 / 3.0", "SMOOTH_C = 1.0 / 2.0"),
 ("A4", A, "centred on the base", "middle, scale = base + 0.5 * thickness,", "middle, scale = base,"),
 ("A5", A, "a jump below 0 accepted", "    if a < -1.0e-9 * strength:", "    if False:"),
 ("A6", A, "the top not checked", "    if end >= top:", "    if False:"),
 ("A7", A, "coarse points", "SMOOTH_STEP = 0.2 ", "SMOOTH_STEP = 1.0 "),
 ("A8", A, "the ground's value on the straight line for a low base", "        values = [theta(z) for z in heights]", "        values = [t0] + [theta(z) for z in heights[1:]]"),
 ("A9", A, "the lapse rate left out aloft", "return t0 + a + lapse * (z - middle)", "return t0 + a"),
 ("P1", P, "hours without a latitude", "        if lat is None or lat == 0.0:\n            problems.append(\"wind.jet_hours", "        if False:\n            problems.append(\"wind.jet_hours"),
 ("P2", P, "the range of the hours not checked", "            if not lo * (1.0 - 1.0e-3) <= plan.jet_phase <= hi * (1.0 + 1.0e-3):", "            if False:"),
 ("P3", P, "f signed", "            f = abs(wind.coriolis_parameter(lat))\n            plan.jet_phase", "            f = wind.coriolis_parameter(lat)\n            plan.jet_phase"),
 ("P4", P, "a jet above the domain", "if top is not None and w[\"height\"] >= top:", "if False:"),
 ("P5", P, "a surface layer of a few roughness lengths", "if z0 is not None and jet.SURFACE_LAYER", "if False and jet.SURFACE_LAYER"),
 ("P6", P, "a heat flux accepted", "    if case[\"atmosphere\"][\"theta\"] == \"surface_flux\":\n        problems.append(\"wind.profile = low_level_jet", "    if False:\n        problems.append(\"wind.profile = low_level_jet"),
 ("P7", P, "the jet's keys ignored with another profile", "for name in (\"jet_mixing_ratio\", \"jet_hours\"):", "for name in ():"),
 ("P8", P, "the mixing ratio dropped", "plan.jet_mixing_ratio = w[\"jet_mixing_ratio\"]", "plan.jet_mixing_ratio = jet.MIXING_RATIO"),
 ("P9", P, "steer_inputs may change kappa", "_check_fixed(case, problems, \"low_level_jet\", [\"turb.Cmu0\", \"turb.kappa\"])", "_check_fixed(case, problems, \"low_level_jet\", [])"),
 ("P10", P, "a smooth inversion written straight", "inv_given and inv[\"shape\"] == \"smooth\"", "False"),
 ("P11", P, "a shape without an inversion", "if \"atmosphere.inversion.shape\" in given and not inv_given:", "if False:"),
 ("P12", P, "a stable length over a sounding that falls", "OBUKHOV_PROFILES = (\"gryning\", \"low_level_jet\")", "OBUKHOV_PROFILES = (\"gryning\",)"),
 ("P13", P, "a jet with a geostrophic drive", "        problems.append(\"wind.profile = low_level_jet: not with wind.drive", "        (\"wind.profile = low_level_jet: not with wind.drive"),
 ("A10", A, "a strength of exactly half refused", "a < -1.0e-9 * strength", "a < 0.0"),
 ("A11", A, "a thickness below 1 m", "    if thickness < SMOOTH_THINNEST:", "    if False:"),
 ("P14", P, "a surface layer deeper than L", "if length is not None and gryning.STABLE_L_MIN <= length <", "if False and gryning.STABLE_L_MIN <= length <"),
 ("J22", J, "an almost uniform wind accepted", "SLIP_MAX = 0.98 ", "SLIP_MAX = 0.9999 "),
 ("B4", B, "a jet above the domain over high ground", "if self.terrain.lowest + p.height >= p.top:", "if False:"),
 ("B5", B, "the note on the highest ground", "if self.terrain.highest + p.height >= p.top:", "if False:"),
 ("B6", B, "the note on the first layer", "if jet.SURFACE_LAYER * p.height < first:", "if False:"),
 ("B1", B, "the Obukhov length not passed", "1.0 / p.obukhov if p.obukhov else 0.0,", "0.0,"),
 ("B2", B, "the ground's roughness", "jet.Profile(p.speed, p.height, p.upstream_roughness,", "jet.Profile(p.speed, p.height, p.surface_roughness,"),
 ("B3", B, "the hours not passed", "p.jet_mixing_ratio, p.jet_phase)", "p.jet_mixing_ratio)"),
]

if __name__ == "__main__":
    gryning_mutants.main(set(sys.argv[1:]), M, "test_steer_jet")
