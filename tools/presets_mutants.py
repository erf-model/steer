#!/usr/bin/env python3
"""The one-line mutants of the mesh presets and the run without a solve (tools/steer_case/presets.py and its use in
plan.py, builder.py and wind_grid.py), each run against tools/test_steer_presets.py in a scratch copy of tools/ with
the runner of gryning_mutants.py. Every mutant must make a test fail.

    python3 tools/presets_mutants.py [S1 B2 ...]
"""
import sys

from gryning_mutants import main

S, P, B, W, D = "presets.py", "plan.py", "builder.py", "wind_grid.py", "dem.py"
M = [
 ("S1", S, "the cell size without the 2", "/ (2.0 * math.sqrt(MESH[preset][0])) *", "/ math.sqrt(MESH[preset][0]) *"),
 ("S2", S, "the area rule in place of the perimeter's", "(length_x + length_y) / (2.0 * math.sqrt(MESH[preset][0]))",
  "math.sqrt(length_x * length_y / MESH[preset][0])"),
 ("S3", S, "medium with another count", "(10000, 1.15)", "(12500, 1.15)"),
 ("S4", S, "fine with medium's growth", "(20000, 1.1)", "(20000, 1.15)"),
 ("S5", S, "another first layer", "FIRST_LAYER = 4.0", "FIRST_LAYER = 5.0"),
 ("S6", S, "the preset's layers over given ones", "    elif all(m[name] is None for name in VERTICAL):", "    if True:"),
 ("S7", S, "both a preset and a cell size", "    if m[\"cell_size\"] is not None:\n", "    if False:\n"),
 ("S8", S, "no cell size accepted", "problems.append(\"mesh.cell_size: required (a number > 0), or mesh.preset\")", "pass"),
 ("S9", S, "--mesh-preset leaves the file's layers", "out.update((\"mesh.\" + name, None) for name in VERTICAL)", "pass"),
 ("S10", S, "a drive that needs a solve", "if plan.drive != \"inflow_only\":", "if plan.geostrophic:"),
 ("S11", S, "a stratified run", "if plan.theta != \"neutral\":", "if plan.theta == \"capped\":"),
 ("S12", S, "a canopy", "if plan.canopy is not None:", "if False:"),
 ("S13", S, "buildings", "if plan.buildings:", "if False:"),
 ("S14", S, "nests", "if case[\"nests\"]:", "if False:"),
 ("S15", S, "a stage beside the mode", "isinstance(case[\"steer_inputs\"], dict) and key", "False and key"),
 ("S16", S, "the Rayleigh layer limits the terrain", "    plan.damping_start = None ", "    plan.damping_start = plan.damping_start "),
 ("S17", S, "solver.initial_blend called unused", "(\"solver.mode\", \"solver.initial_blend\")", "(\"solver.mode\",)"),
 ("S18", S, "the damping keys not called unused", "\"atmosphere.damping.\", ", ""),
 ("S19", S, "unused keys not named", "if plan.unused:", "if False:"),
 ("P1", P, "coarse levels without a solve", "plan.hierarchy_levels, plan.grid_sequencing = 1, False\n        return", "pass"),
 ("P2", P, "the checks not called", "presets.check(case, given, problems, plan)", "presets.check(case, given, [], plan)"),
 ("B1", B, "forcing.gravity written", "if p.mass_consistent:\n            return                     #", "if False:\n            return                     #"),
 ("B2", B, "turb.* written", "p, m = self.plan, self.case[\"model\"]\n        if p.mass_consistent:", "p, m = self.plan, self.case[\"model\"]\n        if False:"),
 ("B3", B, "a solve in place of none", "deck.set(\"steady.stage\", \"none\")", "deck.set(\"steady.stage\", \"simplec\")"),
 ("B4", B, "the turbulence plotfile written", "if o[\"turbulence_plotfile\"] and not self.plan.mass_consistent:", "if o[\"turbulence_plotfile\"]:"),
 ("B5", B, "abl.* written", "        if not p.mass_consistent:\n            deck.section(\"Set-up", "        if True:\n            deck.section(\"Set-up"),
 ("B6", B, "the summary without the mode", "self.notes += presets.notes(p)", "pass"),
 ("S20", S, "a domain too low for the preset's layers", "if top is not None and top < LOWEST_TOP:", "if False:"),
 ("S21", S, "names of steer_inputs removed", "if name and re.fullmatch(r\"(\\w[\\w.-]*_)?%s(plt|chk)\" % TAG, name)]", "if name]"),
 ("S22", S, "round-off decides medium's count", " * (1.0 - 1.0e-9)", ""),
 ("S23", S, "init.projection beside the mode", "(\"steady.stage\", \"init.projection\", \"init.first_guess\")", "(\"steady.stage\",)"),
 ("S24", S, "the ground's roughness not named", "if case[\"wind\"][\"upstream_roughness\"] is not None:", "if False:"),
 ("S25", S, "few cells not noted", "min(plan.nx, plan.ny) < FEW_CELLS", "False"),
 ("S26", S, "the count alone gives uniform layers", "            m[\"first_layer\"] = FIRST_LAYER\n", "            pass\n"),
 ("S27", S, "the k floor of a table called unused", "and plan.profile in TABLES", "and False"),
 ("B10", B, "high terrain not noted", "self.notes += presets.terrain_notes(p, self.terrain.highest)", "pass"),
 ("B7", B, "the solved run's output names", "            prefix += presets.TAG\n", "            prefix += \"\"\n"),
 ("B8", B, "an earlier run's output left", "if run[\"own_output\"]:", "if False:"),
 ("B9", B, "a solved run's output removed", "presets.own_output(deck) if plan.mass_consistent else []", "[\"plt00012\"]"),
 ("W1", W, "gridded winds hold the inflow faces", "no_solve = plan.mass_consistent or", "no_solve = False or"),
 ("D1", D, "the download margin of another preset", "presets.mesh_keys(case, frame, problems)[\"cell_size\"]",
  "2 * presets.mesh_keys(case, frame, problems)[\"cell_size\"]"),
]

if __name__ == "__main__":
    main(set(sys.argv[1:]), M, "test_steer_presets")
