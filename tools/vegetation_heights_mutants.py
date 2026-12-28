#!/usr/bin/env python3
"""The one-line mutants of the heights above the vegetation (tools/steer_case/displacement.py, tools/steer_library/
vegetation.py and their use), each run against tools/test_steer_vegetation_heights.py in a scratch copy of tools/.
Every mutant must make a test fail.

    python3 tools/vegetation_heights_mutants.py [D1 V2 ...]
"""
import sys

from gryning_mutants import main

D, P, B = "displacement.py", "plan.py", "builder.py"
V, X, S, Q = ("../steer_library/%s.py" % n for n in ("vegetation", "index", "sample", "query"))
F, K, C = "../steer_library/forecast.py", "../steer_library/station_kml.py", "../make_steer_library.py"
M = [
 ("D1", D, "z0 not taken off", "/ landscape.Z0_PER_HEIGHT - 1.0  ", "/ landscape.Z0_PER_HEIGHT  "),
 ("D2", D, "the displacement height forgotten", "(1.0 - landscape.D_PER_HEIGHT)", "1.0"),
 ("D3", D, "the ground's roughness, not the upwind one", "z0 = w[\"upstream_roughness\"] if w[\"upstream_roughness\"] is not None else case", "z0 = case"),
 ("D4", D, "the offset taken off", "w[\"height\"] + offset(z0)", "w[\"height\"] - offset(z0)"),
 ("D5", D, "the resolved case would add it again", "height=height, height_above=GROUND", "height=height"),
 ("D6", D, "no height accepted", "if w[\"height\"] is None:", "if False:"),
 ("D7", D, "an automatic roughness upwind accepted", "    if z0 == \"auto\":\n        refused.append", "    if z0 == \"auto\":\n        str"),
 ("D8", D, "grids accepted", "w[\"speed_grid\"] is not None or w[\"direction_grid\"] is not None", "False"),
 ("D9", D, "a jet accepted", "if w[\"profile\"] == \"low_level_jet\":", "if False:"),
 ("D10", D, "a canopy without a roughness upwind accepted", "if w[\"upstream_roughness\"] is None and (", "if False and ("),
 ("D11", D, "patches forgotten there", " or canopy[\"patches_file\"] is not None", ""),
 ("D12", D, "no word on stability.time", "if case[\"stability\"][\"time\"] is None else", "if True else"),
 ("P2", P, "a refusal without the note", "CaseError(problems + plan.height_notes)", "CaseError(problems)"),
 ("P1", P, "the conversion after the stability class", "    case, given = displacement.apply(case, given, problems, plan)      # before anything reads wind.height\n    case, given = stability.apply(case, given, problems, plan)", "    case, given = stability.apply(case, given, problems, plan)\n    case, given = displacement.apply(case, given, problems, plan)"),
 ("B1", B, "no note", "p.height_notes + p.air_notes", "p.air_notes"),
 ("V1", V, "the roughness averaged, not its logarithm", "np.exp(interpolate(px, py, np.log(value), gx, gy, neighbors, power))", "interpolate(px, py, value, gx, gy, neighbors, power)"),
 ("V2", V, "the power twice the solver's", "** (-0.5 * power)", "** (-power)"),
 ("V3", V, "the map transposed", "np.meshgrid(x, y, indexing=\"ij\")", "np.meshgrid(x, y)"),
 ("V4", V, "the deck's neighbours not read", "int(get(\"terrain.idw_neighbors\", \"6\"))", "6"),
 ("V5", V, "the deck's power not read", "float(get(\"terrain.idw_power\", \"2\"))", "2.0"),
 ("V6", V, "trees without leaves count", "np.where(lai > 0.0, 1.0, 0.0)", "np.ones_like(lai)"),
 ("V7", V, "the canopy on top of the roughness", "np.where(trees, field(\"canopy.height_file\"), out), trees", "np.where(trees, out + field(\"canopy.height_file\"), out), trees"),
 ("V8", V, "trees lower than the roughness count", "trees &= field(\"canopy.height_file\") > out", "pass"),
 ("V16", V, "a tree near by is enough", "TREED = 0.5 ", "TREED = 0.01 "),
 ("V17", V, "every point must have leaves", "TREED = 0.5 ", "TREED = 0.99 "),
 ("V18", V, "a map that the deck does not name", "if get(key) is None:", "if False:"),
 ("V19", V, "bytes that are not UTF-8", ", errors=\"replace\"", ""),
 ("V9", V, "canopy patches ignored", "if canopy != \"none\":", "if False:"),
 ("V10", V, "too few points accepted", "if px.size < neighbors:", "if False:"),
 ("V11", V, "a point on the centre is averaged", "np.where(d2[:, 0] < SAME_POINT ** 2, value[k[:, 0]], out)", "out"),
 ("V12", V, "the uniform roughness before the map", "if get(\"bc.surface_z0_file\") is not None:", "if get(\"bc.surface_z0\") is None:"),
 ("V13", V, "a roughness of 0 accepted", "if not (value > 0.0).all():", "if False:"),
 ("V14", V, "the map beside the working folder", "path = os.path.join(folder, get(key))", "path = get(key)"),
 ("V15", V, "ties not by the points' order", "np.lexsort((k, d2), axis=1)", "np.lexsort((-k, d2), axis=1)"),
 ("X1", X, "the vegetation not taken off", "agl = agl - top[:, :, None]", "agl = agl"),
 ("X2", X, "the vegetation added", "agl = agl - top[:, :, None]", "agl = agl + top[:, :, None]"),
 ("X3", X, "the index always says ground", "\"heights_above\": above,", "\"heights_above\": \"ground\","),
 ("X4", X, "the top not kept (nor compared between runs)", "    if top is not None:\n        grid", "    if False:\n        grid"),
 ("X6", X, "a deck line without spaces not read", "if name.strip() == key and value.split():", "if name == key + \" \" and value.split():"),
 ("X7", X, "the earlier format's number", "\"vegetation\": 2}", "\"vegetation\": 1}"),
 ("X5", X, "any word accepted", "if above not in ABOVE:", "if False:"),
 ("S1", S, "the message names the ground", "check_heights(agl, heights, above=above)", "check_heights(agl, heights)"),
 ("Q1", Q, "another word in the index accepted", "not in ABOVE:  ", "is None:  "),
 ("Q2", Q, "an index without the key refused", "self.index.setdefault(\"heights_above\", \"ground\")", "self.index.get(\"heights_above\")"),
 ("F1", F, "the schedule always says ground", "% (title, height, above)", "% (title, height, \"ground\")"),
 ("K1", K, "the KML always says ground", "(s.height, above, words", "(s.height, \"ground\", words"),
 ("C1", C, "the option not passed", "above=a.heights_above)", "above=\"ground\")"),
 ("C2", C, "the query's file name", "_g(a.speed), _g(a.height), a.height_tag)", "_g(a.speed), _g(a.height), \"agl\")"),
 ("C3", C, "the series' file name", "\"%s_%sm_%s\" % (_case_name(lib), _g(a.height), a.height_tag)", "\"%s_%sm_%s\" % (_case_name(lib), _g(a.height), \"agl\")"),
 ("C4", C, "the ensemble's file name", "\"%s_ensemble_%sm_%s\" % (_case_name(lib), _g(a.height), a.height_tag)", "\"%s_ensemble_%sm_%s\" % (_case_name(lib), _g(a.height), \"agl\")"),
 ("C5", C, "the forecast's file name", "request.tag(), _g(a.height), a.height_tag)", "request.tag(), _g(a.height), \"agl\")"),
 ("C6", C, "no note on the model's 10 m", "if lib.above == \"vegetation\":", "if False:"),
 ("C7", C, "the forecast's table", "+ (lib.heights[0], lib.above)))", "+ (lib.heights[0], \"ground\")))"),
 ("C8", C, "the forecast's schedule", "title, lib.heights[0], lib.above)", "title, lib.heights[0], \"ground\")"),
 ("C9", C, "the fit's line", "(lib.heights[0], lib.above, best.rms)", "(lib.heights[0], \"ground\", best.rms)"),
 ("C10", C, "the fit's KML", "a.station_units, title, lib.above)", "a.station_units, title, \"ground\")"),
]


if __name__ == "__main__":
    main(set(sys.argv[1:]), M, "test_steer_vegetation_heights")
