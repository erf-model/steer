#!/usr/bin/env python3
"""The one-line mutants of the gridded wind (tools/steer_case/wind_grid.py and its use in plan.py, builder.py and
resume.py), each run against tools/test_steer_wind_grid.py in a scratch copy of tools/ (the runner is
gryning_mutants.py's). Every mutant must make a test fail.

    python3 tools/wind_grid_mutants.py [W1 B2 ...]
"""
import sys

import gryning_mutants

W, P, B, R = "wind_grid.py", "plan.py", "builder.py", "resume.py"
M = [
 ("W1", W, "direction towards instead of from", "ur, vr = -size * np.sin(a), -size", "ur, vr = size * np.sin(a), size"),
 ("W2", W, "u and v exchanged", "np.sin(a), -size * np.cos(a)", "np.cos(a), -size * np.sin(a)"),
 ("W3", W, "x and y weights exchanged", "(j, i + 1, (1 - t) * s)", "(j, i + 1, t * (1 - s))"),
 ("W4", W, "margin mirrored evenly", "np.clip(2.0 * face - inner,", "np.clip(inner,"),
 ("W5", W, "points of a mesh one cell coarser", "frame.x_hi, plan.nx + 1)", "frame.x_hi - plan.dx, plan.nx + 1)"),
 ("W6", W, "convergence with the other sign", "turn = geo.grid_convergence(", "turn = -geo.grid_convergence("),
 ("W7", "geo.py", "convergence without the latitude", "* np.sin(np.radians(lat))", ""),
 ("W8", "geo.py", "central meridian of the next zone", "- 183.0))\n    return", "- 177.0))\n    return"),
 ("W9", W, "auto north is grid for degrees", '(w["grid_north"] == "auto" and geographic)', "False"),
 ("W10", W, "raster centres half a cell off", "f = (points - axis[0]) /", "f = 0.5 + (points - axis[0]) /"),
 ("W11", W, "outer half cell refused", "f.min() < -0.5 - 1.0e-6", "f.min() < 0.0"),
 ("W12", W, "a domain one cell larger accepted", "f.max() > n - 0.5 + 1.0e-6", "f.max() > n + 0.5"),
 ("W13", W, "mph as km/h", '"mph": 0.44704', '"mph": 1.0 / 3.6'),
 ("W14", W, "speed limit before the units", "(size > MAX_SPEED)", "(speed.values > MAX_SPEED)"),
 ("W15", W, "unused cells checked", "count = int((bad & used).sum())", "count = int(bad.sum())"),
 ("W16", W, "factor without sqrt(2)", "WindGrid(factors * math.sqrt(2.0) / REFERENCE_SPEED", "WindGrid(factors / REFERENCE_SPEED"),
 ("W17", W, "different lattices accepted", "speed.values.shape != direction.values.shape or", "False and"),
 ("W18", W, "calm wind accepted", "if not np.hypot(u, v).max() > 0.0:", "if False:"),
 ("W19", W, "a face with some inflow is open", "out[face].min() > least", "out[face].max() > least"),
 ("W20", W, "round-off opens a face", "least = 1.0e-6 * float(np.hypot(u, v).max())", "least = 0.0"),
 ("W21", W, "nest faces without a solve", 'dict.fromkeys(FACES, "outflow")', "faces"),
 ("W22", W, "parent margin of one cell", '_exact(f.x_lo - PARENT_MARGIN * hx)', "_exact(f.x_lo - hx)"),
 ("W23", W, "first guess projected in the parent", 'deck.set("init.projection", 0)', 'deck.set("init.projection", 1)'),
 ("W24", W, "second fill accepted", "if os.path.exists(done):", "if False:"),
 ("W25", W, "k scaled with the speed", "speed2 = 0.5 * (f[0] ** 2 + f[1] ** 2)", "speed2 = np.sqrt(0.5 * (f[0] ** 2 + f[1] ** 2))"),
 ("W26", W, "u at the cell centres", "f[0][1::2, 0::2], (nx, ny - 1)", "f[0][1::2, 1::2], (nx - 1, ny - 1)"),
 ("W27", W, "v with the u factors", "f[1][0::2, 1::2]", "f[0][0::2, 1::2]"),
 ("W28", W, "box offset forgotten", "factor[None, j0:j1 + 1, i0:i1 + 1]", "factor[None, j0:j1 + 1, 0:i1 - i0 + 1]"),
 ("W29", W, "w left as it is", "a[...] = 0.0", "pass"),
 ("W30", W, "another mesh accepted", "if f.shape != (2, 2 * ny + 1, 2 * nx + 1):", "if False:"),
 ("W31", W, "any damping field accepted", '- {"w"}', '- {"w", "u"}'),
 ("W32", W, "directions beyond 360 accepted", "(angle > 360.0)", "(angle > 720.0)"),
 ("W33", W, "a power law without its exponent", 'deck.set("bc.inflow_alpha", float(p.power_law_exponent))', "pass"),
 ("W34", W, "the margin may change sign", "np.minimum(0.0, 2.0 * face), np.maximum(0.0, 2.0 * face)", "-1.0e9, 1.0e9"),
 ("W35", W, "net flow of two faces only", "(-v[0], dx), (v[-1], dx)]", "]"),
 ("W36", W, "net flow never refused", "if change > MAX_IMBALANCE * along:", "if False:"),
 ("W37", W, "outflow's imbalance not said", "abs(net) > NOTED_IMBALANCE * inflow", "False"),
 ("W38", W, "sequencing left in the plan", "plan.hierarchy_levels, plan.grid_sequencing = 1, False", "pass"),
 ("W39", W, "inert inflow inputs accepted", 'startswith("bc.inflow_")', 'startswith("bc.inflowx_")'),
 ("W40", W, "no trace of the grids for STEER's record", 'out.write("wind grids %s\\n" % digest)', "pass"),
 ("P1", P, "the grids' height not required", 'for name in ("height",) if plan.wind_grid', 'for name in () if plan.wind_grid'),
 ("B1", B, "no checkpoint for the patches", 'checkpoint=self.case["output"]["checkpoint"] or bool(p.patches))', "checkpoint=False)"),
 ("B2", B, "an old parent kept by run.sh", 'lines.append("  rm -rf %s/chk00000', 'str("  rm -rf %s/chk00000'),
 ("B3", B, "the grids not among the data files", "result.files.append(wind_grid.DATA)", "pass"),
 ("R1", R, "the parent's deck not in the resume list", 'files.append("wind_grid/inputs")', "pass"),
]

if __name__ == "__main__":
    gryning_mutants.main(set(sys.argv[1:]), M, "test_steer_wind_grid")
