#!/usr/bin/env python3
"""
The mutants (one statement each) of the velocity-fluctuation, u/v and JSON grids of a wind library
(tools/steer_library/turbulence.py, jsongrid.py, turned_wind of geographic.py, the uv grids of grids.py and the options
of tools/make_steer_library.py), each run against the self-test (tools/test_steer_turbulence.py) in a scratch copy of
the files. Every mutant must make the self-test fail. The table is in docs/testing.rst.

    python3 tools/turbulence_mutants.py [T1 T4 ...]
"""
import os
import sys

import atm_mutants

L = "steer_library"
T, J, N, G = (os.path.join(L, n) for n in ("turbulence.py", "jsongrid.py", "geographic.py", "grids.py"))
C = "make_steer_library.py"
M = [
 ("T1", T, "the square root of 2 k", "np.sqrt(2.0 / 3.0 * k)", "np.sqrt(2.0 * k)"),
 ("T2", T, "no square root", "return np.sqrt(2.0 / 3.0 * k)", "return 2.0 / 3.0 * k"),
 ("T3", T, "a negative k accepted", "    if (k < 0.0).any():", "    if False:"),
 ("T4", T, "every height of the library in the column", "for h in lib.heights if h <= top)", "for h in lib.heights)"),
 ("T5", T, "the top height left out", "if h <= top)", "if h < top or h == min(lib.heights))"),
 ("T6", T, "the lowest height left out", "return sorted(h for h in lib.heights if h <= top)", "return sorted(h for h in lib.heights if h <= top)[-1:]"),
 ("T7", T, "the heights in the order they were built", "return sorted(h for h in lib.heights if h <= top)", "return [h for h in lib.heights if h <= top]"),
 ("T8", T, "the mean over the column", "np.max(column, axis=0)", "np.mean(column, axis=0)"),
 ("T9", T, "the k of the grid's height only", '[lib.wind(direction, speed, h)["k"] for h in', '[lib.wind(direction, speed, height)["k"] for h in'),
 ("T10", T, "the refusal names --height", '"--turbulence-column: " + str(err).replace("--height: ", "", 1)', "str(err)"),
 ("T11", J, "the south row first", "nodata).T[::-1]", "nodata).T"),
 ("T12", J, "NaN written as it is", "np.where(np.isfinite(field), field, nodata)", "field"),
 ("T13", J, "a comma after the last row", '(",\\n" if n < ny - 1 else "\\n")', '",\\n"'),
 ("T14", J, "columns and rows exchanged in the header", "% (nx, ny, digits", "% (ny, nx, digits"),
 ("T15", J, "the corner's coordinates exchanged", "digits, corner[0], digits, corner[1]", "digits, corner[1], digits, corner[0]"),
 ("T16", J, "two decimals as WindNinja", '",".join("%.9g" % a', '",".join("%.2f" % a'),
 ("T17", J, "the projection's quotes not escaped", 'json.dumps((wkt or "").strip())', '\'"%s"\' % (wkt or "").strip()'),
 ("T18", J, "the reader keeps the north row first", "data.reshape(ny, nx)[::-1].T", "data.reshape(ny, nx).T"),
 ("T19", J, "the reader does not count the values", "    if data.shape != (nx * ny,):", "    if False:"),
 ("T20", N, "the wind turned the other way", "return u * c + v * s, v * c - u * s", "return u * c - v * s, v * c + u * s"),
 ("T21", G, "u and v from grid north always", "            if turn is not None:\n                u, v", "            if False:\n                u, v"),
 ("T22", G, "u and v in m/s whatever the units", 'layers += [("u", u * factor, "Wind U Component", units), ("v", v * factor,', 'layers += [("u", u, "Wind U Component", units), ("v", v,'),
 ("T23", G, "u and v exchanged", "u, v = sample(fields[wind[1]]), sample(fields[wind[2]])", "v, u = sample(fields[wind[1]]), sample(fields[wind[2]])"),
 ("T24", G, "the JSON corner at the first cell's centre", "(place.origin[0] + float(xs[0]) - 0.5 * h,", "(place.origin[0] + float(xs[0]),"),
 ("T25", G, "the case frame's origin left out of the JSON corner", "place.origin[1] + float(ys[0]) - 0.5 * h)", "float(ys[0]) - 0.5 * h)"),
 ("T26", G, "the given projection left out of the JSON", "NODATA, prj_text or place.prj())", "NODATA, place.prj())"),
 ("T27", G, "no words for the band's name", "TITLES.get(name, name)", "name"),
 ("T28", G, "--uv with no grid accepted", "    if uv and not rasters:", "    if False:"),
 ("T29", C, "the fluctuation in m/s whatever the units", '("speed", "u", "v"), extra, extra, prepared)', '("speed", "u", "v"), extra, (), prepared)'),
 ("T30", C, "the fluctuation written without its option", '            del more["velfluct"]', "            pass"),
 ("T31", C, "the turbulence options without a grid ignored", "            if given and not (a.grids and set(a.formats) & set(grids.RASTERS)):", "            if False:"),
 ("T32", C, "--uv without --grids ignored", ', ("--uv", a.uv)):', "):"),
 ("T33", C, "--uv not passed on", "a.grid_coordinates, a.uv)\n        written", "a.grid_coordinates)\n        written"),
 ("T34", C, "fit refuses the column's top after the fit", "    if a.turbulence_column is not None:\n        turbulence.column_heights", "    if False:\n        turbulence.column_heights"),
 ("T35", G, "the geographic grids' turn left out", "speed, turn = speed * factor, sample.turn", "speed, turn = speed * factor, None"),
 ("T36", C, "fit refuses --uv without a grid after the fit", "    elif a.uv and not set(a.formats) & set(grids.RASTERS):", "    elif False:"),
]
COPIED = atm_mutants.COPIED + ("test_steer_gis.py", "tiff_to_xyz.py", "test_steer_turbulence.py")


if __name__ == "__main__":
    atm_mutants.M, atm_mutants.COPIED, atm_mutants.TEST = M, COPIED, "test_steer_turbulence"
    atm_mutants.run(set(sys.argv[1:]))
