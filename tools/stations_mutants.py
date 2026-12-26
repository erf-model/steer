#!/usr/bin/env python3
"""
The mutants (one statement each) of the fit to weather stations (tools/steer_library/stations.py and the fit
command of tools/make_steer_library.py), each run against the self-test (tools/test_steer_stations.py) in a scratch
copy of the files. Every mutant must make the self-test fail. The table is in docs/testing.rst.

    python3 tools/stations_mutants.py [W1 W4 ...]
"""
import os
import sys

import atm_mutants

S, C = os.path.join("steer_library", "stations.py"), "make_steer_library.py"
M = [
 ("W1", S, "the stationary direction with a sign wrong", "t = (p * s - q * r) / below", "t = (p * s + q * r) / below"),
 ("W2", S, "sectors only, no direction between them", "            if 0.0 < t < 1.0:", "            if False:"),
 ("W3", S, "no pair across north", "for i in range(n if n > 1 else 0):", "for i in range(n - 1 if n > 1 else 0):"),
 ("W4", S, "the blend not divided by its length", "* self.at[j]) / length", "* self.at[j])"),
 ("W5", S, "a wind blowing backwards accepted", "        if speed > 0.0 and (best", "        if (best"),
 ("W6", S, "the speed from the lengths, not least squares", "    speed = ao / aa if", "    speed = math.sqrt((o * o).sum() / aa) if"),
 ("W7", S, "the first candidate kept", "(best is None or sq < best[0])", "best is None"),
 ("W8", S, "the rms per component", "math.sqrt(sq / len(use))", "math.sqrt(sq / (2 * len(use)))"),
 ("W9", S, "unconverged sectors used", 'self.sectors = [s for s in lib.sectors if s["converged"]]', "self.sectors = list(lib.sectors)"),
 ("W10", S, "neighbours of an unconverged sector blended", "            a, b = lib.sectors[i][\"direction\"], lib.sectors[(i + 1) % n][\"direction\"]\n",
  "            n = len(self.sectors)\n            a, b = self.sectors[i % n][\"direction\"], self.sectors[(i + 1) % n][\"direction\"]\n"),
 ("W11", S, "sectors 180 degrees or more apart blended", "b in place_of and width < 180.0:", "b in place_of:"),
 ("W12", S, "the inflow direction as the reference wind's", '_components(1.0, s["reference_direction"])', '_components(1.0, s["direction"])'),
 ("W13", S, "the station kept in its own left-out fit", "> SAME_SITE]", ">= 0.0]"),
 ("W14", S, "every station's fit at the first height", 'field = lib.wind(s["direction"], 1.0, h)', 'field = lib.wind(s["direction"], 1.0, stations[0].height)'),
 ("W15", S, "the direction the wind blows towards", "return -speed * math.sin(a), -speed * math.cos(a)", "return speed * math.sin(a), speed * math.cos(a)"),
 ("W16", S, "miles per hour as knots", '"mph": 0.44704', '"mph": 1852.0 / 3600.0'),
 ("W17", S, "km/h multiplied", '"kph": 1.0 / 3.6', '"kph": 3.6'),
 ("W18", S, "knots in statute miles", '"kts": 1852.0 / 3600.0', '"kts": 1609.344 / 3600.0'),
 ("W19", S, "the weights in time swapped", "u, v = (1.0 - t) * ua + t * ub,", "u, v = t * ua + (1.0 - t) * ub,"),
 ("W20", S, "reports not sorted in time", "key=lambda r: r.time or datetime.datetime.min)", "key=lambda r: 0)"),
 ("W21", S, "any gap interpolated", "        if gap > max_gap:", "        if False:"),
 ("W22", S, "a gap equal to the limit refused", "        if gap > max_gap:", "        if gap >= max_gap:"),
 ("W23", S, "any --max-gap accepted", "0.0 < max_gap <= MAX_GAP_LIMIT", "True"),
 ("W24", S, "a missing report as a calm", "        speed = direction = None\n", "        speed = direction = 0.0\n"),
 ("W25", S, "true north taken as grid north", "            u, v = c * u - s * v, s * u + c * v ", "            u, v = u, v "),
 ("W26", S, "the convergence added", "            u, v = c * u - s * v, s * u + c * v ", "            u, v = c * u + s * v, -s * u + c * v "),
 ("W27", "steer_case/geo.py", "the convergence without the latitude", " * np.sin(np.radians(lat))", ""),
 ("W28", S, "the origin added", "float(east) - frame.origin[0]", "float(east) + frame.origin[0]"),
 ("W29", S, "a station outside the domain accepted", "        if not (lib.x[0] <= x <= lib.x[-1] and lib.y[0] <= y <= lib.y[-1]):", "        if False:"),
 ("W30", S, "a wind blowing backwards counted as close", "bool(speed > 0.0 and math", "bool(math"),
 ("W31", S, "the nearest height, however far", "> HEIGHT_TOL:", "> 1.0e9:"),
 ("W32", S, "a stratified library accepted", '    if theta != "neutral":', "    if False:"),
 ("W33", S, "no note for a geostrophic drive", 'startswith("geostrophic")', 'startswith("none")'),
 ("W34", S, "an unknown column ignored", "        if c not in COLUMNS:", "        if False:"),
 ("W35", S, "a second report accepted", "        if (name, when) in seen:", "        if False:"),
 ("W36", S, "a station that moves accepted", "        if where_is.setdefault(name, value) != value:", "        if False:"),
 ("W37", S, "a negative speed accepted", "            if not 0.0 <= speed <= MAX_SPEED:", "            if speed > MAX_SPEED:"),
 ("W38", S, "any direction accepted", "if not 0.0 <= direction <= 360.0:", "if False:"),
 ("W39", S, "a speed with no direction as north", "            elif speed > 0.0:", "            elif False:"),
 ("W40", S, "a height of 0 accepted", 'if value["height"] <= 0.0:', "if False:"),
 ("W41", S, "the margin ten times smaller", "CLOSE = 0.25 ", "CLOSE = 0.025 "),
 ("W42", S, "a range split at north", "            while close[(end + 1) % 360]:", "            while end < 359 and close[end + 1]:"),
 ("W43", S, "a time column with no --station-time", "    if timed and when is None:", "    if False:"),
 ("W44", S, "a latitude out of range accepted", 'if "lat" in value and not', 'if False and not'),
 ("W45", C, "--station-units ignored", "read_stations(a.stations, a.station_units)", "read_stations(a.stations)"),
 ("W46", C, "--max-gap ignored", "stations.MAX_GAP if a.max_gap is None else a.max_gap", "stations.MAX_GAP"),
 ("W47", C, "--max-gap without --station-time", "    if a.max_gap is not None and a.station_time is None:", "    if False:"),
 ("W48", C, "the case not checked", "    note = stations.check_case(lib)", "    note = None"),
 ("W49", C, "the fitted speed not used", "    a.direction, a.speed = best.direction, best.speed", "    a.direction, a.speed = best.direction, 1.0"),
 ("W50", C, "output checks skipped for fit", 'if a.command in ("query", "fit"):', 'if a.command == "query":'),
 ("W51", S, "the misfit against the left-out fit's column", "(result.u[n], result.v[n]), (hu[n], hv[n])", "(hu[n], hv[n]), (result.u[n], result.v[n])"),
 ("W52", S, "a report at the time not taken alone", "before = [r for r in rs if r.time <= when]", "before = [r for r in rs if r.time < when]"),
 ("W53", S, "a round-off speed as a fit", "abs(ao) > ROUND_OFF * math.sqrt(aa * (o * o).sum())", "aa > 0.0"),
 ("W54", S, "opposite winds halfway not a calm", "if math.hypot(u, v) > CALM else", "if True else"),
 ("W55", S, "a mast's other sensor kept", "SAME_SITE = 1.0 ", "SAME_SITE = 0.0 "),
 ("W56", S, "the fit's direction not in its range", "    return sorted(out + [(best, best)])", "    return out"),
 ("W57", S, "the range not stretched down to the fit", "        if (lo - best) % 360.0 < 1.0:", "        if False:"),
 ("W58", S, "the range not stretched up to the fit", "        if (best - hi) % 360.0 < 1.0:", "        if False:"),
 ("W59", S, "no edge of the library", "            return not (any(", "            return False and (any("),
 ("W60", S, "a direction between sectors as an edge", '        if s["direction"] == result.direction:', "        if True:"),
 ("W61", S, "a speed of any size accepted", "MAX_SPEED = 150.0 ", "MAX_SPEED = 1.0e9 "),
 ("W62", S, "the empty columns of a spreadsheet refused", "    while names and not names[-1]:", "    while False:"),
 ("W63", S, "the empty row of a spreadsheet refused", "        if not any(c.strip() for c in row): ", "        if False: "),
 ("W64", S, "values beyond the columns dropped", "        if not any(c.strip() for c in row[len(names):]):", "        if True:"),
 ("W65", S, "a CSV error not caught", "    except csv.Error as err:", "    except ZeroDivisionError as err:"),
 ("W66", S, "no note for the Gryning profile", '    if profile == "gryning" and "auto" in lengths:', "    if False:"),
 ("W67", S, "a note for a Gryning profile of fixed lengths", '    if profile == "gryning" and "auto" in lengths:', '    if profile == "gryning":'),
 ("W68", S, "abl.theta of steer_inputs ignored", 'deck.get("abl.theta", (case', 'dict().get("abl.theta", (case'),
 ("W69", S, "abl.drive of steer_inputs ignored", 'deck.get("abl.drive", wind', 'dict().get("abl.drive", wind'),
 ("W70", C, "the output height checked after the fit", "    lib.level(a.height)\n    if a.station_kml", "    if a.station_kml"),
 ("W71", C, "the report written over the station file", "        if os.path.realpath(a.report) == os.path.realpath(a.stations):", "        if False:"),
 ("W72", C, "the report's folder checked last", "        if os.path.isdir(a.report) or not", "        if False and not"),
 ("W73", C, "no note at the edge", "    if stations.at_edge(unit, best):", "    if False:"),
 ("W74", S, "a NUL character left to the csv module", "    if \"\\0\" in text:", "    if False:"),
]
COPIED = atm_mutants.COPIED + ("test_steer_stations.py",)


if __name__ == "__main__":
    atm_mutants.M, atm_mutants.COPIED, atm_mutants.TEST = M, COPIED, "test_steer_stations"
    atm_mutants.run(set(sys.argv[1:]))
