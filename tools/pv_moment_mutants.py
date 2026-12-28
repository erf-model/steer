#!/usr/bin/env python3
"""
The one-line mutants of the moment table's reader (tools/pv_moment_table.py, R), each run against its unit tests
(tools/test_pv_moment_table.py), and of the case's script (Tests/Canonical_RANS/PV_Moment_Table/pv_moment.py, M),
each run against that script's self-test, in a scratch copy. Every mutant must make its test fail. The tables are in
docs/testing.rst.

    python3 tools/pv_moment_mutants.py [R1 M3 ...]
"""
import os
import shutil
import subprocess
import sys
import tempfile

CASE = os.path.join("Tests", "Canonical_RANS", "PV_Moment_Table")
R, S = os.path.join("tools", "pv_moment_table.py"), os.path.join(CASE, "pv_moment.py")
LEVELS = [os.path.join(CASE, f) for f in ("zlevels_coarse.txt", "zlevels.txt", "inputs_base")]
M = [
 ("R1", R, "the nearest point in place of interpolation", "        t = (angle - a[0]) / (b[0] - a[0])", "        t = round((angle - a[0]) / (b[0] - a[0]))"),
 ("R2", R, "an angle below the range takes the first point", "        if angle < lo or angle > hi:", "        if angle > hi:"),
 ("R3", R, "an angle above the range takes the last line", "        if angle < lo or angle > hi:", "        if angle < lo:"),
 ("R4", R, "the excluded range not refused", "            if a < angle < b:", "            if False:"),
 ("R5", R, "the ends of the excluded range refused too", "            if a < angle < b:", "            if a <= angle <= b:"),
 ("R6", R, "the slope per degree", "            return (r[m + 1][1] - r[m][1]) / math.radians(angles[m + 1] - angles[m])", "            return (r[m + 1][1] - r[m][1]) / (angles[m + 1] - angles[m])"),
 ("R7", R, "the slope across the excluded range counted", "            if m < 0 or m + 1 >= len(r) or not self._open(angles[m], angles[m + 1]):", "            if m < 0 or m + 1 >= len(r):"),
 ("R8", R, "the slope at a point from the line below only", "            s = [x for x in (slope(i - 1), slope(i)) if x is not None]", "            s = [x for x in (slope(i - 1), slope(i)) if x is not None][:1]"),
 ("R9", R, "C_X and C_Z exchanged between points", "        return q * a[1] + t * b[1], q * a[2] + t * b[2], q * a[3] + t * b[3], slope(i - 1)", "        return q * a[1] + t * b[1], q * a[3] + t * b[3], q * a[2] + t * b[2], slope(i - 1)"),
 ("R10", R, "a wind onto the back not mirrored", "        mirror = un2 < 0", "        mirror = False"),
 ("R11", R, "the mirrored force along x not reversed", "            cm, cx = -cm, -cx ", "            cm = -cm          "),
 ("R12", R, "the mirrored moment not reversed", "            cm, cx = -cm, -cx ", "            cx = -cx          "),
 ("R13", R, "the moment with one chord", "        return dict(moment=q * self.chord * cm,", "        return dict(moment=q * cm,"),
 ("R14", R, "the loads without the half", "        q = 0.5 * rho * abs(un2) * self.chord * self.length", "        q = rho * abs(un2) * self.chord * self.length"),
 ("R15", R, "the loads without the density", "        q = 0.5 * rho * abs(un2) * self.chord * self.length", "        q = 0.5 * abs(un2) * self.chord * self.length"),
 ("R16", R, "a density of zero accepted", "        if not (math.isfinite(rho) and rho > 0):", "        if not math.isfinite(rho):"),
 ("R17", R, "angles that do not ascend accepted", "            if rows[name] and not v[0] > rows[name][-1][0]:", "            if False:"),
 ("R18", R, "one angle makes a row class", "        if len(r) < 2:", "        if len(r) < 1:"),
 ("R19", R, "an excluded range that is not a gap of the table accepted", "            if lo not in angles or hi not in angles or angles.index(hi) != angles.index(lo) + 1:", "            if lo not in angles or hi not in angles:"),
 ("R20", R, "a NaN coefficient accepted", "        if not all(math.isfinite(x) for x in v):", "        if False:"),
 ("R21", R, "the geometry's pitch and chord exchanged", "    return MomentTable(path, *geometry, excluded, rows, ", "    return MomentTable(path, geometry[1], geometry[0], geometry[2], geometry[3], excluded, rows, "),
 ("R22", R, "a NaN wind accepted", "        if not math.isfinite(un2):", "        if False:"),
 ("R23", R, "an unknown row class takes the first", "        if row not in self.rows:", "        if False:"),
 ("R24", R, "excluded ranges that meet accepted", "        if a < d and c < b or b == c:", "        if False:"),
 ("R25", R, "an excluded range at an end of the table accepted", "            if lo == angles[0] or hi == angles[-1]:", "            if False:"),
 ("R26", R, "a byte-order mark read as text", "        with open(path, encoding=\"utf-8-sig\") as f:", "        with open(path, encoding=\"utf-8\") as f:"),
 ("R27", R, "the mirrored angle's refusal without the angle asked for", "            if not mirror:\n                raise", "            raise"),
 ("R28", R, "a table length of zero accepted", "            if not all(x > 0 for x in geometry):", "            if not all(x > 0 for x in geometry[:3]):"),
 ("R29", R, "an angle of -90 degrees accepted", "            if not -90 < v[0] < 90:", "            if not v[0] < 90:"),
 ("R30", R, "a line with five numbers accepted", "        if len(tokens) != count:", "        if len(tokens) < count:"),
 ("R31", R, "the command line's default density 1", "default=1.225, help", "default=1.0, help"),
 ("R32", R, "the bounds of the first row class for every class", "        r = self._row(row)\n        return r[0][0], r[-1][0]", "        r = self._row(next(iter(self.rows)))\n        return r[0][0], r[-1][0]"),
 ("R33", R, "the command line prints F_x as F_z", "F_z {v['fz']:.9e} N", "F_z {v['fx']:.9e} N"),
 ("R34", R, "the listing prints C_X twice", "{p[2]:12.5e} {p[3]:12.5e} {t.coefficients", "{p[2]:12.5e} {p[2]:12.5e} {t.coefficients"),
 ("R35", R, "a file with the two run columns on some lines accepted", "            v = numbers(t, columns, where)", "            v = numbers(t, 6 if len(t) == 6 else 4, where)"),
 ("R36", R, "a slab wind of zero in a run column accepted", "                if not (v[4] > 0 and v[5] > 0):", "                if not v[4] > 0:"),
 ("R37", R, "the two run columns exchanged", "                runs[name].append((v[4], v[5]))", "                runs[name].append((v[5], v[4]))"),
 ("M1", S, "the tables in the file's order", "    rows.sort(key=lambda r: r[\"x\"])", "    pass"),
 ("M2", S, "a file with a table missing accepted", "    if len(rows) != ROWS or column not in rows[0]:", "    if column not in rows[0]:"),
 ("M3", S, "a file without the column accepted", "    if len(rows) != ROWS or column not in rows[0]:", "    if len(rows) != ROWS:"),
 ("M4", S, "a table at another place accepted", "        if abs(rows[row - 1][\"x\"] - (FIRST_ROW_X + (row - 1) * PITCH)) > 1e-6:", "        if False:"),
 ("M5", S, "the layers above 3 m growing by 1.2", "        dz *= 1.1", "        dz *= 1.2"),
 ("M8", S, "the moment with the file's sign", "    moment = -load[\"moment\"]", "    moment = load[\"moment\"]"),
 ("M9", S, "C_M with one chord", "                cm=moment / (q * CHORD), cx", "                cm=moment / q, cx"),
 ("M10", S, "the dynamic pressure without the half", "    q = 0.5 * un2 * CHORD * TABLE_LENGTH", "    q = un2 * CHORD * TABLE_LENGTH"),
 ("M11", S, "the normal force with the lift's sign wrong", "    normal = load[\"Fx\"] * math.sin(beta) - load[\"Fz\"] * math.cos(beta)", "    normal = load[\"Fx\"] * math.sin(beta) + load[\"Fz\"] * math.cos(beta)"),
 ("M12", S, "C_M by the reference speed from the slab's wind", "                cm_ref=moment / (0.5 * u_ref ** 2 * CHORD ** 2 * TABLE_LENGTH),", "                cm_ref=moment / (0.5 * un2 * CHORD ** 2 * TABLE_LENGTH),"),
 ("M13", S, "a case that is not steady in the table", "        if not all(steady(r) for r in mine.values()):", "        if False:"),
 ("M14", S, "a case at another wind speed in the table", "        if case not in CASES or not in_table(case):", "        if case not in CASES:"),
 ("M15", S, "the interior rows' C_M from the first of them", "        out[\"interior\"].append((angle,) + tuple(sum(mine[r][k] for r in INTERIOR) / len(INTERIOR)", "        out[\"interior\"].append((angle,) + tuple(sum(mine[INTERIOR[0]][k] for r in INTERIOR) / len(INTERIOR)"),
 ("M16", S, "the first row class from row 2", "        out[\"first\"].append((angle,) + tuple(mine[FIRST][k] for k in (\"cm\", \"cx\", \"cz\")) + run((FIRST,)))", "        out[\"first\"].append((angle,) + tuple(mine[FIRST + 1][k] for k in (\"cm\", \"cx\", \"cz\")) + run((FIRST,)))"),
 ("M17", S, "the table's angles in the order of the cases", "        pts.sort()", "        pass"),
 ("M31", S, "a case with an oblique wind in the table", "    return p[\"ustar\"] == USTAR and p[\"direction\"] == 0.0 and p[\"mesh\"] == \"table\"", "    return p[\"ustar\"] == USTAR and p[\"mesh\"] == \"table\""),
 ("M32", S, "the residual from the column before the last", "                its, r = int(t[0]), float(t[-1])", "                its, r = int(t[0]), float(t[-2])"),
 ("M33", S, "every run counted steady", "            if line.startswith(\"steer: steady after \"):", "            if True:"),
 ("M34", S, "the first iteration line's count kept", "                its, r = int(t[0]), float(t[-1])", "                its, r = (its or int(t[0])), float(t[-1])"),
 ("M24", S, "no excluded range about a case that is not steady", "        if below and above:", "        if False:"),
 ("M25", S, "excluded ranges that meet not joined", "        if merged and lo <= merged[-1][1]:", "        if False:"),
 ("M26", S, "the angles inside an excluded range kept", "    keep = [a for a in angles if not any(lo < a < hi for lo, hi, _ in merged)]", "    keep = list(angles)"),
 ("M28", S, "a lone angle at the table's end kept", "    while merged and len(keep) > 1 and (merged[0][0] == keep[0] or merged[-1][1] == keep[-1]):", "    while False:"),
 ("M29", S, "a NaN difference replaced by the next number", "    return not math.isnan(worst) and (math.isnan(e) or e > worst)", "    return math.isnan(worst) or math.isnan(e) or e > worst"),
 ("M30", S, "a NaN difference not counted", "    return not math.isnan(worst) and (math.isnan(e) or e > worst)", "    return not math.isnan(worst) and e > worst"),
 ("M27", S, "a case on another mesh in the table", "    return p[\"ustar\"] == USTAR and p[\"direction\"] == 0.0 and p[\"mesh\"] == \"table\"", "    return p[\"ustar\"] == USTAR and p[\"direction\"] == 0.0"),
 ("M20", S, "the geometry line with the pitch before the chord", "         f\"geometry {CHORD:g} {PITCH:g} {AXIS:g} {TABLE_LENGTH:g}\"]", "         f\"geometry {PITCH:g} {CHORD:g} {AXIS:g} {TABLE_LENGTH:g}\"]"),
 ("M21", S, "the reference value from the nearest cell below", "            return f[k] + t * (f[k + 1] - f[k])", "            return f[k]"),
 ("M35", S, "the solver's verdict alone", "    return bool(row[\"converged\"]) or row[\"residual_max\"] < R_STEADY", "    return bool(row[\"converged\"])"),
 ("M36", S, "a held residual norm of twice the bound", "    return bool(row[\"converged\"]) or row[\"residual_max\"] < R_STEADY", "    return bool(row[\"converged\"]) or row[\"residual_max\"] < 2 * R_STEADY"),
 ("M37", S, "the held residual norm over the whole run", "    last = [x for i, x in history if i > its - HOLD]", "    last = [x for i, x in history]"),
 ("M38", S, "a short log's residual norm held", "    whole = any(i <= its - HOLD for i, _ in history) and", "    whole = its > HOLD and"),
 ("M39", S, "a column of cells closed by its near edge", "if (i + 0.5) * dx <= half)", "if i * dx < half)"),
 ("M40", S, "a NaN in the held residual norms passed over", " and not any(math.isnan(x) for x in last)", ""),
 ("M41", S, "the residual norm held for half as long", "R_STEADY, HOLD = 1e-4, 1000", "R_STEADY, HOLD = 1e-4, 501"),
 ("M42", S, "a missing case of the table accepted", "    if missing:", "    if False:"),
 ("M43", S, "a wrong count of closed faces accepted", "    if not counts or [int(n) for n in counts[0][1:]] != [0, want]:", "    if not counts:"),
 ("M53", S, "closed faces along the rows accepted", "    if not counts or [int(n) for n in counts[0][1:]] != [0, want]:", "    if not counts or int(counts[0][2]) != want:"),
 ("M44", S, "the layers of the table's mesh on every mesh", "{len(levels(p['mesh'])) - 1}", "{len(levels()) - 1}"),
 ("M45", S, "the angle's sign reversed in the keys", "f\"pv.tracker_angle={p['angle']:g}\"", "f\"pv.tracker_angle={-p['angle']:g}\""),
 ("M46", S, "the pressure solve's limit left out on the finest cells", "    if p[\"mesh\"] == \"fine\":", "    if False:"),
 ("M47", S, "every row with the first row's wind", "        un2 = wind[row - 1][\"un2\"]", "        un2 = wind[0][\"un2\"]"),
 ("M48", S, "every row with the first row's load", "coefficients(p[\"angle\"], loads[row - 1], un2, u_ref)", "coefficients(p[\"angle\"], loads[0], un2, u_ref)"),
 ("M49", S, "the reference speed at 9 m", "Z_REF = 10.0 ", "Z_REF = 9.0 "),
 ("M50", S, "another axis height in the geometry line", "AXIS = 1.5 ", "AXIS = 1.6 "),
 ("M51", S, "a table 0.4 m from its place accepted", "PITCH)) > 1e-6:", "PITCH)) > 0.4:"),
 ("M52", S, "a lone angle at the high end kept", "(merged[0][0] == keep[0] or merged[-1][1] == keep[-1]):", "(merged[0][0] == keep[0]):"),
 ("M54", S, "the interior rows' slab wind from the first of them", "sum(mine[r][\"un2\"] / mine[r][\"u_ref\"] ** 2 for r in rows) / len(rows)", "mine[rows[0]][\"un2\"] / mine[rows[0]][\"u_ref\"] ** 2"),
 ("M55", S, "the slab wind over the inflow's speed, not its square", "mine[r][\"u_ref\"] ** 2 for r in rows", "mine[r][\"u_ref\"] for r in rows"),
 ("M23", S, "the table's coefficients written with 3 digits", "{p[1]:.9e} {p[2]:.9e} {p[3]:.9e} {p[4]:g}", "{p[1]:.2e} {p[2]:.2e} {p[3]:.2e} {p[4]:g}"),
]


def run(selected):
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    survived = []
    unknown = selected - {m[0] for m in M}
    if unknown:
        raise SystemExit(f"no mutant named {sorted(unknown)}")
    for tag, name, what, old, new in M:
        if selected and tag not in selected:
            continue
        src = open(os.path.join(root, name)).read()
        if src.count(old) != 1:
            raise SystemExit(f"{tag}: the line to mutate is not found once in {name}: {old!r}")
        with tempfile.TemporaryDirectory() as d:
            shutil.copytree(os.path.join(root, "extern_erf"), os.path.join(d, "extern_erf"))
            os.makedirs(os.path.join(d, CASE))
            os.makedirs(os.path.join(d, "tools"))
            for other in [R, S, os.path.join("tools", "test_pv_moment_table.py")] + LEVELS:
                shutil.copy(os.path.join(root, other), os.path.join(d, other))
            open(os.path.join(d, name), "w").write(src.replace(old, new))
            env = {**os.environ, "PYTHONDONTWRITEBYTECODE": "1"}
            if name == R:
                r = subprocess.run([sys.executable, "-m", "unittest", "test_pv_moment_table"], capture_output=True,
                                   text=True, env=env, cwd=os.path.join(d, "tools"))
                ran = "Ran " in r.stderr
            else:
                r = subprocess.run([sys.executable, os.path.join(d, S), "selftest"], capture_output=True, text=True, env=env)
                # a killed script mutant reports a failed expectation or the script's own refusal, not a traceback alone
                ran = "ok  " in r.stdout and (r.returncode == 0 or "FAIL" in r.stdout
                                              or "Traceback" not in r.stderr)
        out = r.stdout + r.stderr
        if not ran or "No module named" in out or "can't open file" in out:
            raise SystemExit(f"{tag}: the test did not run:\n{out[-2000:]}")
        killed = r.returncode != 0
        print(f"{tag:4s} {'killed' if killed else 'SURVIVED':8s} {what}")
        if not killed:
            survived.append(tag)
    if survived:
        raise SystemExit(f"{len(survived)} mutant(s) survived: {' '.join(survived)}")


if __name__ == "__main__":
    run(set(sys.argv[1:]))
