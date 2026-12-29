#!/usr/bin/env python3
"""
The one-line mutants of the loop of turning PV tables (Tests/Canonical_RANS/PV_Torsion_Patch/pv_patch.py), each run
against its self-test in a scratch copy. Every mutant must make the self-test fail. The table is in docs/testing.rst.

    python3 tools/pv_patch_mutants.py [L1 L3 ...]
"""
import concurrent.futures
import os
import shutil
import subprocess
import sys
import tempfile

CASE = os.path.join("Tests", "Canonical_RANS", "PV_Torsion_Patch", "pv_patch.py")
MOMENT = os.path.join("Tests", "Canonical_RANS", "PV_Moment_Table")
NEEDS = [os.path.join(os.path.dirname(CASE), "inputs_patch"), os.path.join(MOMENT, "zlevels.txt"),
         os.path.join(MOMENT, "pv_moment.py"), os.path.join(MOMENT, "moment_table.txt"),
         os.path.join("tools", "pv_moment_table.py"), os.path.join("tools", "pv_torsion.py"),
         os.path.join("extern_erf", "erf_plotfile.py")]
JOBS = 4
M = [
 ("L1", "the load turns the table the other way", "math.degrees(m / stiffness) for m in moments]\n        steps", "math.degrees(-m / stiffness) for m in moments]\n        steps"),
 ("L2", "the twist left in radians", "after = [COMMANDED + math.degrees(m / stiffness)", "after = [COMMANDED + (m / stiffness)"),
 ("L3", "the twist added to the last angle", "after = [COMMANDED + math.degrees(m / stiffness) for m in moments]", "after = [t + math.degrees(m / stiffness) for t, m in zip(angles, moments)]"),
 ("L4", "every table given the first one's angle", "        angles = after\n", "        angles = [after[0]] * ROWS\n"),
 ("L5", "the loop ends when one table has settled", "        change = max(abs(b - a)", "        change = min(abs(b - a)"),
 ("L6", "a loop of one run accepted", "        if len(steps) > 1 and change <=", "        if change <="),
 ("L7", "a loop that goes round not seen", "return steps, \"cycle\"", "pass"),
 ("L8", "an angle outside the moment table's not seen", "        if not all(abs(b) <= LARGEST for b in after):       # a NaN too", "        if False:"),
 ("L9", "a load that is not a number accepted", "if not all(abs(b) <= LARGEST for b in after)", "if any(abs(b) > LARGEST for b in after)"),
 ("L10", "one run more than allowed", "        if len(steps) == max_steps:", "        if len(steps) > max_steps:"),
 ("L11", "the low edge's height without the half", "pm.AXIS - 0.5 * pm.CHORD * abs(", "pm.AXIS - pm.CHORD * abs("),
 ("L12", "a negative angle lifts the low edge", "abs(math.sin(math.radians(angle)))\n", "math.sin(math.radians(angle))\n"),
 ("L13", "every table at the first row's place", "    return pm.FIRST_ROW_X + (row - 1) * pm.PITCH", "    return pm.FIRST_ROW_X"),
 ("L14", "the moment with pv.force_file's sign", "[-RHO * r[\"moment\"]", "[RHO * r[\"moment\"]"),
 ("L15", "the moment per unit density", "[-RHO * r[\"moment\"]", "[-r[\"moment\"]"),
 ("L16", "stiff compares the last run with itself", "zip(steps[0], steps[-1]) for k in (\"moment\"", "zip(steps[-1], steps[-1]) for k in (\"moment\""),
 ("L17", "stiff accepts a single run", "if not steps or len(steps) < 2 or", "if not steps or"),
 ("L18", "stiff leaves the slab wind out", "for k in (\"moment\", \"un2\", \"angle\")]", "for k in (\"moment\", \"angle\")]"),
 ("L19", "same compares the first runs", "zip(x[case][-1], y[case][-1])", "zip(x[case][0], y[case][0])"),
 ("L20", "same leaves the angle out", "for k in (\"angle\", \"moment\", \"un2\")]", "for k in (\"moment\", \"un2\")]"),
 ("L21", "the layouts put together by the tables' numbers", "both.append(sorted(csv.DictReader(fh), key=lambda r: float(r[\"x\"])))", "both.append(list(csv.DictReader(fh)))"),
 ("L22", "the layouts' loads left out", "for k in (\"x\",) + columns]", "for k in (\"x\",)]"),
 ("L23", "compare accepts any status", "ok = ok and status == ENDS.get(case, \"converged\") and flow", "ok = ok and flow"),
 ("L24", "compare accepts a run that is not steady", "status == ENDS.get(case, \"converged\") and flow", "status == ENDS.get(case, \"converged\")"),
 ("L25", "compare does not count a twist outside", "                    ok = ok and good\n", ""),
 ("L26", "one tolerance for both curves", "<= TOLERANCE[curve]", "<= max(TOLERANCE.values())"),
 ("L27", "a relative difference that is a NaN accepted", "    good = e <= rtol\n", "    good = not e > rtol\n"),
 ("L29", "every run at the commanded angle", "fh.write(tables_text(angles))", "fh.write(tables_text([COMMANDED] * ROWS))"),
 ("L30", "the deck left out of the stamp", "inputs.update(fh.read())", "fh.read()"),
 ("L31", "the keys left out of the stamp", "a.max_iterations) + a.extra) +", "a.max_iterations)) +"),
 ("L32", "the executable left out of the stamp", "{exe.st_size} {exe.st_mtime_ns}", "0"),
 ("L33", "--force without effect", "if fh.read() == stamp and not a.force:", "if fh.read() == stamp:"),
 ("L34", "compare accepts a file without a case", "    if not set(CASES) <= set(results):", "    if False:"),
 ("L35", "a loop still moving collected as converged", "        if status == \"converged\" and not all(", "        if False and not all("),
 ("L36", "the loop ends across a change of the closed faces", " and all(closed_set(a) == closed_set(b) for a, b in zip(angles, after)):", ":"),
 ("L37", "the start left at the commanded angle", "angles, steps = [start] * ROWS, []", "angles, steps = [COMMANDED] * ROWS, []"),
 ("L38", "the count of closed faces not checked", "            if [cx, cz] != [", "            if False and [cx, cz] != ["),
 ("L39", "every loop allowed to go round", "ok and status == ENDS.get(case, \"converged\")", "ok and status in (\"converged\", \"cycle\")"),
 ("L40", "every run counted as one of the cycle's", "            return steps[n:]\n", "            return steps\n"),
 ("L41", "a cycle found by the runs' next angles", "abs(r[\"angle\"] - e) for r, e in zip(steps[n], end)", "abs(r[\"next_angle\"] - e) for r, e in zip(steps[n], end)"),
 ("L42", "turned accepts the same load", " and apart >= 0.05", ""),
 ("L43", "turned accepts the same closed faces", "ok and p != q", "ok"),
 ("L44", "turned accepts a wrong count of closed faces", "not those of the angles {angles}\")\n            ok = False", "not those of the angles {angles}\")"),
 ("L45", "compare leaves the loop from 20 degrees without a verdict", "        if first[0][\"stiffness\"] >= 1e6:", "        if case in START or first[0][\"stiffness\"] >= 1e6:"),
 ("L28", "a difference over a thousandth of the size", "    e = abs(x - y) / max(abs(x), abs(y), 1e-300)", "    e = abs(x - y) / 1000 / max(abs(x), abs(y), 1e-300)"),
]


def one(root, m):
    tag, what, old, new = m
    src = open(os.path.join(root, CASE)).read()
    if old and src.count(old) != 1:
        return tag, None, f"{tag}: the line to mutate is not found once in {CASE}: {old!r}"
    with tempfile.TemporaryDirectory() as d:
        for name in NEEDS + [CASE]:
            os.makedirs(os.path.dirname(os.path.join(d, name)), exist_ok=True)
            shutil.copy(os.path.join(root, name), os.path.join(d, name))
        with open(os.path.join(d, CASE), "w") as f:
            f.write(src.replace(old, new) if old else src)
        r = subprocess.run([sys.executable, os.path.join(d, CASE), "selftest"], capture_output=True, text=True, cwd=d)
    if "linear moment" not in r.stdout and "Traceback" not in r.stderr:
        return tag, None, f"{tag}: the self-test did not run:\n{r.stderr[-2000:]}"
    return tag, r.returncode != 0, f"{tag:4s} {'killed' if r.returncode else 'SURVIVED':8s} {what}"


def run(selected):
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    unknown = selected - {m[0] for m in M}
    if unknown:
        raise SystemExit(f"no mutant named {sorted(unknown)}")
    try:
        import numpy  # noqa: F401
    except ImportError:
        raise SystemExit("needs numpy: without it the self-test leaves out compare's checks")
    # a self-test that fails by itself, or misses a file in the scratch copy, would count every mutant as killed
    if one(root, ("L0", "no change", "", ""))[1] is not False:
        raise SystemExit("the self-test fails in a scratch copy without a mutant")
    survived = []
    with concurrent.futures.ThreadPoolExecutor(JOBS) as pool:
        for tag, killed, text in pool.map(lambda m: one(root, m), [m for m in M if not selected or m[0] in selected]):
            if killed is None:
                raise SystemExit(text)
            print(text, flush=True)
            if not killed:
                survived.append(tag)
    if survived:
        raise SystemExit(f"{len(survived)} mutant(s) survived: {' '.join(survived)}")


if __name__ == "__main__":
    run(set(sys.argv[1:]))
