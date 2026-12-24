#!/usr/bin/env python3
"""The one-line mutants of the Gryning et al. (2007) profile (tools/steer_case/gryning.py and its use in plan.py and
builder.py), each run against tools/test_steer_gryning.py in a scratch copy of tools/. Every mutant must make a test
fail.

    python3 tools/gryning_mutants.py [G1 B2 ...]
"""
import concurrent.futures
import os
import shutil
import subprocess
import sys
import tempfile

G, P, B = "gryning.py", "plan.py", "builder.py"
M = [
 ("G1", G, "ln(z/z0)", "math.log((z + self.z0) / self.z0)", "math.log(max(z, self.z0) / self.z0)"),
 ("G2", G, "the middle term without the boundary layer's height", "z * self.inv_M * (1.0 - 0.5 * z / self.zi)", "z * self.inv_M"),
 ("G3", G, "the stable term without the boundary layer's height", "STABLE_B * z * self.inv_L * (1.0 - 0.5 * z / self.zi)", "STABLE_B * z * self.inv_L"),
 ("G4", G, "psi added, not subtracted", "s -= psi_unstable", "s += psi_unstable"),
 ("G5", G, "x to the power 1/4", "** (1.0 / 3.0)", "** (1.0 / 4.0)"),
 ("G6", G, "3.14 for pi", "math.pi / root3", "3.14 / root3"),
 ("G7", G, "the wind above the boundary layer not held", "        z = min(z, self.zi)\n        s =", "        s ="),
 ("G8", G, "f signed in the middle length", "    f = abs(f)\n    rossby", "    rossby"),
 ("G9", G, "55 for 54 in Eq. 31", "(55.0 - 2.0", "(54.0 - 2.0"),
 ("G10", G, "y, not its square, in Eq. 31", "math.exp(-y * y / 400.0)", "math.exp(-abs(y) / 400.0)"),
 ("G11", G, "k from the ground's stress at every height", "local = self.ustar * max(0.0, 1.0 - z / self.zi)", "local = self.ustar"),
 ("G12", G, "k linear in the local u*", "(local / CMU0) ** 2", "self.ustar * local / CMU0 ** 2"),
 ("G13", G, "the Obukhov length's sign", "inv_L = -wind.KAPPA", "inv_L = wind.KAPPA"),
 ("G14", G, "300 K in the Obukhov length", "(theta0 * ustar ** 3)", "(300.0 * ustar ** 3)"),
 ("G15", G, "f signed in the automatic height", "HEIGHT_C * ustar / abs(f)", "HEIGHT_C * ustar / f"),
 ("G16", G, "the bisection keeps the wrong half", "lambda u: excess(u) < 0.0)[1]", "lambda u: excess(u) > 0.0)[1]"),
 ("G17", G, "the components swapped", "u * c, u * s", "u * s, u * c"),
 ("G18", G, "theta from the height below", "return a + (b - a) * (z - z0) / (z1 - z0)", "return a"),
 ("G19", G, "the boundary layer's height left out of the table", "self.kinks = (zi,)", "self.kinks = ()"),
 ("G20", G, "coarse heights", "TABLE_RATIO = 1.06", "TABLE_RATIO = 1.2"),
 ("G21", G, "the range of L under a heat flux not kept", "if inv_L > 1.0 / STABLE_L_MIN or inv_L < 1.0 / UNSTABLE_L_MAX:", "if False:"),
 ("P1", P, "the range of the Obukhov length not checked", "if obukhov < gryning.STABLE_L_MIN:", "if False:"),
 ("P2", P, "an Obukhov length accepted over a neutral surface", "elif a[\"theta\"] != \"frozen\":", "elif False:"),
 ("P3", P, "the keys ignored with another profile", "            if \"wind.\" + name in given:\n                problems.append(\"wind.%s has no effect without wind.profile = gryning\" ", "            if False:\n                problems.append(\"wind.%s has no effect without wind.profile = gryning\" "),
 ("P4", P, "a boundary layer below the reference height", "zi != \"auto\" and w[\"height\"] is not None and zi <= w[\"height\"]", "False"),
 ("P5", P, "an unused latitude accepted", "a[\"latitude\"] is not None and not plan.profile_latitude", "False"),
 ("G22", G, "the edges of the allowed u* not looked for", "if (g_a is None) != (g_b is None):", "if False:"),
 ("G23", G, "a table with ten times the rows", "TABLE_RATIO = 1.06 ", "TABLE_RATIO = 1.005 "),
 ("P6", P, "a stable length over a sounding that falls", "and values[1] <= values[0]:", "and False:"),
 ("P7", P, "steer_inputs may change what the table was written with", "if key in (case[\"steer_inputs\"] or {}):", "if False:"),
 ("P8", P, "the Obukhov length dropped", "    plan.obukhov = obukhov\n", "    plan.obukhov = None\n"),
 ("P9", P, "a fixed boundary-layer height", "plan.gryning_zi = None if zi == \"auto\" else zi", "plan.gryning_zi = None if zi == \"auto\" else 600.0"),
 ("P10", P, "estimates near the equator", "abs(lat) < gryning.LATITUDE_MIN", "lat == 0.0"),
 ("B5", B, "the ground's roughness in bc.inflow_z0", "(p.speed, p.height))\n            deck.set(\"bc.inflow_z0\", float(z0_up))", "(p.speed, p.height))\n            deck.set(\"bc.inflow_z0\", float(p.surface_roughness))"),
 ("B6", B, "the table ends at the top over ground below 0", "plan.top - low,", "plan.top,"),
 ("B1", B, "the heat flux not passed", "flux = p.surface_heat_flux if p.theta == \"surface_flux\" else None", "flux = None"),
 ("B2", B, "the table not in the data list", "                result.files.append(rel)\n        resume", "        resume"),
 ("B3", B, "one direction's wind for all", "                                    wind.towards_from_meteorological(direction), plan.top", "                                    wind.towards_from_meteorological(plan.directions[0]), plan.top"),
 ("B4", B, "every direction with the first one's z0", "p.height, self._z0(direction), p.gryning_zi", "p.height, self._z0(p.directions[0]), p.gryning_zi"),
]


def one(mutant, test="test_steer_gryning"):
    tag, name, what, old, new = mutant
    tools = os.path.dirname(os.path.abspath(__file__))
    source = os.path.join("steer_case", name)
    with open(os.path.join(tools, source), encoding="utf-8") as handle:
        text = handle.read()
    if text.count(old) != 1:
        return tag, what, None, "%s: the line to mutate is not found once in %s: %r" % (tag, name, old)
    root = os.path.dirname(tools)
    with tempfile.TemporaryDirectory() as folder:
        copy = os.path.join(folder, "tools")
        shutil.copytree(tools, copy, ignore=shutil.ignore_patterns("__pycache__", "kestrel", "scaling", "notebooks"))
        for other in ("docs", "Tests", "extern_erf"):
            os.symlink(os.path.join(root, other), os.path.join(folder, other))
        with open(os.path.join(copy, source), "w", encoding="utf-8") as out:
            out.write(text.replace(old, new))
        ran = subprocess.run([sys.executable, "-m", "unittest", test], cwd=copy, capture_output=True, text=True,
                             env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"))
    output = ran.stdout + ran.stderr
    if "Ran " not in output or "No module named" in output:
        return tag, what, None, "%s: the tests did not run:\n%s" % (tag, output[-2000:])
    return tag, what, ran.returncode != 0, ""


def main(selected, mutants=M, test="test_steer_gryning"):
    unknown = selected - {m[0] for m in mutants}
    if unknown:
        raise SystemExit("no mutant named %s" % sorted(unknown))
    chosen = [m for m in mutants if not selected or m[0] in selected]
    base = one(("base", G, "the unchanged code", "TABLE_RATIO = 1.06", "TABLE_RATIO = 1.06"), test)
    if base[2] is not False:
        raise SystemExit("the tests fail on the unchanged code: no mutant was run %s" % base[3])
    with concurrent.futures.ThreadPoolExecutor(4) as pool:
        results = list(pool.map(lambda m: one(m, test), chosen))
    for tag, what, killed, problem in results:
        print("%-4s %-8s %s" % (tag, "NOT RUN" if killed is None else "killed" if killed else "SURVIVED", problem or what))
    left = [r[0] for r in results if not r[2]]
    if left:
        raise SystemExit("%d mutant(s) not killed: %s" % (len(left), " ".join(left)))


if __name__ == "__main__":
    main(set(sys.argv[1:]))
