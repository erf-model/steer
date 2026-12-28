#!/usr/bin/env python3
"""
The one-line mutants of the torsion tool (tools/pv_torsion.py), each run against its unit tests
(tools/test_pv_torsion.py) in a scratch copy. Every mutant must make the tests fail. The table is in docs/testing.rst.

    python3 tools/pv_torsion_mutants.py [T1 T3 ...]
"""
import concurrent.futures
import os
import shutil
import subprocess
import sys
import tempfile

T = os.path.join("tools", "pv_torsion.py")
STORED = os.path.join("Tests", "Canonical_RANS", "PV_Moment_Table", "moment_table.txt")
M = [
 ("T1", "the damping of the structure left out of the motion", "(push - (damp + air) * omega", "(push - air * omega"),
 ("T2", "the wind's damping left out of the motion", "(push - (damp + air) * omega", "(push - damp * omega"),
 ("T3", "the wind's damping with the other sign", "(push - (damp + air) * omega", "(push - (damp - air) * omega"),
 ("T4", "the wind's damping without the relative speed's part", "(s * math.cos(beta) + 2 * self.f(beta) * math.sin(beta))", "(s * math.cos(beta))"),
 ("T5", "the wind's damping without the cosine", "(s * math.cos(beta) + 2 * self.f", "(s + 2 * self.f"),
 ("T6", "the larger damping where two lines meet", "return min(self.a * u * arm", "return max(self.a * u * arm"),
 ("T7", "the static angle at the end of its line", "        return float(x + (y[n] - x) * r / (r - s[n]))", "        return float(y[n])"),
 ("T8", "a table without a static angle held at the end of its range", "        if len(there) == 0:\n            return None", "        if len(there) == 0:\n            return self.hi"),
 ("T9", "the static angle sought upwards only", "        self.way = 1 if self.f0 > 0 else -1", "        self.way = 1"),
 ("T10", "the divergence factor on the wind's square", "math.sqrt(k / steep) if steep > 0", "k / steep if steep > 0"),
 ("T11", "the flatter line at an angle of the table", "        steep = max(tab.a", "        steep = min(tab.a"),
 ("T12", "a jump not seen", "            if v < last * (1 - 1e-12):", "            if False:"),
 ("T13", "the line across an excluded range counted", "for j, there in ((i - 1, beta > self.lo), (i, beta < self.hi)) if there]", "for j, there in ((i - 1, beta > self.lo), (i, True)) if there]"),
 ("T14", "an angle inside an excluded range accepted", "        inside = lo <= beta <= hi and not any(a < beta < b for a, b in self.excluded)", "        inside = lo <= beta <= hi"),
 ("T15", "the width's ratio not squared", "(table.chord * math.cos(beta) / width) ** 2", "(table.chord * math.cos(beta) / width)"),
 ("T16", "the change of UN2 left out of the curve", "        self.f = np.array(c) * self.g", "        self.f = np.array(c)"),
 ("T17", "the curve not put on the commanded angle's UN2", "        self.a = per_u2 / curves.reference(cls, beta0) ", "        self.a = per_u2 "),
 ("T18", "own_width without the width", "if kind in (\"own_width_turning\", \"own_width\") else 1.0", "if kind == \"own_width_turning\" else 1.0"),
 ("T19", "turning without the change of UN2", "if kind in (\"own_width_turning\", \"turning\") else 1.0", "if kind == \"own_width_turning\" else 1.0"),
 ("T20", "every table on the first row class's line", "        i = np.searchsorted(self._key, beta + 10.0 * cls, side=\"right\") - 1\n        return np.clip(i, self.start[cls], self.stop[cls] - 2)", "        i = np.searchsorted(self._key, beta, side=\"right\") - 1\n        return np.clip(i, self.start[0], self.stop[0] - 2)"),
 ("T21", "Euler steps in place of Runge-Kutta", "        theta = theta + dt / 6 * (omega + 2 * w2 + 2 * w3 + w4)", "        theta = theta + dt * omega"),
 ("T22", "the middle of a step at its start", "        a2 = accel(theta + 0.5 * dt * omega, w2, n, 0.5)", "        a2 = accel(theta + 0.5 * dt * omega, w2, n, 0.0)"),
 ("T23", "the gusts' variance not kept", "        self.kick = math.sqrt(1 - self.keep ** 2)", "        self.kick = 1 - self.keep"),
 ("T24", "the gusts' time scale halved", "        self.keep = math.exp(-dt / time_scale)", "        self.keep = math.exp(-2 * dt / time_scale)"),
 ("T25", "the gusts start at rest", "        self.now = np.array([r.standard_normal() for r in self.rng])", "        self.now = np.zeros(len(self.rng))"),
 ("T26", "a table's series by its place in the file", "np.random.default_rng([seed, int(t)]) for t in tables]", "np.random.default_rng([seed, i]) for i, t in enumerate(tables)]"),
 ("T27", "the seed not used", "np.random.default_rng([seed, int(t)])", "np.random.default_rng([0, int(t)])"),
 ("T28", "one gust held through the run", "        gusts.advance()\n", ""),
 ("T29", "a gust's load linear in the wind", "        push = a * v * v * f * side", "        push = a * np.abs(v) * f * side"),
 ("T30", "a gust that turns the wind round loads the table as before", "np.where(v < 0, -1.0, 1.0), np.where(v < 0, back[0], front[0])", "1.0, front[0]"),
 ("T31", "the mirrored table's range not checked", "        turned = v < 0\n", "        turned = u < 0\n"),
 ("T32", "a table that leaves its range not reported", "            if left[n]:", "            if False:"),
 ("T33", "the peak from the last step", "        peak = np.where(np.abs(theta - beta0) > np.abs(peak - beta0), theta, peak)", "        peak = theta"),
 ("T34", "the tube's moment without its sign", "        tube = np.where(np.abs(m) > np.abs(tube), m, tube)", "        tube = np.where(np.abs(m) > np.abs(tube), np.abs(m), tube)"),
 ("T35", "a wind onto the back taken as one onto the front", "side, u = (-1.0 if un2 < 0 else 1.0)", "side, u = 1.0"),
 ("T36", "the gust's k at the axis", "math.sqrt(wind[\"k_slab\"][i])", "math.sqrt(wind[\"k\"][i])"),
 ("T37", "the ratio on k, not its root", "a.sigma_ratio * math.sqrt(wind[\"k_slab\"][i])", "a.sigma_ratio * wind[\"k_slab\"][i]"),
 ("T38", "the peak wind without the peak factor", "a.peak_factor * sigma if", "sigma if"),
 ("T39", "the peak from the mean wind", "        peak = tab.static(top * top)", "        peak = tab.static(u * u)"),
 ("T40", "the load without the half", "0.5 * a.air_density * chord ** 2 * length", "a.air_density * chord ** 2 * length"),
 ("T41", "the load with one chord", "0.5 * a.air_density * chord ** 2 * length", "0.5 * a.air_density * chord * length"),
 ("T42", "the moment table's length for the farm's", "chord ** 2 * length, f\"table {t}\")", "chord ** 2 * table.length, f\"table {t}\")"),
 ("T43", "the arm in chords taken as metres", "tab.air_damping(beta, u, a.arm * chord) / critical", "tab.air_damping(beta, u, a.arm) / critical"),
 ("T44", "the critical damping without the inertia", "        critical = 2 * math.sqrt(k * p[\"inertia\"])", "        critical = 2 * math.sqrt(k)"),
 ("T45", "a negative damping not reported", "        if o[\"damping_ratio\"] < 0:", "        if False:"),
 ("T46", "a moment above the capacity not reported", "        if o[\"utilisation\"] > 1:", "        if False:"),
 ("T47", "another array's geometry accepted", "        if abs(mine - theirs) > 0.01 * theirs:", "        if False:"),
 ("T48", "upwind and downwind exchanged", "    face = 1.0 if wind[\"un2\"].sum() >= 0 else -1.0", "    face = -1.0 if wind[\"un2\"].sum() >= 0 else 1.0"),
 ("T49", "upwind not turned with the wind", "    face = 1.0 if wind[\"un2\"].sum() >= 0 else -1.0", "    face = 1.0"),
 ("T50", "a table beside the wind's path shelters", "    reach = length * (1 - 1e-6)", "    reach = 2 * length"),
 ("T51", "the azimuth from x", "    d, az = np.radians(wind[\"direction\"]), math.radians(azimuth)", "    d, az = np.radians(wind[\"direction\"]), math.radians(azimuth - 90)"),
 ("T52", "a wind onto the back called oblique", "np.clip(np.abs(np.cos(d) * math.sin(az) + np.sin(d) * math.cos(az)), 0, 1)", "np.clip(np.cos(d) * -math.sin(az) - np.sin(d) * math.cos(az), 0, 1)"),
 ("T53", "a missing gust constant accepted", "        if name in GUST_NEEDS[a.gust] and not given:", "        if False:"),
 ("T54", "a gust constant without effect accepted", "        if name not in GUST_NEEDS[a.gust] and given:", "        if False:"),
 ("T55", "a time step longer than the period allows accepted", "    need(a.time_step <= most, f\"table", "    need(True, f\"table"),
 ("T56", "a table's own values not checked", "        check_numbers(p, f\"table {t}: \")", "        pass"),
 ("T57", "a table's own values not used", "        p.update(own.get(t, {}))", "        pass"),
 ("T58", "a NaN in the wind file accepted", "    if not math.isfinite(v):", "    if False:"),
 ("T59", "a table twice in the wind file accepted", "    if len(set(out[\"table\"])) != len(rows):", "    if False:"),
 ("T60", "the angle's slope from the line below", "side=\"right\") - 1", "side=\"left\") - 1"),
 ("T61", "the margin with the slope per unit of the curve", "        steep = max(tab.a * u * u * s for", "        steep = max(tab.a * s for"),
 ("T62", "the tube's moment without the damper's", "        m = k * (theta - beta0) + damp * omega", "        m = k * (theta - beta0)"),
 ("T63", "the output's commanded angle from the command line", "commanded_angle=p[\"angle\"]", "commanded_angle=a.angle"),
 ("T64", "a last list entry of --first-tables left out", "range(ends[0], ends[-1] + 1)", "range(ends[0], max(ends[-1], ends[0] + 1))"),
 ("T65", "the wind's damping with the slope of a table that turns its slab", "for s in self.slopes(beta, still=True))", "for s in self.slopes(beta))"),
 ("T66", "the motion's wind damping without the slab wind at the angle", "(self.g[i] + self._turn[i] * x) * self._still[i]", "self._still[i]"),
 ("T67", "the load taken as linear between the moment table's angles", "                n = 1 if p[2] == q[2] else math.ceil(", "                n = 1 if True else math.ceil("),
 ("T68", "a table without a moment never leaves its angle", "            if u2 == 0 or self.a * u2 * slope <= self.k:", "            if True:"),
 ("T69", "a table without a moment leaves to the flatter side", "        return (up, 1) if up >= down else (down, -1)", "        return (up, 1) if up <= down else (down, -1)"),
 ("T70", "a table without a moment has no limit", "        if self.f0 == 0:\n            slope = self.leaves()[0]", "        if False:\n            slope = self.leaves()[0]"),
 ("T71", "the time step not checked against what the tables met", "            fine(a, o[\"table\"], tab, p, lo, hi, ahead, behind)\n", ""),
 ("T72", "the time step's check without the wind's damping", "            rate = max(rate, damp + a * u", "            rate = max(rate, damp + 0 * u"),
 ("T73", "the time step's check without a moment that falls", "            stiff = max(stiff, self.k - a * u * u", "            stiff = max(stiff, self.k - 0 * u * u"),
 ("T74", "the time step's check without the wind that turns round", "(self.back[0], behind, -hi, -lo)", "(self.back[0], behind, lo, hi)"),
 ("T75", "the lowest angle met not kept", "((np.fmin, theta), (np.fmax, theta)", "((np.fmax, theta), (np.fmax, theta)"),
 ("T76", "a mean wind above a jump not reported", "        if o[\"limit_factor\"] < 1:", "        if False:"),
 ("T77", "a peak wind above a jump not reported", "            if o[\"limit\"] == \"jump\" and u *", "            if False and u *"),
 ("T78", "an input file overwritten by the output", "os.path.samefile(name, a.out):", "False:"),
 ("T79", "tables that stand end to end shelter each other", "    reach = length * (1 - 1e-6)", "    reach = length * (1 + 1e-6)"),
 ("T80", "an empty name of a file of tables taken as none", "if a.tables_file is not None else {}", "if a.tables_file else {}"),
]


def one(root, m):
    tag, what, old, new = m
    src = open(os.path.join(root, T)).read()
    if src.count(old) != 1:
        return tag, None, f"{tag}: the line to mutate is not found once in {T}: {old!r}"
    with tempfile.TemporaryDirectory() as d:
        for name in (os.path.join("tools", "test_pv_torsion.py"), os.path.join("tools", "pv_moment_table.py"), STORED):
            os.makedirs(os.path.dirname(os.path.join(d, name)), exist_ok=True)
            shutil.copy(os.path.join(root, name), os.path.join(d, name))
        with open(os.path.join(d, T), "w") as f:
            f.write(src.replace(old, new))
        r = subprocess.run([sys.executable, "-m", "unittest", "test_pv_torsion"], capture_output=True, text=True,
                           env={**os.environ, "PYTHONDONTWRITEBYTECODE": "1"}, cwd=os.path.join(d, "tools"))
    # a mutant that does not load has tested nothing
    if "Ran 1 test" in r.stderr or "Ran " not in r.stderr or "SyntaxError" in r.stderr:
        return tag, None, f"{tag}: the tests did not run:\n{r.stderr[-2000:]}"
    return tag, r.returncode != 0, f"{tag:4s} {'killed' if r.returncode else 'SURVIVED':8s} {what}"


def run(selected):
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    unknown = selected - {m[0] for m in M}
    if unknown:
        raise SystemExit(f"no mutant named {sorted(unknown)}")
    survived = []
    with concurrent.futures.ThreadPoolExecutor(max(1, (os.cpu_count() or 2) // 2)) as pool:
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
