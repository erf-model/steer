#!/usr/bin/env python3
"""One-line mutants of the relaxation towards measured profiles (Source/MastRelaxation.cpp and its uses in
Source/BoundaryDamping.cpp, Source/Sequencing.cpp and Source/App.cpp).

    mast_mutants.py BUILD_DIR [--jobs 4] [--only TAG,TAG]

Run from the repository root, with BUILD_DIR configured with -DCMAKE_EXPORT_COMPILE_COMMANDS=ON (Makefiles) and built.
The source tree and the build are not changed: each mutant is compiled to an object of its own, which is linked ahead of
the library, so the library's own object is left out. A mutant of kind "unit" must fail the unit tests MastRelaxation.*
on one or two ranks, with
signalling-NaN fills and invalid operations trapped as in CTest; one of kind "run" the column of Tests/Canonical_RANS/Mast_Column; one of kind "refuse" must no
longer stop on the inputs that follow it.
"""
import concurrent.futures
import json
import os
import re
import shlex
import subprocess
import sys
import tempfile

M, B, S, A = "Source/MastRelaxation.cpp", "Source/BoundaryDamping.cpp", "Source/Sequencing.cpp", "Source/App.cpp"
CASE = os.path.abspath("Tests/Canonical_RANS/Mast_Column")
SMOKE = os.path.abspath("Tests/Infrastructure/Smoke_Restart/inputs_smoke")
FILE = "mast.profile_files=%s/mast.txt" % CASE
MUTANTS = [
    ("F1", "unit", M, "the weight's 1/4 left out", "std::exp(amrex::Real(-0.25) * r2)", "std::exp(-r2)"),
    ("F2", "unit", M, "y distance ignored", "(ax * ax + ay * ay)", "(ax * ax)"),
    ("F3", "unit", M, "no taper outside the heights", " + d * d * w.inv_rz2;", ";"),
    ("F4", "unit", M, "no taper below the lowest height", "amrex::max(st.z[first] - h, h - st.z[last], amrex::Real(0))", "amrex::max(h - st.z[last], amrex::Real(0))"),
    ("F5", "unit", M, "no taper above the highest height", "amrex::max(st.z[first] - h, h - st.z[last], amrex::Real(0))", "amrex::max(st.z[first] - h, amrex::Real(0))"),
    ("F6", "unit", M, "no cut-off", "        if (r2 > cutoff) { continue; }\n", ""),
    ("F7", "unit", M, "the interpolation reversed", "t = (1 - f) * st.vel[b - 1] + f * st.vel[b];", "t = f * st.vel[b - 1] + (1 - f) * st.vel[b];"),
    ("F8", "unit", M, "the first segment at every height", "            while (st.z[b] < h) { ++b; }\n", ""),
    ("F9", "unit", M, "the rate not limited to 1/tau", "amrex::min(sw, amrex::Real(1)) * w.inv_tau", "sw * w.inv_tau"),
    ("F10", "unit", M, "the target not divided by the weights", "target = swt / ((sw > 0) ? sw : amrex::Real(1));", "target = swt;"),
    ("F13", "unit", M, "0 / 0 where no station has weight", "target = swt / ((sw > 0) ? sw : amrex::Real(1));", "target = swt / sw;"),
    ("F11", "unit", M, "the last value below the heights", "if (h <= st.z[first]) { t = st.vel[first]; }", "if (h <= st.z[first]) { t = st.vel[last]; }"),
    ("F12", "unit", M, "the first value above the heights", "else if (h >= st.z[last]) { t = st.vel[last]; }", "else if (h >= st.z[last]) { t = st.vel[first]; }"),
    ("G1", "unit", M, "absolute height in place of above ground", "height_above_ground<T>(nz, i, j, k, klo)", "point_z<T>(nz, i, j, k)"),
    ("G2", "unit", M, "x of the cell centre on the u faces", "stencil::nodal(T, 0) ? amrex::Real(0) :", "stencil::nodal(T, 0) ? amrex::Real(0.5) :"),
    ("G3", "unit", M, "y of the cell centre on the v faces", "stencil::nodal(T, 1) ? amrex::Real(0) :", "stencil::nodal(T, 1) ? amrex::Real(0.5) :"),
    ("G4", "unit", M, "v relaxes towards u's profile", "vel[1].push_back(static_cast<amrex::Real>(s.v[n]));", "vel[1].push_back(static_cast<amrex::Real>(s.u[n]));"),
    ("G5", "unit", M, "R_z in place of R_h", "Weights w{1 / (opt.horizontal_radius * opt.horizontal_radius)", "Weights w{1 / (opt.vertical_radius * opt.vertical_radius)"),
    ("G6", "unit", M, "a station outside the domain accepted", "if (s.x < prob_lo[0] || s.x > prob_hi[0] ||", "if (false &&"),
    ("G7", "unit", M, "a station beyond the high y face accepted", " || s.y > prob_hi[1]) {", ") {"),
    ("R1", "unit", M, "the source's sign", "r(i, j, k) += m(i, j, k, 0)", "r(i, j, k) -= m(i, j, k, 0)"),
    ("R2", "unit", M, "the target left out", "(a(i, j, k) - m(i, j, k, 1))", "a(i, j, k)"),
    ("R3", "unit", M, "v's source left out", "    mast_detail::add_source(m_field[1], q.v, R.v);\n", ""),
    ("R4", "unit", M, "the target on the diagonal", "m_field[static_cast<std::size_t>(d)], 0, coef_P, 1, 0)", "m_field[static_cast<std::size_t>(d)], 1, coef_P, 1, 0)"),
    ("R5", "unit", B, "no source", "    if (m_mast != nullptr) { m_mast->add(q, R); }\n", ""),
    ("R6", "unit", B, "no diagonal", "m_mast->add_to_implicit(eq == Equation::u ? 0 : 1, A);", ""),
    ("P1", "unit", M, "a word after a number accepted", "end != word.c_str() + word.size()", "end == word.c_str()"),
    ("P2", "unit", M, "nan accepted", " || !std::isfinite(x)) {", ") {"),
    ("P3", "unit", M, "equal heights accepted", "!(v[0] > st.z.back())", "!(v[0] >= st.z.back())"),
    ("P4", "unit", M, "a height of 0 accepted", "!(v[0] > 0 && v[0] <= kMaxHeight)", "!(v[0] >= 0 && v[0] <= kMaxHeight)"),
    ("P5", "unit", M, "any height accepted", "!(v[0] > 0 && v[0] <= kMaxHeight)", "!(v[0] > 0)"),
    ("P6", "unit", M, "u above 150 m/s accepted", "std::abs(v[1]) > kMaxWind || ", ""),
    ("P7", "unit", M, "v below -150 m/s accepted", " || std::abs(v[2]) > kMaxWind", ""),
    ("P8", "unit", M, "a file without a height accepted", '    if (st.z.empty()) { file_error(file, 0, "no height"); }\n', ""),
    ("P9", "unit", M, "three numbers accepted as the place", "if (v.size() != 2) {", "if (v.size() < 2) {"),
    ("P10", "unit", M, "four numbers accepted as a height", "if (v.size() != 3) {", "if (v.size() < 3) {"),
    ("P11", "unit", M, "comments read as numbers", "text.substr(0, text.find('#'))", "text"),
    ("P12", "unit", M, "a byte-order mark refused", 'text.rfind("\\xEF\\xBB\\xBF", 0) == 0 ? text.substr(3) : text', "text"),
    ("P13", "unit", M, "a null character ends the file", "std::string content(text.begin(), text.end());", "std::string content(text.dataPtr());"),
    ("P14", "unit", M, "one null character dropped at the end", "content.erase(content.find_last_not_of('\\0') + 1);", "content.pop_back();"),
    ("N1", "unit", M, "no distance across the periodic sides", "return (period > 0) ? amrex::min(d, amrex::Math::abs(period - d)) : d;", "return d;"),
    ("N2", "unit", M, "no distance across the periodic y sides", "geom.isPeriodic(1) ? geom.ProbLength(1) : amrex::Real(0)", "amrex::Real(0)"),
    ("N3", "unit", M, "the seam's copies not made the same", "        f.OverrideSync(geom.periodicity());\n", ""),
    ("N4", "unit", M, "every side taken as periodic", "geom.isPeriodic(0) ? geom.ProbLength(0) : amrex::Real(0)", "geom.ProbLength(0)"),
    ("T1", "unit", M, "a station out of reach accepted", "if (finest && !(m_largest[n] > 0)) {", "if (false) {"),
    ("T2", "unit", M, "a coarser level out of reach refused", "if (finest && !(m_largest[n] > 0)) {", "if (!(m_largest[n] > 0)) {"),
    ("T3", "unit", M, "every station's weight is the first's", "st.offset + s, st.z", "st.offset, st.z"),
    ("T4", "unit", M, "no note on the lowest height", "if (finest && s.z.front() > 2 * static_cast<double>(m_lowest)) {", "if (false) {"),
    ("T5", "unit", M, "the note at every height", "s.z.front() > 2 * static_cast<double>(m_lowest)", "true"),
    ("T6", "unit", M, "the largest weight over the v points alone", "m_largest[s] = amrex::max(m_largest[s], amrex::get<0>(r));", "m_largest[s] = amrex::get<0>(r);"),
    ("C12", "unit", M, "two stations at one place accepted", "if (stations[m].x == s.x && stations[m].y == s.y) {", "if (false) {"),
    ("C13", "unit", M, "two stations at one x refused", "stations[m].x == s.x && stations[m].y == s.y", "stations[m].x == s.x"),
    ("C1", "unit", M, "101 files accepted", "opt.files.size() > static_cast<std::size_t>(mast::kMaxStations)", "opt.files.size() > 1000"),
    ("C2", "unit", M, "a file given twice accepted", '            err.emplace_back("mast.profile_files: " + opt.files[n] + " is given twice");\n', ""),
    ("C3", "unit", M, "an empty name accepted", "if (opt.files[n].empty()) {", "if (false) {"),
    ("C4", "unit", M, "ranges not checked", "if (!(x >= lo && x <= hi)) {", "if (false) {"),
    ("C5", "unit", M, "nan passes the ranges", "if (!(x >= lo && x <= hi)) {", "if (x < lo || x > hi) {"),
    ("C6", "unit", M, "the vertical radius up to 1e6", "opt.vertical_radius, 1, 1e4)", "opt.vertical_radius, 1, 1e6)"),
    ("C7", "unit", M, "keys without files accepted", "if (k != \"profile_files\") {", "if (false) {"),
    ("C8", "unit", M, "no stage accepted", "if (!facts.solve) {", "if (false) {"),
    ("C9", "unit", M, "the unsteady stage accepted", "if (facts.unsteady) {", "if (false) {"),
    ("C10", "unit", M, "nests accepted", "if (facts.nests) {", "if (false) {"),
    ("C11", "unit", M, "an immersed ground accepted", "if (facts.ground_immersed) {", "if (false) {"),
    ("W1", "run", S, "the level ignores the files", "        bc.set_mast(&mast);\n", ""),
    ("W2", "run", A, "the run ignores the files", "        setup.mast = mast_opt;\n", ""),
    ("W3", "run", M, "mast.time_scale not read", '    pp.query("time_scale", opt.time_scale);\n', ""),
    ("W4", "unit", M, "mast.horizontal_radius not read", '    pp.query("horizontal_radius", opt.horizontal_radius);\n', ""),
    ("W9", "unit", M, "mast.vertical_radius not read", '    pp.query("vertical_radius", opt.vertical_radius);\n', ""),
    ("W10", "refuse", A, "the places not checked", "            merr = mast::check_places(mast_opt.stations, in.mesh.prob_lo, in.mesh.prob_hi);\n", "",
     [CASE + "/inputs_mast_column", "mast.profile_files=%s/far.txt" % CASE], r"far\.txt: the station is outside"),
    ("W11", "refuse", S, "no level taken as the finest", "mast.report(s.mast, label, label.empty());", "mast.report(s.mast, label, false);",
     [CASE + "/inputs_mast_column", "mast.profile_files=%s/high.txt" % CASE], r"high\.txt: the station reaches no point"),
    ("W5", "refuse", A, "the checks not asked", "        for (auto& e : merr) { err.push_back(std::move(e)); }\n", "",
     [SMOKE, FILE], r"mast\.profile_files has no effect"),
    ("W6", "refuse", A, "the stage not passed", "        mf.solve = solve;\n", "", [SMOKE, FILE], r"mast\.profile_files has no effect"),
    ("W7", "refuse", A, "the representation not passed", "        mf.ground_immersed = in.terrain.ground_immersed();\n", "",
     [CASE + "/inputs_mast_column", FILE, "terrain.representation=hybrid"], r"mast\.profile_files is not supported with terrain"),
    ("W8", "refuse", A, "nests not passed", '        mf.nests = amrex::ParmParse("nest").contains("names") || role.nest != nullptr;\n', "",
     [CASE + "/inputs_mast_column", FILE, "nest.names=a", "nest.a.lo=100 100", "nest.a.hi=300 300"], r"mast\.profile_files is not supported with nest"),
]


MPIEXEC = "mpiexec"   # the build's own, from its cache (main)
# No symbol look-up of AMReX's backtraces: a run that aborts ends at once.
ENV = dict(os.environ, AMREX_DEFAULT_INIT="amrex.call_addr2line=0")


def call(cmd, cwd):
    return subprocess.run(cmd, cwd=cwd, env=ENV, capture_output=True, text=True, timeout=300)


def compiled(commands, build, path, text, target, folder):
    """The program of `target` with path's text replaced; None when it does not build."""
    cmd = commands[os.path.abspath(path)]
    source = os.path.join(folder, os.path.basename(path))
    with open(source, "w") as f:
        f.write(text)
    args = shlex.split(cmd["command"])
    args[args.index("-o") + 1] = os.path.join(folder, "mutant.o")
    args[args.index("-c") + 1] = source
    if call(args + ["-I" + os.path.abspath("Source")], cmd["directory"]).returncode != 0:
        return None
    where = os.path.join(build, "Tests" if target == "unit_tests" else "Source")
    rule = [d for d in (where, build) if os.path.exists(os.path.join(d, "CMakeFiles", target + ".dir", "link.txt"))][0]
    with open(os.path.join(rule, "CMakeFiles", target + ".dir", "link.txt")) as f:
        link = shlex.split(f.readline())
    program = os.path.join(folder, target)
    link[link.index("-o") + 1] = program
    first = next(n for n, a in enumerate(link) if a.endswith(".o"))
    link.insert(first, os.path.join(folder, "mutant.o"))
    return program if call(link, rule).returncode == 0 else None


def killed(kind, program, folder, extra):
    if kind == "unit":
        for ranks in ("1", "2"):
            r = call([MPIEXEC, "-n", ranks, program, "--gtest_filter=MastRelaxation.*", "amrex.init_snan=1", "amrex.fpe_trap_invalid=1"], folder)
            if r.returncode != 0 or "[  FAILED  ]" in r.stdout:
                return True
        return False
    if kind == "refuse":
        r = call([MPIEXEC, "-n", "1", program] + extra[0] + ["io.plot_file=x_plt", "io.chk_file=x_chk"], folder)
        return re.search(extra[1], r.stdout + r.stderr) is None
    r = call([MPIEXEC, "-n", "2", program, CASE + "/inputs_mast_column", FILE, "io.plot_file=m_plt", "io.write_checkpoint=0"], folder)
    return r.returncode != 0 or call([sys.executable, CASE + "/check_mast_column.py", "m_plt"], folder).returncode != 0


def one(mutant, commands, build):
    tag, kind, path, what, old, new = mutant[:6]
    with open(path) as f:
        text = f.read()
    if text.count(old) != 1:
        return tag, what, "TEXT FOUND %d TIMES" % text.count(old)
    with tempfile.TemporaryDirectory() as folder:
        program = compiled(commands, build, path, text.replace(old, new), "unit_tests" if kind == "unit" else "steer", folder)
        if program is None:
            return tag, what, "BUILD FAILED"
        try:
            return tag, what, "killed" if killed(kind, program, folder, mutant[6:]) else "SURVIVED"
        except subprocess.TimeoutExpired:
            return tag, what, "TIMED OUT"


def main(argv):
    if len(argv) < 2:
        raise SystemExit(__doc__)
    build = os.path.abspath(argv[1])
    global MPIEXEC
    with open(os.path.join(build, "CMakeCache.txt")) as f:
        MPIEXEC = (re.findall(r"^MPIEXEC_EXECUTABLE:\w+=(.+)$", f.read(), re.M) or [MPIEXEC])[0]
    jobs = int(argv[argv.index("--jobs") + 1]) if "--jobs" in argv else 4
    only = argv[argv.index("--only") + 1].split(",") if "--only" in argv else None
    with open(os.path.join(build, "compile_commands.json")) as f:
        commands = {c["file"]: c for c in json.load(f)}
    # The way the mutants are built must pass every check with the text as it is.
    for path, kind in ((M, "unit"), (B, "unit"), (S, "run"), (A, "run")):
        with tempfile.TemporaryDirectory() as folder:
            program = compiled(commands, build, path, open(path).read(), "unit_tests" if kind == "unit" else "steer", folder)
            what = "does not build" if program is None else ("fails its tests" if killed(kind, program, folder, []) else "")
        if what:
            raise SystemExit("the unchanged %s: %s" % (path, what))
    # Every message that a "refuse" mutant must lose is there without it.
    for mutant in MUTANTS:
        if mutant[1] == "refuse":
            with tempfile.TemporaryDirectory() as folder:
                if killed("refuse", os.path.join(build, "steer"), folder, mutant[6:]):
                    raise SystemExit("%s: the unchanged program does not print its message" % mutant[0])
    todo = [m for m in MUTANTS if not only or m[0] in only]
    bad = []
    with concurrent.futures.ThreadPoolExecutor(jobs) as pool:
        for tag, what, result in pool.map(lambda m: one(m, commands, build), todo):
            print("%-4s %-46s %s" % (tag, what, result), flush=True)
            if result != "killed":
                bad.append(tag)
    print("%d mutants; not killed: %s" % (len(todo), ", ".join(bad) if bad else "none"))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
