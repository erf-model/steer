#!/usr/bin/env python3
"""One-line mutants of forcing.pressure_gradient_file (Source/PressureGradientField.cpp and its uses in
Source/Residual.cpp, Source/Sequencing.cpp and Source/App.cpp). A mutant of kind "unit" is run against the unit tests
PressureGradientField.* and Residual.PressureGradientField* on one, two and four ranks; a mutant of kind "ctest"
against the CTests named *pressure_gradient_file* (docs/testing.rst).

    pressure_gradient_field_mutants.py BUILD_DIR [--ranks 1,2,4] [--only TAG,TAG]

Run from the repository root. Each mutant is applied with Python's str.replace (exactly one occurrence), the targets
are rebuilt, and the file's own text is written back (so the tree need not be committed).
"""
import subprocess
import sys

P, R, S, A = "Source/PressureGradientField.cpp", "Source/Residual.cpp", "Source/Sequencing.cpp", "Source/App.cpp"
MUTANTS = [
    ("S1", "unit", P, "x-face takes one cell", "(f(i - 1, j, k, 0) + f(i, j, k, 0))", "(f(i, j, k, 0) + f(i, j, k, 0))"),
    ("S2", "unit", P, "y-face takes F_x", "(f(i, j - 1, k, 1) + f(i, j, k, 1))", "(f(i, j - 1, k, 0) + f(i, j, k, 0))"),
    ("S3", "unit", P, "y-face takes one cell", "(f(i, j - 1, k, 1) + f(i, j, k, 1))", "(f(i, j, k, 1) + f(i, j, k, 1))"),
    ("S4", "unit", P, "x force added to the residual", "r(i, j, k) -= amrex::Real(0.5) * (f(i - 1, j, k, 0)", "r(i, j, k) += amrex::Real(0.5) * (f(i - 1, j, k, 0)"),
    ("S5", "unit", P, "y-face sum, not mean", "r(i, j, k) -= amrex::Real(0.5) * (f(i, j - 1, k, 1)", "r(i, j, k) -= (f(i, j - 1, k, 1)"),
    ("S6", "unit", P, "y-face takes the cell above in x", "(f(i, j - 1, k, 1) + f(i, j, k, 1))", "(f(i - 1, j, k, 1) + f(i, j, k, 1))"),
    ("F1", "unit", P, "j innermost in the file", "c * n + (kc * ny + jc) * nx + ic", "c * n + (kc * nx + ic) * ny + jc"),
    ("F2", "unit", P, "F_y read from F_x's block", "c * n + (kc * ny + jc) * nx + ic", "(kc * ny + jc) * nx + ic"),
    ("F3", "unit", P, "x not wrapped when periodic", "const amrex::Long ic = px ?", "const amrex::Long ic = false ?"),
    ("F4", "unit", P, "y wrapped when not periodic", "const amrex::Long jc = py ?", "const amrex::Long jc = true ?"),
    ("F5", "unit", P, "ghost cells not filled", "        const amrex::Box b = mfi.fabbox();\n        amrex::FArrayBox h(b, 2,",
     "        const amrex::Box b = mfi.validbox();\n        amrex::FArrayBox h(b, 2,"),
    ("H1", "unit", P, "nx of the header not checked", "head[0] != domain.length(0) || ", ""),
    ("H2", "unit", P, "ny of the header not checked", "head[1] != domain.length(1) || ", ""),
    ("H3", "unit", P, "nz of the header not checked", " || head[2] != domain.length(2)) {", ") {"),
    ("H4", "unit", P, "a short header accepted", "if (in.gcount() != static_cast<std::streamsize>(sizeof(head))) {", "if (false) {"),
    ("H5", "unit", P, "a short file accepted", "    if (in.gcount() != bytes) {", "    if (false) {"),
    ("H6", "unit", P, "a long file accepted", "    if (in.peek() != std::ifstream::traits_type::eof()) {", "    if (false) {"),
    ("H7", "unit", P, "values that are not finite accepted", "if ((b & 0x7ff0000000000000ULL) == 0x7ff0000000000000ULL) {", "if (false) {"),
    ("H8", "unit", P, "infinity accepted", "if ((b & 0x7ff0000000000000ULL) == 0x7ff0000000000000ULL) {",
     "if ((b & 0x7fffffffffffffffULL) > 0x7ff0000000000000ULL) {"),
    ("H9", "unit", P, "a missing file read as empty", '    if (!in) { return "cannot be opened"; }\n', ""),
    ("H10", "unit", P, "values kept after a value that is not finite", "            values.clear();\n            return \"holds a value that", "            return \"holds a value that"),
    ("H14", "unit", P, "values kept after a value above 1 m/s2", "            values.clear();\n            return \"holds a value above", "            return \"holds a value above"),
    ("H11", "unit", P, "a value above 1 m/s2 accepted", "        if (std::abs(v) > kMaxPressureGradientForce) {", "        if (false) {"),
    ("H12", "unit", P, "a value of -1.0000000000000002 accepted", "        if (std::abs(v) > kMaxPressureGradientForce) {", "        if (v > kMaxPressureGradientForce) {"),
    ("H13", "unit", P, "1 m/s2 itself refused", "        if (std::abs(v) > kMaxPressureGradientForce) {", "        if (std::abs(v) >= kMaxPressureGradientForce) {"),
    ("C1", "unit", P, "checks run without the key", "    if (!f.given) { return err; }\n", ""),
    ("C2", "unit", P, "an empty name accepted", "    if (f.file.empty()) {", "    if (false) {"),
    ("C3", "unit", P, "hierarchy levels accepted", "    if (f.hierarchy_levels > 1) {", "    if (false) {"),
    ("C4", "unit", P, "nests accepted", "    if (f.nests) {", "    if (false) {"),
    ("C5", "unit", P, "the column first guess accepted", "    if (f.column_guess) {", "    if (false) {"),
    ("C6", "unit", P, "the column inflow accepted", "    if (f.column_inflow) {", "    if (false) {"),
    ("C7", "unit", P, "an immersed ground accepted", "    if (f.immersed_ground) {", "    if (false) {"),
    ("C8", "unit", P, "buildings accepted", "    if (f.buildings) {", "    if (false) {"),
    ("C9", "unit", P, "a named set-up's drive accepted", "    if (f.abl_drive) {", "    if (false) {"),
    ("R1", "unit", R, "the residual ignores the field", "        subtract_pressure_gradient_field(in.pressure_gradient_field, R.u, R.v);\n", ""),
    ("W1", "ctest", S, "the run ignores the file", "        res_in.pressure_gradient_field = &pressure_gradient_field;\n", ""),
    ("W2", "ctest", A, "the refusals not asked", "        for (const auto& e : check_pressure_gradient_file(pgf)) { err.push_back(e); }\n", ""),
    ("W3", "ctest", A, "hierarchy levels not passed", "        pgf.hierarchy_levels = in.mesh.hierarchy_levels;\n", ""),
    ("W4", "ctest", A, "the column first guess not passed", "        pgf.column_guess = iopt.first_guess == InitOptions::FirstGuess::column;\n", ""),
    ("W5", "ctest", A, "the immersed ground not passed", "        pgf.immersed_ground = in.terrain.ground_immersed();\n", ""),
    ("W6", "ctest", A, "nests not passed", '        pgf.nests = amrex::ParmParse("nest").contains("names") || role.nest != nullptr;\n', ""),
    ("W7", "ctest", A, "the column inflow not passed", "        pgf.column_inflow = bin.inflow.kind == InflowProfileOptions::Kind::column;\n", ""),
    ("W8", "ctest", A, "buildings not passed", "        pgf.buildings = buildings_opt.active();\n", ""),
    ("W9", "ctest", A, "the named set-up not passed", "        pgf.abl_drive = abl.drive != AblSetupOptions::Drive::unset;\n", ""),
]
FILTER = "PressureGradientField.*:Residual.PressureGradientField*"


def build(build_dir, target):
    return subprocess.run(["cmake", "--build", build_dir, "-j", "6", "--target", target], capture_output=True, text=True).returncode == 0


def main(argv):
    if len(argv) < 2:
        raise SystemExit(__doc__)
    build_dir = argv[1]
    ranks = [1, 2, 4]
    if "--ranks" in argv:
        ranks = [int(x) for x in argv[argv.index("--ranks") + 1].split(",")]
    only = argv[argv.index("--only") + 1].split(",") if "--only" in argv else None
    survived = []
    for tag, kind, path, what, old, new in MUTANTS:
        if only and tag not in only:
            continue
        src = open(path).read()
        if src.count(old) != 1:
            raise SystemExit("%s: the text to mutate occurs %d times in %s" % (tag, src.count(old), path))
        open(path, "w").write(src.replace(old, new))
        try:
            target = "unit_tests" if kind == "unit" else "steer"
            build_ok = build(build_dir, target)
            killed = False
            if build_ok and kind == "unit":
                for n in ranks:
                    out = subprocess.run(["mpiexec", "-n", str(n), build_dir + "/unit_tests", "--gtest_filter=" + FILTER],
                                         capture_output=True, text=True)
                    if out.returncode != 0 or "[  FAILED  ]" in out.stdout:
                        killed = True
                        break
            elif build_ok:
                out = subprocess.run(["ctest", "--test-dir", build_dir, "-R", "pressure_gradient_file"], capture_output=True, text=True)
                killed = out.returncode != 0
            print("%s %-46s %s" % (tag, what, "killed" if killed else ("build failed" if not build_ok else "SURVIVED")), flush=True)
            if not killed:
                survived.append(tag)
        finally:
            open(path, "w").write(src)   # a new modification time: the next build sees the restored file
    build(build_dir, "unit_tests")
    build(build_dir, "steer")
    print("survived: %s" % (", ".join(survived) if survived else "none"))
    return 1 if survived else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
