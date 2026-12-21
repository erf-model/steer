#!/usr/bin/env python3
"""One-line mutants of the convective mixing length (Source/ConvectiveLength.H, Source/ConvectiveLength.cpp and its
uses in Source/Closure.cpp), each built and run against the unit tests ConvectiveLength.* on one, two and four ranks,
and of its wiring in Source/Sequencing.cpp and Source/App.cpp (tags W*), each built and run against the CTests named
*convective* (docs/testing.rst).

    convective_mutants.py BUILD_DIR [--ranks 1,2,4]

Run from the repository root. Each mutant is applied with Python's str.replace (exactly one occurrence), the unit
tests are rebuilt, and the file's own text is written back (so the tree need not be committed).
"""
import subprocess
import sys

H, C, K = "Source/ConvectiveLength.H", "Source/ConvectiveLength.cpp", "Source/Closure.cpp"
S, A = "Source/Sequencing.cpp", "Source/App.cpp"
MUTANTS = [
    ("B1", H, "7 epsilon kappa dropped from w_s^3", "std::cbrt(c1 * wstar3)", "std::cbrt(wstar3)"),
    ("B11", H, "epsilon 0.2, not 0.1", "kSurfaceLayerShare = amrex::Real(0.1);", "kSurfaceLayerShare = amrex::Real(0.2);"),
    ("B2", H, "K with (1 - z/zi), not squared", "kappa * ws * z * (1 - zeta) * (1 - zeta)", "kappa * ws * z * (1 - zeta)"),
    ("B3", H, "B's slope 1, not 1.2", "const amrex::Real shape = 1 - amrex::Real(1.2) * zeta;", "const amrex::Real shape = 1 - zeta;"),
    ("B4", H, "No floor on B in the length", "amrex::max(shape, kProductionFloor)", "amrex::max(shape, amrex::Real(1.0e-12))"),
    ("B5", H, "Exponent 1, not 3/4", "std::pow(cratio * K / std::cbrt(Bl), amrex::Real(0.75))", "(cratio * K / std::cbrt(Bl))"),
    ("B6", H, "Cmu0/c dropped", "std::pow(cratio * K / std::cbrt(Bl)", "std::pow(K / std::cbrt(Bl)"),
    ("B7", H, "L as a harmonic cap", "b.cap = (target < kz * (1 - amrex::Real(1.0e-6))) ? target * kz / (kz - target) : kNoCap;",
     "b.cap = amrex::max(l0, L);"),
    ("B8", H, "Length below the capped length", "amrex::max(l0 * kz / (l0 + kz), amrex::min(kz, L))", "amrex::min(kz, L)"),
    ("B9", H, "Production floored like the length", "b.production = wstar3 / zi * amrex::max(shape, amrex::Real(0));",
     "b.production = Bl;"),
    ("B10", H, "w_*^3 without zi", "const amrex::Real wstar3 = g_theta * q * zi;", "const amrex::Real wstar3 = g_theta * q;"),
    ("B12", H, "turb.convective_c1 ignored", "return given > 0 ? given : 7 * kSurfaceLayerShare * kappa;", "return 7 * kSurfaceLayerShare * kappa;"),
    ("B13", H, "The default c_1 without kappa", "return given > 0 ? given : 7 * kSurfaceLayerShare * kappa;", "return given > 0 ? given : amrex::Real(0.28);"),
    ("B14", H, "No guard for a vanishing flux", "    if (!(wstar3 > 0)) { return Balance{l0, amrex::Real(0)}; }\n", ""),
    ("R1", H, "Fraction cap below l0", "return amrex::max(l0, fraction * zi);", "return fraction * zi;"),
    ("F1", C, "Cooled columns take the fraction cap", "if (qa(i, j, klo) > 0) { lm(i, j, k)", "if (true) { lm(i, j, k)"),
    # No F3 (the balance in cooled columns): equivalent since balance() itself returns l0 and no production when
    # w_*^3 is not positive (B14).
    ("F4", C, "Balance above zi", "|| !(z > 0) || z >= h) { return; }", "|| !(z > 0)) { return; }"),
    ("F5", C, "The uniform flux ignored", "        m_q.setVal(in.heat_flux);", "        m_q.setVal(amrex::Real(0));"),
    ("F6", C, "The flux map ignored", "    if (in.heat_flux_map != nullptr) {", "    if (false) {"),
    ("F7", C, "Fraction for balance", "    if (opt.convective == ConvectiveMode::zi_fraction) {", "    if (opt.convective != ConvectiveMode::none) {"),
    ("F8", C, "The cap's ghosts not filled", "        amrex::Box bx = mfi.validbox();\n        bx.grow(0, ng);\n        bx.grow(1, ng);\n        const auto lm = cap.array(mfi);\n        const auto za",
     "        amrex::Box bx = mfi.validbox();\n        const auto lm = cap.array(mfi);\n        const auto za"),
    ("F9", C, "Default kappa, not the option's", "opt.kappa, opt.Cmu0 / opt.convective_cmu", "amrex::Real(0.41), opt.Cmu0 / opt.convective_cmu"),
    ("F10", C, "c_mu ratio dropped at the level", "opt.kappa, opt.Cmu0 / opt.convective_cmu", "opt.kappa, amrex::Real(1)"),
    ("F11", C, "Fraction ignored", "fill_fraction_cap(m_zi, m_q, m_l0, opt.convective_fraction, klo, m_cap);",
     "fill_fraction_cap(m_zi, m_q, m_l0, amrex::Real(0.18), klo, m_cap);"),
    ("K1", K, "The closure ignores the cap field", "    if (m_lmax != nullptr) {\n", "    if (false) {\n"),
    ("K2", K, "The production not added", "    if (m_conv_prod != nullptr) { amrex::MultiFab::Add(f.Pb, *m_conv_prod, 0, 0, 1, 0); }\n", ""),
    ("K3", K, "The production subtracted", "amrex::MultiFab::Add(f.Pb, *m_conv_prod, 0, 0, 1, 0);", "amrex::MultiFab::Subtract(f.Pb, *m_conv_prod, 0, 0, 1, 0);"),
    ("I1", K, "A mode without its map accepted", "    if (opt.convective != ConvectiveMode::none && opt.convective_zi_file.empty()) {", "    if (false) {"),
    ("I2", K, "A map with none accepted", "    if (opt.convective == ConvectiveMode::none && !opt.convective_zi_file.empty()) {", "    if (false) {"),
    ("I3", K, "Fraction accepted with zi_balance", "opt.convective != ConvectiveMode::zi_fraction && given(\"convective_fraction\")",
     "opt.convective == ConvectiveMode::none && given(\"convective_fraction\")"),
    ("I4", K, "c accepted with zi_fraction", "opt.convective != ConvectiveMode::zi_balance && given(\"convective_cmu\")",
     "opt.convective == ConvectiveMode::none && given(\"convective_cmu\")"),
    ("I5", K, "Fraction above 1 accepted", "opt.convective_fraction > 0 && opt.convective_fraction <= 1; }", "opt.convective_fraction > 0; }"),
    ("I6", K, "Fraction 0 accepted", "opt.convective_fraction > 0 && opt.convective_fraction <= 1; }", "opt.convective_fraction >= 0 && opt.convective_fraction <= 1; }"),
    ("I7", K, "c below Cmu0 accepted", "opt.convective_cmu >= opt.Cmu0 && opt.convective_cmu <= 2; }", "opt.convective_cmu > 0 && opt.convective_cmu <= 2; }"),
    ("I9", K, "c_1 above 1 accepted", "(opt.convective_c1 >= amrex::Real(0.05) && opt.convective_c1 <= 1); });", "(opt.convective_c1 >= amrex::Real(0.05)); });"),
    ("I10", K, "c_1 below 0.05 accepted", "(opt.convective_c1 >= amrex::Real(0.05) && opt.convective_c1 <= 1); });", "(opt.convective_c1 <= 1); });"),
    ("I11", K, "c_1 accepted with zi_fraction", "opt.convective != ConvectiveMode::zi_balance && given(\"convective_c1\")", "opt.convective == ConvectiveMode::none && given(\"convective_c1\")"),
    ("F12", C, "turb.convective_c1 not passed to the level", "convective::velocity_scale_c1(opt.convective_c1, opt.kappa)", "convective::velocity_scale_c1(0, opt.kappa)"),
    ("I8", K, "c above 2 accepted", "opt.convective_cmu >= opt.Cmu0 && opt.convective_cmu <= 2; }", "opt.convective_cmu >= opt.Cmu0; }"),
    ("I12", K, "c held to Cmu0 without the option", "    if (opt.convective == ConvectiveMode::zi_balance) {\n        bad(opt.convective_cmu",
     "    if (true) {\n        bad(opt.convective_cmu"),
    ("U1", C, "the needs asked without the option", "    if (f.mode == ConvectiveMode::none) { return err; }\n", ""),
    ("U2", C, "a ground without a heat flux accepted", "    if (!f.heat_flux_surface) {", "    if (false) {"),
    ("U3", C, "theta solved accepted", "    if (!f.theta_frozen) {", "    if (false) {"),
    ("U4", C, "no gravity accepted", "    if (std::isnan(f.gravity) || !(f.gravity > 0)) {", "    if (false) {"),
    ("U5", C, "zi_fraction's needs named zi_balance", 'f.mode == ConvectiveMode::zi_fraction ? "zi_fraction" : "zi_balance"', 'true ? "zi_balance" : "zi_fraction"'),
    ("W1", S, "the closure not given the fields", "        closure.set_convective(&convective_length.cap(), convective_length.production());\n", ""),
    ("W2", S, "g/theta_0 without theta_0", "        ci.g_theta = s.fopt.buoyancy.gravity / s.fopt.buoyancy.theta0;", "        ci.g_theta = s.fopt.buoyancy.gravity;"),
    ("W3", S, "the uniform heat flux not passed", "        ci.heat_flux = s.surf.heat_flux;\n", ""),
]
FILTER = "ConvectiveLength.*"


def build_tests(build, target="unit_tests"):
    return subprocess.run(["cmake", "--build", build, "-j", "6", "--target", target], capture_output=True, text=True).returncode == 0


def main(argv):
    if len(argv) < 2:
        raise SystemExit(__doc__)
    build = argv[1]
    ranks = [1, 2, 4]
    if "--ranks" in argv:
        ranks = [int(x) for x in argv[argv.index("--ranks") + 1].split(",")]
    only = argv[argv.index("--only") + 1].split(",") if "--only" in argv else None
    survived = []
    for tag, path, what, old, new in MUTANTS:
        if only and tag not in only:
            continue
        src = open(path).read()
        if src.count(old) != 1:
            raise SystemExit("%s: the text to mutate occurs %d times in %s" % (tag, src.count(old), path))
        open(path, "w").write(src.replace(old, new))
        try:
            wiring = tag.startswith("W")
            build_ok = build_tests(build, "steer" if wiring else "unit_tests")
            killed = False
            if build_ok and wiring:
                killed = subprocess.run(["ctest", "--test-dir", build, "-R", "convective"], capture_output=True, text=True).returncode != 0
            elif build_ok:
                for n in ranks:
                    out = subprocess.run(["mpiexec", "-n", str(n), build + "/unit_tests", "--gtest_filter=" + FILTER],
                                         capture_output=True, text=True)
                    if out.returncode != 0 or "[  FAILED  ]" in out.stdout:
                        killed = True
                        break
            print("%s %-44s %s" % (tag, what, "killed" if killed else ("build failed" if not build_ok else "SURVIVED")), flush=True)
            if not killed:
                survived.append(tag)
        finally:
            open(path, "w").write(src)   # a new modification time: the next build sees the restored file
    build_tests(build)
    build_tests(build, "steer")
    print("survived: %s" % (", ".join(survived) if survived else "none"))
    return 1 if survived else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
