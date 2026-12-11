#!/usr/bin/env python3
"""Run STEER's cooled time-marching column and check its table and log.

    check_column_cooling.py --theta-s0 T0 --time T [--rate R] [--mol L] [--target U --height Z]
                            [--gabls1 THETA0] [--table FILE] -- COMMAND [ARGS ...]

Runs COMMAND (the application on Tests/Canonical_RANS/Column_Cooling/inputs_column_cooling, with keys added on the
command line) and checks the column table (--table, the run's io.column_guess_file, default column_cooling_table.dat;
a table left by an earlier run is deleted first):
  * the header's surface theta is T0 + rate T / 3600 to 1e-6 K, the rate being the header's (K/h) and, with --rate,
    equal to R;
  * the heat flux is downward and 1/L > 0 (a cooled surface);
  * with --mol L: the header's 1/L is 1/L to 2 %, the log names the rate found ("found for init.column_mol") and the
    held finish ("theta held"), and the 3-D run takes the column's flux ("the run takes this flux as
    bc.surface_heat_flux", with the flux the header gives in the restart line);
  * with --target U --height Z: the column's wind at the table's row at height Z (a cell centre) is U along x to 1e-3;
  * with --gabls1 THETA0 (the deck's forcing.theta0): the surface buoyancy flux g q / THETA0 is inside the range of the
    GABLS1 large-eddy simulations after 9 h, -5.5e-4 to -3.5e-4 m^2 s^-3 (Beare et al. 2006, Boundary-Layer Meteorol.
    118:247-272, doi:10.1007/s10546-004-2820-6, p. 253; g = 9.81 m/s^2). u* is printed, not checked: the paper's range
    is 0.24 to 0.28 m/s.
Prints one row per check; the exit code is the verdict. Python standard library only.
"""
import os
import re
import subprocess
import sys


def main(argv):
    opts = {"--theta-s0": None, "--time": None, "--rate": None, "--mol": None, "--target": None, "--height": None,
            "--gabls1": None}
    table = "column_cooling_table.dat"
    i = 1
    while i < len(argv) and argv[i] != "--":
        if argv[i] == "--table" and i + 1 < len(argv):
            table = argv[i + 1]
            i += 2
        elif argv[i] in opts and i + 1 < len(argv):
            opts[argv[i]] = float(argv[i + 1])
            i += 2
        else:
            raise SystemExit("unknown option " + argv[i])
    if opts["--theta-s0"] is None or opts["--time"] is None or i >= len(argv):
        raise SystemExit(__doc__)
    if (opts["--target"] is None) != (opts["--height"] is None):
        raise SystemExit("--target and --height go together")
    cmd = argv[i + 1:]
    if os.path.exists(table):
        os.remove(table)   # a table left by an earlier run must not pass the checks
    print("check_column_cooling: running", " ".join(cmd))
    run = subprocess.run(cmd, check=False, capture_output=True, text=True)
    sys.stdout.write(run.stdout)
    if run.returncode != 0:
        sys.stdout.write(run.stderr)
        raise SystemExit("check_column_cooling: the command failed with code %d" % run.returncode)
    ok = True

    def check(name, good, detail):
        nonlocal ok
        ok = ok and good
        print("%-44s %s  %s" % (name, "PASS" if good else "FAIL", detail))

    if not os.path.exists(table):
        raise SystemExit("check_column_cooling: the run wrote no table " + table)
    with open(table) as f:
        header = f.readline()
        rows = [[float(v) for v in line.split()] for line in f if line.strip() and not line.startswith("#")]

    def num(pattern):
        m = re.search(pattern, header)
        if m is None:
            raise SystemExit("check_column_cooling: the table's header has no " + pattern)
        return float(m.group(1))

    rate = num(r"surface cooling rate (\S+) K/h")
    theta_s = num(r"surface theta (\S+) K")
    q = num(r"surface heat flux (\S+) K m/s")
    inv_L = num(r"1/L (\S+) 1/m")
    expect = opts["--theta-s0"] + rate * opts["--time"] / 3600.0
    check("surface theta = theta_s0 + rate t / 3600", abs(theta_s - expect) < 1e-6,
          "%.6f K (expected %.6f K, rate %.6g K/h)" % (theta_s, expect, rate))
    if opts["--rate"] is not None:
        check("the rate is the input's", rate == opts["--rate"], "%.17g K/h" % rate)
    check("downward flux, stable surface", q < 0 and inv_L > 0, "q %.4e K m/s, 1/L %.4e 1/m" % (q, inv_L))
    if opts["--mol"] is not None:
        L = 1.0 / inv_L if inv_L != 0 else float("inf")
        check("L = init.column_mol to 2 %", abs(L / opts["--mol"] - 1) < 0.02, "%.2f m (init.column_mol %g m)" % (L, opts["--mol"]))
        check("the rate was found", "found for init.column_mol" in run.stdout, "")
        check("the held finish ran", "then theta held and u, v, k steady" in run.stdout, "")
        check("the 3-D run takes the column's flux", "the run takes this flux as bc.surface_heat_flux" in run.stdout, "")
        m = re.search(r"bc\.surface_heat_flux = (\S+)", run.stdout)
        check("the restart line holds the column's flux", m is not None and abs(float(m.group(1)) - q) <= 1e-6 * abs(q),
              m.group(0) if m else "no restart line")
    if opts["--gabls1"] is not None:
        b = 9.81 * q / opts["--gabls1"]
        check("GABLS1 LES buoyancy flux range", -5.5e-4 <= b <= -3.5e-4, "%.3e m^2 s^-3 (LES -5.5e-4 to -3.5e-4)" % b)
        print("u* %.4f m/s (GABLS1 LES 0.24 to 0.28 m/s, not checked)" % num(r"u\* (\S+) m/s"))
    if opts["--target"] is not None:
        z = opts["--height"]
        row = [r for r in rows if abs(r[0] - z) < 1e-9]
        good = len(row) == 1 and abs(row[0][1] - opts["--target"]) < 1e-3 and abs(row[0][2]) < 1e-3
        check("the wind at the target height", good,
              ("u %.5f v %.5f m/s at %g m" % (row[0][1], row[0][2], z)) if row else "no row at %g m" % z)
    print("check_column_cooling:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
