#!/usr/bin/env python3
"""Run STEER's held time-marching column with a given Obukhov length and check its table and log.

    check_column_held_length.py --mol L --time T --sounding Z1,TH1,Z2,TH2,... [--target U --height Z] [--stop S [--stop-time TS]]
                                [--table FILE] -- COMMAND [ARGS ...]

Runs COMMAND (the application on Tests/Canonical_RANS/Column_Held_Length/inputs_column_held_length, with keys added on
the command line) and checks the column table (--table, the run's io.column_guess_file, default
column_held_length_table.dat; a table left by an earlier run is deleted first):
  * the header's 1/L is 1/L to 1e-6 (relative): the surface keeps the given length;
  * the header's u* and flux give L back, -u*^3 theta0 / (kappa g q) = L to 1e-5 (the header's six digits), with
    theta0 = 300 K, kappa = 0.41 (the default turb.kappa) and g = 9.81 m/s^2;
  * the flux has the sign of the length (upward for L < 0), and the column took it: the first cell is warmer than the
    second (L < 0) or colder (L > 0), and the heat content above the sounding (--sounding, the deck's
    bc.theta_profile_z and bc.theta_profile as z,theta pairs, linear between them), sum((theta - theta_ref) dz) over
    the table's cells, is between 0.6 and 1.1 of q T (q the held column's flux, T = --time): a bound, not a budget. The
    march's flux follows u*, which changes with the wind (measured 0.78); the exact budget, q dt per step, is the unit
    test ColumnFixedLength.MarchKeepsTheLength.
  * the log names the held finish ("theta held"), and the 3-D run takes the column's flux ("the run takes this flux as
    bc.surface_heat_flux", with the flux the header gives in the restart line);
  * with --target U --height Z: the column's wind at the table's row at height Z (a cell centre) is U along x to 1e-3;
  * with --stop S (the run's init.column_stop_theta): the log says where the march ended, at a time t_s inside the
    march (0 < t_s < T, a whole number of 10 s steps) and a first-cell theta at or above S; the table's header gives
    t_s and the stop, and its first cell is that theta (the log's four decimals). The heat content bound is then 1.5 to
    2.5 of q t_s: a march of minutes takes the flux of the start's wind, well above the held column's (measured 1.94
    q t_s at t_s = 490 s). With --target, the log names the bisection's target solves, at least two. With --stop-time TS, t_s is TS (to 1e-9 relative): the pinned stop of this deck.
Prints one row per check; the exit code is the verdict. Python standard library only.
"""
import os
import re
import subprocess
import sys

THETA0, KAPPA, G = 300.0, 0.41, 9.81


def main(argv):
    opts = {"--mol": None, "--time": None, "--target": None, "--height": None, "--stop": None, "--stop-time": None}
    sounding = None
    table = "column_held_length_table.dat"
    i = 1
    while i < len(argv) and argv[i] != "--":
        if argv[i] == "--table" and i + 1 < len(argv):
            table = argv[i + 1]
            i += 2
        elif argv[i] == "--sounding" and i + 1 < len(argv):
            v = [float(x) for x in argv[i + 1].split(",")]
            sounding = list(zip(v[0::2], v[1::2]))
            i += 2
        elif argv[i] in opts and i + 1 < len(argv):
            opts[argv[i]] = float(argv[i + 1])
            i += 2
        else:
            raise SystemExit("unknown option " + argv[i])
    if opts["--mol"] is None or opts["--time"] is None or not sounding or i >= len(argv):
        raise SystemExit(__doc__)
    if (opts["--target"] is None) != (opts["--height"] is None):
        raise SystemExit("--target and --height go together")
    cmd = argv[i + 1:]
    if os.path.exists(table):
        os.remove(table)   # a table left by an earlier run must not pass the checks
    print("check_column_held_length: running", " ".join(cmd))
    run = subprocess.run(cmd, check=False, capture_output=True, text=True)
    sys.stdout.write(run.stdout)
    if run.returncode != 0:
        sys.stdout.write(run.stderr)
        raise SystemExit("check_column_held_length: the command failed with code %d" % run.returncode)
    ok = True

    def check(name, good, detail):
        nonlocal ok
        ok = ok and good
        print("%-44s %s  %s" % (name, "PASS" if good else "FAIL", detail))

    if not os.path.exists(table):
        raise SystemExit("check_column_held_length: the run wrote no table " + table)
    with open(table) as f:
        header = f.readline()
        rows = [[float(v) for v in line.split()] for line in f if line.strip() and not line.startswith("#")]

    def num(pattern):
        m = re.search(pattern, header)
        if m is None:
            raise SystemExit("check_column_held_length: the table's header has no " + pattern)
        return float(m.group(1))

    L = opts["--mol"]
    ustar = num(r"u\* (\S+) m/s")
    q = num(r"surface heat flux (\S+) K m/s")
    inv_L = num(r"1/L (\S+) 1/m")
    check("1/L = 1/init.column_mol", abs(inv_L * L - 1) < 1e-6, "%.6e 1/m (init.column_mol %g m)" % (inv_L, L))
    back = -ustar ** 3 * THETA0 / (KAPPA * G * q) if q != 0 else float("inf")
    check("-u*^3 theta0 / (kappa g q) = L", abs(back / L - 1) < 1e-5, "%.4f m (u* %.6e m/s, q %.6e K m/s)" % (back, ustar, q))
    check("the flux has the sign of -L", (q > 0) == (L < 0) and q != 0, "q %.4e K m/s" % q)
    cells = rows[1:]   # row 0 is the ground
    check("the first cells' gradient has the flux's sign", (cells[0][3] > cells[1][3]) == (q > 0),
          "theta %.4f, %.4f K" % (cells[0][3], cells[1][3]))

    def theta_ref(z):
        if z <= sounding[0][0]:
            return sounding[0][1]
        for (z0, t0), (z1, t1) in zip(sounding, sounding[1:]):
            if z <= z1:
                return t0 + (t1 - t0) * (z - z0) / (z1 - z0)
        return sounding[-1][1]

    heat = 0.0
    for k, r in enumerate(cells):
        top = cells[k + 1][0] if k + 1 < len(cells) else None
        dz = (top - r[0]) if top is not None else (r[0] - cells[k - 1][0])
        heat += (r[3] - theta_ref(r[0])) * dz
    t_march = opts["--time"]
    if opts["--stop"] is not None:
        s_stop = opts["--stop"]
        m = re.search(r"the march ended at t = (\S+) s, where the first cell's theta (\S+) K reached "
                      r"init\.column_stop_theta = (\S+) K", run.stdout)
        good = m is not None
        if good:
            t_s, th_s, given = float(m.group(1)), float(m.group(2)), float(m.group(3))
            good = (abs(given - s_stop) <= 1e-6 * s_stop and 0 < t_s < opts["--time"] and abs(t_s / 10 - round(t_s / 10)) < 1e-9
                    and th_s >= s_stop - 5e-5)
            if opts["--stop-time"] is not None:
                good = good and abs(t_s - opts["--stop-time"]) <= 1e-9 * opts["--stop-time"]
            if opts["--target"] is not None:
                p = re.search(r"the stop with the target wind found by bisection on the march's length in (\d+) target solve", run.stdout)
                good = good and p is not None and int(p.group(1)) >= 2
            t_march = t_s
        check("the march stopped at init.column_stop_theta", good, m.group(0) if m else "no stop line in the log")
        th_t = num(r"the column at t = (\S+) s")
        good = (m is not None and abs(th_t - t_march) <= 1e-6 * t_march and
                "the march stopped at first-cell theta" in header and abs(cells[0][3] - th_s) <= 5e-5)
        check("the table holds the stopped column", good,
              "t = %g s, first cell %.5f K" % (th_t, cells[0][3]))
    qt = q * t_march
    if opts["--stop"] is None:
        check("heat content / (q T) in 0.6..1.1", qt != 0 and 0.6 <= heat / qt <= 1.1,
              "%.2f K m against q T %.2f K m (%.3f)" % (heat, qt, heat / qt if qt else float("nan")))
    else:
        check("heat content / (q t_s) in 1.5..2.5", qt != 0 and 1.5 <= heat / qt <= 2.5,
              "%.2f K m against q t_s %.2f K m (%.3f)" % (heat, qt, heat / qt if qt else float("nan")))
    check("the held finish ran", "then theta held and u, v, k steady" in run.stdout, "")
    check("the 3-D run takes the column's flux", "the run takes this flux as bc.surface_heat_flux" in run.stdout, "")
    m = re.search(r"bc\.surface_heat_flux = (\S+)", run.stdout)
    check("the restart line holds the column's flux", m is not None and abs(float(m.group(1)) - q) <= 1e-6 * abs(q),
          m.group(0) if m else "no restart line")
    if opts["--target"] is not None:
        z = opts["--height"]
        row = [r for r in rows if abs(r[0] - z) < 1e-9]
        good = len(row) == 1 and abs(row[0][1] - opts["--target"]) < 1e-3 and abs(row[0][2]) < 1e-3
        check("the wind at the target height", good,
              ("u %.5f v %.5f m/s at %g m" % (row[0][1], row[0][2], z)) if row else "no row at %g m" % z)
    print("check_column_held_length:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
