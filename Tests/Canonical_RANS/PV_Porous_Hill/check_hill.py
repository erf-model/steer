#!/usr/bin/env python3
"""
Checks of the porous array on a hill, from the run's log (no plotfile is read).

    check_hill.py steady LOG [--max-iterations N]   exit 1 unless the run reached the steady state (in N iterations)
    check_hill.py residual LOG --iteration N --below R
                                                    exit 1 unless the relative residual r at iteration N is below R
    check_hill.py area LOG                          exit 1 unless the cells hold the tables' area, 600 x 15.6 m^2
    check_hill.py heat LOG                          exit 1 unless the array's heat lies between zero and the absorbed
                                                    light less the electrical yield
    check_hill.py numbers LOG --out numbers.csv     the force (x, y, z), heat and panel temperatures of the run
    check_hill.py same A.csv B.csv [...] --rtol R   exit 1 unless the numbers agree (the same run on other ranks)
    check_hill.py selftest
"""
import argparse
import csv
import os
import re
import sys
import tempfile

sys.dont_write_bytecode = True

TABLES = 30 * 20            # pv.rows x pv.tables
TABLE_AREA = 2.0 * 7.8      # pv.chord x pv.table_length (m2, one face)
AREA = TABLES * TABLE_AREA
ABSORBED = (0.9 - 0.2) * 800.0 * AREA      # (pv.absorptance - pv.efficiency) x pv.poa_irradiance x area (W)
NUM = r"([-+]?[0-9.]+(?:[eE][-+]?[0-9]+)?)"


def parse(text):
    """The log's numbers: iterations (None when not steady), area, force, heat, panel temperatures."""
    out = {}
    m = re.search(r"^steer: steady after ([0-9]+) iterations", text, re.M)
    out["iterations"] = int(m.group(1)) if m else None
    m = re.search(r"^steer: pv: porous array .*panel area " + NUM + r" m\^2 in ([0-9]+) cells", text, re.M)
    if m:
        out["area"], out["cells"] = float(m.group(1)), int(m.group(2))
    m = re.search(r"^steer: pv: force on the porous array \(per unit density\) " + NUM + " " + NUM + " " + NUM, text, re.M)
    if m:
        out["Fx"], out["Fy"], out["Fz"] = (float(g) for g in m.groups())
    m = re.search(r"^steer: pv: the porous array gives " + NUM + r" W to the air.*temperatures " + NUM + " to " + NUM + " K",
                  text, re.M)
    if m:
        out["heat"], out["theta_min"], out["theta_max"] = (float(g) for g in m.groups())
    return out


def residual_at(text, iteration):
    """The last column (r) of the residual table's line of an iteration; None when the log has no such line."""
    for line in text.splitlines():
        t = line.split()
        if len(t) >= 10 and t[0] == str(iteration) and t[2] in ("zjacobi", "lusgs"):
            return float(t[-1])
    return None


def need(d, *names):
    for n in names:
        if d.get(n) is None:
            sys.exit(f"the log has no {n}")
    return [d[n] for n in names]


def write(d, path):
    with open(path, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["quantity", "value"])
        for n in ("Fx", "Fy", "Fz", "heat", "theta_min", "theta_max"):
            w.writerow([n, f"{d[n]:.9e}"])


def read(path):
    with open(path) as f:
        return {r["quantity"]: float(r["value"]) for r in csv.DictReader(f)}


def same(files, rtol):
    first = read(files[0])
    bad = []
    for other in files[1:]:
        o = read(other)
        if set(o) != set(first):
            sys.exit(f"{other}: not the quantities of {files[0]}")
        for n, a in first.items():
            if not abs(o[n] - a) <= rtol * max(abs(a), abs(o[n]), 1e-300):
                bad.append(f"{n}: {a:.9e} ({files[0]}), {o[n]:.9e} ({other})")
    return bad


def heat_ok(heat):
    return 0.0 < heat < ABSORBED


def selftest():
    log = ("steer: pv: porous array (pv.porous_table = t.txt): a slab from 0.8 to 1.6 m above the ground, 180 m across "
           "the rows by 160 m along them; panel area 9360 m^2 in 1461 cells \n"
           "steer: steady after 412 iterations (412 over the run)\n"
           "steer: pv: force on the porous array (per unit density) 1.5e+03 -2.5e+02 -9.25e+02 m^4/s^2\n"
           "steer: pv: the porous array gives 1.25e+06 W to the air (negative: it cools it); panel temperatures 310.5 to 331.25 K\n")
    d = parse(log)
    want = dict(iterations=412, area=9360.0, cells=1461, Fx=1500.0, Fy=-250.0, Fz=-925.0, heat=1.25e6, theta_min=310.5,
                theta_max=331.25)
    if d != want:
        sys.exit(f"selftest: parsed {d}")
    if AREA != 9360.0 or abs(ABSORBED - 5241600.0) > 1e-6:
        sys.exit("selftest: the tables' area or the absorbed light")
    if parse(log.replace("steer: steady after", "steer: stopped after"))["iterations"] is not None:
        sys.exit("selftest: a run that is not steady")
    table = ("   290  8.000e+00  zjacobi      3.1e-03  2.7e-03  9.3e-02  4.3e-03  2.6e-05  4.6e-06  2.612e-02\n"
             "   300  8.000e+00  zjacobi      3.083e-03  2.650e-03  9.120e-02  4.159e-03  2.518e-05  4.459e-06  2.571e-02\n")
    if residual_at(table, 300) != 2.571e-02 or residual_at(table, 290) != 2.612e-02 or residual_at(table, 30) is not None:
        sys.exit("selftest: the residual at an iteration")
    if not heat_ok(1.25e6) or heat_ok(-1.0) or heat_ok(ABSORBED * 1.01) or heat_ok(float("nan")):
        sys.exit("selftest: the heat's bounds")
    with tempfile.TemporaryDirectory() as t:
        a, b, c = (os.path.join(t, n) for n in ("a.csv", "b.csv", "c.csv"))
        write(d, a)
        write(dict(d, Fy=d["Fy"] * (1 + 1e-8)), b)
        write(dict(d, heat=float("nan")), c)
        if read(a)["Fz"] != -925.0 or same([a, b], 1e-6) or len(same([a, b], 1e-9)) != 1 or len(same([a, b, c], 1e-6)) != 1:
            sys.exit("selftest: same")
    print("check_hill.py selftest: passed")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("steady", "area", "heat", "numbers", "residual"):
        p = sub.add_parser(name)
        p.add_argument("log")
        if name == "residual":
            p.add_argument("--iteration", type=int, required=True)
            p.add_argument("--below", type=float, required=True)
        if name == "steady":
            p.add_argument("--max-iterations", type=int, default=None)
        if name == "numbers":
            p.add_argument("--out", required=True)
    s = sub.add_parser("same")
    s.add_argument("files", nargs="+")
    s.add_argument("--rtol", type=float, required=True)
    sub.add_parser("selftest")
    a = ap.parse_args()
    if a.cmd == "selftest":
        return selftest()
    if a.cmd == "same":
        if len(a.files) < 2:
            sys.exit("same needs two files or more")
        bad = same(a.files, a.rtol)
        print("\n".join(bad) if bad else f"{len(a.files)} files agree to {a.rtol:g}")
        return 1 if bad else 0
    with open(a.log) as f:
        text = f.read()
    d = parse(text)
    if a.cmd == "residual":
        r = residual_at(text, a.iteration)
        if r is None:
            print(f"the log has no iteration {a.iteration}")
            return 1
        good = r < a.below
        print(f"r at iteration {a.iteration}: {r:.4g}, bound {a.below:g}: {'ok' if good else 'FAIL'}")
        return 0 if good else 1
    if a.cmd == "steady":
        n = d["iterations"]
        if n is None:
            print("the run did not reach the steady state")
            return 1
        if a.max_iterations is not None and n > a.max_iterations:
            print(f"steady after {n} iterations, more than {a.max_iterations}")
            return 1
        print(f"steady after {n} iterations")
        return 0
    if a.cmd == "area":
        area, = need(d, "area")
        good = abs(area - AREA) <= 1e-6 * AREA
        print(f"panel area in the cells {area:.9g} m2, the tables' {AREA:.9g} m2: {'ok' if good else 'FAIL'}")
        return 0 if good else 1
    if a.cmd == "heat":
        heat, = need(d, "heat")
        good = heat_ok(heat)
        print(f"the array's heat {heat:.6g} W, absorbed less yield {ABSORBED:.6g} W: {'ok' if good else 'FAIL'}")
        return 0 if good else 1
    need(d, "Fx", "Fy", "Fz", "heat", "theta_min", "theta_max")
    write(d, a.out)
    print(f"wrote {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
