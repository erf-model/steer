#!/usr/bin/env python3
"""Checks of a pv.force_file (one row per table: table,x,y,Fx,Fy,Fz,drag,lift,moment, and theta_panel,heat with
pv.theta_mode).

    check_pv_flow.py balance LOADS EXPECTED [--rtol R]
    check_pv_flow.py mirror  LOADS [--rtol R]
    check_pv_flow.py value   LOADS TABLE KEY EXPECTED [--rtol R]
    check_pv_flow.py heat    LOADS EXPECTED [--rtol R]

balance: the sum of Fx over the tables equals EXPECTED (the pressure gradient times the domain's volume, for a deck
         in which nothing else resists the flow: inputs_balance), within rtol (default 1e-3), and the sum of Fy is
         below rtol times EXPECTED in size.
mirror:  tables that differ only by their y (the same x) carry the same Fx, Fz and moment within rtol (default 1e-8,
         relative to the largest |Fx|): a deck with rows that span a periodic y.
value:   column KEY of table TABLE equals EXPECTED within rtol (default 1e-3), relative: a pinned value of a
         deck, which changes with pv.z0 and with the closure of the shear across a panel.
heat:    every table's heat into the air equals EXPECTED (W) within rtol (default 1e-6): with
         pv.theta_mode = energy_balance and pv.emissivity = 0 it is the absorbed light, (alpha - eta) G times the
         table's area (inputs_heat).

The exit code is the verdict.
"""
import argparse
import csv
import sys


def read(path):
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        sys.exit(f"{path}: no tables")
    want = ["table", "x", "y", "Fx", "Fy", "Fz", "drag", "lift", "moment"]
    if list(rows[0].keys()) not in (want, want + ["theta_panel", "heat"]):
        sys.exit(f"{path}: header {list(rows[0].keys())}, expected {want} (and theta_panel,heat)")
    return [{k: float(v) for k, v in r.items()} for r in rows]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["balance", "mirror", "value", "heat"])
    ap.add_argument("loads")
    ap.add_argument("rest", nargs="*")
    ap.add_argument("--rtol", type=float)
    a = ap.parse_args()
    rows = read(a.loads)
    ok = True
    if a.mode == "value":
        if len(a.rest) != 3:
            sys.exit("value needs TABLE KEY EXPECTED")
        table, key, expected = int(a.rest[0]), a.rest[1], float(a.rest[2])
        rtol = 1e-3 if a.rtol is None else a.rtol
        row = [r for r in rows if int(r["table"]) == table]
        if not row or key not in row[0]:
            sys.exit(f"no table {table} or no column {key}")
        got = row[0][key]
        err = abs(got - expected) / abs(expected)
        print(f"table {table} {key} = {got:.9g}, expected {expected:.9g}: relative error {err:.3e} (rtol {rtol:g})")
        ok = err <= rtol
    elif a.mode == "heat":
        if len(a.rest) != 1:
            sys.exit("heat needs EXPECTED")
        expected = float(a.rest[0])
        rtol = 1e-6 if a.rtol is None else a.rtol
        if "heat" not in rows[0]:
            sys.exit(f"{a.loads}: no heat column (pv.theta_mode = none?)")
        for r in rows:
            err = abs(r["heat"] - expected) / abs(expected)
            print(f"table {int(r['table'])}: heat {r['heat']:.9g} W, expected {expected:.9g}: relative error {err:.3e} (rtol {rtol:g})")
            ok = ok and err <= rtol
    elif a.mode == "balance":
        if len(a.rest) != 1:
            sys.exit("balance needs EXPECTED")
        a.expected = float(a.rest[0])
        rtol = 1e-3 if a.rtol is None else a.rtol
        fx = sum(r["Fx"] for r in rows)
        fy = sum(r["Fy"] for r in rows)
        err = abs(fx - a.expected) / abs(a.expected)
        print(f"sum Fx = {fx:.9g}, expected {a.expected:.9g}: relative error {err:.3e} (rtol {rtol:g})")
        print(f"sum Fy = {fy:.3e}")
        ok = err <= rtol and abs(fy) <= rtol * abs(a.expected)
    else:
        rtol = 1e-8 if a.rtol is None else a.rtol
        scale = max(abs(r["Fx"]) for r in rows)
        groups = {}
        for r in rows:
            groups.setdefault(round(r["x"], 6), []).append(r)
        for x, g in sorted(groups.items()):
            if len(g) < 2:
                continue
            for key in ["Fx", "Fz", "moment"]:
                vals = [r[key] for r in g]
                spread = (max(vals) - min(vals)) / scale
                print(f"x = {x:g}: {key} spread {spread:.3e} over {len(g)} tables")
                ok = ok and spread <= rtol
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
