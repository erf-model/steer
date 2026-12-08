#!/usr/bin/env python3
"""Checks of the water vapour scalar (vapour.type = passive, Vapour.H).

    check_vapour.py plate  PLOTFILE --flux E --diffusivity K --wind U --inflow Q [--xmin X] [--rtol R]
    check_vapour.py budget CSV --ground G [--transpiration T] [--rtol R] [--closure C]
    check_vapour.py value  CSV KEY EXPECTED [--rtol R]
    check_vapour.py same   PLOTFILE --other PLOTFILE [--atol A]

plate:  q_v of the plotfile's last step against the constant-flux solution of U dq/dx = K d2q/dz2 with q = Q at
        x = 0 and the ground's flux E,
            q(x, z) - Q = (2 E / K) s ierfc(z / (2 s)),   s = sqrt(K x / U),   ierfc(h) = exp(-h^2)/sqrt(pi) - h erfc(h),
        at every cell centre with x >= xmin (default 2 m) in the lowest s above the ground: the largest error of
        q - Q, as a fraction of the solution's ground value at that x, is at most rtol (default 0.01). The vapour
        carried through each such column, U sum (q - Q) dz, equals E x within rtol.
budget: the row of vapour.budget_file: converged, the ground's flux equals G (kg/kg m^3/s) and the transpiration T
        (default 0) within rtol (default 1e-9; --transpiration-rtol for T), and the net outflow equals their sum
        within --closure (default 1e-5) of it.
value:  one pinned value of the row (relative rtol, default 1e-6).
same:   q_v of the two plotfiles' last steps is equal within atol (default 0) at every cell.

The exit code is the verdict.
"""
import argparse
import csv
import glob
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "extern_erf"))
import erf_plotfile  # noqa: E402


def latest(prefix):
    names = sorted(glob.glob(prefix + "[0-9]*"))
    if not names:
        sys.exit(f"no plotfile {prefix}NNNNN")
    return names[-1]


def ierfc(h):
    return math.exp(-h * h) / math.sqrt(math.pi) - h * math.erfc(h)


def read_row(name):
    with open(name) as f:
        rows = list(csv.DictReader(f))
    if len(rows) != 1:
        sys.exit(f"{name}: {len(rows)} rows, expected 1")
    return {k: float(v) for k, v in rows[0].items()}


def plate(a):
    name = latest(a.plotfile)
    hdr, d = erf_plotfile.read_fields(name, ["qv"])
    n = [hdr["hi"][m] - hdr["lo"][m] + 1 for m in range(3)]
    plo, phi = hdr["prob_lo"], hdr["prob_hi"]
    dx = (phi[0] - plo[0]) / n[0]
    dz = (phi[2] - plo[2]) / n[2]
    q = d["qv"]
    worst = 0.0
    worst_flux = 0.0
    for i in range(n[0]):
        x = plo[0] + (i + 0.5) * dx
        if x < a.xmin:
            continue
        s = math.sqrt(a.diffusivity * x / a.wind)
        ground = 2 * a.flux / a.diffusivity * s * ierfc(0.0)
        for j in range(n[1]):
            carried = 0.0
            for k in range(n[2]):
                z = (k + 0.5) * dz
                carried += a.wind * (q[i][j][k] - a.inflow) * dz
                if z <= s:
                    exact = 2 * a.flux / a.diffusivity * s * ierfc(z / (2 * s))
                    worst = max(worst, abs(q[i][j][k] - a.inflow - exact) / abs(ground))
            worst_flux = max(worst_flux, abs(carried - a.flux * x) / abs(a.flux * x))
    print(f"{name}: largest error of q_v - q_in against the constant-flux solution {worst:.3e} of the ground value, "
          f"of the vapour carried through a column against E x {worst_flux:.3e} (tolerance {a.rtol:g})")
    return 0 if worst <= a.rtol and worst_flux <= a.rtol else 1


def budget(a):
    r = read_row(a.csv)
    total = a.ground + a.transpiration
    eg = abs(r["ground"] - a.ground) / max(abs(a.ground), 1e-300)
    et = abs(r["transpiration"] - a.transpiration) / max(abs(a.transpiration), 1e-300) if a.transpiration else abs(r["transpiration"])
    eo = abs(r["outflow"] - r["ground"] - r["transpiration"]) / max(abs(total), 1e-300)
    print(f"{a.csv}: converged {int(r['converged'])} in {int(r['iterations'])} iterations; ground {r['ground']:.12e} "
          f"(expected {a.ground:.12e}, relative error {eg:.3e}); transpiration {r['transpiration']:.12e} (expected "
          f"{a.transpiration:.12e}, error {et:.3e}); net outflow {r['outflow']:.12e}, off the sources by {eo:.3e}")
    ok = r["converged"] == 1 and eg <= a.rtol and et <= a.transpiration_rtol and eo <= a.closure
    return 0 if ok else 1


def value(a):
    r = read_row(a.csv)
    if a.key not in r:
        sys.exit(f"{a.csv}: no column {a.key}")
    err = abs(r[a.key] - a.expected) / max(abs(a.expected), 1e-300)
    print(f"{a.csv}: {a.key} = {r[a.key]:.12e}, expected {a.expected:.12e}: relative error {err:.3e} (tolerance {a.rtol:g})")
    return 0 if err <= a.rtol else 1


def same(a):
    name, other = latest(a.plotfile), latest(a.other)
    hdr, d = erf_plotfile.read_fields(name, ["qv"])
    _, e = erf_plotfile.read_fields(other, ["qv"])
    n = [hdr["hi"][m] - hdr["lo"][m] + 1 for m in range(3)]
    diff = max(abs(d["qv"][i][j][k] - e["qv"][i][j][k]) for i in range(n[0]) for j in range(n[1]) for k in range(n[2]))
    print(f"{name} against {other}: largest difference of q_v {diff:.3e} kg/kg (tolerance {a.atol:g})")
    return 0 if diff <= a.atol else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="mode", required=True)
    p = sub.add_parser("plate")
    p.add_argument("plotfile")
    p.add_argument("--flux", type=float, required=True)
    p.add_argument("--diffusivity", type=float, required=True)
    p.add_argument("--wind", type=float, required=True)
    p.add_argument("--inflow", type=float, required=True)
    p.add_argument("--xmin", type=float, default=2.0)
    p.add_argument("--rtol", type=float, default=0.01)
    p = sub.add_parser("budget")
    p.add_argument("csv")
    p.add_argument("--ground", type=float, required=True)
    p.add_argument("--transpiration", type=float, default=0.0)
    p.add_argument("--rtol", type=float, default=1e-9)
    p.add_argument("--transpiration-rtol", type=float, default=1e-6)
    p.add_argument("--closure", type=float, default=1e-5)
    p = sub.add_parser("value")
    p.add_argument("csv")
    p.add_argument("key")
    p.add_argument("expected", type=float)
    p.add_argument("--rtol", type=float, default=1e-6)
    p = sub.add_parser("same")
    p.add_argument("plotfile")
    p.add_argument("--other", required=True)
    p.add_argument("--atol", type=float, default=0.0)
    a = ap.parse_args()
    return {"plate": plate, "budget": budget, "value": value, "same": same}[a.mode](a)


if __name__ == "__main__":
    sys.exit(main())
