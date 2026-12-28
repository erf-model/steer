#!/usr/bin/env python3
"""Checks of a pv.table_wind_file (one row per table: table,x,y,speed,direction,k,un2,k_slab).

    check_pv_wind.py same   WIND OTHER... --rtol R
    check_pv_wind.py plotfile WIND PLT --zlevels FILE --low Z --top Z --axis Z --pitch P --length L --rtol R
    check_pv_wind.py force  WIND LOG --area A --kn K --tol T
    check_pv_wind.py selftest

same:    the files hold the same tables, and their numbers agree within R relative to the column's largest size in
         WIND (the direction within R times 360 degrees): the same run on other rank counts.
plotfile: every number of WIND against the same means taken here from the run's plotfile PLT, within R relative to
         the column's largest size: tables facing -x (pv.azimuth = 270) on flat ground, their slab from --low to --top,
         --pitch along x and --length along y, and their axis at --axis (m). The loops are this script's own.
force:   the porous array's force along x in LOG against 1/2 A K sum(un2), A a table's area (m^2) and K the K_n of
         pv.porous_table for a wind along the rows' normal, within T, relative. The solver applies the force at the
         faces with their own angle, so the two are not the same sum.

The exit code is the verdict.
"""
import argparse
import csv
import math
import os
import sys
import tempfile

sys.dont_write_bytecode = True      # no __pycache__ in the source tree

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "extern_erf"))
import erf_plotfile  # noqa: E402

HEADER = ["table", "x", "y", "speed", "direction", "k", "un2", "k_slab"]


def read(path):
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        sys.exit(f"{path}: no tables")
    if list(rows[0].keys()) != HEADER:
        sys.exit(f"{path}: header {list(rows[0].keys())}, expected {HEADER}")
    rows = [{k: float(v) for k, v in r.items()} for r in rows]
    if [r["table"] for r in rows] != list(range(1, len(rows) + 1)):
        sys.exit(f"{path}: the tables are not numbered from 1")
    if not all(math.isfinite(v) for r in rows for v in r.values()):
        sys.exit(f"{path}: a number is not finite")
    return rows


def turn(a, b):
    """The angle between two directions (degrees)."""
    d = abs(a - b) % 360
    return min(d, 360 - d)


def agree(a, b, path, rtol):
    if len(a) != len(b):
        sys.exit(f"{path}: {len(b)} tables, expected {len(a)}")
    scale = {k: max(abs(r[k]) for r in a) or 1.0 for k in HEADER}
    worst, where = -1.0, ""
    for p, q in zip(a, b):
        for k in HEADER:
            e = turn(p[k], q[k]) / 360 if k == "direction" else abs(p[k] - q[k]) / scale[k]
            if e > worst:
                worst, where = e, f"table {int(p['table'])} {k}"
    print(f"{path}: largest difference {worst:.3e} at {where}, {len(a)} tables (rtol {rtol:g})")
    return worst <= rtol


def same(wind, others, rtol):
    a = read(wind)
    return all([agree(a, read(path), path, rtol) for path in others])


def overlap(a, b, c, d):
    return max(0.0, min(b, d) - max(a, c))


def from_fields(table, f, zn, x0, dx, y0, dy, a):
    """A row of the file for a table at (x, y), from the cell fields f[name][i][j][k]; y is periodic."""
    nx, ny, nz = len(f["u"]), len(f["u"][0]), len(zn) - 1
    x, y = table["x"], table["y"]
    vol = un2 = ks = 0.0
    for k in range(nz):
        h = overlap(zn[k], zn[k + 1], a.low, a.top)
        for i in range(nx if h > 0 else 0):
            wx = overlap(x0 + i * dx, x0 + (i + 1) * dx, x - a.pitch / 2, x + a.pitch / 2)
            for j in range(ny if wx > 0 else 0):
                yj, ly = y0 + j * dy, ny * dy
                wy = sum(overlap(yj + m * ly, yj + dy + m * ly, y - a.length / 2, y + a.length / 2) for m in (-1, 0, 1))
                u, v, w = f["u"][i][j][k], f["v"][i][j][k], f["w"][i][j][k]
                vol += h * wx * wy
                un2 += h * wx * wy * math.sqrt(u * u + v * v + w * w) * u
                ks += h * wx * wy * f["tke"][i][j][k]
    zc = [0.5 * (p + q) for p, q in zip(zn, zn[1:])]
    k = max([m for m in range(nz - 1) if zc[m] <= a.axis])
    i, j = math.floor((x - x0) / dx - 0.5), math.floor((y - y0) / dy - 0.5)
    fx, fy, fz = (x - x0) / dx - 0.5 - i, (y - y0) / dy - 0.5 - j, (a.axis - zc[k]) / (zc[k + 1] - zc[k])

    def at(name):
        g = f[name]
        return sum((fx if p else 1 - fx) * (fy if q else 1 - fy) * (fz if r else 1 - fz)
                   * g[i + p][(j + q) % ny][k + r] for p in (0, 1) for q in (0, 1) for r in (0, 1))
    u, v = at("u"), at("v")
    return dict(table=table["table"], x=x, y=y, speed=math.hypot(u, v), direction=math.degrees(math.atan2(v, u)),
                k=at("tke"), un2=un2 / vol, k_slab=ks / vol)


def plotfile(a):
    rows = read(a.wind)
    with open(a.zlevels) as fh:
        zn = [float(t) for line in fh for t in line.split("#")[0].split()]
    hdr, f = erf_plotfile.read_fields(a.plt, ["u", "v", "w", "tke"])
    n = [hdr["hi"][d] - hdr["lo"][d] + 1 for d in range(3)]
    if n[2] != len(zn) - 1:
        sys.exit(f"{a.plt}: {n[2]} layers, {a.zlevels} has {len(zn) - 1}")
    d = [(hdr["prob_hi"][m] - hdr["prob_lo"][m]) / n[m] for m in range(2)]
    made = [from_fields(r, f, zn, hdr["prob_lo"][0], d[0], hdr["prob_lo"][1], d[1], a) for r in rows]
    return agree(rows, made, a.plt, a.rtol)


def force(wind, log, area, kn, tol):
    fx = None
    with open(log) as f:
        for line in f:
            if line.startswith("steer: pv: force on the porous array"):
                fx = float(line.split(")")[1].split()[0])
    if fx is None:
        sys.exit(f"{log}: no force on the porous array")
    want = 0.5 * area * kn * sum(r["un2"] for r in read(wind))
    e = want / fx - 1
    print(f"1/2 A K_n sum(un2) = {want:.6g}, the run's force {fx:.6g} m^4/s^2: {100 * e:+.2f} % (tolerance {100 * tol:g} %)")
    return abs(e) <= tol


def selftest():
    line = "{},{},4,{},{},0.5,{},0.4\n"
    with tempfile.TemporaryDirectory() as d:
        def put(name, text):
            path = os.path.join(d, name)
            with open(path, "w") as f:
                f.write(text)
            return path
        head = ",".join(HEADER) + "\n"
        a = put("a.csv", head + line.format(1, 10, 2, 179.9999999, 4) + line.format(2, 5, 1, 0, 2))
        b = put("b.csv", head + line.format(1, 10, 2, -179.9999999, 4) + line.format(2, 5, 1, 0, 2))
        c = put("c.csv", head + line.format(1, 10, 2, 179.9999999, 4) + line.format(2, 5, 1, 0, 2.01))
        assert same(a, [b], 1e-8)
        assert not same(a, [b, c], 1e-3)
        # u = 1, 2, 3 in three layers of 1 m, the slab from 0.5 m to 2.25 m; the axis half way between two centres.
        # Two columns in y of 2 m, tke 1 and 2: 1 m of the length (y 1 to 3.5) in the first, 1.5 m in the second.
        col = {"u": [1, 2, 3], "v": [0, 0, 0], "w": [0, 0, 0]}
        f = {n: [[c, c]] * 4 for n, c in col.items()}
        f["tke"] = [[[1, 1, 1], [2, 2, 2]]] * 4
        n = argparse.Namespace(low=0.5, top=2.25, axis=2.0, pitch=2.0, length=2.5)
        r = from_fields(dict(table=1, x=2.0, y=2.25), f, [0, 1, 2, 3], 0.0, 1.0, 0.0, 2.0, n)
        assert abs(r["un2"] - (0.5 * 1 + 1 * 4 + 0.25 * 9) / 1.75) < 1e-12, r
        assert abs(r["k_slab"] - (1 * 1 + 1.5 * 2) / 2.5) < 1e-12, r
        assert abs(r["speed"] - 2.5) < 1e-12 and abs(r["k"] - (1 + 0.625)) < 1e-12, r
        log = put("log", "steer: pv: force on the porous array (per unit density) 30 1 -2 m^4/s^2\n")
        assert force(a, log, 5, 2, 1e-12)
        assert not force(a, log, 5, 2.1, 0.01)
    return True


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("same")
    s.add_argument("wind")
    s.add_argument("others", nargs="+")
    s.add_argument("--rtol", type=float, required=True)
    s = sub.add_parser("plotfile")
    s.add_argument("wind")
    s.add_argument("plt")
    s.add_argument("--zlevels", required=True)
    for name in ("low", "top", "axis", "pitch", "length", "rtol"):
        s.add_argument("--" + name, type=float, required=True)
    s = sub.add_parser("force")
    s.add_argument("wind")
    s.add_argument("log")
    s.add_argument("--area", type=float, required=True)
    s.add_argument("--kn", type=float, required=True)
    s.add_argument("--tol", type=float, required=True)
    sub.add_parser("selftest")
    a = ap.parse_args()
    if a.cmd == "same":
        ok = same(a.wind, a.others, a.rtol)
    elif a.cmd == "plotfile":
        ok = plotfile(a)
    elif a.cmd == "force":
        ok = force(a.wind, a.log, a.area, a.kn, a.tol)
    else:
        ok = selftest()
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
