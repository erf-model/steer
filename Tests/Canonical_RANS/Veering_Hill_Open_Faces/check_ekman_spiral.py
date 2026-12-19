#!/usr/bin/env python3
"""The laminar Ekman spiral with mass inflow/outflow side faces against its closed form (README.md).

    check_ekman_spiral.py table OUT
        Write the inflow table of inputs_ekman_laminar_mio (z u v theta k, every 2.5 m to 3200 m).
    check_ekman_spiral.py check RUN_DIR [--max-error E] [--log LOG]
        Compare the last ekman_plt* plotfile of RUN_DIR with the closed form at every cell centre. Exit status 1
        when the log has no steady verdict, when the largest difference of u or v exceeds E m/s, when the
        planar-mean v does not change sign between the two cell centres around z = pi d, or when the north or
        the south face is not mixed below z = 2 pi d (inflow on between 30 % and 70 % of that area; above
        2 pi d the closed form's |v| is below 0.02 m/s and its sign is not a robust measure).

u = G (1 - exp(-z/d) cos(z/d)), v = G exp(-z/d) sin(z/d), d = sqrt(2 nu / f), with the deck's G = 10 m/s,
nu = 5 m2/s and f = 1e-4 1/s.
"""
import argparse
import math
import os
import re
import sys

G, NU, F = 10.0, 5.0, 1.0e-4
D = math.sqrt(2.0 * NU / F)
ZTOP, DZ_TABLE = 3200.0, 2.5


def exact(z):
    e = math.exp(-z / D)
    return G * (1.0 - e * math.cos(z / D)), G * e * math.sin(z / D)


def cmd_table(a):
    with open(a.out, "w") as o:
        o.write("# laminar Ekman spiral (check_ekman_spiral.py table): z u v theta k\n")
        for n in range(int(round(ZTOP / DZ_TABLE)) + 1):
            z = n * DZ_TABLE
            u, v = exact(z)
            o.write("%.1f %.15g %.15g 300 0\n" % (z, u, v))
    print("wrote %s" % a.out)
    return 0


def cmd_check(a):
    here = os.path.dirname(os.path.abspath(__file__))
    sys.path.insert(0, os.path.join(here, "..", "..", "..", "extern_erf"))
    sys.dont_write_bytecode = True
    import erf_plotfile

    bad = []
    if a.log is not None:
        with open(a.log) as log:
            if not re.search(r"^steer: steady after \d+ iterations", log.read(), re.M):
                bad.append("no steady verdict in %s" % a.log)
    names = sorted(n for n in os.listdir(a.run_dir) if re.fullmatch(r"ekman_plt\d+", n))
    if not names:
        sys.exit("%s: no ekman_plt* plotfile" % a.run_dir)
    hdr, d = erf_plotfile.read_fields(os.path.join(a.run_dir, names[-1]), ["u", "v"])
    u, v = d["u"], d["v"]
    nx, ny, nz = len(u), len(u[0]), len(u[0][0])
    dz = (hdr["prob_hi"][2] - hdr["prob_lo"][2]) / nz
    zc = [(k + 0.5) * dz for k in range(nz)]
    eu = ev = 0.0
    vmean = [0.0] * nz
    for k in range(nz):
        u_exact, v_exact = exact(zc[k])
        for i in range(nx):
            for j in range(ny):
                du, dv = abs(u[i][j][k] - u_exact), abs(v[i][j][k] - v_exact)
                if not (du <= eu):
                    eu = du if du == du else float("inf")
                if not (dv <= ev):
                    ev = dv if dv == dv else float("inf")
                vmean[k] += v[i][j][k] / (nx * ny)
    print("largest difference from the closed form: u %.4f m/s, v %.4f m/s (G = %.0f m/s)" % (eu, ev, G))
    if not max(eu, ev) <= a.max_error:
        bad.append("largest difference %.4f m/s exceeds %.4f" % (max(eu, ev), a.max_error))
    zs = math.pi * D
    ks = int(zs / dz - 0.5)                 # the last cell centre below z = pi d; v > 0 there, < 0 at the next
    if not 0 <= ks < nz - 1:
        sys.exit("%s: z = pi d = %.1f m is not between two cell centres" % (a.run_dir, zs))
    if not (vmean[ks] > 0.0 > vmean[ks + 1]):
        bad.append("v does not change sign between %.0f and %.0f m (pi d = %.1f m)" % (zc[ks], zc[ks + 1], zs))
    else:
        print("v changes sign between %.0f and %.0f m (pi d = %.1f m)" % (zc[ks], zc[ks + 1], zs))
    kk = [k for k in range(nz) if zc[k] < 2.0 * zs]
    for name, j, sign in (("south", 0, 1.0), ("north", ny - 1, -1.0)):
        share = 100.0 * sum(1 for i in range(nx) for k in kk if sign * v[i][j][k] > 0.0) / (nx * len(kk))
        print("%s face: inflow on %.0f %% of the face below 2 pi d = %.0f m" % (name, share, 2.0 * zs))
        if not 30.0 <= share <= 70.0:
            bad.append("the %s face is not mixed (inflow share %.0f %% below 2 pi d)" % (name, share))
    for b in bad:
        print("FAIL: " + b)
    return 1 if bad else 0


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = p.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("table"); t.add_argument("out"); t.set_defaults(fn=cmd_table)
    c = sub.add_parser("check"); c.add_argument("run_dir"); c.add_argument("--max-error", type=float, default=0.1)
    c.add_argument("--log"); c.set_defaults(fn=cmd_check)
    a = p.parse_args()
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
