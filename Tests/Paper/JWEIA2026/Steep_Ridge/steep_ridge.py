#!/usr/bin/env python3
"""The smooth ridge of Ishihara & Zhou (2025) made steeper: z = h cos^2(pi (x - 800) / 200) for |x - 800| <= 100 m,
with h chosen for a steepest slope of 51 degrees (h = 200 tan(slope) / pi = 78.6 m; the paper's ridge, h = 40 m,
has 32 degrees), the ridge of erf-model/ERF#5507 (h = 80 m there). Not in the paper.

    steep_ridge.py prepare OUTDIR
        ridge51.xyz on the grid of ishihara_zhou.py's ridge.xyz.
    steep_ridge.py check PLOTFILE [--slope 51] [--label NAME]
        u along the line 5 m above the local ground from 100 m before the crest to 1500 m behind it, the
        reversed-flow extent there (m from the crest), the lowest u on the line and the largest |u| in the field.
"""
import argparse
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "..", "tools"))
import askervein_lines as al  # noqa: E402

L, XC, LX, Z0, ZLINE = 100.0, 800.0, 2400.0, 0.01, 5.0
SLOPES = (51,)


def height(slope):
    """Steepest slope of h cos^2(pi s / 2L) is h pi / 2L."""
    return 2.0 * L * math.tan(math.radians(slope)) / math.pi


def ground(x, h):
    s = abs(x - XC)
    return h * math.cos(0.5 * math.pi * s / L) ** 2 if s <= L else 0.0


def prepare(a):
    os.makedirs(a.outdir, exist_ok=True)
    for slope in SLOPES:
        h = height(slope)
        with open(os.path.join(a.outdir, f"ridge{slope}.xyz"), "w") as f:
            f.write(f"# Ishihara-Zhou ridge shape, steepest slope {slope} deg: z = {h:.3f} cos^2(pi (x - 800) / 200)"
                    " for |x - 800| <= 100 m\n")
            for i in range(int(LX / 2) + 1):
                x = 2.0 * i
                for y in (-16.0, 0.0, 16.0, 32.0, 48.0):
                    f.write(f"{x:.1f} {y:.1f} {ground(x, h):.5f}\n")
    print(f"{a.outdir}: " + ", ".join(f"ridge{s}.xyz (h {height(s):.1f} m)" for s in SLOPES))


def column(cols, x):
    hd = cols.hdr
    ny = hd["hi"][1] - hd["lo"][1] + 1
    fx = (x - hd["prob_lo"][0]) / hd["dx"][0] - 0.5
    i0 = int(math.floor(fx))
    t = fx - i0
    u0, _, z0 = cols.column(i0, ny // 2)
    u1, _, z1 = cols.column(i0 + 1, ny // 2)
    return [(1 - t) * p + t * q for p, q in zip(u0, u1)], [(1 - t) * p + t * q for p, q in zip(z0, z1)]


def check(a):
    h = height(a.slope)
    cols = al.Columns(a.plotfile)
    line = []
    for i in range(0, 801):
        xr = -100.0 + 2.0 * i
        us, zs = column(cols, XC + xr)
        zrel = [z - ground(XC + xr, h) for z in zs]
        if ZLINE < zrel[0]:   # below the first centre: the wall law from the first centre
            u = us[0] * math.log((ZLINE + Z0) / Z0) / math.log((zrel[0] + Z0) / Z0)
        else:
            u = us[-1]
            for k in range(len(zrel) - 1):
                if zrel[k] <= ZLINE <= zrel[k + 1]:
                    t = (ZLINE - zrel[k]) / (zrel[k + 1] - zrel[k])
                    u = (1 - t) * us[k] + t * us[k + 1]
                    break
        line.append((xr, u))
    rev = [x for x, u in line if u < 0]
    hd = cols.hdr
    nx, ny = hd["hi"][0] - hd["lo"][0] + 1, hd["hi"][1] - hd["lo"][1] + 1
    umax = max(max(abs(v) for v in cols.column(i, ny // 2)[0]) for i in range(nx))
    print(f"{a.label or a.plotfile} ({a.slope} deg, h {h:.1f} m): reversed flow at {ZLINE:g} m: "
          + (f"{min(rev):.0f} to {max(rev):.0f} m" if rev else "none")
          + f"; lowest u on the line {min(u for _, u in line):.2f} m/s; largest |u| {umax:.2f} m/s")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("prepare")
    p.add_argument("outdir")
    c = sub.add_parser("check")
    c.add_argument("plotfile")
    c.add_argument("--slope", type=int, choices=SLOPES, default=51)
    c.add_argument("--label")
    a = ap.parse_args()
    {"prepare": prepare, "check": check}[a.cmd](a)


if __name__ == "__main__":
    main()
