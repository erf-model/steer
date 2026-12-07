#!/usr/bin/env python3
"""The PV panel fields of a STEER plotfile against the tables, on flat ground.

    check_pv.py PLOTFILE TABLES [--rtol R]

TABLES is a pv.file (x y azimuth tilt length chord clearance per line). Two closed forms, each table drawn from its
own numbers here, not from STEER:

- the sum of pv_area over the cells is the sum of length * chord;
- each column whose centre lies inside a table's plan view (more than 1e-6 m from its edges) has exactly one cell
  with the low-z bit (16) of pv_blocked, and its centroid below the table and the one above it straddle the table's
  height there; a column under no table has none.

rtol (default 1e-5) covers a single-precision plotfile. The exit code is the verdict.
"""
import argparse
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "extern_erf"))
import erf_plotfile  # noqa: E402


def tables(path):
    out = []
    for line in open(path):
        line = line.split("#", 1)[0].replace(",", " ").split()
        if line:
            out.append([float(v) for v in line])
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("plotfile")
    ap.add_argument("tables")
    ap.add_argument("--rtol", type=float, default=1e-5)
    a = ap.parse_args()
    tb = tables(a.tables)
    hdr, data = erf_plotfile.read_fields(a.plotfile, ["pv_area", "pv_blocked", "z"])
    area, bits, z = data["pv_area"], data["pv_blocked"], data["z"]
    nx, ny, nz = [hdr["hi"][d] - hdr["lo"][d] + 1 for d in range(3)]
    dx, dy, _ = hdr["dx"]
    ok = True

    want = sum(t[4] * t[5] for t in tb)
    got = sum(area[i][j][k] for i in range(nx) for j in range(ny) for k in range(nz))
    print("area: cells %.10g m^2, tables %.10g m^2" % (got, want))
    if abs(got - want) > a.rtol * want:
        print("FAIL: the cells' area differs from the tables'")
        ok = False

    checked = 0
    for i in range(nx):
        for j in range(ny):
            px, py = (i + 0.5) * dx, (j + 0.5) * dy
            hits = []
            for x, y, az, tilt, length, chord, clear in tb:
                phi, beta = math.radians(az), math.radians(tilt)
                f = (math.sin(phi), math.cos(phi))
                ax = (math.cos(phi), -math.sin(phi))
                ua = (px - x) * ax[0] + (py - y) * ax[1]
                uf = (px - x) * f[0] + (py - y) * f[1]
                ea, ef = abs(ua) - length / 2, abs(uf) - chord / 2 * math.cos(beta)
                if ea > 1e-6 or ef > 1e-6:
                    continue
                if ea > -1e-6 or ef > -1e-6:
                    hits = None
                    break
                # The low edge faces f: eta falls along f.
                hits.append(clear + chord / 2 * abs(math.sin(beta)) - uf * math.tan(beta))
            if hits is None:
                continue
            low = [k for k in range(nz) if int(bits[i][j][k]) & 16]
            if len(low) != len(hits):
                print("FAIL: column %d %d: %d blocked z-faces, %d tables above it" % (i, j, len(low), len(hits)))
                ok = False
                continue
            for k, eta in zip(low, sorted(hits)):
                if not (z[i][j][k - 1] < eta <= z[i][j][k]):
                    print("FAIL: column %d %d: the blocked face below cell %d (centroids %.6g, %.6g) misses the table at %.6g"
                          % (i, j, k, z[i][j][k - 1], z[i][j][k], eta))
                    ok = False
            checked += len(hits)
    print("columns under a table: %d" % checked)
    if checked == 0:
        print("FAIL: no column under a table")
        ok = False
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
