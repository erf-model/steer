#!/usr/bin/env python3
"""The wind of the Mast_Column run against its closed form (README.md).

    check_mast_column.py PLOTFILE_PREFIX [--time-scale 100] [--tolerance 3e-3]

nu U'' = (U - (a + b z)) / tau with U(0) = 0 and U'(H) = 0. u: a = 1, b = 0.1 per second; v: a = -2, b = 0.
"""
import argparse
import glob
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "extern_erf"))
import erf_plotfile  # noqa: E402

NU = 0.01


def closed_form(a, b, tau, top, z):
    d = math.sqrt(NU * tau)
    c2 = (a * math.sinh(top / d) - b * d) / math.cosh(top / d)
    return a + b * z - a * math.cosh(z / d) + c2 * math.sinh(z / d)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("plotfile")
    p.add_argument("--time-scale", type=float, default=100.0)
    p.add_argument("--tolerance", type=float, default=3.0e-3, help="largest error (m/s)")
    a = p.parse_args()
    names = sorted(glob.glob(a.plotfile + "[0-9]*"))
    if not names:
        sys.exit("no plotfile %sNNNNN" % a.plotfile)
    hdr, data = erf_plotfile.read_fields(names[-1], ["u", "v"])
    n = [hdr["hi"][m] - hdr["lo"][m] + 1 for m in range(3)]
    top = hdr["prob_hi"][2]
    worst = 0.0
    for name, (c0, c1) in (("u", (1.0, 0.1)), ("v", (-2.0, 0.0))):
        err = max(abs(float(data[name][i][j][k]) - closed_form(c0, c1, a.time_scale, top, (k + 0.5) * top / n[2]))
                  for i in range(n[0]) for j in range(n[1]) for k in range(n[2]))
        print("%s: largest error %.3e m/s" % (name, err))
        worst = max(worst, err)
    if not worst <= a.tolerance:
        sys.exit("FAILED: %.3e m/s is above %.3e m/s" % (worst, a.tolerance))
    print("PASSED: %s" % names[-1])


if __name__ == "__main__":
    main()
