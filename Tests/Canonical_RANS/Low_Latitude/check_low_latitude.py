#!/usr/bin/env python3
"""Checks of the low-latitude column (Tests/Canonical_RANS/Low_Latitude/README.md).

    check_low_latitude.py column TABLE LOG TARGET_U TARGET_V TARGET_HEIGHT Z0
        The sponge-driven column (no Coriolis term) against its closed forms: every row of the table (io.column_guess_file,
        %.17g) is along the top wind the log prints (forcing.ug, forcing.vg, %.9g), to 1e-6 rad (no veer); the wind at
        TARGET_HEIGHT (linear in ln(z + Z0) between the two cell centres around it, the column's interpolation) is the
        target to 2e-3 m/s; the log says the column had no Coriolis term.
    check_low_latitude.py same TABLE_A TABLE_B
        The two tables are equal value for value (the 1.35-degree and the equator columns: f = 0 in both).
    check_low_latitude.py gold TABLE GOLD
        The table matches the gold table to 1e-6 of each column's largest value (the column before the cutoff was added;
        bit-identical on the compiler that wrote the gold).

Exit status 0 when the check holds; 1 with a message otherwise.
"""
import math
import re
import sys

FORCING = re.compile(r"^\s*forcing\.(ug|vg) = (\S+)\s*$")
NO_CORIOLIS = "init.column_low_latitude_cutoff: no Coriolis term"


def table(path):
    """The rows (tuples of floats) of a column table; '#' lines skipped."""
    rows = []
    with open(path) as f:
        for line in f:
            if line.strip() and not line.lstrip().startswith("#"):
                rows.append(tuple(float(t) for t in line.split()))
    if len(rows) < 3:
        sys.exit("%s: fewer than three rows" % path)
    return rows


def column(tab, log, tu, tv, th, z0):
    rows = table(tab)
    g = {}
    text = open(log).read()
    for line in text.splitlines():
        m = FORCING.match(line)
        if m:
            g[m.group(1)] = float(m.group(2))
    if set(g) != {"ug", "vg"}:
        sys.exit("%s: forcing.ug and forcing.vg not printed" % log)
    if NO_CORIOLIS not in text:
        sys.exit("%s: no line saying the column had no Coriolis term" % log)
    a = math.atan2(g["vg"], g["ug"])
    veer = max(abs(math.atan2(r[2], r[1]) - a) for r in rows[1:])
    if not veer < 1e-6:
        sys.exit("veer %.3e rad from the top wind (%.9g, %.9g): the column is not Couette-like" % (veer, g["ug"], g["vg"]))
    i = next(k for k in range(1, len(rows) - 1) if rows[k + 1][0] >= th)
    la, lb = math.log(rows[i][0] + z0), math.log(rows[i + 1][0] + z0)
    t = (math.log(th + z0) - la) / (lb - la)
    u = (1 - t) * rows[i][1] + t * rows[i + 1][1]
    v = (1 - t) * rows[i][2] + t * rows[i + 1][2]
    if not (abs(u - tu) < 2e-3 and abs(v - tv) < 2e-3):
        sys.exit("wind at %g m (%.6f, %.6f) m/s, target (%g, %g)" % (th, u, v, tu, tv))
    print("no veer (%.2e rad), wind at %g m (%.5f, %.5f) m/s, top wind (%.6g, %.6g) m/s" % (veer, th, u, v, g["ug"], g["vg"]))


def same(a, b):
    ra, rb = table(a), table(b)
    if ra != rb:
        sys.exit("%s and %s differ" % (a, b))
    print("%d rows equal" % len(ra))


def gold(a, b):
    ra, rb = table(a), table(b)
    if len(ra) != len(rb):
        sys.exit("%s has %d rows, %s %d" % (a, len(ra), b, len(rb)))
    for c in range(len(ra[0])):
        scale = max(abs(r[c]) for r in rb) or 1.0
        d = max(abs(x[c] - y[c]) for x, y in zip(ra, rb))
        if not d <= 1e-6 * scale:
            sys.exit("column %d differs from the gold by %.3e (scale %.3e)" % (c, d, scale))
    print("%d rows match the gold" % len(ra))


def main(argv):
    if len(argv) == 8 and argv[1] == "column":
        column(argv[2], argv[3], *(float(x) for x in argv[4:8]))
    elif len(argv) == 4 and argv[1] == "same":
        same(argv[2], argv[3])
    elif len(argv) == 4 and argv[1] == "gold":
        gold(argv[2], argv[3])
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main(sys.argv)
