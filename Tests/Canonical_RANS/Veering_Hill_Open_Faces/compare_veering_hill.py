#!/usr/bin/env python3
"""The veering hill with open side faces against a reference (README.md).

    compare_veering_hill.py table RUN_DIR OUT.csv
        Write the reference table of a run: u and v at 50, 100 and 300 m above the ground at every fourth cell of
        the central 5120 m x 5120 m (16 x 16 points a height), in %.6f.
    compare_veering_hill.py check RUN_DIR TABLE.csv [--speed-rms S] [--dir-rms D] [--dir-max M]
                                  [--north-low-inflow P] [--log LOG]
        Compare a run with a table at the table's points. Exit status 1 when the log has no steady verdict, when
        the rms speed difference exceeds S m/s, the rms or the largest direction difference exceeds D or M
        degrees, the north face's inflow share below 500 m above the ground exceeds P percent, or (with P) its
        share over the full height is outside 20 to 80 percent (the face must be mixed for the case to test
        anything). A value that is not a number fails with or without limits.
    compare_veering_hill.py compare REF_DIR RUN_DIR [RUN_DIR ...]
        Print the differences of each run from the reference run over every cell of the central
        5120 m x 5120 m, and each run's north-face inflow shares.

RUN_DIR holds the run's plotfiles (io.plot_file = veering_plt); the last one is read. The runs must have the
decks' 80 m x 80 m cells, and a box centred on the hill. Standard library only.
"""
import argparse
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "extern_erf"))
sys.dont_write_bytecode = True
import erf_plotfile  # noqa: E402

HEIGHTS = (50.0, 100.0, 300.0)
CENTRAL = 64      # cells of the central 5120 m at 80 m
STRIDE = 4        # the table keeps every fourth cell, from the second
LOW = 500.0       # "near the ground" for the face shares (m above the ground)
MIXED = (20.0, 80.0)   # a mixed face: inflow on this share of its area (percent)


def last_plotfile(run_dir):
    names = sorted(n for n in os.listdir(run_dir) if re.fullmatch(r"veering_plt\d+", n))
    if not names:
        sys.exit("%s: no veering_plt* plotfile" % run_dir)
    return os.path.join(run_dir, names[-1])


def load(run_dir):
    """u, v, the cell centres' height above the ground and detJ as nested lists [i][j][k], and the offsets of
    the central CENTRAL x CENTRAL cells."""
    hdr, f = erf_plotfile.read_fields(last_plotfile(run_dir), ["u", "v", "z", "detJ"])
    if hdr.get("finest", 0) != 0:
        sys.exit("%s: a plotfile with refined levels is not read" % run_dir)
    nx, ny, nz = len(f["u"]), len(f["u"][0]), len(f["u"][0][0])
    dz = (hdr["prob_hi"][2] - hdr["prob_lo"][2]) / nz
    dx = (hdr["prob_hi"][0] - hdr["prob_lo"][0]) / nx
    dy = (hdr["prob_hi"][1] - hdr["prob_lo"][1]) / ny
    if abs(dx - 80.0) > 1e-6 or abs(dy - 80.0) > 1e-6 or nx < CENTRAL or ny < CENTRAL:
        sys.exit("%s: needs 80 m cells and at least %d x %d of them" % (run_dir, CENTRAL, CENTRAL))
    if (nx - CENTRAL) % 2 or (ny - CENTRAL) % 2:
        sys.exit("%s: needs an even number of cells in x and y (the central cells are centred on the hill)" % run_dir)
    z, jac = f["z"], f["detJ"]
    f["agl"] = [[[z[i][j][k] - (z[i][j][0] - 0.5 * jac[i][j][0] * dz) for k in range(nz)] for j in range(ny)]
                for i in range(nx)]
    f["i0"], f["j0"], f["nz"] = (nx - CENTRAL) // 2, (ny - CENTRAL) // 2, nz
    return f


def at_height(f, h, j, i):
    """u and v at h above the ground (linear between cell centres) in cell (j, i) of the central cells."""
    ii, jj = f["i0"] + i, f["j0"] + j
    agl = f["agl"][ii][jj]
    if not agl[0] <= h <= agl[-1]:      # no extrapolation; a NaN height stops here too
        sys.exit("%.0f m above the ground is outside the cell centres of column (%d, %d): %.1f to %.1f m"
                 % (h, j, i, agl[0], agl[-1]))
    k = 1
    while k < f["nz"] - 1 and agl[k] < h:
        k += 1
    w = (h - agl[k - 1]) / (agl[k] - agl[k - 1])
    u, v = f["u"][ii][jj], f["v"][ii][jj]
    return (1 - w) * u[k - 1] + w * u[k], (1 - w) * v[k - 1] + w * v[k]


def north_shares(f):
    """Inflow share (percent of the face area) of the north face: over the full height, and below LOW.
    NaN shares when v, detJ or the height is not a number anywhere on the face."""
    area = area_in = low = low_in = 0.0
    for i in range(len(f["v"])):
        v, jac, agl = f["v"][i][-1], f["detJ"][i][-1], f["agl"][i][-1]
        for k in range(f["nz"]):
            if v[k] != v[k] or jac[k] != jac[k] or agl[k] != agl[k]:
                return float("nan"), float("nan")
            enters = jac[k] if -v[k] > 0.0 else 0.0     # -v is the wind into the domain
            area += jac[k]; area_in += enters
            if agl[k] <= LOW:
                low += jac[k]; low_in += enters
    return 100.0 * area_in / area, 100.0 * low_in / low


class Differences:
    """Speed and direction differences of (u, v) from (ur, vr), accumulated point by point."""

    def __init__(self):
        self.n, self.s2, self.d2, self.smax, self.dmax, self.nan = 0, 0.0, 0.0, 0.0, 0.0, False

    def add(self, u, v, ur, vr):
        ds = math.hypot(u, v) - math.hypot(ur, vr)
        dd = math.degrees(math.atan2(v, u) - math.atan2(vr, ur))
        dd = (dd + 180.0) % 360.0 - 180.0
        if ds != ds or dd != dd:
            self.nan = True
            return ds
        self.n += 1; self.s2 += ds * ds; self.d2 += dd * dd
        self.smax, self.dmax = max(self.smax, abs(ds)), max(self.dmax, abs(dd))
        return ds

    def result(self):
        """rms speed difference (m/s), rms and largest direction difference (degrees), largest speed difference."""
        if self.nan or self.n == 0:
            return (float("nan"),) * 4
        return math.sqrt(self.s2 / self.n), math.sqrt(self.d2 / self.n), self.dmax, self.smax


def cmd_table(a):
    f = load(a.run_dir)
    with open(a.table, "w") as o:
        o.write("# compare_veering_hill.py table: height above the ground (m), cell j, cell i of the central "
                "%d x %d cells, u, v (m/s)\n" % (CENTRAL, CENTRAL))
        for h in HEIGHTS:
            for j in range(1, CENTRAL, STRIDE):
                for i in range(1, CENTRAL, STRIDE):
                    o.write("%.0f,%d,%d,%.6f,%.6f\n" % ((h, j, i) + at_height(f, h, j, i)))
    print("wrote %s" % a.table)
    return 0


def read_table(path):
    rows = []
    with open(path) as t:
        for line in t:
            if line.strip() and not line.lstrip().startswith("#"):
                c = line.split(",")
                if len(c) != 5:
                    sys.exit("%s: not a reference table" % path)
                rows.append((float(c[0]), int(c[1]), int(c[2]), float(c[3]), float(c[4])))
    want = len(HEIGHTS) * len(range(1, CENTRAL, STRIDE)) ** 2
    if len(rows) != want or len(set(r[:3] for r in rows)) != want:
        sys.exit("%s: %d rows, expected %d different points" % (path, len(rows), want))
    return rows


def cmd_check(a):
    bad = []
    if a.log is not None:
        with open(a.log) as log:
            if not re.search(r"^steer: steady after \d+ iterations", log.read(), re.M):
                bad.append("no steady verdict in %s" % a.log)
    f = load(a.run_dir)
    rows = read_table(a.table)
    diff = Differences()
    for h, j, i, ur, vr in rows:
        if not (0 <= j < CENTRAL and 0 <= i < CENTRAL):
            sys.exit("%s: cell (%d, %d) outside the central cells" % (a.table, j, i))
        u, v = at_height(f, h, j, i)
        diff.add(u, v, ur, vr)
    srms, drms, dmax, smax = diff.result()
    full, low = north_shares(f)
    print("%d points: speed rms %.3f m/s (largest %.3f), direction rms %.2f deg, largest %.2f deg"
          % (len(rows), srms, smax, drms, dmax))
    print("north face: inflow over %.0f %% of the face, %.0f %% of it below %.0f m" % (full, low, LOW))
    for name, value, limit, unit in (("speed rms", srms, a.speed_rms, "m/s"), ("direction rms", drms, a.dir_rms, "deg"),
                                     ("largest direction difference", dmax, a.dir_max, "deg"),
                                     ("north-face inflow share below %.0f m" % LOW, low, a.north_low_inflow, "%")):
        if limit is not None and not value <= limit:      # a NaN fails
            bad.append("%s %.3f %s exceeds %.3f" % (name, value, unit, limit))
    if diff.nan or full != full:
        bad.append("a value that is not a number")
    if a.north_low_inflow is not None and not MIXED[0] <= full <= MIXED[1]:
        bad.append("the north face is not mixed (inflow share %.0f %%, outside %.0f to %.0f %%)" % ((full,) + MIXED))
    for b in bad:
        print("FAIL: " + b)
    return 1 if bad else 0


def cmd_compare(a):
    ref = load(a.ref_dir)
    runs = [(d, load(d)) for d in a.run_dir]
    b = 6
    for h in HEIGHTS:
        print("%.0f m above the ground:" % h)
        for d, f in runs:
            diff = Differences()
            strips = {"W": [], "E": [], "S": [], "N": []}
            for j in range(CENTRAL):
                for i in range(CENTRAL):
                    ds = diff.add(*(at_height(f, h, j, i) + at_height(ref, h, j, i)))
                    for name, inside in (("W", i < b), ("E", i >= CENTRAL - b), ("S", j < b), ("N", j >= CENTRAL - b)):
                        if inside:
                            strips[name].append(ds)
            srms, drms, dmax, smax = diff.result()
            mean = {n: sum(x) / len(x) for n, x in strips.items()}
            print("  %-28s speed rms %.3f max %.3f m/s | direction rms %.2f max %.2f deg | 480 m strips "
                  "W %+.2f E %+.2f S %+.2f N %+.2f m/s" % (os.path.basename(os.path.normpath(d)), srms, smax, drms, dmax,
                                                         mean["W"], mean["E"], mean["S"], mean["N"]))
    for d, f in [(a.ref_dir, ref)] + runs:
        print("%-30s north face: inflow %.0f %% of the face, %.0f %% below %.0f m"
              % ((os.path.basename(os.path.normpath(d)),) + north_shares(f) + (LOW,)))
    return 0


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = p.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("table"); t.add_argument("run_dir"); t.add_argument("table"); t.set_defaults(fn=cmd_table)
    c = sub.add_parser("check"); c.add_argument("run_dir"); c.add_argument("table")
    c.add_argument("--speed-rms", type=float); c.add_argument("--dir-rms", type=float)
    c.add_argument("--dir-max", type=float); c.add_argument("--north-low-inflow", type=float)
    c.add_argument("--log"); c.set_defaults(fn=cmd_check)
    m = sub.add_parser("compare"); m.add_argument("ref_dir"); m.add_argument("run_dir", nargs="+")
    m.set_defaults(fn=cmd_compare)
    a = p.parse_args()
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
