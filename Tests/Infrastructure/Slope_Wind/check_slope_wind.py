#!/usr/bin/env python3
"""The slope wind (init.slope_wind_file, slope_wind in the case description) end to end, on a ridge with straight sides.

    python3 check_slope_wind.py --steer <build>/steer [--mpi "mpiexec -n 2"] [-- amrex keys]

run from an empty directory; README.md says what is checked.
"""
import argparse
import math
import os
import re
import shutil
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "tools"))
from steer_case import geo  # noqa: E402
from steer_library.plotfile import read_cells, read_nodes  # noqa: E402

LAT, LON = 40.0, -105.0            # the zone's meridian: grid north is north
SLOPE, FOOT = 0.25, 800.0          # the sides rise by 0.25 over the 800 m on either side of the crest at x = 0
RHO_CP_T = 101325.0 / 287.05 * 1006.0
failures = []


def check(name, value, low, high):
    ok = math.isfinite(value) and low <= value <= high
    print("%s %-86s %.6g (%.6g to %.6g)" % ("PASS" if ok else "FAIL", name, value, low, high))
    if not ok:
        failures.append(name)


def write_ridge(path):
    cell, nx, ny = 25.0, 144, 80
    e, n, _, _ = geo.latlon_to_utm(LAT, LON)
    x = (np.arange(nx) - nx / 2 + 0.5) * cell
    z = np.tile(1500.0 + SLOPE * np.maximum(FOOT - np.abs(x), 0.0), (ny, 1))
    with open(path, "w", encoding="utf-8") as out:
        out.write("ncols %d\nnrows %d\nxllcorner %.6f\nyllcorner %.6f\ncellsize %g\nNODATA_value -9999\n"
                  % (nx, ny, e - 0.5 * nx * cell, n - 0.5 * ny * cell, cell))
        np.savetxt(out, z, fmt="%.4f")


def layer(folder):
    with open(os.path.join(folder, "slope_wind.bin"), "rb") as handle:
        nx, ny = np.frombuffer(handle.read(8), "<i4")
        return [f.T for f in np.frombuffer(handle.read(), "<f8").reshape(3, ny, nx)]          # [i, j]


def cells(folder, prefix):
    names = sorted(n for n in os.listdir(folder) if re.fullmatch(prefix + r"\d+", n))
    path = os.path.join(folder, names[-1])
    return read_cells(path, ("u", "v", "w", "theta", "tke"))[0], read_nodes(path)


def difference(a, b):
    return [a[name] - b[name] for name in ("u", "v", "w")]


def main():
    argv, extra = sys.argv[1:], []
    if "--" in argv:
        n = argv.index("--")
        argv, extra = argv[:n], argv[n + 1:]
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--steer", required=True)
    ap.add_argument("--mpi", default="")
    ap.add_argument("--precision", choices=("DOUBLE", "SINGLE"), default="DOUBLE")
    opts = ap.parse_args(argv)
    single = opts.precision == "SINGLE"
    write_ridge("ridge.asc")
    shutil.copyfile(os.path.join(HERE, "ridge.yaml"), "ridge.yaml")
    tool = os.path.join(ROOT, "tools", "make_steer_case.py")
    env = dict(os.environ, STEER=os.path.abspath(opts.steer), MPI=opts.mpi)

    def run(name, *sets):
        shutil.rmtree(name, ignore_errors=True)
        command = [sys.executable, tool, "ridge.yaml", "--quiet", "--strict", "--set", "case.name=" + name]
        for s in sets:
            command += ["--set", s]
        made = subprocess.run(command)
        ran = subprocess.run(["bash", os.path.join(name, "run.sh")] + extra, env=env) if made.returncode == 0 else made
        check("%s: written and run (exit status)" % name, float(ran.returncode), 0.0, 0.0)
        return ran.returncode == 0

    none = ["slope_wind.%s=null" % key for key in ("time", "utc_offset", "air_temperature")]
    fast = "solver.mode=mass_consistent"
    if not all([run("solved"), run("night", fast, "solver.max_iterations=null"),
                run("day", fast, "solver.max_iterations=null", "slope_wind.time='2026-07-15 09:00'"),
                run("still", fast, "solver.max_iterations=null", *none)]):
        return 1

    # The layer: the whole ground has one slope on each side, so its height, length and speed are closed forms.
    d_night, u_night, v_night = layer("night")
    d_day, u_day, _ = layer("day")
    nx, ny = d_night.shape
    check("cells of 50 m along x and y", float(nx == 64 and ny == 32), 1.0, 1.0)
    x = -1600.0 + 50.0 * (np.arange(nx) + 0.5)
    j = ny // 2
    west = int(np.argmin(np.abs(x + 325.0)))             # 4 steps of 75 m below the crest, 6 above the foot
    east = nx - 1 - west
    check("night: the layer is the same in the solved case (largest difference)",
          max(float(np.abs(a - b).max()) for a, b in zip(layer("solved"), layer("night"))), 0.0, 0.0)
    height = float(d_night[west, j]) / 0.05
    check("night: height of the slope above the point 325 m from the crest (m)", height, 74.99, 75.01)
    check("night: the wind blows down both sides (u west, m/s)", float(u_night[west, j]), -5.0, -0.5)
    check("night: the two sides mirror each other (sum of u, m/s)", float(np.abs(u_night + u_night[::-1]).max()), 0.0, 1e-6)
    check("night: no wind along the ridge (m/s)", float(np.abs(v_night).max()), 0.0, 1e-6)
    with open(os.path.join("day", "case_summary.txt"), encoding="utf-8") as handle:
        flux = [float(v) for v in re.search(r"heat flux (\S+) to (\S+) W/m2", handle.read()).groups()]
    height = float(d_day[east, j]) / 0.05
    speed = (flux[1] * 9.81 * height / (0.4 * RHO_CP_T)) ** (1.0 / 3.0)
    check("day: height of the slope below the point 325 m from the crest (m)", height, 112.49, 118.76)
    check("day: speed up the side that faces the morning sun / its closed form",
          -float(u_day[east, j]) * math.hypot(1.0, SLOPE) / speed, 0.995, 1.005)
    check("day: the side in the sun has the stronger wind (ratio)", -float(u_day[east, j] / u_day[west, j]), 1.05, 3.0)

    # STEER's wind. The equations of the adjustment are linear: what the layer adds does not depend on the wind it joins. The solve
    # stops early, so its wind keeps a small divergence that the adjustment also removes: hence 1e-3.
    still, nodes = cells("still", "fast_plt")
    night, day = cells("night", "fast_plt")[0], cells("day", "fast_plt")[0]
    solve, slope = cells("solved", "plt")[0], cells("solved", "slope_wind_plt")[0]
    added, after = difference(night, still), difference(slope, solve)
    largest = max(float(np.abs(a).max()) for a in added)
    check("the largest change of the wind by the night's layer (m/s)", largest, 0.5, 5.0)
    check("the layer changes a solved wind as it changes the first guess (largest difference / change)",
          max(float(np.abs(a - b).max()) for a, b in zip(added, after)) / largest, 0.0, 2e-2 if single else 1e-3)
    for name in ("theta", "tke"):
        check("%s of the solved run stays (largest change)" % name, float(np.abs(slope[name] - solve[name]).max()), 0.0, 0.0)

    # In the layer the change is the table's wind times the share of the first cell it fills, less what the adjustment takes.
    first = 0.25 * (nodes[1:, 1:, 1] - nodes[1:, 1:, 0] + nodes[:-1, 1:, 1] - nodes[:-1, 1:, 0]
                    + nodes[1:, :-1, 1] - nodes[1:, :-1, 0] + nodes[:-1, :-1, 1] - nodes[:-1, :-1, 0])
    for name, table, change in (("night", (d_night, u_night), added), ("day", (d_day, u_day), difference(day, still))):
        for side, i in (("west", west), ("east", east)):
            want = float(table[1][i, j] * min(1.0, table[0][i, j] / first[i, j]))
            got = float(change[0][i, j, 0])
            check("%s, %s side: change of u in the first cell / the table's (%.3g m/s)" % (name, side, want), got / want, 0.7, 1.1)
            # w of a cell is the mean of its lower face's, u z_x, and its upper face's, z_x times half of u (none above)
            rise = float(change[2][i, j, 0]) / got / (0.75 * SLOPE * (1 if side == "west" else -1))
            check("%s, %s side: the added wind follows the ground (w / (0.75 u z_x))" % (name, side), rise, 0.9, 1.1)
    print("%d checks failed" % len(failures) if failures else "all checks passed")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
