#!/usr/bin/env python3
"""Starts runs from weather stations and matches their driving wind (CTest rt_station_matching).

    check_station_matching.py PART --steer EXE [--mpi "mpiexec -n 2"] [-- key=value ...]

Everything is written in the current directory. A run driven by one known wind, 8 m/s from 240 degrees, over a 150 m hill
gives the winds of four stations; the station "lee" is held out. Its winds are read here at cell centres, with the
check's own interpolation in the height. run.sh runs every step, with STEER=EXE, MPI=<--mpi> and the arguments after --.

PART (tolerances with the measured values in README.md):
- one: one wind (--drive one), steady: the driving wind comes back, and the held-out station's wind with it;
- fast: the same without a solve (solver.mode = mass_consistent), with the stations of such a run;
- spread: a spread wind (--drive spread), steady: stations sampled from a run of the spread wind times 0.8, turned by 15
  degrees, give that factor and turn;
- uniform: stations that all report one wind: the spread start is a run of that one wind (the winds at the stations).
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
from steer_library import index, plotfile, station_runs, stations  # noqa: E402

CASE = "station_matching.yaml"
SPEED, DIRECTION = 8.0, 240.0
FACTOR, TURN = 0.8, 15.0                      # of the spread wind
HILL_X, HILL_Y, HILL_H, HILL_SIGMA = -150.0, 100.0, 150.0, 300.0
# name: (x, y, height) at cell centres of the 75 m mesh
PLACES = {"crest": (-112.5, 112.5, 10.0), "south": (187.5, -637.5, 6.0), "west": (-787.5, 337.5, 10.0),
          "lee": (337.5, 262.5, 10.0)}
HELD = "lee"
FAILED = []


def check(name, value, limit):
    ok = math.isfinite(value) and value <= limit
    print("%s %-78s %.4g (limit %.4g)" % ("PASS" if ok else "FAIL", name, value, limit), flush=True)
    if not ok:
        FAILED.append(name)


def write_hill(path, cell=25.0, n=121):
    low = -0.5 * n * cell
    at = low + cell * (np.arange(n) + 0.5)
    x, y = np.meshgrid(at, at[::-1])
    z = HILL_H * np.exp(-((x - HILL_X) ** 2 + (y - HILL_Y) ** 2) / (2.0 * HILL_SIGMA ** 2))
    with open(path, "w") as fh:
        fh.write("ncols %d\nnrows %d\nxllcorner %.1f\nyllcorner %.1f\ncellsize %.1f\nNODATA_value -9999\n"
                 % (n, n, low, low, cell))
        np.savetxt(fh, z, fmt="%.4f")


def direction(z):
    return math.degrees(math.atan2(-z.real, -z.imag)) % 360.0


def towards(speed, angle):
    return -speed * complex(math.sin(math.radians(angle)), math.cos(math.radians(angle)))


def winds_of(plt):
    """{station: u + i v} of a plotfile, in the column of each station."""
    cells, hdr = plotfile.read_cells(plt, ["u", "v", "z"])
    nodes = plotfile.read_nodes(plt)
    out = {}
    for name, (x, y, h) in PLACES.items():
        i, j = (int((p - lo) / dx) for p, lo, dx in zip((x, y), hdr["prob_lo"], hdr["dx"]))
        above = cells["z"][i, j] - nodes[i:i + 2, j:j + 2, 0].mean()
        out[name] = complex(*(np.interp(h, above, cells[f][i, j]) for f in ("u", "v")))
    return out


def reports(winds):
    return [stations.Report(name, None, None, None, x, y, h, abs(winds[name]), direction(winds[name]))
            for name, (x, y, h) in PLACES.items()]


class Runner:
    def __init__(self, steer, mpi, extra):
        self.env, self.extra = dict(os.environ, STEER=os.path.abspath(steer), MPI=mpi), extra

    def __call__(self, case_dir, steps=None):
        return subprocess.run(["bash", os.path.join(case_dir, "run.sh")] + self.extra, env=self.env).returncode == 0

    def plain(self, name, *sets):
        """The winds at the stations of a case of make_steer_case.py."""
        args = [a for s in (("case.name=" + name,) + sets) for a in ("--set", s)]
        subprocess.run([sys.executable, os.path.join(ROOT, "tools", "make_steer_case.py"), CASE, "--quiet", "--strict"] + args,
                       check=True)
        if not self(name):
            raise SystemExit("FAIL %s did not run" % name)
        return winds_of(plotfile_of(name))


def plotfile_of(case_dir):
    """The last plotfile of the deck's io.plot_file that the run's log names."""
    prefix = index.deck_value(os.path.join(case_dir, "inputs"), "io.plot_file", "plt")
    with open(os.path.join(case_dir, "log.txt")) as fh:
        names = [ln.split()[2] for ln in fh if ln.startswith("steer: wrote ")]
    names = [n for n in names if re.fullmatch(re.escape(prefix) + r"\d+", n)]
    return os.path.join(case_dir, names[-1])


def say(step, record):
    print("     %s: %s; rms misfit %.4f m/s" % (step.folder, station_runs.driving_wind(record, step), step.rms), flush=True)


def known_wind(run, name, *sets):
    truth = run.plain(name + "_truth", "wind.speed=%g" % SPEED, "wind.direction=%g" % DIRECTION, *sets)
    done = station_runs.write(CASE, reports(truth), out_dir=name, drive="one", hold_out=[HELD], assignments=sets)
    start = done.step
    print("     %s: the start: %g m/s from %g degrees" % (name, start["speed"], start["direction"]))
    check("%s: the start is another wind (0.5 m/s over the difference)" % name, 0.5 / abs(start["speed"] - SPEED), 1.0)
    got = station_runs.match(name, run, say=say)
    entry = got.record["steps"][got.steps.index(got.best)]
    check("%s: runs until it settles" % name, len(got.steps) if got.settled else math.inf, 4)
    check("%s: the speed that drove the known run, relative" % name, abs(entry["speed"] / SPEED - 1.0), 0.005)
    check("%s: its direction, degrees" % name, abs(entry["direction"] - DIRECTION), 0.5)
    check("%s: rms misfit over the speed" % name, got.best.rms / SPEED, 0.01)
    check("%s: the held-out station's misfit over the speed" % name, got.best.held_rms / SPEED, 0.01)
    check("%s: against that of the start" % name, got.best.held_rms / got.steps[0].held_rms, 0.1)


def spread_wind(run):
    """The stations' winds of a run of a spread wind times FACTOR, turned by TURN: that run is step_00 of other stations."""
    first = {"crest": towards(9.0, 235.0), "south": towards(6.0, 250.0), "west": towards(8.0, 245.0), HELD: towards(7.0, 240.0)}
    turned = {n: z * FACTOR * complex(math.cos(math.radians(TURN)), -math.sin(math.radians(TURN))) for n, z in first.items()}
    done = station_runs.write(CASE, reports(turned), out_dir="spread_truth", hold_out=[HELD])
    if not run(os.path.join(done.folder, done.step["folder"])):
        raise SystemExit("FAIL spread_truth did not run")
    truth = winds_of(plotfile_of(os.path.join(done.folder, done.step["folder"])))
    # the stations of the matching report the known run's winds; the start is spread from the first ones
    station_runs.write(CASE, reports(first), out_dir="spread", hold_out=[HELD])
    record = station_runs._read("spread")
    for row in record["stations"]:
        row["u"], row["v"] = truth[row["station"]].real, truth[row["station"]].imag
    station_runs._save("spread", record)
    got = station_runs.match("spread", run, say=say)
    check("spread: runs until it settles", len(got.steps) if got.settled else math.inf, 4)
    check("spread: the factor, relative", abs(got.best.factor / FACTOR - 1.0), 0.01)
    check("spread: the turn, degrees", abs(got.best.turn - TURN), 0.5)
    check("spread: the held-out station's misfit over the speed", got.best.held_rms / SPEED, 0.01)


def one_report(run):
    """All stations report 8 m/s from 240 degrees at 10 m: the spread start against the run of that one wind."""
    z0 = 0.03
    same = {n: towards(SPEED * math.log((h + z0) / z0) / math.log((10.0 + z0) / z0), DIRECTION)
            for n, (_, _, h) in PLACES.items()}
    done = station_runs.write(CASE, reports(same), out_dir="uniform")
    if not run(os.path.join(done.folder, done.step["folder"])):
        raise SystemExit("FAIL uniform did not run")
    got = winds_of(plotfile_of(os.path.join(done.folder, done.step["folder"])))
    plain = run.plain("single", "wind.speed=%g" % SPEED, "wind.direction=%g" % DIRECTION)
    check("uniform: the spread start against the run of one wind, over the speed",
          max(abs(got[n] - plain[n]) for n in PLACES) / SPEED, 0.01)


def main():
    argv, extra = sys.argv[1:], []
    if "--" in argv:
        n = argv.index("--")
        argv, extra = argv[:n], argv[n + 1:]
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("part", choices=("one", "fast", "spread", "uniform"))
    ap.add_argument("--steer", required=True, help="the STEER executable")
    ap.add_argument("--mpi", default="", help="the launcher run.sh puts before STEER (empty: none)")
    opts = ap.parse_args(argv)
    for name in ("one", "one_truth", "fast", "fast_truth", "spread", "spread_truth", "uniform", "single"):
        shutil.rmtree(name, ignore_errors=True)
    shutil.copyfile(os.path.join(HERE, CASE), CASE)
    write_hill("hill.asc")
    run = Runner(opts.steer, opts.mpi, extra)
    if opts.part == "one":
        known_wind(run, "one")
    elif opts.part == "fast":
        known_wind(run, "fast", "solver.mode=mass_consistent")
    elif opts.part == "spread":
        spread_wind(run)
    else:
        one_report(run)
    print("%d check(s) failed" % len(FAILED) if FAILED else "all checks passed")
    return 1 if FAILED else 0


if __name__ == "__main__":
    sys.exit(main())
