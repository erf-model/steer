#!/usr/bin/env python3
"""A STEER run started from weather stations, and its driving wind matched to them.

    tools/make_station_run.py write CASE.yaml --stations stations.csv --station-time 2026-08-14T21:00
    tools/make_station_run.py match CASE_stations
    tools/make_station_run.py compare CASE_stations --report stations_out.csv

write brings the stations' winds to wind.height with the case's profile and writes one case folder, CASE_stations/step_00,
that starts from them: spread over the domain by their distance (--drive spread, through wind.speed_grid), or as one wind,
their mean (--drive one). CASE.yaml is a case description of make_steer_case.py; its wind.speed and wind.direction are not
used. The station file is that of make_steer_library.py fit.

match runs that case, then turns the driving wind and changes its strength, the same way everywhere, until the solved wind is
as close to the stations as those two numbers can bring it. Each step is a full solve; a step that is finished is not run
again. compare prints the misfit at every station and runs nothing. --hold-out keeps stations out of the start and of the
matching: only those test the result.

make_steer_library.py fit finds one wind from a library, with no new runs. docs/case_setup.rst compares the two.

Exit status: 0 done; 1 the driving wind has not settled within --max-runs, or with --no-run a step waits for its run;
2 refused (the message names the option, the key or the step).
"""
import argparse
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import yaml  # noqa: E402

from steer_library import LibraryError, atm, grids, hours, station_runs, stations  # noqa: E402


def _parser():
    ap = argparse.ArgumentParser(prog="make_station_run.py", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="command", required=True)
    w = sub.add_parser("write", help="write the case that starts from the stations")
    w.add_argument("case_file", help="the YAML case description (make_steer_case.py)")
    w.add_argument("--stations", required=True, metavar="FILE.csv",
                   help="station reports: columns station, height, speed, direction, lat and lon (or x and y) and optionally "
                        "time")
    w.add_argument("--station-time", metavar="YYYY-MM-DDTHH:MM", help="the time to take the reports at, on the file's clock")
    w.add_argument("--max-gap", type=float, metavar="MIN",
                   help="longest time between the two reports interpolated (above 0, at most %g; default %g); only with "
                        "--station-time" % (stations.MAX_GAP_LIMIT, stations.MAX_GAP))
    w.add_argument("--station-units", choices=list(stations.UNITS), default="mps", help="of the file's speeds (default mps)")
    w.add_argument("--drive", choices=station_runs.DRIVES, default="spread",
                   help="spread: the stations' winds spread over the domain; one: their mean, one wind (default spread)")
    w.add_argument("--distance-power", type=float, metavar="P",
                   help="the weights of --drive spread are 1 / distance^P (above 0, at most %g; default %g)"
                        % (station_runs.MAX_POWER, station_runs.POWER))
    w.add_argument("--hold-out", nargs="+", default=[], metavar="NAME", help="stations only compared, not used")
    w.add_argument("--out", metavar="DIR", help="the folder of the runs (default <case>_stations in case.output_dir)")
    w.add_argument("--set", action="append", default=[], metavar="section.key=value", dest="assignments",
                   help="any key of the case description; repeatable")
    w.add_argument("--overwrite", action="store_true", help="write into a folder that is not empty")
    m = sub.add_parser("match", help="run it, and change the driving wind until it is closest to the stations")
    c = sub.add_parser("compare", help="the finished runs against the stations, with no new run")
    for p in (m, c):
        p.add_argument("folder", help="the folder write made")
        p.add_argument("--report", metavar="FILE.csv", help="write the station table to this CSV")
    m.add_argument("--max-runs", type=int, default=station_runs.MAX_RUNS, metavar="N",
                   help="the most runs, those already made among them (1 to %d; default %d)"
                        % (station_runs.MAX_RUNS_LIMIT, station_runs.MAX_RUNS))
    m.add_argument("--no-run", action="store_true", help="only write the next step; you run its run.sh, then match again")
    return ap


def _write(a):
    if a.out is not None and not a.out.strip():
        raise LibraryError("--out: empty")
    if a.max_gap is not None and a.station_time is None:
        raise LibraryError("--max-gap: only used with --station-time")
    if a.distance_power is not None and a.drive != "spread":
        raise LibraryError("--distance-power: only used with --drive spread")
    when = None if a.station_time is None else atm.parse_time(a.station_time, "--station-time")
    done = station_runs.write(a.case_file, stations.read_stations(a.stations, a.station_units), when,
                              stations.MAX_GAP if a.max_gap is None else a.max_gap, a.out, a.drive,
                              station_runs.POWER if a.distance_power is None else a.distance_power, a.hold_out,
                              a.assignments, a.overwrite)
    for name, why in done.left_out:
        print("write: station %s left out: %s" % (name, why))
    for note in done.notes:
        print("write: note: %s" % note)
    if a.drive == "one":
        print("write: the stations' mean wind: %.4g m/s from %.2f degrees" % (done.step["speed"], done.step["direction"]))
    print("wrote %s; run it with 'make_station_run.py match %s', or once, unmatched, with %s"
          % (os.path.join(done.folder, done.step["folder"]), done.folder,
             os.path.join(done.folder, done.step["folder"], "run.sh")))
    return 0


def _solve(case_dir, runs):
    """The steps of a case, as make_steer_case.py --run runs them."""
    from steer_window import console, runplan
    with open(os.path.join(case_dir, "case_resolved.yaml"), encoding="utf-8") as fh:
        options = yaml.safe_load(fh)["run"]
    steer = runplan.find_steer(options["executable"], case_dir)
    if steer is None:
        raise LibraryError("run.executable = %s is not a file (a relative path starts at %s) or on PATH; give it with "
                           "write --set run.executable=/path/to/steer" % (options["executable"], case_dir))
    return console.run(case_dir, runs, os.path.abspath(steer), options["ranks"], options["mpi_launcher"], options["resume"],
                       lambda text: print("  " + text, flush=True))


def _line(step, record):
    held = "" if math.isnan(step.held_rms) else "; held out %.3f" % step.held_rms
    print("%s: %s; rms misfit %.3f m/s%s" % (step.folder, station_runs.driving_wind(record, step), step.rms, held), flush=True)


def _print(got, report):
    record, best = got.record, got.best
    rows = station_runs.table(record, best)
    width = max([7] + [len(r[0]) for r in rows])
    print("\n%s, the closest run: winds in m/s at each station's height, degrees from grid north" % best.folder)
    print("%-*s %-8s %6s | %6s %5s | %6s %5s %6s"
          % (width, "station", "", "height", "speed", "from", "run", "from", "misfit"))
    for r in rows:
        print("%-*s %-8s %6g | %6.2f %5.1f | %6.2f %5.1f %6.2f" % ((width, r[0], r[1], r[4]) + tuple(r[5:])))
    used = sum(r[1] == "used" for r in rows)
    if used == len(rows):
        print("note: every station was used%s; keep one back with write --hold-out to test the result"
              % (": the misfit does not test the run" if used > 1 else ", and two numbers are fitted to its wind: a match says "
                 "nothing about the run"))
    if report:
        for f in grids.write_csv(report, station_runs.COLUMNS, rows):
            print("wrote %s" % f)


def _match(a):
    if a.report is not None:
        hours.check_file("--report", a.report)
    got = station_runs.match(a.folder, None if a.no_run else _solve, a.max_runs, _line)
    if got.best is not None:
        _print(got, a.report)
    if got.waiting:
        name = got.record["steps"][len(got.steps)]["folder"]
        if "not steady" in got.waiting or "diverged" in got.waiting:
            print("match: %s; write the runs again with a larger solver.max_iterations or another mesh" % got.waiting)
        else:
            print("match: %s; run %s, then match again" % (got.waiting, os.path.join(a.folder, name, "run.sh")))
        return 1
    if not got.settled:
        print("match: not settled after %d runs; the closest is given (--max-runs)" % len(got.steps))
        return 1
    print("match: settled after %d runs: the next driving wind would repeat a run already made"
          % len(got.steps))
    return 0


def _compare(a):
    if a.report is not None:
        hours.check_file("--report", a.report)
    got = station_runs.compare(a.folder)
    for step in got.steps:
        _line(step, got.record)
    _print(got, a.report)
    if got.waiting:
        print("compare: note: %s" % got.waiting)
    return 0


def main(argv=None):
    a = _parser().parse_args(argv)
    try:
        return {"write": _write, "match": _match, "compare": _compare}[a.command](a)
    except (LibraryError, OSError) as err:
        for line in str(err).split("\n"):
            print("make_station_run.py %s: %s" % (a.command, line), file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
