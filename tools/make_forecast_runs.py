#!/usr/bin/env python3
"""One STEER run for each hour of a weather forecast, and one .atm file of the runs.

    tools/make_forecast_runs.py write CASE.yaml --model hrrr --cycle 2026-08-14T12 --hours 6 18
    ./CASE_hrrr_20260814T12Z/run.sh
    tools/make_forecast_runs.py collect CASE_hrrr_20260814T12Z --utc-offset -6 --grids fire --height 6.096 --speed-units mph

write reads the model's 10 m wind (HRRR, RAP, the NAM nest, GFS, NBM: downloaded; wrf: your own wrfout files) and writes one
case folder per hour, whose run starts from that wind as it varies over the domain (wind.speed_grid of make_steer_case.py).
CASE.yaml is a case description of make_steer_case.py, placed by domain.center_lat_lon; its wind.speed, wind.direction,
wind.directions and wind.direction_north are not used.

collect reads the finished runs, prints how far each is from the model's wind at 10 m, multiplies each hour's wind by the one
factor that brings it closest to the model's (--no-scale: as the run gave it), and writes the grids and the .atm.

make_steer_library.py forecast gives the same files from a wind library with no new runs, one regional wind per hour.
docs/case_setup.rst compares the two.

Exit status: 0 done; 2 refused (the message names the option, the key or the hour). A case or a wind that is refused writes
nothing.
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from steer_library import LibraryError, forecast, grids, hourly, hours, localtime  # noqa: E402


def _parser():
    ap = argparse.ArgumentParser(prog="make_forecast_runs.py", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="command", required=True)
    w = sub.add_parser("write", help="write one case folder per forecast hour")
    w.add_argument("case_file", help="the YAML case description (make_steer_case.py)")
    hours.add_request(w)
    w.add_argument("--out", metavar="DIR", help="the folder of the runs (default <case>_<model>_<cycle> in "
                                                "case.output_dir)")
    w.add_argument("--set", action="append", default=[], metavar="section.key=value", dest="assignments",
                   help="any key of the case description; repeatable")
    w.add_argument("--overwrite", action="store_true", help="write into a folder that is not empty")
    w.add_argument("--skip-refused", action="store_true", help="leave out the hours whose wind is refused (default: "
                                                               "refuse all)")
    c = sub.add_parser("collect", help="the grids and one .atm of the runs")
    c.add_argument("folder", help="the folder write made")
    hours.add_outputs(c, "m above the ground, in the runs' layers")
    c.add_argument("--no-scale", action="store_true", help="the wind as the runs gave it (default: each hour times the one "
                                                           "factor that brings it closest to the model's 10 m wind)")
    c.add_argument("--skip-refused", action="store_true", help="leave out the hours that are not finished, not steady or "
                                                               "without a factor (default: refuse all)")
    return ap


def _write(a):
    if a.out is not None and not a.out.strip():
        raise LibraryError("--out: empty")
    request = hours.check_request(a)
    print("write: %s, start %s UTC: reading %d hour%s" % (request.title, request.cycle.strftime(forecast.TIME),
                                                         len(request.leads), "s" * (len(request.leads) > 1)), flush=True)
    done = hourly.write(a.case_file, request, a.out, a.assignments, a.overwrite, a.skip_refused)
    for note in done.notes:
        print("write: note: %s" % note)
    for e in done.hours:
        print("%s  %s UTC" % (e["folder"], e["valid_utc"]))
        for note in e["notes"]:
            print("    %s" % note)
    for e in done.skipped:
        print("write: hour %g (%s UTC) left out: %s" % (e["forecast_hour"], e["valid_utc"], e["why"]))
    print("wrote %d case folders in %s; run them with %s" % (len(done.hours), done.folder,
                                                            os.path.join(done.folder, "run.sh")))
    return 0


def _g(x):
    return ("%g" % x).replace(".", "p")


def _collect(a):
    hours.check_outputs(a)
    got = hourly.collect(a.folder, a.height, a.skip_refused, not a.no_scale)
    if a.grids:
        localtime.check([h.valid for h in got.hours], a.zone)
    record = got.index
    print("collect: %s, start %s UTC. 10 m winds in m/s, degrees from grid north: the model's mean speed over its points, "
          "the speed\nand direction of its mean wind, the same of the run over the points' cells, and the rms misfit; %s"
          % (record["title"], record["cycle_utc"],
             "not scaled (--no-scale)" if a.no_scale else
             "then the factor\non the hour's wind that makes the misfit least, and that misfit"))
    print("%-16s %6s %-8s %5s %6s | %6s %6s %5s | %6s %5s %6s"
          % ("local time", "hour", "run", "iter", "points", "model", "vector", "from", "run", "from", "misfit")
          + ("" if a.no_scale else " | %6s %6s" % ("factor", "scaled")))
    for h in got.hours:
        print("%-16s %6.4g %-8s %5d %6d | %6.2f %6.2f %5.1f | %6.2f %5.1f %6.2f"
              % tuple([localtime.local(h.valid, a.zone).strftime(forecast.TIME), h.lead, h.status, h.iterations] + h.row[:7])
              + ("" if a.no_scale else " | %6.3f %6.2f" % tuple(h.row[7:])))
    if min(h.row[0] for h in got.hours) == 1:
        print("collect: note: fewer than %d of the model's points are in the domain: the model's wind at the centre is "
              "compared%s" % (forecast.FEW, "" if a.no_scale else
                              ", and the factor is fitted to that one wind: the scaled misfit shows the direction only"))
    for h in got.hours:
        if not 1.0 / hourly.FAR <= h.row[-2] <= hourly.FAR:
            print("collect: note: %s: a factor of %.3g: the run is far from the model's wind; look at it before you use the hour"
                  % (h.label, h.row[-2]))
    for e, why in got.skipped:
        print("collect: %s left out: %s" % (e["folder"], why))
    for e in record["left_out"]:
        print("collect: hour %g (%s UTC) was left out when the runs were written" % (e["forecast_hour"], e["valid_utc"]))
    if a.grids:
        prefix = a.prefix or "%s_%s_%sm_agl%s" % (record["case"], record["tag"], _g(a.height),
                                                    "_unscaled" * a.no_scale)
        files, geo, note = hourly.export(got, a.grids, prefix, a.speed_units, a.height, a.zone, a.prj, a.cloud_cover)
        print("atm: %d lines, %s; corner and .prj from %s%s%s" % (len(got.hours), "the runs' wind as it is" if a.no_scale else
                                                                 "each hour's wind times its factor", geo.source,
                                                             "; .prj copied from %s" % a.prj if a.prj else "",
                                                             "; " + note if note else ""))
        for f in files:
            print("wrote %s" % f)
    if a.report:
        for f in grids.write_csv(a.report, hourly.COLUMNS, hourly.table(got.hours, a.zone)):
            print("wrote %s" % f)
    return 0


def main(argv=None):
    a = _parser().parse_args(argv)
    try:
        return _write(a) if a.command == "write" else _collect(a)
    except (LibraryError, OSError) as err:
        for line in str(err).split("\n"):
            print("make_forecast_runs.py %s: %s" % (a.command, line), file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
