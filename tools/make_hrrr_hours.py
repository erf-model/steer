#!/usr/bin/env python3
"""Several HRRR hours over fine terrain with STEER: a first wind for every hour, then one steady run per hour, and a table of the hours.

    make_hrrr_hours.py --lat 35.87 --lon -100.90 --first "2024-02-27 18:00" --hours 6 --out day     write the hours
    make_hrrr_hours.py --lat ... --lon ... --cycle "2024-02-27 12:00" --hours 12 --out fc      one forecast, hours 1 to 12
    make_hrrr_hours.py --lat ... --first ... --hours 6 --out DIR --steer STEER --run     write them and run them
    make_hrrr_hours.py --case DIR --steer STEER --run          run what is left; --retry: also hours that failed
    make_hrrr_hours.py --case DIR --table                      print the table again

Each hour is a case of make_hrrr_case.py in its own folder (YYYYMMDD_HH, the valid time), started from that hour's HRRR.
All hours have one mesh, that of the deepest boundary layer among them, and share the terrain file. The run has two
stages. First every hour gets its mass-consistent wind (the hour's folder "fast"): HRRR's wind over the fine terrain,
changed as little as possible to conserve mass, with no solve. Then the patch of every hour is solved; where it becomes
steady, its wind takes the place of the first one. A patch that STEER does not declare steady is stopped when its
residual no longer falls; where its wind has stopped moving (at most 1 % of the columns change by more than 0.25 m/s
over its last three states, 200 iterations apart) it is "steady with care" and its wind is taken too. The table,
hours.csv, is written again after every step and has one row per hour: the verdict of the patch (pending, steady,
steady with care, not steady, aborted), its iterations, which wind the row holds (the column "wind": mass_consistent,
solve or none), that wind at 10 m against HRRR's, and the percentage of columns still moving.

Needs what make_hrrr_case.py needs. docs/walkthroughs/weather_model.rst explains the set-up and its limits.

HRRR: NOAA. Terrain: AWS Terrain Tiles (dem.sources.txt names the sources).
Exit status: 0 every hour has a wind; 1 an hour has none; 2 refused.
"""
import argparse
import importlib.util
import math
import os
import shlex
import shutil
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from steer_case.errors import CaseError  # noqa: E402

SETUP = ("lat", "lon", "first", "cycle", "hours", "out", "lead", "hrrr_dir", "grib_dir", "long_tail",
         "hold_floor", "stable_surface", "pressure_gradient", "max_iterations")


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    g = p.add_argument_group("new hours")
    g.add_argument("--lat", type=float, help="latitude of the patch's centre (degrees north)")
    g.add_argument("--lon", type=float, help="longitude (degrees east; negative in the Americas)")
    g.add_argument("--first", help='the first hour, UTC: "YYYY-MM-DD HH:00"; each hour is taken from the cycle --lead '
                                   'hours before it')
    g.add_argument("--cycle", help='in place of --first: the start of one forecast, UTC; its hours 1 to --hours')
    g.add_argument("--hours", type=int, help="number of hours: 1 to 48 with --first, 1 to 18 with --cycle")
    g.add_argument("--out", help="folder of the hours")
    g.add_argument("--lead", type=int, help="with --first: forecast hour of every hour, 1 to 18 (default 1)")
    g.add_argument("--hrrr-dir", help="HRRR cut-outs made earlier (YYYYMMDD_HH.npz, by valid time), in place of the "
                                      "download")
    g.add_argument("--grib-dir", help="keep HRRR's downloaded files here, and reuse them (default: deleted)")
    g.add_argument("--long-tail", type=float,
                   help="turb.long_tail_length (m): mixing in stable air (default 150; 0 is off)")
    g.add_argument("--hold-floor", type=float,
                   help="least height above ground (m) from which the wind and turbulence are held to HRRR's; the "
                        "hold starts at HRRR's boundary-layer height where that is higher (default 300; 0: HRRR's "
                        "height everywhere)")
    g.add_argument("--stable-surface",
                   help="the surface layer of an hour whose ground cools: temperature (HRRR's ground temperature, the "
                        "default) or heat_flux (HRRR's heat flux, as for the other hours)")
    g.add_argument("--pressure-gradient", action="store_true", default=None,
                   help="drive the patches with HRRR's pressure-gradient force in place of the buoyancy (default: off)")
    g.add_argument("--max-iterations", type=int, help="most iterations of a patch (default 4000)")
    g = p.add_argument_group("run")
    g.add_argument("--case", help="folder of hours written earlier")
    g.add_argument("--run", action="store_true", help="run what is left of the hours (every mass-consistent wind, then every solve), then print the table")
    g.add_argument("--retry", action="store_true", help="with --run: run again the hours that have no wind, were aborted, whose patch was stopped and is not steady, or whose kept patch was not compared")
    g.add_argument("--table", action="store_true", help="only print the table of the hours run so far")
    g.add_argument("--ranks", type=int, help="MPI ranks (default 4)")
    g.add_argument("--steer", help="the STEER program (default $STEER)")
    a = p.parse_args(argv)

    option = {n: "--" + n.replace("_", "-") for n in SETUP}
    given = [option[n] for n in SETUP if getattr(a, n) is not None]
    if a.case and given:
        raise CaseError(f"--case is for hours written earlier: leave out {', '.join(given)} (their settings are in "
                        "each hour's patch/inputs)")
    if a.case and not (a.run or a.table):
        raise CaseError("--case: say what to do with it, --run or --table")
    if a.table and not a.case:
        raise CaseError("--table needs hours that have been run: --case DIR")
    if a.table and a.run:
        raise CaseError("--table only prints: leave out --run (it prints the table when it ends)")
    for name in ("ranks", "steer", "retry"):
        if not a.run and getattr(a, name) not in (None, False):
            raise CaseError(f"--{name} is for --run")
    if a.hrrr_dir and a.grib_dir:
        raise CaseError("--hrrr-dir replaces the download: leave out --grib-dir")
    for name, value in (("long_tail", 150.0), ("hold_floor", 300.0), ("stable_surface", "temperature"),
                        ("pressure_gradient", False),
                        ("max_iterations", 4000), ("ranks", 4)):
        if getattr(a, name) is None:
            setattr(a, name, value)
    missing = [n for n in ("numpy", "scipy", "yaml") if importlib.util.find_spec(n) is None]
    if missing:
        raise CaseError(f"Python packages missing: {', '.join(missing)} (pip install numpy scipy pyyaml)")
    from steer_case import hrrr_hours
    if not a.case:
        needed = (("--lat", a.lat), ("--lon", a.lon), ("--hours", a.hours), ("--out", a.out))
        missing = [name for name, value in needed if value is None]
        if missing:
            raise CaseError("missing " + ", ".join(missing) + " (or give hours written earlier with --case)")
        if not 20 <= a.lat <= 55 or not -135 <= a.lon <= -60:
            raise CaseError(f"--lat {a.lat}, --lon {a.lon}: HRRR covers the contiguous United States "
                            "(20 to 55 north, -135 to -60 east; the longitude is negative)")
        if a.hrrr_dir and not os.path.isdir(a.hrrr_dir):
            raise CaseError(f"--hrrr-dir: no folder {a.hrrr_dir}")
        hrrr_hours.hours_of(a)             # refused before anything else is looked at
    for name in ("ranks", "max_iterations"):
        if getattr(a, name) < 1:
            raise CaseError(f"--{name.replace('_', '-')} = {getattr(a, name)}: must be at least 1")
    if not (math.isfinite(a.long_tail) and a.long_tail >= 0 and a.long_tail == int(a.long_tail)):
        raise CaseError(f"--long-tail = {a.long_tail}: must be a whole number of metres, 0 or more")
    if not (math.isfinite(a.hold_floor) and 0 <= a.hold_floor <= 2000 and a.hold_floor == int(a.hold_floor)):
        raise CaseError(f"--hold-floor = {a.hold_floor}: must be a whole number of metres, 0 to 2000")
    if a.stable_surface not in ("temperature", "heat_flux"):
        raise CaseError(f"--stable-surface = {a.stable_surface}: must be temperature or heat_flux")
    if a.run:
        if os.name == "nt":
            raise CaseError("--run needs Linux or macOS")
        if not shutil.which("mpiexec"):
            raise CaseError("--run needs mpiexec on the PATH")
        a.steer = a.steer or os.environ.get("STEER")
        if not a.steer:
            raise CaseError("--run needs the STEER program: --steer PATH, or $STEER")
        a.steer = os.path.abspath(a.steer)
        if not os.path.isfile(a.steer) or not os.access(a.steer, os.X_OK):
            raise CaseError(f"--steer: no program {a.steer}")

    folder = os.path.abspath(a.case) if a.case else hrrr_hours.setup(a)
    if not (a.run or a.table):
        print(f"next: STEER=/path/to/steer {shlex.quote(folder + '/run.sh')}")
        return 0
    hours = len(hrrr_hours.read(folder)["hours"])
    if a.run:
        rows = hrrr_hours.run(folder, a)
    else:
        rows = hrrr_hours.table(folder)
        for row in rows:
            print(hrrr_hours.line(row))
    print(hrrr_hours.summary(rows, hours))
    print(f"table: {os.path.join(folder, 'hours.csv')}")
    return 0 if len(rows) == hours and all(r["wind"] != hrrr_hours.NONE for r in rows) else 1


if __name__ == "__main__":
    try:
        sys.exit(main())
    except CaseError as error:
        print(f"make_hrrr_hours: {error}", file=sys.stderr)
        sys.exit(2)
