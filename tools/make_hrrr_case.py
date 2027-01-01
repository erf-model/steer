#!/usr/bin/env python3
"""One HRRR hour over fine terrain with STEER: set the case up, run it, compare it with HRRR.

    make_hrrr_case.py --lat 35.87 --lon -100.90 --valid "2024-02-27 21:00" --out plains          write the case
    make_hrrr_case.py --lat ... --lon ... --valid ... --out DIR --steer STEER --run     write it and run it
    make_hrrr_case.py --case DIR --steer STEER --run            run a case, or go on with one that was stopped
    make_hrrr_case.py --case DIR --compare                      print the comparison again

Three one-way runs with the same layers:
    p0     1 km cells, 56 km wide: a mesh whose checkpoint is filled with HRRR's forecast
    p1     500 m cells, 50 km wide: the parent of the patch
    patch  125 m cells, 25 km wide: the wind solved over fine terrain
The patch takes from HRRR its side faces and first guess, the temperature (held, with its buoyancy), u, v and the
turbulence above HRRR's boundary-layer height and no lower than --hold-floor above the ground (held, w towards
zero), the ground heat flux (in an hour whose ground cools: the ground's temperature) and the roughness length.
Below that height the wind is STEER's.

A patch that STEER does not declare steady is stopped when its residual no longer falls. Its last three states, 200
iterations apart, are compared: with at most 1 % of the columns changed by more than 0.25 m/s the patch is "steady
with care" and its wind is kept; otherwise it is not steady (patch/outcome.json holds the counts).

Needs numpy, scipy and PyYAML; herbie-data and cfgrib to download HRRR; to run, a double-precision STEER with MPI
(--steer or $STEER). docs/walkthroughs/weather_model.rst explains the set-up and its limits.

HRRR: NOAA. Terrain: AWS Terrain Tiles (dem.sources.txt in the case names the sources).
Exit status: 0 done; 2 refused, or a run failed.
"""
import argparse
import importlib.util
import json
import math
import os
import shlex
import shutil
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from steer_case.errors import CaseError  # noqa: E402

SETUP = ("lat", "lon", "valid", "out", "lead", "hrrr", "grib_dir", "long_tail", "hold_floor",
         "stable_surface", "pressure_gradient", "max_iterations")


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    g = p.add_argument_group("a new case")
    g.add_argument("--lat", type=float, help="latitude of the patch's centre (degrees north)")
    g.add_argument("--lon", type=float, help="longitude (degrees east; negative in the Americas)")
    g.add_argument("--valid", help='the hour, UTC: "YYYY-MM-DD HH:00"')
    g.add_argument("--out", help="folder of the new case")
    g.add_argument("--lead", type=int, help="forecast hour, 1 to 18 (default 1)")
    g.add_argument("--hrrr", help="an HRRR cut-out (hrrr.npz) made earlier, in place of the download")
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
                   help="drive the patch with HRRR's pressure-gradient force in place of the buoyancy (default: off)")
    g.add_argument("--max-iterations", type=int, help="most iterations of the patch (default 4000)")
    g = p.add_argument_group("run")
    g.add_argument("--case", help="folder of an existing case")
    g.add_argument("--run", action="store_true", help="run what is left of the case, then compare")
    g.add_argument("--compare", action="store_true", help="only print the comparison with HRRR")
    g.add_argument("--ranks", type=int, help="MPI ranks (default 4)")
    g.add_argument("--steer", help="the STEER program (default $STEER)")
    a = p.parse_args(argv)

    option = {n: "--" + n.replace("_", "-") for n in SETUP}
    given = [option[n] for n in SETUP if getattr(a, n) is not None]
    if a.case and given:
        raise CaseError(f"--case is for an existing case: leave out {', '.join(given)} (its settings are in "
                        "patch/inputs)")
    if a.case and not (a.run or a.compare):
        raise CaseError("--case: say what to do with it, --run or --compare")
    if a.compare and not (a.case or a.run):
        raise CaseError("--compare needs a case that has been run: --case DIR")
    if not a.run and (a.ranks is not None or a.steer):
        raise CaseError("--ranks and --steer are for --run")
    if a.hrrr and a.grib_dir:
        raise CaseError("--hrrr replaces the download: leave out --grib-dir")
    for name, value in (("lead", 1), ("long_tail", 150.0), ("hold_floor", 300.0), ("stable_surface", "temperature"),
                        ("pressure_gradient", False),
                        ("max_iterations", 4000), ("ranks", 4)):
        if getattr(a, name) is None:
            setattr(a, name, value)
    missing = [n for n in ("numpy", "scipy", "yaml") if importlib.util.find_spec(n) is None]
    if missing:
        raise CaseError(f"Python packages missing: {', '.join(missing)} (pip install numpy scipy pyyaml)")
    from steer_case import hrrr_case
    if not a.case:
        needed = (("--lat", a.lat), ("--lon", a.lon), ("--valid", a.valid), ("--out", a.out))
        missing = [name for name, value in needed if value is None]
        if missing:
            raise CaseError("missing " + ", ".join(missing) + " (or give an existing case with --case)")
        if not 20 <= a.lat <= 55 or not -135 <= a.lon <= -60:
            raise CaseError(f"--lat {a.lat}, --lon {a.lon}: HRRR covers the contiguous United States "
                            "(20 to 55 north, -135 to -60 east; the longitude is negative)")
    if not 1 <= a.lead <= 18:
        raise CaseError(f"--lead = {a.lead}: must be 1 to 18 (the analysis, 0, has almost no vertical wind)")
    if a.ranks < 1 or a.max_iterations < 1:
        raise CaseError("--ranks and --max-iterations must be at least 1")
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

    case = os.path.abspath(a.case) if a.case else hrrr_case.setup(a)
    try:
        with open(os.path.join(case, "case.json")) as f:
            info = json.load(f)
    except FileNotFoundError:
        raise CaseError(f"--case: {case} has no case.json")
    if a.run:
        hrrr_case.run(case, info, a)
    if a.run or a.compare:
        hrrr_case.compare(case, info)
    elif not a.case:
        print(f"next: STEER=/path/to/steer {shlex.quote(case + '/run.sh')}")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except CaseError as error:
        print(f"make_hrrr_case: {error}", file=sys.stderr)
        sys.exit(2)
