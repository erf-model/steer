#!/usr/bin/env python3
"""Build and query a wind library from a sweep written by make_steer_case.py (steer_library/).

    tools/make_steer_library.py build CASE_DIR [--heights 10 50] [--heights-above ground|vegetation]
        [--reference-point X Y] [--directions D ...]
    tools/make_steer_library.py query CASE_DIR --direction D --speed S --height H [--point X Y] [--out FILE.npz]

build reads each dir_<DDD>/ run of the case folder (after run.sh) and writes
CASE_DIR/wind_library/: index.json, grid.npz and one sector_<DDD>.npz per
direction. A build replaces the case's library only when every run is read.
--heights: heights above the ground (m), each at or above the first cell
centre and at or below the last in every column (default 10).
--heights-above vegetation: the heights are above the top of the vegetation,
WindNinja's convention: 1.5 roughness lengths above STEER's ground where the
vegetation acts as roughness, the trees' height where they are a canopy.
--reference-point: where the reference speed is taken, at the first height
(m, case frame: x and y from domain.center; default the domain centre).
--directions: a subset of the sweep (default all of it).

query blends the two sectors either side of --direction (degrees the wind
comes from, the sweep's inflow direction) and scales by --speed, the local
wind speed at the reference point and first height (not the inflow speed).
It prints u, v, w, the speed, the direction and k at --point (default the
reference point), and with --out writes the fields at the height to a
.npz file (u, v, w, k, x, y, ground).

A height or a speed on the command line may carry a unit: --height 20ft,
--speed 15mph (m, ft; m/s, mph, km/h, kts); without one it is m or m/s.

query and ensemble also write WindNinja-format files at the height:
--grids DIR: <prefix>_vel.asc and <prefix>_ang.asc (speed, and the direction
the wind comes from), ESRI ASCII grids with a .prj (written when the case
gave domain.center_lat_lon; --prj FILE copies a projection file instead);
--points FILE: a CSV of the values at points ('x y [name]' per line, m, case
frame) in DIR (or the current folder). --speed-units mps|mph|kph|kts for the
speed grids (default mps; the CSV stays in m/s). --prefix: the start of the
file names. --prj, --speed-units and --prefix are refused without the
options they apply to. Columns that are not square are resampled onto square
cells (an ESRI ASCII grid has one cell size); the CSV is not resampled.

--formats asc tif json shp kmz pdf picks the files of --grids (default asc): tif,
the same grids as GeoTIFF; json, the same grids as JSON; shp, <prefix>.shp,
a point shapefile of the wind with WindNinja's attributes; kmz, <prefix>.kmz, arrows for Google Earth in five
speed classes with a legend (needs domain.center_lat_lon); pdf, <prefix>.pdf, a
one-page map of the same arrows over the shaded relief. --clip P leaves
out P percent of the extent on each side (0 to below 50) and --resolution M
sets the cell size, for every format; --vector-resolution M sets that of
the shapefile and the KMZ (both above 0, 2 or more cells each way).
--kmz-max-speed S (0.05 or more, in the speed units) fixes the top of the
colour scale of the KMZ and the PDF so that runs compare.

--uv adds the wind's components to the grids, <prefix>_u and <prefix>_v (towards
the east and the north, in the speed units; for ensemble the vector mean's).
query and fit take --turbulence, which adds <prefix>_velfluct, the velocity
fluctuation sqrt(2 k / 3) in the speed units, and --turbulence-column H, which
adds <prefix>_velfluct_max, its largest value at the library's heights up to
H (one of them; a peak between two heights, or below the lowest, is not seen).

query also writes the fire-behaviour files FARSITE and FlamMap read, beside
the grids: --atm writes <prefix>.atm, the atmosphere file naming the speed and
direction grids (--time YYYY-MM-DDTHH:MM for its line, local time; without it
the line is 01 01 1200, as WindNinja writes a run with no date). An .atm file
is either mph at 20 ft (--speed-units mph, --height 6.096) or km/h at 10 m
(--speed-units kph, --height 10); any other pair is refused. --cloud-cover P
(percent, 0 to 100) writes <prefix>_cld.asc, one value over the cells, and
with --atm the earlier form of the file (WINDS_AND_CLOUDS, three grids per
line). Without it the file is the current form (WINDS, two grids per line).

Latitude, longitude and true north (a case placed by domain.center_lat_lon):
--point-coordinates lat_lon reads --reference-point, --point and the lines of
--points as latitude longitude (degrees, WGS 84), and adds the two columns to
the CSV. --direction-north true takes the directions given (--direction,
--directions, --members, --schedule) from true north: they are turned to grid
north by the angle between the two at domain.center_lat_lon. --output-north
true writes directions from true north (the printed one, _ang, the
shapefile's dir and the CSV), each turned at its own place.
--grid-coordinates geographic writes the asc, tif and json grids in latitude and
longitude (EPSG:4326), <prefix>_vel-4326.asc and so on, with directions from
true north. All default to the case frame and grid north; the KMZ is always in
latitude and longitude, from true north.

    tools/make_steer_library.py atm CASE_DIR --height H --schedule FILE --grids DIR --speed-units mph|kph
        [--direction-north grid|true] [--cloud-cover P] [--prefix TEXT] [--prj FILE]

atm writes one atmosphere file for a schedule of winds: FILE has one line per
time, 'YYYY-MM-DDTHH:MM direction speed [cloud]' (local time, increasing;
degrees the wind comes from; m/s at the reference point and first height;
percent). It writes <prefix>.atm and for each line <prefix>_<D>deg_<S>mps_vel.asc
and _ang.asc; a wind that comes back is written once. A cloud cover comes from
the lines or from --cloud-cover, not both; each cover gets one grid,
<prefix>_<P>pct_cld.asc.

    tools/make_steer_library.py ensemble CASE_DIR --height H (--members FILE | --directions D ... --speeds S ...)
        [--direction-weights W ...] [--speed-weights W ...] [--percentiles 10 50 90] [--thresholds T ...]
        [--grids DIR] [--points FILE] [--out FILE.npz]

ensemble takes the wind of every member (a direction, a speed at the
reference point and first height, a weight) from the library, with no new
runs, and gives per column the mean speed, its standard deviation, the vector
mean and its direction, weighted percentiles of the speed, the probability
of a speed above each threshold and the probability of a reversal (a local
wind against the member's inflow direction). Members come from --members
(lines 'direction speed [weight]') or from every --directions with every
--speeds, weighted by the product of --direction-weights and --speed-weights
(uniform when left out). The weights are divided by their sum. --grids
writes <prefix>_vel.asc (mean speed) and <prefix>_ang.asc (direction of the
vector mean) and one grid per other statistic (<prefix>_<name>.asc: std_speed,
p<P>, pexceed_<T>, preversal; the vector mean's components are in --out and
the CSV, and with --uv in grids; --out keeps the case frame and grid north).

    tools/make_steer_library.py fit CASE_DIR --stations FILE.csv [--station-time YYYY-MM-DDTHH:MM] [--max-gap MIN]
        [--station-units mps|mph|kph|kts] [--report FILE.csv] [--station-kml FILE.kml] [--height H] [query's output options]

fit finds the one direction and speed whose wind is closest to weather
stations (least squares on u and v; no new runs), prints the misfit at each
station and the wind there from a fit to the other sites, then gives that
wind as query does, with query's options. FILE.csv has the columns station,
height (m, one the library holds, measured as its are), speed, direction (degrees
from true north), lat and lon (or x and y, m, case frame) and optionally time.
--station-time interpolates the reports to a time on the file's own clock,
between reports at most --max-gap minutes apart (default 120). --report writes
the station table to a CSV, --station-kml the stations with both winds to a KML
for Google Earth. --height is the height of the output (default the
library's first). A library run with a temperature that acts on the flow is
refused: the fit scales the wind with the speed.

    tools/make_steer_library.py forecast CASE_DIR --model hrrr|rap|nam|gfs|nbm --cycle YYYY-MM-DDTHH
        --hours FIRST [LAST [STEP]] (--utc-offset H | --time-zone NAME) [--report FILE.csv] [--schedule FILE] [--grib-dir DIR]
        [--grids DIR --height H --speed-units mph|kph [--cloud-cover P] [--prefix TEXT] [--prj FILE]]
    tools/make_steer_library.py forecast CASE_DIR --model wrf --wrf-files FILE ... [--hours ...] --utc-offset H ...

forecast downloads a weather model's 10 m wind for a range of forecast hours,
finds for each hour the direction and speed of the library closest to it (no
new runs) and prints them with the misfit. The model's wind at a point is
compared with the library's mean over the model's grid cell. --cycle is the
start of the forecast in UTC, --utc-offset the hours from UTC to local time
(-7 for MST; one value for the whole forecast); --time-zone America/Denver
takes the region's clock instead, with its summer and winter time. --grids writes one .atm for
the hours and its grids, as atm does; --schedule writes the winds as the file
that atm --schedule reads; --report the printed table as a CSV. The download
needs herbie-data and eccodes; --grib-dir keeps the files, and an hour whose
file is there needs no download. The library must hold 10 m, be neutral and
stand on the map (domain.center_lat_lon). With --model wrf the hours are the
output times of your own wrfout files, all of them without --hours (needs
netCDF4). make_forecast_runs.py makes one run per hour instead.

Exit status: 0 done; 2 refused (the message names the option or the run).
"""
import argparse
import datetime
import math
import os
import sys

import numpy as np
import yaml

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from steer_case import quantity  # noqa: E402
from steer_case.wind import from_grid_north, meteorological_from_towards  # noqa: E402
from steer_library import Library, LibraryError, atm, build, ensemble, forecast, geographic, grids, hours, localtime, station_kml, stations, turbulence  # noqa: E402
from steer_library.index import FOLDER  # noqa: E402
from steer_library.sample import SampleError, at_point  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="command", required=True)
    b = sub.add_parser("build", help="write CASE_DIR/wind_library/ from the sweep's runs")
    b.add_argument("case_dir")
    b.add_argument("--heights", type=quantity.length, nargs="+", default=[10.0], metavar="H",
                   help="heights above the ground (or as --heights-above says), m (default 10)")
    b.add_argument("--heights-above", choices=("ground", "vegetation"), default="ground",
                   help="what the heights are measured from: the ground (default), or the top of the vegetation, "
                        "WindNinja's convention: 1.5 roughness lengths above STEER's ground, or a canopy's height")
    b.add_argument("--reference-point", type=float, nargs=2, metavar=("X", "Y"),
                   help="where the reference speed is taken, m, case frame: from domain.center "
                        "(default the domain centre)")
    b.add_argument("--directions", type=float, nargs="+", metavar="D",
                   help="a subset of the sweep's directions, as the case gives them")
    _point_option(b, "--reference-point")
    b.add_argument("--quiet", action="store_true", help="print nothing when the build succeeds")
    q = sub.add_parser("query", help="the wind for a direction and speed at a stored height")
    q.add_argument("case_dir", help="the case folder (or its wind_library/ folder)")
    q.add_argument("--direction", type=float, required=True, help="degrees the wind comes from, clockwise from north")
    _north_option(q, "--direction")
    q.add_argument("--speed", type=quantity.speed, required=True,
                   help="m/s at the reference point and first height (the local speed there, not the inflow speed)")
    q.add_argument("--height", type=quantity.length, required=True, help="m, one of the library's heights (above the ground, or the vegetation if built so)")
    q.add_argument("--point", type=float, nargs=2, metavar=("X", "Y"),
                   help="m, case frame: from domain.center (default the reference point)")
    q.add_argument("--out", help="write the fields at the height to this .npz file")
    _query_output_options(q)
    _point_option(q, "--point and --points")
    f = sub.add_parser("fit", help="the direction and speed closest to weather stations, and its wind")
    f.add_argument("case_dir", help="the case folder (or its wind_library/ folder)")
    f.add_argument("--stations", required=True, metavar="FILE.csv",
                   help="station reports: columns station, height, speed, direction, lat and lon (or x and y) and "
                        "optionally time")
    f.add_argument("--station-time", metavar="YYYY-MM-DDTHH:MM",
                   help="the time to fit, on the clock of the file's time column (needed when it has one)")
    f.add_argument("--max-gap", type=float, metavar="MIN",
                   help="the longest time between the two reports interpolated, minutes, above 0 to %g (default %g); "
                        "only with --station-time" % (stations.MAX_GAP_LIMIT, stations.MAX_GAP))
    f.add_argument("--station-units", choices=list(stations.UNITS), default="mps",
                   help="units of the file's speeds (default mps)")
    f.add_argument("--report", metavar="FILE.csv", help="write the station table to this CSV (m/s, degrees from "
                                                        "grid north)")
    f.add_argument("--station-kml", metavar="FILE.kml",
                   help="write the stations to this KML for Google Earth, each with its measured and fitted wind (in "
                        "--station-units, degrees from true north; needs domain.center_lat_lon)")
    f.add_argument("--height", type=quantity.length,
                   help="height of the output, m, one of the library's (default its first)")
    f.add_argument("--point", type=float, nargs=2, metavar=("X", "Y"),
                   help="m, case frame: from domain.center (default the reference point)")
    f.add_argument("--out", help="write the fields at the height to this .npz file")
    _query_output_options(f)
    _point_option(f, "--point and --points")
    t = sub.add_parser("atm", help="one FARSITE/FlamMap atmosphere file for a schedule of winds")
    t.add_argument("case_dir", help="the case folder (or its wind_library/ folder)")
    t.add_argument("--height", type=quantity.length, required=True,
                   help="m, one of the library's heights: 6.096 (20 ft) with mph, 10 with kph")
    t.add_argument("--schedule", required=True, metavar="FILE",
                   help="one line per time: 'YYYY-MM-DDTHH:MM direction speed [cloud]'")
    _north_option(t, "the schedule's directions")
    t.add_argument("--grids", required=True, metavar="DIR", help="the folder of the .atm and its grids")
    t.add_argument("--speed-units", required=True, choices=list(atm.UNITS), help="mph (ENGLISH) or kph (METRIC)")
    t.add_argument("--prefix", help="the start of the file names (default <case>_<H>m_agl, _veg for heights above the vegetation)")
    t.add_argument("--prj", metavar="FILE", help="copy this projection file beside each grid")
    _cloud_option(t)
    c = sub.add_parser("forecast", help="one .atm for a weather model's forecast hours")
    c.add_argument("case_dir", help="the case folder (or its wind_library/ folder)")
    hours.add_request(c)
    c.add_argument("--schedule", metavar="FILE", help="write the winds as the file that atm --schedule reads")
    hours.add_outputs(c, "m, one of the library's heights")
    e = sub.add_parser("ensemble", help="statistics over a distribution of directions and speeds")
    e.add_argument("case_dir", help="the case folder (or its wind_library/ folder)")
    e.add_argument("--height", type=quantity.length, required=True, help="m, one of the library's heights (above the ground, or the vegetation if built so)")
    e.add_argument("--members", help="file of members, 'direction speed [weight]' per line")
    e.add_argument("--directions", type=float, nargs="+", metavar="D", help="degrees the wind comes from")
    _north_option(e, "--directions and the directions of --members")
    e.add_argument("--direction-weights", type=float, nargs="+", metavar="W", help="one per direction (default equal)")
    e.add_argument("--speeds", type=quantity.speed, nargs="+", metavar="S",
                   help="m/s at the reference point and first height")
    e.add_argument("--speed-weights", type=float, nargs="+", metavar="W", help="one per speed (default equal)")
    e.add_argument("--percentiles", type=float, nargs="*", default=[10.0, 50.0, 90.0], metavar="P",
                   help="weighted percentiles of the speed, each in (0, 100] (default 10 50 90)")
    e.add_argument("--thresholds", type=quantity.speed, nargs="*", default=[], metavar="T",
                   help="m/s: the probability of a speed above each (default none)")
    e.add_argument("--out", help="write the statistics at the height to this .npz file")
    _output_options(e)
    _point_option(e, "--points")
    a = ap.parse_args(argv)
    try:
        if a.command == "build":
            if a.point_coordinates == "lat_lon":
                if a.reference_point is None:
                    raise LibraryError("--point-coordinates: only used with --reference-point")
                a.reference_point = geographic.to_case(grids.case_georeference(a.case_dir), [("", *a.reference_point)],
                                                       "--reference-point")[0][1:]
            index = build(a.case_dir, a.heights, a.reference_point, a.directions, quiet=a.quiet,
                          above=a.heights_above)
            if not a.quiet:
                if a.heights_above == "vegetation":
                    print("library: %.3g %% of the columns stand under trees that are a canopy"
                          % (100.0 * index["sectors"][0]["canopy_share"]))
                print("library: wrote %s (%d sectors, heights %s m%s)"
                      % (os.path.join(a.case_dir, FOLDER), len(index["sectors"]),
                         ", ".join("%g" % h for h in index["heights"]),
                         " above the vegetation" if a.heights_above == "vegetation" else ""))
            return 0
        _check_output_options(a)
        lib = Library(a.case_dir)
        a.turn, a.height_tag = 0.0, lib.height_tag
        if getattr(a, "direction_north", "grid") == "true":
            a.turn = geographic.library_turn(grids.georeference(lib), "--direction-north true")
            print("directions given from true north, less %.4g degrees to grid north" % a.turn)
        elif hasattr(a, "direction_north") and _case_from_true_north(lib):
            print("note: the case gives its directions from true north (wind.direction_north); those given here are from "
                  "grid north (--direction-north true takes them from true north)")
        if a.command == "ensemble":
            return _ensemble(lib, a)
        if a.command == "atm":
            return _atm(lib, a)
        if a.command == "fit":
            return _fit(lib, a)
        if a.command == "forecast":
            return _forecast(lib, a)
        return _query(lib, a)
    except (LibraryError, SampleError, OSError) as err:
        print("make_steer_library.py: %s" % err, file=sys.stderr)
        return 2


def _query(lib, a):
    """The wind for a.direction and a.speed at a.height: printed, and written as the options say."""
    if a.atm or a.cloud_cover is not None:
        atm.check_names(a.prefix or _query_prefix(a, _case_name(lib)))
    direction = from_grid_north(a.direction, a.turn)
    if getattr(a, "point_coordinates", "case") == "lat_lon" and a.point:
        a.point = geographic.to_case(grids.georeference(lib), [("", *a.point)], "--point")[0][1:]
    w = lib.wind(direction, a.speed, a.height)
    fields, extra = dict(speed=np.hypot(w["u"], w["v"]), u=w["u"], v=w["v"]), ()
    if a.turbulence or a.turbulence_column is not None:
        more = turbulence.fields(lib, direction, a.speed, a.height, a.turbulence_column)
        if not a.turbulence:
            del more["velfluct"]
        fields.update(more)
        extra = tuple(more)
    prepared = _prepare_outputs(lib, a, lambda pts: ensemble.wind_at_points(lib, direction, a.speed,
                                                                             a.height, pts),
                                fields, ("speed", "u", "v"))
    x, y = a.point if a.point else lib.index["reference_point"]
    vals = {f: float(at_point(lib.x, lib.y, w[f], x, y, "--point")) for f in ("u", "v", "w", "k")}
    sp = math.hypot(vals["u"], vals["v"])
    frm = meteorological_from_towards(math.degrees(math.atan2(vals["v"], vals["u"])))
    north = ""
    if a.output_north == "true":
        geo = grids.georeference(lib)
        geographic.library_turn(geo, "--output-north true")
        frm, north = float(geographic.turned(frm, geographic.turn_at(geo, x, y))), " (true north)"
    print("blend: " + ", ".join("%g degrees x %.6g" % dw for dw in w["weights"]))
    print("at (%g, %g) m, %g m above the %s: u %.6g  v %.6g  w %.6g m/s; speed %.6g m/s from %.4f degrees%s; "
          "k %.6g m^2/s^2" % (x, y, a.height, lib.above, vals["u"], vals["v"], vals["w"], sp, frm, north, vals["k"]))
    if a.out:
        out = a.out if a.out.endswith(".npz") else a.out + ".npz"   # numpy adds the suffix
        np.savez(out, **{f: w[f] for f in ("u", "v", "w", "k", "x", "y", "ground")})
        print("wrote %s" % out)
    if a.grids or a.points:
        prefix = a.prefix or _query_prefix(a, _case_name(lib))
        files = _write_outputs(lib, a, prefix, fields, ("speed", "u", "v"), extra, extra, prepared)
        if a.turbulence_column is not None:
            print("grids: %s_velfluct_max is the largest velocity fluctuation at the library's heights %s m above the "
                  "ground; a peak between them or below the lowest is not seen"
                  % (prefix, ", ".join("%g" % h for h in turbulence.column_heights(lib, a.turbulence_column))))
        if a.atm or a.cloud_cover is not None:
            for f in atm.export_one(lib, a.grids, prefix, files, a.speed_units, a.height, prepared.get("time"),
                                    a.cloud_cover, a.prj, a.atm):
                print("wrote %s" % f)
    return 0


def _fit(lib, a):
    """The fit to the stations, then its wind through _query."""
    if a.max_gap is not None and a.station_time is None:
        raise LibraryError("--max-gap: only used with --station-time")
    if a.height is None:
        a.height = lib.heights[0]
    if a.atm:
        atm.units_keyword(a.speed_units, a.height)
    lib.level(a.height)
    if a.station_kml is not None:
        station_kml.check(grids.georeference(lib))
    if a.turbulence_column is not None:
        turbulence.column_heights(lib, a.turbulence_column)       # refused before the fit, not after it
    note = stations.check_case(lib)
    when = None if a.station_time is None else atm.parse_time(a.station_time, "--station-time")
    reports = stations.read_stations(a.stations, a.station_units)
    winds, left_out = stations.at_time(reports, when, stations.MAX_GAP if a.max_gap is None else a.max_gap)
    placed, outside, turned = stations.place(lib, winds)
    for name, why in left_out + outside:
        print("fit: station %s left out: %s" % (name, why))
    unit = stations.Winds(lib, placed)
    best = stations.fit(lib, placed, unit)
    held = stations.leave_one_out(lib, placed, unit)
    rows = stations.table(placed, best, held)
    if note:
        print("fit: note: %s" % note)
    skipped = ["%g" % s["direction"] for s in lib.sectors if not s["converged"]]
    if skipped:
        print("fit: sectors not used, as they did not reach STEER's steady verdict: %s degrees" % ", ".join(skipped))
    print("fit: %s" % turned)
    print("fit: speeds in m/s, directions in degrees from grid north; 'left out' is a fit to the other sites")
    print("%-16s %8s %7s %6s | %7s %6s %7s | %8s %6s %7s"
          % ("station", "height", "speed", "from", "fit", "from", "misfit", "left out", "from", "misfit"))
    for r in rows:
        print("%-16s %8g %7.2f %6.1f | %7.2f %6.1f %7.2f | %8.2f %6.1f %7.2f" % tuple([r[0]] + r[3:]))
    print("fit: %d stations; wind from %.4f degrees, %.6g m/s at the reference point (%g, %g) m and %g m above the "
          "%s; rms misfit %.4g m/s"
          % ((len(placed), best.direction, best.speed) + tuple(lib.index["reference_point"])
             + (lib.heights[0], lib.above, best.rms)))
    speeds = [s["reference_speed"] for s in lib.sectors if s["converged"]]
    print("fit: the library's runs had %.4g to %.4g m/s there" % (min(speeds), max(speeds)))
    print("fit: directions whose rms misfit is within %g m/s of it: %s degrees"
          % (stations.CLOSE, ", ".join("%.4g to %.4g" % r
                                       for r in stations.direction_ranges(lib, placed, best, unit))))
    if stations.at_edge(unit, best):
        print("fit: note: %g degrees is at the edge of the directions the library can give; the wind may come from "
              "one it does not hold" % best.direction)
    if held is None:
        print("fit: the stations stand on one site: the misfit does not test the fit")
    else:
        apart = [r[-1] for r in rows if math.isfinite(r[-1])]
        if apart:
            print("fit: rms misfit at sites left out of the fit: %.4g m/s (%d of %d)"
                  % (math.sqrt(sum(m * m for m in apart) / len(apart)), len(apart), len(rows)))
    a.direction, a.speed = best.direction, best.speed
    status = _query(lib, a)
    if a.report:
        for f in stations.write_report(a.report, rows):
            print("wrote %s" % f)
    if a.station_kml:
        title = "%s: stations%s" % (_case_name(lib), "" if when is None else " at %s" % when.strftime(atm.TIME_FORMAT))
        for f in station_kml.write(a.station_kml, placed, best, grids.georeference(lib), a.station_units, title, lib.above):
            print("wrote %s" % f)
    return status


def _query_output_options(p):
    _output_options(p)
    p.add_argument("--turbulence", action="store_true",
                   help="also write <prefix>_velfluct among the grids: the velocity fluctuation sqrt(2 k / 3), in the speed "
                        "units")
    p.add_argument("--turbulence-column", type=quantity.length, metavar="H",
                   help="also write <prefix>_velfluct_max among the grids: the largest velocity fluctuation at the library's "
                        "heights up to H, m above the ground, one of them")
    p.add_argument("--atm", action="store_true",
                   help="write <prefix>.atm, the FARSITE/FlamMap atmosphere file, beside the grids (with --grids; "
                        "--speed-units mph at --height 6.096, or kph at --height 10)")
    p.add_argument("--time", metavar="YYYY-MM-DDTHH:MM",
                   help="the local time of the .atm line (default the line 01 01 1200)")
    _cloud_option(p)


def _output_options(p):
    p.add_argument("--grids", metavar="DIR", help="write WindNinja-format ESRI ASCII grids (and .prj) to DIR")
    p.add_argument("--points", metavar="FILE", help="write a CSV of the values at the points of FILE "
                                                    "('x y [name]' per line, m, case frame)")
    p.add_argument("--prefix", help="the start of the output file names (default from the case and the options)")
    p.add_argument("--speed-units", choices=list(grids.SPEED_UNITS), default="mps",
                   help="units of the speed grids: mps, mph, kph or kts (default mps; the CSV is in m/s)")
    p.add_argument("--formats", nargs="+", choices=list(grids.FORMATS), default=["asc"], metavar="F",
                   help="the files of --grids, one or more of: asc (ESRI ASCII grids, the default), tif (the "
                        "same grids as GeoTIFF), json (the same grids as JSON), shp (a point shapefile of the wind), "
                        "kmz (arrows for Google Earth), pdf (a one-page map: arrows over shaded relief)")
    p.add_argument("--uv", action="store_true",
                   help="also write <prefix>_u and <prefix>_v among the grids: the wind's components towards the east and "
                        "the north, in the speed units (ensemble: of the vector mean)")
    p.add_argument("--resolution", type=float, metavar="M",
                   help="the cell size of the files of --grids in m, above 0 (default the library's columns)")
    p.add_argument("--vector-resolution", type=float, metavar="M",
                   help="the cell size of the shapefile, the KMZ and the PDF in m, above 0; only with --formats shp, "
                        "kmz or pdf (default that of the grids; about 45 arrows along the longer side of a PDF)")
    p.add_argument("--clip", type=float, default=0.0, metavar="P",
                   help="percent of the extent left out on each side of the files of --grids, 0 to below 50 "
                        "(default 0)")
    p.add_argument("--kmz-max-speed", type=float, metavar="S",
                   help="the top of the colour scale of the KMZ and the PDF, in the speed units, 0.05 or more (default the largest "
                        "speed of the field); give one value to compare runs")
    p.add_argument("--output-north", choices=list(grids.NORTHS),
                   help="the north the directions written and printed are measured from: grid (the default) or true "
                        "(needs domain.center_lat_lon), and the grids of --uv with them; the KMZ and "
                        "geographic grids are always from true north")
    p.add_argument("--grid-coordinates", choices=list(grids.COORDINATES), default="projected",
                   help="projected (the default) or geographic: the asc, tif and json grids in latitude and longitude, "
                        "EPSG:4326, named -4326 (needs domain.center_lat_lon)")
    p.add_argument("--prj", metavar="FILE", help="copy this projection file beside each grid (in place of the "
                                                 "WGS 84 / UTM one written for a centre given in latitude and "
                                                 "longitude)")


def _point_option(p, names):
    p.add_argument("--point-coordinates", choices=("case", "lat_lon"), default="case",
                   help="how %s are given: case, x y in m from domain.center (the default), or lat_lon, latitude "
                        "longitude in degrees (needs domain.center_lat_lon)" % names)


def _north_option(p, names):
    p.add_argument("--direction-north", choices=list(grids.NORTHS), default="grid",
                   help="the north %s are measured from: grid, the projection's (the default), or true (needs "
                        "domain.center_lat_lon)" % names)


def _cloud_option(p):
    p.add_argument("--cloud-cover", type=float, metavar="P",
                   help="percent, 0 to 100: write a cloud grid (_cld.asc) and name it in the .atm (the earlier "
                        "WINDS_AND_CLOUDS form)")


def _g(x):
    return ("%g" % x).replace(".", "p")


def _query_prefix(a, case):
    true = "_true" if getattr(a, "direction_north", "grid") == "true" else ""
    return "%s_%sdeg%s_%smps_%sm_%s" % (case, _g(a.direction % 360.0), true, _g(a.speed), _g(a.height), a.height_tag)


def _case_from_true_north(lib):
    """Whether the case folder of the library gives its directions from true north."""
    path = os.path.join(os.path.dirname(os.path.abspath(lib.folder)), "case_resolved.yaml")
    try:
        with open(path, encoding="utf-8") as fh:
            return yaml.safe_load(fh)["wind"].get("direction_north", "grid") in ("true", True)
    except (OSError, ValueError, KeyError, TypeError, AttributeError, yaml.YAMLError):
        return False                                        # no case description beside the library


def _case_name(lib):
    return lib.index.get("case") or "library"


def _check_output_options(a):
    """Refuses output options that would be ignored, before anything is read or written."""
    if a.command == "fit" and a.report is not None:
        if os.path.isdir(a.report) or not os.path.isdir(os.path.dirname(os.path.abspath(a.report))):
            raise LibraryError("--report: %s is a folder, or its folder is not there" % a.report)
        if os.path.realpath(a.report) == os.path.realpath(a.stations):
            raise LibraryError("--report: %s is the station file; give another name" % a.report)
    if a.command == "fit" and a.station_kml is not None:
        hours.check_file("--station-kml", a.station_kml)
        for option, other in (("--stations", a.stations), ("--report", a.report)):
            if other is not None and os.path.realpath(a.station_kml) == os.path.realpath(other):
                raise LibraryError("--station-kml: %s is the file of %s; give another name" % (a.station_kml, option))
    if a.command == "forecast":
        _check_forecast_options(a)
        return
    if a.command == "atm":
        a.cloud_cover = None if a.cloud_cover is None else atm.check_cloud(a.cloud_cover, "--cloud-cover")
        if a.prj and not os.path.isfile(a.prj):
            raise LibraryError("--prj: %s not found" % a.prj)
        if os.path.exists(a.grids) and not os.path.isdir(a.grids):
            raise LibraryError("--grids: %s is a file, not a folder" % a.grids)
        atm.units_keyword(a.speed_units, a.height)
        if a.prefix:
            atm.check_names(a.prefix)
        return
    if a.command in ("query", "fit"):
        if a.atm and a.output_north == "true":
            raise LibraryError("--output-north true: not with --atm (its direction grids are from the north of their "
                               "own cells, as WindNinja writes them)")
        if (a.atm or a.cloud_cover is not None) and a.grid_coordinates != "projected":
            raise LibraryError("--grid-coordinates geographic: not with %s, which names the projected grids"
                               % ("--atm" if a.atm else "--cloud-cover"))
        for option, given in (("--turbulence", a.turbulence), ("--turbulence-column", a.turbulence_column is not None)):
            if given and not (a.grids and set(a.formats) & set(grids.RASTERS)):
                raise LibraryError("%s: only used with --grids and asc, tif or json among --formats" % option)
        if a.time is not None and not a.atm:
            raise LibraryError("--time: only used with --atm")
        if (a.atm or a.cloud_cover is not None) and not a.grids:
            raise LibraryError("%s: only used with --grids" % ("--atm" if a.atm else "--cloud-cover"))
        if a.cloud_cover is not None:
            a.cloud_cover = atm.check_cloud(a.cloud_cover, "--cloud-cover")
        if a.atm and a.height is not None:
            atm.units_keyword(a.speed_units, a.height)
        if (a.atm or a.cloud_cover is not None) and "asc" not in a.formats:
            raise LibraryError("%s: names the ESRI ASCII grids; add asc to --formats"
                               % ("--atm" if a.atm else "--cloud-cover"))
        if a.cloud_cover is not None and (a.clip != 0.0 or a.resolution is not None):
            raise LibraryError("--cloud-cover: the cloud grid is on the library's cells; not with --clip or "
                               "--resolution")
        if a.prefix and (a.atm or a.cloud_cover is not None):
            atm.check_names(a.prefix)
    if a.point_coordinates != "case" and not (a.points or getattr(a, "point", None)):
        raise LibraryError("--point-coordinates: only used with %s"
                           % ("--points" if a.command == "ensemble" else "--point or --points"))
    if a.command == "ensemble" and a.output_north and not (a.points or (a.grids and not set(a.formats) <= set(grids.PICTURES))):
        raise LibraryError("--output-north: only used with --points, or --grids with a format other than kmz and pdf")
    if a.grid_coordinates == "geographic" and a.output_north is None:
        a.output_north = "true"                             # one north for all that a command writes and prints
    if not a.grids:
        if a.grid_coordinates != "projected":
            raise LibraryError("--grid-coordinates: only used with --grids")
        if a.prj:
            raise LibraryError("--prj: only used with --grids")
        for option, given in (("--formats", a.formats != ["asc"]), ("--resolution", a.resolution is not None),
                              ("--vector-resolution", a.vector_resolution is not None), ("--clip", a.clip != 0.0),
                              ("--kmz-max-speed", a.kmz_max_speed is not None), ("--uv", a.uv)):
            if given:
                raise LibraryError("%s: only used with --grids" % option)
        if a.speed_units != "mps":
            raise LibraryError("--speed-units: only used with --grids (the CSV is in m/s)")
    elif a.uv and not set(a.formats) & set(grids.RASTERS):
        raise LibraryError("--uv: only used with asc, tif or json among --formats")
    if a.prefix is not None and not (a.grids or a.points):
        raise LibraryError("--prefix: only used with --grids or --points")
    if a.prj and not os.path.isfile(a.prj):
        raise LibraryError("--prj: %s not found" % a.prj)
    if a.grids and os.path.exists(a.grids) and not os.path.isdir(a.grids):
        raise LibraryError("--grids: %s is a file, not a folder" % a.grids)


def _prepare_outputs(lib, a, point_values, fields, wind):
    """Everything --grids and --points can refuse, checked before any file is written: the grid's cells and
    georeference, the KMZ's colour scale on the fields (wind: the names of the speed and the two components),
    the points file and the values at its points (point_values(points) at [(x, y)])."""
    prepared = {}
    if a.grids:
        plan = grids.check_export(lib, a.formats, a.resolution, a.clip, a.vector_resolution, a.kmz_max_speed,
                                  a.prj, a.output_north, a.grid_coordinates, a.uv)
        grids.check_fields(lib, plan, fields, wind, a.speed_units)
    if a.points:
        if a.point_coordinates == "lat_lon":
            points = geographic.to_case(grids.georeference(lib), grids.read_points(a.points, "lat lon [name]' (degrees)"),
                                        "--points")
        else:
            points = grids.read_points(a.points)
        prepared["points"] = points
        prepared["values"] = point_values([(x, y) for _, x, y in points])
    if a.output_north == "true":
        geographic.library_turn(grids.georeference(lib), "--output-north true")     # refuses a case with no zone
    if getattr(a, "time", None) is not None:
        prepared["time"] = atm.parse_time(a.time, "--time")
    return prepared


def _write_outputs(lib, a, prefix, fields, wind, extra, speed_names, prepared):
    """--grids and --points from the fields and what _prepare_outputs read."""
    written = []
    if a.grids:
        files, geo, note = grids.export_grids(lib, a.grids, prefix, fields, wind, extra, speed_names,
                                              a.speed_units, a.prj, a.formats, a.resolution, a.clip,
                                              a.vector_resolution, a.kmz_max_speed, a.output_north,
                                              a.grid_coordinates, a.uv)
        written += files
        print("grids: corner and .prj from %s%s%s" % (geo.source, "; .prj copied from %s" % a.prj if a.prj else "",
                                                    "; " + note if note else ""))
        if a.output_north == "true" and a.grid_coordinates == "projected":
            print("grids: directions from true north")
    if a.points:
        out_dir = a.grids or "."
        written += grids.export_points(lib, os.path.join(out_dir, prefix + "_points.csv"), prepared["points"],
                                       prepared["values"], a.height, a.output_north,
                                       a.point_coordinates == "lat_lon")
    for f in written:
        print("wrote %s" % f)
    return written


def _atm(lib, a):
    schedule = [(when, from_grid_north(d, a.turn), s, c) for when, d, s, c in atm.read_schedule(a.schedule)]
    prefix = a.prefix or "%s_%sm_%s" % (_case_name(lib), _g(a.height), a.height_tag)
    atm.check_names(prefix)
    files, geo, note = atm.export_series(lib, a.grids, prefix, a.height, schedule, a.speed_units, a.prj,
                                         a.cloud_cover)
    print("atm: %d lines, %d winds; corner and .prj from %s%s%s"
          % (len(schedule), len({atm.wind_key(d, s) for _, d, s, _ in schedule}), geo.source,
             "; .prj copied from %s" % a.prj if a.prj else "", "; " + note if note else ""))
    for f in files:
        print("wrote %s" % f)
    return 0


def _check_forecast_options(a):
    hours.check_outputs(a)
    hours.check_file("--schedule", a.schedule)
    if a.report and a.schedule and os.path.realpath(a.report) == os.path.realpath(a.schedule):
        raise LibraryError("--report, --schedule: both name %s" % a.report)
    a.request = hours.check_request(a)
    if a.grids or a.schedule:                                    # before the download: they hold local times only
        localtime.check([a.request.cycle + datetime.timedelta(hours=h) for h in a.request.leads], a.zone)


def _forecast(lib, a):
    """The fit to each forecast hour of a weather model, then the files. Nothing is written before every hour has
    its wind."""
    request = a.request
    site = forecast.Site(lib)
    if a.grids:
        lib.level(a.height)
        prefix = a.prefix or "%s_%s_%sm_%s" % (_case_name(lib), request.tag(), _g(a.height), a.height_tag)
        atm.check_names(prefix)
    if site.note:
        print("forecast: note: %s" % site.note)
    if lib.above == "vegetation":
        print("forecast: note: the model's 10 m wind is compared with the library's at 10 m above the vegetation")
    print("forecast: %s, cycle %s UTC: reading %d hour%s" % (request.title, request.cycle.strftime(forecast.TIME),
                                                              len(request.leads), "s" * (len(request.leads) > 1)), flush=True)
    rows = forecast.fit_hours(site, request.load(site.site, site.reach))
    skipped = ["%g" % s["direction"] for s in lib.sectors if not s["converged"]]
    if skipped:
        print("forecast: sectors not used, as they did not reach STEER's steady verdict: %s degrees"
              % ", ".join(skipped))
    print("forecast: 10 m winds in m/s, degrees from grid north. 'model' is the model's mean speed over its points, 'vector' "
          "the speed of its mean wind,\n'library' that of the library over the same cells. The last two columns are the "
          "library's direction and its speed at the\nreference point (%g, %g) m, %g m above the %s"
          % (tuple(lib.index["reference_point"]) + (lib.heights[0], lib.above)))
    print("%-16s %4s %6s | %6s %6s %5s | %7s %6s | %5s %6s" % ("local time", "hour", "points", "model", "vector", "from",
                                                               "library", "misfit", "from", "speed"))
    for r in rows:
        print("%-16s %4g %6d | %6.2f %6.2f %5.1f | %7.2f %6.2f | %5.1f %6.2f"
              % (localtime.local(r.valid, a.zone).strftime(forecast.TIME), r.lead, r.points, r.mean_speed, r.speed, r.direction,
                 r.library_speed, r.rms, r.fit_direction, r.fit_speed))
    if min(r.points for r in rows) == 1:
        print("forecast: note: fewer than %d of the model's points are in the domain: its wind at the centre is used, and "
              "one point does not test the fit" % forecast.FEW)
    edge = ["%g" % r.lead for r in rows if r.edge]
    if edge:
        print("forecast: note: hour %s: the direction is at the edge of those the library can give; the wind may come "
              "from one it does not hold, and the speed is then too low" % ", ".join(edge))
    speeds = [s["reference_speed"] for s in lib.sectors if s["converged"]]
    print("forecast: the library's runs had %.4g to %.4g m/s at the reference point" % (min(speeds), max(speeds)))
    if a.grids:
        files, geo, note = atm.export_series(lib, a.grids, prefix, a.height, forecast.schedule_of(rows, a.zone),
                                             a.speed_units, a.prj, a.cloud_cover)
        print("atm: %d lines; corner and .prj from %s%s%s" % (len(rows), geo.source,
                                                             "; .prj copied from %s" % a.prj if a.prj else "",
                                                             "; " + note if note else ""))
        for f in files:
            print("wrote %s" % f)
    if a.schedule:
        title = "%s, cycle %s UTC, local time %s" % (request.title, request.cycle.strftime(forecast.TIME),
                                                             localtime.text(a.zone))
        for f in forecast.write_schedule(a.schedule, rows, a.zone, title, lib.heights[0], lib.above):
            print("wrote %s" % f)
    if a.report:
        for f in grids.write_csv(a.report, forecast.COLUMNS, forecast.table(rows, a.zone)):
            print("wrote %s" % f)
    return 0


def _ensemble(lib, a):
    if a.members and (a.directions or a.speeds or a.direction_weights or a.speed_weights):
        raise LibraryError("--members: give the members either in a file or as --directions and --speeds, not both")
    if a.members:
        members = ensemble.from_file(a.members)
        source = "--members %s" % a.members
    elif a.directions or a.speeds:
        members = ensemble.product(a.directions, a.direction_weights, a.speeds, a.speed_weights)
        source = "--directions and --speeds"
    else:
        raise LibraryError("ensemble: give --members FILE, or --directions and --speeds")
    members = [(from_grid_north(d, a.turn), s, w) for d, s, w in members]
    stats = ensemble.ensemble(lib, members, a.height, a.percentiles, a.thresholds, source)
    prepared = _prepare_outputs(lib, a, lambda pts: ensemble.at_points(lib, members, a.height, pts, a.percentiles,
                                                                        a.thresholds, source),
                                stats, ("mean_speed", "mean_u", "mean_v"))
    x, y = lib.index["reference_point"]
    ref = ensemble.at_points(lib, members, a.height, [(x, y)], (), (), source)
    print("ensemble: %d members, %d directions; at the reference point (%g, %g) m, %g m above the %s: mean speed "
          "%.6g m/s, standard deviation %.6g m/s, probability of a reversal %.4g"
          % (len(members), len({m[0] for m in members}), x, y, a.height, lib.above, ref["mean_speed"][0],
             ref["std_speed"][0], ref["preversal"][0]))
    if a.out:
        out = a.out if a.out.endswith(".npz") else a.out + ".npz"
        np.savez(out, **stats)
        print("wrote %s" % out)
    if a.grids or a.points:
        prefix = a.prefix or "%s_ensemble_%sm_%s" % (_case_name(lib), _g(a.height), a.height_tag)
        extra = [n for n in stats if n not in ("mean_speed", "mean_direction", "mean_u", "mean_v", "x", "y")]
        _write_outputs(lib, a, prefix, stats, ("mean_speed", "mean_u", "mean_v"), extra,
                       ensemble.speed_names(a.percentiles), prepared)
    return 0


if __name__ == "__main__":
    sys.exit(main())
