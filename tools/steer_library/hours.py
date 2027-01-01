"""Which forecast hours a command works on, and the options that two commands share: make_steer_library.py forecast (one
wind of the library per hour) and make_forecast_runs.py (one run per hour).

    add_request(parser), request = check_request(args)      --model, --cycle, --hours, --grib-dir, --wrf-files
    hours = request.load(site, reach)                       [nwp.Hour]
    add_outputs(parser), check_outputs(args)                --utc-offset or --time-zone, --report, --grids and
                                                            what goes with it; a.zone is the local clock

A Request has the model's name and title, the cycle (UTC; for WRF the start of the run) and the forecast hours.
"""
import collections
import os

from steer_case import quantity

from . import atm, grids, localtime, nwp, wrf
from .index import LibraryError

WRF = "wrf"
STAMP = "%Y%m%dT%HZ"


class Request(collections.namedtuple("Request", "model title cycle leads grib_dir run")):
    def load(self, site, reach):
        """[Hour] around the site (lat, lon); reach (m) is the half-width kept."""
        if self.run is not None:
            return wrf.load(self.run, self.leads, site, reach)
        return nwp.load(self.model, self.cycle, self.leads, site, reach, self.grib_dir)

    def tag(self):
        """<model>_<cycle>, for file names."""
        return "%s_%s" % (self.model, self.cycle.strftime(STAMP if self.cycle.minute == 0 else "%Y%m%dT%H%MZ"))


def add_request(p):
    p.add_argument("--model", required=True, choices=list(nwp.MODELS) + [WRF], help="the weather model: "
                   + ", ".join("%s, %s" % (k, m.title) for k, m in nwp.MODELS.items()) + "; %s, your own WRF files" % WRF)
    p.add_argument("--cycle", metavar="YYYY-MM-DDTHH", help="the start of the forecast, UTC (not with --model wrf: the "
                                                            "files give it)")
    p.add_argument("--hours", type=int, nargs="+", metavar="H", help="FIRST, FIRST LAST or FIRST LAST STEP: hours after "
                                                                     "the cycle (with --model wrf, default every time)")
    p.add_argument("--wrf-files", nargs="+", metavar="FILE", help="with --model wrf: the wrfout files of one domain")
    p.add_argument("--grib-dir", metavar="DIR", help="keep the model's files in this folder and use those already "
                                                     "there (default: deleted)")


def check_request(a):
    """The Request of the options; refuses what the model does not run before anything is downloaded."""
    if a.model == WRF:
        for option, given in (("--cycle", a.cycle), ("--grib-dir", a.grib_dir)):
            if given is not None:
                raise LibraryError("%s: not with --model wrf (the files give the run's start and are read where they are)"
                                   % option)
        if not a.wrf_files:
            raise LibraryError("--wrf-files: needed with --model wrf")
        run = wrf.open_run(a.wrf_files)
        return Request(WRF, run.title, run.start, wrf.select(run, a.hours), None, run)
    if a.wrf_files is not None:
        raise LibraryError("--wrf-files: only used with --model wrf")
    for option, given in (("--cycle", a.cycle), ("--hours", a.hours)):
        if given is None:
            raise LibraryError("%s: needed with --model %s" % (option, a.model))
    cycle = nwp.parse_cycle(a.cycle)
    leads = nwp.check_request(a.model, cycle, a.hours)
    _filled("--grib-dir", a.grib_dir)
    check_folder("--grib-dir", a.grib_dir)
    return Request(a.model, nwp.MODELS[a.model].title, cycle, leads, a.grib_dir, None)


def add_outputs(p, heights):
    """heights: what holds the heights --height may name."""
    p.add_argument("--utc-offset", type=float, metavar="H",
                   help="local time less UTC, hours, -12 to 14 in quarters (-7 for MST); this or --time-zone is needed")
    p.add_argument("--time-zone", metavar="NAME",
                   help="the local clock by its name, as America/Denver: summer and winter time follow the date")
    p.add_argument("--report", metavar="FILE.csv", help="write the table of the hours to this CSV (m/s, degrees from "
                                                        "grid north)")
    p.add_argument("--grids", metavar="DIR", help="the folder of the .atm and its grids")
    p.add_argument("--height", type=quantity.length, help="of the grids, %s: 6.096 (or 20ft) with mph, 10 with "
                                                "kph; needed with --grids" % heights)
    p.add_argument("--speed-units", choices=list(atm.UNITS), help="mph (ENGLISH) or kph (METRIC); needed with --grids")
    p.add_argument("--prefix", help="the start of the file names (default <case>_<model>_<cycle>_<H>m_agl; _veg for a library of heights above "
                                    "the vegetation)")
    p.add_argument("--prj", metavar="FILE", help="copy this projection file beside each grid")
    p.add_argument("--cloud-cover", type=float, metavar="P",
                   help="percent, 0 to 100: write a cloud grid (_cld.asc) and name it in the .atm (the earlier "
                        "WINDS_AND_CLOUDS form)")


def _filled(option, given):
    if given is not None and not given.strip():
        raise LibraryError("%s: empty" % option)


def check_folder(option, path):
    """Refuses a folder that is a file or cannot be written."""
    if path is not None and os.path.exists(path) and not os.path.isdir(path):
        raise LibraryError("%s: %s is a file, not a folder" % (option, path))
    if path is not None and os.path.isdir(path) and not os.access(path, os.W_OK):
        raise LibraryError("%s: %s cannot be written" % (option, path))


def check_file(option, path):
    """Refuses a file to write that is a folder, whose folder is not there, or that cannot be written."""
    _filled(option, path)
    folder = os.path.dirname(os.path.abspath(path or ""))
    if path is not None and (os.path.isdir(path) or not os.path.isdir(folder)):
        raise LibraryError("%s: %s is a folder, or its folder is not there" % (option, path))
    if path is not None and not os.access(path if os.path.exists(path) else folder, os.W_OK):
        raise LibraryError("%s: %s cannot be written" % (option, path))


def check_outputs(a):
    """The rules of add_outputs's options, before anything is read or written."""
    a.zone = localtime.zone_of(a.utc_offset, a.time_zone)
    for option, given in (("--grids", a.grids), ("--prj", a.prj), ("--prefix", a.prefix)):
        _filled(option, given)
    check_file("--report", a.report)
    check_folder("--grids", a.grids)
    if a.grids is None:
        for option, given in (("--height", a.height), ("--speed-units", a.speed_units), ("--prefix", a.prefix),
                              ("--prj", a.prj), ("--cloud-cover", a.cloud_cover)):
            if given is not None:
                raise LibraryError("%s: only used with --grids" % option)
        return
    if a.height is None or a.speed_units is None:
        raise LibraryError("--grids: needs --height and --speed-units (6.096 and mph, or 10 and kph)")
    atm.units_keyword(a.speed_units, a.height)
    if a.cloud_cover is not None:
        a.cloud_cover = atm.check_cloud(a.cloud_cover, "--cloud-cover")
    grids.read_prj(a.prj)
