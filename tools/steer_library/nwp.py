"""The 10 m wind of a weather model's forecast hours around a site: HRRR, RAP, the NAM nest, GFS and NBM.

    leads = check_request(model, cycle, hours)       the forecast hours, checked against what the model runs
    hours = load(model, cycle, leads, site, reach, folder)     [Hour]: lat, lon, u, v [j, i] near the site
    hour = read_hour(path, model, cycle, lead, site, reach)     one Hour from a file already there

load downloads one small GRIB2 file per hour (herbie-data, open-data archives), reads it and, with a folder, keeps it as
<model>_<cycle>_f<hour>.grib2. A file is kept only after its wind was read, and a kept file is used without the network.

An Hour holds u and v towards true east and north (m/s) on the model's own points, NaN where the model has none.
HRRR, RAP and the NAM nest give u and v along their Lambert grid; those are turned by the angle between the grid's
y axis and true north,

    gamma = n (lon - lon_v),    n = sin(lat_1)       (one standard parallel lat_1; lon_v the central meridian)

    u = c gu + s gv,    v = -s gu + c gv,            c, s = cos gamma, sin gamma

GFS gives them towards east and north on latitudes and longitudes. NBM gives the speed and the direction the wind
comes from, in degrees from true north. The file says which of the first two holds (uvRelativeToGrid), and it is
read, not assumed.

NBM also stores every second row from east to west (alternativeRowScanning). eccodes gives the latitudes and
longitudes of plain rows but the values as stored, so those rows are turned round here (straight_rows).
"""
import collections
import contextlib
import datetime
import io
import math
import os
import queue
import re
import shutil
import tempfile
import threading

import numpy as np

from .index import LibraryError

Model = collections.namedtuple("Model", "title product search cycles first last long_cycles last_long")
UV, SPEED = r":(?:UGRD|VGRD):10 m above ground:", r":(?:WIND|WDIR):10 m above ground:"
ALL, SIX = tuple(range(24)), (0, 6, 12, 18)
MODELS = collections.OrderedDict([     # last: the longest forecast; last_long: that of the cycles in long_cycles
    ("hrrr", Model("HRRR (3 km)", "sfc", UV, ALL, 0, 18, SIX, 48)),
    ("rap", Model("RAP (13 km)", "awp130pgrb", UV, ALL, 0, 21, (3, 9, 15, 21), 51)),
    ("nam", Model("NAM CONUS nest (3 km)", "conusnest.hiresf", UV, SIX, 0, 60, (), 60)),
    ("gfs", Model("GFS (0.25 degree)", "pgrb2.0p25", UV, SIX, 0, 384, (), 384)),
    ("nbm", Model("NBM (2.5 km)", "co", SPEED, ALL, 1, 264, (), 264)),
])
NOTES = {"nam": "; the open archive of the NAM nest ends with 2 November 2026",
         "nbm": "; NBM is not hourly to the end, and where it changes depends on the cycle: a larger step may be "
                "there",
         "gfs": "; GFS is hourly to 120 h and 3-hourly after"}
SOURCES = ["aws", "google", "azure"]     # the open-data archives, before the models' own servers
JOBS = 4                                 # downloads at a time
WAIT = 180.0                             # s without any hour arriving, after which the rest is given up
MAX_SPEED = 150.0                        # m/s: a faster wind is a wrong value
MARGIN = 2                               # points kept around the site's; also the least distance from a grid's edge
METRES_PER_DEGREE = 111200.0

Hour = collections.namedtuple("Hour", "lead valid lat lon u v")


class BadFile(LibraryError):
    """A file that does not hold the hour's 10 m wind."""


def parse_cycle(text, option="--cycle"):
    """A datetime (UTC) from YYYY-MM-DDTHH, or YYYY-MM-DDTHH:00."""
    word = str(text).strip()
    try:
        if not re.fullmatch(r"\d{4}-\d{2}-\d{2}T\d{2}(:00)?", word):
            raise ValueError(word)
        return datetime.datetime.strptime(word[:13], "%Y-%m-%dT%H")
    except ValueError:
        raise LibraryError("%s: %r; a cycle is YYYY-MM-DDTHH, in UTC" % (option, text))


def check_request(model, cycle, hours):
    """The forecast hours of ``hours`` = [first], [first, last] or [first, last, step]; refuses a cycle or an hour
    that the model does not run."""
    if model not in MODELS:
        raise LibraryError("--model: %r is not one of %s" % (model, ", ".join(MODELS)))
    m = MODELS[model]
    if cycle.hour not in m.cycles:
        raise LibraryError("--cycle: %s runs at %s UTC, not at %02d"
                           % (m.title, ", ".join("%02d" % h for h in m.cycles), cycle.hour))
    if not 1 <= len(hours) <= 3:
        raise LibraryError("--hours: give FIRST, FIRST LAST or FIRST LAST STEP")
    first, last, step = (list(hours) + [hours[0], 1][len(hours) - 1:])[:3]
    longest = m.last_long if cycle.hour in m.long_cycles else m.last
    if not m.first <= first <= last <= longest:
        raise LibraryError("--hours: %s from the %02d UTC cycle: FIRST and LAST lie in %d to %d, FIRST not above LAST "
                           "(given %d and %d)" % (m.title, cycle.hour, m.first, longest, first, last))
    if step < 1 or (last - first) % step:
        raise LibraryError("--hours: STEP %d; it is 1 or more and goes from FIRST to LAST in whole steps" % step)
    return list(range(first, last + 1, step))


def file_name(model, cycle, lead):
    return "%s_%s_f%03d.grib2" % (model, cycle.strftime("%Y%m%dT%HZ"), lead)


def load(model, cycle, leads, site, reach, folder=None):
    """[Hour] of the forecast hours around the site: from the files in ``folder`` where they are there and good, else
    downloaded (and kept in ``folder`` when it is given). Refuses, with every hour that is missing named."""
    hours = {}
    for lead in leads if folder else ():
        path = os.path.join(folder, file_name(model, cycle, lead))
        if os.path.isfile(path):
            with contextlib.suppress(BadFile):               # a damaged one is downloaded again
                hours[lead] = read_hour(path, model, cycle, lead, site, reach)
    wanted = [lead for lead in leads if lead not in hours]
    if wanted:
        scratch = tempfile.mkdtemp()
        try:
            hours.update(_fetch(model, cycle, wanted, site, reach, scratch, folder))
        finally:
            shutil.rmtree(scratch, ignore_errors=True)       # a transfer given up may still hold its file
    return [hours[lead] for lead in leads]


def _fetch(model, cycle, leads, site, reach, scratch, folder):
    """{lead: Hour} of the downloaded hours."""
    hours, why = {}, {}

    def get(wanted, attempt):
        """Downloads and reads; returns the hours whose file is not good."""
        damaged = []
        for lead, path, reason in download(model, cycle, wanted, os.path.join(scratch, attempt)):
            why.pop(lead, None)
            if reason:
                why[lead] = reason
                continue
            try:
                hours[lead] = read_hour(path, model, cycle, lead, site, reach)
            except BadFile as err:
                why[lead] = "the file received is not good%s" % str(err).replace(path, "")
                damaged.append(lead)
                continue
            if folder:
                os.makedirs(folder, exist_ok=True)
                kept = os.path.join(folder, file_name(model, cycle, lead))
                shutil.copyfile(path, kept + ".part")
                os.replace(kept + ".part", kept)
        return damaged

    again = get(leads[:1], "1")                    # alone: a wrong date is told at once, not hour by hour
    if len(leads) > 1 and (again or not why):
        again += get(leads[1:], "1")
    if again:
        get(again, "2")
    if why:
        first = min(why)
        raise LibraryError("--model, --cycle, --hours: %s, cycle %s UTC: no 10 m wind for forecast hour %s (hour %d: "
                           "%s)%s" % (MODELS[model].title, cycle.strftime("%Y-%m-%dT%H"),
                                      ", ".join(str(n) for n in sorted(why)), first, why[first],
                                      NOTES.get(model, "") if why[first] == ABSENT else ""))
    return hours


ABSENT = "not in the archives"


def download(model, cycle, leads, folder):
    """[(lead, file or None, None or why not)]: the 10 m wind of each forecast hour as a GRIB2 file in ``folder``, in
    the order they arrive. The files are not checked."""
    results, todo = queue.Queue(), queue.Queue()
    for lead in leads:
        todo.put(lead)
    m = MODELS[model]

    def work():
        while True:
            try:
                lead = todo.get_nowait()
            except queue.Empty:
                return
            try:
                h = Herbie(cycle, model=model, product=m.product, fxx=lead, save_dir=folder, verbose=False,
                           priority=SOURCES, overwrite=False)
                if h.grib and h.idx:
                    results.put((lead, str(h.download(m.search, verbose=False)), None))
                else:
                    results.put((lead, None, ABSENT))
            except Exception as err:                         # no network, no such field, a refused connection
                results.put((lead, None, "%s: %s" % (type(err).__name__, str(err).strip()[:200])))

    out = []
    with contextlib.redirect_stdout(io.StringIO()):          # herbie announces its settings and every folder it makes
        try:
            from herbie import Herbie
            import eccodes  # noqa: F401 (messages reads the files with it)
        except (ImportError, RuntimeError) as err:           # eccodes raises RuntimeError without its C library
            raise LibraryError("forecast: the download needs herbie-data and eccodes (pip install herbie-data "
                               "eccodes; not in the Windows package): %s" % err)
        for _ in range(min(JOBS, len(leads))):               # daemons: herbie has no time limit of its own
            threading.Thread(target=work, daemon=True).start()
        while len(out) < len(leads):
            try:
                out.append(results.get(timeout=WAIT))
            except queue.Empty:
                arrived = {lead for lead, _, _ in out}
                with contextlib.suppress(queue.Empty):
                    while True:
                        todo.get_nowait()                    # the threads start no further hour
                return out + [(lead, None, "no answer in %g s" % WAIT) for lead in leads if lead not in arrived]
    return out


KEYS = ("shortName", "gridType", "Ni", "Nj", "typeOfLevel", "level", "stepType", "productDefinitionTemplateNumber",
        "uvRelativeToGrid", "jPointsAreConsecutive", "alternativeRowScanning", "validityDate", "validityTime",
        "md5GridSection")
LAMBERT = ("Latin1InDegrees", "Latin2InDegrees", "LoVInDegrees")
_places = {}                              # the last grid's (key, latitudes, longitudes): the hours share it


def messages(path):
    """[dict] of a GRIB2 file's fields: KEYS (and LAMBERT), values, lat and lon [Nj, Ni], NaN where missing."""
    import eccodes as ec
    ec.codes_grib_multi_support_on()             # RAP holds u and v in one message
    out = []
    try:
        with open(path, "rb") as fh:
            while True:
                g = ec.codes_grib_new_from_file(fh)
                if g is None:
                    break
                try:
                    f = {k: ec.codes_get(g, k) for k in KEYS}
                    if f["gridType"] == "lambert":
                        f.update({k: ec.codes_get(g, k) for k in LAMBERT})
                    shape = (f["Nj"], f["Ni"])
                    if f["md5GridSection"] not in _places:
                        _places.clear()
                        _places[f["md5GridSection"]] = tuple(ec.codes_get_array(g, k).reshape(shape)
                                                             for k in ("latitudes", "longitudes"))
                    f["lat"], f["lon"] = _places[f["md5GridSection"]]
                    ec.codes_set(g, "missingValue", 1.0e20)
                    a = ec.codes_get_values(g).reshape(shape)
                    a = np.where(a > 1.0e19, np.nan, a)
                    f["values"] = straight_rows(a, path) if f["alternativeRowScanning"] else a
                    out.append(f)
                finally:
                    ec.codes_release(g)
            ec.codes_grib_multi_support_reset_file(fh)
    except (OSError, ValueError, ec.CodesInternalError) as err:
        raise BadFile("%s: not a readable GRIB file (%s: %s)" % (path, type(err).__name__, err))
    return out


def straight_rows(values, where):
    """The values with every second row turned round. A field that is then rougher from row to row than before was
    straight already, and is refused: the GRIB library has changed what it gives."""
    out = values.copy()
    out[1::2] = out[1::2, ::-1]
    before, after = (np.nansum(np.abs(np.diff(a, axis=0))) for a in (values, out))
    if after > before:
        raise BadFile("%s: rows stored in alternate directions, which this eccodes seems to have turned round "
                      "already" % where)
    return out


def wind_of(fields, where):
    """(lat, lon, u, v, valid) from the fields of one hour, u and v towards true east and north."""
    ten = [f for f in fields if f["typeOfLevel"] == "heightAboveGround" and f["level"] == 10
           and f["stepType"] == "instant" and f["productDefinitionTemplateNumber"] == 0]     # no maximum, no spread
    by = {}
    for f in ten:
        if f["shortName"] in by:
            raise BadFile("%s: two fields %s" % (where, f["shortName"]))
        by[f["shortName"]] = f
    pair = [p for p in (("10u", "10v"), ("10si", "10wdir")) if p[0] in by and p[1] in by]
    if len(pair) != 1:
        raise BadFile("%s: needs one 10 m wind, as u and v or as speed and direction (found: %s)"
                      % (where, ", ".join(sorted(by)) or "none"))
    a, b = by[pair[0][0]], by[pair[0][1]]
    for k in ("md5GridSection", "validityDate", "validityTime"):
        if a[k] != b[k]:
            raise BadFile("%s: the two parts of the wind differ in %s" % (where, k))
    if a["gridType"] not in ("lambert", "regular_ll") or a["jPointsAreConsecutive"]:
        raise BadFile("%s: a grid of type %s or a scan order that is not read" % (where, a["gridType"]))
    if pair[0][0] == "10si":
        angle = np.radians(b["values"])
        u, v = -a["values"] * np.sin(angle), -a["values"] * np.cos(angle)
    else:
        u, v = a["values"], b["values"]
        if a["uvRelativeToGrid"]:
            if a["gridType"] != "lambert" or abs(a["Latin1InDegrees"] - a["Latin2InDegrees"]) > 1.0e-6:
                raise BadFile("%s: winds along a grid that is not Lambert with one standard parallel" % where)
            gamma = np.radians(math.sin(math.radians(a["Latin1InDegrees"])) * wrap(a["lon"] - a["LoVInDegrees"]))
            u, v = u * np.cos(gamma) + v * np.sin(gamma), -u * np.sin(gamma) + v * np.cos(gamma)
    fastest = np.nanmax(np.hypot(u, v)) if np.isfinite(u + v).any() else 0.0
    if fastest > MAX_SPEED:
        raise BadFile("%s: a wind of %g m/s" % (where, fastest))
    valid = datetime.datetime.strptime("%08d%04d" % (a["validityDate"], a["validityTime"]), "%Y%m%d%H%M")
    return a["lat"], a["lon"], u, v, valid


def wrap(degrees):
    """An angle in -180 to 180 degrees."""
    return (np.asarray(degrees) + 180.0) % 360.0 - 180.0


def crop(lat, lon, site, reach, where="forecast"):
    """(rows, columns) of the points within ``reach`` metres of the site (lat, lon) east-west and north-south, and
    MARGIN more on every side. Columns go round the globe where the grid does. A site that close to the grid's edge is
    refused."""
    north = (lat - site[0]) * METRES_PER_DEGREE
    east = wrap(lon - site[1]) * METRES_PER_DEGREE * math.cos(math.radians(site[0]))
    j0, i0 = np.unravel_index(np.argmin(east ** 2 + north ** 2), lat.shape)
    near = (np.abs(east) <= reach) & (np.abs(north) <= reach)
    near[j0, i0] = True
    nj, ni = lat.shape
    step = wrap(lon[0, 1] - lon[0, 0])
    globe = np.ptp(lat[0]) == 0.0 and abs(abs(step) * ni - 360.0) < 0.5 * abs(step)
    offset = (np.arange(ni) - i0 + ni // 2) % ni - ni // 2 if globe else np.arange(ni) - i0
    used_j, used_i = np.flatnonzero(near.any(axis=1)), offset[near.any(axis=0)]
    rows = np.arange(used_j.min() - MARGIN, used_j.max() + MARGIN + 1)
    columns = i0 + np.arange(used_i.min() - MARGIN, used_i.max() + MARGIN + 1)
    if rows[0] < 0 or rows[-1] >= nj or not globe and (columns[0] < 0 or columns[-1] >= ni):
        raise LibraryError("%s: the site (%.4f, %.4f) is outside the model's grid or at its edge" % ((where,) + site))
    return rows, columns % ni


def read_hour(path, model, cycle, lead, site, reach):
    """The Hour of one file around the site (lat, lon); reach (m) is the half-width kept."""
    lat, lon, u, v, valid = wind_of(messages(path), path)
    if valid != cycle + datetime.timedelta(hours=lead):
        raise BadFile("%s: valid at %s UTC, not %d h after the cycle %s UTC"
                      % (path, valid.strftime("%Y-%m-%dT%H:%M"), lead, cycle.strftime("%Y-%m-%dT%H")))
    at = np.ix_(*crop(lat, lon, site, reach, MODELS[model].title))
    return Hour(lead, valid, lat[at], lon[at], u[at], v[at])
