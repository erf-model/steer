"""A sequence of HRRR hours (tools/make_hrrr_hours.py): one case of make_hrrr_case.py per hour, run in two stages.

First every hour gets its mass-consistent wind: the parent's wind over the fine terrain, changed as little as possible
to conserve mass, with no solve. Then every hour's patch is solved, each from that hour's HRRR (a cold start). Where the
patch becomes steady its wind takes the place of the first one; where it does not, the hour keeps the mass-consistent
wind, with that verdict. docs/walkthroughs/weather_model.rst.
"""
import copy
import csv
import datetime as dt
import glob
import hashlib
import json
import os
import re
import shlex
import shutil
import sys
import time

from . import hrrr, hrrr_case
from .errors import CaseError

TIME = "%Y-%m-%d %H:%M"
MOST = 48                                  # hours of one sequence
PENDING, ABORTED = "pending", "aborted"
STEADY, WITH_CARE, NOT_STEADY = hrrr_case.STEADY, hrrr_case.WITH_CARE, hrrr_case.NOT_STEADY
SOLVE, FAST, NONE = "solve", "mass_consistent", "none"
COLUMNS = ("valid_utc", "lead", "verdict", "iterations", "wind", "steer_10m", "hrrr_10m", "bias", "rms", "fast_10m",
           "moving", "seconds", "note")


def hours_of(a):
    """[(valid, lead)] of the request: --first with one lead for every hour, or --cycle with the leads 1 to --hours."""
    if (a.first is None) == (a.cycle is None):
        raise CaseError("give the hours with --first (each hour from the cycle --lead hours before it) or with --cycle "
                        "(one forecast, its hours 1 to --hours): one of the two")
    name, text = ("--first", a.first) if a.first is not None else ("--cycle", a.cycle)
    try:
        start = dt.datetime.strptime(text, TIME)
    except ValueError:
        raise CaseError(f"{name} = '{text}': write it as \"YYYY-MM-DD HH:00\" (UTC)")
    if start.minute:
        raise CaseError(f"{name} = '{text}': HRRR gives whole hours")
    if a.cycle is not None:
        if a.lead is not None:
            raise CaseError("--lead is for --first: with --cycle the forecast hours are 1 to --hours")
        if not 1 <= a.hours <= 18:
            raise CaseError(f"--hours = {a.hours}: must be 1 to 18 with --cycle (the forecast hours of one cycle)")
        return [(start + dt.timedelta(hours=n), n) for n in range(1, a.hours + 1)]
    lead = 1 if a.lead is None else a.lead
    if not 1 <= lead <= 18:
        raise CaseError(f"--lead = {lead}: must be 1 to 18 (the analysis, 0, has almost no vertical wind)")
    if not 1 <= a.hours <= MOST:
        raise CaseError(f"--hours = {a.hours}: must be 1 to {MOST}")
    return [(start + dt.timedelta(hours=n), lead) for n in range(a.hours)]


def name_of(valid):
    return f"{valid:%Y%m%d_%H}"


BEFORE = dict(hold_floor=0.0, stable_surface="heat_flux")     # hours written before these options had neither


def setup(a):
    """Write the folder a.out: hours.json, the terrain, one case per hour and run.sh. A set-up that stopped goes on
    with the same request."""
    out = os.path.abspath(a.out)
    hours = [dict(name=name_of(v), valid=f"{v:{TIME}}", lead=n) for v, n in hours_of(a)]
    request = dict(lat=a.lat, lon=a.lon, hours=hours, long_tail=a.long_tail, hold_floor=a.hold_floor,
                   stable_surface=a.stable_surface, pressure_gradient=a.pressure_gradient,
                   max_iterations=a.max_iterations)
    asked = os.path.join(out, "hours.json")
    if os.path.exists(asked):
        if {**BEFORE, **read(out, "--out")} != request:
            raise CaseError(f"--out: {out} holds another sequence (hours.json); give another folder (hours written "
                            "before --hold-floor go on with --hold-floor 0 --stable-surface heat_flux)")
    elif os.path.isdir(out) and os.listdir(out):
        raise CaseError(f"--out: {out} is not empty and holds no sequence; give another folder")
    if a.hrrr_dir:
        missing = [h["name"] + ".npz" for h in hours if not os.path.isfile(os.path.join(a.hrrr_dir, h["name"] + ".npz"))]
        if missing:
            raise CaseError(f"--hrrr-dir: {a.hrrr_dir} has no {', '.join(missing)} (one cut-out for each hour, named by "
                            "its valid time, YYYYMMDD_HH.npz)")
        for h in hours:                    # before anything is written: the folder can take the request again
            npz = os.path.join(a.hrrr_dir, h["name"] + ".npz")
            hrrr_case.no_ground(hrrr.Hrrr(npz, a.lat, a.lon), a, npz)
    os.makedirs(out, exist_ok=True)
    write_json(asked, request)

    def one(h):
        b = copy.copy(a)
        b.out, b.valid, b.lead = os.path.join(out, h["name"]), h["valid"], h["lead"]
        b.hrrr = os.path.join(a.hrrr_dir, h["name"] + ".npz") if a.hrrr_dir else None
        b.dem, b.fast = os.path.join(out, "dem.asc"), True
        return b

    # every hour's HRRR first: the mesh is that of the deepest boundary layer of the sequence
    deepest = 0.0
    for h in hours:
        b = one(h)
        valid = dt.datetime.strptime(h["valid"], TIME)
        if os.path.exists(os.path.join(b.out, "case.json")):
            npz = os.path.join(b.out, "hrrr.npz")
        else:
            npz = hrrr_case.cut_out(b, b.out, valid - dt.timedelta(hours=h["lead"]), valid)
        f = hrrr.Hrrr(npz, a.lat, a.lon)
        deepest = max(deepest, float(f.zi[f.near].max()))
    hrrr_case.terrain(a, out)
    for h in hours:
        b = one(h)
        b.zi_all = deepest
        if os.path.exists(os.path.join(b.out, "case.json")):
            print(f"{h['name']}: present")
            continue
        print(f"--- {h['valid']} UTC, {h['lead']} h forecast", flush=True)
        b.hrrr = None                      # the cut-out is in the hour's folder already
        hrrr_case.setup(b)
    for h in hours:                        # the hours are run from the sequence, which keeps their table
        if os.path.exists(os.path.join(out, h["name"], "run.sh")):
            os.remove(os.path.join(out, h["name"], "run.sh"))
    meshes = {}
    for h in hours:
        with open(os.path.join(out, h["name"], "case.json")) as f:
            info = json.load(f)
        meshes.setdefault((info["layers"], info["top"]), []).append(h["name"])
    if len(meshes) > 1:                    # hours kept from a set-up that stopped, made with other cut-outs
        raise CaseError(f"--out: the hours of {out} do not have one mesh ("
                        + "; ".join(f"{k[0]} layers up to {k[1]} m: {', '.join(v)}" for k, v in sorted(meshes.items()))
                        + "); delete the folders of the hours to write again, or give another folder")
    with open(os.path.join(out, "run.sh"), "w") as f:
        tool = shlex.quote(hrrr_case.TOOLS + "/make_hrrr_hours.py")
        f.write('#!/bin/bash\n# Runs what is left of these hours, in order, and prints their table.\n'
                f'"${{PYTHON:-{sys.executable}}}" {tool} \\\n'
                '    --case "$(cd "$(dirname "$0")" && pwd)" --run "$@"\n')
    os.chmod(os.path.join(out, "run.sh"), 0o755)
    print(f"wrote {len(hours)} hour{'s' * (len(hours) > 1)} in {out}; one mesh, for a boundary layer up to {deepest:.0f} m")
    return out


def write_json(path, content):
    """Whole or not at all: a tool that is stopped while it writes leaves the file as it was."""
    with open(path + ".part", "w") as f:
        json.dump(content, f, indent=1)
    os.replace(path + ".part", path)


def read(folder, option="--case"):
    try:
        with open(os.path.join(folder, "hours.json")) as f:
            request = json.load(f)
        if not isinstance(request, dict):
            raise ValueError
        return request
    except FileNotFoundError:
        raise CaseError(f"{option}: {folder} has no hours.json (a folder that make_hrrr_hours.py wrote)")
    except ValueError:
        raise CaseError(f"{option}: {folder}/hours.json is damaged; give the request again with a new folder")


def kept_row(case):
    """(the row of an hour that has been run, the state it was run in); (None, None) without a readable one."""
    try:
        with open(os.path.join(case, "verdict.json")) as f:
            row = json.load(f)
        return row, row.pop("state")
    except (OSError, ValueError, KeyError, AttributeError, TypeError):
        return None, None


def state_hash(case):
    """What an hour's first wind depends on: its decks and terrain, and whether its parents are done. A change of
    any of them gives the hour a new row."""
    h = hashlib.sha256()
    for sub in ("p0", "p1", "patch", "fast"):
        for part in ("inputs", "terrain.xyz") if sub != "fast" else ("inputs",):
            with open(os.path.join(case, sub, part), "rb") as f:
                h.update(f.read())
    for name in ("p0", "p1"):
        try:
            with open(os.path.join(case, name + ".done")) as f:
                h.update(f.read().encode())
        except FileNotFoundError:
            h.update(b"-")
    return h.hexdigest()


def check(case):
    """Refuse an hour that cannot be run, before any hour is run."""
    try:
        with open(os.path.join(case, "case.json")) as f:
            json.load(f)
    except FileNotFoundError:
        raise CaseError(f"--run: {case} is not set up; give the request again to finish the set-up")
    except ValueError as error:
        raise CaseError(f"--run: {case}/case.json is damaged ({brief(error)}); delete that folder and give the "
                        "request again")
    try:
        state_hash(case)
    except OSError as error:
        raise CaseError(f"--run: {case} is not whole ({brief(error)}); delete that folder and give the request again")


def quiet(work, *args):
    """work(*args) with what it prints left out: the table of an hour is in its folder."""
    import contextlib
    import io
    with contextlib.redirect_stdout(io.StringIO()):
        return work(*args)


def brief(error):
    """One line for the table; an error that is not a refusal of these tools keeps its type."""
    text = str(error).split("\n")[0]
    if not isinstance(error, CaseError):
        text = type(error).__name__ + ": " * bool(text) + text
    return text[:300]


def add_note(row, text):
    row["note"] += "; " * bool(row["note"]) + text


def first_wind(case, a, started=lambda: None):
    """The first stage of an hour, and its row: the parents and the mass-consistent wind. Whatever fails goes to the
    row; only a case that another process is running is passed on, before anything of the hour is deleted. started()
    is called once the hour is this process's and its earlier results are gone."""
    row = dict(verdict=PENDING, iterations="", wind=NONE, steer_10m="", hrrr_10m="", bias="", rms="", fast_10m="",
               moving="", note="")
    t0 = time.time()
    with hrrr_case.locked(case):
        for old in glob.glob(os.path.join(case, "compare*.txt")) + [os.path.join(case, "verdict.json")]:
            if os.path.exists(old):
                os.remove(old)             # of an earlier run of the hour
        shutil.rmtree(os.path.join(case, "fast", "plt00000"), ignore_errors=True)
        started()
        try:
            with open(os.path.join(case, "case.json")) as f:
                info = json.load(f)
            hrrr_case._run(case, info, a, parents_only=True)
        except Exception as error:         # not BaseException: a stopped tool stops
            row.update(verdict=ABORTED, note=brief(error))     # without its parent the hour has neither wind
        else:
            try:
                hrrr_case.fast(case, a)
                # what is left of the divergence: the parent's vertical wind through the top is kept
                g = re.search(r"divergence (\S+) before, (\S+) after", hrrr_case.read_log(os.path.join(case, "fast")))
                if g:
                    add_note(row, "mass-consistent wind: divergence %.1e before, %.1e after"
                             % (float(g[1]), float(g[2])))
                c = {k: round(v, 3) for k, v in quiet(hrrr_case.compare, case, info, "fast").items()}
                row.update(wind=FAST, fast_10m=c["steer_10m"], **c)
            except Exception as error:
                add_note(row, brief(error))
    row["seconds"] = round(time.time() - t0)
    return row


def solved_wind(case, a, row):
    """The second stage of an hour: the steady solve of the patch. Its verdict goes to the row, and where it is steady,
    or steady with care, its wind takes the place of the mass-consistent one (whose 10 m mean stays in fast_10m).
    moving: the percentage of columns whose wind speed still changed by more than hrrr_case.MOVING[0], for a patch
    that STEER did not declare steady."""

    def take(out):
        row.update(verdict=out["verdict"], iterations=out["iterations"])
        if out["moved"]:
            row["moving"] = round(100 * out["moved"]["over"][0] / out["moved"]["columns"], 3)
        if out["reason"]:
            add_note(row, out["reason"] + ("; " + hrrr_case.moved(out["moved"]) if out["moved"] else ""))

    t0 = time.time()
    with hrrr_case.locked(case):           # Busy is passed on
        try:
            with open(os.path.join(case, "case.json")) as f:
                info = json.load(f)
            hrrr_case._run(case, info, a)
            g = re.findall(r"(not )?steady after (\d+) iterations", hrrr_case.read_log(os.path.join(case, "patch")))
            out = hrrr_case.outcome(case)
            if out:
                take(out)
            elif not g:
                row["verdict"] = ABORTED
                add_note(row, "the patch's log has no steady verdict")
            else:
                row["verdict"], row["iterations"] = (NOT_STEADY if g[-1][0] else STEADY), int(g[-1][1])
                if g[-1][0]:
                    add_note(row, "steady.max_iterations reached")
        except hrrr_case.Stalled:               # stopped by the tool, and its wind still moves
            take(hrrr_case.outcome(case))
        except Exception as error:
            row["verdict"] = ABORTED
            add_note(row, brief(error))
        if row["verdict"] in (STEADY, WITH_CARE):
            try:
                c = quiet(hrrr_case.compare, case, info, "patch")
                row.update(wind=SOLVE, **{k: round(v, 3) for k, v in c.items()})
            except Exception as error:     # the row keeps the mass-consistent wind
                add_note(row, brief(error))
    row["seconds"] += round(time.time() - t0)


def run(folder, a):
    """Run the hours in two stages: the mass-consistent wind of every hour, in order, then the steady solve of every
    hour, in order. The table has every hour's first wind before the first solve starts. An hour with a row is given
    a new one only when its decks, terrain or parents have changed or, with a.retry, when it has no wind, was
    aborted, its patch was stopped, or its steady patch has not been compared. Returns the rows."""
    import fcntl
    request = read(folder)
    with open(os.path.join(folder, "hours.lock"), "w") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError:
            raise CaseError(f"--run: {folder} is being run already")
        cases = [os.path.join(folder, h["name"]) for h in request["hours"]]
        for case in cases:                         # before any hour is run
            check(case)
        keep = lambda case, row: write_json(os.path.join(case, "verdict.json"), dict(row, state=state_hash(case)))
        kept = [kept_row(case) for case in cases]
        rows = [row for row, _ in kept]            # the table keeps the rows of the hours that are not run again

        def gone(i):
            rows[i] = None
            write_table(folder, rows)

        print("the mass-consistent wind of every hour", flush=True)
        for i, (h, case) in enumerate(zip(request["hours"], cases)):
            row, state = kept[i]
            # --retry: the hours that have no wind, were aborted, whose patch was stopped (one that ran to its last
            # iteration is run again when its deck is given more), or whose steady patch could not be compared
            again = a.retry and row is not None and (
                row["wind"] == NONE or row["verdict"] == ABORTED
                or row["verdict"] == NOT_STEADY and not os.path.exists(os.path.join(case, "patch.done"))
                or row["verdict"] in (STEADY, WITH_CARE) and row["wind"] != SOLVE)
            if row is None or state != state_hash(case) or again:
                row = dict(valid_utc=h["valid"], lead=h["lead"], **first_wind(case, a, lambda: gone(i)))
                keep(case, row)
                print(line(row), flush=True)
            else:
                print(line(row) + "  (present)", flush=True)
            rows[i] = row
            write_table(folder, rows)
        if any(row["verdict"] == PENDING for row in rows):
            print("the steady solve of every hour", flush=True)
        for case, row in zip(cases, rows):
            if row["verdict"] != PENDING:
                continue
            solved_wind(case, a, row)
            keep(case, row)
            print(line(row), flush=True)
            write_table(folder, rows)
    return rows


def line(row):
    wind = "no wind" if row["wind"] == NONE else "10 m wind %.2f m/s (HRRR %.2f)%s" % (
        row["steer_10m"], row["hrrr_10m"], ", mass-consistent" if row["wind"] == FAST else "")
    verdict = "solve pending" if row["verdict"] == PENDING else row["verdict"]
    count = f" after {row['iterations']} iterations" if row["iterations"] != "" else ""
    return f"{row['valid_utc']} UTC: {verdict}{count}; {wind}" + (f"; {row['note']}" if row["note"] else "")


def write_table(folder, rows):
    """hours.csv, whole or not at all; an hour without a row (None) has no line."""
    path = os.path.join(folder, "hours.csv")
    with open(path + ".part", "w", newline="") as f:
        w = csv.DictWriter(f, COLUMNS)
        w.writeheader()
        w.writerows(row for row in rows if row is not None)
    os.replace(path + ".part", path)


def table(folder):
    """The rows of the hours that have been run; hours.csv is written from them."""
    rows = []
    for h in read(folder)["hours"]:
        row = kept_row(os.path.join(folder, h["name"]))[0]
        if row is not None:
            rows.append(row)
    write_table(folder, rows)
    return rows


def summary(rows, hours):
    n = lambda key, value: sum(r[key] == value for r in rows)
    return (f"{len(rows)} of {hours} hours run: {n('verdict', STEADY)} steady, {n('verdict', WITH_CARE)} steady with "
            f"care, {n('verdict', NOT_STEADY)} not steady, "
            f"{n('verdict', ABORTED)} aborted, {n('verdict', PENDING)} with the solve pending; wind from the solve in "
            f"{n('wind', SOLVE)}, mass-consistent in {n('wind', FAST)}, none in {n('wind', NONE)}")
