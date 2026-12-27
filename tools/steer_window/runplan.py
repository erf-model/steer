"""The steps of a case's run, in run.sh's order, and where steer is (no Qt).

For each wind direction: the column run (column/, when the wind is geostrophic), then the terrain run, then each
nested patch from the newest checkpoint the terrain run wrote, or the run that adds the slope wind to it. :func:`steps` is a generator: the window starts
each step it yields and asks for the next when the step has ended with status 0, so a step can use what the
step before it wrote (the column's geostrophic wind, the parent's checkpoint), as run.sh does.
"""
import os
import re
import shlex
import shutil
import sys

from steer_case import library, resume, slope_wind, smooth_retry, wind_grid
from steer_case.builder import COLUMN_TABLE
from steer_case.errors import CaseError

from .logparse import column_wind

PARENT_START = ".parent_start"


class RunError(Exception):
    """A step cannot start: what the step before it should have written is missing."""


class Step:
    def __init__(self, label, cwd, args):
        self.label = label
        self.cwd = cwd
        self.args = args              # steer's arguments: the deck and key=value
        self.log = os.path.join(cwd, "log.txt")
        self.status = 0               # what steer returned: set by the runner before it asks for the next step
        self.may_fail = False         # a retry follows when steer returns an error (terrain.smooth_retries)


def newest_checkpoint(folder, prefix, since=None):
    """The name of the checkpoint ``<prefix><step>`` in ``folder`` with the highest step (by number, as run.sh:
    chk100000 after chk99999), among those modified at or after ``since`` (seconds), or None."""
    best, best_step = None, -1
    pattern = re.compile(re.escape(prefix) + r"(\d+)$")
    for name in os.listdir(folder):
        m = pattern.match(name)
        path = os.path.join(folder, name)
        if not m or not os.path.isdir(path):
            continue
        if since is not None and os.path.getmtime(path) < since:
            continue
        step = int(m.group(1))
        if step > best_step:
            best, best_step = name, step
    return best


def steps(case_dir, runs, skip_finished=True, note=None):
    """Yield the Steps of the case written in ``case_dir``; ``runs`` is the builder's Result.runs. With
    ``skip_finished`` (run.resume) a direction that holds its answer for the current decks is skipped, as run.sh
    skips it (steer_case/resume.py), and ``note`` (a callable) gets a line saying so."""
    for run in runs:
        base = os.path.normpath(os.path.join(case_dir, run["dir"]))
        if skip_finished and resume.finished(base, run):
            if note is not None:
                note("%s: finished earlier with these decks and data files, skipped (run.resume = false runs it again)" % run["label"])
            continue
        try:
            resume.start(base, run)
        except FileNotFoundError as err:          # a deck of the direction is missing
            raise RunError("%s: %s; write the case again" % (run["label"], err))
        except OSError as err:                    # an old log held open by another program
            raise RunError("%s: %s" % (run["label"], err))
        extra = []
        if run["column"]:
            yield Step("%s: column" % run["label"], os.path.join(base, "column"), ["inputs"])
            guess = os.path.join(base, COLUMN_TABLE)
            if not (os.path.isfile(guess) and os.path.getsize(guess) > 0):
                raise RunError("the column run wrote no %s (see column/log.txt)" % COLUMN_TABLE)
            if run["wind_from_column"]:
                with open(os.path.join(base, "column", "log.txt"), encoding="utf-8", errors="replace") as handle:
                    wind = column_wind(handle.read())
                if wind is None:
                    raise RunError("no geostrophic wind in %s" % os.path.join(base, "column", "log.txt"))
                extra = ["forcing.ug=%s" % wind[0], "forcing.vg=%s" % wind[1]]
        if run.get("wind_grid"):
            for name in ("chk00000", "plt00000"):     # of an earlier run; STEER would keep them under other names
                shutil.rmtree(os.path.join(base, wind_grid.FOLDER, name), ignore_errors=True)
            yield Step("%s: the parent run" % run["label"], os.path.join(base, wind_grid.FOLDER), ["inputs"])
            try:
                wind_grid.fill(base)
            except CaseError as err:
                raise RunError("; ".join(err.problems))
        for name in run.get("own_output", ()):        # of an earlier run without a solve, as run.sh
            shutil.rmtree(os.path.join(base, name), ignore_errors=True)
        since = None
        if run["patches"] or run.get("slope_wind"):
            marker = os.path.join(base, PARENT_START)  # the patches take a checkpoint this run writes
            with open(marker, "w", encoding="utf-8"):
                pass
            since = os.path.getmtime(marker)
        retries = run.get("smooth_retries", 0)
        if retries:
            smooth_retry.clear(base)
        for level in range(retries + 1):
            step = Step(run["label"] + (": smoother ground, retry %d" % level if level else ""), base,
                        [smooth_retry.deck_name(level) if level else "inputs"] + extra)
            step.may_fail = level < retries
            yield step
            if level == retries or not smooth_retry.failed(base, step.status):
                break
            smooth_retry.set_aside(base, level + 1)
            if note is not None:
                note("%s: the run failed (%s/log.txt); again on smoother ground (terrain.smooth_retries)"
                     % (run["label"], smooth_retry.folder_name(level + 1)))
        if run["patches"] or run.get("slope_wind"):
            parent = newest_checkpoint(base, run["chk"], since)
            if parent is None:
                raise RunError("the run in %s wrote no checkpoint %s* (see its log.txt)" % (base, run["chk"]))
            if run.get("slope_wind"):              # added to the solved wind, as run.sh
                step = Step("%s: the slope wind" % run["label"], base, [slope_wind.DECK, "io.restart=%s" % parent])
                step.log = os.path.join(base, slope_wind.LOG)
                yield step
            for patch in run["patches"]:
                yield Step("%s: patch %s" % (run["label"], patch), os.path.join(base, "nest_" + patch),
                           ["inputs", "bc.nest_parent=../%s" % parent] + extra)


def collect_library(case_dir):
    """After the last step: library.json and the case summary's Library section for a geostrophic drive, as run.sh
    writes them (steer_case/library.py). Returns a line for the log ('' when the drive has no column run)."""
    if not library.is_geostrophic(case_dir):
        return ""
    try:
        path = library.write(case_dir, library.collect(case_dir))
    except (library.CaseError, OSError, ValueError, KeyError) as err:
        problems = err.problems if isinstance(err, library.CaseError) else [str(err)]
        return "library.json not written: %s" % "; ".join(problems)
    return "wrote %s" % path


def find_steer(executable, case_dir, frozen_dir=None, given=True):
    """The steer to run, or None. ``run.executable`` (a path, relative to the case folder, or a name on PATH) when
    the case gives it (``given``); a frozen window (PyInstaller) then falls back to the steer beside its own exe.
    When the case leaves run.executable at its default, the steer beside the frozen exe comes first."""
    exe = "steer.exe" if sys.platform.startswith("win") else "steer"
    bundled = os.path.join(frozen_dir, exe) if frozen_dir is not None else None

    def named():
        if not executable:
            return None
        if os.path.dirname(executable):
            path = executable if os.path.isabs(executable) else os.path.join(case_dir, executable)
            return path if os.path.isfile(path) else None
        return shutil.which(executable)

    if bundled is not None and not given and os.path.isfile(bundled):
        return bundled
    found = named()
    if found is None and bundled is not None and os.path.isfile(bundled):
        return bundled
    return found


def refuse_ranks(steer, frozen_dir, ranks):
    """Why a packed program does not run its own steer on several ranks ('' when it may): that steer has no MPI, so a
    launcher would start copies that write the same files."""
    if ranks > 1 and frozen_dir is not None and os.path.realpath(os.path.dirname(steer)) == os.path.realpath(frozen_dir):
        return "run.ranks = %d: the steer of this package has no MPI; use 1, or give run.executable" % ranks
    return ""


def command(steer, args, ranks, launcher):
    """(program, arguments) of one step: steer alone with one rank, else under the MPI launcher of run.mpi_launcher
    ({ranks} replaced), as run.sh."""
    if ranks <= 1:
        return steer, list(args)
    windows = sys.platform.startswith("win")
    words = shlex.split(launcher.replace("{ranks}", str(ranks)), posix=not windows)
    if windows:                                   # posix=False keeps the quotes of "C:\Program Files\...\mpiexec.exe"
        words = [w[1:-1] if len(w) > 1 and w[0] == w[-1] == '"' else w for w in words]
    if not words:
        return steer, list(args)
    return words[0], words[1:] + [steer] + list(args)
