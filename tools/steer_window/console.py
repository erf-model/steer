"""Running a written case without the window and without bash (make_steer_case.py --run): the steps of runplan.steps,
each under subprocess, its output in the step's log.txt. No Qt."""
import os
import re
import subprocess
import sys

from steer_case import smooth_retry

from .runplan import RunError, collect_library, command, steps

CTRL_C = 0xC000013A            # the status Windows gives a program that Ctrl+C ended
VERDICT = re.compile(r"^steer: .*\bafter \d+ (?:joint )?iterations")


def verdict(log):
    """The last line of a log that says how the run ended ('' when it holds none)."""
    last = ""
    with open(log, encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if VERDICT.match(line) and "loose stop" not in line:      # not a coarse level's own stop
                last = line.strip()
    return last


def run(case_dir, runs, steer, ranks, launcher, skip_finished=True, say=print):
    """:func:`_run`, with a last line that names the runs that ended but are not steady, also when a later one fails."""
    not_steady = []
    ok = _run(case_dir, runs, steer, ranks, launcher, skip_finished, say, not_steady)
    if not_steady:
        say("warning: not steady: %s" % "; ".join(not_steady))
    return ok


def _run(case_dir, runs, steer, ranks, launcher, skip_finished, say, not_steady):
    """Run every step of the case in run.sh's order; ``say`` gets a line per step. True when all ended with status 0.
    The first step that does not ends the run, as in run.sh, unless a retry on smoother ground follows
    (terrain.smooth_retries); Ctrl+C ends the step that runs."""
    process = step = None
    try:
        for step in steps(case_dir, runs, skip_finished, say):
            say("%s: running, log in %s" % (step.label, step.log))
            program, args = command(steer, step.args, ranks, launcher)
            with open(step.log, "wb") as log:
                try:
                    process = subprocess.Popen([program] + args, cwd=step.cwd, stdin=subprocess.DEVNULL, stdout=log,
                                               stderr=subprocess.STDOUT)
                except OSError as err:
                    say("%s: %s did not start (%s, run.ranks = %d): %s"
                        % (step.label, program, "run.mpi_launcher" if ranks > 1 else "run.executable", ranks, err))
                    return False
                code = process.wait()
            if code == CTRL_C and sys.platform.startswith("win"):
                raise KeyboardInterrupt
            # runplan.steps asks for this; a signal's number is negative here, and a shell gives 128 more than it
            step.status = 128 - code if code < 0 else code
            if step.may_fail and smooth_retry.failed(step.cwd, step.status):
                continue
            if code != 0:
                say("%s: ended with status %d (see %s)" % (step.label, code, step.log))
                return False
            ended = verdict(step.log)
            say("%s: %s" % (step.label, ended or "ended with status 0"))
            # the column only has to give its table: it stops at its iteration limit as a rule
            if "diverged" in ended or "not steady" in ended and os.path.basename(step.cwd) != "column":
                not_steady.append(step.label)
    except KeyboardInterrupt:                    # on Windows it can arrive after the wait: STEER gets the key press too
        if process is not None and process.poll() is None:
            process.terminate()
            process.wait()
        say("%s: stopped (Ctrl+C)" % (step.label if step is not None else "run"))
        return False
    except (RunError, OSError, ValueError) as err:
        say(str(err))
        return False
    note = collect_library(case_dir)
    if note:
        say(note)
    return True
