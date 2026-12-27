"""Run a failed direction again on smoother ground (``terrain.smooth_retries``), as WindNinja's momentum solver does.

The case tool writes, beside the case's own deck and ground, one deck and one ground per retry: ``inputs_smooth1`` with
``terrain_smooth1.xyz`` and so on. run.sh and the set-up window start the next one when a run fails: STEER ends with an
error (a mesh with inverted cells, a field that is not finite) or with the verdict ``diverged``. A run that is only
``not steady`` has not failed. The log of a failed try and the plotfiles and checkpoints it names go to the folder
``failed_try<N>``, so that the case folder holds the answer of the last try alone.

Each retry smooths the ground of the try before: the mean over a square of (2 d + 1) cells of the mesh, d = 1, 1 and 2
for the first, second and third retry (WindNinja's int((N + 1) / 2)), on the raster's own points before they are
thinned. The mesh does not change.

    half_widths(level, cell, spacing)      half the square's side in points, for each smoothing up to ``level``
    mean(values, half_x, half_y)           the mean over the square around each point
    failed(folder, status)                 whether the run that ended with ``status`` counts as failed
    set_aside(folder, attempt), clear(folder)      a failed try's log and output into its folder; those folders removed
"""
import os
import re
import shutil

import numpy as np

MOST = 3
STOPPED = (126, 127, 130, 137, 143)                    # not run, not found, interrupted, killed, ended: no retry


def deck_name(level):
    return "inputs_smooth%d" % level


def terrain_name(level):
    return "terrain_smooth%d.xyz" % level


def folder_name(attempt):
    """The folder of the failed try ``attempt`` (1: the ground as it is)."""
    return "failed_try%d" % attempt


def cells(level):
    """The side, in mesh cells, of the square of the retry ``level``."""
    return 2 * ((level + 1) // 2) + 1


def half_widths(level, cell, spacing):
    """The half-widths, in points ``spacing`` apart (at least 1), of the squares of the retries 1 to ``level``."""
    return [max(1, int((cells(n) * cell / spacing - 1.0) / 2.0 + 0.5)) for n in range(1, level + 1)]


def _sums(a, half, axis):
    """Sums of ``a`` over ``half`` points either side along an axis, less at its ends."""
    total = np.cumsum(a, axis=axis)
    n = a.shape[axis]
    total = np.concatenate([np.zeros_like(np.take(total, [0], axis=axis)), total], axis=axis)
    hi = np.minimum(np.arange(n) + half + 1, n)
    lo = np.maximum(np.arange(n) - half, 0)
    return np.take(total, hi, axis=axis) - np.take(total, lo, axis=axis)


def mean(values, half_x, half_y):
    """The mean of ``values`` (rows along y) over the points within half_x and half_y of each; points with no data are
    left out of the mean and stay without."""
    known = np.isfinite(values)
    if not known.any():
        return values
    level = float(values[known].mean())
    z = np.where(known, values - level, 0.0)
    total, count = (_sums(_sums(a, half_x, 1), half_y, 0) for a in (z, known.astype(float)))
    return np.where(known, total / np.maximum(count, 1.0) + level, np.nan)


def diverged(log):
    """Whether the last verdict in the log is STEER's ``diverged``."""
    from .resume import VERDICT
    last = None
    if os.path.isfile(log):
        with open(log, encoding="utf-8", errors="replace") as handle:
            for line in handle:
                m = VERDICT.match(line)
                if m:
                    last = m.group(1)
    return last == "diverged"


def failed(folder, status):
    return (status != 0 and status not in STOPPED) or (status == 0 and diverged(os.path.join(folder, "log.txt")))


def clear(folder):
    """Removes what the failed tries of an earlier run left."""
    for n in range(1, MOST + 1):
        shutil.rmtree(os.path.join(folder, folder_name(n)), ignore_errors=True)


def set_aside(folder, attempt):
    """Moves the log of the failed try ``attempt`` and the output it names into the try's folder, as run.sh does."""
    log, away = os.path.join(folder, "log.txt"), os.path.join(folder, folder_name(attempt))
    os.mkdir(away)
    with open(log, encoding="utf-8", errors="replace") as handle:
        written = re.findall(r"^steer: wrote ([^/\n]+)$", handle.read(), re.M)
    for name in written:
        if os.path.exists(os.path.join(folder, name)):
            os.replace(os.path.join(folder, name), os.path.join(away, name))
    os.replace(log, os.path.join(away, "log.txt"))


def shell_function():
    """diverged() for run.sh: the test of :func:`diverged`."""
    return ["diverged() {      # the last verdict of a log is STEER's diverged (tools/steer_case/smooth_retry.py)",
            "  LC_ALL=C awk '/^steer: (joint run: [^ ]+ )?(steady|not steady|diverged|unsteady run ended) after [0-9]+ "
            "(joint )?iterations/ {d = ($0 ~ /^steer: (joint run: [^ ]+ )?diverged /)} END {exit !d}' \"$1\"",
            "}",
            ""]


def shell_loop(label, retries, extra):
    """The lines of run.sh that run a direction, with its retries."""
    lines = ["  trap 'exit 130' INT      # Ctrl-C ends the run: STEER and mpiexec return a plain error then",
             "  deck=inputs; n=0; rm -rf %s" % " ".join(folder_name(n) for n in range(1, MOST + 1)),
             "  while :; do",
             "    status=0",
             '    $MPI "$STEER" "$deck"%s "$@" > log.txt || status=$?' % extra,
             "    case $status in 0) diverged log.txt || break; why='diverged';;",
             "      %s) exit $status;;      # not found or stopped: no retry" % "|".join("%d" % s for s in STOPPED),
             '      *) why="ended with status $status";; esac',
             '    [ "$n" -lt %d ] || { echo "run.sh: %s: the run $why, also on the smoothest ground (see log.txt)" >&2; '
             "exit $status; }" % (retries, label),
             "    n=$((n + 1)); deck=inputs_smooth$n; mkdir failed_try$n",
             "    awk '/^steer: wrote [^\/]+$/ {print substr($0, 14)}' log.txt | while IFS= read -r f; do",
             '      if [ -e "$f" ]; then mv "$f" failed_try$n/; fi',
             "    done",
             "    mv log.txt failed_try$n/",
             '    echo "run.sh: %s: the run $why (failed_try$n/log.txt); again on smoother ground, terrain_smooth$n.xyz '
             '(terrain.smooth_retries)" >&2' % label,
             "  done",
             "  trap - INT"]
    return lines
