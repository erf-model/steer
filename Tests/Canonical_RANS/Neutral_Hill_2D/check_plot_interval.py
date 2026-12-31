#!/usr/bin/env python3
"""steady.plot_interval on the steady 2-D hill.

    check_plot_interval.py -- LAUNCHER... STEER DECK [FLAGS ...]

DECK is Tests/Canonical_RANS/Neutral_Hill_2D/inputs_steady_hill2d_restart. The
script runs it from the log-law first guess, each run in its own directory
under the current one (emptied first):

    every5/  12 iterations with steady.plot_interval = 5
    plain/   12 iterations without the key
    ten/     10 iterations without the key
    every4/  12 iterations with steady.plot_interval = 4
    again/   5 iterations with steady.plot_interval = 4, then a restart from their checkpoint to 12

It checks:
  - every5/ holds the plotfiles of iterations 5, 10 and 12 and no other, and its log names each once;
  - every4/ holds those of iterations 4, 8 and 12: the last iteration, a multiple of the interval, is
    written once, by the end of the run;
  - the plotfile of iteration 10 in every5/ is byte for byte the last plotfile of ten/: the file is the
    state after that iteration;
  - the last plotfile and the checkpoint's fields in every5/ are byte for byte those of plain/: the key
    does not change the run;
  - the restart writes the plotfiles of iterations 8 and 12: the count goes on from the checkpoint's
    iteration, and the plotfile of iteration 8 is byte for byte every4/'s.
The exit code is the verdict.
"""
import filecmp
import glob
import os
import re
import shutil
import subprocess
import sys


def run(cmd, where, extra, clean=True):
    if clean:
        shutil.rmtree(where, ignore_errors=True)
        os.makedirs(where)
    p = subprocess.run(cmd + ["init.first_guess=profile"] * clean + extra, cwd=where, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, universal_newlines=True)
    if p.returncode != 0:
        sys.stdout.write(p.stdout)
        raise SystemExit(f"check_plot_interval: the run in {where} exited with status {p.returncode}")
    return p.stdout


def same(a, b):
    """Every file of the two directories, byte for byte."""
    c = filecmp.dircmp(a, b)
    files = c.left_only + c.right_only + c.funny_files
    files += filecmp.cmpfiles(a, b, c.common_files, shallow=False)[1]
    return not files and all(same(os.path.join(a, d), os.path.join(b, d)) for d in c.common_dirs)


def main(argv):
    if len(argv) < 4 or argv[1] != "--":
        raise SystemExit(__doc__)
    cmd = argv[2:]
    bad = []

    def check(good, what):
        print(("ok    " if good else "FAIL  ") + what)
        if not good:
            bad.append(what)

    logs = {"every5": run(cmd, "every5", ["steady.max_iterations=12", "steady.plot_interval=5"]),
            "plain": run(cmd, "plain", ["steady.max_iterations=12"]),
            "ten": run(cmd, "ten", ["steady.max_iterations=10"]),
            "every4": run(cmd, "every4", ["steady.max_iterations=12", "steady.plot_interval=4"])}
    first = run(cmd, "again", ["steady.max_iterations=5", "steady.plot_interval=4"])
    chk5 = os.path.basename(glob.glob(os.path.join("again", "*chk00005"))[0])
    logs["again"] = first + run(cmd, "again", ["steady.max_iterations=12", "steady.plot_interval=4", "io.restart=" + chk5],
                                clean=False)
    plots = {w: sorted(int(p[-5:]) for p in glob.glob(os.path.join(w, "*plt[0-9]*")) if re.search(r"plt\d{5}$", p))
             for w in logs}
    prefix = os.path.basename(glob.glob(os.path.join("plain", "*plt00012"))[0])[:-5]
    name = lambda where, n, kind="plt": os.path.join(where, prefix.replace("plt", kind) + "%05d" % n)
    wrote = lambda w: [int(n) for n in re.findall(r"steer: wrote \S*plt(\d{5})", logs[w])]
    check(plots["every5"] == [5, 10, 12] and wrote("every5") == [5, 10, 12], f"interval 5: plotfiles {plots['every5']}, "
          f"log {wrote('every5')} (5, 10, 12)")
    check(plots["every4"] == [4, 8, 12] and wrote("every4") == [4, 8, 12], f"interval 4: plotfiles {plots['every4']}, "
          f"log {wrote('every4')} (4, 8, 12)")
    check(plots["plain"] == [12] and plots["ten"] == [10], "without the key: the last plotfile only")
    check(plots["again"] == [4, 5, 8, 12] and wrote("again") == [4, 5, 8, 12], f"5 iterations, then a restart to 12, "
          f"interval 4: plotfiles {plots['again']}, log {wrote('again')} (4, 5, 8, 12)")
    if not bad:
        check(same(name("every5", 10), name("ten", 10)), "the plotfile of iteration 10 is the 10-iteration run's last")
        check(same(name("every5", 12), name("plain", 12)), "the last plotfile is the run's without the key")
        chk = [name(w, 12, "chk") for w in ("every5", "plain")]
        levels = [os.path.join(c, "Level_0") for c in chk]
        check(os.path.isdir(levels[0]) and same(*levels), "the checkpoint's fields are the run's without the key")
        check(not same(name("every5", 5), name("ten", 10)), "the plotfiles of iterations 5 and 10 differ")
        check(same(name("again", 8), name("every4", 8)), "the restart's plotfile of iteration 8 is the straight run's")
    if bad:
        raise SystemExit("check_plot_interval: %d check(s) failed" % len(bad))
    print("check_plot_interval: all checks passed")


if __name__ == "__main__":
    main(sys.argv)
