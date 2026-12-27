#!/usr/bin/env python3
"""One-line mutants of what the Windows package adds to the tools: each must make test_steer_package.py fail.

    python3 tools/package_mutants.py          (needs PySide6 and matplotlib for the mutants of the window)

It works on copies of the files in temporary folders, several at a time. Exit status 1 when a mutant survives or does not apply.
"""
import concurrent.futures
import os
import shutil
import subprocess
import sys
import tempfile

ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
CONSOLE, CASE = "tools/steer_window/console.py", "tools/make_steer_case.py"
GUI, LICENSES = "tools/steer_gui.py", "packaging/windows/collect_licenses.py"
MUTANTS = [
    ("P1 a failed step does not end the run", CONSOLE, "            if code != 0:", "            if code < 0:"),
    ("P2 stderr not in the log", CONSOLE, "stderr=subprocess.STDOUT", "stderr=subprocess.DEVNULL"),
    ("P3 the step runs in the caller's folder", CONSOLE, "cwd=step.cwd, ", ""),
    ("P4 a coarse level's stop taken as the verdict", CONSOLE, ' and "loose stop" not in line', ""),
    ("P5 run.resume ignored", CASE, 'options["resume"], lambda', "True, lambda"),
    ("P6 a failed run exits 0", CASE, "return 0 if run_written(result, raw) else 3", "return 0 if run_written(result, raw) else 0"),
    ("P7 runs without --run", CASE, "    if args.run:\n        return 0", "    if True:\n        return 0"),
    ("P8 the packed steer wins over run.executable", CASE, 'given=(raw.get("run") or {}).get("executable") is not None',
     "given=False"),
    ("P9 the packed steer not looked for", CASE, "os.path.dirname(sys.executable) if getattr", "None if getattr"),
    ("P10 the window exits 0 after a failed run", GUI, "leave(1, ", "leave(0, "),
    ("P11 the window waits after a refusal", GUI, "elif page._ground_task is None:", "elif False:"),
    ("P12 the window does not press Run", GUI, "        page.start()  ", "        pass  "),
    ("P13 a package without a licence text passes", LICENSES, "        if not found:", "        if False:"),
    ("P14 an empty licence text passes", LICENSES, " or os.path.getsize(path) == 0", ""),
    ("P15 no byte-order mark", LICENSES, 'encoding="utf-8-sig"', 'encoding="utf-8"'),
    ("P16 the LGPL text left out", LICENSES, 'os.path.join(HERE, "licenses", "*.txt")', 'os.path.join(HERE, "licenses", "G*.txt")'),
    ("P17 --run accepted with --dry-run", CASE, "    if args.run and args.dry_run:", "    if False:"),
    ("P18 --run accepted with --collect", CASE, ', ("--run", args.run)', ""),
    ("P19 the step's output not kept", CONSOLE, 'open(step.log, "wb")', 'open(os.devnull, "wb")'),
    ("P20 a run that is not steady is not named", CONSOLE, "                not_steady.append(step.label)", "                pass"),
    ("P21 Ctrl+C leaves the step running", CONSOLE, "            process.terminate()\n", ""),
    ("P22 the launcher not named", CONSOLE, '"run.mpi_launcher" if ranks > 1 else "run.executable"', '"run.executable"'),
    ("P23 the packed steer started on several ranks", CASE, "    if refused:", "    if False:"),
    ("P24 a result that is not drawn passes", GUI, "            leave(3, \"the result", "            leave(0, \"the result"),
    ("P25 the ERF licence left out", LICENSES, '"ERF.txt"', '"erf-licence.txt"'),
    ("P26 run.sh named in the package", "tools/steer_case/builder.py", 'if getattr(sys, "frozen", False):', "if False:"),
    ("P27 no retry on smoother ground", CONSOLE, "if step.may_fail and smooth_retry.failed(step.cwd, step.status):", "if False:"),
    ("P28 the step's status not passed on", CONSOLE, "step.status = 128 - code if code < 0 else code", "pass"),
    ("P29 a killed run is tried again", CONSOLE, "128 - code if code < 0 else code", "code"),
    ("P30 a diverged run is not named", CONSOLE, '"diverged" in ended or ', ""),
    ("P31 licence texts not looked for", LICENSES, 'WORDS = ("licen", ', 'WORDS = ('),
    ("P33 a map without wind passes", GUI, "page.map.field is not None", "True"),
    ("P34 the last result taken for that of a failed run", GUI, "if why or project.status", "if project.status"),
    ("P35 a column at its limit is a warning", CONSOLE, ' and os.path.basename(step.cwd) != "column"', ""),
    ("P36 the option without its folder", GUI, 'elif "--run-and-close" in argv:', "elif False:"),
    ("P37 pictures that are not saved pass", GUI, "mapped and plotted and saved", "mapped and plotted"),
    ("P32 the plots not looked at", GUI, '        page.look("plots")\n', ""),
]


def tests(root):
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", QT_QPA_PLATFORM="offscreen")
    return subprocess.run([sys.executable, "-m", "unittest", "test_steer_package"], cwd=os.path.join(root, "tools"), env=env,
                          capture_output=True, text=True, timeout=300)


def copy_tree(root):
    for name in ("tools", "packaging", "extern_erf"):
        shutil.copytree(os.path.join(ROOT, name), os.path.join(root, name), ignore=shutil.ignore_patterns("__pycache__"))
    os.makedirs(os.path.join(root, "Tests"))
    shutil.copy(os.path.join(ROOT, "Tests", "inputs_reference"), os.path.join(root, "Tests"))


def try_mutant(mutant):
    """(a line for the report, True when the tests failed) of one mutant, in its own copy of the files."""
    name, rel, old, new = mutant
    with tempfile.TemporaryDirectory() as root:
        copy_tree(root)
        path = os.path.join(root, rel)
        with open(path, encoding="utf-8") as handle:
            text = handle.read()
        if text.count(old) != 1:
            return "NOT APPLIED %s (%d matches)" % (name, text.count(old)), False
        with open(path, "w", encoding="utf-8") as handle:
            handle.write(text.replace(old, new))
        killed = tests(root).returncode != 0
    return "%s %s" % ("killed  " if killed else "SURVIVED", name), killed


def main():
    with tempfile.TemporaryDirectory() as root:
        copy_tree(root)
        clean = tests(root)
    if clean.returncode != 0:
        sys.exit("the tests fail without a mutant:\n" + clean.stderr)
    with concurrent.futures.ThreadPoolExecutor(max(1, (os.cpu_count() or 2) // 2)) as pool:
        results = list(pool.map(try_mutant, MUTANTS))
    for line, _ in results:
        print(line)
    bad = sum(not killed for _, killed in results)
    print("%d mutants, %d not killed" % (len(MUTANTS), bad))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
