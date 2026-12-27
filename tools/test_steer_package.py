"""Tests of what the Windows package adds to the tools (CTest steer_package_selftest): make_steer_case.py --run
(steer_window/console.py), steer_gui.py --run-and-close, and packaging/windows/collect_licenses.py.

STEER is a stand-in here: a Python script, started through run.mpi_launcher, that notes where and how it was called
and writes a log as STEER does. The package itself is built, installed and run by
.github/workflows/windows-installer.yml.

    cd tools && python3 -m unittest -v test_steer_package
"""
import contextlib
import importlib.util
import io
import os
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

HERE = os.path.dirname(os.path.abspath(__file__))
PACKAGING = os.path.join(HERE, "..", "packaging", "windows")
sys.path.insert(0, HERE)

import yaml  # noqa: E402

import make_steer_case  # noqa: E402
import test_steer_library as library_tests  # noqa: E402
import test_steer_projects as projects_tests  # noqa: E402
from steer_window import console, project  # noqa: E402
from test_steer_case import write_hill  # noqa: E402

try:
    import PySide6  # noqa: F401
    import matplotlib  # noqa: F401
    HAVE_QT = True
except ImportError:
    HAVE_QT = False

STUB = """\
import os, sys
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "calls.txt"), "a") as out:
    out.write("%s %s\\n" % (os.path.basename(os.getcwd()), " ".join(sys.argv[1:])))
print("steer: level 1: loose stop after 5 iterations")
if os.path.basename(os.getcwd()) == os.environ.get("STUB_FAILS"):
    sys.stderr.write("stand-in: failed\\n")
    sys.exit(7)
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "calls.txt")) as calls:
    tries = len(calls.readlines())
if tries <= int(os.environ.get("STUB_TRIES", 0)):
    if os.environ["STUB_ENDS"] == "diverged":
        print("steer: diverged after 3 iterations (3 over the run)")
        sys.exit(0)
    if os.environ["STUB_ENDS"].startswith("-"):
        os.kill(os.getpid(), -int(os.environ["STUB_ENDS"]))
    sys.exit(int(os.environ["STUB_ENDS"]))
if os.path.basename(os.getcwd()) == os.environ.get("STUB_UNSTEADY"):
    print("steer: not steady after 12 iterations (12 over the run)")
    sys.exit(0)
print("steer: steady after 12 iterations (12 over the run)")
os.makedirs("plt00012", exist_ok=True)
open(os.path.join("plt00012", "Header"), "w").close()
print("steer: wrote plt00012")
"""


class CaseFolder(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.dir = os.path.realpath(self._tmp.name)
        with open(os.path.join(self.dir, "stub.py"), "w", encoding="utf-8") as out:
            out.write(STUB)
        self.raw = {"case": {"name": "two"}, "domain": {"half_width": 400.0, "top": 400.0},
                    "mesh": {"cell_size": 50.0, "layers": 8, "first_layer": 10.0},
                    "wind": {"speed": 8.0, "height": 10.0, "directions": [270.0, 285.0]},
                    "surface": {"roughness": 0.03},
                    "run": {"executable": "../stub.py", "ranks": 2, "mpi_launcher": '"%s"' % sys.executable}}
        self.save()

    def save(self):
        self.path = os.path.join(self.dir, "case.yaml")
        with open(self.path, "w", encoding="utf-8") as out:
            yaml.safe_dump(self.raw, out)

    def main(self, *options):
        """(exit status, stdout, stderr) of make_steer_case.py on the case."""
        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            try:
                code = make_steer_case.main([self.path] + list(options))
            except SystemExit as stop:
                code = stop.code
        return code, out.getvalue(), err.getvalue()

    def calls(self):
        path = os.path.join(self.dir, "calls.txt")
        if not os.path.isfile(path):
            return []
        with open(path) as handle:
            return handle.read().splitlines()

    def log(self, direction):
        with open(os.path.join(self.dir, "two", direction, "log.txt")) as handle:
            return handle.read()


class RunOptionTests(CaseFolder):
    def test_runs_every_direction_in_its_folder(self):
        code, out, _ = self.main("--run", "--quiet")
        self.assertEqual(code, 0)
        self.assertEqual(self.calls(), ["dir_270 inputs", "dir_285 inputs"])
        self.assertIn("steer: wrote plt00012", self.log("dir_285"))
        self.assertIn("wind from 270 degrees: steer: steady after 12 iterations (12 over the run)", out)

    def test_only_writes_without_the_option(self):
        self.assertEqual(self.main("--quiet")[0], 0)
        self.assertEqual(self.calls(), [])

    def test_failed_direction_ends_the_run(self):
        with mock.patch.dict(os.environ, STUB_FAILS="dir_270"):
            code, out, _ = self.main("--run", "--quiet")
        self.assertEqual(code, 3)
        self.assertEqual(self.calls(), ["dir_270 inputs"])
        self.assertIn("ended with status 7", out)
        self.assertIn("stand-in: failed", self.log("dir_270"))      # stderr is in the log too

    def test_finished_directions_are_skipped_as_in_run_sh(self):
        self.main("--run", "--quiet")
        code, out, _ = self.main("--run", "--quiet", "--overwrite")
        self.assertEqual((code, len(self.calls())), (0, 2))
        self.assertEqual(out.count("skipped"), 2)
        self.assertEqual(self.main("--run", "--quiet", "--overwrite", "--set", "run.resume=false")[0], 0)
        self.assertEqual(len(self.calls()), 4)

    def test_missing_steer(self):
        self.raw["run"]["executable"] = "../no_such_steer"
        self.save()
        code, _, err = self.main("--run", "--quiet")
        self.assertEqual(code, 3)
        self.assertIn("run.executable = ../no_such_steer is not a file", err)
        self.assertTrue(os.path.isfile(os.path.join(self.dir, "two", "dir_270", "inputs")))

    def test_launcher_that_does_not_start_is_named(self):
        self.raw["run"]["mpi_launcher"] = "no_such_mpiexec_9f3 -n {ranks}"
        self.save()
        code, out, _ = self.main("--run", "--quiet")
        self.assertEqual(code, 3)
        self.assertRegex(out, r"wind from 270 degrees: no_such_mpiexec_9f3 did not start \(run.mpi_launcher, run.ranks = 2\)")

    def test_run_that_is_not_steady_is_named(self):
        with mock.patch.dict(os.environ, STUB_UNSTEADY="dir_285"):
            code, out, _ = self.main("--run", "--quiet")
        self.assertEqual(code, 0)
        self.assertEqual(out.splitlines()[-1], "warning: not steady: wind from 285 degrees")

    def retried(self, ends, tries, retries=2):
        """--run of a raster case with terrain.smooth_retries whose first ``tries`` runs end with ``ends``."""
        write_hill(os.path.join(self.dir, "hill.asc"))
        self.raw["terrain"] = {"file": "hill.asc", "smooth_retries": retries}
        self.raw["domain"] = {"center": [504050.0, 4004050.0], "half_width": 400.0, "top": 1000.0}
        del self.raw["wind"]["directions"]
        self.raw["wind"]["direction"] = 270.0
        self.save()
        with mock.patch.dict(os.environ, STUB_ENDS=ends, STUB_TRIES=str(tries)):
            code, out, err = self.main("--run", "--quiet")
        self.assertNotEqual(code, 2, err)
        return code, out, [line.split()[-1] for line in self.calls()]

    def test_failed_run_is_tried_on_smoother_ground(self):
        code, out, decks = self.retried("7", 2)
        self.assertEqual((code, decks), (0, ["inputs", "inputs_smooth1", "inputs_smooth2"]), out)
        self.assertIn("again on smoother ground (terrain.smooth_retries)", out)
        self.assertIn("retry 2: steer: steady after 12 iterations", out)

    def test_diverged_run_is_tried_on_smoother_ground(self):
        code, out, decks = self.retried("diverged", 1)
        self.assertEqual((code, decks), (0, ["inputs", "inputs_smooth1"]), out)
        self.assertNotIn("not steady", out)

    def test_last_retry_that_fails_ends_the_run(self):
        code, out, decks = self.retried("7", 9)
        self.assertEqual((code, decks), (3, ["inputs", "inputs_smooth1", "inputs_smooth2"]), out)
        self.assertIn("ended with status 7", out)

    def test_last_retry_that_diverges_is_named(self):
        code, out, decks = self.retried("diverged", 9, retries=1)
        self.assertEqual((code, decks), (0, ["inputs", "inputs_smooth1"]), out)
        self.assertIn("warning: not steady: ", out.splitlines()[-1])

    @unittest.skipIf(sys.platform.startswith("win"), "no signals between programs")
    def test_killed_run_is_not_tried_again(self):
        code, out, decks = self.retried("-9", 9)
        self.assertEqual((code, decks), (3, ["inputs"]), out)

    def test_run_that_is_not_steady_is_named_when_a_later_one_fails(self):
        with mock.patch.dict(os.environ, STUB_UNSTEADY="dir_270", STUB_FAILS="dir_285"):
            code, out, _ = self.main("--run", "--quiet")
        self.assertEqual(code, 3)
        self.assertEqual(out.splitlines()[-1], "warning: not steady: wind from 270 degrees")

    def test_column_at_its_iteration_limit_is_no_warning(self):
        for sub in ("column", "main"):
            os.makedirs(os.path.join(self.dir, sub))
        steps = [console.steps.__globals__["Step"](sub, os.path.join(self.dir, sub), ["inputs"]) for sub in ("column", "main")]
        said = []
        with mock.patch.object(console, "steps", lambda *rest: iter(steps)), mock.patch.dict(os.environ, STUB_UNSTEADY="column"):
            self.assertTrue(console.run(self.dir, [], os.path.join(self.dir, "stub.py"), 2, '"%s"' % sys.executable, say=said.append))
        self.assertIn("column: steer: not steady after 12 iterations (12 over the run)", said)
        self.assertFalse([line for line in said if line.startswith("warning")])

    def test_ctrl_c_stops_the_step_and_the_run(self):
        with mock.patch.object(console.subprocess, "Popen") as popen:
            popen.return_value.wait.side_effect = [KeyboardInterrupt, 0]
            popen.return_value.poll.return_value = None
            code, out, _ = self.main("--run", "--quiet")
        self.assertEqual((code, popen.call_count), (3, 1))
        popen.return_value.terminate.assert_called_once_with()
        self.assertIn("wind from 270 degrees: stopped (Ctrl+C)", out)

    def test_checker_error_does_not_run(self):
        self.raw["steer_inputs"] = {"turb.no_such_key": 1}
        self.save()
        self.assertEqual(self.main("--run", "--quiet")[0], 1)
        self.assertEqual(self.calls(), [])

    def test_options_it_does_not_go_with(self):
        for other, words in ((["--dry-run"], "--run and --dry-run"), (["--collect", self.dir], "not with a case file.*--run")):
            code, _, err = self.main("--run", *other)
            self.assertEqual(code, 2, other)
            self.assertRegex(err, words)

    def test_packed_tool_runs_the_steer_beside_it(self):
        exe = "steer.exe" if sys.platform.startswith("win") else "steer"
        program = os.path.join(self.dir, "package")
        os.makedirs(program)
        beside = os.path.join(program, exe)
        open(beside, "w").close()
        ran = []

        def note(case_dir, runs, steer, *rest):
            ran.append(steer)
            return True
        frozen = (mock.patch.object(sys, "frozen", True, create=True), mock.patch.object(console, "run", note),
                  mock.patch.object(sys, "executable", os.path.join(program, "make_steer_case")))
        with frozen[0], frozen[1], frozen[2]:
            self.main("--run", "--quiet")                            # the case names one: that one
            del self.raw["run"]["executable"]
            self.save()
            _, _, err = self.main("--run", "--quiet", "--overwrite")
            self.raw["run"]["ranks"] = 1
            self.save()
            _, out, _ = self.main("--run", "--overwrite")
        self.assertEqual([os.path.normpath(p) for p in ran], [os.path.join(self.dir, "stub.py"), beside])
        self.assertIn("run.ranks = 2: the steer of this package has no MPI", err)
        self.assertIn("Run it with make_steer_case CASE.yaml --overwrite --run", out)
        self.assertNotIn("run.sh", out.splitlines()[-1])

    def test_verdict_is_the_runs_own(self):
        log = os.path.join(self.dir, "log.txt")
        with open(log, "w") as out:
            out.write("steer: steady after 40 iterations (40 over the run)\nsteer: level 1: loose stop after 9 iterations\n")
        self.assertEqual(console.verdict(log), "steer: steady after 40 iterations (40 over the run)")
        open(log, "w").close()
        self.assertEqual(console.verdict(log), "")


PAGE_STUB = """\
import os, shutil, sys
print("steer: set-up: 5 s")
if os.environ.get("STUB_FAILS"):
    print("amrex::Abort::0::stand-in !!!")
    sys.exit(6)
shutil.copytree(os.path.join(os.path.dirname(os.path.abspath(__file__)), "field", "plt00010"), "plt00012")
if os.environ.get("STUB_EMPTY"):
    open(os.path.join("plt00012", "Header"), "w").close()
print("steer: %s after 12 iterations (12 over the run)" % ("not steady" if os.environ.get("STUB_UNSTEADY") else "steady"))
print("steer: wrote plt00012")
"""


@unittest.skipUnless(HAVE_QT, "PySide6 or matplotlib is not installed")
class RunAndCloseTests(unittest.TestCase):
    """steer_gui.py --run-and-close in its own program, with a ``steer`` on PATH that copies a wind of one
    direction. They test that a result is drawn, not that it is right."""

    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.dir = os.path.realpath(self._tmp.name)
        self.bin = os.path.join(self.dir, "bin")
        os.makedirs(self.bin)
        stub = os.path.join(self.dir, "stub.py")
        with open(stub, "w", encoding="utf-8") as out:
            out.write(PAGE_STUB)
        windows = sys.platform.startswith("win")
        program = os.path.join(self.bin, "steer.bat" if windows else "steer")
        with open(program, "w", encoding="utf-8") as out:
            out.write('@"%s" "%s" %%*\n' % (sys.executable, stub) if windows
                      else '#!/bin/sh\nexec "%s" "%s" "$@"\n' % (sys.executable, stub))
        os.chmod(program, 0o755)
        with mock.patch.object(library_tests, "ETA", (0.0, 8.0, 30.0, 120.0, 400.0, 1000.0)):     # as high as the window's domain
            library_tests.uniform_run(os.path.join(self.dir, "field"), 240.0, 8.0, k=1.5)
        ground = projects_tests.hill(os.path.join(self.dir, "hill.asc"))
        self.p = project.create(self.dir, "ridge", "steady")
        self.p.settings.update(projects_tests.given(terrain_file=ground, ground="grass", detail="coarse"))
        self.p.save()

    def window(self, *arguments, **env):
        env = dict(os.environ, QT_QPA_PLATFORM="offscreen", PATH=self.bin + os.pathsep + os.environ["PATH"], **env)
        return subprocess.run([sys.executable, os.path.join(HERE, "steer_gui.py")] + list(arguments or ("--run-and-close", self.p.folder)),
                              cwd=self.dir, capture_output=True, text=True, timeout=60, env=env)

    def test_the_result_is_drawn(self):
        ran = self.window()
        self.assertEqual(ran.returncode, 0, ran.stderr)
        self.assertEqual(project.load(self.p.folder).status, "steady")
        for name in ("window_map.png", "window_plots.png"):
            self.assertGreater(os.path.getsize(os.path.join(self.p.folder, name)), 10000)

    def test_a_run_that_fails(self):
        ran = self.window(STUB_FAILS="1")
        self.assertEqual(ran.returncode, 1, ran.stderr)
        self.assertIn("the run ended: failed amrex::Abort::0::stand-in", ran.stderr)

    def test_a_result_that_cannot_be_read(self):
        ran = self.window(STUB_EMPTY="1")
        self.assertEqual(ran.returncode, 3, ran.stderr)
        self.assertIn("the result was not drawn", ran.stderr)

    def test_a_map_without_wind(self):
        """The first cell is centred above the 10 m of the map."""
        with mock.patch.object(library_tests, "ETA", (0.0, 30.0, 60.0, 120.0, 400.0, 1000.0)):
            library_tests.uniform_run(os.path.join(self.dir, "field"), 240.0, 8.0, k=1.5)
        ran = self.window()
        self.assertEqual(ran.returncode, 3, ran.stderr)
        self.assertIn("the result was not drawn: There is no wind at 10 m", ran.stderr)

    def test_a_run_that_is_not_steady(self):
        ran = self.window(STUB_UNSTEADY="1")
        self.assertEqual(ran.returncode, 1, ran.stderr)
        self.assertIn("the run ended: not steady", ran.stderr)

    def test_a_failed_preparation_does_not_show_the_last_result(self):
        self.assertEqual(self.window().returncode, 0)
        with open(os.path.join(self.dir, "hill.asc"), "w") as out:
            out.write("no grid\n")
        for _ in range(2):                               # the project's status is the last result's again
            ran = self.window()
            self.assertEqual(ran.returncode, 1, ran.stderr)
            self.assertRegex(ran.stderr, "the run ended: .*(hill.asc|file)")

    def test_no_run_starts(self):
        self.p.settings["speed"] = 99.0
        self.p.save()
        ran = self.window()
        self.assertEqual(ran.returncode, 2, ran.stderr)
        self.assertRegex(ran.stderr, "no run started: .*between 0.5 and 60")
        for gone in ("gone", os.path.join("no", "folder", "here")):
            ran = self.window("--run-and-close", os.path.join(self.dir, gone))
            self.assertEqual(ran.returncode, 2, ran.stderr)
            self.assertIn("cannot be opened", ran.stderr)

    def test_pictures_that_are_not_saved(self):
        os.makedirs(os.path.join(self.p.folder, "window_map.png"))
        ran = self.window()
        self.assertEqual(ran.returncode, 3, ran.stderr)
        self.assertIn("the pictures were not saved", ran.stderr)

    def test_other_arguments_are_refused(self):
        for arguments, words in ((("case.yaml",), "make_steer_case.py"), (("--run-and-close",), "needs one project folder")):
            ran = self.window(*arguments)
            self.assertEqual(ran.returncode, 2)
            self.assertIn(words, ran.stderr)


class LicenseTests(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.dir = self._tmp.name
        spec = importlib.util.spec_from_file_location("collect_licenses", os.path.join(PACKAGING, "collect_licenses.py"))
        self.tool = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(self.tool)
        os.makedirs(os.path.join(self.dir, "external", "amrex"))
        os.makedirs(os.path.join(self.dir, "extern_erf"))
        for rel in ("LICENSE", "DISCLAIMER.md", "external/amrex/LICENSE", "extern_erf/LICENSE.md", "fftw", "python"):
            with open(os.path.join(self.dir, rel), "w", encoding="utf-8") as out:
                out.write("text of %s \u00a9\n" % rel)
        self.out = os.path.join(self.dir, "out")
        for name, value in (("ROOT", self.dir), ("WITH_TEXT", ("PyYAML",)), ("WITHOUT_TEXT", ("numpy",)),
                            ("python_license", lambda: os.path.join(self.dir, "python"))):
            patch = mock.patch.object(self.tool, name, value)
            patch.start()
            self.addCleanup(patch.stop)
        # a stand-in for an installed package: a system's own PyYAML may come without its licence text
        self.package = os.path.join(self.dir, "site", "PyYAML-9.9.dist-info")
        os.makedirs(os.path.join(self.package, "licenses"))
        for rel, text in (("METADATA", "Metadata-Version: 2.1\nName: PyYAML\nVersion: 9.9\n"),
                          ("licenses/LICENSE", "text of PyYAML\n"),
                          ("RECORD", "PyYAML-9.9.dist-info/METADATA,,\nPyYAML-9.9.dist-info/licenses/LICENSE,,\n")):
            with open(os.path.join(self.package, rel), "w", encoding="utf-8") as out:
                out.write(text)
        patch = mock.patch.object(sys, "path", [os.path.join(self.dir, "site")] + sys.path)
        patch.start()
        self.addCleanup(patch.stop)

    def collect(self):
        self.tool.main([self.out, "--fftw", os.path.join(self.dir, "fftw"), "--fftw-version", "3.3.10", "--version", "1.2.3",
                        "--commit", "abc"])

    def read(self, rel):
        with open(os.path.join(self.out, rel), encoding="utf-8") as handle:
            return handle.read()

    def test_every_part_has_its_text(self):
        self.collect()
        self.assertEqual(self.read("licenses/FFTW.txt"), "text of fftw \u00a9\n")
        self.assertEqual(self.read("licenses/AMReX.txt"), "text of external/amrex/LICENSE \u00a9\n")
        self.assertEqual(self.read("licenses/ERF.txt"), "text of extern_erf/LICENSE.md \u00a9\n")
        self.assertIn("GNU LESSER GENERAL PUBLIC LICENSE", self.read("licenses/LGPL-3.0.txt"))
        self.assertIn("GNU GENERAL PUBLIC LICENSE", self.read("licenses/GPL-3.0.txt"))
        self.assertEqual(self.read("licenses/PyYAML-licenses-LICENSE"), "text of PyYAML\n")
        self.assertEqual(self.read("VERSION.txt").splitlines()[:3], ["STEER 1.2.3, test build", "commit abc", "FFTW 3.3.10"])
        self.assertIn("PyYAML 9.9\n", self.read("VERSION.txt"))

    def test_license_page_has_a_byte_order_mark(self):
        """Inno Setup reads a text file without one in the system's code page, which spoils the copyright sign."""
        self.collect()
        with open(os.path.join(self.out, "LICENSE.txt"), "rb") as handle:
            self.assertEqual(handle.read(), b"\xef\xbb\xbf" + "text of LICENSE \u00a9\n".encode("utf-8"))

    def test_missing_text_is_refused(self):
        record = os.path.join(self.package, "RECORD")
        with open(record, encoding="utf-8") as handle:
            whole = handle.read()
        with open(record, "w", encoding="utf-8") as out:
            out.write(whole.splitlines()[0] + "\n")
        with self.assertRaisesRegex(SystemExit, "PyYAML: no licence text"):
            self.collect()
        with open(record, "w", encoding="utf-8") as out:
            out.write(whole)
        open(os.path.join(self.dir, "fftw"), "w").close()
        with self.assertRaisesRegex(SystemExit, "FFTW.txt: no licence text"):
            self.collect()


if __name__ == "__main__":
    unittest.main()
