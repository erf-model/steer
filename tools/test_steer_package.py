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
from steer_window import console  # noqa: E402

try:
    import PySide6  # noqa: F401
    import pyqtgraph  # noqa: F401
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


@unittest.skipUnless(HAVE_QT, "PySide6 or pyqtgraph is not installed")
class RunAndCloseTests(CaseFolder):
    def window(self, **env):
        return subprocess.run([sys.executable, os.path.join(HERE, "steer_gui.py"), self.path, "--run-and-close"],
                              cwd=self.dir, capture_output=True, text=True, timeout=30,
                              env=dict(os.environ, QT_QPA_PLATFORM="offscreen", **env))

    def test_exit_status_is_the_runs(self):
        ran = self.window()
        self.assertEqual(ran.returncode, 0, ran.stderr)
        self.assertEqual(self.calls(), ["dir_270 inputs", "dir_285 inputs"])

    def test_failed_step(self):
        self.assertEqual(self.window(STUB_FAILS="dir_285").returncode, 1)

    def test_refused_case(self):
        self.raw["mesh"]["layers"] = -3
        self.save()
        self.assertEqual(self.window().returncode, 2)
        self.assertEqual(self.calls(), [])

    def test_no_message_box_waits(self):
        """A missing steer, a checker error and a folder that exists each open a box in the window."""
        executable = self.raw["run"]["executable"]
        self.raw["run"]["executable"] = "../no_such_steer"
        self.save()
        ran = self.window()
        self.assertEqual(ran.returncode, 2)
        self.assertIn("run.executable = ../no_such_steer is not a file", ran.stderr)
        self.raw["run"]["executable"] = executable
        self.save()
        self.assertIn("two exists", self.window().stderr)
        self.raw["case"]["name"] = "three"
        self.raw["steer_inputs"] = {"turb.no_such_key": 1}
        self.save()
        self.assertIn("The deck checker found an error", self.window().stderr)
        self.assertEqual(self.calls(), [])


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
        self.assertTrue([n for n in os.listdir(os.path.join(self.out, "licenses")) if n.startswith("PyYAML-")])
        self.assertEqual(self.read("VERSION.txt").splitlines()[:3], ["STEER 1.2.3, test build", "commit abc", "FFTW 3.3.10"])
        self.assertIn("PyYAML %s" % yaml.__version__, self.read("VERSION.txt"))

    def test_license_page_has_a_byte_order_mark(self):
        """Inno Setup reads a text file without one in the system's code page, which spoils the copyright sign."""
        self.collect()
        with open(os.path.join(self.out, "LICENSE.txt"), "rb") as handle:
            self.assertEqual(handle.read(), b"\xef\xbb\xbf" + "text of LICENSE \u00a9\n".encode("utf-8"))

    def test_missing_text_is_refused(self):
        with mock.patch.object(self.tool, "license_files", lambda name: []):
            with self.assertRaisesRegex(SystemExit, "PyYAML: no licence text"):
                self.collect()
        open(os.path.join(self.dir, "fftw"), "w").close()
        with self.assertRaisesRegex(SystemExit, "FFTW.txt: no licence text"):
            self.collect()


if __name__ == "__main__":
    unittest.main()
