"""Tests of the STEER window, tools/steer_gui.py and tools/steer_window/ (CTest steer_window_selftest): the log reader,
the run steps, and the pages driven offscreen (skipped without PySide6). What is behind the pages without Qt is in
test_steer_projects.py.

    cd tools && python3 -m unittest -v test_steer_window
"""
import copy
import glob
import importlib.util
import os
import stat
import sys
import tempfile
import textwrap
import threading
import time
import unittest
from unittest import mock

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
import yaml  # noqa: E402

import make_steer_case  # noqa: E402
import test_steer_library as library_tests  # noqa: E402
import test_steer_projects as projects_tests  # noqa: E402
from steer_case import CaseError, load_yaml, resume, validate  # noqa: E402
from steer_case.schema import SPEC  # noqa: E402
from steer_window import logparse, project, results, runplan, settings  # noqa: E402

try:
    from PySide6 import QtCore, QtGui, QtWidgets
    from steer_window import startpage, steadypage, work
    HAVE_QT = True
except ImportError:
    HAVE_QT = False
HAVE_PLOTS = importlib.util.find_spec("matplotlib") is not None

# lines 18-24 of the log of Tests/Infrastructure/Case_Setup/flat_nest.yaml (steer at 02058da)
LOG = """\
steer: SIMPLEC stage: 2 lusgs sweeps (ghosts lagged, overlap 0, sequential order), pressure gmres_mlmg reltol 0.001, alpha_p 1, w_vnn_cap 16 (slope margin 4), cfl0 1, cfl_max 16
  Iter        CFL  Line solver      u-res      v-res      w-res    tke-res  theta-res      p-res          r
------  ---------  -----------  ---------  ---------  ---------  ---------  ---------  ---------  ---------
     1  1.000e+00  lusgs        3.525e-03  2.035e-03  8.766e-17  1.435e+00  6.758e-15  8.548e-17  1.000e+00
     2  1.000e+00  lusgs        1.435e-03  8.298e-04  6.336e-05  8.120e-01  1.344e-06  7.237e-08  1.000e+00
    10  4.149e+00  lusgs        6.260e-04  3.599e-04  1.535e-05  1.384e-01  1.776e-07  1.636e-08  2.423e-01
    20  8.775e+00  lusgs        2.060e-05  1.137e-05  6.525e-06  3.655e-03  2.002e-08  2.594e-09  1.030e-01
"""


class LogReaderTests(unittest.TestCase):
    def test_rows_of_a_steer_log(self):
        reader = logparse.LogReader()
        rows = []
        for i in range(0, len(LOG), 37):                  # in pieces that split lines, as a pipe delivers them
            rows += reader.feed(LOG[i:i + 37])
        self.assertEqual([r.iteration for r in rows], [1, 2, 10, 20])
        self.assertEqual(rows[2].cfl, 4.149)
        self.assertEqual(rows[2].solver, "lusgs")
        self.assertEqual(rows[2].residuals, {"u": 6.260e-04, "v": 3.599e-04, "w": 1.535e-05, "tke": 1.384e-01,
                                             "theta": 1.776e-07, "p": 1.636e-08})
        self.assertEqual(rows[3].r, 1.030e-01)
        self.assertEqual([r.x for r in rows], [1, 2, 10, 20])

    def test_no_rows_before_a_header(self):
        reader = logparse.LogReader()
        self.assertEqual(reader.feed("     1  1.000e+00  lusgs  " + "  1.0e-3" * 7 + "\n"), [])

    def test_levels_dashes_and_notes(self):
        text = textwrap.dedent("""\
            level 1:   Iter        CFL  Line solver      u-res      v-res      w-res    tke-res  theta-res      p-res          r
            level 1:      1  1.000e+00  lusgs        1.0e-01  1.0e-01  1.0e-01  1.0e-01          -  1.0e-01  1.000e+00
            level 1:     30  1.600e+01  lusgs        1.0e-03  1.0e-03  1.0e-03  1.0e-03          -  1.0e-03  1.000e-02
                 1  1.000e+00  zjacobi      2.0e-02  2.0e-02  2.0e-02  2.0e-02          -  2.0e-02  1.000e+00  confidence 0.95 zmax 300
                 7        inf  newton       3.0e-04  3.0e-04  3.0e-04  3.0e-04          -  3.0e-04  4.000e-03  |R| 1 -> 0.5 lambda 1 attempts 1 gmres 12
            """)
        rows = logparse.LogReader().feed(text)
        self.assertEqual([(r.level, r.iteration, r.x) for r in rows], [(1, 1, 1), (1, 30, 30), (None, 1, 31), (None, 7, 37)])
        self.assertNotEqual(rows[0].residuals["theta"], rows[0].residuals["theta"])     # NaN: theta not solved
        self.assertEqual(rows[2].notes, "confidence 0.95 zmax 300")
        self.assertEqual(rows[3].cfl, float("inf"))
        self.assertEqual(rows[3].solver, "newton")

    def test_msvc_nan_spellings(self):
        head = "  Iter        CFL  Line solver      u-res      v-res      w-res    tke-res  theta-res      p-res          r\n"
        row = "     2  1.000e+00  lusgs      -nan(ind)   nan(ind)        NaN       -nan  1.0e-03  1.0e-03  1.000e+00\n"
        rows = logparse.LogReader().feed(head + row)
        self.assertEqual(len(rows), 1)
        for name in ("u", "v", "w", "tke"):
            self.assertNotEqual(rows[0].residuals[name], rows[0].residuals[name])
        self.assertEqual(rows[0].residuals["theta"], 1.0e-3)

    def test_column_wind(self):
        text = "steer: column\n  forcing.ug = 7.25\n  forcing.vg = -1.5\nlater\n  forcing.ug = 7.5\n"
        self.assertEqual(logparse.column_wind(text), ("7.5", "-1.5"))
        self.assertIsNone(logparse.column_wind("  forcing.ug = 7.5\n"))


class RunPlanTests(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.dir = self._tmp.name
        for sub in ("column", "nest_a", "nest_b"):
            os.makedirs(os.path.join(self.dir, sub))
        for rel in ("inputs", "column/inputs", "nest_a/inputs", "nest_b/inputs", resume.DATA):  # the record's files
            self.write(rel, "# deck\n")
        self.runs = [{"dir": ".", "label": "wind from 240 degrees", "column": True, "wind_from_column": True,
                      "patches": ["a", "b"], "chk": "chk"}]

    def tearDown(self):
        self._tmp.cleanup()

    def write(self, rel, text="x"):
        with open(os.path.join(self.dir, rel), "w", encoding="utf-8") as out:
            out.write(text)

    def test_order_and_what_each_step_takes(self):
        gen = runplan.steps(self.dir, self.runs)
        column = next(gen)
        self.assertEqual((os.path.basename(column.cwd), column.args), ("column", ["inputs"]))
        self.write("column/column_guess.dat")
        self.write("column/log.txt", "  forcing.ug = 7.5\n  forcing.vg = -1.25\n")
        main = next(gen)
        self.assertEqual(os.path.normpath(main.cwd), os.path.normpath(self.dir))
        self.assertEqual(main.args, ["inputs", "forcing.ug=7.5", "forcing.vg=-1.25"])
        for name in ("chk00100", "chk99999", "chk100000", "chkpt"):
            os.makedirs(os.path.join(self.dir, name))
        a = next(gen)
        b = next(gen)
        self.assertEqual(a.args, ["inputs", "bc.nest_parent=../chk100000", "forcing.ug=7.5", "forcing.vg=-1.25"])
        self.assertEqual(os.path.basename(b.cwd), "nest_b")
        self.assertEqual(b.log, os.path.join(b.cwd, "log.txt"))
        with self.assertRaises(StopIteration):
            next(gen)

    def test_finished_direction_is_skipped_unless_resume_is_off(self):
        """A direction whose runs reached the steady verdict with these decks yields no step (run.resume), and runs
        again with skip_finished = False; the record is written when a direction starts."""
        run = dict(self.runs[0], column=False, wind_from_column=False, patches=[])
        gen = runplan.steps(self.dir, [run])
        next(gen)
        self.assertTrue(os.path.isfile(os.path.join(self.dir, resume.RECORD)))
        os.makedirs(os.path.join(self.dir, "plt00012"))
        self.write("plt00012/Header")
        self.write("log.txt", "steer: steady after 12 iterations (12 over the run)\nsteer: wrote plt00012\n")
        notes = []
        self.assertEqual(list(runplan.steps(self.dir, [run], note=notes.append)), [])
        self.assertEqual(len(notes), 1)
        self.assertIn("skipped", notes[0])
        self.assertEqual(len(list(runplan.steps(self.dir, [run], skip_finished=False))), 1)

    def test_missing_deck_is_named(self):
        os.remove(os.path.join(self.dir, "nest_b", "inputs"))
        with self.assertRaisesRegex(runplan.RunError, r"wind from 240 degrees: .*nest_b.*write the case again"):
            next(runplan.steps(self.dir, self.runs))

    def test_missing_column_table(self):
        gen = runplan.steps(self.dir, self.runs)
        next(gen)
        with self.assertRaisesRegex(runplan.RunError, "column_guess.dat"):
            next(gen)

    def test_checkpoint_older_than_the_run_is_not_taken(self):
        os.makedirs(os.path.join(self.dir, "chk00500"))
        old = time.time() - 3600
        os.utime(os.path.join(self.dir, "chk00500"), (old, old))
        runs = [dict(self.runs[0], column=False, wind_from_column=False)]
        gen = runplan.steps(self.dir, runs)
        next(gen)
        with self.assertRaisesRegex(runplan.RunError, "wrote no checkpoint chk"):
            next(gen)

    def test_collect_library_after_the_last_step(self):
        self.assertEqual(runplan.collect_library(self.dir), "")          # no case_resolved.yaml: nothing to do
        self.write("case_resolved.yaml", "case: {name: x}\nwind: {drive: inflow_only, direction: 0}\n")
        self.assertEqual(runplan.collect_library(self.dir), "")          # no column run
        self.write("case_resolved.yaml", "case: {name: x}\nwind: {drive: geostrophic_column, direction: 0, "
                   "directions: null, speed: 8, height: 10}\n")
        note = runplan.collect_library(self.dir)                          # a geostrophic drive, its column not run
        self.assertTrue(note.startswith("library.json not written"), note)
        self.assertIn("column_guess.dat", note)

    def test_find_steer(self):
        exe = "steer.exe" if sys.platform.startswith("win") else "steer"
        frozen = os.path.join(self.dir, "frozen")
        os.makedirs(frozen)
        self.write(os.path.join("frozen", exe))
        self.write("my_steer")
        mine = os.path.join(self.dir, "./my_steer")
        # run.executable given: it wins, also in a frozen window; the bundled steer only when it is not found
        self.assertEqual(runplan.find_steer("./my_steer", self.dir, frozen, given=True), mine)
        self.assertEqual(runplan.find_steer("./missing", self.dir, frozen, given=True), os.path.join(frozen, exe))
        # run.executable left at its default (steer): the bundled steer first
        self.assertEqual(runplan.find_steer("steer", self.dir, frozen, given=False), os.path.join(frozen, exe))
        self.assertEqual(runplan.find_steer("./my_steer", self.dir, None), mine)
        self.assertIsNone(runplan.find_steer("./missing", self.dir, None))
        self.assertIsNone(runplan.find_steer("no_such_steer_on_path_9f3", self.dir, None))

    def test_command(self):
        self.assertEqual(runplan.command("/g", ["inputs"], 1, "mpiexec -n {ranks}"), ("/g", ["inputs"]))
        self.assertEqual(runplan.command("/g", ["inputs", "a=1"], 4, "mpiexec -n {ranks}"),
                         ("mpiexec", ["-n", "4", "/g", "inputs", "a=1"]))
        launcher = '"C:\\Program Files\\Microsoft MPI\\Bin\\mpiexec.exe" -n {ranks}'
        with mock.patch.object(runplan.sys, "platform", "win32"):
            self.assertEqual(runplan.command("C:\\g.exe", ["inputs"], 2, launcher),
                             ("C:\\Program Files\\Microsoft MPI\\Bin\\mpiexec.exe", ["-n", "2", "C:\\g.exe", "inputs"]))


class FrozenTests(unittest.TestCase):
    def test_checker_reference_in_a_frozen_build(self):
        """The frozen window's deck checker reads the Tests/inputs_reference that steer_gui.spec carries."""
        from steer_input_checker import reference
        here = reference.default_reference_path()
        self.assertTrue(os.path.isfile(here))
        with mock.patch.object(sys, "frozen", True, create=True), \
                mock.patch.object(sys, "_MEIPASS", "/bundle", create=True):
            self.assertEqual(reference.default_reference_path(), os.path.join("/bundle", "Tests", "inputs_reference"))
        with open(os.path.join(HERE, "steer_gui.spec"), encoding="utf-8") as spec:
            text = spec.read()
        self.assertIn('os.path.join(HERE, "..", "Tests", "inputs_reference"), "Tests"', text)
        self.assertIn('PATHS = [HERE, os.path.join(HERE, "..", "extern_erf")]', text)       # steer_library reads plotfiles with it
        self.assertIn('"erf_plotfile"', text)


FAKE_STEER = '''#!{python}
"""A stand-in for steer: records its arguments, prints an iteration table and ends as FAKE_STEER says."""
import os, sys, time
how = os.environ.get("FAKE_STEER", "steady")
with open("args.txt", "w") as out:
    out.write(" ".join(sys.argv[1:]))
print("MPI initialized with 1 MPI processes")
print("steer: set-up: 5 s")
print("  Iter        CFL  Line solver      u-res      v-res      w-res    tke-res  theta-res      p-res          r")
for i in range(1, 4):
    print("%6d  1.000e+00  lusgs        %9.3e  1.0e-03  1.0e-03  1.0e-03  1.0e-03  1.0e-03  1.000e-0%d" % (i, 10.0 ** -i, i))
sys.stdout.flush()
if how == "sleep":
    time.sleep(60)
if how == "abort":
    print("amrex::Abort::0::mesh.dz0 is not possible !!!")
    sys.exit(6)
if how == "diverged":
    print("steer: diverged after 3 iterations: r = 1e+09")
    sys.exit(1)
if how != "nothing":
    os.makedirs("plt00003", exist_ok=True)
    open(os.path.join("plt00003", "Header"), "w").close()
    os.makedirs("chk00003", exist_ok=True)
    open(os.path.join("chk00003", "Header"), "w").close()
    print("steer: %s after 3 iterations: r = 9.0e-05" % how)
    print("steer: wrote plt00003")
'''


class NoNetwork:
    """An opener that serves nothing, and counts."""

    def __init__(self):
        self.asked = 0

    def __call__(self, *args, **kw):
        self.asked += 1
        raise OSError("no network in the tests")


@unittest.skipUnless(HAVE_QT, "PySide6 is not installed")
class QtTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])

    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.dir = os.path.realpath(self._tmp.name)
        self.root = os.path.join(self.dir, "projects")
        os.makedirs(self.root)
        self.steer = os.path.join(self.dir, "steer")
        with open(self.steer, "w", encoding="utf-8") as out:
            out.write(FAKE_STEER.replace("{python}", sys.executable))
        os.chmod(self.steer, os.stat(self.steer).st_mode | stat.S_IXUSR)
        self.store = QtCore.QSettings(os.path.join(self.dir, "s.ini"), QtCore.QSettings.IniFormat)
        self.store.setValue("folder", self.root)
        self.store.setValue("solver/executable", self.steer)
        self.net, self.places = NoNetwork(), NoNetwork()
        self.w = None
        self.addCleanup(os.environ.pop, "FAKE_STEER", None)

    def tearDown(self):
        if self.w is not None:
            self.w.run.stop_now()
            self.w.close()
            self.w.deleteLater()
        from steer_window.work import Task
        Task.drop_all(5000)
        self.app.processEvents()
        self._tmp.cleanup()

    def typed(self, field, text):
        field.setText(text)
        field.textEdited.emit(text)
        field.editingFinished.emit()

    def window(self):
        from steer_window.window import MainWindow
        self.w = MainWindow(store=self.store, cache=os.path.join(self.dir, "cache"),
                            openers={"tiles": self.net, "places": self.places})
        self.w.show()
        return self.w

    def until(self, what, seconds=30.0):
        end = time.time() + seconds
        while not what():
            self.app.processEvents(QtCore.QEventLoop.AllEvents, 20)
            self.assertLess(time.time(), end, "waited too long")

    def project(self, name="ridge", **settings):
        """A project that can run without the network: its own elevation file, one roughness."""
        path = os.path.join(self.dir, "hill.asc")
        if not os.path.isfile(path):
            projects_tests.hill(path)
        p = project.create(self.root, name, "steady")
        p.settings.update(projects_tests.given(terrain_file=path, ground="grass", detail="coarse", **settings))
        p.save()
        return p

    def open(self, p, step="run"):
        w = self.w or self.window()
        w.open_project(p, step)
        return w.steady_page

    def go(self, page, how="steady", seconds=30.0):
        os.environ["FAKE_STEER"] = how
        with mock.patch.object(steadypage.results, "Results", side_effect=results.ResultError("no fields in this test")):
            page.start()
            self.until(lambda: not self.w.run.running() and page._ground_task is None, seconds)
            self.app.processEvents()
        return page.project


class FolderPageTests(QtTests):
    def test_the_first_start_asks_for_a_folder(self):
        self.store.remove("folder")
        w = self.window()
        self.assertIs(w.pages.currentWidget(), w.folder_page)
        for text, words in (("", "Choose a folder"), ("here", "whole path"), (self.steer, "a file")):
            w.folder_page.field.setText(text)
            w.folder_page.enter()
            self.assertIn(words, w.folder_page.error.text())
            self.assertIs(w.pages.currentWidget(), w.folder_page)
        new = os.path.join(self.dir, "new")
        w.folder_page.field.setText(new)
        w.folder_page.enter()
        self.assertIs(w.pages.currentWidget(), w.projects_page)
        self.assertEqual(self.store.value("folder"), new)

    def test_a_folder_that_is_gone(self):
        self.store.setValue("folder", self.dir + "/gone")
        w = self.window()
        self.assertIs(w.pages.currentWidget(), w.folder_page)
        self.assertIn("not there any more", w.folder_page.error.text())


class ProjectsPageTests(QtTests):
    def test_the_list(self):
        self.project("ridge")
        bad = self.project("bad")
        with open(os.path.join(bad.folder, project.FILE), "w") as out:
            out.write("{")
        page = self.window().projects_page
        self.assertEqual(sorted(p.name for p in page.projects), ["bad", "ridge"])
        texts = " ".join(x.text() for x in page.findChildren(QtWidgets.QLabel) if x.isVisibleTo(page))
        self.assertIn("Cannot be read", texts)

    def test_a_damaged_project_does_not_open(self):
        p = self.project()
        w = self.window()
        with open(os.path.join(p.folder, project.FILE), "w") as out:
            out.write("{")
        w.open_project(p, "site")                       # damaged after the list was made
        self.assertIs(w.pages.currentWidget(), w.projects_page)


class StartPageTests(QtTests):
    def test_the_name(self):
        self.project("ridge")
        w = self.window()
        w.new_project()
        page = w.start_page
        for name, words in (("", "Give the case a name"), ("two words", "without spaces"), ("RIDGE", "already a folder")):
            page.name.setText(name)
            page.create()
            self.assertIn(words, page.error.text(), name)
            self.assertEqual(os.listdir(self.root), ["ridge"])
        page.name.setText("valley")
        page.create()
        self.assertIs(w.pages.currentWidget(), w.steady_page)
        self.assertEqual((w.steady_page.project.name, w.steady_page.step), ("valley", "site"))

    def test_the_kinds_without_pages_cannot_start(self):
        w = self.window()
        w.new_project()
        self.assertEqual(sorted(startpage.KINDS), sorted(project.TYPES))
        for kind, card in w.start_page.cards.items():
            card.click()
            self.assertEqual(w.start_page.start.isEnabled(), kind == "steady", kind)
            w.start_page.name.setText("x")
            if kind != "steady":
                w.start_page.create()
        self.assertEqual(os.listdir(self.root), [])


class SitePageTests(QtTests):
    def test_wrong_values_stay_and_are_refused(self):
        """What was typed is kept as it is, refused beside its field, and Run is off until it is right."""
        page = self.open(self.project(), "wind")
        for text, words in (("fast", "must be a number"), ("99", "between 0.5 and 60"), ("", "must be a number"),
                            ("8,5", "must be a number"), ("nan", "must be a number")):
            self.typed(page.speed, text)
            self.assertIn(words, page.errors["speed"].text(), text)
            self.assertEqual(page.speed.text(), text)
            page.go("run")
            self.assertFalse(page.run_button.isEnabled())
            self.assertIn(words, page.before.text())
            page.before_go.click()
            self.assertEqual(page.step, "wind")
        self.assertIn(project.load(page.project.folder).settings["speed"], ("nan",))      # and is refused after a restart
        self.assertIn("speed", settings.check(project.load(page.project.folder).settings))
        self.typed(page.speed, "9.5")
        self.assertEqual(page.errors["speed"].text(), "")
        self.assertFalse(page.errors["speed"].isVisibleTo(page))
        self.assertTrue(page.run_button.isEnabled())
        self.assertEqual(project.load(page.project.folder).settings["speed"], 9.5)

    def test_places(self):
        page = self.open(self.project(), "site")
        for text, words in (("95, 200", "not possible"), ("-105.23, 39.91", "Latitude comes first"), ("7", "two numbers")):
            self.typed(page.place, text)
            page.find_place()
            self.assertIn(words, page.errors["place"].text())
            self.assertIsNone(page.project.settings["lat"])
        self.typed(page.place, "39.91, -105.23")
        page.find_place()
        self.assertEqual((page.project.settings["lat"], page.project.settings["lon"]), (39.91, -105.23))
        self.typed(page.place, "39.91, -105.2")                          # not looked up yet: no point
        self.assertIsNone(page.project.settings["lat"])
        self.assertEqual(self.places.asked, 0)

    def test_the_place_search(self):
        page = self.open(self.project(), "site")
        self.typed(page.place, "Butte")
        self.assertEqual(self.places.asked, 0)                           # not while typing
        page.find_place()
        self.until(lambda: page._place_task is None)
        self.assertIn("did not answer", page.errors["place"].text())
        with mock.patch.object(steadypage.places, "find", return_value=[]):
            page.find_place()
            self.until(lambda: page._place_task is None)
        self.assertIn("No place found", page.errors["place"].text())
        two = [("Butte, Idaho", 43.4, -113.02), ("Butte, Montana", 46.0, -112.5)]
        with mock.patch.object(steadypage.places, "find", return_value=two):
            page.find_place()
            self.until(lambda: page._place_task is None)
        self.assertIsNone(page.project.settings["lat"])
        page.suggest_list.itemAt(1).widget().click()
        self.assertEqual([page.project.settings[k] for k in ("place", "lat", "lon")], list(two[1]))

    def test_a_late_answer_is_not_taken(self):
        page = self.open(self.project(), "site")
        with mock.patch.object(steadypage.places, "find", side_effect=lambda *a: time.sleep(0.2) or [("Old", 40.0, -100.0)]):
            self.typed(page.place, "Old")
            page.find_place()
            self.typed(page.place, "New")
            end = time.time() + 0.5
            self.until(lambda: time.time() > end)
        self.assertEqual((page.project.settings["place"], page.project.settings["lat"]), ("New", None))

    def test_a_failed_download_says_so(self):
        page = self.open(self.project(), "site")
        page._store({"terrain_file": ""})
        self.until(lambda: self.net.asked and page._ground_task is None)
        self.assertIn("elevation data did not download", page.terrain_error.text())
        asked = self.net.asked
        page.terrain_retry.click()
        self.until(lambda: self.net.asked > asked and page._ground_task is None)
        self.go(page)                                                   # the run's own download goes the same way
        self.assertIn("elevation data did not download", page.project.message)

    def test_quick_is_off_with_stable_air(self):
        page = self.open(self.project(method="quick", speed=4.0), "wind")
        page.airs.buttons["stable"].click()
        self.assertFalse(page.methods.buttons["quick"].isEnabled())
        self.assertFalse(page.run_button.isEnabled())
        self.assertIn("not available", page.errors["method"].text())
        page.methods.buttons["full"].click()
        self.assertTrue(page.run_button.isEnabled())

    def test_the_wheel_scrolls(self):
        """The mouse wheel over a slider does not change the setting."""
        page = self.open(self.project(), "site")
        for slider in (*page.sizes.values(), page.direction):
            at = QtCore.QPointF(5, 5)
            event = QtGui.QWheelEvent(at, slider.mapToGlobal(at), QtCore.QPoint(), QtCore.QPoint(0, 360), QtCore.Qt.NoButton,
                                      QtCore.Qt.NoModifier, QtCore.Qt.NoScrollPhase, False)
            QtWidgets.QApplication.sendEvent(slider, event)
        self.assertEqual([page.project.settings[k] for k in ("width_km", "length_km", "direction")], [4, 4, 240.0])

    def test_the_two_sizes(self):
        page = self.open(self.project(), "site")
        self.assertEqual(page.area_title.text(), "Area: 4 km by 4 km")
        page.sizes["width_km"].setValue(8)
        self.typed(page.size_fields["length_km"], "2.5")
        self.assertEqual([page.project.settings[k] for k in ("width_km", "length_km")], [8, 2.5])
        self.assertEqual((page.area_title.text(), page.size_fields["width_km"].text()), ("Area: 8 km by 2.5 km", "8"))
        self.assertEqual(page.map.size_m, (8000.0, 2500.0))
        self.typed(page.size_fields["length_km"], "1")
        self.assertIn("between 2 and 20 km long (Y)", page.errors["length_km"].text())
        self.assertEqual((page.errors["width_km"].text(), page.area_title.text()), ("", "Area"))
        self.assertEqual(page.map.size_m, (8000.0, 2500.0))                    # the last that can be

    def test_a_point_of_an_area_that_is_not_square(self):
        page = self.open(self.project(width_km=8, length_km=2), "site")
        site_map, picked = page.map, []
        site_map.picked.connect(lambda x, y: picked.append((x, y)))
        site_map.set_field((projects_tests.np.array([-3000.0, 3000.0]), projects_tests.np.array([-900.0, 900.0]),
                            projects_tests.np.ones((2, 2)), projects_tests.np.ones((2, 2)), projects_tests.np.zeros((2, 2)), 0.0, 2.0))
        site_map.set_wind(240.0)
        site_map.grab()                                                         # every part of it is painted
        self.assertEqual((site_map._pick(3900.0, 900.0), site_map._pick(900.0, 1100.0), site_map._pick(4100.0, 0.0)), (True, False, False))
        west, north = site_map.to_pixels(-4000.0, 1000.0)
        east, south = site_map.to_pixels(4000.0, -1000.0)
        self.assertTrue(0 < west < east < site_map.width() and 0 < north < south < site_map.height())
        self.assertAlmostEqual((east - west) / (south - north), 4.0, places=6)

    def test_a_direction_between_the_sliders_steps(self):
        page = self.open(self.project(), "wind")
        self.typed(page.direction_field, "243")
        self.assertEqual((page.project.settings["direction"], page.direction_field.text()), (243.0, "243"))
        self.assertEqual(page.direction.value(), 49)
        page.compass.buttons[45].click()
        self.assertEqual((page.project.settings["direction"], page.direction_field.text()), (45, "45"))
        self.typed(page.direction_field, "370")
        self.assertIn("between 0 and 360", page.errors["direction"].text())

    def test_two_returns(self):
        """A second Return while a search runs does not start another, and an answer does not reach another project."""
        page = self.open(self.project(), "site")
        other = self.project("other")
        with mock.patch.object(steadypage.places, "find", side_effect=lambda *a: time.sleep(0.2) or [("Old", 40.0, -100.0)]) as find:
            self.typed(page.place, "Old")
            page.find_place()
            page.find_place()
            self.w.open_project(other, "site")
            end = time.time() + 0.6
            self.until(lambda: time.time() > end)
        self.assertEqual(find.call_count, 1)
        self.assertEqual(page.project.settings["lat"], projects_tests.LAT)

    def test_the_site_stays_where_it_is(self):
        page = self.open(self.project(lat=43.401234, lon=-113.023456), "site")
        page.find_place()
        self.assertEqual([page.project.settings[k] for k in ("lat", "lon")], [43.401234, -113.023456])

    def test_a_save_that_fails(self):
        page = self.open(self.project(), "wind")
        with mock.patch.object(page.project, "save", side_effect=project.ProjectError("cannot be saved")):
            self.typed(page.speed, "9")
            page.go("site")
            self.assertIn("cannot be saved", page.save_error.text())
            with mock.patch.object(QtWidgets.QMessageBox, "question", return_value=QtWidgets.QMessageBox.No):
                page.leave()
            self.assertIs(self.w.pages.currentWidget(), page)
        page.leave()                                                   # the disk is back: saved on the way out
        self.assertEqual(project.load(os.path.join(self.root, "ridge")).settings["speed"], 9.0)

    def test_hand_edited_projects(self):
        """Whatever a project file holds, its page opens on every step, or the project is listed as unreadable."""
        opened = 0
        for name in settings.DEFAULTS:
            for value in (None, True, 5, 5.5, 1e300, -1e300, 10 ** 400, "", "abc", "4", "1e300", "nan", [], {}):
                p = project.Project(os.path.join(self.root, "x"))
                os.makedirs(p.folder, exist_ok=True)
                p.settings = projects_tests.given(ground="grass", terrain_file=self.dir + "/none.asc")
                p.settings[name] = value
                p.status, p.plotfile, p.ran = "steady", "plt1", dict(p.settings)
                os.makedirs(os.path.join(p.run_dir, "plt1"), exist_ok=True)
                open(os.path.join(p.run_dir, "plt1", "Header"), "w").close()
                p.save()
                got = project.load(p.folder)
                if got.error:
                    continue
                opened += 1
                page = self.open(got, "site")
                for step in steadypage.STEPS:
                    page.go(step)
                page.close_project()
        self.assertGreater(opened, 60)

    def test_the_map_click(self):
        page = self.open(self.project(), "site")
        page._pick(0.0, 0.0)                                           # nothing to read: nothing happens
        self.assertEqual(page.reading.text(), "")


def maps_held(page):
    """The locks of the project's land cover that are taken."""
    lock = steadypage.prepare._lock(os.path.join(page.project.data_dir, "ground"))
    return [lock] if lock.locked() else []


class WindPageTests(QtTests):
    def wind(self, **changes):
        page = self.open(self.project(**changes), "wind")
        return page

    def test_only_what_the_way_chosen_needs_is_shown(self):
        page = self.wind()
        shown = lambda: [b.isVisibleTo(page) for b in (page.point_box, page.shape_box, page.file_box, page.column_text)]  # noqa: E731
        self.assertEqual(shown(), [True, True, False, False])
        page.sources.buttons["file"].click()
        self.assertEqual(shown(), [False, False, True, False])
        self.assertIn("Choose the wind file", page.errors["wind_file"].text())
        page.sources.buttons["column"].click()
        self.assertEqual(shown(), [True, False, False, True])
        self.assertEqual(project.load(page.project.folder).settings["wind_from"], "column")
        page.go("run")
        self.assertFalse(page.methods.buttons["quick"].isEnabled())

    def test_the_strength_of_the_air(self):
        """The Obukhov length or the heat flux, of the sign the air has; the page works the other one out."""
        page = self.wind(speed=5.0)
        self.assertFalse(page.strength_box.isVisibleTo(page))
        page.airs.buttons["unstable"].click()
        self.assertEqual([page.project.settings[k] for k in ("air", "obukhov_length", "heat_flux")], ["unstable", -100.0, 0.1])
        self.assertTrue(page.strength_box.isVisibleTo(page))
        self.assertFalse(page.theta_box.isVisibleTo(page))                             # it is always held
        self.assertFalse(page.methods.buttons["quick"].isEnabled())
        self.assertIn("From -10000 to -50 m", page.strength_note.text())
        self.assertIn("With this wind: Obukhov length -100 m, heat flux 0.", page.air_text.text())
        self.typed(page.strengths["obukhov_length"], "100")
        self.assertIn("between -10000 and -50 m", page.errors["obukhov_length"].text())
        self.assertEqual(page.air_text.text(), "")
        self.typed(page.strengths["obukhov_length"], "-200")
        page.givens.buttons["flux"].click()
        self.assertFalse(page.strength_boxes["obukhov_length"].isVisibleTo(page))
        self.assertTrue(page.strength_boxes["heat_flux"].isVisibleTo(page))
        self.assertIn("heat flux 0.1 K m/s (about 1.2e+02 W/m²)", page.air_text.text())
        self.typed(page.strengths["heat_flux"], "0.5")
        self.assertIn("With this heat flux".lower(), page.errors["air"].text().lower())
        self.typed(page.strengths["heat_flux"], "0.05")
        self.assertEqual(page.errors["air"].text(), "")
        page.airs.buttons["stable"].click()
        self.assertEqual([project.load(page.project.folder).settings[k] for k in ("obukhov_length", "heat_flux")], [100.0, -0.02])
        page.sources.buttons["column"].click()
        self.assertFalse(page.strength_box.isVisibleTo(page))

    def test_the_air_of_a_time(self):
        """Its fields, the class and the heat flux it comes to, and a night too calm refused beside the time."""
        page = self.wind(speed=4.0)
        self.assertFalse(page.clock_box.isVisibleTo(page))
        page.airs.buttons["clock"].click()
        self.assertTrue(page.clock_box.isVisibleTo(page))
        self.assertFalse(page.strength_box.isVisibleTo(page) or page.above_box.isVisibleTo(page) or page.theta_box.isVisibleTo(page))
        self.assertIn("such as 2026-07-15 14:00", page.errors["local_time"].text())
        self.assertEqual(page.clock_text.text(), "")
        self.typed(page.clock_fields["local_time"], "2026")                            # a year alone is text, not a number
        self.assertEqual(project.load(page.project.folder).settings["local_time"], "2026")
        for name, text in (("local_time", " 2026-07-15 14:00"), ("utc_offset", "-6"),
                           ("air_temperature", "20"), ("cloud_cover", "0.1")):
            self.typed(page.clock_fields[name], text)
        saved = project.load(page.project.folder)
        self.assertEqual([saved.error] + [saved.settings[k] for k in ("local_time", "utc_offset", "cloud_cover")],
                         ["", "2026-07-15 14:00", -6.0, 0.1])
        self.assertIn("Unstable air, Pasquill class B", page.clock_text.text())
        self.assertIn("217 W/m²", page.clock_text.text())
        self.assertIn("steep hills", page.clock_warning.text())
        self.assertFalse(page.theta_box.isVisibleTo(page) or page.methods.buttons["quick"].isEnabled())
        self.typed(page.clock_fields["local_time"], "2026-07-15 23:00")
        self.assertIn("Stable air, Pasquill class E", page.clock_text.text())
        self.assertTrue(page.theta_box.isVisibleTo(page))
        self.typed(page.speed, "2")
        self.assertIn("at least 2.4 m/s", page.errors["local_time"].text())
        self.assertEqual((page.clock_text.text(), page.clock_warning.text()), ("", ""))
        page.go("run")
        self.assertFalse(page.run_button.isEnabled())
        page._go_to_problem()
        self.assertEqual(page.step, "wind")
        page.airs.buttons["neutral"].click()
        self.assertFalse(page.clock_box.isVisibleTo(page))
        self.assertEqual(page.errors["local_time"].text(), "")

    def test_the_air_of_a_time_over_a_map(self):
        page = self.wind(speed=4.0)
        page.openers["map"] = projects_tests.MapServer()
        page._store({"ground": "nlcd", "direction": 270.0, "air": "clock", "local_time": "2026-07-15 23:00", "utc_offset": -6.0,
                     "air_temperature": 20.0, "cloud_cover": 0.0})
        self.assertEqual(page.clock_text.text(), "")                                   # until the ground upwind is known
        self.until(lambda: page.clock_text.text())
        self.assertIn("Stable air, Pasquill class E", page.clock_text.text())
        page._store({"speed": 1.0})
        self.until(lambda: page.upwind_error.text())
        self.assertIn("too calm", page.upwind_error.text())
        self.assertEqual(page.clock_text.text(), "")

    def test_the_temperature_with_height(self):
        page = self.wind()
        self.assertTrue(page.above_box.isVisibleTo(page))
        self.assertFalse(page.profile_box.isVisibleTo(page) or page.theta_box.isVisibleTo(page))
        page.theta_sources.buttons["given"].click()
        self.assertTrue(page.profile_box.isVisibleTo(page) and page.theta_box.isVisibleTo(page))
        self.assertEqual([f.text() for f in page.profile_fields.values()], ["300", "1000", "200", "5", "3"])
        self.assertEqual([page.errors[k].text() for k in settings.PROFILE], [""] * 5)
        self.typed(page.profile_fields["inversion_width"], "10")
        self.assertIn("at least 25 m wide", page.errors["inversion_width"].text())
        self.typed(page.profile_fields["inversion_width"], "25")
        self.assertEqual(page.errors["inversion_width"].text(), "")
        page.airs.buttons["unstable"].click()                          # always held
        self.assertTrue(page.profile_box.isVisibleTo(page) and not page.theta_box.isVisibleTo(page))
        self.assertEqual(project.load(page.project.folder).settings["inversion_width"], 25.0)
        page.sources.buttons["column"].click()
        self.assertFalse(page.above_box.isVisibleTo(page) or page.theta_box.isVisibleTo(page))

    def test_the_strength_over_a_map(self):
        page = self.wind(speed=5.0)
        maps = projects_tests.MapServer()
        page.openers["map"] = maps
        page._store({"ground": "nlcd", "direction": 270.0, "air": "unstable", "obukhov_length": -100.0})
        self.assertEqual(page.air_text.text(), "")                                     # until the ground upwind is known
        self.until(lambda: page.air_text.text())
        self.assertIn("Obukhov length -100 m", page.air_text.text())
        page._store({"strength_from": "flux", "heat_flux": 0.5, "speed": 2.0})
        self.until(lambda: page.upwind_error.text())
        self.assertIn("with this heat flux the wind at 10 m is at least", page.upwind_error.text())
        self.assertEqual(page.air_text.text(), "")

    def test_the_temperature_is_asked_for_in_stable_air_only(self):
        page = self.wind()
        self.assertFalse(page.theta_box.isVisibleTo(page))
        page.airs.buttons["stable"].click()
        self.assertTrue(page.theta_box.isVisibleTo(page))
        self.assertTrue(page.temperatures.buttons["solved"].isChecked())               # held air may not settle in a light wind
        page.temperatures.buttons["frozen"].click()
        self.assertEqual(project.load(page.project.folder).settings["temperature"], "frozen")
        path = os.path.join(self.dir, "mast.txt")
        for row, asked in (("300", False), ("303", True)):
            with open(path, "w") as out:
                out.write("10 6 240 300\n200 12 240 %s\n%s" % (row, "" if asked else "\n"))
            page._store({"wind_from": "file", "wind_file": path})
            self.assertEqual(page.theta_box.isVisibleTo(page), asked)
        page.sources.buttons["column"].click()
        self.assertFalse(page.theta_box.isVisibleTo(page))

    def test_a_wind_file(self):
        page = self.wind(wind_from="file", speed="")
        good, wrong = os.path.join(self.dir, "mast.txt"), os.path.join(self.dir, "wrong.txt")
        for path, text in ((good, "10 6 170\n200 12 190\n"), (wrong, "10 6 230\n5 12 250\n")):
            with open(path, "w") as out:
                out.write(text)
        page._store({"wind_file": wrong})
        self.assertIn("must rise", page.errors["wind_file"].text())
        self.assertFalse(page.wind_text.isVisibleTo(page))
        page.go("run")
        self.assertFalse(page.run_button.isEnabled())
        page._store({"wind_file": good})
        self.assertTrue(page.run_button.isEnabled())
        self.assertIn("6 m/s from south (170°) at 10 m, 12 m/s at 200 m", page.wind_text.text())
        self.assertIn("Above 200 m the wind stays", page.wind_text.text())
        p = self.go(page)
        self.assertEqual(p.status, "steady")
        with open(os.path.join(p.run_dir, "inputs")) as handle:
            self.assertIn("inflow_file", handle.read())

    def test_the_roughness_upwind(self):
        page = self.wind()
        self.assertEqual(page.upwind_text.text(), "0.1 m, the site's one value.")
        maps = projects_tests.MapServer()
        page.openers["map"] = maps
        page._store({"ground": "nlcd", "season": "summer", "direction": 270.0})
        self.until(lambda: page.upwind_text.text().startswith("0.3 m, from the NLCD map"))
        self.assertIn("Roughness upwind: 0.3 m", page.caption.text())
        page._store({"direction": 90.0})
        self.assertIn("Working it out", page.upwind_text.text())
        self.until(lambda: "from the NLCD map" in page.upwind_text.text())
        self.assertNotIn("0.3 m", page.upwind_text.text())
        self.assertEqual(len(maps.asked), 1)
        self.w.run.openers["map"] = maps
        path = os.path.join(self.dir, "mast.txt")
        for low, words in (("1", "too close"), ("10", "")):                 # the file corrected under its name
            with open(path, "w") as out:
                out.write("%s 6 270\n200 12 270\n" % low)
            page._store({"wind_from": "file", "wind_file": path})
            page.go("run")
            page.go("wind")
            self.until(lambda: "from the NLCD map" in page.upwind_text.text())
            self.assertIn(words, page.upwind_error.text() or "")
            self.assertEqual(bool(page.upwind_error.text()), bool(words))
        page._store({"wind_from": "described"})
        page._store({"speed": "fast"})
        self.assertEqual(page.upwind_text.text(), "Known once the site and the wind are.")

    def test_a_late_answer_is_not_shown(self):
        """The map of the last settings arrives after the ground was changed to grass, and the run does not wait for it."""
        gate, maps = threading.Event(), projects_tests.MapServer()
        self.addCleanup(gate.set)

        def slow(url, timeout):
            gate.wait(30.0)
            return maps(url, timeout)
        page = self.wind()
        page.openers["map"] = slow
        page._store({"ground": "nlcd"})
        self.until(lambda: page._upwind_task is not None)
        task = page._upwind_task
        page._store({"ground": "grass"})
        self.assertTrue(task.dropped)
        self.assertEqual(page.upwind_text.text(), "0.1 m, the site's one value.")
        self.assertEqual(self.go(page).status, "steady")                      # with the server still silent
        gate.set()
        page.go("wind")
        end = time.time() + 1.0
        self.until(lambda: time.time() > end)
        self.assertEqual(page.upwind_text.text(), "0.1 m, the site's one value.")

    def test_stop_while_another_download_holds_the_file(self):
        gate = threading.Event()
        self.addCleanup(gate.set)
        page = self.wind()
        page.openers["map"] = lambda url, timeout: gate.wait(30.0) and None
        page._store({"ground": "nlcd"})
        self.until(lambda: page._upwind_task is not None and len(maps_held(page)) == 1)
        page.start()
        self.until(lambda: self.w.run.running() and "land cover" in self.w.run.stage)
        self.w.run.stop()
        self.until(lambda: not self.w.run.running(), 5.0)
        self.assertEqual(page.project.status, "stopped")

    def test_a_project_that_another_window_runs(self):
        page = self.wind()
        page.openers["map"] = projects_tests.MapServer()
        with mock.patch.object(steadypage, "runs_elsewhere", return_value=False):
            page._store({"ground": "nlcd"})
        with mock.patch.object(steadypage, "runs_elsewhere", return_value=True):
            page._find_upwind()
        self.assertIn("another window runs", page.upwind_text.text())
        page.upwind_retry.click()
        self.until(lambda: "from the NLCD map" in page.upwind_text.text())

    def test_no_land_cover_map(self):
        page = self.wind()
        page.openers["map"] = NoNetwork()
        page._store({"ground": "nlcd"})
        self.until(lambda: page.upwind_retry.isVisibleTo(page))
        self.assertEqual(page.upwind_text.text(), "Not known.")
        self.assertTrue(page.upwind_error.text())
        page.openers["map"].__class__ = projects_tests.MapServer
        page.openers["map"].change, page.openers["map"].asked = None, []
        page.upwind_retry.click()
        self.until(lambda: "from the NLCD map" in page.upwind_text.text())
        self.assertFalse(page.upwind_error.isVisibleTo(page))


@unittest.skipUnless(HAVE_PLOTS, "matplotlib is not installed")
class PlotTests(QtTests):
    """The made-up result: from 240 degrees of the grid, 0.8 m/s for each metre above the ground."""

    def result(self, method="full"):
        p = self.project()
        library_tests.uniform_run(p.run_dir, 240.0, 8.0, k=1.5, sloped=True)
        half = 0.5 * library_tests.DX * library_tests.NX
        case, _ = validate({"case": {"name": "run"}, "domain": {"center_lat_lon": [projects_tests.LAT, projects_tests.LON],
                                                                "half_width": half, "top": 1000.0},
                            "mesh": {"preset": "coarse"}, "surface": {"roughness": 0.1},
                            "wind": {"speed": 8.0, "height": 10.0, "direction": 240.0}})
        with open(os.path.join(p.run_dir, "case_resolved.yaml"), "w", encoding="utf-8") as out:
            projects_tests.yaml.safe_dump(case, out)
        p.settings.update(width_km=0.0015 * half, length_km=0.0015 * half, method=method)
        p.ran, p.status, p.plotfile = dict(p.settings), "steady", "plt00010"
        p.save()
        with mock.patch.object(settings, "WIDTHS", (0.01, 20.0)):
            page = self.open(p, "results")
        self.assertIsNotNone(page._results, page.none.text())
        page.plots.fields["shown"].setText("100")                  # this domain is 120 m high
        page.look("plots")
        return page, page.plots

    def test_the_plots(self):
        page, plots = self.result()
        page.map.picked.emit(20.0, -30.0)
        for kind in ("xy", "xz", "yz", "profile", "x", "y"):
            plots.kinds.buttons[kind].click()
            self.assertEqual(plots.error.text(), "", kind)
            drawn, var, at, values = plots._drawn
            self.assertEqual((drawn, var), (kind, "speed"))
            if kind in ("x", "y"):
                values = values[0][1]                                                # (the distance, the value)
            values = projects_tests.np.ma.masked_invalid(projects_tests.np.asarray(values, dtype=float)).compressed()
            if kind in ("xy", "x", "y"):
                projects_tests.np.testing.assert_allclose(values, 8.0, rtol=1e-6)       # at 10 m everywhere
            self.assertTrue(values.size)
            if "x" in at:
                self.assertEqual(at["x"], 20.0)
            if "y" in at:
                self.assertEqual(at["y"], -30.0)
        plots.kinds.buttons["x"].click()
        plots.variable.setCurrentIndex(plots.variable.findData("tke"))
        plots.save()
        files = [f for f in os.listdir(plots.folder) if f.endswith(".png")]
        self.assertEqual(files, ["ridge_x_tke_y-30_height10.png"])
        with open(os.path.join(plots.folder, files[0]), "rb") as handle:
            self.assertEqual(handle.read(4), b"\x89PNG")

    def test_wrong_fields(self):
        page, plots = self.result()
        plots.use("centre")
        for kind, key, text, words in (("xy", "height", "0", "Height above ground must be between"),
                                       ("xy", "height", "high", "must be between"), ("xz", "y", "9999", "y must be between -"),
                                       ("yz", "x", "nan", "x must be a number"), ("x", "height", "99999", "must be between"),
                                       ("profile", "shown", "-1", "Show up to must be between"), ("y", "x", "", "x must be")):
            plots.kinds.buttons[kind].click()
            before = plots.fields[key].text()
            plots.fields[key].setText(text)
            plots.fields[key].editingFinished.emit()
            self.assertIn(words, plots.error.text(), (kind, text))
            self.assertFalse(plots.save_button.isEnabled())
            self.assertFalse(plots.figure.axes)                  # no plot left that is not the fields'
            plots.fields[key].setText(before)
            plots.draw()
            self.assertEqual(plots.error.text(), "")

    def test_the_axes(self):
        """Latitude and longitude at first; the place stays the same whichever way it is named."""
        page, plots = self.result()
        page.map.picked.emit(20.0, -30.0)
        self.assertEqual((plots.systems.currentData(), plots.titles["x"].text(), plots.titles["y"].text()),
                         ("degrees", "Longitude", "Latitude"))
        lat, lon = projects_tests.LAT, projects_tests.LON
        self.assertAlmostEqual(float(plots.fields["y"].text()), lat - 30.0 / 111100.0, delta=2e-5)
        self.assertAlmostEqual(float(plots.fields["x"].text()), lon + 20.0 / 80900.0, delta=2e-5)
        words = {"degrees": ("Longitude (degrees)", "Latitude (degrees)", "through latitude 43.39"),
                 "centre": ("Distance east of the centre (m)", "Distance north of the centre (m)", "30 m south of the centre"),
                 "utm": ("Easting, UTM zone 12N (m)", "Northing, UTM zone 12N (m)", "northing 48")}
        east, north = (float(v) for v in projects_tests.geo.latlon_to_utm(lat, lon)[:2])
        for system in ("degrees", "centre", "utm", "centre", "degrees"):
            plots.systems.setCurrentIndex(plots.systems.findData(system))
            for kind in ("xy", "xz", "yz", "profile", "x", "y"):
                plots.kinds.buttons[kind].click()
                self.assertEqual(plots.error.text(), "", (system, kind))
                at = plots._drawn[2]
                self.assertEqual([at[k] for k in ("x", "y") if k in at], [v for k, v in (("x", 20.0), ("y", -30.0)) if k in at])
                ax = plots.figure.axes[0]
                if kind == "xy":
                    self.assertEqual((ax.get_xlabel(), ax.get_ylabel()), words[system][:2])
                    self.assertAlmostEqual(ax.get_xlim()[1], plots.half[0])
                    edge = plots.site.ticks(system, "x", -plots.half[0], plots.half[0], -plots.half[1])[0]
                    self.assertLess(max(abs(a - b) for a, b in zip(ax.get_xticks(), edge)), 1e-6)
                elif kind in ("xz", "x"):
                    self.assertEqual(ax.get_xlabel(), words[system][0])
                    self.assertIn(words[system][2], ax.get_title())
                    self.assertTrue(ax.get_xticklabels()[0].get_text())
                elif kind in ("yz", "y"):
                    self.assertEqual(ax.get_xlabel(), words[system][1])
        plots.use("centre")
        plots.fields["height"].setText("33")
        plots.clear()                                                      # for another project
        self.assertEqual([plots.fields[k].text() for k in ("x", "y", "height")], ["0", "0", "10"])
        self.assertEqual(plots._place, (0.0, 0.0))
        page._show_plots()
        plots.systems.setCurrentIndex(plots.systems.findData("utm"))
        self.typed(plots.fields["x"], "%.0f" % (east + 40.0))
        self.typed(plots.fields["y"], "%.0f" % (north + 10.0))
        plots.systems.setCurrentIndex(plots.systems.findData("centre"))
        self.assertEqual([plots.fields[k].text() for k in ("x", "y")], ["40", "10"])

    def test_places_that_are_refused(self):
        page, plots = self.result()
        for system, kind, key, text, words in (
                ("degrees", "xz", "y", "44", "Latitude must be between 43."), ("degrees", "yz", "x", "113.02", "Longitude must be between -113."),
                ("utm", "yz", "x", "20", "Easting must be between 336"), ("utm", "xz", "y", "", "Northing must be a number"),
                ("degrees", "xz", "y", "136.6044", "Latitude must be between 43."), ("degrees", "profile", "y", "-91", "Latitude must be between 43."),
                ("centre", "yz", "x", "1e18", "x must be between -"),
                ("centre", "profile", "y", "9999", "y must be between -")):
            plots.use(system)
            plots.kinds.buttons[kind].click()
            self.assertEqual(plots.error.text(), "")
            self.typed(plots.fields[key], text)
            self.assertIn(words, plots.error.text())
            self.assertFalse(plots.figure.axes)
            plots.set_point(0.0, 0.0)
        plots.use("centre")                                                # a refused place is not carried to other axes or slices
        plots.kinds.buttons["yz"].click()
        self.typed(plots.fields["x"], "1e9")
        plots.use("degrees")
        self.assertEqual((plots.error.text(), [f.text()[:4] for f in (plots.fields["x"], plots.fields["y"])]), ("", ["-113", "43.4"]))
        plots.kinds.buttons["xz"].click()
        self.typed(plots.fields["y"], "80")
        plots.kinds.buttons["yz"].click()
        self.typed(plots.fields["x"], plots.fields["x"].text()[:-1] + "0")
        self.assertEqual(plots.error.text(), "")
        plots.use("centre")
        self.typed(plots.fields["x"], "12")
        plots.use("utm")
        self.assertAlmostEqual(float(plots.fields["x"].text()), plots.site.origin[0] + 12.0, delta=0.51)
        plots.use("centre")
        plots.kinds.buttons["xz"].click()
        plots.fields["x"].setText("wide")                                  # not asked for by this slice
        self.typed(plots.fields["y"], "10")
        self.assertEqual((plots.error.text(), plots._drawn[2]["y"]), ("", 10.0))

    def test_a_result_without_a_place(self):
        page, plots = self.result()
        os.remove(os.path.join(page.project.run_dir, "case_resolved.yaml"))
        page._results = None
        page._show_plots()
        self.assertIn("Choose the distance from the centre", plots.error.text())
        plots.systems.setCurrentIndex(plots.systems.findData("centre"))
        self.assertEqual((plots.error.text(), plots.fields["y"].text()), ("", "0"))

    def test_the_axes_are_kept_on_this_computer(self):
        self.window().steady_page.plots.use("utm")
        self.assertEqual(self.w.store.value("axes"), "utm")
        for kept, wanted in (("utm", "utm"), ("miles", "degrees")):
            self.w.store.setValue("axes", kept)
            self.assertEqual(self.w._stored_axes(), wanted)

    def test_a_result_that_is_gone_or_damaged(self):
        import steer_plot
        page, plots = self.result()
        with mock.patch.object(steer_plot, "plot_section", side_effect=ValueError("half drawn")):
            plots.draw()
        self.assertIn("half drawn", plots.error.text())
        self.assertFalse(plots.figure.axes)
        os.remove(os.path.join(page.project.plot_path(), "Level_0", "Cell_H"))
        plots._run = None
        plots.draw()
        self.assertIn("cannot be plotted", plots.error.text())
        page._store({"speed": 9.0})
        self.assertIsNone(plots.path)
        self.assertFalse(plots.kinds.isEnabled())
        self.assertIn("changed after the last run", plots.nothing.text())

    def test_a_direction_through_north(self):
        from matplotlib.figure import Figure
        from steer_window import plots
        for across in (True, False):
            ax = Figure().add_subplot()
            values, other = [358.0, float("nan"), 359.0, 1.0, 3.0], [0, 1, 2, 3, 4]
            ax.plot(*((values, other) if across else (other, values)))
            plots.through_north(ax, across)
            projects_tests.np.testing.assert_allclose(ax.lines[0].get_data()[0 if across else 1][[0, 2, 3, 4]], [358, 359, 361, 363])
            axis = ax.xaxis if across else ax.yaxis
            self.assertEqual([axis.get_major_formatter()(v, 0) for v in (359.0, 360.0, 361.0)], ["359", "0", "1"])
            low, high = ax.get_xlim() if across else ax.get_ylim()
            self.assertTrue(350.0 < low < high < 370.0)

    def test_which_plots_unwrap_the_direction(self):
        from steer_window import plots as module
        _, plots = self.result()
        for var, kind, wanted in (("direction", "profile", [True]), ("direction", "x", [False]), ("direction", "y", [False]),
                                  ("direction", "xy", []), ("speed", "profile", [])):
            with mock.patch.object(module, "through_north") as call:
                plots.kinds.buttons[kind].click()
                plots.variable.setCurrentIndex(plots.variable.findData(var))
                call.reset_mock()
                plots.draw()
            self.assertEqual(plots.error.text(), "")
            self.assertEqual([c.args[1] for c in call.call_args_list], wanted)

    def test_the_temperature(self):
        """300 K everywhere in the made-up result."""
        _, plots = self.result()
        plots.kinds.buttons["x"].click()
        plots.variable.setCurrentIndex(plots.variable.findData("theta"))
        self.assertEqual(plots.error.text(), "")
        projects_tests.np.testing.assert_allclose(plots._drawn[3][0][1], 300.0)
        for kind in ("xz", "xy", "profile"):
            plots.kinds.buttons[kind].click()
            self.assertEqual(plots.error.text(), "")

    def test_a_result_replaced_by_another_window(self):
        page, plots = self.result()
        header = os.path.join(page.project.plot_path(), "Header")
        os.utime(header, (1.0e9, 1.0e9))
        plots.draw()
        self.assertIn("Another run replaced this result", plots.error.text())
        os.remove(header)
        plots.show_result(page.project.plot_path(), (100.0, 100.0), False, "", "")     # gone in between
        self.assertIsNone(plots.path)

    def test_the_results_page_need_not_have_been_open(self):
        page, _ = self.result()
        page.plots.fields["y"].setText("9000")
        page = self.open(project.load(page.project.folder), "site")
        self.assertEqual([page.plots.fields[k].text() for k in ("x", "y")], ["", ""])        # no site yet
        page.plots.fields["shown"].setText("100")
        with mock.patch.object(settings, "WIDTHS", (0.01, 20.0)):
            page.look("plots")
        self.assertIsNotNone(page.plots.path)
        self.assertTrue(page.plots.kinds.isEnabled())
        self.assertEqual(page.plots._place, (0.0, 0.0))
        page.go("wind")
        page._store({"speed": 9.0})                                             # still on the tab
        self.assertIsNone(page.plots.path)

    def test_without_matplotlib(self):
        from steer_window import plots as plots_mod
        with mock.patch.dict(sys.modules, {"matplotlib.backends.backend_qtagg": None}):
            page, plots = self.result()
            page.look("residuals")
            rows = logparse.LogReader().feed(LOG)
            for _ in range(3):
                page.residuals.add(rows)
                page.residuals.draw()
                plots.draw()
            self.assertEqual((page.residuals.plot.layout().count(), plots.holder.count()), (1, 1))
            self.assertEqual(plots.canvas.text(), plots_mod.NO_MATPLOTLIB)
            self.assertFalse(plots.nothing.isVisibleTo(page))

    def test_no_turbulence_in_a_quick_estimate(self):
        page, plots = self.result()
        plots.variable.setCurrentIndex(plots.variable.findData("tke"))
        plots.show_result(page.project.plot_path(), (100.0, 100.0), True, "", "")
        plots.path = None
        plots.show_result(page.project.plot_path(), (100.0, 100.0), True, "", "")
        self.assertEqual((plots.variable.findData("tke"), plots.variable.findData("theta")), (-1, -1))
        self.assertEqual(plots.variable.currentData(), "speed")


class ResidualTests(QtTests):
    def test_a_run_and_the_last_run(self):
        page = self.open(self.project())
        self.assertIn("no residuals", page.residuals.title.text())
        os.environ["FAKE_STEER"] = "sleep"
        page.start()
        self.until(lambda: len(page.residuals.rows) == 3)
        self.assertEqual(page.view.currentWidget(), page.residuals)
        self.assertEqual(page.residuals.title.text(), "The wind over the site")
        if HAVE_PLOTS:
            self.until(lambda: page.residuals.figure is not None and page.residuals.figure.axes)       # drawn as it goes
            self.assertEqual(len(page.residuals.figure.axes[0].lines), 8)
        lines = page.residuals.text.toPlainText().split("\n")
        self.assertEqual((lines[0].split()[0], len(lines), lines[3].split()[0]), ("Iter", 4, "3"))
        self.open(self.project("other"))                                        # away and back while it runs
        self.assertEqual(page.residuals.rows, [])
        page = self.open(self.w.run.project)
        self.assertEqual((page.residuals.title.text(), len(page.residuals.rows)), ("The wind over the site", 3))
        self.w.run.stop()
        self.until(lambda: not self.w.run.running())
        page = self.open(self.project("another"))
        self.assertEqual(page.residuals.rows, [])
        page = self.open(project.load(os.path.join(self.root, "ridge")))
        self.assertEqual((page.residuals.title.text(), len(page.residuals.rows)), ("The last run", 3))

    @unittest.skipUnless(HAVE_PLOTS, "matplotlib is not installed")
    def test_the_curves(self):
        from matplotlib.figure import Figure
        from steer_window import plots
        ax = Figure().add_subplot()
        rows = logparse.LogReader().feed(LOG.replace("1.435e+00", "      nan"))
        plots.curves(ax, rows)
        lines = {line.get_label(): line for line in ax.lines}
        self.assertEqual(ax.get_yscale(), "log")
        self.assertEqual(list(lines["u"].get_xdata()), [1, 2, 10, 20])
        self.assertEqual(lines["u"].get_ydata()[3], 2.060e-05)
        self.assertEqual(lines["r (has to fall below 0.0001)"].get_ydata()[2], 2.423e-01)
        self.assertNotEqual(lines["k"].get_ydata()[0], lines["k"].get_ydata()[0])       # NaN: a gap, not a zero
        many = [logparse.Row(None, n, 1.0, "lusgs", rows[0].residuals, 1.0 / n, "", n) for n in range(1, 10001)]
        ax = Figure().add_subplot()
        plots.curves(ax, many)
        x = ax.lines[0].get_xdata()
        self.assertLessEqual(len(x), plots.MOST_POINTS)
        self.assertEqual((x[0], x[-1]), (1, 10000))


class RunTests(QtTests):
    def test_a_steady_run(self):
        page = self.open(self.project())
        p = self.go(page)
        self.assertEqual((p.status, p.plotfile, p.iterations, page.step), ("steady", "plt00003", 3, "results"))
        self.assertEqual(project.load(p.folder).status, "steady")
        with open(os.path.join(p.run_dir, "args.txt")) as handle:
            self.assertEqual(handle.read(), "inputs")
        with open(os.path.join(p.run_dir, "log.txt")) as handle:
            self.assertIn("steer: wrote plt00003", handle.read())
        page._store({"speed": 9.0})
        self.assertFalse(p.has_result())                                # the result was of another wind
        self.assertIn("changed after the last run", page.none.text())

    def test_how_runs_end(self):
        page = self.open(self.project())
        for how, status, words in (("abort", "failed", "mesh.dz0 is not possible"), ("diverged", "diverged", "diverged after 3"),
                                   ("nothing", "failed", "wrote no result"), ("not steady", "not steady", "not steady after")):
            p = self.go(page, how)
            self.assertEqual(p.status, status, how)
            self.assertIn(words, p.message)
            self.assertEqual(p.has_result(), how == "not steady")
        self.assertEqual(page.longer_button.text(), "Run again with 6 iterations")
        self.assertTrue(page.longer_button.isVisibleTo(page.run_box))
        os.environ["FAKE_STEER"] = "steady"
        with mock.patch.object(steadypage.results, "Results", side_effect=results.ResultError("x")):
            page.start(True)
            self.until(lambda: not self.w.run.running())
        self.assertEqual(p.status, "steady")
        with open(os.path.join(p.run_dir, "inputs")) as handle:
            self.assertRegex(handle.read(), r"steady.max_iterations *= 6\b")

    def test_run_while_the_terrain_loads(self):
        page = self.open(self.project())
        with mock.patch.object(steadypage.prepare, "terrain", side_effect=lambda *a, **k: time.sleep(0.3) or 1 / 0):
            page._ground_key = None
            page._fetch_ground()
            os.environ["FAKE_STEER"] = "steady"
            with mock.patch.object(steadypage.results, "Results", side_effect=results.ResultError("x")):
                page.start()
                self.assertFalse(self.w.run.running())
                self.until(lambda: page.project.status == "steady")

    def test_a_refused_run_keeps_the_last_result(self):
        page = self.open(self.project())
        p = self.go(page)
        path = os.path.join(self.dir, "hill.asc")
        with open(path, "rb") as handle:
            whole, stat = handle.read(), os.stat(path)
        projects_tests.hill(path, half=1500.0)
        self.go(page)
        self.assertEqual((p.status, p.plotfile, p.iterations), ("steady", "plt00003", 3))
        self.assertEqual(p.shown_status(), "changed")                              # its terrain is not that of the result
        page.go("run")
        self.assertIn("does not reach the whole site", page.solver_error.text())
        with open(path, "wb") as handle:
            handle.write(whole)
        os.utime(path, ns=(stat.st_atime_ns, stat.st_mtime_ns))
        self.assertTrue(p.has_result())
        self.assertEqual(self.w.run.why_not(self.project("other").folder), [])     # and says it on this project only

    def test_a_full_disk(self):
        page = self.open(self.project())
        os.environ["FAKE_STEER"] = "sleep"
        page.start()
        self.until(lambda: "iteration 3" in page.stage.text())
        self.w.run._log.close()

        class Full:
            def write(self, text):
                raise OSError(28, "No space left on device")
            close = flush = lambda self: self.write("")
        self.w.run._log = Full()
        with mock.patch.object(self.w.run, "_decoder", mock.Mock(decode=lambda data: "text")):
            self.w.run._read()
            self.until(lambda: not self.w.run.running())
        self.assertEqual(page.project.status, "failed")
        self.assertIn("No space left", page.project.message)

    def test_stop(self):
        page = self.open(self.project())
        os.environ["FAKE_STEER"] = "sleep"
        page.start()
        self.until(lambda: "iteration 3" in page.stage.text())
        self.assertFalse(page.speed.isEnabled())
        page._edit("speed", 20.0)
        page._choose_place("Elsewhere", 40.0, -100.0)
        self.assertEqual((page.project.settings["speed"], page.project.settings["lat"]), (8.0, projects_tests.LAT))
        self.assertEqual(page.save_error.text(), "")                    # and no other window is to blame
        self.assertFalse(self.w.run.start(self.project("other")))
        self.assertIn("ridge is running", self.w.run.problems[0])
        start = time.time()
        page.stop_button.click()
        self.until(lambda: not self.w.run.running())
        self.assertLess(time.time() - start, 4.0)
        self.assertEqual(page.project.status, "stopped")
        self.assertTrue(page.speed.isEnabled())

    def test_closing_stops_the_run(self):
        page = self.open(self.project())
        os.environ["FAKE_STEER"] = "sleep"
        page.start()
        self.until(lambda: "iteration 3" in page.stage.text())
        box = QtWidgets.QMessageBox
        with mock.patch.object(box, "question", return_value=box.No):
            self.assertFalse(self.w.close())
        self.assertTrue(self.w.run.running())
        folder = page.project.folder
        with mock.patch.object(box, "question", return_value=box.Yes):
            self.assertTrue(self.w.close())
        self.assertEqual(project.load(folder).status, "stopped")

    def test_two_windows(self):
        p = self.project()
        page = self.open(p)
        lock = work.lock_of(p)
        self.assertTrue(lock.tryLock(0))
        try:
            page.start()
            self.assertIn("Another STEER window", page.solver_error.text())
        finally:
            lock.unlock()

    def test_a_file_that_does_not_reach_the_site(self):
        p = self.project()
        projects_tests.hill(os.path.join(self.dir, "hill.asc"), half=1500.0)
        page = self.open(p)
        self.assertEqual(self.go(page).status, "failed")
        self.assertIn("does not reach the whole site", page.outcome_log.text())


class SolverTests(QtTests):
    def test_a_missing_solver(self):
        self.store.setValue("solver/executable", self.dir + "/none")
        page = self.open(self.project())
        page.start()
        self.assertIn("is not at", page.solver_error.text())
        self.assertTrue(page.solver_button.isVisibleTo(page.run_box))
        self.assertEqual(page.project.status, "new")

    def test_the_checks(self):
        most = QtCore.QThread.idealThreadCount()
        for args, words in (((self.steer, 1, "", self.steer), ""), (("", 1, "", None), "was not found"),
                            ((self.steer, 0, "", self.steer), "between 1 and"), ((self.steer, "two", "", self.steer), "whole number"),
                            ((self.steer, 1.5, "", self.steer), "whole number"), ((self.steer, most + 1, "", self.steer), "whole number"),
                            ((self.steer, 2, "mpiexec -n 2", self.steer), "Write {ranks}, with its braces"),
                            ((self.steer, 2, "nompi-here -n {ranks}", self.steer), "was not found"),
                            ((self.steer, 2, "'mpiexec -n {ranks}", self.steer), "cannot be read")):
            got = work.check_solver(*args)
            self.assertTrue(words in got if words else got == "", (args, got))

    def test_the_dialog(self):
        from steer_window.window import SolverDialog
        w = self.window()
        dialog = SolverDialog(w.solver, w)
        for path, processors, words in (("steer", "1", "whole path"), (self.dir + "/none", "1", "is not at"),
                                        (self.dir, "1", "is not at"), (self.steer, "0", "whole number"),
                                        (self.steer, "", "whole number")):
            dialog.path.setText(path)
            dialog.processors.setText(processors)
            dialog.accept()
            self.assertIn(words, dialog.error.text())
            self.assertEqual(dialog.result(), 0)
        dialog.path.setText(self.steer)
        dialog.processors.setText("1")
        dialog.accept()
        self.assertEqual((dialog.result(), w.solver.executable, w.solver.processors), (1, self.steer, 1))

    def test_a_solver_without_mpi(self):
        """mpiexec starts a serial steer twice: two runs in one folder. The log's rank count shows it."""
        run_twice = os.path.join(self.dir, "mpi")
        with open(run_twice, "w") as out:
            out.write('#!/bin/sh\nshift 2\nexec "$@"\n')
        os.chmod(run_twice, 0o755)
        self.store.setValue("solver/processors", 2)
        self.store.setValue("solver/launcher", run_twice + " -n {ranks}")
        page = self.open(self.project())
        self.assertEqual(self.go(page, "sleep").status, "failed")
        self.assertIn("runs on 1 processor only", page.project.message)


    def test_the_ranks_end_with_mpiexec(self):
        """A refused MPI run is asked to end, so that mpiexec ends its ranks; a kill would leave them running."""
        said = os.path.join(self.dir, "ended")
        run_all = os.path.join(self.dir, "mpi")
        with open(run_all, "w") as out:
            out.write('#!/bin/sh\nshift 2\n"$@" &\ntrap "kill $!; touch %s; exit 1" TERM\nwait\n' % said)
        os.chmod(run_all, 0o755)
        self.store.setValue("solver/processors", 2)
        self.store.setValue("solver/launcher", run_all + " -n {ranks}")
        page = self.open(self.project())
        self.assertEqual(self.go(page, "sleep").status, "failed")
        self.assertTrue(os.path.isfile(said))


class OtherProjectTests(QtTests):
    def test_a_kind_without_pages(self):
        p = self.project()
        p.kind = "solar"
        p.save()
        page = self.window().projects_page
        self.assertFalse(page.action.isEnabled())
        self.assertIn("no pages", page.text.text())

    def test_a_project_another_window_runs(self):
        page = self.open(self.project(), "wind")
        lock = work.lock_of(page.project)
        self.assertTrue(lock.tryLock(0))
        try:
            page._edit("speed", 20.0)
            self.assertIn("Another STEER window", page.save_error.text())
            self.assertEqual(page.project.settings["speed"], 8.0)
        finally:
            lock.unlock()

    def test_closing_during_a_download(self):
        """The program ends at once while a download hangs."""
        import subprocess
        code = ("import sys, time; sys.path.insert(0, %r)\n"
                "from PySide6 import QtCore, QtWidgets\n"
                "app = QtWidgets.QApplication([])\n"
                "from steer_window.work import Task\n"
                "Task(lambda task: time.sleep(30), print, print)\n"
                "Task.drop_all(100)\n" % HERE)
        start = time.time()
        self.assertEqual(subprocess.run([sys.executable, "-c", code]).returncode, 0)
        self.assertLess(time.time() - start, 15.0)


class DrawingTests(QtTests):
    def test_the_map_is_turned_to_grid_north(self):
        """2.02 degrees west of the central meridian at 43.4 N grid north is 1.39 degrees west of true north."""
        page = self.open(self.project(direction=240.0), "wind")
        self.assertAlmostEqual(page.map.turn, -1.388, places=2)
        self.assertAlmostEqual(page.map.wind, 241.388, places=2)

    def test_contours_of_a_plane(self):
        """The contour z = 30 of z = 10 x is the line x = 3."""
        from steer_window import canvas
        x = np.arange(6.0)
        X, _ = np.meshgrid(x, x)
        ends = np.asarray(canvas.contour_segments(x, x, 10.0 * X, 30.0)).reshape(-1, 2)
        self.assertTrue(len(ends))
        np.testing.assert_allclose(ends[:, 0], 3.0, atol=1e-9)
        self.assertAlmostEqual(np.ptp(ends[:, 1]), 5.0)

    def test_results_on_the_page(self):
        """A run whose wind is 8 m/s at 10 m, on the page: scale, reading, exports, and nothing outside the area."""
        p = self.project(direction=240.0)
        library_tests.uniform_run(p.run_dir, 240.0, 8.0, k=1.5)
        p.status, p.plotfile, p.last_run, p.ran = "steady", "plt00010", "2026-12-26T10:00:00", dict(p.settings)
        half = 0.5 * library_tests.DX * library_tests.NX
        case, _ = validate({"case": {"name": "run"}, "domain": {"center_lat_lon": [43.4, -113.02], "half_width": half,
                                                                "top": 1000.0},
                            "mesh": {"preset": "coarse"}, "surface": {"roughness": 0.1},
                            "wind": {"speed": 8.0, "height": 10.0, "direction": 240.0}})
        with open(os.path.join(p.run_dir, "case_resolved.yaml"), "w") as out:
            yaml.safe_dump(case, out)
        p.save()
        page = self.open(p, "results")
        self.assertEqual((page.low.text(), page.high.text()), ("8.0 m/s", "8.0 m/s"))
        page.map.picked.emit(0.0, 0.0)
        self.assertIn("8.0 m/s from southwest (239°), turbulence 12 %", page.reading.text())
        page.map.picked.emit(99999.0, 0.0)
        self.assertIn("outside the area", page.reading.text())
        page.heights.buttons[40.0].click()
        self.assertEqual(page.high.text(), "32.0 m/s")
        for kind, name in (("picture", "ridge_40m_speed.png"), ("grid", "ridge_40m_vel.tif"), ("earth", "ridge_40m.kmz")):
            page.export(kind)
            self.assertEqual(page.export_note.text(), "")
            self.assertTrue(os.path.getsize(os.path.join(p.folder, "export", name)) > 100, name)


if __name__ == "__main__":
    unittest.main()
