"""Work off the window's thread, and the run of a project."""
import codecs
import copy
import math
import os
import shutil
import threading

from PySide6 import QtCore

from . import prepare as prepare_mod
from . import project as project_mod
from . import settings as settings_mod
from .logparse import LogReader
from .runplan import RunError, command, find_steer, steps

MPI_COMMAND = "mpiexec -n {ranks}"
MPI_PLACES = ("/opt/homebrew/bin", "/usr/local/bin", "/opt/local/bin", "/usr/lib64/openmpi/bin", "/usr/lib64/mpich/bin")
STOP_GRACE_MS = 5000             # Stop: terminate (mpiexec passes it to the ranks), then kill after this
LOCK = ".steer_running.lock"
TOLERANCE = 1.0e-4               # steady.tolerance's default: the r that ends a run
STARTED = ("steer: set-up:", "steer: (")      # printed once the ranks are up


class Task(QtCore.QObject):
    """One function on its own thread. ``done(value)`` or ``failed(error)`` comes on the window's thread, unless the
    task was dropped: its answer is then no longer wanted. The thread is a daemon, so a download that hangs does not
    keep the window's program from ending."""

    done = QtCore.Signal(object)
    failed = QtCore.Signal(object)
    said = QtCore.Signal(str)
    _alive = set()                   # the tasks whose thread may still answer

    def __init__(self, work, done, failed, said=None):
        super().__init__()
        self._work, self.dropped = work, False
        self._take = {"done": done, "failed": failed, "said": said}
        # to methods of this object, which lives on the window's thread, and queued: an answer that comes at once still
        # waits until the caller has stored the task
        queued = QtCore.Qt.QueuedConnection
        self.done.connect(self._on_done, queued)
        self.failed.connect(self._on_failed, queued)
        self.said.connect(self._on_said, queued)
        Task._alive.add(self)
        self._thread = threading.Thread(target=self._run, daemon=True)
        self._thread.start()

    @QtCore.Slot(object)
    def _on_done(self, value):
        Task._alive.discard(self)
        self._give("done", value)

    @QtCore.Slot(object)
    def _on_failed(self, err):
        Task._alive.discard(self)
        self._give("failed", err)

    @QtCore.Slot(str)
    def _on_said(self, text):
        self._give("said", text)

    def _give(self, what, value):
        if not self.dropped and self._take[what] is not None:
            self._take[what](value)

    def _run(self):
        try:
            answer, value = self.done, self._work(self)
        except Exception as err:      # every reason is shown: a page that waits for ever says nothing
            answer, value = self.failed, err
        try:
            answer.emit(value)
        except RuntimeError:          # the program ends: there is no window left to answer
            pass

    def wait(self, ms):
        self._thread.join(ms / 1000.0)

    @classmethod
    def drop_all(cls, wait_ms=0):
        for task in list(cls._alive):
            task.dropped = True
            if wait_ms:
                task.wait(wait_ms)


def reason(err):
    """The words for an exception a Task ended with."""
    text = str(err).strip()
    return text if text else type(err).__name__


def lock_of(project):
    lock = QtCore.QLockFile(os.path.join(project.folder, LOCK))
    lock.setStaleLockTime(0)          # only a program that is gone makes it stale, not the time
    return lock


def runs_elsewhere(project):
    """Whether another window runs the project now."""
    if not os.path.isfile(os.path.join(project.folder, LOCK)):
        return False
    lock = lock_of(project)
    if lock.tryLock(0):
        lock.unlock()
        return False
    return lock.error() == QtCore.QLockFile.LockFailedError


class Solver:
    """Which steer the window runs and on how many processors (kept in the user's settings, not in a project)."""

    def __init__(self, store, frozen_dir=None):
        self.store, self.frozen_dir = store, frozen_dir

    @property
    def executable(self):
        return str(self.store.value("solver/executable", "") or "")

    @property
    def processors(self):
        value = settings_mod.number(self.store.value("solver/processors", 1))
        return int(value) if value is not None and value == int(value) else 0

    @property
    def launcher(self):
        return str(self.store.value("solver/launcher") or MPI_COMMAND)

    def save(self, executable, processors, launcher):
        self.store.setValue("solver/executable", executable)
        self.store.setValue("solver/processors", int(processors))
        self.store.setValue("solver/launcher", launcher)
        self.store.sync()

    def find(self):
        """The path of steer, or None."""
        named = self.executable
        path = find_steer(named or "steer", os.path.expanduser("~"), self.frozen_dir, given=bool(named))
        return path if path and os.access(path, os.X_OK) else None

    def problem(self):
        """Why the solver cannot run, or ''."""
        return check_solver(self.executable, self.processors, self.launcher, self.find())

    def keys(self):
        """The run.* keys of the case file."""
        return {"executable": self.find() or "steer", "ranks": self.processors, "mpi_launcher": self.launcher}


def find_program(name):
    """The path of an MPI launcher, or None. A window opened from the desktop has a shorter PATH than a terminal, so the usual
    places are looked at too."""
    return shutil.which(name) or shutil.which(name, path=os.pathsep.join(MPI_PLACES))


def check_solver(executable, processors, launcher, found):
    if found is None:
        if executable:
            return "The STEER solver is not at %s, or it is not a program." % executable
        return "The STEER solver was not found on this computer. Choose where it is."
    count = settings_mod.number(processors)
    most = QtCore.QThread.idealThreadCount()
    if count is None or count != int(count) or not 1 <= count <= most:
        return "The number of processors must be a whole number between 1 and %d." % most
    if count > 1:
        if "{ranks}" not in launcher:
            return ("Write {ranks}, with its braces, where the MPI command takes the number of processors: mpiexec -n {ranks}. "
                    "STEER puts the number from the field above there.")
        try:
            program = command("steer", [], int(count), launcher)[0]
        except ValueError as err:
            return "The MPI command cannot be read: %s." % err
        if find_program(program) is None:
            return "The MPI command %s was not found. Use 1 processor, or give its full path." % program
    return ""


class Run(QtCore.QObject):
    """The run of one project at a time: its preparation on a thread, then steer."""

    changed = QtCore.Signal()                    # the stage, the progress or the status
    ended = QtCore.Signal(object)                # the Project
    began = QtCore.Signal(str)                   # a step of the run starts: what it is
    rows = QtCore.Signal(object)                 # the rows of the iteration table, as they come

    def __init__(self, solver, parent=None, cache=None, openers=None):
        """``cache``, ``openers``: the folder of elevation tiles and {tiles, map}: how to open an address (tests)."""
        super().__init__(parent)
        self.solver, self.cache, self.openers = solver, cache, openers or {}
        self.project = None                      # the one that runs, else None
        self.stage, self.progress = "", 0.0
        self.step_title, self._reader = "", LogReader()       # what runs now, and its rows so far
        self.problems = []                       # why the last start was refused, and the project's folder
        self.refused = None
        self._task = self._process = self._log = self._lock = self._steps = None
        self._stopping = False
        self._wrong_ranks = False
        self._disk = ""                          # why the log cannot be written
        self._grace = QtCore.QTimer(self)        # from the request to end to the kill
        self._grace.setSingleShot(True)
        self._grace.setInterval(STOP_GRACE_MS)
        self._grace.timeout.connect(lambda: self._process is not None and self._process.kill())

    def running(self, folder=None):
        return self.project is not None and folder in (None, self.project.folder)

    def so_far(self):
        """What the run is doing and the rows of its iteration table until now."""
        return self.step_title, list(self._reader.rows)

    def why_not(self, folder):
        """The reasons the last start of a project was refused; none when another one was."""
        return self.problems if self.refused == folder else []

    def start(self, project, longer=False):
        """Run ``project`` (``longer``: with twice the iterations of its last run). False, with ``problems``, when it
        cannot start."""
        self.problems, self.refused = [], project.folder
        if self.running():
            self.problems = ["%s is running. Wait for it to finish, or stop it first." % self.project.name]
        elif project.error:
            self.problems = ["The project file cannot be read. " + project.error]
        else:
            self.problems = list(settings_mod.check(project.settings).values())
            why = self.solver.problem()
            if why:
                self.problems.append(why)
        if self.problems:
            return False
        lock = lock_of(project)
        if not lock.tryLock(0):
            self.problems = ["Another STEER window runs this project."
                             if lock.error() == QtCore.QLockFile.LockFailedError
                             else "The project folder cannot be written: %s" % project.folder]
            return False
        iterations = (longer and project.longer()) or settings_mod.MAX_ITERATIONS
        before = (project.status, project.message, project.last_run, project.plotfile, project.iterations, project.ran,
                  project.files)
        project.plotfile, project.iterations = None, 0
        project.status, project.message, project.last_run = "running", "", project_mod.now()
        project.ran, project.files = dict(project.settings), settings_mod.file_stamps(project.settings)
        try:
            project.save()
        except project_mod.ProjectError as err:
            (project.status, project.message, project.last_run, project.plotfile, project.iterations, project.ran,
             project.files) = before
            lock.unlock()
            self.problems = [str(err)]
            return False
        self.project, self._lock, self._stopping, self._before = project, lock, False, before
        self._quick = project.settings["method"] == "quick"
        self._steer, keys = self.solver.find(), self.solver.keys()
        self._ranks, self._launcher = keys["ranks"], keys["mpi_launcher"]
        self.stage, self.progress = "Preparing the terrain", 0.02
        self.step_title, self._reader = "The run is being prepared", LogReader()
        copied = copy.copy(project)                   # the thread reads settings that nothing changes meanwhile
        copied.settings = dict(project.ran)
        self._task = Task(lambda task: prepare_mod.prepare(copied, keys, task.said.emit, lambda: self._stopping, self.cache,
                                                           self.openers.get("tiles"), self.openers.get("map"), iterations),
                          self._prepared, self._refused, self._say)
        self.changed.emit()
        return True

    def _say(self, text):
        self.stage, self.progress = text, min(self.progress + 0.02, 0.1)
        self.changed.emit()

    def _refused(self, err):
        self._task = None
        cancelled = isinstance(err, prepare_mod.Cancelled)
        if not self._put_back("" if cancelled else reason(err)):
            self._finish("stopped" if cancelled else "failed", "" if cancelled else reason(err))

    def _put_back(self, why):
        """A run that ended before it touched the last result gives it back, with the reason beside Run."""
        project = self.project
        plotfile = self._before[3]
        if plotfile is None or not os.path.isfile(os.path.join(project.run_dir, plotfile, "Header")):
            return False
        status, message = self._before[:2]
        (_, _, project.last_run, project.plotfile, project.iterations, project.ran, project.files) = self._before
        self.problems = [why] if why else []
        self._finish(status, message)
        return True

    def _prepared(self, prepared):
        self._task = None
        if self._stopping:
            self._finish("stopped", "")
            return
        self._steps = steps(prepared.result.case_dir, prepared.result.runs, False)
        self._next()

    def _next(self):
        try:
            step = next(self._steps, None)
            if step is None:
                self._outcome()
                return
            self._begin(step)
        except (RunError, OSError, ValueError) as err:
            self._close()
            self._finish("failed", reason(err))

    def _begin(self, step):
        self._step = step
        self._reader = LogReader()
        column = os.path.basename(step.cwd) == "column"
        self.step_title = ("The quick estimate has no residuals" if self._quick else
                           "The column model, which finds the arriving wind" if column else "The wind over the site")
        self.began.emit(self.step_title)
        self._wrong_ranks, self._disk = False, ""
        self._decoder = codecs.getincrementaldecoder("utf-8")(errors="replace")   # a character split between reads
        self._head = ""                                                            # the log until the ranks are up
        self._log = open(step.log, "w", encoding="utf-8", newline="")              # steer's own line ends
        program, args = command(self._steer, step.args, self._ranks, self._launcher)
        program = find_program(program) or program
        self.stage = ("Fitting the wind to the terrain" if self._quick else "Finding the arriving wind" if column else
                      "Solving the wind")
        self.progress = max(self.progress, 0.1)
        process = self._process = QtCore.QProcess(self)
        process.setWorkingDirectory(step.cwd)
        process.setProcessChannelMode(QtCore.QProcess.MergedChannels)
        process.readyReadStandardOutput.connect(self._read)
        process.finished.connect(self._process_ended)
        process.errorOccurred.connect(self._process_failed)
        process.start(program, args)
        self.changed.emit()

    def _read(self):
        text = self._decoder.decode(bytes(self._process.readAllStandardOutput()))
        if not text:
            return
        if self._log is not None and not self._disk:
            try:
                self._log.write(text)
                self._log.flush()
            except OSError as err:                          # a full disk: the plotfile would not be written either
                self._disk = "The log cannot be written: %s" % (err.strerror or err)
                self._end()
        if self._head is not None and self._ranks > 1:
            self._head += text
            if any(mark in self._head for mark in STARTED):
                if "MPI initialized with %d MPI processes" % self._ranks not in self._head:
                    self._wrong_ranks = True
                    self._end()                             # mpiexec passes it to its ranks; a kill would leave them
                self._head = None
        rows = self._reader.feed(text)
        if rows:
            self.rows.emit(rows)
        if rows and os.path.basename(self._step.cwd) != "column":     # its progress is not the run's
            last = rows[-1]
            self.stage = "Solving the wind, iteration %d" % last.x
            self.progress = max(self.progress, progress_of(last))
            self.changed.emit()

    def _end(self):
        """Ask the solver to end (SIGTERM; mpiexec passes it to its ranks), and kill it if it has not in STOP_GRACE_MS."""
        self._process.terminate()
        self._grace.start()

    def _process_ended(self, code, status):
        self._read()
        self._close()
        if self._stopping:
            self._finish("stopped", "")
        elif self._disk:
            self._finish("failed", self._disk)
        elif self._wrong_ranks:
            self._finish("failed", "This STEER solver runs on 1 processor only. Set the processors to 1.")
        elif code != 0 or status != QtCore.QProcess.NormalExit:
            verdict, line, _, count = project_mod.outcome(self._step.log, False)
            if verdict == "diverged":
                self.project.iterations = count
                self._finish("diverged", line)
            else:
                self._finish("failed", failure_line(self._step.log) or "The solver ended with status %d." % code)
        else:
            self._next()

    def _process_failed(self, error):
        if error == QtCore.QProcess.FailedToStart:        # a crash also ends in _process_ended, with its status
            self._close()
            self._finish("failed", "The solver did not start: %s" % self._steer)

    def _close(self):
        self._grace.stop()
        log, self._log = self._log, None
        if log is not None:
            try:
                log.close()
            except OSError as err:
                self._disk = self._disk or "The log cannot be written: %s" % (err.strerror or err)
        if self._process is not None:
            self._process.deleteLater()
            self._process = None

    def _outcome(self):
        status, line, plotfile, count = project_mod.outcome(self._step.log, self._quick)
        self.project.plotfile, self.project.iterations = plotfile, count
        if status == "failed":
            line = line or failure_line(self._step.log) or "The solver wrote no result."
        self._finish(status, line)

    def stop(self):
        """End the run. On Windows terminate() only closes windows, so the kill after STOP_GRACE_MS ends steer."""
        if self.project is None or self._stopping:
            return
        self._stopping = True
        self.stage = "Stopping"
        if self._process is not None:
            self._end()
        self.changed.emit()

    def stop_now(self):
        """End the run before the window closes."""
        if self.project is None:
            return
        self._stopping = True
        if self._task is not None:
            self._task.dropped = True
            self._task.wait(STOP_GRACE_MS)
            self._task = None
            self._finish("stopped", "")
        elif self._process is not None:
            self._process.terminate()
            if not self._process.waitForFinished(STOP_GRACE_MS) and self._process is not None:
                self._process.kill()
                self._process.waitForFinished(STOP_GRACE_MS)
            if self.project is not None:
                self._close()
                self._finish("stopped", "")

    def _finish(self, status, message):
        project, self.project, self._steps = self.project, None, None
        project.status, project.message = status, message
        self.stage, self.progress, self._stopping = "", 0.0, False
        try:
            project.save()
        except project_mod.ProjectError as err:
            project.message = (message + " " if message else "") + str(err)
        self._lock.unlock()
        self._lock = None
        self.changed.emit()
        self.ended.emit(project)


def progress_of(row):
    """A share (0 to 1) of the solve from the drop of r: the coarse meshes up to a quarter, the full one to the end."""
    if not (math.isfinite(row.r) and row.r > 0.0):
        return 0.0
    drop = min(max(math.log10(row.r) / math.log10(TOLERANCE), 0.0), 1.0)
    if row.level:
        return 0.1 + 0.15 * drop
    return 0.25 + 0.7 * drop


def failure_line(log):
    """The line of a log that says why steer stopped, or ''."""
    found = ""
    try:
        with open(log, encoding="utf-8", errors="replace") as handle:
            for line in handle:
                text = line.strip()
                if "abort" in text.lower() or "error" in text.lower() or "assertion" in text.lower():
                    found = found or text
    except OSError:
        return ""
    return found[:400]
