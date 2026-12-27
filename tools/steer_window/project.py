"""The projects of a working folder (no Qt).

A project is a folder ``<working folder>/<case name>/`` with

    steer_project.json     its type, its settings, and how its last run ended
    case.yaml              the case description (make_steer_case.py runs it without the window)
    data/                  the terrain, the land cover and the trees the case reads
    run/                   the case folder: decks, log.txt, plotfiles

Folders without a ``steer_project.json`` are left out of the list. One that cannot be read is listed with the reason, and
nothing in it is changed.
"""
import datetime
import json
import os
import re

from . import settings as settings_mod

FILE = "steer_project.json"
VERSION = 1
TYPES = {
    "steady": "Steady flow", "multi": "Steady flow, multi-level", "unsteady": "Unsteady flow",
    "solar": "Solar loading", "buildings": "Urban flow", "weather": "HRRR-driven 3D wind",
}
BUILT = ("steady",)                 # the types that have their own pages
# how a run ended: the label of the list, what it means, the button
STATUS = {
    "new": ("Not run", "Set up but not run yet.", "Open and run"),
    "changed": ("Not run", "The settings, or a file they use, changed after the last run.", "Open and run"),
    "running": ("Running", "Still running. You can go on to other projects, but keep this window open.", "Watch progress"),
    "steady": ("Success", "The wind settled and the result was saved.", "See results"),
    "quick": ("Success", "The quick estimate is ready.", "See results"),
    "not steady": ("Not steady", "The run reached its iteration limit before the wind became steady. Treat the result "
                   "with care, or run it longer.", "Open and run longer"),
    "diverged": ("Crashed", "The solution blew up before the run ended. A coarser detail, a larger area or smoother "
                 "terrain usually helps.", "Fix and run again"),
    "failed": ("Crashed", "The run ended with an error.", "Fix and run again"),
    "stopped": ("Stopped", "The run was stopped before it ended.", "Open and run"),
    "unreadable": ("Cannot be read", "", "Open folder"),
}
WITH_RESULT = ("steady", "quick", "not steady")
VERDICT = re.compile(r"^steer: (steady|not steady|diverged) after (\d+) iterations")
WROTE = re.compile(r"^steer: wrote ((?:\w[\w.-]*_)?plt\d+)\s*$")
MAX_BYTES = 1 << 20


class ProjectError(Exception):
    """A project file that cannot be read or written; the text says why."""


class Project:
    def __init__(self, folder, kind="steady", settings=None):
        self.folder = os.path.abspath(folder)
        self.kind = kind
        self.settings = dict(settings_mod.DEFAULTS) if settings is None else settings
        self.status = "new"
        self.message = ""            # a line of the log, or why the run failed
        self.last_run = None         # ISO time, local
        self.plotfile = None         # the name in run/
        self.iterations = 0
        self.ran = None              # the settings of the last run
        self.files = {}              # and the sizes and times of the user's files it read (settings.file_stamps)
        self.error = ""              # why the file cannot be read (status unreadable)

    @property
    def name(self):
        return os.path.basename(self.folder)

    @property
    def data_dir(self):
        return os.path.join(self.folder, "data")

    @property
    def run_dir(self):
        return os.path.join(self.folder, "run")

    @property
    def case_file(self):
        return os.path.join(self.folder, "case.yaml")

    def plot_path(self):
        return os.path.join(self.run_dir, self.plotfile) if self.plotfile else None

    def shown_status(self):
        """The key of STATUS now: a result whose settings changed, or whose plotfile is gone, is not one."""
        if self.status in ("unreadable", "running", "new"):
            return self.status
        if self.ran is None or settings_mod.in_effect(self.ran) != settings_mod.in_effect(self.settings):
            return "changed"
        now = settings_mod.file_stamps(self.settings) if self.files else {}
        if any(now.get(name, stamp) != stamp for name, stamp in self.files.items()):      # a file that is gone changes nothing
            return "changed"
        if self.status in WITH_RESULT and not os.path.isfile(os.path.join(self.plot_path() or "", "Header")):
            return "new"
        return self.status

    def has_result(self):
        return self.shown_status() in WITH_RESULT

    def longer(self):
        """The iterations to run again with after a run that reached its limit, else 0. A run over hills cannot go on
        from its checkpoint: STEER refuses io.restart with the convection blend of the case (docs/inputs.rst)."""
        return 2 * self.iterations if self.shown_status() == "not steady" else 0

    def save(self):
        """Write the project file: whole or not at all."""
        data = {"steer_project": VERSION, "type": self.kind, "settings": self.settings, "status": self.status,
                "message": self.message, "last_run": self.last_run, "plotfile": self.plotfile,
                "iterations": self.iterations, "ran": self.ran, "files": self.files}
        path = os.path.join(self.folder, FILE)
        try:
            with open(path + ".part", "w", encoding="utf-8") as out:
                json.dump(data, out, indent=2, ensure_ascii=False, allow_nan=False)
                out.write("\n")
            os.replace(path + ".part", path)
        except (OSError, ValueError) as err:
            raise ProjectError("The project cannot be saved in %s: %s" % (self.folder, err)) from None


def _read(path):
    if os.path.getsize(path) > MAX_BYTES:
        raise ValueError("it is too large for a project file")
    with open(path, encoding="utf-8") as handle:
        data = json.load(handle)
    if not isinstance(data, dict) or data.get("steer_project") != VERSION:
        raise ValueError("it is not a project file of this version of STEER")
    if not isinstance(data.get("type"), str) or data["type"] not in TYPES:
        raise ValueError("its project type is not known")
    status = data.get("status")
    if not isinstance(status, str) or status not in STATUS or status in ("unreadable", "changed"):
        raise ValueError("its status is not known")
    plotfile = data.get("plotfile")
    if plotfile is not None and not (isinstance(plotfile, str) and re.fullmatch(r"\w[\w.-]*", plotfile)):
        raise ValueError("its plotfile is not a name in the run folder")
    iterations = data.get("iterations", 0)
    if isinstance(iterations, bool) or not isinstance(iterations, int) or iterations < 0:
        raise ValueError("its iteration count is not a number")
    for name in ("message", "last_run"):
        if data.get(name) is not None and not isinstance(data[name], str):
            raise ValueError("its %s is not text" % name)
    files = data.get("files") or {}
    if not isinstance(files, dict) or not all(
            name in settings_mod.DEFAULTS and isinstance(v, list) and len(v) == 2 and all(type(n) is int for n in v)
            for name, v in files.items()):
        raise ValueError("its list of files is not one")
    if data.get("last_run") is not None:
        datetime.datetime.fromisoformat(data["last_run"])
    return data


def load(folder):
    """The Project of a folder; one whose file cannot be read has the status unreadable and the reason."""
    project = Project(folder)
    try:
        data = _read(os.path.join(project.folder, FILE))
        project.settings = settings_mod.complete(data.get("settings"))
        project.ran = None if data.get("ran") is None else settings_mod.complete(data["ran"])
        if project.ran and "strength_from" not in data["ran"] and settings_mod.has_layers(project.ran):
            project.ran = None                # solved before the strength of stable air was asked, with another temperature
    except (OSError, ValueError, RecursionError) as err:
        project.status, project.error = "unreadable", "%s: %s" % (FILE, err)
        return project
    project.kind = data["type"]
    project.status = data["status"]
    project.message = data.get("message") or ""
    project.last_run = data.get("last_run")
    project.plotfile = data.get("plotfile")
    project.iterations = data.get("iterations", 0)
    project.files = data.get("files") or {}
    if project.status == "running":             # the window that ran it is gone (or runs it still: window.py)
        project.status = "stopped"
    return project


def check_folder(path):
    """Why ``path`` cannot be the working folder, or ''."""
    path = path.strip()
    if not path:
        return "Choose a folder."
    full = os.path.expanduser(path)
    if not os.path.isabs(full):
        return "Give the whole path of the folder, such as ~/STEER projects."
    if os.path.exists(full) and not os.path.isdir(full):
        return "This is a file, not a folder."
    if os.path.isfile(os.path.join(full, FILE)):
        return "This folder is itself a project. Choose the folder above it."
    probe = full
    while not os.path.exists(probe):
        above = os.path.dirname(probe)
        if above == probe:
            return "This folder is not on a disk that is there."
        probe = above
    if not os.path.isdir(probe) or not os.access(probe, os.W_OK | os.X_OK):
        return "You cannot write in this folder. Choose another."
    return ""


def open_folder(path):
    """The working folder ``path``, made when it is not there; ProjectError when it cannot be used."""
    reason = check_folder(path)
    if reason:
        raise ProjectError(reason)
    full = os.path.abspath(os.path.expanduser(path.strip()))
    try:
        os.makedirs(full, exist_ok=True)
        os.listdir(full)
    except OSError as err:
        raise ProjectError("The folder cannot be used: %s" % (err.strerror or err)) from None
    return full


def projects(folder):
    """The projects of a working folder, the last run first, then by name."""
    out = []
    try:
        names = sorted(os.listdir(folder), key=str.lower)
    except OSError as err:
        raise ProjectError("The folder cannot be read: %s" % (err.strerror or err)) from None
    for name in names:
        if os.path.isfile(os.path.join(folder, name, FILE)):
            out.append(load(os.path.join(folder, name)))
    return sorted(out, key=lambda p: p.last_run or "", reverse=True)


def names(folder):
    """Every name in the working folder, projects or not."""
    try:
        return os.listdir(folder)
    except OSError as err:
        raise ProjectError("The working folder cannot be read: %s" % (err.strerror or err)) from None


def create(folder, name, kind):
    """Make the project ``name``; ProjectError when the name or the type is refused."""
    if kind not in BUILT:
        raise ProjectError("%s has no pages yet." % TYPES.get(kind, kind))
    reason = settings_mod.check_name(name, names(folder))
    if reason:
        raise ProjectError(reason)
    project = Project(os.path.join(folder, name), kind)
    try:
        os.mkdir(project.folder)
    except OSError as err:
        raise ProjectError("The project folder cannot be made: %s" % (err.strerror or err)) from None
    project.save()
    return project


def now():
    return datetime.datetime.now().replace(microsecond=0).isoformat()


def when(iso, today=None):
    """Today, 14:20 / Yesterday, 11:42 / 22 Dec, 09:15 / 3 Mar 2025; Never without a run."""
    if not iso:
        return "Never"
    t = datetime.datetime.fromisoformat(iso)
    today = today or datetime.date.today()
    days = (today - t.date()).days
    clock = t.strftime("%H:%M")
    if days == 0:
        return "Today, " + clock
    if days == 1:
        return "Yesterday, " + clock
    month = ("Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec")[t.month - 1]
    if t.year == today.year:
        return "%d %s, %s" % (t.day, month, clock)
    return "%d %s %d" % (t.day, month, t.year)


def outcome(log_path, quick):
    """(status, line of the log, plotfile, iterations) of a run from its log.txt. Without a solve STEER prints no
    verdict: the plotfile it wrote is the outcome."""
    status, line, plotfile, iterations = None, "", None, 0
    try:
        with open(log_path, encoding="utf-8", errors="replace") as handle:
            for text in handle:
                m = VERDICT.match(text)
                if m:
                    status, line, iterations, plotfile = m.group(1), text.strip(), int(m.group(2)), None
                    continue
                m = WROTE.match(text)
                if m:
                    plotfile = m.group(1)
    except OSError:
        return "failed", "", None, 0
    if quick and status is None and plotfile is not None:
        return "quick", "", plotfile, 0
    if status in WITH_RESULT and plotfile is None:
        return "failed", line, None, iterations
    return status or "failed", line, plotfile, iterations
