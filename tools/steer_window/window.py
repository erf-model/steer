"""The window: the Projects page, the start page and the project's own page, with one run at a time."""
import os

from PySide6 import QtCore, QtWidgets

from . import axes, theme
from . import project as project_mod
from . import settings as settings_mod
from .homepage import FolderPage, ProjectsPage
from .startpage import StartPage
from .steadypage import SteadyPage
from .work import MPI_COMMAND, Run, Solver, Task, check_solver

DEFAULT_FOLDER = os.path.join("~", "STEER projects")


class SolverDialog(QtWidgets.QDialog):
    """Where the solver is and how many processors it uses. OK is refused until steer can run with them."""

    def __init__(self, solver, parent=None):
        super().__init__(parent)
        self.solver = solver
        self.setWindowTitle("Solver settings")
        self.setMinimumWidth(560)
        self.path = QtWidgets.QLineEdit(solver.executable)
        self.path.setPlaceholderText(solver.find() or "Choose the steer program")
        self.path.setAccessibleName("STEER solver")
        self.processors = QtWidgets.QLineEdit(str(solver.processors or 1))
        self.processors.setAccessibleName("Processors")
        self.launcher = QtWidgets.QLineEdit(solver.launcher)
        self.launcher.setAccessibleName("MPI command")
        self.error = theme.Message()
        buttons = theme.row(theme.button("Cancel", self.reject))
        buttons.addStretch(1)
        buttons.addWidget(theme.button("Save", self.accept, "primary"))
        most = QtCore.QThread.idealThreadCount()
        self.setLayout(theme.column(
            theme.label("Solver settings", "h2"),
            theme.column(theme.label("STEER solver", "h3"), theme.row(self.path, theme.button("Browse", self._browse)),
                         theme.label("Leave this empty to use the solver that comes with STEER or is on the search path.", "note")),
            theme.column(theme.label("Processors", "h3"), self.processors,
                         theme.label("1 to %d on this computer. More than 1 needs a solver built with MPI." % most, "note")),
            theme.column(theme.label("MPI command", "h3"), self.launcher,
                         theme.label("Used with more than 1 processor. Keep {ranks} as it is: STEER puts their number there. Empty: "
                                     "mpiexec -n {ranks}.", "note")),
            self.error, buttons, spacing=18, margins=24))

    def _browse(self):
        got, _ = QtWidgets.QFileDialog.getOpenFileName(self, "STEER solver", os.path.expanduser("~"))
        if got:
            self.path.setText(got)

    def accept(self):
        path = os.path.expanduser(self.path.text().strip())
        processors, launcher = self.processors.text().strip(), self.launcher.text().strip() or MPI_COMMAND
        if path and not os.path.isabs(path):
            self.error.show_text("Give the whole path of the solver.")
            return
        if path and not (os.path.isfile(path) and os.access(path, os.X_OK)):
            self.error.show_text(check_solver(path, 1, launcher, None))
            return
        found = path or self.solver.find() or (None if self.solver.executable == "" else "")
        if not path and self.solver.executable:            # the named one goes: is there another?
            from .runplan import find_steer
            found = find_steer("steer", os.path.expanduser("~"), self.solver.frozen_dir, given=False)
        why = check_solver(path, processors, launcher, found or None)
        if why:
            self.error.show_text(why)
            return
        self.solver.save(path, settings_mod.number(processors), launcher)
        super().accept()


class MainWindow(QtWidgets.QMainWindow):
    def __init__(self, frozen_dir=None, store=None, cache=None, openers=None):
        """``store``: a QSettings (the user's own by default); ``cache``, ``openers``: see SteadyPage."""
        super().__init__()
        self.setWindowTitle("STEER")
        self.setStyleSheet(theme.STYLE)
        self.resize(1360, 900)
        self.setMinimumSize(980, 640)
        self.store = store if store is not None else QtCore.QSettings("STEER", "STEER")
        self.solver = Solver(self.store, frozen_dir)
        self.run = Run(self.solver, self, cache, openers)
        self.folder = None
        self.pages = QtWidgets.QStackedWidget()
        self.setCentralWidget(self.pages)
        self.folder_page, self.projects_page = FolderPage(), ProjectsPage(self.run)
        self.start_page, self.steady_page = StartPage(), SteadyPage(self.run, cache, openers)
        for page in (self.folder_page, self.projects_page, self.start_page, self.steady_page):
            self.pages.addWidget(page)
        self.folder_page.chosen.connect(self.use_folder)
        self.projects_page.change_folder.connect(self.ask_folder)
        self.projects_page.new_project.connect(self.new_project)
        self.projects_page.open_project.connect(self.open_project)
        self.start_page.back.connect(self.show_projects)
        self.start_page.created.connect(lambda p: self.open_project(p, "site"))
        self.steady_page.left.connect(self.show_projects)
        self.steady_page.solver_settings.connect(self.solver_settings)
        self.steady_page.plots.use(self._stored_axes())
        self.steady_page.plots.axes_chosen.connect(lambda system: self.store.setValue("axes", system))
        self.run.ended.connect(self._run_ended)
        folder = str(self.store.value("folder", "") or "")
        if folder and os.path.isdir(folder):
            self.use_folder(folder)
        else:
            self.ask_folder(folder and "The working folder is not there any more: %s" % folder)

    def _stored_axes(self):
        """The axes of the plots chosen last, on this computer."""
        system = str(self.store.value("axes", "") or "")
        return system if system in dict(axes.SYSTEMS) else axes.DEFAULT

    def ask_folder(self, error=""):
        self.folder_page.show_folder(self.folder or DEFAULT_FOLDER, error)
        self.pages.setCurrentWidget(self.folder_page)

    def use_folder(self, folder):
        self.folder = folder
        self.store.setValue("folder", folder)
        self.store.sync()
        self.show_projects()

    def show_projects(self):
        select = self.steady_page.project.name if self.steady_page.project is not None else None
        self.steady_page.close_project()
        self.projects_page.show_folder(self.folder, select)
        self.pages.setCurrentWidget(self.projects_page)

    def new_project(self):
        self.start_page.open(self.folder)
        self.pages.setCurrentWidget(self.start_page)

    def open_project(self, project, step):
        """Open a project's page. The file is read again: another program may have changed it since the list was made."""
        if not self.run.running(project.folder):
            project = project_mod.load(project.folder)
            if project.error or project.kind not in project_mod.BUILT:
                self.show_projects()
                return
        self.steady_page.open(project, step)
        self.pages.setCurrentWidget(self.steady_page)

    def solver_settings(self):
        if SolverDialog(self.solver, self).exec() == QtWidgets.QDialog.Accepted:
            self.run.problems = []
        if self.steady_page.project is not None:
            self.steady_page._refresh()

    def _run_ended(self, project):
        if self.pages.currentWidget() is self.projects_page:
            self.projects_page.refresh()

    def changeEvent(self, event):
        super().changeEvent(event)
        if event.type() == QtCore.QEvent.ActivationChange and self.isActiveWindow() \
                and self.pages.currentWidget() is self.projects_page:
            self.projects_page.refresh()                 # folders may have come or gone meanwhile

    def closeEvent(self, event):
        if self.run.running():
            answer = QtWidgets.QMessageBox.question(
                self, "STEER", "%s is still running. Stop it and close STEER?" % self.run.project.name)
            if answer != QtWidgets.QMessageBox.Yes:
                event.ignore()
                return
            self.run.stop_now()
        self.steady_page.close_project()
        Task.drop_all(200)
        event.accept()
