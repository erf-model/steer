"""The Projects page: the working folder, its projects and how their last runs ended."""
import os

from PySide6 import QtCore, QtGui, QtWidgets

from . import project as project_mod
from . import theme
from .work import runs_elsewhere

COLUMNS = ("Case", "Project type", "Status", "Last run")


def open_in_files(path):
    return QtGui.QDesktopServices.openUrl(QtCore.QUrl.fromLocalFile(path))


class FolderPage(QtWidgets.QWidget):
    """Where should STEER keep your projects?"""

    chosen = QtCore.Signal(str)

    def __init__(self):
        super().__init__()
        self.setObjectName("page")
        self.setAttribute(QtCore.Qt.WA_StyledBackground)
        self.field = QtWidgets.QLineEdit()
        self.field.setAccessibleName("Working folder")
        self.field.textChanged.connect(lambda text: self.error.show_text(""))
        self.field.returnPressed.connect(self.enter)
        self.error = theme.Message()
        self.use = theme.button("Use this folder", self.enter, "primary")
        body = theme.column(
            theme.label("Where should STEER keep your projects?", "h0"),
            theme.label("Choose a working folder. Each project gets its own folder inside it. If the folder already has STEER "
                        "projects, they will be listed."),
            theme.column(theme.label("Working folder", "h3"), theme.row(self.field, theme.button("Browse", self.browse)),
                         self.error),
            spacing=20)
        body.addWidget(self.use, 0, QtCore.Qt.AlignLeft)
        body.addStretch(1)
        inner = QtWidgets.QWidget()
        inner.setLayout(body)
        inner.setMaximumWidth(620)
        centre = QtWidgets.QHBoxLayout()
        centre.setContentsMargins(32, 72, 32, 32)
        centre.addStretch(1)
        centre.addWidget(inner, 100)
        centre.addStretch(1)
        outer = theme.column(theme.header(""), centre, spacing=0)
        outer.setStretch(1, 1)
        self.setLayout(outer)

    def show_folder(self, folder, error=""):
        self.field.setText(folder)
        self.error.show_text(error)

    def browse(self):
        start = os.path.expanduser(self.field.text().strip() or "~")
        got = QtWidgets.QFileDialog.getExistingDirectory(self, "Working folder", start)
        if got:
            self.field.setText(got)

    def enter(self):
        try:
            folder = project_mod.open_folder(self.field.text())
        except project_mod.ProjectError as err:
            self.error.show_text(str(err))
            return
        self.error.show_text("")
        self.chosen.emit(folder)


class ProjectsPage(QtWidgets.QWidget):
    """Your projects."""

    change_folder = QtCore.Signal()
    new_project = QtCore.Signal()
    open_project = QtCore.Signal(object, str)          # the Project, the step to open: site, run or results

    def __init__(self, run):
        super().__init__()
        self.setObjectName("page")
        self.setAttribute(QtCore.Qt.WA_StyledBackground)
        self.run, self.folder, self.projects = run, None, []
        self.place = theme.label("", "body", wrap=False)
        self.place.setTextInteractionFlags(QtCore.Qt.TextSelectableByMouse)
        self.error = theme.Message()
        title = theme.column(theme.label("Your projects", "h0"),
                             theme.row(self.place, theme.button("Change folder", self.change_folder.emit, "link"), spacing=14),
                             spacing=2)
        title.itemAt(1).layout().addStretch(1)
        top = theme.row(title)
        top.addStretch(1)
        top.addWidget(theme.button("New project", self.new_project.emit, "primary"), 0, QtCore.Qt.AlignVCenter)
        self.table = QtWidgets.QTableWidget(0, len(COLUMNS))
        self.table.setAccessibleName("Your projects")
        self.table.setHorizontalHeaderLabels(COLUMNS)
        self.table.verticalHeader().hide()
        self.table.verticalHeader().setDefaultSectionSize(54)
        self.table.setShowGrid(False)
        self.table.setSelectionBehavior(QtWidgets.QTableWidget.SelectRows)
        self.table.setSelectionMode(QtWidgets.QTableWidget.SingleSelection)
        self.table.setEditTriggers(QtWidgets.QTableWidget.NoEditTriggers)
        self.table.setTabKeyNavigation(False)
        head = self.table.horizontalHeader()
        head.setDefaultAlignment(QtCore.Qt.AlignLeft | QtCore.Qt.AlignVCenter)
        head.setHighlightSections(False)
        head.setSectionResizeMode(QtWidgets.QHeaderView.Stretch)
        head.setSectionResizeMode(2, QtWidgets.QHeaderView.ResizeToContents)
        head.setMinimumSectionSize(130)
        self.table.itemSelectionChanged.connect(self._show_side)
        self.table.cellActivated.connect(lambda r, c: self.act())
        self.empty = theme.label("There are no projects in this folder yet. Press New project to make the first one.")
        self.name, self.kind = theme.label("", "h2"), theme.label("", "note")
        self.status, self.text = theme.label("", "h3"), theme.label("")
        self.log_title, self.log = theme.label("From the log", "h3"), theme.label("", "log")
        self.log.setTextInteractionFlags(QtCore.Qt.TextSelectableByMouse)
        self.action = theme.button("", self.act, "primary")
        self.other = theme.button("Open the project", lambda: self._open("site"))
        self.files = theme.button("Open folder", self._files)
        side = theme.column(theme.column(self.name, self.kind, spacing=4), theme.column(self.status, self.text, spacing=4),
                            theme.column(self.log_title, self.log), self.action, self.other, self.files, spacing=16)
        self.side = theme.panel(side)
        self.side.setFixedWidth(330)
        lower = theme.row(theme.column(self.empty, self.table), spacing=24)
        lower.setStretch(0, 1)
        lower.addWidget(self.side, 0, QtCore.Qt.AlignTop)
        body = theme.column(top, self.error, lower, spacing=20)
        body.setStretch(2, 1)
        body.setContentsMargins(32, 26, 32, 32)
        outer = theme.column(theme.header(""), body, spacing=0)
        outer.setStretch(1, 1)
        self.setLayout(outer)
        run.changed.connect(self._running)

    def show_folder(self, folder, select=None):
        """List the projects of ``folder``; ``select``: the name of the one to show."""
        self.folder = folder
        home = os.path.expanduser("~")
        self.place.setText("~" + folder[len(home):] if folder.startswith(home + os.sep) else folder)
        self.refresh(select)

    def refresh(self, select=None):
        if self.folder is None:
            return
        if select is None:
            now = self.current()
            select = now.name if now is not None else None
        try:
            found = project_mod.projects(self.folder)
            self.error.show_text("")
        except project_mod.ProjectError as err:
            found = []
            self.error.show_text(str(err))
        mine = self.run.project
        self.projects = [mine if mine is not None and mine.folder == p.folder else p for p in found]
        self.elsewhere = set()
        for p in self.projects:
            if p is not mine and p.status != "unreadable" and runs_elsewhere(p):
                p.status = "running"
                self.elsewhere.add(p.folder)
        self.table.blockSignals(True)
        self.table.setRowCount(len(self.projects))
        for r, p in enumerate(self.projects):
            key = p.shown_status()
            word = project_mod.STATUS[key][0]
            for c, text in enumerate((p.name, project_mod.TYPES.get(p.kind, ""), "", project_mod.when(p.last_run))):
                item = QtWidgets.QTableWidgetItem(text)
                if c == 0:
                    font = item.font()
                    font.setWeight(QtGui.QFont.DemiBold)
                    item.setFont(font)
                    item.setForeground(QtGui.QColor(theme.ACCENT))
                elif c == 2:
                    item.setData(QtCore.Qt.AccessibleTextRole, word)
                self.table.setItem(r, c, item)
            self.table.setCellWidget(r, 2, theme.Badge(key, word))
        names = [p.name for p in self.projects]
        if self.projects:
            self.table.selectRow(names.index(select) if select in names else 0)
        self.table.blockSignals(False)
        self.table.setVisible(bool(self.projects))
        if self.projects:
            self.table.setFocus()
        self.empty.setVisible(not self.projects and not self.error.text())
        self._show_side()

    def current(self):
        rows = self.table.selectionModel().selectedRows() if self.table.rowCount() else []
        return self.projects[rows[0].row()] if rows and rows[0].row() < len(self.projects) else None

    def _show_side(self):
        p = self.current()
        self.side.setVisible(p is not None)
        if p is None:
            return
        key = p.shown_status()
        word, text, action = project_mod.STATUS[key]
        self.name.setText(p.name)
        self.kind.setText(project_mod.TYPES.get(p.kind, "") if key != "unreadable" else "")
        self.status.setText(word)
        if key == "running":
            text = "Another STEER window runs it." if p.folder in self.elsewhere else "%s %s." % (text, self.run.stage)
        elif key == "unreadable":
            text = "The project file cannot be read, so STEER leaves the folder alone. %s." % p.error.rstrip(".")
        self.text.setText(text)
        line = p.message if key not in ("running", "changed", "new") else ""
        self.log.setText(line)
        self.log.setVisible(bool(line))
        self.log_title.setVisible(bool(line))
        self.action.setText(action)
        pages = p.kind in project_mod.BUILT or key == "unreadable"
        if not pages:
            self.text.setText("This kind of project has no pages in this version of STEER.")
        self.action.setEnabled(p.folder not in self.elsewhere and pages)
        self.other.setVisible(key in project_mod.WITH_RESULT and pages)
        self.other.setText("See results" if key == "not steady" else "Open the project")
        self.files.setVisible(key != "unreadable")

    def _running(self):
        p = self.current()
        if p is not None and p is self.run.project and self.isVisible():
            self._show_side()

    def act(self):
        p = self.current()
        if p is None or p.folder in self.elsewhere:
            return
        key = p.shown_status()
        if key == "unreadable":
            self._files()
        else:
            self._open({"steady": "results", "quick": "results", "new": "site", "changed": "site"}.get(key, "run"))

    def _open(self, step):
        p = self.current()
        if p is not None:
            self.open_project.emit(p, "results" if p.shown_status() == "not steady" and step == "site" else step)

    def _files(self):
        p = self.current()
        if p is not None and not open_in_files(p.folder):
            self.error.show_text("The folder did not open: %s" % p.folder)
