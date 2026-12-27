"""The two tabs beside the map: slices and line plots of the result, drawn by tools/steer_plot.py, and the residuals of
the run, as a plot over their text."""
import math
import os

import numpy as np
from PySide6 import QtCore, QtGui, QtWidgets

from . import theme
from .logparse import LogReader
from .settings import number
from .work import TOLERANCE

KINDS = (("xy", "X–Y slice"), ("xz", "X–Z slice"), ("yz", "Y–Z slice"), ("profile", "With height"), ("x", "Line along x"),
         ("y", "Line along y"))
VARIABLES = (("speed", "Wind speed"), ("u", "Wind towards east, u"), ("v", "Wind towards north, v"),
             ("w", "Upward wind, w"), ("direction", "Wind direction from grid north"), ("tke", "Turbulent kinetic energy"),
             ("theta", "Potential temperature"))
FULL_ONLY = ("tke", "theta")       # a quick estimate solves neither
# the fields each kind needs: a slice or line across the site stands at an x or a y, one over the ground at a height
NEEDS = {"xy": ("height",), "xz": ("y", "shown"), "yz": ("x", "shown"), "profile": ("x", "y", "shown"), "x": ("y", "height"),
         "y": ("x", "height")}
FIELDS = {"x": "x, m east", "y": "y, m north", "height": "Height above ground, m", "shown": "Show up to, m"}
START = {"x": 0.0, "y": 0.0, "height": 10.0, "shown": 500.0}
RESIDUALS = (("u", "#0F5C8C"), ("v", "#5E97BC"), ("w", "#7F9A8B"), ("tke", "#C8641B"), ("theta", "#E3944F"), ("p", "#7A4E8A"))
REDRAW_MS = 700
MOST_POINTS = 3000                 # of a residual's curve
MOST_LINES = 50000                 # of the residual text
NO_MATPLOTLIB = "The plots need matplotlib: pip install matplotlib"


def figure_canvas():
    """(figure, its widget), or (None, a label) without matplotlib. Imported here: it takes a second to load."""
    try:
        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
        from matplotlib.figure import Figure
    except ImportError:
        return None, theme.label(NO_MATPLOTLIB)
    figure = Figure(layout="constrained")
    canvas = FigureCanvasQTAgg(figure)
    canvas.setMinimumSize(200, 120)
    return figure, canvas


def stamped(path):
    """(path, when it was written) of a plotfile, or None when it is gone: a new run writes one of the same name."""
    try:
        return path, os.stat(os.path.join(path, "Header")).st_mtime_ns
    except OSError:
        return None


class PlotError(Exception):
    """The plot cannot be drawn; the message is for the page."""


class PlotsTab(QtWidgets.QWidget):
    """One plot of the result, with what it shows and where chosen above it."""

    def __init__(self):
        super().__init__()
        self.path = self._run = self.figure = self.canvas = self._drawn = None
        self.half, self.quick, self.folder, self.name = 0.0, False, "", ""
        self.kinds = theme.Choices([(k, t, "") for k, t in KINDS], 6, "Plot", centred=True)
        self.kinds.select("xz")
        self.kinds.changed.connect(lambda key: self.draw())
        self.variable = theme.Menu()
        self.variable.setAccessibleName("What to plot")
        self.variable.currentIndexChanged.connect(lambda n: self.draw())
        self.fields, self.boxes, line = {}, {}, theme.row(spacing=12)
        line.addLayout(theme.column(theme.label("Plot", "h3", wrap=False), self.variable, spacing=4), 2)
        for key, title in FIELDS.items():
            field = self.fields[key] = QtWidgets.QLineEdit("%g" % START[key])
            field.setAccessibleName(title)
            field.editingFinished.connect(self.draw)
            box = self.boxes[key] = QtWidgets.QWidget()
            box.setLayout(theme.column(theme.label(title, "h3", wrap=False), field, spacing=4))
            line.addWidget(box, 1)
        self.save_button = theme.button("Save this plot", self.save)
        line.addWidget(self.save_button, 0, QtCore.Qt.AlignBottom)
        self.error = theme.Message()
        self.saved = theme.label("", "note")
        self.holder = theme.column()
        self.nothing = theme.label("There is no result yet. Run the project first.")
        layout = theme.column(self.kinds, line, self.error, self.nothing, self.holder, self.saved, spacing=10)
        layout.setStretch(4, 1)
        self.setLayout(layout)

    def show_result(self, path, half, quick, folder, name, why=""):
        """Plot the plotfile ``path`` (None: nothing, because of ``why``) of an area ``half`` metres to each side; pictures
        go to ``folder``."""
        self.half, self.quick, self.folder, self.name = half, quick, folder, name
        self.saved.setText("")
        stamp = None if path is None else stamped(path)
        self.nothing.setText(why or "There is no result yet. Run the project first.")
        self.nothing.setVisible(stamp is None)
        if stamp != self.path:
            self.path, self._run = stamp, None
            now = self.variable.currentData()
            self.variable.blockSignals(True)
            self.variable.clear()
            for key, title in VARIABLES:
                if key not in FULL_ONLY or not quick:
                    self.variable.addItem(title, key)
            self.variable.setCurrentIndex(max(self.variable.findData(now), 0))
            self.variable.blockSignals(False)
        self.draw()

    def clear(self):
        """No result, and the fields as at the start."""
        for key, value in START.items():
            self.fields[key].setText("%g" % value)
        self.show_result(None, 0.0, False, "", "")

    def showEvent(self, event):
        super().showEvent(event)
        self.draw()

    def set_point(self, x, y):
        """The point clicked on the map: the slices and lines go through it."""
        for key, value in (("x", x), ("y", y)):
            self.fields[key].setText("%.0f" % value)
        self.draw()

    def _load(self):
        if self._run is None:
            import steer_plot
            QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.WaitCursor)
            try:
                self._run = steer_plot.Run(self.path[0], label="")
            finally:
                QtWidgets.QApplication.restoreOverrideCursor()
        return self._run

    def _value(self, run, key):
        """The number of a field, or a PlotError with its limits."""
        title = FIELDS[key].rsplit(",", 1)[0]
        value = number(self.fields[key].text())
        if key in ("x", "y"):
            low, high, words = -self.half, self.half, "%s must be between %.0f and %.0f m from the centre of the site."
        elif key == "height":          # between the lowest and the highest cell centre of every column
            low, high = math.ceil(run.agl[:, :, 0].max()), math.floor(run.agl[:, :, -1].min())
            words = "%s must be between %g and %g m."
        else:
            low, high = math.ceil(3.0 * run.agl[:, :, 0].max()), math.ceil(run.z_hi.max() - run.ground.min())
            words = "%s must be between %g and %g m."
        slack = 0.5 if key in ("x", "y") else 0.0             # a point of the map is written in whole metres
        if value is None or not low - slack <= value <= high + slack:
            raise PlotError(words % (title, low, high))
        return value

    def draw(self):
        """Draw the plot chosen; what is wrong with the fields is written above it, and no plot is left that is not theirs."""
        kind = self.kinds.selected()
        for key, box in self.boxes.items():
            box.setVisible(key in NEEDS[kind])
        have = self.path is not None
        self.save_button.setEnabled(False)
        for w in (self.kinds, self.variable, *self.boxes.values()):
            w.setEnabled(have)
        if not have or not self.isVisible():
            if self.figure is not None and not have:
                self.figure.clear()
                self.canvas.draw_idle()
            return
        if self.canvas is None:
            self.figure, self.canvas = figure_canvas()
            self.holder.addWidget(self.canvas)
        if self.figure is None:
            return
        import steer_plot
        self.figure.clear()
        self.saved.setText("")
        try:
            if stamped(self.path[0]) != self.path:         # by another window's run
                self._run = None
                raise PlotError("Another run replaced this result. Go back to the projects and open this one again to see it.")
            run = self._load()
            at = {key: self._value(run, key) for key in NEEDS[kind]}
            self._draw(steer_plot, run, kind, self.variable.currentData(), at)
        except (PlotError, steer_plot.PlotError, OSError, ValueError, LookupError, TypeError) as err:
            self.figure.clear()
            self._drawn = None
            self.error.show_text(str(err) if isinstance(err, PlotError) else "The result cannot be plotted: %s" % err)
        else:
            self.error.show_text("")
            self.save_button.setEnabled(True)
        self.canvas.draw_idle()

    def _draw(self, steer_plot, run, kind, var, at):
        ax, title = self.figure.add_subplot(), self.variable.currentText()
        x, y = ("%.0f m %s" % (abs(at[k]), words[at[k] < 0.0]) if k in at else ""
                for k, words in (("x", ("east", "west")), ("y", ("north", "south"))))
        if kind == "xy":
            _, _, values = steer_plot.plot_xy(run, var, height=at["height"], ax=ax, title="%s, %g m above the ground"
                                              % (title, at["height"]))
            ax.set_xlim(-self.half, self.half)
            ax.set_ylim(-self.half, self.half)
        elif kind in ("xz", "yz"):
            other, where = ("y", y) if kind == "xz" else ("x", x)
            ground = run.ground[:, run.index_y(at["y"])] if kind == "xz" else run.ground[run.index_x(at["x"])]
            top = min(float(ground.max()) + at["shown"], float(run.z_hi.min(axis=(0, 1))[-1]))
            _, _, values = steer_plot.plot_section(run, var, kind, at[other], ax=ax, zmax=top,
                                                   title="%s, %s of the centre" % (title, where))
            ax.set_xlim(-self.half, self.half)
            ax.set_ylabel("height above the lowest ground (m)")
        elif kind == "profile":
            _, _, values = steer_plot.plot_profile(run, var, at["x"], at["y"], ax=ax, zmax=at["shown"],
                                                   title="%s, %s and %s of the centre" % (title, x, y))
        else:
            other, where = ("y", y) if kind == "x" else ("x", x)
            _, _, values = steer_plot.plot_line(run, var, kind, at[other], height=at["height"], ax=ax, title="%s, %g m above the "
                                                "ground, %s of the centre" % (title, at["height"], where))
            ax.set_xlim(-self.half, self.half)
        if var == "direction" and kind in ("profile", "x", "y"):
            through_north(ax, kind == "profile")
        self._drawn = kind, var, at, values

    def save(self):
        """The plot as a picture in the project's export folder."""
        if self._drawn is None or self.figure is None:
            return
        kind, var, at, _ = self._drawn
        name = "_".join([self.name, kind, var] + ["%s%g" % (k, v) for k, v in at.items()]) + ".png"
        try:
            os.makedirs(self.folder, exist_ok=True)
            self.figure.savefig(os.path.join(self.folder, name), dpi=200)
        except OSError as err:
            self.error.show_text("The plot cannot be saved: %s" % (err.strerror or err))
            return
        self.canvas.draw_idle()
        self.saved.setText("Wrote %s in the export folder" % name)


def through_north(ax, across):
    """Redraw the lines of a direction without the jump from 360 to 0 degrees; ``across``: the direction is along x."""
    from matplotlib.ticker import FuncFormatter
    for line in ax.lines:
        x, y = (np.array(a, dtype=float) for a in line.get_data())
        a = x if across else y
        good = np.isfinite(a)
        a[good] = np.degrees(np.unwrap(np.radians(a[good])))
        line.set_data(x, y)
    axis = ax.xaxis if across else ax.yaxis
    axis.set_major_formatter(FuncFormatter(lambda v, _: "%g" % (round(v, 6) % 360.0)))
    ax.relim()
    ax.autoscale(axis="x" if across else "y")


class ResidualsTab(QtWidgets.QWidget):
    """The residuals of the run on a log scale over the solver's own rows, both as they come."""

    def __init__(self):
        super().__init__()
        self.rows, self.figure, self.canvas, self._stale = [], None, None, False
        self.title = theme.label("", "h3")
        self.plot = QtWidgets.QWidget()
        self.plot.setLayout(theme.column())
        self.text = QtWidgets.QPlainTextEdit()
        self.text.setReadOnly(True)
        self.text.setMinimumHeight(120)
        self.plot.setMinimumHeight(260)
        self.text.setLineWrapMode(QtWidgets.QPlainTextEdit.NoWrap)
        self.text.setMaximumBlockCount(MOST_LINES)
        self.text.setAccessibleName("Residuals of each iteration")
        font = QtGui.QFontDatabase.systemFont(QtGui.QFontDatabase.FixedFont)
        self.text.setStyleSheet("font-family: '%s', Menlo, Consolas, monospace; font-size: 12px;" % font.family())
        self.split = QtWidgets.QSplitter(QtCore.Qt.Vertical)
        self.split.addWidget(self.plot)
        self.split.addWidget(self.text)
        self.split.setSizes([600, 400])
        self.split.setStretchFactor(0, 3)
        self.split.setStretchFactor(1, 2)
        self.split.setChildrenCollapsible(False)
        layout = theme.column(self.title, self.split, spacing=8)
        layout.setStretch(1, 1)
        self.setLayout(layout)
        self._timer = QtCore.QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.setInterval(REDRAW_MS)
        self._timer.timeout.connect(self.draw)

    def begin(self, title):
        """A new step of the run."""
        self.rows = []
        self.title.setText(title)
        self.text.clear()
        self._stale = True
        self.draw()

    def add(self, rows):
        if not rows:
            return
        if not self.rows:
            self.text.appendPlainText(LogReader.TITLES)
        self.rows += rows
        self.text.appendPlainText("\n".join(row.text for row in rows))
        self._stale = True
        if not self._timer.isActive():
            self._timer.start()

    def read(self, path):
        """The last run's rows from its log.txt."""
        try:
            with open(path, encoding="utf-8", errors="replace") as handle:
                rows = LogReader().feed(handle.read() + "\n")
        except OSError:
            rows = []
        self.begin("The last run" if rows else "There are no residuals to show. The full solution writes them as it runs.")
        self.add(rows)
        self._to_end()
        self.draw()

    def _to_end(self):
        bar = self.text.verticalScrollBar()
        bar.setValue(bar.maximum())

    def showEvent(self, event):
        super().showEvent(event)
        QtCore.QTimer.singleShot(0, self._to_end)
        self.draw()

    def draw(self):
        if not self._stale or not self.isVisible():
            return
        if self.canvas is None:
            self.figure, self.canvas = figure_canvas()
            self.plot.layout().addWidget(self.canvas)
        self._stale = False
        if self.figure is None:
            return
        self.figure.clear()
        if self.rows:
            curves(self.figure.add_subplot(), self.rows)
        self.canvas.draw_idle()


def curves(ax, rows):
    """The residuals of the rows against the iterations of the run, across the coarse meshes."""
    pick = rows if len(rows) <= MOST_POINTS else [rows[n] for n in np.unique(np.linspace(0, len(rows) - 1, MOST_POINTS).astype(int))]
    x = [row.x for row in pick]
    for name, colour in RESIDUALS:
        values = np.array([row.residuals[name] for row in pick], dtype=float)
        values[~(np.isfinite(values) & (values > 0.0))] = np.nan        # a residual the run does not solve, or a zero
        if np.isfinite(values).any():
            ax.plot(x, values, color=colour, linewidth=1.3, label={"tke": "k", "theta": "θ", "p": "mass"}.get(name, name))
    r = np.array([row.r if math.isfinite(row.r) and row.r > 0.0 else np.nan for row in pick])
    if np.isfinite(r).any():
        ax.plot(x, r, color=theme.INK, linewidth=2.2, label="r (has to fall below %g)" % TOLERANCE)
        ax.axhline(TOLERANCE, color=theme.INK, linewidth=0.8, linestyle="--")
    ax.set_yscale("log")
    ax.set_xlabel("iteration")
    ax.set_ylabel("residual")
    ax.grid(True, linewidth=0.4, alpha=0.5)
    if ax.lines:
        ax.legend(frameon=False, fontsize="small", ncol=4, loc="upper right")
