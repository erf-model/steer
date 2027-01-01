"""The steady flow page: Site, Wind, Run and Results beside the map."""
import math
import os

from PySide6 import QtCore, QtGui, QtWidgets

from steer_case import CaseError, geo, nlcd

from . import clock, places, plots, prepare, results, stability, theme, windfile
from . import project as project_mod
from . import settings as settings_mod
from .canvas import SiteMap, picture
from .homepage import open_in_files
from .work import Task, reason, runs_elsewhere

STEPS = ("site", "wind", "run", "results")
NAMES = {"site": "Site", "wind": "Wind", "run": "Run", "results": "Results"}
STEP_OF = {name: step for step, names in {
    "site": ("place", "width_km", "length_km", "terrain_file", "season", "ground", "z0", "roughness_file", "forest", "tree_file", "density"),
    "wind": ("wind_from", "wind_file", "speed", "height", "direction", "air", "strength_from", "obukhov_length",
             "heat_flux", *clock.FIELDS, "theta_from", *settings_mod.PROFILE, "temperature"), "run": ("method", "detail")}.items() for name in names}
SIZES = (("width_km", "X, west to east"), ("length_km", "Y, south to north"))
PROFILE_TITLES = {"ground_theta": "Temperature at the ground (K)", "inversion_base": "Inversion starts at (m above the ground)",
                  "inversion_width": "Inversion width (m)", "inversion_strength": "Inversion strength (K)",
                  "lapse_rate": "Lapse rate above it (K per km)"}
CLOCK_TITLES = (("local_time", "Local date and time", ""),
                ("utc_offset", "Local time less UTC (hours)", "-7 for Mountain Standard Time, -6 for Mountain Daylight Time."),
                ("air_temperature", "Air temperature (°C)", "For the heat balance of the ground only. The run's temperature starts from 300 K."),
                ("cloud_cover", "Cloud cover (0 to 1)", "0 is a clear sky, 1 is overcast."))
COMPASS = ("N", "NE", "E", "SE", "S", "SW", "W", "NW")
DETAIL_NOTES = {"coarse": "For a first look.", "medium": "Good for most sites.", "fine": "Takes the longest."}
TERRAIN_WAIT_MS = 600                    # after the last change of the area, before the ground is fetched
UPWIND_WAIT_MS = 400                     # after the last change of the wind, before its upwind roughness is worked out
VIEWS = (("map", "Map"), ("plots", "Slices and lines"), ("residuals", "Residuals"))


def _number_text(value):
    return value if isinstance(value, str) else "" if value is None else "%.10g" % value


class SteadyPage(QtWidgets.QWidget):
    left = QtCore.Signal()
    solver_settings = QtCore.Signal()

    def __init__(self, run, cache=None, openers=None):
        """``cache``, ``openers``: the folder of elevation tiles and {tiles, places}: how to open an address (tests)."""
        super().__init__()
        self.setObjectName("page")
        self.setAttribute(QtCore.Qt.WA_StyledBackground)
        self.run, self.cache, self.openers = run, cache, openers or {}
        self.project, self.step, self._loading, self._results = None, "site", False, None
        self._ground_task = self._place_task = self._upwind_task = None
        self._ground_key = self._start_after = self._upwind_key = self._upwind_wanted = None
        self._upwind = ("", "")          # what the Wind page says of the roughness upwind, and why the wind is refused there
        self._upwind_z0 = None           # its value (m), once known
        self._point = None
        self._unsaved = False
        self.errors = {}                 # setting: its Message
        self._ground_timer = QtCore.QTimer(self)
        self._ground_timer.setSingleShot(True)
        self._ground_timer.setInterval(TERRAIN_WAIT_MS)
        self._ground_timer.timeout.connect(self._fetch_ground)
        self._upwind_timer = QtCore.QTimer(self)
        self._upwind_timer.setSingleShot(True)
        self._upwind_timer.setInterval(UPWIND_WAIT_MS)
        self._upwind_timer.timeout.connect(self._find_upwind)

        self.title = theme.label("", "body", wrap=False)
        head = theme.header("", theme.button("Solver settings", self.solver_settings.emit),
                            theme.button("All projects", self.leave))
        head.layout().insertWidget(1, self.title)
        self.tabs, bar = {}, theme.row(spacing=4)
        group = QtWidgets.QButtonGroup(self)
        for step in STEPS:
            b = self.tabs[step] = theme.button(NAMES[step], lambda s=step: self.go(s), "step")
            b.setCheckable(True)
            group.addButton(b)
            bar.addWidget(b)
        bar.addStretch(1)
        bar.setContentsMargins(32, 0, 32, 1)              # above the line under the steps
        steps = QtWidgets.QWidget()
        steps.setObjectName("steps")
        steps.setAttribute(QtCore.Qt.WA_StyledBackground)
        steps.setLayout(bar)

        self.stack = QtWidgets.QStackedWidget()
        self.scrolls = {}
        for step, build in zip(STEPS, (self._site, self._wind, self._run, self._results_step)):
            page = QtWidgets.QWidget()
            page.setStyleSheet("QWidget#inside { background: white; }")
            page.setObjectName("inside")
            page.setAttribute(QtCore.Qt.WA_StyledBackground)
            layout = build()
            layout.addStretch(1)
            layout.setContentsMargins(4, 4, 14, 4)
            page.setLayout(layout)
            self.scrolls[step] = theme.scroll(page)
            self.stack.addWidget(self.scrolls[step])
        self.back_button = theme.button("Back", lambda: self._move(-1))
        self.next_button = theme.button("", lambda: self._move(1), "primary")
        foot = theme.row(self.back_button)
        foot.addStretch(1)
        foot.addWidget(self.next_button)
        self.run_box = QtWidgets.QWidget()                 # always in view, below what scrolls
        self.run_box.setLayout(theme.column(self.solver_error, self.solver_button, self.progress_box, self.run_button,
                                            self.longer_button, spacing=10))
        self.save_error = theme.Message()
        left = theme.column(self.stack, self.run_box, self.save_error, foot, spacing=14)
        left.setStretch(0, 1)
        side = theme.panel(left)
        side.setFixedWidth(410)

        self.map = SiteMap()
        self.map.picked.connect(self._pick)
        self.caption = theme.label("", "note")
        self.low, self.high = theme.label("", "note", wrap=False), theme.label("", "note", wrap=False)
        self.legend = QtWidgets.QWidget()
        colours = theme.row(self.low, spacing=0)
        colours.addSpacing(8)
        for c in theme.SCALE:
            patch = QtWidgets.QLabel()
            patch.setFixedSize(24, 14)
            patch.setStyleSheet("background: %s;" % c)
            colours.addWidget(patch)
        colours.addSpacing(8)
        colours.addWidget(self.high)
        self.legend.setLayout(colours)
        under = theme.row(self.caption, spacing=16)
        under.setStretch(0, 1)
        under.addWidget(self.legend, 0, QtCore.Qt.AlignTop)
        on_map = QtWidgets.QWidget()
        on_map.setLayout(theme.column(self.map, under, spacing=10))
        on_map.layout().setStretch(0, 1)
        self.plots, self.residuals = plots.PlotsTab(), plots.ResidualsTab()
        self.views, self.view = {}, QtWidgets.QStackedWidget()
        views, group = theme.row(spacing=4), QtWidgets.QButtonGroup(self)
        for (key, title), page in zip(VIEWS, (on_map, self.plots, self.residuals)):
            b = self.views[key] = theme.button(title, lambda k=key: self.look(k), "tab")
            b.setCheckable(True)
            group.addButton(b)
            views.addWidget(b)
            self.view.addWidget(page)
        views.addStretch(1)
        right = theme.column(views, self.view, spacing=10)
        right.setStretch(1, 1)
        body = theme.row(side, right, spacing=24)
        body.setStretch(1, 1)
        body.setContentsMargins(32, 24, 32, 24)
        outer = theme.column(head, steps, body, spacing=0)
        outer.setStretch(2, 1)
        self.setLayout(outer)
        run.changed.connect(self._run_changed)
        run.ended.connect(self._run_ended)
        run.began.connect(lambda title: self.busy() and self.residuals.begin(title))
        run.rows.connect(lambda rows: self.busy() and self.residuals.add(rows))

    # ---- the steps
    def _error(self, name):
        out = self.errors[name] = theme.Message()
        return out

    def _field(self, name, title):
        field = QtWidgets.QLineEdit()
        field.setAccessibleName(title)
        read = self._typed if name in settings_mod.NUMBERS else str.strip
        field.textEdited.connect(lambda text: self._edit(name, read(text)))
        return field

    @staticmethod
    def _typed(text):
        """The number of a text, or the text: what cannot be read stays as it was typed, for the check to refuse."""
        value = settings_mod.number(text)
        return text.strip() if value is None else value

    def _slider(self, name, title, low, high, step=1):
        out = theme.Slider(QtCore.Qt.Horizontal)
        out.setRange(low // step, high // step)
        out.setPageStep(1)
        out.setAccessibleName(title)
        out.valueChanged.connect(lambda v: self._edit(name, v * step))
        out.sliderReleased.connect(lambda: self._edit(name, out.value() * step))     # also where it already stood
        return out

    def _choices(self, name, options, columns, title, **look):
        out = theme.Choices(options, columns, title, **look)
        out.changed.connect(lambda key: self._edit(name, key))
        return out

    def _file(self, name, title, kinds):
        """(a Browse button, the label of the file's name)."""
        shown = theme.label("No file chosen")
        pick = theme.button("Browse", lambda: self._browse(name, title, kinds))
        pick.setAccessibleName("Browse for the %s" % title.lower())
        line = theme.row(pick, shown, spacing=10)
        line.setStretch(1, 1)
        return line, shown

    def _site(self):
        self.place = QtWidgets.QLineEdit()
        self.place.setAccessibleName("Place or latitude, longitude")
        self.place.setPlaceholderText("Big Southern Butte, Idaho or 43.40, -113.02")
        self.place.textEdited.connect(self._place_typed)
        self.place.returnPressed.connect(self.find_place)
        self.find = theme.button("Find", self.find_place)
        self.where = theme.label("", "note")
        self.place_warning = theme.Message("warning")
        self.suggest_box = QtWidgets.QWidget()
        self.suggest_list = theme.column(spacing=6)
        self.suggest_box.setLayout(theme.column(theme.label("Did you mean", "note"), self.suggest_list,
                                                theme.label(places.ATTRIBUTION, "note")))
        self.suggest_box.hide()
        self.terrain_note = theme.label("", "note")
        self.terrain_link = theme.button("Use my own elevation file", self._terrain_link, "link")
        self.terrain_error = theme.Message()
        self.terrain_retry = theme.button("Try again", self._fetch_ground, "link")
        self.area_title = theme.label("", "h3")
        self.sizes, self.size_fields, lines = {}, {}, theme.column(spacing=4)
        for name, way in SIZES:
            slider = self.sizes[name] = self._slider(name, "Area, %s, km" % way, *settings_mod.WIDTHS)
            field = self.size_fields[name] = self._field(name, "Area, %s, km" % way)
            field.setFixedWidth(56)
            line = theme.row(theme.label(way, "note", wrap=False), slider, field, theme.label("km", "note", wrap=False), spacing=10)
            line.setStretch(1, 1)
            lines.addLayout(line)
            lines.addWidget(self._error(name))
        self.seasons = self._choices("season", [(s, s.capitalize(), "") for s in settings_mod.SEASONS], 4, "Season",
                                     centred=True)
        self.from_map = self._choices("ground", [("nlcd", "From the NLCD land cover map",
                                                  "Set automatically, every 30 m, with EPA roughness values")], 1,
                                      "Ground from a map", large=False)
        self.grounds = self._choices("ground", [(k, settings_mod.GROUND_NAMES[k], "Enter a value" if k == "other" else "")
                                                for k in tuple(settings_mod.GROUNDS) + ("other",)], 2, "Ground")
        self.z0 = self._field("z0", "Roughness length (m)")
        self.z0_box = QtWidgets.QWidget()
        self.z0_box.setLayout(theme.column(theme.label("Roughness length (m)", "h3"), self.z0, self._error("z0")))
        self.roughness_link = theme.button("Use my own roughness map",
                                           lambda: self._browse("roughness_file", "Roughness map", settings_mod.ROUGHNESS_FILES),
                                           "link")
        self.roughness_note = theme.label("", "note")
        self.forest = QtWidgets.QCheckBox("There is forest on the site")
        self.forest.toggled.connect(lambda on: self._edit("forest", on))
        line, self.tree_name = self._file("tree_file", "Tree height file", settings_mod.ROUGHNESS_FILES)
        self.densities = self._choices("density", [(k, k.capitalize(), "LAI %g" % v) for k, v in settings_mod.DENSITIES.items()],
                                       3, "Tree density")
        self.under_trees = theme.label("The roughness above must be that of the ground under the trees: STEER adds the trees "
                                       "to it.", "note")
        self.forest_box = QtWidgets.QWidget()
        self.forest_box.setLayout(theme.column(
            theme.column(theme.label("Tree height file", "h3"), line, self._error("tree_file"),
                         theme.label("A text file with x, y and tree height in metres on each line, over the whole site: 0 "
                                     "where there are no trees. x and y are longitude and latitude, or UTM metres.", "note")),
            theme.column(theme.label("How dense are the trees?", "h3"), self.densities, self._error("density")),
            self.under_trees, spacing=14))
        return theme.column(
            theme.label("Where is the site?", "h1"),
            theme.column(theme.label("Place or latitude, longitude", "h3"), theme.row(self.place, self.find),
                         self._error("place"), self.place_warning, self.suggest_box, self.where, self.terrain_note,
                         self._error("terrain_file"), self.terrain_error, self.terrain_retry, self.terrain_link),
            theme.column(self.area_title, lines, spacing=2),
            theme.column(theme.label("What covers the ground?", "h3"), theme.label("Season", "note"), self.seasons,
                         self._error("season"), self.from_map, self._error("ground"),
                         theme.label("Or one value for the whole site", "note"), self.grounds, self.z0_box,
                         self.roughness_note, self._error("roughness_file"), self.roughness_link, spacing=8),
            theme.column(self.forest, self._error("forest"), self.forest_box), spacing=20)

    def _wind(self):
        self.speed, self.height_field = self._field("speed", "Speed (m/s)"), self._field("height", "Measured at (m)")
        self.direction_title = theme.label("", "h3")
        self.direction = self._slider("direction", "Wind from, degrees", 0, 355, 5)
        self.direction_field = self._field("direction", "Wind from, degrees")
        self.direction_field.setFixedWidth(72)
        turning = theme.row(self.direction, self.direction_field, spacing=12)
        turning.setStretch(0, 1)
        self.open_wind = theme.label("The wind is that of open ground before the forest. Among the trees it is slower.", "note")
        self.compass = theme.Choices([(45 * n, name, "") for n, name in enumerate(COMPASS)], 4, "Compass", centred=True)
        self.compass.changed.connect(lambda key: self._edit("direction", key))
        self.airs = self._choices("air", [("neutral", "Windy or cloudy (neutral air)", "The log law: the speed grows with "
                                           "the logarithm of the height."),
                                          ("stable", "Clear, calm night (stable air)", "The speed grows faster with height."),
                                          ("unstable", "Sunny day (unstable air)", "The speed grows more slowly with height. The "
                                           "temperature is held as it arrives."),
                                          (clock.AIR, "From the date, time and clouds", "STEER works out whether the ground "
                                           "warms or cools the air, and how much.")],
                                  1, "Shape with height")
        self.givens = self._choices("strength_from", [("length", "Obukhov length", ""), ("flux", "Surface heat flux", "")], 2,
                                    "How stable or unstable", centred=True)
        self.strengths, self.strength_boxes, strength = {}, {}, theme.column(spacing=8)
        for name, title in (("obukhov_length", "Obukhov length (m)"), ("heat_flux", "Surface heat flux (K m/s)")):
            field, box = self._field(name, title), QtWidgets.QWidget()
            box.setLayout(theme.column(theme.label(title, "h3"), field, self._error(name)))
            self.strengths[name], self.strength_boxes[name] = field, box
            strength.addWidget(box)
        self.strength_note = theme.label("", "note")
        self.air_text = theme.label("", "note")
        self.strength_box = QtWidgets.QWidget()
        self.strength_box.setLayout(theme.column(theme.label("How stable or unstable?", "h3"), self.givens,
                                                 self._error("strength_from"), strength, self.strength_note, self.air_text, spacing=8))
        self.clock_fields, asked = {}, theme.column(spacing=8)
        for name, title, note in CLOCK_TITLES:
            field = self.clock_fields[name] = self._field(name, title)
            asked.addLayout(theme.column(theme.label(title, "h3"), field, self._error(name),
                                         *([theme.label(note, "note")] if note else [])))
        self.clock_fields["local_time"].setPlaceholderText(clock.FORM)
        self.clock_text, self.clock_warning = theme.label("", "note"), theme.Message("warning")
        self.clock_box = QtWidgets.QWidget()
        self.clock_box.setLayout(theme.column(theme.label("When, and what weather?", "h3"), asked, self.clock_text,
                                              self.clock_warning, spacing=8))
        self.sources = self._choices("wind_from", [
            ("described", "Speed, direction and shape", "The wind at one height."),
            ("file", "From a file", "The wind at several heights."),
            ("column", "Column model", "The wind at one height; STEER solves its shape.")], 1, "How the wind is given")
        self.temperatures = self._choices("temperature", [
            ("solved", "Solve it with the wind", "The wind carries it over the hills, and heavy cold air is slow to rise over them."),
            ("frozen", "Hold it fixed", "It stays as it arrives, at each height above the ground. It acts on the turbulence only. In a light wind over steep hills "
                                                 "such a run may not become steady.")], 1, "Temperature")
        file_line, self.wind_name = self._file("wind_file", "Wind file", settings_mod.WIND_FILES)
        self.wind_text = theme.label("", "note")
        self.file_box = QtWidgets.QWidget()
        self.file_box.setLayout(theme.column(
            theme.label("Wind file", "h3"), file_line, self._error("wind_file"), self.wind_text,
            theme.label("A text file with a line for each height: height above the ground (m), speed (m/s) and direction the wind "
                        "comes from (degrees from true north). A fourth column may hold the potential temperature (K); without it "
                        "the air is neutral.", "note")))
        self.theta_box = QtWidgets.QWidget()
        self.theta_box.setLayout(theme.column(theme.label("Hold or solve the temperature?", "h3"), self.temperatures,
                                              self._error("temperature"), spacing=8))
        self.theta_sources = self._choices("theta_from", [
            ("auto", "Automatic", "Neutral air has one temperature. That of stable and unstable air follows from its strength."),
            ("given", "Give an inversion", "The ground's temperature, an inversion and the lapse rate over it. The solver spreads an inversion thinner than its cells: near 1000 m "
                                          "they are 100 to 200 m high.")], 1,
            "Temperature with height")
        self.profile_fields, inside = {}, theme.column(spacing=8)
        for name, title in PROFILE_TITLES.items():
            field = self.profile_fields[name] = self._field(name, title)
            inside.addLayout(theme.column(theme.label(title, "h3"), field, self._error(name)))
        self.profile_box, self.above_box = QtWidgets.QWidget(), QtWidgets.QWidget()
        self.profile_box.setLayout(inside)
        self.above_box.setLayout(theme.column(theme.label("Temperature with height", "h3"), self.theta_sources,
                                              self._error("theta_from"), self.profile_box, spacing=8))
        self.column_text = theme.label("STEER first solves a column of neutral air with the Earth's rotation. It finds the wind aloft "
                                       "that gives this speed and direction, and how the wind grows and turns with height.", "note")
        self.upwind_text = theme.label("")
        self.upwind_error = theme.Message()
        self.upwind_retry = theme.button("Try again", self._find_upwind, "link")
        self.point_box, self.shape_box = QtWidgets.QWidget(), QtWidgets.QWidget()
        self.point_box.setLayout(theme.column(
            theme.column(theme.row(theme.column(theme.label("Speed (m/s)", "h3"), self.speed),
                                   theme.column(theme.label("Measured at (m)", "h3"), self.height_field), spacing=12),
                         self._error("speed"), self._error("height")),
            theme.column(self.direction_title, turning, self.compass, self._error("direction"), spacing=8), spacing=20))
        self.shape_box.setLayout(theme.column(theme.label("Shape with height", "h3"), self.airs, self._error("air"), spacing=8))
        return theme.column(
            theme.label("What is the wind?", "h1"),
            theme.column(theme.label("How is the wind given?", "h3"), self.sources, self._error("wind_from"), spacing=8),
            self.file_box, self.point_box, self.shape_box, self.clock_box, self.strength_box, self.above_box, self.theta_box, self.column_text,
            theme.column(theme.label("Roughness upwind", "h3"), self.upwind_text, self.upwind_error, self.upwind_retry, self.open_wind),
            spacing=20)

    def _run(self):
        self.methods = self._choices("method", [
            ("quick", "Quick estimate", ""),
            ("full", "Full solution", "Takes longer. Includes turbulence and the slower wind behind hills.")], 1, "Solver",
            large=True)
        self.details = self._choices("detail", [(d, d.capitalize(), "") for d in settings_mod.DETAILS], 1, "Detail", large=True)
        self.summary = theme.label("")
        self.before = theme.Message()
        self.before_go = theme.button("", self._go_to_problem, "link")
        self.solver_error = theme.Message()
        self.solver_button = theme.button("Solver settings", self.solver_settings.emit)
        self.run_button = theme.button("Run", self.start, "primary")
        self.longer_button = theme.button("", lambda: self.start(True))
        self.stage = theme.label("", "h3")
        self.bar = QtWidgets.QProgressBar()
        self.bar.setRange(0, 1000)
        self.bar.setTextVisible(False)
        self.bar.setAccessibleName("Progress of the run")
        self.stop_button = theme.button("Stop", self.run.stop)
        self.progress_box = QtWidgets.QWidget()
        self.progress_box.setLayout(theme.column(self.stage, self.bar, self.stop_button, spacing=10))
        self.outcome = theme.label("", "h3")
        self.outcome_log = theme.label("", "log")
        self.outcome_log.setTextInteractionFlags(QtCore.Qt.TextSelectableByMouse)
        return theme.column(
            theme.label("How should STEER run it?", "h1"),
            theme.column(theme.label("Solver", "h3"), self.methods, self._error("method"), spacing=8),
            theme.column(theme.label("Detail", "h3"), self.details, self._error("detail"), spacing=8),
            theme.column(theme.label("Your project", "h3"), self.summary),
            theme.column(self.before, self.before_go, self.outcome, self.outcome_log), spacing=20)

    def _results_step(self):
        self.none = theme.label("There is no result yet. Run the project first.")
        self.shows = theme.Choices([("speed", "Wind speed", ""), ("turbulence", "Turbulence", "")], 2, "Show", centred=True)
        self.shows.select("speed")
        self.shows.changed.connect(lambda key: self._draw_result())
        self.heights = theme.Choices([(h, "%g m" % h, "") for h in results.HEIGHTS], 4, "Height above the ground", centred=True)
        self.heights.select(results.HEIGHTS[0])
        self.heights.changed.connect(lambda key: self._draw_result())
        self.reading = theme.label("", "h3")
        self.caveat = theme.Message("warning")
        self.upgrade = theme.button("Run the full solution", self._upgrade)
        self.export_note = theme.Message("error")
        self.exported = theme.label("", "note")
        self.show_export = theme.button("Open the export folder", lambda: open_in_files(self.export_folder()), "link")
        exports = theme.column(theme.label("Export", "h3"), theme.label("The map as shown, at the height chosen.", "note"),
                               spacing=8)
        for kind, title in (("picture", "Picture"), ("grid", "GIS grid"), ("earth", "Google Earth")):
            exports.addWidget(theme.button(title, lambda k=kind: self.export(k)))
        for w in (self.export_note, self.exported, self.show_export):
            exports.addWidget(w)
        self.with_result = QtWidgets.QWidget()
        self.with_result.setLayout(theme.column(
            theme.column(theme.label("Show", "h3"), self.shows, spacing=8),
            theme.column(theme.label("Height above the ground", "h3"), self.heights, spacing=8),
            theme.column(theme.label("Click the map to read the wind at a point. The slices and lines then go through it.", "note"), self.reading),
            theme.column(self.caveat, self.upgrade, spacing=10), exports, spacing=20))
        return theme.column(theme.label("The wind over your site", "h1"), self.none, self.with_result, spacing=20)

    # ---- a project in and out
    def open(self, project, step="site"):
        self._drop_tasks()
        self.project, self._results, self._point = project, None, None
        self.title.setText("%s   %s" % (project_mod.TYPES[project.kind], project.name))
        self._ground_key = None
        self.map.set_ground(None)
        self.map.set_field(None)
        self.map.set_message("")
        self.place_warning.show_text("")
        self.terrain_error.show_text("")
        self.terrain_retry.hide()
        self.save_error.show_text("")
        self._unsaved = False
        if self.run.refused == project.folder:
            self.run.problems = []
        self.suggest_box.hide()
        self.shows.select("speed")
        self.heights.select(results.HEIGHTS[0])
        self.plots.clear()                                        # not those of the last project
        self._fill()
        self.look("map")
        if self.busy():
            title, rows = self.run.so_far()
            self.residuals.begin(title)
            self.residuals.add(rows)
        else:
            self.residuals.read(os.path.join(project.run_dir, "log.txt"))
        self.go(step)
        self._ground_timer.start(0)

    def leave(self):
        """Back to the projects, once more trying to save what could not be saved."""
        if self._unsaved and not self._save():
            answer = QtWidgets.QMessageBox.question(self, "STEER", "The last changes are not saved. %s\n\nLeave the project and "
                                                    "lose them?" % self.save_error.text())
            if answer != QtWidgets.QMessageBox.Yes:
                return
        self.left.emit()

    def close_project(self):
        self._drop_tasks()
        self._ground_timer.stop()
        self._upwind_timer.stop()
        self.plots.show_result(None, (0.0, 0.0), False, "", "")
        self.project = None

    def _drop_tasks(self):
        for task in (self._ground_task, self._place_task, self._upwind_task):
            if task is not None:
                task.dropped = True
        self._ground_task = self._place_task = self._start_after = self._upwind_task = self._upwind_key = self._upwind_wanted = None
        self._upwind, self._upwind_z0 = ("", ""), None
        self.longer_button.setEnabled(True)
        self.find.setEnabled(True)

    def _fill(self):
        """Every field from the project's settings."""
        s = self.project.settings
        self._loading = True
        self.place.setText(s["place"] or self._point_text(s))
        self.place.setCursorPosition(0)
        for field, name in ((self.speed, "speed"), (self.height_field, "height"), (self.z0, "z0")):
            field.setText(_number_text(s[name]))
        self.forest.setChecked(s["forest"] is True)
        for group, name in ((self.seasons, "season"), (self.densities, "density"), (self.airs, "air"), (self.givens, "strength_from"),
                            (self.theta_sources, "theta_from"),
                            (self.sources, "wind_from"), (self.temperatures, "temperature"), (self.methods, "method"), (self.details, "detail")):
            group.select(s[name])
        self._loading = False
        self._refresh()

    @staticmethod
    def _point_text(s):
        lat, lon = settings_mod.number(s["lat"]), settings_mod.number(s["lon"])
        return "" if lat is None or lon is None else "%.10g, %.10g" % (lat, lon)

    def _edit(self, name, value):
        if self._loading or self.project is None or self.busy():
            return
        if self.project.settings[name] == value and type(self.project.settings[name]) is type(value):
            return
        self._store(settings_mod.change_air(self.project.settings, value) if name == "air" else {name: value})

    def _show_on_slider(self, slider, value, step):
        """Put the slider at the value, or at its nearer end; the setting itself keeps the value given."""
        value = settings_mod.number(value)
        if value is not None:
            slider.blockSignals(True)
            slider.setValue(int(round(min(max(value / step, slider.minimum()), slider.maximum()))))
            slider.blockSignals(False)

    def _store(self, changes):
        if self.project is None or self.busy():
            return
        if runs_elsewhere(self.project):
            self.save_error.show_text("Another STEER window runs this project. Its settings stay as they are until it ends.")
            self._refresh()
            return
        self.project.settings.update(changes)
        self._save()
        self._refresh()
        if self.step == "results" and not self.project.has_result():
            self._show_result()
        if set(changes) & {"lat", "lon", "width_km", "length_km", "terrain_file", "tree_file", "forest"}:
            self._ground_timer.start()

    def _save(self):
        """Whether the project file is written; the reason stays on the page until it is."""
        try:
            self.project.save()
        except project_mod.ProjectError as err:
            self._unsaved = True
            self.save_error.show_text(str(err))
            return False
        self._unsaved = False
        self.save_error.show_text("")
        return True

    def busy(self):
        """Whether this project runs: its settings stay as they are until it ends."""
        return self.project is not None and self.run.running(self.project.folder)

    def _refresh(self):
        """Every title, note and error from the settings."""
        s, busy = self.project.settings, self.busy()
        problems = settings_mod.check(s)
        for name, message in self.errors.items():
            text = problems.get(name, "")
            if name == "place" and not self.place.text().strip():
                text = ""                                      # nothing typed yet: the Run step says it is missing
            message.show_text(text)
        for field, name in ((self.speed, "speed"), (self.height_field, "height"), (self.z0, "z0"),
                            (self.direction_field, "direction"), *((f, k) for k, f in self.size_fields.items()),
                            *((f, k) for k, f in self.strengths.items()),
                            *((f, k) for k, f in self.profile_fields.items())):
            if not field.hasFocus() or self._typed(field.text()) != s[name]:
                field.setText(_number_text(s[name]))
        for name, field in self.clock_fields.items():
            shown = field.text().strip() if name == "local_time" else self._typed(field.text())
            if not field.hasFocus() or shown != s[name]:
                field.setText(_number_text(s[name]))
        for name, slider in self.sizes.items():
            self._show_on_slider(slider, s[name], 1)
        self._show_on_slider(self.direction, s["direction"], 5)
        sized = not {"width_km", "length_km"} & set(problems)
        self.area_title.setText("Area: %g km by %g km" % tuple(float(s[k]) for k in self.sizes) if sized else "Area")
        point = self._point_text(s)
        self.where.setText("At %s" % point if point and point != self.place.text().strip() else "")
        self.where.setVisible(bool(self.where.text()))
        own = s["terrain_file"]
        self.terrain_note.setText("Elevation from %s" % os.path.basename(own) if own else "Terrain downloads automatically.")
        self.terrain_link.setText("Download the terrain instead" if own else "Use my own elevation file")
        season = s["season"] if s["season"] in settings_mod.SEASONS else "summer"
        table = nlcd.classes(season)
        for key, code in settings_mod.GROUNDS.items():
            self.grounds.buttons[key].set_note("%g m" % table[code])
        self.from_map.select(s["ground"])
        self.grounds.select(s["ground"])
        self.z0_box.setVisible(s["ground"] == "other")
        self.roughness_note.setVisible(s["ground"] == "file")
        self.roughness_note.setText("Ground from %s" % (os.path.basename(str(s["roughness_file"])) or "your own map"))
        self.forest_box.setVisible(s["forest"] is True)
        self.open_wind.setVisible(s["forest"] is True)
        needed = settings_mod.uses(s)                       # only the fields the way chosen needs
        self.point_box.setVisible("speed" in needed)
        self.shape_box.setVisible("air" in needed)
        self.file_box.setVisible("wind_file" in needed)
        self.strength_box.setVisible(settings_mod.has_layers(s))
        if settings_mod.has_layers(s):
            low, high = stability.LENGTHS[s["air"]] if s["strength_from"] == "length" else stability.FLUXES[s["air"]]
            for given, name in stability.GIVEN.items():
                self.strength_boxes[name].setVisible(s["strength_from"] == given)
            self.strength_note.setText("From %g to %g%s" % (low, high, " m." if s["strength_from"] == "length" else (
                " K m/s; 0.1 K m/s is about %g W/m²." % (0.1 * stability.WATTS))))
        self.clock_box.setVisible("local_time" in needed)
        self.above_box.setVisible("theta_from" in needed)
        self.profile_box.setVisible(settings_mod.gives_theta(s))
        self.theta_box.setVisible(settings_mod.asks_temperature(s))
        self.column_text.setVisible(s["wind_from"] == "column")
        self.wind_name.setText(os.path.basename(str(s["wind_file"])) or "No file chosen")
        got = settings_mod.wind_file(s)
        self.wind_text.setText("" if got is None else "%s Above %g m the wind stays as it is there." % (got.text(), got.height[-1]))
        self.wind_text.setVisible(got is not None)
        self.under_trees.setVisible(s["ground"] != "nlcd")
        self.tree_name.setText(os.path.basename(str(s["tree_file"])) or "No file chosen")
        direction = settings_mod.number(s["direction"])
        if direction is not None:
            self.direction_title.setText("Wind from %s (%g°)" % (settings_mod.direction_name(direction), direction))
            self.compass.select(int(direction) if direction == int(direction) and direction % 45 == 0 else None)
        self._refresh_run(s, problems)
        self._refresh_upwind(s, problems)
        if self.plots.path is not None and not self.project.has_result():      # it was of other settings
            self._results = None
            self._show_plots()
        for w in (self.place, self.find, self.suggest_box, self.terrain_link, *self.sizes.values(),
                  *self.size_fields.values(), self.seasons, self.from_map, self.grounds,
                  self.z0, self.roughness_link, self.forest, self.forest_box, self.speed, self.height_field, self.direction,
                  self.direction_field, self.compass, self.airs, self.clock_box, self.strength_box, self.above_box, self.temperatures, self.sources, self.file_box, self.methods, self.details):
            w.setEnabled(not busy and (w is not self.find or self._place_task is None))
        self.seasons.setEnabled(not busy and s["ground"] not in ("other", "file"))      # it changes nothing there
        if sized:
            self.map.set_size(*settings_mod.area(s))
        self._show_wind()

    def _refresh_run(self, s, problems):
        why = settings_mod.quick_refusal(s)
        quick = self.methods.buttons["quick"]
        quick.set_note(why or ("Ready in seconds. Uses one roughness for the whole site, not the map."
                               if s["ground"] in ("nlcd", "file") else "Ready in seconds. Good for a first look."))
        quick.setEnabled(not why)
        self.methods.select(s["method"])
        for detail in settings_mod.DETAILS:
            note = DETAIL_NOTES[detail]
            if not {"width_km", "length_km"} & set(problems):
                note = "One value about every %.0f m. %s" % (settings_mod.spacing(s, detail), note)
            self.details.buttons[detail].set_note(note)
        self.summary.setText("" if problems else settings_mod.summary(s))
        busy, key = self.busy(), self.project.shown_status()
        self._first_problem = next(iter(problems), None)
        self.before.show_text("Before this can run:\n" + "\n".join("• " + p for p in problems.values()) if problems else "")
        step = STEP_OF.get(self._first_problem)
        self.before_go.setVisible(step not in (None, "run"))
        self.before_go.setText("Go to %s" % NAMES.get(step, ""))
        self.progress_box.setVisible(busy)
        self.run_button.setVisible(not busy)
        self.run_button.setEnabled(not problems)
        self.run_button.setText("Run again" if key not in ("new", "changed", "running") else "Run")
        self.longer_button.setVisible(not busy and self.project.longer() > 0)
        self.longer_button.setText("Run again with %d iterations" % self.project.longer())
        shown = not busy and key not in ("new", "running")
        self.outcome.setVisible(shown)
        self.outcome.setText("" if not shown else {
            "steady": "Finished. The wind is steady.", "quick": "Finished. Your quick estimate is ready."}.get(
                key, project_mod.STATUS[key][1]))
        line = self.project.message if shown and key in ("failed", "diverged", "not steady") else ""
        self.outcome_log.setVisible(bool(line))
        self.outcome_log.setText(line)
        refused = "\n".join(self.run.why_not(self.project.folder)) if not busy and not problems else ""
        self.solver_error.show_text(refused)
        self.solver_button.setVisible(bool(refused) and bool(self.run.solver.problem()))
        self.next_button.setEnabled(self.step != "run" or self.project.has_result())

    # ---- moving between the steps
    def go(self, step):
        self.step = step
        self.tabs[step].setChecked(True)
        self.stack.setCurrentIndex(STEPS.index(step))
        self.run_box.setVisible(step == "run")
        self.back_button.setVisible(step != STEPS[0])
        self.next_button.setVisible(step != STEPS[-1])
        if step != STEPS[-1]:
            self.next_button.setText("Next: %s" % NAMES[STEPS[STEPS.index(step) + 1]])
        self._refresh()
        if self._ground_key is None and self._ground_task is None:
            self._ground_timer.start()                  # after a failed download, once more
        if step == "results":
            self._show_result()
        else:
            self.map.set_field(None)
            self.legend.hide()
            self._ground_caption()

    def _move(self, by):
        if by > 0 and self.step == "site" and settings_mod.number(self.project.settings["lat"]) is None:
            self.find_place()
            return
        self.go(STEPS[STEPS.index(self.step) + by])

    def _go_to_problem(self):
        self.go(STEP_OF[self._first_problem])

    def _show_wind(self):
        s = self.project.settings
        got = settings_mod.wind_file(s)
        direction = settings_mod.number(s["direction"]) if s["wind_from"] != "file" else None if got is None else (
            windfile.middle_direction(got))
        lat, lon = (settings_mod.number(s[k]) for k in ("lat", "lon"))
        point = lat is not None and lon is not None and not settings_mod.check_point(lat, lon).error
        # the map's up is grid north: true north and the wind are turned by the angle between the two
        turn = float(geo.grid_convergence(lat, lon, geo.utm_zone(lon))) if point else 0.0
        self.map.set_wind(direction if self.step in ("wind", "run") else None, turn)

    # ---- the roughness the wind comes over
    def _refresh_upwind(self, s, problems):
        """The roughness upwind, as the case will take it: one value, the mean of the user's map, or the NLCD map's."""
        site = {k for k in problems if STEP_OF.get(k) == "site"}
        z0, now = settings_mod.ground_roughness(s) if "z0" not in problems and s["season"] in settings_mod.SEASONS else None, None
        if z0 is not None:
            self._upwind, self._upwind_z0 = ("%.2g m, the site's one value." % z0, ""), z0
        elif site or self._wind_problems(problems):
            self._upwind, self._upwind_z0 = ("Known once the site and the wind are.", ""), None
        else:
            now = self._upwind_settings(s)
            if now != self._upwind_key:
                self._upwind, self._upwind_z0 = ("Working it out from the map.", ""), None
                if self.step == "wind" and not self.busy():
                    self._upwind_timer.start()
        if now != self._upwind_wanted:           # an answer on its way is of other settings
            self._upwind_wanted = now
            self._drop_upwind()
        if now is None or now != self._upwind_key:
            self._upwind_key = None
            self.upwind_retry.hide()
        if now is None:
            self._upwind_timer.stop()
        self.upwind_text.setText(self._upwind[0])
        self.upwind_error.show_text(self._upwind[1])
        self._say_air(s, problems)
        if self.step == "wind":
            self._ground_caption()

    def _say_air(self, s, problems):
        """What the strength given comes to with this wind over the ground upwind, L from Q or Q from L; or the air of the time."""
        timed = clock.used(s)
        known = ((timed or settings_mod.has_layers(s)) and self._upwind_z0 is not None and not self._upwind[1]
                 and not self._wind_problems(problems) and "place" not in problems)
        text = warning = ""
        if known:
            try:
                text = "With this wind: " + settings_mod.air_words(s, self._upwind_z0)
                warning = clock.warning(s, self._upwind_z0) if timed else ""
            except CaseError:                      # refused beside the roughness upwind
                pass
        for label, own in ((self.air_text, not timed), (self.clock_text, timed)):
            label.setText(text if own else "")
            label.setVisible(own and bool(text))
        self.clock_warning.show_text(warning)

    @staticmethod
    def _upwind_settings(s):
        """What the roughness upwind depends on: the settings of the site and the wind, and the files they name."""
        return (tuple(sorted((k, str(v)) for k, v in s.items() if STEP_OF.get(k) in ("site", "wind"))),
                str(settings_mod.file_stamps(s)))

    def _drop_upwind(self):
        if self._upwind_task is not None:
            self._upwind_task.dropped = True
            self._upwind_task = None

    def _ground_caption(self):
        """What the map shows before there is a result; on the Wind page with the roughness the wind comes over."""
        text = "Contours of the ground." if self.map.ground is not None else ""
        if self.step == "wind" and self._upwind[0]:
            text += " Roughness upwind: " + self._upwind[0]
        self.caption.setText(text.strip())

    @staticmethod
    def _wind_problems(problems):
        return [k for k in problems if STEP_OF.get(k) == "wind"]

    def _find_upwind(self):
        """Work out the roughness upwind on a thread; the NLCD map is downloaded the first time."""
        if self.project is None or self.step != "wind" or self.busy():
            return
        s = dict(self.project.settings)
        key = self._upwind_settings(s)
        problems = settings_mod.check(s)
        if s["ground"] not in ("nlcd", "file") or any(STEP_OF.get(k) in ("site", "wind") for k in problems):
            return
        self._drop_upwind()
        folder, opener = self.project.data_dir, self.openers.get("map")
        source = "from the NLCD map upwind of the site" if s["ground"] == "nlcd" else "the mean of your roughness map"

        def show(text, error, retry=False, z0=None):
            self._upwind_task, self._upwind_key, self._upwind, self._upwind_z0 = None, key, (text, error), z0
            self.upwind_text.setText(text)
            self.upwind_error.show_text(error)
            self.upwind_retry.setVisible(retry)
            self._say_air(s, {})
            if self.step == "wind":
                self._ground_caption()

        if runs_elsewhere(self.project):
            show("Not known while another window runs this project.", "", True)
            return
        self.upwind_retry.hide()
        self._upwind_task = Task(lambda task: prepare.upwind_roughness(s, folder, opener, lambda: task.dropped),
                                 lambda got: show("%.2g m, %s." % (got[0], source), got[1], z0=got[0]),
                                 lambda err: show("Not known.", reason(err), True))

    # ---- the map, the plots and the residuals
    def look(self, key):
        self.views[key].setChecked(True)
        self.view.setCurrentIndex([k for k, _ in VIEWS].index(key))
        if key == "plots" and self.project is not None:
            self._show_plots()

    def _show_plots(self):
        """The plots of the result, which is read when it is not yet; the Results page need not have been open."""
        why = self._no_result()
        if not why:
            try:
                self._read_result()
            except results.ResultError as err:
                why = str(err)
        r = None if why else self._results
        self.plots.show_result(None if r is None else self.project.plot_path(), (0.0, 0.0) if r is None else r.half,
                               r is not None and r.quick, self.export_folder(), self.project.name, why,
                               None if r is None else r.site)

    # ---- the place
    def _place_typed(self, text):
        """The point belongs to the words it was found with: a new text has none until it is looked up."""
        self.suggest_box.hide()
        self.place_warning.show_text("")
        if self._place_task is not None:
            self._place_task.dropped = True
            self._place_task = None
        self._store({"place": text.strip(), "lat": None, "lon": None})
        self.errors["place"].show_text("")
        self.map.set_ground(None)
        self._ground_key = None

    def find_place(self):
        if self.busy() or self._place_task is not None:          # Return is heard while a search runs too
            return
        self.suggest_box.hide()
        got = settings_mod.read_place(self.place.text())
        self.place_warning.show_text(got.warning)
        if got.error:
            self._store({"lat": None, "lon": None})
            self.errors["place"].show_text(got.error)
            self.place.setFocus()
        elif got.name:
            self._look_up(got.name)
        else:
            self._store({"place": "", "lat": got.lat, "lon": got.lon})

    def _look_up(self, name):
        opener = self.openers.get("places")
        self.find.setEnabled(False)
        self.where.setText("Looking for %s" % name)
        self.where.show()
        self._place_task = Task(lambda task: places.find(name, opener), self._found, self._not_found)

    def _found(self, matches):
        self._place_task = None
        self._refresh()
        if not matches:
            self.errors["place"].show_text("No place found with that name. Check the spelling, or type a latitude and longitude.")
        elif len(matches) == 1:
            self._choose_place(*matches[0])
        else:
            self.errors["place"].show_text("")
            while self.suggest_list.count():
                self.suggest_list.takeAt(0).widget().deleteLater()
            for match in matches:
                b = theme.Choice(match[0], "%g, %g" % match[1:])
                b.setCheckable(False)
                b.clicked.connect(lambda checked=False, m=match: self._choose_place(*m))
                self.suggest_list.addWidget(b)
            self.suggest_box.show()

    def _not_found(self, err):
        self._place_task = None
        self._refresh()
        self.errors["place"].show_text(reason(err))

    def _choose_place(self, name, lat, lon):
        self.suggest_box.hide()
        self.place.setText(name)
        self.place.setCursorPosition(0)
        self.place_warning.show_text(settings_mod.check_point(lat, lon).warning)
        self._store({"place": name, "lat": lat, "lon": lon})

    # ---- files
    def _browse(self, name, title, kinds):
        now = str(self.project.settings[name])
        start = os.path.dirname(now) if now else os.path.expanduser("~")
        got, _ = QtWidgets.QFileDialog.getOpenFileName(self, title, start, "%s (%s)" % (
            title, " ".join("*" + k for k in kinds)))
        if got:
            self._store(dict({name: got}, **({"ground": "file"} if name == "roughness_file" else {})))

    def _terrain_link(self):
        if self.project.settings["terrain_file"]:
            self._store({"terrain_file": ""})
        else:
            self._browse("terrain_file", "Elevation file", settings_mod.TERRAIN_FILES)

    # ---- the ground on the map
    def _fetch_ground(self):
        if self.project is None:
            return
        s = dict(self.project.settings)
        key = tuple(s[k] for k in ("lat", "lon", "width_km", "length_km", "terrain_file", "forest", "tree_file"))
        if key == self._ground_key:
            return
        if self._ground_task is not None:
            self._ground_task.dropped = True
            self._ground_task = None
        waiting, self._start_after = self._start_after, None      # it was asked for with other settings
        if waiting is not None:
            self._refresh()
        self._ground_key = None
        self._ground_timer.stop()
        self.terrain_error.show_text("")
        self.terrain_retry.hide()
        problems = settings_mod.check_site(s)
        if any(k in problems for k in ("place", "width_km", "length_km", "terrain_file")):
            self.map.set_ground(None)
            self.map.set_message("")
            return
        if self.busy() or runs_elsewhere(self.project):      # the run writes the same file; it is read when it ends
            return
        project, opener = self.project, self.openers.get("tiles")

        def work(task):
            ground = prepare.terrain(s, project.data_dir, self.cache, opener, cancelled=lambda: task.dropped)
            trees = None
            if s["forest"] and "tree_file" not in problems:
                x, y, h = prepare.site_points(s, s["tree_file"], "tree height file")
                trees = x[h > 0.0], y[h > 0.0]
            return ground, trees

        def done(value):
            self._ground_task, self._ground_key = None, key
            self.map.set_message("")
            self.map.set_ground(*value)
            if self.step != "results":
                self._ground_caption()
            self._start_waiting()

        def failed(err):
            self._ground_task = None
            if isinstance(err, CaseError):
                err = "\n".join(prepare.plain(p) for p in err.problems)
            self.map.set_message("No terrain to show")
            self.terrain_error.show_text(str(err) or type(err).__name__)
            self.terrain_retry.show()
            self._start_waiting()

        self.map.set_message("Getting the terrain")
        self._ground_task = Task(work, done, failed)

    # ---- the run
    def start(self, longer=False):
        if self.project is None or self._ground_task is not None and self._waits(longer):
            return
        if self._place_task is not None:                 # its answer would change the settings of the run
            self._place_task.dropped = True
            self._place_task = None
        self._drop_upwind()
        if self.run.start(self.project, longer):
            self._results = None
            self.residuals.begin(self.run.step_title)
            self._show_plots()
            self.look("residuals" if self.project.settings["method"] == "full" else "map")
        self._refresh()

    def _waits(self, longer):
        """The map's download writes the file the run reads: the run starts when it is done."""
        self._start_after = (longer,)
        self.run_button.setEnabled(False)
        self.longer_button.setEnabled(False)
        return True

    def _start_waiting(self):
        """The run that was asked for while the terrain came, now that it is there (or its reason, which the run says)."""
        waiting, self._start_after = self._start_after, None
        self.longer_button.setEnabled(True)
        if waiting is not None:
            self.start(*waiting)

    def _run_changed(self):
        if self.busy():
            self.stage.setText(self.run.stage)
            self.bar.setValue(int(1000 * self.run.progress))

    def _run_ended(self, project):
        if self.project is None or project is not self.project:
            return
        self._results = None
        self._refresh()
        if self._ground_key is None:
            self._ground_timer.start()
        if project.has_result():
            self.look("map")
        elif self.views["plots"].isChecked():
            self._show_plots()
        if project.has_result() and self.step == "run":
            self.go("results")
        elif self.step == "results":
            self._show_result()

    # ---- the results
    def _no_result(self):
        """Why there is no result to show, or ''."""
        if self.project.has_result():
            return ""
        if self.busy():
            return "The run is going on. The wind shows when it is done."
        return ("There is no result yet. Run the project first." if self.project.shown_status() != "changed" else
                "The settings, or a file they use, changed after the last run. Run the project again to see the wind.")

    def _read_result(self):
        """Read the plotfile when it is not read yet; ResultError when it cannot be."""
        if self._results is not None:
            return
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.WaitCursor)
        try:
            self._results = results.Results(self.project)
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
        self._point = None
        self.exported.setText("")
        self.show_export.hide()
        self.export_note.show_text("")

    def _show_result(self):
        """Read the plotfile when it is not read yet, and draw it."""
        why = self._no_result()
        got = not why
        self.none.setVisible(not got)
        self.with_result.setVisible(got)
        self.none.setText(why)
        if not got:
            self.map.set_field(None)
            self.legend.hide()
            self.caption.setText("")
            self._results = None
            self._show_plots()
            return
        try:
            self._read_result()
        except results.ResultError as err:
            self.none.setText(str(err))
            self.none.show()
            self.with_result.hide()
            self.map.set_field(None)
            self.legend.hide()
            self._show_plots()
            return
        quick = self._results.quick
        self.shows.buttons["turbulence"].setVisible(not quick)
        if quick:
            self.shows.select("speed")
        self.caveat.show_text(
            "This is a quick estimate. The wind behind hills can be much slower than shown." if quick else
            "The wind was still changing when the run ended. Treat it with care, or run it longer."
            if self.project.status == "not steady" else "")
        self.upgrade.setVisible(quick)
        self._draw_result()
        self._show_plots()

    def _draw_result(self):
        if self._results is None:
            return
        name, height, r = self.shows.selected(), self.heights.selected(), self._results
        try:
            field, (low, high, more) = r.at(height), r.span(name, height)
        except results.ResultError as err:
            self.map.set_field(None)
            self.legend.hide()
            self.reading.setText("")
            self.caption.setText(str(err))
            return
        self.map.set_field((r.x, r.y, field[name], field["u"], field["v"], low, high))
        unit = "m/s" if name == "speed" else "%"
        self.low.setText("%.1f %s" % (low, unit))
        self.high.setText("%.1f %s%s" % (high, unit, " or more" if more else ""))
        self.legend.show()
        self.caption.setText(("Wind speed" if name == "speed" else "Turbulence intensity") + " %g m above the ground" % height)
        if self._point is not None:
            self._pick(*self._point)
        else:
            self.reading.setText("")

    def _pick(self, x, y):
        if self._results is None:
            return
        try:
            got = self._results.read(x, y, self.heights.selected())
        except results.ResultError as err:
            self.reading.setText(str(err))
            return
        if self._point != (x, y):
            self.plots.set_point(x, y)
        self._point = (x, y)
        self.map.set_point(x, y)
        text = "%.1f m/s" % got["speed"]
        if math.isfinite(got["direction"]):
            text += " from %s (%.0f°)" % (settings_mod.direction_name(got["direction"]), got["direction"] % 360.0)
        if got["turbulence"] is not None:
            text += ", turbulence %.0f %%" % got["turbulence"]
        east, north = ("%.0f m %s" % (abs(v), names[v < 0.0]) for v, names in ((x, ("east", "west")), (y, ("north", "south"))))
        self.reading.setText("%s\n%s and %s of the centre" % (text, east, north))

    def _upgrade(self):
        self._store({"method": "full"})
        self.methods.select("full")
        self.go("run")

    def export_folder(self):
        return os.path.join(self.project.folder, "export")

    def export(self, kind):
        """Write the map as a picture, the grids or the Google Earth file into the project's export folder."""
        if self._results is None:
            return
        height, folder = self.heights.selected(), self.export_folder()
        name = "%s_%gm" % (self.project.name, height)
        self.exported.setText("")
        try:
            os.makedirs(folder, exist_ok=True)
            if kind == "picture":
                files = [os.path.join(folder, "%s_%s.png" % (name, self.shows.selected()))]
                if not picture(self.map, self.font(), self.caption.text(), self.low.text(), self.high.text(),
                               settings_mod.summary(self.project.settings) + (" Quick estimate." if self._results.quick else "")
                               ).save(files[0]):
                    raise results.ResultError("The picture cannot be written: %s" % files[0])
            else:
                files = self._results.export(kind, folder, name, height)
        except (results.ResultError, OSError) as err:
            self.export_note.show_text(str(err))
            return
        self.export_note.show_text("")
        self.exported.setText("Wrote %s" % ", ".join(os.path.basename(f) for f in files))
        self.show_export.show()
