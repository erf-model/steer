"""The start page: the kinds of project, what each needs and gives, and the name of the new one."""
from PySide6 import QtCore, QtGui, QtWidgets

from . import project as project_mod
from . import settings as settings_mod
from . import theme

_HILL = "M0 92V78C50 76 80 44 122 42S190 76 260 78V92Z"
KINDS = {
    "steady": ("One settled wind over a site",
               "The settled wind over hills and valleys for one wind speed and direction. Choose a quick estimate or the full "
               "solution.",
               ("A place, or an elevation file", "Wind speed and direction",
                "Optional: your own roughness map (NLCD is the default)", "Optional: a tree height file, if there is forest"),
               ("Wind and turbulence at 10, 40, 80 and 120 m", "Maps, GIS grids and a Google Earth file"), "",
               ((_HILL, "hill"), ("M8 62C60 60 82 28 122 27S196 58 250 62M8 44C60 42 84 17 122 16S196 40 250 44"
                                  "M8 27C60 26 86 9 122 8S196 24 250 27", "wind"))),
    "multi": ("Finer mesh where you need it",
              "A steady run with finer patches inside it. Each patch halves the cell size, so detail goes only where it "
              "matters.",
              ("Everything steady flow needs", "One or more patches drawn on the map"),
              ("Wind over the whole site", "A finer wind field in each patch"), "Unsteady flow, solar loading or urban flow",
              ((_HILL, "hill"), ("M0 23H260M0 46H260M0 69H260M32 0V92M65 0V92M97 0V92M130 0V92M162 0V92M195 0V92M227 0V92",
                                 "mesh"), ("M65 1H195V91H65ZM81 0V92M113 0V92M146 0V92M178 0V92", "mark"))),
    "unsteady": ("Wind that changes in time",
                 "The wind marched through time, for flows that never settle, such as a wake that swings behind a steep hill.",
                 ("A place, or an elevation file", "Wind speed and direction", "How long to simulate"),
                 ("Time series at the points you choose", "Average wind and how much it varies"), "Multi-level patches",
                 (("M0 92V78C24 76 38 40 66 38S104 76 130 78H260V92Z", "hill"),
                  ("M6 34C34 30 44 20 68 20S120 34 146 26S190 12 214 22S240 30 254 24M108 52C122 38 142 44 138 56S118 64 120 "
                   "54M160 58C174 44 194 50 190 62S170 70 172 60M212 52C226 38 246 44 242 56S222 64 224 54", "wind"))),
    "solar": ("Wind load and panel temperature",
              "Wind through rows of panel tables, with the load on each table and how warm it runs.",
              ("Row layout, table size and tilt", "Wind speed and direction"),
              ("Wind load on each table", "Panel temperature"), "Urban flow or multi-level patches",
              (("M0 80H260V92H0Z", "hill"), ("M50 80V60M110 80V60M170 80V60M230 80V60", "post"),
               ("M30 70L70 49M90 70L130 49M150 70L190 49M210 70L250 49", "panel"),
               ("M6 44C28 44 46 34 70 34S230 36 254 34M6 28C40 28 60 20 90 20S220 22 254 20", "wind"))),
    "buildings": ("Wind around buildings and the force on them",
                  "Wind around one building or a neighbourhood, on flat or sloping ground.",
                  ("A map of building heights", "Wind speed and direction"),
                  ("Wind between and behind buildings", "The force on the buildings"), "Solar loading or multi-level patches",
                  (("M0 80H260V92H0Z", "hill"), ("M72 44H104V80H72ZM118 30H146V80H118ZM162 54H200V80H162Z", "block"),
                   ("M6 58C36 58 44 32 72 30S108 16 132 16S180 38 206 40S240 48 254 48M6 36C40 36 60 14 96 10S170 12 254 26",
                    "wind"))),
    "weather": ("Local detail inside an HRRR hour",
                "A fine 3D patch inside one hour of the HRRR weather model, which supplies the wind and temperature around and "
                "above it. Contiguous United States only.",
                ("A place", "The HRRR date and hour"),
                ("Local wind that follows the terrain", "A comparison with HRRR"), "",
                (("M20 24L34 18M60 24L74 18M20 50L34 44M60 50L74 44M20 76L34 70M60 76L74 70M186 24L200 18M226 24L240 18M186 "
                  "50L200 44M226 50L240 44M186 76L200 70M226 76L240 70", "wind"), ("M92 10H168V82H92Z", "mark"),
                 ("M100 32C116 30 124 18 160 20M100 48C118 46 128 34 160 36M100 62C118 62 130 50 160 52", "wind"))),
}
GROUPS = (("Wind over terrain", ("steady", "multi", "unsteady")), ("Special projects", ("solar", "buildings", "weather")))
_LOOK = {"hill": ("#9DB0A6", None, 0), "block": ("#C8641B", None, 0), "wind": (None, "#1B75B0", 2),
         "mesh": (None, "#7E98A5", 1), "mark": (None, "#C8641B", 1.5), "post": (None, theme.INK, 3),
         "panel": (None, "#C8641B", 6)}


def path_of(text):
    """The QPainterPath of the SVG path commands M L H V C S Z with absolute coordinates."""
    import re
    path, at, control = QtGui.QPainterPath(), QtCore.QPointF(), None
    for letter, numbers in re.findall(r"([MLHVCSZ])([^MLHVCSZ]*)", text):
        v = [float(n) for n in re.findall(r"-?\d+\.?\d*", numbers)]
        if letter == "Z":
            path.closeSubpath()
            continue
        size = {"M": 2, "L": 2, "H": 1, "V": 1, "C": 6, "S": 4}[letter]
        for n in range(0, len(v), size):
            w = v[n:n + size]
            before = control
            control = None
            if letter == "M":
                at = QtCore.QPointF(*w)
                path.moveTo(at)
            elif letter in "LHV":
                at = QtCore.QPointF(w[0] if letter != "V" else at.x(), w[-1] if letter != "H" else at.y())
                path.lineTo(at)
            else:
                first = QtCore.QPointF(w[0], w[1]) if letter == "C" else (2 * at - before if before is not None else at)
                control, end = QtCore.QPointF(*w[-4:-2]), QtCore.QPointF(*w[-2:])
                path.cubicTo(first, control, end)
                at = end
    return path


class Card(QtWidgets.QAbstractButton):
    """A kind of project: a drawing, its name and a line about it."""

    def __init__(self, kind):
        super().__init__()
        self.setCheckable(True)
        self.setText(project_mod.TYPES[kind])
        self.line = KINDS[kind][0]
        self.drawing = [(path_of(d), _LOOK[look]) for d, look in KINDS[kind][5]]
        self.setAccessibleName("%s. %s" % (self.text(), self.line))
        self.setCursor(QtCore.Qt.PointingHandCursor)
        self.setFocusPolicy(QtCore.Qt.StrongFocus)
        self.setSizePolicy(QtWidgets.QSizePolicy.Expanding, QtWidgets.QSizePolicy.Fixed)

    def sizeHint(self):
        return QtCore.QSize(250, 190)

    def minimumSizeHint(self):
        return QtCore.QSize(180, 190)

    def paintEvent(self, event):
        p = QtGui.QPainter(self)
        p.setRenderHint(QtGui.QPainter.Antialiasing)
        shape = QtGui.QPainterPath()
        shape.addRoundedRect(QtCore.QRectF(self.rect()).adjusted(1, 1, -1, -1), 8, 8)
        p.fillPath(shape, QtGui.QColor("white"))
        high = 100
        p.save()
        p.setClipPath(shape)
        p.fillRect(0, 0, self.width(), high, QtGui.QColor("#D6E3EA" if self.underMouse() else "#E3EBEF"))
        p.setClipRect(QtCore.QRect(0, 0, self.width(), high), QtCore.Qt.IntersectClip)
        scale = max(self.width() / 260.0, high / 92.0)
        p.translate(0.5 * (self.width() - 260.0 * scale), high - 92.0 * scale)
        p.scale(scale, scale)
        for path, (fill, stroke, width) in self.drawing:
            p.setBrush(QtGui.QColor(fill) if fill else QtCore.Qt.NoBrush)
            p.setPen(QtGui.QPen(QtGui.QColor(stroke), width, QtCore.Qt.SolidLine, QtCore.Qt.RoundCap) if stroke
                     else QtCore.Qt.NoPen)
            p.drawPath(path)
        p.restore()
        font = QtGui.QFont(self.font())
        font.setPixelSize(17)
        font.setWeight(QtGui.QFont.DemiBold)
        p.setFont(font)
        p.setPen(QtGui.QColor(theme.INK))
        p.drawText(QtCore.QRect(14, high + 10, self.width() - 28, 24), int(QtCore.Qt.AlignLeft), self.text())
        font.setPixelSize(14)
        font.setWeight(QtGui.QFont.Normal)
        p.setFont(font)
        p.setPen(QtGui.QColor(theme.MUTED))
        p.drawText(QtCore.QRect(14, high + 36, self.width() - 28, 46), int(QtCore.Qt.AlignLeft | QtCore.Qt.TextWordWrap),
                   self.line)
        width = 3.0 if self.isChecked() else 1.0
        p.setBrush(QtCore.Qt.NoBrush)
        p.setPen(QtGui.QPen(QtGui.QColor(theme.ACCENT if self.isChecked() else theme.LINE), width))
        p.drawRoundedRect(QtCore.QRectF(self.rect()).adjusted(width / 2, width / 2, -width / 2, -width / 2), 8, 8)
        if self.hasFocus():
            p.setPen(QtGui.QPen(QtGui.QColor(theme.INK), 1.5, QtCore.Qt.DotLine))
            p.drawRoundedRect(QtCore.QRectF(self.rect()).adjusted(5, 5, -5, -5), 5, 5)


class StartPage(QtWidgets.QWidget):
    """What do you want to simulate?"""

    back = QtCore.Signal()
    created = QtCore.Signal(object)

    def __init__(self):
        super().__init__()
        self.setObjectName("page")
        self.setAttribute(QtCore.Qt.WA_StyledBackground)
        self.folder, self.kind = None, "steady"
        self.group = QtWidgets.QButtonGroup(self)
        self.cards = {}
        left = theme.column(spacing=12)
        for title, kinds in GROUPS:
            left.addWidget(theme.label(title, "section"))
            line = theme.row(spacing=16)
            for kind in kinds:
                card = self.cards[kind] = Card(kind)
                self.group.addButton(card)
                card.clicked.connect(lambda checked=False, k=kind: self.choose(k))
                line.addWidget(card, 1)
            left.addLayout(line)
            left.addSpacing(8)
        left.addStretch(1)
        self.title, self.text = theme.label("", "h2"), theme.label("")
        self.needs, self.gets, self.without = theme.label(""), theme.label(""), theme.label("")
        self.without_title = theme.label("Cannot be combined with", "h3")
        self.name = QtWidgets.QLineEdit()
        self.name.setPlaceholderText("For example, ridge-west")
        self.name.setAccessibleName("Case name")
        self.name.textChanged.connect(lambda text: self._check(False))
        self.name.returnPressed.connect(self.create)
        self.error = theme.Message()
        self.start = theme.button("", self.create, "primary")
        side = theme.panel(theme.column(
            theme.column(self.title, self.text), theme.column(theme.label("You will need", "h3"), self.needs, spacing=4),
            theme.column(theme.label("You will get", "h3"), self.gets, spacing=4),
            theme.column(self.without_title, self.without, spacing=4),
            theme.column(theme.label("Case name", "h3"), self.name, self.error), self.start, spacing=16))
        side.setFixedWidth(340)
        lower = theme.row(left, spacing=32)
        lower.setStretch(0, 1)
        lower.addWidget(side, 0, QtCore.Qt.AlignTop)
        body = theme.column(theme.label("What do you want to simulate?", "h0"), lower, spacing=20)
        body.setStretch(1, 1)
        body.setContentsMargins(32, 26, 32, 32)
        inner = QtWidgets.QWidget()
        inner.setLayout(body)
        outer = theme.column(theme.header("", theme.button("All projects", self.back.emit)), theme.scroll(inner), spacing=0)
        outer.setStretch(1, 1)
        self.setLayout(outer)

    def open(self, folder):
        self.folder = folder
        self.name.clear()
        self.error.show_text("")
        self.choose("steady")
        self.name.setFocus()

    def choose(self, kind):
        self.kind = kind
        self.cards[kind].setChecked(True)
        _, text, needs, gets, without, _ = KINDS[kind]
        self.title.setText(project_mod.TYPES[kind])
        self.text.setText(text)
        self.needs.setText("\n".join("• " + n for n in needs))
        self.gets.setText("\n".join("• " + n for n in gets))
        self.without.setText(without)
        self.without.setVisible(bool(without))
        self.without_title.setVisible(bool(without))
        built = kind in project_mod.BUILT
        self.start.setText("Start this project" if built else "Screens not designed yet")
        self.start.setEnabled(built)
        self.name.setEnabled(built)
        self._check(False)

    def _check(self, pressed):
        """The error of the name; an empty one is an error only once Start is pressed."""
        name = self.name.text().strip()
        if self.kind not in project_mod.BUILT or (not name and not pressed):
            self.error.show_text("")
            return False
        try:
            taken = project_mod.names(self.folder)
            why = settings_mod.check_name(name, taken)
        except project_mod.ProjectError as err:
            why = str(err)
        self.error.show_text(why)
        return not why

    def create(self):
        if not self._check(True):
            self.name.setFocus()
            return
        try:
            project = project_mod.create(self.folder, self.name.text().strip(), self.kind)
        except project_mod.ProjectError as err:
            self.error.show_text(str(err))
            return
        self.created.emit(project)
