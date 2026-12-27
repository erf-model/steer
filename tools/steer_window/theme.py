"""The look of the window: the colours, the style sheet and the small widgets the pages share."""
from PySide6 import QtCore, QtGui, QtWidgets

INK, MUTED, TEXT = "#14262F", "#465C67", "#344A55"
PAGE, PANEL, LINE, BORDER = "#EDF1F3", "#FFFFFF", "#C3CFD5", "#90A3AC"
ACCENT, ACCENT_DARK = "#0F5C8C", "#0A4266"
SCALE = ("#5E97BC", "#8DBBD6", "#BBD5DE", "#E9E6D6", "#F2C48F", "#E3944F", "#C8641B")     # low to high

STYLE = """
QWidget { color: %(INK)s; font-family: Archivo, "Segoe UI", "Helvetica Neue", Arial; font-size: 15px; }
QMainWindow, QWidget#page, QScrollArea, QWidget#scrolled { background: %(PAGE)s; }
QScrollArea { border: 0; }
QWidget#header { background: %(INK)s; }
QWidget#header QLabel { color: white; background: transparent; }
QLabel#brand { font-size: 20px; font-weight: 700; letter-spacing: 1px; }
QWidget#header QPushButton { color: white; background: transparent; border: 1px solid #7F949E; border-radius: 6px;
    padding: 0 18px; min-height: 42px; font-weight: 500; }
QWidget#header QPushButton:hover { background: #21404E; }
QFrame#panel { background: %(PANEL)s; border-radius: 8px; }
QLabel, QCheckBox { background: transparent; }
QLabel#h0 { font-size: 32px; font-weight: 600; }
QLabel#h1 { font-size: 26px; font-weight: 600; }
QLabel#h2 { font-size: 23px; font-weight: 600; }
QLabel#h3 { font-size: 15px; font-weight: 600; }
QLabel#section { font-size: 16px; font-weight: 600; color: #3E545F; }
QLabel#body { color: %(TEXT)s; }
QLabel#note { font-size: 14px; color: %(MUTED)s; }
QLabel#error { background: #F8E3DC; color: #6D1F0A; border-radius: 6px; padding: 9px 12px; }
QLabel#warning { background: #F6D9B8; color: #4A2605; border-radius: 6px; padding: 9px 12px; }
QLabel#log { background: %(PAGE)s; border-radius: 6px; padding: 10px 12px; font-family: Menlo, Consolas, monospace;
    font-size: 13px; }
QLineEdit { background: white; border: 1px solid %(BORDER)s; border-radius: 6px; padding: 0 12px; min-height: 42px;
    font-size: 16px; selection-background-color: %(ACCENT)s; }
QLineEdit:focus { border: 2px solid %(ACCENT)s; padding: 0 11px; min-height: 40px; }
QLineEdit:disabled { background: %(PAGE)s; color: %(MUTED)s; }
QPushButton { background: white; border: 1px solid %(BORDER)s; border-radius: 6px; padding: 0 16px; min-height: 42px;
    font-weight: 500; }
QPushButton:hover { background: #F3F7F9; }
QPushButton:focus { border: 2px solid %(ACCENT)s; padding: 0 15px; min-height: 40px; }
QPushButton:disabled { background: %(PAGE)s; color: %(MUTED)s; border: 1px solid %(LINE)s; }
QPushButton#primary { background: %(ACCENT)s; color: white; border: 0; min-height: 48px; padding: 0 24px;
    font-size: 17px; font-weight: 600; }
QPushButton#primary:hover { background: %(ACCENT_DARK)s; }
QPushButton#primary:focus { border: 3px solid #8DBBD6; min-height: 42px; padding: 0 21px; }
QPushButton#primary:disabled { background: %(PAGE)s; color: %(MUTED)s; border: 1px solid %(LINE)s; font-weight: 500; }
QPushButton#link { background: transparent; border: 2px solid transparent; padding: 0 2px; min-height: 30px; color: %(ACCENT)s;
    text-decoration: underline; text-align: left; }
QPushButton#link:focus { border: 2px solid %(ACCENT)s; }
QPushButton#step { background: white; border: 0; border-bottom: 4px solid white; border-radius: 0; min-height: 48px;
    padding: 0 20px; font-size: 17px; font-weight: 600; color: %(MUTED)s; }
QPushButton#step:checked { color: %(ACCENT)s; border-bottom: 4px solid %(ACCENT)s; }
QPushButton#step:focus { background: #E3EBEF; }
QWidget#steps { background: white; border-bottom: 1px solid %(LINE)s; }
QCheckBox { font-weight: 600; spacing: 10px; min-height: 42px; }
QCheckBox::indicator { width: 22px; height: 22px; }
QPushButton#tab { background: transparent; border: 0; border-bottom: 3px solid transparent; border-radius: 0; min-height: 34px;
    padding: 0 14px; font-weight: 600; color: %(MUTED)s; }
QPushButton#tab:checked { color: %(ACCENT)s; border-bottom: 3px solid %(ACCENT)s; }
QPushButton#tab:focus { background: #DCE5EA; }
QComboBox { background: white; border: 1px solid %(BORDER)s; border-radius: 6px; padding: 0 12px; min-height: 42px; font-size: 16px; }
QComboBox:focus { border: 2px solid %(ACCENT)s; padding: 0 11px; min-height: 40px; }
QComboBox::drop-down { border: 0; width: 34px; }
QComboBox:disabled { background: %(PAGE)s; color: %(MUTED)s; }
QPlainTextEdit { background: white; border: 1px solid %(LINE)s; border-radius: 6px; padding: 6px; }
QSplitter::handle { background: %(PAGE)s; height: 10px; }
QSlider { min-height: 32px; }
QSlider::groove:horizontal { height: 6px; background: #D5DFE4; border-radius: 3px; }
QSlider::sub-page:horizontal { background: %(ACCENT)s; border-radius: 3px; }
QSlider::handle:horizontal { width: 22px; height: 22px; margin: -8px 0; border-radius: 11px; background: %(ACCENT)s; }
QSlider::handle:horizontal:focus { background: %(INK)s; }
QProgressBar { border: 0; border-radius: 5px; background: #D5DFE4; max-height: 10px; min-height: 10px; }
QProgressBar::chunk { background: %(ACCENT)s; border-radius: 5px; }
QTableWidget { background: white; border: 0; border-radius: 8px; font-size: 16px; selection-background-color: #D3E4EE;
    selection-color: %(INK)s; alternate-background-color: white; }
QTableWidget::item { padding: 0 12px; border-bottom: 1px solid #DFE6EA; }
QTableWidget:focus { border: 2px solid %(ACCENT)s; }
QHeaderView::section { background: white; color: %(MUTED)s; font-size: 14px; font-weight: 600; border: 0;
    border-bottom: 1px solid %(LINE)s; padding: 12px; }
""" % globals()


class Menu(QtWidgets.QComboBox):
    """A drop-down menu with its arrow drawn, which the style sheet leaves out; the mouse wheel does not change it."""

    def paintEvent(self, event):
        super().paintEvent(event)
        p = QtGui.QPainter(self)
        p.setRenderHint(QtGui.QPainter.Antialiasing)
        p.setPen(QtGui.QPen(QtGui.QColor(INK if self.isEnabled() else MUTED), 2.0))
        x, y = self.width() - 20.0, 0.5 * self.height()
        p.drawPolyline([QtCore.QPointF(x - 5, y - 3), QtCore.QPointF(x, y + 3), QtCore.QPointF(x + 5, y - 3)])

    def wheelEvent(self, event):
        event.ignore()


class Slider(QtWidgets.QSlider):
    """A slider the mouse wheel does not move: it scrolls the page."""

    def wheelEvent(self, event):
        event.ignore()


def label(text="", name="body", wrap=True):
    out = QtWidgets.QLabel(text)
    out.setObjectName(name)
    out.setTextFormat(QtCore.Qt.PlainText)            # names and messages from files are text, never markup
    out.setWordWrap(wrap)
    return out


def button(text, slot=None, name=None):
    out = QtWidgets.QPushButton(text)
    out.setAutoDefault(False)
    if name:
        out.setObjectName(name)
    if slot is not None:
        out.clicked.connect(lambda checked=False: slot())
    return out


def column(*items, spacing=6, margins=0):
    """A vertical layout of widgets and layouts."""
    out = QtWidgets.QVBoxLayout()
    out.setContentsMargins(margins, margins, margins, margins)
    out.setSpacing(spacing)
    for item in items:
        out.addWidget(item) if isinstance(item, QtWidgets.QWidget) else out.addLayout(item)
    return out


def row(*items, spacing=8):
    out = QtWidgets.QHBoxLayout()
    out.setContentsMargins(0, 0, 0, 0)
    out.setSpacing(spacing)
    for item in items:
        out.addWidget(item) if isinstance(item, QtWidgets.QWidget) else out.addLayout(item)
    return out


def panel(layout):
    out = QtWidgets.QFrame()
    out.setObjectName("panel")
    layout.setContentsMargins(24, 24, 24, 24)
    out.setLayout(layout)
    return out


def scroll(widget):
    """``widget`` in an area that scrolls up and down only."""
    widget.setObjectName(widget.objectName() or "scrolled")
    out = QtWidgets.QScrollArea()
    out.setWidgetResizable(True)
    out.setHorizontalScrollBarPolicy(QtCore.Qt.ScrollBarAlwaysOff)
    out.setWidget(widget)
    out.setFocusPolicy(QtCore.Qt.NoFocus)
    return out


class Message(QtWidgets.QLabel):
    """A line under a field that shows only when it says something."""

    def __init__(self, kind="error"):
        super().__init__()
        self.setObjectName(kind)
        self.setTextFormat(QtCore.Qt.PlainText)
        self.setWordWrap(True)
        self.hide()

    def show_text(self, text):
        self.setText(text)
        self.setVisible(bool(text))


class Choice(QtWidgets.QAbstractButton):
    """A button of a group, with a note under its title; the chosen one has a ring 3 px wide."""

    def __init__(self, title, note="", centred=False, large=False):
        super().__init__()
        self.setCheckable(True)
        self.setText(title)
        self._note, self._centred, self._large = "", centred, large
        self.setCursor(QtCore.Qt.PointingHandCursor)
        self.setFocusPolicy(QtCore.Qt.StrongFocus)
        policy = QtWidgets.QSizePolicy(QtWidgets.QSizePolicy.Expanding, QtWidgets.QSizePolicy.Preferred)
        policy.setHeightForWidth(True)
        self.setSizePolicy(policy)
        self.set_note(note)

    def set_note(self, note):
        self._note = note
        self.setAccessibleName(self.text() + (". " + note if note else ""))
        self.updateGeometry()
        self.update()

    def note(self):
        return self._note

    def _fonts(self):
        title, small = QtGui.QFont(self.font()), QtGui.QFont(self.font())
        title.setPixelSize(17 if self._large else 15)
        title.setWeight(QtGui.QFont.DemiBold if self._large else QtGui.QFont.Medium)
        small.setPixelSize(14 if self._large else 13)
        return title, small

    def _side(self):
        return 5 if self._centred else 12

    def _heights(self, width):
        title, small = self._fonts()
        flags = int(QtCore.Qt.TextWordWrap)
        inner = QtCore.QRect(0, 0, max(width - 2 * self._side(), 20), 10000)
        first = QtGui.QFontMetrics(title).boundingRect(inner, flags, self.text()).height()
        second = QtGui.QFontMetrics(small).boundingRect(inner, flags, self._note).height() + 2 if self._note else 0
        return first, second

    def heightForWidth(self, width):
        return max(44, sum(self._heights(width)) + (22 if self._large else 14))

    def sizeHint(self):
        width = QtGui.QFontMetrics(self._fonts()[0]).horizontalAdvance(self.text()) + 28
        return QtCore.QSize(width, self.heightForWidth(max(width, 120)))

    def minimumSizeHint(self):
        return QtCore.QSize(40, 44)

    def paintEvent(self, event):
        p = QtGui.QPainter(self)
        p.setRenderHint(QtGui.QPainter.Antialiasing)
        on, live = self.isChecked(), self.isEnabled()
        width = 3.0 if on else 1.0
        box = QtCore.QRectF(self.rect()).adjusted(width / 2, width / 2, -width / 2, -width / 2)
        p.setPen(QtGui.QPen(QtGui.QColor(ACCENT if on else BORDER), width))
        p.setBrush(QtGui.QColor(PANEL if live else PAGE).darker(102 if self.underMouse() and live else 100))
        p.drawRoundedRect(box, 6, 6)
        if self.hasFocus():
            p.setBrush(QtCore.Qt.NoBrush)
            p.setPen(QtGui.QPen(QtGui.QColor(INK), 1.5, QtCore.Qt.DotLine))
            p.drawRoundedRect(QtCore.QRectF(self.rect()).adjusted(5, 5, -5, -5), 4, 4)
        first, second = self._heights(self.width())
        top = (self.height() - first - second) // 2
        title, small = self._fonts()
        align = int(QtCore.Qt.TextWordWrap | (QtCore.Qt.AlignHCenter if self._centred else QtCore.Qt.AlignLeft))
        p.setFont(title)
        p.setPen(QtGui.QColor(INK if live else MUTED))
        side = self._side()
        p.drawText(QtCore.QRect(side, top, self.width() - 2 * side, first), align, self.text())
        if self._note:
            p.setFont(small)
            p.setPen(QtGui.QColor(MUTED))
            p.drawText(QtCore.QRect(side, top + first + 2, self.width() - 2 * side, second), align, self._note)


class Choices(QtWidgets.QWidget):
    """A grid of Choice buttons of which one is on. ``options``: [(key, title, note)]."""

    changed = QtCore.Signal(object)

    def __init__(self, options, columns=1, name="", **look):
        super().__init__()
        self.setAccessibleName(name)
        grid = QtWidgets.QGridLayout(self)
        grid.setContentsMargins(0, 0, 0, 0)
        grid.setSpacing(8)
        self.group = QtWidgets.QButtonGroup(self)
        self.buttons = {}
        for n, (key, title, note) in enumerate(options):
            b = self.buttons[key] = Choice(title, note, **look)
            self.group.addButton(b)
            grid.addWidget(b, n // columns, n % columns)
            b.clicked.connect(lambda checked=False, k=key: self.changed.emit(k))
        for c in range(columns):
            grid.setColumnStretch(c, 1)

    def select(self, key):
        """Show ``key`` as chosen; none when it is not an option."""
        self.group.setExclusive(False)
        for k, b in self.buttons.items():
            b.setChecked(k == key)
        self.group.setExclusive(True)

    def selected(self):
        return next((k for k, b in self.buttons.items() if b.isChecked()), None)


BADGES = {               # status: background, ink, the strokes of its mark on a 16 x 16 square
    "steady": ("#1B75B0", "white", ((3, 8, 7, 12), (7, 12, 13, 4))),
    "quick": ("#1B75B0", "white", ((3, 8, 7, 12), (7, 12, 13, 4))),
    "running": ("#D3E4EE", "#0A4266", ((5, 3, 12, 8), (12, 8, 5, 13), (5, 13, 5, 3))),
    "diverged": ("#8F2D12", "white", ((4, 4, 12, 12), (12, 4, 4, 12))),
    "failed": ("#8F2D12", "white", ((4, 4, 12, 12), (12, 4, 4, 12))),
    "unreadable": ("#8F2D12", "white", ((4, 4, 12, 12), (12, 4, 4, 12))),
    "not steady": ("#F6D9B8", "#4A2605", ((2, 9, 6, 5), (6, 5, 10, 11), (10, 11, 14, 7))),
    "stopped": ("#E4EAED", "#344A55", ((4, 4, 12, 4), (12, 4, 12, 12), (12, 12, 4, 12), (4, 12, 4, 4))),
}
_PLAIN_BADGE = ("#E4EAED", "#344A55", ((4, 8, 12, 8),))


class Badge(QtWidgets.QWidget):
    """The status of a project: a word on its colour, with a mark."""

    def __init__(self, status, text):
        super().__init__()
        self.status, self.text = status, text
        self.setAccessibleName(text)
        self.setAttribute(QtCore.Qt.WA_TransparentForMouseEvents)
        self._font = QtGui.QFont(self.font())
        self._font.setPixelSize(14)
        self._font.setWeight(QtGui.QFont.DemiBold)
        self.setMinimumWidth(QtGui.QFontMetrics(self._font).horizontalAdvance(text) + 60)

    def paintEvent(self, event):
        ground, ink, strokes = BADGES.get(self.status, _PLAIN_BADGE)
        p = QtGui.QPainter(self)
        p.setRenderHint(QtGui.QPainter.Antialiasing)
        wide = QtGui.QFontMetrics(self._font).horizontalAdvance(self.text) + 42
        box = QtCore.QRectF(12, self.height() / 2 - 14, wide, 28)
        p.setPen(QtCore.Qt.NoPen)
        p.setBrush(QtGui.QColor(ground))
        p.drawRoundedRect(box, 6, 6)
        p.setPen(QtGui.QPen(QtGui.QColor(ink), 2.2, QtCore.Qt.SolidLine, QtCore.Qt.RoundCap))
        for x0, y0, x1, y1 in strokes:
            p.drawLine(QtCore.QPointF(20 + 0.9 * x0, box.top() + 7 + 0.9 * y0),
                       QtCore.QPointF(20 + 0.9 * x1, box.top() + 7 + 0.9 * y1))
        p.setFont(self._font)
        p.drawText(box.adjusted(30, 0, 0, 0), int(QtCore.Qt.AlignVCenter | QtCore.Qt.AlignLeft), self.text)


def header(title, *buttons):
    """The dark bar at the top of a page."""
    out = QtWidgets.QWidget()
    out.setObjectName("header")
    out.setAttribute(QtCore.Qt.WA_StyledBackground)
    brand = label("STEER", "brand", wrap=False)
    line = row(brand, label(title, "body", wrap=False), spacing=24)
    line.addStretch(1)
    for b in buttons:
        line.addWidget(b)
    line.setContentsMargins(32, 14, 32, 14)
    out.setLayout(line)
    out.setMinimumHeight(72)
    return out
