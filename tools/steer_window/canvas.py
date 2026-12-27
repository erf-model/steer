"""The map of the site: the ground, the area, the wind and the result, painted from numpy arrays."""
import math

import numpy as np
from PySide6 import QtCore, QtGui, QtWidgets

from . import theme

VIEW_PER_AREA = 1.45                    # the map's height over the area's length
CONTOURS = 12
STEPS = (1, 2, 5, 10, 20, 25, 50, 100, 200, 250, 500, 1000)      # m between contours
ARROWS = 6                              # along the longer side
KEY_STEP = 0.05                         # of the area's size that way, per press of an arrow key
MOST_CONTOURS = 100
MOST_TREES = 4000


def contour_step(relief):
    """The step (m) that gives at most CONTOURS lines over a relief."""
    return next((s for s in STEPS if relief / s <= CONTOURS), STEPS[-1])


def contour_segments(x, y, z, level):
    """The segments (n, 4: x0, y0, x1, y1) of the line z = level on the grid z[j, i], each cell cut in two triangles
    in which z is linear. A triangle with a value that is not finite has none."""
    gx, gy = np.meshgrid(x, y)
    a, b, c, d = (slice(None, -1), slice(None, -1)), (slice(None, -1), slice(1, None)), (slice(1, None), slice(1, None)), \
        (slice(1, None), slice(None, -1))
    out = []
    for corners in ((a, b, c), (a, c, d)):
        px, py, pz = (np.stack([g[k].ravel() for k in corners]) for g in (gx, gy, z))
        above = pz >= level
        some = np.all(np.isfinite(pz), axis=0) & (above.any(axis=0) != above.all(axis=0))
        px, py, pz, above = px[:, some], py[:, some], pz[:, some], above[:, some]
        if px.shape[1] == 0:
            continue
        # the corner alone on its side of the level; the line crosses the two edges that leave it
        lone = np.where(above.sum(axis=0) == 1, above.argmax(axis=0), (~above).argmax(axis=0))
        n = np.arange(lone.size)
        ends = []
        for other in ((lone + 1) % 3, (lone + 2) % 3):
            t = (level - pz[lone, n]) / (pz[other, n] - pz[lone, n])
            ends += [px[lone, n] + t * (px[other, n] - px[lone, n]), py[lone, n] + t * (py[other, n] - py[lone, n])]
        out.append(np.stack(ends, axis=1))
    return np.concatenate(out) if out else np.empty((0, 4))


def classes(value, low, high):
    """0 .. len(SCALE) - 1 of each value: equal parts of [low, high]."""
    n = len(theme.SCALE)
    if not high > low:
        return np.zeros(np.shape(value), dtype=int)
    with np.errstate(invalid="ignore"):
        part = np.nan_to_num((np.asarray(value) - low) / (high - low), nan=0.0)
    return np.clip((part * n).astype(int), 0, n - 1)


def _rgb(name):
    c = QtGui.QColor(name)
    return c.red(), c.green(), c.blue()


class SiteMap(QtWidgets.QWidget):
    """x east and y north of the site, in m. ``picked(x, y)`` when a point of the area is chosen, with the mouse or, once
    the map has the focus, the arrow keys."""

    picked = QtCore.Signal(float, float)

    def __init__(self):
        super().__init__()
        self.setMinimumSize(360, 300)
        self.setSizePolicy(QtWidgets.QSizePolicy.Expanding, QtWidgets.QSizePolicy.Expanding)
        self.setAccessibleName("Map of the site with the chosen area outlined")
        self.size_m, self.ground, self.trees = (4000.0, 4000.0), None, None     # along x and y
        self.wind = None                 # degrees the wind comes from, clockwise from the map's up, or None
        self.turn = 0.0                  # degrees: the map's up from true north
        self.field = None                # (x, y, value (nx, ny), u, v, low, high)
        self.point = None
        self.message = ""
        self._base = None                # the ground as drawn, for one size

    def sizeHint(self):
        return QtCore.QSize(800, 640)

    def set_size(self, x_m, y_m):
        if (x_m, y_m) != self.size_m:
            self.size_m, self._base = (x_m, y_m), None
            self.update()

    def set_ground(self, ground, trees=None):
        """A prepare.Ground, and the points (x, y) that hold trees."""
        self.ground, self.trees, self._base = ground, trees, None
        self.update()

    def set_message(self, text):
        self.message = text
        self.update()

    def set_wind(self, degrees, turn=0.0):
        """The wind to show (degrees from true north, or None) and the bearing of the map's up from true north."""
        self.turn = turn
        self.wind = None if degrees is None else degrees - turn
        self.update()

    def set_field(self, field):
        self.field = field
        self.setCursor(QtCore.Qt.CrossCursor if field is not None else QtCore.Qt.ArrowCursor)
        self.setFocusPolicy(QtCore.Qt.StrongFocus if field is not None else QtCore.Qt.NoFocus)
        if field is None:
            self.point = None
        self.update()

    def set_point(self, x, y):
        self.point = (x, y)
        self.update()

    # ---- the two frames
    def _scale(self):
        """Pixels per m."""
        return min(self.height() / (VIEW_PER_AREA * self.size_m[1]), self.width() / (1.05 * 1.12 * self.size_m[0]))

    def to_pixels(self, x, y):
        s = self._scale()
        return 0.5 * self.width() + s * x, 0.5 * self.height() - s * y

    def to_metres(self, px, py):
        s = self._scale()
        return (px - 0.5 * self.width()) / s, (0.5 * self.height() - py) / s

    # ---- painting
    def _draw_ground(self):
        """The ground's shade and its contour lines, kept until the size or the ground changes."""
        ratio = self.devicePixelRatioF()
        image = QtGui.QPixmap(self.size() * ratio)
        image.setDevicePixelRatio(ratio)
        image.fill(QtGui.QColor("#DCE6DF"))
        g = self.ground
        if g is None:
            return image
        p = QtGui.QPainter(image)
        p.setRenderHints(QtGui.QPainter.Antialiasing | QtGui.QPainter.SmoothPixmapTransform)
        zy, zx = np.gradient(g.z, g.y, g.x)
        light = np.clip((1.0 + 0.7 * zx - 0.7 * zy) / np.sqrt(1.0 + zx ** 2 + zy ** 2) / 1.41, 0.0, 1.0)     # from the NW
        known = np.isfinite(light)
        shade = 0.72 + 0.4 * np.where(known, light, 0.0)
        rgb = np.empty(g.z.shape + (3,), dtype=np.uint8)
        for n, (c, page) in enumerate(zip(_rgb("#DCE6DF"), _rgb(theme.PAGE))):
            rgb[:, :, n] = np.where(known, np.clip(c * shade, 0, 255), page).astype(np.uint8)
        p.drawImage(self._cells(g.x, g.y), _image(rgb))
        z = g.z[np.isfinite(g.z)]
        if z.size:
            step = max(contour_step(float(z.max() - z.min())), float(z.max() - z.min()) / MOST_CONTOURS)
            for n in range(int(math.floor(z.min() / step)) + 1, int(math.floor(z.max() / step)) + 1):
                p.setPen(QtGui.QPen(QtGui.QColor("#7F9A8B"), 1.6 if n % 5 == 0 else 0.8))
                s = contour_segments(g.x, g.y, g.z, n * step)
                x0, y0 = self.to_pixels(s[:, 0], s[:, 1])
                x1, y1 = self.to_pixels(s[:, 2], s[:, 3])
                p.drawLines([QtCore.QLineF(*v) for v in np.stack([x0, y0, x1, y1], axis=1).tolist()])
        if self.trees is not None and len(self.trees[0]):
            every = max(1, len(self.trees[0]) // MOST_TREES)
            p.setPen(QtCore.Qt.NoPen)
            p.setBrush(QtGui.QColor(63, 107, 87, 150))
            for x, y in zip(self.trees[0][::every], self.trees[1][::every]):
                p.drawEllipse(QtCore.QPointF(*self.to_pixels(x, y)), 2.5, 2.5)
        p.end()
        return image

    def _cells(self, x, y):
        """The rectangle of the cells centred at x, y."""
        hx, hy = 0.5 * (x[1] - x[0]), 0.5 * (y[1] - y[0])
        west, north = self.to_pixels(x[0] - hx, y[-1] + hy)
        east, south = self.to_pixels(x[-1] + hx, y[0] - hy)
        return QtCore.QRectF(west, north, east - west, south - north)

    def paintEvent(self, event):
        p = QtGui.QPainter(self)
        p.setRenderHint(QtGui.QPainter.Antialiasing)
        clip = QtGui.QPainterPath()
        clip.addRoundedRect(QtCore.QRectF(self.rect()), 8, 8)
        p.setClipPath(clip)
        key = (self.size(), self.devicePixelRatioF())
        if self._base is None or self._base[0] != key:
            self._base = (key, self._draw_ground())
        p.drawPixmap(0, 0, self._base[1])
        hx, hy = (0.5 * size for size in self.size_m)
        west, north = self.to_pixels(-hx, hy)
        east, south = self.to_pixels(hx, -hy)
        area = QtCore.QRectF(west, north, east - west, south - north)
        if self.field is not None:
            self._draw_field(p, area)
        outside = QtGui.QPainterPath()
        outside.setFillRule(QtCore.Qt.OddEvenFill)
        outside.addRect(QtCore.QRectF(self.rect()))
        outside.addRect(area)
        p.fillPath(outside, QtGui.QColor(237, 241, 243, 158))
        p.setPen(QtGui.QPen(QtGui.QColor(theme.INK), 3))
        p.setBrush(QtCore.Qt.NoBrush)
        p.drawRect(area)
        if self.wind is not None:
            self._draw_wind(p, area)
        if self.point is not None:
            self._draw_point(p)
        self._draw_marks(p, area)

    def _draw_field(self, p, area):
        x, y, value, u, v, low, high = self.field
        colours = np.array([_rgb(c) for c in theme.SCALE], dtype=np.uint8)
        # interpolated four times finer before the classes, so that their edges run through the cells
        fx, fy = np.linspace(x[0], x[-1], 4 * len(x) - 3), np.linspace(y[0], y[-1], 4 * len(y) - 3)
        fine = np.array([np.interp(fx, x, value[:, j]) for j in range(len(y))])
        fine = np.array([np.interp(fy, y, fine[:, i]) for i in range(len(fx))]).T
        p.save()
        p.setClipRect(area)
        rgb = colours[classes(fine, low, high)]
        rgb[~np.isfinite(fine)] = _rgb("#C9D2D6")
        p.drawImage(self._cells(fx, fy), _image(rgb))
        p.setPen(QtGui.QPen(QtGui.QColor(theme.INK), 1.8, QtCore.Qt.SolidLine, QtCore.Qt.RoundCap))
        size = max(area.width(), area.height()) / 34.0
        counts = [max(1, int(round(ARROWS * side / max(self.size_m)))) for side in self.size_m]
        for i in range(counts[0]):
            for j in range(counts[1]):
                mx, my = (((n + 0.5) / count - 0.5) * side for n, count, side in zip((i, j), counts, self.size_m))
                a, b = int(np.abs(x - mx).argmin()), int(np.abs(y - my).argmin())
                if math.hypot(u[a, b], v[a, b]) > 0.0:
                    p.save()
                    p.translate(*self.to_pixels(mx, my))
                    p.rotate(math.degrees(math.atan2(u[a, b], v[a, b])))       # up is north; clockwise
                    _arrow(p, size)
                    p.restore()
        p.restore()

    def _draw_wind(self, p, area):
        """Three arrows on the side the wind comes from, blowing at the area."""
        p.save()
        long = math.sqrt(area.width() * area.height())          # smaller beside a narrow area, so that they stay in view
        p.translate(area.center())
        p.rotate(self.wind + 180.0)
        p.setPen(QtGui.QPen(QtGui.QColor(theme.ACCENT), max(3.0, long / 70.0), QtCore.Qt.SolidLine,
                            QtCore.Qt.RoundCap, QtCore.Qt.RoundJoin))
        size = long / 14.0
        turn = math.radians(self.wind)              # clear of the area, whose corner is farther out than its side
        reach = 0.5 * (area.width() * abs(math.sin(turn)) + area.height() * abs(math.cos(turn)))
        for side in (-0.16, 0.0, 0.16):
            p.save()
            p.translate(side * long, reach + 1.15 * size)
            _arrow(p, size)
            p.restore()
        p.restore()

    def _draw_point(self, p):
        at = QtCore.QPointF(*self.to_pixels(*self.point))
        p.setPen(QtGui.QPen(QtGui.QColor("white"), 5))
        p.drawEllipse(at, 8, 8)
        p.setPen(QtGui.QPen(QtGui.QColor(theme.INK), 2.5))
        p.drawEllipse(at, 8, 8)

    def _draw_marks(self, p, area):
        font = QtGui.QFont(self.font())
        font.setPixelSize(17)
        font.setWeight(QtGui.QFont.DemiBold)
        p.setFont(font)
        p.setPen(QtGui.QColor(theme.INK))
        middle = area.center()
        below = QtCore.QRectF(middle.x() - 60, area.bottom() + 4, 120, 28)
        p.drawText(below, int(QtCore.Qt.AlignCenter), "%g km" % (self.size_m[0] / 1000.0))
        if self.size_m[0] != self.size_m[1]:                  # a square needs its size once
            p.save()
            p.translate(area.right() + 18, middle.y())
            p.rotate(-90.0)
            p.drawText(QtCore.QRectF(-60, -14, 120, 28), int(QtCore.Qt.AlignCenter), "%g km" % (self.size_m[1] / 1000.0))
            p.restore()
        x = self.width() - 34.0
        p.drawText(QtCore.QRectF(x - 20, 60, 40, 24), int(QtCore.Qt.AlignCenter), "N")
        p.setPen(QtGui.QPen(QtGui.QColor(theme.INK), 2.5, QtCore.Qt.SolidLine, QtCore.Qt.RoundCap))
        p.translate(x, 40)
        p.rotate(-self.turn)                            # true north
        _arrow(p, 18)
        p.resetTransform()
        if self.message:
            wide = max(area.width() - 40.0, min(280.0, self.width() - 40.0))        # a narrow area leaves no room inside it
            box = QtCore.QRectF(middle.x() - 0.5 * wide, middle.y() - 40, wide, 80)
            p.setPen(QtCore.Qt.NoPen)
            p.setBrush(QtGui.QColor(255, 255, 255, 225))
            p.drawRoundedRect(box, 6, 6)
            font.setPixelSize(15)
            p.setFont(font)
            p.setPen(QtGui.QColor(theme.INK))
            p.drawText(box.adjusted(12, 6, -12, -6), int(QtCore.Qt.AlignCenter | QtCore.Qt.TextWordWrap), self.message)

    # ---- choosing a point
    def _pick(self, x, y):
        if self.field is not None and abs(x) <= 0.5 * self.size_m[0] and abs(y) <= 0.5 * self.size_m[1]:
            self.picked.emit(x, y)
            return True
        return False

    def mousePressEvent(self, event):
        if event.button() == QtCore.Qt.LeftButton:
            self._pick(*self.to_metres(event.position().x(), event.position().y()))

    def keyPressEvent(self, event):
        move = {QtCore.Qt.Key_Left: (-1, 0), QtCore.Qt.Key_Right: (1, 0), QtCore.Qt.Key_Up: (0, 1),
                QtCore.Qt.Key_Down: (0, -1)}.get(event.key())
        if move is None or self.field is None:
            super().keyPressEvent(event)
            return
        x, y = self.point or (0.0, 0.0)
        if self.point is not None:
            x, y = x + move[0] * KEY_STEP * self.size_m[0], y + move[1] * KEY_STEP * self.size_m[1]
        self._pick(x, y)


def _arrow(p, size):
    """An arrow of half-length ``size`` that points up, around the painter's origin."""
    head = 0.42 * size
    p.drawLine(QtCore.QPointF(0, size), QtCore.QPointF(0, -size))
    p.drawLine(QtCore.QPointF(0, -size), QtCore.QPointF(-head, -size + head))
    p.drawLine(QtCore.QPointF(0, -size), QtCore.QPointF(head, -size + head))


def _image(rgb):
    """A QImage of rgb[j, i] whose rows go south to north."""
    data = np.ascontiguousarray(rgb[::-1])
    return QtGui.QImage(data.data, data.shape[1], data.shape[0], 3 * data.shape[1], QtGui.QImage.Format_RGB888).copy()


def picture(site_map, base_font, caption, low, high_text, summary):
    """The map with its title, scale and the settings under it, twice the size on the screen."""
    wide, high, foot, ratio = site_map.width(), site_map.height(), 92, 2
    image = QtGui.QImage(ratio * wide, ratio * (high + foot), QtGui.QImage.Format_RGB32)
    image.setDevicePixelRatio(ratio)
    image.fill(QtGui.QColor("white"))
    p = QtGui.QPainter(image)
    site_map.render(p, QtCore.QPoint(0, 0))
    font = QtGui.QFont(base_font)
    font.setPixelSize(14)
    p.setFont(font)
    p.setPen(QtGui.QColor(theme.INK))
    flags = int(QtCore.Qt.AlignLeft | QtCore.Qt.TextWordWrap)
    p.drawText(QtCore.QRect(12, high + 8, wide - 430, 20), flags, caption)
    p.drawText(QtCore.QRect(12, high + 32, wide - 24, 58), flags, summary)
    x = wide - 400
    p.drawText(QtCore.QRect(x, high + 8, 80, 20), int(QtCore.Qt.AlignRight), low)
    for n, colour in enumerate(theme.SCALE):
        p.fillRect(x + 88 + 24 * n, high + 11, 24, 14, QtGui.QColor(colour))
    p.drawText(QtCore.QRect(x + 88 + 24 * len(theme.SCALE) + 8, high + 8, 140, 20), flags, high_text)
    p.end()
    return image
