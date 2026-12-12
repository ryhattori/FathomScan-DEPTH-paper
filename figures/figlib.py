"""Minimal figure drawing on QPainter, in millimetres.

One drawing function per figure is run twice: onto a QPdfWriter (vector PDF
for submission) and onto a QImage (600 dpi PNG for reading). Sizes follow
Nature's figure guide: 180 mm double-column width, 5-7 pt sans-serif text,
8 pt bold lower-case panel letters.
"""
from __future__ import annotations

import math
import os
from pathlib import Path

os.environ["QT_QPA_PLATFORM"] = "windows"   # real fonts - always: "offscreen" (a replay shell's) has none, every glyph a dot

import numpy as np
from PySide6.QtCore import QMarginsF, QPointF, QRectF, QSizeF, Qt
from PySide6.QtGui import (QBrush, QColor, QFont, QFontMetricsF, QGuiApplication,
                           QImage, QPageLayout, QPageSize, QPainter, QPainterPath,
                           QPdfWriter, QPen, QPolygonF)

APP = QGuiApplication.instance() or QGuiApplication([])
FONT = "Arial"
PT = 25.4 / 72.0            # one typographic point in mm

# Okabe-Ito, safe for colour-blind readers.
BLUE, ORANGE, SKY, GREEN, YELLOW, VERMILLION, PURPLE = (
    "#0072B2", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#D55E00", "#CC79A7")
GREY, DARK, LIGHT = "#8c8c8c", "#222222", "#e8e8e8"
CH = {"385": "#3a7bd5", "473": "#2ca25f", "568": "#d6404e"}

VIRIDIS = ["#440154", "#482777", "#3e4a89", "#31688e", "#26828e",
           "#1f9e89", "#35b779", "#6dcd59", "#b4de2c", "#fde725"]


def colormap(values: np.ndarray, lo: float, hi: float, stops=VIRIDIS) -> np.ndarray:
    """RGB uint8 for values through a piecewise-linear map."""
    rgb = np.array([[int(s[i:i + 2], 16) for i in (1, 3, 5)] for s in stops], float)
    t = np.clip((np.asarray(values, float) - lo) / max(hi - lo, 1e-12), 0, 1) * (len(stops) - 1)
    i = np.minimum(np.floor(t).astype(int), len(stops) - 2)
    f = (t - i)[..., None]
    return (rgb[i] * (1 - f) + rgb[i + 1] * f).astype(np.uint8)


# Draft 10 (13 Nov 2026): no text below 5 pt at the printed size (Nature Methods: 5-7 pt). FIG_MIN_PT=0 for the old sizes.
MIN_PT = float(__import__("os").environ.get("FIG_MIN_PT", "5"))


def _us(s):
    """US spelling for drawn text, with the manuscript's own list (drafts/v12_us.py; case kept)."""
    global _US
    if _US is None:
        import importlib.util
        spec = importlib.util.spec_from_file_location("v12_us", Path(__file__).resolve().parent / "drafts" / "v12_us.py")
        _US = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(_US)
    return _US.PAT.sub(_US._one, str(s))


_US = None


class Fig:
    """A figure being drawn: a painter whose unit is one millimetre."""

    def __init__(self, p: QPainter):
        self.p = p
        p.setRenderHint(QPainter.Antialiasing, True)
        p.setRenderHint(QPainter.TextAntialiasing, True)
        p.setRenderHint(QPainter.SmoothPixmapTransform, True)

    # -------------------------------------------------------------- basics
    def font(self, size_pt=6.0, bold=False, italic=False):
        f = QFont(FONT)
        f.setPointSizeF(size_pt)          # the device is scaled to mm below
        # The font is set at a tiny nominal size and scaled up by the
        # painter; hinting at that size would space the glyphs unevenly.
        f.setHintingPreference(QFont.PreferNoHinting)
        f.setStyleStrategy(QFont.StyleStrategy(QFont.ForceOutline | QFont.PreferAntialias))
        f.setKerning(True)
        f.setBold(bold)
        f.setItalic(italic)
        return f

    def text(self, x, y, s, size=6.0, color=DARK, bold=False, italic=False,
             align="left", valign="baseline", rotate=0.0):
        size = max(size, MIN_PT)
        s = _us(s)                                   # US spelling in every figure (Ryoma, 9 Dec 2026)
        p = self.p
        p.save()
        f = self.font(size, bold, italic)
        # The painter is in mm; a point-sized font would come out 72/25.4
        # times too big, so draw in a local frame scaled to points.
        p.translate(x, y)
        if rotate:
            p.rotate(rotate)
        p.scale(PT, PT)
        # In this frame one unit is one point. Qt sizes a font by the
        # device's DPI and THEN applies the transform, so cancel the DPI.
        dev = p.device()
        f.setPointSizeF(size * 72.0 / dev.logicalDpiY())
        p.setFont(f)
        p.setPen(QColor(color))
        fm = QFontMetricsF(f, dev)
        w = fm.horizontalAdvance(s)
        dx = {"left": 0.0, "center": -w / 2, "right": -w}[align]
        dy = {"baseline": 0.0, "top": fm.ascent(), "middle": (fm.ascent() - fm.descent()) / 2,
              "bottom": -fm.descent()}[valign]
        p.drawText(QPointF(dx, dy), s)
        p.restore()

    def text_width(self, s, size=6.0, bold=False) -> float:
        size = max(size, MIN_PT)
        f = self.font(size, bold)
        dev = self.p.device()
        f.setPointSizeF(size * 72.0 / dev.logicalDpiY())
        return QFontMetricsF(f, dev).horizontalAdvance(s) * PT

    def lines(self, x, y, lines, size=6.0, color=DARK, lead=1.25, **kw):
        size = max(size, MIN_PT)
        for i, s in enumerate(lines):
            self.text(x, y + i * size * PT * lead, s, size, color, **kw)

    def pen(self, color=DARK, width=0.25, dash=None, cap=Qt.RoundCap):
        pen = QPen(QColor(color))
        pen.setWidthF(width)
        pen.setCapStyle(cap)
        pen.setJoinStyle(Qt.RoundJoin)
        if dash:
            pen.setDashPattern(dash)
        return pen

    def line(self, x1, y1, x2, y2, color=DARK, width=0.25, dash=None):
        self.p.setPen(self.pen(color, width, dash))
        self.p.drawLine(QPointF(x1, y1), QPointF(x2, y2))

    def polyline(self, pts, color=DARK, width=0.3, dash=None):
        self.p.setPen(self.pen(color, width, dash))
        self.p.setBrush(Qt.NoBrush)
        self.p.drawPolyline(QPolygonF([QPointF(x, y) for x, y in pts]))

    def rect(self, x, y, w, h, fill=None, stroke=None, width=0.25, radius=0.0, dash=None, alpha=1.0):
        p = self.p
        if fill is None:
            p.setBrush(Qt.NoBrush)
        else:
            c = QColor(fill)
            c.setAlphaF(alpha)
            p.setBrush(QBrush(c))
        p.setPen(self.pen(stroke, width, dash) if stroke else Qt.NoPen)
        if radius:
            p.drawRoundedRect(QRectF(x, y, w, h), radius, radius)
        else:
            p.drawRect(QRectF(x, y, w, h))

    def circle(self, cx, cy, r, fill=None, stroke=None, width=0.25):
        p = self.p
        p.setBrush(QBrush(QColor(fill)) if fill else Qt.NoBrush)
        p.setPen(self.pen(stroke, width) if stroke else Qt.NoPen)
        p.drawEllipse(QPointF(cx, cy), r, r)

    def polygon(self, pts, fill=None, stroke=None, width=0.25, alpha=1.0):
        p = self.p
        if fill:
            c = QColor(fill)
            c.setAlphaF(alpha)
            p.setBrush(QBrush(c))
        else:
            p.setBrush(Qt.NoBrush)
        p.setPen(self.pen(stroke, width) if stroke else Qt.NoPen)
        p.drawPolygon(QPolygonF([QPointF(x, y) for x, y in pts]))

    def arrow(self, x1, y1, x2, y2, color=DARK, width=0.3, head=1.2, dash=None):
        self.line(x1, y1, x2, y2, color, width, dash)
        a = math.atan2(y2 - y1, x2 - x1)
        pts = [(x2, y2),
               (x2 - head * math.cos(a - 0.45), y2 - head * math.sin(a - 0.45)),
               (x2 - head * math.cos(a + 0.45), y2 - head * math.sin(a + 0.45))]
        self.polygon(pts, fill=color)

    def label(self, x, y, s):
        """A panel letter: 8 pt bold lower case, top-left anchored."""
        self.text(x, y, s, 8.0, "#000000", bold=True, valign="top")

    def image(self, x, y, w, h, img):
        """Draw a numpy RGB/grey array or a QImage into the rectangle."""
        if isinstance(img, np.ndarray):
            img = to_qimage(img)
        self.p.drawImage(QRectF(x, y, w, h), img)

    def box(self, x, y, w, h, title, sub=None, fill="#f4f6f9", stroke="#9aa5b4", size=6.0,
            title_color=DARK, radius=1.2, bold=True):
        self.rect(x, y, w, h, fill=fill, stroke=stroke, width=0.25, radius=radius)
        if sub:
            self.text(x + w / 2, y + h / 2 - 0.4, title, size, title_color, bold=bold, align="center")
            self.text(x + w / 2, y + h / 2 + size * PT * 1.05, sub, size - 1.0, "#555555", align="center")
        else:
            self.text(x + w / 2, y + h / 2, title, size, title_color, bold=bold, align="center",
                      valign="middle")

    def scalebar(self, x_right, y, length_mm_on_page, label, color="#ffffff", size=5.5):
        self.rect(x_right - length_mm_on_page, y, length_mm_on_page, 0.6, fill=color)
        self.text(x_right - length_mm_on_page / 2, y - 0.8, label, size, color, bold=True, align="center")

    # --------------------------------------------------------------- axes
    def axes(self, x, y, w, h, xlim, ylim, xticks=(), yticks=(), xlabel="", ylabel="",
             xlog=False, ylog=False, xticklabels=None, yticklabels=None, size=6.0, grid=False,
             frame="L"):
        return Axes(self, x, y, w, h, xlim, ylim, xticks, yticks, xlabel, ylabel, xlog, ylog,
                    xticklabels, yticklabels, size, grid, frame)


class Axes:
    def __init__(self, f: Fig, x, y, w, h, xlim, ylim, xticks, yticks, xlabel, ylabel,
                 xlog, ylog, xticklabels, yticklabels, size, grid, frame):
        self.f, self.x, self.y, self.w, self.h = f, x, y, w, h
        self.xlim, self.ylim, self.xlog, self.ylog = xlim, ylim, xlog, ylog
        tick = 0.9
        if grid:
            for t in yticks:
                f.line(x, self.Y(t), x + w, self.Y(t), LIGHT, 0.2)
        if "L" in frame or frame == "box":
            f.line(x, y, x, y + h, DARK, 0.3)
            f.line(x, y + h, x + w, y + h, DARK, 0.3)
        if frame == "box":
            f.line(x, y, x + w, y, DARK, 0.3)
            f.line(x + w, y, x + w, y + h, DARK, 0.3)
        for i, t in enumerate(xticks):
            X = self.X(t)
            f.line(X, y + h, X, y + h + tick, DARK, 0.3)
            s = xticklabels[i] if xticklabels else fmt(t)
            f.text(X, y + h + tick + 0.5, s, size, DARK, align="center", valign="top")
        for i, t in enumerate(yticks):
            Y = self.Y(t)
            f.line(x - tick, Y, x, Y, DARK, 0.3)
            s = yticklabels[i] if yticklabels else fmt(t)
            f.text(x - tick - 0.6, Y, s, size, DARK, align="right", valign="middle")
        if xlabel:
            f.text(x + w / 2, y + h + tick + 0.6 + size * PT * 1.3, xlabel, size, DARK,
                   align="center", valign="top")
        if ylabel:
            ytw = max([f.text_width(yticklabels[i] if yticklabels else fmt(t), size)
                       for i, t in enumerate(yticks)] or [0])
            f.text(x - tick - 1.4 - ytw, y + h / 2, ylabel, size, DARK, align="center",
                   valign="bottom", rotate=-90)

    def X(self, v):
        a, b = self.xlim
        if self.xlog:
            v, a, b = math.log10(max(v, 1e-12)), math.log10(a), math.log10(b)
        return self.x + (v - a) / (b - a) * self.w

    def Y(self, v):
        a, b = self.ylim
        if self.ylog:
            v, a, b = math.log10(max(v, 1e-12)), math.log10(a), math.log10(b)
        return self.y + self.h - (v - a) / (b - a) * self.h

    def plot(self, xs, ys, color=BLUE, width=0.45, dash=None):
        self.f.polyline([(self.X(a), self.Y(b)) for a, b in zip(xs, ys)], color, width, dash)

    def step_cdf(self, values, color=BLUE, width=0.5, xmax=None):
        v = np.sort(np.asarray(values, float))
        n = len(v)
        pts = [(self.X(self.xlim[0]), self.Y(0))]
        for i, val in enumerate(v):
            val = min(val, xmax) if xmax is not None else val
            pts.append((self.X(val), self.Y(i / n)))
            pts.append((self.X(val), self.Y((i + 1) / n)))
        pts.append((self.X(self.xlim[1]), self.Y(1)))
        self.f.polyline(pts, color, width)

    def scatter(self, xs, ys, color=BLUE, r=0.35, alpha=0.8, stroke=None):
        c = QColor(color)
        c.setAlphaF(alpha)
        p = self.f.p
        p.setBrush(QBrush(c))
        p.setPen(self.f.pen(stroke, 0.15) if stroke else Qt.NoPen)
        for a, b in zip(xs, ys):
            p.drawEllipse(QPointF(self.X(a), self.Y(b)), r, r)

    def hbar(self, y_center, left, right, height, color, alpha=1.0):
        X0, X1 = self.X(left), self.X(right)
        self.f.rect(X0, y_center - height / 2, X1 - X0, height, fill=color, alpha=alpha)

    def vband(self, x0, x1, color, alpha=0.15):
        X0, X1 = self.X(x0), self.X(x1)
        self.f.rect(X0, self.y, X1 - X0, self.h, fill=color, alpha=alpha)

    def hline(self, v, color=GREY, width=0.3, dash=(3, 2)):
        self.f.line(self.x, self.Y(v), self.x + self.w, self.Y(v), color, width, dash)

    def vline(self, v, color=GREY, width=0.3, dash=(3, 2)):
        self.f.line(self.X(v), self.y, self.X(v), self.y + self.h, color, width, dash)


def fmt(v) -> str:
    if isinstance(v, str):
        return v
    if abs(v) >= 1000 and float(v).is_integer():
        return f"{int(v):,}".replace("-", "−")
    return f"{v:g}".replace("-", "−")


def to_qimage(a: np.ndarray) -> QImage:
    a = np.ascontiguousarray(a)
    if a.ndim == 2:
        h, w = a.shape
        return QImage(a.tobytes(), w, h, w, QImage.Format_Grayscale8).copy()
    h, w, _ = a.shape
    return QImage(a.tobytes(), w, h, 3 * w, QImage.Format_RGB888).copy()


def render(draw, w_mm: float, h_mm: float, out_stem: Path, dpi: int = 600) -> None:
    """Draw once to a vector PDF and once to a PNG."""
    out_stem.parent.mkdir(parents=True, exist_ok=True)
    # PDF
    pdf = QPdfWriter(str(out_stem.with_suffix(".pdf")))
    pdf.setResolution(1200)
    pdf.setPageSize(QPageSize(QSizeF(w_mm, h_mm), QPageSize.Millimeter))
    pdf.setPageMargins(QMarginsF(0, 0, 0, 0), QPageLayout.Millimeter)
    p = QPainter(pdf)
    p.scale(1200 / 25.4, 1200 / 25.4)
    draw(Fig(p))
    p.end()
    # PNG
    px_w, px_h = int(round(w_mm / 25.4 * dpi)), int(round(h_mm / 25.4 * dpi))
    img = QImage(px_w, px_h, QImage.Format_RGB32)
    img.setDotsPerMeterX(int(dpi / 0.0254))
    img.setDotsPerMeterY(int(dpi / 0.0254))
    img.fill(QColor("#ffffff"))
    p = QPainter(img)
    p.scale(dpi / 25.4, dpi / 25.4)
    draw(Fig(p))
    p.end()
    img.save(str(out_stem.with_suffix(".png")))
    print(f"  {out_stem.name}: {w_mm:g} x {h_mm:g} mm -> .pdf, .png {px_w} x {px_h}")
