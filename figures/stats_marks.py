"""P values and significance marks for draft 9's figures, read from analysis/fig_stats.json (analysis/fig_stats.py):
two-sided Wilcoxon signed-rank, paired by unit, Holm within each panel (4 Nov 2026).

Layout rules (4 Nov, after "they look ugly"): brackets 0.22 mm, legs 0.6 mm, the bracket line GAP mm above the highest
thing it spans; asterisks 5.6 pt and other labels 4.4 pt, each centred on its own glyphs (an asterisk sits high in its
em box, so 'middle' alignment would float it); beside a vertical bracket the mark stands upright, not turned."""
from __future__ import annotations

import json
from pathlib import Path

from figlib import DARK, PT

STATS = json.loads((Path(__file__).resolve().parent / "analysis" / "fig_stats.json").read_text())
_SUP = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
GAP, LEG, LW = 1.4, 0.6, 0.22
STAR_PT, TEXT_PT = 5.6, 4.4


def p_text(p: float) -> str:
    """'P = 0.33', 'P = 0.007', 'P = 6 × 10⁻²¹'."""
    if p >= 0.01:
        return f"P = {p:.2g}"
    if p >= 0.001:
        return f"P = {p:.1g}"
    m, e = f"{p:.0e}".split("e")
    return f"P = {m} × 10{str(int(e)).translate(_SUP)}"


def stars(p: float) -> str:
    return ("****" if p < 0.0001 else "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05
            else "n.s.")                     # four stars at most (user, 4 Nov 2026)


def _glyphs(label):
    """(size pt, top and bottom of the visible glyphs above the baseline, in em)."""
    if set(label) == {"*"}:
        return STAR_PT, 0.72, 0.44            # Arial's asterisk sits between these heights
    if label.startswith("P"):
        return TEXT_PT, 0.72, -0.02
    return TEXT_PT, 0.52, 0.0                  # 'n.s.': x-height letters


def mark(f, x, y, label, align="center", above=None, color=DARK):
    """Draw label so its visible glyphs are centred on y (or, with above=y_line, sit 0.35 mm above that line)."""
    size, top, bot = _glyphs(label)
    em = size * PT
    if above is not None:
        base = above - 0.35 + bot * em
    else:
        base = y + (top + bot) / 2 * em
    f.text(x, base, label, size, color, align=align)


def bracket(f, x1, x2, y_top, label, color=DARK, size=None):
    """A bracket from x1 to x2 standing GAP mm above page height y_top (the highest thing it spans), its mark above."""
    y = y_top - GAP
    f.polyline([(x1, y + LEG), (x1, y), (x2, y), (x2, y + LEG)], color, LW)
    if size is None:
        mark(f, (x1 + x2) / 2, None, label, above=y, color=color)
    else:                                       # an explicit size: plain text (e.g. a P value)
        f.text((x1 + x2) / 2, y - 0.45, label, size, color, align="center")


def stacked(f, pairs):
    """Brackets (x1, x2, y_top, label) drawn bottom-up, each clear of the one below it."""
    prev = None
    for x1, x2, top, lab in pairs:
        if prev is not None:
            top = min(top, prev - 2.3)
        bracket(f, x1, x2, top, lab)
        prev = top - GAP


def vbracket(f, x, y1, y2, label, color=DARK, side=-1):
    """A vertical bracket at x joining rows y1 and y2, legs toward side (-1 left, +1 right); its mark turned to run
    along the line (user, 4 Nov), on the other side, 0.35 mm off it, centred between the rows."""
    f.polyline([(x + side * LEG, y1), (x, y1), (x, y2), (x + side * LEG, y2)], color, LW)
    size, top, bot = _glyphs(label)
    em = size * PT
    # turned +90 (reading downward) the glyphs' tops face +x: they span base + bot*em .. base + top*em across the line
    base = x + 0.35 - bot * em if side < 0 else x - 0.35 - top * em
    f.text(base, (y1 + y2) / 2, label, size, color, align="center", rotate=90)


def errbar(f, x, y_lo, y_hi, color=DARK, cap=0.7, width=0.25):
    """A vertical error bar between page heights y_lo and y_hi, with caps."""
    f.line(x, y_lo, x, y_hi, color, width)
    f.line(x - cap / 2, y_lo, x + cap / 2, y_lo, color, width)
    f.line(x - cap / 2, y_hi, x + cap / 2, y_hi, color, width)
