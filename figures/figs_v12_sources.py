"""Draft 12 vector sources (4 Dec 2026): the drawing function behind every draft 10/11 image that figs_v12.py cuts
panels from, so the panels can be drawn as vectors (shifted and clipped) instead of cut from 600-dpi PNGs.
    python figs_v12_sources.py check   -> re-render each source and compare it with its PNG"""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def _v9(key):
    import figs_v9
    return figs_v9.FIGURES[key]


def _fig1():
    import fig1_v10
    return fig1_v10.fig1, 180, fig1_v10.HEIGHT


def _fig5():
    import figs_v10_fig5
    return figs_v10_fig5.fig5, 180, figs_v10_fig5.HEIGHT


def _m6_nospot():
    import ed_v10_routes
    draw, w, h = _v9("EDM6")

    def nospot(f):
        keep = ed_v10_routes.NO_SPOT
        ed_v10_routes.NO_SPOT = True
        try:
            draw(f)
        finally:
            ed_v10_routes.NO_SPOT = keep
    return nospot, w, h


def _v11_ed8():
    import ed_v11_schem
    base, w, h0 = _v9("ED12")
    schem, _w, h1 = ed_v11_schem.ED8_SCHEM

    def ed8(f):
        base(f)
        f.p.save()
        f.p.translate(0, h0)
        schem(f)
        f.p.restore()
    return ed8, w, h0 + h1


# source name (as figs_v12.crop names it) -> (factory, the PNG it must reproduce)
SOURCES = {
    "Fig1.png": (_fig1, "figures/v10/Fig1.png"),
    "v12src/Fig1_latest.png": (_fig1, "figures/v12/src/Fig1_latest.png"),
    "Fig2.png": (lambda: _v9("2"), "figures/v10/Fig2.png"),
    "Fig3.png": (lambda: _v9("3"), "figures/v10/Fig3.png"),
    "Fig4.png": (lambda: _v9("4"), "figures/v10/Fig4.png"),
    "v12src/Fig5_latest.png": (_fig5, "figures/v12/src/Fig5_latest.png"),
    "ExtDataFig1.png": (lambda: _v9("ED1"), "figures/v10/ExtDataFig1.png"),
    "ExtDataFigM2.png": (lambda: _v9("EDM2"), "figures/v10/ExtDataFigM2.png"),
    "ExtDataFigM3.png": (lambda: _v9("EDM3"), "figures/v10/ExtDataFigM3.png"),
    "ExtDataFigM4.png": (lambda: _v9("EDM4"), "figures/v10/ExtDataFigM4.png"),
    "ExtDataFigM7.png": (lambda: _v9("EDM7"), "figures/v10/ExtDataFigM7.png"),
    "v12src/ExtDataFigM6_nospot.png": (_m6_nospot, "figures/v12/src/ExtDataFigM6_nospot.png"),
    "v11/ExtDataFig8.png": (_v11_ed8, "figures/v11/ExtDataFig8.png"),
}
_made: dict = {}


def source(name):
    if name not in _made:
        _made[name] = SOURCES[name][0]()
    return _made[name]


if __name__ == "__main__" and sys.argv[1:2] == ["check"]:
    import numpy as np
    from PIL import Image
    from figlib import render
    tmp = Path("C:/FathomScan-tmp/v12_vector_check")
    only = sys.argv[2:]
    for name, (_fac, png) in SOURCES.items():
        if only and name not in only:
            continue
        draw, w, h = source(name)
        stem = tmp / name.replace("/", "_").replace(".png", "")
        render(draw, w, h, stem)
        a = np.asarray(Image.open(stem.with_suffix(".png")).convert("L"), np.int16)
        b = np.asarray(Image.open(HERE / png).convert("L"), np.int16)
        if a.shape != b.shape:
            print(f"CHECK {name}: size {a.shape} vs {b.shape}", flush=True)
            continue
        d = np.abs(a - b) > 30
        print(f"CHECK {name}: {d.mean() * 100:.4f}% pixels differ", flush=True)
