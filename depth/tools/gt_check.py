"""Load DeepSlice's released ground truth, overlay the expert alignments, and measure agreement.

Reference = the mean of the two expert anchorings. For every other alignment (each operator, DeepSlice's own
published runs) the error of a section is the median / 90th percentile over its tissue pixels of the distance
between where the alignment and the reference put the pixel (um). Writes per-section and summary CSVs and an
overlay gallery per series.

    python tools/gt_check.py --gt F:/.../data/deepslice_gt --atlas F:/.../data/atlas --out F:/.../qc/deepslice_gt
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
from PIL import Image

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from secreg import geometry as G  # noqa: E402
from secreg import quicknii_io as Q  # noqa: E402

# image folder -> (operator file stem, DeepSlice result stem)
SERIES = {"Calb1": ("ISH", "Calb1"), "CamKII": ("CAMKII", "CamKII"), "GLT1a": ("GLTa", "GLT1a"),
          "Myelin": ("Myelin", "Myelin"), "PcP2": ("PCP2", "PcP2"), "Pitx3": ("PITX3", "Pitx3"),
          "bAmyloid": ("DAB", "bAmyloid")}
OPERATORS = ["Expert_1", "Expert_2", "Intermediate_1", "Intermediate_2", "Novice_1", "Novice_2", "Novice_3"]
DS_RUNS = ["AI", "MENS-AI", "MENS-AI-CI"]


def load_grey(path) -> np.ndarray:
    """Grey image; transparent pixels (GLT1a, Myelin... are RGBA with a transparent background) become white,
    the slide's background, instead of whatever colour they happen to store."""
    im = Image.open(path)
    if im.mode in ("RGBA", "LA", "P"):
        im = im.convert("RGBA")
        bg = Image.new("RGBA", im.size, (255, 255, 255, 255))
        im = Image.alpha_composite(bg, im)
    return np.asarray(im.convert("L"))


def tissue_points(img: np.ndarray, step: int = 4) -> np.ndarray:
    """Pixel centres (N, 2) of tissue on a grid: brightfield, tissue darker than the background."""
    from scipy import ndimage as ndi
    from skimage.filters import threshold_otsu
    g = ndi.gaussian_filter(img.astype(float), 2)
    m = g < threshold_otsu(g)
    m = ndi.binary_fill_holes(ndi.binary_opening(m, iterations=2))
    if m.mean() < 0.05:                                   # failed mask: use the whole frame
        m[:] = True
    ys, xs = np.nonzero(m[::step, ::step])
    return np.column_stack([xs * step + 0.5, ys * step + 0.5])


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gt", required=True)
    ap.add_argument("--atlas", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--per-series", type=int, default=6, help="overlays per series in the gallery")
    a = ap.parse_args()
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import pandas as pd
    from skimage.segmentation import find_boundaries

    gt, out = Path(a.gt), Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    ann = np.load(Path(a.atlas) / "annotation_25.npy")
    ops_dir = gt / "Human_Operator_Alignments" / "Operator_Alignments"
    ds_dir = gt / "DeepSlice_Alignments" / "DeepSlice_Alignments"

    rows = []
    for series, (op_stem, ds_stem) in SERIES.items():
        aligns = {op: Q.read_csv(ops_dir / op / f"{op_stem}.csv") for op in OPERATORS}
        for run in DS_RUNS:
            p = ds_dir / run / f"{ds_stem}.csv"
            if p.exists():
                aligns["DeepSlice_" + run] = Q.read_csv(p)
        imgs = sorted(p for p in (gt / series).rglob("*") if p.suffix.lower() in (".png", ".jpg", ".jpeg"))
        gal = []
        for k, ip in enumerate(imgs):
            stem = ip.stem
            if stem not in aligns["Expert_1"] or stem not in aligns["Expert_2"]:
                print(f"{series}: {stem} has no expert alignment", flush=True)
                continue
            img = load_grey(ip)
            h, w = img.shape
            ref = (aligns["Expert_1"][stem] + aligns["Expert_2"][stem]) / 2
            xy = tissue_points(img)
            row = {"series": series, "image": stem, "width": w, "height": h, **G.plane_angles(ref)}
            for name, al in aligns.items():
                if stem in al:
                    e = G.point_errors_um(al[stem], ref, w, h, xy)
                    row[name + "_med"] = float(np.median(e))
                    row[name + "_p90"] = float(np.percentile(e, 90))
                    row[name + "_dAP"] = G.plane_angles(al[stem])["ap_um"] - row["ap_um"]
            e12 = G.point_errors_um(aligns["Expert_1"][stem], aligns["Expert_2"][stem], w, h, xy)
            row["expert1_vs_expert2_med"] = float(np.median(e12))
            rows.append(row)
            if k % max(1, len(imgs) // a.per_series) == 0 and len(gal) < a.per_series:
                s = max(1, max(h, w) // 600)
                sm = img[::s, ::s]
                lab = G.slice_volume(ann, 25.0, ref, sm.shape[1], sm.shape[0], order=0)
                gal.append((sm, find_boundaries(lab, mode="inner"), stem, row["ap_um"]))
        if gal:
            fig, axs = plt.subplots(1, len(gal), figsize=(3.3 * len(gal), 3))
            for ax, (sm, bnd, stem, apu) in zip(np.atleast_1d(axs), gal):
                rgb = np.dstack([sm] * 3).astype(np.uint8)
                rgb[bnd] = [255, 0, 0]
                ax.imshow(rgb)
                ax.set_title(f"{stem[-22:]}\nAP {apu:.0f} um", fontsize=7)
                ax.axis("off")
            fig.suptitle(f"{series}: mean of the two experts' alignments", fontsize=9)
            fig.tight_layout()
            fig.savefig(out / f"overlay_{series}.png", dpi=100)
            plt.close(fig)
        print(f"{series}: {len(imgs)} images", flush=True)

    df = pd.DataFrame(rows)
    df.to_csv(out / "per_section.csv", index=False)
    names = [c[:-4] for c in df.columns if c.endswith("_med")]
    summ = pd.DataFrame({n: {"median_um": df[n + "_med"].median(), "mean_of_section_medians_um": df[n + "_med"].mean(),
                             "p90_of_section_p90s_um": df[n + "_p90"].quantile(0.9) if n + "_p90" in df else np.nan,
                             "median_abs_dAP_um": df[n + "_dAP"].abs().median() if n + "_dAP" in df else np.nan}
                         for n in names}).T
    summ.to_csv(out / "summary.csv")
    print("error vs the experts' mean (um), all 7 series pooled:")
    print(summ.round(1).to_string())
    print("per series, median of section medians (um):")
    print(df.groupby("series")[[n + "_med" for n in names]].median().round(0).T.to_string())


if __name__ == "__main__":
    main()
