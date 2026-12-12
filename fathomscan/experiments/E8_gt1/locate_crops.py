import sys, json, numpy as np
sys.path.insert(0, r"C:/FathomScan-tmp/main-d7bbc3b")
from fathomscan import atlas as A
from PIL import Image
from scipy.signal import fftconvolve
C = json.load(open(sys.argv[1])); F = 6
own = [f"gt1_s{n:03d}.png" for n in (4, 5, 7, 8, 9, 11, 13, 15, *range(17, 32, 2), 34, 35, 37, 39, 41, 43, 45, 47, *range(49, 64, 2))]
slides = {k: A.load_registration(f"C:/FathomScan-tmp/replay_gt1d7bbc3b/slot{k}/atlas_registration.json")[0] for k in range(1, 5)}
big = {k: np.log1p(np.clip(np.asarray(s.crop_mean("385", 0, s.shape[0], 0, s.shape[1], 1, F), float), 0, None)) for k, s in slides.items()}
def corr(a, b): a = a - a.mean(); b = b - b.mean(); return float((a * b).sum() / np.sqrt((a * a).sum() * (b * b).sum() + 1e-12))
out = {}
for n in own:
    c = C[n]; k = c["slide"]; s = slides[k]; h, w = c["H"], c["W"]; B = big[k]
    png = np.asarray(Image.open(rf"C:/Users/USER/Downloads/GT_gt1_export/{n}")).astype(float)
    rr = np.flatnonzero(~(png == 0).all(1)); cc = np.flatnonzero(~(png == 0).all(0))
    ra, rb, ca, cb = rr[0], rr[-1] + 1, cc[0], cc[-1] + 1
    t = np.log1p(png[ra:rb, ca:cb]); th, tw = t.shape; tz = (t - t.mean()) / t.std()
    num = fftconvolve(B, tz[::-1, ::-1], mode="valid")
    s1 = fftconvolve(B, np.ones((th, tw)), mode="valid"); s2 = fftconvolve(B ** 2, np.ones((th, tw)), mode="valid")
    ncc = num / np.sqrt(np.maximum(s2 - s1 ** 2 / (th * tw), 1e-9))
    i, j = np.unravel_index(np.argmax(ncc), ncc.shape)
    i, j = i - ra, j - ca                                     # the image's own origin, coarse
    best = (-2, 0, 0)
    for dr in range(-F, F + 1):
        for dc in range(-F, F + 1):
            Ra, Ca = i * F + dr, j * F + dc
            if Ra < 0 or Ca < 0: continue
            im = np.asarray(s.crop_mean("385", Ra, min(Ra + h * F, s.shape[0]), Ca, min(Ca + w * F, s.shape[1]), 1, F), float)
            img = np.zeros((h, w)); img[:im.shape[0], :im.shape[1]] = im[:h, :w]
            v = corr(t, np.log1p(np.clip(img, 0, None))[ra:rb, ca:cb])
            if v > best[0]: best = (v, Ra, Ca)
    d = dict(c); d["origin_rc"] = [int(best[1]), int(best[2])]; d["corr_log"] = best[0]
    d["blank"] = [int(ra), int(h - rb), int(ca), int(w - cb)]
    out[n] = d
    print(n, d["origin_rc"], "moved", d["origin_rc"][0] - c["origin_rc"][0], d["origin_rc"][1] - c["origin_rc"][1], round(best[0], 4), d["blank"], flush=True)
json.dump(out, open(sys.argv[2], "w"), indent=1)
