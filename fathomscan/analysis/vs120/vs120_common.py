"""Shared helpers for the VS120 scoring (runs on gpu10 in vs120-venv)."""
import json
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

WORK = Path(r"C:\Users\gpurunner\vs120_work")
HALF = WORK / "half"


def load(tag, root=HALF):
    info = json.loads((root / f"{tag}.json").read_text())
    dt = np.dtype("<u2" if info["little_endian"] else ">u2")
    shape = (len(info["C"]), info["Z"], info["Y"], info["X"])
    arr = np.memmap(root / f"{tag}.bin", dtype=dt, mode="r", shape=shape)
    return info, arr


def binmean(a, f):
    a = np.asarray(a, np.float32)
    h, w = (a.shape[0] // f) * f, (a.shape[1] // f) * f
    return a[:h, :w].reshape(h // f, f, w // f, f).mean((1, 3))


def metrics(b):
    b = b.astype(np.float32)
    m = float(b.mean()) or 1.0
    gx, gy = ndi.sobel(b, 1), ndi.sobel(b, 0)
    return {"brenner": float(np.mean((b[:, 2:] - b[:, :-2]) ** 2)) / (m * m),
            "normvar": float(b.var()) / m,
            "tenengrad": float(np.mean(gx * gx + gy * gy)) / (m * m),
            "laplacian": float(np.mean(ndi.laplace(b) ** 2)) / (m * m)}


def peak(zs, v):
    v = np.asarray(v, float)
    i = int(np.argmax(v))
    if i == 0 or i == len(v) - 1:
        return float(zs[i]), True
    y0, y1, y2 = v[i - 1], v[i], v[i + 1]
    den = y0 - 2 * y1 + y2
    off = 0.5 * (y0 - y2) / den if den < 0 else 0.0
    return float(zs[i] + off * (zs[i + 1] - zs[i - 1]) / 2.0), False


def ncc_fft(big, small):
    """Normalised cross-correlation of `small` over `big` (valid positions). Returns map."""
    from scipy.signal import fftconvolve
    big = big.astype(np.float64)
    small = small.astype(np.float64)
    small = (small - small.mean()) / (small.std() + 1e-9)
    n = small.size
    num = fftconvolve(big, small[::-1, ::-1], mode="valid")
    ones = np.ones_like(small)
    s1 = fftconvolve(big, ones, mode="valid")
    s2 = fftconvolve(big * big, ones, mode="valid")
    var = np.maximum(s2 - s1 * s1 / n, 1e-9)
    return num / np.sqrt(n * var)
