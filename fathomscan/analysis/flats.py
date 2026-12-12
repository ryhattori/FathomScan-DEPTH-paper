import numpy as np, glob, os, json
out = {}
for f in sorted(glob.glob(r"C:\Users\USER\Documents\FathomScan\flat_reference_4x_ch*.npy")):
    a = np.load(f).astype(float); a /= a.max()
    h, w = a.shape
    corners = [a[0, 0], a[0, -1], a[-1, 0], a[-1, -1]]
    ch = os.path.basename(f)[-7:-4]
    out[ch] = dict(shape=[h, w], min=float(a.min()), corner_min=float(min(corners)), corner_max=float(max(corners)))
    print(ch, a.shape, "min %.3f, corners %.3f-%.3f of max" % (a.min(), min(corners), max(corners)))
json.dump(out, open("flats.json", "w"), indent=1)
