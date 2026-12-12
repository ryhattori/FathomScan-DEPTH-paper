import pickle, sys, glob, os
import numpy as np
from PIL import Image
import depth_registration as D
def main():
    d = sys.argv[1]
    files = sorted(glob.glob(d + "/img/*.png"))
    imgs = {int(os.path.basename(f)[-7:-4]): np.asarray(Image.open(f)) for f in files}
    names = {k: os.path.basename(f) for k, f in zip(sorted(imgs), files)}
    out = D.place_images(imgs, um_per_px=10.135412436724424, series="rules", direction=1, names=names, debug=True, workers=4)
    pickle.dump(out, open(d + "/depth_out.pkl", "wb"))
    print(type(out), list(out.keys()) if isinstance(out, dict) else len(out))
    s0 = out["slices"][0]; print({k: (v if not hasattr(v, "shape") else v.shape) for k, v in s0.items() if k != "pieces"}); print(s0.get("pieces", [])[:1])


if __name__ == '__main__':
    main()
