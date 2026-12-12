import json

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

P = "C:/Users/rhattori/AppData/Local/Temp/claude/s/033502255444/scratchpad/prev/"
AN = "Z:/People/Ryoma/FathomScan-paper-handoff/paper/analysis/"
FS_C, VS_C, CT_C = "#D55E00", "#555555", "#BBBBBB"
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(1, 4, figsize=(13, 3.2), gridspec_kw={"width_ratios": [1, 1.1, 1.4, 1.1]})

# a, time per slide
fs = json.load(open(AN + "tenx_wholeslide_20261201.json"))["scans"]
fs_min = [s["seconds"] / 60 for s in fs]
vs_min = [1697.4 / 60, 1595.6 / 60, 1734.5 / 60, 1221.7 / 60]
x = np.arange(4)
ax[0].bar(x - 0.2, fs_min, 0.4, color=FS_C, label=f"FathomScan ({sum(fs_min):.0f} min)")
ax[0].bar(x + 0.2, vs_min, 0.4, color=VS_C, label=f"VS120 ({sum(vs_min):.0f} min)")
ax[0].set_xticks(x, ["1", "2", "3", "4"])
ax[0].set_xlabel("slide")
ax[0].set_ylabel("time to stitched image (min)")
ax[0].legend(frameon=False, fontsize=7)
ax[0].set_title("a  Time, 10x, 3 channels", loc="left")

# b, sharpness reached
fsr = [r["sharpness_reached"] for r in json.load(open(AN + "tenx_vs120_stacks.json"))["rows"]
       if r["confident"] and r["contrast_brenner"] >= 1.5]
d = json.load(open(P + "vs120_sharp.json"))["rows"]
vsr = [r["sharpness_reached"] for r in d if r["tissue"] >= 0.5 and r["contrast"] >= 1.2 and r["ncc_reg"] >= 0.3
       and r["stack"] != "stack_S4_a"]
for v, c, lab in ((fsr, FS_C, "FathomScan"), (vsr, VS_C, "VS120")):
    v = np.sort(np.minimum(np.array(v) * 100, 110))
    ax[1].plot(v, np.arange(1, v.size + 1) / v.size, color=c,
               label=f"{lab} (n={v.size}; median {np.median(v):.0f}%, >=95% in {np.mean(v >= 95) * 100:.0f}%)")
ax[1].axvline(95, ls="--", color="k", lw=0.6)
ax[1].set_xlabel("sharpness, % of best in own z-stack")
ax[1].set_ylabel("cumulative fraction of fields")
ax[1].legend(frameon=False, fontsize=6.5, loc="upper left")
ax[1].set_title("b  Focus", loc="left")

# c, seam brightness step, VS120 seams vs control lines
segs = []
for S in ("S2", "S3", "S4", "S5"):
    segs += [dict(q, slide=S) for q in json.load(open(P + f"vs120_seams_{S}.json"))["segments"]
             if not (S == "S3" and q["dir"] == "y")]
pos = 0
ticks = []
for k in ("385", "473", "568"):
    for kind, c in (("seam", VS_C), ("control", CT_C)):
        v = np.array([abs(np.expm1(s["step"][k])) * 100 for s in segs if s["kind"] == kind and s["step"][k] is not None])
        ax[2].boxplot(v, positions=[pos], widths=0.6, showfliers=False, patch_artist=True,
                      boxprops={"facecolor": c, "edgecolor": "k", "lw": 0.6}, medianprops={"color": "k"})
        ax[2].text(pos, np.percentile(v, 75) + 0.6, f"{np.median(v):.1f}", ha="center", fontsize=6.5)
        pos += 1
    ticks.append(pos - 1.5)
    pos += 0.6
ax[2].set_xticks(ticks, ["385 nm", "473 nm", "568 nm"])
ax[2].set_ylabel("|brightness step| across line (%)")
ax[2].set_title("c  Seams, brightness (dark: seams; light: midway, no seam)", loc="left", fontsize=7.5)

# d, seam placement against the z-stacks whose controls (no seam) read <= 1.2 um
GOOD = {"stack_S2_b", "stack_S5_b", "stack_S5_c"}
for i, (kind, c) in enumerate((("seam", VS_C), ("control", CT_C))):
    e = np.array([s["place"]["err_um"] for s in segs if s["kind"] == kind and s["place"] and min(s["place"]["ncc"]) >= 0.6
                  and s["place"]["stack"] in GOOD])
    ax[3].boxplot(e, positions=[i], widths=0.6, showfliers=False, patch_artist=True,
                  boxprops={"facecolor": c, "edgecolor": "k", "lw": 0.6}, medianprops={"color": "k"})
    ax[3].text(i, np.percentile(e, 75) + 0.2, f"{np.median(e):.2f} (n={e.size})", ha="center", fontsize=6.5)
ax[3].axhline(0.21, color=FS_C, ls="--", lw=0.8)
ax[3].text(1.45, 0.3, "FathomScan 0.21 (Fig. 5h)", color=FS_C, fontsize=6.5, ha="right")
ax[3].set_xticks([0, 1], ["VS120 seams", "midway\n(method floor)"])
ax[3].set_ylabel("placement error (um)")
ax[3].set_title("d  Seams, placement", loc="left")
plt.tight_layout()
plt.savefig(P + "vs120_summary.png", dpi=150)
print("ok")
