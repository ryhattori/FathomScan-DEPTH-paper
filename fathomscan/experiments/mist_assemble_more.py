"""Time MIST assembling the 473- and 568-nm channels from its own 385-nm global positions (4 Oct 2026),
so MIST's time to a three-channel stitched image can be set beside the others. Fused files deleted."""
import json
import subprocess
import sys
import time
from pathlib import Path

FIJI = Path(r"C:\Users\USER\Downloads\benchmark-tools\fiji\Fiji\fiji-windows-x64.exe")
A = Path(sys.argv[1]).resolve()
M = A / "mist"
res = json.loads((M / "mist_timing.json").read_text())
for ch in ("473", "568"):
    pos = M / f"img-global-positions-ch{ch}.txt"
    pos.write_text((M / "img-global-positions-0.txt").read_text().replace("_ch385.tif", f"_ch{ch}.tif"))
    out = M / f"fused_{ch}"
    out.mkdir(exist_ok=True)
    opts = (f"gridwidth=8 gridheight=21 starttilerow=0 starttilecol=0 imagedir=[{A}] "
            f"filenamepattern=r{{rrr}}_c{{ccc}}_ch{ch}.tif filenamepatterntype=ROWCOL gridorigin=LL "
            f"assemblefrommetadata=true assemblenooverlap=false globalpositionsfile=[{pos}] "
            f"numberingpattern=HORIZONTALCOMBING startrow=0 startcol=0 extentwidth=8 extentheight=21 "
            f"timeslices=0 istimeslicesenabled=false outputpath=[{out}] displaystitching=false "
            f"outputfullimage=true outputmeta=false outputimgpyramid=false blendingmode=LINEAR blendingalpha=1.5 "
            f"compressionmode=UNCOMPRESSED outfileprefix=img- unit=MICROMETER unitx=1.69 unity=1.69 "
            f"programtype=JAVA numcputhreads=6 headless=true loglevel=MANDATORY debuglevel=NONE")
    macro = M / f"mist_assemble_{ch}.ijm"
    macro.write_text(f'setBatchMode(true);\nrun("MIST", "{opts.replace(chr(92), "/")}");\n')
    t = time.perf_counter()
    p = subprocess.run([str(FIJI), "--headless", "-macro", str(macro)], capture_output=True, text=True, timeout=3600)
    wall = time.perf_counter() - t
    files = list(out.glob("*.tif"))
    size = sum(f.stat().st_size for f in files)
    for f in files:
        f.unlink()
    res[f"assemble_{ch}_wall_s"] = wall
    res[f"assemble_{ch}_bytes"] = size
    print(ch, f"{wall:.0f} s wall, {size / 1e9:.2f} GB (deleted)")
res["three_channel_wall_s"] = res["fused_wall_s"] + res["assemble_473_wall_s"] + res["assemble_568_wall_s"]
(M / "mist_timing.json").write_text(json.dumps(res, indent=1))
print("three channels:", round(res["three_channel_wall_s"]), "s wall (Fiji start-up included each run)")
