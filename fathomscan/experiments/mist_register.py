"""MIST on a FathomScan scan's raw tiles (4 October 2026), for Fig. 4d,e.

    python mist_register.py <area dir> [rows=21 cols=8]

MIST (Chalfoun et al., Sci. Rep. 2017; Fiji plugin from the NIST-ISG-MIST update site) is run headless
in Fiji on the 385-nm tiles (r###_c###_ch385.tif), grid origin lower-left (stage row 0 is the bottom of
the image, as in FathomScan's layouts), Java FFT, overlaps and stage repeatability estimated by MIST
itself (its defaults), no fused image (outputfullimage=false): only its global positions file, written to
<area>/mist/, which analysis/seam_methods_same_scan.py scores on the seam-straddling frames. A second run
with the fused image on records MIST's time to a stitched image (deleted afterwards).
"""
import json
import subprocess
import sys
import time
from pathlib import Path

FIJI = Path(r"C:\Users\USER\Downloads\benchmark-tools\fiji\Fiji\fiji-windows-x64.exe")
A = Path(sys.argv[1]).resolve()
OPTS = dict(a.split("=", 1) for a in sys.argv[2:])
ROWS, COLS = int(OPTS.get("rows", 21)), int(OPTS.get("cols", 8))
OUT = A / "mist"
OUT.mkdir(exist_ok=True)


def run(full):
    out = OUT if not full else OUT / "fused"
    out.mkdir(exist_ok=True)
    opts = (f"gridwidth={COLS} gridheight={ROWS} starttilerow=0 starttilecol=0 "
            f"imagedir=[{A}] filenamepattern=r{{rrr}}_c{{ccc}}_ch385.tif filenamepatterntype=ROWCOL "
            f"gridorigin=LL assemblefrommetadata=false assemblenooverlap=false globalpositionsfile=[] "
            f"numberingpattern=HORIZONTALCOMBING startrow=0 startcol=0 extentwidth={COLS} extentheight={ROWS} "
            f"timeslices=0 istimeslicesenabled=false outputpath=[{out}] displaystitching=false "
            f"outputfullimage={'true' if full else 'false'} outputmeta=true outputimgpyramid=false "
            f"blendingmode=LINEAR blendingalpha=1.5 compressionmode=UNCOMPRESSED outfileprefix=img- "
            f"unit=MICROMETER unitx=1.69 unity=1.69 programtype=JAVA numcputhreads=6 loadfftwplan=false "
            f"savefftwplan=false fftwplantype=MEASURE fftwlibraryname=libfftw3 fftwlibraryfilename=libfftw3.dll "
            f"planpath=[] fftwlibrarypath=[] stagerepeatability=0 horizontaloverlap=NaN verticaloverlap=NaN "
            f"numfftpeaks=0 overlapuncertainty=NaN isusedoubleprecision=false isusebioformats=false "
            f"issuppresssubgridwarning=true isenablecudaexceptions=false "
            f"translationrefinementmethod=SINGLE_HILL_CLIMB numtranslationrefinementstartpoints=16 "
            f"headless=true loglevel=MANDATORY debuglevel=NONE")
    macro = OUT / ("mist_fused.ijm" if full else "mist.ijm")
    macro.write_text('setBatchMode(true);\nt0 = getTime();\n'
                     f'run("MIST", "{opts.replace(chr(92), "/")}");\n'
                     'print("MIST_MS " + (getTime() - t0));\n')
    t = time.perf_counter()
    p = subprocess.run([str(FIJI), "--headless", "-macro", str(macro)], capture_output=True, text=True,
                       timeout=7200)
    wall = time.perf_counter() - t
    (OUT / ("mist_fused.log" if full else "mist.log")).write_text(p.stdout + "\n--- stderr ---\n" + p.stderr)
    ms = next((float(line.split()[-1]) for line in p.stdout.splitlines() if "MIST_MS" in line), None)
    return wall, ms


wall, ms = run(False)
pos = next(OUT.glob("*global-positions-0.txt"), None)
res = {"tool": "MIST", "register_wall_s": wall, "register_ms_inside": ms, "positions": str(pos) if pos else None}
print(f"registration: {wall:.0f} s wall, {ms} ms inside Fiji; positions: {pos}")
if OPTS.get("fused") == "1" and pos:
    wall2, ms2 = run(True)
    res.update({"fused_wall_s": wall2, "fused_ms_inside": ms2})
    for f in (OUT / "fused").glob("*.tif"):
        res.setdefault("fused_bytes", 0)
        res["fused_bytes"] += f.stat().st_size
        f.unlink()
    print(f"with the fused image: {wall2:.0f} s wall, {ms2} ms inside Fiji (fused files deleted)")
(OUT / "mist_timing.json").write_text(json.dumps(res, indent=1))
