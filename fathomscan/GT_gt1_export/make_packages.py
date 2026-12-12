"""One package per GT maker: their row of the GT set (gt1_subset_sheet.png), QuickNII, the 2D tool and instructions.

    python make_packages.py

Writes ..\\GT_packages\\GT_gt1_<Name>\\ and GT_gt1_<Name>.zip for each maker:
  START_HERE.html                 step-by-step instructions (QuickNII, then gt_tool.html)
  software\\QuickNII-ABAMouse-v3-2017\\   QuickNII, unzipped (run QuickNII.exe)
  rgb\\gt1_sNNN.png               the maker's sections (24-bit RGB, 10.14 um/px)
  rgb\\gt1_<Name>_start.xml/.json  QuickNII series with each section's DeepSlice start
  pieces_views\\gt1_sNNN_pieces_view.png   the numbered pieces (for "pieces not placed")
  gt_tool.html, gt_tool\\          the 2D tool and its data (atlas, ontology, the maker's pieces/owner maps, package.json)
  docs\\your_sections.png          the maker's sections at a glance
"""

import json
import shutil
import zipfile
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "GT_packages"
QUICKNII_ZIP = HERE.parent / "QuickNII-ABAMouse-v3-2017.zip"
K = "ox oy oz ux uy uz vx vy vz".split()

# The GT set (32 sections, bulbs to posterior brain): one row of gt1_subset_sheet.png per maker (every 2nd section;
# s001/s003 bulb-only, not by hand; s034 for the out-of-focus s033), plus s004 and s008 for ExpertC (user, 3 Dec).
# Blocks, not interleaved (user, 4 Dec): neighbouring sections help each maker keep AP and the angles consistent.
MAKERS = [
    ("ExpertC", [4, 5, 7, 8, 9, 11, 13, 15]),
    ("ExpertA", [17, 19, 21, 23, 25, 27, 29, 31]),
    ("ExpertD", [34, 35, 37, 39, 41, 43, 45, 47]),
    ("ExpertB", [49, 51, 53, 55, 57, 59, 61, 63]),
]
# Agreement between makers (user, 4 Dec): each maker also registers the 3rd and 6th section of the next maker's block
# (ExpertB: of ExpertC's), 8 sections done twice, spread over all four regions. The second copy starts from its own,
# independent jitter, so a shared start cannot inflate the agreement. The block owner's placement is the GT.
OVERLAP = {name: MAKERS[(i + 1) % len(MAKERS)][1][2::3][:2] for i, (name, _b) in enumerate(MAKERS)}

# landmarks by region (first and last section of each region, in series numbers; one region per maker's block)
REGIONS = [
    ("Olfactory bulbs and frontal pole", 4, 15, [
        "<b>AP:</b> the size and outline of the frontal cortex, the olfactory tissue below it, and where the white "
        "matter of the forceps minor first shows. Few sharp landmarks here, so take extra care with the outline.",
        "<b>Left–right angle:</b> the two hemispheres should match in size and shape at the same level. If one side "
        "looks further back (larger, or with white matter already showing) than the other, change the left–right angle, "
        "not the position.",
        "<b>Up–down angle:</b> compare the dorsal cortex with the ventral (orbital/olfactory) part. If the top looks "
        "further back than the bottom, or the reverse, change the up–down angle."]),
    ("Striatum, septum and lateral ventricles", 17, 31, [
        "<b>AP:</b> the genu of the corpus callosum (where its two sides first join across the midline), the shape of "
        "the lateral ventricles, and the anterior commissure.",
        "<b>Left–right angle:</b> compare the ventricles, the striatum and the anterior commissure on the left and "
        "right. If one side is ahead of the other, change the left–right angle.",
        "<b>Up–down angle:</b> compare a dorsal landmark with a ventral one, for example the corpus callosum with the "
        "anterior commissure. If they don't belong to the same atlas level, change the up–down angle."]),
    ("Anterior commissure crossing to the front of the hippocampus", 34, 47, [
        "<b>AP:</b> the crossing (decussation) of the anterior commissure at the midline, the fornix, and the first "
        "appearance of the dorsal hippocampus.",
        "<b>Left–right angle:</b> the hippocampus and the ventricles should appear at the same level on both sides. If "
        "the hippocampus shows on one side earlier than on the other, change the left–right angle.",
        "<b>Up–down angle:</b> compare the corpus callosum (dorsal) with the anterior commissure or the optic tract "
        "(ventral). If they don't belong to the same atlas level, change the up–down angle."]),
    ("Hippocampus and thalamus, to the posterior brain", 49, 63, [
        "<b>AP:</b> the shape of the dorsal hippocampus, the thalamic nuclei and the optic tract.",
        "<b>Left–right angle:</b> compare the hippocampus on the left and right: the same shape and size means the "
        "left–right angle is right.",
        "<b>Up–down angle:</b> compare the dorsal hippocampus with ventral structures (ventral hippocampus, "
        "hypothalamus, cerebral peduncle). If the top and bottom don't belong to the same atlas level, change the "
        "up–down angle."]),
]

# what to know about particular sections
SECTION_NOTES = {
    4: "s004 lies in separate pieces: both olfactory bulbs plus two caps of frontal cortex above them.",
    5: "s005: the two hemispheres lie apart.",
    7: "s007: the two hemispheres lie apart.",
    8: "s008: the two hemispheres lie apart.",
    17: "s017 shows a small second piece at the image edge; if it belongs to a neighbouring section, write its number "
        "under \"Pieces not placed\".",
    31: "s031 shows a small second piece at the image edge; if it belongs to a neighbouring section, write its number "
        "under \"Pieces not placed\".",
    59: "s059 is torn into three pieces: right side, left side and the middle (thalamus/midbrain).",
}
PIECES_RULE = ("In the 2D tool each separate piece gets its own move; place each piece's atlas on that piece. All pieces "
               "of one section still come from one cut, so set the QuickNII plane for the section as a whole.")


def slide_label(n):
    import csv
    for r in csv.DictReader((HERE / "sections.tsv").open(encoding="utf-8"), delimiter="\t"):
        if r["file"] == f"gt1_s{n:03d}.png":
            return f"{r['slide']} {r['section'].replace('section ', '#')}"
    return ""


# The starting guess: DeepSlice's prediction, jittered per section so that no setting can simply be accepted (user,
# 4 Dec). Standard deviations, each draw capped at 2 SD; the offsets recorded beside the packages (not packaged).
JITTER = {"ap_um": 150.0, "ml_angle_deg": 2.0, "dv_angle_deg": 2.0, "shift_x_um": 150.0, "shift_y_um": 150.0,
          "rot_deg": 2.0, "scale_w_pct": 4.0, "scale_h_pct": 4.0}
SEED = 20261204
VOX_UM = 25.0
JITTER_LOG = {}


def _rot(axis, deg):
    a = np.asarray(axis, float) / np.linalg.norm(axis)
    t = np.radians(deg)
    K_ = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
    return np.eye(3) + np.sin(t) * K_ + (1 - np.cos(t)) * K_ @ K_


def jitter(anchoring, rng):
    """QuickNII anchoring (voxels: x = ML, y = 527 - AP, z = 319 - DV) moved about the section's centre."""
    a = np.asarray(anchoring, float)
    o, u, v = a[0:3], a[3:6], a[6:9]
    c = o + u / 2 + v / 2
    d = {k: float(np.clip(rng.normal(0, sd), -2 * sd, 2 * sd)) for k, sd in JITTER.items()}
    u = u * (1 + d["scale_w_pct"] / 100)
    v = v * (1 + d["scale_h_pct"] / 100)
    R = _rot(np.cross(u, v), d["rot_deg"])                       # in the plane
    R = _rot([0, 0, 1], d["ml_angle_deg"]) @ R                  # left-right cutting angle (about the DV axis)
    R = _rot([1, 0, 0], d["dv_angle_deg"]) @ R                  # up-down cutting angle (about the ML axis)
    u, v = R @ u, R @ v
    c = c + u / np.linalg.norm(u) * d["shift_x_um"] / VOX_UM + v / np.linalg.norm(v) * d["shift_y_um"] / VOX_UM
    c[1] += d["ap_um"] / VOX_UM
    return list(map(float, np.concatenate([c - u / 2 - v / 2, u, v]))), d


def series_files(name, nums, dst):
    # DeepSlice's run on all 64 (the same anchorings as gt1_subset_start for the subset; also covers s004 / s008)
    full = json.loads((HERE / "rgb" / "gt1_subset_start.json").read_text(encoding="utf-8"))
    ds = {s["filename"]: s for s in json.loads((HERE / "deepslice_all64.json").read_text(encoding="utf-8"))["slices"]}
    sl = [{k: ds[f"gt1_s{n:03d}.png"][k] for k in ("filename", "nr", "width", "height", "anchoring")} | {"markers": []}
          for n in nums]
    assert len(sl) == len(nums), (name, len(sl))
    for x in sl:                                                # one stream per section: same jitter whoever gets it
        second = x["nr"] in OVERLAP[name]                         # the overlap copy: its own jitter
        rng = np.random.default_rng([SEED, x["nr"], 1] if second else [SEED, x["nr"]])
        x["anchoring"], d = jitter(x["anchoring"], rng)
        JITTER_LOG.setdefault(x["filename"], {})[name] = dict(d, role="second (agreement)" if second else "owner")
    out = dict(full, name=f"gt1_{name}_start", slices=sl)
    (dst / f"gt1_{name}_start.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    nrs = [s["nr"] for s in sl]
    lines = ['<?xml version="1.0" encoding="UTF-8"?>', f'<series name="gt1_{name}_start" first="{min(nrs)}" last="{max(nrs)}">']
    for s in sl:
        anc = "&amp;".join(f"{k}={x}" for k, x in zip(K, s["anchoring"]))
        lines.append(f'<slice filename="{s["filename"]}" nr="{s["nr"]}" width="{s["width"]}" height="{s["height"]}" anchoring="{anc}"/>')
    (dst / f"gt1_{name}_start.xml").write_text("\r\n".join(lines + ["</series>"]) + "\r\n", encoding="utf-8")


def strip(nums, path):
    tiles = []
    for n in nums:
        im = Image.open(HERE / f"gt1_s{n:03d}.png").convert("RGB")
        im.thumbnail((300, 220))
        t = Image.new("RGB", (310, 250), (17, 17, 17))
        t.paste(im, ((310 - im.width) // 2, 26))
        ImageDraw.Draw(t).text((6, 6), f"s{n:03d}  {slide_label(n)}", fill=(242, 201, 76))
        tiles.append(t)
    cols = 4
    rows = -(-len(tiles) // cols)
    sheet = Image.new("RGB", (310 * cols, 250 * rows), (17, 17, 17))
    for i, t in enumerate(tiles):
        sheet.paste(t, ((i % cols) * 310, (i // cols) * 250))
    sheet.save(path)


def html(name, nums):
    secs = ", ".join(f"s{n:03d}" for n in nums)
    mine = [(title, items) for title, a, b, items in REGIONS if any(a <= n <= b for n in nums)]
    span = "; ".join(t[0].lower() for t in mine)
    lm = "".join(f"<li>{x}</li>" for _t, items in mine for x in items)
    notes = [SECTION_NOTES[n] for n in nums if n in SECTION_NOTES]
    pieces = (" ".join(notes) + " " + PIECES_RULE) if notes else PIECES_RULE
    return TEMPLATE.format(name=name, n=len(nums), secs=secs, span=span, landmarks=lm, pieces=pieces,
                           first=f"s{nums[0]:03d}", last=f"s{nums[-1]:03d}")


def build(name, nums):
    d = OUT / f"GT_gt1_{name}"
    if d.exists():
        shutil.rmtree(d)
    for sub in ("software", "rgb", "pieces_views", "gt_tool/owner", "docs"):
        (d / sub).mkdir(parents=True)
    with zipfile.ZipFile(QUICKNII_ZIP) as qz:                 # unzipped, straight from the downloaded zip
        qz.extractall(d / "software" / "QuickNII-ABAMouse-v3-2017")
    shutil.copy2(HERE / "gt_tool.html", d / "gt_tool.html")
    for f in ("atlas_idx_u16.gz", "ontology.json"):
        shutil.copy2(HERE / "gt_tool" / f, d / "gt_tool" / f)
    P = json.loads((HERE / "gt_tool" / "pieces.json").read_text(encoding="utf-8"))
    files = [f"gt1_s{n:03d}.png" for n in nums]
    (d / "gt_tool" / "pieces.json").write_text(json.dumps({f: P[f] for f in files}, indent=1), encoding="utf-8")
    for f in files:
        shutil.copy2(HERE / "rgb" / f, d / "rgb" / f)
        shutil.copy2(HERE / "gt_tool" / P[f]["owner"], d / "gt_tool" / P[f]["owner"])
        shutil.copy2(HERE / f.replace(".png", "_pieces_view.png"), d / "pieces_views" / f.replace(".png", "_pieces_view.png"))
    (d / "gt_tool" / "package.json").write_text(json.dumps({"id": f"gt1_{name}", "maker": name, "sections": files}, indent=1),
                                                encoding="utf-8")
    series_files(name, nums, d / "rgb")
    strip(nums, d / "docs" / "your_sections.png")
    for f in (HERE / "docs_shots").glob("*.jpg"):                # annotated screenshots (the user's, 4 Dec)
        shutil.copy2(f, d / "docs" / f.name)
    (d / "START_HERE.html").write_text(html(name, nums), encoding="utf-8")
    z = OUT / f"GT_gt1_{name}.zip"
    if z.exists():
        z.unlink()
    with zipfile.ZipFile(z, "w") as zf:
        for f in sorted(d.rglob("*")):
            if f.is_file():
                zf.write(f, f.relative_to(OUT).as_posix(),
                         zipfile.ZIP_STORED if f.suffix.lower() in (".png", ".gz") else zipfile.ZIP_DEFLATED)
    print(f"{name}: {len(nums)} sections ({files[0]} .. {files[-1]}), {z.stat().st_size / 1e6:.0f} MB")


TEMPLATE = """<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>GT registration: {name}</title>
<style>
:root {{ --bg:#fbfaf7; --fg:#1d1f23; --dim:#5d636d; --line:#dedad2; --card:#ffffff; --accent:#b5452a; --accentbg:#fbebe5;
        --note:#24589c; --notebg:#e9f0fa; --code:#f1eee8; }}
@media (prefers-color-scheme: dark) {{ :root {{ --bg:#15171b; --fg:#e6e7ea; --dim:#a0a6af; --line:#30343b; --card:#1c1f24;
        --accent:#f08a6b; --accentbg:#3a211b; --note:#8db8f0; --notebg:#1a2638; --code:#262a31; color-scheme: dark; }} }}
body {{ background: var(--bg); color: var(--fg); font: 16px/1.6 "Segoe UI", system-ui, sans-serif; margin: 0; }}
main {{ max-width: 860px; margin: 0 auto; padding: 32px max(18px, 4vw) 80px; }}
h1 {{ font-size: 28px; margin: 0 0 4px; line-height: 1.25; }}
h2 {{ font-size: 21px; margin: 44px 0 10px; padding-top: 14px; border-top: 1px solid var(--line); }}
h3 {{ font-size: 17px; margin: 26px 0 6px; }}
.sub {{ color: var(--dim); margin: 0 0 22px; }}
.box {{ border-radius: 8px; padding: 14px 18px; margin: 18px 0; }}
.warn {{ background: var(--accentbg); border-left: 5px solid var(--accent); }}
.warn h3 {{ margin-top: 0; color: var(--accent); }}
.note {{ background: var(--notebg); border-left: 5px solid var(--note); }}
code, kbd {{ background: var(--code); border-radius: 4px; padding: 1px 5px; font: 14px Consolas, monospace; }}
kbd {{ border: 1px solid var(--line); }}
ol, ul {{ padding-left: 24px; }} li {{ margin: 5px 0; }}
ol.steps > li {{ margin: 12px 0; }}
table {{ border-collapse: collapse; width: 100%; margin: 10px 0; font-size: 15px; }}
td, th {{ border: 1px solid var(--line); padding: 6px 9px; text-align: left; vertical-align: top; }}
th {{ background: var(--code); }}
img {{ max-width: 100%; border-radius: 6px; border: 1px solid var(--line); }}
figure {{ margin: 18px 0 22px; }} figcaption {{ color: var(--dim); font-size: 14px; margin-top: 6px; }}
figure a img {{ cursor: zoom-in; }}
.check li {{ list-style: "\\2610  "; }}
</style>
</head>
<body><main>
<h1>Atlas ground truth: {name}'s sections</h1>
<p class="sub">Brain gt_1 &middot; {n} sections, {span} &middot; Allen mouse atlas (CCFv3 2017, 25&nbsp;&micro;m)</p>

<p>You will place the Allen mouse atlas on each of your sections by hand. Your placements are the reference
(“ground truth”) that automatic registration methods are scored against, so <b>accuracy matters more than speed</b>.
There are two steps:</p>
<ol>
<li><b>QuickNII</b> &mdash; find the 3D cutting plane of each section: its front&ndash;back position <b>and its two cutting angles</b>,
plus position, rotation and size.</li>
<li><b>gt_tool.html</b> (in your web browser) &mdash; the small 2D corrections QuickNII cannot make: moving torn pieces
separately and bending the atlas locally onto the tissue.</li>
</ol>
<p>Your sections: <b>{secs}</b>. Expect roughly 15&ndash;30&nbsp;minutes per section (longer for the first few).</p>
<img src="docs/your_sections.png" alt="Your sections">

<div class="box warn">
<h3>The most important point: set the two cutting angles, not just the position</h3>
<p>A section is never cut exactly along the atlas's coronal plane. The brain sat slightly tilted when it was cut, so each
section crosses the atlas at an angle. QuickNII describes the plane with <b>five</b> settings, and you need to set <b>all five</b>:</p>
<table>
<tr><th>Setting</th><th>What it does</th><th>Where in QuickNII</th></tr>
<tr><td>Front&ndash;back (AP) position</td><td>which level of the brain the section is</td><td>red circle in the small <b>sagittal</b> (side) view</td></tr>
<tr><td>Left&ndash;right (ML) position and up&ndash;down (DV) position</td><td>where the atlas sits on the image</td><td>drag the atlas in the main view</td></tr>
<tr><td><b>Left&ndash;right cutting angle</b></td><td>one hemisphere cut further forward than the other</td><td>rotation buttons or handles in the small <b>horizontal</b> (top-down) view</td></tr>
<tr><td><b>Up&ndash;down cutting angle</b></td><td>the top of the section cut further forward or back than the bottom</td><td>rotation buttons or handles in the small <b>sagittal</b> (side) view</td></tr>
</table>
<p><b>Why the angles matter:</b> the brain is about 5&ndash;6&nbsp;mm wide. A tilt of only 3&deg; puts one side about
<b>300&nbsp;&micro;m</b> further forward than the other, which is more than two section spacings (120&nbsp;&micro;m). Getting only
the position right and leaving the angle wrong will make one side, or the top or bottom, of every section the wrong
brain level.</p>
<p><b>The start is deliberately approximate.</b> Each section opens near an automatic first guess (from the program
DeepSlice) that has been <b>moved slightly at random</b>: its AP, both angles, position, rotation and size are all a little
off on purpose. Treat nothing in it as right: check and set every setting, and both angles, on every section yourself.</p>
<p><b>The browser tool cannot fix the plane.</b> It only moves and bends the atlas in 2D. A wrong AP or a wrong angle must
be fixed in QuickNII. Never use bending in the browser tool to make up for a wrong plane.</p>
</div>

<h2>0. Set up (once)</h2>
<ol class="steps">
<li><b>Unzip this package</b> to a normal folder, for example <code>Documents\\GT_gt1_{name}</code>. Do not work from inside the
zip file. Keep the folder layout as it is.</li>
<li><b>QuickNII is ready to run</b>, nothing to install: it is
<code>software\\QuickNII-ABAMouse-v3-2017\\QuickNII.exe</code>, the mouse version of QuickNII with the Allen 2017 atlas
(Windows only).</li>
<li>Start <code>QuickNII.exe</code>. If Windows SmartScreen says the app is unrecognised,
choose <i>More info &rarr; Run anyway</i> (QuickNII is the free tool from EBRAINS/NITRC).</li>
<li>You also need <b>Google Chrome or Microsoft Edge</b> for step 2 (Edge comes with Windows).</li>
</ol>

<h2>1. QuickNII: the cutting plane</h2>
<h3>Load your sections</h3>
<ol class="steps">
<li>In QuickNII click <b>Manage data</b>, then <b>Load</b>, and choose <code>rgb\\gt1_{name}_start.xml</code> in this folder.
(The images must stay in the same <code>rgb</code> folder as that file.)</li>
<li>Each section opens at the deliberately approximate starting guess. Do not use QuickNII's propagation to fill in
sections; place every section yourself.</li>
<li>Double-click a section number in the list to open it, then click <b>Manage data</b> again to go back to the main view.
Move between sections with the arrows in the upper-right panel.</li>
<li>Check that the atlas plane is <b>coronal</b>: click <b>Values and control</b> (bottom left) and choose <i>coronal</i> if it isn't.</li>
</ol>

<figure><a href="docs/quicknii_main.jpg"><img src="docs/quicknii_main.jpg" alt="QuickNII main window with the important controls circled"></a>
<figcaption><b>QuickNII's main window</b>, with the controls you will use circled (click to enlarge).
<b>Top bar:</b> <i>Restore</i> (back to the stored placement), <i>Undo</i>, <i>Redo</i>, the two <i>scale</i> boxes (the atlas's
width and height: type a value or use the arrows) and <i>Manage data</i>. <b>Left edge:</b> <i>H</i> and <i>V</i> with the bars
along the left and bottom edges of the image: horizontal and vertical stretch. <b>Small views on the right:</b> in each, the two
circled rotation buttons turn the atlas. <b>Sagittal</b> (top): drag the red circle to change AP; its rotation buttons set the
<b>up&ndash;down cutting angle</b> (arrows). <b>Coronal</b> (middle): its rotation buttons turn the atlas within the image.
<b>Horizontal</b> (bottom): its rotation buttons set the <b>left&ndash;right cutting angle</b> (arrows).</figcaption></figure>

<h3>Fit each section, in this order</h3>
<ol class="steps">
<li><b>Make the midline vertical.</b> If the section's midline is tilted in the image, turn the atlas with the
<i>rotate left / rotate right</i> buttons in the main view until the atlas midline lies on the section's midline.</li>
<li><b>Find the front&ndash;back (AP) level.</b> Drag the <b>red circle</b> in the small sagittal (side) view along the brain
until the atlas shows the same structures as your section.</li>
<li><b>Set the left&ndash;right cutting angle.</b> Compare the same structure on the left and on the right. If one side shows a
structure that belongs further forward or further back than the other side, the left&ndash;right angle is off. Turn the plane
in the small <b>horizontal</b> (top-down) view with its rotation buttons or by dragging its handles.</li>
<li><b>Set the up&ndash;down cutting angle.</b> Compare a structure near the top of the section with one near the bottom. If the
top belongs to a different level than the bottom, turn the plane in the small <b>sagittal</b> view with its rotation buttons
or handles.</li>
<li><b>Re-adjust AP after every angle change.</b> Tilting moves where the cut lands, so repeat steps 2&ndash;4 until AP and
both angles agree with the section everywhere: left, right, top and bottom. The read-out boxes next to the small views show
the current angles; you can note them in the browser tool's Notes if useful.</li>
<li><b>Fit position and size.</b> Drag the atlas onto the tissue. To scale: hold the mouse over a point that should stay fixed
(a side of the section, not the middle) and press the <kbd>space bar</kbd> (a small cross appears); click a scaling
(double-arrow) button; then press and drag gently with the left mouse button from the opposite side. Width and height scale
separately.</li>
<li><b>Store.</b> Click <b>Store</b> (upper left). A green &ldquo;!&rdquo; shows the section is saved as yours. <b>Without Store,
QuickNII forgets your adjustments.</b></li>
<li>Note roughly how many minutes the section took in QuickNII (you will type it into the browser tool).</li>
</ol>
<p><b>A section in separate pieces</b> (torn, or the hemispheres lying apart): it is still one cut, so it has one QuickNII
plane. Set AP and both angles from all of its tissue together. Then fit the position, rotation and size to its
<b>largest intact piece</b> and Store; leave the other pieces where they land. They are placed one by one in the browser
tool (step 2, &ldquo;Sections in pieces&rdquo;). Do not move the QuickNII plane back and forth to suit one piece and then
another.</p>
<p>Tools that help: the <b>transparency</b> slider (see the tissue under the atlas), the <b>outline</b> button (outlines instead
of colours), and the contrast sliders.</p>

<h3>Landmarks in your range ({span})</h3>
<ul>
{landmarks}
</ul>

<div class="box note">
<b>Before you press Store, check:</b>
<ul class="check">
<li>AP level matches</li>
<li>left&ndash;right angle checked (both hemispheres show the same level)</li>
<li>up&ndash;down angle checked (top and bottom show the same level)</li>
<li>midline vertical and on the section's midline</li>
<li>outline fits (position and width/height)</li>
</ul>
<p>After all sections are stored, step through them once more in order. The AP should increase steadily along the series,
and the angles should change only slowly from one section to the next (the brain was cut in one go). A section whose angle
jumps compared with its neighbours deserves a second look.</p>
</div>

<h3>Save</h3>
<figure><a href="docs/quicknii_manage_data.jpg"><img src="docs/quicknii_manage_data.jpg" alt="QuickNII Manage data window"></a>
<figcaption><b>Manage data</b>: <i>Load</i> opens your series and <i>Save JSON</i> saves it. Each section shows a green
&ldquo;!&rdquo; once stored. The chart plots each section's position along the series: after all sections are stored it
should rise steadily, without jumps back.</figcaption></figure>
<ol class="steps">
<li>Click <b>Values and control</b>, then <b>Save JSON</b>. Save it in the <code>rgb</code> folder as
<code>gt1_{name}_quicknii.json</code>.</li>
<li>Save often while you work; QuickNII has no autosave. Saving again over the same file is fine.</li>
</ol>

<h2>2. gt_tool.html: 2D corrections</h2>
<h3>Open it</h3>
<ol class="steps">
<li>Double-click <code>gt_tool.html</code> in this folder. If it opens in a browser other than Chrome or Edge, right-click it
&rarr; <i>Open with</i> &rarr; Chrome or Edge.</li>
<li>Click the folder button and choose <b>this package folder</b> (<code>GT_gt1_{name}</code>, the one that contains
<code>gt_tool.html</code>). The browser may ask to &ldquo;upload&rdquo; the files: that is only the browser's wording, nothing
leaves your computer.</li>
<li>Your name is filled in. Under <b>QuickNII file</b> pick your saved <code>gt1_{name}_quicknii.json</code> (newest first).
A section marked &ldquo;(not stored in QuickNII)&rdquo; still needs to be stored in QuickNII; do that first, then save the JSON
again and reload the page.</li>
</ol>

<figure><a href="docs/gt_tool.jpg"><img src="docs/gt_tool.jpg" alt="gt_tool.html with the important buttons circled"></a>
<figcaption><b>gt_tool.html</b>: <i>&larr; Prev / Next &rarr;</i> move between sections; <i>Move piece</i>, <i>Warp</i> and
<i>Split</i> are the three modes; <i>Save results file</i> writes the file you send. Here a section in two pieces: the
magenta line is the border between the two pieces' atlases, and the pink ring marks the selected piece's centre.</figcaption></figure>

<h3>For each section</h3>
<ol class="steps">
<li><b>Look first.</b> If the atlas outline is off in the same way everywhere (one whole side, or top versus bottom), the plane
is wrong: go back to QuickNII. Only small, local mismatches belong here.</li>
<li><b>Move piece</b> mode: drag the atlas of the piece under the cursor. <kbd>Shift</kbd>+drag rotates it. The mouse wheel
scales it (<kbd>Shift</kbd>+wheel width only, <kbd>Alt</kbd>+wheel height only). For a section in one piece this is a small
final shift only. For a torn section, each separate piece has its own atlas: place each piece's atlas on that piece.
{pieces}</li>
<li><b>Split</b> mode (only if needed): click points along the cut, for example down a gap between the hemispheres
(following its bends), then double-click the last point or press <kbd>Enter</kbd>. Two points give a straight cut; the cut runs
on straight past its first and last points. Each side then moves on its own. Split <b>before</b> warping if you can.</li>
<li><b>Warp</b> mode: click on the atlas to drop a point and drag it to where that atlas point belongs in the tissue (for
example the midline, the outer edge of the cortex, the ventricles, the corpus callosum, the hippocampus). A point left where it
is pins the atlas there. Right-click a point (or hover and press <kbd>Del</kbd>) to remove it. <b>Reach</b> sets how far a point's pull spreads; it applies to the <b>next</b> points you drop, and each point keeps
its own (hover a point to see its reach as a circle; <b>Set all points to this</b> changes every point). So you can use a long
reach for the big pulls and a short one for fine work, for example along the midline. Use as few points as needed.</li>
<li>Hovering shows the name of the region under the mouse. <b>Undo / Redo</b> (or <kbd>Ctrl</kbd>+<kbd>Z</kbd> /
<kbd>Ctrl</kbd>+<kbd>Y</kbd>) are always available.</li>
<li>Fill in <b>This section</b>:
<ul>
<li><b>Confidence</b>: high / medium / low &mdash; how sure you are of the placement as a whole.</li>
<li><b>Minutes in QuickNII</b> for this section. (The time in this tool is counted automatically.)</li>
<li><b>Pieces not placed</b>: the numbers of any pieces you did not place (fragments, debris, a neighbouring section at the
image edge). The numbers are shown in <code>pieces_views\\gt1_sNNN_pieces_view.png</code>.</li>
<li><b>Notes</b>: anything unusual, for example why confidence is low.</li>
</ul></li>
<li>Tick <b>Done</b> and go to the next section with <b>Next &rarr;</b>.</li>
</ol>
<h3>Sections in pieces</h3>
<p>The tool finds each separate piece of tissue of 1&nbsp;mm&sup2; or more from the image and gives it <b>its own copy of the
atlas</b>, all starting from your QuickNII plane. Every point of the image shows the atlas of the nearest piece; the
<b>magenta lines</b> (&ldquo;piece borders&rdquo;) show where one piece's atlas ends and the next one's begins. Smaller
fragments go with the nearest piece. The section list marks such sections &ldquo;(pieces)&rdquo;.</p>
<ol class="steps">
<li><b>Check the main piece first.</b> It should already fit from QuickNII; only a small shift, if any.</li>
<li><b>Select another piece</b> by clicking inside it in <b>Move piece</b> mode: its centre is ringed in pink and the panel
shows &ldquo;Piece k of &hellip;&rdquo;.</li>
<li><b>Move it</b> so its atlas sits on its tissue: drag to shift, <kbd>Shift</kbd>+drag to rotate. You can also type
<b>Move x / Move y</b> (&micro;m) and <b>Rotate</b> (degrees) in the panel. A piece that has only been pushed away or
turned on the slide needs a shift and a rotation only: keep its <b>Width and Height at 100&nbsp;%</b> unless the
tissue itself is clearly stretched or squashed.</li>
<li><b>A piece that is torn but still in its true place needs no move.</b> Leave it at 0 / 0 / 0&deg;; the atlas then runs
continuously across the tear. <b>Reset this piece</b> puts a piece back to that (a side of a split: back to where the split left it).</li>
<li><b>Pieces that touch, or one piece that should be two</b> (for example hemispheres that came apart but still touch):
use <b>Split</b>: click points along the gap (as many as its bends need), then double-click the last one or press
<kbd>Enter</kbd>. The piece and its atlas are cut along that line and each side then moves on its own. Split <b>before</b> warping. <b>Remove last split</b> (under Reset this piece) takes the last split back, at any time.
The line only cuts the atlas over glass: on tissue the atlas stays whole, so warp points near the line leave no hole.</li>
<li><b>Hemispheres that have come apart:</b> where there is a gap of glass between the hemispheres, the atlas must not
fill it. If the section is one piece, <b>Split</b> down the middle of the gap; then move each side so the atlas midline meets the
inner (medial) edge of its own hemisphere. If the hemispheres are already two pieces, move each piece the same way. Otherwise the
medial cortex of one hemisphere lies on the glass and every label near the midline of that hemisphere is shifted.</li>
<li><b>A piece you cannot place</b> (a fragment, debris, a neighbouring section at the image edge): don't move it; write
its number (from <code>pieces_views\gt1_sNNN_pieces_view.png</code>) under <b>Pieces not placed</b>.</li>
<li>Only then <b>warp</b> (warp points belong to the piece they sit on and do not pull the other pieces).</li>
</ol>
<p>Your work is kept in the browser as you go, so you can close the page and continue later (same computer, same browser).
If you change a section in QuickNII afterwards, the tool keeps your 2D work but unticks Done on that section so you check it
again.</p>

<h3>Save and send</h3>
<ol class="steps">
<li>Click <b>Save results file</b>. It goes to your <b>Downloads</b> folder as
<code>gt_results_{name}_gt1_{name}_quicknii.json</code>.</li>
<li>Send Ryoma <b>two files</b>: that results file and your QuickNII file <code>rgb\\gt1_{name}_quicknii.json</code>.</li>
</ol>

<h2>Rules</h2>
<ul>
<li><b>Work on your own.</b> Do not look at any automatic registration of these sections (FathomScan overlays or exports,
DeepSlice output other than the starting guess), and don't compare with other people's placements.</li>
<li><b>Register each section as it lies.</b> Do not mirror an image, even if you think the section is face down; note it in
Notes instead.</li>
<li><b>Fit by the main tissue.</b> Loose fragments you cannot place go under &ldquo;Pieces not placed&rdquo;.</li>
<li><b>If a section cannot be placed with confidence</b>, place it as well as you can, set confidence to low and write why in
Notes. Don't skip it.</li>
<li><b>Fix the plane in QuickNII, not in the browser tool.</b> The browser tool is for local corrections only.</li>
</ul>

<h2>What is in this folder</h2>
<table>
<tr><td><code>START_HERE.html</code></td><td>these instructions</td></tr>
<tr><td><code>software\\</code></td><td>QuickNII, ready to run (mouse, Allen CCFv3 2017, 25&nbsp;&micro;m)</td></tr>
<tr><td><code>rgb\\</code></td><td>your section images (DAPI, 10.14&nbsp;&micro;m per pixel) and <code>gt1_{name}_start.xml/.json</code>,
the QuickNII series with the starting guess. Save your QuickNII JSON here.</td></tr>
<tr><td><code>pieces_views\\</code></td><td>each section with its separate pieces outlined and numbered</td></tr>
<tr><td><code>gt_tool.html</code>, <code>gt_tool\\</code></td><td>the browser tool and its data (atlas, region names). It runs
entirely on your computer.</td></tr>
<tr><td><code>docs\\</code></td><td>the overview picture above</td></tr>
</table>
<p class="sub">Questions or something not where these instructions say: ask Ryoma, with a screenshot if you can.</p>
</main></body>
</html>
"""

if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    for name, nums in MAKERS:
        build(name, sorted(nums + OVERLAP[name]))
    (HERE / "start_jitter_private.json").write_text(json.dumps(
        {"note": "offsets added to DeepSlice's start per section (not in the packages)", "sd": JITTER, "seed": SEED,
         "overlap": OVERLAP, "sections": JITTER_LOG}, indent=1), encoding="utf-8")
