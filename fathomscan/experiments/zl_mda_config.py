"""Set up Zaber Launcher's Multi-D Acquisition for the benchmark grid.

Same 114 fields as the FathomScan and Micro-Manager runs: grid from the
centre of field r00c00, 6 columns x 19 rows at the real-field spacing, snake
by rows; laser autofocus at every position; presets 385, 473, 568 (see
zl_presets.py); lamps lit only while the camera is being triggered.

    python zl_mda_config.py [af=previous|reference|disabled] [zref_mm=24.236]
                            [grid=<x0_um>,<y0_um>,<sx_um>,<sy_um>,<cols>,<rows>]

grid= sets the grid explicitly (its first field's centre, spacing, counts) - the
whole-slide runs go one row segment at a time, so a fault costs one field.
"""
import json
import sys
import time

from cdp import CDP

OPTS = dict(a.split("=", 1) for a in sys.argv[1:])
AF = {"previous": "Previous Focused Position", "reference": "Reference Position",
      "disabled": "Disabled"}[OPTS.get("af", "previous")]
ZREF = OPTS.get("zref_mm", "24.236")
if "grid" in OPTS:
    _g = [float(v) for v in OPTS["grid"].split(",")]
    x0, y0, sx, sy = _g[:4]
    cols, rows = int(_g[4]), int(_g[5])
else:
    POS = json.load(open(r"C:\Users\USER\FathomScan-paper\benchmark\positions_default.json"))
    x0 = min(p["x"] for p in POS if p["row"] == 0 and p["col"] == 0)
    y0 = min(p["y"] for p in POS if p["row"] == 0 and p["col"] == 0)
    cols = 1 + max(p["col"] for p in POS)
    rows = 1 + max(p["row"] for p in POS)
    sx = (max(p["x"] for p in POS) - x0) / (cols - 1)
    sy = (max(p["y"] for p in POS) - y0) / (rows - 1)

c = CDP()


def field(label):
    return f"document.querySelector('input[aria-label={json.dumps(label)}]')"


def grid_count(n):          # the two unlabelled number fields after "Spacing Y"
    return ("(() => { const all = [...document.querySelectorAll('input[type=number]')]; "
            "const i = all.indexOf(document.querySelector('input[aria-label=\"Spacing Y\"]')); "
            f"return all[i + {n}]; }})()")


def set_value(js, value):
    c.type_into(js, value, enter=True)
    time.sleep(0.25)
    got = c.eval(f"{js}.value")
    assert abs(float(got) - float(value)) < 1e-3, f"{js}: wanted {value}, shows {got}"


def units_of(js):
    return c.eval(f"(() => {{ const r = {js}.closest('.input-line'); "
                  "const u = r && r.querySelector('[class*=singleValue]'); return u ? u.innerText : ''; })()")


for lab in ("Reference X", "Reference Y", "Spacing X", "Spacing Y", "Focus Reference"):
    u = units_of(field(lab))
    assert u == "mm", f"{lab} is in {u!r}, not mm"
set_value(field("Reference X"), f"{x0 / 1000:.6f}")
set_value(field("Reference Y"), f"{y0 / 1000:.6f}")
set_value(field("Spacing X"), f"{sx / 1000:.6f}")
set_value(field("Spacing Y"), f"{sy / 1000:.6f}")
set_value(grid_count(1), cols)
set_value(grid_count(2), rows)
set_value(field("Focus Reference"), ZREF)

# autofocus at every position
c.click_el("document.querySelector('.autofocus [class*=control]')")
time.sleep(0.4)
c.click_el("[...document.querySelectorAll('[id*=\"-option-\"]')].find(o => o.innerText.trim() === "
           + json.dumps(AF) + ")")
time.sleep(0.3)
assert c.eval("document.querySelector('.autofocus [class*=singleValue]').innerText") == AF

# presets, in channel order
PRESET_CTL = "document.querySelector('.preset-dimension .preset-select [class*=control]')"
CHOSEN = "document.querySelector('.preset-dimension .preset-group-container').innerText"
opts = None
for name in ("385", "473", "568"):
    if name in c.eval(CHOSEN).split():
        continue
    c.click_el(PRESET_CTL)
    time.sleep(0.4)
    opts = c.eval("[...document.querySelectorAll('[id*=\"-option-\"]')].map(o => o.innerText.trim())")
    c.click_el("[...document.querySelectorAll('[id*=\"-option-\"]')].find(o => o.innerText.trim() === "
               + json.dumps(name) + ")")
    time.sleep(0.3)
c.key("Escape", "Escape", 27)
print("preset options were:", opts)
print("presets chosen:", " | ".join(c.eval(CHOSEN).split()))

# lamps only while the camera is triggered; off after the acquisition
RADIO = ("[...document.querySelectorAll('input[type=radio]')].find(r => r.parentElement"
         ".innerText.trim() === 'All times, unless triggering camera')")
c.click_el(f"document.querySelector('label[for=\"' + {RADIO}.id + '\"]')")
time.sleep(0.3)
print("illumination radio checked:", c.eval(f"{RADIO}.checked"))
OFF = ("[...document.querySelectorAll('input[type=checkbox]')].find(r => r.closest('.card') && "
       "r.closest('.card').innerText.includes('Turn off illuminator after acquisition'))")
if not c.eval(f"{OFF}.checked"):
    c.click_el(f"document.querySelector('label[for=\"' + {OFF}.id + '\"]')")
    time.sleep(0.3)
print("turn off after:", c.eval(f"{OFF}.checked"))
print(f"grid from ({x0 / 1000:.6f}, {y0 / 1000:.6f}) mm, spacing {sx / 1000:.6f} x {sy / 1000:.6f} mm, "
      f"{cols} x {rows}; autofocus {AF}; focus reference {ZREF} mm")
