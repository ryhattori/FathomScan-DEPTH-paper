"""Create the benchmark's three channel presets in Zaber Launcher's Microscope app.

Drives Launcher's own Presets dialog (Overview > Manage Presets) through the
Chrome DevTools Protocol - Launcher must run with --remote-debugging-port=9222.
One preset per channel, as FathomScan and the Micro-Manager run used them:
lamp on at 100 % for that channel only, filter position 1, camera-trigger
pulse width = exposure, and optionally a focus offset (the preset's 'Focus
Axis: Wavelength Offset', applied after each autofocus) to go from the laser
lock to the tissue. Nothing else in a preset is ticked.

    python zl_presets.py [offset=<um>]         # leaves the dialog open for inspection
    python zl_presets.py [offset=<um>] save    # ... and presses Save
"""
import json
import sys
import time

from cdp import CDP

PRESETS = [("385", 1, 5), ("473", 2, 10), ("568", 3, 20)]   # name, lamp, pulse ms
OPTS = dict(a.split("=", 1) for a in sys.argv[1:] if "=" in a)
if "exp" in OPTS:            # exp=4,10,20: pulse widths (= exposures), ms, in channel order
    PRESETS = [(n, lamp, float(e)) for (n, lamp, _), e in zip(PRESETS, OPTS["exp"].split(","))]
OFFSET = float(OPTS["offset"]) if "offset" in OPTS else None
LAMP_SECTIONS = {1: "Illuminator Channel 1 385A", 2: "Illuminator Channel 2 473A",
                 3: "Illuminator Channel 3 568A"}

FIND_ROW = """
window.__zlRow = (section, label) => {
  const m = document.querySelector('.modal.presets-dialog');
  for (const t of m.querySelectorAll('.table')) {
    let sec = null;
    const ch = [...t.children];
    for (let i = 0; i < ch.length; i++) {
      const c = ch[i];
      if (c.classList.contains('section')) sec = c.innerText.trim();
      else if (c.tagName === 'SPAN' && c.innerText.trim() === label && sec === section)
        return {cb: ch[i - 1].querySelector('input[type=checkbox]'), ctl: ch[i + 1]};
    }
  }
  return null;
};
'ok'
"""

c = CDP()
c.eval(FIND_ROW)


def row(section, label):
    return f"window.__zlRow({json.dumps(section)}, {json.dumps(label)})"


def tick(section, label):
    checked = c.eval(f"{row(section, label)}.cb.checked")
    if not checked:
        c.click_el(f"document.querySelector('label[for=\"' + {row(section, label)}.cb.id + '\"]')")
        time.sleep(0.15)
    assert c.eval(f"{row(section, label)}.cb.checked"), f"could not tick {section} / {label}"


def choose(section, label, option):
    c.click_el(f"{row(section, label)}.ctl.querySelector('[class*=control]')")
    time.sleep(0.3)
    c.click_el("[...document.querySelectorAll('[id*=\"-option-\"]')].find(o => o.innerText.trim() === "
               + json.dumps(option) + ")")
    time.sleep(0.2)
    got = c.eval(f"{row(section, label)}.ctl.querySelector('[class*=singleValue]').innerText.trim()")
    assert got == option, f"{section} / {label}: wanted {option!r}, shows {got!r}"


def number(section, label, value):
    c.type_into(f"{row(section, label)}.ctl.querySelector('input')", value, enter=True)
    time.sleep(0.2)
    got = c.eval(f"{row(section, label)}.ctl.querySelector('input').value")
    assert float(got) == float(value), f"{section} / {label}: wanted {value}, shows {got}"


MICRO = ("µm", "μm")          # Launcher may spell micro either way


def set_unit_um(section, label):
    """Pick micrometres in the row's unit menu. Launcher remembers a unit per field, and on
    3 Oct 2026 the offset's had become mm: 381.8 was sent as 'move rel 381800000' and every
    field's preset failed (BADDATA). Choosing the unit every time removes the dependence."""
    ctl = f"{row(section, label)}.ctl"
    cur = (c.eval(f"({ctl}.querySelector('[class*=singleValue]') || {{}}).innerText") or "").strip()
    if cur not in MICRO:
        c.click_el(f"{ctl}.querySelector('[class*=control]')")
        time.sleep(0.3)
        opts = c.eval("[...document.querySelectorAll('[id*=\"-option-\"]')].map(o => o.innerText.trim())")
        pick = next(o for o in opts if o in MICRO)
        c.click_el("[...document.querySelectorAll('[id*=\"-option-\"]')].find(o => o.innerText.trim() === "
                   + json.dumps(pick) + ")")
        time.sleep(0.2)
    got = c.eval(f"{ctl}.querySelector('[class*=singleValue]').innerText.trim()")
    assert got in MICRO, f"{section} / {label}: unit shows {got!r}, not micrometres"


def add_title_click(title):
    c.click_el("[...document.querySelectorAll('svg[role=button]')].find(s => s.querySelector('title')"
               f" && s.querySelector('title').textContent === {json.dumps(title)})")


for k, (name, lamp, pulse) in enumerate(PRESETS):
    if k > 0:
        add_title_click("Add Preset")
        time.sleep(0.8)
        c.eval(FIND_ROW)
    # name: the dialog's first own text field (the preset picker is a react-select)
    c.type_into("[...document.querySelector('.modal.presets-dialog')"
                ".querySelectorAll('input[id^=zaber-lib-input]')].find(i => i.type === 'text')", name)
    time.sleep(0.2)
    for l, sec in LAMP_SECTIONS.items():
        tick(sec, "Power")
        choose(sec, "Power", "On" if l == lamp else "Off")
        if l == lamp:
            tick(sec, "Intensity")
            number(sec, "Intensity", 100)
    tick("Filter Changer", "Filter")
    choose("Filter Changer", "Filter", "Filter 1")
    tick("Camera Trigger", "Exposure (Pulse Width)")
    number("Camera Trigger", "Exposure (Pulse Width)", pulse)
    for lab in ("Wait before Pulse", "Wait after Pulse"):
        tick("Camera Trigger", lab)
        number("Camera Trigger", lab, 0)
    if OFFSET is not None:
        tick("Focus Axis", "Wavelength Offset")
        set_unit_um("Focus Axis", "Wavelength Offset")
        number("Focus Axis", "Wavelength Offset", OFFSET)
    print(f"preset {name}: lamp {lamp} on 100 %, others off, filter 1, pulse {pulse} ms"
          + (f", focus offset {OFFSET:+g} um" if OFFSET is not None else ""), flush=True)

if "save" in sys.argv[1:]:
    c.click_el("document.querySelector('.modal.presets-dialog button.confirm')")
    time.sleep(1.0)
    print("saved")
