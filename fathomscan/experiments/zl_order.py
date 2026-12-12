"""Put Zaber Launcher's MDA 'Presets' dimension innermost (after Focus).

    python zl_order.py

Selecting presets puts the Presets card first in Dimension Order - one pass of
the whole grid per channel, with the autofocus repeated in every pass. The
cards reorder only through HTML5 drag events (the chevrons are decorative), so
this dispatches dragstart / dragenter / dragover / drop / dragend, dropping on
the lower half of the last card, and checks the result.
"""
import json
import time

from cdp import CDP

c = CDP()
ORDER = "[...document.querySelectorAll('.dimension-order .item-card span')].map(s => s.innerText.trim())"
before = c.eval(ORDER)
print("before:", before)
if before and before[-1] != "Presets" and "Presets" in before:
    js = """
(() => {
  const cards = [...document.querySelectorAll('.dimension-order .item-card')];
  const pick = name => cards.find(el => el.innerText.trim().startsWith(name));
  const src = pick('Presets'), dst = cards[cards.length - 1];
  const grab = el => el.closest('[draggable=true]') || el.querySelector('[draggable=true]') || el;
  const s = grab(src), d = grab(dst);
  const dt = new DataTransfer();
  const r0 = s.getBoundingClientRect(), r = d.getBoundingClientRect();
  const fire = (el, type, x, y) => el.dispatchEvent(new DragEvent(type,
      {bubbles: true, cancelable: true, dataTransfer: dt, clientX: x, clientY: y}));
  fire(s, 'dragstart', r0.x + 10, r0.y + r0.height / 2);
  const x = r.x + r.width / 2, y = r.y + r.height * 0.85;
  fire(d, 'dragenter', x, y); fire(d, 'dragover', x, y); fire(d, 'dragover', x, y + 1);
  fire(d, 'drop', x, y + 1); fire(s, 'dragend', x, y + 1);
  return true;
})()
"""
    c.eval(js)
    time.sleep(0.6)
after = c.eval(ORDER)
print("after:", after)
assert after and after[-1] == "Presets", f"Presets is not innermost: {after}"
