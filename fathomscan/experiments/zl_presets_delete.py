"""Delete every preset in Zaber Launcher's Microscope app (Presets dialog), and save.

Launcher must run with --remote-debugging-port=9222.
"""
import time

from cdp import CDP

c = CDP()
c.call("Input.dispatchMouseEvent", type="mouseMoved", x=800, y=300, button="none")
c.click_text("Overview")
time.sleep(0.8)
c.click_text("Manage Presets", "button")
time.sleep(1.0)
TRASH = ("[...document.querySelectorAll('.modal.presets-dialog svg[role=button]')].find(s => "
         "s.querySelector('title') && s.querySelector('title').textContent === 'Delete Preset')")
PICK = ("(document.querySelector('.modal.presets-dialog .select-preset [class*=singleValue]') || {}).innerText"
        " || (document.querySelector('.modal.presets-dialog .select-preset') || {}).innerText")
for _ in range(20):
    cur = c.eval(PICK)
    if not cur or "No presets" in cur:
        break
    c.click_el(TRASH)
    time.sleep(0.8)
c.click_el("document.querySelector('.modal.presets-dialog button.confirm')")
time.sleep(1.0)
card = c.eval("(() => { const k=[...document.querySelectorAll('.card')].find(k => k.innerText.startsWith('Presets')); "
              "return k ? k.innerText : ''; })()")
print(" | ".join(card.split("\n")))
