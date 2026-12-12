"""Put Zaber Launcher's Multi-D Acquisition form back as it was before the benchmark.

Values as found on 2026-09-30 before zl_mda_config.py changed them: grid from
(0, 0) mm, spacing 1 x 1 mm, 1 x 1 positions, focus reference 0 mm,
autofocus Disabled, illuminator 'Never' turned off, 'Turn off illuminator
after acquisition' unticked. (The presets themselves are deleted separately.)
"""
import json
import time

from cdp import CDP

c = CDP()


def field(label):
    return f"document.querySelector('input[aria-label={json.dumps(label)}]')"


def grid_count(n):
    return ("(() => { const all = [...document.querySelectorAll('input[type=number]')]; "
            "const i = all.indexOf(document.querySelector('input[aria-label=\"Spacing Y\"]')); "
            f"return all[i + {n}]; }})()")


def set_value(js, value):
    c.type_into(js, value, enter=True)
    time.sleep(0.25)
    got = c.eval(f"{js}.value")
    assert abs(float(got) - float(value)) < 1e-6, f"{js}: wanted {value}, shows {got}"


print(c.click_text("Multi-D Acquisition"))
time.sleep(0.8)
set_value(field("Reference X"), 0)
set_value(field("Reference Y"), 0)
set_value(field("Spacing X"), 1)
set_value(field("Spacing Y"), 1)
set_value(grid_count(1), 1)
set_value(grid_count(2), 1)
set_value(field("Focus Reference"), 0)

c.click_el("document.querySelector('.autofocus [class*=control]')")
time.sleep(0.4)
c.click_el("[...document.querySelectorAll('[id*=\"-option-\"]')].find(o => o.innerText.trim() === 'Disabled')")
time.sleep(0.3)
print("autofocus:", c.eval("document.querySelector('.autofocus [class*=singleValue]').innerText"))

RADIO = ("[...document.querySelectorAll('input[type=radio]')].find(r => r.parentElement"
         ".innerText.trim() === 'Never')")
c.click_el(f"document.querySelector('label[for=\"' + {RADIO}.id + '\"]')")
time.sleep(0.3)
print("illumination 'Never':", c.eval(f"{RADIO}.checked"))
OFF = ("[...document.querySelectorAll('input[type=checkbox]')].find(r => r.closest('.card') && "
       "r.closest('.card').innerText.includes('Turn off illuminator after acquisition'))")
if c.eval(f"{OFF}.checked"):
    c.click_el(f"document.querySelector('label[for=\"' + {OFF}.id + '\"]')")
    time.sleep(0.3)
print("turn off after acquisition:", c.eval(f"{OFF}.checked"))
k = c.eval("(() => { const k=[...document.querySelectorAll('.card')].find(k => k.innerText.startsWith('Acquisition Summary')); return k ? k.innerText : ''; })()")
print(" | ".join(k.split("\n")))
print("order:", c.eval("[...document.querySelectorAll('.dimension-order .item-card span')].map(s => s.innerText)"))
