"""Focus guard for harness runs at 4x (rewritten 22 Oct 2026: the 8-19 Oct original was lost from the Temp scratch).

On this rig focus INCREASES toward the slide (0 = fully retracted). install() patches fathomscan.hardware.Scope:
  * the focus travel is narrowed to [Z_MIN, Z_MAX] at connect, and every focus target is re-checked
    (_clamp_focus): a target above Z_MAX is clipped to it;
  * homing is refused (auto_home off at connect, home(), home_if_needed());
  * every HL04 path that can walk the focus (lock, reference, band recentre, one-shot autofocus) is refused
    unless install(allow_laser=True).
Z_MAX default 24836 = the 8 Oct 4x focus + 500 um (the 4x has a long working distance; a sanity net).
"""
import os
import time

Z_MAX = float(os.environ.get("GUARD_Z_MAX", "24836"))
Z_MIN = float(os.environ.get("GUARD_Z_MIN", "22000"))
LOG = []


def _note(msg):
    LOG.append(time.strftime("%H:%M:%S ") + msg)
    print("[guard] " + msg, flush=True)


class GuardError(RuntimeError):
    pass


def install(allow_laser: bool = False):
    from fathomscan import hardware as H
    Scope = H.Scope
    if getattr(Scope, "_guard4x", False):
        return
    Scope._guard4x = True
    orig_connect, orig_clamp = Scope.connect, Scope._clamp_focus

    def connect(self, *a, **k):
        self.auto_home = False
        info = orig_connect(self, *a, **k)
        lo, hi = info.focus_limits_um
        info.focus_limits_um = (max(lo, Z_MIN), min(hi, Z_MAX))
        z = self.focus_um()
        _note(f"connected; focus at {z:.1f} um; focus window {info.focus_limits_um[0]:.0f}-"
              f"{info.focus_limits_um[1]:.0f} um")
        if z > Z_MAX + 2.0:
            raise GuardError(f"focus is already at {z:.1f} um, above the guard {Z_MAX:.0f}")
        return info

    def clamp_focus(self, z_um, *a, **k):
        # clipped, as the app's own clamp clips a sweep's probe past travel (a raise would fail the field)
        z = float(z_um)
        if z > Z_MAX + 1e-6 and len(LOG) < 200:
            _note(f"focus target {z:.1f} clipped to {Z_MAX:.0f}")
        return min(orig_clamp(self, min(max(z, Z_MIN), Z_MAX), *a, **k), Z_MAX)

    def refuse(name):
        def f(self, *a, **k):
            _note(f"{name} refused")
            raise GuardError(f"{name} is refused by the guard")
        return f

    Scope.connect = connect
    Scope._clamp_focus = clamp_focus
    Scope.home = refuse("homing")
    Scope.home_if_needed = lambda self, *a, **k: (_note("home_if_needed skipped"), [])[1]
    if not allow_laser:
        for n in ("lock_from_below", "set_autofocus_reference", "_recentre_band", "autofocus_once"):
            if hasattr(Scope, n):
                setattr(Scope, n, refuse(n))
        orig_enable = Scope.enable_laser

        def enable_laser(self, on=True):
            if on:
                _note("laser on refused")
                return None
            return orig_enable(self, False)
        Scope.enable_laser = enable_laser
    _note(f"installed: focus {Z_MIN:.0f}-{Z_MAX:.0f} um, homing refused, laser {'allowed' if allow_laser else 'refused'}")
