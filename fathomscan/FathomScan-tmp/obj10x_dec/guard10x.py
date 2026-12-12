"""10x guard (1 Dec 2026; the October guard10x was lost to Temp cleanup): guard4x's focus rules (no homing, no laser,
focus clipped at GUARD_Z_MAX - here the saved 10x closest focus 24480 um) plus the stage's reach: Y never above
Y_MAX (66570 um - above ~66470 the 10x met the slide holder's raised end on 7 Oct, even in slot 3) and X within slots
2-3 (the 10x hit slot 1's long edge on 7 Oct). The app's own travel limits are narrowed at connect (move_xy then
refuses past them), and move_xy / glide_y refuse outside the box as well."""
import os
os.environ.setdefault("GUARD_Z_MAX", "24480")
os.environ.setdefault("GUARD_Z_MIN", "23500")
import guard4x  # noqa: E402

Y_MAX = float(os.environ.get("GUARD_Y_MAX", "66570"))       # 1 Dec: 72600 with the holder's high-Y clamp removed (user)
X_MIN, X_MAX = 35000.0, 94000.0
Y_MIN = 20000.0


def install():
    guard4x.install(allow_laser=False)
    from fathomscan import hardware as H
    Scope = H.Scope
    if getattr(Scope, "_guard10x", False):
        return
    Scope._guard10x = True
    orig_connect, orig_move, orig_glide = Scope.connect, Scope.move_xy, getattr(Scope, "glide_y", None)

    def connect(self, *a, **k):
        info = orig_connect(self, *a, **k)
        info.x_limits_um = (max(info.x_limits_um[0], X_MIN), min(info.x_limits_um[1], X_MAX))
        info.y_limits_um = (max(info.y_limits_um[0], Y_MIN), min(info.y_limits_um[1], Y_MAX))
        x, y, z = self.position_um()
        guard4x._note(f"10x reach: X {info.x_limits_um}, Y {info.y_limits_um}; now at ({x:.0f}, {y:.0f}, {z:.1f})")
        if not (X_MIN <= x <= X_MAX and Y_MIN <= y <= Y_MAX):
            raise guard4x.GuardError(f"the stage is already outside the 10x box: ({x:.0f}, {y:.0f})")
        return info

    def move_xy(self, x, y, *a, **k):
        if not (X_MIN <= float(x) <= X_MAX and Y_MIN <= float(y) <= Y_MAX):
            guard4x._note(f"move_xy to ({float(x):.0f}, {float(y):.0f}) refused: outside the 10x box")
            raise guard4x.GuardError(f"move_xy ({x}, {y}) outside the 10x box")
        return orig_move(self, x, y, *a, **k)

    Scope.connect, Scope.move_xy = connect, move_xy
    if orig_glide is not None:
        def glide_y(self, y, *a, **k):
            if not (Y_MIN <= float(y) <= Y_MAX):
                guard4x._note(f"glide_y to {float(y):.0f} refused")
                raise guard4x.GuardError(f"glide_y {y} outside the 10x box")
            return orig_glide(self, y, *a, **k)
        Scope.glide_y = glide_y
    guard4x._note(f"10x box installed: X {X_MIN:.0f}-{X_MAX:.0f}, Y {Y_MIN:.0f}-{Y_MAX:.0f}")
