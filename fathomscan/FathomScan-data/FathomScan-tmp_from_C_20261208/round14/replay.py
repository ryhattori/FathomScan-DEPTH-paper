"""Replay the after-scan atlas registration of a whole-brain scan, as the main window runs it when a scan ends:
open the atlas window on every slide, place them (DEPTH, faces, snap), rebuild the brain in 3D. Times each step from
the log, and records what the progress popup says (or that there is none) every 0.1 s.
argv: replay folder (make_replay_copy.py), label. Writes replay_<label>.log / .json beside this script."""
import json, logging, os, sys, time
from pathlib import Path

HERE = Path(__file__).resolve().parent

if __name__ == "__main__":
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    os.environ.setdefault("QT_QPA_FONTDIR", "C:/Windows/Fonts")
    _code = os.environ.get("REPLAY_CODE", "C:/Users/USER/FathomScan")
    sys.path.insert(0, _code)
    sys.path.insert(0, os.path.join(_code, "tests"))
    from PySide6.QtCore import QSettings, QTimer
    real = QSettings("FathomScan", "FathomScan")
    atlas_keys = {k: real.value(k) for k in real.allKeys() if k.startswith("atlas/")}
    import _isolate  # noqa: F401  - scratch settings and data; the user's atlas choices copied in
    scratch = QSettings(os.environ["FATHOMSCAN_SETTINGS_FILE"], QSettings.IniFormat)
    for k, v in atlas_keys.items():
        scratch.setValue(k, v)
    scratch.sync()

    folder, label = Path(sys.argv[1]), sys.argv[2]
    folders = [str(p) for p in sorted(folder.iterdir()) if p.is_dir() and any(p.glob("stitched_ch*.tif"))]
    for f in folders:                                           # a fresh placement each replay
        for name in ("atlas_registration.json", "atlas_registration_quicknii.json", "atlas_series.json",
                     "atlas_series_quicknii.json"):
            (Path(f) / name).unlink(missing_ok=True)
        if not os.environ.get("REPLAY_KEEP_FACES"):
            for g in Path(f, "atlas_cache").glob("faces_*.npz"):
                g.unlink()
        print("faces kept", Path(f).name, len(list(Path(f, "atlas_cache").glob("faces_*.npz"))), flush=True)

    from PySide6.QtWidgets import QApplication, QMessageBox
    for _n in ("warning", "information", "question", "critical"):
        setattr(QMessageBox, _n, staticmethod(lambda *a, **k: QMessageBox.Yes))
    app = QApplication([])
    from fathomscan.widgets import build_stylesheet
    app.setStyleSheet(build_stylesheet())
    from fathomscan import atlas as A, gui as G
    A.DEPTH_WORKERS = 0
    A.FIT_PROCESSES = int(os.environ.get("REPLAY_FIT_PROCESSES", "0"))
    if os.environ.get("REPLAY_BM_STATS"):                     # _best_moves' sizes, on threads (FIT_PROCESSES=1)
        import math as _m
        _bm = A._best_moves
        _bm_log = open(HERE / "bm_stats.txt", "w")

        def _bm_wrap(ys, xs, groups, score_sets, turns, reach, *a_, **k_):
            t_ = time.perf_counter()
            out_ = _bm(ys, xs, groups, score_sets, turns, reach, *a_, **k_)
            cy_, cx_ = float(ys.mean()), float(xs.mean())
            rmax_ = int(_m.ceil(float(((ys - cy_) ** 2 + (xs - cx_) ** 2).max() ** 0.5))) + 2
            import scipy.fft as _f
            n_ = _f.next_fast_len(2 * (rmax_ + reach) + 4, real=True)
            _bm_log.write(f"{len(ys)} {len(turns)} {len(score_sets)} {len(set(map(int, groups)))} {reach} {n_} {score_sets[0][0].shape} {time.perf_counter() - t_:.4f}" + chr(10))
            _bm_log.flush()
            return out_
        A._best_moves = _bm_wrap
    if os.environ.get("REPLAY_SERIAL_UNSURE"):                  # the unsure step on this thread, as before 20 Oct
        _orig_unsure, _orig_pool = A._unsure_from_neighbours, A.fit_pool

        def _serial_unsure(*a_, **k_):
            A.fit_pool = lambda start=True: None
            try:
                return _orig_unsure(*a_, **k_)
            finally:
                A.fit_pool = _orig_pool
        A._unsure_from_neighbours = _serial_unsure

    if os.environ.get("REPLAY_NO_WARP_AHEAD"):                 # the snap's sections' warps not worked out ahead
        import threading as _th
        _orig_rw = A.rebuild_warp

        def _rw(it_):
            if _th.current_thread().name.startswith("atlas-3d-warp"):
                return None
            return _orig_rw(it_)
        A.rebuild_warp = _rw
    if os.environ.get("REPLAY_TASK_TIMES"):                    # each worker task's submit and end, by its function
        _task_log = open(HERE / "task_times.txt", "w")
        _orig_fp = A.fit_pool

        class _Proxy:
            def __init__(self, pool_):
                self._p = pool_

            def submit(self, fn, *a_, **k_):
                t_s = time.monotonic() - t0
                f_ = self._p.submit(fn, *a_, **k_)
                name_ = getattr(fn, "__name__", "?")
                f_.add_done_callback(lambda ff, n_=name_, t1=t_s: (_task_log.write(f"{n_} {t1:.3f} {time.monotonic() - t0:.3f}" + chr(10)), _task_log.flush()))
                return f_

            def __getattr__(self, k):
                return getattr(self._p, k)

        def _fp(start=True):
            pp = _orig_fp(start)
            return _Proxy(pp) if pp is not None else None
        A.fit_pool = _fp
    if os.environ.get("REPLAY_TASK_TIMES"):                    # and the rebuild's start and end
        _orig_rec2 = A.reconstruct

        def _rec2(*a_, **k_):
            t_s = time.monotonic() - t0
            from collections import Counter as _C
            _by, _nb = _C(), _C()
            with A._KEPT_LOCK:
                for _k, _v in A._KEPT.items():
                    _by[_k.split("_")[0]] += 1
                    _nb[_k.split("_")[0]] += sum(int(getattr(_a, "nbytes", 0)) for _a in _v.values())
            print("kept at the rebuild:", {k: (_by[k], round(_nb[k] / 1e6)) for k in _by}, flush=True)
            try:
                return _orig_rec2(*a_, **k_)
            finally:
                _task_log.write(f"reconstruct {t_s:.3f} {time.monotonic() - t0:.3f}" + chr(10))
                _task_log.flush()
        A.reconstruct = _rec2
    if os.environ.get("REPLAY_DUMP_DEPTH"):                    # what DEPTH's placement is given, pickled
        import pickle as _pk
        _orig_steps = A._depth_steps

        def _steps(D_):
            st_ = _orig_steps(D_)
            if st_ is not None:
                _place = st_["place"]

                def _dump(readings, **kw):
                    with open(os.environ["REPLAY_DUMP_DEPTH"], "wb") as fh_:
                        _pk.dump({"readings": readings, "kw": kw}, fh_, protocol=_pk.HIGHEST_PROTOCOL)
                    return _place(readings, **kw)
                st_["place"] = _dump
            return st_
        A._depth_steps = _steps
    if os.environ.get("REPLAY_MEM"):                           # the processes' memory as the rebuild begins
        import ctypes as _ct
        from ctypes import wintypes as _wt
        sys.path.insert(0, str(HERE))
        from mem import PMC as _PMC
        _orig_rec3 = A.reconstruct

        def _mem_of(pid):
            k32 = _ct.WinDLL("kernel32")
            k32.OpenProcess.restype = _wt.HANDLE
            h = k32.OpenProcess(0x1000 | 0x0010, False, pid)
            c = _PMC()
            c.cb = _ct.sizeof(_PMC)
            k32.K32GetProcessMemoryInfo.argtypes = [_wt.HANDLE, _ct.POINTER(_PMC), _wt.DWORD]
            ok = k32.K32GetProcessMemoryInfo(h, _ct.byref(c), c.cb)
            k32.CloseHandle(h)
            return (c.PrivateUsage / 1e6, c.WorkingSetSize / 1e6) if ok else (float("nan"), float("nan"))

        def _rec3(*a_, **k_):
            pool_ = A._FIT_POOL
            pids = list(getattr(pool_, "_processes", {}) or {}) if pool_ is not None else []
            rows = [(os.getpid(), "main")] + [(p_, "worker") for p_ in pids]
            tot = [0.0, 0.0]
            for pid_, what in rows:
                pv, ws = _mem_of(pid_)
                tot[0] += pv; tot[1] += ws
                print(f"mem {what} {pid_}: private {pv:.0f} MB, working set {ws:.0f} MB", flush=True)
            print(f"mem total: private {tot[0]:.0f} MB, working set {tot[1]:.0f} MB; free {(A.available_memory() or 0) / 1e9:.1f} GB", flush=True)
            return _orig_rec3(*a_, **k_)
        A.reconstruct = _rec3
    if os.environ.get("REPLAY_BM_TURNS"):                      # _best_moves' turns, by the points they turn
        _bm2 = A._best_moves
        _bm2_log = open(HERE / "bm_turns.txt", "w")

        def _bm2_wrap(ys, xs, groups, score_sets, turns, reach, *a_, **k_):
            key = (len(ys), float(ys.sum()), float(xs.sum()), int(reach), float(groups.sum()))
            _bm2_log.write(repr((key, [float(t) for t in turns], len(score_sets))) + chr(10))
            _bm2_log.flush()
            return _bm2(ys, xs, groups, score_sets, turns, reach, *a_, **k_)
        A._best_moves = _bm2_wrap
    if os.environ.get("REPLAY_NO_WARP_CACHE"):                 # the rebuild works every warp out itself
        _orig_rec = A.reconstruct

        def _rec(*a_, **k_):
            A._REBUILD_WARPS.clear()
            return _orig_rec(*a_, **k_)
        A.reconstruct = _rec
    if os.environ.get("REPLAY_SAMPLE"):
        sys.path.insert(0, str(HERE))
        import sampler as _sampler
        _sampler.start()
    if os.environ.get("REPLAY_WRAP"):                          # named functions' start and end, by thread
        import threading as _thw, functools as _ft
        _wrap_log = open(HERE / "wrap_times.txt", "w")
        for _spec in os.environ["REPLAY_WRAP"].split(","):
            _mod, _name = (_spec.split(".") + [None])[:2] if "." in _spec else ("A", _spec)
            _m = {"A": A, "W": __import__("fathomscan.atlaswindow", fromlist=["x"]), "DP": __import__("depth_registration.place", fromlist=["x"])}[_mod]
            _f0 = getattr(_m, _name, None)
            if _f0 is None:
                print("no", _spec); continue
            def _mk(f0, nm):
                @_ft.wraps(f0)
                def w(*a, **k):
                    ts = time.monotonic() - t0
                    try:
                        return f0(*a, **k)
                    finally:
                        _wrap_log.write(f"{nm} {ts:.2f} {time.monotonic() - t0:.2f} {_thw.current_thread().name}" + chr(10)); _wrap_log.flush()
                return w
            setattr(_m, _name, _mk(_f0, _spec))
    if os.environ.get("REPLAY_DUMP_TASKS"):                    # the named worker tasks' arguments, pickled
        import pickle as _pk2
        _dump_names = set(os.environ["REPLAY_DUMP_TASKS"].split(","))
        _dumped = {}
        _orig_fp2 = A.fit_pool

        class _Proxy2:
            def __init__(self, pool_):
                self._p = pool_

            def submit(self, fn, *a_, **k_):
                nm = getattr(fn, "__name__", "?")
                if nm in _dump_names:
                    _dumped.setdefault(nm, []).append(a_)
                    with open(HERE / f"tasks_{nm}.pkl", "wb") as fh_:
                        _pk2.dump(_dumped[nm], fh_, protocol=_pk2.HIGHEST_PROTOCOL)
                return self._p.submit(fn, *a_, **k_)

            def __getattr__(self, k):
                return getattr(self._p, k)

        def _fp2(start=True):
            pp = _orig_fp2(start)
            return _Proxy2(pp) if pp is not None else None
        A.fit_pool = _fp2
    if os.environ.get("REPLAY_WTIME"):                         # each task's time in its worker
        sys.path.insert(0, str(HERE))
        import wtime as _wt
        os.environ["WTIME_FILE"] = str(HERE / "wtime.txt")
        open(HERE / "wtime.txt", "w").close()
        print("WTIME t0", time.time(), flush=True)
        (HERE / "wtime_t0.txt").write_text(str(time.time()))
        _orig_fp3 = A.fit_pool

        class _Proxy3:
            def __init__(self, pool_):
                self._p = pool_

            def submit(self, fn, *a_, **k_):
                return self._p.submit(_wt.run, fn, *a_, **k_)

            def map(self, fn, *its, **k):
                return self._p.map(_wt.run, *([fn] * 0 and its), **k) if False else self._p.map(lambda *x: None, []) if False else map(lambda *x: self.submit(fn, *x).result(), *its)

            def __getattr__(self, k):
                return getattr(self._p, k)

        def _fp3(start=True):
            pp = _orig_fp3(start)
            return _Proxy3(pp) if pp is not None else None
        A.fit_pool = _fp3
    if os.environ.get("REPLAY_CAPTURE"):                       # what the figure panels need, pickled (paper, 5 Nov)
        import pickle as _pkc, depth_registration as _Dc
        _cap = {"readings": {}, "place": [], "flags": [], "faces": [], "snaps": [], "items": {}}
        _cap_path = os.environ["REPLAY_CAPTURE"]

        def _cap_save():
            with open(_cap_path, "wb") as fh_:
                _pkc.dump(_cap, fh_, protocol=_pkc.HIGHEST_PROTOCOL)

        def _who(it):
            s_ = A.real_section(it.section)
            return {"n": it.number, "slide": it.slide_index, "sec": s_.number, "area": s_.area_mm2, "note": s_.note}
        _dr0 = A.depth_readings

        def _dr(items, channel, *a_, **k_):
            out_ = _dr0(items, channel, *a_, **k_)
            for it_, (r_, u_) in zip(items, out_):
                _cap["readings"][it_.number] = {"plane": dict(r_.get("plane", {})), "upx": u_}
                _cap["items"][it_.number] = _who(it_)
            _cap_save()
            return out_
        A.depth_readings = _dr
        _pr0 = _Dc.place_readings

        def _pr(readings, *a_, **k_):
            res_ = _pr0(readings, *a_, **k_)
            sl_ = [{k: v for k, v in s.items() if not hasattr(v, "shape")} for s in res_.get("slices", [])]
            _cap["place"].append({"kwargs": {k: v for k, v in k_.items() if isinstance(v, (int, float, str, bool))},
                                  "slices": sl_, "keys": sorted(k for k in res_ if k != "slices"),
                                  "extra": {k: v for k, v in res_.items() if k != "slices" and isinstance(v, (int, float, str, list, dict))}})
            _cap_save()
            return res_
        _Dc.place_readings = _pr
        _pid0 = A.place_items_depth

        def _pid(items, *a_, **k_):
            n_, flags_ = _pid0(items, *a_, **k_)
            _cap["flags"] = [{"n": fl.item.number, "own_ap": fl.own_ap_um, "kept_own": fl.kept_own} for fl in flags_]
            for it_ in items:
                _cap["items"].setdefault(it_.number, _who(it_))
            _cap_save()
            return n_, flags_
        A.place_items_depth = _pid
        _dfd0 = A.detect_face_down

        def _dfd(items, *a_, **k_):
            got_ = _dfd0(items, *a_, **k_)
            _cap["faces"] = [{"n": f.item.number, "flip": f.flip, "z": f.evidence, "status": f.status} for f in got_]
            _cap_save()
            return got_
        A.detect_face_down = _dfd
        _sa0 = A.snap_all

        def _sa(items, *a_, **k_):
            reps_ = _sa0(items, *a_, **k_)
            _cap["snaps"] = [{"n": it_.number, **{k: v for k, v in (r_ or {}).items() if isinstance(v, (int, float, str, bool))}}
                             for it_, r_ in zip(items, reps_)]
            _cap_save()
            return reps_
        A.snap_all = _sa
    t0 = time.monotonic()
    lines = []

    class H(logging.Handler):
        def emit(self, rec):
            msg = rec.getMessage()
            lines.append((round(time.monotonic() - t0, 2), rec.name, msg))
    h = H(level=logging.INFO)
    logging.getLogger().addHandler(h)
    logging.getLogger().setLevel(logging.INFO)

    main = G.MainWindow(restore=False, auto_camera=bool(os.environ.get("REPLAY_CAMERA")), auto_stage=False)
    if os.environ.get("REPLAY_CAMERA"):                      # the camera connected (and live), as in a real run
        _tc = time.monotonic()
        while main.camera is None and time.monotonic() - _tc < 60:
            app.processEvents(); time.sleep(0.05)
        print("camera:", main.camera is not None, flush=True)
    states = []
    done = {}

    def popup_state():
        d = getattr(main, "_atlas_wait_dlg", None)
        wins = [w for w in app.topLevelWidgets() if w.isVisible()]
        dialogs = [w for w in wins if w.metaObject().className() == "QProgressDialog"]
        if dialogs:
            d0 = dialogs[0]
            return f"{d0.labelText()} [{d0.value()}/{d0.maximum()}]" + (" (+%d more)" % (len(dialogs) - 1) if len(dialogs) > 1 else "")
        # a dialog parented to a window is not top-level: look under the windows
        from PySide6.QtWidgets import QProgressDialog
        kids = [c for w in wins for c in w.findChildren(QProgressDialog) if c.isVisible()]
        if kids:
            k = kids[0]
            return f"{k.labelText()} [{k.value()}/{k.maximum()}]" + (" (+%d more)" % (len(kids) - 1) if len(kids) > 1 else "")
        return "(no popup)"

    def sample():
        s = popup_state()
        t = round(time.monotonic() - t0, 2)
        if not states or states[-1][1] != s:
            states.append((t, s))
        ex = None
        for w_ in main._image_windows:
            if getattr(w_, "_explorers", None):
                ex = w_._explorers[-1]
        if ex is not None and getattr(ex, "volume", None) is not None and done.get("shown") is None:
            done["shown"] = time.monotonic() - t0
        if done.get("shown") is not None and getattr(main, "_atlas_wait_dlg", None) is None                 and time.monotonic() - t0 > done["shown"] + 1.0:
            finish()
    timer = QTimer()
    timer.timeout.connect(sample)
    timer.start(100)

    orig_done = main._after_atlas_done

    def after_done():
        done["t"] = time.monotonic() - t0
        orig_done()
    main._after_atlas_done = after_done

    def finish():
        timer.stop()
        ex = None
        for w in main._image_windows:
            if getattr(w, "_explorers", None):
                ex = w._explorers[-1]
        if done.get("end") is not None and done.get("shown") is not None:
            print(f"ENDSCAN last files written -> 3D brain shown: {done['shown'] - done['end']:.2f} s", flush=True)
        out = {"label": label, "done_s": done.get("t"), "shown_s": done.get("shown"), "end_s": done.get("end"), "volume": ex is not None and getattr(ex, "volume", None) is not None,
               "popup": states,
               "log": [ln for ln in lines if any(k in ln[2] for k in ("atlas", "DEPTH", "placed", "3D", "rebuilt", "snap",
                                                                     "face", "fit", "explorer"))]}
        try:
            if ex is not None and getattr(ex, "volume", None) is not None:
                import hashlib
                vol = ex.volume
                h_ = hashlib.md5()
                for ch_ in sorted(vol.channels):
                    h_.update(vol.channels[ch_].tobytes())
                h_.update(vol.source.tobytes())
                out["volume_md5"] = h_.hexdigest()
                print("volume", {k: v.shape for k, v in vol.channels.items()}, out["volume_md5"], flush=True)
        except Exception as exc_:
            print("volume hash failed:", exc_, flush=True)
        (HERE / f"replay_{label}.json").write_text(json.dumps(out, indent=1))
        regs = {}
        for f in folders:
            rp = Path(f) / "atlas_registration.json"
            if rp.exists():
                regs[Path(f).name] = json.loads(rp.read_text())
        (HERE / f"replay_{label}_reg.json").write_text(json.dumps(regs))
        with open(HERE / f"replay_{label}.log", "w", encoding="utf-8") as fh:
            for t, name, msg in lines:
                fh.write(f"{t:8.2f} {name}: {msg}\n")
        for f in folders:
            print("faces after", Path(f).name, len(list(Path(f, "atlas_cache").glob("faces_*.npz"))), flush=True)
        print("released at", done.get("t"), "s; brain shown at", done.get("shown"), "s; volume:", out["volume"], flush=True)
        for t, s in states:
            print(f"  popup {t:7.2f}  {s}", flush=True)
        if os.environ.get("REPLAY_SAMPLE"):
            _sampler.write(str(HERE / f"sample_{label}.txt"))
        try:
            A.release_fit_pool()
        except Exception:
            pass
        os._exit(0)

    def start():
        if os.environ.get("REPLAY_ENDSCAN"):                    # as a scan ends: the last slide handed on, then
            main.chk_atlas_after.setChecked(True)               # the scan's files written
            main.chk_save_stitched.setChecked(True)
            main._atlas_prep_start()
            for f_ in folders[:-1]:                             # prepared during the scan (kept: found at once)
                main._atlas_prep_submit(f_)

            def handed():
                if getattr(main, "_atlas_prep_done", 0) < len(folders) - 1:
                    QTimer.singleShot(50, handed)
                    return
                print("ENDSCAN the last slide's files written at", round(time.monotonic() - t0, 2), flush=True)
                done["end"] = time.monotonic() - t0
                main._atlas_prep_submit(folders[-1])
                main._register_scan_atlas(folder)
            handed()
            return
        main._open_scan_atlas(folders, None, time.monotonic())
    if os.environ.get("REPLAY_WARM"):                           # as in a scan: the fit's processes started with it
        A.warm_fit_pool()
        for _f in [A.fit_pool().submit(A._fit_worker_ping) for _ in range(12)]:
            _f.result()
        print("pool warm at", round(time.monotonic() - t0, 2), flush=True)
    QTimer.singleShot(200, start)
    QTimer.singleShot(400_000, finish)                          # never more than this
    app.exec()
