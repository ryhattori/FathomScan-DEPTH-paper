"""Read (only) the focus axis's autofocus-tracking settings and the HL04 state."""
from zaber_motion.ascii import Connection

conn = Connection.open_serial_port("COM3", direct=False)
try:
    conn.detect_devices()
    dev = conn.get_device(3)
    ax = dev.get_axis(1)
    names = ["motion.tracking.settle.tolerance", "motion.tracking.settle.period",
             "motion.tracking.settle.mode", "motion.tracking.limit.min", "motion.tracking.limit.max",
             "motion.tracking.ai", "motion.tracking.dir", "motion.tracking.offset",
             "motion.tracking.scan.maxspeed", "motion.tracking.signal.valid.di",
             "motion.tracking.signal.valid.mode", "motion.tracking.scan.offset",
             "motion.tracking.scan.signal.valid.delay", "motion.tracking.scan.maxspeed",
             "motion.tracking.scan.dir", "motion.tracking.scan.offset"]
    seen = set()
    for n in names:
        if n in seen:
            continue
        seen.add(n)
        try:
            r = conn.generic_command(f"get {n}", device=3, axis=1)
            print(f"{n:45s} {r.data}")
        except Exception as e:  # noqa: BLE001
            print(f"{n:45s} <{str(e)[:60]}>")
    r = conn.generic_command("get pos", device=3, axis=1)
    print("pos", r.data)
finally:
    conn.close()
