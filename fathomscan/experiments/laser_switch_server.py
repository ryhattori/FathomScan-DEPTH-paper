"""Switch the HL04 laser for another process, over a local socket.

    python laser_switch_server.py [port=50817]

For the Micro-Manager run with the laser off during exposures
(mm_scan_offset.py laser_off=1): that script runs in Micro-Manager's own
Python, which has no Zaber Motion Library, so it asks this process - which
holds the sensor's network link - to switch the laser. One line per request
on 127.0.0.1: "on", "off" or "quit"; each is answered "ok <seconds>" once the
sensor has acknowledged. The laser is switched off when the server stops.
"""
import socket
import sys
import time

from zaber_motion.microscopy import WdiAutofocusProvider

PORT = int(dict(a.split("=", 1) for a in sys.argv[1:]).get("port", 50817))
prov = WdiAutofocusProvider.open_tcp("169.254.66.83", 27)
srv = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
srv.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
srv.bind(("127.0.0.1", PORT))
srv.listen(1)
print(f"laser switch listening on 127.0.0.1:{PORT}", flush=True)
running = True
try:
    while running:
        conn, _ = srv.accept()
        conn.setsockopt(socket.IPPROTO_TCP, socket.TCP_NODELAY, 1)
        with conn, conn.makefile("rw", newline="\n") as f:
            for line in f:
                cmd = line.strip()
                t = time.perf_counter()
                if cmd == "on":
                    prov.enable_laser()
                elif cmd == "off":
                    prov.disable_laser()
                elif cmd == "quit":
                    running = False
                else:
                    f.write(f"error unknown command {cmd!r}\n")
                    f.flush()
                    continue
                f.write(f"ok {time.perf_counter() - t:.4f}\n")
                f.flush()
                if not running:
                    break
finally:
    try:
        prov.disable_laser()
    finally:
        prov.close()
        srv.close()
    print("laser switch stopped; laser off", flush=True)
