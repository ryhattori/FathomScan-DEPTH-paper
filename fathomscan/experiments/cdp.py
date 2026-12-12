"""A minimal Chrome DevTools Protocol client (standard library only).

Drives an Electron app started with --remote-debugging-port=9222 - here
Zaber Launcher - so its own user interface can be operated from a script:
evaluate JavaScript in the page, click, type, and take screenshots.

    python cdp.py shot out.png            # screenshot of the app window
    python cdp.py eval "<js expression>"  # run JS, print the JSON result
"""
import base64
import json
import os
import socket
import struct
import sys
import urllib.request


class CDP:
    def __init__(self, port=9222, match="Zaber Launcher"):
        pages = json.load(urllib.request.urlopen(f"http://127.0.0.1:{port}/json"))
        page = next(p for p in pages if p.get("type") == "page" and match in p.get("title", ""))
        url = page["webSocketDebuggerUrl"]
        host, rest = url[len("ws://"):].split("/", 1)
        h, p = host.split(":")
        self.sock = socket.create_connection((h, int(p)), timeout=60)
        key = base64.b64encode(os.urandom(16)).decode()
        req = (f"GET /{rest} HTTP/1.1\r\nHost: {host}\r\nUpgrade: websocket\r\nConnection: Upgrade\r\n"
               f"Sec-WebSocket-Key: {key}\r\nSec-WebSocket-Version: 13\r\n\r\n")
        self.sock.sendall(req.encode())
        resp = b""
        while b"\r\n\r\n" not in resp:
            resp += self.sock.recv(4096)
        if b" 101 " not in resp.split(b"\r\n", 1)[0]:
            raise RuntimeError(resp.decode(errors="replace"))
        self.buf = resp.split(b"\r\n\r\n", 1)[1]
        self.n = 0

    def _send(self, text):
        data = text.encode()
        head = bytearray([0x81])
        mask = os.urandom(4)
        if len(data) < 126:
            head.append(0x80 | len(data))
        elif len(data) < 65536:
            head.append(0x80 | 126)
            head += struct.pack(">H", len(data))
        else:
            head.append(0x80 | 127)
            head += struct.pack(">Q", len(data))
        head += mask
        self.sock.sendall(bytes(head) + bytes(b ^ mask[i % 4] for i, b in enumerate(data)))

    def _read(self, n):
        while len(self.buf) < n:
            chunk = self.sock.recv(1 << 16)
            if not chunk:
                raise ConnectionError("closed")
            self.buf += chunk
        out, self.buf = self.buf[:n], self.buf[n:]
        return out

    def _recv(self):
        msg = b""
        while True:
            b0, b1 = self._read(2)
            fin, op = b0 & 0x80, b0 & 0x0F
            n = b1 & 0x7F
            if n == 126:
                n = struct.unpack(">H", self._read(2))[0]
            elif n == 127:
                n = struct.unpack(">Q", self._read(8))[0]
            payload = self._read(n)
            if op == 0x8:
                raise ConnectionError("server closed")
            if op in (0x9, 0xA):
                continue
            msg += payload
            if fin:
                return msg.decode()

    def call(self, method, **params):
        self.n += 1
        my = self.n
        self._send(json.dumps({"id": my, "method": method, "params": params}))
        while True:
            m = json.loads(self._recv())
            if m.get("id") == my:
                if "error" in m:
                    raise RuntimeError(m["error"])
                return m.get("result", {})

    def eval(self, expr, await_promise=True):
        r = self.call("Runtime.evaluate", expression=expr, returnByValue=True, awaitPromise=await_promise)
        if "exceptionDetails" in r:
            raise RuntimeError(r["exceptionDetails"].get("exception", {}).get("description", r["exceptionDetails"]))
        return r.get("result", {}).get("value")

    def shot(self, path):
        r = self.call("Page.captureScreenshot", format="png")
        with open(path, "wb") as f:
            f.write(base64.b64decode(r["data"]))
        return path

    # -- real input events (React listens for these; el.click() misses SVG icons) --
    def mouse_click(self, x, y):
        # No "mouseMoved" first: with Launcher's window behind others each one
        # took exactly 5 s to come back (2026-10-02), 50 s per grid set-up; the
        # press and release alone click the same.
        for kind in ("mousePressed", "mouseReleased"):
            self.call("Input.dispatchMouseEvent", type=kind, x=x, y=y, button="left",
                      clickCount=1)

    def centre(self, js_element):
        """Scroll the element (a JS expression) into view; its centre, or None."""
        return self.eval(f"""(() => {{ const e = {js_element}; if (!e) return null;
            e.scrollIntoView({{block: 'center'}}); const r = e.getBoundingClientRect();
            return [r.x + r.width / 2, r.y + r.height / 2]; }})()""")

    def click_el(self, js_element):
        c = self.centre(js_element)
        if c is None:
            raise RuntimeError("element not found: " + js_element)
        self.mouse_click(*c)

    def key(self, key, code=None, vk=0, modifiers=0):
        for kind in ("keyDown", "keyUp"):
            self.call("Input.dispatchKeyEvent", type=kind, key=key, code=code or key,
                      windowsVirtualKeyCode=vk, modifiers=modifiers)

    def type_into(self, js_element, text, enter=False):
        """Click a field, select what is in it, and type `text` over it."""
        self.click_el(js_element)
        self.key("a", "KeyA", 65, modifiers=2)          # Ctrl+A
        self.call("Input.insertText", text=str(text))
        if enter:
            self.key("Enter", "Enter", 13)

    def click_text(self, text, selector="button, [role=button], a, li, div, span"):
        """Click the smallest visible element whose own text is exactly `text`."""
        js = f"""(() => {{
          const want = {json.dumps(text)};
          const els = [...document.querySelectorAll({json.dumps(selector)})].filter(e => {{
            const t = (e.innerText || '').trim(); const r = e.getBoundingClientRect();
            return t === want && r.width > 0 && r.height > 0; }});
          els.sort((a, b) => a.getBoundingClientRect().width * a.getBoundingClientRect().height
                            - b.getBoundingClientRect().width * b.getBoundingClientRect().height);
          if (!els.length) return 'not found';
          els[0].scrollIntoView({{block: 'center'}}); els[0].click(); return 'clicked';
        }})()"""
        return self.eval(js)


if __name__ == "__main__":
    c = CDP()
    if sys.argv[1] == "shot":
        print(c.shot(sys.argv[2]))
    elif sys.argv[1] == "eval":
        print(json.dumps(c.eval(sys.argv[2]), indent=1)[:20000])
    elif sys.argv[1] == "click":
        print(c.click_text(sys.argv[2]))
    elif sys.argv[1] == "clickel":                     # clickel "<js element expression>"
        c.click_el(sys.argv[2])
        print("clicked")
    elif sys.argv[1] == "type":                        # type "<js element expression>" text [enter]
        c.type_into(sys.argv[2], sys.argv[3], enter=len(sys.argv) > 4)
        print("typed")
