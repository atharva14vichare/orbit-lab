"""Local web server: serves the page and answers its questions with the Python physics."""
import inspect
import json
import math
import threading
import webbrowser
from functools import partial
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlparse

from . import launch as rocket
from . import scenes

WEB = Path(__file__).with_name("web")
ACTIONS = dict(cannon=scenes.cannon, explore=scenes.explore, hohmann=scenes.hohmann, lifetime=scenes.lifetime, launch=rocket.launch, burn=scenes.burn)
# Allowed values.  Anything outside is moved to the nearest limit.
LIMITS = dict(altitude=(100, 40000), speed=(0, 15), perigee=(150, 40000), apogee=(150, 60000), inclination=(0, 180), raan=(-360, 360), argp=(-360, 360),
              laps=(1, 20), h1=(150, 40000), h2=(150, 60000), mass=(1, 1e6), area=(0.01, 1e4), fuel=(0, 1e5), years=(0.1, 30), isp=(50, 5000), drop=(1, 100),
              payload=(0.1, 30), kick=(0, 45), early=(-300, 3000), prograde=(-5000, 5000), radial=(-5000, 5000), normal=(-5000, 5000))
WORDS = dict(rocket=set(rocket.ROCKETS), sun=set(scenes.SUN))


def answer(name, query):
    """Run one experiment with the parameters of a web address."""
    fn, args = ACTIONS[name], {}
    for key in inspect.signature(fn).parameters:
        if key not in query:
            continue
        raw = query[key][0]
        if key in WORDS:
            if raw not in WORDS[key]:
                raise ValueError(key)
            args[key] = raw
        elif key == "keep":
            args[key] = raw == "true"
        elif key in ("r", "v"):
            args[key] = tuple(float(x) for x in raw.split(","))
            if len(args[key]) != 3 or not all(map(math.isfinite, args[key])):
                raise ValueError(key)
        else:
            x, (lo, hi) = float(raw), LIMITS[key]
            if not math.isfinite(x):
                raise ValueError(key)
            args[key] = min(max(x, lo), hi)
    return fn(**args)


def compact(x):
    """Seven significant digits are plenty for drawing."""
    if isinstance(x, float):
        return float(f"{x:.7g}") if math.isfinite(x) else None
    if isinstance(x, dict):
        return {k: compact(v) for k, v in x.items()}
    return [compact(v) for v in x] if isinstance(x, (list, tuple)) else x


class Handler(SimpleHTTPRequestHandler):
    def do_GET(self):
        url = urlparse(self.path)
        if not url.path.startswith("/api/"):
            return super().do_GET()
        try:
            body, code = answer(url.path[5:], parse_qs(url.query)), 200
        except (KeyError, ValueError, TypeError, ZeroDivisionError, OverflowError) as err:
            body, code = dict(error=str(err)), 400
        data = json.dumps(compact(body), separators=(",", ":")).encode()
        self.send_response(code)
        self.send_header("Content-Type", "application/json")
        self.send_header("Content-Length", str(len(data)))
        self.end_headers()
        self.wfile.write(data)

    def end_headers(self):
        self.send_header("Cache-Control", "no-cache")
        super().end_headers()

    def log_message(self, *args):
        pass


def serve(port=8000, open_browser=True):
    for p in range(port, port + 20):
        try:
            server = ThreadingHTTPServer(("127.0.0.1", p), partial(Handler, directory=str(WEB)))
            break
        except OSError:
            continue
    else:
        raise SystemExit("No free port found.")
    address = f"http://127.0.0.1:{p}"
    print(f"Orbit Lab is running at {address}\nPress Ctrl+C to stop.", flush=True)
    if open_browser:
        threading.Timer(0.4, webbrowser.open, [address]).start()
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nBye.")
