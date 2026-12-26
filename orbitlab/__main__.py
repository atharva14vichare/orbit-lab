import argparse

from .server import serve

ap = argparse.ArgumentParser(prog="orbitlab", description="Interactive orbital mechanics in your browser.")
ap.add_argument("--port", type=int, default=8000)
ap.add_argument("--no-browser", action="store_true", help="only start the server")
a = ap.parse_args()
serve(a.port, not a.no_browser)
