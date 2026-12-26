"""Download the public data used by the studies.  Files that exist are kept.

    python -m research.fetch_data
"""
import datetime as dt
import pathlib
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor

DATA = pathlib.Path(__file__).resolve().parent.parent / "data"
HORIZONS = "https://ssd.jpl.nasa.gov/api/horizons.api?"
ISS = "https://nasa-public-data.s3.amazonaws.com/iss-coords/current/ISS_OEM/ISS.OEM_J2K_EPH.txt"
EGM96 = ("https://icgem.gfz-potsdam.de/getmodel/gfc/"
         "971b0a3b49a497910aad23cd85e066d4cd9af0aeafe7ce6301a696bed8570be3/EGM96.gfc")
EOP = "https://celestrak.org/SpaceData/EOP-Last5Years.csv"
MAX_DEGREE = 70

def steps(a, b):
    minutes = (dt.datetime.fromisoformat(b) - dt.datetime.fromisoformat(a)).total_seconds() / 60
    return str(int(minutes * 3))


# name: (body, centre, start, stop, step).  All in the J2000 equator frame.
VECTORS = {
    # Mars Orbiter Mission around the Earth, launch to departure
    "mom_earth": ("-3", "500@399", "2013-11-05T10:00", "2013-12-04", "10m"),
    # and around the Sun, departure to arrival
    "mom_sun": ("-3", "500@10", "2013-12-02", "2014-09-24", "6h"),
    "mom_mars": ("-3", "500@499", "2014-09-20", "2014-09-26", "10m"),
    # arrival and the first three orbits of Mars, for the 3D page
    "mom_orbit": ("-3", "500@499", "2014-09-23", "2014-10-04", "5m"),
    # every 20 seconds around each main burn (a bare number asks for that many equal steps)
    **{f"burn_{k}": ("-3", "500@399", a, b, steps(a, b)) for k, (a, b) in enumerate([
        ("2013-11-06T19:35", "2013-11-06T20:05"), ("2013-11-07T20:36", "2013-11-07T21:08"), ("2013-11-08T20:28", "2013-11-08T21:02"),
        ("2013-11-10T20:28", "2013-11-10T20:52"), ("2013-11-11T23:22", "2013-11-11T23:50"), ("2013-11-15T19:46", "2013-11-15T20:12"),
        ("2013-11-30T19:06", "2013-11-30T19:54")], 1)},
    "burn_8": ("-3", "500@499", "2014-09-24T01:34", "2014-09-24T02:24", "150"),
    **{f"{name}_sun": (body, "500@10", "2013-06-01", "2015-03-01", "1d")
       for name, body in {"venus": "299", "earth": "399", "mars": "499", "jupiter": "5", "saturn": "6"}.items()},
    "moon_2013": ("301", "500@399", "2013-11-01", "2014-10-01", "6h"),
    # Sun and Moon for the space station fortnight
    "moon_iss": ("301", "500@399", "2026-12-16", "2027-01-05", "3h"),
    "sun_iss": ("10", "500@399", "2026-12-16", "2027-01-05", "6h"),
}


def download(url, tries=4):
    for k in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=90) as reply:
                return reply.read().decode("utf-8", "replace")
        except OSError as error:
            if k == tries - 1:
                raise
            print("  retrying:", error)
            time.sleep(5 * (k + 1))


def horizons(body, centre, start, stop, step):
    query = dict(format="text", OBJ_DATA="NO", MAKE_EPHEM="YES", EPHEM_TYPE="VECTORS", VEC_TABLE="2",
                 REF_PLANE="FRAME", REF_SYSTEM="ICRF", CSV_FORMAT="YES", OUT_UNITS="KM-S",
                 CENTER=f"'{centre}'", COMMAND=f"'{body}'", START_TIME=f"'{start}'", STOP_TIME=f"'{stop}'",
                 STEP_SIZE=f"'{step}'")
    text = download(HORIZONS + urllib.parse.urlencode(query))
    if "$$SOE" not in text:
        raise RuntimeError(text[-400:])
    return text


def gravity():
    """EGM96 cut at degree 70, which is far more than any of the studies uses."""
    full = DATA / "egm96_full.gfc"
    text = full.read_text() if full.exists() else download(EGM96)
    keep = []
    for line in text.splitlines():
        part = line.split()
        if not part or part[0] != "gfc":
            if part and part[0] in ("earth_gravity_constant", "radius", "tide_system", "norm", "modelname"):
                keep.append(line)
        elif int(part[1]) <= MAX_DEGREE:
            keep.append(" ".join(part[:5]))
    full.unlink(missing_ok=True)
    return "\n".join(keep) + "\n"


def main():
    DATA.mkdir(exist_ok=True)
    jobs = {"iss_oem.txt": lambda: download(ISS), "egm96_70.gfc": gravity, "eop.csv": lambda: download(EOP)}
    jobs |= {f"{name}.txt": (lambda a=args: horizons(*a)) for name, args in VECTORS.items()}
    def save(item):
        name, job = item
        if not (DATA / name).exists():
            (DATA / name).write_text(job())
            print(name)

    with ThreadPoolExecutor(3) as pool:
        list(pool.map(save, jobs.items()))


if __name__ == "__main__":
    main()
