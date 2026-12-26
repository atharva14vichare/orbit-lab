"""Readers for the downloaded files.  Times are seconds past J2000 in TT (TDB is treated as TT)."""
import datetime as dt
import functools

import numpy as np
from scipy.interpolate import CubicHermiteSpline

from .fetch_data import DATA

J2000 = dt.datetime(2000, 1, 1, 12)
TT_MINUS_UTC = {2013: 67.184, 2014: 67.184, 2015: 67.184, 2026: 69.184, 2027: 69.184}


def tt(when):
    """TT seconds past J2000 of a UTC datetime."""
    return (when - J2000).total_seconds() + TT_MINUS_UTC[when.year]


def utc(t, year=2013):
    return J2000 + dt.timedelta(seconds=t - TT_MINUS_UTC[year])


@functools.cache
def horizons(name):
    """JPL Horizons vectors: times, positions (km), velocities (km/s)."""
    text = (DATA / f"{name}.txt").read_text().split("$$SOE")[1].split("$$EOE")[0]
    rows = [line.split(",") for line in text.strip().splitlines()]
    # The calendar column is used because the Julian date is rounded to 0.1 ms, which is 0.4 m near perigee.
    t = np.array([(dt.datetime.strptime(r[1].strip()[5:-5], "%Y-%b-%d %H:%M:%S") - J2000).total_seconds()
                  + float("0" + r[1].strip()[-5:]) for r in rows])
    s = np.array([[float(x) for x in r[2:8]] for r in rows])
    return t, s[:, :3], s[:, 3:]


@functools.cache
def curve(name):
    """Smooth position of a body as a function of time."""
    return CubicHermiteSpline(*horizons(name))


def station_ephemeris():
    """NASA's trajectory of the space station: times (TT), positions, velocities in J2000."""
    t, s = [], []
    for line in (DATA / "iss_oem.txt").read_text().splitlines():
        part = line.split()
        if len(part) == 7 and part[0][:2] == "20":
            t.append(tt(dt.datetime.fromisoformat(part[0])))
            s.append([float(x) for x in part[1:]])
    t, keep = np.unique(t, return_index=True)
    s = np.array(s)[keep]
    return t, s[:, :3], s[:, 3:]


@functools.cache
def ut1_table():
    rows = [line.split(",") for line in (DATA / "eop.csv").read_text().splitlines()[1:]]
    rows = [(float(r[1]), float(r[4])) for r in rows if r[4]]
    return np.array(rows).T


@functools.cache
def gravity(degree):
    """Unnormalised EGM96 coefficients C[n, m], S[n, m]."""
    from math import factorial
    C, S = np.zeros((degree + 1, degree + 1)), np.zeros((degree + 1, degree + 1))
    for line in (DATA / "egm96_70.gfc").read_text().splitlines():
        part = line.split()
        if part[0] == "gfc" and int(part[1]) <= degree:
            n, m = int(part[1]), int(part[2])
            k = ((2 - (m == 0)) * (2 * n + 1) * factorial(n - m) / factorial(n + m)) ** 0.5
            C[n, m], S[n, m] = k * float(part[3]), k * float(part[4])
    return C, S
