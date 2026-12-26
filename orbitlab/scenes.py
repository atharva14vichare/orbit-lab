"""The experiments of the exhibit, except the rocket launch.  Each returns plain data for the browser."""
import math

from .physics import (DAY, G0, MU, OMEGA, RE, add, circular_speed, cross, density, elements, escape_speed, lat_lon, norm, period,
                      propagate, scale, state, unit)


def one_lap(r, v, oblate=False):
    """Path for one full orbit, or for a while if the satellite escapes."""
    q = elements(r, v)
    T = q["period"] if q["bound"] and q["apogee"] < 60 * RE else 4 * DAY
    return (*propagate(r, v, T, oblate), q)


def cannon(altitude=200.0, speed=7.0):
    """Newton's cannon: fire sideways from a very high mountain, without air."""
    r, v = state(0, 0, 25, 30, 60)
    r, v = scale(unit(r), RE + altitude), scale(unit(v), speed)
    rows, end, q = one_lap(r, v)
    vc, ve = circular_speed(altitude), escape_speed(altitude)
    if end == "impact":
        a, b = unit(rows[0][1:4]), unit(rows[-1][1:4])
        far = RE * math.acos(max(-1, min(1, sum(x * y for x, y in zip(a, b)))))
        if rows[-1][0] > 0.5 * period(RE):
            far = 2 * math.pi * RE - far
        kind, text = "falls", f"It falls back after {rows[-1][0] / 60:.0f} minutes, {far:,.0f} km away."
    elif speed >= ve:
        kind, text = "escapes", "It never comes back. This is faster than escape speed."
    elif abs(speed - vc) < 0.02:
        kind, text = "circle", "A circle. It falls towards the Earth all the time, and the ground curves away just as fast."
    else:
        kind, text = "ellipse", f"An ellipse. It comes back to this point every {q['period'] / 60:,.0f} minutes."
    return dict(path=rows, end=end, elements=q, kind=kind, text=text, circular=vc, escape=ve)


def explore(perigee=420.0, apogee=420.0, inclination=51.6, raan=20.0, argp=0.0, laps=3):
    """An orbit with its ground track.  The Earth's bulge slowly turns the orbital plane."""
    apogee = max(apogee, perigee)
    r, v = state(perigee, apogee, inclination, raan, argp)
    q = elements(r, v)
    T = min(max(laps, 1) * q["period"], 3 * DAY)
    rows, end = propagate(r, v, T, True, points=700)
    i, a, e = math.radians(inclination), q["a"], q["e"]
    from .physics import J2
    turn = -1.5 * J2 * (RE / (a * (1 - e * e))) ** 2 * math.sqrt(MU / a ** 3) * math.cos(i)
    turn = math.degrees(turn) * DAY
    q.update(plane_drift=turn, sun_synchronous=abs(turn - 0.98565) < 0.03, geostationary=abs(q["period"] - 2 * math.pi / OMEGA) < 60 and inclination < .5 and e < .005,
             ground_shift=math.degrees(OMEGA * q["period"]))
    return dict(path=rows, end=end, elements=q, track=[lat_lon(x) for x in rows])


def burn(r, v, prograde=0.0, radial=0.0, normal=0.0):
    """Fire the engine for an instant.  Speed changes are in m/s."""
    f = unit(v)
    n = unit(cross(r, v))
    o = cross(f, n)                 # away from the Earth, in the orbital plane
    v = add(add(add(v, f, prograde / 1000), o, radial / 1000), n, normal / 1000)
    rows, end, q = one_lap(r, v)
    return dict(path=rows, end=end, elements=q)


def hohmann(h1=300.0, h2=35786.0):
    """The cheapest two-burn trip between circular orbits."""
    r1, r2 = RE + h1, RE + h2
    a = (r1 + r2) / 2
    v1, v2 = math.sqrt(MU / r1), math.sqrt(MU / r2)
    vp, va = math.sqrt(MU * (2 / r1 - 1 / a)), math.sqrt(MU * (2 / r2 - 1 / a))
    r, v = state(h1, h1, 20, 30, 0)
    first, _ = propagate(r, v, period(r1), points=200)
    r, v = tuple(first[-1][1:4]), tuple(first[-1][4:7])
    t1 = first[-1][0]
    v = scale(unit(v), norm(v) + vp - v1)
    trip, _ = propagate(r, v, period(a) / 2, points=300, t0=t1)
    r, v = tuple(trip[-1][1:4]), tuple(trip[-1][4:7])
    t2 = trip[-1][0]
    v = scale(unit(v), norm(v) + v2 - va)
    last, _ = propagate(r, v, period(r2), points=300, t0=t2)
    return dict(path=first + trip[1:] + last[1:], parts=[len(first), len(first) + len(trip) - 1], t1=t1, t2=t2,
                dv1=1000 * (vp - v1), dv2=1000 * (v2 - va), total=1000 * (abs(vp - v1) + abs(v2 - va)), hours=(t2 - t1) / 3600)


# Air density at these heights swings by a large factor over the 11-year solar cycle.  The
# factor grows with altitude; these are round numbers, not a space-weather model.
SUN = {"quiet": -1.0, "average": 0.0, "active": 1.0}


def solar_factor(h, sun):
    return 10 ** (SUN[sun] * 0.5 * min(max((h - 150) / 350, 0), 1))


def lifetime(altitude=400.0, mass=500.0, area=4.0, sun="average", keep=False, fuel=20.0, years=10.0, isp=220.0, drop=10.0):
    """Orbit decay by air drag, with or without engine boosts.

    A nearly circular orbit loses height at da/dt = -rho sqrt(mu a) Cd A / m.  With `keep`,
    the satellite climbs back each time it has sunk by `drop` km, until its fuel is gone.
    """
    h, t, m, cd, left = altitude, 0.0, mass, 2.2, fuel if keep else 0.0
    end, rows, boosts, dv_total = years * 365.25 * DAY, [[0.0, h, left]], 0, 0.0
    empty = None
    while t < end and h > 120:
        a = RE + h
        rate = 1e6 * density(h) * solar_factor(h, sun) * math.sqrt(MU * a) * cd * area / m * 1e-3        # km/s
        dt = min(max(0.4 / max(rate, 1e-15), 60.0), end / 400, end - t + 1)
        if keep and left > 0:
            dt = min(dt, 0.25 * drop / max(rate, 1e-15) + 60)
        h, t = h - rate * dt, t + dt
        if keep and left > 0 and h <= altitude - drop:
            dv = circular_speed(h) - circular_speed(altitude)        # total of the two small burns
            use = m * (1 - math.exp(-dv / (isp * G0)))
            rows.append([t / DAY, h, left])
            if use > left:
                left, empty = 0.0, t / DAY
            else:
                left, m, h, boosts, dv_total = left - use, m - use, altitude, boosts + 1, dv_total + 1000 * dv
        rows.append([t / DAY, h, left])
    down = h <= 120
    if len(rows) > 3000:
        rows = rows[::len(rows) // 1500] + [rows[-1]]
    return dict(rows=rows, reentry=t / DAY if down else None, boosts=boosts, dv=dv_total, empty=empty, fuel_left=left)
