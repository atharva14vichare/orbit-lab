"""Orbital mechanics around the Earth, in plain Python.

Units are km, s and kg.  Positions are in an inertial frame with z through the North Pole.
At t = 0 the Greenwich meridian points along +x.
"""
import math

MU = 398600.4418          # G * mass of the Earth [km^3/s^2]
RE = 6378.137             # equatorial radius [km]
J2 = 1.08262668e-3        # oblateness
OMEGA = 7.2921159e-5      # rotation rate [rad/s]
G0 = 9.80665e-3           # standard gravity [km/s^2]
DAY = 86400.0

# Air density: base altitude [km], density there [kg/m^3], scale height [km] (Vallado, Table 8-4).
AIR = [(0, 1.225, 7.249), (25, 3.899e-2, 6.349), (30, 1.774e-2, 6.682), (40, 3.972e-3, 7.554), (50, 1.057e-3, 8.382),
       (60, 3.206e-4, 7.714), (70, 8.770e-5, 6.549), (80, 1.905e-5, 5.799), (90, 3.396e-6, 5.382), (100, 5.297e-7, 5.877),
       (110, 9.661e-8, 7.263), (120, 2.438e-8, 9.473), (130, 8.484e-9, 12.636), (140, 3.845e-9, 16.149), (150, 2.070e-9, 22.523),
       (180, 5.464e-10, 29.740), (200, 2.789e-10, 37.105), (250, 7.248e-11, 45.546), (300, 2.418e-11, 53.628), (350, 9.518e-12, 53.298),
       (400, 3.725e-12, 58.515), (450, 1.585e-12, 60.828), (500, 6.967e-13, 63.822), (600, 1.454e-13, 71.835), (700, 3.614e-14, 88.667),
       (800, 1.170e-14, 124.64), (900, 5.245e-15, 181.05), (1000, 3.019e-15, 268.0)]


def dot(a, b): return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
def cross(a, b): return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])
def add(a, b, k=1.0): return (a[0] + k * b[0], a[1] + k * b[1], a[2] + k * b[2])
def scale(a, k): return (a[0] * k, a[1] * k, a[2] * k)
def norm(a): return math.sqrt(dot(a, a))
def unit(a): return scale(a, 1 / norm(a))


def density(h):
    """Air density [kg/m^3] at altitude h [km], for average solar activity."""
    row = AIR[0]
    for r in AIR:
        if h < r[0]:
            break
        row = r
    return row[1] * math.exp(-(max(h, 0) - row[0]) / row[2])


def gravity(r, oblate=False):
    d = norm(r)
    k = -MU / d ** 3
    if not oblate:
        return scale(r, k)
    z2 = 5 * (r[2] / d) ** 2
    q = 1.5 * J2 * (RE / d) ** 2
    return (k * r[0] * (1 - q * (z2 - 1)), k * r[1] * (1 - q * (z2 - 1)), k * r[2] * (1 - q * (z2 - 3)))


def circular_speed(h): return math.sqrt(MU / (RE + h))
def escape_speed(h): return math.sqrt(2 * MU / (RE + h))
def period(a): return 2 * math.pi * math.sqrt(a ** 3 / MU)


def elements(r, v):
    """Shape and orientation of the orbit through position r with velocity v."""
    d, s2 = norm(r), dot(v, v)
    h = cross(r, v)
    ecc = add(scale(cross(v, h), 1 / MU), scale(r, -1 / d))
    e, energy = norm(ecc), s2 / 2 - MU / d
    p = dot(h, h) / MU
    out = dict(e=e, inclination=math.degrees(math.acos(max(-1, min(1, h[2] / max(norm(h), 1e-12))))), perigee=p / (1 + e) - RE, speed=math.sqrt(s2), altitude=d - RE)
    bound = energy < 0 and e < 1
    a = -MU / (2 * energy) if bound else None
    out.update(bound=bound, a=a, apogee=a * (1 + e) - RE if bound else None, period=period(a) if bound else None)
    return out


def state(perigee, apogee, inc=0.0, raan=0.0, argp=0.0):
    """Position and velocity at perigee.  Altitudes in km, angles in degrees."""
    rp, ra = RE + perigee, RE + apogee
    v = math.sqrt(2 * MU * ra / (rp * (rp + ra)))
    i, O, w = (math.radians(x) for x in (inc, raan, argp))
    P = (math.cos(O) * math.cos(w) - math.sin(O) * math.sin(w) * math.cos(i),
         math.sin(O) * math.cos(w) + math.cos(O) * math.sin(w) * math.cos(i), math.sin(w) * math.sin(i))
    Q = (-math.cos(O) * math.sin(w) - math.sin(O) * math.cos(w) * math.cos(i),
         -math.sin(O) * math.sin(w) + math.cos(O) * math.cos(w) * math.cos(i), math.cos(w) * math.sin(i))
    return scale(P, rp), scale(Q, v)


def propagate(r, v, duration, oblate=False, far=60 * RE, points=500, t0=0.0):
    """Fly freely until the time is up, the ground is hit, or the satellite is far away.

    Runge-Kutta 4 with a step tied to the local orbital time scale, so that fast passages
    near the Earth get short steps.  Returns rows [t, x, y, z, vx, vy, vz] and the ending.
    """
    rows, t, end = [[t0, *r, *v]], 0.0, "time"
    gap, next_t = duration / points, duration / points
    while t < duration - 1e-9:
        h = min(0.012 * math.sqrt(norm(r) ** 3 / MU) * 2, duration - t)
        def f(q): return gravity(q, oblate)
        a1 = f(r); r2 = add(r, v, h / 2); v2 = add(v, a1, h / 2)
        a2 = f(r2); r3 = add(r, v2, h / 2); v3 = add(v, a2, h / 2)
        a3 = f(r3); r4 = add(r, v3, h); v4 = add(v, a3, h)
        a4 = f(r4)
        rn = tuple(r[k] + h / 6 * (v[k] + 2 * v2[k] + 2 * v3[k] + v4[k]) for k in range(3))
        vn = tuple(v[k] + h / 6 * (a1[k] + 2 * a2[k] + 2 * a3[k] + a4[k]) for k in range(3))
        d0, d1 = norm(r), norm(rn)
        if d1 < RE:                                  # stop at the surface, not below it
            s = (d0 - RE) / max(d0 - d1, 1e-9)
            r, v, t = add(scale(r, 1 - s), rn, s), add(scale(v, 1 - s), vn, s), t + s * h
            rows.append([t0 + t, *r, *v])
            end = "impact"
            break
        r, v, t = rn, vn, t + h
        if t >= next_t or t >= duration - 1e-9:
            rows.append([t0 + t, *r, *v])
            next_t = t + gap
        if d1 > far:
            end = "far"
            if rows[-1][0] != t0 + t:
                rows.append([t0 + t, *r, *v])
            break
    return rows, end


def lat_lon(row):
    """Point on the ground below a trajectory row, in degrees."""
    t, x, y, z = row[:4]
    lon = math.degrees(math.atan2(y, x) - OMEGA * t)
    return math.degrees(math.asin(z / math.sqrt(x * x + y * y + z * z))), (lon + 180) % 360 - 180
