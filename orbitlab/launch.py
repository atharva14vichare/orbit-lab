"""Rocket launch from Sriharikota to orbit.

A point mass with staged engines, drag, a round rotating Earth and simple guidance:
straight up, a small tilt, a gravity turn, then closed-loop steering to the target height
and speed.  Vehicle numbers are rounded from public figures and thrusts are averages over each
burn, so treat them as realistic and not as exact.
"""
import math
from functools import lru_cache

from .physics import G0, MU, OMEGA, RE, add, cross, density, dot, elements, norm, propagate, scale, unit

SITE = (13.72, 80.23)       # Satish Dhawan Space Centre: latitude, longitude

# Stage: name, propellant [t], dry mass [t], thrust in vacuum [kN], specific impulse in vacuum [s], exit area [m^2]
ROCKETS = {
    "PSLV": dict(title="PSLV-XL", diameter=2.8, height=44, fairing=1.15,
                 boosters=("Strap-on boosters", 73.2, 12.0, 3700, 262, 3.0), delay=0.0,
                 stages=[("First stage", 138.0, 30.2, 3500, 269, 6.5), ("Second stage", 41.5, 5.3, 804, 293, 0),
                         ("Third stage", 7.6, 1.1, 250, 295, 0), ("Fourth stage", 2.5, 0.9, 14.6, 308, 0)]),
    "LVM3": dict(title="LVM3", diameter=5.0, height=43.5, fairing=2.4,
                 boosters=("S200 boosters", 410.0, 62.0, 8600, 274, 16.0), delay=108.0,
                 stages=[("Core stage", 116.0, 9.5, 1600, 293, 0), ("Cryogenic stage", 28.0, 5.5, 200, 443, 0)]),
}


def fly(rocket="LVM3", payload=8.0, altitude=300.0, apogee=None, inclination=20.0, kick=5.0, early=0.0, dt=0.5, record=True):
    """One launch.  kick: tilt [deg] at 60 m/s.  early: stop the last burn this many m/s too soon."""
    R = ROCKETS[rocket]
    apogee = max(apogee or altitude, altitude)
    lat, lon = map(math.radians, SITE)
    inc = max(math.radians(inclination), abs(lat) + 1e-4)
    r = scale((math.cos(lat) * math.cos(lon), math.cos(lat) * math.sin(lon), math.sin(lat)), RE + 0.01)
    spin = (0.0, 0.0, OMEGA)
    v = cross(spin, r)
    # Normal of the target plane: contains the launch site, northbound or southbound (polar flights go south).
    south = inclination > 60
    up = unit(r)
    east = unit(cross((0, 0, 1), up))
    north = cross(up, east)
    az = math.asin(max(-1, min(1, math.cos(inc) / math.cos(lat))))
    if south:
        az = math.pi - az
    plane = unit(cross(up, add(scale(north, math.cos(az)), scale(east, math.sin(az)))))
    rt, at = RE + altitude, RE + (altitude + apogee) / 2
    vt = math.sqrt(MU * (2 / rt - 1 / at))                      # speed needed at burnout
    E_t = -MU / (2 * at)
    flow = lambda s: s[3] / (s[4] * G0 * 1000)                  # kN / (m/s) = t/s
    boost, stages = R["boosters"], R["stages"]
    fb, k, fuel, fair, t = boost[1], 0, stages[0][1], R["fairing"], 0.0
    area = math.pi * R["diameter"] ** 2 / 4 * 1.6
    rows, events, debris, qmax, tilted, turning, ended = [], [(0.0, "Lift-off", "")], [], (0, 0), False, True, None
    wait = 0.0                                                  # coast during stage separation
    base = lambda j: sum(s[1] + s[2] for s in stages[j + 1:]) + payload
    n, step, gap = 0, dt, 1e9
    while t < 2400:
        dt = step
        d = norm(r); h = d - RE; up = scale(r, 1 / d)
        s = stages[k]
        m = base(k) + s[2] + fuel + fair + (fb + boost[2] if fb is not None else 0)
        air = add(v, cross(spin, r), -1)
        rel = norm(air); rho = density(h) if h < 200 else 0.0
        q = 0.5 * rho * (rel * 1000) ** 2 / 1000                # kPa
        if q > qmax[0]: qmax = (q, t)
        core = (fb is None or t >= R["delay"]) and fuel > 0 and wait <= 0
        F = mdot = 0.0
        p = 101.3 * rho / 1.225                                 # rough pressure [kPa]
        if core: F += s[3] - p * s[5]; mdot += flow(s)
        if fb: F += boost[3] - p * boost[5]; mdot += flow(boost)
        vr = dot(v, up); vh = add(v, up, -vr); speed = norm(v)
        # --- steering
        if fb is not None or (k == 0 and rocket == "PSLV") or h < 45:
            if rel < 0.06: aim = up
            elif not tilted:
                tilted = True; t_tilt = t; aim = up
                events.append((t, "Pitch-over", f"{kick:.1f}°"))
            if tilted:
                head = cross(plane, up)
                c, sn = math.cos(math.radians(kick)), math.sin(math.radians(kick))
                aim = add(scale(up, c), head, sn) if t < t_tilt + 12 else unit(air)
        else:
            A = F / m if F else 1e-6                            # kN/t = m/s^2
            head = cross(plane, up)
            need = add(scale(head, vt), vh, -1)
            gap = norm(need) * 1000
            if k >= len(stages) - 2 and gap < 40: dt = min(dt, 0.1)         # stop the engine precisely
            # time to go, stage by stage
            T, left, mm, ff = 0.0, gap, m, fuel
            for j in range(k, len(stages)):
                sj = stages[j]; c = sj[4] * G0 * 1000
                if j > k: mm = base(j) + sj[1] + sj[2]; ff = sj[1]
                can = c * math.log(mm / (mm - ff)) if ff > 0 else 0
                if can >= left or j == len(stages) - 1:
                    T += mm * (1 - math.exp(-min(left, can) / c)) / flow(sj); break
                T += ff / flow(sj); left -= can
            T = max(T, 12.0)
            ar = 6000 * (rt - d) / T ** 2 - 4000 * vr / T + 1000 * (MU / d ** 2 - dot(vh, vh) / d)
            sn = max(-0.6, min(0.9, ar / A)) if F else 0.0
            aim = add(scale(unit(need), math.sqrt(1 - sn * sn)), up, sn)
        if record and (not rows or t - rows[-1][0] >= 1.99):
            pitch = math.degrees(math.asin(max(-1, min(1, dot(aim, up)))))
            rows.append([t, *r, *v, h, speed, m, q, F / (m * 9.80665), pitch, k + (0 if fb is None else -1)])
        # --- move
        drag = scale(air, -0.5 * rho * rel * 0.45 * area / m)             # km/s^2, with m in tonnes
        g = scale(up, -MU / d ** 2)
        acc = add(add(g, drag), aim, F / m / 1000)
        vm = add(v, acc, dt / 2)
        rn = add(r, vm, dt)
        g2 = scale(rn, -MU / norm(rn) ** 3)
        acc2 = add(add(g2, drag), aim, F / m / 1000)
        r, v = rn, add(v, add(acc, acc2), dt / 2)
        if norm(r) < RE + 0.01:
            if t < 5: r = scale(unit(r), RE + 0.01); v = cross(spin, r)
            else: ended = "impact"; break
        t += dt; n += 1; wait -= dt
        if core: fuel -= flow(s) * dt
        if fb is not None:
            fb -= flow(boost) * dt
            if fb <= 0:
                events.append((t, f"{boost[0]} separate", f"{h:.0f} km")); fb = None
                debris.append((t, r, v))
        if fair and h > 115:
            fair = 0.0; events.append((t, "Fairing separation", f"{h:.0f} km"))
        E = dot(v, v) / 2 - MU / norm(r)
        # stop when the speed is right (or `early` m/s too soon)
        if (E + norm(v) * early / 1000 >= E_t or gap < early + 1) and k >= len(stages) - 2:
            events.append((t, "Engine cut-off", f"{norm(v):.2f} km/s")); ended = "orbit"; break
        if fuel <= 0 and wait <= 0:
            if k == len(stages) - 1:
                events.append((t, "Propellant depleted", f"{norm(v):.2f} km/s")); ended = "empty"; break
            debris.append((t, r, v)); k += 1; fuel = stages[k][1]; wait = 2.0
            events.append((t, f"{stages[k - 1][0]} separates", f"{stages[k][0].lower()} ignition"))
    e = elements(r, v)
    if record:
        rows.append([t, *r, *v, norm(r) - RE, norm(v), base(k) + stages[k][2] + max(fuel, 0), 0, 0, 0, k])
    ok = ended == "orbit" and e["bound"] and e["perigee"] > 150 and abs(e["perigee"] - altitude) < 40
    return dict(rows=rows, events=events, debris=debris, qmax=qmax, end=ended, t=t, r=r, v=v, elements=e, ok=ok,
                stable=e["bound"] and e["perigee"] > 120, spare=max(fuel, 0) if ended == "orbit" else 0.0)


@lru_cache(maxsize=256)
def best_kick(rocket, payload, altitude, apogee, inclination):
    """Try several tilts, as a mission planner would.  Accuracy comes first, then spare fuel."""
    def score(k):
        f = fly(rocket, payload, altitude, apogee, inclination, k, dt=1.0, record=False)
        # Up to 7 km off counts as on target.  Beyond that, accuracy matters more than spare fuel: the steepest tilts
        # leave a little more of it, but the last stage then has no time to round off the orbit.
        miss = -max(0, abs(f["elements"]["perigee"] - altitude) - 7) if f["stable"] else 0
        return (f["ok"], f["stable"], miss, f["spare"], f["elements"]["perigee"] if f["end"] != "impact" else -RE)
    seen = {}
    def rate(k):
        if k not in seen: seen[k] = score(k)
        return seen[k]
    k = max((1 + 1.5 * j for j in range(18)), key=rate)
    for d in (-0.8, -0.4, 0.4, 0.8): rate(k + d)
    ranked = sorted(seen, key=rate, reverse=True)
    # Take the best tilt that still works when it is half a degree off, so the result does not hang on a knife edge.
    return next((k for k in ranked if rate(k)[0] and rate(k - 0.5)[0] and rate(k + 0.5)[0]), ranked[0])


def launch(rocket="LVM3", payload=8.0, altitude=300.0, apogee=None, inclination=20.0, kick=None, early=0.0):
    auto = best_kick(rocket, payload, altitude, apogee, inclination)
    f = fly(rocket, payload, altitude, apogee, inclination, auto if kick is None else kick, early)
    e = f["elements"]
    after, end = propagate(f["r"], f["v"], min(e["period"], 90000) if e["bound"] else 90000, points=300, t0=f["t"])
    falls = [propagate(r, v, 1500, points=60, t0=t)[0] for t, r, v in f["debris"]] if f["debris"] else []
    if f["ok"]: text = "Target orbit reached."
    elif end == "impact": text = "Suborbital. Horizontal velocity is too low and the vehicle falls back."
    elif not f["stable"]: text = "Perigee is inside the atmosphere. The orbit decays within hours."
    elif f["end"] == "empty": text = "Orbit reached, off target. Propellant ran out before cut-off."
    else: text = "Orbit reached, off target."
    return dict(rows=f["rows"], after=after, after_end=end, debris=[[row[:4] for row in p] for p in falls], events=f["events"], qmax=f["qmax"],
                elements=e, ok=f["ok"], stable=f["stable"], end=f["end"], spare=f["spare"], kick=auto if kick is None else kick, auto_kick=auto, text=text,
                stages=[ROCKETS[rocket]["boosters"][0]] + [s[0] for s in ROCKETS[rocket]["stages"]])
