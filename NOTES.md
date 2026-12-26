# Methods and checks

## Force model (`research/dynamics.py`)

- Gravity: EGM96 to degree and order 36, Cunningham recursion.
- Sun and Moon as point masses, positions from JPL.
- Drag: Harris-Priester density for mean solar activity, atmosphere turning with the Earth, one ballistic coefficient CdA/m fitted to the data.
- Frame: IAU 1976 precession, the largest IAU 1980 nutation terms, measured UT1. No polar motion.
- Left out: solid tides, relativity, and sunlight pressure near the Earth.
- Integrator: DOP853, relative tolerance 1e-12, which leaves about 6 cm of error after a day.

Checks: the acceleration equals the slope of the potential to 1e-11 km/s². Starting from any row of NASA's file, the next row (4 minutes later) is matched to 0.7 mm in the median and 3.1 mm at worst.

## Study 1: burns from a trajectory (`research/mission.py`)

1. Each row of JPL's file is propagated to the next without thrust. Quiet steps agree to about 2 cm over 10 minutes near the Earth.
2. A push dv during a step of length h can move the craft by about dv × h at most. A larger miss in position cannot be a burn. These cases are places where two pieces of JPL's file were joined, and there are several.
3. Around each main burn the positions are taken every 20 seconds, and the thrust is read from each step. The first and last steps are only partly under thrust, which gives the start and the end.

What went wrong on the way: my first version fitted a constant-thrust burn to rows 10 minutes apart. It missed the Mars arrival by 12 km. The finer data showed a 31 km join two minutes after the burn, hidden inside one 10-minute step.

Other results:

- Exhaust speed is 2980 to 3090 m/s, from how fast the acceleration grows as the tank empties.
- In the seven Earth burns the thrust is constant to 0.3%. That is tidier than a real engine, so the file most likely contains modelled burns, perhaps based on ISRO's own figures.
- During the Mars arrival the thrust falls by about 23%, if the exhaust speed is the same as in the departure burn. A falling tank pressure would do this. I have not found a source that confirms it.
- Reports disagree on the length of the arrival burn (1388.67 s, or 24 min 14 s). The trajectory gives 1394 s, close to the first.
- The arrival burn starts at 07:17:32 IST and the 12 November burn at 05:03:50 IST, both the reported second.

Sunlight pressure during the cruise is estimated from the leftover acceleration before the June 2014 correction. It is about 90 nm/s² at the Earth's distance, but single values scatter by 80%. After that correction the positions and speeds in the file no longer agree with each other to this level. The effect on the recovered corrections is a few mm/s.

The Mars orbit view uses JPL positions from 23 September to 4 October 2014. The dashed path starts from the last position before the arrival burn and is propagated with the engine off. It passes Mars at 511 km and leaves. After the burn, one orbit takes 72.7 hours.

The launch window uses Lambert's problem for 91 departure days and 106 arrival days, from the parking orbit MOM had to the Mars orbit it reached, with instant burns. On the flown dates it gives a launch energy of 9.74 km²/s² (flown: 9.77) and an arrival speed of 3.15 km/s (flown: 3.15).

## Study 2: force models (`research/forces.py`)

Each model is fitted to the first day and then runs freely.

| Gravity degree | Fit, day 1 | Miss, day 3 |
|---|---|---|
| 2 | 405 m | 2.7 km |
| 8 | 74 m | 1.7 km |
| 20 | 20 m | 2.1 km |
| 28 | 8 m | 0.57 km |
| 36 | 1.9 m | 28 m |
| 50 | 13 m | 0.34 km |

The best degree is 36, and 50 is worse. The likely reason is that NASA's file was made with a 36 × 36 field. So the 14 m on day 2 says how well I reproduce NASA's calculation. It does not say how well I know where the station is.

The miss grows quickly after day 3. I first suspected an engine burn and searched for one with the method of study 1. There is none. Fitting the drag for each day alone shows two steps in NASA's file, about +15% around 21 December and −16% around 29 December 2026. The spacing of the rows in the file changes on the same days. A change in the assumed shape or mass of the station would explain it, but I cannot confirm that.

## Study 3: orbit determination (`research/tracking.py`)

Seven stations measure range (10 m noise) and range rate (5 mm/s noise) every 20 seconds above 10° elevation, for one day. The satellite follows NASA's file and the estimator uses my force model, so there is a real, if small, model error. 200 noise draws per case.

The test is the normalised error squared (NEES) for position and velocity. It averages 6 when the error bars are right.

| | Real error | Claimed | NEES |
|---|---|---|---|
| Least squares, 7 separate days | 1.4 to 2.5 m | 0.35 to 0.42 m | 241 to 6689 |
| Kalman filter, 7 separate days | 1.9 to 12 m | 1.9 to 12.6 m | 6.0 to 20.8, mean 12.0 |

- Least squares has chi-squared per degree of freedom of 1.05 to 1.10 on all seven days. The residuals look fine and the error bars are still wrong.
- The filter's noise strength is chosen by maximum likelihood from the measurements of the *other* six days, and the truth is used only for the final score.
- A mean NEES of 12.0 means the real errors are about 41% larger than claimed, so the error bars are about 29% too small.
- As a check, with my force model as the truth too, least squares gives a NEES of 6.1. So the large values come from the physics, not from the estimator.
- That check first gave 25. The integrator tolerance was 1e-10, which let the orbit drift by 5.6 m in a day. At 1e-12 the problem is gone. A test now guards this.
- I expected a slowly drifting drag coefficient to fix this. The measurements gave it no support (best strength zero), so it is not used.
- With drag switched off, least squares is off by 215 m and claims 0.4 m. The filter is off by 37 m and claims 26 m.

Not modelled: signal travel time, the atmosphere's delay, station position errors and measurement biases. The filter is linearised about the least-squares orbit.
