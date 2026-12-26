# Orbit Lab

Three small studies in orbital mechanics, checked against NASA and JPL trajectories, and a 3D page that shows the results. The idea goes back to a Python simulation at the ISRO exhibition of Technovanza 2019. This is a new version written from scratch.

![Mangalyaan arriving at Mars](docs/mission.jpg)

## Run it

```
python3 -m orbitlab
```

This opens the 3D page in a browser. It needs only Python 3.9 or later and works offline. Click a burn or a chart to jump to that moment. Space pauses, keys 1 to 7 switch tabs.

To repeat the studies (about 35 minutes on one core, needs numpy and scipy):

```
pip install -r requirements.txt
python -m research.fetch_data
python -m research.mission
python -m research.forces
python -m research.tracking
python -m research.export
python -m unittest
```

NASA replaces its space station file every few days, so a new download gives slightly different numbers in the last two studies.

## What I found

**Mangalyaan's engine burns.** JPL publishes where the spacecraft was, but not when its engine fired. The code propagates each position to the next one without thrust and looks for breaks.

| Burn (IST) | Length, measured | Length, ISRO | Speed change, measured | Speed change, ISRO |
|---|---|---|---|---|
| 7 Nov 2013 | 416.5 s | 416 s | 137.7 m/s | |
| 8 Nov | 570.8 s | 570.6 s | 201.9 m/s | |
| 9 Nov | 707.0 s | 707 s | 271.4 m/s | |
| 11 Nov (engine stopped early) | 87.2 s | | 35.0 m/s | 35 m/s |
| 12 Nov | 303.1 s | 303.8 s | 124.9 m/s | 124.9 m/s |
| 16 Nov | 241.9 s | 243.5 s | 101.5 m/s | |
| 1 Dec, leaving Earth | 1329.2 s | 1329 s | 648.1 m/s | 648 m/s |
| 11 June 2014, correction | | 16 s | 1.59 m/s | 1.577 m/s |
| 24 Sept 2014, Mars arrival | 1393.8 s | 1388.67 s | 1098.9 m/s | 1099 m/s |

The flown dates cost 7 m/s more than the cheapest ones in the 2013 launch window.

**How much physics a prediction needs.** Each force model learns one day of the space station's path and then predicts on its own. On day 2 a point-mass Earth is off by 658 km, a model without air drag by 5.4 km, and the full model by 14 m. By day 8 the full model is off by 6.7 km, mostly because NASA's own drag changes by 15% around day 3.

**Whether error bars can be trusted.** Seven ground stations track the satellite with noisy measurements. Least squares passes its usual test, yet claims 0.4 m when it is 1.4 to 2.5 m off. A Kalman filter that allows for imperfect physics comes much closer, but its real errors are still about 40% larger than it claims.

Methods, checks and limits are in [NOTES.md](NOTES.md).

## Limits

- JPL's file seems to be built with a model of each burn, so the table tests my method. It is not independent proof of what the engine did.
- The tracking measurements are simulated from NASA's trajectory. They are not real station data.
- NASA's space station file is a prediction, not a measurement.
- The Launch, Manoeuvres, Orbit lifetime and Orbit types tabs use simpler physics and rounded public rocket data. The PSLV there carries more than the real one.

## Sources

Trajectories: [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/), [NASA ISS ephemeris](https://nasa-public-data.s3.amazonaws.com/iss-coords/current/ISS_OEM/ISS.OEM_J2K_EPH.txt). Gravity: EGM96 from [ICGEM](https://icgem.gfz-potsdam.de/). Earth rotation: [CelesTrak](https://celestrak.org/SpaceData/).
ISRO figures as reported by Business Standard ([9 Nov](https://business-standard.com/amp/article/current-affairs/mars-misson-third-midnight-manoeuver-successful-113110900190_1.html), [12 Nov](https://www.business-standard.com/article/news-ians/mars-orbiter-raised-to-over-1-lakh-km-113111200062_1.html), [16 Nov](https://business-standard.com/amp/article/pti-stories/isro-performs-last-orbit-raising-manoeuvre-on-its-mars-mission-113111600105_1.html), [1 Dec](https://www.business-standard.com/article/news-ians/india-s-mars-orbiter-heading-towards-mars-fourth-lead-113120200547_1.html)), [Zee News](https://zeenews.india.com/news/space/mars-orbiter-mission-second-orbit-raising-manoeuvre-completed_888578.html/amp), [UPI](https://www.upi.com/Science_News/Technology/2013/11/11/Indian-space-agency-Mars-mission-4th-orbit-maneuver-successful/71681384228380/), [Spaceflight Now](https://spaceflightnow.com/pslv/c25/131111update), [The Planetary Society](https://planetary.org/articles/06110834-mars-orbiter-mission-update) and [ScienceDaily](https://sciencedaily.com/releases/2014/09/140924102520.htm).
Page: [three.js](https://threejs.org) (MIT) with its night, cloud and water maps. Earth surface: NASA Blue Marble. Mars surface: [NASA 3D Resources](https://github.com/nasa/NASA-3D-Resources).

MIT [license](LICENSE) for the code in this project. three.js, the maps and the trajectory data belong to their sources above.
