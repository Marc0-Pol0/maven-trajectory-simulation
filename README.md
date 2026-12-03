# Hohmann transfers and the MAVEN trajectory to Mars

Numerical simulation of spacecraft transfer orbits with a velocity-Verlet integrator written from scratch, validated on a two-body Hohmann transfer and then applied to NASA's MAVEN probe on its way to Mars, using JPL ephemerides.

![MAVEN trajectory with the launch speed found by bisection](docs/figures/maven_bisection.png)

## Context

- **What:** TIPE (*Travail d'Initiative Personnelle Encadré*), the individual research project of the French *classes préparatoires* entrance exams, presented at the ENS exams in 2021.
- **Where:** MP\* class, Lycée Louis-le-Grand, Paris, 2020–2021.
- **Who:** solo project. All the code, the report and the slides are my own. The code relies on numpy and matplotlib, and on [`jplephem`](https://github.com/brandon-rhodes/python-jplephem) to read the JPL DE421 planetary ephemeris.
- **Question:** to what extent can the Hohmann transfer model reproduce the trajectory of a space mission towards an asteroid? The motivating application is asteroid mining.

The original report and slides (in French) are in [`docs/report.pdf`](docs/report.pdf) and [`docs/slides.pdf`](docs/slides.pdf). The code was refactored and translated to English for publication, and it gives the same results as the original code.

## What it does

1. **Two-body validation.** Simulates a satellite leaving a low Earth orbit for the geostationary orbit, for burns below, at and above the Hohmann Δv. It then sweeps the burn and compares the apoapsis distance reached with the analytic Hohmann formula.
2. **Three-body problem: MAVEN.** MAVEN was launched on 18 Nov 2013 and reached Mars on 22 Sep 2014. The simulation reads the Sun, Earth and Mars from the JPL DE421 ephemeris and integrates the probe under their combined gravity with one-hour steps over 310 days.
3. **Launch speed search.** Scans the launch speed and starting point, finds a window where the arrival distance depends smoothly on the speed, and bisects on the launch speed until the probe reaches Mars' orbit.

## Technical highlights

- **Velocity-Verlet integration** ([`trajectory/physics.py`](trajectory/physics.py)). The scheme is second order and symplectic. The report shows that explicit Euler gains energy at every step under a central force, while Verlet's per-step energy error is O(h³) and changes sign, so long orbital integrations stay stable.
- **Validation before use.** The integrator is checked against the closed-form Hohmann Δv before it is trusted on a problem with no analytic solution.
- **Ephemeris-driven restricted three-body model** ([`trajectory/maven.py`](trajectory/maven.py)). The planets follow real JPL positions at each step, and only the probe is integrated. A general N-body version for the whole solar system is in [`trajectory/solar_system.py`](trajectory/solar_system.py).
- **Sensitivity analysis and root finding.** The simulation maps how the outcome depends on the initial conditions, then runs a bisection on the launch speed inside a well-behaved window.

## Getting started

Requires Python 3 (tested with 3.14).

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
curl -o data/de421.bsp https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de421.bsp   # 16 MB, JPL DE421 ephemeris

python -m trajectory maven-bisection          # run one experiment, save its figure to docs/figures/ and show it
python -m trajectory all --no-show            # regenerate every figure
python -m trajectory --help                   # list the experiments
```

Running all the experiments takes about a minute and a half.

## Results

**The integrator matches theory on the two-body problem.** Burns below and above the Hohmann Δv miss the geostationary orbit, and the Hohmann burn reaches it. Across the sweep, the simulated burn needed to reach each apoapsis distance falls exactly on the analytic curve.

<p>
  <img src="docs/figures/hohmann_transfer.png" width="49%" alt="Two-body transfer for three burns">
  <img src="docs/figures/hohmann_dv.png" width="49%" alt="Simulated vs analytic delta-v">
</p>

**Earth's gravity breaks the one-body model.** Launched at the one-body Hohmann speed (32,560 m/s heliocentric), the probe is held back by the Earth and ends up on an orbit inside the Earth's own. A launch 1.75× faster overshoots Mars' orbit.

<img src="docs/figures/maven_max.png" width="60%" alt="MAVEN launched at the Hohmann speed and 1.75x faster">

**The trajectory is highly sensitive to initial conditions.** Varying the launch speed or the starting point gives trajectories that change irregularly from one value to the next. Restricting the search to 54,300–54,900 m/s gives a window where the arrival distance varies smoothly, so a bisection can be run there.

<p>
  <img src="docs/figures/maven_speed_scan.png" width="49%" alt="Trajectories for several launch speeds">
  <img src="docs/figures/maven_position_scan.png" width="49%" alt="Trajectories for several starting points">
</p>
<img src="docs/figures/maven_speed_window.png" width="60%" alt="Trajectories in the search window">

**Bisection result.** The launch speed that brings the probe to Mars' orbital distance is about 54,500 m/s, roughly 1.7× the one-body Hohmann value. The simulated probe reaches Mars' orbit while trailing the planet (top figure).

**Conclusion of the study.** The Hohmann model holds analytically around a single body, and the numerical method works for near-circular planetary orbits. Asteroid orbits are far more eccentric and inclined than Mars' orbit, so given the sensitivity found for MAVEN, the study concludes that a reliable numerical Hohmann transfer to an asteroid needs more than this model.

## Repository structure

```
trajectory/
  physics.py        gravity and the velocity-Verlet step
  ephemeris.py      JPL DE421 access (Sun, planets)
  hohmann.py        two-body LEO → GEO experiments
  maven.py          Earth → Mars (MAVEN) experiments and bisection
  solar_system.py   general N-body integration of the solar system
  __main__.py       command-line interface
data/               ephemeris file goes here (not tracked)
docs/
  figures/          figures generated by the code
  report.pdf        TIPE report (French)
  slides.pdf        presentation slides (French)
  latex/            LaTeX sources of the report and slides
```

## References

- S. Ieva et al., *Low Delta-V near-Earth asteroids: A survey of suitable targets for space missions*, Astronomy & Astrophysics 569, 2014.
- M. Murphy, *Delta-V to near-Earth asteroids: An examination of the Shoemaker-Helin equations*, Harvard College thesis, 2015.
- S. D. Ross, *Near-Earth Asteroid Mining*, Caltech, 2001.
- D. Folta, S. Demcak, B. Young, K. Berry, *Transfer trajectory design for the Mars Atmosphere and Volatile Evolution (MAVEN) mission*, NASA, 2013.
- NASA JPL, [Small-Body Database](https://ssd.jpl.nasa.gov/tools/sbdb_query.html) and [DE421 ephemeris](https://ssd.jpl.nasa.gov/planets/eph_export.html).

The two schematic diagrams in the report and slides are from Wikimedia Commons: [Hohmann transfer orbit](https://commons.wikimedia.org/wiki/File:Hohmann_transfer_orbit.svg) by Leafnode (CC BY-SA 2.5) and [Asteroidtyperp-fr](https://commons.wikimedia.org/wiki/File:Asteroidtyperp-fr.svg) by Berklas and SenseiAC (CC0).
