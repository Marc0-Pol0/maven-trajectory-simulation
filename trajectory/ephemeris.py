"""Planet positions and velocities from the JPL DE421 ephemeris."""

from pathlib import Path

from jplephem.spk import SPK

EPHEMERIS_PATH = Path(__file__).resolve().parent.parent / "data" / "de421.bsp"
EPHEMERIS_URL = "https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de421.bsp"

# NAIF ids in DE421, relative to the solar-system barycentre (0).
# 1-9 are the barycentres of Mercury ... Pluto, 10 is the Sun.
SUN, EARTH, MARS = 10, 3, 4

_kernel = None


def kernel():
    """The DE421 kernel, loaded on first use."""
    global _kernel
    if _kernel is None:
        if not EPHEMERIS_PATH.exists():
            raise FileNotFoundError(
                f"Ephemeris file not found at {EPHEMERIS_PATH}.\n"
                f"Download it with:  curl -o data/de421.bsp {EPHEMERIS_URL}"
            )
        _kernel = SPK.open(str(EPHEMERIS_PATH))
    return _kernel


def state(bodies, t):
    """Positions (m) and velocities (m/s) of the given bodies at Julian date t."""
    positions, velocities = [], []
    for body in bodies:
        p, v = kernel()[0, body].compute_and_differentiate(t)
        positions.append(p * 1000)   # km -> m
        velocities.append(v / 86.4)  # km/day -> m/s
    return positions, velocities
