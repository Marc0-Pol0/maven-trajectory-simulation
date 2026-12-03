"""General N-body version: the Sun, the planets and Pluto all integrated together with velocity Verlet.

Not used for the figures; the MAVEN study reads the planets from the ephemeris and integrates only the probe.
"""

from . import ephemeris
from .physics import gravity, verlet_position, verlet_velocity

NAMES = ['Mercury', 'Venus', 'Earth', 'Mars', 'Jupiter', 'Saturn', 'Uranus', 'Neptune', 'Pluto', 'Sun']
MASSES = [3.285e23, 4.867e24, 5.972e24, 6.417e23, 1.898e27, 5.683e26, 8.681e25, 1.024e26, 1.314e22, 1.989e30]
BODIES = range(1, 11)  # NAIF ids 1-9 (planet barycentres) and 10 (Sun)


def initial_state(t):
    """Positions (m) and velocities (m/s) of all bodies at Julian date t, from the ephemeris."""
    return ephemeris.state(BODIES, t)


def integrate(pos, vel, h, n, masses=MASSES):
    """Integrate all bodies for n steps of h seconds. Returns the positions at every step."""
    history = [pos]
    for _ in range(n):
        forces = [gravity(j, masses, pos) for j in range(len(masses))]
        next_pos = [verlet_position(pos[j], vel[j], forces[j], masses[j], h) for j in range(len(masses))]
        vel = [verlet_velocity(vel[j], forces[j], gravity(j, masses, next_pos), masses[j], h)
               for j in range(len(masses))]
        history.append(next_pos)
        pos = next_pos
    return history
