"""Three-body case: the Earth-to-Mars transfer of NASA's MAVEN probe (launched 18 Nov 2013, arrived 22 Sep 2014).

The Sun, Earth and Mars follow the JPL DE421 ephemeris; only the probe is integrated,
with velocity Verlet, under the gravity of the three bodies. The probe starts one
Earth radius ahead of the Earth, moving along the Earth's velocity.
"""

from copy import deepcopy
from math import sqrt

import matplotlib.pyplot as plt
import numpy as np

from . import ephemeris
from .physics import G, gravity, norm, verlet_position, verlet_velocity

BODIES = [ephemeris.SUN, ephemeris.EARTH, ephemeris.MARS]
NAMES = ['Sun', 'Earth', 'Mars', 'MAVEN']
MASSES = [1.989e30, 5.972e24, 6.417e23, 2.454e3]  # kg; the last one is MAVEN
SUN, EARTH, MARS, PROBE = range(4)

T_LAUNCH = 2456615   # Julian date of the launch (18 Nov 2013)
T_ARRIVAL = 2456923  # Julian date of the arrival at Mars (22 Sep 2014)
EARTH_RADIUS = 6.371e6  # m
STEP = 3600          # s
N_STEPS = 310 * 24   # 310 days


def julian_date(i, h):
    """Julian date after i + 1 steps of h seconds from the launch."""
    return T_LAUNCH + (i + 1) * h / 86400


def launch_geometry():
    """Earth's orbital radius, position and direction of motion at launch, and Mars' orbital radius at arrival."""
    pos, _ = ephemeris.state(BODIES, T_ARRIVAL)
    r_mars = norm(pos[MARS] - pos[SUN])
    pos, vel = ephemeris.state(BODIES, T_LAUNCH)
    r_earth = norm(pos[EARTH] - pos[SUN])
    direction = vel[EARTH] / norm(vel[EARTH])
    return r_earth, r_mars, pos[EARTH], direction


def hohmann_speed(r_earth, r_mars):
    """Heliocentric speed at perihelion of the Hohmann ellipse from r_earth to r_mars (one-body approximation)."""
    return sqrt(MASSES[SUN] * G / r_earth) * sqrt(2 * r_mars / (r_earth + r_mars))


def probe_step(pos, vel, t_next, h):
    """One Verlet step of the probe; the Sun, Earth and Mars are read from the ephemeris at t_next."""
    next_pos, next_vel = ephemeris.state(BODIES, t_next)
    f = gravity(PROBE, MASSES, pos)
    next_pos.append(verlet_position(pos[PROBE], vel[PROBE], f, MASSES[PROBE], h))
    next_vel.append(verlet_velocity(vel[PROBE], f, gravity(PROBE, MASSES, next_pos), MASSES[PROBE], h))
    return next_pos, next_vel


def simulate(probe_pos, probe_vel, h=STEP, n=N_STEPS, escape_radius=None):
    """Integrate the probe from launch for n steps, or until it is farther than escape_radius from the Sun.

    Returns the probe track and the final positions of all bodies."""
    pos, vel = ephemeris.state(BODIES, T_LAUNCH)
    pos.append(probe_pos)
    vel.append(probe_vel)
    track = [probe_pos]
    i = 0
    while i < n and (escape_radius is None or norm(pos[PROBE] - pos[SUN]) < escape_radius):
        pos, vel = probe_step(pos, vel, julian_date(i, h), h)
        track.append(pos[PROBE])
        i += 1
    return track, pos


def planet_tracks(h=STEP, n=N_STEPS):
    """Positions of the Sun, Earth and Mars over the simulated period."""
    tracks = [[], [], []]
    for t in [T_LAUNCH] + [julian_date(i, h) for i in range(n)]:
        pos, _ = ephemeris.state(BODIES, t)
        for body in range(3):
            tracks[body].append(pos[body])
    return tracks


def plot3d(title, tracks):
    """3D plot of (track, label, color) tuples."""
    fig = plt.figure()
    ax = fig.add_subplot(projection='3d')
    ax.set_title(title)
    for track, label, color in tracks:
        ax.plot(*np.array(track).T, label=label, color=color)
    ax.legend(loc='upper left', bbox_to_anchor=(1.18, 1))
    return fig, ax


def with_planets(planets, colors=('black', 'blue', 'orange')):
    """Planet tracks as (track, label, color) tuples."""
    return [(track, NAMES[body], colors[body]) for body, track in enumerate(planets)]


def launch_at_hohmann_speed(h=STEP, n=N_STEPS, with_max=False):
    """Probe launched at the one-body Hohmann speed, optionally next to one launched 1.75x faster."""
    r_earth, r_mars, earth, direction = launch_geometry()
    start = earth + EARTH_RADIUS * direction
    speed = hohmann_speed(r_earth, r_mars)
    tracks = with_planets(planet_tracks(h, n))
    tracks.append((simulate(start, speed * direction, h, n)[0], 'MAVEN', 'brown'))
    if with_max:
        tracks.append((simulate(start, speed * direction * 7 / 4, h, n)[0], '1.75 × Hohmann speed', 'grey'))
    return plot3d('MAVEN trajectory launched at the Hohmann speed', tracks)[0]


def scan(title, offsets_and_speeds, labels, legend_title, h=STEP, n=N_STEPS):
    """Trajectories for several (offset from Earth in Earth radii, launch speed) pairs.

    Each run stops once the probe is beyond 1.25x Mars' orbital radius."""
    _, r_mars, earth, direction = launch_geometry()
    tracks = with_planets(planet_tracks(h, n), colors=('black',) * 3)
    for (offset, speed), label in zip(offsets_and_speeds, labels):
        start = earth + offset * EARTH_RADIUS * direction
        track, _ = simulate(start, speed * direction, h, n, escape_radius=5 / 4 * r_mars)
        tracks.append((track, label, None))
    fig, ax = plot3d(title, tracks)
    ax.legend(loc='upper left', bbox_to_anchor=(1.18, 1), title=legend_title)
    return fig


def speed_scan(k=8, h=STEP, n=N_STEPS):
    """Launch speeds from the Hohmann value (32,560 m/s) upwards, every 3,815 m/s."""
    speeds = [32560 + i * 3815 for i in range(k)]
    return scan('MAVEN trajectory for different launch speeds', [(1, v) for v in speeds],
                [round(v) for v in speeds], 'Launch speed (m/s)', h, n)


def position_scan(k=5, max_offset=2, speed=40150, h=STEP, n=N_STEPS):
    """Fixed launch speed, starting 1 to max_offset Earth radii ahead of the Earth."""
    offsets = np.linspace(1, max_offset, k)
    return scan('MAVEN trajectory for different starting points', [(p, speed) for p in offsets],
                ['{}'.format(p) for p in offsets], 'Distance from Earth (Earth radii)', h, n)


def speed_window(k=7, low=54300, high=54900, h=STEP, n=N_STEPS):
    """Launch speeds in the window where the arrival distance varies smoothly with the speed."""
    speeds = np.linspace(low, high, k)
    return scan('MAVEN trajectory for launch speeds in the search window', [(1, v) for v in speeds],
                [round(v) for v in speeds], 'Launch speed (m/s)', h, n)


def bisection(low=54300, high=54900, eps=1, plotted_speed=None, h=STEP, n=N_STEPS):
    """Bisect on the launch speed so that the probe ends at Mars' orbital radius after n steps.

    Returns the figure, the one-body Hohmann speed and the speed found. The figure shows the
    trajectory for the speed found, or for plotted_speed if given (the 2021 report used 54560)."""
    r_earth, r_mars, earth, direction = launch_geometry()
    start = earth + EARTH_RADIUS * direction
    while high - low > eps:
        v = (low + high) / 2
        _, pos = simulate(start, v * direction, h, n)
        if norm(pos[PROBE] - pos[SUN]) > r_mars:
            high = v
        else:
            low = v
    found = (low + high) / 2

    tracks = with_planets(planet_tracks(h, n))
    tracks.append((simulate(start, (plotted_speed or found) * direction, h, n)[0], 'MAVEN', 'red'))
    fig, _ = plot3d('MAVEN trajectory with the launch speed found by bisection', tracks)
    return fig, hohmann_speed(r_earth, r_mars), found
