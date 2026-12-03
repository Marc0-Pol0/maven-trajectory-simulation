"""Two-body test case: Hohmann transfer of a satellite from a low Earth orbit to the geostationary orbit.

Used to validate the Verlet integrator against the analytic Hohmann formula for the
first burn,

    dv = sqrt(GM / r1) * (sqrt(2 r2 / (r1 + r2)) - 1),

where r1 and r2 are the radii of the initial and target circular orbits.
"""

from math import pi, sqrt

import matplotlib.pyplot as plt
import numpy as np

from .physics import G, norm, verlet_position, verlet_velocity

EARTH_MASS = 5.972e24       # kg
SATELLITE_MASS = 2e3        # kg
EARTH_RADIUS = 6.371e6      # m, radius of the initial circular orbit
SIDEREAL_DAY = 86164        # s
GEO_RADIUS = (G * EARTH_MASS * SIDEREAL_DAY ** 2 / (4 * pi ** 2)) ** (1 / 3)


def earth_gravity(x):
    """Force exerted by the Earth (fixed at the origin) on the satellite."""
    return - G * EARTH_MASS * SATELLITE_MASS / norm(x) ** 3 * x


def step(x, v, h):
    """One velocity-Verlet step of the satellite."""
    f = earth_gravity(x)
    x_next = verlet_position(x, v, f, SATELLITE_MASS, h)
    return x_next, verlet_velocity(v, f, earth_gravity(x_next), SATELLITE_MASS, h)


def propagate(x, v, h, keep_going):
    """Integrate while keep_going(position) holds. Returns the positions visited and the final velocity."""
    positions = [x]
    while keep_going(positions[-1]):
        x, v = step(x, v, h)
        positions.append(x)
    return positions, v


def hohmann_dv(r1, r2):
    """Analytic first-burn delta-v of a Hohmann transfer from radius r1 to radius r2."""
    return sqrt(G * EARTH_MASS / r1) * (sqrt(2 * r2 / (r1 + r2)) - 1)


def transfer_burns(h=1):
    """Transfer trajectories for a burn below, at and above the Hohmann delta-v."""
    r1, r2 = EARTH_RADIUS, GEO_RADIUS
    fig, ax = plt.subplots()

    # Half a revolution on the circular low orbit, ending at the bottom of the plot.
    x0 = np.array([0., r1, 0.])
    v0 = np.array([-sqrt(G * EARTH_MASS / r1), 0., 0.])
    low_orbit, v_burn = propagate(x0, v0, h, lambda x: x[0] <= 0)
    x_burn = low_orbit[-1]
    ax.plot(*np.array(low_orbit)[:, :2].T, label='Low orbit', color='blue')

    # Burn tangentially, then follow the transfer ellipse until it reaches the far side.
    dv = hohmann_dv(r1, r2)
    burns = [(dv / 2, 'Burn too weak', 'olive'),
             (dv, 'Hohmann burn', 'red'),
             (dv * 2, 'Burn too strong', 'green')]
    for burn, label, color in burns:
        transfer, _ = propagate(x_burn, v_burn + np.array([burn, 0., 0.]), h,
                                lambda x: norm(x) < 2 * r2 and x[0] >= 0)
        ax.plot(*np.array(transfer)[:, :2].T, label=label, color=color)

    # Rest of the low orbit without a burn.
    rest, _ = propagate(x_burn, v_burn, h, lambda x: x[0] >= 0)
    ax.plot(*np.array(rest)[:, :2].T, '--', color='blue')

    # Target geostationary orbit.
    gx = np.linspace(-r2, r2, 10 ** 4)
    ax.plot(gx, -np.sqrt(r2 ** 2 - gx ** 2), '--', color='orange')
    ax.plot(gx, np.sqrt(r2 ** 2 - gx ** 2), '--', color='orange', label='Geostationary orbit')

    ax.scatter(0, 0, color='black')
    ax.set_title('Satellite transfer from a low orbit to the geostationary orbit')
    ax.set_xlabel('x (m)')
    ax.set_ylabel('y (m)')
    ax.legend(loc='best')
    return fig


def dv_sweep(h=1, n=250):
    """Simulated apoapsis distance for a range of burns, compared with the analytic Hohmann delta-v."""
    r1, r2 = EARTH_RADIUS, GEO_RADIUS
    x0 = np.array([0., -r1, 0.])
    v0 = np.array([sqrt(G * EARTH_MASS / r1), 0., 0.])
    dv = hohmann_dv(r1, r2)

    burns = np.linspace(dv / 2, 5 * dv / 4, n)
    apoapsis = []
    for burn in burns:
        # Integrate half a transfer orbit: from the bottom of the plot to the other side.
        transfer, _ = propagate(x0.copy(), v0.copy() + np.array([burn, 0., 0.]), h, lambda x: x[0] >= 0)
        apoapsis.append(norm(transfer[-1]))
    theory = [hohmann_dv(r1, r) for r in apoapsis]

    fig, ax = plt.subplots()
    ax.set_title('Delta-v required to reach a given apoapsis distance')
    ax.set_xlabel('Apoapsis distance of the transfer orbit (m)')
    ax.set_ylabel('Delta-v (m/s)')
    ax.plot(apoapsis, theory, color='cyan', label='Hohmann formula')
    ax.scatter(apoapsis, burns, color='black', label='Simulation')
    ax.legend(loc='best')
    return fig
