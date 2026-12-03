"""Newtonian gravity and the velocity-Verlet integration scheme.

Velocity Verlet advances a state (x, v) by a time step h using the force F at the
current and the next position:

    x(t + h) = x(t) + h v(t) + h^2 / 2 * F(x(t)) / m
    v(t + h) = v(t) + h / 2 * (F(x(t)) + F(x(t + h))) / m

It is second order and symplectic: the energy error stays bounded instead of
drifting as with the explicit Euler scheme, which is what makes it suitable for
long orbital integrations.
"""

from math import sqrt

G = 6.674e-11  # gravitational constant (m^3 kg^-1 s^-2)


def norm(v):
    """Euclidean norm of a vector."""
    return sqrt(sum(c ** 2 for c in v))


def gravity(j, masses, positions):
    """Gravitational force exerted on body j by all the other bodies."""
    force = 0 * positions[j]
    for k in range(len(masses)):
        if k != j:
            d = positions[k] - positions[j]
            force += G * masses[j] * masses[k] / norm(d) ** 3 * d
    return force


def verlet_position(x, v, force, mass, h):
    """Position after one Verlet step, given the force at the current position."""
    return x + h * v + h ** 2 / 2 * force / mass


def verlet_velocity(v, force, next_force, mass, h):
    """Velocity after one Verlet step, given the forces at the current and next positions."""
    return v + h / 2 * (force + next_force) / mass
