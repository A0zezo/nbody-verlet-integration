"""Gravitational N-body simulation with velocity Verlet, and plain Euler to compare against.

Velocity Verlet updates the positions with the current velocity and half the acceleration, recomputes the
acceleration, then completes the velocity step with the new acceleration. It is symplectic: the energy of
an orbit oscillates but does not drift, which is why an orbit integrated this way stays closed for
thousands of steps while Euler spirals out. Euler is included only so the difference can be measured.
"""
from __future__ import annotations

import math


def _check(positions, velocities, masses):
    points = [[float(value) for value in point] for point in positions]
    speeds = [[float(value) for value in vector] for vector in velocities]
    weights = [float(value) for value in masses]
    if not points:
        raise ValueError("no bodies")
    if len(speeds) != len(points) or len(weights) != len(points):
        raise ValueError("one velocity and one mass per body")
    if any(len(point) != len(points[0]) for point in points):
        raise ValueError("all positions must have the same dimension")
    if any(weight <= 0 for weight in weights):
        raise ValueError("masses must be positive")
    return points, speeds, weights


def accelerations(positions, masses, gravitational_constant: float = 1.0, softening: float = 0.0):
    if not positions:
        raise ValueError("no bodies")
    if len(masses) != len(positions):
        raise ValueError("one mass per body")
    if any(len(point) != len(positions[0]) for point in positions):
        raise ValueError("all positions must have the same dimension")
    if any(weight <= 0 for weight in masses):
        raise ValueError("masses must be positive")
    count = len(positions)
    result = [[0.0] * len(positions[0]) for _ in range(count)]
    for i in range(count):
        for j in range(i + 1, count):
            delta = [positions[j][axis] - positions[i][axis] for axis in range(len(positions[0]))]
            squared = sum(value * value for value in delta) + softening * softening
            if squared == 0:
                raise ValueError("two bodies are at the same position")
            distance = math.sqrt(squared)
            factor = gravitational_constant / (squared * distance)
            for axis in range(len(delta)):
                result[i][axis] += factor * masses[j] * delta[axis]
                result[j][axis] -= factor * masses[i] * delta[axis]
    return result


def step_verlet(positions, velocities, masses, dt: float, gravitational_constant: float = 1.0, softening: float = 0.0):
    if dt <= 0:
        raise ValueError("dt must be positive")
    current = accelerations(positions, masses, gravitational_constant, softening)
    half = [[velocities[i][axis] + 0.5 * dt * current[i][axis] for axis in range(len(positions[0]))]
            for i in range(len(positions))]
    new_positions = [[positions[i][axis] + dt * half[i][axis] for axis in range(len(positions[0]))]
                     for i in range(len(positions))]
    updated = accelerations(new_positions, masses, gravitational_constant, softening)
    new_velocities = [[half[i][axis] + 0.5 * dt * updated[i][axis] for axis in range(len(positions[0]))]
                      for i in range(len(positions))]
    return new_positions, new_velocities


def step_euler(positions, velocities, masses, dt: float, gravitational_constant: float = 1.0, softening: float = 0.0):
    if dt <= 0:
        raise ValueError("dt must be positive")
    current = accelerations(positions, masses, gravitational_constant, softening)
    new_positions = [[positions[i][axis] + dt * velocities[i][axis] for axis in range(len(positions[0]))]
                     for i in range(len(positions))]
    new_velocities = [[velocities[i][axis] + dt * current[i][axis] for axis in range(len(positions[0]))]
                      for i in range(len(positions))]
    return new_positions, new_velocities


def total_energy(positions, velocities, masses, gravitational_constant: float = 1.0) -> float:
    kinetic = 0.5 * sum(masses[i] * sum(value * value for value in velocities[i]) for i in range(len(positions)))
    potential = 0.0
    for i in range(len(positions)):
        for j in range(i + 1, len(positions)):
            distance = math.dist(positions[i], positions[j])
            potential -= gravitational_constant * masses[i] * masses[j] / distance
    return kinetic + potential


def total_momentum(velocities, masses):
    dimensions = len(velocities[0])
    return [sum(masses[i] * velocities[i][axis] for i in range(len(velocities))) for axis in range(dimensions)]


def simulate(positions, velocities, masses, dt: float, steps: int, method: str = "verlet", gravitational_constant: float = 1.0):
    if steps < 0:
        raise ValueError("steps must be non-negative")
    if method not in ("verlet", "euler"):
        raise ValueError("method is 'verlet' or 'euler'")
    step = step_verlet if method == "verlet" else step_euler
    current_positions = [[float(value) for value in point] for point in positions]
    current_velocities = [[float(value) for value in vector] for vector in velocities]
    trajectory = [current_positions]
    for _ in range(steps):
        current_positions, current_velocities = step(current_positions, current_velocities, masses, dt, gravitational_constant)
        trajectory.append(current_positions)
    return trajectory, current_velocities
