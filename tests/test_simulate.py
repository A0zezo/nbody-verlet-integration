import math

import pytest

from nbody import accelerations, simulate, step_euler, step_verlet, total_energy, total_momentum


def circular_orbit(steps=1000, dt=0.001):
    # the satellite needs the circular speed for the central mass, sqrt(G M / r), or it is not in orbit
    central = 1000.0
    radius = 1.0
    speed = math.sqrt(central / radius)
    positions = [[0.0, 0.0], [radius, 0.0]]
    velocities = [[0.0, 0.0], [0.0, speed]]
    return positions, velocities, [central, 1.0], dt, steps


def test_acceleration_points_at_the_other_body():
    accelerations_value = accelerations([[0.0, 0.0], [2.0, 0.0]], [1.0, 1.0])
    assert accelerations_value[0][0] > 0
    assert accelerations_value[1][0] < 0
    assert accelerations_value[0][0] == pytest.approx(1.0 / 4.0)


def test_verlet_keeps_the_orbit_radius():
    positions, velocities, masses, dt, steps = circular_orbit()
    trajectory, _ = simulate(positions, velocities, masses, dt, steps, method="verlet")
    radii = [math.dist(point[1], point[0]) for point in trajectory]
    assert max(radii) - min(radii) < 0.01


def test_euler_spirals_out():
    positions, velocities, masses, dt, steps = circular_orbit()
    trajectory, _ = simulate(positions, velocities, masses, dt, steps, method="euler")
    radii = [math.dist(point[1], point[0]) for point in trajectory]
    assert radii[-1] > radii[0] * 1.2


def test_verlet_conserves_energy_much_better_than_euler():
    positions, velocities, masses, dt, steps = circular_orbit()
    verlet_trajectory, verlet_velocities = simulate(positions, velocities, masses, dt, steps, method="verlet")
    euler_trajectory, euler_velocities = simulate(positions, velocities, masses, dt, steps, method="euler")
    initial = total_energy(positions, velocities, masses)
    verlet_error = abs(total_energy(verlet_trajectory[-1], verlet_velocities, masses) - initial) / abs(initial)
    euler_error = abs(total_energy(euler_trajectory[-1], euler_velocities, masses) - initial) / abs(initial)
    assert verlet_error < 1e-3
    assert euler_error > verlet_error * 10


def test_momentum_is_conserved():
    positions, velocities, masses, dt, steps = circular_orbit()
    _, final_velocities = simulate(positions, velocities, masses, dt, steps, method="verlet")
    initial = total_momentum(velocities, masses)
    final = total_momentum(final_velocities, masses)
    for left, right in zip(initial, final):
        assert left == pytest.approx(right, abs=1e-9)


def test_single_step_functions_agree_with_simulate():
    positions, velocities, masses, dt, _ = circular_orbit()
    new_positions, new_velocities = step_verlet(positions, velocities, masses, dt)
    trajectory, final_velocities = simulate(positions, velocities, masses, dt, 1, method="verlet")
    for point, expected in zip(new_positions, trajectory[1]):
        assert point == pytest.approx(expected)
    for vector, expected in zip(new_velocities, final_velocities):
        assert vector == pytest.approx(expected)


def test_validation():
    with pytest.raises(ValueError):
        accelerations([], [])
    with pytest.raises(ValueError):
        accelerations([[0.0]], [])
    with pytest.raises(ValueError):
        accelerations([[0.0], [0.0]], [1.0, 1.0])
    with pytest.raises(ValueError):
        accelerations([[0.0, 0.0], [1.0, 0.0]], [-1.0, 1.0])
    with pytest.raises(ValueError):
        step_verlet([[0.0], [1.0]], [[0.0], [0.0]], [1.0, 1.0], 0)
    with pytest.raises(ValueError):
        simulate([[0.0]], [[0.0]], [1.0], 0.1, 1, method="leapfrog")
