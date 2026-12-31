"""A two-body circular orbit: radius and energy under velocity Verlet and under Euler."""
import math

from nbody import simulate, total_energy

radius = 1.0
mass = 1.0
speed = math.sqrt(1000.0 / radius)   # circular speed for a central mass of 1000
positions = [[0.0, 0.0], [radius, 0.0]]
velocities = [[0.0, 0.0], [0.0, speed]]
masses = [1000.0, mass]
initial_energy = total_energy(positions, velocities, masses)

print("two bodies, circular orbit of radius 1 around a central mass of 1000, dt 0.001")
print(f"  {'method':>8} {'steps':>7} {'radius first':>13} {'radius last':>12} {'energy error':>13}")
for method in ("verlet", "euler"):
    for steps in (1000, 10000):
        trajectory, final_velocities = simulate(positions, velocities, masses, 0.001, steps, method=method)
        radii = [math.dist(point[1], point[0]) for point in trajectory]
        error = abs(total_energy(trajectory[-1], final_velocities, masses) - initial_energy) / abs(initial_energy)
        print(f"  {method:>8} {steps:>7} {radii[0]:>13.4f} {radii[-1]:>12.4f} {error:>13.2e}")

print()
print("the same orbit at a coarser timestep, where even Verlet starts to show")
for dt in (0.0005, 0.001, 0.005, 0.01):
    trajectory, final_velocities = simulate(positions, velocities, masses, dt, int(2 / dt), method="verlet")
    radii = [math.dist(point[1], point[0]) for point in trajectory]
    error = abs(total_energy(trajectory[-1], final_velocities, masses) - initial_energy) / abs(initial_energy)
    print(f"  dt {dt:>5}: radius drift {max(radii) - min(radii):.4f}, energy error {error:.2e}")
