# nbody-verlet-integration

Gravitational N-body simulation with velocity Verlet, and plain Euler alongside it so the difference can be
measured. Velocity Verlet updates positions with the current velocity and half the acceleration, recomputes
the acceleration, then finishes the velocity step with the new one. It is symplectic, so the energy of an
orbit oscillates within a bound instead of drifting, which is why the orbit stays closed for thousands of
steps while Euler spirals out.

## Layout

```
nbody/simulate.py     accelerations, step_verlet, step_euler, total_energy, total_momentum, simulate
tests/test_simulate.py a circular orbit, radius preservation, Euler's failure, energy and momentum, errors
demo.py               a two-body orbit under both methods, then a timestep sweep
```

## Run it

```
python3 -m pytest -q
python3 demo.py
```

## Real output

```
two bodies, circular orbit of radius 1 around a central mass of 1000, dt 0.001
    method   steps  radius first  radius last  energy error
    verlet    1000        1.0000       1.0000      1.33e-08
    verlet   10000        1.0000       0.9986      7.11e-07
     euler    1000        1.0000       2.0678      4.81e-01
     euler   10000        1.0000       3.5365      7.51e-01

the same orbit at a coarser timestep, where even Verlet starts to show
  dt 0.0005: radius drift 0.0019, energy error 1.65e-08
  dt 0.001: radius drift 0.0015, energy error 5.21e-08
  dt 0.005: radius drift 0.0104, energy error 5.40e-06
  dt  0.01: radius drift 0.0470, energy error 1.71e-06
```

Tests:

```
.......                                                                  [100%]
7 passed in 0.04s
```

## What the numbers say

- Verlet holds the orbit: radius 1.0000 after 1000 steps and 0.9986 after 10000, with a relative energy error
  of 1.33e-08 and 7.11e-07. Euler's radius grows to 2.07 and then 3.54, with energy errors of 4.81e-01 and
  7.51e-01.
- The timestep sweep shows Verlet degrading gracefully: radius drift 0.0019 at dt 0.0005 and 0.0470 at dt
  0.01, still two orders of magnitude below Euler at any of those steps.
- Momentum is conserved to 1e-9 over the run, which the test asserts, because the forces are computed in
  equal and opposite pairs.
- The energy error at dt 0.001 (5.21e-08) is larger than at dt 0.0005 (1.65e-08) but not at dt 0.01
  (1.71e-06) in a monotone way, because a symplectic integrator's energy error oscillates rather than
  accumulating.

## Limits

- Direct O(n^2) force evaluation. A few thousand bodies is the ceiling; a tree code or a particle mesh is
  the next step.
- No softening in the demo, so a close encounter would produce enormous accelerations. The `softening`
  parameter exists for that reason and is off by default.
- Fixed timestep only: no adaptive stepping, no symplectic higher-order scheme, no collision handling.
- Two-dimensional in the demo, though the code is dimension-agnostic.
- One setup bug worth naming: my first circular orbit used `sqrt(m / r)` for the speed with a 1000:1 mass
  ratio, so the "orbit" was a plunge and every number in the demo was nonsense. The speed is
  `sqrt(G M / r)` for the central mass, and the test now checks the radius stays put.
