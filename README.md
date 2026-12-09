# GPS Relativity Simulator

A C11 simulator of GPS positioning. It shows how relativity shifts satellite
clocks, and how clock errors, noise and satellite geometry turn into position
errors.

## Build and run

    make            # build/gps_sim
    make run        # run all experiments, writes results/positioning_results.csv
    make test       # unit tests
    make sanitize   # tests again under AddressSanitizer + UBSan

Run `make run` from the project root so the CSV path resolves.

## Layout

| File | Role |
|---|---|
| `constants.h` | c, GM, Earth radius, GPS orbit radius |
| `vector` | `Vec3` arithmetic |
| `satellite` | circular-orbit position, speed, period |
| `relativity` | special- and general-relativistic clock rates |
| `gps` | constellation, visibility, seeded RNG, pseudorange model |
| `solver` | Gauss-Newton least squares, DOP |
| `main.c` | the five experiments |

## Equations

**Pseudorange**

    rho_i = |s_i - x| + c*b - c*dts_i + e_i

`x` is the receiver position, `b` the receiver clock bias, `dts_i` the
satellite clock error, `e_i ~ N(0, sigma^2)` the noise.

**Relativistic clock rate** (fractional, positive = satellite runs fast)

    special:  -v^2 / (2 c^2)                     = -7.21 us/day
    general:  (GM/c^2) (1/R_E - 1/r)             = +45.65 us/day
    net:      (GM/c^2) (1/R_E - 3/(2r))          = +38.44 us/day

The net rate uses v^2 = GM/r for a circular orbit. It is zero at r = 1.5 R_E.
Below that radius the velocity effect wins. An uncorrected 38.44 us/day is
c * 38.44 us = 11.5 km/day of pseudorange error.

**Solver.** Linearise about the current guess. Each row of G is
`[-ux, -uy, -uz, 1]`, where `u` is the unit vector from receiver to satellite.

    delta = (G^T G)^-1 G^T (rho - rho_predicted)

Update the position and `c*b`, then repeat until the step is below 1 micrometre.

**DOP.** With `Q = (G^T G)^-1`: PDOP = sqrt(Q11 + Q22 + Q33), TDOP = sqrt(Q44),
and VDOP is the part of Q along local "up". Expected position error is
`sigma * DOP`.

## Results (Nairobi, 8 satellites above 10 deg)

1. **Relativity.** If every satellite has the same orbit radius, they all gain
   the same offset. The receiver clock estimate absorbs it, so **position error
   is 0 and the clock estimate drifts by 11.5 km/day**. If only some satellites
   are corrected, the mismatch leaks into position: 12.4 km after 24 h.
2. **Clock drift.** With 100 ns/s drift, estimating the clock every epoch keeps
   position error at 0. Ignoring the drift gives 2.97 km at 60 s.
3. **Noise.** Monte Carlo RMS matches `sigma * PDOP` to within about 1%
   (sigma = 5 m gives 9.45 m against a predicted 9.39 m).
4. **Timing sensitivity.** 10 ns on one satellite gives 2.58 m of position error.
   The same 10 ns on all satellites gives 0 m, all of it going into the clock.
   Simulation and linear prediction agree to 4 decimals.
5. **Geometry.** The same 10 ns error gives 2.6 m with all 8 satellites, 3.6 m
   with the best 4 (GDOP 3.0) and 884 m with the worst 4 (GDOP 639, nearly
   coplanar).

## Assumptions and limitations

- Circular orbits. There is no eccentricity, so the periodic relativistic
  term is not modelled (real GPS: up to about 45 ns).
- Earth's rotation is ignored. The receiver is fixed in the inertial frame, so
  the Sagnac effect (up to about 100 ns) is not modelled.
- Satellite positions are taken at the reception time. Signal travel time
  (about 70 ms, roughly 270 m of orbital motion) is ignored.
- No ionosphere, troposphere, multipath or orbit errors.
- Gravity uses the point-mass formula with R_E = 6,378,137 m. This gives
  38.44 us/day. The commonly quoted 38.6 comes from using the rotating geoid
  potential.
- Ill-conditioned geometry (GDOP in the hundreds) can fail to converge from the
  Earth's centre. A warm start from a rough position fixes it.

## Tests

| Test | Checks |
|---|---|
| `test_vector` | vector algebra against hand values |
| `test_relativity` | clock rates, zero crossing at 1.5 R_E, linear growth, orbit speed and period |
| `test_solver` | the 2D hand example, noise-free 3D recovery, convergence from a bad guess, singular geometry, DOP identities, RNG statistics |
