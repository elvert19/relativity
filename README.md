# GPS Relativity Simulator

A C11 simulator of GPS positioning. It shows how relativity shifts satellite
clocks, and how clock errors, noise and satellite geometry turn into position
errors.

## Build and run

    make            # build/gps_sim
    make run        # run all experiments, writes results/positioning_results.csv
    make test       # unit tests
    make sanitize   # tests again under AddressSanitizer + UBSan
    python3 scripts/plot_results.py   # plots -> results/plots/ (pandas, matplotlib)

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
| `scripts/plot_results.py` | plots from the CSV |

## Equations

### Pseudorange

For satellite $i$, the receiver measures

$$
\rho_i = \lVert \mathbf{s}_i - \mathbf{x} \rVert + c \cdot b - c \cdot \delta t_{s,i} + \varepsilon_i
$$

where

- $\mathbf{x}$ is the receiver position,
- $\mathbf{s}_i$ is the position of satellite $i$,
- $b$ is the receiver clock bias,
- $\delta t_{s,i}$ is the satellite clock error,
- $\varepsilon_i \sim \mathcal{N}(0, \sigma^2)$ is the measurement noise.

A clock error $\Delta t$ is a range error of $c \Delta t$, so

$$
c \times 1\ \text{ns} \approx 0.2998\ \text{m}.
$$

The receiver clock is modelled as a bias plus a constant drift:

$$
b(t) = b_0 + d \cdot t .
$$

### Relativistic clock rate

Fractional rate of a satellite clock relative to a ground clock (positive means the satellite runs fast).
$GM$ is Earth's gravitational parameter, $R_E$ its radius and $r$ the orbit radius.

$$
\begin{aligned}
\text{special relativity (velocity):}\quad & \frac{\Delta f}{f}\bigg|_{\mathrm{SR}} = -\frac{v^{2}}{2c^{2}} && \approx -7.21\ \mu\text{s/day} \\
\text{general relativity (gravity):}\quad & \frac{\Delta f}{f}\bigg|_{\mathrm{GR}} = \frac{GM}{c^{2}}\left(\frac{1}{R_E}-\frac{1}{r}\right) && \approx +45.65\ \mu\text{s/day} \\
\text{net:}\quad & \frac{\Delta f}{f}\bigg|_{\mathrm{net}} = \frac{GM}{c^{2}}\left(\frac{1}{R_E}-\frac{3}{2r}\right) && \approx +38.44\ \mu\text{s/day}
\end{aligned}
$$

The net rate uses $v^2 = GM/r$ for a circular orbit. It is zero at

$$
r = \tfrac{3}{2}R_E ,
$$

and below that radius the velocity effect wins. An uncorrected offset of
$38.44\ \mu\text{s/day}$ is a pseudorange error of

$$
c \times 38.44\ \mu\text{s} \approx 11.5\ \text{km/day}.
$$

### Solver

Linearise about the current guess $(\mathbf{x}, b)$. Row $i$ of the geometry matrix $G$ is

$$
\mathbf{g}_i = \begin{bmatrix} -u_{x,i} & -u_{y,i} & -u_{z,i} & 1 \end{bmatrix},
\qquad
\mathbf{u}_i = \frac{\mathbf{s}_i - \mathbf{x}}{\lVert \mathbf{s}_i - \mathbf{x} \rVert}
$$

Each Gauss-Newton step solves the least-squares problem

$$
\boldsymbol{\delta} = \left(G^{\top}G\right)^{-1} G^{\top}\left(\boldsymbol{\rho} - \hat{\boldsymbol{\rho}}\right),
\qquad
\hat{\rho}_i = \lVert \mathbf{s}_i - \mathbf{x} \rVert + c \cdot b
$$

then updates

$$
\mathbf{x} \leftarrow \mathbf{x} + \boldsymbol{\delta}_{1:3},
\qquad
c \cdot b \leftarrow c \cdot b + \delta_4 ,
$$

and repeats until $\lVert \boldsymbol{\delta} \rVert < 1\ \mu\text{m}$.

The same linear algebra predicts how a set of range errors $\Delta\boldsymbol{\rho}$ turns into an
error in the solution. Experiments 1, 4 and 5 compare against this prediction:

$$
\Delta\hat{\mathbf{x}} = \left(G^{\top}G\right)^{-1} G^{\top} \Delta\boldsymbol{\rho}
$$

### Dilution of precision (DOP)

With $Q = \left(G^{\top}G\right)^{-1}$:

$$
\mathrm{PDOP} = \sqrt{Q_{11}+Q_{22}+Q_{33}},
\qquad
\mathrm{TDOP} = \sqrt{Q_{44}},
\qquad
\mathrm{GDOP} = \sqrt{\mathrm{tr}(Q)}
$$

$$
\mathrm{VDOP} = \sqrt{\hat{\mathbf{n}}^{\top} Q_{1:3,1:3} \hat{\mathbf{n}}},
\qquad
\mathrm{HDOP} = \sqrt{\mathrm{PDOP}^{2} - \mathrm{VDOP}^{2}}
$$

where $\hat{\mathbf{n}}$ is the local "up" unit vector. The expected position error is

$$
\sigma_{\text{pos}} \approx \sigma \cdot \mathrm{DOP}.
$$

## Results (Nairobi, 8 satellites above $10^{\circ}$)

1. **Relativity.** If every satellite has the same orbit radius, they all gain
   the same offset. The receiver clock estimate absorbs it, so **position error
   is $0$ and the clock estimate drifts by $11.5$ km/day**. If only some
   satellites are corrected, the mismatch leaks into position: $12.4$ km after
   $24$ h.
2. **Clock drift.** With $d = 100$ ns/s, estimating the clock every epoch keeps
   position error at $0$. Ignoring the drift gives $2.97$ km at $60$ s.
3. **Noise.** Monte Carlo RMS matches $\sigma \cdot \mathrm{PDOP}$ to within about $1\%$
   ($\sigma = 5$ m gives $9.45$ m against a predicted $9.39$ m).
4. **Timing sensitivity.** $10$ ns on one satellite gives $2.58$ m of position
   error. The same $10$ ns on all satellites gives $0$ m, all of it going into
   the clock. Simulation and linear prediction agree to 4 decimals.
5. **Geometry.** The same $10$ ns error gives $2.6$ m with all 8 satellites,
   $3.6$ m with the best 4 ($\mathrm{GDOP} = 3.0$) and $884$ m with the worst 4
   ($\mathrm{GDOP} = 639$, nearly coplanar).

## Plots

`results/plots/overview.png` shows all experiments on one page. The same figures
are also saved one per file (`1_relativity.png` to `5_geometry.png`).

## Assumptions and limitations

- Circular orbits. There is no eccentricity, so the periodic relativistic
  term is not modelled (real GPS: up to about $45$ ns).
- Earth's rotation is ignored. The receiver is fixed in the inertial frame, so
  the Sagnac effect (up to about $100$ ns) is not modelled.
- Satellite positions are taken at the reception time. Signal travel time
  (about $70$ ms, roughly $270$ m of orbital motion) is ignored.
- No ionosphere, troposphere, multipath or orbit errors.
- Gravity uses the point-mass formula with $R_E = 6{,}378{,}137$ m. This gives
  $38.44\ \mu\text{s/day}$. The commonly quoted $38.6\ \mu\text{s/day}$ comes from using the
  rotating geoid potential.
- Ill-conditioned geometry ($\mathrm{GDOP}$ in the hundreds) can fail to converge from the
  Earth's centre. A warm start from a rough position fixes it.

## Tests

| Test | Checks |
|---|---|
| `test_vector` | vector algebra against hand values |
| `test_relativity` | clock rates, zero crossing at 1.5 R_E, linear growth, orbit speed and period |
| `test_solver` | the 2D hand example, noise-free 3D recovery, convergence from a bad guess, singular geometry, DOP identities, RNG statistics |
