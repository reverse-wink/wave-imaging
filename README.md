<div align="center">

# wave-imaging

### 2D Acoustic Wave Scattering · Inverse Imaging · Scientific Computing

<p>
  <img src="https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white" alt="Python 3.10+">
  <img src="https://img.shields.io/badge/NumPy-1.24%2B-013243?logo=numpy&logoColor=white" alt="NumPy">
  <img src="https://img.shields.io/badge/SciPy-1.11%2B-8CAAE6?logo=scipy&logoColor=white" alt="SciPy">
  <img src="https://img.shields.io/badge/Tests-pytest-0A9EDC?logo=pytest&logoColor=white" alt="pytest">
</p>

**A numerical laboratory for simulating acoustic scattering and reconstructing hidden 2D objects from synthetic wave measurements.**

[Overview](#overview) · [Mathematical model](#mathematical-model) · [Methods](#computational-methods) · [Experiments](#experiments) · [Installation](#installation)

</div>

---

> [!IMPORTANT]
> **This is a 2D numerical research/learning project, not a clinical ultrasound device.** It uses a scalar Helmholtz model and synthetic contrast phantoms. It does not process patient data, model a complete medical-ultrasound acquisition chain, or provide diagnostic results.

## Overview

In an acoustic scattering problem, a wave illuminates an object and the object generates a scattered field. Sensors placed around the domain measure that field.

The **forward problem** asks:

> Given the object's properties, what scattered waves will the sensors measure?

The **inverse problem** asks:

> Given the measured scattered waves, what can we infer about the hidden object?

`wave-imaging` implements both sides of this problem. It starts with analytically tractable circular obstacles, moves to a penetrable synthetic tissue phantom, and then studies image and shape reconstruction from noisy measurements.

The numerical framework is inspired by Colton and Kress, *Inverse Acoustic and Electromagnetic Scattering Theory*.

### Project capabilities

| Component | Implementation |
|:--|:--|
| Wave fields | Plane waves, 2D point sources, Helmholtz Green's function |
| Reference obstacle | Fourier–Bessel (Mie-series) scattering by sound-soft and sound-hard circles |
| Inhomogeneous medium | Discretized Lippmann–Schwinger equation with multiple scattering |
| Weak-scattering model | First-order Born approximation |
| Quantitative reconstruction | Tikhonov-regularized Born inversion and Born Iterative Method (BIM) |
| Qualitative shape detection | Colton–Kirsch Linear Sampling Method (LSM) |
| Numerical stability | SVD filtering, complex Gaussian noise, Morozov discrepancy principle |
| Verification | Pytest checks for wave behavior, boundary conditions, conservation, reciprocity, and inverse methods |

## The simulation pipeline

The repository separates synthetic data generation from reconstruction. That separation makes it possible to control the forward model, add noise to the measurements, and use a different grid for inversion.

```mermaid
flowchart TD
    A["Define a 2D contrast map m(x)"] --> B["Choose incident directions"]
    B --> C["Solve the forward scattering problem"]
    C --> D["Sample scattered field at receiver locations"]
    D --> E["Add controlled measurement noise"]
    E --> F["Build inverse problem"]
    F --> G["Born + Tikhonov"]
    F --> H["Born Iterative Method"]
    F --> I["Linear Sampling Method"]
    G --> J["Estimated contrast"]
    H --> J
    I --> K["Qualitative shape indicator"]
```

## Mathematical model

### 1. Background acoustic wave

The implementation uses a time-harmonic, two-dimensional scalar acoustic field. In a homogeneous background, the total field satisfies the Helmholtz equation away from the scatterer:

$$
\left(\Delta + k^2\right)u(x)=0,
\qquad x\notin\overline{D},
$$

where:

- $u$ is the complex acoustic field;
- $k=\omega/c_0$ is the background wavenumber;
- $\omega$ is angular frequency;
- $c_0$ is the background wave speed;
- $D$ is the region occupied by the scatterer.

The field is decomposed into incident and scattered components:

$$
u(x)=u^{\mathrm{inc}}(x)+u^{\mathrm{sc}}(x).
$$

For an incident plane wave travelling in direction $d=(\cos\alpha,\sin\alpha)$:

$$
u^{\mathrm{inc}}(x;d)
=
\exp\!\left(ik\,x\cdot d\right).
$$

The outgoing 2D Green's function used by the code is

$$
\Phi_k(x,y)
=
\frac{i}{4}H_0^{(1)}\!\left(k\lVert x-y\rVert\right),
$$

where $H_0^{(1)}$ is the zeroth-order Hankel function of the first kind.

### 2. Penetrable media and contrast

For a spatially varying wave speed $c(x)$, the code represents the medium using the contrast

$$
m(x)
=
\left(\frac{c_0}{c(x)}\right)^2-1.
$$

With this convention, the inhomogeneous Helmholtz equation is

$$
\left[
\Delta+k^2\bigl(1+m(x)\bigr)
\right]u(x)=0.
$$

The corresponding Lippmann–Schwinger volume integral equation is

$$
u(x)
=
u^{\mathrm{inc}}(x)
+
k^2\int_D
\Phi_k(x,y)\,m(y)\,u(y)\,dy.
$$

Unlike a single-scattering approximation, this equation uses the **total internal field** $u$ in the integrand. It therefore accounts for repeated interactions between the wave and the inhomogeneous medium.

The implementation discretizes the integral equation on active grid cells and solves the resulting dense linear system:

$$
\left(I-k^2G\,\operatorname{diag}(m)\right)u
=
u^{\mathrm{inc}}.
$$

The diagonal self-interaction is treated with a Richmond-style cell integral rather than evaluating the singular Green's function at zero distance.

### 3. Synthetic tissue phantom

`make_tissue_phantom()` constructs a deterministic, hand-defined contrast map containing:

| Phantom region | Contrast $m$ | Role in the experiment |
|:--|--:|:--|
| Elliptical outer region | $+0.20$ | Background soft-tissue-like region |
| Circular inclusion | $+0.65$ | Higher-contrast inclusion |
| Circular inclusion | $-0.15$ | Lower-contrast, fluid-like inclusion |

These are dimensionless synthetic contrast values for controlled experiments. They are not clinical measurements or calibrated biological tissue parameters.

### 4. Circular reference obstacle

For a circular obstacle of radius $a$, the code uses a Fourier–Bessel expansion. The radial modal coefficients differ according to the boundary condition.

For a **sound-soft** (Dirichlet) circle:

$$
a_n^{\mathrm{soft}}
=
- i^n
\frac{J_n(ka)}{H_n^{(1)}(ka)}.
$$

For a **sound-hard** (Neumann) circle:

$$
a_n^{\mathrm{hard}}
=
- i^n
\frac{J_n'(ka)}{H_n^{(1)\prime}(ka)}.
$$

Here $J_n$ is the Bessel function of the first kind, and $H_n^{(1)}$ is the Hankel function of the first kind. The resulting series provides a reference solution for comparing scattered fields and far-field patterns.

### 5. First-order Born approximation

The full Lippmann–Schwinger equation is nonlinear in the unknown contrast through the internal field. Under a weak-scattering assumption, the first-order Born approximation replaces the internal total field by the incident field:

$$
u(y)\approx u^{\mathrm{inc}}(y).
$$

The scattered field is then approximated by

$$
u^{\mathrm{sc}}(x)
\approx
k^2\int_D
\Phi_k(x,y)\,m(y)\,u^{\mathrm{inc}}(y)\,dy.
$$

This turns the forward map into a linear operator in $m$. It is computationally convenient, but it can become inaccurate when the contrast is strong or multiple scattering is important.

## Computational methods

### Forward scattering

| Module | Method | Purpose |
|:--|:--|:--|
| `waves.py` | Plane waves and 2D Green's function | Construct incident fields and point-source fields |
| `forward/circle.py` | Fourier–Bessel series | Compute reference scattering from sound-soft / sound-hard circles |
| `forward/tissue.py` | Lippmann–Schwinger solver | Compute the internal field and scattered field for penetrable media |
| `forward/tissue.py` | Born approximation | Provide a linearized weak-scattering comparison |

### Inverse imaging

The multistatic experiment uses several incident directions and records the scattered field at an array of receiver locations. After stacking measurements, the linearized inverse problem is written schematically as

$$
A m\approx b,
$$

where $m$ is the discretized contrast, $b$ contains the complex sensor measurements, and $A$ is the Born scattering operator.

Because the data are complex while the phantom contrast is real-valued, the implementation stacks real and imaginary parts to form a real-valued system:

$$
A_{\mathbb R}
=
\begin{bmatrix}
\operatorname{Re}(A)\\
\operatorname{Im}(A)
\end{bmatrix},
\qquad
b_{\mathbb R}
=
\begin{bmatrix}
\operatorname{Re}(b)\\
\operatorname{Im}(b)
\end{bmatrix}.
$$

#### Tikhonov regularization

Direct inversion is unstable because the inverse problem is ill-posed: small perturbations in the measurements can cause large changes in the reconstructed contrast.

The code solves the regularized least-squares problem

$$
m_\alpha
=
\underset{m}{\operatorname{argmin}}
\left(
\lVert A_{\mathbb R}m-b_{\mathbb R}\rVert_2^2
+
\alpha\lVert m\rVert_2^2
\right).
$$

Using the singular value decomposition

$$
A_{\mathbb R}=U\Sigma V^T,
$$

the solution applies the filter

$$
f_j(\alpha)
=
\frac{\sigma_j}{\sigma_j^2+\alpha}.
$$

This suppresses unstable contributions from small singular values. The implementation also includes Morozov's discrepancy principle, which chooses the regularization parameter so that the residual is consistent with the expected noise level:

$$
\lVert A_{\mathbb R}m_\alpha-b_{\mathbb R}\rVert_2
\approx
\tau\,\delta,
$$

where $\delta$ is the noise norm and $\tau$ is a safety factor.

#### Born Iterative Method (BIM)

The one-step Born method uses the incident field inside the scattering operator. BIM improves this approximation iteratively:

1. Estimate the contrast using the current linearized operator.
2. Solve the full Lippmann–Schwinger problem for the current contrast estimate.
3. Update the internal fields.
4. Rebuild the linearized operator using those updated fields.
5. Repeat for the configured number of iterations.

The experiment records the relative data misfit at each iteration so that the iterative behavior can be inspected.

#### Linear Sampling Method (LSM)

The Linear Sampling Method is used for qualitative shape detection. It constructs a far-field operator $F$ from the simulated far-field measurements and, for each sampling point $z$, solves a regularized equation of the form

$$
F g_z\approx\Phi_\infty(\cdot,z).
$$

The indicator used in this implementation is

$$
I(z)=\frac{1}{\lVert g_z\rVert_2}.
$$

Large values of $I(z)$ indicate candidate points inside the scatterer. This is a **shape indicator**, not a quantitative estimate of the material contrast.

## Experiments

The numbered scripts in `experiments/` are intended to be run independently.

| Script | Experiment | Main outputs |
|:--|:--|:--|
| `01_waves.py` | Plane waves, point source, and time-harmonic wave motion | `01_wave_comparison.png`, `01_wave_motion.gif` |
| `02_circle_scattering.py` | Low-/high-wavenumber diffraction, sound-soft / sound-hard far fields | `02_circle_scattering.png`, `02_circle_diffraction.gif` |
| `03_tissue_scattering.py` | Synthetic phantom, full Lippmann–Schwinger vs. Born fields, sensor echoes | `03_tissue_born_vs_exact.png`, `03_tissue_wave.gif` |
| `04_inverse_imaging.py` | Noisy multistatic data, Born reconstruction, BIM, singular values | `04_tissue_reconstruction.png`, `04_ill_posedness_svd.png` |
| `05_linear_sampling.py` | LSM indicators for a shifted circle and penetrable tissue phantom | `05_linear_sampling.png` |

All generated files are written to `outputs/`. That directory is ignored by Git in the current repository, so the figures and animations are generated locally when you run the experiments.

### Selected experiment configurations

**Tissue forward simulation — `03_tissue_scattering.py`**

- Wavenumber: $k=6$
- Tissue computation grid: $45\times45$
- Visualization grid: $121\times121$
- Receiver ring: 64 sensors at radius 2.4
- Comparison: full Lippmann–Schwinger field vs. first-order Born field

**Inverse reconstruction — `04_inverse_imaging.py`**

- Wavenumber: $k=4.5$
- Incident directions: 16
- Receiver locations: 32
- Synthetic measurement noise: 2% relative complex Gaussian noise
- Forward data grid: $35\times35$
- Reconstruction grid: $25\times25$
- BIM iterations: 4
- Tikhonov parameter used for the regularized Born/BIM results: $\alpha=2\times10^{-2}$

The forward and reconstruction grids are intentionally different to avoid using the same discretization for both data generation and inversion.

**Linear Sampling — `05_linear_sampling.py`**

- Shifted sound-soft circle: $k=6$, 48 incident/observation angles, 2% noise
- Tissue phantom: $k=5$, 36 incident/observation angles, 2% noise
- Indicator evaluated on a $101\times101$ visualization grid

## Installation

### Requirements

- Python 3.10+
- NumPy 1.24+
- SciPy 1.11+
- Matplotlib 3.7+
- Pillow 10.0+
- pytest 7.4+ (for tests)

### 1. Clone the repository

```bash
git clone https://github.com/reverse-wink/wave-imaging.git
cd wave-imaging
```

### 2. Create a virtual environment

**Windows PowerShell**

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
```

**macOS / Linux**

```bash
python3 -m venv .venv
source .venv/bin/activate
```

### 3. Install the package and development dependencies

```bash
python -m pip install --upgrade pip
python -m pip install -e ".[dev]"
```

### 4. Run the test suite

```bash
pytest -v
```

### 5. Run an experiment

```bash
python experiments/04_inverse_imaging.py
```

Or run the complete experiment sequence:

```bash
python experiments/01_waves.py
python experiments/02_circle_scattering.py
python experiments/03_tissue_scattering.py
python experiments/04_inverse_imaging.py
python experiments/05_linear_sampling.py
```

The generated figures and animations will appear in `outputs/`.

## Use the Python package

The source uses a `src/` layout and can be imported after the editable installation above.

For example, the following snippet builds the synthetic phantom, solves the full Lippmann–Schwinger forward problem, and samples the scattered field at receiver locations:

```python
from wave_imaging.forward.tissue import (
    make_tissue_phantom,
    solve_lippmann_schwinger,
    scattered_at_points,
)
from wave_imaging.grid import make_grid, sensor_ring

# Build the synthetic contrast distribution.
grid = make_grid(limit=1.2, n_points=45)
contrast = make_tissue_phantom(grid)

# Solve the forward scattering problem for one incident direction.
result = solve_lippmann_schwinger(
    grid,
    contrast,
    k=6.0,
    angle_deg=0.0,
)

# Evaluate the scattered field at 64 sensors on a surrounding ring.
sensor_x, sensor_y, _ = sensor_ring(radius=2.4, n_sensors=64)
measurements = scattered_at_points(result, sensor_x, sensor_y)
```

## Repository layout

```text
wave-imaging/
├── experiments/
│   ├── 01_waves.py
│   ├── 02_circle_scattering.py
│   ├── 03_tissue_scattering.py
│   ├── 04_inverse_imaging.py
│   └── 05_linear_sampling.py
├── src/
│   └── wave_imaging/
│       ├── grid.py
│       ├── waves.py
│       ├── forward/
│       │   ├── circle.py
│       │   └── tissue.py
│       └── inverse/
│           ├── reconstruction.py
│           ├── regularization.py
│           └── sampling.py
├── tests/
│   ├── test_waves.py
│   ├── test_circle.py
│   ├── test_tissue.py
│   ├── test_inverse.py
│   └── test_sampling.py
├── pyproject.toml
└── README.md
```

### Core module responsibilities

| File | Responsibility |
|:--|:--|
| `grid.py` | Cartesian/polar grid and circular sensor-ring utilities |
| `waves.py` | Wavenumber conversion, incident plane waves, point-source Green's function, snapshots |
| `forward/circle.py` | Circular-obstacle fields and far-field patterns |
| `forward/tissue.py` | Synthetic phantom, Lippmann–Schwinger solver, Born solver, scattered-field evaluation |
| `inverse/reconstruction.py` | Multistatic data collection, Born operator, Born and BIM reconstruction |
| `inverse/regularization.py` | Complex noise, SVD-based Tikhonov solver, Morozov parameter selection |
| `inverse/sampling.py` | Far-field matrices and Linear Sampling indicator |

## Validation and tests

The tests are intended to check mathematical properties and numerical behavior, not just whether functions execute.

| Test area | What is checked |
|:--|:--|
| Wave model | Wavelength conversion, unit-amplitude plane waves, second-order finite-difference Helmholtz convergence, 2D point-source decay |
| Circular obstacle | Sound-soft Dirichlet and sound-hard Neumann boundary conditions |
| Conservation and symmetry | 2D optical theorem and reciprocity for circular obstacles |
| Tissue forward model | Zero-contrast scattering, weak-contrast Born agreement, strong-contrast Born breakdown |
| Tissue physics | Reciprocity and optical-theorem behavior of the full Lippmann–Schwinger solver |
| Regularization | SVD Tikhonov solution and Morozov discrepancy target |
| Inverse reconstruction | Inclusion localization and BIM data-misfit improvement |
| Linear Sampling | Shifted-circle and penetrable-phantom localization with noisy far-field data |

Run the tests in your own environment with `pytest -v`; the command reports the result for the exact code and dependencies you have installed.

## Assumptions and limitations

- **2D, not 3D:** this is a two-dimensional model and does not represent a complete volumetric ultrasound system.
- **Scalar Helmholtz physics:** the implementation uses a scalar acoustic field. It does not model elastic shear waves or the full physics of real transducers.
- **Synthetic medium:** the phantom is defined mathematically in code; it is not derived from medical scans or measured tissue properties.
- **Idealized acquisition:** sensor data are simulated. Hardware response, coupling, calibration, attenuation, and other real-world acquisition effects are not comprehensively modeled.
- **Numerical discretization:** the Lippmann–Schwinger integral is discretized on a finite grid, and the resulting solver is limited by that discretization and computational cost.
- **Ill-posed inversion:** reconstruction depends on measurement geometry, noise, discretization, and regularization.
- **Qualitative LSM output:** the LSM indicator is intended to indicate shape/support, not to recover calibrated contrast values.
- **No clinical use:** the project is for numerical experimentation and education, not diagnosis or treatment.

## Reference

The mathematical framework is inspired by:

- David Colton and Rainer Kress, *Inverse Acoustic and Electromagnetic Scattering Theory*, Applied Mathematical Sciences, Springer.

This repository implements selected models and numerical experiments related to inverse scattering; it is not a complete implementation of the book.

## License

There is currently no license file in this repository. Until a license is added, the code should be treated as **all rights reserved**. Do not assume that reuse, modification, or redistribution is permitted.
