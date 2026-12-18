 <div align="center">

# 🌊 wave-imaging

### SEE WHAT WAVES REVEAL.

**A 2D acoustic wave scattering & inverse imaging simulator built with Python.**

[![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?style=for-the-badge&logo=python&logoColor=white)](https://www.python.org/)
[![NumPy](https://img.shields.io/badge/NumPy-Scientific%20Computing-013243?style=for-the-badge&logo=numpy&logoColor=white)](https://numpy.org/)
[![SciPy](https://img.shields.io/badge/SciPy-Numerical%20Methods-8CAAE6?style=for-the-badge&logo=scipy&logoColor=white)](https://scipy.org/)
[![Matplotlib](https://img.shields.io/badge/Matplotlib-Visualization-11557C?style=for-the-badge&logo=plotly&logoColor=white)](https://matplotlib.org/)
[![Tests](https://img.shields.io/badge/Testing-pytest-0A9EDC?style=for-the-badge&logo=pytest&logoColor=white)](https://pytest.org/)

<br>

*What if we could send waves into an object, listen to the echoes, and reconstruct what is hidden inside?*

**wave-imaging** turns that idea into a computational experiment.

<br>

[Explore the project](#-the-idea) · [See how it works](#-the-virtual-experiment) · [Explore the mathematics](#-behind-the-mathematics) · [Get started](#-getting-started)

</div>

---

> [!NOTE]
> **For everyone:** You do not need to know inverse scattering to understand the idea behind this project. Start with the visual experiment below. The mathematics is available in a separate section later in this README.

> [!IMPORTANT]
> This is a **synthetic 2D scientific-computing simulator**, not a real medical ultrasound machine. It uses a scalar Helmholtz model and mathematically defined phantoms. It does not use patient data and is not intended for clinical diagnosis.

# 🔭 The idea

Imagine standing outside a closed box.

You cannot see what's inside, but you can send waves toward it and measure the echoes that return.

Different internal structures interact with the waves differently. Those interactions change the echoes.

Now imagine trying to work backwards:

**Can we use those echoes to figure out what is inside the box?**

That's the central idea behind inverse wave scattering.

This project explores two connected problems:

<div align="center">

| 🌊 FORWARD PROBLEM | 🧩 INVERSE PROBLEM |
|:---:|:---:|
| I know the object. | I know the measurements. |
| What waves will it scatter? | What object produced these waves? |
| Simulate the echoes. | Reconstruct the hidden structure. |

</div>

The project implements both sides of this experiment, from mathematically tractable circular obstacles to a more complicated synthetic tissue phantom.

# 🧪 The virtual experiment

Here is the complete journey:

```mermaid
flowchart TD
    A(["🧬 Create a virtual object"]) --> B(["🌊 Send acoustic waves"])
    B --> C(["📡 Calculate scattered waves"])
    C --> D(["📍 Record sensor measurements"])
    D --> E(["〰️ Add measurement noise"])
    E --> F{"Choose reconstruction method"}
    F --> G["Born Reconstruction"]
    F --> H["Born Iterative Method"]
    F --> I["Linear Sampling Method"]
    G --> J(["🖼️ Reconstructed contrast"])
    H --> J
    I --> K(["🎯 Estimated object shape"])
    style A fill:#e0f2fe,stroke:#0284c7,color:#0c4a6e
    style J fill:#dcfce7,stroke:#16a34a,color:#14532d
    style K fill:#fef3c7,stroke:#d97706,color:#78350f
```

### How it works, in simple terms

| Step | What happens |
|:--:|:--|
| **01** | We create an artificial 2D object with regions having different acoustic properties. |
| **02** | We illuminate the object using waves travelling in different directions. |
| **03** | We solve the wave-scattering problem to calculate the echoes. |
| **04** | We place virtual sensors around the object and record the scattered field. |
| **05** | We introduce controlled noise to imitate imperfect measurements. |
| **06** | We use inverse-scattering algorithms to estimate the unknown object. |

The interesting part is that the final step is not straightforward. Recovering an object from noisy wave measurements is an ill-posed mathematical problem.

That is exactly what makes this project interesting.

# 🧡 Meet the synthetic phantom

The project includes a virtual tissue-like object containing three different regions.

| Structure | Contrast | Meaning in the experiment |
|:--|--:|:--|
| Elliptical region | `+0.20` | Background tissue-like region |
| Circular inclusion | `+0.65` | Higher-contrast inclusion |
| Circular inclusion | `−0.15` | Lower-contrast, fluid-like inclusion |

The contrast values are dimensionless and defined synthetically in the code. They are not measured biological properties.

The purpose is to create an asymmetric object with multiple structures, so that the reconstruction algorithms have something meaningful to discover.

# 🎬 Explore the experiments

The project is organised as five experiments. Each one introduces another part of the underlying physics or inverse problem.

<details open>
<summary><strong>01 · Wave propagation</strong></summary>

### Start with the waves themselves.

Before introducing an object, we need to understand the waves travelling through the domain.

This experiment visualises:

- Plane waves at different wavenumbers and directions.
- A 2D point source.
- The outgoing Helmholtz Green's function.
- Time-harmonic wave snapshots and animations.

**Run:**

```bash
python experiments/01_waves.py
```

**Generated visualisations:**

- `01_wave_comparison.png`
- `01_wave_motion.gif`

</details>

<details>
<summary><strong>02 · Scattering by a circular obstacle</strong></summary>

### What happens when a wave encounters an obstacle?

We introduce a circular object and calculate the resulting scattered field using an analytical Fourier–Bessel series solution.

The experiment compares:

- Low-frequency and high-frequency scattering.
- Sound-soft and sound-hard boundary conditions.
- Total fields and scattered fields.
- Angular far-field patterns.

**Run:**

```bash
python experiments/02_circle_scattering.py
```

**Generated visualisations:**

- `02_circle_scattering.png`
- `02_circle_diffraction.gif`

</details>

<details>
<summary><strong>03 · Scattering by a tissue-like object</strong></summary>

### Move from a simple boundary to an inhomogeneous medium.

A circular obstacle has a sharply defined boundary. A penetrable medium is more complicated because the wave interacts with the material throughout its interior.

This experiment introduces:

- The synthetic tissue phantom.
- The full Lippmann–Schwinger forward solver.
- Multiple scattering.
- The first-order Born approximation.
- Sensor measurements around the phantom.

The experiment compares the full solution against the Born approximation to show what is lost when internal multiple scattering is ignored.

**Run:**

```bash
python experiments/03_tissue_scattering.py
```

**Generated visualisations:**

- `03_tissue_born_vs_exact.png`
- `03_tissue_wave.gif`

</details>

<details>
<summary><strong>04 · Inverse image reconstruction</strong></summary>

### Can we recover the object from its echoes?

This is where the inverse problem begins.

We generate synthetic measurements from a known phantom and attempt to recover its contrast distribution.

Three reconstructions are compared:

1. **Unregularized inversion** — demonstrates how unstable inversion can amplify measurement noise.
2. **One-step Born + Tikhonov** — uses a linear approximation with regularization.
3. **Born Iterative Method** — repeatedly updates the estimated internal fields and contrast.

The experiment deliberately uses different grids for generating measurements and reconstructing the object.

**Experimental configuration:**

| Parameter | Value |
|:--|--:|
| Wavenumber | `4.5` |
| Incident directions | `16` |
| Receiver locations | `32` |
| Relative measurement noise | `2%` |
| Forward grid | `35 × 35` |
| Reconstruction grid | `25 × 25` |
| BIM iterations | `4` |
| Regularization parameter | `0.02` |

**Run:**

```bash
python experiments/04_inverse_imaging.py
```

**Generated visualisations:**

- `04_tissue_reconstruction.png`
- `04_ill_posedness_svd.png`

</details>

<details>
<summary><strong>05 · Linear Sampling Method</strong></summary>

### Can we identify the shape without knowing the material?

The Linear Sampling Method takes a different approach.

Instead of directly recovering the material contrast, it constructs an indicator function that highlights the likely region occupied by a scatterer.

The experiment tests this method on:

- An off-centre sound-soft circular obstacle.
- The asymmetric penetrable tissue phantom.
- Far-field measurements containing `2%` noise.

**Run:**

```bash
python experiments/05_linear_sampling.py
```

**Generated visualisation:**

- `05_linear_sampling.png`

</details>

---

# 🧠 What makes this project interesting?

### 1. Analytical and numerical scattering

The circular obstacle solver gives us a mathematically tractable reference case. We then move to a penetrable medium, where the field must be obtained by solving an integral equation numerically.

### 2. Multiple scattering

The full tissue solver accounts for the interaction between the wave and the inhomogeneous medium through the internal total field.

This lets us investigate where simpler approximations become inadequate.

### 3. Ill-posed inverse problems

A small amount of measurement noise can have a large effect on a reconstruction.

The project explores this using singular values, Tikhonov regularization, and noise-controlled experiments.

### 4. Different answers to different inverse questions

Quantitative contrast reconstruction and qualitative shape detection are not the same task.

The project explores both through BIM/Born reconstruction and the Linear Sampling Method.

---

# 📐 Behind the mathematics

The implementation is inspired by the mathematical framework in:

*David Colton and Rainer Kress — Inverse Acoustic and Electromagnetic Scattering Theory.*

The following sections explain the mathematical models behind the implementation.

<details>
<summary><strong>01 · The Helmholtz equation and incident waves</strong></summary>

For a time-harmonic scalar acoustic field in a homogeneous background, the field satisfies the Helmholtz equation outside the scatterer:

```math
(\Delta + k^2)u(x) = 0,
\qquad x \notin \overline{D}.
```

The total field is decomposed into an incident field and a scattered field:

```math
u(x) = u^{\mathrm{inc}}(x) + u^{\mathrm{sc}}(x).
```

For a plane wave travelling in direction

```math
d = (\cos\alpha,\sin\alpha),
```

the incident field is:

```math
u^{\mathrm{inc}}(x;d)
=
\exp\!\left(ik\,x\cdot d\right).
```

The wavenumber is related to angular frequency and background sound speed by:

```math
k = \frac{\omega}{c_0}.
```

The outgoing 2D Green's function implemented in the project is:

```math
\Phi_k(x,y)
=
\frac{i}{4}H_0^{(1)}\!\left(k\lVert x-y\rVert\right).
```

Here, $H_0^{(1)}$ is the zeroth-order Hankel function of the first kind.

</details>

<details>
<summary><strong>02 · Contrast and the Lippmann–Schwinger equation</strong></summary>

A spatially varying medium is represented using the contrast function:

```math
m(x)
=
\left(\frac{c_0}{c(x)}\right)^2-1.
```

The corresponding inhomogeneous Helmholtz equation is:

```math
\left[
\Delta + k^2(1+m(x))
\right]u(x)=0.
```

Its volume-integral representation is:

```math
u(x)
=
u^{\mathrm{inc}}(x)
+
k^2\int_D
\Phi_k(x,y)m(y)u(y)\,dy.
```

The important difference from a weak-scattering approximation is that the integral contains the **internal total field** $u(y)$.

This allows the model to account for multiple scattering inside the object.

The discretised system solved by the implementation is:

```math
\left[
I-k^2G\,\operatorname{diag}(m)
\right]u
=
u^{\mathrm{inc}}.
```

The diagonal self-interaction term uses a Richmond-style cell integration to handle the Green's function self-interaction over a grid cell.

</details>

<details>
<summary><strong>03 · Fourier–Bessel solution for a circular obstacle</strong></summary>

The circular obstacle solver uses a Fourier–Bessel expansion, allowing the scattered field to be computed analytically through cylindrical harmonics.

For a sound-soft obstacle, the modal coefficients are:

```math
a_n^{\mathrm{soft}}
=
-i^n
\frac{J_n(ka)}{H_n^{(1)}(ka)}.
```

For a sound-hard obstacle:

```math
a_n^{\mathrm{hard}}
=
-i^n
\frac{J_n'(ka)}{H_n^{(1)\prime}(ka)}.
```

Where:

- $J_n$ is the Bessel function of the first kind.
- $H_n^{(1)}$ is the Hankel function of the first kind.
- $a$ is the radius of the obstacle.
- $k$ is the wavenumber.

The two boundary conditions are:

**Sound-soft (Dirichlet):**

```math
u = 0
\qquad \text{on } \partial D.
```

**Sound-hard (Neumann):**

```math
\frac{\partial u}{\partial n}=0
\qquad \text{on } \partial D.
```

These analytical solutions provide reference cases for validating the circular scattering implementation.

</details>

<details>
<summary><strong>04 · The first-order Born approximation</strong></summary>

The full Lippmann–Schwinger model requires the internal total field.

Under a weak-scattering assumption, we approximate:

```math
u(y)\approx u^{\mathrm{inc}}(y).
```

Substituting this into the volume integral gives:

```math
u^{\mathrm{sc}}(x)
\approx
k^2\int_D
\Phi_k(x,y)m(y)u^{\mathrm{inc}}(y)\,dy.
```

The resulting forward model is linear in the unknown contrast $m$.

This makes it attractive for inverse reconstruction, but it can become inaccurate when multiple scattering is significant.

</details>

<details>
<summary><strong>05 · Tikhonov regularization and SVD</strong></summary>

The linearised inverse problem can be expressed as:

```math
Am\approx b,
```

where $m$ is the discretised contrast and $b$ contains the synthetic sensor measurements.

Since the measured field is complex-valued but the phantom contrast is real-valued, the implementation stacks real and imaginary parts:

```math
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
```

Direct inversion is unstable, so the implementation solves the Tikhonov-regularized problem:

```math
m_\alpha
=
\underset{m}{\operatorname{argmin}}
\left[
\lVert A_{\mathbb R}m-b_{\mathbb R}\rVert_2^2
+
\alpha\lVert m\rVert_2^2
\right].
```

Using the singular value decomposition:

```math
A_{\mathbb R}=U\Sigma V^T,
```

the solution applies the filter:

```math
f_j(\alpha)
=
\frac{\sigma_j}{\sigma_j^2+\alpha}.
```

This reduces the influence of poorly determined singular modes.

The implementation also includes Morozov's discrepancy principle:

```math
\lVert A_{\mathbb R}m_\alpha-b_{\mathbb R}\rVert_2
\approx
\tau\delta,
```

where $\delta$ represents the noise norm and $\tau$ is a tolerance factor.

</details>

<details>
<summary><strong>06 · Born Iterative Method and Linear Sampling</strong></summary>

**Born Iterative Method**

BIM improves upon a single-step Born approximation by repeatedly updating the estimated contrast and internal fields.

The implementation follows this process:

1. Estimate the contrast with the current linearised operator.
2. Solve the full Lippmann–Schwinger equation for the current estimate.
3. Calculate updated internal fields.
4. Rebuild the scattering operator.
5. Repeat for the configured number of iterations.

The experiment tracks the relative nonlinear data misfit:

```math
\frac{\lVert b_{\mathrm{pred}}-b_{\mathrm{meas}}\rVert_2}
{\lVert b_{\mathrm{meas}}\rVert_2}.
```

**Linear Sampling Method**

LSM uses the far-field operator to investigate the support of an unknown scatterer.

For each sampling location $z$, the method considers a regularized equation of the form:

```math
Fg_z\approx\Phi_\infty(\cdot,z).
```

The indicator implemented in the project is:

```math
I(z)=\frac{1}{\lVert g_z\rVert_2}.
```

Large values indicate candidate locations inside the scatterer.

Unlike BIM, the goal here is **qualitative shape identification**, not quantitative contrast reconstruction.

</details>

---

# 🏗️ Project architecture

The repository follows a modular `src/` layout that separates physical modelling, forward solvers, inverse algorithms, experiments, and tests.

```text
wave-imaging/
│
├── experiments/
│   ├── 01_waves.py
│   ├── 02_circle_scattering.py
│   ├── 03_tissue_scattering.py
│   ├── 04_inverse_imaging.py
│   └── 05_linear_sampling.py
│
├── src/
│   └── wave_imaging/
│       ├── grid.py
│       ├── waves.py
│       │
│       ├── forward/
│       │   ├── circle.py
│       │   └── tissue.py
│       │
│       └── inverse/
│           ├── reconstruction.py
│           ├── regularization.py
│           └── sampling.py
│
├── tests/
│   ├── test_waves.py
│   ├── test_circle.py
│   ├── test_tissue.py
│   ├── test_inverse.py
│   └── test_sampling.py
│
├── pyproject.toml
└── README.md
```

### Module responsibilities

| Module | Responsibility |
|:--|:--|
| `grid.py` | 2D grids, polar coordinates, circular sensor arrangements |
| `waves.py` | Incident plane waves, point sources, Green's function, wavenumber conversion |
| `forward/circle.py` | Exact circular-obstacle scattering and far-field patterns |
| `forward/tissue.py` | Synthetic phantom, Lippmann–Schwinger solver, Born solver |
| `inverse/reconstruction.py` | Multistatic data collection, Born reconstruction, BIM |
| `inverse/regularization.py` | Complex Gaussian noise, SVD-based Tikhonov, Morozov selection |
| `inverse/sampling.py` | Far-field matrices and Linear Sampling indicator |

# ✅ Numerical validation

The test suite is designed to verify mathematical and numerical behaviour, not merely whether the functions execute.

| Test category | What is checked |
|:--|:--|
| Wave model | Wavelength conversion, plane-wave amplitude, Helmholtz finite-difference convergence, point-source decay |
| Circular scattering | Dirichlet and Neumann boundary conditions |
| Mathematical physics | 2D optical theorem and reciprocity |
| Tissue forward model | Zero contrast, weak/strong contrast behaviour |
| Tissue physics | Reciprocity and optical-theorem behaviour of the full solver |
| Regularization | SVD Tikhonov solution and Morozov discrepancy target |
| Inverse reconstruction | Noisy inclusion localization and BIM misfit improvement |
| Shape reconstruction | LSM localization of a shifted circle and tissue phantom |

Run the tests locally:

```bash
pytest -v
```

# 🚀 Getting started

### Requirements

| Dependency | Minimum version |
|:--|--:|
| Python | 3.10 |
| NumPy | 1.24 |
| SciPy | 1.11 |
| Matplotlib | 3.7 |
| Pillow | 10.0 |
| pytest | 7.4 |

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

### 3. Install dependencies

Install the package in editable mode with development dependencies:

```bash
python -m pip install --upgrade pip
python -m pip install -e ".[dev]"
```

### 4. Run the tests

```bash
pytest -v
```

### 5. Run the experiments

Start with:

```bash
python experiments/01_waves.py
```

Then continue:

```bash
python experiments/02_circle_scattering.py
python experiments/03_tissue_scattering.py
python experiments/04_inverse_imaging.py
python experiments/05_linear_sampling.py
```

All generated plots and animations are written to the `outputs/` directory.

# 🧑‍💻 Use the package in Python

After installation, the simulator can be imported and used directly.

For example, this snippet creates the phantom, solves the full forward scattering problem, and evaluates the scattered field at surrounding sensors:

```python
from wave_imaging.forward.tissue import (
    make_tissue_phantom,
    solve_lippmann_schwinger,
    scattered_at_points,
)
from wave_imaging.grid import make_grid, sensor_ring

# Create the 2D domain and synthetic contrast distribution.
grid = make_grid(limit=1.2, n_points=45)
contrast = make_tissue_phantom(grid)

# Solve the full multiple-scattering problem.
result = solve_lippmann_schwinger(
    grid,
    contrast,
    k=6.0,
    angle_deg=0.0,
)

# Place 64 virtual sensors around the object.
sensor_x, sensor_y, _ = sensor_ring(
    radius=2.4,
    n_sensors=64,
)

# Calculate the scattered field at the sensors.
measurements = scattered_at_points(
    result,
    sensor_x,
    sensor_y,
)

print("Number of sensor measurements:", len(measurements))
```

# ⚖️ Assumptions & limitations

This project is intended for exploring the mathematics and computational behaviour of inverse scattering.

- **2D model:** The implementation solves a two-dimensional problem, not a full 3D ultrasound system.
- **Scalar acoustics:** It uses the scalar Helmholtz equation rather than a complete elastic-wave or transducer model.
- **Synthetic phantom:** The object is mathematically defined in code and is not derived from an anatomical scan.
- **Idealised measurements:** Sensor readings are simulated. Hardware response, coupling, calibration, attenuation, and other real-world acquisition effects are not comprehensively modelled.
- **Discretisation:** The integral equation is approximated on finite grids, and computational cost grows with the number of active cells.
- **Ill-posed inversion:** Reconstruction quality depends on sensor geometry, noise, discretisation, and regularization.
- **Qualitative LSM:** The sampling indicator identifies likely shape/support; it does not directly produce calibrated material-property values.
- **No clinical application:** This is a numerical experimentation and educational project.

# 📚 References

The project is inspired by the inverse-scattering framework presented in:

**David Colton and Rainer Kress,** *Inverse Acoustic and Electromagnetic Scattering Theory*, Applied Mathematical Sciences, Springer.

The repository implements selected numerical methods and experiments related to this framework; it is not a complete implementation of the book.

# 📄 License

No license file is currently present in this repository. Until a license is added, the project should be treated as **all rights reserved**. Do not assume that reuse, modification, or redistribution is permitted.

---

<div align="center">

### 🌊 wave-imaging

**From waves. To echoes. To hidden structures.**

*A virtual experiment in acoustic scattering and inverse imaging.*

</div>
