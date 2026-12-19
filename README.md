<div align="center">

# 🌊 Wave Imaging

### Making the invisible visible.

**Send acoustic waves. Study their echoes. Reconstruct what lies beneath.**

<p>
  <img src="https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white" alt="Python 3.10+">
  <img src="https://img.shields.io/badge/NumPy-1.24%2B-013243?logo=numpy&logoColor=white" alt="NumPy">
  <img src="https://img.shields.io/badge/SciPy-1.11%2B-8CAAE6?logo=scipy&logoColor=white" alt="SciPy">
  <img src="https://img.shields.io/badge/Matplotlib-visualization-11557C" alt="Matplotlib">
  <img src="https://img.shields.io/badge/Tests-pytest-0A9EDC?logo=pytest&logoColor=white" alt="pytest">
</p>

[Explore the simulations](#-explore-the-simulations) · [How it works](#-how-it-works) · [Numerical validation](#-numerical-validation) · [Run locally](#-run-locally)

<img src="docs/assets/wave-propagation.gif" alt="Acoustic wave propagation across a two-dimensional domain" width="820">

<sub>2D ACOUSTIC SCATTERING · INVERSE IMAGING · SCIENTIFIC COMPUTING</sub>

</div>

---

> **Scope:** Wave Imaging is a computational study of two-dimensional scalar acoustic scattering and inverse imaging. It uses synthetic phantoms and simulated measurements. It is not a clinical ultrasound system, a diagnostic tool, or a three-dimensional medical-imaging product.

## The idea

Imagine a sealed object. You cannot see what is inside, but you can send sound waves towards it and measure the echoes that return.

Those echoes carry information about the shape and material properties of the object. The challenge is to work backwards from the measurements and estimate the hidden structure.

Wave Imaging brings together two connected problems:

| Forward scattering | Inverse imaging |
|:--|:--|
| **Known object → predicted waves** | **Measured waves → estimated object** |
| Simulate how a material scatters an incident acoustic field. | Infer the material contrast or the support of an unknown scatterer. |

The central question is not simply whether an image can be produced. It is whether the forward model, numerical discretisation and inverse method are accurate enough for the reconstruction to be meaningful.

## 🧭 Explore the simulations

The experiments move from elementary wave fields to scattering, reconstruction and numerical verification.

<table>
  <tr>
    <td width="50%">
      <a href="experiments/01_waves.py"><strong>01 · Waves in motion</strong></a><br>
      Plane waves, point sources, wavelength and phase.<br><br>
      <img src="docs/assets/wave-fields.png" alt="Plane-wave and point-source fields" width="100%">
    </td>
    <td width="50%">
      <a href="experiments/02_circle_scattering.py"><strong>02 · Circular scattering</strong></a><br>
      Diffraction by ideal sound-soft and sound-hard obstacles.<br><br>
      <img src="docs/assets/circle-scattering.png" alt="Scattering by a circular obstacle" width="100%">
    </td>
  </tr>
  <tr>
    <td width="50%">
      <a href="experiments/03_tissue_scattering.py"><strong>03 · Heterogeneous media</strong></a><br>
      Compare the Born approximation with the Lippmann–Schwinger model.<br><br>
      <img src="docs/assets/tissue-born-vs-exact.png" alt="Born and Lippmann–Schwinger field comparison" width="100%">
    </td>
    <td width="50%">
      <a href="experiments/04_inverse_imaging.py"><strong>04 · Inverse reconstruction</strong></a><br>
      Reconstruct a synthetic contrast distribution from noisy measurements.<br><br>
      <img src="docs/assets/reconstruction.png" alt="Synthetic inverse-scattering reconstruction" width="100%">
    </td>
  </tr>
</table>

<div align="center">
  <a href="experiments/05_linear_sampling.py"><strong>05 · Linear Sampling Method</strong></a><br>
  A qualitative indicator for locating a scatterer's support.
  <br><br>
  <img src="docs/assets/linear-sampling.png" alt="Linear Sampling Method shape indicator" width="78%">
</div>

## 🔄 How it works

The forward and inverse stages are kept separate. This allows the project to generate synthetic measurements, introduce controlled noise, and reconstruct using a different grid or model.

```mermaid
flowchart TD
    A[Define a 2D material contrast] --> B[Choose incident waves]
    B --> C[Forward scattering model]
    C --> D[Sample fields at receiver locations]
    D --> E[Add controlled measurement noise]
    E --> F[Build the inverse problem]
    F --> G[Tikhonov / Born / BIM]
    F --> H[Spatial TV reconstruction]
    F --> I[Linear Sampling indicator]
    G --> J[Estimated contrast]
    H --> J
    I --> K[Qualitative shape estimate]
    C --> L[Analytical and numerical audits]
    L --> M[Validation reports]
```

## 🧠 How the physics is modelled

### Time-harmonic convention

The implementation uses the time convention below. This choice fixes the signs and outgoing-wave convention used throughout the mathematical model.

```math
p(\mathbf{x},t)=\operatorname{Re}\!\left\{u(\mathbf{x})e^{-i\omega t}\right\}.
```

For a homogeneous, source-free background, the complex field satisfies the Helmholtz equation:

```math
\Delta u(\mathbf{x})+k_0^2u(\mathbf{x})=0,\qquad \mathbf{x}\notin\overline{D}.
```

The background wavenumber is related to frequency, sound speed and wavelength by

```math
k_0=\frac{\omega}{c_0}=\frac{2\pi f}{c_0}=\frac{2\pi}{\lambda}.
```

Here, `u` is the complex acoustic field, `k₀` is the background wavenumber, `ω` is angular frequency, `f` is frequency, `c₀` is background sound speed, and `λ` is wavelength. The sign convention, units and model assumptions are recorded in [`docs/math_contract_2d.md`](docs/math_contract_2d.md).

### Incident and scattered fields

The total field is the sum of the incident and scattered fields:

```math
u(\mathbf{x})=u^{\mathrm{inc}}(\mathbf{x})+u^{\mathrm{sc}}(\mathbf{x}).
```

For a plane wave travelling in direction `d = (cos α, sin α)`, the incident field is

```math
u^{\mathrm{inc}}(\mathbf{x};\mathbf{d})=\exp\!\left(ik_0\,\mathbf{x}\cdot\mathbf{d}\right).
```

### Penetrable media and contrast

For the project's constant-density, variable-sound-speed model, the material is represented by the contrast

```math
m(\mathbf{x})=\left(\frac{c_0}{c(\mathbf{x})}\right)^2-1.
```

With this definition, the inhomogeneous Helmholtz equation is

```math
\left[\Delta+k_0^2\bigl(1+m(\mathbf{x})\bigr)\right]u(\mathbf{x})=0.
```

The two-dimensional outgoing Green's function under the `exp(−iωt)` convention is

```math
\Phi_{k_0}(\mathbf{x},\mathbf{y})=\frac{i}{4}H_0^{(1)}\!\left(k_0\lVert\mathbf{x}-\mathbf{y}\rVert\right),
```

where `H₀⁽¹⁾` is the order-zero Hankel function of the first kind. The Lippmann–Schwinger equation is

```math
\begin{aligned}
u(\mathbf{x})
&=u^{\mathrm{inc}}(\mathbf{x})\\
&\quad+k_0^2\int_D
\Phi_{k_0}(\mathbf{x},\mathbf{y})m(\mathbf{y})u(\mathbf{y})\,d\mathbf{y}.
\end{aligned}
```

The integral equation uses the **total internal field** in the scattering interaction, so it accounts for repeated interactions within the chosen scalar model. In code, the integral is discretised over grid cells and the resulting finite-dimensional system is solved numerically. This is a numerical solution of the discrete system—not an exact solution of the continuous equation.

The diagonal self-interaction is treated using a Richmond-style cell integral. A dedicated benchmark compares the equal-area-disk approximation with an 8-fold symmetric square-cell integral; the measured difference is reported in the validation section below.

### Circular reference obstacles

For an ideal circular obstacle of radius `a`, the field is represented with a Fourier–Bessel (Mie-series) expansion. The modal coefficients depend on the boundary condition.

**Sound-soft (Dirichlet) circle**

```math
 a_n^{\mathrm{soft}}=-i^n\frac{J_n(k_0a)}{H_n^{(1)}(k_0a)}.
```

**Sound-hard (Neumann) circle**

```math
 a_n^{\mathrm{hard}}=-i^n\frac{J_n'(k_0a)}{{H_n^{(1)}}'(k_0a)}.
```

Here, `Jₙ` is the Bessel function of the first kind and `Hₙ⁽¹⁾` is the Hankel function of the first kind. The code checks the corresponding boundary conditions and uses circular solutions as reference cases for scattering and far-field calculations.

### First-order Born approximation

The full Lippmann–Schwinger equation contains the unknown total field inside the integral. Under a weak-scattering approximation, the first-order Born model replaces that internal field by the incident field:

```math
u(\mathbf{y})\approx u^{\mathrm{inc}}(\mathbf{y}).
```

The resulting scattered field is linear in the contrast:

```math
\begin{aligned}
u^{\mathrm{sc}}(\mathbf{x})
&\approx k_0^2\int_D
\Phi_{k_0}(\mathbf{x},\mathbf{y})m(\mathbf{y})
\,u^{\mathrm{inc}}(\mathbf{y})\,d\mathbf{y}.
\end{aligned}
```

This makes the inverse problem easier to formulate, but the approximation can lose accuracy when contrast or multiple-scattering effects become significant.

## 🧰 Computational methods

| Method | Role in the project | Important qualification |
|:--|:--|:--|
| Fourier–Bessel circular solver | Reference scattering for sound-soft and sound-hard circles | Modal truncation is checked over tested parameter ranges; it is not a universal machine-precision guarantee. |
| Lippmann–Schwinger solver | Discretised multiple-scattering model for heterogeneous media | Accuracy depends on quadrature, grid resolution and linear-solver accuracy. |
| Born approximation | Linear, single-scattering approximation | Most appropriate for weak scattering; it can diverge from the full model as multiple scattering grows. |
| Tikhonov regularisation | Stabilises the linear inverse problem | Supports normal-equation and augmented least-squares (`method="lstsq"`) formulations. |
| Born Iterative Method (BIM) | Iteratively updates the internal-field approximation | Includes an experimental continuation schedule at 0.6, 0.85 and 1.0 times the target frequency; broader validation remains necessary. |
| Linear Sampling Method (LSM) | Qualitative support/shape indicator | Not a quantitative material-property reconstruction. |
| IRLS magnitude-weighted baseline | Diagonal, magnitude-dependent reweighting | Not spatial total variation; `solve_irls_tv_proxy()` remains a backward-compatible alias. |
| Isotropic 2D Total Variation | Spatial-gradient regularisation using Chambolle–Pock | Implemented in `solve_tv_chambolle_pock()` and tested on synthetic cases. |

## 🧩 Inverse problem and regularisation

The linearised reconstruction is written as

```math
A_{\mathbb{R}}\mathbf{m}\approx\mathbf{b}_{\mathbb{R}},
```

where `m` is the discretised real-valued contrast, `A` maps contrast to complex measurements, and `b` contains the measured data. The complex system is converted to a real-valued system by stacking real and imaginary parts:

```math
\begin{aligned}
A_{\mathbb{R}}
&=\begin{bmatrix}
\operatorname{Re}(A)\\
\operatorname{Im}(A)
\end{bmatrix},
\qquad
\mathbf{b}_{\mathbb{R}}
&=\begin{bmatrix}
\operatorname{Re}(\mathbf{b})\\
\operatorname{Im}(\mathbf{b})
\end{bmatrix}.
\end{aligned}
```

### Tikhonov regularisation

The regularised reconstruction minimises a data-misfit term together with a penalty term:

```math
\begin{aligned}
\mathbf{m}_{\alpha}
&=\underset{\mathbf{m}\in\mathbb{R}^{N}}{\operatorname{arg\,min}}\\
&\quad\left\lVert A_{\mathbb{R}}\mathbf{m}-\mathbf{b}_{\mathbb{R}}\right\rVert_2^2
+\alpha\left\lVert W\mathbf{m}\right\rVert_2^2.
\end{aligned}
```

Here, `W` defines the regularisation operator and `α` controls the trade-off between data fit and stability. The corresponding normal equations are

```math
\left(A_{\mathbb{R}}^{T}A_{\mathbb{R}}+\alpha W^{T}W\right)\mathbf{m}_{\alpha}
=A_{\mathbb{R}}^{T}\mathbf{b}_{\mathbb{R}}.
```

For the identity penalty `W = I`, an SVD of the real-stacked forward operator gives the familiar filter factors

```math
f_j(\alpha)=\frac{\sigma_j}{\sigma_j^2+\alpha}.
```

The project supports both a normal-equation route and an augmented least-squares route. The latter solves the stacked system without explicitly forming the normal equations:

```math
\begin{bmatrix}
A_{\mathbb{R}}\\
\sqrt{\alpha}W
\end{bmatrix}
\mathbf{m}
\approx
\begin{bmatrix}
\mathbf{b}_{\mathbb{R}}\\
\mathbf{0}
\end{bmatrix}.
```

This can be numerically preferable for ill-conditioned problems.

### Choosing the regularisation parameter

The Morozov discrepancy principle selects a parameter whose residual is consistent with the estimated noise level:

```math
\left\lVert A_{\mathbb{R}}\mathbf{m}_{\alpha}-\mathbf{b}_{\mathbb{R}}\right\rVert_2\approx\tau\delta,
```

where `δ` is the estimated noise norm and `τ` is a safety factor. The implementation records whether the target is feasible within the tested residual bracket. L-curve selection is also implemented using the log-residual/log-solution-norm curve and an interior curvature estimate.

### Spatial total variation

For piecewise-smooth or piecewise-constant 2D contrast fields, the Chambolle–Pock solver minimises an isotropic TV objective:

```math
\begin{aligned}
\underset{\mathbf{m}}{\operatorname{minimize}}\quad
&\frac{1}{2}\left\lVert A_{\mathbb{R}}\mathbf{m}-\mathbf{b}_{\mathbb{R}}\right\rVert_2^2\\
&+\lambda_{\mathrm{TV}}\left\lVert\nabla\mathbf{m}\right\rVert_{2,1}.
\end{aligned}
```

The discrete isotropic gradient penalty sums the Euclidean magnitude of the horizontal and vertical finite differences at each pixel. The implementation uses power-iteration scaling for the primal/dual step sizes. This is a genuine spatial-gradient TV method and is distinct from the magnitude-weighted IRLS baseline.

### Linear Sampling Method

The Linear Sampling Method is used for qualitative shape detection. For each sampling point `z`, it solves a regularised far-field equation of the form

```math
F g_{\mathbf{z}}\approx\Phi_{\infty}(\cdot,\mathbf{z}),
```

and evaluates the indicator

```math
I(\mathbf{z})=\frac{1}{\lVert g_{\mathbf{z}}\rVert_2}.
```

The indicator helps identify candidate points in the scatterer's support. It is a shape indicator, not a quantitative estimate of sound speed, density or other material parameters.

## 📊 Numerical validation

The repository includes targeted checks against analytical solutions, symmetry properties, refined quadrature and controlled inverse problems.

| Audit | Recorded result | What it supports |
|:--|:--|:--|
| Penetrable-cylinder reference | Relative far-field error **0.0017–0.0095** across tested grids (`n_points` 31–61) | Agreement of `tissue_far_field()` with an independent Fourier–Bessel series for the tested circular case. |
| Richmond self-cell comparison | **0.41%–1.44%** relative difference for `kh ∈ [0.3, 2.4]` at `k = 6` | Comparison of the equal-area-disk diagonal correction with an 8-fold symmetric square-cell integral. |
| Reciprocity audit | Approximately **2.9 × 10⁻¹⁶ to 5.4 × 10⁻¹⁶** | Reciprocity residuals for the tested symmetric penetrable-disk configurations. |
| Born vs. Lippmann–Schwinger | Relative difference approximately **0.188** at `k = 3`, `a = 0.5`, `m = 0.2` | A concrete example of the difference between a first-order model and a multiple-scattering simulation. |
| Multi-frequency TV benchmark | TV: relative L² error **0.394**, support IoU **0.84**; the tested Morozov Tikhonov choice was infeasible and had relative error **11.48** | A controlled synthetic benchmark where feasibility tracking exposed a poor Tikhonov result. |
| Aperture comparison | Full 360°: **0.394 / 0.84**; limited 180°: **0.408 / 0.75** (relative L² error / IoU) | Behaviour for one tested full- versus limited-aperture configuration. |

<sub>These are configuration-specific numerical results, not universal accuracy guarantees. The corresponding reports contain experiment settings and additional metrics.</sub>

### Additional forward sensitivity checks

- **Variable-density sensitivity proxy:** at `k = 3`, a smooth perturbation changed the scattered field by **20.9%**; a sharp core contrast change from 0.20 to 0.50 for `R ≤ 0.22` changed it by **52.7%**. This is a sensitivity study, not a full variable-density Lippmann–Schwinger implementation.
- **Complex-wavenumber attenuation check:** for the tested setup, the scattered-field norm changed from **0.2502** at `k = 3 + 0i` to **0.1587** at `k = 3 + 0.15i`, consistent with the selected causal attenuation convention. This is not a complete frequency-dependent tissue-absorption model.
- **Grid refinement audit:** records refinement behaviour and staircase-discretisation variation alongside reciprocity and Born-versus-Lippmann–Schwinger comparisons.

### Benchmark reports

The benchmark runners write machine-readable results under `reports/ugp/`, including:

- `penetrable_circle_exact_check.json`
- `richmond_vs_square.json`
- `tissue_refinement_audit.json`
- `tissue_tv_benchmark.json`
- `aperture_tv_check.json`
- `variable_density_sensitivity.json`
- `attenuation_check.json`
- `ablation_summary.csv` / `ablation_summary.json`
- `irls_alpha_sweep.json`, `irls_multinoise_sweep.csv`, and `irls_multinoise_best.json`

The legacy multi-noise ablation uses a controlled Fredholm-like matrix operator. The newer tissue-TV and aperture runners use multi-frequency single-scattering reconstruction operators with Lippmann–Schwinger-generated observations. These benchmark families answer different questions and should not be conflated.

## 🧪 Verification

The tests cover the mathematical contract, wave fields, circular scattering, tissue convergence and reciprocity audits, independent penetrable-cylinder comparison, inverse solvers, regularisation feasibility, angular reciprocity mapping, TV optimisation and sensitivity checks.

A recorded targeted validation run passed **19 tests across 13 test files**. This is a targeted regression result, not a claim that every physical regime has been validated.

Run the available test suite from the repository root. The full physics and tissue checks can take longer than the targeted run:

```powershell
$env:PYTHONPATH = "."
pytest -v
```

For the targeted audit suite:

```powershell
$env:PYTHONPATH = "."
pytest tests/test_math_contract.py tests/test_richmond_check.py tests/test_tissue_convergence_audit.py tests/test_penetrable_circle_exact.py tests/test_ugp_diagnostics.py tests/test_ugp_diagnostics_feasibility.py tests/test_ugp_tikhonov_solver.py tests/test_ugp_reciprocity_mapping.py tests/test_ugp_tv_solver.py tests/test_ugp_tissue_tv_benchmark.py tests/test_ugp_aperture_check.py tests/test_variable_density_check.py tests/test_attenuation_check.py -v
```

## 🚀 Run locally

**Requirements:** Python 3.10+, NumPy, SciPy, Matplotlib and Pillow. Install `pytest` through the development extra to run the tests.

### 1. Clone and install

```bash
git clone https://github.com/reverse-wink/wave-imaging.git
cd wave-imaging
python -m venv .venv
```

**Windows PowerShell**

```powershell
.\.venv\Scripts\Activate.ps1
python -m pip install -e ".[dev]"
```

**macOS / Linux**

```bash
source .venv/bin/activate
python -m pip install -e ".[dev]"
```

### 2. Run the core experiments

```bash
python experiments/01_waves.py
python experiments/02_circle_scattering.py
python experiments/03_tissue_scattering.py
python experiments/04_inverse_imaging.py
python experiments/05_linear_sampling.py
```

### 3. Run the benchmark scripts (PowerShell)

```powershell
$env:PYTHONPATH = "."
Get-ChildItem experiments\benchmarks\*.py | ForEach-Object { python $_.FullName }
```

For headless environments, set Matplotlib's backend to `Agg` before importing `pyplot`.

## 🗂️ Project structure

```text
wave-imaging/
├── docs/
│   ├── math_contract_2d.md
│   └── assets/          # experiment figures and animations
├── src/wave_imaging/
│   ├── grid.py
│   ├── waves.py
│   ├── forward/
│   │   ├── circle.py
│   │   └── tissue.py
│   └── inverse/
│       ├── reconstruction.py
│       ├── regularization.py
│       ├── sampling.py
│       └── ugp_diagnostics.py
├── experiments/
│   ├── 01_waves.py
│   ├── 02_circle_scattering.py
│   ├── 03_tissue_scattering.py
│   ├── 04_inverse_imaging.py
│   ├── 05_linear_sampling.py
│   └── benchmarks/
├── reports/ugp/
├── scripts/
│   └── collect_audit_context.ps1
├── tests/
└── pyproject.toml
```

## ⚖️ Scope and current limitations

- **Two-dimensional scalar model:** no volumetric 3D reconstruction, elastic shear waves or full vector-acoustic physics.
- **Synthetic data:** phantoms and measurements are generated computationally; they are not calibrated patient data or measured organ scans.
- **Constant-density core model:** the full variable-density operator involving density-gradient terms remains future work. The current density-related experiment is a sensitivity check, not a full variable-density solver.
- **Simplified attenuation:** the complex-wavenumber check demonstrates a selected decay convention, not a complete frequency-dependent absorption law.
- **Idealised acquisition:** finite transducer elements, pulse bandwidth, directivity, probe response, coupling, calibration and full beamforming are not comprehensively modelled.
- **Discretisation and scale:** the Lippmann–Schwinger system is discretised; dense matrices constrain practical grid size and runtime.
- **Ill-posed inversion:** reconstructions depend on noise, aperture, frequency, modelling assumptions and regularisation choices.
- **Further validation needed:** frequency continuation, higher-resolution heterogeneous phantoms and multi-seed uncertainty studies remain important next steps.
- **Not for clinical use:** the project is a scientific-computing framework, not a diagnostic or treatment system.

## 🔭 What comes next

1. Complete and validate the full variable-density Lippmann–Schwinger operator, including sharp density interfaces.
2. Extend limited-aperture studies to more arc sizes, finer grids and multi-seed confidence intervals.
3. Expand higher-resolution tissue benchmarks and independent forward-model comparisons.
4. Investigate matrix-free and FFT-based acceleration for larger two-dimensional problems.
5. Strengthen uncertainty and sensitivity reporting for quantitative reconstruction.
6. Develop a separately derived and validated 3D formulation only after the 2D foundation is sufficiently tested.

## References

- David Colton and Rainer Kress, *Inverse Acoustic and Electromagnetic Scattering Theory*, Applied Mathematical Sciences, Springer.
- The repository's governing equations, sign conventions and unit assumptions are documented in [`docs/math_contract_2d.md`](docs/math_contract_2d.md).

---

<div align="center">

**From waves to information.**

*How much can we learn about a hidden structure from the waves it scatters—and how carefully must we test the mathematics before trusting the reconstruction?*

</div>

> **License:** Check the repository for a `LICENSE` file before reusing or redistributing this code. If no license is present, the default copyright terms apply.
