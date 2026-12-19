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

[Explore the simulations](#-explore-the-simulations) · [How it works](#-how-it-works) · [Validation](#-numerical-validation) · [Run locally](#-run-locally)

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
      <img src="docs/assets/tissue-born-vs-exact.png" alt="Born and Lippmann–Schwinger tissue field comparison" width="100%">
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

The implementation uses the time-harmonic convention

$$
p(\mathbf{x},t)=\operatorname{Re}\!\left[u(\mathbf{x})e^{-i\omega t}\right].
$$

In a homogeneous source-free region, the complex field satisfies the Helmholtz equation:

$$
(\Delta+k^2)u=0,
\qquad k=\frac{\omega}{c_0}=\frac{2\pi f}{c_0}=\frac{2\pi}{\lambda}.
$$

Here, $u$ is the complex acoustic field, $k$ is the background wavenumber, $f$ is frequency, $c_0$ is background sound speed, and $\lambda$ is wavelength. The sign convention, units and model assumptions are recorded in [`docs/math_contract_2d.md`](docs/math_contract_2d.md).

<details>
<summary><strong>Expand: contrast and the Lippmann–Schwinger model</strong></summary>

For the project's constant-density, variable-sound-speed model, the contrast is

$$
m(\mathbf{x})=\left(\frac{c_0}{c(\mathbf{x})}\right)^2-1.
$$

The inhomogeneous Helmholtz equation becomes

$$
\left[\Delta+k^2(1+m(\mathbf{x}))\right]u(\mathbf{x})=0.
$$

The total field is the sum of incident and scattered fields:

$$
u(\mathbf{x})=u^{\mathrm{inc}}(\mathbf{x})+u^{\mathrm{sc}}(\mathbf{x}).
$$

The two-dimensional outgoing Green's function under the $e^{-i\omega t}$ convention is

$$
\Phi_k(\mathbf{x},\mathbf{y})=\frac{i}{4}H_0^{(1)}\!\left(k\lVert\mathbf{x}-\mathbf{y}\rVert\right),
$$

where $H_0^{(1)}$ is the order-zero Hankel function of the first kind. The Lippmann–Schwinger equation is

$$
u(\mathbf{x})=u^{\mathrm{inc}}(\mathbf{x})+k^2\int_D\Phi_k(\mathbf{x},\mathbf{y})m(\mathbf{y})u(\mathbf{y})\,d\mathbf{y}.
$$

The integral equation uses the **total internal field** in the scattering interaction, so it includes multiple scattering within the chosen scalar model. In code, the integral is discretised over grid cells and the resulting finite-dimensional system is solved numerically. This is a numerical solution of the discrete system—not an exact solution of the continuous equation.

</details>

<details>
<summary><strong>Expand: circular obstacles and boundary conditions</strong></summary>

For an ideal circular obstacle, the field is represented using a Fourier–Bessel (Mie-series) expansion. Two boundary conditions are considered:

- **Sound-soft / Dirichlet:** $u=0$ on the obstacle boundary $\partial D$.
- **Sound-hard / Neumann:** $\partial u/\partial n=0$ on $\partial D$.

The circular solver provides an analytical-series reference for checking scattering fields and far-field calculations. Its modal truncation is a numerical choice and is assessed through a dedicated penetrable-cylinder comparison.

</details>

## 🧰 Computational methods

| Method | Role in the project | Important qualification |
|:--|:--|:--|
| Fourier–Bessel circular solver | Reference scattering solutions for circular obstacles | Series truncation must be checked for the parameter range. |
| Lippmann–Schwinger solver | Discretised multiple-scattering model for heterogeneous media | Accuracy depends on quadrature, grid resolution and linear solve. |
| Born approximation | Linear, single-scattering approximation | Most appropriate for weak scattering; can diverge from the full model as multiple scattering grows. |
| Tikhonov regularisation | Stabilises the linear inverse problem | Supports normal-equation and augmented least-squares (`method="lstsq"`) formulations. |
| Born Iterative Method (BIM) | Updates the internal-field approximation iteratively | Includes an experimental continuation schedule at 0.6, 0.85 and 1.0 times the target frequency; broader validation remains necessary. |
| Linear Sampling Method (LSM) | Qualitative support/shape indicator | Not a quantitative material-property reconstruction. |
| IRLS magnitude-weighted baseline | Diagonal, magnitude-dependent reweighting | Not spatial total variation; `solve_irls_tv_proxy()` remains a backward-compatible alias. |
| Isotropic 2D Total Variation | Spatial-gradient regularisation using Chambolle–Pock | Implemented in `solve_tv_chambolle_pock()` and tested on synthetic cases. |

### Inverse problem and regularisation

The linearised reconstruction is written schematically as

$$
Am\approx b,
$$

where $m$ is the discretised real-valued contrast, $A$ maps contrast to complex measurements, and $b$ contains the measured data. Complex systems are converted to a real-stacked system by stacking their real and imaginary parts.

Tikhonov regularisation solves

$$
m_\alpha=\underset{m}{\operatorname{argmin}}\left\{\lVert Am-b\rVert_2^2+\alpha\lVert Wm\rVert_2^2\right\}.
$$

The project includes Morozov discrepancy selection with an explicit feasibility flag, L-curve selection, and two Tikhonov solution routes. The augmented least-squares route avoids explicitly forming normal equations.

The genuine isotropic TV solver minimises an objective of the form

$$
\frac{1}{2}\lVert Am-b\rVert_2^2+\lambda_{\mathrm{TV}}\lVert\nabla m\rVert_{2,1},
$$

where $\lVert\nabla m\rVert_{2,1}$ penalises spatial gradients. The Chambolle–Pock implementation uses power-iteration scaling for its step sizes on the real-stacked operator. This is distinct from the magnitude-weighted IRLS baseline.

## 📊 Numerical validation

The repository now includes targeted checks against analytical solutions, symmetry properties, refined quadrature and controlled inverse problems.

| Audit | Recorded result | What it supports |
|:--|:--|:--|
| Penetrable-cylinder reference | Relative far-field error **0.0017–0.0095** across tested grids (`n_points` 31–61) | Agreement of `tissue_far_field()` with an independent Fourier–Bessel series for the tested circular case. |
| Richmond self-cell comparison | **0.41%–1.44%** relative difference for $kh\in[0.3,2.4]$ at $k=6$ | Comparison of the equal-area-disk diagonal correction with an 8-fold symmetric square-cell integral. |
| Reciprocity audit | Approximately **$2.9\times10^{-16}$ to $5.4\times10^{-16}$** | Reciprocity residuals for the tested symmetric penetrable-disk configurations. |
| Born vs. Lippmann–Schwinger | Relative difference approximately **0.188** at $k=3$, $a=0.5$, $m=0.2$ | A concrete example of the difference between a first-order model and multiple-scattering simulation. |
| Multi-frequency TV benchmark | TV: relative $L^2$ error **0.394**, support IoU **0.84**; the tested Morozov Tikhonov choice was infeasible and had relative error **11.48** | A controlled synthetic benchmark where feasibility tracking exposed a poor Tikhonov result. |
| Aperture comparison | Full $360^\circ$: **0.394 / 0.84**; limited $180^\circ$: **0.408 / 0.75** (relative $L^2$ error / IoU) | Behaviour for one tested full- versus limited-aperture configuration. |

<sub>These are configuration-specific numerical results, not universal accuracy guarantees. The reports contain the experiment settings and additional metrics.</sub>

### Additional forward sensitivity checks

- **Variable-density sensitivity proxy:** at $k=3$, a smooth perturbation changed the scattered field by **20.9%**; a sharp core contrast change from 0.20 to 0.50 for $R\leq0.22$ changed it by **52.7%**. This is a sensitivity study, not a full variable-density Lippmann–Schwinger implementation.
- **Complex-wavenumber attenuation check:** for the tested setup, the scattered-field norm changed from **0.2502** at $k=3+0i$ to **0.1587** at $k=3+0.15i$, consistent with the selected causal attenuation convention. This is not yet a complete frequency-dependent tissue-absorption model.
- **Grid refinement audit:** records refinement behaviour and staircase-discretisation variation alongside reciprocity and Born-versus-Lippmann–Schwinger comparisons.

### Benchmark reports

The reproducible runners write machine-readable results under `reports/ugp/`, including:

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

A recorded targeted validation run passed **19 tests across 13 test files**. This is a targeted test result, not a claim that every physical regime has been validated.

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
│   └── assets/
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

- **Two-dimensional scalar model:** no volumetric 3D reconstruction, elastic waves or full vector-acoustic physics.
- **Synthetic data:** phantoms and measurements are generated computationally; they are not calibrated patient data or measured organ scans.
- **Constant-density core model:** the full variable-density operator involving $\nabla(\rho^{-1})\cdot\nabla p$ remains future work. The current density-related experiment is a sensitivity check.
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
