<div align="center">

# 🌊 Wave Imaging

### Making the invisible visible.

**Send acoustic waves. Study their echoes. Reconstruct what lies beneath.**

<img src="docs/assets/wave-propagation.gif" width="88%" alt="Animated acoustic wave propagation" />

**2D ACOUSTIC SCATTERING · INVERSE IMAGING · SCIENTIFIC COMPUTING**

![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)
![NumPy](https://img.shields.io/badge/NumPy-Numerical_Computing-013243?logo=numpy)
![SciPy](https://img.shields.io/badge/SciPy-Scientific_Computing-8CAAE6)
![Matplotlib](https://img.shields.io/badge/Matplotlib-Visualisation-11557C)

[Explore the simulations](#-explore-the-project) · [How it works](#-how-the-problem-works) · [Run it locally](#-run-the-project)

</div>

---

## The idea

Imagine you are looking at a sealed object. You cannot see what is inside, but you can send sound waves towards it and measure the echoes that come back.

Those echoes are not random. Their patterns carry information about the shape and material properties of whatever the waves encountered.

**Wave Imaging explores whether we can use those measurements to recover the hidden structure.**

<div align="center">
<img src="docs/assets/wave-fields.png" width="92%" alt="Acoustic wave fields in a two-dimensional domain" />
<sub>Wave fields contain clues about the geometry and material properties of the region they travel through.</sub>
</div>

The project brings together two connected problems:

- **Forward scattering:** Start with a known object and predict the waves it produces.
- **Inverse imaging:** Start with measured waves and estimate the unknown object or material.

The interesting part is connecting the two: building a forward model accurate enough to trust, then using it to solve an inverse problem that is naturally sensitive to noise and modelling errors.

## 🧭 Explore the project

The experiments follow the journey from simple wave behaviour to reconstruction.

```mermaid
flowchart TD
    A["🌊 Wave propagation"] --> B["⭕ Circular obstacle scattering"]
    B --> C["🧩 Heterogeneous material"]
    C --> D["📡 Synthetic measurements"]
    D --> E["🔍 Inverse reconstruction"]
    E --> F["🎯 Shape and contrast estimation"]
```

### 1. Waves in motion

Start with plane waves and point sources in a two-dimensional domain. The goal is to understand how the field changes across space and how wavelength, frequency and wave speed are related.

<div align="center">
<img src="docs/assets/wave-propagation.gif" width="86%" alt="Wave propagation animation" />
<sub>A wave field evolving through space.</sub>
</div>

For a homogeneous source-free region, a time-harmonic acoustic field satisfies the Helmholtz equation:

$$
\Delta u + k^2u = 0,
\qquad
k = \frac{2\pi}{\lambda} = \frac{2\pi f}{c}.
$$

Here, $u$ is the wave field, $k$ is the wavenumber, $\lambda$ is the wavelength, $f$ is frequency and $c$ is the wave speed.

### 2. When a wave meets an obstacle

Introduce a circular obstacle and the field changes: part of the wave is scattered by the boundary. The total field is the sum of the incident and scattered fields:

$$
u = u_{\mathrm{inc}} + u_{\mathrm{sc}}.
$$

We study two idealised boundary conditions:

- **Sound-soft (Dirichlet):** the field vanishes on the obstacle boundary, $u=0$ on $\partial D$.
- **Sound-hard (Neumann):** the normal derivative vanishes, $\partial u/\partial n=0$ on $\partial D$.

<div align="center">
<img src="docs/assets/circle-diffraction.gif" width="86%" alt="Wave diffraction around a circular obstacle" />
<br/>
<img src="docs/assets/circle-scattering.png" width="92%" alt="Circular obstacle scattering results" />
<sub>Scattering by a circular obstacle, including diffraction around its boundary.</sub>
</div>

For circular geometries, a Fourier–Bessel (Mie-series) formulation provides a reference solution. The implementation is also checked against physical and symmetry properties such as reciprocity and the two-dimensional optical theorem.

### 3. Waves inside a heterogeneous material

A more complicated target can contain several regions with different acoustic properties. Waves interact with these variations, and scattering from one part of the material can influence the field elsewhere.

<div align="center">
<img src="docs/assets/tissue-wave.gif" width="88%" alt="Wave propagation through a heterogeneous phantom" />
<sub>Wave propagation through a synthetic heterogeneous phantom.</sub>
</div>

Two forward models are compared:

**Born approximation** — a linearised, single-scattering approximation. It is useful when the contrast is weak, but it can lose accuracy when multiple scattering becomes important.

**Lippmann–Schwinger formulation** — a volume integral model that accounts for interactions between the field and the inhomogeneous material.

<div align="center">
<img src="docs/assets/tissue-born-vs-exact.png" width="94%" alt="Born approximation compared with the Lippmann-Schwinger solution" />
<sub>Comparing a linearised approximation with the full volume-model solution.</sub>
</div>

### 4. Reconstructing the hidden material

Now reverse the problem. Instead of knowing the material and predicting the measurements, assume the measurements are known and the material is hidden.

```mermaid
flowchart TD
    A["Unknown material"] --> B["Illuminate with acoustic waves"]
    B --> C["Record scattered fields"]
    C --> D["Form measurement data"]
    D --> E["Apply an inverse method"]
    E --> F["Estimate the hidden contrast"]
```

<div align="center">
<img src="docs/assets/reconstruction.png" width="94%" alt="Inverse acoustic reconstruction" />
<sub>Reconstruction from simulated scattered-field measurements.</sub>
</div>

This is difficult because inverse problems are often ill-conditioned: small perturbations in the measurements can create large changes in the recovered image. Noise, limited information and differences between the forward and reconstruction models can all affect the result.

<div align="center">
<img src="docs/assets/ill-posedness.png" width="90%" alt="Illustration of inverse-problem instability" />
<sub>Why a direct inversion can be unstable.</sub>
</div>

### 5. Different ways to solve the inverse problem

The project explores several approaches, each with a different role:

- **Tikhonov regularisation** stabilises a least-squares reconstruction by penalising large or unstable solutions.
- **Born Iterative Method (BIM)** repeatedly updates the material estimate using the mismatch between predicted and measured fields.
- **Frequency-hopping BIM** uses a continuation sequence (0.6, 0.85, then 1.0 times the final frequency) to initialise and refine the estimate.
- **Linear Sampling Method (LSM)** produces a qualitative indicator for locating an obstacle, rather than directly estimating every material parameter.
- **IRLS TV-proxy regularisation** uses diagonal, magnitude-dependent reweighting to encourage an edge-preserving style of solution.

<div align="center">
<img src="docs/assets/linear-sampling.png" width="90%" alt="Linear Sampling Method indicator image" />
<sub>A qualitative view of where an obstacle may be located.</sub>
</div>

---

## 🧠 How the problem works

This section collects the main mathematical ingredients without making the project a wall of equations.

### Forward model: Lippmann–Schwinger

For an inhomogeneous region $D$, the total field is represented by the incident field plus the field scattered by the contrast:

$$
u(x) = u_{\mathrm{inc}}(x) + k^2\int_D \Phi_k(x,y)m(y)u(y)\,dy.
$$

Here, $\Phi_k(x,y)$ is the two-dimensional Helmholtz Green's function and $m(y)$ is the acoustic contrast. In the model used here, contrast is defined by

$$
m(x)=\left(\frac{c_0}{c(x)}\right)^2-1,
$$

where $c_0$ is the background wave speed and $c(x)$ is the local wave speed.

### Inverse model: regularised least squares

A typical Tikhonov reconstruction minimises a data-misfit term together with a regularisation term:

$$
J_{\alpha}(m)=\|Am-b\|_2^2+\alpha\|Wm\|_2^2.
$$

$A$ maps a candidate contrast distribution to predicted measurements, $b$ is the measured data, $W$ defines the regularisation weighting, and $\alpha$ controls the trade-off between data fit and stability. For complex-valued measurements, the corresponding normal-equation system uses the conjugate transpose of the forward operator:

$$
(A^*A + \alpha W^*W)m = A^*b.
$$

### Choosing the regularisation parameter

A regularisation parameter that is too small may leave the reconstruction sensitive to noise. One that is too large may oversmooth the estimate. Two selection rules are implemented:

- **Morozov discrepancy principle:** chooses the candidate whose residual is closest to a target based on the expected noise level, $\tau\|e\|_2$.
- **L-curve selection:** examines the log-residual versus log-solution-norm curve and selects its maximum-curvature interior point.

### Making the numerical checks meaningful

The project also checks properties that should hold independently of a visually convincing image:

- **Reciprocity:** the scattering matrix should be approximately symmetric, $S\approx S^T$.
- **Optical theorem:** a conservation relationship for the two-dimensional scattering model.
- **Non-inverse-crime test:** generate observations on one grid and reconstruct on a different grid, rather than using identical discretisations for both stages.

---

## 📊 Benchmarking and diagnostics

Beyond producing reconstructions, the project compares how methods behave as the measurement noise changes.

The benchmark suite includes:

- Morozov-selected Tikhonov regularisation.
- L-curve-selected Tikhonov regularisation.
- An IRLS TV-proxy method, including dedicated regularisation-parameter sweeps.
- Frequency-hopping BIM continuation.

The multi-noise comparison uses noise fractions of **0.005, 0.02 and 0.05**, with a **32-sensor, 256-pixel ring measurement operator**. The benchmark scripts write structured CSV and JSON records, along with plots and concise analysis notes.

### A numerical detail that mattered

The regularisation search initially suffered from a practical scaling issue: when the forward operator was normalised by grid or pixel counts, a fixed logarithmic candidate grid could push the selected parameter against its upper bound.

The candidate scale is now tied to the operator norm:

$$
\alpha_{\mathrm{scale}}=\|A\|_2^2.
$$

This makes the search more consistent with the scale of the forward operator and avoids the earlier upper-bound saturation in the tested setup.

### What gets measured?

- **Relative $\ell_2$ error:** compares the reconstruction with the known synthetic contrast, relative to the norm of the reference.
- **Support IoU:** compares the estimated and true supports using a threshold relative to the peak amplitude.
- **Data misfit:** measures how well the predicted measurements match the observations.
- **Reciprocity residual:** measures the relative asymmetry of the scattering matrix.
- **Runtime:** records the execution time for each benchmarked method.

### Generated benchmark artifacts

The benchmark runs save reproducible outputs, including:

- `ablation_summary.csv` and `ablation_summary.json` — method comparisons across noise levels.
- `ablation_curves.png` — relative-error and support-IoU trends versus noise.
- `irls_alpha_sweep.json` — dedicated IRLS parameter sweep for the 0.02 noise case.
- `irls_multinoise_sweep.csv` and `irls_multinoise_best.json` — IRLS sweeps and per-noise comparisons.
- `notes.md` — interpretation of the parameter-selection and IRLS behaviour, including caveats.

---

## 🧪 Verification

The test suite covers the numerical building blocks as well as higher-level behaviour:

- Wave relationships, Helmholtz checks and field decay.
- Circular-scatterer boundary conditions, reciprocity and optical-theorem checks.
- Tissue contrast regimes and comparisons between the Born and Lippmann–Schwinger models.
- Inverse solvers, normal-equation behaviour, parameter selection, BIM and singular-value decay.
- LSM localisation and reciprocity checks.
- Diagnostic helpers, noise handling and benchmark-artifact generation.
- A discretisation-mismatch test that generates observations on a **12 × 12** grid and reconstructs on an **8 × 8** grid.

Run the full suite with:

```powershell
pytest -v
```

For a faster diagnostic-focused run:

```powershell
pytest -k "diagnostics or multinoise" -v
```

The full physics and tissue tests—particularly the volume Lippmann–Schwinger checks—can take several minutes on a CPU. The targeted tests are useful during development; the full suite is better suited to a complete validation run.

---

## 🚀 Run the project

### Requirements

- Python 3.10 or newer
- NumPy
- SciPy
- Matplotlib
- Pillow
- pytest (for tests)

### 1. Clone the repository

```powershell
git clone https://github.com/reverse-wink/wave-imaging.git
cd wave-imaging
```

### 2. Create and activate a virtual environment

```powershell
python -m venv .venv
Set-ExecutionPolicy -Scope Process -ExecutionPolicy RemoteSigned
.\.venv\Scripts\Activate.ps1
```

### 3. Install the project

```powershell
python -m pip install -e ".[dev]"
```

### 4. Run the core experiments

```powershell
python experiments\01_waves.py
python experiments\02_circle_scattering.py
python experiments\03_tissue_scattering.py
python experiments\04_inverse_imaging.py
python experiments\05_linear_sampling.py
```

### 5. Run the benchmark suite

Set the repository root on `PYTHONPATH`, then run the benchmark scripts in the benchmark directory:

```powershell
$env:PYTHONPATH = "."
Get-ChildItem experiments\benchmarks\*.py | ForEach-Object { python $_.FullName }
```

For headless plotting environments, use Matplotlib's `Agg` backend before importing `pyplot`. This is useful on systems where the Tk/Tcl GUI backend is unavailable or misconfigured.

---

## 🗂️ Project structure

```text
wave-imaging/
│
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
│           ├── sampling.py
│           └── diagnostic utilities
│
├── experiments/
│   ├── 01_waves.py
│   ├── 02_circle_scattering.py
│   ├── 03_tissue_scattering.py
│   ├── 04_inverse_imaging.py
│   ├── 05_linear_sampling.py
│   └── benchmarks/
│       └── ablation and parameter-sweep runners
│
├── reports/
│   └── benchmark outputs (CSV, JSON, PNG and Markdown)
│
├── docs/
│   └── assets/
│
├── tests/
│
└── pyproject.toml
```

---

## ⚖️ Scope and current limitations

This is a computational study of **two-dimensional scalar acoustic scattering and inverse imaging**. The phantoms and measurements are synthetic; the project is not a clinical ultrasound system or a three-dimensional medical-imaging product.

A few distinctions are important when interpreting the benchmark results:

1. The current multi-noise ablation and the discretisation-mismatch diagnostics use a **controlled Fredholm-like matrix operator**. They do not yet run the full tissue volume solver for every benchmark comparison.
2. The current IRLS method is a **diagonal magnitude-weighted regularisation proxy**. It is not a full spatial total-variation solver based on gradient operators, ADMM or a proximal method.
3. The frequency-hopping BIM stages and regularisation sweeps are useful numerical experiments, but their behaviour should be validated further on the full physical forward model before making broader claims.

These boundaries are part of the project: the aim is to compare numerical methods carefully and make clear which conclusions are supported by which experiments.

## 🔭 What comes next

- Run the parameter-selection and IRLS comparisons directly against the heterogeneous tissue volume solver.
- Add limited-aperture sensor configurations, such as 180° and 240° acquisition arcs.
- Evaluate multiple random noise realisations and report confidence intervals.
- Explore matrix-free operators and FFT-based acceleration for larger two-dimensional grids.
- Extend the comparison between qualitative shape recovery and quantitative contrast estimation.

---

<div align="center">

## From waves to information.

**Wave Imaging** is an exploration of how much we can learn about a hidden structure from the waves it scatters—and how carefully we need to test the mathematics before trusting the reconstruction.

<sub>Python · NumPy · SciPy · Matplotlib</sub>

</div>
