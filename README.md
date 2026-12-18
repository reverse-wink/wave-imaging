<div align="center">

# 🌊 WAVE IMAGING

### From scattered waves to hidden structure.

**A 2D acoustic-scattering and inverse-imaging research lab.**

We know how to send a wave into a material and predict what comes back.
The harder question is this: **can we use those echoes to figure out what was inside?**

<br/>

<img src="docs/assets/wave-propagation.gif" width="88%" alt="Animated acoustic wave propagation" />

<br/>

**FORWARD MODELLING · INVERSE RECONSTRUCTION · REGULARISATION · NUMERICAL VERIFICATION**

<br/>

![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)
![NumPy](https://img.shields.io/badge/NumPy-computing-013243?logo=numpy)
![SciPy](https://img.shields.io/badge/SciPy-numerics-8CAAE6)
![Tests](https://img.shields.io/badge/Tests-automated-success)

<br/>

[Explore the project](#-the-story-in-one-picture) · [See the UGP upgrades](#-the-ugp-rigor-upgrade) · [Run the benchmarks](#-benchmarking-and-ablations)

</div>

---

# The question behind the project

Imagine a sealed object. You cannot look inside it, but you can send acoustic waves towards it and measure what comes back.

The object changes those waves. Its shape, boundaries and internal material properties leave a signature in the scattered field.

**Wave imaging is about learning to read that signature.**

This repository is a Python laboratory for studying that idea from both directions:

- **Forward problem:** given the object and the incoming wave, predict the scattered measurements.
- **Inverse problem:** given the measurements, estimate the hidden contrast or identify the object's support.

The goal is not to make a black-box reconstruction look convincing. The goal is to understand the physics, test the numerical methods, measure their failure modes, and leave behind experiments that can be reproduced and challenged.

<div align="center">

<img src="docs/assets/wave-fields.png" width="92%" alt="Acoustic wave-field visualisation" />

*The measured field contains information about the material that produced it.*

</div>

# 🧭 The story in one picture

```mermaid
flowchart TD
    A["🌊 Build an incident wave"] --> B["⭕ Model scattering from an obstacle"]
    B --> C["🧩 Introduce an inhomogeneous material"]
    C --> D["📡 Generate receiver measurements"]
    D --> E["🔍 Solve the inverse problem"]
    E --> F["🧪 Test stability, noise and model mismatch"]
    F --> G["📊 Compare methods with reproducible benchmarks"]
```

The repository follows this progression: first make the forward physics trustworthy, then investigate what can—and cannot—be recovered from measurements.

---

# 01 · 🌊 Make the waves behave

We work with **time-harmonic acoustic waves in two dimensions**. In a homogeneous, source-free region, the field satisfies the Helmholtz equation:

```math
\Delta u + k^2 u = 0,
\qquad
k = \frac{2\pi}{\lambda} = \frac{2\pi f}{c}.
```

Here, $u$ is the acoustic field, $k$ is the wavenumber, $\lambda$ is the wavelength, $f$ is frequency and $c$ is the wave speed.

The first experiment builds the foundations with plane waves and two-dimensional Helmholtz point sources.

<div align="center">

<img src="docs/assets/wave-propagation.gif" width="88%" alt="Wave propagation through a two-dimensional domain" />

*Before we can image a material, we need a forward model that knows how waves travel.*

</div>

---

# 02 · ⭕ Let a wave hit an obstacle

When a wave meets an obstacle, the field is no longer just the incident wave. It contains the incoming and scattered contributions:

```math
u = u_{\mathrm{inc}} + u_{\mathrm{sc}}
```

- $u_{\mathrm{inc}}$ is the incident field—the wave we send in.
- $u_{\mathrm{sc}}$ is the scattered field—the contribution produced by the obstacle.
- $u$ is the total field.

We study two canonical boundary conditions.

**Sound-soft (Dirichlet)**

```math
u = 0 \qquad \text{on } \partial D.
```

**Sound-hard (Neumann)**

```math
\frac{\partial u}{\partial n} = 0
\qquad \text{on } \partial D.
```

For circular scatterers, a Fourier–Bessel / Mie-series formulation provides a reference against which numerical results can be checked.

<div align="center">

<img src="docs/assets/circle-diffraction.gif" width="86%" alt="Wave diffraction around a circular obstacle" />

<img src="docs/assets/circle-scattering.png" width="92%" alt="Circular obstacle scattering results" />

*The obstacle changes the field. The reference solution gives us something concrete to verify against.*

</div>

The checks go beyond whether a plot looks plausible. We also test:

- **Reciprocity:** the scattering matrix should be approximately symmetric, $S \approx S^T$.
- **The 2D optical theorem:** a conservation-law check connecting the scattered field to the total scattering behaviour.

---

# 03 · 🧩 Move from an obstacle to a material

A penetrable material can contain regions with different acoustic properties. A wave may scatter inside the material more than once, so modelling it as a single interaction can become inaccurate.

<div align="center">

<img src="docs/assets/tissue-wave.gif" width="88%" alt="Wave propagation through a heterogeneous phantom" />

*An inhomogeneous phantom introduces internal contrast and multiple-scattering effects.*

</div>

We compare two forward models.

### Born approximation · the weak-scattering shortcut

The Born approximation linearises the scattering problem by approximating the field inside the material with the incident field. It is useful when contrast and scattering are sufficiently weak, but it can lose accuracy when multiple scattering becomes important.

### Lippmann–Schwinger · keep the internal interactions

The volume-integral formulation accounts for the field interacting with the inhomogeneous material throughout the domain. It therefore captures multiple internal scattering that the linearised Born model leaves out.

<div align="center">

<img src="docs/assets/tissue-born-vs-exact.png" width="96%" alt="Born approximation compared with the Lippmann-Schwinger forward solution" />

*The comparison makes the weak-scattering assumption visible.*

</div>

The distinction matters later: an inverse method can only be as trustworthy as the forward model used to generate and explain its measurements.

---

# 04 · 🔍 Turn the problem around

Now reverse what we know.

We no longer start with the material. We start with measurements collected around it and try to estimate the unknown acoustic contrast.

<div align="center">

<img src="docs/assets/reconstruction.png" width="94%" alt="Acoustic inverse reconstruction example" />

*The inverse problem: use scattered measurements to estimate the hidden structure.*

</div>

```mermaid
flowchart TD
    A["Unknown contrast distribution"] --> B["Illuminate the region"]
    B --> C["Record scattered fields"]
    C --> D["Add or account for measurement noise"]
    D --> E["Apply an inverse solver"]
    E --> F["Estimated contrast / support"]
    F --> G["Compare with reference truth"]
```

## Why is this difficult?

Inverse scattering is often ill-posed. The discretised forward operator can be compact or smoothing, with singular values that decay rapidly. Recovering small singular directions can amplify measurement noise dramatically.

<div align="center">

<img src="docs/assets/ill-posedness.png" width="90%" alt="Illustration of instability in inverse reconstruction" />

*Small errors in the data can become large errors in the reconstruction.*

</div>

### Tikhonov regularisation

Instead of fitting the measurements alone, Tikhonov regularisation also penalises solutions that are too large or unstable. A general weighted objective is:

```math
J_\alpha(m)
=
\|Am-b\|_2^2
+
\alpha\|Wm\|_2^2.
```

We seek the contrast $m$ that minimises $J_\alpha(m)$.

- $m$ is the unknown contrast distribution.
- $A$ is the forward measurement operator.
- $b$ is the measured data.
- $W$ is the regularisation operator or weighting matrix.
- $\alpha$ controls the balance between data fit and regularity.

For the complex least-squares problem, the baseline solve uses the normal-equation structure:

```math
(A^H A + \alpha W^H W)m = A^H b,
```

where $H$ denotes the conjugate transpose.

---

# 05 · 🧰 The inverse methods are not all trying to do the same thing

The repository includes several approaches, each with a different role.

<div align="center">

### Tikhonov regularisation

Stabilises a least-squares reconstruction by penalising large or irregular solutions.

### Born Iterative Method (BIM)

Repeatedly updates the contrast and residual estimates rather than stopping after one linearised approximation.

### Linear Sampling Method (LSM)

Builds a qualitative indicator for obstacle or phantom localisation without requiring an explicit material parameterisation.

</div>

For BIM, we also investigate **frequency-hopping continuation**. The continuation schedule progresses through scaled frequency bands, for example:

```math
[\,0.60,\;0.85,\;1.00\,].
```

The idea is to begin at a lower scaled frequency and move towards the target band while updating the residual and contrast estimate. This is intended to help with difficult nonlinear reconstruction behaviour; it is a method to evaluate, not a guarantee of convergence.

<div align="center">

<img src="docs/assets/linear-sampling.png" width="90%" alt="Linear Sampling Method indicator image" />

*LSM focuses on locating the scatterer rather than estimating every material parameter.*

</div>

---

# 06 · 🧪 The UGP rigor upgrade

The project has moved beyond the initial forward and inverse demonstrations. **PR #1 (`ugp/rigor-upgrades` → `main`)** merged a set of diagnostics, parameter-selection tools, benchmark runners and regression tests intended to make the numerical comparisons more defensible.

The additions live primarily in `src/wave_imaging/inverse/ugp_diagnostics.py`.

## 6.1 Fix the regularisation-parameter scale

An earlier issue appeared when candidate $\alpha$ grids were chosen without accounting for the scale of the forward operator. With operators normalised by pixel or grid counts, a logarithmic grid could saturate at its upper bound—the selected parameter would keep landing at the ceiling.

The updated approach scales candidate values relative to the squared spectral norm:

```math
\alpha_{\mathrm{scale}} \propto \|A\|_2^2.
```

In code, the operator scale is estimated as:

```python
op_scale = np.linalg.norm(A, ord=2) ** 2
```

This makes the search grid better matched to the operator's scale and helps avoid ceiling pegging across resolutions.

## 6.2 Choose alpha using the data, not a guess

Two selection rules are implemented:

**Morozov discrepancy principle**

`select_alpha_morozov` compares the residual norm against a target based on the estimated noise level, commonly written as $\tau\|e\|_2$. It selects the candidate whose residual is closest to that target.

**L-curve curvature**

`select_alpha_l_curve` examines the log–log relationship between residual norm and solution norm, estimates discrete curvature, and selects the strongest interior corner.

These criteria make different assumptions, so the benchmark compares them rather than assuming one is always best.

## 6.3 Add an edge-preserving IRLS proxy

`solve_irls_tv_proxy` implements diagonal Iteratively Reweighted Least Squares (IRLS). Its magnitude-dependent diagonal weights provide an edge-preserving, weighted-$\ell_2$ baseline.

**Important distinction:** this is a *TV proxy*, not a full spatial total-variation solver. It does not currently implement the full discrete-gradient TV formulation with ADMM or a proximal optimisation method.

## 6.4 Evaluate frequency-hopping BIM

The frequency-hopping BIM runner tests a continuation schedule such as $[0.60, 0.85, 1.00]$, updating the residual and estimate across bands.

## 6.5 Measure reconstruction quality

The diagnostics include:

- **Relative $\ell_2$ error:** scale-aware reconstruction error relative to the reference contrast.
- **Support IoU:** intersection-over-union of thresholded supports. The threshold is peak-relative, so amplitude scaling alone does not automatically erase the support mask.
- **Reciprocity residual:** relative asymmetry of the scattering matrix.

The reciprocity residual is:

```math
r_{\mathrm{rec}} = \frac{\|S-S^T\|_F}{\|S\|_F}.
```

The support metric compares the intersection and union of the estimated and reference masks after applying the configured peak-relative threshold.

---

# 07 · 📊 Benchmarking and ablations

A method is not convincing just because one reconstruction looks good. We want to know how it behaves as the noise changes, how sensitive it is to its parameters, and whether the comparison is reproducible.

The benchmark suite compares:

- Morozov-selected Tikhonov regularisation.
- L-curve-selected Tikhonov regularisation.
- IRLS TV-proxy regularisation.
- Frequency-hopping BIM continuation.

The main multi-noise ablation uses noise fractions:

```math
0.005,\qquad 0.02,\qquad 0.05.
```

The controlled benchmark uses a **32-sensor, 256-pixel ring operator**. The IRLS work also has a dedicated alpha sweep at noise fraction $0.02$ and a separate multi-noise sweep across all three noise levels.

<div align="center">

<img src="reports/ugp/ablation_curves.png" width="96%" alt="Ablation curves showing relative L2 error and support IoU against noise fraction" />

*Generated benchmark figure: reconstruction error and support overlap as the noise level changes.*

</div>

## Benchmark runners

- `experiments/benchmarks/ugp_ablation.py` — compares Morozov Tikhonov, L-curve Tikhonov, IRLS TV-proxy and frequency-hopping BIM across noise levels.
- `experiments/benchmarks/ugp_ls_irls_check.py` — performs a dedicated IRLS alpha-grid sweep at noise fraction $0.02$.
- `experiments/benchmarks/ugp_irls_multinoise.py` — sweeps IRLS alpha across the noise levels and compares the best IRLS metrics with Morozov and L-curve baselines.

## Generated artifacts

The benchmark outputs are stored under `reports/ugp/` so the results can be inspected without rerunning every experiment.

- `ablation_summary.csv` and `ablation_summary.json` — multi-noise solver comparison, including alpha, relative error, IoU, misfit and runtime.
- `ablation_curves.png` — headless Matplotlib plot of relative error and IoU versus noise fraction.
- `irls_alpha_sweep.json` — best IRLS configuration for the $0.02$ noise case.
- `irls_multinoise_sweep.csv` — full IRLS alpha-grid sweep across noise levels.
- `irls_multinoise_best.json` — per-noise best IRLS results alongside Morozov and L-curve baselines.
- `notes.md` — technical interpretation and caveats.
- `pr_summary.md` — copy-ready summary of the UGP upgrade PR.

The reports are the place to inspect actual measured values. This README deliberately avoids claiming that one method wins every noise regime.

---

# 08 · 🧯 Verification: avoid fooling ourselves

The test suite checks more than whether functions return arrays of the expected shape.

### Physics and forward-model checks

- Wave and wavelength scaling, Helmholtz behaviour and field decay.
- Circular boundary conditions and scattering reference checks.
- Reciprocity and optical-theorem consistency checks.
- Tissue contrast regimes and Born-versus-Lippmann–Schwinger behaviour.

### Inverse and diagnostic checks

- Normal-equation behaviour, Morozov selection, BIM and singular-value decay.
- LSM localisation and reciprocity checks.
- UGP diagnostic and multi-noise regression tests.
- Artifact generation and noise-handling checks.

### A non-inverse-crime check

A particularly important diagnostic deliberately avoids using the exact same discretisation for data generation and reconstruction:

- Observations are generated on a finer $12\times12$ grid.
- Reconstruction is performed on a coarser $8\times8$ grid.

This tests behaviour under a simple discretisation mismatch instead of giving the inverse solver a perfectly matched version of its own forward model.

### Run the fast UGP tests

**Windows PowerShell**

```powershell
pytest tests\test_ugp_diagnostics.py tests\test_ugp_multinoise.py -v
```

### Run the full repository suite

```powershell
pytest -v
```

**Runtime note:** the full physics and tissue tests—especially the Lippmann–Schwinger volume checks—can take several minutes on CPU. Use the targeted UGP tests for rapid iteration and reserve the full suite for broader validation.

---

# 09 · 🗂️ Repository map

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
│           └── ugp_diagnostics.py
│
├── experiments/
│   ├── 01_waves.py
│   ├── 02_circle_scattering.py
│   ├── 03_tissue_scattering.py
│   ├── 04_inverse_imaging.py
│   ├── 05_linear_sampling.py
│   └── benchmarks/
│       ├── ugp_ablation.py
│       ├── ugp_ls_irls_check.py
│       └── ugp_irls_multinoise.py
│
├── reports/
│   └── ugp/
│       ├── ablation_summary.csv
│       ├── ablation_summary.json
│       ├── ablation_curves.png
│       ├── irls_alpha_sweep.json
│       ├── irls_multinoise_sweep.csv
│       ├── irls_multinoise_best.json
│       ├── notes.md
│       └── pr_summary.md
│
├── docs/
│   └── assets/
│
├── tests/
│   ├── test_waves.py
│   ├── test_circle.py
│   ├── test_tissue.py
│   ├── test_inverse.py
│   ├── test_sampling.py
│   ├── test_ugp_diagnostics.py
│   └── test_ugp_multinoise.py
│
└── pyproject.toml
```

---

# 10 · 🚀 Run it on your machine

The project requires Python 3.10 or newer. The core numerical dependencies are NumPy, SciPy, Matplotlib and Pillow; the development setup also installs pytest.

## Windows PowerShell setup

```powershell
# Move into your cloned repository
cd path\to\wave-imaging

# Create a virtual environment if you do not already have one
python -m venv .venv

# Allow activation for this PowerShell process
Set-ExecutionPolicy -Scope Process -ExecutionPolicy RemoteSigned

# Activate the environment
.\.venv\Scripts\Activate.ps1

# Install the project and development dependencies
python -m pip install -e ".[dev]"
```

## Run the core experiments

```powershell
python experiments\01_waves.py
python experiments\02_circle_scattering.py
python experiments\03_tissue_scattering.py
python experiments\04_inverse_imaging.py
python experiments\05_linear_sampling.py
```

## Run the UGP benchmark suite

The benchmark scripts expect the repository root on `PYTHONPATH`:

```powershell
$env:PYTHONPATH = "."

python experiments\benchmarks\ugp_ablation.py
python experiments\benchmarks\ugp_ls_irls_check.py
python experiments\benchmarks\ugp_irls_multinoise.py
```

## Headless Matplotlib on Windows

If your Python installation has a missing or misconfigured Tcl/Tk setup (`init.tcl` errors), use Matplotlib's non-interactive backend for scripts that save figures. Set the backend **before** importing `pyplot`:

```python
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
```

This is useful for reproducible, non-interactive benchmark runs.

---

# 11 · What the current results do—and do not—show

The UGP upgrade improves the discipline of the comparisons: alpha grids are scaled to the forward operator, Morozov and L-curve selection can be compared, IRLS receives its own alpha sweeps, and multi-noise outputs are saved for inspection. The current notes also report that Morozov tracks increasing noise monotonically in the controlled benchmark.

There are still important boundaries around what we can claim.

<details>
<summary><strong>Read the current limitations and next steps</strong></summary>

### Current limitations

1. **Controlled benchmark operator:** `ugp_ablation.py`, `ugp_ls_irls_check.py`, `ugp_irls_multinoise.py` and the non-inverse-crime diagnostic currently use a controlled Fredholm-like matrix operator. They do **not** yet run those full ablations directly through the tissue volume solver in `src/wave_imaging/forward/tissue.py`.
2. **IRLS is a TV proxy:** `solve_irls_tv_proxy` uses diagonal magnitude-based weights. It is not a full anisotropic or isotropic spatial TV implementation using discrete gradients, ADMM or a proximal solver.
3. **IRLS needs tuning:** its alpha selection remains sensitive and needs further validation on the full physical forward model before making strong claims.
4. **Synthetic 2D setting:** the project studies two-dimensional scalar acoustics. It is not a validated clinical imaging system or a complete 3D ultrasound simulator.

### Next UGP milestones

- Port Morozov, L-curve and IRLS sweeps to the tissue Lippmann–Schwinger forward operator.
- Add limited-aperture sensor arcs, such as $180^\circ$ and $240^\circ$ configurations.
- Run multiple random seeds and report confidence intervals.
- Benchmark matrix-free `LinearOperator` and FFT-based acceleration on larger 2D grids.
- Replace the diagonal IRLS proxy with a full spatial TV method when that comparison is ready.

</details>

---

# 12 · 🧑‍🏫 UGP handoff: what is worth defending?

The most useful story to tell an advisor or reviewer is not that every algorithm is solved. It is that the project is becoming more careful about how algorithms are evaluated.

**What changed in PR #1:** `ugp/rigor-upgrades` was merged into `main`, adding `ugp_diagnostics.py`, three benchmark runners, the `reports/ugp/` artifacts and five fast UGP tests.

**What the current evidence supports:** scaling candidate regularisation parameters relative to $\|A\|_2^2$ addresses the earlier upper-bound saturation; Morozov behaves monotonically with the noise level in the controlled benchmark; and IRLS now has dedicated parameter sweeps rather than reusing Tikhonov weights without checking.

**What should be stated candidly:** the new ablations still need to be ported to the full tissue Lippmann–Schwinger solver, and the current IRLS method is a diagonal TV proxy. Those are concrete next steps—not details to hide.

For the concise technical record, see [`reports/ugp/notes.md`](reports/ugp/notes.md) and [`reports/ugp/pr_summary.md`](reports/ugp/pr_summary.md).

---

<div align="center">

## 🌊 From waves to echoes. From echoes to evidence.

<img src="docs/assets/wave-propagation.gif" width="78%" alt="Acoustic wave propagation" />

**Understand the physics. Challenge the assumptions. Measure the reconstruction.**

*A reproducible computational exploration of 2D acoustic scattering and inverse imaging.*

</div>
