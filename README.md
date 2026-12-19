<div align="center">

# 🌊 Wave Imaging

### Making the invisible visible.

**Send acoustic waves. Study their echoes. Reconstruct what lies beneath.**

<p>
  <img src="https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white" alt="Python 3.10+">
  <img src="https://img.shields.io/badge/NumPy-1.24%2B-013243?logo=numpy&logoColor=white" alt="NumPy">
  <img src="https://img.shields.io/badge/SciPy-1.11%2B-8CAAE6?logo=scipy&logoColor=white" alt="SciPy">
  <img src="https://img.shields.io/badge/Matplotlib-visualization-11557C" alt="Matplotlib">
  <img src="https://img.shields.io/badge/Tests-19%20passing-2ea44f?logo=pytest&logoColor=white" alt="Tests: 19 passing">
</p>

[The Big Idea](#-the-big-idea) · [Explore the Simulations](#-explore-the-simulations) · [How It Works](#-how-it-works) · [Physics & Math](#-physics-and-math-made-simple) · [Inverse Solvers](#-inverse-problem-and-regularisation) · [Validation & Benchmarks](#-numerical-validation-and-benchmarks) · [Run Locally](#-run-locally) · [FAQ](#-faq-and-troubleshooting)

<img src="docs/assets/wave-propagation.gif" alt="Acoustic wave propagation across a two-dimensional domain" width="820">

<sub>2D ACOUSTIC SCATTERING · INVERSE IMAGING · SCIENTIFIC COMPUTING</sub>

</div>

---

> **Scope note:** Wave Imaging is a computational study of **two-dimensional scalar acoustic scattering and inverse imaging**. All phantoms and measurements are synthetic. It is not a clinical ultrasound system, a diagnostic tool, or a three-dimensional medical-imaging product.

---

## 💡 The Big Idea

Imagine you are holding a sealed box. You cannot open it, and you cannot see inside. What you *can* do is tap on it—or send sound waves toward it—and listen carefully to the echoes that bounce back.

Those echoes are not random noise. Every bend, boundary, and change in material speed leaves a distinct fingerprint in the scattered wave.

**Wave Imaging asks two deeply connected questions:**

| 1. Forward Scattering | 2. Inverse Imaging |
| :--- | :--- |
| **Known object → Predicted echoes** | **Measured echoes → Estimated object** |
| *"If I know what is inside the box, what waves will bounce off it?"* | *"If I only hear the echoes, can I draw a map of what is inside?"* |
| Well-posed and usually stable. | Ill-posed and extremely sensitive to noise. |

Most tutorials stop once they get a pretty picture. This project goes further: **before trusting any reconstruction, we verify the forward physics, audit the numerical discretisation, check symmetry laws, and test what breaks when real-world complications like noise or limited sensor angles appear.**

<details>
<summary><b>📖 Click to expand: Why is inverse imaging so hard?</b></summary>

Think of **forward scattering** like blurring a sharp photograph: it is easy to do, and the result is smooth and predictable.

Think of **inverse imaging** like *un-blurring* that photograph after someone also sprinkled random static (measurement noise) over it. Tiny fluctuations in the static can explode into massive, meaningless streaks in the un-blurred image. That is **ill-posedness** in plain English—and it is why regularisation, feasibility checks, and total variation solvers are at the heart of this repository.

</details>

---

## 🧭 Explore the Simulations

The experiments are designed as a guided journey—starting from a single ripple in open water and ending with multi-frequency inverse reconstruction and rigorous numerical audits.

<table>
  <tr>
    <td width="50%">
      <a href="experiments/01_waves.py"><strong>01 · Waves in motion</strong></a><br>
      Plane waves, point sources, wavelength, frequency, and phase.<br><br>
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
      Compare the linear Born approximation with the Lippmann–Schwinger model.<br><br>
      <img src="docs/assets/tissue-born-vs-exact.png" alt="Born and Lippmann–Schwinger field comparison" width="100%">
    </td>
    <td width="50%">
      <a href="experiments/04_inverse_imaging.py"><strong>04 · Inverse reconstruction</strong></a><br>
      Recover a synthetic contrast map from noisy scattered measurements.<br><br>
      <img src="docs/assets/reconstruction.png" alt="Synthetic inverse-scattering reconstruction" width="100%">
    </td>
  </tr>
</table>

<div align="center">
  <a href="experiments/05_linear_sampling.py"><strong>05 · Linear Sampling Method (LSM)</strong></a><br>
  A fast, qualitative shape indicator for locating where an obstacle sits.<br><br>
  <img src="docs/assets/linear-sampling.png" alt="Linear Sampling Method shape indicator" width="78%">
</div>

<details>
<summary><b>🗺️ Suggested reading order for newcomers</b></summary>

1. Run `experiments/01_waves.py` to see what `k`, wavelength, and phase look like visually.
2. Run `experiments/02_circle_scattering.py` to see how obstacles bend waves (diffraction & shadows).
3. Run `experiments/03_tissue_scattering.py` to understand why **multiple scattering** matters.
4. Run `experiments/04_inverse_imaging.py` to watch a noisy reconstruction stabilize with regularisation.
5. Run `experiments/05_linear_sampling.py` to see qualitative shape detection vs. quantitative contrast estimation.
6. Read [`docs/math_contract_2d.md`](docs/math_contract_2d.md) and run the audit benchmarks under `experiments/benchmarks/`.

</details>

---

## 🔄 How It Works

To avoid an **inverse crime** (fooling ourselves by generating data and reconstructing it with the exact same simplified matrix), the forward and inverse pipelines are kept strictly separated.

```mermaid
flowchart TD
    A[Define a 2D material contrast] --> B[Choose incident plane waves]
    B --> C[Forward scattering model]
    C --> D[Sample fields at receiver ring]
    D --> E[Add controlled measurement noise]
    E --> F[Build the inverse problem]
    F --> G[Tikhonov / Born / BIM]
    F --> H[Spatial 2D TV - Chambolle-Pock]
    F --> I[Linear Sampling indicator]
    G --> J[Estimated contrast map]
    H --> J
    I --> K[Qualitative shape estimate]
    C --> L[Analytical & numerical audits]
    L --> M[Validation JSON / CSV / PNG reports]
```

### Quick Glossary of Symbols

| Symbol | Name | Plain-English Meaning |
| :--- | :--- | :--- |
| $u(\mathbf{x})$ | Acoustic field | Complex pressure amplitude at point $\mathbf{x} = (x, y)$. |
| $u^{\text{inc}}$ | Incident field | The clean wave we send in before it hits anything. |
| $u^{\text{sc}}$ | Scattered field | The echo produced because an object is present. |
| $k_0$ | Wavenumber | How rapidly the wave oscillates in space ($2\pi / \lambda$). |
| $c_0, c(\mathbf{x})$ | Wave speed | Background speed vs. local speed inside the material. |
| $m(\mathbf{x})$ | Contrast | How different the material is from the background. |
| $\Phi_{k_0}$ | Green's function | The ripple produced by a single tiny point source in 2D. |
| $\alpha$ | Tikhonov weight | Knob that trades data fit for noise stability. |
| $\lambda_{\text{TV}}$ | TV weight | Knob that encourages sharp, clean boundaries. |

---

## 🧠 Physics and Math Made Simple

Every equation in this section is locked to the project's formal contract in [`docs/math_contract_2d.md`](docs/math_contract_2d.md).

### 1. Time-harmonic convention

We assume waves oscillate smoothly at a single angular frequency $\omega$:

$$p(\mathbf{x}, t) = \mathrm{Re}\left(u(\mathbf{x}) e^{-i\omega t}\right)$$

Choosing $e^{-i\omega t}$ fixes the sign of outgoing waves, the Green's function, and the imaginary part of attenuation throughout the entire codebase.

In an empty, source-free region outside the scatterer $D$, the complex field obeys the **Helmholtz equation**:

$$\Delta u(\mathbf{x}) + k_0^2 u(\mathbf{x}) = 0, \qquad \mathbf{x} \notin \overline{D}$$

where the background wavenumber $k_0$ links angular frequency $\omega$, frequency $f$, sound speed $c_0$, and wavelength $\lambda$:

$$k_0 = \frac{\omega}{c_0} = \frac{2\pi f}{c_0} = \frac{2\pi}{\lambda}$$

### 2. Incident and scattered fields

When a wave hits an obstacle, the total wave field splits into two pieces:

$$u(\mathbf{x}) = u^{\text{inc}}(\mathbf{x}) + u^{\text{sc}}(\mathbf{x})$$

For a plane wave travelling in direction $\mathbf{d} = (\cos\alpha, \sin\alpha)$, the incoming wave is:

$$u^{\text{inc}}(\mathbf{x}; \mathbf{d}) = \exp(i k_0 \mathbf{x} \cdot \mathbf{d})$$

### 3. Penetrable media and material contrast

In the constant-density, variable-sound-speed model, every pixel is described by a single number—the **acoustic contrast** $m(\mathbf{x})$:

$$m(\mathbf{x}) = \left(\frac{c_0}{c(\mathbf{x})}\right)^2 - 1$$

- If $c(\mathbf{x}) = c_0$ (same as background), then $m = 0$ (invisible).
- If $c(\mathbf{x}) < c_0$ (slower material), then $m > 0$.
- If $c(\mathbf{x}) > c_0$ (faster material), then $m < 0$.

This turns the wave equation into the **inhomogeneous Helmholtz equation**:

$$\left[\Delta + k_0^2 (1 + m(\mathbf{x}))\right] u(\mathbf{x}) = 0$$

### 4. The outgoing Green's function & Lippmann–Schwinger equation

In 2D, the wave radiating outward from a single point $\mathbf{y}$ to an observer $\mathbf{x}$ is given by the Hankel function of the first kind:

$$\Phi_{k_0}(\mathbf{x}, \mathbf{y}) = \frac{i}{4} H_0^{(1)}(k_0 \|\mathbf{x} - \mathbf{y}\|_2)$$

Adding up the contributions of every point inside the scatterer $D$ gives the **Lippmann–Schwinger integral equation**:

$$u(\mathbf{x}) = u^{\text{inc}}(\mathbf{x}) + k_0^2 \int_D \Phi_{k_0}(\mathbf{x}, \mathbf{y}) m(\mathbf{y}) u(\mathbf{y}) dy$$

Notice that the **unknown total field** $u(\mathbf{y})$ appears inside the integral! That is what captures **multiple scattering**—waves bouncing back and forth between different parts of the object.

> **Numerical detail:** At the self-cell where $\mathbf{x} = \mathbf{y}$, the Hankel function has a logarithmic singularity. In `src/wave_imaging/forward/tissue.py`, `_richmond_diagonal()` handles this using an equal-area disk approximation. Our audit benchmark compares it against an 8-fold symmetric square-cell integral (0.41%–1.44% difference across $kh \in [0.3, 2.4]$).

### 5. Circular reference obstacles (Mie / Fourier–Bessel series)

For an ideal circle of radius $a$, we do not need to discretise a grid at all—we have exact analytical series solutions to test our numerical code against:

**Sound-soft (Dirichlet) circle** ($u = 0$ on the boundary):

$$a_n^{\text{soft}} = -i^n \frac{J_n(k_0 a)}{H_n^{(1)}(k_0 a)}$$

**Sound-hard (Neumann) circle** ($\partial u / \partial n = 0$ on the boundary):

$$a_n^{\text{hard}} = -i^n \frac{J_n'(k_0 a)}{{H_n^{(1)}}'(k_0 a)}$$

Here $J_n$ is the Bessel function of the first kind and $H_n^{(1)}$ is the Hankel function of the first kind.

### 6. First-order Born approximation (the linear shortcut)

If the object is very weak ($|m|$ is small), we can pretend the wave inside the object is almost unchanged by scattering:

$$u(\mathbf{y}) \approx u^{\text{inc}}(\mathbf{y})$$

This makes the scattered field **linear** in the contrast $m$:

$$u^{\text{sc}}(\mathbf{x}) \approx k_0^2 \int_D \Phi_{k_0}(\mathbf{x}, \mathbf{y}) m(\mathbf{y}) u^{\text{inc}}(\mathbf{y}) dy$$

It is fast and convenient for inversion—but when contrast is strong or multiple scattering matters, it diverges from the full Lippmann–Schwinger model.

---

## 🧰 Computational Methods at a Glance

| Method | Role in the Project | Honest Qualification |
| :--- | :--- | :--- |
| **Fourier–Bessel circular solver** | Exact reference for sound-soft & sound-hard circles | Modal truncation is checked over tested ranges; not a universal machine-precision guarantee. |
| **Lippmann–Schwinger solver** | Discretised multiple-scattering forward model | Accuracy depends on quadrature, grid resolution, and linear-solver accuracy. |
| **Born approximation** | Fast, linear single-scattering model | Best for weak contrast; loses accuracy as multiple scattering grows. |
| **Tikhonov regularisation** | Stabilises linear inversion | Supports normal-equation (`normal`) and augmented least-squares (`lstsq`) modes. |
| **Born Iterative Method (BIM)** | Iteratively updates the internal field | Includes experimental continuation at `0.6x`, `0.85x`, `1.0x` target frequency. |
| **Linear Sampling Method (LSM)** | Qualitative shape/support indicator | Shows *where* an object is, not its quantitative sound speed. |
| **IRLS magnitude-weighted** | Diagonal reweighting baseline | **Not** spatial TV; `solve_irls_tv_proxy()` is kept as a backward-compatible alias. |
| **Isotropic 2D TV (Chambolle–Pock)** | True spatial-gradient edge-preserving solver | Implemented in `solve_tv_chambolle_pock()` and verified on piecewise phantoms. |

---

## 🧩 Inverse Problem and Regularisation

To reconstruct a **real-valued** contrast vector $\mathbf{m}$ from **complex-valued** measurements $\mathbf{b}$, we stack real and imaginary parts into one real linear system:

$$A_{\mathbb{R}} \mathbf{m} \approx \mathbf{b}_{\mathbb{R}}$$

where:

$$A_{\mathbb{R}} = \begin{bmatrix} \mathrm{Re}(A) \\ \mathrm{Im}(A) \end{bmatrix}, \qquad \mathbf{b}_{\mathbb{R}} = \begin{bmatrix} \mathrm{Re}(\mathbf{b}) \\ \mathrm{Im}(\mathbf{b}) \end{bmatrix}$$

### Tikhonov regularisation

Instead of naively inverting $A_{\mathbb{R}}$, we balance **fitting the data** against **keeping the solution well-behaved**:

$$\mathbf{m}_{\alpha} = \arg\min_{\mathbf{m} \in \mathbb{R}^N} \left( \|A_{\mathbb{R}} \mathbf{m} - \mathbf{b}_{\mathbb{R}}\|_2^2 + \alpha \|W \mathbf{m}\|_2^2 \right)$$

We provide two ways to solve this:

1. **Normal equations (`method="normal"`):**

$$(A_{\mathbb{R}}^T A_{\mathbb{R}} + \alpha W^T W) \mathbf{m}_{\alpha} = A_{\mathbb{R}}^T \mathbf{b}_{\mathbb{R}}$$

2. **Augmented least squares (`method="lstsq"`):** avoids squaring the condition number of $A_{\mathbb{R}}$, making it safer for ill-conditioned problems:

$$\begin{bmatrix} A_{\mathbb{R}} \\ \sqrt{\alpha} W \end{bmatrix} \mathbf{m} \approx \begin{bmatrix} \mathbf{b}_{\mathbb{R}} \\ \mathbf{0} \end{bmatrix}$$

For the identity penalty ($W = I$), the singular values $\sigma_j$ of $A_{\mathbb{R}}$ are smoothly damped by the **SVD filter factors**:

$$f_j(\alpha) = \frac{\sigma_j}{\sigma_j^2 + \alpha}$$

### How do we pick $\alpha$?

- **Morozov discrepancy principle:** picks the $\alpha$ whose residual matches the expected noise norm $\delta$ (with safety factor $\tau$):

$$\|A_{\mathbb{R}} \mathbf{m}_{\alpha} - \mathbf{b}_{\mathbb{R}}\|_2 \approx \tau \delta$$

Our implementation explicitly flags `feasible = False` if $\tau \delta$ lies outside the residual bracket achieved by the candidate $\alpha$ grid—preventing silent failure.

- **L-curve method:** plots log residual vs. log solution norm and picks the corner of maximum interior curvature.

### Isotropic 2D Total Variation (Chambolle–Pock)

For objects with **sharp boundaries** (like organs, cysts, or inclusions), Tikhonov tends to blur edges. Our Chambolle–Pock primal-dual solver penalises the discrete spatial gradient $\nabla \mathbf{m}$ directly:

$$\min_{\mathbf{m}} \left( \frac{1}{2} \|A_{\mathbb{R}} \mathbf{m} - \mathbf{b}_{\mathbb{R}}\|_2^2 + \lambda_{\text{TV}} \|\nabla \mathbf{m}\|_{2,1} \right)$$

It uses power iteration on the real-stacked operator to pick stable step sizes and logs the primal objective at every iteration.

### Linear Sampling Method (LSM)

For every candidate pixel $\mathbf{z}$, LSM solves a regularised far-field equation:

$$F g_{\mathbf{z}} \approx \Phi_{\infty}(\cdot, \mathbf{z})$$

and plots the indicator:

$$I(\mathbf{z}) = \frac{1}{\|g_{\mathbf{z}}\|_2}$$

Points inside the scatterer give large values; points outside blow up $\|g_{\mathbf{z}}\|_2$ and drop toward zero.

---

## 📊 Numerical Validation and Benchmarks

We test the mathematics from multiple independent angles before trusting any reconstruction.

| Audit / Benchmark | Recorded Result | What It Proves |
| :--- | :--- | :--- |
| **Penetrable-cylinder exact check** | Relative far-field error **0.0017–0.0095** (`n_points` 31–61) | `tissue_far_field()` matches an independent Fourier–Bessel penetrable series. |
| **Richmond self-cell check** | **0.41%–1.44%** relative diff ($kh \in [0.3, 2.4]$ at $k = 6$) | Equal-area-disk diagonal matches an 8-fold symmetric square-cell integral. |
| **Reciprocity audit** | **2.9 × 10⁻¹⁶ to 5.4 × 10⁻¹⁶** | Machine-precision symmetry on tested penetrable disks. |
| **Born vs. Lippmann–Schwinger** | Relative diff **0.188** ($k = 3$, $a = 0.5$, $m = 0.2$) | Quantifies multiple-scattering error in the first-order Born model. |
| **Multi-frequency TV benchmark** | TV: rel L² **0.394**, IoU **0.84**; Morozov Tikhonov: infeasible, rel L² **11.48** | Shows why feasibility flagging matters and why spatial TV preserves edges. |
| **Aperture comparison** | Full 360°: **0.394 / 0.84**; Limited 180°: **0.408 / 0.75** (rel L² / IoU) | Quantifies support degradation when illumination angles are restricted. |

<details>
<summary><b>🔬 Click to expand: Phase 4 Forward Sensitivity Checks</b></summary>

- **Variable-density sensitivity proxy (`variable_density_check.py`):** At $k = 3.0$, a smooth perturbation (`+0.05` envelope) changed the scattered field by **20.9%**, while a sharp core jump (`0.20 → 0.50` inside $R \le 0.22$) changed it by **52.7%**. *(Proxy study; full $\nabla(\rho^{-1}) \cdot \nabla p$ operator is next on the roadmap.)*
- **Complex-wavenumber attenuation (`attenuation_check.py`):** Under $e^{-i\omega t}$, adding $\mathrm{Im}(k) > 0$ produces causal decay: scattered-field norm dropped from **0.2502** at $k = 3.0 + 0.0i$ to **0.1587** at $k = 3.0 + 0.15i$ (relative difference **0.369**).

</details>

<details>
<summary><b>📁 Click to expand: Machine-Readable Reports in <code>reports/ugp/</code></b></summary>

- `penetrable_circle_exact_check.json` — Lippmann–Schwinger vs. exact Fourier–Bessel penetrable cylinder.
- `richmond_vs_square.json` — equal-area disk diagonal vs. 8-fold symmetric square-cell integral.
- `tissue_refinement_audit.json` — grid refinement, runtime, Born-vs-LS error, and reciprocity.
- `tissue_tv_benchmark.json` — multi-frequency LS Tikhonov (with Morozov feasibility) vs. Chambolle–Pock TV.
- `aperture_tv_check.json` — `full_360` vs. `limited_180` TV comparison.
- `variable_density_sensitivity.json` — smooth vs. sharp core contrast perturbation sensitivity.
- `attenuation_check.json` — lossless vs. complex-$k$ attenuated scattered-field decay.
- `ablation_summary.csv` / `ablation_summary.json` — legacy Fredholm-operator multi-noise ablation.
- `irls_alpha_sweep.json`, `irls_multinoise_sweep.csv`, `irls_multinoise_best.json` — IRLS parameter sweeps.

</details>

---

## 🧪 Verification

The latest targeted verification run passed **19/19 tests across 13 test files in 1.04s**.

Run the targeted audit suite:

```powershell
$env:PYTHONPATH = "."
pytest tests/test_math_contract.py tests/test_richmond_check.py tests/test_tissue_convergence_audit.py tests/test_penetrable_circle_exact.py tests/test_ugp_diagnostics.py tests/test_ugp_diagnostics_feasibility.py tests/test_ugp_tikhonov_solver.py tests/test_ugp_reciprocity_mapping.py tests/test_ugp_tv_solver.py tests/test_ugp_tissue_tv_benchmark.py tests/test_ugp_aperture_check.py tests/test_variable_density_check.py tests/test_attenuation_check.py -v
```

Or run the entire test suite (note: full volume Lippmann–Schwinger tests may take several minutes on CPU):

```powershell
$env:PYTHONPATH = "."
pytest -v
```

---

## 🚀 Run Locally

**Requirements:** Python 3.10+, NumPy, SciPy, Matplotlib, Pillow, and `pytest`.

### 1. Clone & create a virtual environment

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

### 3. Run all benchmark scripts (PowerShell)

```powershell
$env:PYTHONPATH = "."
Get-ChildItem experiments\benchmarks\*.py | ForEach-Object { python $_.FullName }
```

---

## 🗂️ Project Structure

```text
wave-imaging/
├── docs/
│   ├── math_contract_2d.md          # Binding e^(-iωt) math contract
│   └── assets/                      # Figures and animations
├── src/wave_imaging/
│   ├── grid.py                      # 2D grids and sensor rings
│   ├── waves.py                     # Plane waves & point sources
│   ├── forward/
│   │   ├── circle.py                # Fourier–Bessel circle solvers
│   │   └── tissue.py                # Lippmann–Schwinger & Richmond diagonal
│   └── inverse/
│       ├── reconstruction.py        # Born / BIM reconstruction
│       ├── regularization.py        # Regularisation utilities
│       ├── sampling.py              # Linear Sampling Method (LSM)
│       └── ugp_diagnostics.py       # Morozov, L-curve, lstsq, angular reciprocity, 2D TV
├── experiments/
│   ├── 01_waves.py
│   ├── 02_circle_scattering.py
│   ├── 03_tissue_scattering.py
│   ├── 04_inverse_imaging.py
│   ├── 05_linear_sampling.py
│   └── benchmarks/                  # All forward & inverse audit scripts
├── reports/ugp/                     # JSON, CSV, PNG, and Markdown outputs
├── scripts/
│   └── collect_audit_context.ps1    # Audit context bundler
├── tests/                           # 19+ targeted unit, contract & benchmark tests
└── pyproject.toml
```

---

## ❓ FAQ and Troubleshooting

<details>
<summary><b>Q: Matplotlib crashes with a Tkinter / Tcl error on my machine.</b></summary>

Set the headless `Agg` backend before importing `pyplot`:
```python
import matplotlib
matplotlib.use("Agg")
```
</details>

<details>
<summary><b>Q: <code>ModuleNotFoundError: No module named 'experiments'</code> when running pytest or benchmarks.</b></summary>

Set `PYTHONPATH` to the repo root first:
- PowerShell: `$env:PYTHONPATH = "."`
- macOS/Linux: `export PYTHONPATH="."`
</details>

<details>
<summary><b>Q: Is the IRLS method the same as Total Variation (TV)?</b></summary>

No. `solve_irls_magnitude_weighted()` (aliased as `solve_irls_tv_proxy()`) only reweights pixel magnitudes without spatial derivatives. For true edge-preserving spatial TV, use `solve_tv_chambolle_pock()`.
</details>

<details>
<summary><b>Q: Why did Morozov Tikhonov get <code>rel_l2 = 11.48</code> in the TV benchmark?</b></summary>

Because the target residual $\tau\delta$ fell outside the achievable residual bracket on the tested $\alpha$ grid (`morozov_feasible: false`). Our feasibility flag caught this explicitly instead of hiding it—a great example of why diagnostics matter.
</details>

---

## ⚖️ Scope and Current Limitations

- **2D scalar model only:** no 3D volumetric reconstruction, elastic shear waves, or full vector acoustics.
- **Synthetic data:** no clinical patient scans or measured physical tank data yet.
- **Constant-density core solver:** the full variable-density $\nabla(\rho^{-1}) \cdot \nabla p$ operator is pending; the current density script is a sensitivity proxy.
- **Simplified attenuation:** complex-$k$ demonstrates causal decay under $e^{-i\omega t}$, not a full frequency-dependent absorption law.
- **Dense matrices:** Lippmann–Schwinger currently uses dense solves, limiting grid size and speed on CPU.
- **Not for clinical use:** this is a scientific-computing research and learning framework.

## 🔭 Roadmap

- [x] Lock 2D mathematical contract (`docs/math_contract_2d.md`).
- [x] Verify Richmond diagonal vs. 8-fold symmetric square-cell quadrature.
- [x] Validate `tissue_far_field()` against exact penetrable Fourier–Bessel cylinder.
- [x] Add Morozov feasibility flag, `lstsq` Tikhonov, and angular reciprocity mapping.
- [x] Implement and benchmark genuine 2D Chambolle–Pock TV.
- [x] Run initial `360°` vs. `180°` limited-aperture TV comparison.
- [x] Verify contrast-perturbation and complex-$k$ attenuation sensitivity.
- [ ] Implement full variable-density $\nabla(\rho^{-1}) \cdot \nabla p$ Lippmann–Schwinger operator.
- [ ] Expand limited-aperture studies (e.g., 240° arcs, finer grids, multi-seed confidence intervals).
- [ ] Add matrix-free / FFT-accelerated forward operators for larger 2D grids.

## References

- David Colton and Rainer Kress, *Inverse Acoustic and Electromagnetic Scattering Theory*, Applied Mathematical Sciences, Springer.
- Repository math contract: [`docs/math_contract_2d.md`](docs/math_contract_2d.md).

---

<div align="center">

**From waves to information.**

*How much can we learn about a hidden structure from the waves it scatters—and how carefully must we test the mathematics before trusting the reconstruction?*

</div>

> **License:** Check the repository for a `LICENSE` file before reusing or redistributing this code. If no license is present, the default copyright terms apply.
