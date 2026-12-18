 <div align="center">

# 🌊 wave-imaging

### SEE WHAT WAVES REVEAL.

**A virtual acoustic imaging laboratory built with Python.**

![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?style=flat-square&logo=python&logoColor=white)
![NumPy](https://img.shields.io/badge/NumPy-Scientific_Computing-013243?style=flat-square&logo=numpy&logoColor=white)
![SciPy](https://img.shields.io/badge/SciPy-Numerical_Methods-8CAAE6?style=flat-square&logo=scipy&logoColor=white)
![Tests](https://img.shields.io/badge/Tests-23%20passed-success?style=flat-square&logo=pytest&logoColor=white)

*Send a wave. Capture its echoes. Reconstruct the invisible.*

[Experiments](#-the-visual-laboratory) · [How it works](#-from-waves-to-images) · [Installation](#-run-it-yourself)

</div>

---

## 🌊 The experiment

What if you could discover the inside of an object without seeing it?

Send acoustic waves towards it. Measure the scattered waves. Then use those measurements to reconstruct what lies beneath the surface.

**wave-imaging** is a computational laboratory that explores this idea through two-dimensional acoustic scattering and inverse imaging.

<div align="center">

<img src="docs/assets/wave-propagation.gif" width="49%" alt="Acoustic wave propagation">
<img src="docs/assets/circle-diffraction.gif" width="49%" alt="Wave diffraction around a circular obstacle">

</div>

| Forward problem | Inverse problem |
|:---:|:---:|
| Object → Scattered waves | Scattered waves → Object |
| Simulate acoustic physics | Reconstruct hidden structures |

## 🎬 The visual laboratory

Five experiments. From wave propagation to reconstructing hidden structures.

### 01 — Wave propagation

Explore plane waves and point-source radiation in two-dimensional space.

<img src="docs/assets/wave-fields.png" width="100%" alt="Comparison of acoustic wave fields">

### 02 — Scattering around obstacles

See how circular obstacles change the wave field, including sound-soft and sound-hard boundary conditions.

<div align="center">
<img src="docs/assets/circle-scattering.png" width="85%" alt="Circular obstacle scattering">
</div>

### 03 — Scattering through a virtual phantom

Compare the Born approximation with the full scattering solution in an inhomogeneous medium.

<div align="center">
<img src="docs/assets/tissue-born-vs-exact.png" width="90%" alt="Born approximation compared with exact scattering">
</div>

<img src="docs/assets/tissue-wave.gif" width="100%" alt="Wave propagation through a tissue-like phantom">

### 04 — Inverse acoustic imaging

The central experiment: recover the hidden contrast distribution from synthetic, noisy measurements.

<div align="center">
<img src="docs/assets/reconstruction.png" width="100%" alt="Reconstructed acoustic contrast distribution">
</div>

### 05 — Linear Sampling Method

Explore a qualitative shape-reconstruction technique that identifies the likely location of a scatterer without prior material information.

<div align="center">
<img src="docs/assets/linear-sampling.png" width="100%" alt="Linear Sampling Method reconstruction">
</div>

### Bonus — The inverse problem is ill-posed

Why is reconstruction difficult? The singular values reveal how rapidly information becomes unstable.

<div align="center">
<img src="docs/assets/ill-posedness.png" width="85%" alt="Singular value decay">
</div>

---

## 🔬 From waves to images

The simulation follows this pipeline:

```mermaid
flowchart LR
    A["Virtual phantom"] --> B["Wave illumination"]
    B --> C["Scattered measurements"]
    C --> D["Add noise"]
    D --> E["Inverse algorithms"]
    E --> F["Reconstructed image"]
```

The synthetic phantom contains three regions:

| Region | Acoustic contrast |
|:--|--:|
| Tissue-like background | `+0.20` |
| Higher-contrast inclusion | `+0.65` |
| Fluid-like inclusion | `−0.15` |

## 🧠 Methods implemented

| Component | Numerical method |
|:--|:--|
| Wave propagation | 2D Helmholtz equation |
| Circular scattering | Fourier–Bessel / Mie series |
| Inhomogeneous scattering | Lippmann–Schwinger equation |
| Weak-scattering model | Born approximation |
| Image reconstruction | Tikhonov regularization |
| Nonlinear inversion | Born Iterative Method |
| Shape identification | Linear Sampling Method |
| Regularization selection | Morozov discrepancy principle |

<details>
<summary><strong>📐 Mathematical formulation</strong></summary>

The simulator is based on the two-dimensional Helmholtz equation:

\[
(\Delta+k^2)u=0
\]

The total field is decomposed into incident and scattered fields:

\[
u=u^{\mathrm{inc}}+u^{\mathrm{sc}}
\]

For an inhomogeneous medium, the contrast is:

\[
m(x)=\left(\frac{c_0}{c(x)}\right)^2-1
\]

The forward problem is formulated using the Lippmann–Schwinger equation:

\[
u(x)=u^{\mathrm{inc}}(x)+k^2\int_D\Phi_k(x,y)m(y)u(y)\,dy
\]

The inverse problem is ill-posed. Tikhonov regularization stabilizes the reconstruction:

\[
m_\alpha=\underset{m}{\operatorname{argmin}}
\left(\lVert Am-b\rVert_2^2+\alpha\lVert m\rVert_2^2\right)
\]

The Linear Sampling Method uses an indicator function:

\[
I(z)=\frac{1}{\lVert g_z\rVert_2}
\]

Large indicator values suggest locations inside the scatterer.

**Reference:** Colton & Kress, *Inverse Acoustic and Electromagnetic Scattering Theory*.

</details>

## ⚙️ Technology

| Technology | Role |
|:--|:--|
| Python | Core implementation |
| NumPy | Numerical arrays and linear algebra |
| SciPy | Special functions and numerical solvers |
| Matplotlib | Scientific visualisation and animations |
| Pillow | GIF generation |
| pytest | Numerical validation |

## 🚀 Run it yourself

**1. Clone the repository**

```bash
git clone https://github.com/reverse-wink/wave-imaging.git
cd wave-imaging
```

**2. Create and activate a virtual environment**

```bash
python -m venv .venv
```

Windows:

```powershell
.venv\Scripts\Activate.ps1
```

macOS / Linux:

```bash
source .venv/bin/activate
```

**3. Install dependencies**

```bash
python -m pip install -e ".[dev]"
```

**4. Run an experiment**

```bash
python experiments/01_waves.py
```

Other experiments are available in the `experiments/` directory.

**5. Run the test suite**

```bash
pytest -v
```

## 🗂️ Project structure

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
├── docs/
│   └── assets/              # README visualisations
│
├── src/wave_imaging/
│   ├── grid.py
│   ├── waves.py
│   ├── forward/
│   │   ├── circle.py
│   │   └── tissue.py
│   └── inverse/
│       ├── reconstruction.py
│       ├── regularization.py
│       └── sampling.py
│
├── tests/
└── pyproject.toml
```

## ✅ Numerical validation

The test suite contains **23 tests**, covering:

- Helmholtz wave behaviour and wavelength conversion.
- Sound-soft and sound-hard boundary conditions.
- Optical theorem and reciprocity.
- Born approximation accuracy.
- Lippmann–Schwinger forward modelling.
- Tikhonov regularization and Morozov discrepancy.
- Inverse reconstruction and Linear Sampling behaviour.

The recorded final test run passed all 23 tests.

## ⚠️ Scope and limitations

This project implements a **synthetic 2D scalar acoustic model**. It is not a complete 3D medical-ultrasound simulator.

The phantom and measurements are synthetic. Real transducer physics, patient data, and clinical diagnosis are outside the scope of this project.

---

<div align="center">

### 🌊 FROM WAVES. TO ECHOES. TO HIDDEN STRUCTURES.

**wave-imaging**

*A computational exploration of acoustic scattering and inverse problems.*

</div>
