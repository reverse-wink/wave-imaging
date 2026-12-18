 <div align="center">

# 🌊 wave-imaging

### SEE WHAT WAVES REVEAL.

**A virtual acoustic imaging laboratory built with Python.**

![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?style=flat-square&logo=python&logoColor=white)
![NumPy](https://img.shields.io/badge/NumPy-Scientific%20Computing-013243?style=flat-square&logo=numpy&logoColor=white)
![SciPy](https://img.shields.io/badge/SciPy-Numerical%20Methods-8CAAE6?style=flat-square&logo=scipy&logoColor=white)
![Pytest](https://img.shields.io/badge/Tests-pytest-0A9EDC?style=flat-square&logo=pytest&logoColor=white)

*Send a wave. Capture its echoes. Reconstruct the invisible.*

[Explore Experiments](#-the-visual-laboratory) · [How It Works](#-from-waves-to-images) · [Get Started](#-run-it-yourself)

</div>

---

## ✨ The idea

Imagine being unable to see inside an object. You send sound waves towards it, measure the echoes, and use those echoes to discover what's hidden inside.

That's the idea behind **inverse acoustic scattering**.

This project builds a virtual version of that experiment:

- 🌊 Simulate acoustic wave propagation.
- 🫧 Study how different objects scatter waves.
- 📡 Collect synthetic measurements using virtual sensors.
- 🧩 Reconstruct hidden structures from noisy measurements.

**Two problems. One experiment.**

| FORWARD SCATTERING | INVERSE IMAGING |
|:---:|:---:|
| Known object → Unknown echoes | Known echoes → Unknown object |
| Simulate the wave physics | Recover the hidden structure |

## 🎬 The visual laboratory

The best way to understand this project is to see it.

### 01 — Waves in motion

*Watch plane waves propagate and a point source radiate through 2D space.*

![Wave propagation](assets/01_wave_motion.gif)

### 02 — When waves meet an obstacle

*Observe diffraction, reflection and the difference between sound-soft and sound-hard boundaries.*

![Circular obstacle scattering](assets/02_circle_diffraction.gif)

### 03 — Waves travelling through a virtual phantom

*See how an inhomogeneous medium changes the acoustic field.*

![Tissue wave propagation](assets/03_tissue_wave.gif)

### 04 — Can we reconstruct what's hidden?

*The central experiment: reconstruct the contrast distribution using noisy synthetic sensor measurements.*

![Inverse reconstruction](assets/04_tissue_reconstruction.png)

### 05 — Discover the shape

*Linear Sampling Method: identify the likely region occupied by a scatterer from far-field measurements.*

![Linear sampling](assets/05_linear_sampling.png)

---

## 🔬 From waves to images

The complete simulation follows this pipeline:

```mermaid
flowchart LR
    A["🧬 Virtual phantom"] --> B["🌊 Wave illumination"]
    B --> C["📡 Scattered echoes"]
    C --> D["〰️ Add noise"]
    D --> E["🧠 Inverse algorithms"]
    E --> F["🖼️ Reconstructed image"]
    style A fill:#dbeafe,stroke:#3b82f6,color:#1e3a8a
    style F fill:#dcfce7,stroke:#16a34a,color:#14532d
```

The built-in phantom contains three regions with different synthetic acoustic contrasts:

| Region | Contrast |
|:--|--:|
| Elliptical tissue-like region | `+0.20` |
| Higher-contrast inclusion | `+0.65` |
| Lower-contrast fluid-like inclusion | `−0.15` |

## 🧠 What's happening under the hood?

| Problem | Method |
|:--|:--|
| Circular obstacle scattering | Fourier–Bessel / Mie series |
| Inhomogeneous tissue scattering | Lippmann–Schwinger equation |
| Weak-scattering approximation | Born approximation |
| Image reconstruction | Tikhonov-regularized inversion |
| Nonlinear reconstruction | Born Iterative Method (BIM) |
| Shape identification | Linear Sampling Method (LSM) |

<details>
<summary><strong>📐 The mathematics behind the simulator</strong></summary>

The model uses the 2D Helmholtz equation:

```math
(\Delta+k^2)u=0
```

The total field consists of incident and scattered components:

```math
u=u^{\mathrm{inc}}+u^{\mathrm{sc}}
```

For an inhomogeneous medium, the contrast is defined as:

```math
m(x)=\left(\frac{c_0}{c(x)}\right)^2-1
```

The forward problem is governed by the Lippmann–Schwinger equation:

```math
u(x)=u^{\mathrm{inc}}(x)+k^2\int_D\Phi_k(x,y)m(y)u(y)\,dy
```

The inverse problem is ill-posed, so the implementation uses Tikhonov regularization:

```math
m_\alpha=\underset{m}{\operatorname{argmin}}
\left(\lVert Am-b\rVert_2^2+\alpha\lVert m\rVert_2^2\right)
```

The Linear Sampling Method uses the indicator:

```math
I(z)=\frac{1}{\lVert g_z\rVert_2}
```

Large indicator values suggest locations inside the scatterer.

**Mathematical reference:** Colton & Kress, *Inverse Acoustic and Electromagnetic Scattering Theory*.

</details>

## ⚙️ Tech stack

| Technology | Purpose |
|:--|:--|
| Python | Core implementation |
| NumPy | Numerical arrays and linear algebra |
| SciPy | Special functions and numerical solvers |
| Matplotlib | Scientific visualisation and animations |
| Pillow | GIF generation |
| pytest | Mathematical and numerical testing |

## 🚀 Run it yourself

**1. Clone**

```bash
git clone https://github.com/reverse-wink/wave-imaging.git
cd wave-imaging
```

**2. Create an environment**

```bash
python -m venv .venv
```

Windows:

```powershell
.\.venv\Scripts\Activate.ps1
```

macOS / Linux:

```bash
source .venv/bin/activate
```

**3. Install**

```bash
python -m pip install -e ".[dev]"
```

**4. Run an experiment**

```bash
python experiments/01_waves.py
```

**5. Run the tests**

```bash
pytest -v
```

Run the other experiments using their numbered scripts in `experiments/`.

## 🗂️ Project structure

```text
wave-imaging/
│
├── experiments/       # Five visual experiments
│
├── src/wave_imaging/
│   ├── grid.py        # 2D grids and sensors
│   ├── waves.py       # Incident waves and Green's function
│   │
│   ├── forward/
│   │   ├── circle.py  # Circular obstacle scattering
│   │   └── tissue.py  # Lippmann–Schwinger solver
│   │
│   └── inverse/
│       ├── reconstruction.py
│       ├── regularization.py
│       └── sampling.py
│
├── tests/             # Physics and numerical tests
├── pyproject.toml
└── README.md
```

## ✅ Numerical validation

The test suite checks:

- Helmholtz wave behaviour and wavelength conversion.
- Sound-soft and sound-hard boundary conditions.
- Optical theorem and reciprocity.
- Born approximation accuracy.
- Lippmann–Schwinger forward modelling.
- Tikhonov regularization and Morozov discrepancy.
- Reconstruction and Linear Sampling behaviour.

Run `pytest -v` to verify the implementation locally.

## ⚠️ Scope

This is a **2D scalar acoustic simulation**, not a complete 3D medical-ultrasound model. The phantom and measurements are synthetic. Real transducer physics, patient data, and clinical diagnosis are outside the scope of this project.

---

<div align="center">

### 🌊 From waves. To echoes. To hidden structures.

**wave-imaging**

*A computational exploration of acoustic scattering and inverse problems.*

</div>
