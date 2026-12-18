<div align="center">

# 🌊 WAVE IMAGING

### Making the invisible visible.

**We send waves into the unknown. We study their echoes. Then we try to discover what's hiding inside.**

<br>

<img src="docs/assets/wave-propagation.gif" width="88%" alt="Acoustic waves travelling through space">

<br>

**ACOUSTIC SCATTERING · INVERSE PROBLEMS · COMPUTATIONAL IMAGING**

<br>

![Python](https://img.shields.io/badge/Python-3.10%2B-blue?logo=python&logoColor=white)
![NumPy](https://img.shields.io/badge/NumPy-Scientific_Computing-013243?logo=numpy)
![SciPy](https://img.shields.io/badge/SciPy-Numerical_Methods-8CAAE6)

</div>

---

# The big question

Imagine standing outside a sealed room. You cannot look inside, but you can send sound into it and listen to the echoes.

Could those echoes tell you what is hiding inside?

That is the idea behind **inverse imaging**.

We send acoustic waves into a region, observe how they scatter, and use those measurements to estimate the hidden object's shape or material properties.

<div align="center">
<img src="docs/assets/wave-fields.png" width="92%" alt="Visualisation of acoustic wave fields">
<br>
<em>The waves carry information about the structures they interact with.</em>
</div>

There are two sides to the problem:

<div align="center">

### 🔵 THE FORWARD PROBLEM

**We know the object. What waves will it produce?**

`OBJECT → WAVES → MEASUREMENTS`

---

### 🟣 THE INVERSE PROBLEM

**We know the measurements. What can they tell us about the object?**

`MEASUREMENTS → RECONSTRUCTION → OBJECT`

</div>

This project explores both: first predicting waves, then trying to work backwards from them.

# 🧭 The journey

Here is the route through the project, from understanding waves to locating a hidden object:

```mermaid
flowchart TD
    A["🌊 Understand wave propagation"] --> B["⭕ Scatter waves around an obstacle"]
    B --> C["🧩 Model a complex material"]
    C --> D["📡 Collect scattered measurements"]
    D --> E["🔍 Reconstruct hidden properties"]
    E --> F["🎯 Locate the object"]
```

---

# 01 · 🌊 First, let's make some waves

Before we can understand an object, we need to understand the waves travelling through it.

Three quantities are especially useful:

- **Frequency** — how rapidly the wave oscillates.
- **Wavelength** — the distance between consecutive peaks.
- **Wave speed** — how quickly the wave travels through the medium.

They are connected by:

$$
 c = f\lambda
$$

In this project, we work with **two-dimensional, time-harmonic acoustic waves**. In a homogeneous region without sources, their spatial behaviour is described by the Helmholtz equation:

$$
\Delta u + k^2u = 0
$$

Here, $u$ is the acoustic wave field, $\Delta$ is the Laplacian, and $k$ is the wavenumber. The wavenumber and wavelength are related by $k=2\pi/\lambda$.

<div align="center">
<img src="docs/assets/wave-propagation.gif" width="88%" alt="Animated acoustic wave propagation">
<br>
<em>A wave field evolving through space.</em>
</div>

The first experiment builds this foundation using plane waves and point sources.

---

# 02 · ⭕ What happens when a wave hits something?

Now put an obstacle in the wave's path.

The incoming wave is disturbed by the obstacle. Part of the field is scattered, and the field we observe is the combination of the incoming and scattered waves.

<div align="center">
<img src="docs/assets/circle-diffraction.gif" width="88%" alt="Wave diffraction around a circular obstacle">
<br>
<em>Watch the wave interact with the circular obstacle.</em>
</div>

The total field is:

$$
u = u_{\mathrm{inc}} + u_{\mathrm{sc}}
$$

- $u_{\mathrm{inc}}$ is the **incident field** — the wave we send in.
- $u_{\mathrm{sc}}$ is the **scattered field** — the part produced by the obstacle.
- $u$ is the **total field** — what we get when both are combined.

We investigate two idealised boundary conditions.

### Sound-soft obstacle

The acoustic pressure is zero on the obstacle boundary:

$$
u = 0 \qquad \text{on } \partial D
$$

### Sound-hard obstacle

The normal derivative of the acoustic field is zero on the boundary:

$$
\frac{\partial u}{\partial n}=0 \qquad \text{on } \partial D
$$

<div align="center">
<img src="docs/assets/circle-scattering.png" width="92%" alt="Circular obstacle scattering visualisation">
<br>
<em>Scattering from a circular obstacle.</em>
</div>

For circular obstacles, we use a **Fourier–Bessel (Mie-series) formulation**. It gives us a reference solution that can be used to check numerical results.

---

# 03 · 🧩 What if the material is complicated?

A circular obstacle is a useful starting point, but a material can contain many regions with different acoustic properties.

Imagine a synthetic phantom made up of several contrasting regions. A wave entering it can scatter from one region, interact with another, and scatter again. This is **multiple scattering**.

<div align="center">
<img src="docs/assets/tissue-wave.gif" width="90%" alt="Wave propagation through a heterogeneous phantom">
<br>
<em>Waves travelling through a heterogeneous material.</em>
</div>

We compare two modelling approaches.

### A · Born approximation

The Born approximation assumes the scattering is weak. It simplifies the problem by approximating the field inside the material with the incident field.

That makes the calculation easier, but the approximation can lose accuracy when the scattering becomes stronger.

### B · Lippmann–Schwinger formulation

The Lippmann–Schwinger formulation accounts for the interaction between the wave and the inhomogeneous material, including multiple-scattering effects.

<div align="center">
<img src="docs/assets/tissue-born-vs-exact.png" width="96%" alt="Born approximation compared with the full Lippmann-Schwinger solution">
<br>
<em>Comparing the Born approximation with the full forward model.</em>
</div>

**The takeaway:** a simpler approximation can be useful, but a more complete model is important when interactions inside the material are no longer negligible.

---

# 04 · 🔍 The real challenge: seeing the invisible

So far, we have known the object and calculated the waves it produces.

Now reverse the situation.

We do not know the material. We only have measurements collected around it. Can we work backwards and reconstruct the hidden structure?

That is the **inverse imaging problem**.

<div align="center">
<img src="docs/assets/reconstruction.png" width="96%" alt="Inverse acoustic reconstruction">
<br>
<em>Using scattered measurements to recover the hidden material.</em>
</div>

### From an unknown object to a reconstruction

```mermaid
flowchart TD
    A["Unknown material"] --> B["Send acoustic waves"]
    B --> C["Measure scattered fields"]
    C --> D["Account for measurement noise"]
    D --> E["Apply an inverse method"]
    E --> F["Reconstructed contrast image"]
```

The goal is to recover the spatial distribution of **acoustic contrast** from the measured data.

## Why is this difficult?

Inverse problems are often **ill-posed**. Small changes in measurements can lead to large changes in the reconstruction.

<div align="center">
<img src="docs/assets/ill-posedness.png" width="92%" alt="Illustration of instability in inverse reconstruction">
<br>
<em>Small measurement errors can have a surprisingly large effect on a reconstruction.</em>
</div>

A direct inversion can amplify noise and produce unstable images. We therefore need a way to stabilise the solution.

## Enter: Tikhonov regularisation

Instead of only trying to fit the measurements, we also penalise solutions that become excessively large. A common formulation is:

$$
J_\alpha(m)=\|Am-b\|_2^2+\alpha\|m\|_2^2
$$

What do the symbols mean?

- $m$ is the unknown contrast distribution.
- $A$ is the forward measurement operator.
- $b$ contains the measured data.
- $\alpha$ controls the strength of regularisation.
- $\|\cdot\|_2$ denotes the Euclidean norm.

The reconstructed estimate $m_\alpha$ is a value of $m$ that minimises this objective. The first term measures agreement with the data; the second penalises an excessively large solution. The parameter $\alpha$ balances the two.

---

# 05 · 🔁 Can we improve the reconstruction?

A single weak-scattering approximation may not be enough for a complicated material. We therefore also explore the **Born Iterative Method (BIM)**.

Rather than making one estimate and stopping, BIM repeatedly updates the material estimate using the mismatch between predicted and measured data.

```mermaid
flowchart TD
    A["Initial material estimate"] --> B["Predict the wave field"]
    B --> C["Compare with measurements"]
    C --> D["Update material estimate"]
    D --> E{"Converged?"}
    E -->|"No"| B
    E -->|"Yes"| F["Final reconstruction"]
```

The idea is simple: predict, compare, update, and repeat. This iterative process aims to account for stronger scattering effects than a single Born approximation.

---

# 06 · 🎯 What if we only want to locate the object?

Sometimes the goal is not to recover every material property. We may simply want to know where an obstacle is and what its shape looks like.

This is where the **Linear Sampling Method (LSM)** comes in. It provides a qualitative indicator of an obstacle's location and shape.

<div align="center">
<img src="docs/assets/linear-sampling.png" width="92%" alt="Linear Sampling Method result">
<br>
<em>Using scattered fields to identify an obstacle.</em>
</div>

This is a different objective from estimating the exact contrast distribution: locating an object and recovering its material properties are related, but distinct, inverse problems.

---

# 🧪 What does the project explore?

### Experiments

**01 — Wave propagation**  
Plane waves, point sources, and basic wave-field behaviour.

**02 — Circular obstacle scattering**  
Sound-soft and sound-hard boundaries, diffraction, and Fourier–Bessel solutions.

**03 — Heterogeneous material scattering**  
Synthetic phantoms, the Born approximation, and Lippmann–Schwinger modelling.

**04 — Inverse reconstruction**  
Scattered measurements, noise, regularisation, and material-contrast recovery.

**05 — Linear Sampling Method**  
Qualitative identification of obstacle shape and location.

### Numerical methods

- Helmholtz equation
- Fourier–Bessel / Mie-series formulation
- Lippmann–Schwinger equation
- Born approximation
- Tikhonov regularisation
- Born Iterative Method
- Linear Sampling Method
- Morozov discrepancy principle

---

# 📐 Under the hood

The story above gives the intuition. Here are the three mathematical relationships behind the forward and inverse problems. The equations are kept as ordinary Markdown math blocks so GitHub can render them correctly.

### 1. Lippmann–Schwinger equation

For an inhomogeneous region $D$, the forward problem is expressed as:

$$
u(x)=u_{\mathrm{inc}}(x)+k^2\int_D\Phi_k(x,y)\,m(y)\,u(y)\,\mathrm{d}y
$$

Here, $\Phi_k(x,y)$ is the two-dimensional Helmholtz Green's function, $m(y)$ is the acoustic contrast, and $u(y)$ is the total field inside the material.

### 2. Acoustic contrast

The contrast describes how the local wave speed differs from the background wave speed:

$$
m(x)=\left(\frac{c_0}{c(x)}\right)^2-1
$$

Here, $c_0$ is the background wave speed and $c(x)$ is the local wave speed.

### 3. Regularised inverse reconstruction

Tikhonov regularisation balances measurement fit against solution size. Its objective is:

$$
J_\alpha(m)=\|Am-b\|_2^2+\alpha\|m\|_2^2
$$

The reconstructed estimate $m_\alpha$ is a value of $m$ that minimises $J_\alpha(m)$.

- $m$ is the unknown contrast distribution.
- $A$ is the forward measurement operator.
- $b$ contains the measured data.
- $\alpha$ controls the strength of regularisation.
- $\|\cdot\|_2$ denotes the Euclidean norm.

**Suggested reference:** Colton & Kress, *Inverse Acoustic and Electromagnetic Scattering Theory*.

---

# 🚀 Try it yourself

Want to run the experiments locally?

### Requirements

- Python 3.10 or newer
- NumPy
- SciPy
- Matplotlib
- Pillow

### 1 · Clone the repository

```bash
git clone https://github.com/reverse-wink/wave-imaging.git
cd wave-imaging
```

### 2 · Create a virtual environment

```bash
python -m venv .venv
```

**Windows — PowerShell**

```powershell
.venv\Scripts\Activate.ps1
```

**Linux / macOS**

```bash
source .venv/bin/activate
```

### 3 · Install the project and development dependencies

```bash
python -m pip install -e ".[dev]"
```

### 4 · Run an experiment

Start with wave propagation:

```bash
python experiments/01_waves.py
```

Then try the other experiments:

```bash
python experiments/02_circle_scattering.py
python experiments/03_tissue_scattering.py
python experiments/04_inverse_imaging.py
python experiments/05_linear_sampling.py
```

### 5 · Run the tests

```bash
pytest -v
```

---

# 🗂️ Inside the repository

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
│       ├── forward/
│       │   ├── circle.py
│       │   └── tissue.py
│       └── inverse/
│           ├── reconstruction.py
│           ├── regularization.py
│           └── sampling.py
│
├── docs/
│   └── assets/
│
├── tests/
│
└── pyproject.toml
```

---

# ✅ Validation

A numerical simulation is only useful if we can check that it behaves as expected.

The project includes automated tests covering:

- Wave propagation and wavelength relationships.
- Circular scattering and boundary conditions.
- Reciprocity and the optical theorem.
- Born approximation behaviour.
- Lippmann–Schwinger forward modelling.
- Regularisation and inverse reconstruction.
- Linear Sampling Method behaviour.

A recorded test run reports **23 passed**.

---

# ⚠️ Scope

This project explores two-dimensional scalar acoustic scattering and inverse imaging. The phantom and measurements are synthetic. It is not a complete three-dimensional medical ultrasound simulator, and its results are not intended for clinical diagnosis.

---

<div align="center">

# 🌊 From waves…

<img src="docs/assets/wave-propagation.gif" width="76%" alt="Acoustic waves travelling through space">

# …to echoes…

# …to hidden structures.

**The interesting part isn't just seeing the waves. It's discovering what the waves can tell us.**

<sub>Built with Python · NumPy · SciPy · Matplotlib</sub>

</div>
