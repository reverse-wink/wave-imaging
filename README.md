<div align="center">

# 🌊 WAVE IMAGING

### Making the invisible visible.

**We send waves into the unknown.  
We study their echoes.  
And we try to discover what's hiding inside.**

<br/>

<img src="docs/assets/wave-propagation.gif" width="88%" alt="Acoustic waves travelling through space"/>

<br/>

**ACOUSTIC SCATTERING · INVERSE PROBLEMS · COMPUTATIONAL IMAGING**

<br/>

![Python](https://img.shields.io/badge/Python-3.10%2B-blue?logo=python&logoColor=white)
![NumPy](https://img.shields.io/badge/NumPy-Scientific_Computing-013243?logo=numpy)
![SciPy](https://img.shields.io/badge/SciPy-Numerical_Methods-8CAAE6)
![Status](https://img.shields.io/badge/Project-Research_%26_Exploration-8A2BE2)

<br/>

[Explore the experiments](#-the-journey) · [Run the project](#-try-it-yourself) · [The mathematics](#-under-the-hood)

</div>

---

# The big question

Imagine standing outside a sealed room.

You cannot enter. You cannot see what's inside.

But you can send sound into it, listen to the echoes, and study how they change.

Could you figure out what's hiding inside?

That's the central idea behind **inverse imaging**.

We send acoustic waves into a region, observe how they scatter, and use those measurements to reconstruct information about the unknown object or material.

<div align="center">

<img src="docs/assets/wave-fields.png" width="92%" alt="Visualisation of acoustic wave fields"/>

*The waves carry information about the structures they interact with.*

</div>

There are really two different problems here.

<div align="center">

### 🔵 FORWARD PROBLEM

**We know what's inside.**

We predict how acoustic waves will behave when they interact with it.

`OBJECT → WAVES → MEASUREMENTS`

<br/>

### 🟣 INVERSE PROBLEM

**We don't know what's inside.**

We observe the waves and try to recover the hidden structure.

`MEASUREMENTS → RECONSTRUCTION → OBJECT`

</div>

This project explores both sides of that story.

---

# 🧭 The journey

Here's the path we'll follow:

```mermaid
flowchart TD
    A["🌊 Understand wave propagation"] --> B["⭕ Scatter waves around an obstacle"]
    B --> C["🧩 Model complex materials"]
    C --> D["📡 Collect scattered measurements"]
    D --> E["🔍 Reconstruct the hidden structure"]
    E --> F["🎯 Locate the unknown object"]

    style A fill:#dbeafe,stroke:#3b82f6,color:#172554
    style B fill:#ede9fe,stroke:#8b5cf6,color:#312e81
    style C fill:#fce7f3,stroke:#ec4899,color:#831843
    style D fill:#fef3c7,stroke:#d97706,color:#78350f
    style E fill:#dcfce7,stroke:#16a34a,color:#14532d
    style F fill:#cffafe,stroke:#0891b2,color:#164e63
```

# 01 — 🌊 First, let's make some waves

Before we can understand an object, we need to understand the waves travelling through it.

A wave has a few important properties:

- **Frequency (f):** How rapidly the wave oscillates.
- **Wavelength (λ):** The distance between two consecutive peaks.
- **Wave speed (c):** How quickly the wave travels through the medium.

The relationship is beautifully simple:

<div align="center">

## c = f × λ

</div>

In this project, we work with **two-dimensional, time-harmonic acoustic waves**.

Their behaviour in a homogeneous source-free region is described by the Helmholtz equation:

<div align="center">

## Δu + k²u = 0

</div>

Here:

- `u` is the acoustic wave field.
- `Δ` is the Laplacian, describing spatial variation.
- `k` is the wavenumber, related to wavelength by `k = 2π / λ`.

### Watch the waves travel

<div align="center">

<img src="docs/assets/wave-propagation.gif" width="90%" alt="Animated acoustic wave propagation"/>

*Even before introducing an object, there's a lot happening in a wave field.*

</div>

The first experiment builds this foundation using plane waves and point sources.

---

# 02 — ⭕ What happens when a wave hits something?

Now let's put an obstacle in the way.

The incoming wave cannot simply ignore it. The obstacle changes the wave field, producing a scattered wave.

This phenomenon is called **acoustic scattering**.

<div align="center">

<img src="docs/assets/circle-diffraction.gif" width="88%" alt="Wave diffraction around a circular obstacle"/>

*Watch the wave interact with the circular obstacle.*

</div>

The total field is made of two parts:

<div align="center">

## u = u_inc + u_sc

</div>

Where:

- `u_inc` is the incident wave — what we originally sent.
- `u_sc` is the scattered wave — what the obstacle produces.
- `u` is the total field we observe.

We investigate two idealised types of obstacles.

### Sound-soft

The acoustic pressure vanishes at the obstacle boundary.

`u = 0` on the boundary.

### Sound-hard

The normal derivative of the acoustic field vanishes at the boundary.

`∂u / ∂n = 0` on the boundary.

<div align="center">

<img src="docs/assets/circle-scattering.png" width="92%" alt="Circular obstacle scattering visualisation"/>

*Circular obstacle scattering results.*

</div>

### How do we calculate the scattering?

For circular obstacles, we use a **Fourier–Bessel (Mie-series) formulation**.

This gives us a reference solution that helps us check the behaviour of our numerical methods.

---

# 03 — 🧩 What if the material itself is complicated?

So far, our object has been a simple circular obstacle.

But what if the object contains several different materials?

Imagine a phantom containing multiple regions, each with different acoustic properties.

A wave entering this region can interact with several structures. Waves scattered by one region can interact with another.

Now the problem becomes much more interesting.

<div align="center">

<img src="docs/assets/tissue-wave.gif" width="90%" alt="Wave propagation through a heterogeneous phantom"/>

*Waves travelling through a heterogeneous material.*

</div>

We investigate two ways to model this behaviour.

### A. Born approximation

Imagine that the scattering is weak.

Instead of calculating every complicated interaction, we approximate the wave inside the object using the incident wave.

This makes the problem simpler.

But there's a trade-off: when scattering becomes stronger, the approximation can become inaccurate.

### B. Lippmann–Schwinger formulation

Now we account for the interaction between the wave and the inhomogeneous material.

This formulation includes multiple scattering effects, rather than relying on just a single weak-scattering approximation.

Let's compare them.

<div align="center">

<img src="docs/assets/tissue-born-vs-exact.png" width="96%" alt="Born approximation compared with the full Lippmann-Schwinger solution"/>

*Born approximation versus the full forward model.*

</div>

**The takeaway:** simpler models can be useful, but complicated materials often require more accurate forward modelling.

---

# 04 — 🔍 The real challenge: seeing the invisible

Now comes the interesting part.

Until now, we have known the material and calculated the waves it produces.

But imagine that we don't know the material anymore.

All we have are measurements collected around it.

Can we work backwards?

Can we reconstruct the hidden structure?

That's the **inverse imaging problem**.

<div align="center">

<img src="docs/assets/reconstruction.png" width="96%" alt="Inverse acoustic reconstruction"/>

*Using scattered measurements to recover the hidden material.*

</div>

### Our reconstruction pipeline

```mermaid
flowchart TD
    A["Unknown material"] --> B["Send acoustic waves"]
    B --> C["Measure scattered fields"]
    C --> D["Introduce measurement noise"]
    D --> E["Apply an inverse method"]
    E --> F["Reconstructed contrast image"]

    style A fill:#dbeafe,stroke:#2563eb,color:#172554
    style F fill:#dcfce7,stroke:#16a34a,color:#14532d
```

The objective is to recover the spatial distribution of acoustic contrast.

But there's a problem.

### Why is inverse imaging difficult?

Inverse problems are often **ill-posed**.

That means small changes in our measurements can lead to large changes in the reconstruction.

Even a little measurement noise can become a big problem.

<div align="center">

<img src="docs/assets/ill-posedness.png" width="92%" alt="Illustration of ill-posedness and instability"/>

*Small measurement errors can have a surprisingly large effect on reconstruction.*

</div>

A naive inversion can amplify noise and produce unstable images.

We therefore need a way to stabilise the reconstruction.

### Enter: Tikhonov regularisation

Instead of only trying to fit the measurements, we penalise solutions that become excessively large.

The optimisation problem is:

<div align="center">

## m_α = arg minₘ [ ||Am − b||₂² + α||m||₂² ]

</div>

What is going on here?

- `m` is the unknown contrast distribution.
- `A` is the forward measurement operator.
- `b` contains our measured data.
- `α` controls the regularisation strength.
- `|| · ||₂` denotes the Euclidean norm.

The first term asks:

**Does my reconstruction explain the measurements?**

The second asks:

**Is my reconstruction excessively large or unstable?**

Regularisation balances both.

---

# 05 — 🔁 Can we reconstruct more accurately?

A single weak-scattering approximation may not be enough for complicated materials.

So we also investigate the **Born Iterative Method (BIM)**.

Instead of making one estimate and stopping, BIM repeatedly improves the material estimate.

Think of it as a feedback loop:

```mermaid
flowchart TD
    A["Initial material estimate"] --> B["Predict the wave field"]
    B --> C["Compare with measurements"]
    C --> D["Update material estimate"]
    D --> E{"Converged?"}
    E -->|"No"| B
    E -->|"Yes"| F["Final reconstruction"]

    style A fill:#dbeafe,stroke:#2563eb,color:#172554
    style F fill:#dcfce7,stroke:#16a34a,color:#14532d
```

Each iteration uses the mismatch between predicted and measured data to improve the estimate.

The objective is to account for stronger scattering effects than a simple Born approximation can capture.

---

# 06 — 🎯 What if we only want to locate the object?

Sometimes, reconstructing the exact material properties is not the first priority.

Maybe we only want to know:

**Where is the hidden obstacle? What does its shape look like?**

This is where the **Linear Sampling Method (LSM)** comes in.

LSM provides a qualitative indicator of the obstacle's location and shape.

<div align="center">

<img src="docs/assets/linear-sampling.png" width="92%" alt="Linear Sampling Method result"/>

*Linear Sampling Method: using scattered fields to identify an obstacle.*

</div>

This is a different goal from recovering the exact contrast distribution.

One method estimates material properties. Another helps identify where an obstacle is.

Both are useful ways to approach inverse scattering.

---

# 🧪 What does this project actually explore?

The experiments are organised around the journey above.

<div align="center">

### EXPERIMENT 01

**Wave propagation**

Plane waves, point sources and basic wave-field behaviour.

---

### EXPERIMENT 02

**Circular obstacle scattering**

Sound-soft and sound-hard boundaries, diffraction and Fourier–Bessel solutions.

---

### EXPERIMENT 03

**Heterogeneous material scattering**

Synthetic phantoms, Born approximation and Lippmann–Schwinger modelling.

---

### EXPERIMENT 04

**Inverse reconstruction**

Scattered measurements, noise, regularisation and material contrast recovery.

---

### EXPERIMENT 05

**Linear Sampling Method**

Qualitative identification of obstacle shape and location.

</div>

### Numerical methods explored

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

Curious about the mathematical model?

<details>
<summary><strong>1. The Lippmann–Schwinger equation</strong></summary>

The inhomogeneous forward problem is formulated using:

<div align="center">

**u(x) = u_inc(x) + k² ∫_D Φ_k(x,y) m(y) u(y) dy**

</div>

Here:

- `D` is the region containing the inhomogeneous material.
- `Φ_k(x,y)` is the two-dimensional Helmholtz Green's function.
- `m(y)` is the acoustic contrast.
- `u(y)` is the total field inside the material.
- `u_inc(x)` is the incident field.

The equation describes the total wave field as the incident field plus the contribution generated by the inhomogeneous region.

</details>

<details>
<summary><strong>2. Acoustic contrast</strong></summary>

The contrast is defined as:

<div align="center">

**m(x) = (c₀ / c(x))² − 1**

</div>

Where:

- `c₀` is the background wave speed.
- `c(x)` is the local wave speed.

The contrast describes how the local material differs from the background medium.

</details>

<details>
<summary><strong>3. Inverse reconstruction</strong></summary>

The regularised reconstruction is expressed as:

<div align="center">

**m_α = arg minₘ [ ||Am − b||₂² + α||m||₂² ]**

</div>

The measurement-fitting term and regularisation term are balanced using `α`.

</details>

**Suggested reference:** Colton & Kress — *Inverse Acoustic and Electromagnetic Scattering Theory.*

---

# 🚀 Try it yourself

Want to run the experiments?

### Requirements

- Python 3.10 or newer
- NumPy
- SciPy
- Matplotlib
- Pillow

### 1. Clone the repository

```bash
git clone https://github.com/reverse-wink/wave-imaging.git
cd wave-imaging
```

### 2. Create a virtual environment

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

### 3. Install dependencies

```bash
python -m pip install -e ".[dev]"
```

### 4. Run an experiment

Start with wave propagation:

```bash
python experiments/01_waves.py
```

Then explore the remaining experiments:

```bash
python experiments/02_circle_scattering.py
python experiments/03_tissue_scattering.py
python experiments/04_inverse_imaging.py
python experiments/05_linear_sampling.py
```

### 5. Run the tests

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

The project includes **23 automated tests**, covering:

- Wave propagation and wavelength relationships.
- Circular scattering and boundary conditions.
- Reciprocity and the optical theorem.
- Born approximation behaviour.
- Lippmann–Schwinger forward modelling.
- Regularisation and inverse reconstruction.
- Linear Sampling Method behaviour.

**Recorded test result: 23 passed.**

---

# ⚠️ Scope of this project

This project explores two-dimensional scalar acoustic scattering and inverse imaging.

The phantom and measurements are synthetic. It is not a complete three-dimensional medical ultrasound simulator, and the results are not intended for clinical diagnosis.

---

<div align="center">

# 🌊 From waves...

<img src="docs/assets/wave-propagation.gif" width="76%" alt="Acoustic waves"/>

# ...to echoes...

# ...to hidden structures.

**The interesting part isn't just seeing the waves.  
It's discovering what the waves can tell us.**

<br/>

*Built with Python · NumPy · SciPy · Matplotlib*

</div>
