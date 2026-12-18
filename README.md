# 🌊 Wave Imaging

### From waves to echoes. From echoes to hidden structures.

\<p align="center">   \<strong>What if we could see inside an object without ever looking inside it?\</strong>   \<br/>   Send acoustic waves. Observe how they scatter. Use the echoes to reconstruct what lies beneath. \</p>

\<p align="center">   \<img src="docs/assets/wave-propagation.gif" width="75%" alt="Animated acoustic wave propagation"/> \</p>

\<p align="center">   \<strong>2D Acoustic Scattering · Inverse Imaging · Scientific Computing\</strong>   \<br/>   Python · NumPy · SciPy · Matplotlib \</p>

---

# 01. The idea

Imagine sending sound waves towards an object.

Some waves pass around it. Some scatter in different directions. Others interact with structures inside the material.

What reaches our sensors is not the object itself. It is information about the object, carried by the scattered waves.

**Can we work backwards and recover the hidden structure?**

That is the question this project explores.

\<p align="center">   \<img src="docs/assets/wave-fields.png" width="90%" alt="Visualisation of acoustic wave fields"/> \</p>

There are two sides to this problem:

|         Forward problem        |          Inverse problem          |
| :----------------------------: | :-------------------------------: |
|       We know the object.      |     We don't know the object.     |
| Predict the waves it produces. | Use measured waves to recover it. |
|      Object → Measurements     |       Measurements → Object       |

The forward problem asks what happens.

The inverse problem asks what happened.

---

# 02. First, let's understand waves

Before trying to reconstruct anything, we need to understand how waves behave.

A wave travels through space, carrying energy. Its behaviour depends on its frequency, wavelength, direction and the medium it travels through.

### Watch a wave propagate

\<p align="center">
&#x20; \<img src="docs/assets/wave-propagation.gif" width="85%" alt="Wave propagation animation"/>
\</p>

Two important quantities describe a wave:

- **Frequency (f):** How many oscillations occur per second.
- **Wavelength (λ):** The distance between two consecutive peaks.

They are related by:

$$
\boxed{c=f\lambda}
$$

Here:

- (c) = wave speed
- (f) = frequency
- (\lambda) = wavelength

In this project, we work with two-dimensional acoustic waves.

The mathematical foundation is the Helmholtz equation:

$$
\boxed{\Delta u+k^2u=0}
$$

Don't worry about the notation yet:

- (u) describes the acoustic wave field.
- (\Delta) is the Laplacian, which describes spatial variation.
- (k) is the wavenumber, related to wavelength by (k=2\pi/\lambda).

This equation describes how a time-harmonic wave behaves in a homogeneous medium without sources.

---

# 03. What happens when a wave hits an obstacle?

Now let's introduce an obstacle.

A wave that would otherwise travel freely is disturbed by the boundary. The resulting field contains both the incoming wave and the scattered wave.

\<p align="center">
&#x20; \<img src="docs/assets/circle-diffraction.gif" width="85%" alt="Animated diffraction around a circular obstacle"/>
\</p>

The total field is:

$$
u=u^{\mathrm{inc}}+u^{\mathrm{sc}}
$$

In plain English:

- (u^{\mathrm{inc}}): The wave we originally sent.
- (u^{\mathrm{sc}}): The wave produced by the obstacle.
- (u): Everything we observe together.

We investigate two idealised boundary conditions:

**Sound-soft boundary**

The acoustic pressure is zero at the obstacle boundary.

**Sound-hard boundary**

The normal derivative of the acoustic field is zero at the boundary.

\<p align="center">
&#x20; \<img src="docs/assets/circle-scattering.png" width="90%" alt="Circular obstacle scattering results"/>
\</p>

We use a Fourier–Bessel (Mie-series) formulation to calculate the scattering from circular obstacles.

This gives us a reference solution against which numerical methods can be checked.

---

# 04. What if the object is not empty inside?

A real material is not necessarily homogeneous.

Different regions can have different acoustic properties. Waves interact with these variations as they travel through the material.

For this experiment, we construct a synthetic phantom containing multiple regions of different acoustic contrast.

\<p align="center">
&#x20; \<img src="docs/assets/tissue-wave.gif" width="85%" alt="Acoustic waves propagating through a heterogeneous phantom"/>
\</p>

The important question now becomes:

**Can we accurately model all the interactions inside this material?**

We investigate two approaches.

### Approach A — Born approximation

The Born approximation assumes that scattering is sufficiently weak that the wave inside the object can be approximated by the incident wave.

In simple terms, we approximate the effect of the material as a single scattering contribution.

### Approach B — Lippmann–Schwinger equation

This approach accounts for the interaction between the wave and the inhomogeneous material, including multiple scattering.

The comparison:

\<p align="center">
&#x20; \<img src="docs/assets/tissue-born-vs-exact.png" width="95%" alt="Born approximation compared with the full Lippmann-Schwinger solution"/>
\</p>

The Born approximation is useful, but its accuracy decreases when the scattering becomes stronger.

The full model captures interactions that the simpler approximation misses.

---

# 05. Now comes the difficult part: inverse imaging

So far, we have known the object and calculated what the sensors would observe.

But what if we reverse the situation?

Suppose we only have measurements collected around an unknown object.

Can we reconstruct its interior?

This is the inverse problem.

\<p align="center">
&#x20; \<img src="docs/assets/reconstruction.png" width="95%" alt="Acoustic inverse reconstruction results"/>
\</p>

Our reconstruction pipeline is:

```text
       UNKNOWN OBJECT
              |
              v
       Send acoustic waves
              |
              v
       Measure scattered waves
              |
              v
          Add noise
              |
              v
       Apply reconstruction
              |
              v
       RECONSTRUCTED IMAGE
```

The goal is to recover the spatial distribution of acoustic contrast from the measured data.

But there is a catch.

### Why is this problem so difficult?

Inverse problems are often ill-posed.

Small changes in measurements can produce enormous changes in the reconstructed image.

\<p align="center">
&#x20; \<img src="docs/assets/ill-posedness.png" width="90%" alt="Illustration of instability in inverse reconstruction"/>
\</p>

Noise that looks insignificant in the measurements can become very significant during reconstruction.

A straightforward inversion can amplify noise and produce unstable results.

This is why regularisation matters.

### Tikhonov regularisation

Instead of only trying to fit the measurements, we also penalise excessively large or unstable solutions.

$$
\boxed{
m\_\alpha=
\underset{m}{\operatorname{argmin}}
\left(
|Am-b|\_2^2+
\alpha|m|\_2^2
\right)
}
$$

What do these symbols mean?

- (m): The unknown contrast distribution we want to reconstruct.
- (A): The forward measurement operator.
- (b): The measurements collected by the sensors.
- (\alpha): The regularisation parameter.
- (|\cdot|\_2): The Euclidean norm.

The first term measures how well our reconstruction explains the measurements.

The second term discourages unstable solutions.

The parameter (\alpha) controls the balance.

---

# 06. Can we improve the reconstruction?

Regularised Born inversion is not the only approach.

We also implement the **Born Iterative Method (BIM)**.

Instead of relying on a single approximation, BIM repeatedly updates the estimated material properties and recomputes the wave field.

Conceptually:

```text
     Initial estimate
            |
            v
     Predict wave field
            |
            v
     Compare with measurements
            |
            v
     Update the material estimate
            |
            v
       Repeat
            |
            v
     Final reconstruction
```

This allows the reconstruction to account for stronger scattering effects.

We also investigate the Linear Sampling Method (LSM).

### Linear Sampling Method

Sometimes, the goal is not to recover the exact material contrast.

We simply want to identify where the obstacle is located.

LSM provides a qualitative indicator of the object's shape.

\<p align="center">
&#x20; \<img src="docs/assets/linear-sampling.png" width="90%" alt="Linear Sampling Method reconstruction"/>
\</p>

This gives us another perspective on inverse imaging: locating a hidden object can be a different problem from estimating its exact physical properties.

---

# 07. What is implemented?

| Experiment             | What it investigates                       |
| :--------------------- | :----------------------------------------- |
| Wave propagation       | Plane waves and point sources              |
| Circular scattering    | Sound-soft and sound-hard obstacles        |
| Tissue scattering      | Multiple scattering in heterogeneous media |
| Inverse reconstruction | Recovering contrast from measurements      |
| Linear Sampling        | Qualitative shape identification           |
| Ill-posedness          | Instability and noise amplification        |

### Numerical methods

| Method                        | Purpose                            |
| :---------------------------- | :--------------------------------- |
| Helmholtz equation            | Wave propagation                   |
| Fourier–Bessel series         | Circular obstacle scattering       |
| Lippmann–Schwinger equation   | Full forward modelling             |
| Born approximation            | Weak-scattering approximation      |
| Tikhonov regularisation       | Stabilising inversion              |
| Born Iterative Method         | Iterative nonlinear reconstruction |
| Linear Sampling Method        | Shape reconstruction               |
| Morozov discrepancy principle | Regularisation parameter selection |

---

# 08. The mathematics behind the project

For readers interested in the underlying theory, the inhomogeneous forward problem is formulated using the Lippmann–Schwinger equation:

$$
u(x)=u^{\mathrm{inc}}(x)+
k^2\int_D
\Phi_k(x,y)m(y)u(y),dy
$$

Here:

- (D) is the region containing the inhomogeneous material.
- (\Phi_k(x,y)) is the two-dimensional Helmholtz Green's function.
- (m(y)) is the acoustic contrast at position (y).
- (u(y)) is the total wave field inside the material.
- (u^{\mathrm{inc}}) is the incident field.

The contrast is defined as:

$$
m(x)=\left(\frac{c_0}{c(x)}\right)^2-1
$$

where (c_0) is the background wave speed and (c(x)) is the local wave speed.

For the complete mathematical background, see:

**Colton & Kress — Inverse Acoustic and Electromagnetic Scattering Theory.**

---

# 09. Run the experiments yourself

Want to reproduce the results?

### Requirements

- Python 3.10 or newer
- NumPy
- SciPy
- Matplotlib
- Pillow

### Installation

```bash
git clone https://github.com/reverse-wink/wave-imaging.git

cd wave-imaging

python -m venv .venv
```

Activate the environment:

**Windows (PowerShell)**

```powershell
.venv\Scripts\Activate.ps1
```

**Linux / macOS**

```bash
source .venv/bin/activate
```

Install the project:

```bash
python -m pip install -e ".[dev]"
```

### Run an experiment

```bash
python experiments/01_waves.py
```

Other experiments:

```bash
python experiments/02_circle_scattering.py
python experiments/03_tissue_scattering.py
python experiments/04_inverse_imaging.py
python experiments/05_linear_sampling.py
```

Run the tests:

```bash
pytest -v
```

---

# 10. Project structure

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

# 11. Validation

A numerical simulation is only useful if its results can be checked.

The project includes **23 automated tests**, covering:

- Wave propagation and wavelength relationships.
- Circular scattering and boundary conditions.
- Reciprocity and the optical theorem.
- Born approximation behaviour.
- Lippmann–Schwinger forward modelling.
- Regularisation and inverse reconstruction.
- Linear Sampling Method behaviour.

\<sub>Recorded test result: 23 passed.\</sub>

---

# 12. Scope

This is a computational exploration of two-dimensional scalar acoustic scattering and inverse imaging.

The phantom and measurements are synthetic. The project is not a complete three-dimensional medical ultrasound simulator, and its results are not intended for clinical diagnosis.

---

\<p align="center">
&#x20; \<br/>
&#x20; \<strong>🌊 FROM WAVES.\</strong>
&#x20; \<br/>
&#x20; \<strong>TO ECHOES.\</strong>
&#x20; \<br/>
&#x20; \<strong>TO HIDDEN STRUCTURES.\</strong>
&#x20; \<br/>\<br/>
&#x20; A computational exploration of acoustic scattering and inverse problems.
&#x20; \<br/>
&#x20; \<sub>Built with Python · NumPy · SciPy\</sub>
\</p>
